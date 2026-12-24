/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"coral/structure/coral_strip.h"
#include"coral/core/coral_rotation.h"
#include"coral/structure/coral_frame.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

// on every node the weight in the water and the drive of the fluid layer, constant over a step of the strip: a force f and
// the sum S of f s^T over the points at s in the frame of the node, which gives their moment while the node turns
class strip_load : public load
{
public:
    explicit strip_load(int n) : weight(n, Vec3::Zero()), f(n, Vec3::Zero()), S(n, Mat3::Zero()) {}

    std::string name() const override {return "strip";}
    coupling_kind coupling() const override {return coupling_kind::diagonal;}
    bool has_tangent() const override {return true;}

    void eval(const model &m, double, VecX &q) const override
    {
        for(size_t i=0; i<f.size(); ++i)
        {
            q.segment<3>(6*i) += weight[i] + f[i];
            q.segment<3>(6*i+3) += moment(m.body((int)i).R.transpose()*S[i]);
        }
    }

    void tangent(const model &m, double, double cK, double, double, std::vector<triplet> &T) const override
    {
        if(cK == 0.0) return;
        for(size_t i=0; i<f.size(); ++i)
        {
            const Mat3 G = m.body((int)i).R.transpose()*S[i];
            for(int c=0; c<3; ++c)
            {
                const Vec3 d = moment(-skew(Vec3::Unit(c))*G);
                for(int r=0; r<3; ++r)
                    if(d(r) != 0.0)
                        T.emplace_back(6*(int)i + 3 + r, 6*(int)i + 3 + c, cK*d(r));
            }
        }
    }

    // sum of s x g from G = sum g s^T
    static Vec3 moment(const Mat3 &G)
    {
        return Vec3(G(2,1) - G(1,2), G(0,2) - G(2,0), G(1,0) - G(0,1));
    }

    std::vector<Vec3> weight, f;
    std::vector<Mat3> S;
};

namespace
{
    timeint_settings settings()
    {
        timeint_settings s;
        s.rho_inf = 0.5;      // damps the axial waves, far faster than the steps of the fluid
        s.tol = 1.0e-10;
        return s;
    }

    // mass m at s in the frame R of a body, J about it: into the mass matrix of (dv/dt global, dw/dt body frame)
    void add_mass(Eigen::Matrix<double,6,6> &M, const Mat3 &R, double m, const Vec3 &s, const Mat3 &J)
    {
        const Mat3 X = skew(s);
        M.block<3,3>(0,0) += m*Mat3::Identity();
        M.block<3,3>(0,3) -= m*R*X;
        M.block<3,3>(3,0) += m*X*R.transpose();
        M.block<3,3>(3,3) += J - m*X*X;
    }
}

strip::strip(const strip_spec &s, const std::string &name) : spec_(s), name_(name), ti_(settings())
{
    if(!(s.L > 0.0 && s.W > 0.0 && s.T > 0.0 && s.rho > 0.0 && s.E > 0.0 && s.Ix > 0.0 && s.Iy > 0.0 && s.Iz > 0.0))
        throw std::runtime_error(name + ": length, width, thickness, density, Young modulus and moments of area must be positive");
    if(s.n < 1) throw std::runtime_error(name + ": at least one element");
    if(!(s.h > 0.0)) throw std::runtime_error(name + ": outside of the fluid domain");

    m_.gravity = s.gravity;
    member_spec b;
    b.name = name;
    b.p1 = s.foot;
    b.p2 = s.foot + s.L*Vec3::UnitZ();
    b.n = s.n;
    const double A = s.W*s.T, G = s.E/(2.0*(1.0 + s.nu));
    b.s1.EA = s.E*A;
    b.s1.GAy = b.s1.GAz = G*A;
    b.s1.GJ = G*s.Ix;
    b.s1.EIy = s.E*s.Iy;
    b.s1.EIz = s.E*s.Iz;
    b.s1.m = s.rho*A;
    b.s1.rIx = s.rho*s.Ix;
    b.s1.rIy = s.rho*s.Iy;
    b.s1.rIz = s.rho*s.Iz;
    b.orient = Vec3::UnitY();
    b.viscous = s.damping;
    b.body1 = -1;                                // clamped
    frame_builder f(m_);
    f.add_member(b);
    f.finish();                                  // node i of the strip: body i-1

    auto l = std::make_unique<strip_load>(s.n);
    load_ = l.get();
    for(int i=0; i<s.n; ++i)
        load_->weight[i] = (1.0 - s.rho_f/s.rho)*m_.bodies[i].mass*s.gravity;
    m_.add_load(std::move(l));

    mesh();
    ti_.initialize(m_, 0.0);
}

void strip::mesh()
{
    const double le = spec_.L/spec_.n;
    const int nl = std::max(1, (int)std::ceil(le/spec_.h)), nw = std::max(1, (int)std::ceil(spec_.W/spec_.h));
    const double dl = le/nl, dw = spec_.W/nw;
    std::vector<double> mass(spec_.n, 0.0);
    std::vector<Vec3> stat(spec_.n, Vec3::Zero());
    std::vector<Mat3> J(spec_.n, Mat3::Zero());
    for(int e=0; e<spec_.n; ++e)
        for(int i=0; i<nl; ++i)
            for(int j=0; j<nw; ++j)
            {
                point q;
                q.a = e;
                const double z = (i + 0.5)*dl, y = -0.5*spec_.W + (j + 0.5)*dw;
                q.w = z/le;
                q.ra = Vec3(0.0, y, z);
                q.rb = Vec3(0.0, y, z - le);
                q.area = dl*dw;
                pt_.push_back(q);
                const double dm = spec_.rho_f*spec_.h*q.area;
                for(int s=0; s<2; ++s)
                {
                    const int b = e - 1 + s;
                    if(b < 0) continue;
                    const double c = dm*(s ? q.w : 1.0 - q.w);
                    const Vec3 r = spec_.moments ? (s ? q.rb : q.ra) : Vec3::Zero();
                    mass[b] += c;
                    stat[b] += c*r;
                    J[b] -= c*skew(r)*skew(r);
                }
            }
    // the fluid layer as one mass per node
    for(int b=0; b<spec_.n; ++b)
    {
        const Vec3 c = stat[b]/mass[b];
        m_.add_point_mass(b, m_.bodies[b].point(c), mass[b], J[b] + mass[b]*skew(c)*skew(c));
    }
    sent_.assign(pt_.size(), Vec3::Zero());
    update();
    for(point &q : pt_)
        q.xs = q.x;
}

void strip::update()
{
    for(point &q : pt_)
    {
        const rigid_body &a = m_.body(q.a - 1), &b = m_.body(q.a);
        const Vec3 xa = q.a ? a.point(q.ra) : Vec3(spec_.foot + q.ra);
        q.x = (1.0 - q.w)*xa + q.w*b.point(q.rb);
        q.v = (1.0 - q.w)*(q.a ? a.point_velocity(q.ra) : Vec3::Zero()) + q.w*b.point_velocity(q.rb);
    }
}

// The drive of the fluid layer over the next h, from the present state; share: of the velocities given to the fluid before
// that counts in this interval. The jump against the last drive goes into the accelerations.
void strip::drive(double h, double share)
{
    const int n = spec_.n;
    const std::vector<Vec3> f0 = load_->f;
    const std::vector<Mat3> S0 = load_->S;
    std::fill(load_->f.begin(), load_->f.end(), Vec3::Zero());
    std::fill(load_->S.begin(), load_->S.end(), Mat3::Zero());
    for(size_t k=0; k<pt_.size(); ++k)
    {
        const point &q = pt_[k];
        const double c = spec_.rho_f*spec_.h*q.area/h;
        const Vec3 u = q.u - share*sent_[k];
        for(int s=0; s<2; ++s)
        {
            const int i = q.a - 1 + s;
            if(i < 0) continue;
            const Vec3 &r = s ? q.rb : q.ra;
            const rigid_body &b = m_.body(i);
            const Vec3 v = spec_.moments ? b.point_velocity(r) : b.v;
            const Vec3 g = c*(s ? q.w : 1.0 - q.w)*(u - v);
            load_->f[i] += g;
            if(spec_.moments) load_->S[i] += g*r.transpose();
        }
    }
    VecX da(6*n);
    for(int i=0; i<n; ++i)
    {
        const rigid_body &b = m_.bodies[i];
        Eigen::Matrix<double,6,6> M = Eigen::Matrix<double,6,6>::Zero();
        add_mass(M, b.R, b.mass, Vec3::Zero(), b.inertia);
        for(const model::point_mass &q : m_.point_masses)
            if(q.body == i) add_mass(M, b.R, q.mass, q.s, q.J);
        Eigen::Matrix<double,6,1> d;
        d.head<3>() = load_->f[i] - f0[i];
        d.tail<3>() = strip_load::moment(b.R.transpose()*(load_->S[i] - S0[i]));
        da.segment<6>(6*i) = M.partialPivLu().solve(d);
    }
    ti_.jump(m_, da);
}

void strip::keep()
{
    kept_.clear();
    m_.save_state(kept_);
    ti_.save_state(kept_);
    for(int i=0; i<spec_.n; ++i)
    {
        kept_.insert(kept_.end(), load_->f[i].data(), load_->f[i].data() + 3);
        kept_.insert(kept_.end(), load_->S[i].data(), load_->S[i].data() + 9);
    }
}

void strip::back()
{
    size_t k = 0;
    if(!m_.load_state(kept_, k) || !ti_.load_state(m_, kept_, k) || k + 12*(size_t)spec_.n != kept_.size())
        throw std::runtime_error(name_ + ": the kept state does not fit");
    for(int i=0; i<spec_.n; ++i, k+=12)
    {
        load_->f[i] = Eigen::Map<const Vec3>(&kept_[k]);
        load_->S[i] = Eigen::Map<const Mat3>(&kept_[k+3]);
    }
}

void strip::advance(double h)
{
    std::vector<double> s;
    m_.save_state(s);
    ti_.save_state(s);
    for(int n=1; ; n*=4)
    {
        bool ok = true;
        for(int i=0; i<n && ok; ++i)
            ok = ti_.step(m_, t0_ + h*i/n, h/n);
        if(ok) return;
        if(n >= 64)
            throw std::runtime_error(name_ + ": Newton does not converge at t = " + std::to_string(t0_) + " s: " + ti_.failure());
        size_t k = 0;
        m_.load_state(s, k);
        ti_.load_state(m_, s, k);
    }
}

void strip::stage(double alpha, double dt, bool last)
{
    if(!(alpha*dt > 0.0)) return;
    for(point &q : pt_)
        q.xs = q.x;
    if(stage_ == 0)
    {
        averaging_ = !last && alpha > 1.0 - 1.0e-9;
        tau_ = 0.0;
        t0_ = t_;
        if(averaging_) keep();
    }
    else if(averaging_)
    {
        back();
        update();
    }
    else
        t0_ = t_;
    const double h = averaging_ ? alpha*(tau_ + dt) : alpha*dt;
    const double share = averaging_ && stage_ > 0 ? alpha : 0.0;
    drive(h, share);
    advance(h);
    update();
    tau_ = h;
    t_ = t0_ + h;
    F_.setZero();
    for(size_t k=0; k<pt_.size(); ++k)
    {
        const point &q = pt_[k];
        const Vec3 d = q.v - q.u;
        sent_[k] = share*sent_[k] + d;
        F_ -= spec_.rho_f*spec_.h*q.area/(alpha*dt)*d;
    }
    stage_ = last ? 0 : stage_ + 1;
}

}
