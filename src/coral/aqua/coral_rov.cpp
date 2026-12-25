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
#include"coral/aqua/coral_rov.h"
#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

namespace
{
    double wrap(double a) {return std::remainder(a, 2.0*M_PI);}
}

rov::rov(const model &m, int body, const rov_props &p, std::shared_ptr<const wave_kinematics> w, std::function<Vec3(double, double)> current,
         const std::string &name)
    : name_(name), b_(body), p_(p), waves_(std::move(w)), current_(std::move(current))
{
    if(body < 0 || !(p.V > 0.0) || !(p.tau > 0.0) || !(p.wn > 0.0)) throw std::runtime_error("rov " + name + ": a body, its volume, tau and wn > 0");
    xc_ = m.body(body).x;
    psi_last_ = heading(m);
    set_ = {xc_(0), xc_(1), xc_(2), psi_last_};
}

void rov::set_wanted(int k, double v)
{
    set_[k] = v;
    given_[k] = true;
}

double rov::heading(const model &m) const
{
    const Vec3 e = m.body(b_).R.col(0);
    return std::atan2(e(1), e(0));
}

void rov::water(double t, Vec3 &u, Vec3 &a, double &eta) const
{
    if(tw_ != t)
    {
        tw_ = t;
        uw_.setZero();
        aw_.setZero();
        ew_ = 0.0;
        double pr = 0.0;
        if(waves_) waves_->sample(this, 0, &xc_, 1, t, &uw_, &aw_, &pr, &ew_);
        if(current_) uw_ += (in_.net && !in_.outside ? inside_ : 1.0)*current_(xc_(2), t);
    }
    u = uw_;
    a = aw_;
    eta = ew_;
}

void rov::kinematics_points(const model&, const void *source, std::vector<Vec3> &pts) const
{
    if(waves_ && waves_.get()==source) pts.push_back(xc_);
}

// the point of the inspection at t: around the axis of the net at the depth of the round, off the panel met there
void rov::on_net(double t, Vec3 &p, double &psi) const
{
    const std::vector<Vec3> &x = in_.net->converged();
    const auto &P = in_.net->panels();
    double zt = -1.0e300;
    Vec3 c = Vec3::Zero();
    const std::vector<int> &top = in_.net->part_top(in_.part);
    for(int i : top) {c += x[i]/(double)top.size(); zt = std::max(zt, x[i](2));}
    double R = 0.0;
    for(int i : top) R += (x[i] - c).head<2>().norm()/(double)top.size();
    const double s = std::max(0.0, t - in_.t0)*in_.speed, U = 2.0*M_PI*std::max(R, 1.0e-3);
    const int most = std::max(0, (int)std::floor(std::fabs(in_.z2 - in_.z1)/in_.step + 1.0e-9));
    const double round = s/U, k = std::min(std::floor(round), (double)most), f = round - k;
    // down to the next round in its last tenth
    const double down = k < most ? std::clamp((f - 0.9)/0.1, 0.0, 1.0) : 0.0;
    const double z = in_.z1 + (in_.z2 >= in_.z1 ? 1.0 : -1.0)*in_.step*(k + down), a = in_.start + 2.0*M_PI*round;
    // the middle of the net at this depth: of the nodes near it (the net leans in the current)
    Vec3 q = Vec3::Zero();
    double w = 0.0;
    for(int j : in_.net->part_panels(in_.part))
    {
        if(P[j].where != 0) continue;
        const Vec3 b = (x[P[j].n[0]] + x[P[j].n[1]] + x[P[j].n[2]])/3.0;
        const double g = std::exp(-0.5*std::pow((b(2) - z)/(0.5*in_.step + 0.5), 2.0));
        q += g*b;
        w += g;
    }
    if(w > 1.0e-6) c = q/w;
    c(2) = z;
    const Vec3 d(std::cos(a), std::sin(a), 0.0);
    double r = -1.0;
    Vec3 n = d;
    for(int j : in_.net->part_panels(in_.part))
    {
        const int np = P[j].np;
        for(int i=2; i<np; ++i)
        {
            const Vec3 &A = x[P[j].n[0]], e1 = x[P[j].n[i-1]] - A, e2 = x[P[j].n[i]] - A, h = d.cross(e2);
            const double det = e1.dot(h);
            if(std::fabs(det) < 1.0e-12) continue;
            const Vec3 o = c - A;
            const double u = o.dot(h)/det, v = d.dot(o.cross(e1))/det, l = e2.dot(o.cross(e1))/det;
            if(u < -1.0e-9 || v < -1.0e-9 || u + v > 1.0 + 1.0e-9 || l <= r) continue;
            r = l;
            n = e1.cross(e2).normalized();
        }
    }
    if(n.dot(d) < 0.0) n = -n;
    if(r < 0.0) r = R;
    Vec3 nh(n(0), n(1), 0.0);
    nh = nh.norm() > 0.2 ? Vec3(nh.normalized()) : d;
    p = c + r*d + (in_.outside ? in_.distance : -in_.distance)*nh;
    psi = std::atan2(nh(1), nh(0)) + (in_.outside ? M_PI : 0.0);
}

void rov::wanted(const model &, double t, Vec3 &p, double &psi) const
{
    p = Vec3(set_[0], set_[1], set_[2]);
    psi = set_[3];
    if(in_.net && !in_.net->converged().empty())
        on_net(t, p, psi);
    else if(!way_.empty())
    {
        size_t i = 0;
        while(i < way_.size() && way_[i].t <= t) ++i;
        if(i == 0 || i == way_.size())
        {
            const waypoint &w = way_[i == 0 ? 0 : i-1];
            p = w.p;
            psi = w.heading;
        }
        else
        {
            const waypoint &a = way_[i-1], &b = way_[i];
            const double s = (t - a.t)/(b.t - a.t);
            p = (1.0 - s)*a.p + s*b.p;
            psi = a.heading + s*wrap(b.heading - a.heading);
        }
    }
    for(int k=0; k<3; ++k) if(given_[k]) p(k) = set_[k];
    if(given_[3]) psi = set_[3];
}

void rov::eval(const model &m, double t, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    if(static_)
    {
        // held where it starts: its thrusters are not in the static equilibrium
        const double k = 100.0*b.mass, kr = 100.0*(b.inertia.trace() + 1.0e-3*b.mass);
        const Eigen::AngleAxisd q(b.R*b.R0.transpose());
        m.add_force(f, b_, b.x, k*(b.x0 - b.x) - b.mass*m.gravity);
        m.add_moment(f, b_, -kr*q.angle()*q.axis());
        return;
    }
    Vec3 u, a;
    double eta;
    water(t, u, a, eta);
    // under water, with its half height as the extent for the surface
    const double h = 0.5*std::cbrt(p_.V), s = std::clamp(0.5 + 0.5*(eta - b.x(2))/h, 0.0, 1.0), wet = s*s*(3.0 - 2.0*s);
    const Vec3 r = b.R.transpose()*(u - b.v), ar = b.R.transpose()*a, ab = b.R.transpose()*b.vd;
    Vec3 F, M;
    for(int i=0; i<3; ++i)
    {
        F(i) = wet*(0.5*p_.rho*p_.CdA(i)*std::fabs(r(i))*r(i) + (p_.ma(i) + p_.rho*p_.V)*ar(i) - p_.ma(i)*ab(i));
        M(i) = -wet*(p_.K(i)*std::fabs(b.w(i))*b.w(i) + p_.ia(i)*b.wd(i));
    }
    for(int i=0; i<3; ++i) F(i) += wet*th_[i];
    M(2) += wet*th_[3];
    m.add_force(f, b_, b.x, b.R*F);
    m.add_force(f, b_, b.point(Vec3(0.0, 0.0, p_.zb)), Vec3(0.0, 0.0, wet*p_.rho*p_.g*p_.V));
    m.add_moment(f, b_, b.R*M);
}

void rov::tangent(const model &m, double t, double cK, double cC, double cM, std::vector<triplet> &T) const
{
    const rigid_body &b = m.body(b_);
    Eigen::Matrix<double,6,6> S = Eigen::Matrix<double,6,6>::Zero();
    if(static_)
    {
        S.topLeftCorner<3,3>() = -cK*100.0*b.mass*Mat3::Identity();
        S.bottomRightCorner<3,3>() = -cK*100.0*(b.inertia.trace() + 1.0e-3*b.mass)*Mat3::Identity();
    }
    else
    {
        Vec3 u, a;
        double eta;
        water(t, u, a, eta);
        const double h = 0.5*std::cbrt(p_.V), s = std::clamp(0.5 + 0.5*(eta - b.x(2))/h, 0.0, 1.0), wet = s*s*(3.0 - 2.0*s);
        const Vec3 r = b.R.transpose()*(u - b.v), ar = b.R.transpose()*a, ab = b.R.transpose()*b.vd;
        Vec3 F, D, A;
        for(int i=0; i<3; ++i)
        {
            F(i) = wet*(0.5*p_.rho*p_.CdA(i)*std::fabs(r(i))*r(i) + (p_.ma(i) + p_.rho*p_.V)*ar(i) - p_.ma(i)*ab(i) + th_[i]);
            D(i) = wet*p_.rho*p_.CdA(i)*std::fabs(r(i));
            A(i) = p_.ma(i) + p_.rho*p_.V;
        }
        const Mat3 Rt = b.R.transpose();
        S.topLeftCorner<3,3>() = -cC*b.R*D.asDiagonal()*Rt - cM*wet*b.R*p_.ma.asDiagonal()*Rt;
        S.bottomRightCorner<3,3>() = -wet*Mat3((2.0*cC*p_.K.cwiseProduct(b.w.cwiseAbs()) + cM*p_.ia).asDiagonal());
        // turned by dtheta the vehicle sees the water and its own acceleration from another side; the forces turn with it
        const Mat3 in = D.asDiagonal()*skew(r) + wet*(A.asDiagonal()*skew(ar) - p_.ma.asDiagonal()*skew(ab));
        S.topRightCorner<3,3>() = cK*b.R*(in - skew(F));
        const Vec3 up(0.0, 0.0, wet*p_.rho*p_.g*p_.V);
        S.bottomRightCorner<3,3>() += cK*skew(Vec3(0.0, 0.0, p_.zb))*skew(Vec3(Rt*up));
        S(2, 2) -= cK*p_.rho*p_.g*p_.V*6.0*s*(1.0 - s)*0.5/h;
    }
    for(int j=0; j<6; ++j) for(int i=0; i<6; ++i) T.emplace_back(6*b_ + i, 6*b_ + j, S(i, j));
}

void rov::initialize(const model &m, double t0)
{
    xc_ = m.body(b_).x;
    tw_ = -1.0e300;
    Vec3 p;
    double psi;
    wanted(m, t0, p, psi);
    last_ = p;
    psi_last_ = psi;
}

void rov::commit(const model &m, double t, double dt)
{
    const rigid_body &b = m.body(b_);
    xc_ = b.x;
    tw_ = -1.0e300;
    if(in_.net && !in_.outside && current_) inside_ = pen_factor(*in_.net, in_.part, [&](double z) {return current_(z, t);});
    Vec3 p;
    double psi;
    wanted(m, t, p, psi);
    const Vec3 vw = (p - last_)/dt;
    const double ww = wrap(psi - psi_last_)/dt;
    last_ = p;
    psi_last_ = psi;
    // in the vehicle's axes turned about the vertical only
    const double y = heading(m), c = std::cos(y), s = std::sin(y);
    auto ship = [&](const Vec3 &q) {return Vec3(c*q(0) + s*q(1), -s*q(0) + c*q(1), q(2));};
    const Vec3 e = ship(p - b.x), de = ship(vw - b.v);
    const double ep = wrap(psi - y), dep = ww - b.omega_global()(2);
    Vec3 u, a;
    double eta;
    water(t, u, a, eta);
    const Vec3 r = ship(b.v - u);
    for(int k=0; k<4; ++k)
    {
        const double me = k < 3 ? b.mass + p_.ma(k) : b.inertia(2,2) + p_.ia(2);
        const double x = k < 3 ? e(k) : ep, dx = k < 3 ? de(k) : dep;
        const double w2 = p_.wn*p_.wn;
        double q = me*(w2*x + 2.0*p_.zeta*p_.wn*dx + 0.1*w2*p_.wn*I_[k]);
        if(k < 3) q += p_.ff*0.5*p_.rho*p_.CdA(k)*std::fabs(r(k))*r(k);
        const double T = p_.T[k], g = std::clamp(q, -T, T);
        // the integral stands still while the thrusters are at their limit
        if(g == q) I_[k] += x*dt;
        th_[k] += (1.0 - std::exp(-dt/p_.tau))*(g - th_[k]);
    }
}

double rov::error(const model &m, double t) const
{
    Vec3 p;
    double psi;
    wanted(m, t, p, psi);
    return (p - m.body(b_).x).norm();
}

void rov::channel_names(std::vector<std::string> &c) const
{
    for(const char *s : {"_x", "_y", "_z", "_heading", "_error", "_X", "_Y", "_Z", "_N"}) c.push_back(name_ + s);
    if(in_.net) c.push_back(name_ + "_net");
}

void rov::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const Vec3 &x = m.body(b_).x;
    for(int i=0; i<3; ++i) v.push_back(x(i));
    v.push_back(heading(m)*180.0/M_PI);
    v.push_back(error(m, t));
    for(double q : th_) v.push_back(q);
    if(!in_.net) return;
    // the distance to the panels of the net: along the normal of each where the foot lies on it, else to its edges
    double d = 1.0e300;
    const auto &P = in_.net->panels();
    const std::vector<Vec3> &y = in_.net->converged();
    for(int j : in_.net->part_panels(in_.part))
        for(int i=2; i<P[j].np; ++i)
        {
            const Vec3 &A = y[P[j].n[0]], &B = y[P[j].n[i-1]], &C = y[P[j].n[i]];
            const Vec3 *q[4] = {&A, &B, &C, &A};
            for(int k=0; k<3; ++k)
            {
                const Vec3 e = *q[k+1] - *q[k];
                const double l = e.squaredNorm(), w = l > 0.0 ? std::clamp((x - *q[k]).dot(e)/l, 0.0, 1.0) : 0.0;
                d = std::min(d, (x - *q[k] - w*e).norm());
            }
            const Vec3 e1 = B - A, e2 = C - A, n = e1.cross(e2), o = x - A;
            const double nn = n.squaredNorm();
            if(nn <= 0.0) continue;
            const double a = o.cross(e2).dot(n)/nn, b = e1.cross(o).dot(n)/nn;
            if(a >= 0.0 && b >= 0.0 && a + b <= 1.0) d = std::min(d, std::fabs(o.dot(n))/std::sqrt(nn));
        }
    v.push_back(d);
}

void rov::save_state(std::vector<double> &v) const
{
    state_out o{v};
    for(int k=0; k<4; ++k) {o.d(th_[k]); o.d(I_[k]); o.d(set_[k]); o.b(given_[k]);}
    for(int k=0; k<3; ++k) {o.d(xc_(k)); o.d(last_(k));}
    o.d(psi_last_);
    o.d(inside_);
}

bool rov::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    for(int q=0; q<4; ++q) {in.d(th_[q]); in.d(I_[q]); in.d(set_[q]); bool g = given_[q]; in.b(g); given_[q] = g;}
    for(int q=0; q<3; ++q) {in.d(xc_(q)); in.d(last_(q));}
    in.d(psi_last_);
    in.d(inside_);
    tw_ = -1.0e300;
    k = in.k;
    return in.ok;
}

}
