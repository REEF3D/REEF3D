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

#include"coral/aqua/coral_float_pipe.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

float_pipe::float_pipe(const model &m, const std::vector<element> &el, const float_pipe_props &p, std::shared_ptr<const wave_kinematics> w,
                       double rho, double g, const Vec3 &current, const std::string &name)
    : name_(name), p_(p), waves_(std::move(w)), rho_(rho), g_(g), current_(current)
{
    p_.n = std::max(1, p_.n);
    for(const element &e : el)
    {
        elem_t q;
        q.a = e.a;
        q.b = e.b;
        q.sa = e.a >= 0 ? m.body(e.a).to_body(e.pa) : e.pa;
        q.sb = e.b >= 0 ? m.body(e.b).to_body(e.pb) : e.pb;
        q.D = e.D > 0.0 ? e.D : p_.D;
        q.na = e.na;
        q.nb = e.nb;
        q.ta = e.na >= 0 ? m.body(e.na).to_body(e.qa) : e.qa;
        q.tb = e.nb >= 0 ? m.body(e.nb).to_body(e.qb) : e.qb;
        if(e.na >= 0 && e.nb >= 0) beside_.resize(el.size()*p_.n);
        if(!(q.D > 0.0) || !((e.pb - e.pa).norm() > 0.0)) throw std::runtime_error("pipe " + name + ": diameter and length of its elements > 0");
        el_.push_back(q);
    }
    positions(m, xc_);
    turn_.resize(xc_.size());
    neighbours(m);
}

void float_pipe::coupled_bodies(std::vector<int> &b) const
{
    for(const elem_t &e : el_) {if(e.a >= 0) b.push_back(e.a); if(e.b >= 0) b.push_back(e.b);}
    std::sort(b.begin(), b.end());
    b.erase(std::unique(b.begin(), b.end()), b.end());
}

void float_pipe::positions(const model &m, std::vector<Vec3> &x) const
{
    x.clear();
    for(const elem_t &e : el_)
    {
        const Vec3 pa = m.body(e.a).point(e.sa), pb = m.body(e.b).point(e.sb);
        for(int i=0; i<p_.n; ++i)
        {
            const double s = (i + 0.5)/p_.n;
            x.push_back((1.0 - s)*pa + s*pb);
        }
    }
}

double float_pipe::lee(double x)
{
    // up to 3 diameters: the drag of the pair over that of two single pipes, 0.29 in a current and 0.37 in waves with
    // current (validation 108, 2 diameters); beyond, the wake of the front pipe closes before the other one
    static const double X[] = {1.0, 2.0, 3.0, 5.0, 10.0}, K[] = {-0.4, -0.4, -0.4, 0.3, 0.6};
    if(x <= X[0]) return K[0];
    for(int i=1; i<5; ++i)
        if(x <= X[i]) return K[i-1] + (K[i] - K[i-1])*(x - X[i-1])/(X[i] - X[i-1]);
    return 1.0 - (1.0 - K[4])*std::sqrt(X[4]/x);
}

double float_pipe::after_turn(double w)
{
    const double x = std::max(0.0, 1.0 - 0.25*w);
    return 1.0 + 1.35*x*x;
}

void float_pipe::neighbours(const model &m)
{
    if(beside_.empty()) return;
    size_t k = 0;
    for(const elem_t &e : el_)
    {
        if(e.na < 0 || e.nb < 0) {k += p_.n; continue;}
        const Vec3 pa = m.body(e.a).point(e.sa), pb = m.body(e.b).point(e.sb), qa = m.body(e.na).point(e.ta), qb = m.body(e.nb).point(e.tb);
        const Vec3 ax = (pb - pa).normalized();
        for(int i=0; i<p_.n; ++i, ++k)
        {
            const double s = (i + 0.5)/p_.n;
            Vec3 d = (1.0 - s)*(qa - pa) + s*(qb - pb);
            d -= ax.dot(d)*ax;
            const double r = d.norm();
            beside_[k].s = r;
            beside_[k].d = r > 0.0 ? Vec3(d/r) : Vec3(Vec3::Zero());
        }
    }
}

namespace
{
    // way of the water, in distances between the pipes: the shelter begins, is complete
    constexpr double way1 = 1.2, way2 = 1.9;
    double share(double w)
    {
        const double x = std::clamp((w - way1)/(way2 - way1), 0.0, 1.0);
        return x*x*(3.0 - 2.0*x);
    }
}

void float_pipe::way(const model &m, double t, double dt)
{
    const water_t &w = water(t);
    size_t k = 0;
    for(const elem_t &e : el_)
    {
        const rigid_body &ba = m.body(e.a), &bb = m.body(e.b);
        const Vec3 va = ba.point_velocity(e.sa), vb = bb.point_velocity(e.sb), ax = (bb.point(e.sb) - ba.point(e.sa)).normalized();
        for(int i=0; i<p_.n; ++i, ++k)
        {
            const double s = (i + 0.5)/p_.n;
            Vec3 u = w.u[k];
            if(dt >= 0.0) u -= (1.0 - s)*va + s*vb;
            u -= ax.dot(u)*ax;
            const double un = u.norm();
            turn_t &r = turn_[k];
            if(dt < 0.0) {r.w = 4.0*e.D; r.x = un > 0.0 ? Vec3(r.w/un*u) : Vec3(Vec3::Zero());}
            else if(u.dot(r.x) < 0.0) {r.x = dt*u; r.w = dt*un;}
            else {r.x += dt*u; r.w += dt*un;}
            // (a current that goes on: the length of x only decides on the next turn)
            const double xm = 4.0*e.D, xn = r.x.norm();
            if(xn > xm) r.x *= xm/xn;
            if(beside_.empty() || !(beside_[k].s > 0.0)) continue;
            beside_t &q = beside_[k];
            const double ud = u.dot(q.d);
            if(!(un > 1.0e-9)) {if(dt < 0.0) q.l = 0.0; continue;}
            // the share of the flow that stays within the wake of the front pipe on its way to the other one
            const double sb = std::min(1.0, e.D/q.s), c0 = std::sqrt(1.0 - sb*sb);
            const double in = std::clamp((std::fabs(ud)/un - c0)/(1.0 - c0 + 1.0e-12), 0.0, 1.0);
            const double lm = way2*q.s;
            if(dt < 0.0) {q.l = std::copysign(in*lm, ud); continue;}
            q.l = std::clamp(q.l + ud*dt, -lm, lm)*std::exp(-(1.0 - in)*un*dt/q.s);
        }
    }
}

const float_pipe::water_t &float_pipe::water(double t) const
{
    water_t &w = w_;
    if(w.gen==gen_ && w.t==t)
        return w;
    w.gen = gen_;
    w.t = t;
    const size_t n = xc_.size();
    w.u.assign(n, Vec3::Zero());
    w.a.assign(n, Vec3::Zero());
    w.eta.assign(n, 0.0);
    const double r = ramp_ > 0.0 && t < ramp_ ? 0.5*(1.0 - std::cos(M_PI*std::max(t, 0.0)/ramp_)) : 1.0;
    if(waves_)
    {
        std::vector<double> pr(n);
        waves_->sample(this, 0, xc_.data(), (int)n, t, w.u.data(), w.a.data(), pr.data(), w.eta.data());
        // linear waves above the still water level: from z = 0 on as from -z to 0
        std::vector<Vec3> q;
        std::vector<int> id;
        if(dynamic_cast<const wave_field*>(waves_.get()))
            for(size_t i=0; i<n; ++i)
            {
                const double z = std::min(xc_[i](2), w.eta[i]);
                if(z > 0.0) {q.emplace_back(xc_[i](0), xc_[i](1), -z); id.push_back((int)i);}
            }
        if(!q.empty())
        {
            std::vector<Vec3> u(q.size()), a(q.size());
            std::vector<double> e(q.size()), pq(q.size());
            waves_->sample(this, (int)n, q.data(), (int)q.size(), t, u.data(), a.data(), pq.data(), e.data());
            for(size_t k=0; k<q.size(); ++k)
                for(int j=0; j<2; ++j)
                {
                    w.u[id[k]](j) += w.u[id[k]](j) - u[k](j);
                    w.a[id[k]](j) += w.a[id[k]](j) - a[k](j);
                }
        }
    }
    const Vec3 uc = r*current_ + (live_ ? *live_ : Vec3(Vec3::Zero()));
    for(Vec3 &u : w.u) u += uc;
    if(wind_)
    {
        w.w.resize(n);
        for(size_t i=0; i<n; ++i)
        {
            // at the height over the water, for a pipe that floats that of the middle of its dry part
            Vec3 p = xc_[i];
            p(2) = std::max(p(2) - w.eta[i], 0.0) + 0.25*el_[i/p_.n].D;
            w.w[i] = wind_->velocity(p, t);
        }
    }
    return w;
}

void float_pipe::kinematics_points(const model&, const void *source, std::vector<Vec3> &pts) const
{
    if(waves_ && waves_.get()==source) pts.insert(pts.end(), xc_.begin(), xc_.end());
}

Vec3 float_pipe::strip_force(double D, const strip_t &q, double eta, const Vec3 &uw, const Vec3 &aw, double turn, const beside_t *nb, Vec3 *Kz, Mat3 *C, Mat3 *M) const
{
    const double R = 0.5*D, x = std::clamp((eta - q.p(2))/R, -1.0, 1.0);
    const double A = R*R*(std::acos(-x) + x*std::sqrt(std::max(0.0, 1.0 - x*x))), s = 0.5*(1.0 + x);
    const Mat3 P = Mat3::Identity() - q.e*q.e.transpose();
    const Vec3 u = uw - q.u, un = P*u, ut = u - un;
    const double an = un.norm(), at = ut.norm(), Cd = p_.Cd*after_turn(turn/D);
    // in the wake of the pipe beside it: the drag along the line between them
    Mat3 S = Mat3::Identity();
    if(nb && nb->s > 0.0 && un.dot(nb->d) < 0.0 && nb->l < 0.0)
        S -= (1.0 - lee(nb->s/D))*share(-nb->l/nb->s)*nb->d*nb->d.transpose();
    const Vec3 us = S*un;
    const Vec3 Fd = 0.5*rho_*D*(Cd*an*us + M_PI*p_.Cdt*at*ut);
    const Vec3 Fi = rho_*P*((1.0 + p_.Ca)*aw - p_.Ca*q.a) + rho_*g_*Vec3::UnitZ();
    if(Kz)
    {
        // d/dz of the axis: dA/dh = 2 R sqrt(1 - x^2), h = eta - z
        const double dA = std::fabs(x) < 1.0 ? 2.0*R*std::sqrt(1.0 - x*x) : 0.0, ds = std::fabs(x) < 1.0 ? 0.5/R : 0.0;
        *Kz = -q.L*(dA*Fi + ds*Fd);
    }
    if(C)
    {
        Mat3 G = Cd*an*S*P + M_PI*p_.Cdt*at*(Mat3::Identity() - P);
        if(an > 1.0e-12) G += Cd*us*un.transpose()/an;
        if(at > 1.0e-12) G += M_PI*p_.Cdt*ut*ut.transpose()/at;
        *C = -q.L*0.5*rho_*D*s*G;
    }
    if(M) *M = -q.L*rho_*A*p_.Ca*P;
    return q.L*(A*Fi + s*Fd);
}

Vec3 float_pipe::strip_wind(double D, const strip_t &q, double eta, const Vec3 &ua, Vec3 *Kz, Mat3 *C) const
{
    const double R = 0.5*D, x = std::clamp((eta - q.p(2))/R, -1.0, 1.0), s = 0.5*(1.0 - x);
    if(s <= 0.0) return Vec3::Zero();
    const Mat3 P = Mat3::Identity() - q.e*q.e.transpose();
    const Vec3 un = P*(ua - q.u);
    const double an = un.norm(), k = 0.5*rho_a_*D*q.L*p_.Cda;
    if(Kz && std::fabs(x) < 1.0) *Kz += (0.5/R*k*an)*un;
    if(C && an > 1.0e-12) *C -= k*s*(an*P + un*un.transpose()/an);
    return (k*s*an)*un;
}

template<class Sink>
void float_pipe::strips(const model &m, double t, Sink sink, bool derivatives) const
{
    const water_t &w = water(t);
    size_t k = 0;
    for(const elem_t &e : el_)
    {
        const rigid_body &ba = m.body(e.a), &bb = m.body(e.b);
        const Vec3 pa = ba.point(e.sa), pb = bb.point(e.sb), va = ba.point_velocity(e.sa), vb = bb.point_velocity(e.sb);
        const Vec3 aa = ba.point_acceleration(e.sa), ab = bb.point_acceleration(e.sb);
        const Vec3 d = pb - pa;
        const double L = d.norm();
        for(int i=0; i<p_.n; ++i, ++k)
        {
            const double s = (i + 0.5)/p_.n;
            strip_t q;
            q.p = (1.0 - s)*pa + s*pb;
            q.u = (1.0 - s)*va + s*vb;
            q.a = (1.0 - s)*aa + s*ab;
            q.e = L > 0.0 ? Vec3(d/L) : Vec3(Vec3::UnitX());
            q.L = L/p_.n;
            Vec3 Kz;
            Mat3 C, M;
            Vec3 F = strip_force(e.D, q, w.eta[k], w.u[k], w.a[k], turn_[k].w, beside_.empty() ? nullptr : &beside_[k], derivatives ? &Kz : nullptr, derivatives ? &C : nullptr,
                                 derivatives ? &M : nullptr);
            if(wind_) F += strip_wind(e.D, q, w.eta[k], w.w[k], derivatives ? &Kz : nullptr, derivatives ? &C : nullptr);
            sink(e, s, q, pa, pb, F, Kz, C, M, w.eta[k]);
        }
    }
}

void float_pipe::eval(const model &m, double t, VecX &f) const
{
    strips(m, t, [&](const elem_t &e, double s, const strip_t&, const Vec3 &pa, const Vec3 &pb, const Vec3 &F, const Vec3&, const Mat3&, const Mat3&, double)
    {
        m.add_force(f, e.a, pa, (1.0 - s)*F);
        m.add_force(f, e.b, pb, s*F);
    }, false);
}

void float_pipe::tangent(const model &m, double t, double cK, double cC, double cM, std::vector<triplet> &T) const
{
    // the strips of an element together
    Eigen::Matrix<double,12,12> S = Eigen::Matrix<double,12,12>::Zero();
    int k = 0;
    strips(m, t, [&](const elem_t &e, double s, const strip_t&, const Vec3&, const Vec3&, const Vec3 &F, const Vec3 &Kz, const Mat3 &C, const Mat3 &M, double)
    {
        Mat3 A = cC*C + cM*M;
        A.col(2) += cK*Kz;
        const int b[2] = {e.a, e.b};
        const Vec3 *sv[2] = {&e.sa, &e.sb};
        const double w[2] = {1.0 - s, s};
        // a point of a body: dp = dX - R [s] dtheta
        Mat3 B[2];
        for(int i=0; i<2; ++i) B[i] = b[i] >= 0 ? Mat3(-m.body(b[i]).R*skew(*sv[i])) : Mat3(Mat3::Zero());
        for(int i=0; i<2; ++i)
        {
            if(b[i] < 0) continue;
            for(int j=0; j<2; ++j)
            {
                if(b[j] < 0) continue;
                const Mat3 X = w[i]*w[j]*A;
                S.block<3,3>(6*i, 6*j) += X;
                S.block<3,3>(6*i, 6*j + 3) += X*B[j];
                S.block<3,3>(6*i + 3, 6*j) += B[i].transpose()*X;
                S.block<3,3>(6*i + 3, 6*j + 3) += B[i].transpose()*X*B[j];
            }
            if(cK != 0.0) S.block<3,3>(6*i + 3, 6*i + 3) += cK*w[i]*skew(*sv[i])*skew(m.body(b[i]).R.transpose()*F);
        }
        if(++k < p_.n) return;
        for(int j=0; j<12; ++j)
            for(int i=0; i<12; ++i)
                if(b[i/6] >= 0 && b[j/6] >= 0) T.emplace_back(6*b[i/6] + i%6, 6*b[j/6] + j%6, S(i, j));
        S.setZero();
        k = 0;
    }, true);
}

void float_pipe::initialize(const model &m, double t)
{
    positions(m, xc_);
    neighbours(m);
    ++gen_;
    way(m, t, -1.0);
}

void float_pipe::static_mode(const model &m, double t, bool on)
{
    // at rest in a steady current: the wakes are there
    if(!on) return;
    neighbours(m);
    way(m, t, -1.0);
}

void float_pipe::commit(const model &m, double t, double dt)
{
    way(m, t, dt);
    positions(m, xc_);
    neighbours(m);
    ++gen_;
}

Vec3 float_pipe::total(const model &m, double t, double *submerged) const
{
    Vec3 S = Vec3::Zero();
    double V = 0.0, Vs = 0.0;
    strips(m, t, [&](const elem_t &e, double, const strip_t &q, const Vec3&, const Vec3&, const Vec3 &F, const Vec3&, const Mat3&, const Mat3&, double eta)
    {
        S += F;
        const double R = 0.5*e.D, x = std::clamp((eta - q.p(2))/R, -1.0, 1.0);
        V += M_PI*R*R*q.L;
        Vs += R*R*(std::acos(-x) + x*std::sqrt(std::max(0.0, 1.0 - x*x)))*q.L;
    }, false);
    if(submerged) *submerged = V > 0.0 ? Vs/V : 0.0;
    return S;
}

Vec3 float_pipe::wind_force(const model &m, double t) const
{
    Vec3 S = Vec3::Zero();
    if(!wind_) return S;
    const water_t &w = water(t);
    size_t k = 0;
    strips(m, t, [&](const elem_t &e, double, const strip_t &q, const Vec3&, const Vec3&, const Vec3&, const Vec3&, const Mat3&, const Mat3&, double eta)
    {
        S += strip_wind(e.D, q, eta, w.w[k++], nullptr, nullptr);
    }, false);
    return S;
}

void float_pipe::channel_names(std::vector<std::string> &c) const
{
    for(const char *s : {"_Fx", "_Fy", "_Fz", "_submerged"}) c.push_back(name_ + s);
    if(wind_) for(const char *s : {"_wind_Fx", "_wind_Fy"}) c.push_back(name_ + s);
}

void float_pipe::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double s;
    const Vec3 F = total(m, t, &s);
    for(int i=0; i<3; ++i) v.push_back(F(i));
    v.push_back(s);
    if(wind_) {const Vec3 A = wind_force(m, t); v.push_back(A(0)); v.push_back(A(1));}
}

void float_pipe::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.list(xc_, [&](const Vec3 &x) {for(int k=0; k<3; ++k) o.d(x(k));});
    o.list(turn_, [&](const turn_t &q) {for(int k=0; k<3; ++k) o.d(q.x(k)); o.d(q.w);});
    if(!beside_.empty()) o.list(beside_, [&](const beside_t &q) {for(int k=0; k<3; ++k) o.d(q.d(k)); o.d(q.s); o.d(q.l);});
}

bool float_pipe::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    const size_t n = xc_.size();
    in.list(xc_, [&](Vec3 &x) {for(int q=0; q<3; ++q) in.d(x(q));});
    in.list(turn_, [&](turn_t &q) {for(int i=0; i<3; ++i) in.d(q.x(i)); in.d(q.w);});
    const size_t nb = beside_.size();
    if(nb) in.list(beside_, [&](beside_t &q) {for(int i=0; i<3; ++i) in.d(q.d(i)); in.d(q.s); in.d(q.l);});
    k = in.k;
    ++gen_;
    return in.ok && xc_.size()==n && turn_.size()==n && beside_.size()==nb;
}

}
