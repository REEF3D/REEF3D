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

#include"coral/control/coral_dp.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

static double wrap(double a)
{
    a = std::fmod(a + M_PI, 2.0*M_PI);
    return a < 0.0 ? a + M_PI : a - M_PI;
}

static Vec3 turn(double psi, const Vec3 &a)      // axes of the ship -> global
{
    const double c = std::cos(psi), s = std::sin(psi);
    return Vec3(c*a(0) - s*a(1), s*a(0) + c*a(1), a(2));
}

// ---------------------------------------------------------------- observer

void dp_observer::setup(const Vec3 &M, const Vec3 &D, double w0, double Tb)
{
    M_ = M; D_ = D; w0_ = w0; Tb_ = Tb;
}

void dp_observer::start(const Vec3 &y, const Vec3 &nu, const Vec3 &b)
{
    x_.setZero();
    x_.segment<3>(6) = y;
    x_.segment<3>(9) = b;
    x_.segment<3>(12) = nu;
}

Eigen::Matrix<double,15,1> dp_observer::rate(const Eigen::Matrix<double,15,1> &x, const Vec3 &y, const Vec3 &tau) const
{
    const double z = 0.1, zn = 1.0, wc = 1.22*w0_, k4 = 0.2*w0_*w0_, k3 = 0.1*w0_*k4;
    const Vec3 xi = x.segment<3>(0), xw = x.segment<3>(3), eta = x.segment<3>(6), b = x.segment<3>(9), nu = x.segment<3>(12);
    const Vec3 e = y - eta - xw;
    Eigen::Matrix<double,15,1> d;
    d.segment<3>(0) = xw - 2.0*(zn - z)*wc/w0_*e;
    d.segment<3>(3) = -w0_*w0_*xi - 2.0*z*w0_*xw + 2.0*w0_*(zn - z)*e;
    d.segment<3>(6) = turn(y(2), nu) + wc*e;
    d.segment<3>(9) = -b/Tb_ + k3*M_.cwiseProduct(e);
    d.segment<3>(12) = (tau - D_.cwiseProduct(nu) + turn(-y(2), b)).cwiseQuotient(M_) + k4*turn(-y(2), e);
    return d;
}

void dp_observer::step(const Vec3 &y, const Vec3 &tau, double dt)
{
    // Runge-Kutta with steps of a twentieth of the wave period at most
    const int n = std::max(1, (int)std::ceil(dt*w0_/0.3));
    const double h = dt/n;
    for(int k=0; k<n; ++k)
    {
        const auto k1 = rate(x_, y, tau), k2 = rate(x_ + 0.5*h*k1, y, tau), k3 = rate(x_ + 0.5*h*k2, y, tau), k4 = rate(x_ + h*k3, y, tau);
        x_ += h/6.0*(k1 + 2.0*k2 + 2.0*k3 + k4);
    }
}

// ---------------------------------------------------------------- the load

dynamic_positioning::dynamic_positioning(const model &m, int body, const dp_settings &s, const std::string &name)
    : name_(name), b_(body), set_(s)
{
    if(b_ < 0) throw std::runtime_error("coral::dynamic_positioning: the ground has no thrusters");
    if(!(set_.M.minCoeff() > 0.0) || !(set_.T.minCoeff() > 0.0) || !(set_.period > 0.0) || !(set_.zeta > 0.0) || set_.thr.empty())
        throw std::runtime_error("coral::dynamic_positioning: masses, periods, zeta and at least one thruster are needed");
    const rigid_body &b = m.body(b_);
    s_ref_ = b.to_body(set_.point);
    if(set_.follow >= 0) sf_ = m.body(set_.follow).to_body(set_.p_follow);
    double L = 0.0;
    for(const thruster &q : set_.thr)
    {
        st_.push_back(b.to_body(q.p));
        const Vec3 a = st_.back() - s_ref_;
        arm_.push_back(Vec2(a(0), a(1)));
        L = std::max(L, arm_.back().norm());
    }
    al_ = thrust_allocation(set_.thr, arm_, L > 0.0 ? L : 1.0, set_.smooth);
    th_.resize(st_.size());
    for(size_t i=0; i<st_.size(); ++i) th_[i].a = set_.thr[i].kind==thruster::azimuth ? 0.0 : set_.thr[i].axis;
    cmd_.assign(st_.size(), Vec2::Zero());
    sh_.assign(st_.size(), 1.0);
    if(set_.w0 > 0.0) obs_.setup(set_.M, set_.D, set_.w0, set_.Tb);
    Vec3 e, nu;
    measure(m, e, nu);
    if(set_.sp.empty())
    {
        set_.t = {0.0};
        set_.sp = {e};
    }
    psi_ = e(2);
    moving_ = set_.follow >= 0 || set_.t.size() > 1;
}

void dynamic_positioning::measure(const model &m, Vec3 &eta, Vec3 &nu) const
{
    const rigid_body &b = m.body(b_);
    const Vec3 p = b.point(s_ref_), v = b.point_velocity(s_ref_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0));
    eta = Vec3(p(0), p(1), psi_ + wrap(psi - psi_));
    nu = turn(-psi, Vec3(v(0), v(1), b.omega_global()(2)));
}

Vec3 dynamic_positioning::set_point(const model &m, double t) const
{
    const std::vector<double> &T = set_.t;
    Vec3 e;
    if(t <= T.front()) e = set_.sp.front();
    else if(t >= T.back()) e = set_.sp.back();
    else
    {
        const size_t k = std::upper_bound(T.begin(), T.end(), t) - T.begin();
        e = set_.sp[k-1] + (t - T[k-1])/(T[k] - T[k-1])*(set_.sp[k] - set_.sp[k-1]);
    }
    if(set_.follow >= 0)
    {
        const Vec3 p = m.body(set_.follow).point(sf_);
        e(0) = p(0); e(1) = p(1);
    }
    return e;
}

std::vector<bool> dynamic_positioning::working(double t) const
{
    std::vector<bool> on;
    for(const thruster &q : set_.thr) on.push_back(t >= set_.start && t < q.fail);
    return on;
}

double dynamic_positioning::share(int i, const model &m, double t) const
{
    const thruster &q = set_.thr[i];
    double f = 1.0;
    const rigid_body &b = m.body(b_);
    const Vec3 x = b.point(st_[i]);
    if(q.loss > 0.0)
    {
        const Vec2 d = th_[i].force();
        const double n = d.norm();
        if(n > 0.0)
        {
            // the speed of the propeller through the water along its thrust
            const Vec3 e = b.R*Vec3(d(0)/n, d(1)/n, 0.0);
            f *= std::clamp(1.0 - q.loss*std::max(0.0, (b.point_velocity(st_[i]) - set_.current).dot(e)), 0.0, 1.0);
        }
    }
    if(q.D > 0.0)
    {
        const double z = set_.elevation ? set_.elevation(i, x, t) : 0.0;
        f *= thruster_state::ventilation((z - x(2))/(0.5*q.D));
    }
    return f;
}

Vec3 dynamic_positioning::given() const
{
    Vec3 g = Vec3::Zero();
    for(size_t i=0; i<th_.size(); ++i)
    {
        const Vec2 F = sh_[i]*th_[i].force();
        g += Vec3(F(0), F(1), arm_[i](0)*F(1) - arm_[i](1)*F(0));
    }
    return g;
}

double dynamic_positioning::power(double) const
{
    double P = 0.0;
    for(size_t i=0; i<th_.size(); ++i) P += th_[i].power(set_.thr[i]);
    return P;
}

void dynamic_positioning::initialize(const model &m, double t0)
{
    if(ready_) return;                           // from a checkpoint
    ready_ = true;
    Vec3 e, nu;
    measure(m, e, nu);
    psi_ = e(2);
    ed_ = set_point(m, t0);
    ed_(2) = e(2) + wrap(ed_(2) - e(2));
    vd_.setZero();
    rl_ = ed_;
    vr_.setZero();
    tw_ = set_.wind_force ? Vec3(set_.wind*set_.wind_force(m, t0)) : Vec3(Vec3::Zero());
    const std::vector<bool> on = working(t0);
    if(held_)
    {
        // the thrusters start with what held the ship in the static solution
        tau_ = turn(-e(2), Fs_);
        s_ = al_.solve(tau_, cmd_, on);
        for(size_t i=0; i<th_.size(); ++i) th_[i].set(set_.thr[i], cmd_[i]);
        I_ = Fs_ + turn(e(2), tw_);
        held_ = false;
    }
    if(set_.w0 > 0.0) obs_.start(e, nu, -I_);
    for(size_t i=0; i<th_.size(); ++i) sh_[i] = share((int)i, m, t0);
    tn_ = tl_ = t0;
}

void dynamic_positioning::control(const model &m, double t, double h)
{
    Vec3 y, nu;
    measure(m, y, nu);
    psi_ = y(2);
    tw_ = set_.wind_force ? Vec3(set_.wind*set_.wind_force(m, t)) : Vec3(Vec3::Zero());
    Vec3 e = y, v = nu;
    if(set_.w0 > 0.0)
    {
        obs_.step(y, given() + tw_, h);
        e = obs_.eta();
        v = obs_.nu();
    }
    // the reference: a critically damped oscillator behind the set point, at most at the given speeds
    Vec3 r = set_point(m, t);
    r(2) = ed_(2) + wrap(r(2) - ed_(2));
    const double wr = 2.0*M_PI/set_.T_ref, a = std::exp(-wr*h);
    // relative to the set point that moves (its speed without its motion in the waves)
    if(moving_)
    {
        Vec3 dr = r - rl_;
        dr(2) = wrap(dr(2));
        vr_ += (1.0 - a)*(dr/h - vr_);
    }
    rl_ = r;
    const Vec3 d = ed_ - r + h*vr_, v0 = vd_ - vr_, c = v0 + wr*d, e0 = ed_;
    ed_ = r + a*(d + h*c);
    vd_ = vr_ + a*(v0 - wr*h*c);
    const double vn = std::hypot(vd_(0), vd_(1));
    if(vn > set_.v_max || std::fabs(vd_(2)) > set_.r_max)
    {
        const double fv = vn > set_.v_max ? set_.v_max/vn : 1.0;
        vd_ = Vec3(fv*vd_(0), fv*vd_(1), std::clamp(vd_(2), -set_.r_max, set_.r_max));
        if(fv < 1.0) {ed_(0) = e0(0) + h*vd_(0); ed_(1) = e0(1) + h*vd_(1);}
        if(std::fabs(vd_(2)) >= set_.r_max) ed_(2) = e0(2) + h*vd_(2);
    }
    if(t < set_.start)
    {
        // no thrust yet; the controller takes over from here
        for(Vec2 &q : cmd_) q.setZero();
        tau_.setZero(); s_.setZero(); I_.setZero();
        return;
    }
    const Vec3 wn(2.0*M_PI/set_.T(0), 2.0*M_PI/set_.T(1), 2.0*M_PI/set_.T(2));
    const Vec3 Kp = set_.M.cwiseProduct(wn).cwiseProduct(wn), Kd = (2.0*set_.zeta*set_.M.cwiseProduct(wn) - set_.D).cwiseMax(0.0);
    Vec3 er = turn(-e(2), e - ed_);
    const Vec3 ev = v - turn(-e(2), vd_);
    // far away she comes back at twice the speeds of the reference, instead of overshooting with thrusters at their limits
    const double ep = er.head<2>().norm(), em = 4.0*set_.zeta*set_.v_max/std::max(wn(0), wn(1)), rm = 4.0*set_.zeta*set_.r_max/wn(2);
    if(ep > em) er.head<2>() *= em/ep;
    er(2) = std::clamp(er(2), -rm, rm);
    tau_ = -Kp.cwiseProduct(er) - Kd.cwiseProduct(ev) + turn(-e(2), I_) - tw_;
    s_ = al_.solve(tau_, cmd_, working(t));
    // the integral, not further into a demand that the thrusters do not give, and not on the way back from far off
    Vec3 dI = -set_.integral*h*wn.cwiseProduct(Kp).cwiseProduct(er);
    for(int i=0; i<3; ++i)
        if((dI(i)*s_(i) > 0.0 && std::fabs(s_(i)) > 0.01*std::fabs(tau_(i))) || (i < 2 ? ep > em : std::fabs(er(2)) >= rm)) dI(i) = 0.0;
    I_ += turn(e(2), dI);
}

void dynamic_positioning::commit(const model &m, double t, double dt)
{
    E_ += power(t)*dt;
    if(t >= tn_ - 1.0e-9*std::max(1.0, std::fabs(t)))
    {
        control(m, t, std::max(t - tl_, 1.0e-12));
        tl_ = t;
        while(tn_ <= t + 1.0e-9*std::max(1.0, std::fabs(t))) tn_ += set_.period;
    }
    const std::vector<bool> on = working(t);
    for(size_t i=0; i<th_.size(); ++i)
    {
        th_[i].advance(set_.thr[i], on[i] ? cmd_[i] : Vec2(Vec2::Zero()), dt);
        sh_[i] = share((int)i, m, t);
    }
}

void dynamic_positioning::static_mode(const model &m, double t, bool on)
{
    static_ = on;
    if(on)
    {
        ed_ = set_point(m, t);
        return;
    }
    Vec3 e, nu;
    measure(m, e, nu);
    const Vec3 r(ed_(0), ed_(1), e(2) + wrap(ed_(2) - e(2)));
    Fs_ = turn(e(2), Vec3(-100.0*4.0*M_PI*M_PI*set_.M.cwiseQuotient(set_.T.cwiseProduct(set_.T)).cwiseProduct(turn(-e(2), e - r))));
    held_ = true;
}

void dynamic_positioning::eval(const model &m, double, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    if(static_)
    {
        Vec3 e, nu;
        measure(m, e, nu);
        const Vec3 r(ed_(0), ed_(1), e(2) + wrap(ed_(2) - e(2)));
        const Vec3 F = turn(e(2), Vec3(-100.0*4.0*M_PI*M_PI*set_.M.cwiseQuotient(set_.T.cwiseProduct(set_.T)).cwiseProduct(turn(-e(2), e - r))));
        m.add_force(f, b_, b.point(s_ref_), Vec3(F(0), F(1), 0.0));
        m.add_moment(f, b_, Vec3(0.0, 0.0, F(2)));
        return;
    }
    for(size_t i=0; i<th_.size(); ++i)
    {
        const Vec2 F = sh_[i]*th_[i].force();
        if(F(0) != 0.0 || F(1) != 0.0) m.add_force(f, b_, b.point(st_[i]), b.R*Vec3(F(0), F(1), 0.0));
    }
}

void dynamic_positioning::kinematics_points(const model &m, const void *source, std::vector<Vec3> &p) const
{
    if(!set_.elevation || source != src_) return;
    for(const Vec3 &s : st_) p.push_back(m.body(b_).point(s));
}

void dynamic_positioning::channel_names(std::vector<std::string> &c) const
{
    // the way off the reference ahead, to port and in heading; what is asked for, given and missing; power, energy
    for(const char *x : {"ex", "ey", "epsi", "X", "Y", "N", "Xg", "Yg", "Ng", "missing", "P", "E"})
        c.push_back(name_ + "_" + x);
    for(const thruster &q : set_.thr)
        for(const char *x : {"_T", "_dir"})
            c.push_back(name_ + "_" + q.name + x);
}

void dynamic_positioning::channel_values(const model &m, double t, std::vector<double> &v) const
{
    Vec3 e, nu;
    measure(m, e, nu);
    Vec3 d = e - ed_;
    d(2) = wrap(d(2));
    d = turn(-e(2), d);
    const Vec3 g = given();
    for(double x : {d(0), d(1), d(2)*180.0/M_PI, tau_(0), tau_(1), tau_(2), g(0), g(1), g(2), std::hypot(s_(0), s_(1)), power(t), E_})
        v.push_back(x);
    for(size_t i=0; i<th_.size(); ++i)
    {
        v.push_back(sh_[i]*th_[i].T);
        v.push_back(th_[i].a*180.0/M_PI);
    }
}

void dynamic_positioning::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.m(obs_.x_);
    for(const Vec3 *x : {&ed_, &vd_, &rl_, &vr_, &I_, &tau_, &s_, &tw_}) o.m(*x);
    for(double x : {tn_, tl_, psi_, E_}) o.d(x);
    for(size_t i=0; i<th_.size(); ++i)
        for(double x : {th_[i].T, th_[i].a, cmd_[i](0), cmd_[i](1), sh_[i]}) o.d(x);
}

bool dynamic_positioning::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    Eigen::MatrixXd a;
    in.m(a);
    if(a.size() != 15) in.ok = false;
    else obs_.x_ = a;
    for(Vec3 *x : {&ed_, &vd_, &rl_, &vr_, &I_, &tau_, &s_, &tw_})
    {
        in.m(a);
        if(a.size() != 3) in.ok = false;
        else *x = a;
    }
    for(double *x : {&tn_, &tl_, &psi_, &E_}) in.d(*x);
    for(size_t i=0; i<th_.size(); ++i)
        for(double *x : {&th_[i].T, &th_[i].a, &cmd_[i](0), &cmd_[i](1), &sh_[i]}) in.d(*x);
    ready_ = true;
    held_ = false;
    k = in.k;
    return in.ok;
}

}
