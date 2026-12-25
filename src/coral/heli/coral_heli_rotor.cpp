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

#include"coral/heli/coral_heli_rotor.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<iostream>
#include<stdexcept>

namespace coral
{

namespace
{
    constexpr int n_psi = 24;               // directions of the rings
    constexpr double r_jet = 0.845;         // of the footprint's profile, eps_jet its value in the middle
    constexpr double eps_jet = 0.3;
}

heli_rotor::heli_rotor(const model &m, const heli_rotor_settings &s, std::shared_ptr<const wind_inflow> w, const std::string &name)
    : name_(name), s_(s), wind_(std::move(w))
{
    auto fail = [&](const std::string &why) {throw std::runtime_error("coral::heli_rotor " + name_ + ": " + why);};
    if(s_.body < 0) fail("the rotor needs a body");
    if(!(s_.R > 0.0) || !(s_.chord > 0.0) || !(s_.omega > 0.0) || s_.blades < 1) fail("radius, chord, speed and number of blades must be positive");
    if(s_.deck && s_.deck_body == s_.body) fail("the deck must be on another body");
    if(s_.deck && (!(s_.deck_L > 0.0) || !(s_.deck_W > 0.0))) fail("size <length> <width> of the deck: both > 0");
    const rigid_body &b = m.body(s_.body);
    sh_ = b.to_body(s_.hub);
    ax_ = (b.R.transpose()*s_.axis).normalized();
    fw_ = b.R.transpose()*s_.forward;
    fw_ -= fw_.dot(ax_)*ax_;
    if(!(fw_.norm() > 1.0e-9)) fail("forward must not be along the shaft");
    fw_.normalize();
    lf_ = ax_.cross(fw_);
    A_ = M_PI*s_.R*s_.R;
    sigma_ = s_.blades*s_.chord/(M_PI*s_.R);
    hub_h_ = sh_.dot(ax_);
    if(s_.deck)
    {
        const rigid_body &d = m.body(s_.deck_body);
        dp_ = d.to_body(s_.deck_p);
        dn_ = (d.R.transpose()*s_.deck_n).normalized();
        da_ = d.R.transpose()*s_.deck_along;
        da_ -= da_.dot(dn_)*dn_;
        if(!(da_.norm() > 1.0e-9)) fail("along must not be the deck's normal");
        da_.normalize();
        db_ = dn_.cross(da_);
    }
    // footprint: rings between equal steps of r up to 1.8 R, each with its part of the integral of p r dr, scaled to one
    const int n = 12;
    double sum = 0.0;
    for(int i=0; i<n; ++i)
    {
        double w = 0.0, wr = 0.0;
        const double r0 = 1.8*i/n, dr = 1.8/n/20.0;
        for(int k=0; k<20; ++k)
        {
            const double r = r0 + (k + 0.5)*dr, x = std::pow(r/r_jet, 3.0), q = (eps_jet + x)*std::exp(-x)*r*dr;
            w += q;
            wr += q*r;
        }
        qr_.push_back(wr/w);
        qw_.push_back(w);
        sum += w;
    }
    for(double &w : qw_) w /= sum;
    const int nd = 6;                       // the disc: rings of equal area
    for(int i=0; i<nd; ++i)
        qd_.push_back(std::sqrt((i + 0.5)/nd));
}

double heli_rotor::pressure(double r, double F) const
{
    const double x = std::pow(r/(r_jet*s_.R), 3.0);
    // int_0^inf (eps + x) exp(-x) 2 pi r dr = 2 pi/3 r0^2 (eps Gamma(2/3) + Gamma(5/3))
    const double I = 2.0*M_PI/3.0*r_jet*r_jet*s_.R*s_.R*(eps_jet*std::tgamma(2.0/3.0) + std::tgamma(5.0/3.0));
    return F/I*(eps_jet + x)*std::exp(-x);
}

double heli_rotor::outwash(double T, double z) const
{
    const double vh = std::sqrt(std::max(T, 0.0)/(2.0*s_.rho*A_));
    const double q = std::clamp((z/s_.R - 0.87)/(1.14 - 0.87), 0.0, 1.0);
    return (2.0 - 0.2*q)*vh;
}

double heli_rotor::dT_dtheta() const
{
    const double Vt = s_.omega*s_.R;
    return s_.rho*A_*Vt*Vt*sigma_*s_.a*0.5*s_.B*s_.B*s_.B/3.0;
}

heli_controls heli_rotor::lagged(double t) const
{
    const double h = std::max(t - t_, 0.0);
    const double ec = std::exp(-h/s_.tau_c), et = std::exp(-h/s_.tau_t);
    heli_controls c;
    c.theta = command.theta + (c_.theta - command.theta)*ec;
    c.fwd = command.fwd + (c_.fwd - command.fwd)*et;
    c.left = command.left + (c_.left - command.left)*et;
    c.yaw = command.yaw + (c_.yaw - command.yaw)*et;
    return c;
}

// 1 on the deck, 0 off it, linear over a tenth of the radius at the edges (the loads stay continuous)
double heli_rotor::deck_part(const Vec3 &d) const
{
    const double w = 0.1*s_.R;
    const double x = 0.5*s_.deck_L - std::fabs(d.dot(da_)), y = 0.5*s_.deck_W - std::fabs(d.dot(db_));
    return std::clamp(0.5 + x/w, 0.0, 1.0)*std::clamp(0.5 + y/w, 0.0, 1.0);
}

double heli_rotor::thrust(double theta, double Vn, double Vt, double v, double kG) const
{
    const double Vtip = s_.omega*s_.R, B = s_.B, mu = Vt/Vtip;
    const double lam = (Vn + kG*v)/Vtip;
    return s_.rho*A_*Vtip*Vtip*sigma_*s_.a*0.5
           *(theta*(B*B*B/3.0 + 0.5*B*mu*mu) + s_.twist*0.25*(B*B*B*B - B*B*B) - 0.5*lam*B*B);
}

void heli_rotor::inflow(double theta, double Vn, double Vt, double G0, double h, double &v, double &T, double &kG) const
{
    // residual in v: (v - v_n) m_a/h - T(v) + 2 rho A v sqrt(Vt^2 + (Vn + v)^2) = 0; monotonic in v >= 0 but for the
    // small Vn < 0 of a descent: bracketed Newton
    const double ma = h > 0.0 ? 8.0/3.0*s_.rho*s_.R*s_.R*s_.R/h : 0.0;
    auto kg = [&](double x)
    {
        const double q = Vt/std::max(x, 0.1);
        return 1.0/(1.0 + G0/(1.0 + q*q));
    };
    auto res = [&](double x) {return ma*(x - vi_) - thrust(theta, Vn, Vt, x, kg(x)) + 2.0*s_.rho*A_*x*std::sqrt(Vt*Vt + (Vn + x)*(Vn + x));};
    if(h == 0.0)
        v = vi_;
    else
    {
        double lo = 0.0, hi = std::max(2.0*vi_, 10.0);
        while(res(hi) < 0.0 && hi < 1.0e4) hi *= 2.0;
        if(res(lo) >= 0.0)
            v = 0.0;                        // no thrust upwards: the air is not drawn through
        else
        {
            v = std::clamp(vi_, lo, hi);
            for(int it=0; it<100; ++it)
            {
                const double r = res(v);
                if(r > 0.0) hi = v; else lo = v;
                const double e = 1.0e-6*(1.0 + v);
                const double d = (res(v + e) - res(v - e))/(2.0*e);
                double vn = d > 0.0 ? v - r/d : 0.5*(lo + hi);
                if(!(vn > lo) || !(vn < hi)) vn = 0.5*(lo + hi);
                const bool done = std::fabs(vn - v) < 1.0e-13*(1.0 + v);
                v = vn;
                if(done) break;
            }
        }
    }
    kG = kg(v);
    T = thrust(theta, Vn, Vt, v, kG);
}

// everything but the induced velocity; G0: G without the wind
void heli_rotor::geometry(const model &m, double t, result &q, double &G0) const
{
    const rigid_body &b = m.body(s_.body);
    const heli_controls c = lagged(t);
    const Vec3 ph = b.point(sh_);
    if(s_.wake)
    {
        const Vec3 n0 = b.R*(ax_ + c.fwd*fw_ + c.left*lf_).normalized(), f0 = b.R*fw_, l0 = b.R*lf_;
        const int nw = 12;
        double wf = 0.0, wl = 0.0, rr = 0.0;
        for(double r : qd_)
            for(int k=0; k<nw; ++k)
            {
                const double psi = 2.0*M_PI*(k + 0.5)/nw, x = r*s_.R*std::cos(psi), y = r*s_.R*std::sin(psi);
                const Vec3 u = s_.wake->velocity(m, ph + x*f0 + y*l0, t);
                q.uw += u;
                wf += u.dot(n0)*x; wl += u.dot(n0)*y;
                rr += x*x;
            }
        q.uw /= double(qd_.size()*nw);
        q.tf = wl/rr/s_.omega;
        q.tl = -wf/rr/s_.omega;
    }
    q.tn = b.R*(ax_ + (c.fwd + q.tf)*fw_ + (c.left + q.tl)*lf_).normalized();
    Vec3 V = b.point_velocity(sh_) - q.uw;
    if(wind_) V -= wind_->velocity(ph, t);
    q.f = 0.0; q.z = 0.0;
    q.pj = ph;
    G0 = 0.0;
    if(s_.deck)
    {
        const rigid_body &d = m.body(s_.deck_body);
        const Vec3 n = d.R*dn_;
        const Vec3 hd = d.to_body(ph) - dp_;        // hub from the deck's centre
        q.z = hd.dot(dn_);
        if(q.z > 0.0)
        {
            for(double r : qd_)
                for(int k=0; k<n_psi; ++k)
                {
                    const double psi = 2.0*M_PI*(k + 0.5)/n_psi;
                    q.f += deck_part(hd + r*s_.R*(std::cos(psi)*da_ + std::sin(psi)*db_));
                }
            q.f /= double(qd_.size()*n_psi);
            const double zz = std::max(q.z, 0.3*s_.R);
            G0 = q.f*std::max(0.0, 0.0379*4.0*s_.R*s_.R/(zz*zz) - 0.0074);
            const double w = d.point_velocity(d.to_body(ph - q.z*n)).dot(n);
            V -= q.f*w*(1.0 - q.z/std::sqrt(q.z*q.z + s_.deck_L*s_.deck_W/M_PI))*n;
        }
    }
    q.Vn = V.dot(q.tn);
    q.Vt = (V - q.Vn*q.tn).norm();
    // where the wake meets the deck
    if(s_.deck && q.z > 0.0)
    {
        const rigid_body &d = m.body(s_.deck_body);
        const Vec3 n = d.R*dn_;
        const Vec3 u = -1.5*std::max(vi_, 1.0)*q.tn - (V - q.Vn*q.tn);
        const double un = -u.dot(n);
        // a wake blown along the deck: at most 45 degrees
        const Vec3 ut = u + un*n;
        const double sl = ut.norm()/std::max(un, 1.0e-6), lim = std::min(1.0, 1.0/std::max(sl, 1.0e-12));
        q.pj = ph - q.z*n + (un > 0.0 ? Vec3(ut*(q.z*lim/un)) : Vec3::Zero());
    }
}

heli_rotor::result heli_rotor::state(const model &m, double t) const
{
    result q;
    double G0;
    geometry(m, t, q, G0);
    const heli_controls c = lagged(t);
    const double h = std::max(t - t_, 0.0);
    inflow(c.theta, q.Vn, q.Vt, G0, h, q.vi, q.T, q.kG);
    const double Vtip = s_.omega*s_.R, mu = q.Vt/Vtip;
    q.P = 1.15*q.T*q.kG*q.vi + q.T*q.Vn + s_.rho*A_*Vtip*Vtip*Vtip*sigma_*s_.cd0/8.0*(1.0 + 4.6*mu*mu);
    q.Fj = (Fj_ + h/tau_j_*std::max(q.T, 0.0))/(1.0 + h/tau_j_);
    return q;
}

void heli_rotor::eval(const model &m, double t, VecX &f) const
{
    const result q = state(m, t);
    const heli_controls c = lagged(t);
    const rigid_body &b = m.body(s_.body);
    const Vec3 ph = b.point(sh_);
    m.add_force(f, s_.body, ph, q.T*q.tn);
    m.add_moment(f, s_.body, s_.hub_k*(b.R*((c.fwd + q.tf)*lf_ - (c.left + q.tl)*fw_)) + c.yaw*(b.R*ax_));
    if(s_.fe > 0.0)
    {
        Vec3 V = -b.v;
        if(wind_) V += wind_->velocity(b.x, t);
        if(s_.wake) V += s_.wake->velocity(m, b.x, t);
        m.add_force(f, s_.body, b.x, 0.5*s_.rho*s_.fe*V.norm()*V);
    }
    if(s_.deck && q.z > 0.0 && q.Fj > 0.0)
    {
        const rigid_body &d = m.body(s_.deck_body);
        Vec3 pc;
        const double on = on_deck(m, q, pc);
        if(on > 0.0)
            m.add_force(f, s_.deck_body, d.point(dp_ + pc), -on*q.Fj*(d.R*dn_));
    }
}

double heli_rotor::on_deck(const model &m, const result &q, Vec3 &pc) const
{
    pc = m.body(s_.deck_body).to_body(q.pj) - dp_;
    if(!(q.z > 0.0))
        return 0.0;
    double on = 0.0;
    Vec3 c = Vec3::Zero();
    for(size_t i=0; i<qr_.size(); ++i)
        for(int k=0; k<n_psi; ++k)
        {
            const double psi = 2.0*M_PI*(k + 0.5)/n_psi;
            const Vec3 p = pc + qr_[i]*s_.R*(std::cos(psi)*da_ + std::sin(psi)*db_);
            const double w = qw_[i]/n_psi*deck_part(p);
            on += w;
            c += w*p;
        }
    if(on > 0.0)
        pc = c/on;
    return on;
}

double heli_rotor::trim(const model &m, double t, double T) const
{
    result q;
    double G0;
    geometry(m, t, q, G0);
    double lo = -0.2, hi = 0.8;
    for(int it=0; it<80; ++it)
    {
        const double th = 0.5*(lo + hi);
        double v, Tt, kG;
        inflow(th, q.Vn, q.Vt, G0, -1.0, v, Tt, kG);
        if(Tt < T) lo = th; else hi = th;
    }
    return 0.5*(lo + hi);
}

void heli_rotor::set_steady(const model &m, double t, double theta)
{
    c_.theta = command.theta = theta;
    t_ = t;
    result q;
    double G0, v, T, kG;
    geometry(m, t, q, G0);
    inflow(theta, q.Vn, q.Vt, G0, -1.0, v, T, kG);
    vi_ = v;
    Fj_ = std::max(T, 0.0);
    tau_j_ = std::clamp(q.z/(1.5*std::max(vi_, 0.1)), 0.05, 2.0);
}

void heli_rotor::initialize(const model &m, double t0)
{
    mass_ = s_.mass > 0.0 ? s_.mass : m.body(s_.body).mass;
    t_ = t0;
    set_steady(m, t0, trim(m, t0, mass_*m.gravity.norm()));
}

void heli_rotor::commit(const model &m, double t, double)
{
    const result q = state(m, t);
    const heli_controls c = lagged(t);
    vi_ = q.vi;
    Fj_ = q.Fj;
    c_ = c;
    t_ = t;
    tau_j_ = std::clamp(q.z/(1.5*std::max(vi_, 0.1)), 0.05, 2.0);
    if(!told_ && q.T > 0.3*mass_*m.gravity.norm() && q.Vn < -0.25*q.vi)
    {
        told_ = true;
        (*m.msg) << "CORAL: heli_rotor " << name_ << ": sinks at " << -q.Vn << " m/s, more than a quarter of its induced velocity, at t = " << t
                 << " s: close to the vortex ring state, which is not modelled" << std::endl;
    }
}

void heli_rotor::channel_names(std::vector<std::string> &c) const
{
    for(const char *k : {"_T", "_vi", "_kG", "_P", "_theta", "_fwd", "_left"})
        c.push_back(name_ + k);
    if(s_.deck)
        for(const char *k : {"_z", "_over_deck", "_jet", "_on_deck", "_jet_x", "_jet_y", "_outwash"})
            c.push_back(name_ + k);
    if(s_.wake)
        for(const char *k : {"_wake_ahead", "_wake_left", "_wake_up", "_wake_tilt_fwd", "_wake_tilt_left"})
            c.push_back(name_ + k);
}

void heli_rotor::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const result q = state(m, t);
    const heli_controls c = lagged(t);
    for(double x : {q.T, q.vi, q.kG, q.P, c.theta*180.0/M_PI, c.fwd*180.0/M_PI, c.left*180.0/M_PI})
        v.push_back(x);
    if(s_.deck)
    {
        // the jet on the deck: force, and its centre from the deck's centre along the deck and across it
        Vec3 jd;
        const double on = on_deck(m, q, jd);
        for(double x : {q.z, q.f, on*q.Fj, on, jd.dot(da_), jd.dot(db_), outwash(q.Fj, q.z)})
            v.push_back(x);
    }
    if(s_.wake)
    {
        const Vec3 u = m.body(s_.body).R.transpose()*q.uw;
        for(double x : {u.dot(fw_), u.dot(lf_), u.dot(ax_), q.tf*180.0/M_PI, q.tl*180.0/M_PI})
            v.push_back(x);
    }
}

void heli_rotor::save_state(std::vector<double> &v) const
{
    state_out o{v};
    for(const heli_controls *c : {&command, &c_}) {o.d(c->theta); o.d(c->fwd); o.d(c->left); o.d(c->yaw);}
    o.d(t_); o.d(vi_); o.d(Fj_); o.d(tau_j_); o.d(mass_); o.b(told_);
}

bool heli_rotor::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    for(heli_controls *c : {&command, &c_}) {in.d(c->theta); in.d(c->fwd); in.d(c->left); in.d(c->yaw);}
    in.d(t_); in.d(vi_); in.d(Fj_); in.d(tau_j_); in.d(mass_); in.b(told_);
    k = in.k;
    return in.ok;
}

}
