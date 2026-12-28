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
    if(s_.flap_I > 0.0)
    {
        heli_blade_settings q;
        q.N = s_.blades; q.R = s_.R; q.chord = s_.chord; q.omega = s_.omega; q.twist = s_.twist;
        q.a = s_.a; q.cd0 = s_.cd0; q.B = s_.B; q.rho = s_.rho;
        q.e = s_.flap_e; q.I = s_.flap_I; q.k = s_.flap_k;
        const double l = s_.R - s_.flap_e;
        q.S = s_.flap_S > 0.0 ? s_.flap_S : 1.5*q.I/l;
        q.m = s_.flap_m > 0.0 ? s_.flap_m : 3.0*q.I/(l*l);
        try {blades_ = std::make_shared<heli_blades>(q);}
        catch(const std::exception &x) {fail(x.what());}
        s_.hub_k = blades_->hub_stiffness();
    }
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
    const double ec = std::exp(-h/(blades_ ? s_.tau_s : s_.tau_c)), et = std::exp(-h/s_.tau_t), es = blades_ ? ec : et;
    heli_controls c;
    c.theta = command.theta + (c_.theta - command.theta)*ec;
    c.fwd = command.fwd + (c_.fwd - command.fwd)*es;
    c.left = command.left + (c_.left - command.left)*es;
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
    heli_controls c = lagged(t);
    const Vec3 ph = b.point(sh_);
    if(blades_)
    {
        double co;
        blades_->disc(b_, co, c.fwd, c.left);           // at the end of the last step
    }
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
        if(!blades_)
        {
            q.tf = wl/rr/s_.omega;
            q.tl = -wf/rr/s_.omega;
        }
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
            q.up = q.f*w*(1.0 - q.z/std::sqrt(q.z*q.z + s_.deck_L*s_.deck_W/M_PI))*n;
        }
    }
    q.V = V;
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
    if(blades_)
    {
        const heli_hub k = hub(m, q, G0);
        const heli_blades::air u = air_at(m, q);
        double tc, ts;
        blades_->cyclic(c.fwd, c.left, tc, ts);
        tc += tc0_; ts += ts0_;
        q.b = blades_->advance(b_, t, k, c.theta, tc, ts, u);
        const heli_blade_loads l = blades_->loads(q.b, k, c.theta, tc, ts, u);
        q.F = l.F; q.M = l.M; q.T = l.T; q.kG = l.kG; q.alpha = l.alpha;
        q.vi = std::max(q.b.v0, 0.0);
        q.P = l.Q*s_.omega + 0.15*q.T*q.kG*q.vi;
        double co;
        blades_->disc(q.b, co, q.tf, q.tl);
        q.Fj = (Fj_ + h/tau_j_*std::max(q.T, 0.0))/(1.0 + h/tau_j_);
        return q;
    }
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
    if(blades_)
    {
        m.add_force(f, s_.body, ph, q.F);
        m.add_moment(f, s_.body, q.M + c.yaw*(b.R*ax_));
    }
    else
    {
        m.add_force(f, s_.body, ph, q.T*q.tn);
        m.add_moment(f, s_.body, s_.hub_k*(b.R*((c.fwd + q.tf)*lf_ - (c.left + q.tl)*fw_)) + c.yaw*(b.R*ax_));
    }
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

heli_hub heli_rotor::hub(const model &m, const result &q, double G0) const
{
    const rigid_body &b = m.body(s_.body);
    heli_hub k;
    k.p = b.point(sh_); k.v = b.point_velocity(sh_); k.a = b.point_acceleration(sh_);
    k.w = b.omega_global(); k.wd = b.R*b.wd; k.g = m.gravity;
    k.f = b.R*fw_; k.l = b.R*lf_; k.n = b.R*ax_;
    k.V = q.V;
    k.G0 = G0; k.vG = std::max(b_.v0, 0.0);
    return k;
}

heli_blades::air heli_rotor::air_at(const model &m, const result &q) const
{
    const Vec3 up = q.up;
    return [this, &m, up](const Vec3 &p, double t)
    {
        Vec3 u = up;
        if(wind_) u += wind_->velocity(p, t);
        if(s_.wake) u += s_.wake->velocity(m, p, t);
        return u;
    };
}

double heli_rotor::settle(const model &m, double t, double theta, heli_blade_state &s, double &tc, double &ts) const
{
    result q;
    double G0, T = 0.0;
    geometry(m, t, q, G0);
    const heli_blades::air now = air_at(m, q);
    const heli_blades::air u = [&](const Vec3 &p, double) {return now(p, t);};      // the air of this moment
    heli_hub k = hub(m, q, G0);
    const double turn = 2.0*M_PI/s_.omega;
    for(int it=0; it<6; ++it)
    {
        const double T1 = it ? 6.0*turn : 15.0*turn;
        s.t = 0.0;
        while(s.t < T1 - 1.0e-9) {k.vG = std::max(s.v0, 0.0); s = blades_->advance(s, s.t + 0.05*turn, k, theta, tc, ts, u);}
        double co, a, b, fa = 0.0, fb = 0.0;
        const int n = 40;
        T = 0.0;
        for(int i=0; i<n; ++i)
        {
            k.vG = std::max(s.v0, 0.0);
            s = blades_->advance(s, s.t + turn/n, k, theta, tc, ts, u);
            T += blades_->loads(s, k, theta, tc, ts, u).T/n;
            blades_->disc(s, co, a, b);
            fa += a/n; fb += b/n;
        }
        if(std::hypot(fa, fb) < 1.0e-6) break;
        double dc, ds;
        blades_->cyclic(-fa, -fb, dc, ds);
        tc += dc; ts += ds;
    }
    s.t = t;
    return T;
}

double heli_rotor::trim(const model &m, double t, double T) const
{
    if(blades_)
    {
        heli_rotor one(*this);              // the disc: a first guess
        one.blades_.reset();
        double th = one.trim(m, t, T), tc = 0.0, ts = 0.0, th0 = 0.0, T0 = 0.0;
        heli_blade_state s;
        s.v0 = std::sqrt(std::max(T, 0.0)/(2.0*s_.rho*A_));
        for(int it=0; it<12; ++it)
        {
            const double Tt = settle(m, t, th, s, tc, ts);
            if(std::fabs(Tt - T) < 1.0e-7*std::max(std::fabs(T), 1.0)) break;
            double d = it ? (Tt - T0)/(th - th0) : 0.5*dT_dtheta();
            if(!(d > 0.1*dT_dtheta())) d = 0.5*dT_dtheta();
            th0 = th; T0 = Tt;
            th = std::clamp(th + std::clamp((T - Tt)/d, -0.1, 0.1), -0.2, 0.8);
        }
        return th;
    }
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
    if(blades_)
    {
        heli_blade_state s;
        s.v0 = std::max(vi_, 5.0);
        tc0_ = ts0_ = 0.0;
        settle(m, t, theta, s, tc0_, ts0_);
        b_ = s;
    }
    result q;
    double G0, v, T, kG;
    geometry(m, t, q, G0);
    inflow(theta, q.Vn, q.Vt, G0, -1.0, v, T, kG);
    if(blades_)
    {
        const result b = state(m, t);
        v = b.vi; T = b.T;
    }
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
    if(blades_) b_ = q.b;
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
    if(blades_)
        for(const char *k : {"_coning", "_disc_fwd", "_disc_left", "_blade1", "_M_right", "_M_down", "_alpha"})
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
        const double w = blades_ ? 0.0 : 180.0/M_PI;
        for(double x : {u.dot(fw_), u.dot(lf_), u.dot(ax_), q.tf*w, q.tl*w})
            v.push_back(x);
    }
    if(blades_)
    {
        const Vec3 M = m.body(s_.body).R.transpose()*q.M;
        double co, a, b;
        blades_->disc(q.b, co, a, b);
        const double d = 180.0/M_PI;
        for(double x : {co*d, a*d, b*d, q.b.b[0]*d, M.dot(fw_), M.dot(lf_), q.alpha*d})
            v.push_back(x);
    }
}

void heli_rotor::save_state(std::vector<double> &v) const
{
    state_out o{v};
    for(const heli_controls *c : {&command, &c_}) {o.d(c->theta); o.d(c->fwd); o.d(c->left); o.d(c->yaw);}
    o.d(t_); o.d(vi_); o.d(Fj_); o.d(tau_j_); o.d(mass_); o.b(told_);
    if(blades_)
    {
        for(int j=0; j<s_.blades; ++j) {o.d(b_.b[j]); o.d(b_.bd[j]);}
        o.d(b_.t); o.d(b_.psi); o.d(b_.v0); o.d(b_.vf); o.d(b_.vl); o.d(tc0_); o.d(ts0_);
    }
}

bool heli_rotor::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    for(heli_controls *c : {&command, &c_}) {in.d(c->theta); in.d(c->fwd); in.d(c->left); in.d(c->yaw);}
    in.d(t_); in.d(vi_); in.d(Fj_); in.d(tau_j_); in.d(mass_); in.b(told_);
    if(blades_)
    {
        for(int j=0; j<s_.blades; ++j) {in.d(b_.b[j]); in.d(b_.bd[j]);}
        in.d(b_.t); in.d(b_.psi); in.d(b_.v0); in.d(b_.vf); in.d(b_.vl); in.d(tc0_); in.d(ts0_);
    }
    k = in.k;
    return in.ok;
}

}
