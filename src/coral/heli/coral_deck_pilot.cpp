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

#include"coral/heli/coral_deck_pilot.h"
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
    double wrap(double a) {return std::remainder(a, 2.0*M_PI);}
    Vec3 bound(const Vec3 &v, double lim) {const double n = v.norm(); return n > lim ? Vec3(v*(lim/n)) : v;}
}

deck_pilot::deck_pilot(const model &m, heli_rotor &r, const std::vector<const contact_load*> &w, const deck_pilot_settings &p,
                       const std::string &name)
    : name_(name), rotor_(&r), wheels_(w), p_(p)
{
    auto fail = [&](const std::string &why) {throw std::runtime_error("coral::deck_pilot " + name_ + ": " + why);};
    const heli_rotor_settings &s = r.settings();
    if(!s.deck) fail("the rotor needs a deck");
    if(w.empty()) fail("wheels <contact> ...: at least one");
    if(!(p_.sink > 0.0) || !(p_.hover > 0.0) || p_.T < 0.0 || p_.quiet < 0.0 || !(p_.dump > 0.0) || !(p_.w_z > 0.0) || !(p_.w_h > 0.0))
        fail("hover, sink, dump and the bandwidths must be positive");
    heli_ = s.body;
    ship_ = s.deck_body;
    const rigid_body &b = m.body(heli_), &d = m.body(ship_);
    sf_ = b.to_body(p_.foot);
    ss_ = d.to_body(p_.spot);
    dn_ = (d.R.transpose()*s.deck_n).normalized();
    da_ = d.R.transpose()*s.deck_along;
    da_ = (da_ - da_.dot(dn_)*dn_).normalized();
    ax_ = (b.R.transpose()*s.axis).normalized();
    fw_ = b.R.transpose()*s.forward;
    fw_ = (fw_ - fw_.dot(ax_)*ax_).normalized();
}

void deck_pilot::over_spot(const model &m, double &h, double &hd, double &x, double &y) const
{
    const rigid_body &b = m.body(heli_), &d = m.body(ship_);
    const Vec3 pf = b.point(sf_), q = d.to_body(pf);
    const Vec3 r = q - ss_;
    h = r.dot(dn_);
    x = r.dot(da_);
    y = r.dot(dn_.cross(da_));
    hd = (b.point_velocity(sf_) - d.point_velocity(q)).dot(d.R*dn_);
}

void deck_pilot::deck_angles(const model &m, double &roll, double &pitch) const
{
    // roll positive to starboard down, pitch positive bow down, of the deck's directions against the horizontal
    const rigid_body &d = m.body(ship_);
    roll = std::asin(std::clamp((d.R*dn_.cross(da_))(2), -1.0, 1.0));
    pitch = -std::asin(std::clamp((d.R*da_)(2), -1.0, 1.0));
}

double deck_pilot::wheel_load(const model &m) const
{
    double N = 0.0;
    for(const contact_load *w : wheels_)
        N += w->normal_force(m);
    return N;
}

double deck_pilot::heading(const model &m) const
{
    const Vec3 a = m.body(ship_).R*da_;
    return std::atan2(a(1), a(0));
}

void deck_pilot::initialize(const model &m, double t0)
{
    const rigid_body &b = m.body(heli_), &d = m.body(ship_);
    const heli_rotor_settings &s = rotor_->settings();
    // the collective that holds the weight, and the acceleration per collective with the inflow in its new balance
    theta0_ = rotor_->controls().theta;
    const double A = M_PI*s.R*s.R, Vt = s.omega*s.R, W = rotor_->mass()*m.gravity.norm();
    const double vh = std::sqrt(W/(2.0*s.rho*A)), sigma = s.blades*s.chord/(M_PI*s.R);
    const double Tv = s.rho*A*Vt*sigma*s.a*0.25*s.B*s.B;
    gain_ = rotor_->mass()*(1.0 + Tv/(4.0*s.rho*A*vh))/rotor_->dT_dtheta();
    const Vec3 ps = d.point(ss_), r = b.point(sf_) - ps;
    const double psi = heading(m);
    zm_ = ps(2);
    zr_ = r(2);
    off0_ = Vec3(r(0)*std::cos(psi) + r(1)*std::sin(psi), -r(0)*std::sin(psi) + r(1)*std::cos(psi), r(2));
    xr_ = Vec3(ps(0), ps(1), 0.0);
    ur_.setZero();
    psi_ = psi;
    psid_ = 0.0;
    const Vec3 f = b.R*fw_;
    psi_off_ = wrap(std::atan2(f(1), f(0)) - psi);
    if(rotor_->blades())
    {
        // the bank and the pitch that hold the helicopter in this wind (the pull of the blades to one side, the drag): the pilot knows them
        // from the start; tilt c of the disc against the moment, u of the fuselage so that no force is left
        VecX q = VecX::Zero(m.ndof());
        rotor_->eval(m, t0, q);
        const Vec3 k = b.R*ax_, l = k.cross(f), F = q.segment<3>(6*heli_), M = b.R*q.segment<3>(6*heli_ + 3);
        const double wh = p_.w_h;
        const Vec3 c = k.cross(M)/(W*rotor_->hub_height() + s.hub_k);
        trim_f_ = c.dot(f);
        trim_l_ = c.dot(l);
        Vec3 u = -c - F/W;
        u(2) = 0.0;
        ih_ = bound(u*m.gravity.norm()/(0.15*wh*wh*wh), 20.0);
    }
    phase_ = 0;
    if(p_.T <= 0.0 && std::hypot(off0_(0), off0_(1)) < 1.0e-6 && std::fabs(off0_(2) - p_.hover) < 1.0e-6)
        phase_ = 1;
    t_bad_ = t0;
}

void deck_pilot::commit(const model &m, double t, double dt)
{
    const rigid_body &b = m.body(heli_), &d = m.body(ship_);
    const double g = m.gravity.norm(), mg = rotor_->mass()*g;
    const Vec3 ps = d.point(ss_), vs = d.point_velocity(ss_);

    // the mean deck: height, place, heading
    zm_ += (ps(2) - zm_)*(1.0 - std::exp(-dt/10.0));
    const double wf = 0.5;
    const Vec3 e2 = Vec3(ps(0), ps(1), 0.0) - xr_;
    ur_ += dt*(wf*wf*e2 - 2.0*wf*ur_);
    xr_ += dt*ur_;
    psid_ += dt*(wf*wf*wrap(heading(m) - psi_) - 2.0*wf*psid_);
    psi_ += dt*psid_;

    double roll, pitch, h, hd, x, y;
    deck_angles(m, roll, pitch);
    over_spot(m, h, hd, x, y);
    if((p_.roll >= 0.0 && std::fabs(roll) > p_.roll) || (p_.pitch >= 0.0 && std::fabs(pitch) > p_.pitch)
       || (p_.speed >= 0.0 && std::fabs(vs(2)) > p_.speed))
        t_bad_ = t;

    const double N = wheel_load(m);
    N_max_ = std::max(N_max_, N);
    if(N > 0.0 && t_touch_ < 0.0)
    {
        t_touch_ = t;
        v_touch_ = -hd;
        (*m.msg) << "CORAL: " << name_ << ": touch-down at t = " << t << " s with " << -hd << " m/s towards the deck, " << x << " m ahead of and "
                 << y << " m to port of the spot, deck roll " << roll*180.0/M_PI << " deg, pitch " << pitch*180.0/M_PI << " deg, speed of the spot "
                 << vs(2) << " m/s" << std::endl;
    }
    if(phase_ < 3 && N > 0.05*mg)
        phase_ = 3;

    heli_controls &c = rotor_->command;
    if(phase_ == 3)
    {
        const double step = (theta0_ - p_.flat)*dt/p_.dump;
        c.theta = std::max(p_.flat, c.theta - step);
        c.fwd = c.left = c.yaw = 0.0;
        if(rotor_->blades() && theta0_ > p_.flat)
        {
            // the pull to one side goes with the thrust, and so the trim of the stick against it
            const double w = std::clamp((c.theta - p_.flat)/(theta0_ - p_.flat), 0.0, 1.0);
            c.fwd = w*trim_f_;
            c.left = w*trim_l_;
        }
        if(p_.level)
        {
            // the shaft along the deck's normal, turning with the deck; the inertia is that about the wheels
            if(N < 0.8*mg || std::any_of(wheels_.begin(), wheels_.end(), [&](const contact_load *q) {return !(q->normal_force(m) > 0.0);})) t_carry_ = t;
            const heli_rotor_settings &s = rotor_->settings();
            const Vec3 k = b.R*ax_, n = d.R*dn_, fg = b.R*fw_, lg = k.cross(fg), kd = (b.omega_global() - d.omega_global()).cross(k);
            const Vec3 fb = b.R.transpose()*fg, lb = b.R.transpose()*lg, r = b.x - b.point(sf_);
            const double wa = 2.5, stiff = std::max(rotor_->state(m, t).T, 0.0)*rotor_->hub_height() + s.hub_k;
            const double I = b.mass*r.squaredNorm();
            const Vec3 al = wa*wa*(n - k) - 1.6*wa*kd;
            const bool on = t - t_carry_ < 1.0 || c.theta > p_.flat;
            const double e = 1.0 - std::exp(-dt/0.2);
            lev_f_ += e*((on ? std::clamp((lb.dot(b.inertia*lb) + I)*al.dot(fg)/stiff, -0.14, 0.14) : 0.0) - lev_f_);
            lev_l_ += e*((on ? std::clamp((fb.dot(b.inertia*fb) + I)*al.dot(lg)/stiff, -0.14, 0.14) : 0.0) - lev_l_);
            c.fwd = std::clamp(c.fwd + lev_f_, -0.14, 0.14);
            c.left = std::clamp(c.left + lev_l_, -0.14, 0.14);
        }
        if(!told_)
        {
            if(std::fabs(hd) > 0.05 || N < 0.7*mg) t_rest_ = t;
            if(t - t_rest_ > 2.0)
            {
                told_ = true;
                (*m.msg) << "CORAL: " << name_ << ": at rest on the deck, largest load of the wheels " << N_max_ << " N, "
                         << N_max_/mg << " times the weight" << std::endl;
            }
        }
        return;
    }

    // the reference: over the spot, height above the mean deck
    double sh = 1.0, shd = 0.0;                 // the approach, 0 to 1
    if(phase_ == 0)
    {
        const double q = p_.T > 0.0 ? std::clamp((t - p_.t0)/p_.T, 0.0, 1.0) : (t >= p_.t0 ? 1.0 : 0.0);
        sh = q*q*q*(10.0 - 15.0*q + 6.0*q*q);
        shd = p_.T > 0.0 ? 30.0*q*q*(1.0 - q)*(1.0 - q)/p_.T : 0.0;
        zr_ = off0_(2) + sh*(p_.hover - off0_(2));
        vr_ = shd*(p_.hover - off0_(2));
        if(q >= 1.0) phase_ = 1;
    }
    else if(phase_ == 1)
    {
        zr_ = p_.hover;
        vr_ = 0.0;
        if(t >= p_.go && t - t_bad_ >= p_.quiet) phase_ = 2;
    }
    if(phase_ == 2)
    {
        vr_ += (-p_.sink - vr_)*(1.0 - std::exp(-dt/0.5));
        zr_ += vr_*dt;
    }
    const double cp = std::cos(psi_), sp = std::sin(psi_);
    const Vec3 off((1.0 - sh)*off0_(0), (1.0 - sh)*off0_(1), 0.0), offd(-shd*off0_(0), -shd*off0_(1), 0.0);
    const Vec3 xt = xr_ + Vec3(off(0)*cp - off(1)*sp, off(0)*sp + off(1)*cp, 0.0);
    const Vec3 ut = ur_ + Vec3(offd(0)*cp - offd(1)*sp, offd(0)*sp + offd(1)*cp, 0.0);

    // height
    const Vec3 pf = b.point(sf_);
    const double ez = zm_ + zr_ - pf(2), ezd = vr_ - b.v(2);
    iz_ = std::clamp(iz_ + ez*dt, -5.0, 5.0);
    const double wz = p_.w_z;
    const double az = std::clamp(wz*wz*ez + 1.6*wz*ezd + 0.2*wz*wz*wz*iz_, -0.3*g, 0.3*g);
    c.theta = std::clamp(theta0_ + gain_*az, p_.flat, theta0_ + 0.12);

    // position -> attitude -> tilt of the tip-path plane
    Vec3 eh = xt - pf, ehd = ut - b.v;
    eh(2) = ehd(2) = 0.0;
    const double wh = p_.w_h;
    ih_ = bound(ih_ + eh*dt, 20.0);
    const Vec3 u = bound((wh*wh*eh + 1.6*wh*ehd + 0.15*wh*wh*wh*ih_)/g, 0.15);
    const heli_rotor_settings &s = rotor_->settings();
    const Vec3 fg = b.R*fw_;
    const Vec3 k = b.R*ax_, w = b.omega_global(), kd = w.cross(k);
    const Vec3 lg = k.cross(fg);
    const double wa = 2.5, stiff = mg*rotor_->hub_height() + s.hub_k;
    const Vec3 al = wa*wa*(u - Vec3(k(0), k(1), 0.0)) - 1.6*wa*Vec3(kd(0), kd(1), 0.0);
    const Vec3 fb = b.R.transpose()*fg, lb = b.R.transpose()*lg;
    const double cf = lb.dot(b.inertia*lb)*al.dot(fg)/stiff, cl = fb.dot(b.inertia*fb)*al.dot(lg)/stiff;
    c.fwd = std::clamp(trim_f_ + cf, -0.14, 0.14);
    c.left = std::clamp(trim_l_ + cl, -0.14, 0.14);
    if(rotor_->blades())
    {
        trim_f_ = std::clamp(trim_f_ + cf*dt/5.0, -0.1, 0.1);
        trim_l_ = std::clamp(trim_l_ + cl*dt/5.0, -0.1, 0.1);
    }

    // heading
    const double ep = wrap(psi_ + psi_off_ - std::atan2(fg(1), fg(0)));
    c.yaw = ax_.dot(b.inertia*ax_)*(ep + 1.8*(psid_ - w(2)));
}

void deck_pilot::channel_names(std::vector<std::string> &c) const
{
    for(const char *k : {"_phase", "_height", "_closing", "_ahead", "_port", "_wheels", "_deck_roll", "_deck_pitch", "_deck_speed", "_quiet"})
        c.push_back(name_ + k);
}

void deck_pilot::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double roll, pitch, h, hd, x, y;
    deck_angles(m, roll, pitch);
    over_spot(m, h, hd, x, y);
    for(double q : {double(phase_), h, -hd, x, y, wheel_load(m), roll*180.0/M_PI, pitch*180.0/M_PI, m.body(ship_).point_velocity(ss_)(2), t - t_bad_})
        v.push_back(q);
}

void deck_pilot::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i(phase_);
    for(double q : {theta0_, gain_, psi_off_, zm_, zr_, vr_, iz_, psi_, psid_, t_bad_, t_touch_, v_touch_, N_max_, t_rest_}) o.d(q);
    for(const Vec3 *q : {&off0_, &xr_, &ur_, &ih_}) for(int i=0; i<3; ++i) o.d((*q)(i));
    o.b(told_);
    if(rotor_->blades()) {o.d(trim_f_); o.d(trim_l_);}
    if(p_.level) {o.d(lev_f_); o.d(lev_l_); o.d(t_carry_);}
}

bool deck_pilot::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.i(phase_);
    for(double *q : {&theta0_, &gain_, &psi_off_, &zm_, &zr_, &vr_, &iz_, &psi_, &psid_, &t_bad_, &t_touch_, &v_touch_, &N_max_, &t_rest_}) in.d(*q);
    for(Vec3 *q : {&off0_, &xr_, &ur_, &ih_}) for(int i=0; i<3; ++i) in.d((*q)(i));
    in.b(told_);
    if(rotor_->blades()) {in.d(trim_f_); in.d(trim_l_);}
    if(p_.level) {in.d(lev_f_); in.d(lev_l_); in.d(t_carry_);}
    k = in.k;
    return in.ok;
}

}
