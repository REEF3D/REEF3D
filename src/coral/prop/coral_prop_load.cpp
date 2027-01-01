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
Author: Ahmet Soydan
--------------------------------------------------------------------*/

#include"coral/prop/coral_prop_load.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<stdexcept>

namespace coral
{

prop_load::prop_load(const model &m, const prop_geometry &g, const prop_load_settings &s, const std::string &name) : name_(name), s_(s)
{
    auto fail = [&](const std::string &why) {throw std::runtime_error("propeller " + name_ + ": " + why);};
    if(!(s_.n > 0.0)) fail("the revolutions must be positive");
    if(!(s_.downstream.norm() > 1e-9)) fail("downstream must not be zero");
    if(s_.thrust_deduction < 0.0 || s_.thrust_deduction >= 1.0) fail("thrust_deduction between 0 and 1");
    down_ = s_.downstream.normalized();
    Vec3 up = Vec3::UnitZ() - Vec3::UnitZ().dot(down_)*down_;
    if(!(up.norm() > 0.1)) fail("the shaft must not be vertical");
    up.normalize();
    Mat3 A;
    A.col(0) = down_;
    A.col(1) = up.cross(down_);
    A.col(2) = up;
    const rigid_body &b = m.body(s_.body);
    A_ = b.R.transpose()*A;
    sh_ = b.to_body(s_.hub);
    R_ = g.tip_radius();
    dir_ = g.right ? 1.0 : -1.0;
    S_ = Vec3(1.0, dir_, 1.0).asDiagonal();
    if(s_.flow.vapour) s_.flow.vapour->gravity = S_*(A.transpose()*m.gravity);
    gravity_ = m.gravity;
    p_ = std::make_shared<propeller>(g, s_.flow, true);
    if(s_.wake) wm_ = s_.wake->mean(g.root_radius()/R_, 1.0);
}

double prop_load::advance() const {return (A_.col(0)).dot(now_.R.transpose()*(water() - now_.v - now_.R*now_.w.cross(sh_)));}

// the motion between two states of the body, q from 0 to 1
prop_load::pose prop_load::between(const pose &a, const pose &b, double dt, double q)
{
    const double h10 = q*(1.0 - q)*(1.0 - q), h01 = q*q*(3.0 - 2.0*q), h11 = -q*q*(1.0 - q);
    const double d10 = (1.0 - q)*(1.0 - 3.0*q), d01 = 6.0*q*(1.0 - q), d11 = q*(3.0*q - 2.0);
    const Vec3 dx = b.x - a.x, psi = log_so3(a.R.transpose()*b.R);
    pose p;
    p.x = a.x + h10*dt*a.v + h01*dx + h11*dt*b.v;
    p.v = d10*a.v + d01/dt*dx + d11*b.v;
    p.R = a.R*exp_so3(h10*dt*a.w + h01*psi + h11*dt*b.w);
    p.w = d10*a.w + d01/dt*psi + d11*b.w;
    return p;
}

Vec3 prop_load::water_at(const Vec3 &X) const
{
    const Mat3 A = now_.R*A_*S_;
    Vec3 u = A.transpose()*(water() - now_.v - now_.R*now_.w.cross(sh_ + A_*(S_*X)));
    if(outside) u += A.transpose()*outside(now_.x + now_.R*(sh_ + A_*(S_*X)));
    if(s_.sea && (s_.sea->waves || s_.sea->own) && k_ > 0)
    {
        Vec3 w;
        double p;
        wave(there(X), w, p);
        u += A.transpose()*w;
    }
    if(!s_.wake) return u;
    // a left-handed propeller is computed as its mirror image
    u += advance()*(S_*s_.wake->at(S_*X, R_) - Vec3::UnitX());
    return u;
}

void prop_load::wave(const Vec3 &x, Vec3 &u, double &p) const
{
    u.setZero();
    p = 0.0;
    if(!s_.sea || (!s_.sea->waves && !s_.sea->own)) return;
    // the waves are in the water, which may move
    if(s_.sea->waves) s_.sea->waves(x - water()*time(), time(), u, p);
    if(s_.sea->own)
    {
        Vec3 v;
        double q;
        s_.sea->own->at(x, v, q);
        u += v;
        p += q;
    }
    const double q = std::min(1.0, (double)k_/s_.flow.steps), g = q*q*q*(10.0 + q*(6.0*q - 15.0));
    u *= g;
    p *= g;
}

double prop_load::static_pressure(const Vec3 &X) const
{
    const Vec3 x = there(X);
    Vec3 u;
    double p;
    wave(x, u, p);
    return gravity_.dot(x - hub0_) + p;
}

void prop_load::look_at_surface()
{
    if(!s_.sea) return;
    const Vec3 x = there(Vec3::Zero()), y = x - water()*time();
    immersion_ = ((s_.sea->surface ? s_.sea->surface(y(0), y(1), time()) : 0.0) - x(2))/R_;
    if(immersion_ >= s_.sea->immersion) return;
    char l[300];
    std::snprintf(l, sizeof(l), ": too close to the surface at t = %.6g s: its centre is %.3f radii deep, less than the %g of 'immersion'. Air drawn in and a propeller that leaves the "
                  "water are not modelled", time(), immersion_, s_.sea->immersion);
    throw std::runtime_error("propeller " + name_ + l);
}

void prop_load::make_turbulence()
{
    if(!s_.turbulence) return;
    const prop_geometry &g = p_->geometry();
    const prop_settings &f = s_.flow;
    // the widest strip, the longest panel
    const double U = std::hypot(speed_, 0.7*2.0*M_PI*s_.n*R_), dr = 0.5*M_PI*(R_ - g.root_radius())/f.ns, dx = 0.5*M_PI*g.section(0.7*R_).chord/f.nc;
    top_ = std::min(0.1*f.steps*s_.n, U/std::max(2.0*dr, 3.0*dx));
    turb_ = std::make_shared<prop_turbulence>(s_.turbulence->w, s_.turbulence->length, 0.5*U/top_, s_.turbulence->waves, s_.turbulence->seed);
    p_->set_gust([this](const Vec3 &X)
    {
        const double x = std::min(1.0, (double)k_/s_.flow.steps);
        return Vec3(x*x*x*(10.0 + x*(6.0*x - 15.0))*turb_->at(X - Vec3(drift_, 0.0, 0.0)));
    });
}

void prop_load::initialize(const model &m, double t0)
{
    t0_ = t0;
    k_ = unsolved_ = 0;
    old_ = now_ = of(m.body(s_.body));
    const double J = wm_*advance()/(s_.n*p_->geometry().D);
    if(!(J > 0.05)) throw std::runtime_error("propeller " + name_ + ": the water must come along the shaft from ahead at the start (J " + std::to_string(J)
                                             + "): give the body a velocity or the propeller a speed");
    drift_ = 0.0;
    speed0_ = speed_ = wm_*advance();
    hub0_ = there(Vec3::Zero());
    look_at_surface();
    if(s_.sea && s_.sea->own) s_.sea->own->move(time(), now_.x, now_.R, now_.v, now_.w);
    if(s_.sea) p_->set_static([this](const Vec3 &X) {return static_pressure(X);});
    make_turbulence();
    p_->start([this](const Vec3 &X) {return water_at(X);}, s_.n);
    f_ = p_->blades();
    blade_ = -p_->blade(0).F(0);
    for(surrounding &a : around_)
    {
        a.s = std::make_shared<prop_permeable>(*p_, a.set);
        a.s->start(*p_);
    }
}

std::vector<prop_surface> prop_load::global(const std::vector<prop_surface> &x) const
{
    std::vector<prop_surface> s = x;
    const Mat3 A = A_*S_;
    for(prop_surface &q : s)
    {
        const Vec3 y = sh_ + A*q.y, v = now_.v + now_.R*now_.w.cross(y);
        q.v = v + now_.R*(A*q.v);
        q.u = v + now_.R*(A*q.u);
        q.n = now_.R*(A*q.n);
        q.y = now_.x + now_.R*y;
    }
    return s;
}

std::vector<prop_volume> prop_load::cavities() const
{
    std::vector<prop_volume> s = p_->cavities();
    for(prop_volume &q : s) {q.y = now_.x + now_.R*(sh_ + A_*(S_*q.y)); q.F = now_.R*(A_*(S_*q.F));}
    return s;
}

std::vector<prop_strip> prop_load::strips(bool layers, double trip) const
{
    std::vector<prop_strip> s = p_->strips(layers, trip);
    const Mat3 A = A_*S_;
    for(prop_strip &q : s)
    {
        const Vec3 y = sh_ + A*q.y;
        q.v = now_.v + now_.R*(now_.w.cross(y) + A*q.v);
        q.W = now_.R*(A*q.W);
        q.e = now_.R*(A*q.e);
        q.s = now_.R*(A*q.s);
        q.y = now_.x + now_.R*y;
    }
    return s;
}

void prop_load::commit(const model &m, double t, double dt)
{
    const pose end = of(m.body(s_.body));
    const double h = this->dt();
    prop_load_sum sum;
    int n = 0;
    while(time() + h <= t + 1e-6*h)
    {
        ++k_;
        const double q = dt > 0.0 ? std::min(1.0, std::max(0.0, 1.0 - (t - time())/dt)) : 1.0;
        now_ = dt > 0.0 ? between(old_, end, dt, q) : end;
        const double before = speed_;
        speed_ = wm_*advance();
        drift_ += 0.5*h*(before + speed_);
        look_at_surface();
        if(s_.sea && s_.sea->own) s_.sea->own->move(time(), now_.x, now_.R, now_.v, now_.w);
        p_->step();
        if(const prop_vapour *c = p_->vapour(); c && !c->converged())
        {
            ++unsolved_;
            if(!(c->residual() < 0.05))
                throw std::runtime_error("propeller " + name_ + ": no solution for the cavity at t = " + std::to_string(time()) + " s: other panels or steps may help");
        }
        const prop_load_sum f = p_->blades();
        sum.F += f.F; sum.M += f.M; sum.Ff += f.Ff; sum.Mf += f.Mf;
        blade_ = -p_->blade(0).F(0);
        ++n;
        if(listener) listener(time(), global(p_->surface()));
        for(const auto &a : after) a();
        for(size_t i = 0; i < around_.size(); ++i)
            if(around_[i].s->step(*p_) && permeable_listener) permeable_listener((int)i, time(), global(around_[i].s->surface(*p_)));
    }
    if(n) {f_.F = sum.F/n; f_.M = sum.M/n; f_.Ff = sum.Ff/n; f_.Mf = sum.Mf/n;}
    old_ = end;
}

void prop_load::eval(const model &m, double, VecX &f) const
{
    if(s_.body < 0) return;
    const rigid_body &b = m.body(s_.body);
    // moments change their sign under the mirror
    Vec3 F = S_*f_.F, M = dir_*(S_*f_.M);
    F(0) *= 1.0 - s_.thrust_deduction;
    m.add_force(f, s_.body, b.point(sh_), b.R*(A_*F));
    m.add_moment(f, s_.body, b.R*(A_*M));
}

void prop_load::channel_names(std::vector<std::string> &n) const
{
    for(const char *q : {"_thrust", "_torque", "_KT", "_KQ", "_J", "_side", "_up", "_blade1", "_flux"}) n.push_back(name_ + q);
    if(p_->cavitates()) for(const char *q : {"_cavity", "_cavity_rate"}) n.push_back(name_ + q);
    if(s_.flow.vapour) for(const char *q : {"_cavity_area", "_cavity_unsolved"}) n.push_back(name_ + q);
    if(p_->cavitates()) n.push_back(name_ + "_cavity_swept");
    if(s_.sea) for(const char *q : {"_immersion", "_static"}) n.push_back(name_ + q);
}

void prop_load::channel_values(const model&, double, std::vector<double> &v) const
{
    const double D = p_->geometry().D, q = s_.flow.rho*s_.n*s_.n*std::pow(D, 4);
    const Vec3 F = S_*f_.F;
    v.push_back(-f_.F(0));
    v.push_back(f_.M(0));
    v.push_back(-f_.F(0)/q);
    v.push_back(f_.M(0)/(q*D));
    Vec3 w;
    double pw;
    wave(there(Vec3::Zero()), w, pw);
    v.push_back((wm_*advance() + (now_.R*A_.col(0)).dot(w))/(s_.n*D));
    v.push_back(F(1));
    v.push_back(F(2));
    v.push_back(blade_);
    v.push_back(p_->flow().flux());
    auto sea = [&]() {if(s_.sea) {v.push_back(immersion_); v.push_back(s_.flow.rho*static_pressure(Vec3::Zero()));}};
    if(!p_->cavitates()) {sea(); return;}
    double V = 0.0, Vt = 0.0, A = 0.0;
    for(int k = 0; k < p_->geometry().blades; ++k) {V += p_->cavity_volume(k); Vt += p_->cavity_rate(k); A += p_->cavity_area(k);}
    v.push_back(V);
    v.push_back(Vt);
    if(s_.flow.vapour) {v.push_back(A); v.push_back(unsolved_);}
    v.push_back(p_->swept());
    sea();
}

void prop_load::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(t0_); o.i(k_); o.d(blade_);
    for(const Vec3 *q : {&f_.F, &f_.M, &f_.Ff, &f_.Mf, &old_.x, &old_.v, &old_.w, &now_.x, &now_.v, &now_.w}) o.m(*q);
    o.m(old_.R); o.m(now_.R);
    if(s_.flow.vapour) o.i(unsolved_);
    if(s_.turbulence) for(double q : {speed0_, speed_, drift_}) o.d(q);
    if(s_.sea) {o.m(hub0_); o.d(immersion_);}
    if(s_.sea && s_.sea->own) s_.sea->own->save(v);
    p_->save(o);
    for(const surrounding &a : around_) a.s->save(o);
}

bool prop_load::load_state(const std::vector<double> &v, size_t &k)
{
    state_in o{v, k};
    o.d(t0_); o.i(k_); o.d(blade_);
    for(Vec3 *q : {&f_.F, &f_.M, &f_.Ff, &f_.Mf, &old_.x, &old_.v, &old_.w, &now_.x, &now_.v, &now_.w}) o.m(*q);
    o.m(old_.R); o.m(now_.R);
    if(s_.flow.vapour) o.i(unsolved_);
    if(s_.turbulence)
    {
        double drift, speed;
        for(double *q : {&speed0_, &speed, &drift}) o.d(*q);
        if(!o.ok) return false;
        speed_ = speed0_;                                       // the same waves as at the start
        make_turbulence();
        speed_ = speed;
        drift_ = drift;
    }
    if(s_.sea)
    {
        o.m(hub0_);
        o.d(immersion_);
        if(s_.sea->own && !(o.ok && s_.sea->own->load(v, o.k))) return false;
    }
    bool ok = o.ok && p_->load(o, [this](const Vec3 &X) {return water_at(X);});
    for(surrounding &a : around_)
    {
        if(!ok) break;
        if(!a.s) a.s = std::make_shared<prop_permeable>(*p_, a.set);
        a.s->prepare(*p_);
        ok = a.s->load(o);
    }
    k = o.k;
    return ok;
}

}
