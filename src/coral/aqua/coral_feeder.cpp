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
#include"coral/aqua/coral_feeder.h"
#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

feeder::feeder(const net_system &net, int part, const feeder_props &p, std::shared_ptr<const wave_kinematics> w,
               std::function<Vec3(double, double)> current, const std::string &name)
    : name_(name), net_(&net), part_(part), p_(p), waves_(std::move(w)), current_(std::move(current)), s_(0x9e3779b97f4a7c15ull*(p.seed + 1ull))
{
    if(!(p.rate > 0.0) || !(p.sink > 0.0) || !(p.R1 >= p.R0) || p.R0 < 0.0 || !(p.tau > 0.0) || !(p.z1 > p.z2) || p.parcels < 1)
        throw std::runtime_error("feeding " + name + ": rate, sink speed and time > 0, the fish between z1 and a lower z2");
}

double feeder::random()
{
    // xorshift64*
    s_ ^= s_ >> 12;
    s_ ^= s_ << 25;
    s_ ^= s_ >> 27;
    return (double)((s_*0x2545f4914f6cdd1dull) >> 11)/9007199254740992.0;
}

double feeder::gauss()
{
    const double u = 1.0 - random(), v = random();
    return std::sqrt(-2.0*std::log(u))*std::cos(2.0*M_PI*v);
}

double feeder::inside_factor(double t) const
{
    return pen_factor(*net_, part_, [&](double z) {return current_(z, t);});
}

void feeder::grid()
{
    const auto &P = net_->panels();
    const std::vector<Vec3> &x = net_->converged();
    double x0 = 1.0e300, x1 = -1.0e300, y0 = 1.0e300, y1 = -1.0e300;
    const std::vector<int> pn = net_->part_panels(part_);
    for(int j : pn)
        for(int i=0; i<P[j].np; ++i)
        {
            const Vec3 &p = x[P[j].n[i]];
            x0 = std::min(x0, p(0)); x1 = std::max(x1, p(0));
            y0 = std::min(y0, p(1)); y1 = std::max(y1, p(1));
        }
    gn_ = 24;
    gh_ = std::max({x1 - x0, y1 - y0, 1.0e-6})/gn_*(1.0 + 1.0e-9);
    gx_ = x0;
    gy_ = y0;
    col_.assign(gn_*gn_, {});
    for(int j : pn)
        for(int i=2; i<P[j].np; ++i)
        {
            const Vec3 &a = x[P[j].n[0]], &b = x[P[j].n[i-1]], &c = x[P[j].n[i]];
            const int i0 = (int)((std::min({a(0), b(0), c(0)}) - gx_)/gh_), i1 = (int)((std::max({a(0), b(0), c(0)}) - gx_)/gh_);
            const int j0 = (int)((std::min({a(1), b(1), c(1)}) - gy_)/gh_), j1 = (int)((std::max({a(1), b(1), c(1)}) - gy_)/gh_);
            for(int v=std::max(j0, 0); v<=std::min(j1, gn_-1); ++v)
                for(int u=std::max(i0, 0); u<=std::min(i1, gn_-1); ++u) col_[v*gn_ + u].push_back(4*j + i);
        }
}

// a point is in the pen if the line down from it crosses the net an odd number of times
bool feeder::in_net(const Vec3 &p) const
{
    const int u = (int)std::floor((p(0) - gx_)/gh_), v = (int)std::floor((p(1) - gy_)/gh_);
    if(u < 0 || v < 0 || u >= gn_ || v >= gn_) return false;
    const auto &P = net_->panels();
    const std::vector<Vec3> &x = net_->converged();
    bool in = false;
    for(int e : col_[v*gn_ + u])
    {
        const int j = e/4, i = e%4;
        const Vec3 &a = x[P[j].n[0]], &b = x[P[j].n[i-1]], &c = x[P[j].n[i]];
        const double d = (b(0) - a(0))*(c(1) - a(1)) - (b(1) - a(1))*(c(0) - a(0));
        if(d == 0.0) continue;
        const double s = ((p(0) - a(0))*(c(1) - a(1)) - (p(1) - a(1))*(c(0) - a(0)))/d;
        const double r = ((b(0) - a(0))*(p(1) - a(1)) - (b(1) - a(1))*(p(0) - a(0)))/d;
        if(s < 0.0 || r < 0.0 || s + r >= 1.0) continue;
        if(a(2) + s*(b(2) - a(2)) + r*(c(2) - a(2)) < p(2)) in = !in;
    }
    return in;
}

void feeder::commit(const model&, double t, double dt)
{
    // the feed of this step
    const double on = std::max(0.0, std::min(t, p_.t1) - std::max(t - dt, p_.t0));
    if(on > 0.0)
    {
        rest_ += p_.parcels*on;
        const double m = p_.rate/p_.parcels;
        for(; rest_ >= 1.0; rest_ -= 1.0)
        {
            const double a = 2.0*M_PI*random(), r = std::sqrt(p_.R0*p_.R0 + random()*(p_.R1*p_.R1 - p_.R0*p_.R0));
            const double x = p_.x + r*std::cos(a), y = p_.y + r*std::sin(a);
            q_.push_back({Vec3(x, y, waves_ ? waves_->elevation(x, y, t) : 0.0), m});
            fed_ += m;
        }
    }
    if(q_.empty()) return;
    grid();
    const double f = inside_factor(t), sd = std::sqrt(2.0*p_.D*dt), eat = 1.0 - std::exp(-dt/p_.tau);
    std::vector<Vec3> x, u(q_.size(), Vec3::Zero()), a(q_.size());
    std::vector<double> pr(q_.size()), eta(q_.size(), 0.0);
    for(const parcel &q : q_) x.push_back(q.x);
    if(waves_)
        for(size_t i=0; i<x.size(); ++i) waves_->kinematics(x[i], t, u[i], a[i], pr[i]);
    size_t n = 0;
    for(size_t i=0; i<q_.size(); ++i)
    {
        parcel q = q_[i];
        q.x += dt*(u[i] + f*current_(q.x(2), t) - Vec3(0.0, 0.0, p_.sink)) + sd*Vec3(gauss(), gauss(), gauss());
        q.x(2) = std::min(q.x(2), 0.0 + (waves_ ? waves_->elevation(q.x(0), q.x(1), t) : 0.0));
        if(q.x(2) <= p_.z1 && q.x(2) >= p_.z2 && random() < eat) {eaten_ += q.m; continue;}
        if(!in_net(q.x)) {lost_ += q.m; continue;}
        q_[n++] = q;
    }
    q_.resize(n);
}

void feeder::channel_names(std::vector<std::string> &c) const
{
    for(const char *s : {"_fed", "_eaten", "_lost", "_water", "_loss"}) c.push_back(name_ + s);
}

void feeder::channel_values(const model&, double, std::vector<double> &v) const
{
    double w = 0.0;
    for(const parcel &q : q_) w += q.m;
    v.push_back(fed_);
    v.push_back(eaten_);
    v.push_back(lost_);
    v.push_back(w);
    v.push_back(eaten_ + lost_ > 0.0 ? lost_/(eaten_ + lost_) : 0.0);
}

void feeder::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.list(q_, [&](const parcel &q) {for(int k=0; k<3; ++k) o.d(q.x(k)); o.d(q.m);});
    for(double x : {fed_, eaten_, lost_, rest_}) o.d(x);
    o.i((long)(s_ >> 32));
    o.i((long)(s_ & 0xffffffffull));
}

bool feeder::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.list(q_, [&](parcel &q) {for(int j=0; j<3; ++j) in.d(q.x(j)); in.d(q.m);});
    for(double *x : {&fed_, &eaten_, &lost_, &rest_}) in.d(*x);
    long hi = 0, lo = 0;
    in.i(hi);
    in.i(lo);
    s_ = ((std::uint64_t)hi << 32) | (std::uint64_t)lo;
    k = in.k;
    return in.ok;
}

}
