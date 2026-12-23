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

#include"coral/structure/coral_winch.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<stdexcept>

namespace coral
{

winch::winch(const model &m, int a, const Vec3 &pa, int b, const Vec3 &pb, const winch_settings &w, const std::string &name)
    : name_(name), a_(a), b_(b), w_(w)
{
    if(a_ == b_)
        throw std::runtime_error("coral::winch " + name_ + ": the two ends must be on different bodies");
    if(!(w_.EA > 0.0))
        throw std::runtime_error("coral::winch " + name_ + ": EA must be > 0");
    for(const auto &r : w_.hoist)
        if(!(r.t1 > r.t0) || r.ramp < 0.0 || 2.0*r.ramp > r.t1 - r.t0)
            throw std::runtime_error("coral::winch " + name_ + ": hoist: until after from, the two ramps within the interval");
    if(w_.t_table.size() != w_.h_table.size())
        throw std::runtime_error("coral::winch " + name_ + ": the table needs two columns");
    for(size_t i=1; i<w_.t_table.size(); ++i)
        if(!(w_.t_table[i] > w_.t_table[i-1]))
            throw std::runtime_error("coral::winch " + name_ + ": the times of the table must increase");
    sa_ = m.body(a_).to_body(pa);
    sb_ = m.body(b_).to_body(pb);
    sr_ = m.body(w_.ref).to_body(w_.p_ref);
    if(w_.L0 < 0.0)
    {
        // T0 = (L - L0)/(L0/EA + 1/k_a)
        const double L = (pb - pa).norm(), fa = w_.k_a > 0.0 ? 1.0/w_.k_a : 0.0;
        w_.L0 = (L - w_.T0*fa)/(1.0 + w_.T0/w_.EA);
    }
    if(!(w_.L0 > 0.0))
        throw std::runtime_error("coral::winch " + name_ + ": no wire out at the start");
}

double winch::stiffness(double Lu) const
{
    // a wire hoisted to nothing: at least 1 mm out
    return 1.0/(std::max(Lu, 1.0e-3)/w_.EA + (w_.k_a > 0.0 ? 1.0/w_.k_a : 0.0));
}

double winch::hoist_speed(double t) const
{
    double v = 0.0;
    for(const auto &r : w_.hoist)
    {
        if(t <= r.t0 || t >= r.t1) continue;
        double f = 1.0;
        if(r.ramp > 0.0) f = std::min({1.0, (t - r.t0)/r.ramp, (r.t1 - t)/r.ramp});
        v += r.v*f;
    }
    const auto &T = w_.t_table;
    if(T.size() > 1 && t > T.front() && t < T.back())
    {
        const size_t i = std::upper_bound(T.begin(), T.end(), t) - T.begin();
        v += (w_.h_table[i] - w_.h_table[i-1])/(T[i] - T[i-1]);
    }
    return v;
}

double winch::hoisted(double t) const
{
    double h = 0.0;
    for(const auto &r : w_.hoist)
    {
        if(t <= r.t0) continue;
        const double x = t - r.t0, D = r.t1 - r.t0, a = r.ramp;      // D may be infinite
        double g;
        if(x < a) g = 0.5*x*x/a;
        else if(x <= D - a) g = x - 0.5*a;
        else if(x < D) g = D - a - 0.5*(D - x)*(D - x)/a;
        else g = D - a;
        h += r.v*g;
    }
    const auto &T = w_.t_table;
    if(!T.empty())
    {
        if(t <= T.front()) h += w_.h_table.front();
        else if(t >= T.back()) h += w_.h_table.back();
        else
        {
            const size_t i = std::upper_bound(T.begin(), T.end(), t) - T.begin();
            h += w_.h_table[i-1] + (w_.h_table[i] - w_.h_table[i-1])*(t - T[i-1])/(T[i] - T[i-1]);
        }
    }
    return h;
}

bool winch::constant_tension(double t) const
{
    const double eps = 1.0e-9*std::max(1.0, std::fabs(t));
    return w_.T_set >= 0.0 && t > w_.ct_from + eps && t < w_.ct_until + eps;
}

void winch::wire(double L, double t, double &Lu, double &rate, double &T) const
{
    const double L1 = w_.L0 - hoisted(t) + s_, h = t - t_;
    Lu = L1 + rate_*h;
    rate = rate_;
    if(constant_tension(t))
    {
        // the wire that stretches to L under T_set: T_set = (L - L_u)/(L_u/EA + 1/k_a)
        const double want = (L - (w_.k_a > 0.0 ? w_.T_set/w_.k_a : 0.0))/(1.0 + w_.T_set/w_.EA), ds = want - L1;
        if(static_ || w_.v_max == winch_settings::never || std::fabs(ds) <= w_.v_max*h)
        {
            Lu = want;
            rate = std::numeric_limits<double>::quiet_NaN();        // follows the ends: no damper
            T = w_.T_set;
            return;
        }
        rate = ds > 0.0 ? w_.v_max : -w_.v_max;
        Lu = L1 + rate*h;
    }
    T = std::max(0.0, stiffness(Lu)*(L - Lu));
}

double winch::wire_out(const model &m, double t) const
{
    double Lu, r, T;
    wire((m.body(b_).point(sb_) - m.body(a_).point(sa_)).norm(), t, Lu, r, T);
    return Lu;
}

double winch::tension(const model &m, double t) const
{
    if(broken_)
        return 0.0;
    const Vec3 d = m.body(b_).point(sb_) - m.body(a_).point(sa_);
    const double L = d.norm();
    if(L < 1.0e-14)
        return 0.0;
    double Lu, rate, T;
    wire(L, t, Lu, rate, T);
    if(T <= 0.0 || std::isnan(rate))
        return T;                   // slack: no damping either
    const double Ld = (m.body(b_).point_velocity(sb_) - m.body(a_).point_velocity(sa_)).dot(d)/L;
    return std::max(0.0, T + w_.c*(Ld + hoist_speed(t) - rate));
}

void winch::eval(const model &m, double t, VecX &f) const
{
    const double T = tension(m, t);
    if(T <= 0.0)
        return;
    const Vec3 pa = m.body(a_).point(sa_), pb = m.body(b_).point(sb_);
    const Vec3 F = T*(pb - pa).normalized();
    m.add_force(f, a_, pa, F);
    m.add_force(f, b_, pb, -F);
}

// the rate of the heave compensation over the next step, from the state at t
void winch::set_rate(const model &m, double t, double dt)
{
    rate_ = 0.0;
    const double eps = 1.0e-9*std::max(1.0, std::fabs(t));
    if(w_.ahc > 0.0)
    {
        const double v = m.body(a_).point_velocity(sa_)(2) - m.body(w_.ref).point_velocity(sr_)(2);
        if(!filter_on_ || w_.ahc_tau <= 0.0) vf_ = v;
        else vf_ += (1.0 - std::exp(-dt/w_.ahc_tau))*(v - vf_);
        filter_on_ = true;
        if(t >= w_.ahc_from - eps && t < w_.ahc_until - eps)
            rate_ += w_.ahc*vf_;
    }
    rate_ = std::min(std::max(rate_, -w_.v_max), w_.v_max);
}

void winch::initialize(const model &m, double t0)
{
    t_ = t0;
    filter_on_ = false;
    set_rate(m, t0, 0.0);
}

void winch::commit(const model &m, double t, double dt)
{
    s_ = wire_out(m, t) - w_.L0 + hoisted(t);
    t_ = t;
    if(broken_)
        return;
    const double T = tension(m, t);
    if((w_.T_break > 0.0 && T >= w_.T_break) || t >= w_.t_break - 1.0e-9)
    {
        broken_ = true;
        rate_ = 0.0;
        (*m.msg) << "CORAL: winch " << name_ << (t >= w_.t_break - 1.0e-9 ? " released" : " broke") << " at t = " << t
                  << " s (tension " << T << " N)" << std::endl;
        return;
    }
    set_rate(m, t, dt);
}

void winch::static_mode(const model &m, double t, bool on)
{
    if(!on && constant_tension(t))
        s_ = wire_out(m, t) - w_.L0 + hoisted(t);       // the wire out in the equilibrium
    static_ = on;
}

double winch::potential(const model &m) const
{
    if(broken_)
        return 0.0;
    const double Lu = wire_out(m, t_), e = (m.body(b_).point(sb_) - m.body(a_).point(sa_)).norm() - Lu;
    return e > 0.0 ? 0.5*stiffness(Lu)*e*e : 0.0;
}

void winch::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_length");
    c.push_back(name_ + "_wire");
    c.push_back(name_ + "_tension");
}

void winch::channel_values(const model &m, double t, std::vector<double> &v) const
{
    v.push_back((m.body(b_).point(sb_) - m.body(a_).point(sa_)).norm());
    v.push_back(wire_out(m, t));
    v.push_back(tension(m, t));
}

void winch::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(s_); o.d(rate_); o.d(t_); o.d(vf_);
    o.b(filter_on_); o.b(broken_);
}

bool winch::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.d(s_); in.d(rate_); in.d(t_); in.d(vf_);
    in.b(filter_on_); in.b(broken_);
    k = in.k;
    return in.ok;
}

}
