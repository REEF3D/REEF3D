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

#include"coral/structure/coral_spring.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<iostream>
#include<stdexcept>

namespace coral
{

spring_damper::spring_damper(const model &m, int a, const Vec3 &pa, int b, const Vec3 &pb,
                             double k, double c, double L0, double T0, bool tension_only, const std::string &name)
    : name_(name), a_(a), b_(b), k_(k), c_(c), L0_(L0), T0_(T0), tension_only_(tension_only)
{
    sa_ = m.body(a).to_body(pa);
    sb_ = m.body(b).to_body(pb);
    if(L0_ < 0.0)
    {
        L0_ = (pb - pa).norm();
        L0_at_start_ = true;
    }
}

void spring_damper::set_moving_b(const moving_point *mp)
{
    if(b_ != -1)
        throw std::runtime_error("coral::spring_damper " + name_ + ": only an end on the ground can move on its own");
    move_b_ = mp;
}

void spring_damper::initialize(const model &m, double t0)
{
    t_ = t0;
    if(move_b_ && L0_at_start_)
        L0_ = length(m, t0);
}

void spring_damper::ends(const model &m, double t, Vec3 &pa, Vec3 &pb, Vec3 &va, Vec3 &vb) const
{
    t_ = t;
    pa = m.body(a_).point(sa_);
    va = m.body(a_).point_velocity(sa_);
    if(move_b_)
        move_b_->at(t, pb, vb);
    else
    {
        pb = m.body(b_).point(sb_);
        vb = m.body(b_).point_velocity(sb_);
    }
}

double spring_damper::length(const model &m) const
{
    return length(m, t_);
}

double spring_damper::tension(const model &m) const
{
    return tension(m, t_);
}

double spring_damper::length(const model &m, double t) const
{
    Vec3 pa, pb, va, vb;
    ends(m, t, pa, pb, va, vb);
    return (pb - pa).norm();
}

double spring_damper::tension(const model &m, double t) const
{
    if(broken_)
        return 0.0;
    Vec3 pa, pb, va, vb;
    ends(m, t, pa, pb, va, vb);
    const Vec3 d = pb - pa;
    const double L = d.norm();
    if(L < 1.0e-14)
        return 0.0;
    const Vec3 e = d/L;
    const double Ld = (vb - va).dot(e);
    if(curved_)
        return L > L0_ ? std::max(curve_((L - L0_)/L0_) + c_*Ld, 0.0) : 0.0;
    double T = T0_ + k_*(L - L0_) + c_*Ld;
    if(tension_only_)
        T = std::max(T, 0.0);
    return T;
}

void spring_damper::eval(const model &m, double t, VecX &f) const
{
    if(broken_)
        return;
    Vec3 pa, pb, va, vb;
    ends(m, t, pa, pb, va, vb);
    const Vec3 d = pb - pa;
    const double L = d.norm();
    if(L < 1.0e-14)
        return;
    const Vec3 e = d/L;
    const double T = tension(m, t);
    m.add_force(f, a_, pa, T*e);
    m.add_force(f, b_, pb, -T*e);
}

double spring_damper::potential(const model &m) const
{
    // conservative part (no damper); for a slack tension-only line the energy of the slack range is 0
    if(broken_)
        return 0.0;
    const double s = length(m, t_) - L0_;
    if(curved_)
        return L0_*curve_.work(s/L0_);
    if(tension_only_)
    {
        if(k_ <= 0.0)
            return T0_ > 0.0 ? T0_*s : 0.0;
        const double s0 = -T0_/k_;    // T = 0 at s0
        if(s <= s0)
            return 0.0;
        return 0.5*k_*(s - s0)*(s - s0);
    }
    return T0_*s + 0.5*k_*s*s;
}

void spring_damper::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_length");
    c.push_back(name_ + "_tension");
    if(breaks())
        c.push_back(name_ + "_broken");
}

void spring_damper::channel_values(const model &m, double t, std::vector<double> &v) const
{
    v.push_back(length(m, t));
    v.push_back(tension(m, t));
    if(breaks())
        v.push_back(broken_ ? 1.0 : 0.0);
}

void spring_damper::commit(const model &m, double t, double)
{
    t_ = t;
    if(!breaks() || broken_)
        return;
    const double T = tension(m, t);
    if(t >= t_release_ - 1.0e-9)
    {
        broken_ = true;
        t_broken_ = t;
        (*m.msg) << "CORAL: spring " << name_ << " released at t = " << t << " s (tension " << T << " N)" << std::endl;
    }
    else if(T_break_ > 0.0 && T >= T_break_)
    {
        broken_ = true;
        t_broken_ = t;
        (*m.msg) << "CORAL: spring " << name_ << " broke at t = " << t << " s (tension " << T << " N, break tension "
                  << T_break_ << " N)" << std::endl;
    }
}

void spring_damper::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.b(broken_);
    o.d(t_broken_);
}

bool spring_damper::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.b(broken_);
    in.d(t_broken_);
    k = in.k;
    return in.ok;
}

}
