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

#include"coral/structure/coral_hawser.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<iostream>
#include<stdexcept>

namespace coral
{

double rope_curve::strain(double tension) const
{
    if(tension <= 0.0)
        return 0.0;
    double e0 = 0.0, T0 = 0.0;
    const size_t n = T.size();
    for(size_t i=0; i<n; ++i)
    {
        if(tension <= T[i] || i+1 == n)
            return e0 + (tension - T0)*(e[i] - e0)/(T[i] - T0);
        e0 = e[i];
        T0 = T[i];
    }
    return e0;
}

std::string rope_curve::check() const
{
    if(e.empty() || e.size() != T.size())
        return "a load-elongation curve needs at least one point (strain, tension)";
    double e0 = 0.0, T0 = 0.0;
    for(size_t i=0; i<e.size(); ++i)
    {
        if(!(e[i] > e0) || !(T[i] > T0))
            return "the load-elongation curve must increase in strain and tension from (0, 0)";
        e0 = e[i];
        T0 = T[i];
    }
    return "";
}

hawser::hawser(const model &m, int a, const Vec3 &pa, int b, const Vec3 &pb, const hawser_settings &s, const std::string &name)
    : name_(name), a_(a), b_(b), s_(s)
{
    auto fail = [&](const std::string &why) {throw std::runtime_error("coral::hawser " + name_ + ": " + why);};
    std::string why = s_.line.check();
    if(!why.empty()) fail(why);
    if(s_.L_tail < 0.0 || s_.L_inboard < 0.0 || s_.c < 0.0 || s_.T_pre < 0.0 || s_.T_break < 0.0 || s_.T_brake < 0.0 || s_.T_set < 0.0)
        fail("lengths, tensions and damping must not be negative");
    if(s_.L_tail > 0.0)
    {
        why = s_.tail.check();
        if(!why.empty()) fail("tail: " + why);
    }
    if(s_.T_set > 0.0 && (!(s_.band >= 0.0) || s_.band >= 1.0 || !(s_.v_in > 0.0) || !(s_.v_out > 0.0)))
        fail("constant-tension winch: 0 <= band < 1 and drum speeds > 0");
    if(s_.T_brake > 0.0 && s_.T_set*(1.0 + s_.band) > s_.T_brake)
        fail("the brake must hold more than the constant tension with its band");
    if(s_.T_brake > 0.0 && s_.T_pre > s_.T_brake)
        fail("the pretension is above what the brake holds");
    sa_ = m.body(a).to_body(pa);
    sb_ = m.body(b).to_body(pb);
    const double L = (pb - pa).norm() + s_.L_inboard;
    if(!(L > 0.0)) fail("the two ends coincide");

    Tk_ = {0.0};
    Tk_.insert(Tk_.end(), s_.line.T.begin(), s_.line.T.end());
    if(s_.L_tail > 0.0)
        Tk_.insert(Tk_.end(), s_.tail.T.begin(), s_.tail.T.end());
    std::sort(Tk_.begin(), Tk_.end());
    Tk_.erase(std::unique(Tk_.begin(), Tk_.end()), Tk_.end());

    Lw_ = s_.L0 > 0.0 ? s_.L0 - s_.L_tail : unstretched_for(L, s_.T_pre);
    if(!(Lw_ > 0.0)) fail("the tail is longer than the line");
    Lw0_ = Lw_;
}

double hawser::elastic(double Ltot, double Lw) const
{
    auto len = [&](double T)
    {
        double l = Lw*(1.0 + s_.line.strain(T));
        if(s_.L_tail > 0.0) l += s_.L_tail*(1.0 + s_.tail.strain(T));
        return l;
    };
    double T0 = 0.0, l0 = len(0.0);
    if(Ltot <= l0)
        return 0.0;
    // piecewise linear in T between the break points of the two curves
    for(size_t i=1; i<Tk_.size(); ++i)
    {
        const double l1 = len(Tk_[i]);
        if(Ltot <= l1)
            return T0 + (Ltot - l0)*(Tk_[i] - T0)/(l1 - l0);
        T0 = Tk_[i];
        l0 = l1;
    }
    const double T1 = 2.0*T0 + 1.0, l1 = len(T1);
    return T0 + (Ltot - l0)*(T1 - T0)/(l1 - l0);
}

double hawser::unstretched_for(double Ltot, double T) const
{
    double l = Ltot;
    if(s_.L_tail > 0.0) l -= s_.L_tail*(1.0 + s_.tail.strain(T));
    return l/(1.0 + s_.line.strain(T));
}

void hawser::ends(const model &m, Vec3 &pa, Vec3 &pb) const
{
    pa = m.body(a_).point(sa_);
    pb = m.body(b_).point(sb_);
}

double hawser::length(const model &m) const
{
    Vec3 pa, pb;
    ends(m, pa, pb);
    return (pb - pa).norm();
}

double hawser::solve(const model &m, double t, double &Lw) const
{
    Lw = Lw_;
    if(broken_)
        return 0.0;
    Vec3 pa, pb;
    ends(m, pa, pb);
    const Vec3 d = pb - pa;
    const double L = d.norm();
    if(L < 1.0e-12)
        return 0.0;
    const double Ltot = L + s_.L_inboard;
    const double dt = std::max(0.0, t - t_);
    double Te = elastic(Ltot, Lw);
    if(s_.T_set > 0.0 && dt > 0.0)
    {
        // the drum turns at most at its speed until the tension is back at the edge of the band
        const double Thi = s_.T_set*(1.0 + s_.band), Tlo = s_.T_set*(1.0 - s_.band);
        if(Te > Thi)
            Lw = std::min(unstretched_for(Ltot, Thi), Lw_ + s_.v_out*dt);
        else if(Te < Tlo)
            Lw = std::max(unstretched_for(Ltot, Tlo), Lw_ - s_.v_in*dt);
        if(Lw != Lw_)
            Te = elastic(Ltot, Lw);
    }
    double Td = 0.0;
    if(s_.c > 0.0 && Te > 0.0)
        Td = s_.c*(m.body(b_).point_velocity(sb_) - m.body(a_).point_velocity(sa_)).dot(d/L);
    double T = std::max(0.0, Te + Td);
    if(s_.T_brake > 0.0 && T > s_.T_brake)
    {
        // the drum slips: the elastic part that is left of the brake's tension beside the damper's
        Lw = std::max(Lw, unstretched_for(Ltot, std::max(0.0, s_.T_brake - Td)));
        T = s_.T_brake;
    }
    return T;
}

double hawser::tension(const model &m, double t) const
{
    double Lw;
    return solve(m, t, Lw);
}

void hawser::eval(const model &m, double t, VecX &f) const
{
    double Lw;
    const double T = solve(m, t, Lw);
    if(T <= 0.0)
        return;
    Vec3 pa, pb;
    ends(m, pa, pb);
    const Vec3 F = T*(pb - pa).normalized();
    m.add_force(f, a_, pa, F);
    m.add_force(f, b_, pb, -F);
}

void hawser::commit(const model &m, double t, double)
{
    double Lw;
    const double T = solve(m, t, Lw);
    Lw_ = Lw;
    t_ = t;
    if(s_.T_break > 0.0 && !broken_ && T >= s_.T_break)
    {
        broken_ = true;
        t_broken_ = t;
        (*m.msg) << "CORAL: hawser " << name_ << " parted at t = " << t << " s (tension " << T << " N, breaking load "
                  << s_.T_break << " N)" << std::endl;
    }
}

void hawser::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_length");
    c.push_back(name_ + "_tension");
    if(s_.T_brake > 0.0 || s_.T_set > 0.0)
        c.push_back(name_ + "_payout");
    if(s_.T_break > 0.0)
        c.push_back(name_ + "_broken");
}

void hawser::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double Lw;
    const double T = solve(m, t, Lw);
    v.push_back(length(m));
    v.push_back(T);
    if(s_.T_brake > 0.0 || s_.T_set > 0.0)
        v.push_back(Lw - Lw0_);
    if(s_.T_break > 0.0)
        v.push_back(broken_ ? 1.0 : 0.0);
}

void hawser::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(Lw0_);
    o.d(Lw_);
    o.d(t_);
    o.b(broken_);
    o.d(t_broken_);
}

bool hawser::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.d(Lw0_);
    in.d(Lw_);
    in.d(t_);
    in.b(broken_);
    in.d(t_broken_);
    k = in.k;
    return in.ok;
}

}
