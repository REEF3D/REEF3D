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

#include"coral/structure/coral_fender.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<iostream>
#include<stdexcept>

namespace coral
{

void fender_settings::cone(double R_rated)
{
    static const double pd[] = {5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 72, 75};
    static const double pR[] = {19, 39, 59, 75, 89, 97, 100, 98, 92, 84, 77, 73, 77, 91, 100, 118};
    d.clear();
    R.clear();
    for(int i=0; i<16; ++i)
    {
        d.push_back(0.01*pd[i]*height);
        R.push_back(0.01*pR[i]*R_rated);
    }
    d_rated = 0.72*height;
}

void fender_settings::linear(double k)
{
    d = {height};
    R = {k*height};
}

std::string fender_settings::check() const
{
    if(!(height > 0.0))
        return "the height must be > 0";
    if(d.empty() || d.size() != R.size())
        return "a performance curve needs at least one point (deflection, reaction)";
    for(size_t i=0; i<d.size(); ++i)
    {
        if(!(d[i] > (i > 0 ? d[i-1] : 0.0)))
            return "the deflections of the performance curve must increase from 0";
        if(!(R[i] > 0.0))
            return "the reactions of the performance curve must be > 0";
    }
    if(d.size() > 1 && !(R.back() > R[R.size() - 2]))
        return "the performance curve must rise at its end (it is continued with its last slope)";
    if(loss < 0.0 || loss >= 1.0)
        return "0 <= loss < 1";
    if(mu < 0.0 || (mu > 0.0 && !(k_shear > 0.0)))
        return "mu must be >= 0, and the shear stiffness > 0 with friction";
    return "";
}

double fender_settings::reaction(double x) const
{
    if(x <= 0.0)
        return 0.0;
    double d0 = 0.0, R0 = 0.0;
    const size_t n = d.size();
    for(size_t i=0; i<n; ++i)
    {
        if(x <= d[i] || i+1 == n)
            return R0 + (x - d0)*(R[i] - R0)/(d[i] - d0);
        d0 = d[i];
        R0 = R[i];
    }
    return R0;
}

double fender_settings::energy(double x) const
{
    double E = 0.0, d0 = 0.0;
    if(x <= 0.0)
        return 0.0;
    for(double di : d)
    {
        if(di >= x) break;
        E += 0.5*(reaction(d0) + reaction(di))*(di - d0);
        d0 = di;
    }
    return E + 0.5*(reaction(d0) + reaction(x))*(x - d0);
}

fender::fender(const model &m, int a, const Vec3 &P, const Vec3 &n, int b, const Vec3 &Q, const fender_settings &s, const std::string &name)
    : name_(name), a_(a), b_(b), s_(s)
{
    const std::string why = s_.check();
    if(!why.empty())
        throw std::runtime_error("coral::fender " + name_ + ": " + why);
    if(!(n.norm() > 0.0))
        throw std::runtime_error("coral::fender " + name_ + ": the direction must not be zero");
    if(b_ < 0 || a_ == b_)
        throw std::runtime_error("coral::fender " + name_ + ": it works between a ship (a body) and the ground or another body");
    const Vec3 e = n.normalized();
    sP_ = m.body(a).to_body(P);
    na_ = m.body(a).R.transpose()*e;
    sQ_ = m.body(b).to_body(Q);
    nb_ = m.body(b).R.transpose()*(-e);
}

fender::contact fender::evaluate(const model &m) const
{
    contact c;
    const rigid_body &A = m.body(a_), &B = m.body(b_);
    const Vec3 P = A.point(sP_), Q = B.point(sQ_), nq = B.R*nb_;
    c.n = A.R*na_;
    const double nn = c.n.dot(nq);
    c.defl = -1.0e300;
    if(nn > -0.1)                       // the ship has turned away: more than 84 deg between the fender and its side
        return c;
    const double s = (Q - P).dot(nq)/nn;
    c.defl = s_.height - s;
    c.p = P + s*c.n;
    // the ship's point Q across n, in the frame of a (the sliding of the ship's side along the fender's face)
    const Vec3 rq = A.R.transpose()*(Q - P);
    const Vec3 ut = rq - rq.dot(na_)*na_;
    c.anchor = ut;
    if(c.defl <= 0.0)
        return c;
    c.R = s_.reaction(c.defl);
    // velocities of the two bodies' material points at the contact point
    if(s_.loss > 0.0)
    {
        const Vec3 v = B.point_velocity(B.to_body(c.p)) - A.point_velocity(A.to_body(c.p));
        c.R *= 1.0 - 0.5*s_.loss*(1.0 - std::tanh(-v.dot(c.n)/5.0e-3));
    }
    if(s_.mu > 0.0 && touching_)
    {
        const Vec3 u = ut - anchor_;
        const double Ft = s_.k_shear*u.norm(), Fmax = s_.mu*c.R;
        const double r = Ft > Fmax ? Fmax/Ft : 1.0;
        c.Ft = -(A.R*(s_.k_shear*r*u));
        c.anchor = ut - r*u;
    }
    return c;
}

void fender::initialize(const model &m, double)
{
    const contact c = evaluate(m);
    touching_ = c.defl > 0.0;
    anchor_ = c.anchor;
}

void fender::eval(const model &m, double, VecX &f) const
{
    const contact c = evaluate(m);
    if(c.defl <= 0.0)
        return;
    const Vec3 F = c.R*c.n + c.Ft;
    m.add_force(f, b_, c.p, F);
    m.add_force(f, a_, c.p, -F);
}

void fender::commit(const model &m, double t, double)
{
    const contact c = evaluate(m);
    touching_ = c.defl > 0.0;
    anchor_ = c.anchor;
    dmax_ = std::max(dmax_, c.defl);
    if(!told_ && s_.d_rated > 0.0 && c.defl > s_.d_rated)
    {
        told_ = true;
        (*m.msg) << "CORAL: fender " << name_ << " beyond its rated deflection at t = " << t << " s (" << c.defl << " m, rated "
                 << s_.d_rated << " m, reaction " << c.R << " N)" << std::endl;
    }
}

void fender::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_deflection");
    c.push_back(name_ + "_R");
    if(s_.mu > 0.0)
        c.push_back(name_ + "_friction");
}

void fender::channel_values(const model &m, double, std::vector<double> &v) const
{
    const contact c = evaluate(m);
    v.push_back(std::max(c.defl, 0.0));
    v.push_back(c.R);
    if(s_.mu > 0.0)
        v.push_back(c.Ft.norm());
}

void fender::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.b(touching_);
    o.m(anchor_);
    o.d(dmax_);
    o.b(told_);
}

bool fender::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.b(touching_);
    in.m(anchor_);
    in.d(dmax_);
    in.b(told_);
    k = in.k;
    return in.ok;
}

void fender::tubes(const model &m, std::vector<tube_shape> &t) const
{
    // from its seat to its face: compressed while the ship leans on it
    const contact c = evaluate(m);
    const rigid_body &A = m.body(a_);
    tube_shape s;
    s.a = A.point(sP_);
    s.b = s.a + (s_.height - std::max(0.0, std::min(c.defl, 0.95*s_.height)))*(A.R*na_);
    s.Da = s.Db = s_.diameter > 0.0 ? s_.diameter : 0.8*s_.height;
    s.body = a_;
    t.push_back(s);
}

}
