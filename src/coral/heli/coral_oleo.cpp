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

#include"coral/heli/coral_oleo.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

oleo::oleo(const model &m, int a, const Vec3 &pa, int b, const Vec3 &pb, const oleo_settings &o, const std::string &name)
    : name_(name), a_(a), b_(b), o_(o)
{
    auto fail = [&](const std::string &why) {throw std::runtime_error("coral::oleo " + name_ + ": " + why);};
    if(a_ == b_) fail("the two ends must be on different bodies");
    if(!(o_.F0 > 0.0) || !(o_.stroke > 0.0) || !(o_.H > o_.stroke)) fail("F0 > 0, stroke > 0 and a gas column longer than the stroke");
    if(o_.C < 0.0 || o_.Fc < 0.0 || !(o_.n >= 1.0)) fail("C and friction must not be negative, n >= 1");
    sa_ = m.body(a_).to_body(pa);
    sb_ = m.body(b_).to_body(pb);
    if(o_.L0 < 0.0) o_.L0 = (pb - pa).norm();
    if(!(o_.L0 > o_.stroke)) fail("the points must be further apart than the stroke");
    if(o_.C_rebound < 0.0) o_.C_rebound = o_.C;
    if(o_.k_stop < 0.0) o_.k_stop = 1000.0*o_.F0;
}

double oleo::force(double s, double sd) const
{
    const double chi = 1.5;                     // [s/m] of the stops: no jump when the strut reaches them
    double F = o_.F0;
    if(s > 0.0) F *= std::pow(o_.H/(o_.H - std::min(s, o_.stroke)), o_.n);
    F += (sd > 0.0 ? o_.C : o_.C_rebound)*sd*std::fabs(sd) + o_.Fc*std::tanh(sd/0.01);
    if(s < 0.0) F += o_.k_stop*s*std::max(0.0, 1.0 - chi*sd);
    if(s > o_.stroke) F += o_.k_stop*(s - o_.stroke)*std::max(0.0, 1.0 + chi*sd);
    return F;
}

void oleo::compression(const model &m, double &s, double &sd) const
{
    const rigid_body &A = m.body(a_), &B = m.body(b_);
    const Vec3 d = B.point(sb_) - A.point(sa_);
    const double L = d.norm();
    s = o_.L0 - L;
    sd = -(B.point_velocity(sb_) - A.point_velocity(sa_)).dot(d/L);
}

void oleo::eval(const model &m, double, VecX &f) const
{
    double s, sd;
    compression(m, s, sd);
    const Vec3 pa = m.body(a_).point(sa_), pb = m.body(b_).point(sb_);
    const Vec3 F = force(s, sd)*(pb - pa).normalized();
    m.add_force(f, a_, pa, -F);
    m.add_force(f, b_, pb, F);
}

void oleo::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_s");
    c.push_back(name_ + "_F");
}

void oleo::channel_values(const model &m, double, std::vector<double> &v) const
{
    double s, sd;
    compression(m, s, sd);
    v.push_back(s);
    v.push_back(force(s, sd));
}

}
