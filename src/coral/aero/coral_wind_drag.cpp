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

#include"coral/aero/coral_wind_drag.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

member_wind_drag::member_wind_drag(std::vector<element> elements, std::shared_ptr<const wind_inflow> wind, double rho_air,
                                   const std::string &name)
    : elem_(std::move(elements)), wind_(std::move(wind)), rho_(rho_air), name_(name)
{
    for(const element &e : elem_)
        e.pts->point_coupling(bodies_, coords_);
    std::sort(bodies_.begin(), bodies_.end()); bodies_.erase(std::unique(bodies_.begin(), bodies_.end()), bodies_.end());
    std::sort(coords_.begin(), coords_.end()); coords_.erase(std::unique(coords_.begin(), coords_.end()), coords_.end());
}

// sink(element, F at point a, F at point b)
template<class Sink> void member_wind_drag::strips(const model &m, double t, Sink sink) const
{
    for(const element &e : elem_)
    {
        Vec3 pa, va, aa, pb, vb, ab;
        e.pts->point_state(m, e.a, pa, va, aa);
        e.pts->point_state(m, e.b, pb, vb, ab);
        const Vec3 d = pb - pa;
        const double L = d.norm();
        if(L <= 0.0)
            continue;
        const Vec3 ax = d/L;
        const int n = (int)e.D.size();
        Vec3 Fa = Vec3::Zero(), Fb = Vec3::Zero();
        for(int i=0; i<n; ++i)
        {
            const double s = (i + 0.5)/n;
            const Vec3 p = pa + s*d;
            if(p(2) < 0.0)
                continue;
            const Vec3 v = (1.0 - s)*va + s*vb;
            Vec3 w = wind_->velocity(p, t) - v;
            w -= w.dot(ax)*ax;
            const Vec3 F = 0.5*rho_*e.Cd[i]*e.D[i]*(L/n)*w.norm()*w;
            Fa += (1.0 - s)*F;
            Fb += s*F;
        }
        sink(e, Fa, Fb);
    }
}

void member_wind_drag::eval(const model &m, double t, VecX &f) const
{
    strips(m, t, [&](const element &e, const Vec3 &Fa, const Vec3 &Fb)
    {
        e.pts->add_point_force(m, e.a, Fa, f);
        e.pts->add_point_force(m, e.b, Fb, f);
    });
}

Vec3 member_wind_drag::total(const model &m, double t) const
{
    Vec3 F = Vec3::Zero();
    strips(m, t, [&](const element&, const Vec3 &Fa, const Vec3 &Fb) {F += Fa + Fb;});
    return F;
}

void member_wind_drag::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fx", "Fy", "Fz"})
        c.push_back(name_ + "_" + x);
}

void member_wind_drag::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const Vec3 F = total(m, t);
    for(int i=0; i<3; ++i) v.push_back(F(i));
}

}
