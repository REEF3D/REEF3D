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
#include"coral/io/coral_hull_place.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

hull_place place(const hull_potential &hull, const prop_load &prop, const std::string &who)
{
    hull_place p;
    const prop_geometry &g = prop.flow().geometry();
    const double R = g.tip_radius();
    p.o = prop.there(Vec3::Zero());
    for(int k = 0; k < 3; ++k) p.A.col(k) = prop.turned(Vec3::Unit(k));
    if(hull.mirror() && !(p.o.z() + R < 0.0)) throw std::runtime_error(who + ": the propeller is not below the water, z = 0");
    const int n = hull.size();
    p.X.resize(n);
    p.Y.resize(n);
    p.in.assign(n, 0.0);
    const double ahead = g.blade_grid(8, 4).at(8, 0).x();       // leading edge of the root
    int in = 0;
    for(int i = 0; i < n; ++i)
    {
        p.X[i] = p.A.transpose()*(hull.at(i).c - p.o);
        p.Y[i] = p.A.transpose()*(below(hull.at(i).c) - p.o);
        // in the water that the blades sweep, or through their plane; the end of the boss may lie inside the hub
        const panel &q = hull.at(i);
        double lo = 1e30, hi = -1e30, ra = 1e30, rb = 0.0;
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 Q = p.A.transpose()*(q.v[k] - p.o);
            const double r = std::hypot(Q.y(), Q.z());
            lo = std::min(lo, Q.x()); hi = std::max(hi, Q.x()); ra = std::min(ra, r); rb = std::max(rb, r);
        }
        const double hub = 1.5*g.root_radius();
        in += lo < 0.05*R && hi > -0.05*R && ra < R && rb > hub;
        if(hi > ahead && std::hypot(p.X[i].y(), p.X[i].z()) < hub) p.in[i] = lo >= ahead ? 1.0 : (hi - ahead)/(hi - lo);
    }
    if(in) throw std::runtime_error(who + ": the hull reaches into the disc of the propeller (" + std::to_string(in) + " panels)");
    return p;
}

}
