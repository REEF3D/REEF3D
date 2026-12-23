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

#include"coral/hydro/coral_ship_sections.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

double ship_sections::beam() const
{
    double m = 0.0;
    for(double v : b) m = std::max(m, v);
    return m;
}

double ship_sections::volume() const
{
    double V = 0.0;
    for(double v : S) V += v*dx;
    return V;
}

double ship_sections::waterplane() const
{
    double A = 0.0;
    for(double v : b) A += v*dx;
    return A;
}

ship_sections ship_sections::simple(double L, double B, double T, double Cb, int n)
{
    if(!(L > 0.0) || !(B > 0.0) || !(T > 0.0) || !(Cb > 0.2) || Cb > 1.0 || n < 3)
        throw std::runtime_error("coral::ship_sections: length, beam, draft > 0, 0.2 < Cb <= 1, at least 3 sections");
    double Le = 1.5*L*(1.0 - Cb), p = 2.0;
    if(Cb < 2.0/3.0)
    {
        Le = 0.5*L;
        p = Cb/(1.0 - Cb);
    }
    ship_sections s;
    s.dx = L/n;
    s.draft = T;
    // the mean of S over each strip (the volume to the end shape's own integral, any n)
    auto prim = [&](double x)      // int_0^x S/(B T) dx' from amidships forward, x >= 0
    {
        const double x0 = 0.5*L - Le;
        if(x <= x0 || Le <= 0.0) return x;
        const double u = std::min((x - x0)/Le, 1.0);
        return x0 + Le*(u - std::pow(u, p + 1.0)/(p + 1.0));
    };
    auto P = [&](double x) {return x >= 0.0 ? prim(x) : -prim(-x);};
    for(int i=0; i<n; ++i)
    {
        const double a = -0.5*L + i*s.dx, f = (P(a + s.dx) - P(a))/s.dx;
        s.x.push_back(a + 0.5*s.dx);
        s.S.push_back(f*B*T);
        s.b.push_back(f*B);
        s.z.push_back(-0.5*T);
    }
    return s;
}

}
