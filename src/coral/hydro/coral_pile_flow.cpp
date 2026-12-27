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
// REEF3D::CORAL: the flow around a vertical pile, see coral_pile_flow.h.

#include"coral/hydro/coral_pile_flow.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

pile_flow::pile_flow(double x, double y, double D) : x_(x), y_(y), R_(0.5*D)
{
    if(!(D > 0.0))
        throw std::runtime_error("coral::pile_flow: the diameter must be > 0");
}

void pile_flow::around(const Vec3 &p, Vec3 &u, Vec3 &du) const
{
    double x = p(0) - x_, y = p(1) - y_;
    double r2 = x*x + y*y;
    const double R2 = R_*R_;
    if(r2 < R2)
    {
        const double r = std::sqrt(r2);
        if(r > 0.0) {x *= R_/r; y *= R_/r;}
        else x = R_;
        r2 = R2;
    }
    const double a = R2/r2, b = 2.0*a/r2;      // R^2/r^2, 2 R^2/r^4
    const double ux = u(0), uy = u(1), s = ux*x + uy*y, sd = du(0)*x + du(1)*y;
    const double vx = ux + a*ux - b*s*x, vy = uy + a*uy - b*s*y;
    // the gradient of the disturbance, d w_i / d x_j = -b (U_i x_j + U_j x_i + s delta_ij) + 4 b s x_i x_j / r^2
    const double c = 4.0*b*s/r2;
    const double gxx = -b*(2.0*ux*x + s) + c*x*x, gyy = -b*(2.0*uy*y + s) + c*y*y, gxy = -b*(ux*y + uy*x) + c*x*y;
    du(0) += a*du(0) - b*sd*x + gxx*vx + gxy*vy;
    du(1) += a*du(1) - b*sd*y + gxy*vx + gyy*vy;
    u(0) = vx;
    u(1) = vy;
}

}
