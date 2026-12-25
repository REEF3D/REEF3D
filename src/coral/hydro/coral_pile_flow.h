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
// REEF3D::CORAL: the flow around a vertical pile (a monopile) at the cables and lines beside it. The water that would be
// there without the pile, waves and current with the horizontal velocity U and acceleration A, goes around the circle of
// the radius R as potential flow (x: the horizontal distance vector from the axis, r its length):
//   u = U + R^2 [U / r^2 - 2 (U . x) x / r^4]
// still in front of and behind the pile, twice as fast at its sides, the same for A; plus the convective acceleration
// (u . grad) u. The vertical velocity stays. Holds for waves long against the pile (k R < 0.3 or so: no diffraction) that
// move the water less than a few diameters (KC < 6 or so: little separation), and in a current in front of and beside the pile;
// behind it the wake is slower and unsteady, which is not in here. Without the horseshoe vortex in the bed's boundary layer.

#ifndef CORAL_PILE_FLOW_H_
#define CORAL_PILE_FLOW_H_

#include"coral/core/coral_types.h"

namespace coral
{
    class pile_flow
    {
    public:
        // the axis at (x, y), the diameter D
        pile_flow(double x, double y, double D);
        // the undisturbed velocity u and acceleration du at the point p become those around the pile (a point inside the
        // pile: those at its wall)
        void around(const Vec3 &p, Vec3 &u, Vec3 &du) const;
        double x() const {return x_;}
        double y() const {return y_;}
        double radius() const {return R_;}
    private:
        double x_, y_, R_;
    };
}

#endif
