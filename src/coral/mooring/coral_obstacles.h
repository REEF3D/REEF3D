/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
// REEF3D::CORAL: bodies under and beside the dynamic lines (rocks of a scour protection), on which a line lies, along
// which it slides and which it pushes away. The lines (coral_mooring_obstacles.cpp) ask at the start of a step for the bodies
// near them, take their surfaces over the step as planes that move with the bodies, and give back the impulse of the
// step when it has converged. The bodies move after the lines (rock_bed, coral/rock: REEF3D::DEM).

#ifndef CORAL_OBSTACLES_H_
#define CORAL_OBSTACLES_H_

#include"coral/core/coral_types.h"
#include<vector>

namespace coral
{
    // the surface of body id near a point x of the axis of a tube of radius r
    struct obstacle_contact
    {
        int id = -1;
        Vec3 n = Vec3::UnitZ();        // from the body to the tube
        Vec3 xb = Vec3::Zero();        // the point of the surface
        Vec3 v = Vec3::Zero();         // its velocity
        double gap = 0.0;              // between the surfaces (< 0: they overlap)
    };

    class line_obstacles
    {
    public:
        virtual ~line_obstacles() = default;
        // the bodies with a gap below margin to a tube of radius r whose axis goes through x (appended)
        virtual void find(const Vec3 &x, double r, double margin, std::vector<obstacle_contact>&) const = 0;
        // the height of the axis of a tube of radius r that lies on the bodies at (x, y); -1e30: none there
        virtual double top(double x, double y, double r) const = 0;
        // the impulse P [N s] of a line on body id at xb over the converged step dt; c [N s/m]: how much the force there changes
        // with the velocity of the body (damping + stiffness times dt), which the line has taken from the start of the step
        virtual void push(int id, const Vec3 &P, const Vec3 &xb, double dt, double c) = 0;
    };
}

#endif
