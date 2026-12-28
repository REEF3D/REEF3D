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
// REEF3D::CORAL panel solver: the control surface of the mean drift fitted to a hull that lies close to others
// (side-by-side ships, a crane vessel and its barge), where a circular cylinder about the body reaches its neighbour.
//
// The surface is a vertical wall over a convex outline in the plan, closed by a flat bottom below the hull (or by the sea
// bed). The outline: 12 half planes, 30 deg apart and turned with the narrowest rectangle about the body, at the distance
// 'margin' from it, cut by one line for each other body: the line half way between the two where they are closest. Bodies
// whose outlines (convex hulls in the plan) overlap have no such line.
//
// The hull's sources are constant over its panels, so that the field near it has the panels' scale; the quadrature
// elements (Gauss, 4 x 4 on the wall, 7 points on the triangles of the bottom) are therefore at most 1.5 times as large as
// their distance from the nearest panel, and resolve the wave length.

#ifndef CORAL_PANEL_CONTROL_H_
#define CORAL_PANEL_CONTROL_H_

#include"coral/panel/coral_panel_mesh.h"
#include<array>
#include<vector>

namespace coral
{
    struct control_point
    {
        Vec3 x, n;              // the point and the normal out of the volume about the body
        double w = 0.0;         // weight: area, for the waterline length
        int kind = 0;           // 0 wall or bottom, 1 waterline, 2 a damping lid on the free surface inside the volume
        double eps = 0.0;       // the lid's damping
    };
    typedef std::vector<std::array<double,2>> plan_polygon;      // convex, counter-clockwise

    // the outline of the control surface of body b; throws if another body's outline overlaps the body's
    plan_polygon control_outline(const panel_mesh &m, int b, double margin);
    // the points on the wall and the bottom at zb (none if bed) and along the waterline; k the wave number
    std::vector<control_point> control_points(const panel_mesh &m, const plan_polygon &outline, double zb, bool bed, double k);
    // the parts of the damping lids (panel::gap > 0) inside of the outline, one point each (all of them without an outline)
    std::vector<control_point> lid_points(const panel_mesh &m, const plan_polygon *outline);
}

#endif
