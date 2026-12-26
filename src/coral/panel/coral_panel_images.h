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
// REEF3D::CORAL panel solver: a Rankine source panel with its images in the planes that bound the water: the ship's centre plane
// y = 0, the still water level z = 0, a flat sea bed z = -h and the two walls y = +-W/2 of a towing tank (dphi/dn = 0 on the bed
// and the walls). Used by the steady flow (coral_panel_resistance.h) and the seakeeping (coral_panel_rankine.h).
//
// Images in one plane are single panels. Between two planes they are rows without end: heights +-zeta + 2 m h (z = 0 and the
// bed), breadths +-y0 + j W (the walls). Of a row the three nearest are panels, the others the centroid's (bed_images,
// coral_panel_green.h, with W/2 for h along y).
// Bed and walls with z = 0: rows in both directions. The row in z of one lateral image falls to that of a line source (all of one
// sign: -2 ln R/h, R the horizontal distance) or to nothing (signs in turn) like exp(-pi R/h), exp(-pi R/(2 h)); the line sources
// along y sum to (pi/W) coth(pi (dx + i dy)/W).

#ifndef CORAL_PANEL_IMAGES_H_
#define CORAL_PANEL_IMAGES_H_

#include"coral/core/coral_types.h"
#include"coral/panel/coral_panel_mesh.h"

namespace coral
{
    // int dS/r of panel q (s) and its gradient at x (returned) with the images:
    //   py       parity of the image about y = 0 (0: none, not with tank)
    //   pz       parity of the image about z = 0 (0: none)
    //   h > 0    over a sea bed at z = -h
    //   tank > 0 between the walls y = +-tank/2 (odd in y, py -1: the signs of the images in turn)
    // self: x is the panel's centroid. Where all images have one sign (tank with py 1; h > 0 with pz 1) s is the sum less the
    // constant sum 1/(distance of the images), and with both h > 0 and pz 1 of no use at all; the gradient is exact
    Vec3 panel_images(const panel &q, const Vec3 &x, bool self, int py, int pz, double &s, double h = 0.0, double tank = 0.0);
}

#endif
