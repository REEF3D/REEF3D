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
// REEF3D::CORAL: the flow under a thin sheet on the still water surface, linear potential flow: the operator S from the
// surface potential phi on the facets of the sheet (constant per facet, zero on the free surface around it) to the
// vertical velocity w = dphi/dz of the facets,  w = S phi,  the Dirichlet-to-Neumann operator |k| tanh(|k| h).
// A constant potential of a facet is a sheet of doublets; its velocity in the plane is the finite part of
// -1/(2 pi) int dA/r^3, exact for a polygon as a sum over its sides (in 2D -1/pi int dx/x^2), and the depth adds the
// images at the distances 2 n h with alternating sign.
// Its inverse is the added mass of the sheet at infinite frequency: a pressure p = -rho dphi/dt goes with the
// acceleration w' = -S p/rho, so that  M_a = rho A S^-1  (A: the areas).  Unit test: the flat strip of half width a has
// the heave added mass rho pi a^2/2 per length and the disc of radius a 4/3 rho a^3 (half of those in open water).

#ifndef CORAL_SHEET_FLOW_H_
#define CORAL_SHEET_FLOW_H_

#include"coral/core/coral_types.h"
#include<vector>

namespace coral
{
    // corners: per facet its polygon (x, y; counter-clockwise or not); depth <= 0: infinite; strip: a sheet that spans a
    // two-dimensional flow (x, z), the facets their ranges in x
    MatX sheet_flow(const std::vector<std::vector<Eigen::Vector2d>> &corners, double depth, bool strip);
}

#endif
