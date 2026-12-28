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

// The disturbance of a ship beside a quay in the water of a passing ship (hull_flow ... quay <y0>).
//
// A ship that sways beside a wall pumps the water of the gap below her keel: her added mass A22 is large. The water of a
// passing ship does not do that. Its flow across the ship is zero at the quay and grows with the distance from it,
//   v(x,y) = v_c(x) (y - y0)/(y_c - y0),   v_c on the ship's centre line y_c,
// so the side towards the quay meets water at rest; and the flow along the ship, u(x), is no longer symmetric for the
// ship and its image: it pushes her off the quay or towards it. The forces of the disturbance follow from the potentials
// phi_k of the ship's own surge, sway and yaw (Haskind; Green's theorem):
//   F_k = sum over the strips of  Wv_k dv_c/dt + Wu_k du/dt,
//   Wv_k = -rho int phi_k n_y (y - y0)/(y_c - y0) dS,   Wu_k = -rho int phi_k n_x dS   (over the strip)
// phi_k for long waves: a rigid water surface, source panels on the hull, images in the surface, the bed and the quay. In
// open water Wv_2 adds up to A22, Wu_1 to A11 and the cross terms are zero: hull_flow without a quay.
// Checked against the exact flow of both hulls and model tests: CORAL/validation/110.

#ifndef CORAL_PANEL_HULL_QUAY_H_
#define CORAL_PANEL_HULL_QUAY_H_

#include"coral/hydro/coral_hull_flow.h"
#include"coral/panel/coral_panel_mesh.h"
#include<vector>

namespace coral
{
    // struct quay_weights: hydro/coral_hull_flow.h. mesh: the wetted hull, bow along x, amidships at x = 0, centre line
    // y = 0, z = 0 the water surface; the quay at y = yq (< 0 or > 0, outside of the hull) in these axes; x: the stations,
    // evenly dx apart
    quay_weights hull_beside_quay(const panel_mesh &mesh, double depth, double yq, const std::vector<double> &x, double dx);
}

#endif
