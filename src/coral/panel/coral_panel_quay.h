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
// REEF3D::CORAL panel solver: a body beside a solid quay (hydro ... panel ... quay <y0>): a vertical wall along x at y = y0
// down to the bed, reflecting all waves. The wall is the plane of symmetry of the body and its mirror image: the
// two are solved as bodies of one problem, symmetric about the wall, and reduced to the body:
//   radiation    the image moves with the mirrored motion (surge, heave and pitch the same, sway, roll and yaw reversed):
//                A_ij = A_i,j + s_j A_i,N+j,  s = (1, -1, 1, -1, 1, -1); B and A_inf likewise
//   excitation   the incident wave of the heading beta and its reflection, the mirrored wave of -beta with the same phase at
//                the wall: X(beta) = exp(-i k y0 sin beta) (X'(beta) + X'(-beta)), X' with the origin at the wall; per unit
//                amplitude of the incident wave
//   drift, QTF   (difference frequency, the part quadratic in the first-order solution, near field) quadratic in the waves, so the
//                sum over the incident and the reflected wave of both waves of a pair:
//                T(w1, w2, b1, b2) = p1 conj(p2) sum_(s1, s2 = +-1) T'(w1, w2, s1 b1, s2 b2), p = exp(-i k y0 sin beta);
//                the body held or free (the image then has the mirrored mass properties and moves as the mirror image)
// The narrow gap between the hull and the quay needs panels about as small as the gap there; its water column resonates
// (short waves) with nothing but radiation to damp it, as in every potential-flow model: a damping lid (gap_lid) takes the losses in.

#ifndef CORAL_PANEL_QUAY_H_
#define CORAL_PANEL_QUAY_H_

#include"coral/hydro/coral_hydro_db.h"
#include"coral/panel/coral_panel_mesh.h"
#include"coral/panel/coral_panel_solver.h"

namespace coral
{
    // the mesh (all its bodies on one side of the wall, without lids) and the options as for panel_solver; lid: panels
    // inside the waterlines against irregular frequencies. The mean drift is the near field's on every opt.drift_method (the momentum
    // in the plan is not the hull's alone: the wall takes its part); not with qtf_potential, qtf_sum, interaction or generalized modes
    // (throws). A damping lid (panel_mesh::add_gap_lid before the call, between the hull and the wall or wider) is mirrored with the
    // hull; gap_file: the elevation on it (panel_solver::write_gap), the reflected wave included, per unit incident wave
    hydro_db solve_beside_quay(const panel_mesh &mesh, const panel_options &opt, double y0, bool lid, const std::string &gap_file = "");
}

#endif
