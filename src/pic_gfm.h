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

#ifndef PIC_GFM_H_
#define PIC_GFM_H_

#include<functional>

class lexer;
class fdm;
class field;

// PIC single phase (F 81 1, PICIN): the pressure only in the water (pic_gfm_water), p = 0 at the free
// surface by the ghost fluid method (Gibou et al. 2002): across a face to a cell in the air the
// pressure of the ghost is p_i (theta - 1)/theta, theta = phi_i/(phi_i - phi_air) the distance
// to the surface in the spacing, at least PIC_GFM_THETA (the single-phase level set, F 41 1, 2,
// and the composite projection of the mesh refinement, pic_gfm_theta)

const double PIC_GFM_THETA = 0.05;

// F 81 1: a cell in the water for phi >= PIC_GFM_WET h (h the mean spacing). A cell with the
// surface just above its centre counts as air, and the surface is placed beyond it from the cell
// below (theta from about PIC_GFM_WET to 1 + PIC_GFM_WET): the position of the surface is then
// continuous when phi of a cell changes sign. With the cells in the water at phi >= 0 and theta at
// least 0.05 (patch 0009), still water whose surface lay at the centres of the cells (phi = 0 within
// the noise of the particles) flipped between two surfaces 0.05 h apart, column by column, and moved
// at 2-4 cm/s. The single-phase level set (F 41 1, 2): phi >= 0, as before
const double PIC_GFM_WET = 0.01;

bool pic_gfm_water(lexer*, fdm*, int, int, int);

// a cell of the fluid, around the grid as well: across a periodic side (C 21, C 22, C 23) the ghost cells are
// the cells of the other side, though their flag is that of a boundary
bool pic_gfm_fluid(lexer*, int, int, int);
class ghostcell;
// the values f of the cells (4) or faces (1, 2, 3) around the grid from the neighbouring ranks and across the
// periodic sides, without the boundary values
void pic_gfm_exchange(lexer*, ghostcell*, field&, int);

// the level set from which a cell counts as water in the ghost fluid method of grid p: F 81 1
// PIC_GFM_WET h, F 41 1 F 66 h (h the mean spacing of the grid; 0 by default)
double pic_gfm_wet_level(lexer*);

// F 66: set once by driver_logic_cfd for the single-phase level set (F 41 1)
void pic_gfm_wet41(double);

// the same level for the sign tests of the single-phase level set outside pic_gfm (the extension of
// cfd_singlephase, the faces of the patch edges): F 66 h, 0 with F 81 1 (as before there)
double pic_gfm_wet41_level(lexer*);

// the single phase with p = 0 at the free surface by the ghost fluid method: PIC single phase (F 81 1)
// or the single-phase level set (F 41 1, cfd_singlephase.h)
bool gfm_single(lexer*);

// the Poisson matrix (poisson_pcorr): rows of the cells in the air p = 0, the faces of the water
// to them with the diagonal 1/theta
void pic_gfm_matrix(lexer*, fdm*);

// theta of the ghost fluid method: the distance from the cell centre in the water (level set fin)
// to the surface, in the spacing to the centre in the air (fout), at least PIC_GFM_THETA
double pic_gfm_theta(double fin, double fout);
// the same with the limit of the single phase of the run (F 81 1: 1e-3, pic_gfm_water)
double pic_gfm_theta(lexer*, double fin, double fout);

// the composite projection of the mesh refinement (cfd_amr, F 41 1): the faces at the patch edges
// are assembled by the composite operator, with the ghost fluid method across them there.
// pic_gfm_matrix leaves the faces for which keep(p,i,j,k,s) is true (s: 0 +i, 1 -i, 2 +j, 3 -j,
// 4 +k, 5 -k); nullptr: none
void pic_gfm_keep(const std::function<bool(lexer*,int,int,int,int)> *keep);

// F 41 2, the closed air pockets (cfd_pocket.h): the pressure of the air at the surface is that of the
// pocket of the cell in the air (0 in the atmosphere). pic_gfm_air_field registers the field of these
// pressures of a grid (cfd_singlephase::pa; lexer nullptr: removes the field); pic_gfm_air the value of
// a cell (0 without a field)
void pic_gfm_air_field(lexer*, field*);
double pic_gfm_air(lexer*, int, int, int);

// the gradient of the pressure across the face from (i,j,k) in the direction (di,dj,dk), spacing dx.
// For the pressure (a->press) the surface has the pressure of the air pocket (F 41 2, pic_gfm_air);
// for the correction (pcorr) 0: the projection keeps it
double pic_gfm_grad(lexer*, fdm*, field&, int, int, int, int, int, int, double);

// the density of the fluid at a point, for the pressure gradient at the hull of a floating body (6DOF_obj_forces_stl,
// 6DOF_obj_cfd_addedmass). Two phases: a->ro. Single phase (F 81 1): the air has the density of the water
// there (W 3 = W 1) but no pressure, so a->ro gave the dry part of a hull the load of the water of the layer
// between the hull and the probe point; here 0 in the air, over one cell across the surface
double pic_gfm_density(lexer*, fdm*, double, double, double);

#endif
