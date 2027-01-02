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

#ifndef CFD_POCKET_H_
#define CFD_POCKET_H_

#include<vector>
#include<array>
#include<functional>

class lexer;
class fdm;
class ghostcell;
class momentum;
class cfd_amr;
class field;

// F 41 2: the single-phase level set (F 41 1) with the closed air pockets. The air that is not
// connected to the atmosphere has a uniform pressure, adiabatic:
//
//   p = p_ref ((m / V)^gamma - 1)     (gauge; p_ref W 36, gamma W 33)
//
// with m the volume the air of the pocket would have at p_ref (its mass) and V its volume.
//
// Once per step, before the momentum, the cells in the air (phi < 0) of the leaf cells of all grids
// (not inside the solids and the topography) are labelled into connected components, across the
// ranks, the sibling patches and the patch edges.
// The component with the largest volume is the atmosphere (p = 0), as are those with fewer than 25
// (2D) or 125 (3D) cells in the air (not resolved).
//
// A pocket takes the mass and the volume of the pockets of the last labelling it overlaps (each
// shared by the overlaps of its cells), and the air of the atmosphere it overlaps at p_ref: a new
// pocket has p = 0, two pockets that merge add their masses, one that splits shares its mass.
// The volume of a pocket then changes with the flux of the water across its surface (the faces
// between its cells and the cells in the water, the velocity of the last step), drawn towards the
// volume of its level set by 2 % per step: the level set of a small pocket loses volume in the
// transport and the reinitialisation, which would read as compression; the flux alone drifts by
// some % within a second where the pocket is 8 cells across.
//
// The pressure follows its target from m and V with the factor 1/(1+G), G = gamma (p + p_ref) dt^2
// A^2 / (2 rho V^2), A the area of the surface in the water: the pressure of the pocket acts on the
// water of the next step, explicit. G estimates the gain of the loop pressure -> flux -> volume ->
// pressure over a step (the water around the pocket moved over a length 2 V / A); for G > 1 the
// explicit coupling would oscillate (small pockets, large steps), the factor makes it implicit
// there. A large pocket has G << 1. A pocket next to the surface of the atmosphere moves the water
// between them, a shorter length and a larger true gain: the coupling is not implicit then
// (validation 89, the bays of a deck).
//
// With the surface of the particles (F 81 1) the length of the water is not estimated: pocket_mobility solves the
// potential in the water, 1 in the pockets and 0 in the atmosphere, for the flux S that a pressure of the pocket
// drives (dQ = dt/rho S dp).  Under a plunging breaker the estimate A^2/V was 3 to 11 times that, and the pocket
// rang with a growing amplitude (a wave of 5 cm: up to 50 kPa).  The pressure p and the volume V at a part th
// of the coming step are solved together,
//
//   V = V_now + th (dt Q + c (p - p_old/2)),   p = p_ref ((m/V)^gamma - 1),
//   c = 1.5 dt^2 S/rho,   G = gamma (p_old + p_ref) c/V_now,   th = G/(1/2 + G),
//
// Q the flux of the water.  G is about (omega dt)^2 of the pocket as a spring for the water around it: explicit for
// a pocket that is resolved in time (th -> 0: it oscillates nearly without damping, 1 % per step for G = 0.15),
// implicit and damped for a small one at a large step.  Q as it is, not extrapolated, the factor 1.5 and the half
// of the old pressure: the step is then stable for a response of the water of up to 3 times S (linear analysis);
// with 2 Q - Q_old and p - p_old it was for 1/2 to 1.1 times S only, beyond it grew by up to 15 % per step.  (With the level set the lag of the factor above filters the noise of the
// flux: a U-tube with N 40 5 oscillated by 1000 Pa without it, 170 Pa with it.)
//
// PIC, a change of the volume by more than a tenth within one step: the film around the pocket has broken, or a
// piece has left or come.  The rest beyond the tenth passes with air at the pressure of the pocket (its mass
// changes with it); taken as compression it gave up to 50 kPa for a few steps.
//
// The limit of 25 cells holds for PIC as well: with 9 the pieces of a breaking pocket gave 15 kPa, with 4 80 kPa,
// and the run-up of the waves behind it was the same (PICFSF/validation/49).
//
// PIC, air under a ceiling: a component with a solid above at least a quarter of its cells is a pocket down to 3 (2D)
// or 9 (3D) cells. In open water a bubble below the limit can count as atmosphere; under a deck or a parapet the last
// layer of air then vanished, and the water met the ceiling within one step with a pressure that grew with 1/dt: a
// cushion of 24 cells, 47 kPa on 1 cm cells and 300 kPa on 2.5 mm, against 9 kPa with the air resolved and 16 kPa
// with it kept on 1 cm (PICFSF/validation/51).
//
// The volume of a component for the labelling: the cells in the air with the fraction 1/2 - phi/h
// (at most 1), and the cells in the water next to them with the same fraction, h the mean spacing.
//
// The pressure is the value at the surface in the ghost fluid method (pic_gfm_grad of the
// pressure, the predictor) and the pressure of the cells in the air (presscorr); the projection
// keeps it (its correction is 0 at the surface).
//
// PIC single phase (F 81 1 with F 41 2): the same, the air are the cells below the level set from which a
// cell counts as water (pic_gfm_wet_level), the volume that of the surface of the particles
// (pic_f_pocket.cpp). With the mesh refinement the fields of PIC on all grids (pic_f_amr::pockets,
// cfd_amr::pocket_grids), with static patches.
//
// The log: REEF3D_Log/REEF3D_CFD_Pockets.dat, the number of pockets and the volume of the level set,
// the volume and the pressure of the five largest per step.
// With the environment variable REEF3D_POCKET_DIAG set, rank 0 prints every pocket each step (its
// cells, volumes, flux, area, mobility S, mass, pressures, gain and overlaps).

// a grid of the labelling: its cells in the list (i,j,k; the leaf cells, fluid)
struct cfd_pocket_grid
{
    lexer *p;
    fdm *a;
    field *lab,*pid,*pa;    // labels, pocket and its pressure per cell (cfd_singlephase, pic_f)
    std::vector<std::array<int,3>> cells;
};

// two leaf cells next to each other across a patch edge: grid (index in the grid list) and cell;
// 1 the fine cell, 2 the coarse one at its side dir (+1, -1) along d; the velocity of the fine face
// (along +d) and its area
struct cfd_pocket_edge
{
    int g1, c1[3];
    int g2, c2[3];
    int d, dir;
    double uf, af;
};

// once per step before the momentum (driver_loop_cfd): level 0 alone or all grids of the mesh
// refinement (cfd_amr::pocket_grids)
void cfd_pocket_update(lexer*, fdm*, ghostcell*, momentum*, cfd_amr*);

// checkpoints (P 48, I 45) and the steps that are repeated (N 66): the pockets of the last labelling and the step that followed it; the pocket
// of the cells is a field of the grid
void cfd_pocket_ckpt_state(std::vector<double>&);
void cfd_pocket_ckpt_restore(const std::vector<double>&);

// one grid (level 0) with its fields lab, pid, pa: the level set without mesh refinement, PIC
void cfd_pocket_single(lexer*, fdm*, ghostcell*, field &lab, field &pid, field &pa);

// the labelling, the volumes and the pressures. exchange(k): the values of the ghost cells of all
// grids from their neighbours (the other ranks, the sibling patches; not across the patch edges),
// k 0 the labels (lab), k 1 the pocket and its pressure (pid, pa)
void cfd_pocket_core(lexer*, std::vector<cfd_pocket_grid>&, const std::vector<cfd_pocket_edge>&, const std::function<void(int)>&);

#endif
