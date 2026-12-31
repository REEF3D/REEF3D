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

#ifndef CFD_PRESS_TIME_H_
#define CFD_PRESS_TIME_H_

class lexer;

//  The time of the pressure of the CFD solver at the end of a step.
//
//  The projection of the last stage gives the pressure that belongs to the free surface this stage
//  was computed with, not to the one at the end of the step.  Measured in a wave tank against the
//  surface at the same place (linear waves, two or three time steps):
//
//    N 40 5            one step, the level set moves after the projection     1    dt behind
//    N 40 3, 23, 33    the last stage of SSP-RK3 at t(n) + dt/2               1/2  dt
//    N 40 6            the full step with the forces of the half step         1/2  dt
//    N 40 2, 22        the last stage of SSP-RK2 at t(n) + dt                 0
//    N 40 4, 24        low-storage RK3                                        0
//    N 40 12, 13, 14, 44  the level set before the momentum                   0
//
//  PIC (F 81 1, 2): 1/2 where the particles move in the stages of SSP-RK3 (F 76 1 with N 40 3, 13, 23),
//  1 where they move after the momentum (N 40 2, 5, ..).  VOF (F 80): 0.
//  Without a free surface (from the scheme, not measured) it is the time of the velocities at the end of
//  the step that counts: N 40 5, 13 1/2, the others as above.
//
//  The point and pressure probes (P 61, P 64) and the forces (P 81, P 101) give their rows the time of
//  the pressure, simtime - lag dt.
//
//  With the subcycling (G 7 1) the pressure of a patch follows the pressure of the coarser level at its edges, in the
//  last step of the patch extrapolated by 1/4 of the step of that level (cfd_amr::pr_level, interp): on level l the lag
//  is less by (1 - 1/2^l)/2 of the step of level 0, N 40 5: 1, 3/4, 5/8, .., N 40 3: 1/2, 1/4, 1/8, ..  In the steps
//  with one time step for all levels (cfd_amr::step_small) it is the lag of level 0 with this small step.
//  N 40 2: the edges are extrapolated as with the others, the pressure of a patch is 1/2 (1 - 1/2^l) ahead of the surface
//  (measured, 0.5 on level 1); its rows keep the time of the end of the step.
//
//  The fields (P 10) and lines (P 62) keep the pressure as it is.

// the lag in steps
double cfd_press_lag(const lexer*);

// the lag on level lev as a part of that on level 0 (1 without the subcycling)
double cfd_press_part(const lexer*, int lev);

// cfd_amr::step_small: this step of the main loop is n steps of all levels together
void cfd_press_small(int n);

// the main loop: the step dt that is taken (dt_old is not always that: N 48 0 sets it to N 49, also where
// the mesh refinement took a shorter step)
void cfd_press_taken(double dt);

// the time of the pressure on level lev
double cfd_press_time(const lexer*, int lev=0);

// the row of the start of the run (count 0) is left out: the first step gives the row of that time
bool cfd_press_skip(const lexer*);

#endif
