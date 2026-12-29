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

#ifndef POISSON_REGIONS_H_
#define POISSON_REGIONS_H_

class lexer;
class fdm;

// The closed regions of the CFD pressure correction (rows a->M in LOOP order, complete: called at
// the end of poisson_pcorr::start).
//
// A region is a set of cells connected through open faces (couplings of the matrix that are not
// zero).  Walls from the bed to the lid, closed gates and hollow solids (D 32, D 1 2, X 49, cells
// taken out by flag4) divide the domain into several.  Each region needs a fixed pressure of its
// own: an open boundary, the free surface of the single phase, or one cell that holds the level.
// poisson_pcorr sets one level for the whole domain, and none if there is an outflow anywhere.  A
// region without one is a singular block of the matrix, and with a net inflow (an inflow or a wave
// generation in front of a wall up to the lid) it has no solution at all: the residual could not
// fall, BiCGStab grew without bound and the first step ended with 1e7 m/s.
//
// Here every region without a fixed pressure gets one: the diagonal of one of its cells takes the
// size of a coupling once more, as the pinned lid face of a closed domain does.  A region without
// net inflow keeps its velocities (only the level of the pressure is set); with one, the surplus
// leaves through that cell, chosen in the lightest fluid (the air) and there at the top.  Nothing
// is changed where every region has its level.  Collective.  Returns the number of cells set.
int poisson_regions_pin(lexer*, fdm*);

#endif
