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

#ifndef TURB_SINGLE_H_
#define TURB_SINGLE_H_

#include<initializer_list>
#include<vector>

class lexer;
class fdm;
class ghostcell;
class field;

// F 41 1, 2 and F 81 1: the turbulence models of the single phase (level set or particles). The air has no flow of its own: its
// velocities are those of the water extended over 3 layers and 0 beyond, and the inflow blows into air at
// rest. The models took that jump for shear and produced turbulence from it, which spread into the water:
// k in an open channel 30 to 60 times that of two phases, up to 1e7 m2/s2, and velocity peaks of 10 times
// the flow where it broke down (validation CFD AMR speed/35). Here the air takes no part in the model, and
// the free surface has no flux of turbulence (zero gradient).
bool turb_single(lexer*);

// the rows of the cells in the air of a transport equation (after its sources and boundary rows, before the
// solve): the value of the cell as it is (that extended from the water in the last step)
void turb_single_rows(lexer*, fdm*, field&);

// the values of the water extended into the air: 3 layers of cells, the mean of the known neighbours as
// cfd_singlephase::extend for the velocities, 0 beyond
void turb_single_extend(lexer*, fdm*, ghostcell*, std::initializer_list<field*>, int gcv=24);


// the mask of the cells in the air for air_skip (air_skip.h; m: its storage), nullptr without the single phase.
// inside: also those in the solids of the direct forcing (false for the eddy viscosity: the extension leaves
// them alone)
const unsigned char* turb_single_air(lexer*, fdm*, std::vector<unsigned char> &m, bool inside);

#endif
