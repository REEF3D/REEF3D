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

#ifndef SOLID_FORCING_CELLS_H_
#define SOLID_FORCING_CELLS_H_

#include<vector>

class lexer;
class fdm;

// One rank: ghostcell::solid_forcing would write no field, and its force is u -= w u in the cells l of the three
// components with the weights w (as fields) - solids and a bed that have not moved since its last call. gen counts
// the changes of the lists. false: it does more, or there is no such cell (ghostcell::solid_forcing_idle)
bool solid_forcing_cells(lexer *p, fdm *a, const std::vector<int>* (&l)[3], const double* (&w)[3], long &gen);

#endif
