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

#ifndef WALL_CUT_H_
#define WALL_CUT_H_

#include<vector>

class lexer;
class fdm;
class field;

// D 1 2 with the wall law (B 10): the wall in the cut cells.  The difference of the open fractions of the two faces of a cell
// in a direction is the area of the wall in the cell across that direction, S_d (the faces around a cell and the wall close
// a volume), so S has the area and the normal of the wall, wherever it cuts the grid.  Every cell gives half of
// its wall to each of its two faces of component c, all to one if the other is closed:
//
//   du_c/dt = - |Ut| Ut_c / u+^2  A/V,    Ut the velocity along the wall, V the full cell (as the momentum equation)
//
// The cut face holds the part o of the full cell only: with this alone (1-o) of the stress would be lost.  The next face away
// from the wall takes it, so that the water loses rho Ut^2/u+^2 A in all, without a limit of the time step from the small
// cells.  Ut: o of the velocity of the cut face and 1-o of that of the next one.
//
// A wall on the faces of the grid gives the wall law of the direct forcing faces (bcmom::wall_law_u, _v, _w).

struct cut_wall
{
    int i,j,k;          // the face of component c (the position of u, v, w)
    int cs;             // the side of the cell on which the wall lies (1 to 6)
    bool plane;         // on the faces of the grid
    double n[3];        // normal, into the fluid
    double o;           // the open part of the face; the rest of the stress goes to
    int di,dj,dk;       // the next face away from the wall
    double w0, w1;      // A/V [1/m] of the face, (1-o) A/V of the next one (0: not a face of this grid)
    double z;           // distance of the velocity from the wall
};

// the solids and the bed are cut cells
bool wall_cut_active(lexer*, fdm*);

void wall_cut_list(lexer*, fdm*, int c, std::vector<cut_wall>&);

// |Ut| Ut_c at the face, b the component c, vel the three components
double wall_cut_square(lexer*, fdm*, const cut_wall&, int c, field &b, field *const *vel);

#endif
