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

#ifndef OPEN_EDGE_H_
#define OPEN_EDGE_H_

#include"lexer.h"

// Is a boundary face an open edge, or the wall of a solid inside the grid that faces the same way?
//
// The flags open_xm, open_xp, open_ym, open_yp (iowave edges, B 520 methods 3-6), B 60 and B 98 / B 99 hold for a side
// of the grid. The boundary lists hold the faces of the solids as well (a breakwater, a pier), with the same cs: the lee
// side of a breakwater has cs 1 like the x- edge. Such a face is a wall, whatever its side of the grid is.

// 2D, entry of gcbsl4: cell i, j, side cs, code bc. An edge of B 520 is on the side of the grid, or has the code of an
// in- or outflow side (gcsl_setbc: 1, 6 inflow, 2, 7, 8 outflow; the open faces of the blocks, whose cells have no index
// in the whole grid). The faces of solids inside the grid have neither (code 21)
inline bool open_edge(const lexer *p, int cs, int bc, int i, int j)
{
    const int gi = p->origin_i+i, gj = p->origin_j+j;
    const bool io = bc==1 || bc==2 || bc==6 || bc==7 || bc==8;

    return (cs==1 && p->open_xm==1 && (io || gi==0))
        || (cs==4 && p->open_xp==1 && (io || gi==p->gknox-1))
        || (cs==3 && p->open_ym==1 && (io || gj==0))
        || (cs==2 && p->open_yp==1 && (io || gj==p->gknoy-1));
}

// NHFLOW, an x-face between the fluid cell gi (index in the whole grid) and the cell ijk behind it: the wall of a solid
// inside the grid, not on the side of the grid (cell ge) and without a mark of an in- or outflow or a patch (ioflow_gcio:
// IO 1, 2, 3). On the patches of the mesh refinement and the blocks gi is out of reach: their open faces have a mark,
// and there is no refinement next to an open side
inline bool solid_xface(const lexer *p, int ijk, int gi, int ge)
{
    return p->IO[ijk]==0 && gi!=ge;
}

#endif
