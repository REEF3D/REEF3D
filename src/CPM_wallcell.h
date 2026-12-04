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

#ifndef CPM_WALLCELL_H_
#define CPM_WALLCELL_H_

#include"CPM.h"
#include"lexer.h"

// a cell index outside the domain at a physical boundary (not a processor or periodic boundary);
// inline: it is called for every neighbour of every cell in the grid loops of CPM
inline bool CPM::wallcell(lexer *p, int ii, int jj, int kkk)
{
    if(perx!=1)
    if((ii<0 && p->nb1<0) || (ii>=p->knox && p->nb4<0))
    return true;
    
    if(p->j_dir==1 && pery!=1)
    if((jj<0 && p->nb3<0) || (jj>=p->knoy && p->nb2<0))
    return true;
    
    if((kkk<0 && p->nb5<0) || (kkk>=p->knoz && p->nb6<0))
    return true;
    
    return false;
}

#endif
