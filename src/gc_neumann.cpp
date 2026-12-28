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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"ghostcell.h"
#include"lexer.h"
#include"field.h"
#include"vec.h"
#include"fdm.h"

void ghostcell::neumann(field& f, int gcv, int bc, int cs)
{
    // the cells beyond the face lie one stride apart
    if((cs==2 || cs==3) && p->j_dir!=1)
    return;
    
    if(cs<1 || cs>6)
    return;
    
    // the stride of the field itself: a grid of the mesh refinement has other sizes than p
    double *x0 = &f(i,j,k);
    double *x1 = &f(i + (cs==4) - (cs==1), j + (cs==2) - (cs==3), k + (cs==6) - (cs==5));
    const long s = x1-x0;
    const double val = *x0;
    
    for(int m0=1; m0<=margin; ++m0)
    x0[m0*s] = val;
}
