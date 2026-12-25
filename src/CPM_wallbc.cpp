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

#include"CPM.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"sediment_fdm.h"

// parcels in the first cell column at the in- and outflow boundaries are fixed (BEDBC),
// they retain the bed at the open boundaries; at an outflow only those below the brink level Q 92 (default 1e20:
// all): the bed ends at a brink there, the grains above it are free and leave over it (bedload_slide, the hops of
// the layer and boundcheck); Q 93 1: no grain is held at an outflow, the bed continues beyond the domain (the end
// column follows the column upstream of it: the slide sees a wall there, the grains leave by their hops and with the
// flow); Q 76 / Q 77: also the bed upstream of x = Q76 and downstream of
// x = Q77 (a non-erodible bed in a developing inflow: in the pipeline set-up the bed shear stress near the inflow
// was 1.2-2 times the threshold, the bed there eroded and the sand built up upstream of the pipe)
void CPM::wallbc(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    for(size_t n=0;n<P.index;n++)
    if(P.Flag[n]==ACTIVE)
    {
        i=pci(p,n,P.X[n]);
        
        const bool brink = p->Q93==1 || P.Z[n]>=p->Q92;
        
        if((i<=0 && p->nb1<0 && open_side[0]==1 && !(out_side[0]==1 && brink))
        || (i>=p->knox-1 && p->nb4<0 && open_side[3]==1 && !(out_side[3]==1 && brink))
        || P.X[n]<p->Q76 || P.X[n]>p->Q77)
        {
        P.Flag[n]=BEDBC;
        
        P.U[n] = P.V[n] = P.W[n] = 0.0;
        
        P.XRK1[n] = P.X[n];
        P.YRK1[n] = P.Y[n];
        P.ZRK1[n] = P.Z[n];
        
        P.URK1[n] = P.VRK1[n] = P.WRK1[n] = 0.0;
        }
    }
}
