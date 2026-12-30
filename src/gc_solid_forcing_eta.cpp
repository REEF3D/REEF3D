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
Authors: Hans Bihs
--------------------------------------------------------------------*/

#include"ghostcell.h"
#include"lexer.h"
#include"fdm.h"

// The two columns of the solid behind a wall take the value of the water in front of it. A solid that is one column wide (the
// nose of a pier, the edge of a pile) has the water of its other side in the second one: that column keeps its own value.
// It was overwritten at every update of the ghost cells: its water level followed the other side of the solid, water got lost
// or was added there.
namespace
{
    inline bool water_column(lexer *p, int i, int j, int k)
    {
        const int marge = increment::marge;
        
        return p->DF[IJK]>0 && p->flagslice4[IJ]>0;
    }
}

void ghostcell::solid_forcing_eta(lexer *p, slice &f)
{
    if(p->A516==3 || p->A516==4)
    GCSLDFETA4LOOP
    {
    i=p->gcsldfeta4[n][0];
    j=p->gcsldfeta4[n][1];

        if(p->gcsldfeta4[n][3]==1)
        {
        f(i-1,j)=f(i,j);
        
        if(!water_column(p,i-2,j,p->knoz-1))
        f(i-2,j)=f(i,j);
        }

        if(p->gcsldfeta4[n][3]==4)
        {
        f(i+1,j)=f(i,j);
        
        if(!water_column(p,i+2,j,p->knoz-1))
        f(i+2,j)=f(i,j);
        }

        if(p->gcsldfeta4[n][3]==3)
        {
        f(i,j-1)=f(i,j);
        
        if(!water_column(p,i,j-2,p->knoz-1))
        f(i,j-2)=f(i,j);
        }

        if(p->gcsldfeta4[n][3]==2)
        {
        f(i,j+1)=f(i,j);
        
        if(!water_column(p,i,j+2,p->knoz-1))
        f(i,j+2)=f(i,j);
        }
	}
}

void ghostcell::solid_forcing_bed(lexer *p, slice &f)
{   
    GCSLDFBED4LOOP
    {
    i=p->gcsldfbed4[n][0];
    j=p->gcsldfbed4[n][1];
    
    

        if(p->gcsldfbed4[n][3]==1)
        {
        f(i-1,j)=f(i,j);
        
        if(!water_column(p,i-2,j,0))
        f(i-2,j)=f(i,j);
        }

        if(p->gcsldfbed4[n][3]==4)
        {
        f(i+1,j)=f(i,j);
        
        if(!water_column(p,i+2,j,0))
        f(i+2,j)=f(i,j);
        }

        if(p->gcsldfbed4[n][3]==3)
        {
        f(i,j-1)=f(i,j);
        
        if(!water_column(p,i,j-2,0))
        f(i,j-2)=f(i,j);
        }

        if(p->gcsldfbed4[n][3]==2)
        {
        f(i,j+1)=f(i,j);
        
        if(!water_column(p,i,j+2,0))
        f(i,j+2)=f(i,j);
        }
	}
}
