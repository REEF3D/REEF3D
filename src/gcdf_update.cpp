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
void gcbl_reset_all(lexer*);
#include"lexer.h"
#include"fdm.h"
#include"fieldint4.h"
#include"solid_aperture.h"
#include"solid_closed.h"

void ghostcell::set_DF(lexer *p, fdm *a)
{
    LOOP
    {
        int df = 1;

        if(p->solidread>0 && a->solid(i,j,k)<0.0)
            df = -1;
        else if(p->toporead>0 && a->topo(i,j,k)<0.0)
            df = -1;
        else if(p->X10>0 && a->fb(i,j,k)<0.0)
            df = -1;

        p->DF[IJK] = df;
    }

    // D 1 2: the solids and the bed are walls of the pressure projection with the open fractions of
    // the faces (solid_aperture.h).  A cell of a solid with an open face takes part in the flow: the
    // solid is its cells with all faces closed, and a face is a wall where it is closed (below).
    // With the centre of the cell as the criterion the implicit diffusion (D 22 1) set every face of
    // a cell with its centre in the solid to 0, open or not: the fluid in the cut cells along a wall
    // did not move, the free surface stayed behind in them (a film on a baffle, and a jet of 1.1 m/s
    // beside it where the free surface fell with 0.5 m/s)
    const bool walls = p->D1==2 && (p->solidread>0 || p->toporead>0);

    // (a bed that is not a bed of the direct forcing keeps its flags)
    auto other = [&](int ii, int jj, int kk) { return p->toporead>0 && p->topoforcing==0 && a->topo(ii,jj,kk)<0.0; };

    if(walls)
    {
        solid_aperture_update(p,a,this);

        LOOP
        if(p->DF[IJK]<0 && !solid_cell_closed(p,a,i,j,k) && !(p->X10>0 && a->fb(i,j,k)<0.0) && !other(i,j,k))
        p->DF[IJK]=1;
    }

    startintV(p,p->DF,1);
}

void ghostcell::gcdf_update(lexer *p, fdm *a)
{
    gcbl_reset_all(p);

    double psi;
    
    // -----------------------------------------------------------
    // FLAG
    if(p->G505==1)
    {
    BASELOOP
    {
    if (p->j_dir==0)
    psi = -p->X41*(1.0/2.0)*(p->DXN[IP] + p->DZN[KP]);
	
    if (p->j_dir==1)
    psi = -p->X41*(1.0/3.0)*(p->DXN[IP]+p->DYN[JP]+p->DZN[KP]); 
    
    
    if( (a->solid(i,j,k)>=psi || p->solidread==0) && (a->topo(i,j,k)>=psi || p->toporead==0))
    p->flag4(i,j,k)=10;
    
    if( (a->solid(i,j,k)<psi && p->solidread==1) || (a->topo(i,j,k)<psi && p->toporead==1))
    p->flag4(i,j,k)=-10;
    }
    
    flagx(p,p->flag4.data());
    
    BASELOOP
    {
    p->flag1(i,j,k)=p->flag4(i,j,k);
    p->flag2(i,j,k)=p->flag4(i,j,k);
    p->flag3(i,j,k)=p->flag4(i,j,k);
    
    if(p->flag4(i,j,k)>0 && p->flag4(i+1,j,k)<0)
    p->flag1(i,j,k)=-10;
    
    if(p->flag4(i,j,k)>0 && p->flag4(i,j+1,k)<0)
    p->flag2(i,j,k)=-10;
    
    if(p->flag4(i,j,k)>0 && p->flag4(i,j,k+1)<0)
    p->flag3(i,j,k)=-10;
    }
    
    flagx(p,p->flag1.data());
    flagx(p,p->flag2.data());
    flagx(p,p->flag3.data());
    }

    // -----------------------------------------------------------
    // FLAGSF
    BASELOOP
    {
    if((a->fb(i,j,k)>0.0 || p->X10==0) && (a->solid(i,j,k)>0.0 || p->solidread==0) && (a->topo(i,j,k)>0.0 || p->toporead==0))
    p->flagsf4[IJK]=1;
    
    if((a->fb(i,j,k)<0.0 && p->X10==1) || (a->solid(i,j,k)<0.0 && p->solidread==1) || (a->topo(i,j,k)<0.0 && p->toporead==1))
    p->flagsf4[IJK]=-1;
    }
    
    flagx(p,p->flagsf4);
    
    // a patch of the mesh refinement (no partition neighbours: flagx leaves its margin as it is):
    // the margin cells in the domain take the flag from their own fields, the solid, the
    // topography and the bodies of the next patch or of the coarser level there, so that a
    // surface at the edge of the patch is seen from both sides (the direct forcing entries below,
    // the wall laws of the turbulence models)
    auto margin = [p](int ii, int jj, int kk)
    {
        if(ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && kk>=0 && kk<p->knoz)
        return false;
        return ii+p->origin_i>=0 && ii+p->origin_i<p->gknox && jj+p->origin_j>=0 && jj+p->origin_j<p->gknoy
            && kk+p->origin_k>=0 && kk+p->origin_k<p->gknoz;
    };

    if(!do_comms)
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    for(k=p->kmin; k<p->kmin+p->kmax; ++k)
    if(margin(i,j,k) && p->flag4(i,j,k)>OBJ_FLAG)
    {
    if((a->fb(i,j,k)>0.0 || p->X10==0) && (a->solid(i,j,k)>0.0 || p->solidread==0) && (a->topo(i,j,k)>0.0 || p->toporead==0))
    p->flagsf4[IJK]=1;

    if((a->fb(i,j,k)<0.0 && p->X10==1) || (a->solid(i,j,k)<0.0 && p->solidread==1) || (a->topo(i,j,k)<0.0 && p->toporead==1))
    p->flagsf4[IJK]=-1;
    }

    // -----------------------------------------------------------
    // count gcdf entries
    count=0;
    
    
    // gcdf count
    BASELOOP
    if(p->flagsf4[IJK]>0)
    {
     
        if(p->flagsf4[Im1JK]<0)
        ++count;
        
        if(p->flagsf4[Ip1JK]<0)
        ++count;
        
        if(p->flagsf4[IJm1K]<0)
        ++count;
        
        if(p->flagsf4[IJp1K]<0)
        ++count;

        if(p->flagsf4[IJKm1]<0)
        ++count;
        
        if(p->flagsf4[IJKp1]<0)
        ++count;        
    }
    
    if(p->gcdf4_count!=count)
    {
    p->Iresize(p->gcdf4,p->gcdf4_count,count,6,6);
    
    p->gcdf4_count=count;
    }

    // assign gcdf entries
    count=0;
    
    BASELOOP
    if(p->flagsf4[IJK]>0)
    {
        if(p->flagsf4[Im1JK]<0)
        {
        p->gcdf4[count][0]=i;
        p->gcdf4[count][1]=j;
        p->gcdf4[count][2]=k;
        p->gcdf4[count][3]=1;
        p->gcdf4[count][4]=48;
        ++count;
        }
        
        if(p->flagsf4[Ip1JK]<0)
        {
        p->gcdf4[count][0]=i;
        p->gcdf4[count][1]=j;
        p->gcdf4[count][2]=k;
        p->gcdf4[count][3]=4;
        p->gcdf4[count][4]=48;
        ++count;
        }
        
        if(p->flagsf4[IJm1K]<0)
        {
        p->gcdf4[count][0]=i;
        p->gcdf4[count][1]=j;
        p->gcdf4[count][2]=k;
        p->gcdf4[count][3]=3;
        p->gcdf4[count][4]=48;
        ++count;
        }
        
        if(p->flagsf4[IJp1K]<0)
        {
        p->gcdf4[count][0]=i;
        p->gcdf4[count][1]=j;
        p->gcdf4[count][2]=k;
        p->gcdf4[count][3]=2;
        p->gcdf4[count][4]=48;
        ++count;
        }

        if(p->flagsf4[IJKm1]<0)
        {
        p->gcdf4[count][0]=i;
        p->gcdf4[count][1]=j;
        p->gcdf4[count][2]=k;
        p->gcdf4[count][3]=5;
        p->gcdf4[count][4]=48;
        ++count;
        }
        
        if(p->flagsf4[IJKp1]<0)
        {
        p->gcdf4[count][0]=i;
        p->gcdf4[count][1]=j;
        p->gcdf4[count][2]=k;
        p->gcdf4[count][3]=6;
        p->gcdf4[count][4]=48;
        ++count;
        }       
    }
    
    fieldint4 cval(p);
    
    count=0;

    BASELOOP
	{
    cval(i,j,k)=count;
    
    ++count;
	}
    
    GC4LOOP
    {
    i=p->gcb4[n][0];
    j=p->gcb4[n][1];
    k=p->gcb4[n][2];
	p->gcb4[n][5]=cval(i,j,k);
	}
    

    GCDF4LOOP
    {
        i=p->gcdf4[n][0];
        j=p->gcdf4[n][1];
        k=p->gcdf4[n][2];
        p->gcdf4[n][5]=cval(i,j,k);
    }

    // flagsf1/2/3 are the staggered-face versions of flagsf4 (same convention as
    // flag1-3 vs flag4): open unless the face's neighbor cell is blocked. Cells
    // outside BASELOOP (flag4 <= OBJ_FLAG) keep flagsf4 unchanged, as the old
    // arrays did. flagsf4 and flag4 both carry a p->margin-deep synced halo, so
    // the faces are computed on the fly instead of stored in separate arrays;
    // gcdf_update_impl never reaches more than 2 cells from either.

    auto flagsf1 = [p](int i, int j, int k) -> int
    {
        int v = p->flagsf4[IJK];
        return (v>0 && p->flag4(i,j,k)>OBJ_FLAG && p->flagsf4[Ip1JK]<0) ? -1 : v;
    };

    auto flagsf2 = [p](int i, int j, int k) -> int
    {
        int v = p->flagsf4[IJK];
        return (v>0 && p->flag4(i,j,k)>OBJ_FLAG && p->flagsf4[IJp1K]<0) ? -1 : v;
    };

    auto flagsf3 = [p](int i, int j, int k) -> int
    {
        int v = p->flagsf4[IJK];
        return (v>0 && p->flag4(i,j,k)>OBJ_FLAG && p->flagsf4[IJKp1]<0) ? -1 : v;
    };

    gcdf_update_impl(p, flagsf1, p->gcdf1, p->gcdf1_count);
    gcdf_update_impl(p, flagsf2, p->gcdf2, p->gcdf2_count);
    gcdf_update_impl(p, flagsf3, p->gcdf3, p->gcdf3_count);
}

template<typename FlagT>
void ghostcell::gcdf_update_impl(lexer *p, FlagT &flagsf, int **&gcdf, int &gcdf_count)
{
    // -----------------------
    // flagsf

    count = 0;

    BASELOOP
    if(flagsf(i,j,k)>0)
    {
        if(flagsf(i-1,j,k)<0)
            ++count;

        if(flagsf(i+1,j,k)<0)
            ++count;

        if(flagsf(i,j-1,k)<0)
            ++count;

        if(flagsf(i,j+1,k)<0)
            ++count;

        if(flagsf(i,j,k-1)<0)
            ++count;

        if(flagsf(i,j,k+1)<0)
            ++count;
    }

    if(gcdf_count!=count)
    {
        p->Iresize(gcdf,gcdf_count,count,6,6);

        gcdf_count=count;
    }

    // assign gcdf entries
    count=0;

    BASELOOP
    if(flagsf(i,j,k)>0)
    {
        if(flagsf(i-1,j,k)<0)
        {
            gcdf[count][0]=i;
            gcdf[count][1]=j;
            gcdf[count][2]=k;
            gcdf[count][3]=1;
            gcdf[count][4]=48;
            ++count;
        }

        if(flagsf(i+1,j,k)<0)
        {
            gcdf[count][0]=i;
            gcdf[count][1]=j;
            gcdf[count][2]=k;
            gcdf[count][3]=4;
            gcdf[count][4]=48;
            ++count;
        }

        if(flagsf(i,j-1,k)<0)
        {
            gcdf[count][0]=i;
            gcdf[count][1]=j;
            gcdf[count][2]=k;
            gcdf[count][3]=3;
            gcdf[count][4]=48;
            ++count;
        }

        if(flagsf(i,j+1,k)<0)
        {
            gcdf[count][0]=i;
            gcdf[count][1]=j;
            gcdf[count][2]=k;
            gcdf[count][3]=2;
            gcdf[count][4]=48;
            ++count;
        }

        if(flagsf(i,j,k-1)<0)
        {
            gcdf[count][0]=i;
            gcdf[count][1]=j;
            gcdf[count][2]=k;
            gcdf[count][3]=5;
            gcdf[count][4]=48;
            ++count;
        }

        if(flagsf(i,j,k+1)<0)
        {
            gcdf[count][0]=i;
            gcdf[count][1]=j;
            gcdf[count][2]=k;
            gcdf[count][3]=6;
            gcdf[count][4]=48;
            ++count;
        }
    }
}
