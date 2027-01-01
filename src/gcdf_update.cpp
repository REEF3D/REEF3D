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
void gc_flag_periodic(lexer*,int*);
#include"lexer.h"
#include"cfd_share.h"
#include"fdm.h"
#include"fieldint4.h"
#include"solid_aperture.h"
#include"wall_cut.h"
#include"solid_closed.h"

// box (cfd_body_box; one rank, one body that moves, no solids and no bed): the flags in the cells it has written, and
// the lists from these cells and the ones around them, for there is no other surface
void ghostcell::gcdf_update(lexer *p, fdm *a, const int *box)
{
    cfd_flags_touched();

    int b[6] = {0,p->knox,0,p->knoy,0,p->knoz}, g[6] = {0,p->knox,0,p->knoy,0,p->knoz};

    if(box!=nullptr)
    for(int d=0; d<3; ++d)
    {
        g[2*d]   = MAX(box[2*d]-1,0);
        g[2*d+1] = MIN(box[2*d+1]+1,g[2*d+1]);
        b[2*d]   = box[2*d];
        b[2*d+1] = box[2*d+1];
    }

    #define GBOXLOOP(c) for(i=c[0]; i<c[1]; ++i) for(j=c[2]; j<c[3]; ++j) for(k=c[4]; k<c[5]; ++k) PBASECHECK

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
    p->flag4[IJK]=10;
    
    if( (a->solid(i,j,k)<psi && p->solidread==1) || (a->topo(i,j,k)<psi && p->toporead==1))
    p->flag4[IJK]=-10;
    }
    
    flagx(p,p->flag4);
    
    BASELOOP
    {
    p->flag1[IJK]=p->flag4[IJK];
    p->flag2[IJK]=p->flag4[IJK];
    p->flag3[IJK]=p->flag4[IJK];
    
    if(p->flag4[IJK]>0 && p->flag4[Ip1JK]<0)
    p->flag1[IJK]=-10;
    
    if(p->flag4[IJK]>0 && p->flag4[IJp1K]<0)
    p->flag2[IJK]=-10;
    
    if(p->flag4[IJK]>0 && p->flag4[IJKp1]<0)
    p->flag3[IJK]=-10;
    }
    
    flagx(p,p->flag1);
    flagx(p,p->flag2);
    flagx(p,p->flag3);
    }

    // -----------------------------------------------------------
    // FLAGSF
    GBOXLOOP(b)
    {
    if((a->fb(i,j,k)>0.0 || p->X10==0) && (a->solid(i,j,k)>0.0 || p->solidread==0) && (a->topo(i,j,k)>0.0 || p->toporead==0))
    p->flagsf4[IJK]=1;
    
    if((a->fb(i,j,k)<0.0 && p->X10==1) || (a->solid(i,j,k)<0.0 && p->solidread==1) || (a->topo(i,j,k)<0.0 && p->toporead==1))
    p->flagsf4[IJK]=-1;
    }
    
    flagx(p,p->flagsf4);

    // a periodic face inside the rank (serial periodic direction): the image of the flags on the other side.
    // Without it a solid at or across the face had no wall there (the direct-forcing lists below: no wall law of
    // the momentum and of k-omega on that side): a periodic channel with a plate at the face, U_b+ 4.06 on one
    // rank against 23.20 with the face as a rank boundary
    gc_flag_periodic(p,p->flagsf4);
    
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

    if(!do_comms && box==nullptr)
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    for(k=p->kmin; k<p->kmin+p->kmax; ++k)
    if(margin(i,j,k) && p->flag4[IJK]>OBJ_FLAG)
    {
    if((a->fb(i,j,k)>0.0 || p->X10==0) && (a->solid(i,j,k)>0.0 || p->solidread==0) && (a->topo(i,j,k)>0.0 || p->toporead==0))
    p->flagsf4[IJK]=1;

    if((a->fb(i,j,k)<0.0 && p->X10==1) || (a->solid(i,j,k)<0.0 && p->solidread==1) || (a->topo(i,j,k)<0.0 && p->toporead==1))
    p->flagsf4[IJK]=-1;
    }

    // D 1 2: the walls of the velocity components are their closed faces (as DF1-3, solid_forcing_flag_update).  With the
    // centre of the cell a face that is open but next to a cell with its centre in the solid was a wall: on a slope
    // the wall law acted on the face above it, the diffusion between the two was cut, and the water in the cut cell
    // slid along the wall without friction
    if(p->D1==2 && (p->solidread>0 || p->topoforcing>0))
    solid_aperture_update(p,a,this);

    const bool cut = wall_cut_active(p,a);

    auto closed = [&](double ap, int di, int dj, int dk)
    {
        if(ap==0.0)
        return true;
        for(int s=0; s<2; ++s)
        {
            const int ii = i+s*di, jj = j+s*dj, kk = k+s*dk;
            if((p->X10==1 && a->fb(ii,jj,kk)<0.0) || (p->toporead>0 && p->topoforcing==0 && a->topo(ii,jj,kk)<0.0))
            return true;
        }
        return false;
    };

    auto cutflags = [&]()
    {
        if(!cut)
        return;
        p->flagsf1[IJK] = closed(a->apx(i,j,k),1,0,0) ? -1 : 1;
        p->flagsf2[IJK] = closed(a->apy(i,j,k),0,p->j_dir,0) ? -1 : 1;
        p->flagsf3[IJK] = closed(a->apz(i,j,k),0,0,1) ? -1 : 1;
    };

    GBOXLOOP(g)
    {
    p->flagsf1[IJK]=p->flagsf4[IJK];
    p->flagsf2[IJK]=p->flagsf4[IJK];
    p->flagsf3[IJK]=p->flagsf4[IJK];
    
    if(p->flagsf4[IJK]>0 && p->flagsf4[Ip1JK]<0)
    p->flagsf1[IJK]=-1;
    
    if(p->flagsf4[IJK]>0 && p->flagsf4[IJp1K]<0)
    p->flagsf2[IJK]=-1;
    
    if(p->flagsf4[IJK]>0 && p->flagsf4[IJKp1]<0)
    p->flagsf3[IJK]=-1;

    cutflags();
    }
    
    flagx(p,p->flagsf1);
    flagx(p,p->flagsf2);
    flagx(p,p->flagsf3);

    gc_flag_periodic(p,p->flagsf1);
    gc_flag_periodic(p,p->flagsf2);
    gc_flag_periodic(p,p->flagsf3);
    
    
    if(!do_comms && box==nullptr)
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    for(k=p->kmin; k<p->kmin+p->kmax; ++k)
    if(margin(i,j,k) && p->flag4[IJK]>OBJ_FLAG)
    {
    p->flagsf1[IJK]=p->flagsf4[IJK];
    p->flagsf2[IJK]=p->flagsf4[IJK];
    p->flagsf3[IJK]=p->flagsf4[IJK];

    if(p->flagsf4[IJK]>0 && i+1<p->imin+p->imax && p->flagsf4[Ip1JK]<0)
    p->flagsf1[IJK]=-1;

    if(p->flagsf4[IJK]>0 && j+1<p->jmin+p->jmax && p->flagsf4[IJp1K]<0)
    p->flagsf2[IJK]=-1;

    if(p->flagsf4[IJK]>0 && k+1<p->kmin+p->kmax && p->flagsf4[IJKp1]<0)
    p->flagsf3[IJK]=-1;

    if(i+1<p->imin+p->imax && j+1<p->jmin+p->jmax && k+1<p->kmin+p->kmax)
    cutflags();
    }

    // -----------------------------------------------------------
    // count gcdf entries
    count=0;
    
    
    // gcdf count
    GBOXLOOP(g)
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
    
    GBOXLOOP(g)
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
    
    // the numbers of the cells (one rank: kept, they change with flag4 only)
    static std::vector<int> cvk;
    static const fdm *cvo = nullptr;
    const long size = long(p->imax)*p->jmax*p->kmax;

    if(box==nullptr || cvo!=a || long(cvk.size())!=size)
    {
        cvk.assign(size_t(size),0);
        cvo = a;
        count=0;

        BASELOOP
        {
        cvk[size_t(IJK)]=count;

        ++count;
        }

        GC4LOOP
        {
        i=p->gcb4[n][0];
        j=p->gcb4[n][1];
        k=p->gcb4[n][2];
        p->gcb4[n][5]=cvk[size_t(IJK)];
        }
    }

    GCDF4LOOP
    {
    i=p->gcdf4[n][0];
    j=p->gcdf4[n][1];
    k=p->gcdf4[n][2];
    p->gcdf4[n][5]=cvk[size_t(IJK)];
    }


    // -----------------------
    // flagsf1
    
    // (each list from 0: with the number of cells, or of the list before, left in it a list had that many entries too
    // many, empty ones at first; after the faces became fewer, a moving bed or body, the last ones of before)
    count=0;
    
    GBOXLOOP(g)
    if(p->flagsf1[IJK]>0)
    {
     
        if(p->flagsf1[Im1JK]<0)
        ++count;
        
        if(p->flagsf1[Ip1JK]<0)
        ++count;
        
        if(p->flagsf1[IJm1K]<0)
        ++count;
        
        if(p->flagsf1[IJp1K]<0)
        ++count;

        if(p->flagsf1[IJKm1]<0)
        ++count;
        
        if(p->flagsf1[IJKp1]<0)
        ++count;        
    }
    
    if(p->gcdf1_count!=count)
    {
    p->Iresize(p->gcdf1,p->gcdf1_count,count,6,6);
    
    p->gcdf1_count=count;
    }

    // assign gcdf entries
    count=0;
    
    GBOXLOOP(g)
    if(p->flagsf1[IJK]>0)
    {
        if(p->flagsf1[Im1JK]<0)
        {
        p->gcdf1[count][0]=i;
        p->gcdf1[count][1]=j;
        p->gcdf1[count][2]=k;
        p->gcdf1[count][3]=1;
        p->gcdf1[count][4]=48;
        ++count;
        }
        
        if(p->flagsf1[Ip1JK]<0)
        {
        p->gcdf1[count][0]=i;
        p->gcdf1[count][1]=j;
        p->gcdf1[count][2]=k;
        p->gcdf1[count][3]=4;
        p->gcdf1[count][4]=48;
        ++count;
        }
        
        if(p->flagsf1[IJm1K]<0)
        {
        p->gcdf1[count][0]=i;
        p->gcdf1[count][1]=j;
        p->gcdf1[count][2]=k;
        p->gcdf1[count][3]=3;
        p->gcdf1[count][4]=48;
        ++count;
        }
        
        if(p->flagsf1[IJp1K]<0)
        {
        p->gcdf1[count][0]=i;
        p->gcdf1[count][1]=j;
        p->gcdf1[count][2]=k;
        p->gcdf1[count][3]=2;
        p->gcdf1[count][4]=48;
        ++count;
        }

        if(p->flagsf1[IJKm1]<0)
        {
        p->gcdf1[count][0]=i;
        p->gcdf1[count][1]=j;
        p->gcdf1[count][2]=k;
        p->gcdf1[count][3]=5;
        p->gcdf1[count][4]=48;
        ++count;
        }
        
        if(p->flagsf1[IJKp1]<0)
        {
        p->gcdf1[count][0]=i;
        p->gcdf1[count][1]=j;
        p->gcdf1[count][2]=k;
        p->gcdf1[count][3]=6;
        p->gcdf1[count][4]=48;
        ++count;
        }       
    }
    
    // -----------------------
    // flagsf2
    count=0;
    
    GBOXLOOP(g)
    if(p->flagsf2[IJK]>0)
    {
     
        if(p->flagsf2[Im1JK]<0)
        ++count;
        
        if(p->flagsf2[Ip1JK]<0)
        ++count;
        
        if(p->flagsf2[IJm1K]<0)
        ++count;
        
        if(p->flagsf2[IJp1K]<0)
        ++count;

        if(p->flagsf2[IJKm1]<0)
        ++count;
        
        if(p->flagsf2[IJKp1]<0)
        ++count;        
    }
    
    if(p->gcdf2_count!=count)
    {
    p->Iresize(p->gcdf2,p->gcdf2_count,count,6,6);
    
    p->gcdf2_count=count;
    }

    // assign gcdf entries
    count=0;
    
    GBOXLOOP(g)
    if(p->flagsf2[IJK]>0)
    {
        if(p->flagsf2[Im1JK]<0)
        {
        p->gcdf2[count][0]=i;
        p->gcdf2[count][1]=j;
        p->gcdf2[count][2]=k;
        p->gcdf2[count][3]=1;
        p->gcdf2[count][4]=48;
        ++count;
        }
        
        if(p->flagsf2[Ip1JK]<0)
        {
        p->gcdf2[count][0]=i;
        p->gcdf2[count][1]=j;
        p->gcdf2[count][2]=k;
        p->gcdf2[count][3]=4;
        p->gcdf2[count][4]=48;
        ++count;
        }
        
        if(p->flagsf2[IJm1K]<0)
        {
        p->gcdf2[count][0]=i;
        p->gcdf2[count][1]=j;
        p->gcdf2[count][2]=k;
        p->gcdf2[count][3]=3;
        p->gcdf2[count][4]=48;
        ++count;
        }
        
        if(p->flagsf2[IJp1K]<0)
        {
        p->gcdf2[count][0]=i;
        p->gcdf2[count][1]=j;
        p->gcdf2[count][2]=k;
        p->gcdf2[count][3]=2;
        p->gcdf2[count][4]=48;
        ++count;
        }

        if(p->flagsf2[IJKm1]<0)
        {
        p->gcdf2[count][0]=i;
        p->gcdf2[count][1]=j;
        p->gcdf2[count][2]=k;
        p->gcdf2[count][3]=5;
        p->gcdf2[count][4]=48;
        ++count;
        }
        
        if(p->flagsf2[IJKp1]<0)
        {
        p->gcdf2[count][0]=i;
        p->gcdf2[count][1]=j;
        p->gcdf2[count][2]=k;
        p->gcdf2[count][3]=6;
        p->gcdf2[count][4]=48;
        ++count;
        }       
    }
    
    // -----------------------
    // flagsf3
    count=0;
    
    GBOXLOOP(g)
    if(p->flagsf3[IJK]>0)
    {
     
        if(p->flagsf3[Im1JK]<0)
        ++count;
        
        if(p->flagsf3[Ip1JK]<0)
        ++count;
        
        if(p->flagsf3[IJm1K]<0)
        ++count;
        
        if(p->flagsf3[IJp1K]<0)
        ++count;

        if(p->flagsf3[IJKm1]<0)
        ++count;
        
        if(p->flagsf3[IJKp1]<0)
        ++count;        
    }
    
    if(p->gcdf3_count!=count)
    {
    p->Iresize(p->gcdf3,p->gcdf3_count,count,6,6);
    
    p->gcdf3_count=count;
    }

    // assign gcdf entries
    count=0;
    
    GBOXLOOP(g)
    if(p->flagsf3[IJK]>0)
    {
        if(p->flagsf3[Im1JK]<0)
        {
        p->gcdf3[count][0]=i;
        p->gcdf3[count][1]=j;
        p->gcdf3[count][2]=k;
        p->gcdf3[count][3]=1;
        p->gcdf3[count][4]=48;
        ++count;
        }
        
        if(p->flagsf3[Ip1JK]<0)
        {
        p->gcdf3[count][0]=i;
        p->gcdf3[count][1]=j;
        p->gcdf3[count][2]=k;
        p->gcdf3[count][3]=4;
        p->gcdf3[count][4]=48;
        ++count;
        }
        
        if(p->flagsf3[IJm1K]<0)
        {
        p->gcdf3[count][0]=i;
        p->gcdf3[count][1]=j;
        p->gcdf3[count][2]=k;
        p->gcdf3[count][3]=3;
        p->gcdf3[count][4]=48;
        ++count;
        }
        
        if(p->flagsf3[IJp1K]<0)
        {
        p->gcdf3[count][0]=i;
        p->gcdf3[count][1]=j;
        p->gcdf3[count][2]=k;
        p->gcdf3[count][3]=2;
        p->gcdf3[count][4]=48;
        ++count;
        }

        if(p->flagsf3[IJKm1]<0)
        {
        p->gcdf3[count][0]=i;
        p->gcdf3[count][1]=j;
        p->gcdf3[count][2]=k;
        p->gcdf3[count][3]=5;
        p->gcdf3[count][4]=48;
        ++count;
        }
        
        if(p->flagsf3[IJKp1]<0)
        {
        p->gcdf3[count][0]=i;
        p->gcdf3[count][1]=j;
        p->gcdf3[count][2]=k;
        p->gcdf3[count][3]=6;
        p->gcdf3[count][4]=48;
        ++count;
        }       
    }

    #undef GBOXLOOP
}
