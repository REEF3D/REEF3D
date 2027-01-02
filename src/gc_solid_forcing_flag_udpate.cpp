/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
#include"cfd_share.h"
#include"fdm.h"
#include"solid_closed.h"
#include"solid_aperture.h"

// serial periodic directions (periodic = 1): the three ghost layers of a flag array, with the ghost cells of the
// other directions, as ghostcell::gc_periodic does for fields.  The int exchanges (startintV, gcparaxintV, flagx)
// cover the partition neighbours only, periodic ones included; a periodic face inside one rank got no image of the
// flags (DF here, flagsf in gcdf_update).  On one rank the exchanges are off altogether (do_comms); the patches of
// the mesh refinement have no periodic directions
void gc_flag_periodic(lexer *p, int *f)
{
    int i,j,k,v1,v2,v3;

    if(p->periodic1==1)
    for(j=-3; j<p->knoy+3; ++j)
    for(k=-3; k<p->knoz+3; ++k)
    {
        i=p->knox-1; v1=f[IJK]; v2=f[Im1JK]; v3=f[Im2JK];
        i=0;         f[Im1JK]=v1; f[Im2JK]=v2; f[Im3JK]=v3;

        i=0;         v1=f[IJK]; v2=f[Ip1JK]; v3=f[Ip2JK];
        i=p->knox-1; f[Ip1JK]=v1; f[Ip2JK]=v2; f[Ip3JK]=v3;
    }

    if(p->periodic2==1)
    for(i=-3; i<p->knox+3; ++i)
    for(k=-3; k<p->knoz+3; ++k)
    {
        j=p->knoy-1; v1=f[IJK]; v2=f[IJm1K]; v3=f[IJm2K];
        j=0;         f[IJm1K]=v1; f[IJm2K]=v2; f[IJm3K]=v3;

        j=0;         v1=f[IJK]; v2=f[IJp1K]; v3=f[IJp2K];
        j=p->knoy-1; f[IJp1K]=v1; f[IJp2K]=v2; f[IJp3K]=v3;
    }

    if(p->periodic3==1)
    for(i=-3; i<p->knox+3; ++i)
    for(j=-3; j<p->knoy+3; ++j)
    {
        k=p->knoz-1; v1=f[IJK]; v2=f[IJKm1]; v3=f[IJKm2];
        k=0;         f[IJKm1]=v1; f[IJKm2]=v2; f[IJKm3]=v3;

        k=0;         v1=f[IJK]; v2=f[IJKp1]; v3=f[IJKp2];
        k=p->knoz-1; f[IJKp1]=v1; f[IJKp2]=v2; f[IJKp3]=v3;
    }
}

void ghostcell::solid_forcing_flag_update(lexer *p, fdm *a, const int *b)
{
    cfd_flags_touched();

    // one body that moves, no solids and no bed: DF in the cells it has written, and the faces of these cells
    if(b!=nullptr)
    {
        for(i=b[0]; i<b[1]; ++i)
        for(j=b[2]; j<b[3]; ++j)
        for(k=b[4]; k<b[5]; ++k)
        PCHECK
        {
            const int v = a->fb.V[IJK]<0.0 ? -1 : 1;
            p->DF[IJK] = v;

            // (as startintV)
            if(p->flag4[Im1JK]<0) p->DF[Im1JK] = v;
            if(p->flag4[Ip1JK]<0) p->DF[Ip1JK] = v;
            if(p->flag4[IJm1K]<0) p->DF[IJm1K] = v;
            if(p->flag4[IJp1K]<0) p->DF[IJp1K] = v;
            if(p->flag4[IJKm1]<0) p->DF[IJKm1] = v;
            if(p->flag4[IJKp1]<0) p->DF[IJKp1] = v;
        }

        for(i=MAX(b[0]-1,0); i<b[1]; ++i)
        for(j=MAX(b[2]-1,0); j<b[3]; ++j)
        for(k=MAX(b[4]-1,0); k<b[5]; ++k)
        {
            const int v = p->DF[IJK];

            if(i<p->knox-p->ulast)
            UCHECK
            p->DF1[IJK] = (v>0 && p->DF[Ip1JK]<0) ? -1 : v;

            if(j<p->knoy-p->vlast)
            VCHECK
            p->DF2[IJK] = (v>0 && p->DF[IJp1K]<0) ? -1 : v;

            if(k<p->knoz-p->wlast)
            WCHECK
            p->DF3[IJK] = (v>0 && p->DF[IJKp1]<0) ? -1 : v;
        }

        return;
    }
   
    // Update DF
    LOOP
    p->DF[IJK]=1;
    
    if(p->solidread>0)
    LOOP
    if(a->solid(i,j,k)<0.0)
    p->DF[IJK]=-1;
    
    
    if(p->toporead>0)
    LOOP
    if(a->topo(i,j,k)<0.0)
    p->DF[IJK]=-1;
    
    if(p->X10>0)
    LOOP
    if(a->fb(i,j,k)<0.0)
    p->DF[IJK]=-1;
    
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

    // a periodic face inside the rank (serial periodic direction): the image of the flags on the other side
    // (the faces of DF1-3 on the periodic face read DF there; the implicit diffusion D 22 1 cuts the faces to
    // the solid by DF1-3). Without it a solid at or across the face was a wall from one side only
    gc_flag_periodic(p,p->DF);

    // a patch of the mesh refinement (no partition neighbours): the cells around it in the domain take the
    // flag from their own fields (filled from the next patch or the coarser level), as the direct forcing
    // flags in gcdf_update; they kept the 1 of the patch setup, so the implicit diffusion (D 22 1) coupled
    // the first fluid cell of a patch to a bed or solid cell around it as to a fluid cell with zero velocity:
    // a no-slip wall the grids without refinement do not have (it slowed the flow over a patch whose lower
    // side lies on the bed by 6-7 %)
    auto margin = [p](int ii, int jj, int kk)
    {
        if(ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && kk>=0 && kk<p->knoz)
        return false;
        return ii+p->origin_i>=0 && ii+p->origin_i<p->gknox && jj+p->origin_j>=0 && jj+p->origin_j<p->gknoy
            && kk+p->origin_k>=0 && kk+p->origin_k<p->gknoz;
    };
    auto mloop = [&](auto &&f)
    {
        if(!do_comms)
        for(i=p->imin; i<p->imin+p->imax; ++i)
        for(j=p->jmin; j<p->jmin+p->jmax; ++j)
        for(k=p->kmin; k<p->kmin+p->kmax; ++k)
        if(margin(i,j,k) && p->flag4[IJK]>OBJ_FLAG)
        f();
    };

    mloop([&]()
    {
        const bool insolid = (p->solidread>0 && a->solid(i,j,k)<0.0) || (p->toporead>0 && a->topo(i,j,k)<0.0);
        p->DF[IJK] = ((insolid && (!walls || other(i,j,k) || solid_cell_closed(p,a,i,j,k)))
                  || (p->X10>0 && a->fb(i,j,k)<0.0)) ? -1 : 1;
    });
    
    
    // 1
    ULOOP
    p->DF1[IJK]=p->DF[IJK];
    
    ULOOP
    if(p->DF[IJK]>0 && p->DF[Ip1JK]<0)
    p->DF1[IJK]=-1;
    
    // 2
    VLOOP
    p->DF2[IJK]=p->DF[IJK];
    
    VLOOP
    if(p->DF[IJK]>0 && p->DF[IJp1K]<0)
    p->DF2[IJK]=-1;
    
    // 3
    WLOOP
    p->DF3[IJK]=p->DF[IJK];
    
    WLOOP
    if(p->DF[IJK]>0 && p->DF[IJKp1]<0)
    p->DF3[IJK]=-1;
    
    
    // D 1 2: a closed face is a wall
    if(walls)
    {
    ULOOP
    if(a->apx(i,j,k)==0.0)
    p->DF1[IJK]=-1;

    VLOOP
    if(a->apy(i,j,k)==0.0)
    p->DF2[IJK]=-1;

    WLOOP
    if(a->apz(i,j,k)==0.0)
    p->DF3[IJK]=-1;
    }

    // the cells around a patch
    mloop([&]()
    {
        p->DF1[IJK] = p->DF2[IJK] = p->DF3[IJK] = p->DF[IJK];
        if(p->DF[IJK]>0 && i+1<p->imin+p->imax && p->DF[Ip1JK]<0)
        p->DF1[IJK] = -1;
        if(p->DF[IJK]>0 && j+1<p->jmin+p->jmax && p->DF[IJp1K]<0)
        p->DF2[IJK] = -1;
        if(p->DF[IJK]>0 && k+1<p->kmin+p->kmax && p->DF[IJKp1]<0)
        p->DF3[IJK] = -1;
    });

    // MPI exchange (not for the patches of the mesh refinement, whose work is rank local)
    if(do_comms)
    {
    gcparaxintV(p, p->DF1, 1);
    gcparaxintV(p, p->DF2, 1);
    gcparaxintV(p, p->DF3, 1);
    }

    gc_flag_periodic(p, p->DF1);
    gc_flag_periodic(p, p->DF2);
    gc_flag_periodic(p, p->DF3);

}