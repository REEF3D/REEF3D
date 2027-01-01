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

#include"nhflow_fsf_f.h"
#include"nhflow_memory.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_drywall.h"
#include"nhflow_solid_map.h"
#include"nhflow_lock.h"

// Solid columns inside the grid (DIVEMesh solids as bed level, A 580 0: no slice cell) are dry. The ghost cell
// update of the wet flags gives them the flag of the fluid cell next to them, wet. The continuity flux and the
// face states are closed where the neighbour is dry (nhflow_HLL::aij_E, wetdry_fluxes), so that a wet solid
// column left its faces open: water flowed into and out of a pier (a jet of 7 m/s and 2 m of water beside
// a pier in a 0.6 m/s, 0.5 m deep channel).
void nhflow_fsf_f::solid_dry(lexer *p)
{
    // the columns behind the wall faces of the slice boundary list (gcbsl4, type 21) inside the grid; the edges
    // of the domain and the faces to other blocks or grids are not walls of this kind and keep their ghost values
    int ii,jj,cs;
    
    for(int n=0; n<p->gcbsl4_count; ++n)
    if(p->gcbsl4[n][4]==21)
    {
    ii = p->gcbsl4[n][0];
    jj = p->gcbsl4[n][1];
    cs = p->gcbsl4[n][3];
    
    if(cs==1)
    --ii;
    
    if(cs==4)
    ++ii;
    
    if(cs==3)
    --jj;
    
    if(cs==2)
    ++jj;
    
    if(ii+p->origin_i>=0 && ii+p->origin_i<p->gknox && jj+p->origin_j>=0 && jj+p->origin_j<p->gknoy)
    p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)] = 0;
    }
    
    // and those in the ghost rows, where the rank next to this one has its wall faces
    for(size_t q=0; q<p->solidcol.size(); ++q)
    if(p->solidcol[q]==1)
    p->wet[q] = 0;
}

void nhflow_fsf_f::wetdry(lexer* p, fdm_nhf* d, ghostcell* pgc, double *UH, double *VH, double *WH, slice &WL)
{
        // mesh refinement (G 30): the cells around a patch keep the flags and the state of their
        // source cell (wetfix >= 0); everywhere else nothing changes.  -2: a cell of another patch of the level, it
        // wets and dries here too; whether it is an isolated cell its own patch decides (nhflow_amr::sync_wet)
        auto fixed = [&]() { return p->wetfix!=nullptr && p->wetfix[IJ]>=0; };

        if(p->count==0)
        {
            SLICELOOP4
            if(WL(i,j)<=p->A544+eps && !fixed())
            {
            temp[IJ]=0;
            d->eta(i,j) =  p->A544 - d->depth(i,j);
            WL(i,j) = p->A544;
            }
            
            
            SLICEBASELOOP
            if(p->flagslice4[IJ]<0)
            {
            p->wet[IJ]=0;
            temp[IJ]=0;
            }
        pgc->gcsl_start4(p,d->eta,gcval_eta);
        }
    
    SLICELOOP4
    {
    p->wet_n[IJ] = p->wet[IJ];
    temp[IJ] = p->wet[IJ];
    }
    
    // ship lock (lock.txt): closed gates
    if(d->lock!=nullptr)
    d->lock->dry(p);
    
    pgc->gcsl_start4Vint(p,p->wet,50);
    solid_dry(p);
    
    // ----------------
    // ----------------
    if(p->A540==1)
    {
    SLICELOOP4
    {
        if(fixed())
        continue;

        if(p->wet[IJ]==0)
        {
            if(p->wet[Ip1J]==1 && d->eta(i,j)<d->eta(i+1,j) && WL(i+1,j)>p->A544+eps)
            temp[IJ]=1;
            
            if(p->wet[Im1J]==1 && d->eta(i,j)<d->eta(i-1,j) && WL(i-1,j)>p->A544+eps)
            temp[IJ]=1;
            
            if(p->wet[IJp1]==1 && d->eta(i,j)<d->eta(i,j+1) && WL(i,j+1)>p->A544+eps && p->j_dir==1)
            temp[IJ]=1;
            
            if(p->wet[IJm1]==1 && d->eta(i,j)<d->eta(i,j-1) && WL(i,j-1)>p->A544+eps && p->j_dir==1)
            temp[IJ]=1;
        }
        
        else              
        if(WL(i,j)<=p->A544+eps)
        {
        temp[IJ]=0;
        d->eta(i,j) =  p->A544 - d->depth(i,j);
        WL(i,j) = p->A544;
        }
    }
    
    SLICELOOP4
    p->wet[IJ] = temp[IJ];
     }
     
     if(d->lock!=nullptr)
     d->lock->dry(p);
     
     pgc->gcsl_start4(p,d->eta,gcval_eta);
     pgc->gcsl_start4Vint(p,p->wet,50);
     solid_dry(p);
    
    // ----------------
    // ----------------
    if(p->A540==2)
    { 
    
        SLICELOOP4
        {
            if(fixed())
            continue;

            if(WL(i,j)>=p->A544)
            p->wet[IJ]=1;
            
            if(WL(i,j)<=p->A544+eps)
            {
            p->wet[IJ]=0;
            d->eta(i,j) =  p->A544 - d->depth(i,j);
            WL(i,j) = p->A544;
            }
        }
    }
    
    // avoid isolated wetdry: a wet cell closed in by dry cells or the edge of the grid on both sides.
    // With more than one cell in y it has to be closed in x and in y: a cell with dry cells on both sides in one
    // direction only is a channel one cell wide, and it stays wet. From the flags before the loop (temp), so that
    // the result does not depend on the order of the cells.
    SLICELOOP4
    temp[IJ] = p->wet[IJ];

    SLICELOOP4
    if(p->wet[IJ]==1 && (p->wetfix==nullptr || p->wetfix[IJ]==-1))
    {
    const bool cx = (p->wet[Im1J]==0 && (p->wet[Ip1J]==0 || p->flagslice4[Ip1J]<0)) || (p->wet[Ip1J]==0 && p->flagslice4[Im1J]<0);
    const bool cy = (p->wet[IJm1]==0 && (p->wet[IJp1]==0 || p->flagslice4[IJp1]<0)) || (p->wet[IJp1]==0 && p->flagslice4[IJm1]<0);

    if(p->j_dir==1 ? (cx && cy) : cx)
    temp[IJ]=0;
    }

    SLICELOOP4
    p->wet[IJ] = temp[IJ];

    pgc->gcsl_start4Vint(p,p->wet,50);
    solid_dry(p);
    
    //------------
    LOOP
    if(p->wet[IJ]==0)
    {
        d->U[IJK] = 0.0;
        d->V[IJK] = 0.0;
        d->W[IJK] = 0.0;
        
        UH[IJK] = 0.0;
        VH[IJK] = 0.0;
        WH[IJK] = 0.0;
    }
    
    FLOOP
    if(p->wet[IJ]==0)
    d->omegaF[FIJK] = 0.0;
    
        
    // --------------------------
    // the face states of the HLL fluxes at the wet-dry faces (nhflow_memory.h: not read by the semi-implicit momentum)
    if(nhflow_hll_faces(p))
    wetdry_fluxes(p,d,pgc,WL,d->U,d->V,d->W,UH,VH,WH);
    // --------------------------
    
    //
    SLICELOOP4
    p->deep[IJ]=p->wet[IJ];
    
    // dry land. The columns of solids inside the grid are dry as well (solid_dry), but a pier is a wall, not a shore: the
    // water beside it keeps its non-hydrostatic pressure, with dp/dn = 0 at the solid as at the walls of the domain
    auto shore = [&](const int q) { return p->wet[q]==0 && !nhflow_solid_map::at(p,q); };
    
    SLICELOOP4
    {
    // dry land next to deep water (A 541): the column keeps its non-hydrostatic pressure (nhflow_drywall.h)
    if(nhflow_drywall::cliff(p,d,i,j,WL(i,j)))
    continue;

    if(shore(Ip1J) || shore(Ip2J) || shore(Im1J) || shore(Im2J))
    p->deep[IJ]=0;
    
    
    // (2 cells in y as in x: with 3 cells in y the solution of a case that is symmetric about x = y was not)
    if(p->j_dir==1)
    if(shore(IJp1) || shore(IJp2) || shore(IJm1) || shore(IJm2))
    p->deep[IJ]=0;
    
    if(p->j_dir==1)
    if(shore(Ip1Jp1) || shore(Ip1Jm1) || shore(Im1Jp1) || shore(Im1Jm1))
    p->deep[IJ]=0;
    }
    
    SLICELOOP4
    if(WL(i,j)<=p->A545*p->A544)
    p->deep[IJ]=0;

    // ship lock (lock.txt): gates that are nearly closed
    if(d->lock!=nullptr)
    d->lock->shallow(p,d,pgc);

    pgc->gcsl_start4Vint(p,p->deep,50);
}