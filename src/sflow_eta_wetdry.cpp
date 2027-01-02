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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"sflow_eta.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"hydro_sflow.h"
#include"sflow_memory.h"
#include"sflow_subgrid.h"

void sflow_eta::wetdry(lexer* p, fdm2D* b, ghostcell* pgc, slice &WL)
{
    // A 243  0: no wetting-drying, 1: depth criterion, 2: depth criterion + wetting from higher wet neighbours
    
    // subgrid bathymetry (A 237 1): wet where the deepest point of the cell has more water than A 244, no film on dry cells
    const bool sub = (b->sg!=nullptr);
    
    if(sub)
    {
        // (REEF3D::HYDRO: a cell whose soil takes the water down to the film is dry, not by the round-off of its level wet or dry)
        const double film = hydro_sflow::wetting(p) ? wd_criterion*(1.0 + 1.0e-6) : wd_criterion;

        SLICELOOP4
        {
        p->wet_n[IJ] = p->wet[IJ];
        p->wet[IJ] = temp[IJ] = (WL(i,j)>0.0 && b->sg->level(i,j,WL(i,j)) - b->sg->low(i,j) > film) ? 1 : 0;
        }
        
        SLICEBASELOOP
        if(p->flagslice4[IJ]<0)
        p->wet[IJ] = temp[IJ] = 0;
    
    pgc->gcsl_start4Vint(p,p->wet,50);
    }
    
    if(p->count==0 && !sub)
    {
        SLICELOOP4
        if(WL(i,j)<=wd_criterion+eps && p->A243>0)
        {
        temp[IJ]=0;
        b->eta(i,j) = wd_criterion - b->depth(i,j);
        WL(i,j) = wd_criterion;
        }
        
        SLICEBASELOOP
        if(p->flagslice4[IJ]<0)
        {
        p->wet[IJ]=0;
        temp[IJ]=0;
        }
    }
    
    // the sweeps below run over the arrays directly, in the order of SLICELOOP4
    const int nj = p->jmax;
    const int *const flag = p->flagslice4;
    int *const wet = p->wet;
    double *const eta = b->eta.V, *const wl = WL.V;
    const double *const depth = b->depth.V;
    const double wdc = wd_criterion;
    
    if(!sub)
    {    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
        p->wet_n[q] = wet[q];
        temp[q] = wet[q];
        }
    }
    
    pgc->gcsl_start4Vint(p,p->wet,50);
    
    // ----------------
    if(p->A243==0)
    {
        SLICELOOP4
        {
        temp[IJ]=1;
        
        if(WL(i,j)<wd_criterion)
        {
        b->eta(i,j) = wd_criterion - b->depth(i,j);
        WL(i,j) = wd_criterion;
        }
        }
    }
    
    if(p->A243==1)
    {
        SLICELOOP4
        {
            if(WL(i,j)>=wd_criterion+eps)
            temp[IJ]=1;
            
            if(WL(i,j)<wd_criterion+eps)
            {
            temp[IJ]=0;
            b->eta(i,j) = wd_criterion - b->depth(i,j);
            WL(i,j) = wd_criterion;
            }
        }
    }
    
    if(p->A243==2)
    {
    const bool jd = (p->j_dir==1);
    
    // the surface of a neighbour; below a finer patch at a shoreline that of its wet children: its mean water level
    // plus mean bed lies above the water and wetted the dry cells next to the patch, a lake at rest ran up the beach
    const double *const off = eta_mean ? b->shore : nullptr;
    auto sfc = [&](int q) { return (off!=nullptr && !std::isnan(off[q])) ? eta[q] + off[q] : eta[q]; };
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
            if(wet[q]==0)
            {
                if(wet[q+nj]==1 && eta[q]<sfc(q+nj) && wl[q+nj]>wdc+eps)
                temp[q]=1;
                
                if(wet[q-nj]==1 && eta[q]<sfc(q-nj) && wl[q-nj]>wdc+eps)
                temp[q]=1;
                
                if(wet[q+1]==1 && eta[q]<sfc(q+1) && wl[q+1]>wdc+eps && jd)
                temp[q]=1;
                
                if(wet[q-1]==1 && eta[q]<sfc(q-1) && wl[q-1]>wdc+eps && jd)
                temp[q]=1;
            }
            
            // a cell dries with the water it holds: the reset to the film took up to eps = 1e-6 m from every
            // cell that dried between A 244 and A 244 + eps (Thacker bowl, dx 0.02 m: -2.6e-5 of the mass in 5
            // periods); below the film (not with the positivity limiter of the update) the film as before
            else              
            if(wl[q]<=wdc+eps)
            {
            temp[q]=0;
                if(wl[q]<wdc)
                {
                eta[q] = wdc - depth[q];
                wl[q] = wdc;
                }
            }
        }
    }
    }
    
    // REEF3D::HYDRO rain and point sources (R 10, R 40): a dry cell gets wet by its own depth as well,
    // not only from a higher wet neighbour (A 243 2)
    const bool hwet = hydro_sflow::wetting(p);
    
    if(hwet && p->A243>0)
    SLICELOOP4
    if(temp[IJ]==0 && WL(i,j)>=wd_criterion+eps)
    temp[IJ]=1;
    
    // a water level at an open edge above the bed: the water comes from outside. Semi-implicit step: wet by its own depth;
    // explicit scheme: from the higher level beyond the edge, as from a wet neighbour
    if(p->A243>0)
    for(int q : b->edgewet)
    if(temp[q]==0 && (wl[q]>=wdc+eps || p->A226!=1))
    temp[q]=1;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        wet[q] = temp[q];
    }
    
    pgc->gcsl_start4Vint(p,p->wet,50);
    
    // avoid isolated wet cells, from the flags before the pass (independent of the loop order and of where
    // the partition and the patches cut the domain): a wet cell without a wet neighbour, in x and in y (one cell in
    // y: in x). A cell with wet neighbours in one direction only stays wet: a channel one cell wide between dry banks
    // (a side channel, a ditch, a river on a coarse grid) was set dry along its whole length, and its water stood
    // still (explicit) or was lost (semi-implicit)
    // HYDRO (R 10, R 40): not used, wet cells are wet by their own depth (a puddle that rain fills, the
    // first ring of cells a point source wets, whose neighbours across are still dry)
    if(p->A243>0 && !hwet)
    {
        // (temp holds the flags of the cells already: copied to wet above)
        const bool j0 = (p->j_dir==0);
        
        for(int ii=0; ii<p->knox; ++ii)
        {
        const int q0 = (ii - p->imin)*nj - p->jmin;
    
            for(int q=q0; q<q0+p->knoy; ++q)
            if(flag[q]>0)
            if(wet[q]==1)
            {
            // no wet neighbour in x: dry on both sides, or dry on one side and a wall or solid on the other
            const bool isox = (wet[q-nj]==0 && flag[q+nj]<0) || (wet[q+nj]==0 && flag[q-nj]<0)
                           || (wet[q-nj]==0 && wet[q+nj]==0);
            const bool isoy = (wet[q-1]==0 && flag[q+1]<0) || (wet[q+1]==0 && flag[q-1]<0)
                           || (wet[q-1]==0 && wet[q+1]==0);
            
            if(isox && (isoy || j0))
            temp[q]=0;
            }
        }
        
        // (not at an open edge that floods the cell)
        for(int q : b->edgewet)
        if(wet[q]==1)
        temp[q]=1;
        
        for(int ii=0; ii<p->knox; ++ii)
        {
        const int q0 = (ii - p->imin)*nj - p->jmin;
    
            for(int q=q0; q<q0+p->knoy; ++q)
            if(flag[q]>0)
            wet[q] = temp[q];
        }
        
        pgc->gcsl_start4Vint(p,p->wet,50);
    }
    }
    
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    pgc->gcsl_start4(p,WL,gcval_eta);
    
    // dry cells carry no momentum
    // also: face wet flags (used by the turbulence model) and the water depth for the other modules
    {
    const int *const flag1 = p->flagslice1, *const flag2 = p->flagslice2;
    double *const U = b->U.V, *const V = b->V.V, *const W = b->W.V, *const UH = b->UH.V, *const VH = b->VH.V, *const WH = b->WH.V;
    double *const hp = b->hp.V;
    int *const wet1 = b->wet1.V, *const wet2 = b->wet2.V;
    const int ie = p->knox - p->ulast;
    const int je = p->knoy - p->vlast;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
            if(wet[q]==0)
            {
            U[q] = 0.0;
            V[q] = 0.0;
            W[q] = 0.0;
            UH[q] = 0.0;
            VH[q] = 0.0;
            WH[q] = 0.0;
            }
        
        hp[q] = wl[q];
        }
        
        if(ii<ie)
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag1[q]>0)
        wet1[q] = (wet[q]==1 && wet[q+nj]==1)?1:0;
        
        for(int q=q0; q<q0+je; ++q)
        if(flag2[q]>0)
        wet2[q] = (wet[q]==1 && wet[q+1]==1)?1:0;
    }
    }
    
    pgc->gcsl_start1int(p,b->wet1,50);
    pgc->gcsl_start2int(p,b->wet2,50);
    
    
    pgc->gcsl_start4(p,b->hp,gcval_eta);
    
    // deep flag: non-hydrostatic pressure only away from the shoreline (A 221 0)
    wetdrydeep(p,b,pgc,WL);
    
    // gcslin update
    if(p->count<=1)
    for(n=0;n<p->gcslin_count;n++)
    {
    i=p->gcslin[n][0];
    j=p->gcslin[n][1];
    
    if(p->wet[IJ]==0)
    p->gcslin[n][5]=0;
    }
}

void sflow_eta::wetdry_fluxes(lexer* p, fdm2D* b, ghostcell* pgc, slice &WL)
{
    if(p->A243==0)
    return;
    
    // the face states of the vertical momentum and of the Boussinesq model only where they are stored (sflow_memory.h)
    const bool whf = sflow_wh_faces(p), bsf = sflow_bous_faces(p);
    
    // x-faces
    SLICELOOP1
    {
        if(p->wet[IJ]==1 && p->wet[Ip1J]==0)
        {
        b->ETAs(i,j) = b->eta(i,j);
        b->ETAn(i,j) = b->eta(i,j);
        b->Ds(i,j) = WL(i,j);
        b->Dn(i,j) = WL(i,j);
        b->dfx(i,j) = b->depth(i,j);
        }
        
        else
        if(p->wet[IJ]==0 && p->wet[Ip1J]==1)
        {
        b->ETAs(i,j) = b->eta(i+1,j);
        b->ETAn(i,j) = b->eta(i+1,j);
        b->Ds(i,j) = WL(i+1,j);
        b->Dn(i,j) = WL(i+1,j);
        b->dfx(i,j) = b->depth(i+1,j);
        }
        
        else
        if(p->wet[IJ]==0 && p->wet[Ip1J]==0) 
        {
        b->ETAs(i,j) = b->eta(i,j);
        b->Ds(i,j) = WL(i,j);
        b->ETAn(i,j) = b->eta(i+1,j);
        b->Dn(i,j) = WL(i+1,j);
        }
        
        if(!(p->wet[IJ]==1 && p->wet[Ip1J]==1))
        {
        b->Us(i,j) = 0.0;
        b->Un(i,j) = 0.0;
        b->UHs(i,j) = 0.0;
        b->UHn(i,j) = 0.0;
        b->VHs(i,j) = 0.0;
        b->VHn(i,j) = 0.0;
            if(whf)
            {
            b->WHs(i,j) = 0.0;
            b->WHn(i,j) = 0.0;
            }
            
            if(bsf)
            {
            b->QUs(i,j) = 0.0;
            b->QUn(i,j) = 0.0;
            b->QVs(i,j) = 0.0;
            b->QVn(i,j) = 0.0;
            }
        }
    }
    
    // y-faces
    if(p->j_dir==1)
    SLICELOOP2
    {
        if(p->wet[IJ]==1 && p->wet[IJp1]==0)
        {
        b->ETAe(i,j) = b->eta(i,j);
        b->ETAw(i,j) = b->eta(i,j);
        b->De(i,j) = WL(i,j);
        b->Dw(i,j) = WL(i,j);
        b->dfy(i,j) = b->depth(i,j);
        }
        
        else
        if(p->wet[IJ]==0 && p->wet[IJp1]==1)
        {
        b->ETAe(i,j) = b->eta(i,j+1);
        b->ETAw(i,j) = b->eta(i,j+1);
        b->De(i,j) = WL(i,j+1);
        b->Dw(i,j) = WL(i,j+1);
        b->dfy(i,j) = b->depth(i,j+1);
        }
        
        else
        if(p->wet[IJ]==0 && p->wet[IJp1]==0)
        {
        b->ETAe(i,j) = b->eta(i,j);
        b->De(i,j) = WL(i,j);
        b->ETAw(i,j) = b->eta(i,j+1);
        b->Dw(i,j) = WL(i,j+1);
        }
        
        if(!(p->wet[IJ]==1 && p->wet[IJp1]==1))
        {
        b->Ve(i,j) = 0.0;
        b->Vw(i,j) = 0.0;
        b->UHe(i,j) = 0.0;
        b->UHw(i,j) = 0.0;
        b->VHe(i,j) = 0.0;
        b->VHw(i,j) = 0.0;
            if(whf)
            {
            b->WHe(i,j) = 0.0;
            b->WHw(i,j) = 0.0;
            }
            
            if(bsf)
            {
            b->QUe(i,j) = 0.0;
            b->QUw(i,j) = 0.0;
            b->QVe(i,j) = 0.0;
            b->QVw(i,j) = 0.0;
            }
        }
    }
    
    // consistent face depth for the bed-slope source across partitions
    pgc->gcsl_start1(p,b->dfx,1);
    pgc->gcsl_start2(p,b->dfy,1);
}
