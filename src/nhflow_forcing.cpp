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

#include"nhflow_srchull.h"
#include"nhflow_forcing.h"
#include"momentum_sink.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_geometry.h"
#include"6DOF.h"
#include"nhflow_moving_wall.h"
#include"vrans.h"
#include"coral/reef3d/coral_rodtree_link.h"
#include"coral/reef3d/coral_fem_link.h"
#include"dem.h"
#include"human_coupling.h"
#include"nhflow_hullbody.h"

nhflow_forcing::nhflow_forcing(lexer *p, fdm_nhf *d, ghostcell *pgc) : nhflow_geometry(p,d,pgc), fe(p)
{
    
    // calloc (Darray_lazy): no memory while a run has no forcing
    p->Darray_lazy(FX,p->imax*p->jmax*(p->kmax+2));
    p->Darray_lazy(FY,p->imax*p->jmax*(p->kmax+2));
    p->Darray_lazy(FZ,p->imax*p->jmax*(p->kmax+2));
    
    if(dlm_flag==1)
    dlm_forcing_ini(p,pgc);
    
    // fixed direct forcing solids are impermeable for the continuity fluxes as well:
    // the wall states at the forcing faces (A 521 0, nhflow_fsf_f::wetdry_fluxes) leave
    // the HLL jump term Sn Ss (Dn - Ds), which carries water into and through the solid
    if(solid_flag==1 && p->A521==0)
    d->solid_flux = 2;
    
    prodtree = nullptr;
    if(p->Z20>0)
    prodtree = new coral_rodtree_link(p,pgc);
    
    pfem = nullptr;
    if(p->Z30>0)
    pfem = new coral_fem_link(p,pgc);
    
    if(p->F50==1)
	gcval_eta = 51;
    
    if(p->F50==2)
	gcval_eta = 52;
    
    if(p->F50==3)
	gcval_eta = 53;
    
    if(p->F50==4)
	gcval_eta = 54;
    
    gcval_u=10;
	gcval_v=11;
	gcval_w=12;
    
    gcval_uh=14;
	gcval_vh=15;
	gcval_wh=16;
}

nhflow_forcing::~nhflow_forcing()
{
    delete prodtree;
    delete pfem;
    free(FX);
    free(FY);
    free(FZ);
}

void nhflow_forcing::forcing(lexer *p, fdm_nhf *d, ghostcell *pgc, sixdof *p6dof, 
                             int iter, double alpha, double *UH, double *VH, double *WH, slice &WL, bool finalize)
{
    // DEM: resolved particle forcing and unresolved momentum source
    if(pdem!=nullptr)
    pdem->forcing_nhflow(p,d,pgc,iter,alpha,UH,VH,WH,WL,finalize,false);

    // nets and fish: their forces on the water (explicit NHFLOW; the semi-implicit step: nhflow_momentum_SI::sink_step)
    if(momentum_sink::any() && p->amr_patch==0)
    momentum_sink::nhflow(p,d,pgc);

    // nothing to force (no solids, floating bodies, DLM, 6DOF, moorings or nets): the remaining
    // halo updates of eta, WL, bed, U, V, W, UH, VH, WH would all be redundant
    // (bed only changes with sediment transport, hence the S10 guard)
    if(forcing_flag==0 && solid_flag==0 && dlm_flag==0 && p->X10==0 && p->S10==0 && p->X310==0 && p->X320==0 && p->X330==0 && prodtree==nullptr && pfem==nullptr && d->wall==nullptr && phuman==nullptr)
    return;

    starttime=pgc->timer();
    
    // ini forcing terms
    reset(p,d,pgc);
    
    if(solid_flag==1)
    {
    // update direct forcing function
    // ************************
    ray_cast(p, d, pgc, d->SOLID);
    // ************************
    
    // open cell faces: again at the first stage, forcing_ini comes before the water levels of the start (F 72)
    if(!d->openfix && !openlate)
    {
    openlate = true;
    open_faces_ini(p,d,pgc);
    
        if(d->openfix)
        {
        LOOP
        p->DF[IJK] = open_faces_solid(p,i,j) ? -1 : 1;
        
        pgc->startintV(p,p->DF,1);
        pgc->gcsldf_update(p);
        }
    }
    
    // solid forcing
    if(d->openfix)
    open_faces_forcing(p,d,pgc,alpha,d->U,d->V,d->W);
    
    else
    solid_forcing(p,d,pgc,alpha,d->U,d->V,d->W,WL);
    }
    
    // 6DOF forcing
    p6dof->start_nhflow(p,d,pgc,iter,d->U,d->V,d->W,FX,FY,FZ,WL,fe,finalize);
    
    // X 15 8: the hull as a sharp thin body at the pose of the stage (no direct forcing)
    if(d->hullbody!=nullptr)
    d->hullbody->stage(p,d,pgc,alpha,UH,VH,WH,WL);


    if(forcing_flag==1)
    {
    // add forcing term to RHS
    LOOP
    {
        UH[IJK]   += alpha*p->dt*CPORNH*FX[IJK]*WL(i,j);
        
        d->U[IJK] += alpha*p->dt*CPORNH*FX[IJK];
        
        d->maxF = MAX(fabs(d->maxF),fabs(alpha*p->dt*CPORNH*FX[IJK]));
    }
    
    LOOP
    {
        VH[IJK]   += alpha*p->dt*CPORNH*FY[IJK]*WL(i,j);
        
        d->V[IJK] += alpha*p->dt*CPORNH*FY[IJK];
        
        d->maxH = MAX(fabs(d->maxH),fabs(alpha*p->dt*CPORNH*FY[IJK]));
    }
    
    LOOP
    {
        WH[IJK]   += alpha*p->dt*CPORNH*FZ[IJK]*WL(i,j);
        
        d->W[IJK] += alpha*p->dt*CPORNH*FZ[IJK];
        
        d->maxG = MAX(fabs(d->maxG),fabs(alpha*p->dt*CPORNH*FZ[IJK]));
    }
    
    
    // DF
    LOOP
    p->DF[IJK]=1;
    
    if(solid_flag==1)
    LOOP
    if(d->openfix ? open_faces_solid(p,i,j) : d->SOLID[IJK]<0.0)
    p->DF[IJK]=-1;

    // a porous floating body (X 16) is fluid for the solver, not a solid
    if(floating_flag==1 && p->X16==0 && !nhflow_srchull::water())   // EXPERIMENT NHF_SRC_WATER (nhflow_srchull.h)
    LOOP
    if(d->FB[IJK]<0.0 && !(d->openship && open_faces_solid(p,i,j)))
    p->DF[IJK]=-2;
    
    pgc->startintV(p,p->DF,1);
    
    
    // DFF
    FLOOP
    p->DFF[FIJK] = 1;

    FLOOP
    if(k>0 && k<=p->knoz)
    if(p->DF[IJKm1]<0 && p->DF[IJK]<0)
    p->DFF[FIJK] = -1;
    
    pgc->startintVF(p,p->DFF,1);
    
    // WL and eta
    
    if(p->A516==2 || p->A516==4 || p->X240==21 || p->X10==4)
    {
        k=p->knoz;

        SLICELOOP4
        if(p->DF[IJK]<0 && (p->DF[Im1JK]<0 || p->flag4[Im1JK]<0) && (p->DF[Ip1JK]<0 || 
        p->flag4[Ip1JK]<0) && (p->j_dir==0 || ((p->DF[IJm1K]<0 || 
        p->flag4[IJm1K]<0) && (p->DF[IJp1K]<0 || p->flag4[IJp1K]<0))))
        {
        d->eta(i,j) = 0.0;
        WL(i,j) = d->depth(i,j);
        }
        
        
        // DFSL slice
        pgc->gcsldf_update(p);
        pgc->solid_forcing_eta(p,WL);
        pgc->solid_forcing_eta(p,d->eta);
        pgc->solid_forcing_bed(p,d->bed);
    }
    }

    // DLM
    if(dlm_flag==1)
    {
        dlm_forcecalc(p,d,pgc,alpha,d->U,d->V,d->W,WL);
        dlm_forcing(p,d,pgc,alpha,d->U,d->V,d->W,WL);
        
        LOOP
        {
            UH[IJK] += alpha*p->dt*CPORNH*FX[IJK]*WL(i,j);
            
            d->U[IJK] += alpha*p->dt*CPORNH*FX[IJK];
        }
        
        LOOP
        {
            VH[IJK] += alpha*p->dt*CPORNH*FY[IJK]*WL(i,j);
            
            d->V[IJK] += alpha*p->dt*CPORNH*FY[IJK];
        }
        
        LOOP
        {
            WH[IJK] += alpha*p->dt*CPORNH*FZ[IJK]*WL(i,j);
            
            d->W[IJK] += alpha*p->dt*CPORNH*FZ[IJK];
        }
    }
    
    // impermeable membranes (X 330): implicit porous-jump forcing, sets the Poisson mobility d->MBETA
    if(p->X330>0)
    p6dof->membrane_forcing_nhflow(p,d,pgc,alpha,UH,VH,WH,WL);
    
    // closed cages and skirts of coral.txt
    if(d->wall!=nullptr)
    d->wall->forcing(p,d,pgc,iter,alpha,UH,VH,WH,WL);
    
    // flexible rod trees: sample, spread reaction, advance structure (final stage)
    if(prodtree!=nullptr)
    prodtree->start_nhflow(p,d,pgc,alpha,UH,VH,WH,WL,finalize);
    
    // people in the flood: their force on the water
    if(phuman!=nullptr)
    phuman->forcing_nhflow(p,d,pgc,alpha,UH,VH,WH,WL);

    // FEM solid structures: surface direct forcing, fluid loads, advance solid (final stage)
    if(pfem!=nullptr)
    pfem->start_nhflow(p,d,pgc,alpha,UH,VH,WH,WL,solid_flag==1,forcing_flag==1,finalize);
    
    pgc->gcsl_start4(p,d->eta,gcval_eta);
    pgc->gcsl_start4(p,WL,gcval_eta);
    pgc->gcsl_start4(p,d->bed,1);
    
    pgc->start4V(p,d->U,gcval_u);
    pgc->start4V(p,d->V,gcval_v);
    pgc->start4V(p,d->W,gcval_w);
    
    pgc->start4V(p,UH,gcval_uh);
    pgc->start4V(p,VH,gcval_vh);
    pgc->start4V(p,WH,gcval_wh);
    
    pgc->gciobc_update(p,d);
    
    p->dftime+=pgc->timer()-starttime;
}

void nhflow_forcing::fem_step_begin(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(pfem!=nullptr)
    pfem->nhf_step_begin(p,d,pgc);
}

bool nhflow_forcing::fem_step_redo(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    return pfem!=nullptr && pfem->nhf_step_redo(p,d,pgc);
}
