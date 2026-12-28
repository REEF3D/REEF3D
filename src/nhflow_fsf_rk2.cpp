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
#include"nhflow_fsf_f.h"
#include"lexer.h"
#include"nhflow_curv.h"
#include"nhflow_bodyflux.h"
#include"fdm_nhf.h"
#include"seastate_nhflow.h"
#include"nhflow_lock.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"patchBC_interface.h"
#include"vrans.h"

nhflow_fsf_f::nhflow_fsf_f(lexer *p, fdm_nhf* d, ghostcell *pgc, ioflow *pflow, patchBC_interface *ppBC) : eps(1.0e-6),P(p),Q(p),K(p)
{
    pBC = ppBC;
    
    p->Iarray(temp,p->imax*p->jmax);
    
    if(p->F50==1)
	gcval_eta = 51;
    
    if(p->F50==2)
	gcval_eta = 52;
    
    if(p->F50==3)
	gcval_eta = 53;
    
    if(p->F50==4)
	gcval_eta = 54;
}

nhflow_fsf_f::~nhflow_fsf_f()
{
    delete [] temp;
}

void nhflow_fsf_f::start(lexer* p, fdm_nhf* d, ghostcell* pgc, ioflow* pflow)
{
}

void nhflow_fsf_f::update(lexer *p, fdm_nhf* d, ghostcell *pgc, slice &f)
{
}

void nhflow_fsf_f::rk2_step1(lexer* p, fdm_nhf* d, ghostcell* pgc, ioflow* pflow, double *U, double *V, double *W, slice &WLRK1, slice &WLRK2, double alpha)
{
    pflow->fsfinflow_flux_nhflow(p,d,pgc);
    
    SLICELOOP4
    K(i,j) = 0.0;
    
    LOOP
    WETDRY
    {
    if(p->geo_curv==1)
    K(i,j) += -p->DZN[KP]*nhflow_curv::divh(p,d->FEx,d->FEy,i,j,k);
    else
    if(!nhflow_srchull::mirror() || d->FB[IJK]>=0.0)   // EXPERIMENT NHF_SRC_FORCE=3: the ghost cells inside the hull are no water
    K(i,j) += -p->DZN[KP]*((d->FEx[IJK] - d->FEx[Im1JK])/p->DXN[IP]  + (d->FEy[IJK] - d->FEy[IJm1K])/p->DYN[JP]*p->y_dir);
    }
    
    // ship lock (lock.txt): the discharge of the ports, before the rate of the level: under a hull that covers the column in
    // part it raises the water over the open part only
    if(d->lock!=nullptr)
    d->lock->mass_source(p,K);
    
    // VRANS: d/dt int_{-h}^{eta} n dz = n(eta) deta/dt -> divide the column divergence by the
    // porosity at the free surface, not layer by layer (mass error for vertically varying n)
    SLICELOOP4
    {
    k = p->knoz-1;
    K(i,j) /= PORSURFNH;
    K(i,j) = nhflow_bodyflux::level_rate(p,d,IJK,K(i,j));    // X 15 11: over the open part of the column
    }
    
    // EXPERIMENT NHF_SRC: the sources of the column (nhflow_srchull.h)
    if(nhflow_srchull::active() && (nhflow_srchull::opt()&4)==0)
    LOOP
    WETDRY
    K(i,j) += p->DZN[KP]*(nhflow_srchull::at(IJK)*d->WL(i,j) + nhflow_srchull::back(IJK));
    
    // REEF3D::SEASTATE: Stokes transport in the continuity (A 751 2)
    if(d->wave!=nullptr)
    d->wave->mass_source(p,d,K);
    
    // ship lock (lock.txt): the correction of the volume of a closed chamber
    if(d->lock!=nullptr)
    d->lock->mass_correction(p,K);
    
    
    SLICELOOP4
    WLRK1(i,j) = d->WL(i,j) + p->dt*K(i,j);
    
     
    pflow->WL_relax(p,pgc,WLRK1,d->depth);
    pflow->fsfinflow_nhflow(p,d,pgc,WLRK1);
    if(d->wave!=nullptr)
    d->wave->wl_ghostcells(p,d,WLRK1);
    pgc->gcsl_start4(p,WLRK1,gcval_eta);
    
    SLICELOOP4
    {
    d->eta_n(i,j) = d->eta(i,j);
    d->detadt_n(i,j) = d->detadt(i,j);
    }
    
    SLICELOOP4
    d->eta(i,j) = WLRK1(i,j) - d->depth(i,j);
    
    SLICELOOP4
    d->detadt(i,j) = K(i,j);
    
    pgc->gcsl_start4(p,d->eta,gcval_eta);
    pgc->gcsl_start4(p,d->detadt,1);
    
    pgc->solid_forcing_eta(p,WLRK1);
    pgc->solid_forcing_eta(p,d->eta);
    
    wetdry(p,d,pgc,U,V,W,WLRK1); 
}

void nhflow_fsf_f::rk2_step2(lexer* p, fdm_nhf* d, ghostcell* pgc, ioflow* pflow, double *U, double *V, double *W, slice &WLRK1, slice &WLRK2, double alpha)
{
    pflow->fsfinflow_flux_nhflow(p,d,pgc);
    
    SLICELOOP4
    K(i,j) = 0.0;
    
    LOOP
    WETDRY
    {
    if(p->geo_curv==1)
    K(i,j) += -p->DZN[KP]*nhflow_curv::divh(p,d->FEx,d->FEy,i,j,k);
    else
    if(!nhflow_srchull::mirror() || d->FB[IJK]>=0.0)   // EXPERIMENT NHF_SRC_FORCE=3: the ghost cells inside the hull are no water
    K(i,j) += -p->DZN[KP]*((d->FEx[IJK] - d->FEx[Im1JK])/p->DXN[IP]  + (d->FEy[IJK] - d->FEy[IJm1K])/p->DYN[JP]*p->y_dir);
    }
    
    // ship lock (lock.txt): the discharge of the ports, before the rate of the level: under a hull that covers the column in
    // part it raises the water over the open part only
    if(d->lock!=nullptr)
    d->lock->mass_source(p,K);
    
    // VRANS: d/dt int_{-h}^{eta} n dz = n(eta) deta/dt -> divide the column divergence by the
    // porosity at the free surface, not layer by layer (mass error for vertically varying n)
    SLICELOOP4
    {
    k = p->knoz-1;
    K(i,j) /= PORSURFNH;
    K(i,j) = nhflow_bodyflux::level_rate(p,d,IJK,K(i,j));    // X 15 11: over the open part of the column
    }
    
    // EXPERIMENT NHF_SRC: the sources of the column (nhflow_srchull.h)
    if(nhflow_srchull::active() && (nhflow_srchull::opt()&4)==0)
    LOOP
    WETDRY
    K(i,j) += p->DZN[KP]*(nhflow_srchull::at(IJK)*WLRK1(i,j) + nhflow_srchull::back(IJK));
    
    // REEF3D::SEASTATE: Stokes transport in the continuity (A 751 2)
    if(d->wave!=nullptr)
    d->wave->mass_source(p,d,K);
    
    // ship lock (lock.txt): the correction of the volume of a closed chamber
    if(d->lock!=nullptr)
    d->lock->mass_correction(p,K);
    
    SLICELOOP4
    d->WL(i,j) = 0.5*d->WL(i,j) + 0.5*WLRK1(i,j) + 0.5*p->dt*K(i,j);
    
    pflow->WL_relax(p,pgc,d->WL,d->depth);
    pflow->fsfinflow_nhflow(p,d,pgc,d->WL);
    if(d->wave!=nullptr)
    d->wave->wl_ghostcells(p,d,d->WL);
    pgc->gcsl_start4(p,d->WL,gcval_eta);
    
    SLICELOOP4
    d->eta_n(i,j) = d->eta(i,j);
    
    SLICELOOP4
    d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
    
    SLICELOOP4
    d->detadt_n(i,j) = d->detadt(i,j);
    
    SLICELOOP4
    d->detadt(i,j) = K(i,j);
    
    pgc->gcsl_start4(p,d->eta,gcval_eta);
    pgc->gcsl_start4(p,d->detadt,1);
    
    pgc->solid_forcing_eta(p,d->WL);
    pgc->solid_forcing_eta(p,d->eta);
    
    wetdry(p,d,pgc,U,V,W,d->WL); 
}

