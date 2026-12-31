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

#include"6DOF_nhflow.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice4.h"
   
void sixdof_nhflow::ini(lexer *p, ghostcell *pgc)
{
}

void sixdof_nhflow::initialize(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->X10==1 || p->X10==2)
    for (int nb = 0; nb < number6DOF; nb++)
    {
    fb_obj[nb]->initialize_nhflow(p, d, pgc);
    
    // start pose of the hull for the ship boundary layer of the run (NHF_BL=2, 3)
    fb_obj[nb]->shipbl_step(p,nullptr,pgc);
    }
    
    // pressure ship: the level under the hull (X 207 0) is the initial level of the case minus the draft, the water depth
    // is that of the column (d->depth: after the bed sweeps of A 509); dry cells keep their state. initialize_shipwave sets
    // eta = -draft and WL from the bed as read in every cell: on steep slopes and at walls the difference to d->depth ran
    // off as waves in the first steps
    if(p->X10==3)
    for (int nb = 0; nb < number6DOF; nb++)
    {
    slice4 eta0(p),WL0(p);
    
    SLICELOOP4
    {
    eta0(i,j) = d->eta(i,j);
    WL0(i,j) = d->WL(i,j);
    }
    
    fb_obj[nb]->initialize_shipwave(p,pgc,d->eta,d->WL);
    
    SLICELOOP4
    {
    // (the second and the later ships: initialize_shipwave adds their hollow to the level it finds)
    const double es = p->X207==0 ? d->eta(i,j) - (nb>0 ? eta0(i,j) : 0.0) : 0.0;
    
    d->eta(i,j) = eta0(i,j);
    d->WL(i,j) = WL0(i,j);
    
    if(es<0.0 && p->wet[IJ]==1)
    {
    d->WL(i,j) = MAX(p->A544, eta0(i,j) + es + d->depth(i,j));
    d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
    }
    }
    
    pgc->gcsl_start4(p,d->eta,50);
    pgc->gcsl_start4(p,d->WL,50);
    }
    
    if(p->X10==4)
    for (int nb = 0; nb < number6DOF; nb++)
    fb_obj[nb]->initialize_wavemaker(p,d,pgc,d->eta,d->WL);
}

void sixdof_nhflow::initialize(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

void sixdof_nhflow::initialize(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_nhflow::start_sflow(lexer *p, fdm2D *b, ghostcell *pgc, int iter, slice &fsglobal, slice &P, slice &Q, slice &w, slice &fx, slice &fy, slice &fz, bool finalize)
{
}

void sixdof_nhflow::start_cfd(lexer* p, fdm* a, ghostcell* pgc, int iter, field &uvel, field &vvel, field &wvel, field &fx, field &fy, field &fz, bool finalize)
{
}

