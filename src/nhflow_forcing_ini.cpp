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
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"6DOF.h"

void nhflow_forcing::forcing_ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(solid_flag==1)
    {
    if(p->mpirank==0 && !amr_grid)
    cout<<"Forcing ini "<<endl;
    
   
    
    // ************************
    // start raycast
    geometry_ini(p, d, pgc);
    objects_create_forcing(p, pgc);
    ray_cast(p, d, pgc, d->SOLID);
    // ************************
    
    SLICELOOP4
	d->depth(i,j) = p->wd - d->bed(i,j);
    }
    
    // open cell faces (explicit schemes)
    open_faces_ini(p,d,pgc);
    
    // --------------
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
    p->DF[IJK]=-1;
    
    pgc->startintV(p,p->DF,1);
    
    // -------------
    if(dlm_flag==1)
    objects_create_forcing(p, pgc);
    
    // DFSL slice
    pgc->gcsldf_update(p);
    pgc->solid_forcing_eta(p,d->WL);
    pgc->solid_forcing_eta(p,d->eta);
    pgc->solid_forcing_bed(p,d->bed);
    
}

void nhflow_forcing::reset(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(forcing_flag==1 || dlm_flag==1)
    {
    LOOP
    {
    FX[IJK] = 0.0;   
    FY[IJK] = 0.0;   
    FZ[IJK] = 0.0;   
    d->FHB[IJK] = 0.0;
    }

    SLICELOOP4
    fe(i,j) = 0.0;
    }
    
    // porous floating bodies without static VRANS: clear POR, the bodies re-stamp it with MIN
    if(p->X10>0 && p->X16==1 && p->B200==0)
    LOOP
    d->POR[IJK] = 1.0;
}
