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
--------------------------------------------------------------------*/

#include"6DOF_void.h"
#include"lexer.h"
#include"coral/reef3d/coral_sixdof_mooring.h"
#include"fdm.h"
#include"ghostcell.h"
#include"net_interface.h"
#include"coral/reef3d/coral_membranes.h"
#include<sys/stat.h>

void sixdof_void::initialize(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

void sixdof_void::initialize(lexer *p, fdm *a, ghostcell *pgc)
{    
    if(p->mpirank==0 && (p->X310>0 || p->X320>0))
    cout<<"6DOF: ini mooring/net"<<endl;
    
    coral_sixdof_mooring::create(p,pgc,pmooring);

     pnetinter->initialize_cfd(p,a,pgc);
    
    if(p->X320>0)
    {
    Xne.resize(p->net_count);
    Yne.resize(p->net_count);
    Zne.resize(p->net_count);
    Kne.resize(p->net_count);
    Mne.resize(p->net_count);
    Nne.resize(p->net_count);
    }
    
    // ghostcell update
    pgc->gcdf_update(p,a);

    // Ini parameters
	p->ufbi=p->vfbi=p->wfbi=0.0;
	p->pfbi=p->qfbi=p->rfbi=0.0;
    p->xg=p->yg=p->zg=0.0;

    quatRotMat << 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0;
}

void sixdof_void::initialize(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->mpirank==0 && (p->X310>0 || p->X320>0))
    cout<<"6DOF: ini mooring/net"<<endl;
    
    // Mooring
    coral_sixdof_mooring::create(p,pgc,pmooring);	
    
    // Net
    pnetinter->initialize_nhflow(p,d,pgc);
    
    // impermeable membranes (closed cages)
    if(p->X330>0)
    {
    pmembranes = new coral_membranes;
    pmembranes->ini(p,d,pgc);
    }
    
    if(p->X320>0)
    {
    Xne.resize(p->net_count);
    Yne.resize(p->net_count);
    Zne.resize(p->net_count);
    Kne.resize(p->net_count);
    Mne.resize(p->net_count);
    Nne.resize(p->net_count);
    }

    // Ini parameters
	p->ufbi=p->vfbi=p->wfbi=0.0;
	p->pfbi=p->qfbi=p->rfbi=0.0;
    p->xg=p->yg=p->zg=0.0;

    quatRotMat << 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0;
}