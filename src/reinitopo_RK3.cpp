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

#include"reinitopo_RK3.h"
#include"gradient.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"convection.h"
#include"ioflow.h"
#include"reinidisc_f.h"
#include"reini_fsm.h"
#include<vector>

// topo and solid level set reinitialisation (name: "topo" or "solid", used in the start message)
reinitopo_RK3::reinitopo_RK3(lexer* p, const char *name) : f(p),frk1(p),frk2(p),L(p),dt(p),name(name)
{

	if(p->S50==1)
	gcval_topo=151;

	if(p->S50==2)
	gcval_topo=152;

	if(p->S50==3)
	gcval_topo=153;
	
	if(p->S50==4)
	gcval_topo=150;

	gcval_initopo=150;
	
	prdisc = new reinidisc_f(p,true,1.0e-6);

    time_preproc(p);    
}

reinitopo_RK3::~reinitopo_RK3()
{
}

void reinitopo_RK3::start(lexer* p, fdm* a, ghostcell* pgc, field &f)
{ 
    gcval=gcval_topo;

	pgc->start4a(p,f,gcval);
	
	if(p->count==0)
	{
    if(p->mpirank==0)
	cout<<"initializing "<<name<<"..."<<endl<<endl;
    gcval=gcval_initopo;
	pgc->start4a(p,f,gcval);

        // the signed distance by fast sweeping, then a few iterations of the PDE (a pseudo time of about
        // 5 cells), as the free surface in reini_RK3; on a patch of the mesh refinement (no exchange) the
        // PDE alone, until it has crossed the domain twice.  The iterations smooth the distance next to the
        // surface: with the sweeping alone the flow past a circular pier was not symmetric
        // (cfd_3d_pier_komega: a side force of 4 % of the drag)
        if(p->amr_patch==0)
        {
            sweep(p,a,pgc,f);
            pgc->start4a(p,f,gcval);
            reiniter=MAX(10,int(ceil(5.0/p->F43)));
        }
        else
        reiniter=2*int(p->maxlength/(p->F43*p->DXM));
	}

	if(p->count>0)
	step(p,a);

    for(int q=0;q<reiniter;++q)
    {
	// Step 1
	prdisc->start(p,a,pgc,f,L,6);

	LOOP
	frk1.V[IJK] = f.V[IJK] + dt.V[IJK]*L.V[IJK];

	pgc->start4a(p,frk1,gcval);
    

    // Step 2
    prdisc->start(p,a,pgc,frk1,L,6);

	LOOP
	frk2.V[IJK]=  0.75*f.V[IJK] + 0.25*frk1.V[IJK] + 0.25*dt.V[IJK]*L.V[IJK];

	pgc->start4a(p,frk2,gcval);


    // Step 3
    prdisc->start(p,a,pgc,frk2,L,6);

	LOOP
	f.V[IJK] = (1.0/3.0)*f.V[IJK] + (2.0/3.0)*frk2.V[IJK] + (2.0/3.0)*dt.V[IJK]*L.V[IJK];

	pgc->start4a(p,f,gcval);
	}
}

// The fast sweeping (reini_fsm.cpp).  The cells with a change of sign to a face neighbour keep their value
// exactly, as in the PDE (reinidisc_f, fixed_interface): the distance to the surface that the grid was
// made with stays, also next to edges and corners
void reinitopo_RK3::sweep(lexer* p, fdm* a, ghostcell* pgc, field &f)
{
    const int sI = p->jmax*p->kmax, sJ = p->kmax;
    std::vector<int> cell;
    std::vector<double> val;

    LOOP
    {
        const double *const F = f.V + (IJK);
        const bool out = F[0]>=0.0;

        if((F[sI]>=0.0)!=out || (F[-sI]>=0.0)!=out || (F[1]>=0.0)!=out || (F[-1]>=0.0)!=out
        || (p->j_dir==1 && ((F[sJ]>=0.0)!=out || (F[-sJ]>=0.0)!=out)))
        {
            cell.push_back(IJK);
            val.push_back(F[0]);
        }
    }

    reini_fsm(p,a,pgc,f);

    for(size_t q=0; q<cell.size(); ++q)
    f.V[cell[q]] = val[q];
}

void reinitopo_RK3::step(lexer* p, fdm *a)
{

	reiniter=p->G541;
}

void reinitopo_RK3::time_preproc(lexer* p)
{	
    n=0;
	LOOP
	{
	if(p->j_dir==0)
    dt.V[IJK] = p->F43*MIN(p->DXP[IP],p->DZP[KP]);
    
    if(p->j_dir==1)
	dt.V[IJK] = p->F43*MIN3(p->DXP[IP],p->DYP[JP],p->DZP[KP]);
	++n;
	}
}


