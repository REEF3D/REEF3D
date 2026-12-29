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

#include"komega_IM1.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"strain.h"
#include"solver.h"
#include"diffusion.h"
#include"ioflow.h"
#include"convection.h"
#include"turb_single.h"
#include"air_skip.h"
#include"komega_device.h"

komega_IM1::komega_IM1(lexer* p, fdm* a, ghostcell *pgc) : komega_func(p,a,pgc),kn(p),en(p)
{
	gcval_kin=20;
	gcval_eps=30;

    if(komega_device::use(p))
    pdev = new komega_device(p);
}

komega_IM1::~komega_IM1()
{
    delete pdev;
}

void komega_IM1::start(fdm* a, lexer* p, convection* pconvec, diffusion* pdiff,solver* psolv, ghostcell* pgc, ioflow* pflow, vrans *pvrans)
{
    // N 60: the model on the device
    if(pdev!=nullptr)
    {
        starttime=pgc->timer();

        if(pdev->start(p,a,pgc,pflow,this))
        {
        saved = false;
        p->kintime=pgc->timer()-starttime;

        if(p->mpirank==0 && (p->count%p->P12==0))
        cout<<"kin_iter: "<<p->kiniter<<"  omega_iter: "<<p->epsiter<<"  k-omega_time: "<<setprecision(3)<<p->kintime<<endl;

        return;
        }

        // the device gave up: the fields are those of the last step, which were not kept
        if(!saved)
        {
        saved = true;
        ktimesave(p,a,pgc);
        etimesave(p,a,pgc);

        LOOP
        eddyv0(i,j,k) = a->eddyv(i,j,k);
        pgc->start4(p,eddyv0,24);
        }

        delete pdev;
        pdev = nullptr;
    }

    // F 41: the terms of the equations in the water only
    const unsigned char *const air = turb_single_air(p,a,airm,true);

    inflow_turb(p,a,pgc);   // discharge inflow k, eps/omega into the inflow ghost cells (B 60 >= 1)
	wallf_update(p,a,pgc,wallf);

//kin
    starttime=pgc->timer();
	clearrhs(p,a);
    {
    const air_skip_scope as(air);
    pconvec->start(p,a,kin,4,a->u,a->v,a->w);
	pdiff->idiff_scalar(p,a,pgc,psolv,kin,eddyv0,kw_sigma_k,1.0);
	kinsource(p,a,pvrans);
	timesource(p,a,kn);
    }
    bckomega_start(a,p,kin,eps,gcval_kin);
    bckin_matrix(a,p,kin,eps);
    turb_single_rows(p,a,kin);   // F 41: the air takes no part in the model
	psolv->start(p,a,pgc,kin,a->rhsvec,4);
    // buoyancy sink (T 45): keep k >= 0 also against the explicit convection; the single phase (F 41) against
    // the undershoots of the WENO convection (T 12 5)
    if(p->T45==1 || turb_single(p))
    LOOP
    kin(i,j,k) = MAX(kin(i,j,k),0.0);
	pgc->start4(p,kin,gcval_kin);
    pgc->solid_forcing_lsm(p,a,kin);
	p->kintime=pgc->timer()-starttime;
	p->kiniter=p->solveriter;
	if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"kin_iter: "<<p->kiniter<<"  kin_time: "<<setprecision(3)<<p->kintime<<endl;

//omega
    starttime=pgc->timer();
	clearrhs(p,a);
    {
    const air_skip_scope as(air);
    pconvec->start(p,a,eps,4,a->u,a->v,a->w);
	pdiff->idiff_scalar(p,a,pgc,psolv,eps,eddyv0,kw_sigma_w,1.0);
	epssource(p,a,pvrans,kin);
	timesource(p,a,en);
    }
    bckomega_start(a,p,kin,eps,gcval_eps);
    bcomega_matrix(a,p,kin,eps);
    turb_single_rows(p,a,eps);
	psolv->start(p,a,pgc,eps,a->rhsvec,4);

    // the single phase (F 41): omega > 0. The WENO convection (T 12 5) can undershoot next to the large values at a wall. Below 0
    // omega had no destruction, and nu_t0 = 0 no diffusion: omega ran off to -1e13 and k, without
    // dissipation, to 1e9 m2/s2 (the weir with subcycling, validation CFD AMR speed/35). Such a cell takes
    // the value its own destruction leaves of that of the last step
    if(turb_single(p))
    LOOP
    if(eps(i,j,k)<=0.0)
    {
    const double e0 = MAX(en(i,j,k),0.0);
    eps(i,j,k) = e0/(1.0 + kw_beta*e0*p->dt);
    }

	epsfsf(p,a,pgc,pflow);
	pgc->start4(p,eps,gcval_eps);
    pgc->solid_forcing_lsm(p,a,eps);
	p->epstime=pgc->timer()-starttime;
	p->epsiter=p->solveriter;
	if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"omega_iter: "<<p->epsiter<<"  omega_time: "<<setprecision(3)<<p->epstime<<endl;

    {
    const air_skip_scope as(turb_single_air(p,a,airm,false));
	eddyvisc(p,a,pgc,pvrans);
    }
    pflow->turb_relax(p,a,pgc,a->eddyv);
	pgc->start4(p,a->eddyv,24);

    // F 41: from the water into the air (no flux of turbulence through the free surface)
    turb_single_extend(p,a,pgc,{&kin},gcval_kin);
    turb_single_extend(p,a,pgc,{&eps},gcval_eps);
    turb_single_extend(p,a,pgc,{&eddyv0,&a->eddyv});
}

void komega_IM1::ktimesave(lexer *p, fdm* a, ghostcell *pgc)
{
    // on the device the last step is there
    if(!saved)
    return;

    LOOP
    kn(i,j,k)=kin(i,j,k);
}

void komega_IM1::etimesave(lexer *p, fdm* a, ghostcell *pgc)
{
    if(!saved)
    return;

    LOOP
    en(i,j,k)=eps(i,j,k);
}

void komega_IM1::timesource(lexer* p, fdm* a, field& fn)
{
    count=0;
    LOOP
    {
        a->M.p[count] += 1.0/p->dt;

        a->rhsvec.V[count] += a->L(i,j,k) + fn(i,j,k)/p->dt;

	++count;
    }
}

void komega_IM1::clearrhs(lexer* p, fdm* a)
{
    count=0;
    LOOP
    {
    a->rhsvec.V[count]=0.0;
	a->L(i,j,k)=0.0;
	++count;
    }
}
