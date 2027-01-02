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

#include"sediment_f.h"
#include"sediment_fdm.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"convection.h"
#include"ioflow.h"
#include"topo.h"
#include"bedshear.h"
#include"patchBC_interface.h"
#include"sediment_exner.h"
#include"sediment_mixture.h"
#include"nhflow_suspended.h"
#include"ckpt_pack.h"
#include"reefckpt.h"
// the classes deleted in the destructor (deleting a pointer to an incomplete type ran no destructor)
#include"bedload.h"
#include"bedconc.h"
#include"sandslide.h"
#include"topo_relax.h"
#include"vrans.h"
#include"bedslope.h"
#include"bedshear_reduction.h"
#include"nhflow_scalar_convection.h"
#include"nhflow_diffusion.h"
#include"bedload_direction.h"
#include"sediment_roughness.h"
#include"sediment_waves.h"
#include"sediment_inflow.h"
#include"bedload_waves.h"
#include"sediment_susp2D.h"
#include"slice1.h"
#include"slice2.h"

sediment_f::sediment_f(lexer *p, ghostcell *pgc, turbulence *pturb, patchBC_interface *ppBC)
{

    pBC = ppBC;
    
    sediment_logic(p,pgc,pturb);

	
    
    volume_token=0;
    
    if(p->F50==1)
	gcval_eta = 51;
    
    if(p->F50==2)
	gcval_eta = 52;
    
    if(p->F50==3)
	gcval_eta = 53;
    
    if(p->F50==4)
	gcval_eta = 54;
    
    psed = this;
}

sediment_f::sediment_f(lexer *p, ghostcell *pgc, turbulence *pturb, patchBC_interface *ppBC, int amr) : amrgrid(amr)
{
    pBC = ppBC;

    sediment_logic(p,pgc,pturb);

    volume_token=0;

    if(p->F50==1)
	gcval_eta = 51;

    if(p->F50==2)
	gcval_eta = 52;

    if(p->F50==3)
	gcval_eta = 53;

    if(p->F50==4)
	gcval_eta = 54;

    psed = this;
}

sediment_f::~sediment_f()
{
    // the grids of the mesh refinement come and go with the regrids (the level-0 object lives for the run)
    delete pbed;
    delete pcbed;
    delete pslide;
    delete prelax;
    delete pvrans;
    delete pslope;
    delete preduce;
    delete ptopo;
    delete pnhfsusp;
    delete pnhfsuspdisc;
    delete pnhfsuspdiff;
    delete pbedshear;
    delete pbeddir;
    delete pks;
    delete pwaves;
    delete s->pinflow;
    delete psusp2D;
    delete Psave;
    delete pl_P0; delete pl_aP; delete pl_Q0; delete pl_aQ;
    delete pl_U0; delete pl_aU; delete pl_V0; delete pl_aV;
    delete gw_H; delete gw_w; delete gw_phi; delete gw_D; delete gw_Hn;
    delete pp_f; delete pp_fmax; delete pp_fmin;
    delete Qsave;
    delete Vtx;
    delete Vty;
    delete s;
}

void sediment_f::start_cfd(lexer *p, fdm *a, ghostcell *pgc, ioflow *pflow, reinitopo *preto, solver *psolv)
{
    sedcalc=0;
    
	if((p->S41==1 && p->count>=p->S43) || (p->S41==2 && p->simtime>=p->S45) || (p->S41==3 && p->simtime/p->wT>=p->S47))
	{
		if(p->S42==1 && p->count%p->S44==0)
		sediment_algorithm_cfd(p,a,pgc,pflow,preto,psolv);
		
		if(p->S42==2 && p->simtime>=p->sedsimtime)
		{
		sediment_algorithm_cfd(p,a,pgc,pflow,preto,psolv);
		p->sedsimtime = p->simtime + p->S46;
		}
		
		if(p->S42==3  && p->simtime/p->wT>=p->sedwavetime)
		{            
		sediment_algorithm_cfd(p,a,pgc,pflow,preto,psolv);
		p->sedwavetime = p->simtime/p->wT + p->S48;
		}
    
    sedcalc=1;
	}
    
    if(sedcalc==0)
    {
    fill_bedk(p,a,pgc);
    waterlevel(p,a,pgc);
    pbedshear->taubed(p,a,pgc,s);
    }
}

void sediment_f::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow)
{
    if((p->S41==1 && p->count>=p->S43) || (p->S41==2 && p->simtime>=p->S45) || (p->S41==3 && p->simtime/p->wT>=p->S47 && p->count>0))
	{
		if(p->S42==1 && p->count%p->S44==0)
		sediment_algorithm_nhflow(p,d,pgc,pflow);
		
		if(p->S42==2 && p->simtime>=p->sedsimtime)
		{
		sediment_algorithm_nhflow(p,d,pgc,pflow);
		p->sedsimtime = p->simtime + p->S46;
		}
		
		if(p->S42==3  && p->simtime/p->wT>=p->sedwavetime )
		{
		sediment_algorithm_nhflow(p,d,pgc,pflow);
		p->sedwavetime = p->simtime/p->wT + p->S48;
		}
	}
}

// the conditions of start_sflow
bool sediment_f::due_sflow(lexer *p)
{
    if(!((p->S41==1 && p->count>=p->S43) || (p->S41==2 && p->simtime>=p->S45) || (p->S41==3 && p->simtime/p->wT>=p->S47 && p->count>0)))
    return false;

    return psusp2D!=nullptr || (p->S42==1 && p->count%p->S44==0) || (p->S42==2 && p->simtime>=p->sedsimtime)
        || (p->S42==3 && p->simtime/p->wT>=p->sedwavetime);
}

void sediment_f::start_sflow(lexer *p, fdm2D *b, ghostcell *pgc, ioflow *pflow, slice &P, slice &Q)
{
    if((p->S41==1 && p->count>=p->S43) || (p->S41==2 && p->simtime>=p->S45) || (p->S41==3 && p->simtime/p->wT>=p->S47 && p->count>0))
	{
        // depth-averaged suspended load (S 120): every flow step
        if(psusp2D!=nullptr)
        susp_sflow(p,b,pgc,P,Q);
        
		if(p->S42==1 && p->count%p->S44==0)
		sediment_algorithm_sflow(p,b,pgc,pflow,P,Q);
		
		if(p->S42==2 && p->simtime>=p->sedsimtime)
		{
		sediment_algorithm_sflow(p,b,pgc,pflow,P,Q);
		p->sedsimtime = p->simtime + p->S46;
		}
		
		if(p->S42==3  && p->simtime/p->wT>=p->sedwavetime )
		{
		sediment_algorithm_sflow(p,b,pgc,pflow,P,Q);
		p->sedwavetime = p->simtime/p->wT + p->S48;
		}
	}
}





// ---------------------------------------------------------------------------------------------
// checkpoints (P 48, I 45): the scalars of the bed update (sediment_exner), of the wave-averaged bed shear
// (S 16 9), of the multi-fraction bed (S 51) and of the NHFLOW suspended load; the slices and fields of
// all sediment objects are in the registry of the grid (CFD: cfd_ckpt; NHFLOW, SFLOW: under the tag "reg")
// ---------------------------------------------------------------------------------------------

void sediment_f::ckpt_state(lexer *p, std::vector<double> &v)
{
    ckpt_put w{v};
    w.d(1.0);   // version
    w.i(volume_token); w.d(volume0);
    std::vector<double> ex;
    exner()->ckpt_state(ex);
    w.vd(ex);
    w.d(*pbedshear->ckpt_tw_old()); w.d(*pbedshear->ckpt_tw_dt()); w.i(*pbedshear->ckpt_tw_count());
    const int nf = (s->pmix!=nullptr) ? s->pmix->nf : 0;
    w.i(nf);
    for(int q=0; q<nf; ++q)
    w.i(s->pmix->noneq_ini_k[q]);
    int *wl = (pnhfsusp!=nullptr) ? pnhfsusp->ckpt_wlini() : nullptr;
    w.i(wl!=nullptr ? *wl : 0);

    // a block of a multi-block grid with suspended load: the registry of a block has its grid arrays only
    double *acc = (amrgrid==1 && pnhfsusp!=nullptr) ? pnhfsusp->ckpt_acc() : nullptr;
    if(acc!=nullptr)
    {
    w.d(acc[0]); w.d(acc[1]);
    }
}

bool sediment_f::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    ckpt_get r{v};
    double version=0.0;
    r.d(version);
    if(!r.ok || int(version)!=1)
    return false;
    r.i(volume_token); r.d(volume0);
    std::vector<double> ex;
    r.vd(ex);
    size_t k=0;
    exner()->ckpt_restore(ex,k);
    r.d(*pbedshear->ckpt_tw_old()); r.d(*pbedshear->ckpt_tw_dt()); r.i(*pbedshear->ckpt_tw_count());
    int nf=0;
    r.i(nf);
    if(nf!=((s->pmix!=nullptr) ? s->pmix->nf : 0))
    return false;
    for(int q=0; q<nf; ++q)
    r.i(s->pmix->noneq_ini_k[q]);
    int wl=0;
    r.i(wl);
    if(pnhfsusp!=nullptr && pnhfsusp->ckpt_wlini()!=nullptr)
    *pnhfsusp->ckpt_wlini() = wl;
    double *acc = (amrgrid==1 && pnhfsusp!=nullptr) ? pnhfsusp->ckpt_acc() : nullptr;
    if(acc!=nullptr)
    {
    r.d(acc[0]); r.d(acc[1]);
    }
    return r.ok && k==ex.size();
}

// the rank: the cumulative limiter volume of the multi-fraction bed (its log)
void sediment_f::ckpt_rank_state(lexer *p, std::vector<double> &v)
{
    if(s->pmix!=nullptr)
    v.assign(s->pmix->ckpt_clip(),s->pmix->ckpt_clip()+s->pmix->nf);
}

bool sediment_f::ckpt_rank_restore(lexer *p, ghostcell *pgc, const std::vector<std::vector<double>> &v, bool same)
{
    if(same && s->pmix!=nullptr && v.size()==1 && (int)v[0].size()==s->pmix->nf)
    std::copy(v[0].begin(),v[0].end(),s->pmix->ckpt_clip());
    return true;
}

double* sediment_f::ckpt_wln()
{
    return (pnhfsusp!=nullptr) ? pnhfsusp->ckpt_wln() : nullptr;
}

// NHFLOW: what the beach remembers from step to step. The objects make these arrays at their first call, a run that
// restarts does not have them yet: they are made here and filled from the checkpoint, by name, so that they fit another
// decomposition as well. Without them a restart began with the water table at the still water level, the pore pressure in
// equilibrium, no acceleration of the near-bed velocity and a drained bed.
//   sed_twet    the time each column was last under water (stable slope of the draining bed, sediment_drained_slope.cpp)
//   sed_pl_*    S 37 2: the velocities of the last step and their accelerations
//   sed_gw_*    S 150: the water table and the seepage velocity
//   sed_pp_*    S 156: the pore head (a slice per level), its diffusivity, the pressure gradient and its extremes
// A checkpoint of an older version has none of them: the state starts again, as before.
bool sediment_f::ckpt_beach(lexer *p, reefckpt &ck, bool write)
{
    const size_t ns = size_t(p->imax)*size_t(p->jmax);
    const int nz = 100;   // sediment_porepressure.cpp
    bool ok = true;

    auto sl = [&](const std::string &n, double *V)
    {
        if(write)
        ck.put_S(n,V);

        else
        ok = ck.has(n) && ck.get_S(n,V) && ok;
    };

    auto make4 = [&](slice4 *&f) { if(f==nullptr) f = new slice4(p); };

    // times and levels
    if(write)
    {
    std::vector<double> v;
    ckpt_put w{v};
    w.d(pl_t0); w.d(gw_t0); w.d(gw_tprint); w.d(gw_zA); w.d(pp_t0); w.d(pp_tprint);
    ck.blob("sed_beach",v);
    }

    else
    {
        if(!ck.has("sed_beach"))
        return true;

    const std::vector<double> v = ck.get_blob("sed_beach");
    ckpt_get r{v};
    r.d(pl_t0); r.d(gw_t0); r.d(gw_tprint); r.d(gw_zA); r.d(pp_t0); r.d(pp_tprint);
    ok = r.ok;
    }

    // stable slope of the draining bed
    if(write ? ds_twet.size()==ns : (p->S90>0 && ck.has("sed_twet")))
    {
    ds_twet.resize(ns);
    sl("sed_twet",ds_twet.data());
    }

    // phase lead
    if(write ? pl_P0!=nullptr : (p->S37==2 && ck.has("sed_pl_P0")))
    {
        if(pl_P0==nullptr)
        {
        pl_P0 = new slice1(p); pl_aP = new slice1(p);
        pl_Q0 = new slice2(p); pl_aQ = new slice2(p);
        }
    make4(pl_U0); make4(pl_aU); make4(pl_V0); make4(pl_aV);

    sl("sed_pl_P0",pl_P0->V); sl("sed_pl_aP",pl_aP->V); sl("sed_pl_Q0",pl_Q0->V); sl("sed_pl_aQ",pl_aQ->V);
    sl("sed_pl_U0",pl_U0->V); sl("sed_pl_aU",pl_aU->V); sl("sed_pl_V0",pl_V0->V); sl("sed_pl_aV",pl_aV->V);
    }

    // seepage
    if(write ? gw_H!=nullptr : (p->S150>0 && ck.has("sed_gw_H")))
    {
    make4(gw_H); make4(gw_w); make4(gw_phi); make4(gw_D); make4(gw_Hn);

    sl("sed_gw_H",gw_H->V); sl("sed_gw_w",gw_w->V);
    }

    // pore pressure
    if(write ? pp_u.size()==ns*nz : (p->S156>0.0 && ck.has("sed_pp_cv")))
    {
    pp_u.resize(ns*nz);
    pp_cv.resize(ns);
    make4(pp_f); make4(pp_fmax); make4(pp_fmin);

    sl("sed_pp_cv",pp_cv.data());
    sl("sed_pp_f",pp_f->V); sl("sed_pp_fmax",pp_fmax->V); sl("sed_pp_fmin",pp_fmin->V);

    std::vector<double> lev(ns);

        for(int q=0; q<nz; ++q)
        {
            if(write)
            for(size_t n=0; n<ns; ++n)
            lev[n] = pp_u[n*nz + q];

        sl("sed_pp_u"+std::to_string(q),lev.data());

            if(!write)
            for(size_t n=0; n<ns; ++n)
            pp_u[n*nz + q] = lev[n];
        }
    }

    return ok;
}
