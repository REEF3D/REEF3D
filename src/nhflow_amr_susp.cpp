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


#include"nhflow_amr_fill.h"
#include"nhflow_momentum_func.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"solver.h"
#include"sediment_f.h"
#include"reefamr_krylov.h"
#include<mpi.h>
#include<functional>

using namespace nhflow_amr_detail;

// Suspended load (S 12 1) of NHFLOW on multi-block grids (G 50 1, without refinement).
//
// Every grid (the native grid with block 0, the blocks 1..) has its own sediment object with its own suspended load
// (nhflow_suspended_IM1). The step is that of one grid (sediment_f::start_susp_nhflow, after the turbulence and before the
// bed update, the explicit and the semi-implicit momentum):
//   1. the state and the concentration of the cells around the blocks and of the ring of the native grid from the grid that
//      holds them, the sigma grid of every grid with them (already there with a turbulence model: turb_composite0)
//   2. every grid assembles its system (start_part 0): implicit upwind convection with the volume fluxes of the flow step,
//      conservative diffusion, settling, the exchange with its own bed
//   3. one BiCGStab over the cells of all grids (the composite solver of nhflow_amr_diff.cpp as for the turbulence, df_l0)
//   4. every grid books the exchange with its bed (start_part 1), which its Exner step takes (sediment_step_nhflow)
// The two grids of a face see the same volume flux, the same diffusivity, depth and metric: what leaves a block enters the
// next one. The balance of the log is the sum over the columns of all blocks.

void nhflow_amr::susp_fill0(ghostcell *pgc)
{
    const int K = p0->knoz;

    auto put = [&](int g, const reefamr_fill &f, const double *w)
    {
        lexer *q = glex(g);
        double *a = gfd(g)->CONC;
        for(int k=0; k<K; ++k)
        a[cidx(q,f.di,f.dj,k)] = w[k];
    };

    fill_run0(K,7097,
              [&](const reefamr_fill &f, double *v)
              {
                  if(f.kind!=0)
                  {
                      for(int k=0; k<K; ++k)
                      v[k] = 0.0;
                      return;
                  }
                  const double *a = gfd(f.g)->CONC;
                  lexer *q = glex(f.g);
                  for(int k=0; k<K; ++k)
                  v[k] = a[cidx(q,f.si,f.sj,k)];
              },
              [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w) { put(id,f,w); },
              [&](const reefamr_fill &f, const double *w) { put(-1,f,w); });

    // the ring cells in the partition halos of the native grid
    if(p0->mpi_size>1)
    {
        pgc->gcparaxV(p0,d0->CONC,20);
        pgc->gcparacoxV(p0,d0->CONC,20);
    }
}

bool nhflow_amr::susp_step_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow, solver *psolv, sediment_f *s0)
{
    if(nblk==0 || p->S12==0)
    return false;

    // the time step of the blocks (the momentum sets it again)
    for(int id : lev[0])
    {
        lexer *pp = NP(id)->pp;
        pp->dt = p->dt;
        pp->dt_old = p->dt_old;
        pp->simtime = p->simtime;
        pp->count = p->count;
        pp->amr_follow(*p);
    }

    // with a turbulence model turb_composite0 of this step has filled the state and updated the sigma grids
    if(!turb || turb_c0count!=p->count)
    {
        fill_level0(pgc,-1);
        mom0->sigma_update(p,d,pgc,d->WL);
        reefamr_comms_off guard(pgc);
        for(int id : lev[0])
        {
            nhflow_amr_patch *c = NP(id);
            pscope ps(pgc,c->d,d0);
            c->pmom->sigma_update(c->pp,c->d,pgc,c->d->WL);
        }
    }

    susp_fill0(pgc);

    solver *cap = df_capsolver();
    df_l0 = true;
    df_grids0();

    for(int part=0; part<2; ++part)
    {
        {
        reefamr_comms_off guard(pgc);
        for(int id : lev[0])
        {
            nhflow_amr_patch *c = NP(id);
            pscope ps(pgc,c->d,d0);
            dcur = id;
            c->sed->amr_susp_part(c->pp,c->d,pgc,c->pflow,cap,part);
        }
        }
        dcur = -1;
        s0->amr_susp_part(p,d,pgc,pflow,(part==0 ? cap : psolv),part);

        if(part==1)
        break;

        // the tolerance of nhflow_suspended_IM1
        const double n43 = p->N43;
        p->N43 = MIN(n43,1.0e-12);
        df_core(p);
        p->N43 = n43;

        df_sync(REEFAMR_NVEC);

        for(int g=-1; g<(int)P.size(); ++g)
        {
            const dgrid &D = dg[g+1];
            const double *dx = dvec(g,REEFAMR_NVEC);
            for(int qq : D.aq)
            D.x[qq] += dx[qq];
        }
    }

    df_l0 = false;

    // sediment balance (every P 12 steps): the columns of all blocks
    if(p->count%p->P12==0)
    {
        double v[4]={0.0,0.0,0.0,0.0};
        for(int g=-1; g<(int)P.size(); ++g)
        gsed(g)->amr_susp_balance(glex(g),gfd(g),[&](int ii, int jj) { return own0(g,ii,jj); },v);
        s0->amr_susp_print(p,pgc,v);
    }

    return true;
}
