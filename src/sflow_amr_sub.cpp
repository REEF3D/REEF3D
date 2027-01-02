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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"sflow_amr.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"slice.h"
#include"sflow_fsf.h"
#include"sflow_momentum_RK3.h"
#include<cmath>
#include<cstring>
#include<algorithm>
#include<mpi.h>

//  Subcycling in time (G 7 1): Berger-Oliger with refluxing.  The non-hydrostatic pressure (A 220
//  1-3) and the Boussinesq u_a (A 220 4) of a level-l stage are solved over the level-l patches,
//  the synchronisation adds a projection (A 220 1-3) or rebuilds u_a (A 220 4) after the refluxing
//  (sflow_amr_subnh.cpp, sflow_amr_bous.cpp); a moving body (X 10 2/3) is taken linear in time
//  within the level-0 step (sflow_amr_ship.cpp).
//
//  Level 0 takes its RK3 step alone (sflow_momentum_RK3::start, the patches are not touched in
//  the stage hooks).  Its faces next to a patch keep their own flux; hll_hook sums it over the
//  stages with the RK3 weights of the step (1/6, 1/6, 2/3) times dt into the coarse register of
//  the face (cregL local patches, cregR patches of other ranks).  The face depth is the fine one
//  as in the synchronous coupling, so the coarse cell stays well balanced.
//
//  Then every level l >= 1 takes two steps of half the step of level l-1 (sub_level, recursive:
//  after each of its steps the finer levels take their two).  The cells around a level-l patch
//  are filled at the stage times (RK3 stage inputs at t, t+dt, t+dt/2) from the parent state
//  linear in time between the start of the parent step (told, kept at its start) and its end
//  (the current parent state): tint = (k + c_s)/2 for step k = 0, 1 of the patch.  A patch sums
//  its box face fluxes into its fine register (freg) in the same way.
//
//  After the two steps of level l+1: the coarse cells of level l next to a level-(l+1) patch take
//  the difference of the summed fine flux (mean of the two fine faces) and the summed coarse
//  flux of the face (sub_reflux: continuity, both momentum components), then the level-(l+1)
//  patches are restricted into level l.  Mass and momentum of the face fluxes are conserved
//  across the coarse-fine interface (as on one grid, the wet-dry clipping and the sources are
//  not).
//
//  The time step of level 0 is limited by every level at its own CFL number times 2^l
//  (sflow_amr::timestep).  The regrid runs at the end of a level-0 step, all levels synchronous.

namespace
{
inline int lij(const lexer *q, int ii, int jj) { return (ii-q->imin)*q->jmax + (jj-q->jmin); }

typedef reefamr_comms_off comms_off;

// times of the RK3 stage inputs in the step (SSP RK3: t, t+dt, t+dt/2)
const double rkc[3] = {0.0, 1.0, 0.5};
}

sflow_amr_told& sflow_amr::told(int g)
{
    if(g<0)
    return told0;
    return SP(g)->told;
}

void sflow_amr::told_free(sflow_amr_told &T)
{
    for(int k=0; k<4; ++k)
    {
        delete T.f[k];
        T.f[k] = nullptr;
    }
    T.wet.clear();
}

// state of grid g at the start of its step
void sflow_amr::sub_snapshot(int g)
{
    gh G = grid(g);
    sflow_amr_told &T = told(g);
    const size_t n = (size_t)G.q->imax*G.q->jmax;

    // WL UH VH WH, the pressure (A 220 1-3), u_a and M (A 220 4)
    slice *src[sflow_amr_told::NF] = {&G.b->WL,&G.b->UH,&G.b->VH,&G.b->WH,&G.b->press,&G.b->UA,&G.b->VA,&G.b->MX,&G.b->MY};
    for(int k=0; k<sflow_amr_told::NF; ++k)
    {
        if(k==4 && nh==0)
        continue;
        if(k>=5 && bous==0)
        continue;
        if(T.f[k]==nullptr)
        T.f[k] = new slice(G.q);
        memcpy(T.f[k]->V,src[k]->V,n*sizeof(double));
    }
    T.wet.assign(G.q->wet,G.q->wet+n);
}

void sflow_amr::sub_creg_reset(int g)
{
    const int t = g+1;
    cregL[t].assign(5*match[t].size(),0.0);
    cregR[t].assign(5*rmatch[t].size(),0.0);
}

// fine face depths of the patch boxes (static bed) for the coarse faces next to them: the coarse
// grids run before the patches in a step
void sflow_amr::sub_dfx()
{
    for(auto q : P)
    {
        sflow_amr_patch &c = *SP(q);
        fdm2D *b = c.b;
        const int il = EXT-1, ih = EXT+c.nx-1;
        const int jl = EY-1, jh = EY+c.ny-1;

        // from the depth: the dfx of a patch that the last regrid made is there only after its first stage
        // (reconstruct_WL), the first step of level 0 after a regrid took the face depth 0 next to a new patch
        auto dx = [&](int ii, int jj) { return 0.5*(b->depth(ii+1,jj)+b->depth(ii,jj)); };
        auto dy = [&](int ii, int jj) { return 0.5*(b->depth(ii,jj+1)+b->depth(ii,jj)); };

        for(int r=0; r<c.ny; ++r)
        {
            c.rec[0][0][r] = dx(il,EY+r);
            c.rec[0][1][r] = dx(ih,EY+r);
        }
        for(int r=0; r<c.nx; ++r)
        {
            c.rec[0][2][r] = dy(EXT+r,jl);
            c.rec[0][3][r] = dy(EXT+r,jh);
        }
    }

    for(int l=1; l<=maxlev; ++l)
    exchange_fluxes(l);
}

// start of a level-0 step (sflow_momentum_RK3::start, before the level-0 stages)
void sflow_amr::sub_begin(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double t0 = MPI_Wtime();

    cregL.resize(P.size()+1);
    cregR.resize(P.size()+1);
    rflux.resize(P.size()+1);
    for(size_t t=0; t<rflux.size(); ++t)
    rflux[t].assign(5*rmatch[t].size(),0.0);

    sub_dfx();

    sub_snapshot(-1);
    sub_creg_reset(-1);
    hstage = 0;

    // moving body: the level-0 body at the start of the step (sflow_amr_ship.cpp)
    if(shipmode>0)
    {
    ship_save(sh_old);
    sh_count = p->count;
    }
    ++sub_steps[0];

    tm[2] += MPI_Wtime()-t0;
}

// end of a level-0 step (step_end): the patches take their steps
void sflow_amr::sub_end(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double t = p->simtime, dt = p->dt;
    sub_t0 = t;
    sub_dt0 = dt;

    // A 220 1-3: the level-0 rows changed (level solves: rebuild its multigrid once), the residual
    // of level 0 at the end of its own step
    if(nh==1)
    {
        nh_m0_new = true;
        nh_store_end(-1);
    }

    for(int n : lev[1])
    for(int ip=0; ip<5; ++ip)
    for(int side=0; side<4; ++side)
    std::fill(SP(n)->freg[ip][side].begin(),SP(n)->freg[ip][side].end(),0.0);

    {
    const int m = msub[1];
    const double dtl = dt/double(m);
    sub_budget(0);
    for(int kk=0; kk<m; ++kk)
    sub_level(p,pgc,1,kk,t+double(kk)*dtl,dtl);
    }

    sub_sync(p,pgc,0,0,dt);
}

// step k (0, 1) of the level-l patches from time t with dt, within the step of level l-1; then
// the steps of the finer levels, refluxing and restriction into level l
void sflow_amr::sub_level(lexer *p, ghostcell *pgc, int l, int k, double t, double dt)
{
    double t0;

    {
    comms_off guard(pgc);
    for(int n : lev[l])
    {
        sflow_amr_patch *c = SP(n);
        c->pp->dt = dt;
        c->pp->dt_old = dt;
        c->pp->simtime = t;
        c->pp->count = p->count;
        c->pp->amr_follow(*p);
        c->b->pwlf = 1.0/double(msub[l]);
        c->pmom->inflow(c->pp,c->b,pgc,pflow_void);
    }
    }

    if(l<=7)
    ++sub_steps[l];

    // steps of this level in the step of its parent: the weights in time of the parent state
    const double rm = 1.0/double(msub[l]);

    for(int s=0; s<3; ++s)
    {
        // cells around the patches at the stage time, the parent interpolated in time
        t0 = MPI_Wtime();
        cache_stage(s);
        tint = rm*(double(k)+rkc[s]);
        fill_level(pgc,l,s);
        tint = -1.0;

        // moving body at the stage time: X 10 3 its pressure once per step, X 10 2 every stage
        if(shipmode==3 && s==0)
        ship_level(l,t,true);
        if(shipmode==2)
        ship_level(l,t+rkc[s]*dt,false);

        // start state of the step (with the filled cells) for the fills of the finer level
        if(s==0 && l<maxlev)
        for(int n : lev[l])
        {
            sub_snapshot(n);
            sub_creg_reset(n);
        }
        tm[0] += MPI_Wtime()-t0;

        t0 = MPI_Wtime();
        hstage = s;
        {
        comms_off guard(pgc);
        for(int n : lev[l])
        SP(n)->pmom->rk_stage(SP(n)->pp,SP(n)->b,pgc,s);

        // shoreline: the covered cells keep the restricted surface (sflow_amr::sfc_stage)
        if(l<maxlev)
        sfc_stage(l);
        }
        tm[1] += MPI_Wtime()-t0;
        if(l<NPL)
        tlv[l] += MPI_Wtime()-t0;

        // A 220 1-3: the pressure of the stage, one solve over the level (sflow_amr_subnh.cpp);
        // A 220 4: u_a (sflow_amr_bous.cpp)
        if(nh==1)
        nh_level(p,pgc,l,k,s);
        if(bous==1)
        bous_level(p,pgc,l,k,s);
    }

    // end of the step as for level 0 in sflow_f::mainloop; the cells around the patches from their
    // sources first (the wet-dry update reads them, sflow_amr::step_end)
    t0 = MPI_Wtime();
    cache_stage(0);
    tint = rm*double(k+1);
    fill_level(pgc,l,0);
    tint = -1.0;
    tm[0] += MPI_Wtime()-t0;
    {
    comms_off guard(pgc);
    for(int n : lev[l])
    {
        sflow_amr_patch *c = SP(n);
        lexer *pp = c->pp;
        c->pmom->rk_finish(pp,c->b,pgc);

        if(p->A248==0)
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        c->b->breaking(ii,jj)=0;

        c->pfsf->depth_update(pp,c->b,pgc,c->b->WL);
    }
    }

    if(l>=maxlev && nh==0)
    return;

    // cells around the patches at the end of the step: the end state of the parents of level l+1
    // (A 220 1-3: and the reference residual of the synchronisation, all levels)
    t0 = MPI_Wtime();
    cache_stage(0);
    tint = rm*double(k+1);
    fill_level(pgc,l,0);
    tint = -1.0;
    tm[0] += MPI_Wtime()-t0;

    if(nh==1)
    for(int n : lev[l])
    nh_store_end(n);

    if(l>=maxlev)
    return;

    for(int n : lev[l+1])
    for(int ip=0; ip<5; ++ip)
    for(int side=0; side<4; ++side)
    std::fill(SP(n)->freg[ip][side].begin(),SP(n)->freg[ip][side].end(),0.0);

    {
    const int m = msub[l+1];
    const double dtl = dt/double(m);
    sub_budget(l);
    for(int kk=0; kk<m; ++kk)
    sub_level(p,pgc,l+1,kk,t+double(kk)*dtl,dtl);
    }

    sub_sync(p,pgc,l,k,dt);
}

// level l after the two steps of level l+1 (in its step k): refluxing, restriction (level 0: halo);
// dt: the step of level l
void sflow_amr::sub_sync(lexer *p, ghostcell *pgc, int l, int k, double dt)
{
    double t0 = MPI_Wtime();

    sub_reflux(l);
    restrict_level(p0,l+1,2);

    if(l==0)
    exchange_level0(p0,b0,pgc,2);

    tm[3] += MPI_Wtime()-t0;

    // A 220 1-3: the synchronisation projection of the levels l..L (sflow_amr_subnh.cpp)
    if(nh==1)
    nh_project(p,pgc,l,dt);

    // A 220 1-3: the pressure of the finer levels into the cells of level l under them, fixed in
    // the level solves of level l (sflow_amr_nh.cpp: act -3)
    if(nh==1)
    {
        wlo = l;
        nh_restrict_vec(-1);
        wlo = 0;
    }

    // A 220 4: u_a, M and U of level l from its synchronised V
    if(bous==1)
    bous_sync(p,pgc,l,k);
}

// the coarse cell a face of the flux registers corrects, outside the patch: the face is its high side for side 0/2, its
// low side for side 1/3; returns the factor of the flux in its water depth
double sflow_amr::sub_face(lexer *q, const reefamr_match &m, int &ii, int &jj)
{
    ii = m.fi + (m.side==1 ? 1 : 0);
    jj = m.fj + (m.side==3 ? 1 : 0);
    const double sg = (m.side==0 || m.side==2) ? -1.0 : 1.0;

    // (curvilinear grid: length of the coarse face over the area of the corrected cell)
    return (q->geo_curv==1) ? sg*((m.dir==0) ? q->LEN1[lij(q,m.fi,m.fj)] : q->LEN2[lij(q,m.fi,m.fj)])/q->AREA2D[lij(q,ii,jj)]
         : (m.dir==0) ? sg/q->DXN[ii+marge] : sg*p0->y_dir/q->DYN[jj+marge];
}

// the water the level-l cells next to finer patches have for them, before the patches take their steps: that of the end of
// their own step without the coarse flux of the faces next to the patches, which the refluxing replaces with the fine one.
// The outflow of the cells around the patches is limited with it (prolong_parent, sflow_eta::positivity_limit).  With the
// water interpolated between the start and the end of the step, the patches could take what the cell had given to its other
// faces, the refluxing took it below the film A 244, and wetting and drying put the film back: volume from nothing.  That it
// is not below the film itself: the cells do not pass on what the patches gave them (fdm2D::subi, mass_hook)
void sflow_amr::sub_budget(int l)
{
    sbud.resize(P.size()+1);
    sbudq.resize(P.size()+1);

    vector<int> grids;
    if(l==0)
    grids.push_back(-1);
    else
    grids = lev[l];

    struct part { int q,side; double wl,d; };
    vector<part> C;

    for(int g : grids)
    {
        const int t = g+1;
        gh G = grid(g);
        lexer *q = G.q;
        const size_t n = (size_t)q->imax*q->jmax;

        if(sbud[t].size()!=n)
        sbud[t].assign(n,NAN);
        else
        for(int k : sbudq[t])
        sbud[t][k] = NAN;
        sbudq[t].clear();

        // in the order of the sides, as in sub_reflux
        C.clear();
        auto put = [&](const reefamr_match &m, double cf)
        {
            int ii,jj;
            const double f = sub_face(q,m,ii,jj);
            C.push_back({lij(q,ii,jj),m.side,G.b->WL(ii,jj),f*cf});
        };
        for(size_t k=0; k<match[t].size(); ++k)
        put(match[t][k],cregL[t][5*k+4]);
        for(size_t k=0; k<rmatch[t].size(); ++k)
        put(rmatch[t][k],cregR[t][5*k+4]);

        std::sort(C.begin(),C.end(),[](const part &a, const part &b) { return a.q!=b.q ? a.q<b.q : a.side<b.side; });

        for(const part &e : C)
        {
            double &w = sbud[t][e.q];
            if(std::isnan(w))
            {
                w = e.wl;
                sbudq[t].push_back(e.q);
            }
            w -= e.d;
        }
    }
}

// coarse cells of level l next to the level-(l+1) patches: the summed fine face fluxes replace
// the summed coarse ones
void sflow_amr::sub_reflux(int l)
{
    // fine sums of patches on other ranks
    face_run_at(l+1,5,7250+l+1,
                [&](reefamr_patch *q, int side, int r, double *sb)
                {
                    sflow_amr_patch *c = SP(q);
                    for(int ip=0; ip<5; ++ip)
                    sb[ip] = 0.5*(c->freg[ip][side][r]+c->freg[ip][side][r+fr1(side)]);
                },
                [&](int tgt, int idx, const double *v)
                {
                    for(int ip=0; ip<5; ++ip)
                    rflux[tgt][5*idx+ip] = v[ip];
                });

    vector<int> grids;
    if(l==0)
    grids.push_back(-1);
    else
    grids = lev[l];

    const double wd = p0->A244;

    for(int g : grids)
    {
        const int t = g+1;
        if(match[t].empty() && rmatch[t].empty())
        continue;

        gh G = grid(g);
        lexer *q = G.q;
        fdm2D *pb = G.b;

        // corrected cell and factor of its face (sub_face); ipol 4 continuity (WL), 1 UH, 2 VH, 3 WH
        auto fix = [&](const reefamr_match &m, const double *d)
        {
            int ii,jj;
            const double f = sub_face(q,m,ii,jj);

            pb->WL(ii,jj) += f*d[4];
            pb->UH(ii,jj) += f*d[1];
            pb->VH(ii,jj) += f*d[2];
            pb->WH(ii,jj) += f*d[3];

            // derived values as after the restriction
            const double wl = pb->WL(ii,jj);
            const int w = wl>wd+eps ? 1 : 0;
            q->wet[lij(q,ii,jj)] = w;
            // a dry cell has no momentum (the restriction would take it into the mean of its parent)
            if(w==0)
            pb->UH(ii,jj) = pb->VH(ii,jj) = pb->WH(ii,jj) = 0.0;
            const double wlvl = fabs(wl)>wd ? wl : 1.0e20;
            pb->eta(ii,jj) = wl - pb->depth(ii,jj);
            pb->U(ii,jj) = w==1 ? pb->UH(ii,jj)/wlvl : 0.0;
            pb->V(ii,jj) = w==1 ? pb->VH(ii,jj)/wlvl : 0.0;
            pb->W(ii,jj) = w==1 ? pb->WH(ii,jj)/wlvl : 0.0;
            pb->hp(ii,jj) = wl;
        };

        // a cell in a corner of the refined region has two such faces: always corrected in the order of the sides, not
        // the own patches first and then those of other ranks (round-off, enough to turn a cell at the film A 244)
        struct corr { int ii,jj; const reefamr_match *m; double d[5]; };
        vector<corr> C;
        C.reserve(match[t].size()+rmatch[t].size());
        auto put = [&](const reefamr_match &m)
        {
            C.push_back({m.fi + (m.side==1 ? 1 : 0),m.fj + (m.side==3 ? 1 : 0),&m,{0.0,0.0,0.0,0.0,0.0}});
            return C.back().d;
        };

        for(size_t k=0; k<match[t].size(); ++k)
        {
            const reefamr_match &m = match[t][k];
            sflow_amr_patch &c = *SP(m.child);
            double *d = put(m);
            for(int ip=0; ip<5; ++ip)
            d[ip] = 0.5*(c.freg[ip][m.side][m.r]+c.freg[ip][m.side][m.r+fr1(m.side)]) - cregL[t][5*k+ip];
        }

        for(size_t k=0; k<rmatch[t].size(); ++k)
        {
            const reefamr_match &m = rmatch[t][k];
            double *d = put(m);
            for(int ip=0; ip<5; ++ip)
            d[ip] = rflux[t][5*k+ip] - cregR[t][5*k+ip];
        }

        std::sort(C.begin(),C.end(),[](const corr &a, const corr &b)
        {
            if(a.ii!=b.ii) return a.ii<b.ii;
            if(a.jj!=b.jj) return a.jj<b.jj;
            return a.m->side<b.m->side;
        });

        for(const corr &e : C)
        fix(*e.m,e.d);
    }
}
