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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"cfd_press_time.h"
#include"cfd_amr.h"
#include"reef3d_mpmd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"heaviside.h"
#include"interface_width.h"
#include"momentum_rk.h"
#include"turbulence.h"
#include"6DOF_cfd.h"
#include"cfd_amr_6dof.h"
#include"pjm_corr.h"
#include"reefamr_krylov.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4.h"
#include<cmath>
#include<iostream>
#include<iomanip>
#include<fstream>
#include<cstdlib>
#include<algorithm>

//  Subcycling in time (G 7 1) and the composite volume correction of the level set (F 46 2, 3).
//
//  Every level takes its own step: level l+1 two steps of half the size per step of level l
//  (Berger-Oliger).  A step of level l: its SSP stages (level set, momentum, the projection of
//  the level alone), then two steps of level l+1, then the restriction of level l+1 onto level l.
//  The cells around a patch get the values of the coarser level linear in time between the start
//  and the end of its step, at the time of the stage (SSP-RK3: input times 0, 1, 1/2, output times
//  1, 1/2, 1 of the step); the pressure linear between the middles of the steps.  The projection
//  of a level (cfd_amr_press.cpp, pr_level) takes the pressure of the coarser level at the patch
//  edges (Dirichlet, its hydrostatic part as in G 7 0): the patch makes its own flux there, so its
//  pressure answers what happens inside it (a floating body).  At the end of the level-0 step the
//  synchronisation projection (pr_sync_project), one composite correction solve over all levels,
//  makes the coarse faces at the patch edges the mean of the fine ones and the composite velocity
//  field divergence free.  The fine grid acts on the coarse one through the restriction
//  (velocities, level set, density, viscosity) and the synchronisation.  Floating bodies (X 10 1):
//  the finest level advances them, the coarser levels step with a predicted copy (the loads of the
//  last finest stage).  The one-step scheme (N 40 5) takes the same steps with the order of
//  momentum_rk::step_ssp (patch_step_onestep).  While the fluxes of the two sides of a patch edge
//  disagree (sub_check), the step is taken as 2^G1 steps of all levels together (step_small).

namespace
{
inline void cdecode(const lexer *q, int qq, int &i, int &j, int &k)
{
    const int jk = q->jmax*q->kmax;
    i = qq/jk + q->imin;
    const int r = qq%jk;
    j = r/q->kmax + q->jmin;
    k = r%q->kmax + q->kmin;
}
}

cfd_amr_tlev::cfd_amr_tlev(lexer *q, const vector<int> &types) : n((int)types.size())
{
    auto make = [&](int type) -> field*
    {
        if(type==0) return new field1(q);
        if(type==1) return new field2(q);
        if(type==2) return new field3(q);
        return new field4(q);
    };
    for(int type : types)
    {
        o.push_back(make(type));
        t.push_back(make(type));
    }
}

cfd_amr_tlev::~cfd_amr_tlev()
{
    for(int m=0; m<n; ++m)
    {
        delete o[m];
        delete t[m];
    }
}

// the field of time level m of grid g (the registry: the fields with AF_TIME in their order)
field& cfd_amr::stf(int g, int m)
{
    for(const cfd_amr_field &e : reg)
    if(e.tl==m)
    return rf(e,g);
    return rf(reg[0],g);
}

namespace
{
inline size_t asize(const lexer *q) { return (size_t)q->imax*q->jmax*q->kmax; }
}

// the state of the grids of level l at the start of their step
void cfd_amr::save_old(int l)
{
    vector<int> gs;
    if(l==0)
    gs.push_back(-1);
    else
    gs = lev[l];

    for(int g : gs)
    {
        if(gts(g)==nullptr)
        continue;
        const size_t n = asize(glex(g));
        for(int m=0; m<gts(g)->n; ++m)
        std::copy(stf(g,m).V,stf(g,m).V+n,gts(g)->o[m]->V);
    }
}

// SSP-RK2, after the projection of its first stage on level l: the pressure of this stage is the one at the start of the
// step (interp).  The two stages make the velocity of the level with half of each of their pressures, so that the edges of
// the next level get in the mean over its two steps just this.  With the end value of the step before in its place the
// water was the same, but the air over the edge, where the surface crosses it, was 1.5 times as fast
void cfd_amr::press_start(int l)
{
    if(mom0->amr_stages()!=2 || tl_press<0)
    return;

    for(int g : (l==0) ? vector<int>{-1} : lev[l])
    if(gts(g)!=nullptr)
    std::copy(stf(g,tl_press).V,stf(g,tl_press).V+asize(glex(g)),gts(g)->o[tl_press]->V);
}

// the values of the grids of level l at the time th of their step (0 start, 1 end); only: one field.
// A field that is at that time already is left (th_in: advance clears it when level l has made its step;
// until the finer level has made its two steps and is restricted, nothing changes the fields of level l)
void cfd_amr::interp(int l, double th, int only)
{
    if((int)th_in.size()<=l)
    th_in.resize(l+1);
    vector<double> &ti = th_in[l];
    if(ti.empty())
    ti.assign(gts(-1)->n,-1.0);

    vector<int> fl;
    for(int m=0; m<(int)ti.size(); ++m)
    if((only<0 || m==only) && ti[m]!=th)
    {
        fl.push_back(m);
        ti[m] = th;
    }
    if(fl.empty())
    return;

    vector<int> gs;
    if(l==0)
    gs.push_back(-1);
    else
    gs = lev[l];

    const bool rk2 = (mom0->amr_stages()==2);

    for(int g : gs)
    {
        if(gts(g)==nullptr)
        continue;
        const lexer *q0 = glex(g);
        // 2D: the one plane of cells (no fill reads those beside it), column by column
        const bool plane = q0->j_dir==0;
        const int nb = plane ? q0->imax : 1;
        const size_t st = plane ? (size_t)q0->jmax*q0->kmax : 0;
        const size_t q1 = plane ? (size_t)(0-q0->jmin)*q0->kmax : 0;
        const size_t n = plane ? q0->kmax : asize(q0);
        for(int m : fl)
        for(int b=0; b<nb; ++b)
        {
            const size_t a = q1 + b*st;
            const double *o = gts(g)->o[m]->V+a, *c = stf(g,m).V+a;
            double *t = gts(g)->t[m]->V+a;
            // the pressure of a step belongs to its middle (SSP-RK3: the last stage, N 40 5: the step): linear
            // between the middles of the steps (the start value at -1/2, the end value at 1/2), beyond the middle
            // extrapolated (SSP-RK2: the pressures of its two stages belong to the start and the end, press_start);
            // in the first step the end value (the initial pressure is not that of a step).  The
            // pressure of a patch follows the edge pressure of its own coarser level and the
            // synchronisation, it is not smooth from step to step at the free surface: extrapolated
            // there it fed its jumps back through the edges of the finer level (two levels, the free
            // surface across the edge of level 2: unstable after 1.3 s).  From a patch it is held at
            // the end value in the interface band and the air (phi < 3 psi; G 28: 3 psi_rho),
            // extrapolated in the water (held everywhere, the waves lost 1-3.5 % of their amplitude
            // along two levels)
            const double w = (m!=tl_press || rk2) ? th : (press_step ? th+0.5 : 1.0);
            if(m==tl_press && l>=1 && w>1.0)
            {
                const double *ph = stf(g,tl_phi).V+a;
                const double band = 3.0*interface_band(glex(g));
                for(size_t q=0; q<n; ++q)
                t[q] = o[q] + ((ph[q]<band) ? 1.0 : w)*(c[q]-o[q]);
                continue;
            }
            for(size_t q=0; q<n; ++q)
            t[q] = o[q] + w*(c[q]-o[q]);
        }
    }
}

// the cells around the patches of level l at the time th of the step of level l-1
void cfd_amr::fill_level(int l, double th)
{
    interp(l-1,th);

    vector<fspec> fs;
    for(const cfd_amr_field &e : reg)
    if(e.roles & AF_TIME)
    {
        const int m = e.tl;
        fs.push_back({e.type,e.prolong,[this,m,l](int g) -> field& { return glevel(g)==l ? stf(g,m) : tsf(g,m); }});
    }
    fill(l,fs);

    for(int id : lev[l])
    margin_rovisc(id);
}

// restriction of level l onto the grids of level l-1 at the end of their step: velocities (faces),
// level set, density, viscosity.
// The one-step scheme (N 40 5): the coarse faces at the edges of the patches keep the values of the
// coarser level; the synchronisation at the end of the level-0 step gives them the mean of the fine
// faces.  With the mean of the fine faces there, the coarse cell next to the edge starts its next step
// with the divergence of the mismatch.  The projection of the coarser level removes it, and the one-step
// scheme keeps that correction in the pressure (p += pcorr, with the momentum of the next step using
// grad p): its pressure then swings from step to step.  Where the free surface crosses the edge, the
// fine air faces of the edge answer the swing with dt dp/(dx rho_air), and their mean is restricted
// onto the coarse face again: the scaled pier, the free surface across the high edge of level 3, grew
// by 1.3x per level-0 step and stopped at 0.92 s with 6500 m/s (validation 80).  SSP-RK3 damps it.
void cfd_amr::restrict_sub(int l)
{
    vector<std::function<field&(int)>> cells = rcells(AF_RSTEP), faces = rfaces(AF_RSTEP);

    // heat, concentration: the coarse cells at the patch edges take the fluxes of the patches
    if(scal)
    sc_reflux(l);

    const bool keep_edges = (mom0->amr_stages()==1);
    vector<double> ek;
    if(keep_edges)
    for(const cfd_amr_cf &F : cf)
    if(glevel(F.pid)==l)
    ek.push_back(gmom(F.gface)->amr_velout(gfd(F.gface),F.d,0)(F.cf[0],F.cf[1],F.cf[2]));

    restrict_level(l,cells,faces);

    if(keep_edges)
    {
        size_t m = 0;
        for(const cfd_amr_cf &F : cf)
        if(glevel(F.pid)==l)
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,0)(F.cf[0],F.cf[1],F.cf[2]) = ek[m++];
    }

    if(l==1)
    {
        bc_grid(-1,AF_BCSTEP);
        if(turb)
        pturb0->gcupdate(p0,a0,pgc0);
    }
    else
    fill_level(l-1,th_end[l-1]);
}

// one step of size dt of the patches of level l, starting at th0 of the step of level l-1
void cfd_amr::patch_step(int l, double dt, double th0, double t)
{
    ghostcell *pgc = pgc0;

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        pp->dt_old = (c->dt_l>0.0) ? c->dt_l : dt;
        pp->dt = dt;
        c->dt_l = dt;
        pp->simtime = t;
        pp->count = p0->count;
        pp->amr_follow(*p0);
    }

    lvc_level_begin(l);

    // the turbulence model (the cells around the patches filled at the start of the step)
    if(turb || les)
    turb_step(l);

    // heat, concentration (the cells around the patches linear in time on the coarser level)
    if(scal)
    sc_step_level(l,dt,th0);

    for(int id : lev[l])
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pmom->amr_step_begin(CP(id)->pp,CP(id)->a,pgc);
    }

    const int stages = mom0->amr_stages();

    // the edges of the patches: the coarse faces are the mean of the fine ones at the start of the step
    // of the coarser level (restriction, synchronisation), its second half goes on from the first.  The
    // one-step scheme keeps the coarse faces until the synchronisation (restrict_sub), and with them the
    // share of the patches until the next level-0 step (step_sub)
    for(cfd_amr_cf &F : cf)
    if(CP(F.pid)->lev==l)
    {
        if(th0==0.0 && stages>1)
        F.us = 0.0;
        F.un = F.us;
    }

    // the one-step scheme (N 40 5): floating bodies as in the stages below, a level coarser than the
    // finest with a predicted copy, the finest advances them (one stage)
    if(stages==1)
    {
        if(bodies && l<maxlev)
        for(int nb=0; nb<b6->objects(); ++nb)
        b6->object(nb)->amr_save();

        patch_step_onestep(l,th0,t,dt);
        vr_record(l,dt);

        if(bodies && l==maxlev)
        {
            const double dts = p0->dt;
            p0->dt = dt;
            for(int nb=0; nb<b6->objects(); ++nb)
            {
            b6->object(nb)->saveTimeStep(p0,0);
            b6->object(nb)->deform_step_end();
            }
            p0->dt = dts;
        }

        if(bodies && l<maxlev)
        for(int nb=0; nb<b6->objects(); ++nb)
        b6->object(nb)->amr_restore(p0,pgc0);

        if(turb)
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pturb->ktimesave(CP(id)->pp,CP(id)->a,pgc);
            CP(id)->pturb->etimesave(CP(id)->pp,CP(id)->a,pgc);
        }
        return;
    }

    // floating bodies: a level coarser than the finest steps with a predicted copy
    if(bodies && l<maxlev)
    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->amr_save();

    for(int s=0; s<stages; ++s)
    {
        const double thi = th0 + 0.5*tin[s];
        const double tho = th0 + 0.5*tout[s];

        // stage input around the patches: the coarser level at the input time of the stage
        interp(l-1,thi);
        {
            vector<fspec> fs;
            for(int c=0; c<3; ++c)
            fs.push_back({c,1,[this,s,c,l](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_vel(gfd(g),c,s) : tsf(g,c); }});
            for(const cfd_amr_field &e : reg)
            if(e.roles & AF_STAGEIN)
            {
                const cfd_amr_field *pe = &e;
                fs.push_back({e.type,e.prolong,[this,pe,l](int g) -> field& { return glevel(g)==l ? rf(*pe,g) : tsf(g,pe->tl); }});
            }
            const int tp = tl_phi;
            if(s==0)
            fs.push_back({CELL,0,[this,l,tp](int g) -> field& { return glevel(g)==l ? gfd(g)->phi : tsf(g,tp); },
                                 [this](int g) -> field& { return gmom(g)->amr_phi_in(0); }});
            else
            fs.push_back({CELL,0,[this,s,l,tp](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_phi_in(s) : tsf(g,tp); }});
            fill(l,fs);
            for(int id : lev[l])
            margin_rovisc(id);
        }

        {
        cfd_amr_wclock wc(wtp);
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pmom->amr_ls_transport(CP(id)->pp,CP(id)->a,pgc,s);
        }
        }

        // the coarser level at the output time of the stage
        interp(l-1,tho);

        vector<fspec> fo;
        const int tp = tl_phi;
        fo.push_back({CELL,0,[this,s,l,tp](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_phi_out(s) : tsf(g,tp); }});
        fill(l,fo);

        const int iters = mom0->amr_reini_iters(p0,s);
        for(int it=0; it<iters; ++it)
        {
            if(it>0)
            fill(l,fo);

            cfd_amr_wclock wc(wtp);
            for(int id : lev[l])
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                if(it==0)
                {
                if(p0->F69>0 && s==stages-1)
                CP(id)->pmom->lvc_pre_relax(CP(id)->pp,CP(id)->pmom->amr_phi_out(s));
                patch_relax_phi(id,CP(id)->pmom->amr_phi_out(s));
                CP(id)->pmom->amr_ls_finish(CP(id)->pp,CP(id)->a,pgc,s,false,1);
                }
                else
                CP(id)->pmom->amr_ls_reini(CP(id)->pp,CP(id)->a,pgc,s,1);
            }
        }

        if(s==stages-1)
        lvc_level(l,s);

        // momentum: the Dirichlet values of the implicit diffusion around the patch
        {
            vector<fspec> fs;
            for(int c=0; c<3; ++c)
            fs.push_back({c,1,[this,s,c,l](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_vel(gfd(g),c,s) : tsf(g,c); },
                              [this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); }});
            fill(l,fs);
        }
        edge_faces(l,s);

        // X 198 (fluid-momentum coupling) on the finest level: the patches predict, the bodies are
        // fitted to the predicted velocity of all of them and advanced, then the patches are forced
        const bool fit = bodies && l==maxlev && p0->X198>0;
        
        // the bodies at the output time of the stage
        if(bodies && !fit)
        body_stage(l,s,t,dt);

        {
        cfd_amr_wclock wc(wtp);
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pmom->amr_momentum(CP(id)->pp,CP(id)->a,pgc,CP(id)->pvrans,(sixdof*)CP(id)->p6dof,s,fit ? 3 : patch_forcing());
        }
        }
        
        if(fit)
        {
            body_fit(l,s,t);
            body_stage(l,s,t,dt);
            
            cfd_amr_wclock wc(wtp);
            for(int id : lev[l])
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                CP(id)->pmom->amr_forcing(CP(id)->pp,CP(id)->a,pgc,(sixdof*)CP(id)->p6dof,s);
            }
        }

        if(hull_share_on() && s==stages-1)
        hull_share(l);

        // the projection of the level with the coarse flux at the patch edges
        pr_level(p0,pgc,l,s,tho,thi,thi);
        
        // X 198 2: the bodies refitted to the projected velocity of the patches, the patches forced
        // again, a second projection of the level
        if(fit && p0->X198==2)
        {
            body_refit(l,s);
            
            {
            cfd_amr_wclock wc(wtp);
            for(int id : lev[l])
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                CP(id)->pmom->amr_forcing(CP(id)->pp,CP(id)->a,pgc,(sixdof*)CP(id)->p6dof,s);
            }
            }
            
            pr_level(p0,pgc,l,s,tho,thi,thi);
        }

        if(s==0)
        press_start(l);

        {
        cfd_amr_wclock wc(wtp);
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pmom->amr_stage_end(CP(id)->pp,CP(id)->a,pgc,s);
        }
        }

        // the finest level: the loads after its stage, on the finest grid at every hull triangle;
        // the force output after every step of the finest level (labelled with its start, as the
        // step of a uniform grid).  The loads alternate between the finest steps of a level-0
        // step (the synchronisation at its end corrects the velocities of the patches, the body
        // answers in the next stage: a towed box, the vertical force of the first finest step
        // 0.2-0.3 N below that of the second); once per level-0 step the file had the second only,
        // 8-11 % off the uniform grid instead of 3-4 % (validation 53)
        if(bodies && l==maxlev)
        body_loads(s,t,s==stages-1);
    }

    // W 32: the faces at the patch edges at the end of the step (the volume registers)
    vr_record(l,dt);

    if(bodies && l==maxlev)
    {
        const double dts = p0->dt;
        p0->dt = dt;
        for(int nb=0; nb<b6->objects(); ++nb)
        {
        b6->object(nb)->saveTimeStep(p0,stages-1);
        b6->object(nb)->deform_step_end();
        }
        p0->dt = dts;
    }

    if(bodies && l<maxlev)
    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->amr_restore(p0,pgc0);

    if(turb)
    for(int id : lev[l])
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pturb->ktimesave(CP(id)->pp,CP(id)->a,pgc);
        CP(id)->pturb->etimesave(CP(id)->pp,CP(id)->a,pgc);
    }
}

// the step of the patches of level l with the one-step scheme (N 40 5), as momentum_rk::step_ssp:
// the momentum with u(n) and the level set phi(n), the projection of the level, then the level set
// moved by the projected u(n+1).  The cells around the patches: the coarser level at the start of
// the step (th0) for the input of the momentum (u(n), phi(n), the density and viscosity from it, the
// pressure), at its end for the Dirichlet values of the implicit diffusion, the faces of the patch
// edges in the projection of the level, the advecting velocity of the level set (pr_level fills it)
// and the level set of the output.  The Godunov states are time-centred from the values at the start,
// as on a uniform grid: the coarser level is not needed at the middle of the step.
void cfd_amr::patch_step_onestep(int l, double th0, double t, double dt)
{
    ghostcell *pgc = pgc0;
    const int s = 0;
    const double thi = th0;
    const double tho = th0 + 0.5;
    const int tp = tl_phi;

    // the input of the step around the patches: velocities, the fields of the stage input, the
    // level set into the input of its transport
    interp(l-1,thi);
    {
        vector<fspec> fs;
        for(int c=0; c<3; ++c)
        fs.push_back({c,1,[this,c,l](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_vel(gfd(g),c,0) : tsf(g,c); }});
        for(const cfd_amr_field &e : reg)
        if(e.roles & AF_STAGEIN)
        {
            const cfd_amr_field *pe = &e;
            fs.push_back({e.type,e.prolong,[this,pe,l](int g) -> field& { return glevel(g)==l ? rf(*pe,g) : tsf(g,pe->tl); }});
        }
        fs.push_back({CELL,0,[this,l,tp](int g) -> field& { return glevel(g)==l ? gfd(g)->phi : tsf(g,tp); },
                             [this](int g) -> field& { return gmom(g)->amr_phi_in(0); }});
        fill(l,fs);
        for(int id : lev[l])
        margin_rovisc(id);
    }

    // the coarser level at the end of the step: the Dirichlet values of the implicit diffusion
    interp(l-1,tho);
    {
        vector<fspec> fs;
        for(int c=0; c<3; ++c)
        fs.push_back({c,1,[this,c,l](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_vel(gfd(g),c,0) : tsf(g,c); },
                          [this,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,0); }});
        fill(l,fs);
    }
    edge_faces(l,s);

    // the bodies at the end of the step (the loads of the last step of the finest level)
    if(bodies)
    body_stage(l,s,t,dt);

    {
    cfd_amr_wclock wc(wtp);
    for(int id : lev[l])
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pmom->amr_momentum(CP(id)->pp,CP(id)->a,pgc,CP(id)->pvrans,(sixdof*)CP(id)->p6dof,s,patch_forcing());
    }
    }

    if(hull_share_on())
    hull_share(l);

    // the projection of the level with the coarse flux at the patch edges (at the end of the step);
    // it leaves the coarse u(n+1) in the cells around the patches
    pr_level(p0,pgc,l,s,tho,th0+0.25,thi);

    // the level set with the projected u(n+1); N 63 2, 3: its SSP-RK stages, the cells around the
    // patches of every stage from the coarser level at the time of the stage (SSP-RK2: 0, 1, SSP-RK3:
    // 0, 1, 1/2 of the step)
    if(mom0->ls_rk_n()>1)
    {
        static const double tin2[2] = {0.0,1.0}, tin3[3] = {0.0,1.0,0.5};
        const int nk = mom0->ls_rk_n();

        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pmom->ls_rk_begin(CP(id)->pp,CP(id)->a);
        }

        for(int k=0; k<nk; ++k)
        {
            if(k>0)
            {
                for(int id : lev[l])
                {
                    cfd_amr_scope ps(pgc,CP(id)->a,a0);
                    CP(id)->pmom->ls_rk_ghost(CP(id)->pp,pgc);
                }
                interp(l-1,th0 + 0.5*((nk==3) ? tin3[k] : tin2[k]),tl_phi);
                vector<fspec> fk;
                fk.push_back({CELL,0,[this,l,tp](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_phi_in(0) : tsf(g,tp); }});
                fill(l,fk);
            }

            cfd_amr_wclock wc(wtp);
            for(int id : lev[l])
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                fdm *fa = CP(id)->a;
                momentum_rk *m = CP(id)->pmom;
                m->ls_rk_stage(CP(id)->pp,fa,k,m->ls_vel(fa,0),m->ls_vel(fa,1),m->ls_vel(fa,2));
            }
        }

        // the coarser level at the end of the step again (the level set of the output)
        interp(l-1,tho,tl_phi);
    }
    else
    {
    cfd_amr_wclock wc(wtp);
    for(int id : lev[l])
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pmom->amr_ls_transport(CP(id)->pp,CP(id)->a,pgc,s);
    }
    }

    vector<fspec> fo;
    fo.push_back({CELL,0,[this,l,tp](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_phi_out(0) : tsf(g,tp); }});
    fill(l,fo);

    const int iters = mom0->amr_reini_iters(p0,s);
    for(int it=0; it<iters; ++it)
    {
        if(it>0)
        fill(l,fo);

        cfd_amr_wclock wc(wtp);
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            if(it==0)
            {
            if(p0->F69>0)
            CP(id)->pmom->lvc_pre_relax(CP(id)->pp,CP(id)->pmom->amr_phi_out(s));
            patch_relax_phi(id,CP(id)->pmom->amr_phi_out(s));
            CP(id)->pmom->amr_ls_finish(CP(id)->pp,CP(id)->a,pgc,s,false,1);
            }
            else
            CP(id)->pmom->amr_ls_reini(CP(id)->pp,CP(id)->a,pgc,s,1);
        }
    }

    lvc_level(l,s);

    {
    cfd_amr_wclock wc(wtp);
    for(int id : lev[l])
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pmom->amr_stage_end(CP(id)->pp,CP(id)->a,pgc,s);
    }
    }

    // the finest level: the loads after its step, on the finest grid at every hull triangle
    if(bodies && l==maxlev)
    body_loads(s,t,true);
}

// two steps of level l per step (of size dtc, from the time tc) of level l-1, each followed by the
// steps of the finer levels; then level l restricted onto level l-1
void cfd_amr::advance(int l, double dtc, double tc)
{
    // level l-1 has made its step
    if((int)th_in.size()>=l)
    th_in[l-1].clear();

    for(int m=0; m<2; ++m)
    {
        const double th0 = 0.5*m;

        // (the second step: filled at that time after the first)
        if(m==0)
        fill_level(l,th0);
        if(l<maxlev)
        save_old(l);

        patch_step(l,0.5*dtc,th0,tc+th0*dtc);
        lvc_flux(l,0.5*dtc,true);
        lvc_flux(l,0.5*dtc,false);

        th_end[l] = th0+0.5;
        fill_level(l,th_end[l]);

        if(l<maxlev)
        advance(l+1,0.5*dtc,tc+th0*dtc);
    }

    // the faces at the low sides of the patches (filled with the coarse velocity): their own value,
    // for the mean on the coarse faces
    for(cfd_amr_cf &F : cf)
    if(F.dir<0 && CP(F.pid)->lev==l && !edge_zone(F))
    {
        fdm *f = gfd(F.pid);
        field *vel[3] = {&f->u,&f->v,&f->w};
        (*vel[F.d])(F.ff[0],F.ff[1],F.ff[2]) = F.ufin;
    }

    // (level 0 has made its step; the cells no patch covers any more: no share)
    if(l==1 && hull_share_on())
    for(field *f : {&a0->fbf1,&a0->fbf2,&a0->fbf3})
    std::fill(f->V,f->V+asize(p0),0.0);

    restrict_sub(l);
    lvc_edge(l);
}

// The two sides of a patch edge disagree.  A level projection takes the pressure of the coarser level at the
// patch edges as given (pr_level).  Next to a pocket of air that a falling front closes, the coarser level has
// the gap the air leaves through as a mixture, the patch as air, 800 times lighter: the pressure of its step is
// several times that of all levels together, and the patch answers with its air at 60 m/s.  The
// synchronisation takes that back, but the level set and the momentum of the patch went with it, and the pressure
// grew 1.3 to 2.5 times per step, with the sign changing or not: a dam break over a block, two levels, 540 m/s and
// stopped at 0.94 s with N 47 0.20, 61 m/s with 0.25.  Other values of that pressure only moved the blow-up (the
// last synchronised one, a synchronisation after every step of level 1, the density of the edge face along the
// path between the two centres).
//
// One time step for all levels has no such pressure.  The disagreement, the flux of a fine face less that of its
// coarse face in cells per step of the patch, shows it some ten steps ahead: 0.02 in a sloshing tank, 0.03 to
// 0.1 in violent flow, 0.3 to 1 in the steps before the blow-up.  Above sub_limit the next sub_steps steps are
// taken as 2^maxlev steps of all levels together.
namespace
{
const double sub_limit = 0.25;
const int sub_steps = 20;
}

void cfd_amr::sub_check(lexer *p)
{
    double q = sub_dis;
    sub_dis = 0.0;
    MPI_Allreduce(MPI_IN_PLACE,&q,1,MPI_DOUBLE,MPI_MAX,reef3d_comm());

    // (X 198: the bodies need the predicted velocity of the patches, step_comp advances them before)
    if(q<=sub_limit || (bodies && p->X198>0))
    return;

    sub_hold = sub_steps;

    if(p->mpirank==0)
    cout<<"CFD AMR: the fluxes at a patch edge disagree ("<<q<<" cells): one time step for all levels in the steps "
        <<p->count+1<<" to "<<p->count+sub_steps<<endl;
}

// the output of the bodies once per step, after its small steps (body_end: with the hull on level 0 at the final pose)
void cfd_amr::body_out()
{
    for(int nb=0; nb<b6->objects(); ++nb)
    {
        sixdof_obj_cfd *o = b6->object(nb);

        // the position and the velocity of this body
        o->update_fbvel(p0,pgc0);

        if(p0->X50==1)
        o->print_vtp(p0,pgc0);

        if(p0->X50==2)
        o->print_stl(p0,pgc0);

        o->print_parameter(p0,pgc0,p0->simtime+p0->dt);   // the time of the end of the step
        o->lateral_line(p0,a0,pgc0);
    }
}

void cfd_amr::step_small(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    const int n = 1<<maxlev;
    const double dt = p->dt, dt_old = p->dt_old, t = p->simtime;

    --sub_hold;

    // F 69: the water of all levels over the whole step
    lvc_step_begin();

    sub = 0;
    p->G7 = 0;
    for(auto q : P)
    q->pp->G7 = 0;
    in_group = true;
    p->dt = dt/double(n);

    // the bodies: a step as long as that of the finest level (the force file as there), the output at the end; one
    // projection of all levels, no synchronisation
    if(bodies)
    {
        b6->amr_quiet = true;
        for(int nb=0; nb<b6->objects(); ++nb)
        b6->object(nb)->amr_sync_zero();
    }

    for(int m=0; m<n; ++m)
    {
        p->simtime = t + double(m)*p->dt;
        step_comp(p,a,pgc,pvrans,p6dof);
        p->dt_old = p->dt;
    }

    sub = 1;
    p->G7 = 1;
    in_group = false;
    p->dt = dt;
    p->dt_old = dt_old;
    p->simtime = t;
    press_step = true;
    cfd_press_small(n);

    for(auto q : P)
    {
        q->pp->G7 = 1;
        q->pp->simtime = t;
    }

    lvc_step_end();

    // the loads for the next step of the finest level, as after its own
    if(bodies)
    {
        b6->amr_quiet = false;
        body_loads(mom0->amr_stages()-1,t+dt,false);

        // ... and the shares of the hull for the next step of level 0 (hull_share), or it would take those before these steps
        if(hull_share_on())
        {
            for(int l=1; l<=maxlev; ++l)
            hull_share(l);
            for(field *f : {&a->fbf1,&a->fbf2,&a->fbf3})
            std::fill(f->V,f->V+asize(p),0.0);

            const vector<std::function<field&(int)>> shares = {[this](int g) -> field& { return gfd(g)->fbf1; },
                [this](int g) -> field& { return gfd(g)->fbf2; }, [this](int g) -> field& { return gfd(g)->fbf3; }};
            for(int l=maxlev; l>=1; --l)
            restrict_level(l,shares,{});
        }

        body_out();
    }

    if(adapt && p->G2>0 && p->count%p->G2==0)
    regrid(p,pgc);
    replace_static(p,pgc);
}

void cfd_amr::step_sub(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    lbar();
    const double t0 = MPI_Wtime();

    for(auto q : P)
    q->pp->count = p->count;

    if(p->F46==2 || p->F46==3)
    {
        double V, dV;
        volume(V,dV);
        vol_step = V;
        if(!vol_ini)
        {
            vol_net = V;
            vol_ini = true;
        }
    }

    // level 0: its step as step_ssp (the volume correction over all levels at the end)
    save_old(0);

    // the coarse faces at the patch edges are the mean of the fine ones (the synchronisation): no share of
    // the patches of their own yet (patch_step, pr_level)
    for(cfd_amr_cf &F : cf)
    F.us = F.un = 0.0;

    // W 32: the volume registers of the patch edges (the synchronisation)
    vr_reset();

    // heat, concentration on level 0 (the flux registers of the level-1 edges start with its fluxes)
    if(scal)
    sc_step_level(0,p->dt,0.0);

    // the bodies: level 0 steps with a predicted copy (the finest level advances them).  The
    // copy does not force the body in the level-0 cells under the patches: the hull on the coarse
    // grid jumps from cell to cell and its pressure (70 Pa from step to step on 0.02 m cells for a
    // box towed at 1 m/s) reached the patches through the coarse pressure at their edges in the
    // level projections (a towed box: the drag 5-10 % high, the vertical force 30-40 % off and
    // jumping; validation 51).  Under the patches the body is that of the finer levels, restricted
    // at the end of their steps and taken by the synchronisation
    if(bodies)
    {
        for(int nb=0; nb<b6->objects(); ++nb)
        b6->object(nb)->amr_save();
        b6->amr_predict = true;

        cover0.assign((size_t)p->imax*p->jmax*p->kmax,0);
        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        for(int k=0; k<p->knoz; ++k)
        {
            const int I[3] = {i+org[0],j+org[1],k+org[2]};
            if(covered(0,I))
            cover0[(size_t)(i-p->imin)*p->jmax*p->kmax + (size_t)(j-p->jmin)*p->kmax + (k-p->kmin)] = 1;
        }
        for(int nb=0; nb<b6->objects(); ++nb)
        b6->object(nb)->amr_cover = cover0.data();

        // there the shares of the hull of the patches (hull_share)
        if(hull_share_on())
        for(field *f : {&a->fbf1,&a->fbf2,&a->fbf3})
        pr_halo0(*f);
    }

    lvc_step_begin();
    if(p->F69>0)
    lvc_cover(0);

    mom0->amr_step_begin(p,a,pgc);
    // the one-step scheme (N 40 5): the momentum and the projection first, then the level set with
    // the projected u(n+1) (momentum_rk::step_ssp)
    if(mom0->amr_stages()==1)
    {
        mom0->amr_momentum(p,a,pgc,pvrans,p6dof,0,1);
        mom0->amr_projection(p,a,pgc,0);
        mom0->amr_ls_transport(p,a,pgc,0);
        mom0->amr_ls_finish(p,a,pgc,0,false,-1);
        mom0->amr_stage_end(p,a,pgc,0);
    }
    else
    for(int s=0; s<mom0->amr_stages(); ++s)
    {
        mom0->amr_ls_transport(p,a,pgc,s);
        mom0->amr_ls_finish(p,a,pgc,s,false,-1);
        mom0->amr_momentum(p,a,pgc,pvrans,p6dof,s,1);
        mom0->amr_projection(p,a,pgc,s);
        if(s==0)
        press_start(0);
        mom0->amr_stage_end(p,a,pgc,s);
    }

    vr_record(0,p->dt);
    lvc_flux(0,p->dt,false);

    const double t1 = MPI_Wtime();
    tm[4] += t1-t0;

    if(bodies)
    {
        b6->amr_predict = false;
        for(int nb=0; nb<b6->objects(); ++nb)
        {
            b6->object(nb)->amr_cover = nullptr;
            b6->object(nb)->amr_restore(p0,pgc0);
        }
    }

    advance(1,p->dt,p->simtime);

    // the coarser levels take the fluxes of the patches at their edges: one composite projection
    pr_sync_project(p,pgc);

    // its share of the loads (the time of those of the last step of the finest level)
    if(bodies)
    sync_loads(p->simtime + p->dt*(1.0-1.0/double(1<<maxlev)));

    body_added_mass(p,pgc);

    press_step = true;

    lvc_step_end();

    if(bodies)
    body_end();

    volume_edge(p);
    volume_correct(p,pgc);

    if(adapt && p->G2>0 && p->count%p->G2==0)
    regrid(p,pgc);
    replace_static(p,pgc);

    tm[7] += MPI_Wtime()-t0;
}

// --------------------------------------------------------------------- floating bodies (G 7 1)
// stage s of the bodies with the step of level l (from t with dt): the finest level advances the
// bodies (the loads of its last stage), a coarser one its predicted copy (the same loads)
void cfd_amr::body_stage(int l, int s, double t, double dt)
{
    const double dts = p0->dt, ts = p0->simtime;
    p0->dt = dt;
    p0->simtime = t;
    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->amr_stage_cfd(p0,a0,pgc0,s);
    p0->dt = dts;
    p0->simtime = ts;
}

// X 198: the rigid-body motion of the bodies fitted to the predicted velocity of stage s of the
// patches of level l (the finest), and the rates of the discrete recoil correction of a deforming body
// (the hull region of the patches at the pose of the last stage); the start of the finest step is t
void cfd_amr::body_fit(int l, int s, double t)
{
    const double ts = p0->simtime;
    p0->simtime = t;
    
    for(int nb=0; nb<b6->objects(); ++nb)
    {
        sixdof_obj_cfd *o = b6->object(nb);
        
        // the patches: no level-0 cover
        const char *cover = o->amr_cover;
        o->amr_cover = nullptr;
        
        o->momentum_deform_begin();
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc0,CP(id)->a,a0);
            o->momentum_deform_add(CP(id)->pp,CP(id)->a);
        }
        o->momentum_deform_end(p0,pgc0);
        
        o->momentum_fit_begin(p0,s);
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc0,CP(id)->a,a0);
            o->momentum_fit_add(CP(id)->pp,CP(id)->a,gmom(id)->amr_velout(CP(id)->a,0,s),gmom(id)->amr_velout(CP(id)->a,1,s),gmom(id)->amr_velout(CP(id)->a,2,s));
        }
        o->momentum_fit_end(p0,pgc0);
        
        o->amr_cover = cover;
    }
    
    p0->simtime = ts;
}

// X 198 2: the bodies at the rigid-body motion of the projected velocity of stage s on the patches of level l
void cfd_amr::body_refit(int l, int s)
{
    for(int nb=0; nb<b6->objects(); ++nb)
    {
        sixdof_obj_cfd *o = b6->object(nb);
        
        const char *cover = o->amr_cover;
        o->amr_cover = nullptr;
        
        o->momentum_fit_begin(p0,-1);
        for(int id : lev[l])
        {
            cfd_amr_scope ps(pgc0,CP(id)->a,a0);
            o->momentum_fit_add(CP(id)->pp,CP(id)->a,gmom(id)->amr_velout(CP(id)->a,0,s),gmom(id)->amr_velout(CP(id)->a,1,s),gmom(id)->amr_velout(CP(id)->a,2,s));
        }
        o->momentum_fit_end(p0,pgc0);
        o->momentum_refit_set(p0,pgc0);
        
        o->amr_cover = cover;
    }
}

// The hull of the patches for level 0.
//
// Under the patches level 0 does not cast the hull itself (step_sub: on the coarse grid it jumps from cell to cell).
// Without any hull there, the water of level 0 did not take part in the motion of the body: the pressure of level 0 at the
// patch edges, which the projection of a patch takes as given, was that of a body at rest.  At the start of the step it
// held the reaction to the body (the synchronisation of the last step), at its end it did not: the loads alternated
// between the two steps of the patch, and too little water moved with the body (a box in heave: its period 4 to 8 %
// short).  Level 0 takes the shares of the faces that the forcing took on the patches in their last step, as means over the
// cells (restricted with the other fields, fbf1-3), and sets them to the velocity of the body at the time of its own step
// (sixdof_obj_cfd::update_forcing): they move as smoothly as the hull of the patches.
// (The force of the hull on the patches instead, applied in the next step of level 0: the swings of the pressure of the
// patches come back one step later and grow; a dropped box was thrown out.)
namespace
{
inline long bf_index(const lexer *q, int i, int j, int k) { return ((long)(i-q->imin)*q->jmax + (j-q->jmin))*q->kmax + (k-q->kmin); }
}

bool cfd_amr::hull_share_on() const
{
    return bodies && p0->G7==1 && a0->fbf1.V!=nullptr;
}

// the shares of the last stage on the patches of level l, from the faces (fbw1-3) to the cells
void cfd_amr::hull_share(int l)
{
    const std::function<double*(int,int)> f = [this](int m, int g) -> double*
    {
        fdm *a = gfd(g);
        return m==0 ? a->fbf1.V : (m==1 ? a->fbf2.V : a->fbf3.V);
    };

    for(int id : lev[l])
    {
        fdm *a = CP(id)->a;
        const size_t n = asize(CP(id)->pp);
        std::copy(a->fbw1.V,a->fbw1.V+n,a->fbf1.V);
        std::copy(a->fbw2.V,a->fbw2.V+n,a->fbf2.V);
        std::copy(a->fbw3.V,a->fbw3.V+n,a->fbf3.V);
    }

    // (the face at the low side of the first cell: of the patch next to it)
    for(int id : lev[l])
    {
        const lexer *q = CP(id)->pp;
        for(int m=0; m<3; ++m)
        {
            double *v = f(m,id);
            for(int i=-1; i<=q->knox; ++i)
            for(int j=(q->j_dir==1 ? -1 : 0); j<=(q->j_dir==1 ? q->knoy : q->knoy-1); ++j)
            for(int k=-1; k<=q->knoz; ++k)
            if(i<0 || i>=q->knox || j<0 || j>=q->knoy || k<0 || k>=q->knoz)
            v[bf_index(q,i,j,k)] = 0.0;
        }
    }
    fill_cells(l,3,f,true,1);

    for(int id : lev[l])
    {
        const lexer *q = CP(id)->pp;
        const long st[3] = {(long)q->jmax*q->kmax,(long)q->kmax,1};
        for(int m=0; m<3; ++m)
        {
            if(m==1 && q->j_dir==0)
            continue;
            double *v = f(m,id);
            for(int i=q->knox-1; i>=0; --i)
            for(int j=q->knoy-1; j>=0; --j)
            for(int k=q->knoz-1; k>=0; --k)
            {
                const long c = bf_index(q,i,j,k);
                v[c] = 0.5*(v[c]+v[c-st[m]]);
            }
        }
    }
}

// the loads after stage s of the finest level (hull triangles on the finest grid there, else on
// level 0, sixdof_obj_cfd::forces_stl); the force file labels them with the start of the finest step
void cfd_amr::body_loads(int s, double t, bool fin)
{
    // the cells around the patches that copy a patch of the same level: up to date (the loads
    // take the patch values there, finest_grid)
    for(int l=1; l<=maxlev; ++l)
    {
        vector<fspec> fs;
        for(int c=0; c<3; ++c)
        fs.push_back({c,1,[this,c](int g) -> field& { if(c==0) return gfd(g)->u; if(c==1) return gfd(g)->v; return gfd(g)->w; }});
        fs.push_back({CELL,0,[this](int g) -> field& { return gfd(g)->press; }});
        fill(l,fs,true);
    }

    const double ts = p0->simtime;
    p0->simtime = t;
    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->hydrodynamic_forces_cfd(p0,a0,pgc0,a0->u,a0->v,a0->w,s,fin);
    p0->simtime = ts;
}

// The loads of the synchronisation on the bodies.
//
// The correction of the synchronisation is a pressure: it accelerates the water around a body, and the body takes the
// reaction.  The loads of the finest level come before it, from the projection of the level alone with the pressure of the
// coarser level at the edges, and the next step starts with such a projection again: they never had it.  It is in phase
// with the velocity of a floating body, so its heave was damped too much: a sphere of 0.3 m, the edges of the patches
// 0.25 m from its hull, had its second trough 9 % smaller than with G 7 0 and the same step of the finest level, and half
// the time step did not help.  The loads are taken once more after the synchronisation; what they differ by is added to
// the loads until the next one (the mismatch at the edges changes slowly from step to step).
// t: the time of the last loads
void cfd_amr::sync_loads(double t)
{
    if(p0->X60!=1)
    return;

    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->amr_sync_begin();

    body_loads(mom0->amr_stages()-1,t,false);

    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->amr_sync_end();
}

// end of the level-0 step: the hull on level 0 at the final pose, the output of the bodies once per
// level-0 step
void cfd_amr::body_end()
{
    for(int nb=0; nb<b6->objects(); ++nb)
    {
        sixdof_obj_cfd *o = b6->object(nb);
        o->update_position_3D(p0,a0,pgc0,true);
        
        // the position and the velocity for the output (of the last body for all of them otherwise)
        o->update_fbvel(p0,pgc0);

        if(p0->X50==1)
        o->print_vtp(p0,pgc0);

        if(p0->X50==2)
        o->print_stl(p0,pgc0);

        o->print_parameter(p0,pgc0,p0->simtime+p0->dt);   // the time of the end of the step
        
        // lateral line (X 194) on level 0
        o->lateral_line(p0,a0,pgc0);
    }
    pgc0->gcdf_update(p0,a0);
}

// --------------------------------------------------------------------- composite volume (F 46)
// the volume of the level set over the leaf cells of all grids and its derivative with respect to
// a uniform shift (as picard_lsm::volcalc2)
void cfd_amr::volume(double &V, double &dV)
{
    V = dV = 0.0;
    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = glex(g);
        field &f = gfd(g)->phi;
        for(int qq : lq[g+1])
        {
            int i, j, k;
            cdecode(q,qq,i,j,k);
            const double dv = q->DXN[i+marge]*q->DYN[j+marge]*q->DZN[k+marge];
            const double e = interface_width(q,f,i,j,k);
            V += dv*heaviside(f.V[qq],e);
            dV += dv*heaviside_delta(f.V[qq],e);
        }
    }
    double s[2] = {V,dV};
    MPI_Allreduce(MPI_IN_PLACE,s,2,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    V = s[0];
    dV = s[1];
}

// the uniform shift of the level set of all grids that restores the volume (F 46 2: the volume at
// the start of the step, F 46 3: the initial volume plus inflow minus outflow), F 47 Newton
// iterations; then density and viscosity of all grids
void cfd_amr::volume_correct(lexer *p, ghostcell *pgc)
{
    if(p->F46!=2 && p->F46!=3)
    return;

    double target = vol_step;
    if(p->F46==3)
    {
        vol_net += p->Qi*p->dt - p->Qo*p->dt;
        target = vol_net;
    }

    for(int n=0; n<p->F47; ++n)
    {
        double V, dV;
        volume(V,dV);
        if(dV<=1.0e-20)
        break;
        const double w = (target-V)/dV;
        for(int g=-1; g<(int)P.size(); ++g)
        {
            field &f = gfd(g)->phi;
            const size_t na = asize(glex(g));
            for(size_t q=0; q<na; ++q)
            f.V[q] += w;
        }
    }

    rovisc_all();
}

// REEF3D_AMR_VOLEDGE=1 in the environment (a diagnostic, G 40 0): the water volume that crosses the
// faces between a patch and the coarser level, as the patch and as the coarser level see it, at the
// end of the step before the volume correction.  Per face (the fine face, area A, dir = +1: the
// coarse cell at +d) the flux dir u H A with
//   fine:    u of the fine face, H of the level set at the fine face (the fine cell and the cell
//            around the patch) with the interface width of the patch
//   coarse:  u of the coarse face, H of the level set at the coarse face (the coarse leaf cell and
//            the covered parent) with the interface width of the coarser grid
// A flux register of the volume (as the one of heat and concentration, sc_reflux) would give the
// coarse cell the difference.  Written per step to REEF3D_CFD_AMR_voledge.dat:
//   count  simtime  dt  V  V-V(start of step)  dt Qf  dt Qc  dt (Qf-Qc): the part of u, the part of
//   H at the faces normal to x and y, the part of H at the faces normal to z, dt sum |u dH A|,
//   dt sum |u H A| (the fine side), the number of faces in the interface band
void cfd_amr::volume_edge(lexer *p)
{
    static const bool on = (getenv("REEF3D_AMR_VOLEDGE")!=nullptr && atoi(getenv("REEF3D_AMR_VOLEDGE"))==1);
    if(!on || place)
    return;

    // sums: Qf, Qc, u part, H part (x, y), H part (z), |u dH A|, |u H A|, faces in the band
    double s[8] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    for(size_t n=0; n<cf.size(); ++n)
    {
        const cfd_amr_cf &F = cf[n];
        lexer *qf = CP(F.pid)->pp;
        fdm *af = CP(F.pid)->a;
        lexer *qc = glex(F.gc);
        fdm *ac = gfd(F.gc);

        const double *dn[3] = {qf->DXN,qf->DYN,qf->DZN};
        double A = F.ap;
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        A *= dn[t][F.fi[t]+marge];

        field &uf = (F.d==0) ? static_cast<field&>(af->u) : ((F.d==1) ? static_cast<field&>(af->v) : static_cast<field&>(af->w));
        fdm *ag = gfd(F.gface);
        field &uc = (F.d==0) ? static_cast<field&>(ag->u) : ((F.d==1) ? static_cast<field&>(ag->v) : static_cast<field&>(ag->w));
        const double vf = uf(F.ff[0],F.ff[1],F.ff[2]);
        const double vc = uc(F.cf[0],F.cf[1],F.cf[2]);

        const double ef = interface_width(qf,af->phi,F.fi[0],F.fi[1],F.fi[2]);
        const double ec = interface_width(qc,ac->phi,F.ci[0],F.ci[1],F.ci[2]);
        const double pf = 0.5*(af->phi.V[F.qf] + af->phi.V[F.qm]);
        const double pc = 0.5*(ac->phi.V[F.qc] + gfd(F.gp)->phi.V[F.qp]);
        const double Hf = heaviside(pf,ef);
        const double Hc = heaviside(pc,ec);

        const double d = double(F.dir);
        s[0] += d*vf*Hf*A;
        s[1] += d*vc*Hc*A;
        s[2] += d*(vf-vc)*Hf*A;
        s[(F.d==2) ? 4 : 3] += d*vc*(Hf-Hc)*A;
        s[5] += fabs(vc*(Hf-Hc)*A);
        s[6] += fabs(vf*Hf*A);
        if(fabs(pf)<ef || fabs(pc)<ec)
        s[7] += 1.0;
    }
    MPI_Allreduce(MPI_IN_PLACE,s,8,MPI_DOUBLE,MPI_SUM,reef3d_comm());

    double V, dV;
    volume(V,dV);

    static double Vold = -1.0;
    static bool first = true;
    if(p->mpirank==0)
    {
        ofstream out("REEF3D_CFD_AMR_voledge.dat", first ? ios::trunc : ios::app);
        if(first)
        out<<"# count simtime dt V dV_step dtQf dtQc dQ_u dQ_H_xy dQ_H_z abs_dQ_H abs_Qf nband"<<endl;
        out<<setprecision(12)<<p->count<<" "<<p->simtime<<" "<<p->dt<<" "<<V<<" "<<(Vold<0.0 ? 0.0 : V-Vold)<<" "
           <<p->dt*s[0]<<" "<<p->dt*s[1]<<" "<<p->dt*s[2]<<" "<<p->dt*s[3]<<" "<<p->dt*s[4]<<" "<<p->dt*s[5]<<" "<<p->dt*s[6]<<" "<<s[7]<<endl;
    }
    first = false;

    // the volume the next step starts with: after the volume correction, if any
    Vold = V;
    if(p->F46==2)
    Vold = vol_step;
    if(p->F46==3)
    Vold = vol_net + p->Qi*p->dt - p->Qo*p->dt;
}

// density and viscosity of all grids from the level set (as fluid_update_fsf)
void cfd_amr::rovisc_all()
{
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        fdm *a = gfd(g);
        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        {
            const double H = heaviside(a->phi(i,j,k),interface_width(q,a->phi,i,j,k));
            const double sv = sval(g,i,j,k);
            a->ro(i,j,k) = rmix(q,H,sv);
            a->visc(i,j,k) = vmix(q,H,sv);
        }
        if(g>=0)
        margin_rovisc(g);
    }

    pgc0->start4(p0,a0->phi,gcval_phi);
    pgc0->start4(p0,a0->ro,1);
    pgc0->start4(p0,a0->visc,1);
}

// --------------------------------------------------------------------- compressible air (W 32, G 7 1)
//  Every level projection compresses the air of its cells: SSP-RK3 with the projection in every
//  stage makes kappa (p - p^n) = -t_out dt div u at the output of each stage, so over a step of a
//  level the pressure change of a cell is -dt div u at the end of that step (kappa = w/(gamma p),
//  pjm_corr_comp.cpp).  A level takes the flux of its own faces; at a patch edge the coarser level
//  and the patch have each their own: the coarse cell next to the edge was compressed by the
//  coarse face, the air that crossed the edge on the fine side is that of the fine faces over the
//  steps of the patch.  The synchronisation of hans_dev took the divergence at the end of the
//  level-0 step as its right-hand side everywhere: in the compressible cells that is the
//  compression the level projections made on purpose, and it compressed the air a second time
//  (the sealed box with the patch edges across the free surface: 12.2 kPa against 6.75 kPa).
//  Here the right-hand side of a compressible row is the volume the levels disagree on: per face
//  at a patch edge the time integral of the face velocity over the steps of the patch minus that
//  over the steps of the coarser level (registers vr_f, vr_c: the velocity at the end of each step
//  times the step, as the compression above), averaged over the level-0 step, as a divergence in
//  the coarse cell next to the edge; 0 in every other compressible row.  The rows of the
//  incompressible cells keep the divergence at the end of the step.  The diagonal of the
//  compressibility stays (a closed box has no pinning of the pressure: singular without it).  The
//  correction is restricted onto the cells under the patches (pr_sync_project): the pressure is the
//  state of the air, and the coarser levels step on with that of the patches.  The sealed box with
//  the patch edges across the free surface (cfd_2d_compressible_box_amr_sub): +0.6 % against the
//  isentropic pressure after 2.5 s (G 7 0 -0.1 %, no refinement -0.4 %).

void cfd_amr::vr_reset()
{
    if(p0->W32<=0)
    return;

    vr_f.assign(cf.size(),0.0);
    vr_c.assign(cf.size(),0.0);
}

void cfd_amr::vr_record(int l, double dt)
{
    if(p0->W32<=0 || vr_f.size()!=cf.size())
    return;

    const int s = mom0->amr_stages()-1;

    // the coarse side of the level-1 edges with G 40: the level-0 faces into the shadows
    if(l==0 && place)
    {
        vector<std::function<field&(int)>> f;
        for(int c=0; c<3; ++c)
        f.push_back([this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); });
        sh_down_f(f);
    }

    for(size_t n=0; n<cf.size(); ++n)
    {
        const cfd_amr_cf &F = cf[n];
        const int lf = glevel(F.pid);
        if(lf==l && l>=1)
        vr_f[n] += dt*F.area*F.ap*CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s)(F.ff[0],F.ff[1],F.ff[2]);
        if(lf==l+1)
        vr_c[n] += dt*F.area*F.ap*gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]);
    }
}

void cfd_amr::vr_sync_rhs()
{
    if(p0->W32<=0 || vr_f.size()!=cf.size())
    return;

    const int KT = REEFAMR_NTMP;
    const double dt = p0->dt;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const lexer *q = glex(g);
        std::fill(pvec(g,KT),pvec(g,KT)+(size_t)q->imax*q->jmax*q->kmax,0.0);
    }

    // the coarse cell next to the edge: the mismatch of the face (mean velocity over the step) as
    // the divergence it adds to the cell; the face is the - face of the cell if it lies at +d
    for(size_t n=0; n<cf.size(); ++n)
    {
        const cfd_amr_cf &F = cf[n];
        const lexer *q = glex(F.gc);
        const double *dn = (F.d==0) ? q->DXN : (F.d==1 ? q->DYN : q->DZN);
        const double dx = dn[F.ci[F.d]+marge];
        const double du = (vr_f[n]-vr_c[n])/dt;
        const double ddiv = (F.dir>0 ? -1.0 : 1.0)*du/dx;
        pvec(F.gc,KT)[F.qc] -= ddiv/dt;
    }

    // G 40: the coarse cells of the level-1 edges are in the shadows, their rows on level 0
    if(place)
    {
        vector<std::function<field&(int)>> f(1,[this,KT](int g) -> field& { return pfield(g,KT); });
        sh_run(pu_cc,f,true);
    }

    for(int g : prg)
    {
        const vector<double> &K = (g<0) ? press0->comp_k : CP(g)->ppress->comp_k;
        const double *T = pvec(g,KT);
        double *b = pvec(g,REEFAMR_NS);
        const vector<int> &LQ = lq[g+1], &LR = lr[g+1];
        for(size_t n=0; n<LQ.size(); ++n)
        if((size_t)LR[n]<K.size() && K[LR[n]]>0.0)
        b[LQ[n]] = T[LQ[n]];
    }
}
