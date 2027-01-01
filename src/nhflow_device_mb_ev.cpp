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

//  The eta system of the refined grids (G 1, static boxes) on a device (N 60): all leaf cells of all grids as one system, as
//  reefamr::rsi_solve on the CPU: the estimate of the step with the non-hydrostatic pressure (A 520 > 0) and the two solves of
//  the hydrostatic step.  It was the host's before (nhflow_device_mb::solve): with the other parts of the step on the GPU it took
//  more than half of the time of a step (validation 73).
//
//  The solver is that of the coupled system (nhflow_device_nh.cpp: FGMRES, the preconditioner one V-cycle with the patches as
//  its finer levels) with one unknown per column (nhflow_device::ev, NHF_KB 1), the lists those of nhflow_device_mb_lv.cpp.
//
//  A pass (ev_solve; with A 537 1 passes until the wet pattern stays):
//    the level of the leaf cells as a vector, the covered cells and those around the patches from it (nhk_cest, covered, ring)
//    the rows and the residual of this level in differences (nhk_cerow; next to an open water level its ghost cell), the coarse faces next to the patches with the fluxes of
//    their fine faces (nhk_cedif, nhk_ceadd)
//    the correction, from 0, to max(ktol, N 44 |b| / |r|) of this residual: single precision holds no more; the second solve of
//    the step and the later passes start closer to their solution and stop at ktol of the residual of the first one (as gsolve)
//    eta += the correction, the covered cells and those around the grids (nhk_cefr, nhk_cefe, as reefamr::rsi_fill)
//    the wet pattern (nhk_cepw; without the dry islands, as the CPU with patches)

#include"nhflow_device_mb.h"
#include"nhflow_device.h"
#include"nhflow_device_kernels.h"
#include"nhflow_amr.h"
#include"nhflow_momentum_SI.h"
#include"si_eta2D.h"
#include"lexer.h"
#include"slice.h"
#include<algorithm>
#include<chrono>
#include<cmath>

// the lists from the places at (I) and atF (F) on
bool nhflow_device_mb::ev_attach(long at, long atF, std::string &err)
{
    const int ng = int(dev.size());
    int *I = ar->I;

    for(nhflow_momentum_SI *m : sm)
    if(m==nullptr || m->psi==nullptr || m->psi->stor!=nullptr)
    {
    err = "the storage coefficient of VRANS";
    return false;
    }

    cset &C = cs[1];
    C.KB = 1;

    for(nhflow_device *x : dev)
    x->nh_swap();

    c_attach(C,at,atF);

    for(nhflow_device *x : dev)
    x->nh_swap();

    // the kinds of the columns
    eM = C.endI;
    eMn.assign(ng,0);
    long o = eM;

    for(int n=0; n<ng; ++n)
    {
        lexer *q = lx[n];
        const std::array<int,4> &b = cbox[n];
        eMn[n] = o;
        auto fs = [&](int i, int j){ return q->flagslice4[(i-q->imin)*q->jmax + (j-q->jmin)]; };

        for(int i=b[0]; i<b[0]+b[2]; ++i)
        for(int j=b[1]; j<b[1]+b[3]; ++j)
        I[o++] = fs(i,j)<=0 ? -1 : ((fs(i+1,j)<0 ? 1 : 0) | (fs(i-1,j)<0 ? 2 : 0) | (fs(i,j+1)<0 ? 4 : 0) | (fs(i,j-1)<0 ? 8 : 0));
    }

    return true;
}

// the wet pattern from which the next solve starts, into the CPU objects for a checkpoint, and back after a restart (true: a
// pattern was there)
bool nhflow_device_mb::ev_wpat(bool back)
{
    if(!back && esolves==0)
    return false;

    bool any = false;

    for(size_t n=0; n<dev.size(); ++n)
    {
        lexer *q = lx[n];
        const std::array<int,4> &b = cbox[n];
        const long at = dev[n]->offF[NA_CMG] + dev[n]->epw;
        double *w = sm[n]->psi->wd_state();
        long g = 0;

        for(int i=b[0]; i<b[0]+b[2]; ++i)
        for(int j=b[1]; j<b[1]+b[3]; ++j, ++g)
        {
            double &v = w[long(i-q->imin)*q->jmax + (j-q->jmin)];

            if(dev[n]->bits==64)
            { double &e = ((double*)ar->F)[at+g]; if(back) e = v; else v = e; }
            else
            { float &e = ((float*)ar->F)[at+g]; if(back) e = float(v); else v = double(e); }

            any = any || (ar->I[eMn[n]+g]>=0 && v>0.0);
        }
    }

    return any;
}

// the solve; false: no finite solution (emsg)
bool nhflow_device_mb::ev_solve(lexer *p)
{
    typedef std::chrono::steady_clock clk;
    const auto t0 = clk::now();
    const int ng = int(dev.size());
    nhflow_device &me = *dev[0];
    const bool dp = me.bits==64;
    static const double ktol1 = [](){ const char *e = getenv("REEF3D_SI_KTOL"); return (e && atof(e)>0.0) ? atof(e) : 1.0e-6; }();
    const double ktol = dp ? 1.0e-14 : ktol1;
    const int itmax = p->A537==1 ? 20 : 1;
    const int cm = nhflow_device::cm;
    const int VB = -1, VE = cm+1, VR = 1, VC = 1;     // the residual; the level, the right-hand side, the change of the pattern
    std::string err;

    // the first pass from the final pattern of the solve before (si_eta2D::wd_warm), else all wet
    bool back = esolves==0 && p->A537==1, warm = true;
    for(nhflow_momentum_SI *m : sm)
    {
    back = back && m->psi->wd_back;
    m->psi->wd_back = false;
    warm = warm && m->psi->wd_warm;
    }

    if(back)
    {
    me.be->sync(err);
    back = ev_wpat(true);
    }

    warm = warm && (esolves>0 || back);

    for(nhflow_device *x : dev)
    x->nh_swap();

    nhf_team T;
    c_team(T,1);

    for(int n=0; n<ng; ++n)
    dev[n]->cteam = n;

    // a launch over the columns of a grid
    auto cols = [&](nhflow_device &d, lexer *q, int kernel, int form)
    {
        nhf_host_par K = d.si_par(q);
        d.nh_box(K);
        K.form = form;
        const long c = d.offF[NA_CMG];
        int *a = K.a;
        a[0] = int(eMn[d.cteam]);
        a[1] = d.offF[NA_SETI];

        if(kernel==NHK_cest)
        a[2] = int(c+d.cvec(VE));

        else
        if(kernel==NHK_ceup)
        a[2] = int(c+d.cl[0].x);

        else
        {
        const bool r = kernel==NHK_cerow;
        a[2] = d.offF[NA_SAX]; a[3] = d.offF[NA_SAY]; a[4] = d.offF[NA_SBD]; a[5] = d.offF[NA_SRW]; a[6] = d.offF[NA_DEP];
        a[7] = d.offF[NA_DXN]; a[8] = d.offF[NA_DYN]; a[9] = d.offF[NA_SGE];
        a[10] = int(c+d.cl[0].D); a[11] = int(c+d.cl[0].O);
        a[12] = int(c+d.cvec(r ? VB : VC)); a[13] = int(c+d.cvec(r ? VR : VC+1)); a[14] = int(c+d.cvec(VE)); a[15] = int(c+d.epw);
        }

        d.run(kernel,K);
    };

    // the norm and the largest number of a vector into the slots s, s+1
    auto norm = [&](int v, int s)
    {
        T.each([&](nhflow_device &d, lexer*)
        {
        d.nh_run(NHK_cdot,0,{d.cvec(v),d.czero,d.czero,d.czero,d.czero,d.cpart,d.csc},d.cparts,1);
        d.nh_sum(2,1,s);
        });
        T.gsum(s,2,1);
    };

    // eta of the covered cells, around the grids and the patches (reefamr::rsi_fill); the ghost cells of the open water level
    // keep the level of the boundary (nhk_sbcw)
    auto level = [&]()
    {
        for(int l=maxlev; l>=1; --l)
        {
        nhf_host_par K = *me.H0;
        K.n = int(lvr[l].n);
        K.a[0] = int(lvr[l].off);
        K.a[1] = int(offW+lvr[l].w);
        K.a[4] = int(cs[1].oLT);
        me.run(NHK_cefr,K);
        }

        fill({S_ETI});

        for(int l=1; l<=maxlev; ++l)
        {
        nhf_host_par K = *me.H0;
        K.n = int(lvf[l].n);
        K.a[0] = int(lvf[l].off);
        K.a[4] = int(cs[1].oLT);
        me.run(NHK_cefe,K);
        }
    };

    // a coarse face next to a patch: the mean coefficient of its fine faces (reefamr::rsi_couple)
    lv_match(3);

    if(!warm)
    T.each([&](nhflow_device &d, lexer *q){ cols(d,q,NHK_cepw,1); });

    bool ok = true;
    int its = 0, done = 0, dry = 0;

    for(int pass=0; pass<itmax; ++pass)
    {
        ++done;

        // the level as a vector, the rows, the residual
        T.each([&](nhflow_device &d, lexer *q){ cols(d,q,NHK_cest,0); });
        T.covered(VE);
        T.fill(0,VE);
        for(int l=1; l<=maxlev; ++l)
        T.ring(l,VE,3);

        T.each([&](nhflow_device &d, lexer *q){ cols(d,q,NHK_cerow,dp ? 1 : 0); });
        T.match(VE,VB,1);
        T.zero(VB);
        T.zero(VR);
        norm(VB,0);
        norm(VR,4);

        // the first iteration behind it, where the solve of its kind before took one (the first and the second of the step, the later passes)
        const int kind = pass>0 ? 2 : (me.sipass==0 ? 0 : 1);
        me.csolve = kind;
        const long mk = me.be->mark();
        const bool ahead = me.clast[kind]>0;

        if(ahead)
        nhflow_device::nh_ahead(T,true);

        me.be->wait(mk,err);
        ++me.nsync;

        const double beta = sqrt(std::max(me.nh_scalar(0),0.0)), r0 = me.nh_scalar(1), bn = sqrt(std::max(me.nh_scalar(4),0.0));
        ok = err.empty() && std::isfinite(beta) && std::isfinite(r0) && std::isfinite(bn);

        if(ok && r0>0.0 && beta>p->N44*bn)
        {
            const bool ewarm = sm[0]->eta_warm;
            const bool first = pass==0 && (me.sipass==0 || !ewarm);
            if(first)
            er0 = r0;
            const double stop = std::max(r0*std::max(ktol,p->N44*bn/beta),(first || !ewarm) ? 0.0 : ktol*er0);
            double res = 0.0;
            const int it = nhflow_device::nh_krylov(T,r0,beta,stop,true,ahead,res);
            ok = it>=0;

            if(ok)
            {
            its += it;
            me.clast[kind] = it;
            eworst = std::max(eworst,res/stop);

            T.each([&](nhflow_device &d, lexer *q){ cols(d,q,NHK_ceup,0); });
            }
        }

        if(!ok)
        {
        ++efail;
        emsg = "no finite solution"+(err.empty() ? std::string() : " ("+err+")");
        me.be->sync(err);
        break;
        }

        level();

        if(itmax==1)
        break;

        // the wet pattern: the leaf cells that changed
        T.each([&](nhflow_device &d, lexer *q){ cols(d,q,NHK_cepw,0); });
        T.zero(VC);
        T.zero(VC+1);
        norm(VC,0);
        norm(VC+1,4);
        me.be->sync(err);
        ++me.nsync;
        dry = int(me.nh_scalar(4)+0.5);

        if(me.nh_scalar(0)<0.5)
        break;
    }

    for(nhflow_device *x : dev)
    x->nh_swap();

    if(!ok)
    return false;

    const double t = std::chrono::duration<double>(clk::now()-t0).count();
    for(nhflow_momentum_SI *m : sm)
    {
    m->psi_iter = its;
    m->psi_time = t;
    m->wd_iter = done;
    m->wd_cells = dry;
    }

    ++esolves;
    eits += its;
    epasses += done;
    et += t;
    return true;
}
