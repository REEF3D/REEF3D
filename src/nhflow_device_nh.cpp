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

#include"nhflow_device.h"
//  The non-hydrostatic pressure in the semi-implicit step (A 510 12/13 with A 520 > 0) on a device (N 60), one grid, the
//  blocks of a multi-block grid and refined patches as one system (nhf_team): nhflow_momentum_SI::nh_solve with the kernels of nhflow_device_kernels_nh.h.  The last pass of the step
//  (si_pass) solves the coupled system of the free surface and the pressure instead of the eta system.
//
//  The system is solved for the correction of the start (eta^n and the pressure, extrapolated in time) with the residual
//  of the full step as the right-hand side: single precision then holds the digits of the small changes.  FGMRES with one
//  V-cycle of the column multigrid as the CPU, the stopping test of the CPU (A 506: the largest residual of a row, in
//  metres, relative to that of the start), checked on the true residual at the end of a cycle.  The coarse
//  levels and the inverses of the diagonal blocks are kept for up to four steps (the rules of nh_solve_mg).
//  The host reads the scalars of every iteration from the shared memory: one wait per iteration.

#include"nhflow_device.h"
#include"nhflow_device_kernels.h"
#include"nhflow_momentum_SI.h"
#include"si_eta2D.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"host_threads.h"
#include"sflow_curv.h"
#include<cmath>
#include<atomic>
#include<chrono>
#include<algorithm>

namespace
{
    double nh_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }

    long nh_up(long n)          // the start of an array of the solver: multiples of 64 numbers
    {
        return (n+63)/64*64;
    }
}

// the mean normal distances of the columns (nhflow_momentum_SI::nh_spacing)
void nhflow_device::nh_spacing(lexer *p, double &hx, double &hy)
{
    hx = hy = 0.0;

    if(p->geo_curv==1)
    {
        int i,j;
        SLICELOOP4
        {
        hx += sflow_curv::dnorm(p,1,i,j)/(double(p->knox)*p->knoy);
        hy += sflow_curv::dnorm(p,2,i,j)/(double(p->knox)*p->knoy);
        }

        if(!std::isfinite(hx) || !std::isfinite(hy) || hx<=0.0 || hy<=0.0)
        hx = hy = 1.0;
        return;
    }

    for(int q=0; q<p->knox; ++q)
    hx += p->DXN[q+p->marge]/double(p->knox);

    for(int q=0; q<p->knoy; ++q)
    hy += p->DYN[q+p->marge]/double(p->knoy);
}

namespace
{
    // one coarsening: both directions, only the closer one for stretched columns; false: 2 x 2 columns, no coarser level
    bool nh_coarser(int ax, int ay, double hx, double hy, int &rx, int &ry)
    {
        rx = ry = 1;

        if(ax<=2 && ay<=2)
        return false;

        rx = (ax>1 && (ay==1 || hx<1.5*hy)) ? 2 : 1;
        ry = (ay>1 && (ax==1 || hy<1.5*hx)) ? 2 : 1;
        return true;
    }
}

int nhflow_device::nh_nlevels(lexer *p, const int box[4])
{
    double hx,hy;
    nh_spacing(p,hx,hy);
    int ax = box[2], ay = box[3], rx, ry, n = 1;

    while(nh_coarser(ax,ay,hx,hy,rx,ry))
    {
    ax = (ax+rx-1)/rx;
    ay = (ay+ry-1)/ry;
    hx *= rx;
    hy *= ry;
    ++n;
    }

    return n;
}

// the levels of the multigrid (nhflow_si_nhmg::setup) and the places of their arrays in NA_CMG; the length of NA_CMG.
// Several grids (ar): the own columns of the grid, as many levels as the grid with the most (a grid of 2 x 2 columns stays)
// KB: the unknowns of a column; o: the first place
long nhflow_device::nh_levels(lexer *p, const nhf_arena *ar, long KB, long o)
{
    double hx, hy;
    nh_spacing(p,hx,hy);

    static const bool hon = [](){ const char *e = getenv("REEF3D_NHFLOW_DEVICE_HALF"); return !(e && e[0]=='0'); }();
    chalf = hon && bits==32 && KB>1;
    cl.clear();
    ci0 = ar!=nullptr ? ar->cbox[0] : 0;
    cj0 = ar!=nullptr ? ar->cbox[1] : 0;
    int ax = ar!=nullptr ? ar->cbox[2] : p->knox, ay = ar!=nullptr ? ar->cbox[3] : p->knoy;
    const int nlev = ar!=nullptr ? ar->cnlev : 0;

    while(true)
    {
        nh_level l;
        l.nx = ax;
        l.ny = ay;
        const bool more = nh_coarser(ax,ay,hx,hy,l.rx,l.ry);

        const long n = long(ax)*ay, v = long(ax+2)*(ay+2)*KB;
        l.D = o; o += nh_up(n*KB*KB);
        l.O = o; o += nh_up(n*4*(KB>1 ? 4*KB-4 : 1));
        const long hd = chalf ? be->half_div() : 1;
        l.V = o; o += nh_up((n*KB*KB+hd-1)/hd);
        l.H = o; o += chalf ? nh_up((n*4*(4*KB-4)+hd-1)/hd) : 0;
        l.S = o; o += chalf ? nh_up(4*n) : 0;
        l.b = o; o += nh_up(v);
        l.x = o; o += nh_up(v);
        cl.push_back(l);

        if((!more && int(cl.size())>=nlev) || nlev<0)
        break;

        ax = (ax+l.rx-1)/l.rx;
        ay = (ay+l.ry-1)/l.ry;
        hx *= l.rx;
        hy *= l.ry;
    }

    // the vectors of FGMRES (V, Z), a vector of zeros, the partial sums, the scalars
    const long v = long(cl[0].nx+2)*(cl[0].ny+2)*KB;
    cV.assign(cm+1,0);
    cZ.assign(cm,0);

    for(long &q : cV)
    {
    q = o;
    o += nh_up(v);
    }

    for(long &q : cZ)
    {
    q = o;
    o += nh_up(v);
    }

    czero = o; o += nh_up(v);
    cW = czero;
    if(ar!=nullptr && ar->clv)
    {
    cW = o;
    o += nh_up(v);
    }
    cparts = (v+32*KB-1)/(32*KB);
    cpart = o; o += nh_up(5*(cparts+(cparts+95)/96));
    csc = o; o += 64;
    return o;
}

// the static fields: sigma of the interfaces, the boundary faces of the columns
void nhflow_device::nh_swap()
{
    std::swap(cl,ev.cl);
    std::swap(cV,ev.cV);
    std::swap(cZ,ev.cZ);
    std::swap(czero,ev.czero);
    std::swap(cpart,ev.cpart);
    std::swap(csc,ev.csc);
    std::swap(cparts,ev.cparts);
    std::swap(cW,ev.cW);
    std::swap(creb,ev.creb);
    std::swap(cfresh,ev.cfresh);
    std::swap(cwasfresh,ev.cwasfresh);
    std::swap(chalf,ev.chalf);
    std::swap(csolve,ev.csolve);
    std::swap(cnb,ev.cnb);
    std::swap(clast,ev.clast);
}

void nhflow_device::nh_attach(lexer *p)
{
    if(!cnh)
    return;

    std::vector<double> v(p->knoz+1);
    for(int m=0; m<=p->knoz; ++m)
    v[m] = p->ZN[m+p->marge];

    if(bits==64) put<double>(NA_CZN,v.data(),p->knoz+1); else put<float>(NA_CZN,v.data(),p->knoz+1);

    int *cf = I + offI[NI_CNB];
    std::fill(cf,cf+4*NS,-1);

    for(long e=0; e<sbw; ++e)
    {
    const int *l = I + offI[NI_SBW] + 10*e;
    const long q = long(l[3]-p->imin)*p->jmax + (l[4]-p->jmin);
    cf[4*q + (l[7]==4 ? 0 : (l[7]==1 ? 1 : (l[7]==2 ? 2 : 3)))] = int(e);
    }

    std::vector<double> m1(NS,-1.0);
    if(bits==64) put<double>(NA_CWO,m1.data(),NS); else put<float>(NA_CWO,m1.data(),NS);
    chist = false;
    cfresh = false;
}

// ------------------------------------------------------------------------------------------------------------- the solver

void nhflow_device::nh_run(int kernel, int l, std::initializer_list<long> a, long n, int form, int col, int first, int slot)
{
    nhf_host_par K = *H0;
    const nh_level &L = cl[l];
    const nh_level &C = cl[std::min<size_t>(l+1,cl.size()-1)];
    K.ti[0] = L.nx; K.ti[1] = L.ny; K.ti[2] = C.nx; K.ti[3] = C.ny; K.ti[4] = L.rx; K.ti[5] = L.ry;
    K.ti[6] = col; K.ti[7] = first; K.ti[8] = slot; K.ti[9] = int(cparts); K.ti[10] = chalf ? 1 : 0;
    K.form = form;
    K.n = int(n);
    if(cnb==1)
    K.knoz = 0;                                 // (NHF_KB 1)
    for(int m=0; m<4; ++m)
    K.r[45+m] = cy[m];

    int m = 0;
    for(long q : a)
    K.a[m++] = int(offF[NA_CMG] + q);

    run(kernel,K);
}

// the hierarchy: the coarse blocks and the inverses of the diagonal blocks of all levels
void nhflow_device::nh_build()
{
    for(int l=0; l<int(cl.size()); ++l)
    {
    nh_run(NHK_cinv,l,{cl[l].D,cl[l].V,cl[l].O,cl[l].H,cl[l].S},long(cl[l].nx)*cl[l].ny);

    if(l+1<int(cl.size()))
    nh_run(NHK_ccrs,l,{cl[l].D,cl[l].O,cl[l+1].D,cl[l+1].O},long(cl[l+1].nx)*cl[l+1].ny);
    }
}

// one V-cycle: b vector vb, x vector vx from zero.  Several grids: one multigrid of all of them, the columns around the grids
// take the new values of the columns they stand for after every half sweep on every level; the colours go on across the faces
// of the grids where they can (c_attach)
void nhflow_device::nh_vcycle(nhf_team &T, int vb, int vx)
{
    const int n = int(T.g[0]->cl.size());
    auto each = [&](const std::function<void(nhflow_device&,lexer*)> &f) { if(T.maxlev>0) T.eachl(0,f); else T.each(f); };

    auto half = [&](int l, int col, int first)
    {
        each([&](nhflow_device &d, lexer*)
        {
        const nh_level &L = d.cl[l];
        d.nh_run(NHK_csmo,l,{L.O,L.V,l==0 ? d.cvec(vb) : L.b,l==0 ? d.cvec(vx) : L.x,L.H,L.S},long((L.ny+1)/2)*L.nx,0,col^L.par,(first==1 && T.g.size()>1) ? 2 : first);
        });
        T.fill(l,vx);
    };

    for(int l=0; l<n; ++l)
    {
        if(l==n-1)
        {
        for(int s=0; s<8; ++s)
        {
        half(l,0,s==0 ? 1 : 0);
        half(l,1,0);
        }
        break;
        }

        half(l,0,1);
        half(l,1,0);
        each([&](nhflow_device &d, lexer*)
        { d.nh_run(NHK_crst,l,{d.cl[l].O,l==0 ? d.cvec(vx) : d.cl[l].x,d.cl[l+1].b,d.cl[l].H,d.cl[l].S},long(d.cl[l+1].nx)*d.cl[l+1].ny,0,d.cl[l].par); });
    }

    for(int l=n-2; l>=0; --l)
    {
        each([&](nhflow_device &d, lexer*)
        { d.nh_run(NHK_cprl,l,{d.cl[l+1].x,l==0 ? d.cvec(vx) : d.cl[l].x},long((d.cl[l].ny+1)/2)*d.cl[l].nx,0,d.cl[l].par); });
        T.fill(l,vx);
        half(l,0,0);
        half(l,1,0);
    }
}

// the preconditioner: a V-cycle; with refined patches the patches are finer levels of it.  The right-hand side of the covered
// columns is the mean of that of their children; the V-cycle of the level-0 grids, covered columns included; then level by
// level the patches: the correction of the coarser level interpolated, sweeps over the columns with the columns around the patches
// from the coarser level
void nhflow_device::nh_precond(nhf_team &T, int vb, int vx)
{
    if(T.maxlev==0)
    {
    nh_vcycle(T,vb,vx);
    return;
    }

    const int nsw = 2;                          // (1: 4.5 iterations instead of 3.6, 3: 3.5)
    const int VW = 2*cm+1;

    T.each([&](nhflow_device &d, lexer*)
    {
    d.cy[0] = 1.0;
    d.nh_run(NHK_cadd,0,{d.cW,d.cvec(vb),d.czero,d.czero,d.czero},long(d.cl[0].nx)*d.cl[0].ny,1,0,1);
    });
    T.covered(VW);

    nh_vcycle(T,VW,vx);

    for(int l=1; l<=T.maxlev; ++l)
    {
        T.prolong(l,vx);
        T.ring(l,vx,3);

        for(int s=0; s<2*nsw; ++s)
        {
        T.eachl(l,[&](nhflow_device &d, lexer*)
        {
        const nh_level &L = d.cl[0];
        d.nh_run(NHK_csmo,0,{L.O,L.V,d.cW,d.cvec(vx),L.H,L.S},long((L.ny+1)/2)*L.nx,0,(s&1)^L.par,0);
        });
        T.ring(l,vx,1);
        }
    }
}

// w = A v (form 0), b - A v (1), b + A v (2).  With refined patches the covered columns of v become the mean of their children,
// the columns around the patches come from the coarser level, the coarse columns next to a patch have the discharges of its
// faces, and w is 0 in the covered columns
void nhflow_device::nh_product(nhf_team &T, int v, int w, int form)
{
    if(T.maxlev>0)
    {
    T.covered(v);
    T.fill(0,v);
    for(int l=1; l<=T.maxlev; ++l)
    T.ring(l,v,3);
    }

    T.each([&](nhflow_device &d, lexer*)
    { d.nh_run(NHK_capl,0,{d.cl[0].D,d.cl[0].O,d.cvec(v),d.cvec(w),d.cl[0].b},long(d.cl[0].nx)*d.cl[0].ny,form); });

    if(T.maxlev>0)
    {
    T.match(v,w,form);
    T.zero(w);
    }
}

// n sums of the partial sums into the scalars from slot, in two stages (nhk_csum)
void nhflow_device::nh_sum(int n, int form, int slot)
{
    nh_run(NHK_csum,0,{0,0,0,0,0,cpart,csc},n*((cparts+95)/96),form,0,n,slot);
    nh_run(NHK_csum,0,{0,0,0,0,0,cpart,csc},n,form,1,n,slot);
}

double nhflow_device::nh_scalar(int m) const
{
    return bits==64 ? ((const double*)F)[offF[NA_CMG]+csc+m] : double(((const float*)F)[offF[NA_CMG]+csc+m]);
}

// the hierarchy if it is made new (refresh), V0 = b/|b| with the norm in slot 0, the V-cycle and the product of the first
// iteration, queued behind the residual of the start
void nhflow_device::nh_ahead(nhf_team &T, bool refresh)
{
    T.each([&](nhflow_device &d, lexer*)
    {
    if(refresh)
    d.nh_build();
    d.nh_run(NHK_cscl,0,{d.cl[0].b,d.cV[0],0,0,0,0,d.csc},long(d.cl[0].nx)*d.cl[0].ny,1,0,0,0);
    });

    nh_precond(T,0,cm+1);
    nh_product(T,cm+1,1,0);

    T.g[0]->be->flush();
}

// A x = b (b: level 0, cl[0].b), x (cl[0].x) from zero; r0, beta: the largest residual of a row and the 2-norm of b; stop: the
// largest residual of a row at the end; refresh: a new hierarchy.  The iterations; -1 the solve failed.
// T: the grids of the system.  Several grids (the blocks of a multi-block grid): the vectors hold the own columns of every
// grid and one column around them, which takes the values of the columns it stands for (T.fill) before a product and in the
// V-cycle, on every level; the sums over the grids are added on the device (nhk_cgs).  The multigrid is one of all grids: two
// and four blocks take the iterations of one grid (the additive Schwarz of nhflow_amr::si_nh_solve about twice as many)
// ahead: nh_ahead has queued the first iteration.  The two passes of the Gram-Schmidt process of an iteration go to the device
// at once, and behind them the V-cycle and the product of the next iteration where the solve of the step before took more
// iterations: the device works on while the host waits for the scalars.  What is queued ahead does not change the result
int nhflow_device::nh_krylov(nhf_team &T, double r0, double beta, double stop, bool refresh, bool ahead, double &res)
{
    nhflow_device &me = *T.g[0];
    const int VB = -1, VX = -2, VZ = cm+1;          // b, x, the first Z (cvec)
    std::string err;
    int it = 0;
    bool fresh = false;
    double rlast = r0;
    std::vector<double> H((cm+1)*cm), cs(cm), sn(cm), g(cm+1), y(cm+4);

    const int z4[4] = {-9,-9,-9,-9};                // (-9: the vector of zeros)

    // form 0: w.v0 .. w.v(nv-1) into the scalars from slot, 1: w.w and the largest |w| into slot, slot+1; 2: as 0, and w.w
    // into slot+4
    auto dot = [&](int w, const int *v, int slot, int form, int nv)
    {
        const int ns = form==1 ? 2 : (form==2 ? 5 : nv);
        T.each([&](nhflow_device &d, lexer*)
        {
        d.nh_run(NHK_cdot,0,{d.cvec(w),d.cvec(v[0]),d.cvec(v[1]),d.cvec(v[2]),d.cvec(v[3]),d.cpart,d.csc},d.cparts,form,0,nv,slot);
        d.nh_sum(ns,form,slot);
        });
        T.gsum(slot,ns,form);
    };

    auto build = [&]() { T.each([&](nhflow_device &d, lexer*){ d.nh_build(); }); };

    // w = A v (form 0) or b - A v (form 1)
    auto product = [&](int v, int w, int form) { nh_product(T,v,w,form); };

    // the slots of the scalars: 0, 1 the norm and the maximum, 4, 5 those of the start with phi = 0 (nh_team_solve); of the two
    // passes from s0: s0 the norm after the last launch of nhk_csub, s0+1 .. s0+4 the products with the first four vectors, s0+5
    // the norm before, s0+2+l the products with the vectors l >= 4
    const int s1 = 8, s2 = 8+2+cm;
    static const bool gs2 = getenv("REEF3D_NHFLOW_DEVICE_GS2")!=nullptr;     // two passes always (a check)

    if(refresh)
    {
        if(!ahead)
        build();

    fresh = true;
    }

    // the iterations of the solve of the step before
    const int expect = me.clast[std::min(me.csolve,3)];

    res = r0;
    int rv = VB;                // the residual of the start of the cycle

    for(int cyc=0; cyc<40; ++cyc)
    {
        // V0 = r/|r|: its norm from the sums on the device (slot 0)
        if(!ahead)
        {
        dot(rv,z4,0,1,0);
        T.each([&](nhflow_device &d, lexer*)
        { d.nh_run(NHK_cscl,0,{d.cvec(rv),d.cV[0],0,0,0,0,d.csc},long(d.cl[0].nx)*d.cl[0].ny,1,0,0,0); });
        }

        const double target = 0.9*beta*stop/res;
        std::fill(g.begin(),g.end(),0.0);
        g[0] = beta;
        int jj = 0;

        while(jj<cm)
        {
            if(!ahead)
            {
            nh_precond(T,jj,VZ+jj);
            product(VZ+jj,jj+1,0);
            }

            ahead = false;

            // classical Gram-Schmidt in two passes, four vectors per launch; in single precision one pass for the first vectors
            // of a cycle (the stop is the residual b - A x, and a cycle of that length loses no digits that matter)
            const bool two = me.bits==64 || jj>=8 || gs2;
            const int s3 = two ? s2 : s1;

            for(int s0 : {s1,s2})
            {
                if(s0==s2 && !two)
                continue;

                int v[4];
                auto slot = [&](int l){ return l==0 ? s0+1 : s0+2+l; };

                // the products with the vectors; the launch of the first four adds the norm
                for(int l=0; l<=jj; l+=4)
                {
                for(int q=0; q<4; ++q)
                v[q] = l+q<=jj ? l+q : -9;
                dot(jj+1,v,slot(l),l==0 ? 2 : 0,std::min(4,jj+1-l));
                }

                // the last launch adds the norm of the result
                for(int l=0; l<=jj; l+=4)
                {
                for(int q=0; q<4; ++q)
                v[q] = l+q<=jj ? l+q : -9;
                const bool last = l+4>jj;
                T.each([&](nhflow_device &d, lexer*)
                {
                d.nh_run(NHK_csub,0,{d.cV[jj+1],d.cvec(v[0]),d.cvec(v[1]),d.cvec(v[2]),d.cvec(v[3]),d.cpart,d.csc},d.cparts,last ? 1 : 0,0,
                         std::min(4,jj+1-l),slot(l));

                if(last)
                d.nh_sum(1,0,s0);
                });

                if(last)
                T.gsum(s0,1,0);
                }
            }

            const long mk = me.be->mark();
            const bool look = cyc==0 && jj+1<cm && it+1<expect;

            // the next iteration behind it
            if(look)
            {
            T.each([&](nhflow_device &d, lexer*)
            { d.nh_run(NHK_cscl,0,{d.cV[jj+1],0,0,0,0,0,d.csc},long(d.cl[0].nx)*d.cl[0].ny,0,0,0,s3); });
            nh_precond(T,jj+1,VZ+jj+1);
            product(VZ+jj+1,jj+2,0);
            me.be->flush();
            ahead = true;
            }

            me.be->wait(mk,err);
            ++me.nsync;

            if(!err.empty())
            return -1;

            for(int l=0; l<=jj; ++l)
            H[l*cm+jj] = me.nh_scalar(l<4 ? s1+1+l : s1+2+l) + (two ? me.nh_scalar(l<4 ? s2+1+l : s2+2+l) : 0.0);

            const double n1 = me.nh_scalar(s3), h1 = sqrt(std::max(n1,0.0));

            if(!std::isfinite(me.nh_scalar(s1+5)) || !std::isfinite(n1))
            return -1;

            H[(jj+1)*cm+jj] = h1;

            for(int l=0; l<jj; ++l)
            {
            const double t0 = cs[l]*H[l*cm+jj] + sn[l]*H[(l+1)*cm+jj];
            H[(l+1)*cm+jj] = -sn[l]*H[l*cm+jj] + cs[l]*H[(l+1)*cm+jj];
            H[l*cm+jj] = t0;
            }

            const double a0 = H[jj*cm+jj], a1 = H[(jj+1)*cm+jj];
            const double rr = sqrt(a0*a0 + a1*a1);
            cs[jj] = rr>0.0 ? a0/rr : 1.0;
            sn[jj] = rr>0.0 ? a1/rr : 0.0;
            H[jj*cm+jj] = rr;
            g[jj+1] = -sn[jj]*g[jj];
            g[jj] = cs[jj]*g[jj];
            ++jj;
            ++it;

            if(fabs(g[jj])<=target || h1<=0.0)
            break;

            if(jj<cm && !ahead)
            T.each([&](nhflow_device &d, lexer*)
            { d.nh_run(NHK_cscl,0,{d.cV[jj],0,0,0,0,0,d.csc},long(d.cl[0].nx)*d.cl[0].ny,0,0,0,s3); });
        }

        ahead = false;

        for(int l=jj-1; l>=0; --l)
        {
        double s = g[l];
        for(int q=l+1; q<jj; ++q)
        s -= H[l*cm+q]*y[q];
        y[l] = H[l*cm+l]!=0.0 ? s/H[l*cm+l] : 0.0;
        }

        for(int l=0; l<jj; l+=4)
        {
        T.each([&](nhflow_device &d, lexer*)
        {
        long v[4];
        for(int q=0; q<4; ++q)
        {
        v[q] = l+q<jj ? d.cZ[l+q] : d.czero;
        d.cy[q] = l+q<jj ? y[l+q] : 0.0;
        }
        d.nh_run(NHK_cadd,0,{d.cl[0].x,v[0],v[1],v[2],v[3]},long(d.cl[0].nx)*d.cl[0].ny,(cyc==0 && l==0) ? 1 : 0,0,std::min(4,jj-l));
        });
        }

        // the true residual
        if(T.maxlev==0)
        T.fill(0,VX);
        product(VX,cm,1);
        dot(cm,z4,0,1,0);
        me.be->sync(err);
        ++me.nsync;

        beta = sqrt(std::max(me.nh_scalar(0),0.0));
        res = me.nh_scalar(1);

        if(!err.empty() || !std::isfinite(res) || !std::isfinite(beta))
        return -1;

        if(res<=stop || it>=300)
        break;

        // the eta system alone: the iteration at its stop and the residual above it is the round-off of single precision, as a
        // cycle that gains less than a factor of 2
        if(me.cnb==1 && ((cyc>0 && res>0.5*rlast) || (me.bits==32 && fabs(g[jj])<=target && res<=1.0e-3*r0)))
        break;

        // stall: the hierarchy of an earlier step no longer fits
        if(jj==cm && !fresh && res>0.1*rlast)
        {
        build();
        fresh = true;
        ++me.creb;
        }

        rlast = res;
        rv = cm;
    }

    if(fresh)
    me.cfresh = true;

    me.cwasfresh = fresh;
    return it;
}

// ------------------------------------------------------------------------------------------------------------- the step

// nh_faces: the discharges of phi on the faces
void nhflow_device::nh_faces(const nhf_host_par &H)
{
    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    K.r[46] = 0.577350269189626;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[x ? NA_SHX : NA_SHY]; k[1]=offF[x ? NA_CNX : NA_CNY]; k[2]=offF[NA_CPH]; k[3]=offF[NA_CPG]; k[4]=offF[NA_CWH];
    k[5]=offF[NA_BED]; k[6]=offF[NA_DZN]; k[7]=offF[NA_CZN]; k[8]=offF[x ? NA_DXP : NA_DYP]; k[9]=offF[NA_TLHC];
    k[10]=offB[x ? NB_FS1 : NB_FS2]; k[11]=offB[NB_FS4]; k[12]=offF[NA_SGE]; k[13]=(H.si&4)!=0 ? int(offF[x ? NA_CCX : NA_CCY]) : -1;
    run(NHK_cnq,K);
    }
}

// the launches over the columns of the solver
void nhflow_device::nh_box(nhf_host_par &K) const
{
    K.ni = cl[0].nx;
    K.nj = cl[0].ny;
    K.i0 = ci0;
    K.j0 = cj0;
    K.n = K.ni*K.nj;
}

// the rows of the columns: the residual (nhk_cres) or the blocks (nhk_casm)
void nhflow_device::nh_rows(const nhf_host_par &H, int kernel)
{
    nhf_host_par K = H;
    nh_box(K);
    K.r[46] = 0.577350269189626;
    K.r[54] = bits==32 ? 1.0e-6 : 1.0e-14;
    int *k = K.a;
    k[0]=offF[NA_SHX]; k[1]=offF[NA_SHY]; k[2]=offF[NA_SRX]; k[3]=offF[NA_SRY]; k[4]=offF[NA_SKX]; k[5]=offF[NA_SKY];
    k[6]=offF[NA_BED]; k[7]=offF[NA_SWL0]; k[8]=offF[NA_CWH]; k[9]=offF[NA_CAC]; k[10]=offF[NA_CPW]; k[11]=offF[NA_DXN];
    k[12]=offF[NA_DYN]; k[13]=offF[NA_DXP]; k[14]=offF[NA_DYP]; k[15]=offF[NA_DZN]; k[16]=offF[NA_CZN]; k[17]=offF[NA_SUD];
    k[18]=offF[NA_SVD]; k[19]=offF[NA_TLAU]; k[20]=offF[NA_TLAV]; k[21]=offF[NA_TLWD]; k[22]=offF[NA_SWLB];
    k[23]=int(offF[NA_CMG]+cl[0].D); k[24]=int(offF[NA_CMG]+cl[0].O); k[25]=offB[NB_FS4]; k[26]=offF[NA_SE0]; k[27]=offF[NA_CDE];
    k[28]=offF[NA_STX]; k[29]=offF[NA_STY]; k[30]=offF[NA_SQX]; k[31]=offF[NA_SQY]; k[32]=offF[NA_CPH]; k[33]=offF[NA_CWS];
    k[34]=int(offF[NA_CMG]+cl[0].b); k[35]=offF[NA_DEP]; k[36]=offI[NI_CNB]; k[37]=offF[NA_SBN]; k[38]=offF[NA_SBF];
    k[39]=offF[NA_SBQ]; k[40]=offI[NI_SBW]; k[41]=offF[NA_RZS]; k[42]=offF[NA_SGE];
    run(kernel,K);
}

template<class R> int nhflow_device::nh_islands(lexer *p)
{
    // nhflow_momentum_SI::nh_islands: the groups of dry columns whose open faces lead only to each other
    R *pw = (R*)F + offF[NA_CPW];
    const R *Hx = (const R*)F + offF[NA_SHX], *Hy = (const R*)F + offF[NA_SHY];
    const unsigned char *fs = B + offB[NB_FS4];
    const int nx = p->knox, ny = p->knoy;
    auto id = [&](int a, int b) { return long(a-p->imin)*p->jmax + (b-p->jmin); };
    std::atomic<int> ndry(0);

    host_par(nx,[&](int a0, int a1)
    {
        int m = 0;

        for(int a=a0; a<a1; ++a)
        for(int b=0; b<ny; ++b)
        if(fs[id(a,b)]>0 && pw[id(a,b)]<R(0.5))
        {
        pw[id(a,b)] = R(0);
        ++m;
        }

        ndry += m;
    });

    if(ndry==0)
    return 0;

    std::vector<char> mark(size_t(nx)*ny,0);
    std::vector<int> comp;
    int nisl = 0;

    for(int a0=0; a0<nx; ++a0)
    for(int b0=0; b0<ny; ++b0)
    {
        if(fs[id(a0,b0)]==0 || pw[id(a0,b0)]>R(0.5) || mark[size_t(a0)*ny+b0]!=0)
        continue;

        comp.assign(1,a0*ny+b0);
        mark[size_t(a0)*ny+b0] = 1;
        bool out = false;

        for(size_t q=0; q<comp.size(); ++q)
        {
            const int a = comp[q]/ny, b = comp[q]%ny;
            const bool open[4] = {Hx[id(a,b)]>R(0),Hx[id(a-1,b)]>R(0),Hy[id(a,b)]>R(0),Hy[id(a,b-1)]>R(0)};
            const int na[4] = {a+1,a-1,a,a}, nb[4] = {b,b,b+1,b-1};

            for(int f=0; f<4; ++f)
            {
                if(!open[f])
                continue;

                if(na[f]<0 || nb[f]<0 || na[f]>=nx || nb[f]>=ny || fs[id(na[f],nb[f])]==0 || pw[id(na[f],nb[f])]>R(0.5))
                {
                out = true;
                continue;
                }

                const size_t m = size_t(na[f])*ny + nb[f];

                if(mark[m]==0)
                {
                mark[m] = 1;
                comp.push_back(int(m));
                }
            }
        }

        if(!out)
        {
        for(int q : comp)
        pw[id(q/ny,q%ny)] = R(1.0e-6);
        ++nisl;
        }
    }

    return nisl;
}

// the new wet pattern from etaI (nh_solve): the columns that change
template<class R> int nhflow_device::nh_pattern(lexer *p)
{
    R *pw = (R*)F + offF[NA_CPW];
    const R *Hx = (const R*)F + offF[NA_SHX], *Hy = (const R*)F + offF[NA_SHY];
    const R *eta = (const R*)F + offF[NA_SETI], *dep = (const R*)F + offF[NA_DEP];
    const unsigned char *fs = B + offB[NB_FS4];
    std::atomic<int> change(0);
    csw.assign(NS,0);

    host_par(p->knox,[&](int a0, int a1)
    {
    int m = 0;

    for(int a=a0; a<a1; ++a)
    for(int b=0; b<p->knoy; ++b)
    {
        const long q = long(a-p->imin)*p->jmax + (b-p->jmin);

        if(fs[q]==0 || (!cown.empty() && !cown[q]))
        continue;

        const bool coupled = Hx[q]>R(0) || Hx[q-p->jmax]>R(0) || Hy[q]>R(0) || Hy[q-1]>R(0);
        const bool wet = eta[q] + dep[q]>R(0) || !coupled;

        if(wet!=(pw[q]>R(0.5)))
        {
        pw[q] = wet ? R(1) : R(0);
        csw[q] = 1;
        ++m;
        }
    }

    change += m;
    });

    return change;
}

// a column that is dry in the pattern of the pass (wet at t^n), and its neighbours: hydrostatic for the rest of the step
// (nhflow_momentum_SI::nh_wdhyd); sw: the columns that changed in the pass before as well
template<class R> void nhflow_device::nh_wdhyd(lexer *p, bool sw)
{
    const R *pw = (const R*)F + offF[NA_CPW];
    R *act = (R*)F + offF[NA_CAC], *ph = (R*)F + offF[NA_CPH];
    const unsigned char *fs = B + offB[NB_FS4], *wet = B + offB[NB_WET];

    auto dry = [&](long q) { return fs[q]!=0 && ((wet[q]==1 && pw[q]<R(0.5)) || (sw && csw.size()==size_t(NS) && csw[q])); };

    host_par(p->knox,[&](int a0, int a1)
    {
    for(int a=a0; a<a1; ++a)
    for(int b=0; b<p->knoy; ++b)
    {
        const long q = long(a-p->imin)*p->jmax + (b-p->jmin);

        if(fs[q]==0 || !(act[q]>R(0.5)))
        continue;

        if(dry(q) || dry(q-p->jmax) || dry(q+p->jmax) || (p->j_dir==1 && (dry(q-1) || dry(q+1))))
        {
        act[q] = R(0);

        const long c = q*p->kmax - p->kmin;
            for(int m=0; m<p->knoz; ++m)
            ph[c+m] = R(0);
        }
    }
    });
}

// the columns whose rows changed their kind since the hierarchy was built (colpat of nh_solve_mg); set: keep the new ones
template<class R> int nhflow_device::nh_lagpat(lexer *p, bool set, long &nact)
{
    const R *pw = (const R*)F + offF[NA_CPW], *act = (const R*)F + offF[NA_CAC];
    const unsigned char *fs = B + offB[NB_FS4];
    std::atomic<int> n(0);
    std::atomic<long> na(0);

    if(clag.size()!=size_t(NS))
    {
    clag.assign(NS,-1);
    n = 1;
    }

    host_par(p->knox,[&](int a0, int a1)
    {
    int m = 0;
    long ma = 0;

    for(int a=a0; a<a1; ++a)
    {
    const long q0 = long(a-p->imin)*p->jmax - p->jmin;

        for(long q=q0; q<q0+p->knoy; ++q)
        {
        if(fs[q]==0)
        continue;

        const char c = char((pw[q]>R(0.5) ? 1 : (pw[q]>R(0) ? 4 : 0)) + (act[q]>R(0.5) ? 2 : 0));
        ma += act[q]>R(0.5) ? 1 : 0;
        m += c!=clag[q] ? 1 : 0;

        if(set)
        clag[q] = c;
        }
    }

    n += m;
    na += ma;
    });

    nact = na;
    return n;
}

// the coupled solve of the step.  A curvilinear grid that is not orthogonal: further solves with the explicit parts of the
// gradient of eta^{n+1} and of phi from the solve before (step_single, nhco_it)
void nhflow_device::nh_solve(lexer *p)
{
    nh_solve1(p,0);

    if(scvn && fail.empty())
    for(int it=1; it<=si->nhco_n && fail.empty(); ++it)
    {
    si_curv_corr(p,false);
    nh_solve1(p,it);
    }
}

// nh_curv_phi_corr: the explicit part of the discharges of phi of a grid that is not orthogonal, with phi of the step before
// (extrapolated) or of the solve before
void nhflow_device::nh_curv_corr(const nhf_host_par &H)
{
    for(int dir=1; dir<=2; ++dir)
    {
    nhf_host_par K = H;
    columns(K);
    K.form = dir;
    const bool x = dir==1;
    int *k = K.a;
    k[0]=offF[x ? NA_SHX : NA_SHY]; k[1]=offF[x ? NA_CCX : NA_CCY]; k[2]=offF[NA_CPG]; k[3]=offF[NA_CWH]; k[4]=offF[NA_BED];
    k[5]=offF[NA_DZN]; k[6]=offF[NA_CZN]; k[7]=offF[NA_SGE]; k[8]=offB[x ? NB_FS1 : NB_FS2]; k[9]=offB[NB_FS4];
    k[10]=offB[NB_WET];
    run(NHK_ccor,K);
    }
}

// one grid
void nhflow_device::nh_solve1(lexer *p, int nco)
{
    nhf_team T;
    T.g.push_back(this);
    T.p.push_back(p);
    T.each = [this,p](const std::function<void(nhflow_device&,lexer*)> &f){ f(*this,p); };
    T.fill = [](int,int){};
    T.gsum = [](int,int,int){};
    nh_team_solve(T,nco);
}

// nh_solve: eta^{n+1} and the pressure of the step from the coupled system, the face discharges and the transport with them;
// nco > 0: a further solve of the step.  T: the grids of the system (nh_krylov); the state of the solve (the hierarchy, the
// counts) is that of the first one
void nhflow_device::nh_team_solve(nhf_team &T, int nco)
{
    const double t0 = nh_now();
    nhflow_device &me = *T.g[0];
    lexer *p = T.p[0];
    const int ng = int(T.g.size());
    const int bits = me.bits;
    std::string err;
    std::vector<nhf_host_par> HH(ng);

    for(int n=0; n<ng; ++n)
    {
    T.g[n]->cteam = n;
    HH[n] = T.g[n]->si_par(T.p[n]);
    HH[n].si |= 1|128;
    HH[n].r[45] = p->dt/std::max(p->dt_old,1.0e-20);
    }

    // nh_prepare, the start
    T.each([&](nhflow_device &d, lexer *q){ d.nh_begin(q,HH[d.cteam],nco); });

    if(T.maxlev>0)
    T.state();

    if(T.ext)
    T.ext();

    const int itwd = p->A537==1 ? 20 : 1;
    bool dryreg = false, restarted = false, allhyd = false;
    int its = 0, passes = 0, it1 = 0;
    double tabs = 0.0;

    auto reset = [&]() { for(nhflow_device *d : T.g) d->nh_reset(); };
    auto allwet = [&]() { for(nhflow_device *d : T.g) d->nh_allwet(); };

    // the last resort of the pattern: the step hydrostatic, from all wet (nh_solve)
    auto allhydro = [&]()
    {
        reset();
        allwet();
        const size_t R = bits/8;
        for(nhflow_device *d : T.g)
        std::fill((char*)d->F+R*d->offF[NA_CAC],(char*)d->F+R*(d->offF[NA_CAC]+d->NS),0);
        allhyd = restarted = true;
        dryreg = false;
        cout<<"NHFLOW semi-implicit non-hydrostatic: wetting and drying not settled in "<<passes<<" passes, hydrostatic step"<<endl;
    };

    // the wet pattern of the start: that of the estimate (its solve on the device or on the host); several grids: all wet
    me.be->sync(err);
    ++me.nsync;

    if(ng==1)
    me.nh_pattern0(p,itwd);
    else
    allwet();

    for(int itw=0; itw<itwd; ++itw)
    {
        ++passes;

        if(itwd>1 && !dryreg)
        {
            if(T.islands)
            T.islands();
            else
            { if(bits==64) me.nh_islands<double>(p); else me.nh_islands<float>(p); }
        }

        if(dryreg)
        for(nhflow_device *d : T.g)
        d->nh_dryrows();

        // hydrostatic next to the columns that are dry in the pattern of this pass
        if(itwd>1)
        {
        for(int n=0; n<ng; ++n)
        { if(bits==64) T.g[n]->nh_wdhyd<double>(T.p[n],itw>3); else T.g[n]->nh_wdhyd<float>(T.p[n],itw>3); }

        if(T.around)
        T.around(1);
        }

        // the hierarchy: as nh_solve_mg
        auto lagpat = [&](bool set)
        {
            int c = 0;
            long na = 0;
            for(int n=0; n<ng; ++n)
            c += bits==64 ? T.g[n]->nh_lagpat<double>(T.p[n],set,na) : T.g[n]->nh_lagpat<float>(T.p[n],set,na);
            return c;
        };

        const int pchg = lagpat(false);
        // (a further solve of the step has the matrix of the one before)
        const bool refresh = !me.cfresh || pchg>0 || dryreg
                             || (nco==0 && (me.clagc+1>=4 || fabs(p->dt/std::max(me.clagdt,1.0e-20) - 1.0)>0.1 || me.cit1>me.clagit+1));
        const bool same = nco>0 && itw==0 && !refresh && me.cmat;

        // the residual of the state: the face discharges with it, the rows
        T.each([&](nhflow_device &d, lexer *q)
        {
        const nhf_host_par &H = HH[d.cteam];
        d.nh_faces(H);
        d.si_faces(q);
        if(T.maxlev==0)
        {
        d.nh_rows(H,NHK_cres);
        if(!same)
        d.nh_rows(H,NHK_casm);
        }
        });

        // the coarse faces next to the patches with the discharges of the fine ones, then the rows
        if(T.maxlev>0)
        {
        T.faces();
        T.each([&](nhflow_device &d, lexer*)
        {
        d.nh_rows(HH[d.cteam],NHK_cres);
        d.nh_rows(HH[d.cteam],NHK_casm);
        });
        T.zero(-1);
        T.coef();
        }

        T.each([&](nhflow_device &d, lexer*)
        {
        d.nh_run(NHK_cdot,0,{d.cl[0].b,d.czero,d.czero,d.czero,d.czero,d.cpart,d.csc},d.cparts,1);
        d.nh_sum(2,1,0);
        });
        T.gsum(0,2,1);

        // the first pass: the residual of the start with phi = 0, b + A (0, phi): the stop is relative to the smaller one of
        // the two (nh_solve_mg)
        const bool first = itw==0 && !dryreg;

        if(first)
        {
        T.each([&](nhflow_device &d, lexer*)
        {
        nhf_host_par K = HH[d.cteam];
        d.nh_box(K);
        K.form = 1;
        int *k = K.a;
        k[0]=int(d.offF[NA_CMG]+d.cZ[0]); k[4]=d.offF[NA_CPH]; k[5]=d.offF[NA_CAC]; k[6]=d.offB[NB_FS4];
        d.run(NHK_cupd,K);
        });
        if(T.maxlev==0)
        T.fill(0,cm+1);
        nh_product(T,cm+1,1,2);
        T.each([&](nhflow_device &d, lexer*)
        {
        d.nh_run(NHK_cdot,0,{d.cV[1],d.czero,d.czero,d.czero,d.czero,d.cpart,d.csc},d.cparts,1);
        d.nh_sum(2,1,4);
        });
        T.gsum(4,2,1);
        }

        me.cmat = true;
        me.csolve = nco;

        // the first iteration behind it, where the solve of the step before took one
        const long mk = me.be->mark();
        const bool ahead = first && me.clast[std::min(nco,3)]>0;

        if(ahead)
        nh_ahead(T,refresh);

        me.be->wait(mk,err);
        ++me.nsync;

        if(first)
        tabs = p->A506*me.nh_scalar(5);

        const double beta = sqrt(std::max(me.nh_scalar(0),0.0)), r0 = me.nh_scalar(1);
        bool ok = err.empty() && std::isfinite(beta) && std::isfinite(r0);
        const double stop = tabs>0.0 ? std::min(tabs,p->A506*r0) : p->A506*r0;

        if(first)
        tabs = stop;

        if(ok && r0>0.0)
        {
            double res = 0.0;
            const int it = nh_krylov(T,r0,beta,stop,refresh,ahead,res);
            ok = it>=0;

            if(ok)
            {
            its += it;

            if(me.cwasfresh)
            lagpat(true);

            if(itw==0 && nco==0)
            {
            it1 = it;

                if(me.cwasfresh)
                {
                me.clagc = 0;
                me.clagdt = p->dt;
                me.clagit = it;
                }

                else
                ++me.clagc;
            }

            me.cworst = std::max(me.cworst,res/r0);
            if(res>stop)
            ++me.cnconv;
            }
        }

        if(!ok)
        {
        // (what was queued ahead)
        std::string e;
        me.be->sync(e);

            if(itwd==1 || allhyd)
            {
            me.fail = "the coupled eta-phi system (A 520 > 0) has no finite solution";
            break;
            }

            // singular with the wet area in the dry rows as well: the step hydrostatic
            if(dryreg)
            {
            allhydro();
            itw = -1;
            continue;
            }

        dryreg = true;
        --itw;
        reset();
        continue;
        }

        if(r0>0.0)
        {
        T.each([&](nhflow_device &d, lexer*)
        {
        nhf_host_par K = HH[d.cteam];
        d.nh_box(K);
        int *k = K.a;
        k[0]=int(d.offF[NA_CMG]+d.cl[0].x); k[1]=d.offF[NA_CDE]; k[2]=d.offF[NA_SE0]; k[3]=d.offF[NA_SETI]; k[4]=d.offF[NA_CPH];
        k[5]=d.offF[NA_CAC]; k[6]=d.offB[NB_FS4];
        d.run(NHK_cupd,K);
        });

        if(T.state)
        T.state();
        }

        if(itwd==1)
        break;

        me.be->sync(err);
        ++me.nsync;
        int change = 0;
        for(int n=0; n<ng; ++n)
        change += bits==64 ? T.g[n]->nh_pattern<double>(T.p[n]) : T.g[n]->nh_pattern<float>(T.p[n]);

        if(T.around)
        T.around(0);

        if(change==0)
        break;

        // the pattern did not settle: from all wet and the start of the step
        if(itw==3 && !restarted)
        {
        reset();
        allwet();
        restarted = true;
        }

        // not settled after all passes
        if(itw==itwd-1 && !allhyd)
        {
        allhydro();
        itw = -1;
        }
    }

    if(nco==0)
    me.cit1 = it1;

    me.clast[std::min(nco,3)] = its/std::max(passes,1);

    // the solution: the face discharges and the transport of the step
    T.each([&](nhflow_device &d, lexer *q)
    {
    d.nh_faces(HH[d.cteam]);
    d.si_faces(q,true);
    });

    if(T.maxlev>0)
    T.faces();

    me.siters_nh += its;
    ++me.csolves;
    me.cpasses += passes;
    me.ctime += nh_now()-t0;
}

bool nhflow_device::sicorr(lexer *p) const
{
    return (stl && !sblk) ? scvn : (p->geo_curv==1 && p->A539>=1);
}

// the start of the solve of the step (nh_prepare; the levels of the start)
void nhflow_device::nh_begin(lexer *p, const nhf_host_par &H, int nco)
{
    // nh_prepare
    {
    nhf_host_par K = H;
    columns(K);
    int *k = K.a;
    k[0]=offF[NA_SWL0]; k[1]=offF[NA_CWH]; k[2]=offF[NA_CWO]; k[3]=offF[NA_CAC]; k[4]=offF[NA_CWS]; k[5]=offF[NA_OMF];
    k[6]=offF[NA_WH0]; k[7]=offF[NA_SWP]; k[8]=offF[NA_VISC]; k[9]=offF[NA_EV]; k[10]=offF[NA_DZN]; k[11]=offF[NA_DZP];
    k[12]=offB[NB_FS4]; k[13]=offB[NB_WET]; k[14]=offB[NB_DEEP];
    k[15]=offF[NA_RZS]; k[16]=stl ? int(offF[NA_SETI]) : -1; k[17]=offF[NA_DEP];
    K.form = nco>0 ? 1 : 0;
    run(NHK_cprep,K);
    }

    // the start
    {
    nhf_host_par K = H;
    columns(K);
    K.i0 = K.j0 = -1;
    K.ni = K.knox+2;
    K.nj = K.knoy+2;
    K.form = nco>0 ? 2 : (chist ? 0 : 1);
    int *k = K.a;
    k[0]=offF[NA_CDE]; k[1]=offF[NA_SE0]; k[2]=offF[NA_CEP]; k[3]=offF[NA_CPH]; k[4]=offF[NA_CPO]; k[5]=offF[NA_CPG];
    k[6]=offF[NA_CAC]; k[7]=offF[NA_SETI]; k[8]=offB[NB_FS4];
    run(NHK_cguess,K);
    chist = true;
    }

    if(sicorr(p))
    nh_curv_corr(H);
}

// the wet area of the mass rows at the start of the solve
void nhflow_device::nh_pattern0(lexer *p, int itwd)
{
    nh_allwet();

    // (without the second-order time levels from all wet, as the CPU)
    if(itwd==1 || !stl)
    return;

    if(sgstate==1 && bits==32)
    {
    if(sgallwet)
    return;

    float *pw = (float*)F + offF[NA_CPW];
    const float *e = (const float*)F + offF[NA_SGW];
    const int *E = I + offI[NI_SGE];
    for(long m=0; m<sgn; ++m)
    pw[E[4*m+1]] = e[m]>0.5f ? 1.0f : 0.0f;
    return;
    }

    int i,j;
    SLICELOOP4
    {
    const double v = si->psi->wd_pattern(i,j)>0.5 ? 1.0 : 0.0;
    if(bits==64) ((double*)F)[offF[NA_CPW]+IJ] = v; else ((float*)F)[offF[NA_CPW]+IJ] = float(v);
    }
}

void nhflow_device::nh_allwet()
{
    if(bits==64) std::fill((double*)F+offF[NA_CPW],(double*)F+offF[NA_CPW]+NS,1.0);
    else std::fill((float*)F+offF[NA_CPW],(float*)F+offF[NA_CPW]+NS,1.0f);
}

void nhflow_device::nh_dryrows()
{
    for(long q=0; q<NS; ++q)
    {
    if(bits==64) { double &v = ((double*)F)[offF[NA_CPW]+q]; if(v<0.5) v = 1.0e-6; }
    else { float &v = ((float*)F)[offF[NA_CPW]+q]; if(v<0.5f) v = 1.0e-6f; }
    }
}

// after a solve without a finite solution: the start eta^n, phi 0
void nhflow_device::nh_reset()
{
    std::string err;
    be->sync(err);
    const size_t R = bits/8;
    std::fill((char*)F+R*offF[NA_CDE],(char*)F+R*(offF[NA_CDE]+NS),0);
    std::fill((char*)F+R*offF[NA_CPH],(char*)F+R*(offF[NA_CPH]+N),0);
    std::copy((char*)F+R*offF[NA_SE0],(char*)F+R*(offF[NA_SE0]+NS),(char*)F+R*offF[NA_SETI]);
}

std::string nhflow_device::nh_info() const
{
    if(csolves==0)
    return "";

    char s[400];
    snprintf(s,sizeof(s),"non-hydrostatic: %ld coupled solves of eta and the pressure (%d levels, %d unknowns per column), %.2f iterations and "
             "%.2f passes each, %.3f ms each, the largest residual %.1e of the start, %ld rebuilt in the solve, %ld not converged",
             csolves,int(cl.size()),H0->knoz+1,double(siters_nh)/csolves,double(cpasses)/csolves,1.0e3*ctime/csolves,cworst,creb,cnconv);
    return s;
}
