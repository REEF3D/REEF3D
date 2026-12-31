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

#include "reefmg_core.h"
#include "reefmg_device.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unistd.h>

namespace {
//  Everything the V-cycle kernels read, as raw pointers of type C.  The
//  kernels are written once and instantiated for double and float; the
//  arithmetic is always done in double, so float only changes how many
//  bytes each coefficient costs to load.
template<class C>
struct sc_view
{
    const C *p, *n, *s, *w, *e, *t, *b, *tc, *ti;
};

template<class C>
sc_view<C> coef(const sc_level &L);

template<>
inline sc_view<double> coef<double>(const sc_level &L)
{
    sc_view<double> v = {L.p.data(), L.n.data(), L.s.data(), L.w.data(), L.e.data(),
                         L.t.data(), L.b.data(), L.tc.data(), L.ti.data()};
    return v;
}

template<>
inline sc_view<float> coef<float>(const sc_level &L)
{
    sc_view<float> v = {L.pf.data(), L.nf.data(), L.sf.data(), L.wf.data(), L.ef.data(),
                        L.tf.data(), L.bf.data(), L.tcf.data(), L.tif.data()};
    return v;
}

//  One column's contribution to a dot product: four partial sums over k,
//  accumulated across columns and combined as (s0+s1)+(s2+s3).  dot() and
//  every reduction fused into a BiCGStab update use this same routine, so
//  fusing changes how often memory is read, never the arithmetic.
inline void acc4(const double *a, const double *b, int nz,
                 double &s0, double &s1, double &s2, double &s3)
{
    int k = 0;
    for(; k + 3 < nz; k += 4)
    {
        s0 += a[k] * b[k];
        s1 += a[k + 1] * b[k + 1];
        s2 += a[k + 2] * b[k + 2];
        s3 += a[k + 3] * b[k + 3];
    }
    for(; k < nz; ++k)
        s0 += a[k] * b[k];
}

//  wall time of a block added to an accumulator (krylov_times(), precondition_time())
struct acc_timer
{
    double &acc;
    const std::chrono::steady_clock::time_point t0;
    explicit acc_timer(double &a) : acc(a), t0(std::chrono::steady_clock::now()) {}
    ~acc_timer() { acc += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};

//  writable counterpart, for building coarse levels and factorisations
template<class C>
struct sc_mview
{
    C *p, *n, *s, *w, *e, *t, *b, *tc, *ti;
};

template<class C>
sc_mview<C> mcoef(sc_level &L);

template<>
inline sc_mview<double> mcoef<double>(sc_level &L)
{
    sc_mview<double> v = {L.p.data(), L.n.data(), L.s.data(), L.w.data(), L.e.data(),
                          L.t.data(), L.b.data(), L.tc.data(), L.ti.data()};
    return v;
}

template<>
inline sc_mview<float> mcoef<float>(sc_level &L)
{
    sc_mview<float> v = {L.pf.data(), L.nf.data(), L.sf.data(), L.wf.data(), L.ef.data(),
                         L.tf.data(), L.bf.data(), L.tcf.data(), L.tif.data()};
    return v;
}
}  // namespace

reefmg_core::reefmg_core()
{
    comm = MPI_COMM_NULL;
    myrank = nprocs = 0;
    nbx0 = nbx1 = nby0 = nby1 = MPI_PROC_NULL;
    coarse_sweeps = 16;
    nfallback = 0;
    sweepstyle = 0;
    pcbits = 64;
    fineop = 0;
    fexact = false;
    ordering = 0;
    agg = 0;
    aggon = false;
    aggmode = 0;
    agg_cycles = 1;
    agg_sweeps = 1;
    agg_cells = 0;
    agg_maxblock = 0;
    agg_leader = 0;
    nuse = 0;
    devn = 0;
    devkind = 0;
    devkry = false;
    kryon = false;
    devktol = 1.0e-3;
    devkmax = 20;
    devkit = devksolves = 0;
    devmode = false;
    dev = 0;
    devwin = MPI_WIN_NULL;
    dev0 = 0;
    dev0copy = false;
    devgx = devgy = devox = devoy = devnlev = 0;
    devcycles = devsweeps = 0;
    devprec = 0;
    devmf = false;
    pctime = 0.0;
    pccount = 0;
    for(int m = 0; m < 4; ++m)
        devt[m] = 0.0;
    for(int m = 0; m < 4; ++m)
        ktime[m] = 0.0;
    errmsg[0] = '\0';
}

reefmg_core::~reefmg_core()
{
    delete agg;

    //  the solver object may outlive MPI if it is torn down late
    int fin = 0;
    MPI_Finalized(&fin);

    if(fin == 0)
        device_release();
    else
        delete dev;

    if(comm != MPI_COMM_NULL && fin == 0)
        MPI_Comm_free(&comm);
}

bool reefmg_core::setup(MPI_Comm cart,
                        int nx, int ny, int nz, int gnx, int gny, int maxlevel,
                        const double *dxn, const double *dyn, int perx, int pery)
{
    //  a previous device hierarchy and its shared window go first, and the
    //  agglomeration stages, which hold communicators of their own
    device_release();
    release_agglomeration();

    //  A duplicate keeps the topology but gives the solver its own message
    //  space, and outlives the caller's handle.
    if(comm != MPI_COMM_NULL)
        MPI_Comm_free(&comm);

    MPI_Comm_dup(cart, &comm);
    MPI_Comm_rank(comm, &myrank);
    MPI_Comm_size(comm, &nprocs);

    if(pcbits == 32 && fineop == 0)
    {
        snprintf(errmsg, sizeof(errmsg),
                 "fp32 storage needs the exact fine operator (set_fine_operator)");
        return false;
    }

    int npx = 1, npy = 1;
    nbx0 = nbx1 = nby0 = nby1 = MPI_PROC_NULL;

    if(nprocs > 1)
    {
        int topo = MPI_UNDEFINED;
        MPI_Topo_test(comm, &topo);

        if(topo != MPI_CART)
        {
            snprintf(errmsg, sizeof(errmsg), "setup needs a Cartesian communicator");
            return false;
        }

        //  The dimensionality follows the decomposition - 1 when only x is
        //  split, 2 when z is not - so missing dimensions have extent 1.
        int nd = 0;
        int dims[3] = {1, 1, 1}, per[3] = {0, 0, 0}, crd[3] = {0, 0, 0};
        MPI_Cartdim_get(comm, &nd);
        MPI_Cart_get(comm, nd, dims, per, crd);

        if(nd > 2 && dims[2] > 1)
        {
            snprintf(errmsg, sizeof(errmsg),
                     "the grid is decomposed in z - each sigma column must live on one rank");
            return false;
        }

        npx = dims[0];
        npy = nd > 1 ? dims[1] : 1;

        //  Periodic x/y: the Cartesian communicator is periodic in a direction
        //  split over several ranks, so MPI_Cart_shift hands out the wraparound
        //  neighbours.  A direction on one rank exchanges with itself (below).
        if((perx && npx > 1 && !per[0]) || (pery && npy > 1 && !(nd > 1 && per[1])))
        {
            snprintf(errmsg, sizeof(errmsg),
                     "periodic boundary split over several ranks, but the communicator is not periodic");
            return false;
        }

        MPI_Cart_shift(comm, 0, 1, &nbx0, &nbx1);
        if(nd > 1)
            MPI_Cart_shift(comm, 1, 1, &nby0, &nby1);
    }

    //  a periodic direction on a single rank: the halo is the own opposite edge
    if(perx && npx == 1)
        nbx0 = nbx1 = myrank;
    if(pery && npy == 1)
        nby0 = nby1 = myrank;

    //  the agglomerated coarse problem is built with global edges
    if(perx || pery)
        aggmode = 0;

    //  Coarsening schedule, one (rx,ry) per step.  Both directions are
    //  halved while the mean cell aspect ratio hx/hy stays within
    //  [1/sqrt2, sqrt2]; outside it only the finer direction is halved until
    //  the cells are near-square again.  Point and vertical-line smoothing
    //  only smooth isotropically coupled errors in x and y, so coarsening the
    //  weakly coupled direction of an anisotropic grid would leave errors
    //  that neither the smoother nor the coarse grid removes.
    std::vector<int> sch_rx, sch_ry;
    {
        double sl[3] = {0.0, 0.0, (double)nx * ny};
        for(int i = 0; i < nx; ++i)
            sl[0] += (dxn ? dxn[i + 1] : 1.0) * ny;
        for(int j = 0; j < ny; ++j)
            sl[1] += (dyn ? dyn[j + 1] : 1.0) * nx;
        double sg[3] = {0.0, 0.0, 0.0};
        MPI_Allreduce(sl, sg, 3, MPI_DOUBLE, MPI_SUM, comm);
        double Hx = sg[0] / sg[2], Hy = sg[1] / sg[2];

        int ax = nx, ay = ny;
        while(maxlevel <= 0 || (int)sch_rx.size() < maxlevel)
        {
            int loc[2] = {ax, ay}, glo[2] = {0, 0};
            MPI_Allreduce(loc, glo, 2, MPI_INT, MPI_MIN, comm);
            //  A direction with fewer than 8 cells per rank is still halved -
            //  down to one cell - while the other one keeps coarsening.  Otherwise
            //  a narrow direction (a flume a few cells wide) stays fine while the
            //  long one is coarsened: the coarse cells become ever more
            //  anisotropic, and the modes that are smooth in x and z but vary
            //  across the few cells in y are neither smoothed nor corrected
            //  (1600 x 4 x 80: ~180 cycles instead of ~10).
            const bool cx = glo[0] >= 8 || (glo[0] >= 2 && glo[1] >= 8);
            const bool cy = glo[1] >= 8 || (glo[1] >= 2 && glo[0] >= 8);
            int rx = cx ? 2 : 1, ry = cy ? 2 : 1;
            if(cx && cy)
            {
                const double r = Hx / Hy;
                if(r > 1.41421356)
                    rx = 1;  // y finer: halve y only
                if(r < 0.70710678)
                    ry = 1;  // x finer: halve x only
            }
            if(rx == 1 && ry == 1)
                break;
            sch_rx.push_back(rx);
            sch_ry.push_back(ry);
            if(rx == 2)
            {
                ax = (ax + 1) / 2;
                Hx *= 2.0;
            }
            if(ry == 2)
            {
                ay = (ay + 1) / 2;
                Hy *= 2.0;
            }
        }
    }
    const int nlev = (int)sch_rx.size();

    lev.resize(nlev + 1);
    int ax = nx, ay = ny, agx = gnx, agy = gny;

    for(int l = 0; l <= nlev; ++l)
    {
        sc_level &L = lev[l];
        L.lid = l;
        L.nx = ax;
        L.ny = ay;
        L.nz = nz;
        L.gnx = agx;
        L.gny = agy;
        L.rx = (l > 0) ? sch_rx[l - 1] : 1;
        L.ry = (l > 0) ? sch_ry[l - 1] : 1;
        const long N = L.size();
        //  coefficients in exactly one precision
        if(pcbits == 32)
        {
            L.pf.assign(N, 0.0f);
            L.nf.assign(N, 0.0f);
            L.sf.assign(N, 0.0f);
            L.wf.assign(N, 0.0f);
            L.ef.assign(N, 0.0f);
            L.tf.assign(N, 0.0f);
            L.bf.assign(N, 0.0f);
            L.tcf.assign(N, 0.0f);
            L.tif.assign(N, 0.0f);
        }
        else
        {
            L.p.assign(N, 0.0);
            L.n.assign(N, 0.0);
            L.s.assign(N, 0.0);
            L.w.assign(N, 0.0);
            L.e.assign(N, 0.0);
            L.t.assign(N, 0.0);
            L.b.assign(N, 0.0);
            L.tc.assign(N, 0.0);
            L.ti.assign(N, 0.0);
        }
        L.u.assign(N, 0.0);
        L.f.assign(N, 0.0);
        L.r.assign(N, 0.0);
        L.act.assign(N, 0);
        if(l < nlev && sch_rx[l] == 2)
        {
            ax = (ax + 1) / 2;
            agx = (agx + 1) / 2;
        }
        if(l < nlev && sch_ry[l] == 2)
        {
            ay = (ay + 1) / 2;
            agy = (agy + 1) / 2;
        }
    }

    const long fn = lev[0].size();
    kr.assign(fn, 0.0);
    krhat.assign(fn, 0.0);
    kp.assign(fn, 0.0);
    kv.assign(fn, 0.0);
    kt.assign(fn, 0.0);
    ky.assign(fn, 0.0);
    kz.assign(fn, 0.0);

    const long mx = std::max((long)lev[0].ny, (long)lev[0].nx) * nz;
    sbuf.assign(2 * mx, 0.0);
    rbuf.assign(2 * mx, 0.0);

    build_widths(dxn, dyn);

    //  every level in use until the host asks for fewer
    nuse = (int)lev.size();

    if(aggmode == 1 && nprocs > 1)
        setup_agglomeration(npx, npy);

    //  the active columns and the device window are new
    lev[0].colact.clear();
    devfull = true;

    if(devkind > 0)
        device_setup(maxlevel, perx, pery);

    return true;
}

//  Cell widths per level.  A coarse cell is as wide as its children together,
//  which is what makes a ragged agglomerate - one child instead of two - come
//  out with the right volume rather than a quarter of it.
void reefmg_core::build_widths(const double *dxn, const double *dyn)
{
    sc_level &F = lev[0];
    F.hx.assign(F.nx + 2, 1.0);
    F.hy.assign(F.ny + 2, 1.0);

    if(dxn)
        for(int i = 0; i < F.nx + 2; ++i)
            F.hx[i] = dxn[i];
    if(dyn)
        for(int j = 0; j < F.ny + 2; ++j)
            F.hy[j] = dyn[j];

    for(int l = 0; l + 1 < (int)lev.size(); ++l)
    {
        sc_level &C = lev[l + 1];
        sc_level &P = lev[l];

        C.hx.assign(C.nx + 2, 0.0);
        C.hy.assign(C.ny + 2, 0.0);

        for(int I = 0; I < C.nx; ++I)
        {
            double s = 0.0;
            for(int a = 0; a < C.rx; ++a)
            {
                const int i = C.rx * I + a;
                if(i < P.nx)
                    s += P.hx[i + 1];
            }
            C.hx[I + 1] = (s > 0.0 ? s : 1.0);
        }
        for(int J = 0; J < C.ny; ++J)
        {
            double s = 0.0;
            for(int b = 0; b < C.ry; ++b)
            {
                const int j = C.ry * J + b;
                if(j < P.ny)
                    s += P.hy[j + 1];
            }
            C.hy[J + 1] = (s > 0.0 ? s : 1.0);
        }

        exchange_widths(C);
    }

    exchange_widths(F);
}

//  one cell of width halo, so the coarse centre distance at a process
//  boundary is the real one
void reefmg_core::exchange_widths(sc_level &L)
{
    double sx[2] = {L.hx[1], L.hx[L.nx]}, rx[2] = {L.hx[1], L.hx[L.nx]};
    MPI_Sendrecv(&sx[0], 1, MPI_DOUBLE, nbx0, 701, &rx[1], 1, MPI_DOUBLE, nbx1, 701, comm, MPI_STATUS_IGNORE);
    MPI_Sendrecv(&sx[1], 1, MPI_DOUBLE, nbx1, 702, &rx[0], 1, MPI_DOUBLE, nbx0, 702, comm, MPI_STATUS_IGNORE);
    L.hx[0] = rx[0];
    L.hx[L.nx + 1] = rx[1];

    double sy[2] = {L.hy[1], L.hy[L.ny]}, ry[2] = {L.hy[1], L.hy[L.ny]};
    MPI_Sendrecv(&sy[0], 1, MPI_DOUBLE, nby0, 703, &ry[1], 1, MPI_DOUBLE, nby1, 703, comm, MPI_STATUS_IGNORE);
    MPI_Sendrecv(&sy[1], 1, MPI_DOUBLE, nby1, 704, &ry[0], 1, MPI_DOUBLE, nby0, 704, comm, MPI_STATUS_IGNORE);
    L.hy[0] = ry[0];
    L.hy[L.ny + 1] = ry[1];
}

//  ------------------------------------------------------------------ halo
//  A plane of constant i is contiguous in memory, a plane of constant j is
//  strided, so the second one is packed.
void reefmg_core::halo_vec(sc_level &L, std::vector<double> &u)
{
    if(nbx0 == MPI_PROC_NULL && nbx1 == MPI_PROC_NULL &&
       nby0 == MPI_PROC_NULL && nby1 == MPI_PROC_NULL)
        return;

    //  tags kept well apart per level so that nothing can be confused even if
    //  a future change overlaps two exchanges
    const int tx0 = 1000 + 4 * L.lid, tx1 = tx0 + 1, ty0 = 5000 + 4 * L.lid, ty1 = ty0 + 1;

    MPI_Request req[8];
    int nreq = 0;
    const int nz = L.nz;

    //  x direction: contiguous blocks of ny*nz
    const int cntx = L.ny * nz;
    double *sx0 = &u[L.idx(0, 0, 0)];
    double *sx1 = &u[L.idx(L.nx - 1, 0, 0)];
    double *rx0 = &u[L.idx(-1, 0, 0)];
    double *rx1 = &u[L.idx(L.nx, 0, 0)];

    MPI_Irecv(rx0, cntx, MPI_DOUBLE, nbx0, tx0, comm, &req[nreq++]);
    MPI_Irecv(rx1, cntx, MPI_DOUBLE, nbx1, tx1, comm, &req[nreq++]);
    MPI_Isend(sx0, cntx, MPI_DOUBLE, nbx0, tx1, comm, &req[nreq++]);
    MPI_Isend(sx1, cntx, MPI_DOUBLE, nbx1, tx0, comm, &req[nreq++]);
    MPI_Waitall(nreq, req, MPI_STATUSES_IGNORE);

    //  y direction: pack
    nreq = 0;
    const int cnty = L.nx * nz;
    double *p0 = &sbuf[0], *p1 = &sbuf[cnty], *q0 = &rbuf[0], *q1 = &rbuf[cnty];

    for(int i = 0; i < L.nx; ++i)
        for(int k = 0; k < nz; ++k)
        {
            p0[i * nz + k] = u[L.idx(i, 0, k)];
            p1[i * nz + k] = u[L.idx(i, L.ny - 1, k)];
        }

    MPI_Irecv(q0, cnty, MPI_DOUBLE, nby0, ty0, comm, &req[nreq++]);
    MPI_Irecv(q1, cnty, MPI_DOUBLE, nby1, ty1, comm, &req[nreq++]);
    MPI_Isend(p0, cnty, MPI_DOUBLE, nby0, ty1, comm, &req[nreq++]);
    MPI_Isend(p1, cnty, MPI_DOUBLE, nby1, ty0, comm, &req[nreq++]);
    MPI_Waitall(nreq, req, MPI_STATUSES_IGNORE);

    if(nby0 != MPI_PROC_NULL)
        for(int i = 0; i < L.nx; ++i)
            for(int k = 0; k < nz; ++k)
                u[L.idx(i, -1, k)] = q0[i * nz + k];
    if(nby1 != MPI_PROC_NULL)
        for(int i = 0; i < L.nx; ++i)
            for(int k = 0; k < nz; ++k)
                u[L.idx(i, L.ny, k)] = q1[i * nz + k];
}

void reefmg_core::halo(sc_level &L)
{
    halo_vec(L, L.u);
}

//  --------------------------------------------------------- coarse operators
//  Horizontal: a coarse face is two fine faces, so the coarse coefficient is
//  an eighth of their sum (half the conductance over four times the volume).
//  Vertical: a coarse face is four fine faces over four times the volume, so
//  the coefficient is their mean.  The row sum is carried across unchanged,
//  which is what keeps the free-surface Dirichlet term alive on every level.
void reefmg_core::coarsen()
{
    //  the active columns of the fine level (the solve skips the others)
    fine_activity();

    //  the device builds its own hierarchy of the whole domain
    if(devmode)
    {
        device_upload();
        return;
    }

    if(pcbits == 32)
        coarsen_t<float>();
    else
        coarsen_t<double>();

    factor_lines();

    //  the agglomerated coarse solve replaces the coarsest level only; with
    //  the hierarchy truncated it would never be reached
    if(aggon && nuse == (int)lev.size())
        gather_coarse_matrix();
}

template<class T>
void reefmg_core::coarsen_t()
{
    for(int l = 0; l + 1 < nuse; ++l)
    {
        sc_level &F = lev[l];
        sc_level &C = lev[l + 1];
        const sc_view<T> FV = coef<T>(F);
        sc_mview<T> CV = mcoef<T>(C);
        const long NC = C.size();

        //  the columns of F with an active cell (level 0: fine_activity)
        if(l > 0)
            column_activity(F);

        std::fill(CV.p, CV.p + NC, T(0));
        std::fill(CV.n, CV.n + NC, T(0));
        std::fill(CV.s, CV.s + NC, T(0));
        std::fill(CV.w, CV.w + NC, T(0));
        std::fill(CV.e, CV.e + NC, T(0));
        std::fill(CV.t, CV.t + NC, T(0));
        std::fill(CV.b, CV.b + NC, T(0));
        std::fill(C.act.begin(), C.act.end(), 0);

        for(int I = 0; I < C.nx; ++I)
            for(int J = 0; J < C.ny; ++J)
            {
                //  no active fine column under it: identity rows (as na==0 below), without reading the children
                {
                    int ihi = C.rx * I, jhi = C.ry * J;
                    for(int a = 0; a < C.rx; ++a)
                        if(C.rx * I + a < F.nx)
                            ihi = C.rx * I + a;
                    for(int b = 0; b < C.ry; ++b)
                        if(C.ry * J + b < F.ny)
                            jhi = C.ry * J + b;
                    char any = 0;
                    for(int i = C.rx * I; i <= ihi; ++i)
                        for(int j = C.ry * J; j <= jhi; ++j)
                            any |= F.colact[(long)i * F.ny + j];
                    if(!any)
                    {
                        const long qc0 = C.idx(I, J, 0);
                        for(int k = 0; k < C.nz; ++k)
                            CV.p[qc0 + k] = T(1);
                        continue;
                    }
                }
                for(int k = 0; k < C.nz; ++k)
                {
                    const long qc = C.idx(I, J, k);
                    const int rx = C.rx, ry = C.ry;

                    //  Recover the face coefficient a from the fine row
                    //     M = -a/(d*h)      d = centre distance, h = cell width
                    //  average it over the fine faces that make up the coarse face,
                    //  then rebuild with the coarse width and centre distance.  A
                    //  ragged agglomerate simply has a smaller H, and a stretched
                    //  grid a varying one; neither needs a special case.
                    double volsum = 0.0, tsum = 0.0, bsum = 0.0, xsum = 0.0, psum = 0.0;
                    double an = 0.0, as = 0.0, aw = 0.0, ae = 0.0;
                    double wn = 0.0, ws = 0.0, ww_ = 0.0, we = 0.0;
                    int na = 0, ihi = rx * I, jhi = ry * J;

                    for(int a = 0; a < rx; ++a)
                        if(rx * I + a < F.nx)
                            ihi = rx * I + a;
                    for(int b = 0; b < ry; ++b)
                        if(ry * J + b < F.ny)
                            jhi = ry * J + b;

                    for(int i = rx * I; i <= ihi; ++i)
                        for(int j = ry * J; j <= jhi; ++j)
                        {
                            const long qf = F.idx(i, j, k);
                            if(F.act[qf] == 0)
                                continue;
                            ++na;

                            const double fp = FV.p[qf], fn = FV.n[qf], fs = FV.s[qf], fw = FV.w[qf];
                            const double fe = FV.e[qf], ft = FV.t[qf], fb = FV.b[qf];

                            const double hxf = F.hx[i + 1], hyf = F.hy[j + 1];
                            const double vol = hxf * hyf;

                            volsum += vol;
                            tsum += ft * vol;
                            bsum += fb * vol;
                            xsum += (fp + fn + fs + fw + fe + ft + fb) * vol;
                            psum += fabs(fp) * vol;

                            if(i == ihi)
                            {
                                const double d = 0.5 * (hxf + F.hx[i + 2]);
                                an += (-fn * d * hxf) * hyf;
                                wn += hyf;
                            }
                            if(i == rx * I)
                            {
                                const double d = 0.5 * (hxf + F.hx[i]);
                                as += (-fs * d * hxf) * hyf;
                                ws += hyf;
                            }
                            if(j == jhi)
                            {
                                const double d = 0.5 * (hyf + F.hy[j + 2]);
                                aw += (-fw * d * hyf) * hxf;
                                ww_ += hxf;
                            }
                            if(j == ry * J)
                            {
                                const double d = 0.5 * (hyf + F.hy[j]);
                                ae += (-fe * d * hyf) * hxf;
                                we += hxf;
                            }
                        }

                    if(na == 0)
                    {
                        CV.p[qc] = T(1);
                        continue;
                    }

                    C.act[qc] = 1;

                    const double HX = C.hx[I + 1], HY = C.hy[J + 1];
                    const double DXn = 0.5 * (HX + C.hx[I + 2]), DXs = 0.5 * (HX + C.hx[I]);
                    const double DYw = 0.5 * (HY + C.hy[J + 2]), DYe = 0.5 * (HY + C.hy[J]);

                    double ct = tsum / volsum;
                    double cb = bsum / volsum;
                    double cn = (wn > 0.0) ? -(an / wn) / (DXn * HX) : 0.0;
                    double cs = (ws > 0.0) ? -(as / ws) / (DXs * HX) : 0.0;
                    double cw = (ww_ > 0.0) ? -(aw / ww_) / (DYw * HY) : 0.0;
                    double ce = (we > 0.0) ? -(ae / we) / (DYe * HY) : 0.0;

                    if(I == 0 && nbx0 == MPI_PROC_NULL)
                        cs = 0.0;
                    if(I == C.nx - 1 && nbx1 == MPI_PROC_NULL)
                        cn = 0.0;
                    if(J == 0 && nby0 == MPI_PROC_NULL)
                        ce = 0.0;
                    if(J == C.ny - 1 && nby1 == MPI_PROC_NULL)
                        cw = 0.0;
                    if(k == 0)
                        cb = 0.0;
                    if(k == C.nz - 1)
                        ct = 0.0;

                    const double excess = xsum / volsum;
                    double cp = excess - (cn + cs + cw + ce + ct + cb);

                    //  A vanishing coarse diagonal: an agglomerate whose active fine
                    //  rows have no reaction (row sum zero) and are coupled only to
                    //  each other - an island of a pure-Neumann block, e.g. a few
                    //  nearly dry cells of the semi-implicit eta system in the
                    //  wetting and drying iteration (si_eta2D) - would give the line
                    //  solver a zero pivot and the V-cycle NaN.  With couplings left
                    //  the diagonal is set to their sum (weak diagonal dominance, the
                    //  row sum of an M-matrix row that has lost its excess to
                    //  round-off); without any it gets no coarse correction (identity
                    //  row), the smoother of the finer level treats it.
                    const double off = fabs(cn) + fabs(cs) + fabs(cw) + fabs(ce) + fabs(ct) + fabs(cb);
                    if(!(cp > 1.0e-6 * psum / volsum))
                    {
                        if(off > 0.0)
                            cp = off;
                        else
                        {
                            C.act[qc] = 0;
                            CV.p[qc] = T(1);
                            continue;
                        }
                    }

                    CV.p[qc] = T(cp);
                    CV.n[qc] = T(cn);
                    CV.s[qc] = T(cs);
                    CV.w[qc] = T(cw);
                    CV.e[qc] = T(ce);
                    CV.t[qc] = T(ct);
                    CV.b[qc] = T(cb);
                }
            }
    }
}

//  colact, acol and aoff of a level from its act
void reefmg_core::column_activity(sc_level &L)
{
    const int nz = L.nz;
    L.colact.assign((long)L.nx * L.ny, 0);
    L.acol.clear();
    L.aoff.clear();

    for(int i = 0; i < L.nx; ++i)
        for(int j = 0; j < L.ny; ++j)
        {
            const long col = L.idx(i, j, 0);
            const char *a = &L.act[col];
            char any = 0;
            for(int k = 0; k < nz; ++k)
                any |= a[k];
            if(any)
            {
                L.colact[(long)i * L.ny + j] = 1;
                L.acol.push_back(i * L.ny + j);
                L.aoff.push_back(col);
            }
        }
}

//  The fine level's active columns.  The loops of the solve - residual,
//  products, the Krylov updates and reductions, restriction - run over these
//  only: the entries of the other columns are zero in every vector and stay
//  so, since nothing writes them, and they add exact zeros to every sum, so
//  skipping them leaves the iterates bit-identical.  A column that was active
//  in the last solve may carry values from it: when the set changes (wetting
//  and drying), every vector the solve reads is cleared once.
void reefmg_core::fine_activity()
{
    sc_level &F = lev[0];
    const std::vector<int> old = F.acol;
    const bool first = F.colact.empty();
    column_activity(F);

    if(!first && F.acol == old)
        return;

    for(std::vector<double> *v : {&kr, &krhat, &kp, &kv, &kt, &ky, &kz, &kd})
        std::fill(v->begin(), v->end(), 0.0);

    for(sc_level &L : lev)
        std::fill(L.r.begin(), L.r.end(), 0.0);

    //  device: the next right-hand side is written to the window in full, its fine level cleared
    devfull = true;
    devclear = true;
}

//  The column matrices are fixed for the whole solve - every sweep of every
//  V-cycle of every Krylov iteration sees the same ones - so their LU
//  factorisation is computed once here.  The smoother then needs only
//  multiplications; the two divisions per cell it used to perform on every
//  sweep were what the serial recurrence stalled on.
void reefmg_core::factor_lines()
{
    if(pcbits == 32)
        factor_lines_t<float>();
    else
        factor_lines_t<double>();
}

void reefmg_core::refactor_fine()
{
    if(devmode)
    {
        coarsen();
        return;
    }

    fine_activity();

    if(pcbits == 32)
        factor_lines_t<float>(0, 1);
    else
        factor_lines_t<double>(0, 1);
}

template<class T>
void reefmg_core::factor_lines_t(int l0, int l1)
{
    if(l1 < 0)
        l1 = nuse;

    for(int l = l0; l < l1; ++l)
    {
        sc_level &L = lev[l];
        const int nz = L.nz;
        const sc_view<T> V = coef<T>(L);
        sc_mview<T> M = mcoef<T>(L);

        column_activity(L);
        L.zcol[0].clear();
        L.zcol[1].clear();

        for(int i = 0; i < L.nx; ++i)
            for(int j = 0; j < L.ny; ++j)
            {
                const long col = L.idx(i, j, 0);

                const char any = L.colact[(long)i * L.ny + j];
                if(any)
                    L.zcol[(i + j) & 1].push_back(col);

                //  (a zero pivot - only an identity column could have one, and
                //  it carries no correction - must not turn into inf)
                double inv = double(V.p[col]) != 0.0 ? 1.0 / double(V.p[col]) : 0.0;
                double tcp = double(V.t[col]) * inv;
                M.ti[col] = T(inv);
                M.tc[col] = T(tcp);

                for(int k = 1; k < nz; ++k)
                {
                    const long q = col + k;
                    const double piv = double(V.p[q]) - double(V.b[q]) * tcp;
                    inv = piv != 0.0 ? 1.0 / piv : 0.0;
                    tcp = double(V.t[q]) * inv;
                    M.ti[q] = T(inv);
                    M.tc[q] = T(tcp);
                }
            }
    }
}

//  ------------------------------------------------------------- line solver
//  Symmetric sweep; the tridiagonal solve in k is exact, so vertical
//  stretching costs nothing.  Identity rows sit in the system harmlessly
//  as diag 1, sub and super 0.
void reefmg_core::line_gs(sc_level &L, int l, int sweeps, int dir)
{
    if(ordering == 1)
    {
        if(pcbits == 32)
            line_zebra_t<float>(L, sweeps, dir);
        else
            line_zebra_t<double>(L, sweeps, dir);
    }
    else
    {
        if(pcbits == 32)
            line_gs_t<float>(L, sweeps, dir);
        else
            line_gs_t<double>(L, sweeps, dir);
    }
}

//  Red-black line Gauss-Seidel with the column solves batched across SIMD
//  lanes.  Every red column's horizontal neighbours are black and vice versa,
//  so all columns of one colour are independent and can be solved together.
//  ZB columns are gathered into a transposed scratch block [k][lane]; the
//  tridiagonal recurrence then runs down k with all lanes in step, which is
//  what the compiler vectorises.  The block holds five arrays of nz*ZB
//  doubles and stays in L1 for any realistic number of layers.
//
//  Pre-smoothing solves red then black, post-smoothing black then red, so the
//  V-cycle keeps the same forward/backward symmetry as the lexicographic
//  sweep.  A halo exchange precedes each half-sweep so each colour sees the
//  other colour's latest values across process boundaries; colours are local,
//  so a pair of same-coloured columns across a boundary couples block-Jacobi
//  style, exactly as every interface did with the lexicographic sweep.
static const int ZB = 8;

template<class C>
void reefmg_core::line_zebra_t(sc_level &L, int sweeps, int dir)
{
    const sc_view<C> V = coef<C>(L);
    const int nz = L.nz;
    const long sx = (long)(L.ny + 2) * nz, sy = nz;

    const long ns = (long)nz * ZB;
    if((long)zr.size() < ns)
    {
        zr.resize(ns);
        zb.resize(ns);
        zti.resize(ns);
        ztc.resize(ns);
    }
    double *R = &zr[0], *Bb = &zb[0], *Ti = &zti[0], *Tc = &ztc[0];

    const double *f = &L.f[0];
    double *u = &L.u[0];

    for(int sw = 0; sw < sweeps; ++sw)
        for(int h = 0; h < 2; ++h)
        {
            const int colour = (dir == 1) ? 1 - h : h;
            const std::vector<long> &cols = L.zcol[colour];
            const long nc = cols.size();

            halo(L);

            for(long c0 = 0; c0 < nc; c0 += ZB)
            {
                //  a short final batch repeats its last column; the duplicates
                //  read identical inputs and write identical values
                long cb[ZB];
                for(int b = 0; b < ZB; ++b)
                    cb[b] = cols[std::min(c0 + b, nc - 1)];

                //  gather: right-hand side and factors, transposed to [k][lane]
                for(int b = 0; b < ZB; ++b)
                {
                    const long c = cb[b];
                    for(int k = 0; k < nz; ++k)
                    {
                        const long q = c + k;
                        R[k * ZB + b] = f[q] - V.n[q] * u[q + sx] - V.s[q] * u[q - sx] - V.w[q] * u[q + sy] - V.e[q] * u[q - sy];
                        Bb[k * ZB + b] = V.b[q];
                        Ti[k * ZB + b] = V.ti[q];
                        Tc[k * ZB + b] = V.tc[q];
                    }
                }

                //  forward and back substitution, all lanes in step
                for(int b = 0; b < ZB; ++b)
                    R[b] *= Ti[b];
                for(int k = 1; k < nz; ++k)
                {
                    double *r = R + k * ZB;
                    const double *rm = R + (k - 1) * ZB;
                    const double *bb = Bb + k * ZB, *ti = Ti + k * ZB;
                    for(int b = 0; b < ZB; ++b)
                        r[b] = (r[b] - bb[b] * rm[b]) * ti[b];
                }
                for(int k = nz - 2; k >= 0; --k)
                {
                    double *r = R + k * ZB;
                    const double *rp = R + (k + 1) * ZB;
                    const double *tc = Tc + k * ZB;
                    for(int b = 0; b < ZB; ++b)
                        r[b] -= tc[b] * rp[b];
                }

                //  scatter
                for(int b = 0; b < ZB; ++b)
                {
                    double *uc = u + cb[b];
                    for(int k = 0; k < nz; ++k)
                        uc[k] = R[k * ZB + b];
                }
            }
        }
}

//  Single layer (nz==1, the depth-averaged solvers): the column solve is a
//  division by the diagonal, so the sweep is point Gauss-Seidel.  Same
//  arithmetic as line_gs_t in the same order, hence bit-identical, but with
//  the row addressing hoisted out of the inner loop - the generic kernel
//  spends most of its time on per-column index arithmetic and three k loops
//  of length one.
template<class C>
void reefmg_core::point_gs_t(sc_level &L, int sweeps, int dir)
{
    const sc_view<C> V = coef<C>(L);
    const long sx = (long)(L.ny + 2);
    const int ny = L.ny;

    const double *Lf = &L.f[0];
    const C *Ln = V.n, *Ls = V.s, *Lw = V.w, *Le = V.e, *Ti = V.ti;
    double *Lu = &L.u[0];

    const int p0 = (dir == 1 ? 1 : 0), p1 = (dir == 0 ? 1 : 2);

    for(int sw = 0; sw < sweeps; ++sw)
        for(int pass = p0; pass < p1; ++pass)
        {
            halo(L);

            const int i0 = (pass == 0 ? 0 : L.nx - 1);
            const int i1 = (pass == 0 ? L.nx : -1);
            const int di = (pass == 0 ? 1 : -1);

            for(int i = i0; i != i1; i += di)
            {
                const long q0 = L.idx(i, 0, 0);
                const char *ca = &L.colact[(long)i * ny];

                for(int j = 0; j < ny; ++j)
                {
                    if(ca[j] == 0)
                        continue;

                    const long q = q0 + j;
                    double r = Lf[q] - Ln[q] * Lu[q + sx] - Ls[q] * Lu[q - sx] - Lw[q] * Lu[q + 1] - Le[q] * Lu[q - 1];
                    r *= Ti[q];
                    Lu[q] = r;
                }
            }
        }
}

template<class C>
void reefmg_core::line_gs_t(sc_level &L, int sweeps, int dir)
{
    if(L.nz == 1)
    {
        point_gs_t<C>(L, sweeps, dir);
        return;
    }

    const sc_view<C> V = coef<C>(L);
    const int nz = L.nz;
    std::vector<double> rhs(nz);
    double *r = &rhs[0];

    const double *Lf = &L.f[0];
    const C *Ln = V.n, *Ls = V.s, *Lw = V.w, *Le = V.e, *Lb = V.b, *Tc = V.tc, *Ti = V.ti;
    double *Lu = &L.u[0];

    const int p0 = (dir == 1 ? 1 : 0), p1 = (dir == 0 ? 1 : 2);

    for(int sw = 0; sw < sweeps; ++sw)
        for(int pass = p0; pass < p1; ++pass)
        {
            halo(L);

            const int i0 = (pass == 0 ? 0 : L.nx - 1);
            const int i1 = (pass == 0 ? L.nx : -1);
            const int di = (pass == 0 ? 1 : -1);

            for(int i = i0; i != i1; i += di)
                for(int j = 0; j < L.ny; ++j)
                {
                    if(L.colact[(long)i * L.ny + j] == 0)
                        continue;

                    const long col = L.idx(i, j, 0);
                    const double *un = Lu + L.idx(i + 1, j, 0), *us = Lu + L.idx(i - 1, j, 0);
                    const double *uw = Lu + L.idx(i, j + 1, 0), *ue = Lu + L.idx(i, j - 1, 0);

                    //  right-hand side: contiguous in k
                    for(int k = 0; k < nz; ++k)
                    {
                        const long q = col + k;
                        r[k] = Lf[q] - Ln[q] * un[k] - Ls[q] * us[k] - Lw[q] * uw[k] - Le[q] * ue[k];
                    }

                    //  forward and back substitution with the stored factorisation
                    r[0] *= Ti[col];
                    for(int k = 1; k < nz; ++k)
                        r[k] = (r[k] - Lb[col + k] * r[k - 1]) * Ti[col + k];

                    double *uc = Lu + col;
                    uc[nz - 1] = r[nz - 1];
                    for(int k = nz - 2; k >= 0; --k)
                        uc[k] = r[k] - Tc[col + k] * uc[k + 1];
                }
        }
}

//  y = A*u on one column, split so every loop is contiguous in k and free
//  of branches; the two vertical couplings are applied in their own loops.
template<class C>
static inline void column_apply(const sc_view<C> &V, int nz, const double *u, long col,
                                long cn, long cs, long cw, long ce, double *y)
{
    const C *P = V.p + col, *N = V.n + col, *S = V.s + col, *W = V.w + col, *E = V.e + col;
    const C *T = V.t + col, *B = V.b + col;
    const double *uc = u + col, *un = u + cn, *us = u + cs, *uw = u + cw, *ue = u + ce;

    for(int k = 0; k < nz; ++k)
        y[k] = P[k] * uc[k] + N[k] * un[k] + S[k] * us[k] + W[k] * uw[k] + E[k] * ue[k];

    for(int k = 0; k < nz - 1; ++k)
        y[k] += T[k] * uc[k + 1];
    for(int k = 1; k < nz; ++k)
        y[k] += B[k] * uc[k - 1];
}

//  Always double: this is what the Krylov iteration and the convergence test
//  measure.  Called on the fine level only.  In fp32 mode no double
//  coefficients exist, so the exact operator comes from the host.
void reefmg_core::residual(sc_level &L)
{
    if(pcbits == 32 || (fexact && fineop))
    {
        {
            acc_timer tm(ktime[1]);
            halo(L);
        }
        {
            acc_timer tm(ktime[0]);
            fineop->fine_apply(L, &L.u[0], &L.r[0]);
        }

        for(const long col : L.aoff)
        {
            double *r = &L.r[col];
            const double *f = &L.f[col];
            for(int k = 0; k < L.nz; ++k)
                r[k] = f[k] - r[k];
        }
        return;
    }

    acc_timer tm(ktime[0]);  // with its halo exchange
    residual_t<double>(L);
}

void reefmg_core::residual_cycle(sc_level &L)
{
    if(pcbits == 32)
        residual_t<float>(L);
    else
        residual_t<double>(L);
}

template<class C>
void reefmg_core::residual_t(sc_level &L)
{
    const sc_view<C> V = coef<C>(L);
    halo(L);

    //  single layer: same sums in the same order as column_apply
    if(L.nz == 1)
    {
        const long sx = (long)(L.ny + 2);
        const double *u = &L.u[0], *f = &L.f[0];
        double *r = &L.r[0];

        for(const long q : L.aoff)
        {
            const double y = V.p[q] * u[q] + V.n[q] * u[q + sx] + V.s[q] * u[q - sx] + V.w[q] * u[q + 1] + V.e[q] * u[q - 1];
            r[q] = f[q] - y;
        }
        return;
    }

    const long sx = (long)(L.ny + 2) * L.nz, sy = L.nz;
    for(const long col : L.aoff)
    {
        double *r = &L.r[col];
        column_apply<C>(V, L.nz, &L.u[0], col, col + sx, col - sx, col + sy, col - sy, r);
        const double *f = &L.f[col];
        for(int k = 0; k < L.nz; ++k)
            r[k] = f[k] - r[k];
    }
}

//  Residuals of inactive cells are exactly zero - identity rows with u=f=0 -
//  so the average can run over all existing children without testing
//  activity, as one contiguous, branch-free loop per coarse column.  Children
//  are summed in the same order as before and the division by 1, 2 or 4 is an
//  exact multiplication, so the result is bit-identical.
void reefmg_core::restrict_xy(sc_level &F, sc_level &C)
{
    std::fill(C.f.begin(), C.f.end(), 0.0);
    std::fill(C.u.begin(), C.u.end(), 0.0);

    const int nz = C.nz;

    //  single layer: children addressed directly, same sums in the same order
    if(nz == 1)
    {
        for(const int c : C.acol)
        {
            const int I = c / C.ny, J = c % C.ny;
            const int i0 = C.rx * I, i1 = (C.rx == 2 && i0 + 1 < F.nx) ? i0 + 1 : -1;
            const double *r0 = &F.r[F.idx(i0, 0, 0)];
            const double *r1 = (i1 >= 0) ? &F.r[F.idx(i1, 0, 0)] : 0;
            double *cf = &C.f[C.idx(I, 0, 0)];

            {
                const int j0 = C.ry * J, j1 = (C.ry == 2 && j0 + 1 < F.ny) ? j0 + 1 : -1;

                //  children in the order of the generic loop: (a,b) = (0,0),(0,1),(1,0),(1,1)
                if(r1 && j1 >= 0)
                    cf[J] = (((r0[j0] + r0[j1]) + r1[j0]) + r1[j1]) * 0.25;
                else if(r1)
                    cf[J] = (r0[j0] + r1[j0]) * 0.5;
                else if(j1 >= 0)
                    cf[J] = (r0[j0] + r0[j1]) * 0.5;
                else
                    cf[J] = r0[j0];
            }
        }
        return;
    }

    for(const int c : C.acol)
    {
        const int I = c / C.ny, J = c % C.ny;
        const double *ch[4];
        int nc = 0;
        for(int a = 0; a < C.rx; ++a)
            for(int b = 0; b < C.ry; ++b)
            {
                if(C.rx * I + a >= F.nx || C.ry * J + b >= F.ny)
                    continue;
                ch[nc++] = &F.r[F.idx(C.rx * I + a, C.ry * J + b, 0)];
            }

        double *cf = &C.f[C.idx(I, J, 0)];

        if(nc == 4)
        {
            const double *c0 = ch[0], *c1 = ch[1], *c2 = ch[2], *c3 = ch[3];
            for(int k = 0; k < nz; ++k)
                cf[k] = (((c0[k] + c1[k]) + c2[k]) + c3[k]) * 0.25;
        }
        else if(nc == 2)
        {
            const double *c0 = ch[0], *c1 = ch[1];
            for(int k = 0; k < nz; ++k)
                cf[k] = (c0[k] + c1[k]) * 0.5;
        }
        else if(nc == 1)
        {
            const double *c0 = ch[0];
            for(int k = 0; k < nz; ++k)
                cf[k] = c0[k];
        }
    }
}

//  cell-centred bilinear in the plane, identity in z
//  Only active fine cells may receive the correction, so identity rows keep
//  u=0.  Columns without any active cell are skipped whole; within a column
//  the activity mask multiplies instead of branching, which leaves active
//  cells bit-identical (x*1 is exact) and lets the loop vectorise.
void reefmg_core::prolong_xy(const sc_level &C, sc_level &F)
{
    const int nz = F.nz;

    //  single layer: the j-dependent part of the interpolation is the same
    //  for every i, so it is tabulated once; same weights, same sums
    if(nz == 1)
    {
        pj.resize(F.ny);
        pja.resize(F.ny);
        pwy.resize(F.ny);

        for(int j = 0; j < F.ny; ++j)
        {
            const int J = j / C.ry;
            int Ja = J;
            double wy = 1.0;
            if(C.ry == 2)
            {
                Ja = (j % 2 == 0) ? J - 1 : J + 1;
                wy = 0.75;
            }
            Ja = std::max(0, std::min(C.ny - 1, Ja));
            pj[j] = J;
            pja[j] = Ja;
            pwy[j] = wy;
        }

        for(int i = 0; i < F.nx; ++i)
        {
            const int I = i / C.rx;
            int Ia = I;
            double wx = 1.0;
            if(C.rx == 2)
            {
                Ia = (i % 2 == 0) ? I - 1 : I + 1;
                wx = 0.75;
            }
            Ia = std::max(0, std::min(C.nx - 1, Ia));

            const double *cI = &C.u[C.idx(I, 0, 0)];
            const double *cIa = &C.u[C.idx(Ia, 0, 0)];
            const long q0 = F.idx(i, 0, 0);
            const char *ca = &F.colact[(long)i * F.ny];

            for(int j = 0; j < F.ny; ++j)
            {
                if(ca[j] == 0)
                    continue;

                const double wy = pwy[j];
                const double w00 = wx * wy, w10 = (1.0 - wx) * wy, w01 = wx * (1.0 - wy), w11 = (1.0 - wx) * (1.0 - wy);
                const int J = pj[j], Ja = pja[j];

                F.u[q0 + j] += (w00 * cI[J] + w10 * cIa[J] + w01 * cI[Ja] + w11 * cIa[Ja]) * double(F.act[q0 + j]);
            }
        }
        return;
    }

    for(const int c : F.acol)
    {
        const int i = c / F.ny, j = c % F.ny;
        const int I = i / C.rx, J = j / C.ry;
        int Ia = I, Ja = J;
        double wx = 1.0, wy = 1.0;

        if(C.rx == 2)
        {
            Ia = (i % 2 == 0) ? I - 1 : I + 1;
            wx = 0.75;
        }
        if(C.ry == 2)
        {
            Ja = (j % 2 == 0) ? J - 1 : J + 1;
            wy = 0.75;
        }
        Ia = std::max(0, std::min(C.nx - 1, Ia));
        Ja = std::max(0, std::min(C.ny - 1, Ja));

        const double w00 = wx * wy, w10 = (1.0 - wx) * wy, w01 = wx * (1.0 - wy), w11 = (1.0 - wx) * (1.0 - wy);

        const double *c00 = &C.u[C.idx(I, J, 0)], *c10 = &C.u[C.idx(Ia, J, 0)];
        const double *c01 = &C.u[C.idx(I, Ja, 0)], *c11 = &C.u[C.idx(Ia, Ja, 0)];
        const long col = F.idx(i, j, 0);
        double *fu = &F.u[col];
        const char *fa = &F.act[col];

        for(int k = 0; k < nz; ++k)
            fu[k] += (w00 * c00[k] + w10 * c10[k] + w01 * c01[k] + w11 * c11[k]) * double(fa[k]);
    }
}

void reefmg_core::vcycle(int l, int pre, int post)
{
    //  a host calling the cycle directly (reefmg2D::vcycle): the device has
    //  no CPU coarse levels to run it on, so defect correction through it
    if(devmode && l == 0)
    {
        device_vcycle0(pre, post);
        return;
    }

    sc_level &L = lev[l];

    if(l == nuse - 1)
    {
        if(aggon && nuse == (int)lev.size())
            coarse_solve_agg();
        else
            line_gs(L, l, coarse_sweeps, 2);
        return;
    }

    //  Alternating forward/backward costs one pass per smoothing step instead
    //  of two, and on a grid-aligned anisotropy it smooths just as well.
    const int dpre = (sweepstyle == 1) ? 2 : 0;
    const int dpost = (sweepstyle == 1) ? 2 : 1;

    line_gs(L, l, pre, dpre);
    residual_cycle(L);
    restrict_xy(L, lev[l + 1]);
    vcycle(l + 1, pre, post);
    prolong_xy(lev[l + 1], L);
    line_gs(L, l, post, dpost);
}

//  Inactive entries are zero in every vector this is called with - identity
//  rows carry f=0 and u=0, and the Krylov updates preserve that - so the
//  activity test the loop used to make per cell is unnecessary.  Four partial
//  sums break the single dependency chain of one running total.
double reefmg_core::dot(const sc_level &L, const std::vector<double> &a,
                        const std::vector<double> &b) const
{
    const int nz = L.nz;
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;

    for(const long col : L.aoff)
        acc4(&a[col], &b[col], nz, s0, s1, s2, s3);

    double s = (s0 + s1) + (s2 + s3), g = 0.0;
    kreduce(&s, &g, 1);
    return g;
}

//  MPI_Allreduce (sum) of the outer iteration, timed (krylov_times())
void reefmg_core::kreduce(double *loc, double *g, int n) const
{
    acc_timer tm(ktime[2]);
    MPI_Allreduce(loc, g, n, MPI_DOUBLE, MPI_SUM, comm);
}

//  x is exchanged in place.  The previous version swapped L.u out and
//  assigned x into it, which allocated, copied and freed a full-size vector
//  on every product - and for large vectors the allocation goes through mmap,
//  so every call also page-faulted the buffer in from scratch.
void reefmg_core::apply(sc_level &L, int l, std::vector<double> &x,
                        std::vector<double> &y)
{
    {
        acc_timer tm(ktime[1]);
        halo_vec(L, x);
    }

    acc_timer tm(ktime[0]);

    if(pcbits == 32 || (fexact && fineop))
    {
        fineop->fine_apply(L, &x[0], &y[0]);
        return;
    }

    const sc_view<double> V64 = coef<double>(L);
    const long sx = (long)(L.ny + 2) * L.nz, sy = L.nz;

    for(const long col : L.aoff)
        column_apply<double>(V64, L.nz, &x[0], col, col + sx, col - sx, col + sy, col - sy, &y[col]);
}

//  Buffers are swapped rather than copied: rhs becomes the fine-level
//  right-hand side and x the fine-level solution for the duration of the
//  cycle, then both are handed back.  The cycle does not modify the fine f.
void reefmg_core::precondition(std::vector<double> &rhs,
                               std::vector<double> &x, int pre, int post)
{
    //  wall time of the preconditioner (precondition_time())
    acc_timer timer(pctime);
    ++pccount;

    if(devmode)
    {
        device_precondition(rhs, x, pre, post);
        return;
    }

    sc_level &F = lev[0];
    F.f.swap(rhs);
    F.u.swap(x);
    std::fill(F.u.begin(), F.u.end(), 0.0);
    vcycle(0, pre, post);
    F.u.swap(x);
    F.f.swap(rhs);
}

//  One stationary V-cycle step on the fine level, F.r holding the residual
//  of the current iterate.  In fp64 mode the cycle works on u directly.  In
//  fp32 mode, or when the host operator is not the 7-point one held here,
//  the cycle's own fine-level residual would use the stored approximation,
//  and cycling on u would converge to that operator's solution - about
//  1e-5 relative to the exact one in fp32.  Defect correction instead: the
//  cycle approximates A^-1 r for the exact residual r, and u += that.
void reefmg_core::cycle_step(int pre, int post)
{
    sc_level &F = lev[0];

    if(pcbits == 64 && !(fexact && fineop) && !devmode)
    {
        acc_timer tm(ktime[3]);
        vcycle(0, pre, post);
        return;
    }

    kp = F.r;
    precondition(kp, kz, pre, post);

    for(const long col : F.aoff)
    {
        double *uc = &F.u[col];
        const double *zc = &kz[col];
        for(int k = 0; k < F.nz; ++k)
            uc[k] += zc[k];
    }
}

int reefmg_core::solve_vcycle(double tol, int maxiter, double &relres, int pre, int post)
{
    sc_level &F = lev[0];
    const long N = F.size();
    for(long q = 0; q < N; ++q)
        if(F.act[q] == 0)
        {
            F.u[q] = 0.0;
            F.f[q] = 0.0;
        }

    const double bn = sqrt(dot(F, F.f, F.f));
    if(bn == 0.0)
    {
        relres = 0.0;
        return 0;
    }

    int it = 0;
    residual(F);
    double rn = sqrt(dot(F, F.r, F.r));
    if(tol < 0.0)
        tol = -tol * rn / bn;

    while(rn / bn > tol && it < maxiter)
    {
        cycle_step(pre, post);
        ++it;
        residual(F);
        rn = sqrt(dot(F, F.r, F.r));
    }
    relres = rn / bn;
    return it;
}

//  BiCGStab, V-cycle preconditioned.  The FNPF matrix is not symmetric, so a
//  Krylov wrapper is the safe default even though the cycle alone usually
//  converges.
//  BiCGStab, right-preconditioned by one V-cycle.  Vector updates and the
//  reductions that read their results share one pass over memory, and paired
//  reductions share one MPI_Allreduce: five passes and four reductions per
//  iteration instead of nine and six, and the next iteration's (rhat,r)
//  comes out of the final update for free.  Every column accumulates through
//  acc4() exactly as dot() does, so the iterates are bit-identical to the
//  unfused version.  The fused loops touch interior cells only; the Krylov
//  vectors' halo entries are never read.
int reefmg_core::solve(double tol, int maxiter, double &relres, int pre, int post)
{
    //  N 28: the whole iteration on the device, for a 7-point host operator
    if(devmode && devdf() && !dfbad && pcbits == 32 && fineop && !fexact)
        return device_solve(tol, maxiter, relres, pre, post);

    sc_level &F = lev[0];
    const long N = F.size();
    const int nz = F.nz;

    for(long q = 0; q < N; ++q)
        if(F.act[q] == 0)
        {
            F.u[q] = 0.0;
            F.f[q] = 0.0;
        }

    const double bn = sqrt(dot(F, F.f, F.f));
    if(bn == 0.0)
    {
        relres = 0.0;
        std::fill(F.u.begin(), F.u.end(), 0.0);
        return 0;
    }

    residual(F);
    kr = F.r;
    krhat = kr;

    double rho = 1.0, alpha = 1.0, omega = 1.0;
    std::fill(kv.begin(), kv.end(), 0.0);
    std::fill(kp.begin(), kp.end(), 0.0);

    //  rhat is a copy of r, so the first (rhat,r) is |r|^2
    const double rn2 = dot(F, kr, kr);
    double rn = sqrt(rn2), rho1 = rn2;
    int it = 0;

    //  tol < 0: the residual is reduced by -tol relative to the initial one
    //  (the warm-started corrector solves of the FNPF theta-Robin step)
    if(tol < 0.0)
        tol = -tol * rn / bn;

    while(rn / bn > tol && it < maxiter)
    {
        if(fabs(rho1) < 1.0e-300)
            break;

        if(it == 0)
            kp = kr;
        else
        {
            const double beta = (rho1 / rho) * (alpha / omega);
            for(const long col : F.aoff)
                for(int k = 0; k < nz; ++k)
                    kp[col + k] = kr[col + k] + beta * (kp[col + k] - omega * kv[col + k]);
        }
        rho = rho1;

        precondition(kp, ky, pre, post);
        apply(F, 0, ky, kv);

        const double den = dot(F, krhat, kv);
        if(fabs(den) < 1.0e-300)
            break;
        alpha = rho / den;

        //  s = r - alpha v, with |s|^2 in the same pass.
        //
        //  s occupies kr.  r is dead the moment s is formed and is not read
        //  again until r = s - omega t at the foot of the iteration, which is
        //  elementwise at the same index, so both updates run in place and the
        //  arithmetic is unchanged.  That is one fine-level vector - eight
        //  bytes a cell - saved out of the BiCGStab work space.
        double sn;
        {
            double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
            for(const long col : F.aoff)
            {
                double *sc = &kr[col];
                const double *vc = &kv[col];
                for(int k = 0; k < nz; ++k)
                    sc[k] -= alpha * vc[k];
                acc4(sc, sc, nz, s0, s1, s2, s3);
            }
            double loc = (s0 + s1) + (s2 + s3), g = 0.0;
            kreduce(&loc, &g, 1);
            sn = sqrt(g);
        }

        //  standard half-step exit: if s is already small enough the second
        //  preconditioner application of this iteration is not needed
        if(sn / bn <= tol)
        {
            for(const long col : F.aoff)
            {
                double *uc = &F.u[col];
                const double *yc = &ky[col];
                for(int k = 0; k < nz; ++k)
                    uc[k] += alpha * yc[k];
            }
            rn = sn;
            ++it;
            break;
        }

        precondition(kr, kz, pre, post);
        apply(F, 0, kz, kt);

        //  (t,t) and (t,s): one pass, one reduction
        {
            double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, b0 = 0.0, b1 = 0.0, b2 = 0.0, b3 = 0.0;
            for(const long col : F.aoff)
            {
                const double *tc = &kt[col], *sc = &kr[col];
                acc4(tc, tc, nz, a0, a1, a2, a3);
                acc4(tc, sc, nz, b0, b1, b2, b3);
            }
            double loc[2] = {(a0 + a1) + (a2 + a3), (b0 + b1) + (b2 + b3)}, g[2] = {0.0, 0.0};
            kreduce(loc, g, 2);
            omega = (g[0] > 0.0) ? g[1] / g[0] : 0.0;
        }

        //  x += alpha y + omega z;  r = s - omega t;  |r|^2 and the next
        //  (rhat,r) in the same pass, one reduction
        {
            double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, b0 = 0.0, b1 = 0.0, b2 = 0.0, b3 = 0.0;
            for(const long col : F.aoff)
            {
                double *uc = &F.u[col], *rc = &kr[col];
                const double *yc = &ky[col], *zc = &kz[col], *tc = &kt[col];
                const double *hc = &krhat[col];
                for(int k = 0; k < nz; ++k)
                {
                    uc[k] += alpha * yc[k] + omega * zc[k];
                    rc[k] -= omega * tc[k];
                }
                acc4(rc, rc, nz, a0, a1, a2, a3);
                acc4(hc, rc, nz, b0, b1, b2, b3);
            }
            double loc[2] = {(a0 + a1) + (a2 + a3), (b0 + b1) + (b2 + b3)}, g[2] = {0.0, 0.0};
            kreduce(loc, g, 2);
            rn = sqrt(g[0]);
            rho1 = g[1];
        }

        ++it;

        if(fabs(omega) < 1.0e-300)
            break;
    }

    relres = rn / bn;
    return it;
}

//  V-cycles first, Krylov only if they misbehave.  A stalling cycle means the
//  coarse operator has lost too much of the fine one - steep bathymetry or a
//  strongly one-sided boundary row - and BiCGStab recovers it from wherever
//  the cycles left off.
int reefmg_core::solve_auto(double tol, int maxiter, double &relres,
                            int pre, int post, int mode)
{
    //  N 16 2, 4: GCR around the device's Krylov solve, in every mode
    if(devmode && devkry)
        return solve_gcr(tol, maxiter, relres);

    //  the V-cycle alone only knows the 7-point part of a host operator
    if(mode == 1 || (fexact && fineop))
        return solve(tol, maxiter, relres, pre, post);

    sc_level &F = lev[0];
    const long N = F.size();
    for(long q = 0; q < N; ++q)
        if(F.act[q] == 0)
        {
            F.u[q] = 0.0;
            F.f[q] = 0.0;
        }

    const double bn = sqrt(dot(F, F.f, F.f));
    if(bn == 0.0)
    {
        relres = 0.0;
        std::fill(F.u.begin(), F.u.end(), 0.0);
        return 0;
    }

    residual(F);
    double rn = sqrt(dot(F, F.r, F.r)), prev = rn;
    int it = 0, bad = 0;
    if(tol < 0.0)
        tol = -tol * rn / bn;

    while(rn / bn > tol && it < maxiter)
    {
        cycle_step(pre, post);
        ++it;
        residual(F);
        prev = rn;
        rn = sqrt(dot(F, F.r, F.r));

        if(rn > 0.6 * prev)
            ++bad;
        else
            bad = 0;

        if(mode == 2 && bad >= 2)
        {
            ++nfallback;
            double rr;
            const int extra = solve(tol, maxiter - it, rr, pre, post);
            relres = rr;
            return it + extra;
        }
    }

    relres = rn / bn;
    return it;
}

//  N 16 2, 4: GCR in double with the exact operator, preconditioned by a
//  Krylov solve on the device (device_precondition with kryon).  The
//  device solve varies from one application to the next, so the outer
//  method must be flexible: GCR keeps the preconditioned directions z_i and
//  their images c_i = A z_i, makes every new c orthogonal to the earlier
//  ones (one reduction) and minimises the residual over them.  One device
//  solve and one product with the exact operator per iteration; three
//  directions, then a restart (the BiCGStab vectors hold them).  The device
//  solve reduces the residual by its tolerance (1e-3) or more - usually
//  1e-4 to 1e-5, the limit of single precision - so N 44 1e-8 takes about
//  two iterations.
int reefmg_core::solve_gcr(double tol, int maxiter, double &relres)
{
    sc_level &F = lev[0];
    const long N = F.size();
    const int nz = F.nz;

    for(long q = 0; q < N; ++q)
        if(F.act[q] == 0)
        {
            F.u[q] = 0.0;
            F.f[q] = 0.0;
        }

    const double bn = sqrt(dot(F, F.f, F.f));
    if(bn == 0.0)
    {
        relres = 0.0;
        std::fill(F.u.begin(), F.u.end(), 0.0);
        return 0;
    }

    residual(F);
    kr = F.r;
    double rn = sqrt(dot(F, kr, kr));
    if(tol < 0.0)
        tol = -tol * rn / bn;

    const int M = 3;
    std::vector<double> *Z[M] = {&kp, &ky, &kz}, *C[M] = {&kt, &kv, &krhat};
    double cc[M] = {0.0, 0.0, 0.0};

    int it = 0, k = 0;
    kryon = true;

    while(rn / bn > tol && it < maxiter)
    {
        if(k == M)
            k = 0;  // restart: the directions are dropped
        std::vector<double> &z = *Z[k], &c = *C[k];

        precondition(kr, z, 1, 1);
        apply(F, 0, z, c);

        //  c -= sum beta_i c_i, z -= sum beta_i z_i, beta_i = (c,c_i)/(c_i,c_i)
        if(k > 0)
        {
            double loc[M] = {0.0, 0.0, 0.0}, g[M] = {0.0, 0.0, 0.0};
            for(const long col : F.aoff)
            {
                const double *cq = &c[col];
                for(int m = 0; m < k; ++m)
                {
                    const double *cm = &(*C[m])[col];
                    double a = 0.0;
                    for(int kk = 0; kk < nz; ++kk)
                        a += cq[kk] * cm[kk];
                    loc[m] += a;
                }
            }
            kreduce(loc, g, k);
            double beta[M] = {0.0, 0.0, 0.0};
            for(int m = 0; m < k; ++m)
                beta[m] = (cc[m] > 0.0) ? g[m] / cc[m] : 0.0;

            for(const long col : F.aoff)
            {
                double *cq = &c[col], *zq = &z[col];
                for(int m = 0; m < k; ++m)
                {
                    const double *cm = &(*C[m])[col], *zm = &(*Z[m])[col];
                    const double b = beta[m];
                    for(int kk = 0; kk < nz; ++kk)
                    {
                        cq[kk] -= b * cm[kk];
                        zq[kk] -= b * zm[kk];
                    }
                }
            }
        }

        //  (c,c) and (r,c): one pass, one reduction
        double g2[2] = {0.0, 0.0};
        {
            double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, b0 = 0.0, b1 = 0.0, b2 = 0.0, b3 = 0.0;
            for(const long col : F.aoff)
            {
                acc4(&c[col], &c[col], nz, a0, a1, a2, a3);
                acc4(&kr[col], &c[col], nz, b0, b1, b2, b3);
            }
            double loc[2] = {(a0 + a1) + (a2 + a3), (b0 + b1) + (b2 + b3)};
            kreduce(loc, g2, 2);
        }
        if(!(g2[0] > 0.0))
            break;
        cc[k] = g2[0];
        const double alpha = g2[1] / g2[0];

        //  u += alpha z, r -= alpha c, |r|^2 in the same pass
        {
            double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
            for(const long col : F.aoff)
            {
                double *uc = &F.u[col], *rc = &kr[col];
                const double *zc = &z[col], *cq = &c[col];
                for(int kk = 0; kk < nz; ++kk)
                {
                    uc[kk] += alpha * zc[kk];
                    rc[kk] -= alpha * cq[kk];
                }
                acc4(rc, rc, nz, a0, a1, a2, a3);
            }
            double loc = (a0 + a1) + (a2 + a3), g = 0.0;
            kreduce(&loc, &g, 1);
            rn = sqrt(g);
        }

        ++k;
        ++it;
    }

    kryon = false;
    relres = rn / bn;
    return it;
}

long reefmg_core::memory_bytes() const
{
    long s = 0;
    for(size_t l = 0; l < lev.size(); ++l)
    {
        const sc_level &L = lev[l];
        s += long(L.p.capacity() + L.n.capacity() + L.s.capacity() + L.w.capacity() + L.e.capacity() + L.t.capacity() + L.b.capacity() + L.tc.capacity() + L.ti.capacity()) * sizeof(double);
        s += long(L.pf.capacity() + L.nf.capacity() + L.sf.capacity() + L.wf.capacity() + L.ef.capacity() + L.tf.capacity() + L.bf.capacity() + L.tcf.capacity() + L.tif.capacity()) * sizeof(float);
        s += long(L.u.capacity() + L.f.capacity() + L.r.capacity() + L.hx.capacity() + L.hy.capacity()) * sizeof(double);
        s += long(L.act.capacity() + L.colact.capacity());
    }
    s += long(kr.capacity() + krhat.capacity() + kp.capacity() + kv.capacity() + kt.capacity() + ky.capacity() + kz.capacity() + sbuf.capacity() + rbuf.capacity()) * sizeof(double);
    s += long(agg_send.capacity() + agg_recv.capacity()) * sizeof(double);
    if(agg)
        s += agg->memory_bytes();
    if(dev)
        s += dev->memory_bytes();
    if(devmode && myrank == 0)
        s += rmg_layout(devgx, devgy, lev[0].nz, devhalf(), devkry, devmf, devdf()).bytes;  // the shared fine level
    s += long(kd.capacity()) * sizeof(double);
    return s;
}

//  ================================================ coarse-grid agglomeration
//
//  Telescoping.  The coarsest level of the distributed hierarchy has a few
//  columns per rank, so the global coarsest grid grows with the number of
//  ranks.  Gathering all of it onto every rank (as before patch REEFMG/0020)
//  makes each coarse solve cost O(ranks) on every rank: on 124 ranks with a
//  1.84 M-cell CFD grid the gathered problem was 146 k cells, ten times a
//  rank's own grid, and the step took 4.6 times as long as without it.
//
//  Here the ranks are taken in groups of neighbours.  Each group's coarsest
//  blocks are gathered onto its leader, the leaders form a Cartesian grid of
//  their own, and a reefmg on that grid - whose fine level is the gathered
//  blocks - coarsens further and telescopes again, until one rank is left,
//  which coarsens to the end.  Per V-cycle the coarse solve is: the group
//  sends its right-hand sides to the leader, the next stage cycles once,
//  the leader sends the blocks of the answer back.  Messages stay within a
//  group, every rank holds at most a group's worth of the coarse grid, and
//  the work on the critical path is a few small levels per stage, log4 of
//  the ranks stages.
//
//  When the whole decomposition is one group (fewer than 4 ranks in both
//  directions, up to 3 x 3, or up to 7 ranks in a row), the leader holds
//  exactly the problem every rank used to hold, solves it with the same
//  serial hierarchy and the same cycles, and hands the blocks back: the
//  result is bitwise that of before.

namespace {
//  message tags of the group exchanges, on the communicator of the stage
//  (the halo tags are 701-704, 1000+ and 5000+ per level)
const int TAG_AGG_W = 9001;  // cell widths, setup
const int TAG_AGG_A = 9002;  // coarse matrix, once per solve
const int TAG_AGG_F = 9003;  // right-hand side, per V-cycle
const int TAG_AGG_U = 9004;  // answer, per V-cycle

//  coefficients and activity of every interior cell, 8 values per cell,
//  in (i,j,k) order with k innermost
template<class T>
void pack8(const sc_level &C, double *out)
{
    const sc_view<T> V = coef<T>(C);
    long m = 0;
    for(int i = 0; i < C.nx; ++i)
        for(int j = 0; j < C.ny; ++j)
            for(int k = 0; k < C.nz; ++k)
            {
                const long q = C.idx(i, j, k);
                out[m++] = V.p[q];
                out[m++] = V.n[q];
                out[m++] = V.s[q];
                out[m++] = V.w[q];
                out[m++] = V.e[q];
                out[m++] = V.t[q];
                out[m++] = V.b[q];
                out[m++] = double(C.act[q]);
            }
}

//  Groups of about four neighbouring ranks: 2 x 2, or 4 in a row when
//  only one direction is split; ngx x ngy groups, the last one in a
//  direction taking the remainder.
inline void agg_groups(int npx, int npy, int &gx, int &gy, int &ngx, int &ngy)
{
    gx = 1;
    gy = 1;
    if(npx > 1 && npy > 1)
    {
        gx = 2;
        gy = 2;
    }
    else if(npx > 1)
        gx = std::min(npx, 4);
    else
        gy = std::min(npy, 4);
    ngx = std::max(1, npx / gx);
    ngy = std::max(1, npy / gy);
}

//  group of position c among n ranks in groups of g: the last group takes
//  the remainder, so no group is smaller than g (n >= g)
inline int agg_group(int c, int g, int ng) { return std::min(c / g, ng - 1); }
}  // namespace

std::string reefmg_core::agglomeration_info() const
{
    if(!aggon)
        return std::string();
    return agg_chain + " ranks, at most " + std::to_string(agg_maxblock) + " coarse cells on one rank";
}

void reefmg_core::release_agglomeration()
{
    delete agg;
    agg = 0;
    aggon = false;
    agg_cells = agg_maxblock = 0;
    agg_chain.clear();
    agg_leader = myrank;
    agg_mem.clear();
    agg_ox.clear();
    agg_oy.clear();
    agg_nx.clear();
    agg_ny.clear();
    agg_disp.clear();
    agg_send.clear();
    agg_recv.clear();
}

//  Lay out the groups and build the next stage on the leaders.  The rank
//  order is whatever the Cartesian communicator chose, so ranks and positions
//  are mapped through it; every rank sharing an x position shares its block
//  width (and likewise in y), so the layout follows from the block sizes.
//  Collective on comm; every rank comes out with the same aggon.
void reefmg_core::setup_agglomeration(int npx, int npy)
{
    sc_level &C = lev.back();
    const int nz = C.nz;

    int me[2] = {C.nx, C.ny};
    std::vector<int> all(2 * nprocs, 0);
    MPI_Allgather(me, 2, MPI_INT, &all[0], 2, MPI_INT, comm);

    //  rank -> position, and position (cy*npx+cx) -> rank
    std::vector<int> rcx(nprocs), rcy(nprocs), at(npx * npy);
    {
        int nd = 0;
        MPI_Cartdim_get(comm, &nd);

        for(int r = 0; r < nprocs; ++r)
        {
            int crd[3] = {0, 0, 0};
            MPI_Cart_coords(comm, r, nd, crd);
            rcx[r] = crd[0];
            rcy[r] = nd > 1 ? crd[1] : 0;
            at[rcy[r] * npx + rcx[r]] = r;
        }
    }

    std::vector<int> wx(npx), wy(npy), ox(npx + 1, 0), oy(npy + 1, 0);
    for(int c = 0; c < npx; ++c)
        wx[c] = all[2 * at[c] + 0];  // rank (cx=c, cy=0)
    for(int c = 0; c < npy; ++c)
        wy[c] = all[2 * at[c * npx] + 1];  // rank (cx=0, cy=c)
    for(int c = 0; c < npx; ++c)
        ox[c + 1] = ox[c] + wx[c];
    for(int c = 0; c < npy; ++c)
        oy[c + 1] = oy[c] + wy[c];

    //  defensive, decided alike on every rank: the fine-level decomposition
    //  check guarantees that the blocks line up
    for(int r = 0; r < nprocs; ++r)
        if(all[2 * r] != wx[rcx[r]] || all[2 * r + 1] != wy[rcy[r]])
            return;

    agg_cells = (long)ox[npx] * oy[npy] * nz;

    //  groups of about four neighbours (agg_groups)
    int gx, gy, ngx, ngy;
    agg_groups(npx, npy, gx, gy, ngx, ngy);

    const int mgx = agg_group(rcx[myrank], gx, ngx), mgy = agg_group(rcy[myrank], gy, ngy);
    const int sx = mgx * gx, ex = (mgx == ngx - 1) ? npx : sx + gx;  // the group's columns [sx,ex)
    const int sy = mgy * gy, ey = (mgy == ngy - 1) ? npy : sy + gy;  // and rows [sy,ey)

    agg_leader = at[sy * npx + sx];
    const bool lead = (agg_leader == myrank);

    //  the leader's gathered block: the members, their place in it, and the
    //  cell widths with the ghost cells of the group's edge
    const int GX = ox[ex] - ox[sx], GY = oy[ey] - oy[sy];
    std::vector<double> gxw, gyw;

    if(lead)
    {
        long d = 0;
        agg_mem.clear();
        agg_ox.clear();
        agg_oy.clear();
        agg_nx.clear();
        agg_ny.clear();
        agg_disp.clear();
        for(int cx = sx; cx < ex; ++cx)
            for(int cy = sy; cy < ey; ++cy)
            {
                const int r = at[cy * npx + cx];
                agg_mem.push_back(r);
                agg_ox.push_back(ox[cx] - ox[sx]);
                agg_oy.push_back(oy[cy] - oy[sy]);
                agg_nx.push_back(wx[cx]);
                agg_ny.push_back(wy[cy]);
                agg_disp.push_back((int)d);
                d += (long)wx[cx] * wy[cy] * nz;
            }
        //  itself first
        for(size_t m = 1; m < agg_mem.size(); ++m)
            if(agg_mem[m] == myrank)
            {
                std::swap(agg_mem[0], agg_mem[m]);
                std::swap(agg_ox[0], agg_ox[m]);
                std::swap(agg_oy[0], agg_oy[m]);
                std::swap(agg_nx[0], agg_nx[m]);
                std::swap(agg_ny[0], agg_ny[m]);
            }
        //  receive offsets follow the order of agg_mem
        d = 0;
        for(size_t m = 0; m < agg_mem.size(); ++m)
        {
            agg_disp[m] = (int)d;
            d += (long)agg_nx[m] * agg_ny[m] * nz;
        }

        agg_recv.assign(d * 8, 0.0);

        //  widths: every member sends its hx and hy with their ghost entries
        gxw.assign(GX + 2, 1.0);
        gyw.assign(GY + 2, 1.0);
        const int nm = (int)agg_mem.size();
        std::vector<std::vector<double>> wbuf(nm);
        std::vector<MPI_Request> req;
        req.reserve(nm);
        for(int m = 1; m < nm; ++m)
        {
            wbuf[m].assign(agg_nx[m] + agg_ny[m] + 4, 0.0);
            req.push_back(MPI_Request());
            MPI_Irecv(&wbuf[m][0], agg_nx[m] + agg_ny[m] + 4, MPI_DOUBLE, agg_mem[m], TAG_AGG_W, comm, &req.back());
        }
        if(!req.empty())
            MPI_Waitall((int)req.size(), &req[0], MPI_STATUSES_IGNORE);

        wbuf[0].assign(C.nx + C.ny + 4, 0.0);
        for(int i = 0; i < C.nx + 2; ++i)
            wbuf[0][i] = C.hx[i];
        for(int j = 0; j < C.ny + 2; ++j)
            wbuf[0][C.nx + 2 + j] = C.hy[j];

        for(int m = 0; m < nm; ++m)
        {
            const double *hx = &wbuf[m][0], *hy = &wbuf[m][agg_nx[m] + 2];
            if(agg_oy[m] == 0)  // a member of the first row: the x widths
            {
                for(int i = 0; i < agg_nx[m]; ++i)
                    gxw[1 + agg_ox[m] + i] = hx[1 + i];
                if(agg_ox[m] == 0)
                    gxw[0] = hx[0];
                if(agg_ox[m] + agg_nx[m] == GX)
                    gxw[GX + 1] = hx[agg_nx[m] + 1];
            }
            if(agg_ox[m] == 0)  // a member of the first column: the y widths
            {
                for(int j = 0; j < agg_ny[m]; ++j)
                    gyw[1 + agg_oy[m] + j] = hy[1 + j];
                if(agg_oy[m] == 0)
                    gyw[0] = hy[0];
                if(agg_oy[m] + agg_ny[m] == GY)
                    gyw[GY + 1] = hy[agg_ny[m] + 1];
            }
        }
    }
    else
    {
        std::vector<double> w(C.nx + C.ny + 4, 0.0);
        for(int i = 0; i < C.nx + 2; ++i)
            w[i] = C.hx[i];
        for(int j = 0; j < C.ny + 2; ++j)
            w[C.nx + 2 + j] = C.hy[j];
        MPI_Request q;
        MPI_Isend(&w[0], C.nx + C.ny + 4, MPI_DOUBLE, agg_leader, TAG_AGG_W, comm, &q);
        MPI_Waitall(1, &q, MPI_STATUSES_IGNORE);
    }

    agg_send.assign((long)C.nx * C.ny * nz * 8, 0.0);
    if(!lead)
        agg_recv.assign((long)C.nx * C.ny * nz, 0.0);

    //  The leaders as a Cartesian grid of their own, in the order of
    //  MPI_Cart_create (x major), so that a leader's rank there matches its
    //  group's position.  One group: the leader alone, on MPI_COMM_SELF.
    MPI_Comm lsplit = MPI_COMM_NULL, lcart = MPI_COMM_NULL;
    const bool alone = (ngx * ngy == 1);
    if(!alone)
    {
        MPI_Comm_split(comm, lead ? 0 : MPI_UNDEFINED, mgx * ngy + mgy, &lsplit);
        if(lead)
        {
            int dims[2] = {ngx, ngy}, per[2] = {0, 0};
            MPI_Cart_create(lsplit, 2, dims, per, 0, &lcart);
        }
    }

    //  The next stage, the same solver as the old serial sub-hierarchy:
    //  double precision, lexicographic smoothing, the coarse sweeps of this
    //  one - and agglomeration on, so that it telescopes again.
    int ok = 1;
    if(lead)
    {
        agg = new reefmg_core();
        agg->set_precision(64);
        agg->set_coarse_sweeps(coarse_sweeps);
        agg->set_agglomeration(alone ? 0 : 1);

        if(!agg->setup(alone ? MPI_COMM_SELF : lcart, GX, GY, nz, ox[npx], oy[npy], 0, &gxw[0], &gyw[0]))
        {
            delete agg;
            agg = 0;
            ok = 0;
        }
    }

    if(lcart != MPI_COMM_NULL)
        MPI_Comm_free(&lcart);
    if(lsplit != MPI_COMM_NULL)
        MPI_Comm_free(&lsplit);

    int gok = 0;
    MPI_Allreduce(&ok, &gok, 1, MPI_INT, MPI_MIN, comm);
    if(!gok)
    {
        release_agglomeration();
        return;
    }
    aggon = true;

    //  Sweeps per level in the next stage's cycle: 1 when it is the serial
    //  hierarchy on one rank, which smooths the whole coarse grid in one
    //  lexicographic order (as before patch REEFMG/0020, bitwise); 2 when it
    //  is spread over several leaders, whose sweeps couple across the blocks
    //  only through the halo.  CFD pressure, 1.84 M cells on 31 x 4 ranks:
    //  21 BiCGStab iterations with 1, 16 with 2 (19 with the whole coarse
    //  grid on every rank, 40 without agglomeration).
    agg_sweeps = alone ? 1 : 2;

    //  for the log, alike on every rank: the largest block gathered on one
    //  rank in this or a later stage, and the ranks of the stages, which
    //  follow from the process grid alone
    long blk = lead ? (long)GX * GY * nz : 0, mblk = 0;
    if(lead && agg->agglomerated())
        blk = std::max(blk, agg->agg_maxblock);
    MPI_Allreduce(&blk, &mblk, 1, MPI_LONG, MPI_MAX, comm);
    agg_maxblock = mblk;
    agg_chain = std::to_string(nprocs);
    for(int a = ngx, b = ngy;;)
    {
        agg_chain += " -> " + std::to_string(a * b);
        if(a * b == 1)
            break;
        int ga, gb;
        agg_groups(a, b, ga, gb, a, b);
    }
}

//  Once per solve, after the distributed hierarchy has been rebuilt: the
//  group's coarsest operators go to the leader, which builds the next stage
//  (and with it the stages after it).  Couplings across former rank
//  boundaries become ordinary interior couplings; couplings out of the
//  global domain are already zero.
void reefmg_core::gather_coarse_matrix()
{
    sc_level &C = lev.back();
    const int nz = C.nz;

    if(pcbits == 32)
        pack8<float>(C, &agg_send[0]);
    else
        pack8<double>(C, &agg_send[0]);

    if(!agg)
    {
        MPI_Request q;
        MPI_Isend(&agg_send[0], C.nx * C.ny * nz * 8, MPI_DOUBLE, agg_leader, TAG_AGG_A, comm, &q);
        MPI_Waitall(1, &q, MPI_STATUSES_IGNORE);
        return;
    }

    const int nm = (int)agg_mem.size();
    std::vector<MPI_Request> req(nm > 1 ? nm - 1 : 1);
    for(int m = 1; m < nm; ++m)
        MPI_Irecv(&agg_recv[(long)agg_disp[m] * 8], agg_nx[m] * agg_ny[m] * nz * 8, MPI_DOUBLE,
                  agg_mem[m], TAG_AGG_A, comm, &req[m - 1]);
    std::copy(agg_send.begin(), agg_send.end(), agg_recv.begin() + (long)agg_disp[0] * 8);
    if(nm > 1)
        MPI_Waitall(nm - 1, &req[0], MPI_STATUSES_IGNORE);

    sc_level &G = agg->fine();
    std::fill(G.act.begin(), G.act.end(), 0);

    for(int m = 0; m < nm; ++m)
    {
        const double *in = &agg_recv[(long)agg_disp[m] * 8];
        long q8 = 0;
        for(int i = 0; i < agg_nx[m]; ++i)
            for(int j = 0; j < agg_ny[m]; ++j)
                for(int k = 0; k < nz; ++k)
                {
                    const long q = G.idx(agg_ox[m] + i, agg_oy[m] + j, k);
                    G.p[q] = in[q8++];
                    G.n[q] = in[q8++];
                    G.s[q] = in[q8++];
                    G.w[q] = in[q8++];
                    G.e[q] = in[q8++];
                    G.t[q] = in[q8++];
                    G.b[q] = in[q8++];
                    G.act[q] = (char)in[q8++];
                }
    }

    agg->coarsen();
}

//  The coarsest-level solve, replacing its smoothing sweeps: the group's
//  right-hand sides go to the leader, the next stage cycles, and every
//  member gets its block of the answer back.  Only interior values of the
//  coarsest correction are read afterwards, so no halo exchange is needed.
void reefmg_core::coarse_solve_agg()
{
    sc_level &C = lev.back();
    const int nz = C.nz;
    const int n = C.nx * C.ny * nz;

    long m = 0;
    for(int i = 0; i < C.nx; ++i)
        for(int j = 0; j < C.ny; ++j)
        {
            const double *fc = &C.f[C.idx(i, j, 0)];
            for(int k = 0; k < nz; ++k)
                agg_send[m++] = fc[k];
        }

    if(!agg)
    {
        MPI_Request q[2];
        MPI_Irecv(&agg_recv[0], n, MPI_DOUBLE, agg_leader, TAG_AGG_U, comm, &q[0]);
        MPI_Isend(&agg_send[0], n, MPI_DOUBLE, agg_leader, TAG_AGG_F, comm, &q[1]);
        MPI_Waitall(2, q, MPI_STATUSES_IGNORE);

        m = 0;
        for(int i = 0; i < C.nx; ++i)
            for(int j = 0; j < C.ny; ++j)
            {
                double *cu = &C.u[C.idx(i, j, 0)];
                for(int k = 0; k < nz; ++k)
                    cu[k] = agg_recv[m++];
            }
        return;
    }

    const int nm = (int)agg_mem.size();
    std::vector<MPI_Request> req(nm > 1 ? nm - 1 : 1);
    for(int r = 1; r < nm; ++r)
        MPI_Irecv(&agg_recv[agg_disp[r]], agg_nx[r] * agg_ny[r] * nz, MPI_DOUBLE,
                  agg_mem[r], TAG_AGG_F, comm, &req[r - 1]);
    std::copy(agg_send.begin(), agg_send.begin() + n, agg_recv.begin() + agg_disp[0]);
    if(nm > 1)
        MPI_Waitall(nm - 1, &req[0], MPI_STATUSES_IGNORE);

    sc_level &G = agg->fine();
    std::fill(G.u.begin(), G.u.end(), 0.0);

    for(int r = 0; r < nm; ++r)
    {
        const double *in = &agg_recv[agg_disp[r]];
        long mm = 0;
        for(int i = 0; i < agg_nx[r]; ++i)
            for(int j = 0; j < agg_ny[r]; ++j)
            {
                double *gf = &G.f[G.idx(agg_ox[r] + i, agg_oy[r] + j, 0)];
                for(int k = 0; k < nz; ++k)
                    gf[k] = in[mm++];
            }
    }

    for(int c = 0; c < agg_cycles; ++c)
        agg->vcycle(0, agg_sweeps, agg_sweeps);

    //  the blocks of the answer, into agg_recv in place of the right-hand
    //  sides; this rank's own straight into C.u
    for(int r = 0; r < nm; ++r)
    {
        double *out = &agg_recv[agg_disp[r]];
        long mm = 0;
        for(int i = 0; i < agg_nx[r]; ++i)
            for(int j = 0; j < agg_ny[r]; ++j)
            {
                const double *gu = &G.u[G.idx(agg_ox[r] + i, agg_oy[r] + j, 0)];
                for(int k = 0; k < nz; ++k)
                    out[mm++] = gu[k];
            }
    }

    for(int r = 1; r < nm; ++r)
        MPI_Isend(&agg_recv[agg_disp[r]], agg_nx[r] * agg_ny[r] * nz, MPI_DOUBLE,
                  agg_mem[r], TAG_AGG_U, comm, &req[r - 1]);

    m = 0;
    for(int i = 0; i < C.nx; ++i)
        for(int j = 0; j < C.ny; ++j)
        {
            double *cu = &C.u[C.idx(i, j, 0)];
            for(int k = 0; k < nz; ++k)
                cu[k] = agg_recv[agg_disp[0] + m++];
        }

    if(nm > 1)
        MPI_Waitall(nm - 1, &req[0], MPI_STATUSES_IGNORE);
}

//  ======================================================= device path (N 16)
//
//  One hierarchy of the whole domain on the device, driven by rank 0.  Its
//  fine level lives in an MPI shared-memory window: every rank writes its
//  block of the coefficients (device_upload) and of each right-hand side
//  (device_precondition) into it in the device layout, rank 0 runs the
//  device, every rank reads its block of the correction.  No messages, two
//  barriers per V-cycle.

namespace {
//  Cell widths of a coarse level from the finer one, as build_widths,
//  with the ghost entries of exchange_widths: the edge cell itself at a
//  domain edge, the opposite edge when periodic.
void widths_ghosts(std::vector<double> &h, int n, int per)
{
    h[0] = per ? h[n] : h[1];
    h[n + 1] = per ? h[1] : h[n];
}

long page_size()
{
    const long p = sysconf(_SC_PAGESIZE);
    return p > 0 ? p : 16384;
}
}  // namespace

int reefmg_core::device_levels() const
{
    //  a hierarchy truncated by the host (set_active_levels, the screened
    //  depth-averaged problems) keeps its number of levels on the device
    if(nuse < (int)lev.size())
        return std::max(1, std::min(nuse, devnlev));
    return devnlev;
}

float *reefmg_core::window_array(int a) const
{
    const rmg_layout lay(devgx, devgy, lev[0].nz, devhalf(), devkry, devmf, devdf());
    return (float *)(dev0 + lay.off[a]);
}

void reefmg_core::device_release()
{
    delete dev;
    dev = 0;
    if(devwin != MPI_WIN_NULL)
        MPI_Win_free(&devwin);
    devwin = MPI_WIN_NULL;
    dev0 = 0;
    devmode = false;
}

void reefmg_core::device_setup(int maxlevel, int perx, int pery)
{
    device_release();
    dev0copy = false;

    //  N 28: the double-float operator has no periodic halo (the V-cycle wraps its own)
    bool dfper = false;
    if(devouter && (perx || pery))
    {
        devouter = false;
        dfper = true;
    }

    const sc_level &F = lev[0];
    const int nz = F.nz;
    std::string err;
    int ok = 1;

    //  all ranks in one shared memory
    {
        MPI_Comm shm;
        MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, myrank, MPI_INFO_NULL, &shm);
        int ns = 0;
        MPI_Comm_size(shm, &ns);
        MPI_Comm_free(&shm);
        if(ns != nprocs)
        {
            ok = 0;
            err = "the ranks are not all on one node (the device solve shares memory between them)";
        }
    }

    //  global layout of the fine level: block sizes and positions of all
    //  ranks, as setup_agglomeration does for the coarsest level
    std::vector<int> rcx(nprocs, 0), rcy(nprocs, 0), bnx(nprocs), bny(nprocs);
    {
        int me[2] = {F.nx, F.ny};
        std::vector<int> all(2 * nprocs, 0);
        MPI_Allgather(me, 2, MPI_INT, &all[0], 2, MPI_INT, comm);
        for(int r = 0; r < nprocs; ++r)
        {
            bnx[r] = all[2 * r];
            bny[r] = all[2 * r + 1];
        }

        if(nprocs > 1)
        {
            int nd = 0;
            MPI_Cartdim_get(comm, &nd);
            for(int r = 0; r < nprocs; ++r)
            {
                int crd[3] = {0, 0, 0};
                MPI_Cart_coords(comm, r, nd, crd);
                rcx[r] = crd[0];
                rcy[r] = nd > 1 ? crd[1] : 0;
            }
        }
    }
    int npx = 0, npy = 0;
    for(int r = 0; r < nprocs; ++r)
    {
        npx = std::max(npx, rcx[r] + 1);
        npy = std::max(npy, rcy[r] + 1);
    }

    std::vector<int> wx(npx, -1), wy(npy, -1), ox(npx + 1, 0), oy(npy + 1, 0);
    for(int r = 0; r < nprocs; ++r)
    {
        if(wx[rcx[r]] < 0)
            wx[rcx[r]] = bnx[r];
        if(wy[rcy[r]] < 0)
            wy[rcy[r]] = bny[r];
        if(wx[rcx[r]] != bnx[r] || wy[rcy[r]] != bny[r])
        {
            ok = 0;
            err = "inconsistent block sizes of the decomposition";
        }
    }
    for(int c = 0; c < npx; ++c)
        ox[c + 1] = ox[c] + std::max(wx[c], 0);
    for(int c = 0; c < npy; ++c)
        oy[c + 1] = oy[c] + std::max(wy[c], 0);

    devgx = ox[npx];
    devgy = oy[npy];
    devox = ox[rcx[myrank]];
    devoy = oy[rcy[myrank]];

    //  global cell widths of the fine level
    std::vector<double> gx(devgx + 2, 1.0), gy(devgy + 2, 1.0);
    {
        std::vector<int> dx_(nprocs), dy_(nprocs);
        int ax = 0, ay = 0;
        for(int r = 0; r < nprocs; ++r)
        {
            dx_[r] = ax;
            ax += bnx[r];
            dy_[r] = ay;
            ay += bny[r];
        }
        std::vector<double> allx(ax), ally(ay);
        MPI_Allgatherv(&F.hx[1], F.nx, MPI_DOUBLE, &allx[0], &bnx[0], &dx_[0], MPI_DOUBLE, comm);
        MPI_Allgatherv(&F.hy[1], F.ny, MPI_DOUBLE, &ally[0], &bny[0], &dy_[0], MPI_DOUBLE, comm);

        for(int r = 0; r < nprocs; ++r)
        {
            if(rcy[r] == 0)
                for(int i = 0; i < bnx[r]; ++i)
                    gx[1 + ox[rcx[r]] + i] = allx[dx_[r] + i];
            if(rcx[r] == 0)
                for(int j = 0; j < bny[r]; ++j)
                    gy[1 + oy[rcy[r]] + j] = ally[dy_[r] + j];
        }
        widths_ghosts(gx, devgx, perx);
        widths_ghosts(gy, devgy, pery);
    }

    //  coarsening schedule of the global grid: setup()'s rule on one rank
    std::vector<rmg_level_desc> desc;
    std::vector<std::vector<double>> hxs, hys;
    {
        double Hx = 0.0, Hy = 0.0;
        for(int i = 0; i < devgx; ++i)
            Hx += gx[i + 1];
        for(int j = 0; j < devgy; ++j)
            Hy += gy[j + 1];
        Hx /= std::max(devgx, 1);
        Hy /= std::max(devgy, 1);

        rmg_level_desc d0 = {devgx, devgy, nz, 1, 1, devkry ? 1 : 0};
        d0.mf = devmf ? devmfmode() : 0;
        d0.df = devdf() ? 1 : 0;
        desc.push_back(d0);
        hxs.push_back(gx);
        hys.push_back(gy);

        int ax = devgx, ay = devgy;
        while(maxlevel <= 0 || (int)desc.size() - 1 < maxlevel)
        {
            const bool cx = ax >= 8 || (ax >= 2 && ay >= 8);
            const bool cy = ay >= 8 || (ay >= 2 && ax >= 8);
            int rx = cx ? 2 : 1, ry = cy ? 2 : 1;
            if(cx && cy)
            {
                const double r = Hx / Hy;
                if(r > 1.41421356)
                    rx = 1;
                if(r < 0.70710678)
                    ry = 1;
            }
            if(rx == 1 && ry == 1)
                break;
            const int bx = (rx == 2) ? (ax + 1) / 2 : ax;
            const int by = (ry == 2) ? (ay + 1) / 2 : ay;
            if(rx == 2)
                Hx *= 2.0;
            if(ry == 2)
                Hy *= 2.0;

            const std::vector<double> &px = hxs.back(), &py = hys.back();
            std::vector<double> cxw(bx + 2, 1.0), cyw(by + 2, 1.0);
            for(int I = 0; I < bx; ++I)
            {
                double w = 0.0;
                for(int a = 0; a < rx; ++a)
                    if(rx * I + a < ax)
                        w += px[rx * I + a + 1];
                cxw[I + 1] = (w > 0.0 ? w : 1.0);
            }
            for(int J = 0; J < by; ++J)
            {
                double w = 0.0;
                for(int b = 0; b < ry; ++b)
                    if(ry * J + b < ay)
                        w += py[ry * J + b + 1];
                cyw[J + 1] = (w > 0.0 ? w : 1.0);
            }
            widths_ghosts(cxw, bx, perx);
            widths_ghosts(cyw, by, pery);

            rmg_level_desc d = {bx, by, nz, rx, ry, 0};
            desc.push_back(d);
            hxs.push_back(cxw);
            hys.push_back(cyw);
            ax = bx;
            ay = by;
        }
    }
    devnlev = (int)desc.size();

    //  the device, on rank 0
    if(myrank == 0 && ok)
    {
        dev = reefmg_device_create(devkind, err);
        if(!dev)
            ok = 0;
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, comm);
    if(!ok)
    {
        delete dev;
        dev = 0;
        devmsg = "N 16 " + std::to_string(devn) + ": " + err + " - the V-cycle runs on the CPU";
        return;
    }

    //  the shared fine level, page aligned on every rank: the mapping starts
    //  on a page boundary in every process, so one offset fits all
    const rmg_layout lay(devgx, devgy, nz, devhalf(), devkry, devmf, devdf());
    const long page = page_size();
    {
        char *mine = 0;
        const MPI_Aint want = (myrank == 0) ? (MPI_Aint)(lay.bytes + 2 * page) : 0;
        MPI_Win_allocate_shared(want, 1, MPI_INFO_NULL, comm, &mine, &devwin);

        MPI_Aint qs = 0;
        int du = 0;
        char *b0 = 0;
        MPI_Win_shared_query(devwin, 0, &qs, &du, &b0);

        long off = 0;
        if(myrank == 0)
        {
            off = (long)((page - ((unsigned long)b0) % (unsigned long)page) % (unsigned long)page);
            std::memset(b0 + off, 0, (size_t)lay.bytes);
        }
        MPI_Bcast(&off, 1, MPI_LONG, 0, comm);
        dev0 = b0 + off;
    }

    //  rank 0 builds the hierarchy, on the shared fine level if the device
    //  can use that memory, else with a fine level of its own (copied)
    if(myrank == 0)
    {
        if(!dev->build(desc, perx, pery, devhalf(), dev0, err))
        {
            delete dev;
            dev = reefmg_device_create(devkind, err);
            dev0copy = true;
            ok = (dev && dev->build(desc, perx, pery, devhalf(), 0, err)) ? 1 : 0;
        }

        if(ok)
            for(int l = 0; l < devnlev; ++l)
            {
                float *hx = (float *)dev->arr(l, RMG_HX), *hy = (float *)dev->arr(l, RMG_HY);
                for(int i = 0; i < desc[l].nx + 2; ++i)
                    hx[i] = (float)hxs[l][i];
                for(int j = 0; j < desc[l].ny + 2; ++j)
                    hy[j] = (float)hys[l][j];
            }
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, comm);
    if(!ok)
    {
        devmsg = "N 16 " + std::to_string(devn) + ": " + err + " - the V-cycle runs on the CPU";
        device_release();
        return;
    }

    devmode = true;

    //  the Krylov solve on the device (N 16 2, 4): tolerance and iterations
    if(devkry)
    {
        const char *et = std::getenv("REEFMG_DEVICE_KTOL"), *em = std::getenv("REEFMG_DEVICE_KMAX");
        if(et && et[0] && std::atof(et) > 0.0)
            devktol = std::atof(et);
        if(em && em[0] && std::atoi(em) > 0)
            devkmax = std::atoi(em);
    }

    char msg[512];
    const int nc = (devcycles > 0) ? devcycles : (devkry ? 1 : 2);
    snprintf(msg, sizeof(msg),
             "%s on the device: %s - one hierarchy of the whole %d x %d x %d grid for %d rank%s, "
             "%d levels, single precision%s, red-black line smoothing, %d V-cycle%s per application, %s sweeps%s",
             devkry ? "Krylov solve" : "V-cycle",
             myrank == 0 ? dev->name().c_str() : "", devgx, devgy, nz, nprocs, nprocs > 1 ? "s" : "", devnlev,
             devhalf() ? " (smoother coefficients in half precision)" : "",
             nc, nc > 1 ? "s" : "", std::to_string((devsweeps > 0) ? devsweeps : 2).c_str(),
             dev0copy ? " (fine level copied)" : "");
    devmsg = msg;
    if(devkry)
    {
        snprintf(msg, sizeof(msg), "; BiCGStab on the device to %.0e (at most %d iterations), GCR in double on the CPU ranks",
                 devktol, devkmax);
        devmsg += msg;
    }
    if(devdf())
        devmsg += "; the outer BiCGStab on the device too, in double-float (N 28)";
    if(dfper)
        devmsg += "; N 28: not with periodic sides, the outer BiCGStab stays on the CPU ranks";
}

//  The transfers between a rank's block (k contiguous) and the shared fine
//  level (k slowest) run over strips of JB columns: the strip's columns,
//  JB*nz values, stay in L1 while every layer k is written as one
//  contiguous run of JB values.
namespace {
const int JB = 32;

//  Offsets in a device row (reefmg_device_kernels.h: colour (i+j)&1
//  selects the half, (j+1)/2 the place in it) of the global columns
//  gj = oy+j0 .. oy+j1-1 in global row gi
inline void row_offsets(int gi, int oy, int j0, int j1, int hh, int *off)
{
    for(int j = j0; j < j1; ++j)
    {
        const int gj = oy + j;
        off[j - j0] = ((gi + gj) & 1) * hh + ((gj + 1) >> 1);
    }
}

double wtime()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
}  // namespace

//  Once per coarsen(): this rank's block of the fine coefficients and the
//  activity into the shared fine level; rank 0 lets the device build the
//  coarse levels and the factorisations from it.
void reefmg_core::device_upload()
{
    const double t0 = wtime();
    const sc_level &L = lev[0];
    const int nz = L.nz;
    const rmg_layout lay(devgx, devgy, nz, devhalf(), devkry, devmf, devdf());
    const long si = lay.si, sk = lay.sk;
    int off[JB];

    float *g[7];
    for(int m = 0; m < 7; ++m)
        g[m] = window_array(RMG_P + m);
    unsigned char *ga = (unsigned char *)window_array(RMG_ACT);

    //  N 27: a regular column gets act 2 (no factors), and in mode 2 no rows (see RMG_MCN)
    const bool mfc = devmf && mfcol != nullptr;
    const bool norows = mfc && devmfmode() == 2 && pcbits == 32;
    char reg[JB];

    //  N 28: the low parts of the rows (RMG_PL..), from the host operator's double rows
    const bool dfrows = devdf() && pcbits == 32 && fineop != nullptr;
    int dfok = 1;
    float *gl[7] = {};
    std::vector<std::vector<double>> dcol;
    if(dfrows)
    {
        for(int m = 0; m < 7; ++m)
            gl[m] = window_array(RMG_PL + m);
        dcol.assign(JB, std::vector<double>(7 * (size_t)nz, 0.0));
    }

    const float *hf[7] = {L.pf.data(), L.nf.data(), L.sf.data(), L.wf.data(), L.ef.data(), L.tf.data(), L.bf.data()};
    const double *hd[7] = {L.p.data(), L.n.data(), L.s.data(), L.w.data(), L.e.data(), L.t.data(), L.b.data()};

    for(int i = 0; i < L.nx; ++i)
        for(int j0 = 0; j0 < L.ny; j0 += JB)
        {
            const int j1 = std::min(L.ny, j0 + JB);
            const long c0 = L.idx(i, 0, 0);
            row_offsets(devox + i, devoy, j0, j1, lay.hh, off);
            for(int j = j0; j < j1; ++j)
                reg[j - j0] = mfc ? mfreg[(long)i * L.ny + j] : 0;
            //  N 28: the double rows of the strip's columns that are not regular
            if(dfrows)
                for(int j = j0; j < j1; ++j)
                    if(!reg[j - j0])
                    {
                        double *c[7];
                        for(int m = 0; m < 7; ++m)
                            c[m] = &dcol[j - j0][m * nz];
                        if(!fineop->fine_column(L, i, j, c))
                            dfok = 0;
                    }
            for(int k = 0; k < nz; ++k)
            {
                const long qr = k * sk + (devox + i + 1) * si;
                for(int m = 0; m < 7; ++m)
                {
                    float *gm = g[m] + qr;
                    if(norows)
                    {
                        const float *h = hf[m] + c0 + k;
                        for(int j = j0; j < j1; ++j)
                            if(!reg[j - j0])
                                gm[off[j - j0]] = h[(long)j * nz];
                    }
                    else if(pcbits == 32)
                    {
                        const float *h = hf[m] + c0 + k;
                        for(int j = j0; j < j1; ++j)
                            gm[off[j - j0]] = h[(long)j * nz];
                    }
                    else
                    {
                        const double *h = hd[m] + c0 + k;
                        for(int j = j0; j < j1; ++j)
                            gm[off[j - j0]] = float(h[(long)j * nz]);
                    }
                }
                //  N 28: the low parts of the rows the device multiplies with (act 1)
                if(dfrows)
                {
                    const int kk = k;
                    for(int j = j0; j < j1; ++j)
                        if(!reg[j - j0] && L.act[c0 + (long)j * nz + kk])
                        {
                            const long qo = qr + off[j - j0];
                            for(int m = 0; m < 7; ++m)
                            {
                                const double d = dcol[j - j0][m * nz + kk];
                                gl[m][qo] = float(d - (double)float(d));
                            }
                        }
                }
                const char *a = &L.act[c0 + k];
                unsigned char *gam = ga + qr;
                if(mfc)
                    for(int j = j0; j < j1; ++j)
                        gam[off[j - j0]] = (a[(long)j * nz] != 0) ? (reg[j - j0] ? 2 : 1) : 0;
                else
                    for(int j = j0; j < j1; ++j)
                        gam[off[j - j0]] = (a[(long)j * nz] != 0);
            }
        }

    //  N 27: the columns of set_fine_columns() into RMG_MC (plane c at c*sk, the place of layer 0);
    //  a column that is not regular, or no columns this time: plane 4 (hxy) = 0, the stored rows
    if(devmf)
    {
        float *mc = window_array(RMG_MC);
        float *mcl = devdf() ? window_array(RMG_MCL) : nullptr;
        for(int i = 0; i < L.nx; ++i)
            for(int j0 = 0; j0 < L.ny; j0 += JB)
            {
                const int j1 = std::min(L.ny, j0 + JB);
                row_offsets(devox + i, devoy, j0, j1, lay.hh, off);
                const long qr = (devox + i + 1) * si;
                for(int j = j0; j < j1; ++j)
                {
                    const long qc = qr + off[j - j0];
                    const long ic = (long)i * L.ny + j;
                    if(mfcol && mfreg[ic])
                    {
                        const double *cc = mfcol + ic * RMG_MCN;
                        for(int c = 0; c < RMG_MCN; ++c)
                            mc[c * sk + qc] = float(cc[c]);
                        if(mcl)
                            for(int c = 0; c < RMG_MCN; ++c)
                                mcl[c * sk + qc] = float(cc[c] - (double)float(cc[c]));
                    }
                    else
                        mc[4 * sk + qc] = 0.0f;
                }
            }
        if(myrank == 0 && mfcol)
        {
            float *ml = window_array(RMG_ML);
            for(int a = 0; a < 4 * nz; ++a)
                ml[a] = float(mflay[a]);
            if(devdf())
            {
                float *mll = window_array(RMG_MLL);
                for(int a = 0; a < 4 * nz; ++a)
                    mll[a] = float(mflay[a] - (double)float(mflay[a]));
            }
        }
        mfcol = nullptr;
        mfreg = nullptr;
        mflay = nullptr;
    }
    const double t1 = wtime();

    //  (the barrier) the active columns changed on a rank: the fine level's solution and the Krylov
    //  vectors on the device are cleared - a cell that was wet in the last solve keeps its
    //  value there, which the residual of the restriction would read as that of an identity row
    int clear = 0;
    {
        int mine[2] = {devclear ? 1 : 0, dfok ? 0 : 1}, all[2] = {0, 0};
        MPI_Allreduce(mine, all, 2, MPI_INT, MPI_MAX, comm);
        clear = all[0];
        //  N 28: a host operator without its rows (sc_operator::fine_column) keeps the outer iteration on the CPU
        if(dfrows && all[1])
            dfbad = true;
    }
    devclear = false;
    const double t2 = wtime();

    if(myrank == 0)
    {
        const long N = lay.sk * nz;
        if(dev0copy)
        {
            for(int m = 0; m < 7; ++m)
                std::memcpy(dev->arr(0, RMG_P + m), window_array(RMG_P + m), N * sizeof(float));
            std::memcpy(dev->arr(0, RMG_ACT), window_array(RMG_ACT), N);
            if(devmf)
            {
                std::memcpy(dev->arr(0, RMG_MC), window_array(RMG_MC), (size_t)RMG_MCN * lay.sk * sizeof(float));
                std::memcpy(dev->arr(0, RMG_ML), window_array(RMG_ML), 4 * (size_t)nz * sizeof(float));
            }
            if(devdf())
            {
                for(int m = 0; m < 7; ++m)
                    std::memcpy(dev->arr(0, RMG_PL + m), window_array(RMG_PL + m), N * sizeof(float));
                if(devmf)
                {
                    std::memcpy(dev->arr(0, RMG_MCL), window_array(RMG_MCL), (size_t)RMG_MCN * lay.sk * sizeof(float));
                    std::memcpy(dev->arr(0, RMG_MLL), window_array(RMG_MLL), 4 * (size_t)nz * sizeof(float));
                }
            }
        }
        if(clear)
        {
            std::vector<int> za = {RMG_U};  // (RMG_R is not stored)
            if(devkry)
                for(int a = RMG_KR; a <= RMG_KT; ++a)
                    za.push_back(a);
            //  N 28: the V-cycle's results y, z of the outer iteration (the vectors of the
            //  recurrence are written whole by every solve)
            if(devdf())
            {
                za.push_back(RMG_DY);
                za.push_back(RMG_DZ);
            }
            for(int a : za)
                std::memset(dev->arr(0, a), 0, N * sizeof(float));
            if(dev0copy)
                std::memset(window_array(RMG_U), 0, N * sizeof(float));
        }
        dev->coarsen(device_levels());
    }
    devt[0] += t1 - t0;
    devt[2] += t2 - t1;
}

void reefmg_core::device_sync()
{
    std::string err;
    if(!dev->sync(err))
    {
        fprintf(stderr, "REEFMG device (N 16) failed: %s\n", err.c_str());
        MPI_Abort(MPI_COMM_WORLD, -2770);
    }
}

//  precondition() on the device: x = V(rhs).  Every rank rounds its block of
//  the right-hand side into the shared fine level, rank 0 cycles the whole
//  domain, every rank widens its block of the correction.  The halo of x is
//  left as it is: the operator exchanges it before reading it.
void reefmg_core::device_precondition(std::vector<double> &rhs, std::vector<double> &x,
                                      int pre, int post)
{
    const double t0 = wtime();
    if(lev[0].colact.size() != (size_t)lev[0].nx * lev[0].ny)
        fine_activity();
    const sc_level &L = lev[0];
    const int nz = L.nz;
    const rmg_layout lay(devgx, devgy, nz, devhalf(), devkry, devmf, devdf());
    const long si = lay.si, sk = lay.sk;
    const long N = lay.sk * nz;
    int off[JB];

    //  the active columns only: the right-hand side of the others is zero,
    //  in the window as well once it has been written after a change of the
    //  active columns (devfull)
    float *gf = window_array(RMG_F);
    const double *r = &rhs[0];
    const char *ca = &L.colact[0];
    for(int i = 0; i < L.nx; ++i)
        for(int j0 = 0; j0 < L.ny; j0 += JB)
        {
            const int j1 = std::min(L.ny, j0 + JB);
            int na = j1 - j0;
            if(!devfull)
            {
                na = 0;
                for(int j = j0; j < j1; ++j)
                    na += ca[(long)i * L.ny + j];
                if(na == 0)
                    continue;
            }
            const double *rc = r + L.idx(i, 0, 0);
            row_offsets(devox + i, devoy, j0, j1, lay.hh, off);
            for(int k = 0; k < nz; ++k)
            {
                float *g = gf + k * sk + (devox + i + 1) * si;
                const double *h = rc + k;
                if(na == j1 - j0)
                    for(int j = j0; j < j1; ++j)
                        g[off[j - j0]] = float(h[(long)j * nz]);
                else
                    for(int j = j0; j < j1; ++j)
                        if(ca[(long)i * L.ny + j])
                            g[off[j - j0]] = float(h[(long)j * nz]);
            }
        }
    devfull = false;
    const double t1 = wtime();

    MPI_Barrier(comm);
    const double t2 = wtime();

    if(myrank == 0)
    {
        if(dev0copy)
            std::memcpy(dev->arr(0, RMG_F), gf, N * sizeof(float));
        //  N 17 / N 19: 2 V-cycles with 2 sweeps unless set (see set_device_cycle)
        const int sw = (devsweeps > 0) ? devsweeps : 2;
        (void)pre;
        (void)post;
        if(devkry && kryon)
        {
            //  N 16 2, 4: a solve on the device, 1 V-cycle per application unless set
            double rel = 1.0;
            devkit += dev->krylov(device_levels(), sw, sw, sweepstyle, coarse_sweeps, (devcycles > 0) ? devcycles : 1,
                                  devktol, devkmax, rel);
            ++devksolves;
        }
        else
            dev->vcycle(device_levels(), sw, sw, sweepstyle, coarse_sweeps, (devcycles > 0) ? devcycles : 2);
        device_sync();
        if(dev0copy)
            std::memcpy(window_array(RMG_U), dev->arr(0, RMG_U), N * sizeof(float));
    }
    const double t3 = wtime();

    MPI_Barrier(comm);
    const double t4 = wtime();

    //  the correction of the active columns (the others stay zero in x)
    const float *gu = window_array(RMG_U);
    double *xo = &x[0];
    for(int i = 0; i < L.nx; ++i)
        for(int j0 = 0; j0 < L.ny; j0 += JB)
        {
            const int j1 = std::min(L.ny, j0 + JB);
            int na = 0;
            for(int j = j0; j < j1; ++j)
                na += ca[(long)i * L.ny + j];
            if(na == 0)
                continue;
            double *xc = xo + L.idx(i, 0, 0);
            row_offsets(devox + i, devoy, j0, j1, lay.hh, off);
            for(int k = 0; k < nz; ++k)
            {
                const float *g = gu + k * sk + (devox + i + 1) * si;
                double *h = xc + k;
                if(na == j1 - j0)
                    for(int j = j0; j < j1; ++j)
                        h[(long)j * nz] = g[off[j - j0]];
                else
                    for(int j = j0; j < j1; ++j)
                        if(ca[(long)i * L.ny + j])
                            h[(long)j * nz] = g[off[j - j0]];
            }
        }
    const double t5 = wtime();

    devt[1] += (t1 - t0) + (t5 - t4);
    devt[2] += (t2 - t1) + (t4 - t3);
    devt[3] += t3 - t2;
}

//  N 28: solve() on the device (reefmg_device::outer_df).  Every rank writes its block of the
//  right-hand side and of the initial x into the shared fine level in double-float (the whole
//  block: the inactive cells as zero), rank 0 runs the BiCGStab on the device, every rank reads
//  its block of x back.  The iterations and the residual reduction go to every rank.
int reefmg_core::device_solve(double tol, int maxiter, double &relres, int pre, int post)
{
    (void)pre;
    (void)post;
    acc_timer timer(pctime);
    const double t0 = wtime();

    sc_level &F = lev[0];
    if(F.colact.size() != (size_t)F.nx * F.ny)
        fine_activity();
    const long N = F.size();
    const int nz = F.nz;
    //  direct (set_device_direct): u and f come from the caller per column (fine_vectors), the
    //  solution goes back the same way (fine_solution); the fine level's u and f are not used
    const bool direct = devdirect;
    if(!direct)
        for(long q = 0; q < N; ++q)
            if(F.act[q] == 0)
            {
                F.u[q] = 0.0;
                F.f[q] = 0.0;
            }

    const rmg_layout lay(devgx, devgy, nz, devhalf(), devkry, devmf, devdf());
    const long si = lay.si, sk = lay.sk;
    int off[JB];
    std::vector<double> cu, cb;  // direct: the u and b of a strip of columns, JB x nz
    if(direct)
    {
        cu.resize((size_t)JB * nz);
        cb.resize((size_t)JB * nz);
    }

    float *gx = window_array(RMG_DX), *gb = window_array(RMG_DB);
    for(int i = 0; i < F.nx; ++i)
        for(int j0 = 0; j0 < F.ny; j0 += JB)
        {
            const int j1 = std::min(F.ny, j0 + JB);
            const long c0 = F.idx(i, 0, 0);
            row_offsets(devox + i, devoy, j0, j1, lay.hh, off);
            //  the strip's columns: from the caller, or from the fine level (consecutive in k)
            //  (column j at (j-j0) nz in both)
            const double *su = &F.u[c0 + (long)j0 * nz], *sb = &F.f[c0 + (long)j0 * nz];
            if(direct)
            {
                for(int j = j0; j < j1; ++j)
                    fineop->fine_vectors(F, i, j, &cu[(size_t)(j - j0) * nz], &cb[(size_t)(j - j0) * nz]);
                su = cu.data();
                sb = cb.data();
            }
            for(int k = 0; k < nz; ++k)
            {
                const long qr = k * sk + (devox + i + 1) * si;
                for(int j = j0; j < j1; ++j)
                {
                    const long q = 2 * (qr + off[j - j0]);
                    const double u = su[(long)(j - j0) * nz + k], f = sb[(long)(j - j0) * nz + k];
                    const float uh = float(u), fh = float(f);
                    gx[q] = uh;
                    gx[q + 1] = float(u - (double)uh);
                    gb[q] = fh;
                    gb[q + 1] = float(f - (double)fh);
                }
            }
        }
    const double t1 = wtime();

    MPI_Barrier(comm);
    const double t2 = wtime();

    double res[3] = {0.0, 1.0, 0.0};  // iterations, relres, |b|
    if(myrank == 0)
    {
        const long n = lay.sk * nz;
        if(dev0copy)
        {
            std::memcpy(dev->arr(0, RMG_DX), gx, 2 * n * sizeof(float));
            std::memcpy(dev->arr(0, RMG_DB), gb, 2 * n * sizeof(float));
        }
        const int sw = (devsweeps > 0) ? devsweeps : 2;
        double rel = 1.0, bn = 0.0;
        const int it = dev->outer_df(device_levels(), sw, sw, sweepstyle, coarse_sweeps, (devcycles > 0) ? devcycles : 2,
                                     tol, maxiter, rel, bn);
        device_sync();
        if(it < 0)
        {
            fprintf(stderr, "REEFMG device (N 28): the outer iteration failed\n");
            MPI_Abort(MPI_COMM_WORLD, -2771);
        }
        if(dev0copy)
            std::memcpy(gx, dev->arr(0, RMG_DX), 2 * n * sizeof(float));
        res[0] = it;
        res[1] = rel;
        res[2] = bn;
    }
    const double t3 = wtime();

    MPI_Bcast(res, 3, MPI_DOUBLE, 0, comm);
    const double t4 = wtime();

    const int it = (int)res[0];
    relres = res[1];

    //  b = 0: x = 0, as solve()
    if(res[2] == 0.0)
    {
        if(direct)
        {
            std::fill(cu.begin(), cu.end(), 0.0);
            for(int i = 0; i < F.nx; ++i)
                for(int j = 0; j < F.ny; ++j)
                    if(F.colact[(long)i * F.ny + j])
                        fineop->fine_solution(F, i, j, cu.data());
        }
        else
            std::fill(F.u.begin(), F.u.end(), 0.0);
    }
    else
        for(int i = 0; i < F.nx; ++i)
            for(int j0 = 0; j0 < F.ny; j0 += JB)
            {
                const int j1 = std::min(F.ny, j0 + JB);
                int na = 0;
                for(int j = j0; j < j1; ++j)
                    na += F.colact[(long)i * F.ny + j];
                if(na == 0)
                    continue;
                const long c0 = F.idx(i, 0, 0);
                row_offsets(devox + i, devoy, j0, j1, lay.hh, off);
                double *du = direct ? cu.data() : &F.u[c0 + (long)j0 * nz];
                for(int k = 0; k < nz; ++k)
                {
                    const long qr = k * sk + (devox + i + 1) * si;
                    for(int j = j0; j < j1; ++j)
                    {
                        const long q = 2 * (qr + off[j - j0]);
                        du[(long)(j - j0) * nz + k] = (double)gx[q] + (double)gx[q + 1];
                    }
                }
                if(direct)
                    for(int j = j0; j < j1; ++j)
                        if(F.colact[(long)i * F.ny + j])
                            fineop->fine_solution(F, i, j, &cu[(size_t)(j - j0) * nz]);
            }
    const double t5 = wtime();

    pccount += std::max(1, 2 * it);  // the preconditioner applications, about (bench: ms per V-cycle application)
    devoit += it;
    devt[1] += (t1 - t0) + (t5 - t4);
    devt[2] += (t2 - t1) + (t4 - t3);
    devt[3] += t3 - t2;
    return it;
}

std::string reefmg_core::device_timing() const
{
    char s[256];
    const double gpu = (dev ? dev->gpu_time() : 0.0);
    snprintf(s, sizeof(s), "upload %.3g s  transfers %.3g s  barriers %.3g s  device %.3g s (GPU busy %.3g s)",
             devt[0], devt[1], devt[2], devt[3], gpu);
    std::string r = s;
    if(dev)
    {
        snprintf(s, sizeof(s), "  V-cycles %ld", dev->vcycles());
        r += s;
    }
    if(devkry && devksolves > 0)
    {
        snprintf(s, sizeof(s), "  device solves %ld, BiCGStab iterations %ld", devksolves, devkit);
        r += s;
    }
    if(devoit > 0)
    {
        snprintf(s, sizeof(s), "  outer BiCGStab on the device (N 28): %ld iterations", devoit);
        r += s;
    }
    return r;
}

//  vcycle(0) for a host that calls the cycle itself: one defect-correction
//  step u += V(f - A u) with the stored fine operator
void reefmg_core::device_vcycle0(int pre, int post)
{
    sc_level &F = lev[0];
    residual_cycle(F);
    if(kd.size() != F.u.size())
        kd.assign(F.u.size(), 0.0);
    precondition(F.r, kd, pre, post);

    for(const long col : F.aoff)
    {
        for(int k = 0; k < F.nz; ++k)
            F.u[col + k] += kd[col + k];
    }
}

void reefmg_core::reset_timers()
{
    pctime = 0.0;
    pccount = 0;
    for(int m = 0; m < 4; ++m)
        devt[m] = 0.0;
    devkit = devksolves = 0;
    devoit = 0;
    if(dev)
    {
        dev->reset_gpu_time();
        dev->reset_vcycles();
    }
}

std::string reefmg_core::device_profile() const
{
    return dev ? dev->profile_report() : std::string();
}
