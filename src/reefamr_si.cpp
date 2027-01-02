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

#include"reefamr.h"
#include<chrono>
#include<climits>
#include"reef3d_mpmd.h"
#include"reefamr_krylov.h"
#include"reefamr_xzlu.h"
#include"reefmg_core.h"
#include"reefmg2D.h"
#include"si_eta2D.h"
#include"sflow_subgrid.h"
#include"matrix2D.h"
#include"vec2D.h"
#include"lexer.h"
#include"ghostcell.h"
#include"slice4.h"
#include<Eigen/Sparse>
#include<Eigen/SparseLU>
#include<map>
#include<cmath>
#include<limits>
#include<mpi.h>
#include<thread>
#include<memory>
#include<mutex>
#include<condition_variable>
#include<atomic>
#include<functional>
#include<cstdlib>
#ifdef __linux__
#include<sched.h>
#endif

//  The semi-implicit free surface on the grids of the mesh refinement: one eta system over the leaf cells of all
//  grids (see reefamr.h).  The level-0 part (the native grid and the blocks 1.. of a multi-block grid: their own
//  rows, the cells around them filled from the cells they stand for, restricted additive Schwarz with one REEFMG2D
//  V-cycle per grid, G 57 coarse space) is the solve of nhflow_amr_si.cpp, moved here unchanged; the levels add the
//  covered cells (no row, the mean of their children), the interpolated cells around the patches, the fine fluxes on
//  the coarse faces next to the patches and the FAC sweep of the preconditioner (as sflow_amr_nh.cpp).

namespace
{
inline int lij(const lexer *q, int ii, int jj) { return (ii-q->imin)*q->jmax + (jj-q->jmin); }

typedef reefamr_comms_off comms_off;

// the vectors of a grid
enum { VB=0, VR=1, VRH=2, VPV=3, VVV=4, VS=5, VT=6, VPH=7, VSH=8, VX=9, VZC=10, VAZ=11, VRT=12, VAG=13, VNV=14 };

// passes of the patch-local corrections per level (as sflow_amr_nh.cpp)
const int RSPASS = 2;
}

// one grid of the eta system
struct reefamr::rsi_g
{
    int g = -1, lev = 0;
    lexer *q = nullptr;
    rsi_rows R;
    vector<int> own;            // own cells: i, j, row of the si_eta2D assembly (covered cells included)
    vector<int> leaf;           // the leaf cells among them
    vector<int> kind;           // per cell (lij): -2 no row, -1 covered, row n of a leaf cell
    vector<int> rowof;          // per cell (lij): row of an own cell, -1 none
    vector<int> fold;           // rows of the cells around a block with a folded metric (rsi_setup): not in its V-cycle
    int nrow = 0;
    vector<slice*> v;
    // level 0: the V-cycle of the grid (restricted additive Schwarz)
    reefmg2D *mg = nullptr;
    vec2D *rv = nullptr;
    slice *z = nullptr;
    char rebuild = 1;
    // level 0, REEF3D_SI_TILE: the V-cycle of the grid in tiles (restricted additive Schwarz over the tiles): the box
    // [a0,a1) x [b0,b1) of the tile with the overlap, its own part [o0,o1) x [p0,p1), its multigrid (MPI_COMM_SELF)
    struct tile { int a0=0, a1=0, b0=0, b1=0, o0=0, o1=0, p0=0, p1=0; reefmg_core *mg = nullptr; };
    vector<tile> tl;
    // levels: the patch multigrid (MPI_COMM_SELF), on a 2D grid the exact line solve
    reefmg_core *pmg = nullptr;
    reefamr_xzlu xz;
    // the a-fluxes a_f (x_R - x_L) of the box faces of a patch (operator), per side
    vector<double> fx[4];

    ~rsi_g()
    {
        for(auto s : v)
        delete s;
        delete mg;
        delete rv;
        delete z;
        delete pmg;
        for(auto &t : tl)
        delete t.mg;
    }
};

struct reefamr::rsi_csi
{
    Eigen::SparseLU<Eigen::SparseMatrix<double>> lu;
    vector<double> rl, rc;
};

namespace
{
// the vector space of the composite eta solve for reefamr_bicgstab
// REEF3D_SI_PROFILE: where the time of the eta solve goes (the parts summed over the solves, printed every P 12 steps)
enum {RP_ROWS, RP_SETUP, RP_APPLY, RP_DOT, RP_OPS, RP_RESTRICT, RP_RAS, RP_PROLONG, RP_LFILL, RP_LVC, RP_FILL, RP_WD, RP_KDEV, RP_N};
struct rsi_prof
{
    bool on = getenv("REEF3D_SI_PROFILE")!=nullptr;
    double t[RP_N] = {0}, total = 0.0;
    long solves = 0, precs = 0;
    static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
};
rsi_prof &rprof() { static rsi_prof P; return P; }
struct rsi_tick
{
    int k; double t0; bool on;
    explicit rsi_tick(int k_) : k(k_), t0(0.0), on(rprof().on) { if(on) t0 = rsi_prof::now(); }
    ~rsi_tick() { if(on) rprof().t[k] += rsi_prof::now()-t0; }
};

struct rsi_space
{
    reefamr *a;
    static const int B=VB, R=VR, RH=VRH, PV=VPV, VV=VVV, S=VS, T=VT, PH=VPH, SH=VSH;
    void apply(int x, int y) { rsi_tick k(RP_APPLY); a->rsi_apply(x,y); }
    void prec(int r, int z) { if(rprof().on) ++rprof().precs; a->rsi_prec(r,z); }
    double dot(int x, int y) { rsi_tick k(RP_DOT); return a->rsi_dot(x,y); }
    void op_start() { rsi_tick k(RP_OPS); a->rsi_opstart(); }
    void op_p(double beta, double om) { rsi_tick k(RP_OPS); a->rsi_op_p(beta,om); }
    void op_s(double alp) { rsi_tick k(RP_OPS); a->rsi_op_s(alp); }
    void op_x(double alp, double om) { rsi_tick k(RP_OPS); a->rsi_op_x(alp,om); }
    void op_restart() { rsi_tick k(RP_OPS); a->rsi_restart(); }
};
}

// ------------------------------------------------------------------------------------------- threads
// the V-cycles of the grids of this rank in threads (rsi_ras): a pool made at the first use, its threads wait between
// the calls. Every grid is one job with its own data (its multigrid, its slices), so the result does not depend on
// the number of threads or on which thread runs a grid: bitwise the same as one after the other
namespace
{
inline void rsi_relax()
{
#if defined(__aarch64__) || defined(__arm64__)
    __asm__ __volatile__("yield");
#elif defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#endif
}

struct rsi_pool
{
    std::vector<std::thread> th;
    std::mutex m;
    std::condition_variable go;
    std::atomic<long> gen{0};
    std::atomic<int> busy{0};
    std::atomic<bool> stop{false};
    std::atomic<int> njob{0};
    std::atomic<int> next{0};
    std::atomic<const std::function<void(int)>*> job{nullptr};

    explicit rsi_pool(int n)
    {
        for(int k=0; k<n; ++k)
        th.emplace_back([this](){ work(); });
    }

    ~rsi_pool()
    {
        stop.store(true);
        {
        std::lock_guard<std::mutex> l(m);
        }
        go.notify_all();
        for(std::thread &t : th)
        t.join();
    }

    void take()
    {
        const std::function<void(int)> *f = job.load(std::memory_order_acquire);
        const int n = njob.load(std::memory_order_acquire);
        for(int k=next.fetch_add(1); k<n; k=next.fetch_add(1))
        (*f)(k);
    }

    // a worker spins a while for the next jobs (the calls of a solve come every few tens of microseconds), then sleeps
    void work()
    {
        long seen = 0;
        for(;;)
        {
            int spins = 0;
            while(gen.load(std::memory_order_acquire)==seen && !stop.load())
            {
                if(++spins<20000)
                {
                rsi_relax();
                continue;
                }

                std::unique_lock<std::mutex> l(m);
                go.wait(l,[&](){ return stop.load() || gen.load()!=seen; });
            }

            if(stop.load())
            return;

            seen = gen.load(std::memory_order_acquire);

            take();

            busy.fetch_sub(1,std::memory_order_acq_rel);
        }
    }

    // the jobs 0 .. n-1, the calling thread takes part
    void run(int n, const std::function<void(int)> &f)
    {
        job.store(&f,std::memory_order_release);
        njob.store(n,std::memory_order_release);
        next.store(0);
        busy.store((int)th.size(),std::memory_order_release);
        gen.fetch_add(1,std::memory_order_acq_rel);
        {
        std::lock_guard<std::mutex> l(m);
        }
        go.notify_all();

        take();

        while(busy.load(std::memory_order_acquire)>0)
        rsi_relax();

        job.store(nullptr);
    }
};

// threads of the V-cycles (the calling one included): REEF3D_SI_THREADS, else on one rank one per grid up to the cores
// of the machine, on several ranks 1 (the ranks share the cores)
int rsi_threads(int ngrids, int nranks)
{
    int n = 1;
    const char *e = getenv("REEF3D_SI_THREADS");
    if(e!=nullptr)
    n = std::max(atoi(e),1);
    else
    if(nranks==1)
    {
    n = std::max(int(std::thread::hardware_concurrency()),1);
#ifdef __linux__
    // the cores this process may run on (mpirun binds a rank to one core unless --bind-to none)
    cpu_set_t cs;
    CPU_ZERO(&cs);
    if(sched_getaffinity(0,sizeof(cs),&cs)==0)
    n = std::max(CPU_COUNT(&cs),1);
#endif
    }
    return std::min(n,std::max(ngrids,1));
}

// the pool of the threads of the composite eta solve (one per process), made at the first use
std::unique_ptr<rsi_pool> rsi_tpool;
int rsi_tshown = 0;

// jobs 0 .. n-1 in nt threads (the calling one included), or one after the other for nt < 2; the jobs write
// disjoint data, so the result is the same for any number of threads
thread_local int rsi_inpar = 0;

void rsi_par(int n, int nt, int rank, const std::function<void(int)> &f)
{
    // jobs within a job (a grid's work asking for threads itself) run in the thread of the job
    if(nt<2 || n<2 || rsi_inpar>0)
    {
        for(int k=0; k<n; ++k)
        f(k);
        return;
    }

    if(!rsi_tpool || (int)rsi_tpool->th.size()<nt-1)
    {
        rsi_tpool.reset();
        rsi_tpool.reset(new rsi_pool(nt-1));
        if(!rsi_tshown && rank==0)
        cout<<"semi-implicit, all grids: the V-cycles, the operator and the vector operations of the grids in "<<nt
            <<" threads (REEF3D_SI_THREADS)"<<endl;
        rsi_tshown = 1;
    }

    const std::function<void(int)> g = [&](int k){ ++rsi_inpar; f(k); --rsi_inpar; };
    rsi_tpool->run(n,g);
}
}

// the grids of the composite eta solve in threads (rsi_par), all grids or the level-0 grids only
void reefamr::rsi_grids_par(bool lev0, const std::function<void(rsi_g*)> &f)
{
    std::vector<rsi_g*> G;
    for(auto c : rsg)
    if(!lev0 || c->lev==0)
    G.push_back(c);

    const int nt = rsi_threads((int)G.size(),p0->mpi_size);
    rsi_par((int)G.size(),nt,p0->mpirank,[&](int k){ f(G[k]); });
}

// the rows of the grids in pieces of a fixed size (not of the number of threads: every row is computed alone, so the
// result is the same for any number of threads)
void reefamr::rsi_rows_par(bool lev0, bool leaf, const std::function<void(rsi_g*,size_t,size_t)> &f)
{
    const size_t CH = 3*4096;
    struct J { rsi_g *c; size_t q0, q1; };
    std::vector<J> jobs;

    for(auto c : rsg)
    {
        if(lev0 && c->lev>0)
        continue;
        const vector<int> &w = leaf ? c->leaf : c->own;
        for(size_t q=0; q<w.size(); q+=CH)
        jobs.push_back(J{c,q,std::min(q+CH,w.size())});
    }

    const int nt = rsi_threads((int)jobs.size(),p0->mpi_size);
    rsi_par((int)jobs.size(),nt,p0->mpirank,[&](int k){ f(jobs[k].c,jobs[k].q0,jobs[k].q1); });
}

void reefamr::rsi_jobs_par(int n, const std::function<void(int)> &f)
{
    rsi_par(n,rsi_threads(n,p0->mpi_size),p0->mpirank,f);
}

bool reefamr::rsi_blocks_par(int l, const std::function<void(reefamr_patch*,int,int)> &f)
{
    if(p0->mpi_size>1)
    return false;

    const int CH = 2048;
    std::vector<int> B;
    for(int id : lev[l])
    {
        if(skipped(id))
        continue;
        reefamr_patch *c = P[id];
        for(size_t k=0; k<c->rgrid.size(); ++k)
        if(c->rgrid[k]>=-1)
        {
        B.push_back(id);
        B.push_back((int)k);
        }
    }

    const int nb = (int)B.size()/2;
    const int nj = (nb+CH-1)/CH;
    rsi_jobs_par(nj,[&](int j)
    {
        for(int b=j*CH; b<std::min(nb,(j+1)*CH); ++b)
        f(P[B[2*b]],B[2*b],B[2*b+1]);
    });
    return true;
}

// ------------------------------------------------------------------------------------------- grids
void reefamr::rsi_run(int g, const std::function<void()> &f)
{
    if(g<0)
    {
        f();
        return;
    }

    comms_off guard(pgc0);
    f();
}

bool reefamr::rsi_own(int g, int ii, int jj)
{
    lexer *q = glex(g);

    if(q->flagslice4[lij(q,ii,jj)]<0)
    return false;

    if(g<0)
    return !(nblk>0 && nring[lij(q,ii,jj)]==1);

    reefamr_patch *c = P[g];
    return ii>=EXT && ii<EXT+c->nx && jj>=EY && jj<EY+c->ny;
}

bool reefamr::rsi_leaf(int g, int ii, int jj)
{
    if(!rsi_own(g,ii,jj))
    return false;

    const int l = (g<0) ? 0 : P[g]->lev;
    if(l>=maxlev)
    return true;

    const int I = (g<0) ? ii+O0i : ii-EXT+P[g]->I0;
    const int J = (g<0) ? jj+O0j : jj-EY+P[g]->J0;

    return !covered(l+1,2*I,ychild(J));
}

const vector<int>& reefamr::rsi_grids()
{
    if(rsi_layout!=regrids || rsg.empty())
    rsi_setup();

    return rsig;
}

void reefamr::rsi_free()
{
    for(auto c : rsg)
    delete c;
    rsg.clear();
    rsig.clear();
}

void reefamr::rsi_setup()
{
    rsi_free();
    rsi_layout = regrids;
    rsi_ix.assign(P.size()+1,-1);

    rsig.push_back(-1);
    for(int id : lev[0])
    rsig.push_back(id);

    // patches in the system on any rank (nlevg: all ranks): a rank without patches takes the composite operator as
    // well (with its own patch count the ranks ran different fills and reductions, and the solve hung with patches on
    // one rank only: SFLOW A 210 12/13, adaptive refinement on two ranks)
    rsi_lev = false;
    for(int l=1; l<=maxlev && l<(int)lev.size(); ++l)
    {
        for(int id : lev[l])
        rsig.push_back(id);

        if(l<(int)nlevg.size() && nlevg[l]>0)
        rsi_lev = true;
    }

    for(int g : rsig)
    {
        rsi_g *c = new rsi_g;
        c->g = g;
        c->lev = (g<0) ? 0 : P[g]->lev;
        c->q = glex(g);
        rsi_rows_of(g,c->R);
        lexer *q = c->q;

        c->kind.assign((size_t)q->imax*q->jmax,-2);
        c->rowof.assign((size_t)q->imax*q->jmax,-1);

        // the rows in the order of SLICELOOP4 (si_eta2D::build)
        int n=0;
        for(int ii=0; ii<q->knox; ++ii)
        for(int jj=0; jj<q->knoy; ++jj)
        if(q->flagslice4[lij(q,ii,jj)]>0)
        {
            if(rsi_own(g,ii,jj))
            {
                c->own.push_back(ii);
                c->own.push_back(jj);
                c->own.push_back(n);
                c->rowof[lij(q,ii,jj)] = n;

                if(rsi_leaf(g,ii,jj))
                {
                    c->leaf.push_back(ii);
                    c->leaf.push_back(jj);
                    c->leaf.push_back(n);
                    c->kind[lij(q,ii,jj)] = n;
                }
                else
                c->kind[lij(q,ii,jj)] = -1;
            }
        ++n;
        }

        c->nrow = n;

        // The cells around a block of a curvilinear multi-block grid are rows of its V-cycle (the overlap of the
        // additive Schwarz).  Where more than two blocks meet along an edge, neighbouring cells around the block stand
        // for cells of different blocks: their quadrilaterals fold (area <= 0) or their centres lie on top of each
        // other or in the wrong order along the normal of the face between them.  The distance of the centres is then
        // the lower limit of fdn (1e-12 m), the face coefficient 1e15, and one such row among 2e5 makes the V-cycle of
        // the block amplify the residual (German Bight, 19 blocks: the eta solve stayed at the limit N 46 with levels
        // of 1e12 m).  These rows are taken out of the V-cycle: no coupling, no correction.  The rows of the system
        // itself (own cells) do not change
        if(c->lev==0 && g>=0 && q->geo_curv==1)
        {
            auto bad_face = [&](int dir, int a, int b)
            {
                const int m = lij(q,a,b), o = dir==1 ? lij(q,a+1,b) : lij(q,a,b+1);
                const double sx = dir==1 ? q->SX1[m] : q->SX2[m];
                const double sy2 = dir==1 ? q->SY1[m] : q->SY2[m];

                // the centre distance along the normal times the face length against the mean area of the two cells
                // (1 on a rectangular grid)
                return (q->XC2D[o]-q->XC2D[m])*sx + (q->YC2D[o]-q->YC2D[m])*sy2 <= 0.05*(fabs(q->AREA2D[m]) + fabs(q->AREA2D[o]));
            };

            auto in = [&](int a, int b) { return a>=0 && b>=0 && a<q->knox && b<q->knoy && q->flagslice4[lij(q,a,b)]>0; };

            int r=0;
            for(int ii=0; ii<q->knox; ++ii)
            for(int jj=0; jj<q->knoy; ++jj)
            if(in(ii,jj))
            {
                if(!rsi_own(g,ii,jj))
                if(q->AREA2D[lij(q,ii,jj)]<=0.0
                || (in(ii+1,jj) && bad_face(1,ii,jj)) || (in(ii-1,jj) && bad_face(1,ii-1,jj))
                || (in(ii,jj+1) && bad_face(2,ii,jj)) || (in(ii,jj-1) && bad_face(2,ii,jj-1)))
                c->fold.push_back(r);
            ++r;
            }
        }

        for(int v=0; v<VNV; ++v)
        {
            slice *s = new slice4(q);
            for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
            for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
            (*s)(ii,jj) = 0.0;
            c->v.push_back(s);
        }

        // level 0: the V-cycle preconditioner of every grid (native: over its ranks; blocks: on their rank)
        if(c->lev==0)
        {
            // not on the Metal GPU whatever N 16 (N 60 1 sets N 16 5): reefmg2D(.., host)
            if(g<0)
            c->mg = new reefmg2D(q,rsipgc,false,true);

            else
            rsi_run(g,[&](){ c->mg = new reefmg2D(q,rsipgc,true,true); });

            // the matrix is fixed over a pass of the wetting and drying iteration (rebuild at its first V-cycle): the
            // V-cycles after the first copy the right-hand side only (the same values as a full copy)
            c->mg->set_keep_matrix(true);

            // the kernels of its levels in the threads of the solve (a V-cycle that is itself one of several jobs
            // runs them in its own thread: rsi_par)
            c->mg->set_par([this](int n, const std::function<void(int)> &f){ rsi_jobs_par(n,f); });

            c->rv = new vec2D(q,max(c->nrow,1));
            c->z = new slice4(q);
        }

        if(c->lev>0)
        {
            reefamr_patch *P0 = P[g];
            c->fx[0].assign(P0->ny,0.0);
            c->fx[1].assign(P0->ny,0.0);
            c->fx[2].assign(sy==1 ? P0->nx : 0,0.0);
            c->fx[3].assign(sy==1 ? P0->nx : 0,0.0);
        }

        rsg.push_back(c);
        if((int)rsi_ix.size()<g+2)
        rsi_ix.resize(g+2,-1);
        rsi_ix[g+1] = (int)rsg.size()-1;
    }

    // the coarse space (G 57) and the rows of the patch multigrids are made per solve
}

// ------------------------------------------------------------------------------------------- fills
// covered cells: the mean of their children (curvilinear grid: area weighted), finest first; the parent may lie on
// another rank (block plans).  At the shoreline the mean of the children with an open face only (a_f > 0 on one of
// their faces): eta of a dry child is its bed level, which would lift the covered cell above the lake at rest and,
// through the slopes of the interpolation, the fine cells around the patch (as the restricted surface of the wet
// children, sfc, of the explicit refinement).  The weights depend on the faces of the step only: the fills of the
// Krylov vectors stay linear
void reefamr::rsi_restrict(int tag, const std::function<slice&(int)> &F)
{
    for(int l=maxlev; l>=1; --l)
    {
    auto compute = [&](reefamr_patch *c, int id, int k, double *v)
             {
                 lexer *pp = c->pp;
                 slice &x = F(id);
                 const int nby = c->ny>>sy;
                 const int i0 = EXT+2*(k/nby), j0 = EY+ychild(k%nby);
                 const rsi_g *g = (id+1<(int)rsi_ix.size() && rsi_ix[id+1]>=0) ? rsg[rsi_ix[id+1]] : nullptr;

                 // the children with an open face
                 double w[2][2] = {{1.0,1.0},{1.0,1.0}};
                 bool all = true, any = false;
                 if(g!=nullptr)
                 for(int u=0; u<2; ++u)
                 for(int d=0; d<=sy; ++d)
                 {
                     const int ii = i0+u, jj = j0+d;
                     slice &ax = *g->R.ax, &ay = *g->R.ay;
                     const bool open = ax(ii-1,jj)>0.0 || ax(ii,jj)>0.0 || (sy==1 && (ay(ii,jj-1)>0.0 || ay(ii,jj)>0.0));
                     w[u][d] = open ? 1.0 : 0.0;
                     all = all && open;
                     any = any || open;
                 }

                 if(!all && any)
                 {
                     double s=0.0, a=0.0;
                     for(int u=0; u<2; ++u)
                     for(int d=0; d<=sy; ++d)
                     {
                         const double A = w[u][d]*(pp->geo_curv==1 ? pp->AREA2D[lij(pp,i0+u,j0+d)] : 1.0);
                         s += A*x(i0+u,j0+d);
                         a += A;
                     }
                     v[0] = s/a;
                     return;
                 }

                 if(pp->geo_curv==1)
                 {
                     double s=0.0, a=0.0;
                     for(int u=0; u<2; ++u)
                     for(int d=0; d<=sy; ++d)
                     {
                         const double A = pp->AREA2D[lij(pp,i0+u,j0+d)];
                         s += A*x(i0+u,j0+d);
                         a += A;
                     }
                     v[0] = a>0.0 ? s/a : 0.0;
                     return;
                 }

                 v[0] = (sy==0) ? 0.5*(x(i0,j0)+x(i0+1,j0)) : 0.25*(x(i0,j0)+x(i0+1,j0)+x(i0,j0+1)+x(i0+1,j0+1));
             };

    // one rank: the blocks in threads (every parent cell has its own block)
    if(rsi_blocks_par(l,[&](reefamr_patch *c, int id, int k)
       {
           double v;
           compute(c,id,k,&v);
           F(c->rgrid[k])(c->ric[k],c->rjc[k]) = v;
       }))
    continue;

    block_up(l,1,tag+l,compute,
             [&](const reefamr_block &B, int key, const double *v)
             {
                 F(B.g)(B.ic,B.jc) = v[0];
             });
    }
}

// linear interpolation of the coarse cell (ic,jc) of grid g into its child in quadrant (ox,oy) (central slopes,
// none across a wall: as sflow_amr::nh_eval).  None across a closed face either (a_f = 0: dry, H_f <= the
// wetting criterion): eta of a dry cell is its bed level, and a slope toward it would give the fine cells around a
// patch at the shoreline a water level above the lake at rest, a gradient on their open faces and a flow
double reefamr::rsi_interp(int g, slice &x, int ic, int jc, int ox, int oy)
{
    lexer *q = glex(g);
    const rsi_g *c = (g+1<(int)rsi_ix.size() && rsi_ix[g+1]>=0) ? rsg[rsi_ix[g+1]] : nullptr;
    const double x0 = x(ic,jc);

    auto val = [&](int a, int b, bool open) { return (q->flagslice4[lij(q,a,b)]<0 || !open) ? x0 : x(a,b); };
    auto ox_ = [&](int a, int b) { return c==nullptr || (*c->R.ax)(a,b)>0.0; };
    auto oy_ = [&](int a, int b) { return c==nullptr || (*c->R.ay)(a,b)>0.0; };

    return x0 + 0.125*(val(ic+1,jc,ox_(ic,jc))-val(ic-1,jc,ox_(ic-1,jc)))*ox
              + 0.125*(val(ic,jc+1,oy_(ic,jc))-val(ic,jc-1,oy_(ic,jc-1)))*oy;
}

// the same without the faces of the eta system (the slopes across every fluid face): the non-hydrostatic correction
// of SFLOW (sflow_amr_sinh.cpp)
double reefamr::rsi_interp(lexer *q, slice &x, int ic, int jc, int ox, int oy)
{
    const double x0 = x(ic,jc);

    auto val = [&](int a, int b) { return q->flagslice4[lij(q,a,b)]<0 ? x0 : x(a,b); };

    return x0 + 0.125*(val(ic+1,jc)-val(ic-1,jc))*ox + 0.125*(val(ic,jc+1)-val(ic,jc-1))*oy;
}

void reefamr::rsi_fill(int tag, const std::function<slice&(int)> &F)
{
    // the cells around the level-0 grids, the ring and the halo of the native grid (without patches the fill of the
    // multi-block solve before this layer)
    if(!rsi_lev)
    {
        xslice(1,tag,[&](int g, int k) -> slice* { return &F(g); });
        return;
    }

    rsi_restrict(tag+10,F);

    const double nan = std::numeric_limits<double>::quiet_NaN();

    if(nblk>0)
    fill_run0(1,tag,
              [&](const reefamr_fill &f, double *v) { v[0] = (f.kind==0) ? F(f.g)(f.si,f.sj) : nan; },
              [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { if(w[0]==w[0]) F(id)(f.di,f.dj) = w[0]; },
              [&](const reefamr_fill &f, const double *w) { if(w[0]==w[0]) F(-1)(f.di,f.dj) = w[0]; });

    native_gc4(F(-1));

    // the cells around the patches, coarse to fine: a patch of the same level, or the coarser level interpolated
    for(int l=1; l<=maxlev; ++l)
    fill_run(l,1,tag+20+l,
             [&](const reefamr_fill &f, double *v)
             {
                 if(f.kind==0)
                 v[0] = F(f.g)(f.si,f.sj);
                 else if(f.kind==1)
                 v[0] = rsi_interp(f.g,F(f.g),f.si,f.sj,f.ox,f.oy);
                 else
                 v[0] = 0.0;
             },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { F(id)(f.di,f.dj) = w[0]; });
}

// Krylov vector v of all grids
void reefamr::rsi_fillv(int v, bool all)
{
    auto F = [&](int g) -> slice&
    {
        for(auto c : rsg)
        if(c->g==g)
        return *c->v[v];
        return *rsg[0]->v[v];
    };

    if(all)
    {
        rsi_fill(7620,F);
        return;
    }

    // the level-0 grids only (the level-0 part of the preconditioner)
    xslice(1,7620,[&](int g, int k) -> slice* { return &F(g); });
}

// ------------------------------------------------------------------------------------------- operator
// y = A x on the own rows of the level-0 grids, the cells around them from the level-0 fill (no patch values)
void reefamr::rsi_rows0(int x, int y)
{
    rsi_fillv(x,!rsi_lev ? true : false);

    // the rows of the grids in threads (in pieces: rsi_rows_par)
    rsi_rows_par(true,false,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const matrix2D &M = c->R.e->mat();
        slice &X = *c->v[x];
        slice &Y = *c->v[y];
        const vector<int> &r = c->own;

        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=r[q], jj=r[q+1], n=r[q+2];

            Y(ii,jj) = M.p[n]*X(ii,jj) + M.n[n]*X(ii+1,jj) + M.s[n]*X(ii-1,jj)
                     + M.w[n]*X(ii,jj+1) + M.e[n]*X(ii,jj-1);
        }
    });
}

void reefamr::rsi_apply(int x, int y)
{
    if(!rsi_lev)
    {
        rsi_rows0(x,y);
        return;
    }

    rsi_fillv(x,true);

    // the leaf rows; the covered rows are 0 (the rows in threads, in pieces)
    rsi_rows_par(false,false,[&](rsi_g *c, size_t q0, size_t q1)
    {
        slice &Y = *c->v[y];
        for(size_t q=q0; q<q1; q+=3)
        Y(c->own[q],c->own[q+1]) = 0.0;
    });

    rsi_rows_par(false,true,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const matrix2D &M = c->R.e->mat();
        slice &X = *c->v[x];
        slice &Y = *c->v[y];
        const vector<int> &r = c->leaf;

        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=r[q], jj=r[q+1], n=r[q+2];

            Y(ii,jj) = M.p[n]*X(ii,jj) + M.n[n]*X(ii+1,jj) + M.s[n]*X(ii-1,jj)
                     + M.w[n]*X(ii,jj+1) + M.e[n]*X(ii,jj-1);
        }
    });

    // the coarse faces next to the patches: the mean of the fine a-fluxes a_f (x_R - x_L) instead of the coarse one
    rsm_begin(1);

    for(auto c : rsg)
    {
        if(c->lev==0)
        continue;

        reefamr_patch *P0 = P[c->g];
        slice &X = *c->v[x];
        slice &ax = *c->R.ax;
        slice &ay = *c->R.ay;
        const int il = EXT-1, ih = EXT+P0->nx-1, jl = EY-1, jh = EY+P0->ny-1;

        for(int r=0; r<P0->ny; ++r)
        {
            const int jj = EY+r;
            *rsm_slot(c->g,0,r) = ax(il,jj)*(X(il+1,jj) - X(il,jj));
            *rsm_slot(c->g,1,r) = ax(ih,jj)*(X(ih+1,jj) - X(ih,jj));
        }

        if(sy==1)
        for(int r=0; r<P0->nx; ++r)
        {
            const int ii = EXT+r;
            *rsm_slot(c->g,2,r) = ay(ii,jl)*(X(ii,jl+1) - X(ii,jl));
            *rsm_slot(c->g,3,r) = ay(ii,jh)*(X(ii,jh+1) - X(ii,jh));
        }
    }

    for(int l=maxlev; l>=1; --l)
    rsm_send(l,8600);

    for(auto c : rsg)
    {
        lexer *q = c->q;
        const matrix2D &M = c->R.e->mat();
        slice &X = *c->v[x];
        slice &Y = *c->v[y];
        const bool cv = (q->geo_curv==1);

        // the geometry factor of a face of a cell (the face length over the cell area)
        auto geo = [&](int dir, int fi, int fj, int ci, int cj)
        {
            if(cv)
            return (dir==1 ? q->LEN1[lij(q,fi,fj)] : q->LEN2[lij(q,fi,fj)])/q->AREA2D[lij(q,ci,cj)];
            return dir==1 ? 1.0/q->DXN[ci+marge] : 1.0/q->DYN[cj+marge];
        };

        auto isolated = [&](int n) { return M.n[n]==0.0 && M.s[n]==0.0 && M.w[n]==0.0 && M.e[n]==0.0; };

        rsm_take(c->g,[&](int dir, int fi, int fj, const double *v, int sgn)
        {
            const double F = sgn*v[0];
            const int ai = fi, aj = fj;                         // the cell on the low side of the face
            const int bi = dir==1 ? fi+1 : fi, bj = dir==1 ? fj : fj+1;   // ... on the high side
            const int ka = c->kind[lij(q,ai,aj)];
            const int kb = c->kind[lij(q,bi,bj)];

            if(ka>=0 && !isolated(ka))
            {
                const double co = (dir==1) ? M.n[ka] : M.w[ka];
                Y(ai,aj) += -geo(dir,fi,fj,ai,aj)*F - co*(X(bi,bj) - X(ai,aj));
            }

            if(kb>=0 && !isolated(kb))
            {
                const double co = (dir==1) ? M.s[kb] : M.e[kb];
                Y(bi,bj) += geo(dir,fi,fj,bi,bj)*F - co*(X(ai,aj) - X(bi,bj));
            }
        });
    }
}

double reefamr::rsi_dot(int a, int b)
{
    // the sum of every grid (in threads), then the grids in their order: the same for any number of threads
    std::vector<double> part(rsg.size(),0.0);
    std::vector<int> at(rsg.size());
    for(size_t k=0; k<rsg.size(); ++k)
    at[k] = int(k);

    rsi_par((int)rsg.size(),rsi_threads((int)rsg.size(),p0->mpi_size),p0->mpirank,[&](int k)
    {
        rsi_g *c = rsg[at[k]];
        slice &A = *c->v[a];
        slice &B = *c->v[b];
        const vector<int> &w = c->leaf;
        double s=0.0;

        for(size_t q=0; q<w.size(); q+=3)
        s += A(w[q],w[q+1])*B(w[q],w[q+1]);

        part[k] = s;
    });

    double s=0.0;
    for(double v : part)
    s += v;

    double r=0.0;
    MPI_Allreduce(&s,&r,1,MPI_DOUBLE,MPI_SUM,rsipgc->mpi_comm);
    return r;
}

// the vector operations of reefamr_bicgstab over the leaf cells
void reefamr::rsi_opstart()
{
    rsi_rows_par(false,true,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const vector<int> &w = c->leaf;
        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=w[q], jj=w[q+1];
            const double r = (*c->v[VB])(ii,jj) - (*c->v[VVV])(ii,jj);
            (*c->v[VR])(ii,jj) = r;
            (*c->v[VRH])(ii,jj) = r;
            (*c->v[VPV])(ii,jj) = 0.0;
            (*c->v[VVV])(ii,jj) = 0.0;
        }
    });
}

void reefamr::rsi_op_p(double beta, double om)
{
    rsi_rows_par(false,true,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const vector<int> &w = c->leaf;
        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=w[q], jj=w[q+1];
            (*c->v[VPV])(ii,jj) = (*c->v[VR])(ii,jj) + beta*((*c->v[VPV])(ii,jj) - om*(*c->v[VVV])(ii,jj));
        }
    });
}

void reefamr::rsi_op_s(double alp)
{
    rsi_rows_par(false,true,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const vector<int> &w = c->leaf;
        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=w[q], jj=w[q+1];
            (*c->v[VS])(ii,jj) = (*c->v[VR])(ii,jj) - alp*(*c->v[VVV])(ii,jj);
        }
    });
}

void reefamr::rsi_op_x(double alp, double om)
{
    rsi_rows_par(false,true,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const vector<int> &w = c->leaf;
        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=w[q], jj=w[q+1];
            (*c->v[VX])(ii,jj) += alp*(*c->v[VPH])(ii,jj) + om*(*c->v[VSH])(ii,jj);
            (*c->v[VR])(ii,jj) = (*c->v[VS])(ii,jj) - om*(*c->v[VT])(ii,jj);
        }
    });
}

void reefamr::rsi_restart()
{
    rsi_rows_par(false,true,[&](rsi_g *c, size_t q0, size_t q1)
    {
        const vector<int> &w = c->leaf;
        for(size_t q=q0; q<q1; q+=3)
        {
            const int ii=w[q], jj=w[q+1];
            (*c->v[VRH])(ii,jj) = (*c->v[VR])(ii,jj);
            (*c->v[VPV])(ii,jj) = 0.0;
            (*c->v[VVV])(ii,jj) = 0.0;
        }
    });
}

// ------------------------------------------------------------------------------------------- preconditioner
// G 57: the two-level preconditioner of the level-0 grids, the coarse correction zc = P Ac^-1 R r first, then the
// V-cycles of the grids on the remaining residual r - A zc: z = zc + RAS(r - A zc); without G 57 the V-cycles alone;
// with patches the FAC sweep over the levels follows
void reefamr::rsi_prec(int r, int z)
{
    if(rsi_lev)
    {
    rsi_tick k(RP_RESTRICT);
    rsi_restrict(8610,[&](int g) -> slice& { for(auto c : rsg) if(c->g==g) return *c->v[r]; return *rsg[0]->v[r]; });
    }

    if(rsics_n<=0)
    {
    rsi_tick k(RP_RAS);
    rsi_ras(r,z);
    }

    else
    {
        rsi_cs_correct(r,VZC);
        rsi_rows0(VZC,VAZ);

        for(auto c : rsg)
        {
            if(c->lev>0)
            continue;
            slice &R = *c->v[r];
            slice &RT = *c->v[VRT];
            slice &AZ = *c->v[VAZ];
            const vector<int> &w = c->own;
            for(size_t k=0; k<w.size(); k+=3)
            RT(w[k],w[k+1]) = R(w[k],w[k+1]) - AZ(w[k],w[k+1]);
        }

        rsi_ras(VRT,z);

        for(auto c : rsg)
        {
            if(c->lev>0)
            continue;
            slice &Z = *c->v[z];
            slice &ZC = *c->v[VZC];
            const vector<int> &w = c->own;
            for(size_t k=0; k<w.size(); k+=3)
            Z(w[k],w[k+1]) += ZC(w[k],w[k+1]);
        }
    }

    if(!rsi_lev)
    return;

    // FAC: level by level the correction interpolated into the patches, then the patch-local corrections of the
    // residual it leaves (covered cells included: they carry the correction of the next finer level)
    auto Zf = [&](int g) -> slice& { for(auto c : rsg) if(c->g==g) return *c->v[z]; return *rsg[0]->v[z]; };

    // the level-0 correction around the level-0 grids
    {
    rsi_tick k(RP_LFILL);
    xslice(1,8620,[&](int g, int k) -> slice* { return &Zf(g); });
    }

    for(int l=1; l<=maxlev; ++l)
    {
        {
        rsi_tick k(RP_PROLONG);
        rsi_prolong(l,z);
        }

        auto fill_l = [&]()
        {
            fill_run(l,1,8640+l,
                     [&](const reefamr_fill &f, double *v)
                     {
                         if(f.kind==0)
                         v[0] = Zf(f.g)(f.si,f.sj);
                         else if(f.kind==1)
                         v[0] = rsi_interp(f.g,Zf(f.g),f.si,f.sj,f.ox,f.oy);
                         else
                         v[0] = 0.0;
                     },
                     [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { Zf(id)(f.di,f.dj) = w[0]; });
        };

        {
        rsi_tick k(RP_LFILL);
        fill_l();
        }

        const int npass = (l<(int)nlevg.size() && nlevg[l]>1) ? RSPASS : 1;
        for(int pass=0; pass<npass; ++pass)
        {
            if(pass>0)
            {
            rsi_tick k(RP_LFILL);
            fill_l();
            }

            rsi_tick kv(RP_LVC);

            for(auto c : rsg)
            {
                if(c->lev!=l)
                continue;

                reefamr_patch *P0 = P[c->g];
                lexer *pp = c->q;
                const matrix2D &M = c->R.e->mat();
                slice &Z = *c->v[z];
                slice &R = *c->v[r];
                sc_level &L = c->pmg->fine();

                // the rows of the patch in threads, in pieces of about 16 000 cells (every cell alone)
                const int rch = std::max(16,16384/std::max(P0->ny,1));
                const int nch = (P0->nx+rch-1)/rch;

                rsi_jobs_par(nch,[&](int ch)
                {
                for(int ii=EXT+rch*ch; ii<std::min(EXT+P0->nx,EXT+rch*ch+rch); ++ii)
                for(int jj=EY; jj<EY+P0->ny; ++jj)
                {
                    const long qd = L.idx(ii-EXT,jj-EY,0);
                    L.u[qd] = 0.0;
                    L.f[qd] = 0.0;
                    if(L.act[qd]==0)
                    continue;
                    const int n = c->rowof[lij(pp,ii,jj)];
                    if(n<0)
                    continue;
                    const double az = M.p[n]*Z(ii,jj) + M.n[n]*Z(ii+1,jj) + M.s[n]*Z(ii-1,jj) + M.w[n]*Z(ii,jj+1) + M.e[n]*Z(ii,jj-1);
                    L.f[qd] = R(ii,jj) - az;
                }
                });

                if(sy==0)
                c->xz.solve(L,L.f,L.u);
                else
                if(c->tl.empty())
                c->pmg->vcycle(0,1,1);

                // the tiles (REEF3D_SI_TILE): the residual on the box of a tile, its V-cycle, the correction on its own part
                else
                rsi_jobs_par((int)c->tl.size(),[&](int k)
                {
                    rsi_g::tile &t = c->tl[k];
                    sc_level &T = t.mg->fine();

                    for(int ii=t.a0; ii<t.a1; ++ii)
                    for(int jj=t.b0; jj<t.b1; ++jj)
                    {
                        const long qt = T.idx(ii-t.a0,jj-t.b0,0);
                        T.u[qt] = 0.0;
                        T.f[qt] = T.act[qt] ? L.f[L.idx(ii-EXT,jj-EY,0)] : 0.0;
                    }

                    t.mg->vcycle(0,1,1);

                    for(int ii=t.o0; ii<t.o1; ++ii)
                    for(int jj=t.p0; jj<t.p1; ++jj)
                    L.u[L.idx(ii-EXT,jj-EY,0)] = T.u[T.idx(ii-t.a0,jj-t.b0,0)];
                });

                rsi_jobs_par(nch,[&](int ch)
                {
                for(int ii=EXT+rch*ch; ii<std::min(EXT+P0->nx,EXT+rch*ch+rch); ++ii)
                for(int jj=EY; jj<EY+P0->ny; ++jj)
                {
                    const long qd = L.idx(ii-EXT,jj-EY,0);
                    if(L.act[qd])
                    Z(ii,jj) += L.u[qd];
                }
                });
            }
        }
    }
}

void reefamr::rsi_ras(int r, int z)
{
    // one V-cycle per level-0 grid on the residual of its own rows (zero on the cells around it), the result on its
    // own rows: restricted additive Schwarz over the grids with a multigrid subdomain solve

    // the V-cycles on a device (rsi_vdev): all grids at once
    if(rsi_vdev)
    {
        std::vector<rsi_vjob> jobs;

        for(auto c : rsg)
        {
            if(c->lev>0)
            continue;

            slice &R = *c->v[r];
            vec2D &rv = *c->rv;
            const vector<int> &w = c->own;

            std::fill(rv.V.begin(),rv.V.end(),0.0);
            for(size_t k=0; k<w.size(); k+=3)
            rv.V[w[k+2]] = R(w[k],w[k+1]);

            jobs.push_back(rsi_vjob{c->g,c->q,&c->R.e->mat(),c->rebuild!=0,&rv,c->z});
        }

        if(rsi_vdev(jobs))
        {
            for(auto c : rsg)
            {
                if(c->lev>0)
                continue;

                c->rebuild = 0;
                slice &Z = *c->v[z];
                const vector<int> &w = c->own;
                for(size_t k=0; k<w.size(); k+=3)
                Z(w[k],w[k+1]) = (*c->z)(w[k],w[k+1]);
            }
            return;
        }
    }

    // one grid: the residual into its right-hand side, the V-cycle, the result on its own rows
    auto cycle = [&](rsi_g *c, bool local)
    {
        const int g = c->g;
        lexer *q = c->q;
        matrix2D &M = const_cast<matrix2D&>(c->R.e->mat());
        slice &R = *c->v[r];
        slice &Z = *c->v[z];
        vec2D &rv = *c->rv;
        const vector<int> &w = c->own;

        std::fill(rv.V.begin(),rv.V.end(),0.0);
        for(size_t k=0; k<w.size(); k+=3)
        rv.V[w[k+2]] = R(w[k],w[k+1]);

        if(g<0 || local)
        c->mg->vcycle(q,rsipgc,*c->z,M,rv,c->rebuild);

        else
        rsi_run(g,[&](){ c->mg->vcycle(q,rsipgc,*c->z,M,rv,c->rebuild); });

        c->rebuild = 0;

        for(size_t k=0; k<w.size(); k+=3)
        Z(w[k],w[k+1]) = (*c->z)(w[k],w[k+1]);
    };

    // a tile of a grid (REEF3D_SI_TILE, rsi_tiles): the residual on its box, its V-cycle, the result on its own part
    auto tcycle = [&](rsi_g *c, int k)
    {
        rsi_g::tile &t = c->tl[k];
        lexer *q = c->q;
        slice &R = *c->v[r];
        slice &Z = *c->v[z];
        sc_level &L = t.mg->fine();

        for(int ii=t.a0; ii<t.a1; ++ii)
        for(int jj=t.b0; jj<t.b1; ++jj)
        {
            const long qd = L.idx(ii-t.a0,jj-t.b0,0);
            L.u[qd] = 0.0;
            L.f[qd] = L.act[qd] ? R(ii,jj) : 0.0;
        }

        t.mg->vcycle(0,1,1);

        for(int ii=t.o0; ii<t.o1; ++ii)
        for(int jj=t.p0; jj<t.p1; ++jj)
        if(c->rowof[lij(q,ii,jj)]>=0)
        Z(ii,jj) = L.u[L.idx(ii-t.a0,jj-t.b0,0)];
    };

    // the grids whose V-cycle makes no MPI call (no rebuild, no neighbour ranks: reefmg2D::cycle_local) and the tiles
    // in threads, the others here, one after the other (a rebuild coarsens, with reductions)
    std::vector<std::pair<rsi_g*,int>> par;

    for(auto c : rsg)
    {
        if(c->lev>0)
        continue;

        if(!c->tl.empty())
        for(size_t k=0; k<c->tl.size(); ++k)
        par.push_back({c,(int)k});

        else
        if(!c->rebuild && c->mg->cycle_local(c->R.e->mat()))
        par.push_back({c,-1});
        else
        cycle(c,false);
    }

    if(par.empty())
    return;

    const int nt = rsi_threads((int)par.size(),p0->mpi_size);

    // the largest grid first (it bounds the time)
    std::stable_sort(par.begin(),par.end(),[](const std::pair<rsi_g*,int> &a, const std::pair<rsi_g*,int> &b)
                     { const long na = a.second<0 ? a.first->nrow : 0, nb = b.second<0 ? b.first->nrow : 0; return na>nb; });

    rsi_par((int)par.size(),nt,p0->mpirank,[&](int k){ if(par[k].second<0) cycle(par[k].first,true); else tcycle(par[k].first,par[k].second); });
}

// the eta system of the level-0 grids on a device (rsi_kdev, single precision) as iterative refinement: r = b - A x in
// double on the host, A d = r on the device to the reduction that brings |r| to N 44 |b| (at least REEF3D_SI_KTOL,
// default 1e-6, the limit of single precision), x += d, again from the new residual.  VVV = A x on entry.  True if |r|
// <= N 44 |b|; false if the device failed or a correction did not halve |r| (x and VVV hold the last state: the host's
// BiCGStab goes on from there)
bool reefamr::rsi_ksolve(lexer *p, double &bn, double &rn, int &iter)
{
    static const double ktol = [](){ const char *e = getenv("REEF3D_SI_KTOL"); return (e && atof(e)>0.0) ? atof(e) : 1.0e-6; }();

    std::vector<rsi_kgrid> G;
    for(auto c : rsg)
    if(c->lev==0)
    G.push_back(rsi_kgrid{c->g,c->q,&c->R.e->mat(),&c->own,c->v[VR],c->v[VPH]});

    auto resid = [&]()
    {
        rsi_rows_par(false,false,[&](rsi_g *c, size_t q0, size_t q1)
        {
            const vector<int> &w = c->own;
            for(size_t q=q0; q<q1; q+=3)
            (*c->v[VR])(w[q],w[q+1]) = (*c->v[VB])(w[q],w[q+1]) - (*c->v[VVV])(w[q],w[q+1]);
        });
        return sqrt(rsi_dot(VR,VR));
    };

    bn = sqrt(rsi_dot(VB,VB));
    rn = resid();

    for(int k=0; k<4 && bn>0.0 && rn>p->N44*bn && iter<p->N46; ++k)
    {
        double rel = 1.0;
        double tq = rprof().on ? rsi_prof::now() : 0.0;
        const int n = rsi_kdev(G,k==0,std::max(p->N44*bn/rn,ktol),p->N46-iter,rel);
        if(rprof().on) rprof().t[RP_KDEV] += rsi_prof::now()-tq;

        if(n<0)
        {
        ++rsi_kfall;
        return false;
        }

        iter += n;

        rsi_rows_par(false,false,[&](rsi_g *c, size_t q0, size_t q1)
        {
            const vector<int> &w = c->own;
            for(size_t q=q0; q<q1; q+=3)
            (*c->v[VX])(w[q],w[q+1]) += (*c->v[VPH])(w[q],w[q+1]);
        });

        tq = rprof().on ? rsi_prof::now() : 0.0;
        rsi_apply(VX,VVV);
        if(rprof().on) rprof().t[RP_APPLY] += rsi_prof::now()-tq;

        const double r1 = resid();
        const bool slow = !(r1<0.5*rn);
        rn = r1;

        if(slow && rn>p->N44*bn)
        {
        ++rsi_kfall;
        return false;
        }
    }

    if(bn>0.0 && rn>p->N44*bn)
    {
    ++rsi_kfall;
    return false;
    }
    return true;
}

// the coarse correction of vector v into the interior of the level-l patches (from the parent of every 2x2 block, on
// its rank, linear interpolation)
void reefamr::rsi_prolong(int l, int v)
{
    auto Vf = [&](int g) -> slice& { for(auto c : rsg) if(c->g==g) return *c->v[v]; return *rsg[0]->v[v]; };

    for(int id : lev[l])
    {
        reefamr_patch *c = P[id];
        slice &x = Vf(id);
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        x(ii,jj) = 0.0;
    }

    // one rank: the blocks in threads (every block its own children)
    if(rsi_blocks_par(l,[&](reefamr_patch *q, int n, int kb)
       {
           const int g = q->rgrid[kb], ic = q->ric[kb], jc = q->rjc[kb];
           slice &xc = Vf(g);
           slice &x = Vf(n);
           const int nby = q->ny>>sy;
           const int bi = kb/nby, bj = kb%nby;
           double w[4];
           for(int a=0;a<2;++a)
           for(int d=0;d<=sy;++d)
           w[2*a+d] = rsi_interp(g,xc,ic,jc,a==0 ? -1 : 1,(sy==0) ? 0 : (d==0 ? -1 : 1));
           for(int a=0;a<2;++a)
           for(int d=0;d<=sy;++d)
           x(EXT+2*bi+a,EY+ychild(bj)+d) = w[2*a+d];
       }))
    return;

    block_down(l,4,8660+l,
               [&](const reefamr_block &B, int key, double *w)
               {
                   for(int a=0;a<2;++a)
                   for(int d=0;d<=sy;++d)
                   w[2*a+d] = rsi_interp(B.g,Vf(B.g),B.ic,B.jc,a==0 ? -1 : 1,(sy==0) ? 0 : (d==0 ? -1 : 1));
               },
               [&](reefamr_patch *q, int n, int kb, const double *w)
               {
                   slice &x = Vf(n);
                   const int nby = q->ny>>sy;
                   const int bi = kb/nby, bj = kb%nby;
                   for(int a=0;a<2;++a)
                   for(int d=0;d<=sy;++d)
                   x(EXT+2*bi+a,EY+ychild(bj)+d) = w[2*a+d];
               });
}

// the patch multigrids of this pass: the rows of every patch (own cells, covered cells included), no coupling across
// the box (the correction is 0 there)
void reefamr::rsi_pmg()
{
    for(auto c : rsg)
    {
        if(c->lev==0)
        continue;

        reefamr_patch *P0 = P[c->g];
        lexer *pp = c->q;
        const matrix2D &M = c->R.e->mat();

        if(c->pmg==nullptr)
        {
            c->pmg = new reefmg_core;
            c->pmg->set_precision(64);
            // the ordering of the sweeps as the V-cycles of level 0 (N 12 2: red-black, in threads)
            c->pmg->set_ordering(p0->N12==2 ? 1 : 0);
            c->pmg->set_par([this](int n, const std::function<void(int)> &f){ rsi_jobs_par(n,f); });
            if(!c->pmg->setup(MPI_COMM_SELF,P0->nx,P0->ny,1,P0->nx,P0->ny,0,pp->DXN+marge+EXT-1,pp->DYN+marge+EY-1))
            cout<<"REEFAMR semi-implicit: patch multigrid "<<c->pmg->err()<<endl;
        }

        sc_level &L = c->pmg->fine();
        std::fill(L.p.begin(),L.p.end(),0.0);
        std::fill(L.n.begin(),L.n.end(),0.0); std::fill(L.s.begin(),L.s.end(),0.0);
        std::fill(L.w.begin(),L.w.end(),0.0); std::fill(L.e.begin(),L.e.end(),0.0);
        std::fill(L.t.begin(),L.t.end(),0.0); std::fill(L.b.begin(),L.b.end(),0.0);
        std::fill(L.u.begin(),L.u.end(),0.0); std::fill(L.f.begin(),L.f.end(),0.0);
        std::fill(L.act.begin(),L.act.end(),0);

        // fill the inactive cells (solids) with identity rows
        for(int ii=EXT; ii<EXT+P0->nx; ++ii)
        for(int jj=EY; jj<EY+P0->ny; ++jj)
        L.p[L.idx(ii-EXT,jj-EY,0)] = 1.0;

        double ldx = 0.0;
        auto inner = [&](int ii, int jj) { return ii>=EXT && ii<EXT+P0->nx && jj>=EY && jj<EY+P0->ny; };

        for(size_t q=0; q<c->own.size(); q+=3)
        {
            const int ii=c->own[q], jj=c->own[q+1], n=c->own[q+2];
            const long qd = L.idx(ii-EXT,jj-EY,0);

            double cf[4] = {M.n[n],M.s[n],M.w[n],M.e[n]};
            const int di[4]={1,-1,0,0}, dj[4]={0,0,1,-1};
            for(int d=0; d<4; ++d)
            {
                const int a = ii+di[d], b = jj+dj[d];
                if(!inner(a,b) || pp->flagslice4[lij(pp,a,b)]<0)
                cf[d] = 0.0;
            }

            const double mp = M.p[n];
            const double react = mp+M.n[n]+M.s[n]+M.w[n]+M.e[n];
            const double diff = fabs(cf[0])+fabs(cf[1])+fabs(cf[2])+fabs(cf[3]);
            if(react>1.0e-12*fabs(mp))
            ldx = MAX(ldx,sqrt(diff/(4.0*react)));

            L.p[qd]=mp; L.n[qd]=cf[0]; L.s[qd]=cf[1]; L.w[qd]=cf[2]; L.e[qd]=cf[3];
            L.act[qd]=1;
        }

        const int need = 2 + (int)ceil(log2(ldx>1.0 ? ldx : 1.0));
        c->pmg->set_active_levels(need);

        // with tiles the patch multigrid only holds the residual and the correction
        if(sy==0)
        c->xz.factor(L,64);
        else
        if(c->tl.empty())
        c->pmg->coarsen();
    }
}

// ---- REEF3D_SI_TILE=<n>: the V-cycle of a large grid (level 0: of the RAS; a patch: of the FAC sweep) in tiles of
// n x n own cells with an overlap of REEF3D_SI_TILE_OV cells (2), every tile its own multigrid on the rows of its box
// (zero outside it), the result on the own part of every tile: restricted additive Schwarz over the tiles, the tiles
// in the threads of the solve.  The
// tiles are fixed by their size, not by the threads: the result does not depend on the number of threads.  One rank, a
// grid with more than one tile in i or j, more than one cell in y.
void reefamr::rsi_tiles()
{
    if(rsi_tile<0)
    {
        const char *e = getenv("REEF3D_SI_TILE");
        rsi_tile = e ? std::max(0,atoi(e)) : 0;
        const char *o = getenv("REEF3D_SI_TILE_OV");
        rsi_tile_ov = o ? std::max(0,atoi(o)) : 2;
        if(rsi_tile>0 && rsi_tile<8)
        rsi_tile = 8;
        if(rsi_tile>0 && p0->mpirank==0)
        cout<<"REEFAMR semi-implicit: the V-cycles of the level-0 grids in tiles of "<<rsi_tile<<" x "<<rsi_tile<<" cells, overlap "<<rsi_tile_ov<<endl;
    }

    if(rsi_tile==0 || p0->mpi_size>1 || sy==0)
    return;

    std::vector<std::pair<rsi_g*,int>> jobs;

    for(auto c : rsg)
    {
        if(c->own.empty())
        continue;

        // the tiles of the box of the own cells (a patch: its cells inside the box)
        if(c->tl.empty())
        {
            int i0=INT_MAX, i1=INT_MIN, j0=INT_MAX, j1=INT_MIN;
            for(size_t q=0; q<c->own.size(); q+=3)
            {
                i0 = std::min(i0,c->own[q]); i1 = std::max(i1,c->own[q]+1);
                j0 = std::min(j0,c->own[q+1]); j1 = std::max(j1,c->own[q+1]+1);
            }
            const int ni = (i1-i0+rsi_tile-1)/rsi_tile, nj = (j1-j0+rsi_tile-1)/rsi_tile;
            if(ni*nj<2)
            continue;

            lexer *q = c->q;
            for(int a=0; a<ni; ++a)
            for(int b=0; b<nj; ++b)
            {
                rsi_g::tile t;
                t.o0 = i0 + (a*(i1-i0))/ni;  t.o1 = i0 + ((a+1)*(i1-i0))/ni;
                t.p0 = j0 + (b*(j1-j0))/nj;  t.p1 = j0 + ((b+1)*(j1-j0))/nj;
                t.a0 = std::max(i0,t.o0-rsi_tile_ov); t.a1 = std::min(i1,t.o1+rsi_tile_ov);
                t.b0 = std::max(j0,t.p0-rsi_tile_ov); t.b1 = std::min(j1,t.p1+rsi_tile_ov);
                t.mg = new reefmg_core;
                t.mg->set_precision(64);
                t.mg->set_ordering(p0->N12==2 ? 1 : 0);
                const int nx = t.a1-t.a0, ny = t.b1-t.b0;
                if(!t.mg->setup(MPI_COMM_SELF,nx,ny,1,nx,ny,0,q->DXN+marge+t.a0-1,q->DYN+marge+t.b0-1))
                cout<<"REEFAMR semi-implicit: tile multigrid "<<t.mg->err()<<endl;
                c->tl.push_back(t);
            }
        }

        for(size_t k=0; k<c->tl.size(); ++k)
        jobs.push_back({c,(int)k});
    }

    // the rows of every tile: the couplings inside its box, identity rows on the cells without a row
    rsi_jobs_par((int)jobs.size(),[&](int jb)
    {
        rsi_g *c = jobs[jb].first;
        rsi_g::tile &t = c->tl[jobs[jb].second];
        lexer *q = c->q;
        const matrix2D &M = c->R.e->mat();
        sc_level &L = t.mg->fine();

        std::fill(L.p.begin(),L.p.end(),0.0);
        std::fill(L.n.begin(),L.n.end(),0.0); std::fill(L.s.begin(),L.s.end(),0.0);
        std::fill(L.w.begin(),L.w.end(),0.0); std::fill(L.e.begin(),L.e.end(),0.0);
        std::fill(L.t.begin(),L.t.end(),0.0); std::fill(L.b.begin(),L.b.end(),0.0);
        std::fill(L.u.begin(),L.u.end(),0.0); std::fill(L.f.begin(),L.f.end(),0.0);
        std::fill(L.act.begin(),L.act.end(),0);

        auto row = [&](int a, int b) { return (a>=t.a0 && a<t.a1 && b>=t.b0 && b<t.b1) ? c->rowof[lij(q,a,b)] : -1; };

        double ldx = 0.0;
        for(int ii=t.a0; ii<t.a1; ++ii)
        for(int jj=t.b0; jj<t.b1; ++jj)
        {
            const long qd = L.idx(ii-t.a0,jj-t.b0,0);
            const int n = row(ii,jj);
            if(n<0)
            {
            L.p[qd] = 1.0;
            continue;
            }

            double cf[4] = {M.n[n],M.s[n],M.w[n],M.e[n]};
            const int di[4]={1,-1,0,0}, dj[4]={0,0,1,-1};
            for(int d=0; d<4; ++d)
            if(row(ii+di[d],jj+dj[d])<0)
            cf[d] = 0.0;

            const double mp = M.p[n];
            const double react = mp+M.n[n]+M.s[n]+M.w[n]+M.e[n];
            const double diff = fabs(cf[0])+fabs(cf[1])+fabs(cf[2])+fabs(cf[3]);
            if(react>1.0e-12*fabs(mp))
            ldx = MAX(ldx,sqrt(diff/(4.0*react)));

            L.p[qd]=mp; L.n[qd]=cf[0]; L.s[qd]=cf[1]; L.w[qd]=cf[2]; L.e[qd]=cf[3];
            L.act[qd]=1;
        }

        t.mg->set_active_levels(2 + (int)ceil(log2(ldx>1.0 ? ldx : 1.0)));
        t.mg->coarsen();
    });
}

// ---- G 57: the coarse space of the eta solve across the level-0 grids (native grid and blocks): aggregates of
// G 57 x G 57 own columns of every grid, the Galerkin operator of the piecewise constant prolongation (the rows
// summed over the aggregates), factorised on every rank
void reefamr::rsi_cs_build()
{
    rsics_n = 0;
    const int csw = p0->G57;
    if(csw<=0 || nblk==0)
    return;

    if(rsics==nullptr)
    rsics = new rsi_csi;

    // the aggregates of the own rows, numbered over the ranks
    int nloc = 0;
    for(auto c : rsg)
    {
        if(c->lev>0)
        continue;
        lexer *q = c->q;
        slice &AG = *c->v[VAG];
        for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
        for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
        AG(ii,jj) = -1.0;

        std::map<long,int> ids;
        const vector<int> &w = c->own;
        for(size_t k=0; k<w.size(); k+=3)
        {
            const long key = long(w[k]/csw)*100000L + long(w[k+1]/csw);
            auto it = ids.find(key);
            if(it==ids.end())
            it = ids.emplace(key,nloc++).first;
            AG(w[k],w[k+1]) = it->second;
        }
    }

    int off = 0;
    MPI_Exscan(&nloc,&off,1,MPI_INT,MPI_SUM,reef3d_comm());
    if(p0->mpirank==0)
    off = 0;
    int ntot = 0;
    MPI_Allreduce(&nloc,&ntot,1,MPI_INT,MPI_SUM,reef3d_comm());

    for(auto c : rsg)
    {
        if(c->lev>0)
        continue;
        slice &AG = *c->v[VAG];
        const vector<int> &w = c->own;
        for(size_t k=0; k<w.size(); k+=3)
        AG(w[k],w[k+1]) += off;
    }

    // the aggregates of the cells around the blocks, of the ring and of the halo
    rsi_fillv(VAG,false);

    // the coarse operator
    std::map<std::pair<int,int>,double> T;
    for(auto c : rsg)
    {
        if(c->lev>0)
        continue;
        const matrix2D &M = c->R.e->mat();
        slice &AG = *c->v[VAG];
        const vector<int> &w = c->own;
        for(size_t k=0; k<w.size(); k+=3)
        {
            const int ii=w[k], jj=w[k+1], n=w[k+2];
            const int I = int(AG(ii,jj));
            T[{I,I}] += M.p[n];
            const double cf[4] = {M.n[n],M.s[n],M.w[n],M.e[n]};
            const double an[4] = {AG(ii+1,jj),AG(ii-1,jj),AG(ii,jj+1),AG(ii,jj-1)};
            for(int m=0; m<4; ++m)
            if(cf[m]!=0.0 && an[m]>=0.0 && an[m]==an[m])
            T[{I,int(an[m])}] += cf[m];
        }
    }

    vector<int> ti, tj;
    vector<double> tv;
    for(auto &e : T)
    {
        ti.push_back(e.first.first);
        tj.push_back(e.first.second);
        tv.push_back(e.second);
    }
    const int np = p0->mpi_size;
    int nt = int(tv.size());
    vector<int> cnt(np), dsp(np,0);
    MPI_Allgather(&nt,1,MPI_INT,&cnt[0],1,MPI_INT,reef3d_comm());
    for(int r=1; r<np; ++r)
    dsp[r] = dsp[r-1] + cnt[r-1];
    const int nall = dsp[np-1] + cnt[np-1];
    vector<int> ai(MAX(nall,1)), aj(MAX(nall,1));
    vector<double> av(MAX(nall,1));
    MPI_Allgatherv(ti.data(),nt,MPI_INT,&ai[0],&cnt[0],&dsp[0],MPI_INT,reef3d_comm());
    MPI_Allgatherv(tj.data(),nt,MPI_INT,&aj[0],&cnt[0],&dsp[0],MPI_INT,reef3d_comm());
    MPI_Allgatherv(tv.data(),nt,MPI_DOUBLE,&av[0],&cnt[0],&dsp[0],MPI_DOUBLE,reef3d_comm());

    if(ntot==0)
    return;

    std::vector<Eigen::Triplet<double>> trip;
    trip.reserve(nall);
    for(int k=0; k<nall; ++k)
    trip.emplace_back(ai[k],aj[k],av[k]);
    Eigen::SparseMatrix<double> Ac(ntot,ntot);
    Ac.setFromTriplets(trip.begin(),trip.end());
    Ac.makeCompressed();
    rsics->lu.compute(Ac);
    if(rsics->lu.info()!=Eigen::Success)
    {
        if(p0->mpirank==0)
        cout<<"semi-implicit multi-block: the coarse space of the eta solve (G 57) is singular, off for this solve"<<endl;
        return;
    }
    rsics->rl.assign(ntot,0.0);
    rsics->rc.assign(ntot,0.0);
    rsics_n = ntot;
}

// z = P Ac^-1 R r on the own rows, 0 on all other cells of the level-0 grids
void reefamr::rsi_cs_correct(int r, int z)
{
    std::fill(rsics->rl.begin(),rsics->rl.end(),0.0);

    for(auto c : rsg)
    {
        if(c->lev>0)
        continue;
        slice &R = *c->v[r];
        slice &AG = *c->v[VAG];
        const vector<int> &w = c->own;
        for(size_t k=0; k<w.size(); k+=3)
        rsics->rl[int(AG(w[k],w[k+1]))] += R(w[k],w[k+1]);
    }

    MPI_Allreduce(rsics->rl.data(),rsics->rc.data(),rsics_n,MPI_DOUBLE,MPI_SUM,reef3d_comm());

    Eigen::Map<Eigen::VectorXd> rc(rsics->rc.data(),rsics_n);
    Eigen::VectorXd zc = rsics->lu.solve(rc);

    for(auto c : rsg)
    {
        if(c->lev>0)
        continue;
        lexer *q = c->q;
        slice &Z = *c->v[z];
        slice &AG = *c->v[VAG];
        for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
        for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
        Z(ii,jj) = 0.0;
        const vector<int> &w = c->own;
        for(size_t k=0; k<w.size(); k+=3)
        Z(w[k],w[k+1]) = zc[int(AG(w[k],w[k+1]))];
    }
}

// ------------------------------------------------------------------------------------------- the solve
// the coefficients a_f of the coarse faces next to the patches: the mean of the two fine ones (finest level first, so
// that a patch with children sends the values it took)
void reefamr::rsi_couple()
{
    rsm_begin(1);

    for(int l=maxlev; l>=0; --l)
    {
        // the coarse faces of the grids of level l take the values of their children
        for(auto c : rsg)
        {
            if(c->lev!=l)
            continue;

            slice &ax = *c->R.ax;
            slice &ay = *c->R.ay;

            rsm_take(c->g,[&](int dir, int fi, int fj, const double *v, int sgn)
            {
                if(dir==1)
                ax(fi,fj) = v[0];
                else
                ay(fi,fj) = v[0];
            });
        }

        if(l==0)
        break;

        // the box faces of the patches of level l
        for(auto c : rsg)
        {
            if(c->lev!=l)
            continue;

            reefamr_patch *P0 = P[c->g];
            slice &ax = *c->R.ax;
            slice &ay = *c->R.ay;
            const int il = EXT-1, ih = EXT+P0->nx-1, jl = EY-1, jh = EY+P0->ny-1;

            for(int r=0; r<P0->ny; ++r)
            {
                *rsm_slot(c->g,0,r) = ax(il,EY+r);
                *rsm_slot(c->g,1,r) = ax(ih,EY+r);
            }

            if(sy==1)
            for(int r=0; r<P0->nx; ++r)
            {
                *rsm_slot(c->g,2,r) = ay(EXT+r,jl);
                *rsm_slot(c->g,3,r) = ay(EXT+r,jh);
            }
        }

        rsm_send(l,8580);
    }
}

void reefamr::rsi_solve(lexer *p, ghostcell *pgc, int itmax, rsi_result &res)
{
    rsipgc = pgc;
    rsi_grids();

    const double t0 = pgc->timer();
    int it_done=0, iter=0;

    for(auto c : rsg)
    c->R.e->wd_start(c->q);

    int isl[3] = {0,0,0};

    // a coarse face next to a finer patch takes the mean coefficient a_f of its fine faces: the operator replaces its
    // flux by the fine one anyway (rsi_apply), but the coefficient decides whether the coarse cell is coupled (the
    // wetting and drying pattern of si_eta2D::wd_update, the isolated rows of si_eta2D::assemble). With the coarse
    // coefficient a coarse cell whose own faces are closed would keep its row without the fine flux, while the face
    // update gives it the fine discharge: its water column would go below zero and be clipped (volume gained)
    if(rsi_lev)
    rsi_couple();

    rsi_space sp{this};

    auto etaF = [&](int g) -> slice& { for(auto c : rsg) if(c->g==g) return *c->R.etaI; return *rsg[0]->R.etaI; };

    const double tp0 = rprof().on ? rsi_prof::now() : 0.0;

    // SFLOW with subgrid bathymetry (A 237 1): the Newton iteration of sflow_subgrid::solve over the cells of all grids
    const bool subgrid = rsg[0]->R.sg!=nullptr;

    if(subgrid && itmax>1)
    itmax = sflow_subgrid::ITMAX;

    for(int it=0; it<itmax; ++it)
    {
        // the rows of every grid, the right-hand side and the initial guess (the grids in threads)
        double tq = rprof().on ? rsi_prof::now() : 0.0;
        rsi_grids_par(false,[&](rsi_g *c)
        {
            lexer *q = c->q;
            si_eta2D *e = c->R.e;

            if(subgrid)
            c->R.sg->rows(q,*c->R.rhsW,*c->R.bdiag,*c->R.etaI,e->wd_rhs(),e->wd_react());

            else
            e->wd_rows(q,*c->R.rhsW,*c->R.depth,*c->R.bdiag);

            e->build(q,*c->R.ax,*c->R.ay,e->wd_rhs(),*c->R.etaI,e->wd_react());

            // the cells around a block with a folded metric: not in its V-cycle (rsi_setup)
            for(int n : c->fold)
            e->decouple(n);

            const vec2D &b = e->rhsv();
            const vector<int> &w = c->own;
            for(size_t k=0; k<w.size(); k+=3)
            {
            (*c->v[VB])(w[k],w[k+1]) = b.V[w[k+2]];
            (*c->v[VX])(w[k],w[k+1]) = (*c->R.etaI)(w[k],w[k+1]);
            }
        });

        // the matrices changed: the preconditioner coarsens again at its first use (keeping the
        // hierarchy over the passes of the wetting and drying iteration doubles the iterations)
        for(auto c : rsg)
        c->rebuild = 1;

        if(rprof().on) { const double t1 = rsi_prof::now(); rprof().t[RP_ROWS] += t1-tq; tq = t1; }

        // the whole system on a device (rsi_kdev): one level, no coarse space
        const bool kdev = rsi_kdev && !rsi_lev && rsics_n<=0;

        // G 57: the coarse operator of this pass; the patch multigrids; the tiles
        rsi_cs_build();
        if(!kdev)
        rsi_tiles();
        if(rsi_lev)
        rsi_pmg();

        if(rprof().on) rprof().t[RP_SETUP] += rsi_prof::now()-tq;

        rsi_apply(VX,VVV);

        double bn,rn;
        int restarts=0;
        iter = 0;

        // the device's corrections; the host's BiCGStab from where they ended if they did not reach N 44
        if(!kdev || !rsi_ksolve(p,bn,rn,iter))
        iter += reefamr_bicgstab(sp,p->N44,p->N46,bn,rn,nullptr,nullptr,&restarts);

        if(iter>=p->N46 && p->mpirank==0)
        cout<<"semi-implicit, all grids: eta solve at the iteration limit N 46 = "<<p->N46<<", residual "<<(bn>0.0?rn/bn:rn)<<endl;

        // eta^{n+1} of the leaf cells, then of the covered cells and around the grids
        for(auto c : rsg)
        {
            const vector<int> &w = c->leaf;
            for(size_t k=0; k<w.size(); k+=3)
            (*c->R.etaI)(w[k],w[k+1]) = (*c->v[VX])(w[k],w[k+1]);
        }

        {
        rsi_tick k(RP_FILL);
        rsi_fill(7630,etaF);
        rsi_bound();
        }

        ++it_done;

        if(itmax==1)
        break;

        if(subgrid)
        {
            double err = 0.0, ea = 0.0;

            for(auto c : rsg)
            for(size_t k=0; k<c->leaf.size(); k+=3)
            err = std::max(err,c->R.sg->change(c->leaf[k],c->leaf[k+1],(*c->R.etaI)(c->leaf[k],c->leaf[k+1])));

            MPI_Allreduce(&err,&ea,1,MPI_DOUBLE,MPI_MAX,pgc->mpi_comm);

            if(ea<sflow_subgrid::TOL)
            break;

            continue;
        }

        // new wet pattern (dry islands with water and without an exit wet again, si_eta2D::wd_islands; multi-block
        // grids without patches).  Only the changes of the leaf cells count: the covered rows are not in the system,
        // and their pattern follows the covered eta of the fill (the cells of an island under a patch, dry with the mean
        // bed of level 0, wet at the start of the iteration, changed in every step and forced a second pass for
        // nothing: sflow_2d_si_amr_finebed)
        // (the grids in threads, their counts summed afterwards)
        rsi_tick kwd(RP_WD);
        std::vector<int> chg(rsg.size(),0);
        rsi_grids_par(false,[&](rsi_g *c)
        {
        si_eta2D *e = c->R.e;
        const vector<int> &w = c->leaf;
        std::vector<char> wl(w.size()/3);
        for(size_t k=0; k<w.size(); k+=3)
        wl[k/3] = e->wd_pattern(w[k],w[k+1])>0.5;
        e->wd_update(c->q,*c->R.ax,*c->R.ay,*c->R.bdiag,*c->R.etaI,*c->R.depth,!rsi_lev);
        int ch=0;
        for(size_t k=0; k<w.size(); k+=3)
        if(wl[k/3] != (e->wd_pattern(w[k],w[k+1])>0.5))
        ++ch;
        for(size_t k=0; k<rsg.size(); ++k)
        if(rsg[k]==c)
        chg[k] = ch;
        });

        int change=0;
        for(size_t k=0; k<rsg.size(); ++k)
        {
        si_eta2D *e = rsg[k]->R.e;
        change += chg[k];
        isl[0] += e->wd_nisl;
        isl[1] += e->wd_nisl_cells;
        isl[2] += e->wd_nisl_empty;
        }

        int all=0;
        MPI_Allreduce(&change,&all,1,MPI_INT,MPI_SUM,pgc->mpi_comm);

        if(all==0)
        break;
    }

    // dry cells
    int dry=0, alldry=0;
    for(auto c : rsg)
    {
        si_eta2D *e = c->R.e;
        const vector<int> &w = c->leaf;
        for(size_t k=0; k<w.size(); k+=3)
        if(subgrid ? (*c->R.etaI)(w[k],w[k+1])<=c->R.sg->low(w[k],w[k+1]) : e->wd_pattern(w[k],w[k+1])<0.5)
        ++dry;
    }
    MPI_Allreduce(&dry,&alldry,1,MPI_INT,MPI_SUM,pgc->mpi_comm);

    int isla[3];
    MPI_Allreduce(isl,isla,3,MPI_INT,MPI_SUM,pgc->mpi_comm);

    if((isla[0]>0 || isla[2]>0) && p->mpirank==0 && p->count%p->P12==0)
    cout<<"semi-implicit, all grids: dry islands without an exit (over the passes): "<<isla[0]<<" with water made wet ("
        <<isla[1]<<" cells), "<<isla[2]<<" empty left dry"<<endl;

    res.iter = iter;
    res.wd_iter = it_done;
    res.dry = alldry;
    res.time = pgc->timer()-t0;

    // REEF3D_SI_PROFILE: the parts of the solve, ms per solve
    if(rprof().on)
    {
        rsi_prof &P = rprof();
        P.total += rsi_prof::now()-tp0;
        ++P.solves;
        if(p->mpirank==0 && p->count%p->P12==0)
        {
            const double f = 1000.0/double(P.solves);
            const char *nm[RP_N] = {"rows","setup","apply","dot","ops","restrict","ras","prolong","lfill","lvcycle","fill","wd","device"};
            cout<<"SI eta profile ("<<P.solves<<" solves, "<<double(P.precs)/double(P.solves)<<" prec each), ms per solve: total "<<P.total*f;
            for(int k=0; k<RP_N; ++k)
            cout<<"  "<<nm[k]<<" "<<P.t[k]*f;
            cout<<endl;
        }
    }
}

// ------------------------------------------------------------------------------------------- face matching
int reefamr::rsm_count(int id, int side)
{
    reefamr_patch *c = P[id];
    if(side<2)
    return c->ny;
    return (sy==1) ? c->nx : 0;
}

void reefamr::rsm_begin(int nv)
{
    rsm_nv = nv;
    rsm_rec.resize(P.size());

    for(size_t id=0; id<P.size(); ++id)
    {
        if(P[id]->lev<1)
        continue;
        const size_t n = (size_t)(2*rsm_count(id,0) + 2*rsm_count(id,2))*nv;
        rsm_rec[id].assign(n,0.0);
    }

    rsm_val.resize(rmatch.size());
    for(size_t t=0; t<rmatch.size(); ++t)
    rsm_val[t].assign(rmatch[t].size()*nv,0.0);

    rsm_xval.resize(xrmatch.size());
    for(size_t t=0; t<xrmatch.size(); ++t)
    rsm_xval[t].assign(xrmatch[t].size()*nv,0.0);
}

double* reefamr::rsm_slot(int id, int side, int r)
{
    const int ny = rsm_count(id,0), nx = rsm_count(id,2);
    const int o[4] = {0, ny, 2*ny, 2*ny+nx};
    return &rsm_rec[id][(size_t)(o[side]+r)*rsm_nv];
}

void reefamr::rsm_face(int id, int side, int r, int &dir, int &fi, int &fj)
{
    reefamr_patch *c = P[id];
    if(side==0) { dir=1; fi=EXT-1;       fj=EY+r; }
    if(side==1) { dir=1; fi=EXT+c->nx-1; fj=EY+r; }
    if(side==2) { dir=2; fi=EXT+r;       fj=EY-1; }
    if(side==3) { dir=2; fi=EXT+r;       fj=EY+c->ny-1; }
}

void reefamr::rsm_send(int l, int tag)
{
    const int nv = rsm_nv;

    auto pack = [&](reefamr_patch *q, int side, int r, double *sb)
    {
        int id = -1;
        for(int n : lev[l])
        if(P[n]==q)
        {
            id = n;
            break;
        }
        const double *a = rsm_slot(id,side,r);
        const double *b = rsm_slot(id,side,r+fr1(side));
        for(int v=0; v<nv; ++v)
        sb[v] = 0.5*(a[v]+b[v]);
    };

    face_run_at(l,nv,tag+l,pack,
                [&](int tgt, int idx, const double *w)
                {
                    for(int v=0; v<nv; ++v)
                    rsm_val[tgt][(size_t)idx*nv+v] = w[v];
                });

    // the other grids that compute these faces (reefamr_param::ring)
    face_run_ring(l,nv,tag+l,pack,
                [&](reefamr_match &m, const double *w)
                {
                    for(size_t t=0; t<xrmatch.size(); ++t)
                    if(!xrmatch[t].empty() && &m>=&xrmatch[t].front() && &m<=&xrmatch[t].back())
                    for(int v=0; v<nv; ++v)
                    rsm_xval[t][(size_t)(&m-&xrmatch[t].front())*nv+v] = w[v];
                });
}

void reefamr::rsm_take(int g, const std::function<void(int, int, int, const double*, int)> &f)
{
    const int t = g+1;
    if(t>=(int)match.size())
    return;

    const int nv = rsm_nv;
    vector<double> m(nv);

    auto near = [&](const reefamr_match &e)
    {
        const double *a = rsm_slot(e.child,e.side,e.r);
        const double *b = rsm_slot(e.child,e.side,e.r+fr1(e.side));
        for(int v=0; v<nv; ++v)
        m[v] = 0.5*(a[v]+b[v]);
        f(e.dir+1,e.fi,e.fj,m.data(),e.sgn);
    };

    for(const reefamr_match &e : match[t])
    near(e);

    for(size_t k=0; k<rmatch[t].size(); ++k)
    {
        reefamr_match &e = rmatch[t][k];
        f(e.dir+1,e.fi,e.fj,&rsm_val[t][k*nv],e.sgn);
    }

    // the same faces where the grid holds the covered cell or computes them around its box (reefamr_param::ring): the
    // coarse cell under the edge of a patch otherwise had the flux of its own grid when the cell outside is on another rank,
    // and the faces and the interpolation that read it depended on the partition
    if(t<(int)xmatch.size())
    for(const reefamr_match &e : xmatch[t])
    near(e);

    if(t<(int)xrmatch.size() && t<(int)rsm_xval.size())
    for(size_t k=0; k<xrmatch[t].size(); ++k)
    {
        const reefamr_match &e = xrmatch[t][k];
        f(e.dir+1,e.fi,e.fj,&rsm_xval[t][k*nv],e.sgn);
    }
}
