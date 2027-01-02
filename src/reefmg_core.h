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

#ifndef REEFMG_CORE_H_
#define REEFMG_CORE_H_

#include <mpi.h>
#include <vector>
#include <string>
#include <cstdlib>
#include <functional>

class reefmg_device;

//  Multigrid for the FNPF Laplace equation on a sigma grid.
//
//  The vertical is never coarsened and is solved exactly by a tridiagonal
//  sweep, so the sigma stretching drops out of the convergence rate.  Only
//  x and y are coarsened, which means the hierarchy never runs out of
//  levels no matter how few sigma layers there are.
//
//  Deliberately free of REEF3D types so that it can be compiled and
//  benchmarked on its own; reefmg.cpp is the only REEF3D-facing
//  part.
//
//  Layout on every level: k contiguous (matching REEF3D's FIJK), one halo
//  cell in x and y, none in z.  A column is therefore contiguous, which is
//  what the line solver wants.

struct sc_level
{
    int lid;               // level index, used for the message tags
    int nx,ny,nz;          // local interior extent
    int rx,ry;             // coarsening ratio from the next finer level (1 or 2)
    int gnx,gny;           // global horizontal extent (diagnostics only)

    std::vector<double> p,n,s,w,e,t,b;   // 7 diagonals, halo included
    std::vector<char>   act;             // 0 = identity row (dry, solid, padding)
    std::vector<double> tc,ti;           // factorised column matrices: modified
                                         // super-diagonal and reciprocal pivots
    std::vector<char>   colact;          // 1 if the column has any active cell
    std::vector<long>   zcol[2];         // active columns by red-black colour
    std::vector<int>    acol;            // active columns i*ny+j in (i,j) order, and the
    std::vector<long>   aoff;            // index idx(i,j,0) of each: the loops of the solve
                                         // skip the other columns (dry, solid), whose entries
                                         // stay zero in every vector (column_activity)

    //  Coefficients live in exactly one of the two sets, depending on the
    //  storage precision chosen before setup: p..b and tc,ti in fp64 mode,
    //  pf..bf and tcf,tif in fp32 mode.  The other set stays empty.
    std::vector<float>  pf,nf,sf,wf,ef,tf,bf,tcf,tif;
    std::vector<double> u,f,r;
    std::vector<double> hx,hy;           // cell widths, index i+1 for i in [-1,nx]

    long idx(int i,int j,int k) const
    {
        return ((long)(i+1)*(ny+2) + (j+1))*nz + k;
    }
    long size() const {return (long)(nx+2)*(ny+2)*nz;}
};

//  Exact fine-level operator supplied by the host code.  In fp32 mode no
//  double-precision coefficients are stored anywhere in the hierarchy, so the
//  Krylov iteration - which must see the exact operator to guarantee its
//  tolerance - multiplies through this interface.  REEF3D implements it
//  straight from its own matrix_diag, so the matrix is never duplicated.
class sc_operator
{
public:
    virtual ~sc_operator(){}

    //  y = A x on the interior of the fine level; x already has a valid halo
    virtual void fine_apply(const sc_level &L,const double *x,double *y)=0;

    //  N 28 (the outer iteration on the device in double-float): the double
    //  rows p, n, s, w, e, t, b of the fine column (i,j) - the 7-point
    //  operator fine_apply multiplies with - into c[m][k], k < nz; rows that
    //  fine_apply does not take from such a row (an inactive cell) may be
    //  anything.  false: not available (the outer iteration stays on the CPU)
    virtual bool fine_column(const sc_level &L,int i,int j,double *const c[7]) const
    {
        (void)L; (void)i; (void)j; (void)c;
        return false;
    }

    //  N 28 without the copies of the fine level (reefmg_core::set_device_direct): the start value
    //  u and the right-hand side b of the fine column (i,j), k < nz, straight from the caller's
    //  arrays (zero at the inactive cells), and the solution u back into them (the active cells)
    virtual void fine_vectors(const sc_level &L,int i,int j,double *u,double *b) const
    {
        (void)L; (void)i; (void)j; (void)u; (void)b;
    }
    virtual void fine_solution(const sc_level &L,int i,int j,const double *u)
    {
        (void)L; (void)i; (void)j; (void)u;
    }
};

class reefmg_core
{
public:

    reefmg_core();
    ~reefmg_core();

    //  cart      : Cartesian communicator of the run (ghostcell::cart()); the
    //              process grid, this rank's position and the neighbours are
    //              read from it.  Duplicated, not kept.  A single-rank
    //              communicator such as MPI_COMM_SELF needs no topology.
    //              The vertical must not be decomposed and nothing may be
    //              periodic.
    //  nx,ny,nz  : local interior extent
    //  gnx,gny   : global horizontal extent
    //  Returns false with a message in err() if the layout cannot be used.
    //  dxn/dyn give the cell widths for i in [-1,nx] and j in [-1,ny], i.e.
    //  nx+2 and ny+2 entries including one ghost cell each side.  Pass NULL
    //  for a uniform grid.  The widths let the coarse operators use the real
    //  agglomerate volume and centre distance instead of assuming a factor of
    //  four, which is what makes ragged and stretched grids behave.
    bool setup(MPI_Comm cart,
               int nx,int ny,int nz,int gnx,int gny,int maxlevel,
               const double *dxn=0,const double *dyn=0,
               int perx=0,int pery=0);   // periodic in x / y

    sc_level& fine(){return lev[0];}
    const sc_level& coarsest() const {return lev.back();}
    int levels() const {return (int)lev.size();}

    //  Use only the first n levels of the hierarchy built by setup(), without
    //  rebuilding it: level n-1 becomes the coarsest and gets the coarsest-
    //  level sweeps.  For problems whose operator screens the smooth modes -
    //  a reaction term, as in the depth-averaged non-hydrostatic pressure -
    //  levels coarser than the screening length only cost time.  Clamped to
    //  [1,levels()]; setup() resets it to levels().  Takes effect at the next
    //  coarsen(), and all ranks must pass the same n.  With a truncated
    //  hierarchy the agglomerated coarse solve is bypassed.
    void set_active_levels(int n)
    {
        const int nl=(int)lev.size();
        nuse=(n<1?1:(n>nl?nl:n));
    }
    int active_levels() const {return nuse;}
    const char* err() const {return errmsg;}

    //  Build the coarse operators from the fine ones.  Call after the fine
    //  level coefficients have been filled, i.e. once per solve.
    void coarsen();

    //  only the line factorisations of the finest level, for refilled fine
    //  coefficients; the coarse levels stay those of the last coarsen()
    void refactor_fine();

    //  BiCGStab preconditioned by one V-cycle.  Returns the iteration count;
    //  relres receives the achieved relative residual.
    int solve(double tol,int maxiter,double &relres,int pre,int post);

    //  Plain V-cycle iteration, for cases where the extra robustness of a
    //  Krylov wrapper is not needed.
    int solve_vcycle(double tol,int maxiter,double &relres,int pre,int post);

    //  mode 0: V-cycles only, 1: BiCGStab only, 2: V-cycles with automatic
    //  fallback to BiCGStab if the cycle stalls.  Mode 2 is the default: the
    //  cycle alone is cheaper, the wrapper is there for the awkward matrices.
    //  tol > 0: relative to |b|; tol < 0: the residual is reduced by -tol
    //  relative to the initial one (warm-started inexact solves).
    int solve_auto(double tol,int maxiter,double &relres,int pre,int post,int mode);

    int fallbacks() const {return nfallback;}

    //  Solves in which BiCGStab gave up and GMRES took over (solve()), since
    //  construction, and why it gave up in the last of them.
    int rescues() const {return nrescue;}
    const char* rescue_reason() const {return rescuemsg;}

    //  Coarse cells that are part fluid, part solid.  On:
    //   - rows without a coupling (1 x = 0: the cells inside closed solids,
    //     the air of a single-phase solve) take no part in the coarse
    //     operators.  Their diagonal is an arbitrary number: averaged into
    //     the coarse cell it is a reaction the fluid does not have, and it
    //     stiffens the coarse levels the more the larger it is next to
    //     1/(rho dx^2) (a pier in 3D: 7 iterations at dx = 1 mm, 26 at 10 m).
    //     The smoother solves such a row exactly on every level;
    //   - the couplings of a partly active coarse cell are those of its
    //     active part over the full coarse cell, as restrict_xy() spreads the
    //     residual.  Over the active part alone they were too strong by up to
    //     two and the coarse correction too small (scattered solids: 16-18
    //     iterations, 12 with it).
    //  Coarse cells without inactive children are bitwise the same.  Off by
    //  default (the other models: bitwise as before), on for the CFD pressure.
    void set_part_cells(bool on){partcells=on;}
    void set_sweepstyle(int s){sweepstyle=s;}

    //  Storage precision of the coefficients, either/or:
    //    64: every level stored in double, as the host provides the matrix.
    //    32: every level stored in float only - no double coefficients
    //        anywhere, which roughly halves the coefficient memory.  The
    //        Krylov iteration still multiplies with the exact double
    //        operator, obtained from set_fine_operator(), so the converged
    //        answer is unchanged; only the preconditioner is approximated.
    //  Both must be called before setup(); fp32 without a fine operator is
    //  refused by setup().
    void set_precision(int bits){pcbits=(bits==32?32:64);}
    void set_fine_operator(sc_operator *op){fineop=op;}

    //  Krylov operator from the host also in fp64 mode, for a fine operator
    //  the hierarchy does not hold - the FNPF Laplace equation with its
    //  sigma cross-derivatives (A 328 1): the V-cycle then preconditions the
    //  full operator with its 7-point part.  Needs set_fine_operator() and
    //  BiCGStab (solve_auto mode 1); V-cycles alone would converge to the
    //  7-point solution.  May change from one solve to the next.
    void set_fine_exact(bool on){fexact=on;}

    //  line-GS sweeps on the coarsest level (default 16).  Only matters when
    //  the coarsest grid is large - chiefly for pure-Neumann problems, where
    //  the coarsest level carries the depth-uniform mode across the domain.
    void set_coarse_sweeps(int n){coarse_sweeps=(n>0?n:16);}

    //  bytes held by the hierarchy and the Krylov work space
    long memory_bytes() const;

    //  Coarse-grid agglomeration.  The distributed hierarchy stops coarsening
    //  at a few cells per rank, which leaves a coarsest grid that grows with
    //  the number of ranks.  With agglomeration on, that coarsest level is
    //  telescoped: the ranks are taken in groups of neighbours (2 x 2, or 4
    //  in a row for a decomposition in one direction), each group's blocks
    //  are gathered onto its first rank, and these leaders - a Cartesian
    //  grid of about a quarter of the ranks - carry on with a reefmg of
    //  their own on the gathered blocks, which coarsens them further and
    //  telescopes again, down to one rank and a full-depth hierarchy there.
    //  Every rank holds at most a group's worth of the coarse grid, whatever
    //  the number of ranks; a coarse solve costs a few small levels per
    //  stage and log4(ranks) stages, and its messages stay within the
    //  groups.  The other ranks of a group wait for their block of the
    //  answer.  With fewer than 4 ranks in both directions (up to 3 x 3), or
    //  up to 7 in a row, there is one group, and the result is bitwise that
    //  of gathering the coarsest level onto every rank and solving it there,
    //  as before patch REEFMG/0020.  Required when the coarse correction must span the
    //  whole domain (pure-Neumann problems); optional otherwise.  Not used
    //  with periodic boundaries.  0 off, 1 on.  Must be called before
    //  setup().
    void set_agglomeration(int mode){aggmode=(mode==1?1:0);}
    void set_agglomeration_cycles(int n){agg_cycles=(n>0?n:1);}
    bool agglomerated() const {return aggon;}
    //  a V-cycle of this core makes no MPI call: no neighbour ranks, no agglomerated coarse solve, not on a
    //  device (several cores may then cycle in threads of their own, reefamr::rsi_ras)
    bool mpi_free() const {return nbx0==MPI_PROC_NULL && nbx1==MPI_PROC_NULL && nby0==MPI_PROC_NULL
                                  && nby1==MPI_PROC_NULL && !aggon && !devmode;}
    //  cells of the global coarsest level that is agglomerated
    long agglomerated_cells() const {return agg_cells;}
    //  the stages, for the log: "124 -> 30 -> 7 -> 1 ranks, at most 8680
    //  coarse cells on one rank"
    std::string agglomeration_info() const;

    reefmg_core(const reefmg_core&)=delete;
    reefmg_core& operator=(const reefmg_core&)=delete;

    //  0: lexicographic line Gauss-Seidel, columns solved one after another.
    //  1: red-black (zebra) line Gauss-Seidel.  Columns of one colour are
    //     independent, so they are solved in batches with the tridiagonal
    //     recurrence running across SIMD lanes.
    void set_ordering(int o){ordering=(o==1?1:0);}

    //  An optional parallel loop for the kernels of the single-layer levels (the composite eta solve of the grids,
    //  reefamr_si.cpp): par(n,f) runs f(0) .. f(n-1), in threads or one after the other.  Every index computes
    //  cells of its own, in the same order and with the same sums, so the result does not depend on it.  The
    //  red-black sweep (N 12 2) and the residual, restriction and prolongation run in it; the lexicographic
    //  sweep stays one after the other.
    void set_par(std::function<void(int,const std::function<void(int)>&)> f){parf=std::move(f);}
    int  precision() const {return pcbits;}

    //  The preconditioner on a device (N 16): 0 CPU (default), 1 the Apple
    //  Silicon GPU (Metal), 3 the reference device (the device kernels in
    //  loops on the CPU, for tests); 2 and 4 the same devices with the
    //  Krylov solve on the device (below).  Must be called before setup().
    //
    //  The device holds ONE single-precision hierarchy of the whole domain
    //  and builds and cycles it for all ranks: every rank writes its block
    //  of the fine coefficients (once per coarsen()) and of each
    //  right-hand side straight into the device's fine level - an MPI
    //  shared-memory window, so all ranks must be on one node - rank 0 runs
    //  the coarsening, the factorisations and the V-cycle on the device,
    //  and every rank reads its block of the correction back.  BiCGStab,
    //  the exact fine operator and the convergence test stay distributed on
    //  the CPU ranks in double, so the converged answer does not depend on
    //  the device.  The V-cycle uses red-black line smoothing whatever
    //  N 12 says; the stationary iteration (solve modes 0 and 2) becomes a
    //  defect correction; the CPU coarse levels are not built; coarse-grid
    //  agglomeration (N 15) is not needed.  If the device cannot be set up,
    //  the solver stays on the CPU and device_status() says why.
    //
    //  N 16 2 and 4, the Krylov solve on the device: every preconditioner
    //  application is a whole solve on the device - BiCGStab in single
    //  precision on its fine operator, preconditioned by the V-cycle, to
    //  a residual reduction of 1e-3 (reefmg_device::krylov) - and the CPU
    //  ranks run a flexible Krylov method in double around it (GCR, see
    //  solve_gcr): the exact operator once per device solve, instead of
    //  twice per BiCGStab iteration.  A single-precision solve cannot
    //  reduce the residual much below 1e-5 relative, and the device's
    //  BiCGStab usually stops well below its tolerance, so two device
    //  solves reach N 44 1e-8.  The host-driven vcycle(0) of the REEFAMR
    //  level-0 multigrids stays a V-cycle.  REEFMG_DEVICE_KTOL and
    //  REEFMG_DEVICE_KMAX (environment) set the device solve's tolerance
    //  and its iterations (default 1e-3, 20).
    //  N 16 for a host that drives the cycle itself (vcycle(0), the REEFAMR
    //  level-0 multigrids): the Krylov variants 2 and 4 as their V-cycle
    //  devices 1 and 3
    static int vcycle_device(int n){return n==2? 1 : (n==4? 3 : n);}

    //  N 16 as read from ctrl.txt to the device asked for.
    //  N 16 1, the default, is the Metal GPU where it pays: on an Apple
    //  Silicon Mac, for a uniform 3D grid of at least limit cells (the
    //  caller gives its cells; -1: a solver the default leaves on the CPU -
    //  the 2D solver of SFLOW and the level-0 multigrids of the mesh
    //  refinement of CFD and NHFLOW).  Otherwise 0, the CPU, without a message.
    //  N 16 5 is the Metal GPU whatever the solver and the size (as N 16 1
    //  was before it became the default); 2, 3, 4, 5 are returned as they are.
    //
    //  The limits are measured (Apple M3 Max, 12 ranks; Metal GPU/validation/
    //  07_n16_default): the step with the V-cycle on the GPU against the
    //  step on the CPU, by cells -
    //      FNPF     0.63 M: 0.76   1.31 M: 1.12   2.54 M: 1.86
    //      NHFLOW   1.28 M: 0.92   2.56 M: 1.21
    //      CFD      1.31 M: 0.85   2.56 M: 1.04
    //  FNPF, where the Laplace solve is most of the step, gains from fewer
    //  cells than NHFLOW and CFD.
    static constexpr long device_auto_cells=2500000;        // NHFLOW, CFD and any other solver
    static constexpr long device_auto_cells_fnpf=1250000;   // FNPF
    //  FNPF with mesh refinement (the solves of all grids on the GPU, reefmg_composite; cells: level 0 and the patches),
    //  the step against that on the CPU (validation/44_amr_device_2): 0.71 M: 2.4   1.63 M: 3.3   4.5 M: 3.3
    static constexpr long device_auto_cells_amr=700000;
    static int device_key(int n,long cells,long limit=device_auto_cells)
    {
        if(n!=1)
        return n;
#if defined(__APPLE__) && (defined(__arm64__) || defined(__aarch64__)) && !defined(REEF3D_NO_METAL)
        return (cells>=limit)? 1 : 0;
#else
        (void)cells;
        (void)limit;
        return 0;
#endif
    }
    void set_device(int n)
    {
        devn=n;
        devkind=(n==1 || n==2 || n==5)? 1 : ((n==3 || n==4)? 2 : (n>0? n : 0));
        devkry=(n==2 || n==4);
    }

    //  Strength of the preconditioner on the device (N 17, N 19): ncycle
    //  V-cycles per application and sweeps pre- and post-smoothing sweeps
    //  per level.  0: the default, 2 and 2 - the GPU cycle is cheap next to
    //  a BiCGStab iteration on the CPU ranks, and 2 x 2 halves the
    //  iterations (FNPF basin on 12 ranks, M3 Max: 1.42x the CPU at
    //  7.7 M cells, against 1.27x with one cycle and one sweep).  With the
    //  Krylov solve on the device (N 16 2, 4) ncycle is the V-cycles per
    //  application inside the device's BiCGStab, default 1.
    void set_device_cycle(int ncycle,int sweeps){devcycles=ncycle; devsweeps=sweeps;}

    //  Precision of the device smoother's coefficients (N 21): 16 (the
    //  default, also for 0) or 32.  With 16 the couplings of every cell are
    //  divided by the pivot of its column and held in half precision - the
    //  smoother, three quarters of the GPU time, reads 12 instead of 28
    //  bytes of coefficients per cell; the coarse operators, the residual
    //  and everything else stay in single precision.
    void set_device_precision(int bits){devprec=bits;}
    //  N 27 (FNPF) on the device: level 0 holds per-column data (RMG_MC, RMG_ML) and the
    //  regular columns are smoothed and their residuals formed from it (rmg_smooth_mf);
    //  must be called before setup().  set_fine_columns(): the columns of the next
    //  device_upload - RMG_MCN values per local column (i*ny + j, the order of
    //  matrix_diag::fnpf_columns), reg 1 for a regular column, lay the four per-layer
    //  arrays of nz; read once, nullptr: no regular column in this solve.
    void set_device_columns(bool on){devmf=on;}
    //  N 28: the outer BiCGStab of solve() on the device as well (reefmg_device::outer_df), in
    //  double-float with the exact operator - the stored rows (sc_operator::fine_column) and, with
    //  set_device_columns, the column data of the regular columns.  For the V-cycle devices (N 16
    //  1, 3, 5) and a 7-point host operator (not with set_fine_exact); otherwise solve() stays on
    //  the CPU ranks.  Must be called before setup().
    void set_device_outer(bool on){devouter=on;}
    bool device_outer() const {return devmode && devdf();}
    //  N 28: the caller has not filled the fine level's u and f for this solve; device_solve() takes the
    //  start value and the right-hand side from sc_operator::fine_vectors and gives the solution back by
    //  fine_solution (the fine level's u is then not the solution).  For one solve; only where
    //  device_outer() holds and the host operator is 7-point.
    void set_device_direct(bool on){devdirect=on;}
    //  solve() would run on the device (N 28) for a 7-point host operator: for the caller's choice of
    //  set_device_direct before the solve
    bool device_solve_ready() const {return devmode && devdf() && !dfbad && pcbits==32 && fineop!=nullptr;}
    void set_fine_columns(const double *col,const char *reg,const double *lay){mfcol=col; mfreg=reg; mflay=lay;}
    bool device_columns() const {return devmf && devmode;}
    //  1: the regular columns are smoothed from their data, their rows still uploaded; 2 (the default):
    //  their rows are not uploaded at all (REEFMG_MF_ROWS=1 in the environment: 1)
    static int devmfmode()
    {
        static const int m=(getenv("REEFMG_MF_ROWS")!=nullptr && atoi(getenv("REEFMG_MF_ROWS"))==1)? 1 : 2;
        return m;
    }
    //  the rows of the regular columns are not needed on the host level 0 either (fill_matrix8)
    bool device_columns_norows() const {return device_columns() && devmfmode()==2;}
    bool on_device() const {return devmode;}
    const std::string& device_status() const {return devmsg;}

    //  wall time spent in the preconditioner (V-cycles applied by BiCGStab
    //  and the stationary iteration), CPU or device, and the number of
    //  applications, since construction or the last reset
    double precondition_time() const {return pctime;}
    long precondition_calls() const {return pccount;}
    void reset_timers();

    //  the outer iteration on this rank since construction (never reset: read differences),
    //  in seconds: t[0] products with the fine operator (apply, residual), t[1] their halo
    //  exchanges, t[2] its reductions (MPI_Allreduce, the wait for the slowest rank included),
    //  t[3] V-cycles of the stationary iteration called directly (cycle_step in double; all
    //  others are in precondition_time())
    void krylov_times(double t[4]) const {for(int m=0;m<4;++m) t[m]=ktime[m];}
    //  device_timing() as numbers: upload, transfers, barriers, device (since reset_timers())
    void device_times(double t[4]) const {for(int m=0;m<4;++m) t[m]=devt[m];}

    //  device path: where the time went since the last reset_timers(), on
    //  this rank - writing the coefficients (upload), writing right-hand
    //  sides and reading corrections (transfers), waiting for the other
    //  ranks (barriers), waiting for the device (device; rank 0), and the
    //  time the GPU was busy (rank 0, Metal)
    std::string device_timing() const;
    //  GPU time per kind of kernel (Metal with REEFMG_DEVICE_PROFILE=1)
    std::string device_profile() const;

    void vcycle(int l,int pre,int post);
    void residual(sc_level &L);          // always double: Krylov and convergence test
    void residual_cycle(sc_level &L);    // inside the V-cycle, follows set_precision
    void halo(sc_level &L);
    void halo_vec(sc_level &L,std::vector<double> &v);
    double dot(const sc_level &L,const std::vector<double> &a,
                                 const std::vector<double> &b) const;

private:
    friend class reefmg_composite;

    void line_gs(sc_level &L,int l,int sweeps,int dir);   // dir 0 fwd, 1 bwd, 2 symmetric
    template<class C> void line_gs_t(sc_level &L,int sweeps,int dir);
    template<class C> void point_gs_t(sc_level &L,int sweeps,int dir);   // nz==1
    template<class C> void line_zebra_t(sc_level &L,int sweeps,int dir);
    template<class C> void residual_t(sc_level &L);
    template<class T> void coarsen_t();
    template<class T> void factor_lines_t(int l0=0, int l1=-1);
    void build_widths(const double *dxn,const double *dyn);
    void exchange_widths(sc_level &L);
    void restrict_xy(sc_level &F,sc_level &C);
    void prolong_xy(const sc_level &C,sc_level &F);
    void apply(sc_level &L,int l,std::vector<double> &x,std::vector<double> &y);
    void precondition(std::vector<double> &rhs,std::vector<double> &x,int pre,int post);
    void cycle_step(int pre,int post);   // one stationary step, defect correction in fp32
    void factor_lines();
    void column_activity(sc_level &L);   // colact, acol, aoff from act
    void fine_activity();                // the same for the fine level, vectors cleared on a change

    //  device path (N 16), see set_device()
    void device_setup(int maxlevel,int perx,int pery);
    void device_release();
    void device_upload();
    void device_precondition(std::vector<double> &rhs,std::vector<double> &x,int pre,int post);
    void device_vcycle0(int pre,int post);
    void device_sync();
    int  device_levels() const;
    float* window_array(int a) const;
    int solve_gcr(double tol,int maxiter,double &relres);
    int solve_gmres(double tol,int maxiter,double bn,double &rn,int pre,int post,bool fresh);
    int device_solve(double tol,int maxiter,double &relres,int pre,int post);   // N 28

    int devn;                // N 16 as given
    int devkind;             // requested device, 0 none (reefmg_device_create: 1 Metal, 2 reference)
    bool devkry;             // N 16 2, 4: the Krylov solve on the device
    bool kryon;              // device_precondition: a Krylov solve (solve_gcr) instead of the V-cycles
    double devktol;          // its tolerance and iterations (REEFMG_DEVICE_KTOL, REEFMG_DEVICE_KMAX)
    int devkmax;
    long devkit,devksolves;  // device Krylov iterations and solves, see device_timing()
    bool devmode;            // the preconditioner runs on the device (all ranks)
    reefmg_device *dev;      // the device, rank 0 only
    std::string devmsg;
    MPI_Win devwin;          // shared memory: the device's fine level
    char *dev0;              // its start on this rank
    bool dev0copy;           // rank 0: the device keeps its own fine level, copied
    bool devfull=true;       // device_precondition: write the whole block of the right-hand side once (fine_activity)
    bool devclear=false;     // device_upload: clear the fine level on the device (fine_activity)
    int devgx,devgy;         // global fine extent
    double devhx=1.0,devhy=1.0;   // its mean cell widths
    int devox,devoy;         // offset of this rank's block in it
    int devnlev;             // levels of the device hierarchy
    int devcycles,devsweeps; // see set_device_cycle()
    int devprec;             // see set_device_precision()
    bool devmf;              // see set_device_columns()
    bool devouter=false;     // see set_device_outer()
    bool devdirect=false;    // see set_device_direct()
    bool devdf() const {return devouter && !devkry;}
    bool devnorows=false;    // device_upload: the rows of the regular columns were not written (no low parts either)
    long devoit=0;           // outer iterations on the device since reset_timers()
    bool dfbad=false;        // N 28: the host operator gave no rows (sc_operator::fine_column)
    const double *mfcol=nullptr;   // set_fine_columns(), for the next device_upload
    const char *mfreg=nullptr;
    const double *mflay=nullptr;
    bool devhalf() const {return devprec!=32;}
    std::vector<double> kd;  // device_vcycle0
    double pctime;           // see precondition_time()
    long pccount;
    double devt[4];          // see device_timing()
    mutable double ktime[4]; // see krylov_times()
    void kreduce(double *loc,double *g,int n) const;   // the timed MPI_Allreduce (sum)

    std::vector<sc_level> lev;

    MPI_Comm comm;
    int myrank,nprocs;
    int nbx0,nbx1,nby0,nby1;     // neighbour ranks, MPI_PROC_NULL at the edge

    std::vector<double> sbuf,rbuf;
    //  BiCGStab work space, fine level.  s shares kr - see solve() - so there
    //  are seven vectors here, not the eight the algorithm is usually written
    //  with.
    std::vector<double> kr,krhat,kp,kv,kt,ky,kz;

    int coarse_sweeps;
    int nuse;                // levels in use, see set_active_levels()
    int pcbits;              // 64 or 32: storage precision of the coefficients
    sc_operator *fineop;     // exact fine operator, required in fp32 mode
    bool fexact;             // Krylov operator from fineop in fp64 mode as well
    int ordering;            // 0 lexicographic, 1 red-black batched
    std::function<void(int,const std::function<void(int)>&)> parf;   // set_par
    //  i = 0 .. n-1 in pieces of chunk (in parf when set and n is large enough)
    void pfor(long n,long chunk,const std::function<void(long,long)> &f) const;
    template<class C> void point_zebra_t(sc_level &L,int sweeps,int dir);
    std::vector<double> zr,zb,zti,ztc;   // transposed scratch for batched columns
    std::vector<int> pj,pja;             // prolongation tables for nz==1
    std::vector<double> pwy;
    int sweepstyle;          // 0: alternating fwd/bwd, 1: symmetric both ways
    int nfallback;
    int nrescue=0;                   // see rescues()
    const char *rescuemsg="";
    bool partcells=false;            // see set_part_cells()
    char errmsg[512];

    //  coarse-grid agglomeration (telescoping), see set_agglomeration()
    void setup_agglomeration(int npx,int npy);
    void release_agglomeration();
    void gather_coarse_matrix();
    void coarse_solve_agg();

    reefmg_core *agg;            // the next stage: a reefmg on the leaders, whose fine level is
                                 // the gathered coarsest level of the group; leaders only
    bool aggon;                  // the agglomerated coarse solve is in use (every rank)
    int  aggmode, agg_cycles;
    int  agg_sweeps;             // sweeps per level in the next stage's cycle
    long agg_cells;              // cells of the global coarsest level
    long agg_maxblock;           // largest block gathered on one rank in this and the later stages
    std::string agg_chain;       // ranks of this and the later stages, "124 -> 30 -> 7 -> 1"
    int  agg_leader;             // rank in comm of this rank's leader (itself if it leads)
    //  leader: the members of its group, itself first, with each member's block in the
    //  gathered block (offset and extent) and its offset in agg_recv, in cells
    std::vector<int> agg_mem,agg_ox,agg_oy,agg_nx,agg_ny,agg_disp;
    std::vector<double> agg_send,agg_recv;
};

#endif
