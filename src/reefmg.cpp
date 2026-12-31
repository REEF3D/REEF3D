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

#include "reefmg.h"
#include "fdm.h"
#include "field.h"
#include "fnpf_prof.h"
#include "ghostcell.h"
#include "lexer.h"
#include "matrix_diag.h"
#include "matrix_diag_hash.h"
#include "reefmg_device.h"
#include "solver_print.h"
#include "vec.h"
#ifdef REEF3D_USE_HYPRE
#include "hypre_struct.h"
#endif

// what to suggest when REEFMG can not take a case
#ifdef REEF3D_USE_HYPRE
#define REEFMG_ALT "Use N 10 10-19 (hypre)."
#else
#define REEFMG_ALT "hypre (N 10 10-19) is not available in this build (hypre is opt-in: make HYPRE=1)."
#endif

#include <iomanip>
#include <iostream>
#include <vector>

bool reefmg::keep_coarse = false;

//  N 16 to the device asked for (reefmg_core::device_key): the default,
//  N 16 1, by the cells of the grid, FNPF (A 10 3) from fewer cells
static int reefmg_device_key(lexer *p)
{
    return reefmg_core::device_key(p->N16, (long)p->gknox * p->gknoy * p->gknoz,
                                   p->A10 == 3 ? reefmg_core::device_auto_cells_fnpf : reefmg_core::device_auto_cells);
}

reefmg::reefmg(lexer *p, ghostcell *pgc, int solve_input, int precon_input)
{
    //  solver_mode : 0 V-cycles only, 1 BiCGStab preconditioned by the V-cycle
    //  (default), 2 V-cycles with fallback to BiCGStab.
    //
    //  BiCGStab is the default because it costs the same as plain cycling on
    //  a well-shaped grid and degrades far more gracefully on an awkward one:
    //  on ragged local extents it needed 5 cycles where plain cycling needed 13.
    solve_mode = 1;

    presweep = 1;
    postsweep = 1;

    //  N 12 1 restores symmetric (forward and backward) line sweeps.  The
    //  default alternates one forward pass before the coarse correction and
    //  one backward pass after, which halves the smoothing cost without
    //  costing convergence on a grid-aligned anisotropy.
    mg.set_sweepstyle(p->N12 == 1 ? 1 : 0);

    //  N 12 2: EXPERIMENTAL red-black line smoother with column solves batched
    //  across SIMD lanes.  Measured slower on CPU - about 1.5x per V-cycle and
    //  one extra BiCGStab iteration - because after the column factorisation
    //  the smoother is memory-bound, and red-black ordering streams the
    //  solution through memory twice per sweep.  Kept only because a GPU port
    //  needs independent columns.
    mg.set_ordering(p->N12 == 2 ? 1 : 0);

    //  N 14 32 stores the whole hierarchy in single precision and nothing in
    //  double: about 25% less solver memory and a faster V-cycle.  BiCGStab,
    //  the halo exchange and the convergence test stay in double, with the
    //  exact operator read from REEF3D's matrix, so the converged answer is
    //  unchanged.  Must be set before topology() calls setup().
    mg.set_precision(p->N14 == 32 ? 32 : 64);

    //  N 15 1: the coarsest level is agglomerated - telescoped onto ever
    //  fewer ranks in groups of about four and coarsened further there, down
    //  to one rank and a full-depth hierarchy (reefmg_core.h,
    //  set_agglomeration; patch REEFMG/0020: before it the whole coarsest
    //  level was gathered onto every rank, O(ranks) work per coarse solve).
    //  Not needed for convergence when the free surface is Dirichlet - FNPF
    //  and the NHFLOW pressure - but it replaces the coarsest-level sweeps,
    //  each a halo exchange, by a few messages within each group per V-cycle,
    //  which may pay at high rank counts.  The CFD pressure of a
    //  closed domain has no Dirichlet surface (start_solver5): there it takes
    //  out the growth of the iterations with the ranks, and it is on unless
    //  N 15 0 is given (lexer_read).  Must precede setup().
    mg.set_agglomeration(p->N15 == 1 ? 1 : 0);

    //  N 16: the V-cycle on a device - 1 (the default) the Apple Silicon GPU
    //  (Metal, in every macOS build) where it pays, 5 whatever the size of
    //  the grid (reefmg_core::device_key), 3 the reference device (the GPU
    //  kernels on the CPU, for tests).  One single-precision hierarchy of the whole domain
    //  on the device, built and cycled by rank 0 for all ranks through an
    //  MPI shared-memory window (all ranks on one node); red-black line
    //  smoothing whatever N 12 says.  BiCGStab and the exact operator stay
    //  distributed on the CPU ranks in double.  2 (Metal) and 4 (reference):
    //  the Krylov solve on the device as well - BiCGStab in single
    //  precision on the device as the preconditioner of GCR in double on
    //  the CPU ranks, about two exact-operator products per solve instead of
    //  four (reefmg_core::set_device).  Falls back to the CPU with a message
    //  if the device is not available.  Must precede setup().
    mg.set_device(reefmg_device_key(p));

    //  N 17 / N 19: V-cycles per preconditioner application and smoothing
    //  sweeps on the device (0: 2 and 2)
    mg.set_device_cycle(p->N17, p->N19);

    //  N 21: the device smoother's coefficients in half precision (16, the
    //  default) or single (32)
    mg.set_device_precision(p->N21);

    //  N 27 (FNPF) with the device: level 0 carries the regular columns' data
    //  (matrix_diag::fnpf_columns) and the device smooths them and forms their
    //  residuals from it, without their stored rows (rmg_smooth_mf)
    static_assert(matrix_diag::fnpf_columns::NC == RMG_MCN, "fnpf_columns and RMG_MC differ");
    mg.set_device_columns(p->N27 >= 1 && p->A10 == 3 && reefmg_device_key(p) > 0);

    //  N 28 (FNPF) with a V-cycle device: the outer BiCGStab on the device as well, in
    //  double-float with the exact operator - the rows from fine_column(), the regular columns
    //  (N 27) from their data; solves with cross-couplings (A 328 1, A 310 5) stay on the CPU
    {
        const int dk = reefmg_device_key(p);
        const bool on = (p->N28 == 1 && p->A10 == 3 && (dk == 1 || dk == 3 || dk == 5));
        mg.set_device_outer(on);
        if(p->N28 == 1 && !on && p->mpirank == 0)
            cout << "N 28 1: the outer iteration stays on the CPU ranks ("
                 << (p->A10 != 3 ? "FNPF only" : (dk == 0 ? "no device: N 16 0, or N 16 1 below the size limit" : "N 16 2 and 4 have the device's own Krylov solve"))
                 << ")" << endl;
    }

    //  In fp32 mode reefmg stores no double coefficients; BiCGStab takes the
    //  exact operator from REEF3D's own matrix through fine_apply().
    Mcur = 0;
    mg.set_fine_operator(this);

    p->Iarray(CVAL4, p->imax * p->jmax * (p->kmax + 2));

    // the levels with the first solve (topo): a run that never calls the solver (the semi-implicit NHFLOW, which
    // creates it for the explicit pressure) keeps no multigrid hierarchy (128^2 x 4 cells: 9 MB)
}

reefmg::~reefmg()
{
}

void reefmg::topology(lexer *p, ghostcell *pgc)
{
    int nprocs, myrank;
    MPI_Comm_size(pgc->mpi_comm, &nprocs);
    MPI_Comm_rank(pgc->mpi_comm, &myrank);

    //  The process grid comes from ghostcell's Cartesian communicator, which
    //  gcx_cart_topology has already checked against the DIVEMesh neighbours.
    //  Its dimensionality follows the decomposition: 1 when only x is split,
    //  2 when z is not, so missing coordinates are 0.
    int nd = 0;
    int dims[3] = {1, 1, 1}, per[3] = {0, 0, 0}, crd[3] = {0, 0, 0};
    MPI_Cartdim_get(pgc->cart(), &nd);
    MPI_Cart_get(pgc->cart(), nd, dims, per, crd);

    npx = dims[0];
    npy = nd > 1 ? dims[1] : 1;
    const int npz = nd > 2 ? dims[2] : 1;

    cx = crd[0];
    cy = nd > 1 ? crd[1] : 0;

    //  Periodic x/y boundaries: the halo exchange wraps around (setup).  A
    //  periodic z direction would need cyclic column solves.
    if(p->periodic3 > 0)
    {
        if(p->mpirank == 0)
            cout << "REEFMG periodic boundaries in z are not supported - the vertical "
                 << "line solver needs closed columns.  " << REEFMG_ALT << endl;

        // every rank stops here: the barrier lets rank 0 print before the abort of another rank
        MPI_Barrier(pgc->mpi_comm);
        MPI_Abort(MPI_COMM_WORLD, -2749);
    }

    //  The line relaxation solves each sigma column exactly, which requires
    //  the column to live on one rank.  For FNPF that is the natural layout.
    if(npz > 1)
    {
        if(p->mpirank == 0)
            cout << "REEFMG the grid is decomposed in z (" << npz << " ranks).  The vertical "
                 << "line solver needs each vertical column on one rank - decompose in x and y "
                 << "only (DIVEMesh M 13 0, the default; M 30 with 1 in z).  " << REEFMG_ALT << endl;

        // every rank stops here: the barrier lets rank 0 print before the abort of another rank
        MPI_Barrier(pgc->mpi_comm);
        MPI_Abort(MPI_COMM_WORLD, -2750);
    }

    //  The halo exchange sends knoy*knoz across an x face and knox*knoz across
    //  a y face, so every rank in a column must share knox and every rank in a
    //  row must share knoy.  The Cartesian check compares neighbour ranks only,
    //  not block sizes, so check it rather than discover it as an MPI
    //  truncation error.
    {
        int me[4] = {cx, cy, p->knox, p->knoy};
        std::vector<int> all(4 * nprocs, 0);
        MPI_Allgather(me, 4, MPI_INT, &all[0], 4, MPI_INT, pgc->mpi_comm);

        std::vector<int> wx(npx, -1), wy(npy, -1);
        int bad = 0;

        for(int r = 0; r < nprocs; ++r)
        {
            const int rx = all[4 * r + 0];
            const int ry = all[4 * r + 1];

            if(wx[rx] < 0)
                wx[rx] = all[4 * r + 2];
            else if(wx[rx] != all[4 * r + 2])
                bad = 1;
            if(wy[ry] < 0)
                wy[ry] = all[4 * r + 3];
            else if(wy[ry] != all[4 * r + 3])
                bad = 1;
        }

        if(bad)
        {
            if(p->mpirank == 0)
                cout << "REEFMG the decomposition has inconsistent block sizes - ranks "
                     << "sharing an x position must share knox, and likewise in y.  "
                     << REEFMG_ALT << endl;

            // every rank stops here (bad from the gathered sizes): the barrier lets rank 0 print
            MPI_Barrier(pgc->mpi_comm);
            MPI_Abort(MPI_COMM_WORLD, -2757);
        }
    }

    //  Hand the real cell widths over: DXN[i+marge] is the width of cell i and
    //  the array carries ghost cells, so DXN+marge-1 gives i = -1 .. knox.
    //  With these the coarse operators use true agglomerate volumes and centre
    //  distances, which is what makes odd local cell numbers and stretched
    //  grids behave instead of costing iterations.
    if(!mg.setup(pgc->cart(),
                 p->knox, p->knoy, p->knoz, p->gknox, p->gknoy, p->N13,
                 p->DXN + p->marge - 1, p->DYN + p->marge - 1,
                 p->periodic1 > 0, p->periodic2 > 0 && p->j_dir == 1))
    {
        if(p->mpirank == 0)
            cout << "REEFMG " << mg.err() << endl;

        MPI_Abort(MPI_COMM_WORLD, -2752);
    }

    if(p->mpirank == 0)
    {
        cout << "REEFMG procs " << npx << " x " << npy << ", local box "
             << p->knox << " x " << p->knoy << " x " << p->knoz
             << ", multigrid levels " << mg.levels() << endl;

        if(mg.agglomerated())
            cout << "REEFMG coarse-grid agglomeration: coarsest grid " << mg.agglomerated_cells()
                 << " cells, " << mg.agglomeration_info() << endl;
        else if(p->N15 == 1 && npx * npy > 1 && (p->periodic1 > 0 || p->periodic2 > 0))
            cout << "REEFMG coarse-grid agglomeration is not used with periodic boundaries" << endl;
        else if(p->N15 == 1 && npx * npy > 1)
            cout << "REEFMG coarse-grid agglomeration could not be set up" << endl;

        if(reefmg_device_key(p) > 0)
            cout << "REEFMG " << mg.device_status() << endl;

        /*if(p->knox%2!=0 || (p->knoy>1 && p->knoy%2!=0))
        cout<<"REEFMG note - odd local cell numbers give ragged coarse cells.  "
            <<"The coarse operators account for this, but even knox/knoy per rank "
            <<"still converge slightly better."<<endl;*/
    }
}

void reefmg::start(lexer *p, fdm *a, ghostcell *pgc, field &f, vec &rhsvec, int var)
{
    if(!topo)
    {
        topology(p, pgc);
        topo = true;
    }

    //  var==5: CFD pressure Poisson equation (pjm, pjm_corr; poisson_f and
    //  poisson_pcorr assemble a->M in LOOP order)
    if(var == 5)
        start_solver5(p, pgc, f, rhsvec, a->M);

    //  var==44: CFD potential-flow initialisation (potential_f, I 11 1).
    //  var==4 reaches the pressure solver only from potential_water (I 11 2),
    //  the same kind of problem assembled the same way, so it takes the same
    //  path.  The diffusion and turbulence solves use var 1-4 as well, but
    //  they go to psolv, never to the pressure solver.
    else if(var == 44 || var == 4)
        start_solver44(p, a, pgc, &f, 0, rhsvec, a->M);

    else
    {
        if(p->mpirank == 0)
            cout << "REEFMG start() only implemented for var==5 (CFD pressure) and var==4/44 "
                 << "(CFD potential).  " << REEFMG_ALT << endl;

        MPI_Abort(MPI_COMM_WORLD, -2753);
    }
}

void reefmg::startf(lexer *p, ghostcell *pgc, field &f, vec &rhs, matrix_diag &M, int var)
{
    if(p->mpirank == 0)
        cout << "REEFMG startf() not implemented.  " << REEFMG_ALT << endl;

    MPI_Abort(MPI_COMM_WORLD, -2754);
}

void reefmg::startV(lexer *p, ghostcell *pgc, double *f, vec &rhs, matrix_diag &M, int var)
{
    if(!topo)
    {
        topology(p, pgc);
        topo = true;
    }

    //  var==44: NHFLOW potential-flow initialisation (nhflow_potential_f, I 11 1)
    if(var == 44)
        start_solver44(p, 0, pgc, 0, f, rhs, M);

    else
    {
        if(p->mpirank == 0)
            cout << "REEFMG startV() only implemented for var==44 (NHFLOW potential)." << endl;

        MPI_Abort(MPI_COMM_WORLD, -2755);
    }
}

//  The NHFLOW potential problem differs from the Laplace and pressure
//  problems in one way that matters here: every boundary is Neumann - bed,
//  walls, and the top as a rigid lid - apart from prescribed inflow/outflow
//  fluxes.  The matrix is singular, and without a Dirichlet surface the
//  depth-uniform mode sees an unscreened horizontal Laplacian spanning the
//  whole domain.  Unlike FNPF, this problem needs the full hierarchy depth
//  and a coarsest level that genuinely resolves the smoothest mode: with a
//  shallow hierarchy BiCGStab still reaches its residual tolerance, but the
//  smooth part of the solution can be wrong, because the remaining residual
//  concentrates in exactly the modes where the error is amplified most.
//
//  So this solve runs on its own temporary hierarchy - double precision,
//  lexicographic smoothing, full depth - independent of the settings chosen
//  for the time-stepping solves, and freed afterwards.  With more than one
//  rank the coarsest level is agglomerated: telescoped onto ever fewer ranks
//  down to a full-depth hierarchy on one (reefmg_core.h), which resolves the
//  depth-uniform mode however many ranks there are.  Only where it is not
//  used - periodic boundaries - and the distributed coarsest grid is too
//  large to resolve without it, is the solve handed to hypre GMRES+SMG,
//  exactly as with N 10 1x, rather than risk an inaccurate initial velocity
//  field.
//
//  Thresholds from pure-Neumann tests without agglomeration: with 64
//  coarsest-level sweeps accuracy failed at 512 coarsest columns, with 128
//  it held up to 2048, so 512 at 128 sweeps keeps a 4x margin.  With
//  agglomeration every tested decomposition converged accurately.
static const long POT_COARSEST_MAX = 512;  // columns on the coarsest level
static const int POT_COARSE_SWEEPS = 128;

void reefmg::start_solver44(lexer *p, fdm *a, ghostcell *pgc, field *ff, double *f,
                            vec &rhs, matrix_diag &M)
{
    p->solveriter = 0;
    starttime = pgc->timer();

    reefmg_core pot;
    pot.set_precision(64);
    pot.set_coarse_sweeps(POT_COARSE_SWEEPS);
    pot.set_agglomeration(1);

    if(!pot.setup(pgc->cart(),
                  p->knox, p->knoy, p->knoz, p->gknox, p->gknoy, 0,
                  p->DXN + p->marge - 1, p->DYN + p->marge - 1,
                  p->periodic1 > 0, p->periodic2 > 0 && p->j_dir == 1))
    {
        if(p->mpirank == 0)
            cout << "REEFMG potential: " << pot.err() << endl;

        MPI_Abort(MPI_COMM_WORLD, -2758);
    }

    const sc_level &C = pot.coarsest();

    if(!pot.agglomerated() && (long)C.gnx * C.gny > POT_COARSEST_MAX)
    {
#ifdef REEF3D_USE_HYPRE
        if(p->mpirank == 0)
            cout << "REEFMG potential (var 44): coarsest grid " << C.gnx << " x " << C.gny
                 << " is too large to resolve this pure-Neumann problem reliably without "
                 << "agglomeration (not used with periodic boundaries) - solving it with hypre GMRES+SMG instead." << endl;

        hypre_struct fallback(p, pgc, 14, 11);

        if(ff)
            fallback.start(p, a, pgc, *ff, rhs, 44);
        else
            fallback.startV(p, pgc, f, rhs, M, 44);
        return;
#else
        // no hypre in this build: solve it with the distributed hierarchy; the smooth mode of this initial
        // potential may be inaccurate
        if(p->mpirank == 0)
            cout << "REEFMG potential (var 44): coarsest grid " << C.gnx << " x " << C.gny
                 << " is too large to resolve this pure-Neumann problem reliably without "
                 << "agglomeration (not used with periodic boundaries); no hypre in this build (hypre is opt-in: make HYPRE=1), solving it with REEFMG anyway - "
                 << "check the initial potential, or use fewer ranks for the initialisation." << endl;
#endif
    }

    fill_matrix44(p, pot, ff, f, rhs, M);
    pot.coarsen();

    double relres = 1.0;
    p->solveriter = pot.solve_auto(p->N44, p->N46, relres, 1, 1, 1);
    p->final_res = relres;

    fillbackvec44(p, pot, ff, f);

    if(p->mpirank == 0)
        cout << "REEFMG potential (var 44): levels " << pot.levels()
             << (pot.agglomerated() ? " + agglomerated coarse grid" : "")
             << "  cycles " << p->solveriter
             << "  res " << setprecision(3) << relres << "  " << setprecision(3)
             << pgc->timer() - starttime << " s" << endl;

    if(p->solveriter >= p->N46 && p->mpirank == 0)
        cout << "REEFMG potential (var 44): WARNING - iteration limit N 46 reached.  "
             << "If the prescribed inflow and outflow do not balance, the pure-Neumann "
             << "system is inconsistent and cannot converge with any solver." << endl;
}

//  Same row numbering as the assembly in nhflow_potential_f::laplace and
//  potential_f::laplace (both LOOP).  The NHFLOW routine turns dry and solid
//  cells into identity rows; the CFD routine leaves the rows it excludes
//  (air with I 21 1, direct-forcing solids, flagsf4) empty, so there a zero
//  diagonal marks the cell as outside the problem.  Either way they are kept
//  out of the multigrid rather than coarsened as if they were fluid.
//  PSI is cell-centred: IJK, not FIJK as for the FNPF potential.
void reefmg::fill_matrix44(lexer *p, reefmg_core &core, field *ff, double *f, vec &rhs, matrix_diag &M)
{
    sc_level &L = core.fine();

    std::fill(L.p.begin(), L.p.end(), 0.0);
    std::fill(L.n.begin(), L.n.end(), 0.0);
    std::fill(L.s.begin(), L.s.end(), 0.0);
    std::fill(L.w.begin(), L.w.end(), 0.0);
    std::fill(L.e.begin(), L.e.end(), 0.0);
    std::fill(L.t.begin(), L.t.end(), 0.0);
    std::fill(L.b.begin(), L.b.end(), 0.0);
    std::fill(L.u.begin(), L.u.end(), 0.0);
    std::fill(L.f.begin(), L.f.end(), 0.0);
    std::fill(L.act.begin(), L.act.end(), 0);

    count = 0;
    LOOP
    {
        CVAL4[IJK] = count;
        ++count;
    }

    PLAINLOOP
    {
        const long q = L.idx(i, j, k);

        const bool act = ff ? (p->flag4[IJK] > 0 && M.p[CVAL4[IJK]] != 0.0)              // CFD
                            : (p->flag4[IJK] > 0 && p->wet[IJ] == 1 && p->DF[IJK] > 0);  // NHFLOW
        if(act)
        {
            n = CVAL4[IJK];

            L.p[q] = M.p[n];
            L.n[q] = M.n[n];  // i+1
            L.s[q] = M.s[n];  // i-1
            L.w[q] = M.w[n];  // j+1
            L.e[q] = M.e[n];  // j-1
            L.t[q] = M.t[n];  // k+1
            L.b[q] = M.b[n];  // k-1

            L.f[q] = rhs.V[n];
            L.u[q] = ff ? (*ff)(i, j, k) : f[IJK];
            L.act[q] = 1;

            if(L.u[q] != L.u[q] || L.f[q] != L.f[q])
                p->solver_error = 1;
        }
        else
            L.p[q] = 1.0;  // identity row
    }
}

void reefmg::fillbackvec44(lexer *p, reefmg_core &core, field *ff, double *f)
{
    sc_level &L = core.fine();

    if(ff)
    {
        PLAINLOOP
        {
            const long q = L.idx(i, j, k);
            if(L.act[q])
                (*ff)(i, j, k) = L.u[q];
        }
        return;
    }

    PLAINLOOP
    PFLUIDCHECK
    f[IJK] = L.u[L.idx(i, j, k)];
}

void reefmg::startM(lexer *p, ghostcell *pgc, double *x, double *rhs, double *M, int var)
{
}

void reefmg::startF(lexer *p, ghostcell *pgc, double *f, vec &rhs, matrix_diag &M, int var)
{
    if(!topo)
    {
        topology(p, pgc);
        topo = true;
    }

    if(var == 8)
        start_solver8(p, pgc, f, rhs, M, var);

    else
    {
        if(p->mpirank == 0)
            cout << "REEFMG startF() only implemented for var==8 (FNPF Laplace)." << endl;

        MPI_Abort(MPI_COMM_WORLD, -2756);
    }
}

void reefmg::start_solver8(lexer *p, ghostcell *pgc, double *f, vec &rhs,
                           matrix_diag &M, int var)
{
    p->solveriter = 0;

    //  FNPF step profile (fnpf_prof, inside the Laplace scope only): the parts of this solve
    const bool prof = fnpf_prof::in_laplace();
    const double tprof0 = pgc->timer();
    double k0[4], d0[4];
    mg.krylov_times(k0);
    mg.device_times(d0);
    const double pc0 = mg.precondition_time();

    starttime = pgc->timer();
    fill_matrix8(p, f, rhs, M);
    const double filltime = pgc->timer() - starttime;
    p->matrixtime += filltime;

    //  A 328 1: BiCGStab with the full sigma operator (fine_apply), the
    //  V-cycle on its 7-point part as preconditioner.
    mg.set_fine_exact(mixed);

    //  Coarse operators are rebuilt from the fine coefficients every solve.
    //  This is a sweep over 4/3 of the fine grid with no RAP, so the moving
    //  free surface costs essentially nothing.
    //  The same rows as the last solve (and the same wet/dry pattern): the
    //  coarse levels and line factorisations are kept, bit for bit those a
    //  coarsen() would make.  The psi solves of the FNPF floating bodies
    //  (fnpf_6DOF: pressure every stage, the unit modes of the added mass)
    //  have the rows of the phi solve before them: the coarsening was 10-15 %
    //  of such a 3-cycle solve.  The rows are compared by their hash
    //  (matrix_diag_hash.h, no copy); the fine level and the Krylov operator
    //  are filled from the rows every solve as before.  The decision is the
    //  same on all ranks (the coarse-grid agglomeration is collective).  Only
    //  where solves with the same rows follow each other: FNPF with resolved
    //  bodies (X 10 1) or the Picard passes of A 324; otherwise every solve
    //  has new rows and the hash (about a sixth of a coarsening) is not made.
    starttime = pgc->timer();
    if(p->A10 == 3 && (p->X10 == 1 || p->A324 > 0))
    {
        matrix_diag_hash_state H;
        H.add(M);
        const unsigned long long h = H.value() ^ (mixed ? 1ULL : 0ULL);

        int changed = (!mkey_ok || fill_topo || h != mkey) ? 1 : 0;
        if(pgc->globalisum(changed) > 0)
        {
            mg.coarsen();
            coarsened = true;
            mkey = h;
            mkey_ok = true;
        }
    }
    else
    {
        //  FNPF theta-Robin corrector passes: the coarse levels of the last solve
        int keep = (keep_coarse && coarsened && !fill_topo) ? 1 : 0;
        if(pgc->globalimin(keep) == 1)
            mg.refactor_fine();
        else
            mg.coarsen();
        coarsened = true;
        mkey_ok = false;
    }
    keep_coarse = false;
    const double coarsentime = pgc->timer() - starttime;

    //  N 27 2: the matrix-free products against the stored rows
    if(mfuse && M.mf.check)
        mf_check(p, pgc);

    starttime = pgc->timer();
    double relres = 1.0;
    p->solveriter = mg.solve_auto(p->N44, p->N46, relres, presweep, postsweep, solve_mode);
    const double solvetime = pgc->timer() - starttime;

    p->final_res = relres;

    //  N 28 direct: the solution is in f already (fine_solution)
    if(direct)
    {
        if(vecnan)
            p->solver_error = 1;
        vecnan = false;
        direct = false;
        mg.set_device_direct(false);
    }
    else
        fillbackvec8(p, f);

    //  N 27: the columns are those of this assembly only
    M.mf.on = false;
    mfuse = false;

    //  FNPF step profile: the parts of this solve on this rank (the times of the core are cumulative)
    if(prof)
    {
        double k1[4], d1[4];
        mg.krylov_times(k1);
        mg.device_times(d1);
        const double pc1 = mg.precondition_time();

        fnpf_prof::sub(fnpf_prof::mg_total, pgc->timer() - tprof0);
        fnpf_prof::sub(fnpf_prof::mg_fill, filltime);
        fnpf_prof::sub(fnpf_prof::mg_coarsen, coarsentime);
        fnpf_prof::sub(fnpf_prof::mg_upload, d1[0] - d0[0]);
        fnpf_prof::sub(fnpf_prof::mg_solve, solvetime);
        fnpf_prof::sub(fnpf_prof::kr_precond, (pc1 - pc0) + (k1[3] - k0[3]));
        fnpf_prof::sub(fnpf_prof::kr_operator, k1[0] - k0[0]);
        fnpf_prof::sub(fnpf_prof::kr_halo, k1[1] - k0[1]);
        fnpf_prof::sub(fnpf_prof::kr_reduce, k1[2] - k0[2]);
        fnpf_prof::sub(fnpf_prof::dev_transfers, d1[1] - d0[1]);
        fnpf_prof::sub(fnpf_prof::dev_barriers, d1[2] - d0[2]);
        fnpf_prof::sub(fnpf_prof::dev_wait, d1[3] - d0[3]);
    }

    if(p->mpirank == 0 && p->count % p->P12 == 0 && !solver_print_quiet())
        cout << "REEFMG cycles " << p->solveriter
             << "  res " << setprecision(3) << relres
             << "  coarsen " << setprecision(3) << coarsentime
             << " s  solve " << setprecision(3) << solvetime << " s" << endl;

    //  N 16: where the time of this coarsen and solve went (rank 0)
    if(mg.on_device())
    {
        if(p->mpirank == 0 && p->count % p->P12 == 0 && !solver_print_quiet())
            cout << "REEFMG device: " << mg.device_timing() << endl;
        mg.reset_timers();
    }

    if(p->solveriter >= p->N46 && p->mpirank == 0)
        cout << "REEFMG WARNING - iteration limit N 46 = " << p->N46 << " reached, res "
             << relres << endl;
}

void reefmg::fill_matrix8(lexer *p, double *f, vec &rhs, matrix_diag &M)
{
    sc_level &L = mg.fine();
    const bool fp32 = (mg.precision() == 32);
    const int nzl = L.nz;

    Mcur = &M;

    //  A 328 1 (FNPF) / A 529 1 (NHFLOW): the Laplace / Poisson assembly has sized
    //  the cross-couplings nt..eb. BiCGStab then multiplies through fine_apply(),
    //  which needs rowmap and colrow0 also in fp64 mode.
    cross = ((p->A328 == 1 || p->A529 == 1) && !M.nt.empty() && M.nt.size() == M.p.size());
    colx = !M.xcol.empty();
    mixed = cross || colx;
    const bool rmap = fp32 || mixed;

    //  N 27: the regular columns of the 7-point operator without their stored rows (matrix_diag.h)
    mfuse = M.mf.on && fp32 && !mixed && M.mf.nz == nzl && M.mf.ny == L.ny && M.mf.col.size() == size_t(L.nx) * size_t(L.ny) * matrix_diag::fnpf_columns::NC;

    //  N 27 on the device: the columns go with the next upload (reefmg_core::device_upload)
    if(mfuse && mg.device_columns())
        mg.set_fine_columns(M.mf.col.data(), M.mf.reg.data(), M.mf.lay.data());

    //  N 28: the device solve takes u and f straight from f and the right-hand side (fine_vectors) and
    //  gives the solution back into f (fine_solution): the fine level's u and f are not filled
    pcur = p;
    fcur = f;
    rcur = rhs.V.data();
    direct = fp32 && !mixed && mg.device_solve_ready();
    mg.set_device_direct(direct);

    //  First call: zero everything once (this also leaves the halo of the
    //  coefficients, f and act at zero for good - nothing else writes it) and
    //  number the rows. CVAL4 depends on flag4 only, which is fixed.
    const bool first = !fill_ini;

    if(first)
    {
        if(fp32)
        {
            std::fill(L.pf.begin(), L.pf.end(), 0.0f);
            std::fill(L.nf.begin(), L.nf.end(), 0.0f);
            std::fill(L.sf.begin(), L.sf.end(), 0.0f);
            std::fill(L.wf.begin(), L.wf.end(), 0.0f);
            std::fill(L.ef.begin(), L.ef.end(), 0.0f);
            std::fill(L.tf.begin(), L.tf.end(), 0.0f);
            std::fill(L.bf.begin(), L.bf.end(), 0.0f);
        }
        else
        {
            std::fill(L.p.begin(), L.p.end(), 0.0);
            std::fill(L.n.begin(), L.n.end(), 0.0);
            std::fill(L.s.begin(), L.s.end(), 0.0);
            std::fill(L.w.begin(), L.w.end(), 0.0);
            std::fill(L.e.begin(), L.e.end(), 0.0);
            std::fill(L.t.begin(), L.t.end(), 0.0);
            std::fill(L.b.begin(), L.b.end(), 0.0);
        }
        std::fill(L.u.begin(), L.u.end(), 0.0);
        std::fill(L.f.begin(), L.f.end(), 0.0);
        std::fill(L.act.begin(), L.act.end(), 0);

        //  same cell numbering as the Laplace assembly in fnpf_laplace_*
        count = 0;
        LOOP
        {
            CVAL4[IJK] = count;
            ++count;
        }

        fill_ini = true;
    }
    else if(!direct)
    {
        //  the solve leaves neighbour values in the halo of u; the original
        //  per-solve fill reset it to zero, so do the same for the halo only
        for(int ii = -1; ii <= L.nx; ++ii)
            for(int jj = -1; jj <= L.ny; ++jj)
                if(ii < 0 || ii >= L.nx || jj < 0 || jj >= L.ny)
                {
                    double *uc = &L.u[L.idx(ii, jj, 0)];
                    for(int kk = 0; kk < nzl; ++kk)
                        uc[kk] = 0.0;
                }
    }

    //  rowmap and colrow0 depend on flag7 (fixed) and wet: rebuild them only
    //  when the wet/dry pattern has changed since the last build
    const size_t nsl = size_t(p->imax) * size_t(p->jmax);
    bool topo = first || wetsig.size() != nsl;

    if(!topo)
        for(size_t q = 0; q < nsl; ++q)
            if(wetsig[q] != p->wet[q])
            {
                topo = true;
                break;
            }

    fill_topo = topo;

    //  rowmap and colrow0 are also built when the Krylov operator is needed
    //  for the first time after solves without it (A 310 5: the theta-Robin
    //  solves with xcol between plain Dirichlet solves)
    if(topo && !rmap)
        rmap_ok = false;

    const bool rtopo = rmap && (topo || !rmap_ok);

    if(topo)
        wetsig.assign(p->wet, p->wet + nsl);

    if(rtopo)
    {
        if((long)rowmap.size() != L.size())
            rowmap.resize(L.size());
        std::fill(rowmap.begin(), rowmap.end(), -1);
    }

    //  One pass per column. Every interior entry is written each call, so the
    //  result is the same as zero-filling everything and writing the active
    //  rows, as before. Rows of a column are consecutive in M, f and CVAL4.
    const double *const Mp = M.p.data(), *const Mn = M.n.data(), *const Ms = M.s.data(), *const Mw = M.w.data();
    const double *const Me = M.e.data(), *const Mt = M.t.data(), *const Mb = M.b.data(), *const R = rhs.V.data();
    const int *const flag7 = p->flag7;
    int err = 0;

    //  N 27 with the device in mode 2: the rows of a regular column are needed nowhere on level 0
    const bool mfskip = mfuse && fp32 && mg.device_columns_norows();

    ILOOP
    JLOOP
    {
        k = 0;
        const int fc = FIJK;  // f / flag7 index of k=0
        const int cc = IJK;   // CVAL4 index of k=0
        const int w = p->wet[IJ];
        const long q0 = L.idx(i, j, 0);
        const bool skiprow = mfskip && M.mf.reg[(size_t)i * L.ny + j];

        for(int kk = 0; kk < nzl; ++kk)
        {
            const long q = q0 + kk;

            if(flag7[fc + kk] > 0 && w > 0)  // FPWDCHECK
            {
                const int r = CVAL4[cc + kk];

                if(fp32)
                {
                    if(!skiprow)
                    {
                        L.pf[q] = (float)Mp[r];
                        L.nf[q] = (float)Mn[r];  // i+1
                        L.sf[q] = (float)Ms[r];  // i-1
                        L.wf[q] = (float)Mw[r];  // j+1
                        L.ef[q] = (float)Me[r];  // j-1
                        L.tf[q] = (float)Mt[r];  // k+1
                        L.bf[q] = (float)Mb[r];  // k-1
                    }
                    if(rtopo)
                        rowmap[q] = r;
                }
                else
                {
                    L.p[q] = Mp[r];
                    L.n[q] = Mn[r];  // i+1
                    L.s[q] = Ms[r];  // i-1
                    L.w[q] = Mw[r];  // j+1
                    L.e[q] = Me[r];  // j-1
                    L.t[q] = Mt[r];  // k+1
                    L.b[q] = Mb[r];  // k-1
                    if(rtopo)
                        rowmap[q] = r;
                }

                L.act[q] = 1;

                if(!direct)
                {
                    const double fv = R[r], uv = f[fc + kk];
                    L.f[q] = fv;
                    L.u[q] = uv;

                    if(uv != uv || fv != fv)
                        err = 1;
                }
            }
            else
            {
                //  FSWDCHECK: identity row, passes harmlessly through the
                //  line solve; any other cell: all zero (as after the fill)
                const bool ident = (flag7[fc + kk] <= 0 || w == 0);

                if(fp32)
                {
                    L.pf[q] = ident ? 1.0f : 0.0f;
                    L.nf[q] = L.sf[q] = L.wf[q] = L.ef[q] = L.tf[q] = L.bf[q] = 0.0f;
                }
                else
                {
                    L.p[q] = ident ? 1.0 : 0.0;
                    L.n[q] = L.s[q] = L.w[q] = L.e[q] = L.t[q] = L.b[q] = 0.0;
                }

                if(!direct)
                {
                    L.f[q] = 0.0;
                    L.u[q] = 0.0;
                }
                L.act[q] = 0;
            }
        }
    }

    if(err)
        p->solver_error = 1;

    //  the next assembly may leave out the rows of the regular columns (fnpf_laplace_cds2, matrix_diag.h)
    M.mf.norows = mfskip && M.mf.check == 0;

    //  A 310 5: the in-column couplings xcol (row k to k-3, k-4, ... of the higher-order free-surface stencils)
    //  lumped into the k-1 coupling of the V-cycle operator: the line solve stays tridiagonal, and the row sums
    //  - the constant mode of a column, which carries the Neumann-like top rows of shallow columns at large steps -
    //  are those of the exact operator, which the Krylov iteration applies (fine_apply)
    if(colx)
        for(const matrix_diag::colcoupling &X : M.xcol)
        {
            const long q = L.idx(X.i, X.j, X.k);
            if(!L.act[q])
                continue;
            if(fp32)
                L.bf[q] += (float)X.v;
            else
                L.b[q] += X.v;
        }

    //  First row of every column whose cells are all active and numbered
    //  consecutively - every fully wet column, given CVAL4's LOOP order -
    //  so that fine_apply() can run it as a plain stencil.
    if(rtopo)
    {
        build_colrow0(L);
        rmap_ok = true;
    }
}

void reefmg::build_colrow0(const sc_level &L)
{
    const int nzl = L.nz;

    colrow0.assign((long)L.nx * L.ny, -1);

    for(int ii = 0; ii < L.nx; ++ii)
        for(int jj = 0; jj < L.ny; ++jj)
        {
            const long col = L.idx(ii, jj, 0);
            const int r0 = rowmap[col];
            if(r0 < 0)
                continue;

            int ok = 1;
            for(int kk = 1; kk < nzl; ++kk)
                if(rowmap[col + kk] != r0 + kk)
                {
                    ok = 0;
                    break;
                }
            if(ok)
                colrow0[(long)ii * L.ny + jj] = r0;
        }
}

//  N 27: y = A x in one regular column (matrix_diag.h, fnpf_columns): the bed row k = 0 and the
//  polynomials of the column from cc, the layer factors s_k, A_k, B_k, C_k from ls (4 arrays of nz).
//  The rows as sums of independent terms, for SIMD over k (the number of rows as a run-time value
//  measured faster than fixed at compile time: apply_bench, M3 Max); the top row has no coupling to
//  the free-surface node above it:
//      y_k = hxy x_k + (mn x_n + ms x_s) + (mw x_w + me x_e)
//            + s2 (A_k (x_k - x_k+1) + B_k (x_k - x_k-1)) - sxx C_k (x_k+1 - x_k-1)
//  which is mp x_k + mt x_k+1 + mb x_k-1 + ... of the rows (matrix_diag.h) to round-off.
static inline void mf_column(const double *__restrict cc, const double *__restrict ls,
                             const double *__restrict xc, const double *__restrict xn, const double *__restrict xs,
                             const double *__restrict xw, const double *__restrict xe, double *__restrict yc, int nz)
{
    typedef matrix_diag::fnpf_columns F;
    const double *__restrict lA = ls + nz, *__restrict lB = lA + nz, *__restrict lC = lB + nz;
    const double mn = cc[F::mn], ms = cc[F::ms], mw = cc[F::mw], me = cc[F::me], hxy = cc[F::hxy];
    const double cg = cc[F::g], cd = cc[F::d], ce = cc[F::e], ca = cc[F::a], cb = cc[F::b];

    //  k = 0: the bed row
    double v0 = cc[F::p0] * xc[0] + cc[F::n0] * xn[0] + cc[F::s0] * xs[0] + cc[F::w0] * xw[0] + cc[F::e0] * xe[0];
    if(nz > 1)
        v0 += cc[F::t0] * xc[1];
    yc[0] = v0;

    if(nz < 2)
        return;

    for(int k = 1; k < nz - 1; ++k)
    {
        const double s = ls[k];
        const double s2 = cg + s * (cd + s * ce);
        const double sxx = ca + s * cb;
        const double x0 = xc[k], xp = xc[k + 1], xm = xc[k - 1];
        const double hz = (mn * xn[k] + ms * xs[k]) + (mw * xw[k] + me * xe[k]);
        const double vz = s2 * (lA[k] * (x0 - xp) + lB[k] * (x0 - xm)) - (sxx * lC[k]) * (xp - xm);
        yc[k] = (hxy * x0 + hz) + vz;
    }

    const int k = nz - 1;
    const double s = ls[k];
    const double s2 = cg + s * (cd + s * ce);
    const double sxx = ca + s * cb;
    const double x0 = xc[k], xm = xc[k - 1];
    const double hz = (mn * xn[k] + ms * xs[k]) + (mw * xw[k] + me * xe[k]);
    const double vz = s2 * (lA[k] * x0 + lB[k] * (x0 - xm)) + (sxx * lC[k]) * xm;
    yc[k] = (hxy * x0 + hz) + vz;
}

//  y = A x with the exact double operator, read from REEF3D's matrix_diag.
//  Used by the Krylov iteration in fp32 mode, where reefmg keeps no double
//  coefficients.  CVAL4 numbers rows in LOOP order - i, then j, then k
//  innermost - which is also reefmg's layout, so the rows are read
//  sequentially down each column.  A different row order would still be
//  correct but scatter these reads and cost several times more.
void reefmg::fine_apply(const sc_level &L, const double *x, double *y)
{
    const matrix_diag &M = *Mcur;
    const long sx = (long)(L.ny + 2) * L.nz, sy = L.nz;
    const int nzl = L.nz;
    const int *rm = &rowmap[0];

    //  the active columns only (reefmg_core::fine_activity): the entries of the
    //  others are zero in x and y and stay so
    const long nac = (long)L.acol.size();
    for(long a = 0; a < nac; ++a)
    {
        const int ii = L.acol[a] / L.ny, jj = L.acol[a] % L.ny;
        const long col = L.aoff[a];
        const int r0 = colrow0[(long)ii * L.ny + jj];

        //  Fully active column with consecutive rows: contiguous slices of M,
        //  no per-cell branches, the same stencil as the internal multiply.
        //  Terms are added in the same order as the per-cell path below, so
        //  both give bit-identical results.
        if(r0 >= 0)
        {
            const double *P = M.p.data() + r0, *Nn = M.n.data() + r0, *S = M.s.data() + r0, *W = M.w.data() + r0, *E = M.e.data() + r0;
            const double *T = M.t.data() + r0, *B = M.b.data() + r0;
            const double *xc = x + col, *xn = xc + sx, *xs = xc - sx, *xw = xc + sy, *xe = xc - sy;
            double *yc = y + col;

            //  N 27: a regular column without its stored rows (matrix_diag.h, fnpf_columns)
            if(mfuse && M.mf.reg[L.acol[a]])
            {
                const double *cc = M.mf.col.data() + (long)L.acol[a] * matrix_diag::fnpf_columns::NC;
                const double *ls = M.mf.lay.data();
                mf_column(cc, ls, xc, xn, xs, xw, xe, yc, nzl);
                continue;
            }

            for(int kk = 0; kk < nzl; ++kk)
                yc[kk] = P[kk] * xc[kk] + Nn[kk] * xn[kk] + S[kk] * xs[kk] + W[kk] * xw[kk] + E[kk] * xe[kk];
            for(int kk = 0; kk < nzl - 1; ++kk)
                yc[kk] += T[kk] * xc[kk + 1];
            for(int kk = 1; kk < nzl; ++kk)
                yc[kk] += B[kk] * xc[kk - 1];

            //  A 328 1: sigma cross-couplings (i+-1,k+-1), (j+-1,k+-1)
            if(cross)
            {
                const double *NT = M.nt.data() + r0, *NB = M.nb.data() + r0, *ST = M.st.data() + r0, *SB = M.sb.data() + r0;
                const double *WT = M.wt.data() + r0, *WB = M.wb.data() + r0, *ET = M.et.data() + r0, *EB = M.eb.data() + r0;

                for(int kk = 0; kk < nzl - 1; ++kk)
                    yc[kk] += NT[kk] * xn[kk + 1] + ST[kk] * xs[kk + 1] + WT[kk] * xw[kk + 1] + ET[kk] * xe[kk + 1];
                for(int kk = 1; kk < nzl; ++kk)
                    yc[kk] += NB[kk] * xn[kk - 1] + SB[kk] * xs[kk - 1] + WB[kk] * xw[kk - 1] + EB[kk] * xe[kk - 1];
            }
            continue;
        }

        //  general path: dry or solid cells, or non-consecutive rows
        for(int kk = 0; kk < L.nz; ++kk)
        {
            const long q = col + kk;
            const int r = rm[q];
            if(r < 0)
            {
                y[q] = x[q];
                continue;
            }

            double v = M.p[r] * x[q] + M.n[r] * x[q + sx] + M.s[r] * x[q - sx] + M.w[r] * x[q + sy] + M.e[r] * x[q - sy];
            if(kk < L.nz - 1)
                v += M.t[r] * x[q + 1];
            if(kk > 0)
                v += M.b[r] * x[q - 1];

            if(cross)
            {
                if(kk < L.nz - 1)
                    v += M.nt[r] * x[q + sx + 1] + M.st[r] * x[q - sx + 1] + M.wt[r] * x[q + sy + 1] + M.et[r] * x[q - sy + 1];
                if(kk > 0)
                    v += M.nb[r] * x[q + sx - 1] + M.sb[r] * x[q - sx - 1] + M.wb[r] * x[q + sy - 1] + M.eb[r] * x[q - sy - 1];
            }
            y[q] = v;
        }
    }

    //  A 310 5: couplings of single rows within their column
    if(colx)
        for(const matrix_diag::colcoupling &X : M.xcol)
            y[L.idx(X.i, X.j, X.k)] += X.v * x[L.idx(X.i, X.j, X.kc)];
}

//  N 28: the double rows of column (i,j), as fine_apply's general path reads them (rowmap);
//  an inactive cell (no row) gets zeros
bool reefmg::fine_column(const sc_level &L, int i, int j, double *const c[7]) const
{
    if(!Mcur || rowmap.empty())
        return false;
    const matrix_diag &M = *Mcur;
    const long col = L.idx(i, j, 0);
    for(int kk = 0; kk < L.nz; ++kk)
    {
        const int r = rowmap[col + kk];
        if(r < 0)
        {
            for(int m = 0; m < 7; ++m)
                c[m][kk] = 0.0;
            continue;
        }
        c[0][kk] = M.p[r];
        c[1][kk] = M.n[r];
        c[2][kk] = M.s[r];
        c[3][kk] = M.w[r];
        c[4][kk] = M.e[r];
        c[5][kk] = M.t[r];
        c[6][kk] = M.b[r];
    }
    return true;
}

//  N 28 direct (fill_matrix8): u and b of column (i,j) straight from f and the right-hand side, as
//  fill_matrix8 would copy them (zero where the cell is not a row); a NaN sets solver_error after the solve
void reefmg::fine_vectors(const sc_level &L, int i, int j, double *u, double *b) const
{
    const lexer *p = pcur;
    //  FIJK, IJK, IJ at k = 0 (i, j: the local indices of ILOOP, JLOOP and of the fine level)
    const long fc = (long)(i - p->imin) * p->jmax * p->kmaxF + (long)(j - p->jmin) * p->kmaxF - p->kmin;
    const long cc = (long)(i - p->imin) * p->jmax * p->kmax + (long)(j - p->jmin) * p->kmax - p->kmin;
    const int w = p->wet[(i - p->imin) * p->jmax + (j - p->jmin)];
    const int *const flag7 = p->flag7;
    bool nan = false;
    for(int kk = 0; kk < L.nz; ++kk)
    {
        if(flag7[fc + kk] > 0 && w > 0)
        {
            const double uv = fcur[fc + kk], fv = rcur[CVAL4[cc + kk]];
            u[kk] = uv;
            b[kk] = fv;
            if(uv != uv || fv != fv)
                nan = true;
        }
        else
            u[kk] = b[kk] = 0.0;
    }
    if(nan)
        vecnan = true;
}

void reefmg::fine_solution(const sc_level &L, int i, int j, const double *u)
{
    const lexer *p = pcur;
    const long fc = (long)(i - p->imin) * p->jmax * p->kmaxF + (long)(j - p->jmin) * p->kmaxF - p->kmin;
    const int w = p->wet[(i - p->imin) * p->jmax + (j - p->jmin)];
    const int *const flag7 = p->flag7;
    for(int kk = 0; kk < L.nz; ++kk)
        if(flag7[fc + kk] > 0 && w > 0)
            fcur[fc + kk] = u[kk];
}

//  N 27 2: y = A x for a random x, matrix-free in the regular columns and from the stored rows; the largest
//  difference of a row relative to the sum of |a_ij x_j| of its stored couplings (round-off: a few 1e-16), and
//  the share of the active columns that are regular
void reefmg::mf_check(lexer *p, ghostcell *pgc)
{
    sc_level &L = mg.fine();
    const long N = L.size();
    std::vector<double> xv(N, 0.0), y1(N, 0.0), y2(N, 0.0);

    //  a fixed pseudo-random sequence (the same on every run), different on every rank and solve
    unsigned long long st = 0x9E3779B97F4A7C15ULL * (unsigned long long)(p->mpirank + 1) + (unsigned long long)(++mfcheck_n);
    for(long q = 0; q < N; ++q)
        if(L.act[q])
        {
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            xv[q] = double(st >> 11) * (1.0 / 9007199254740992.0) - 0.5;
        }
    mg.halo_vec(L, xv);

    fine_apply(L, xv.data(), y1.data());
    mfuse = false;
    fine_apply(L, xv.data(), y2.data());
    mfuse = true;

    //  per row: |difference| / sum |a_ij x_j| of the stored row
    const matrix_diag &M = *Mcur;
    const long sx = (long)(L.ny + 2) * L.nz, sy = L.nz;
    double dmax = 0.0, nreg = 0.0, nact = 0.0;
    for(long q = 0; q < N; ++q)
        if(L.act[q] && rowmap[q] >= 0)
        {
            const int r = rowmap[q];
            const int kk = int(q % L.nz);
            double sc = fabs(M.p[r] * xv[q]) + fabs(M.n[r] * xv[q + sx]) + fabs(M.s[r] * xv[q - sx]) + fabs(M.w[r] * xv[q + sy]) + fabs(M.e[r] * xv[q - sy]);
            if(kk < L.nz - 1)
                sc += fabs(M.t[r] * xv[q + 1]);
            if(kk > 0)
                sc += fabs(M.b[r] * xv[q - 1]);
            const double d = sc > 0.0 ? fabs(y1[q] - y2[q]) / sc : fabs(y1[q] - y2[q]);
            dmax = std::max(dmax, d);
        }
    for(const int ac : L.acol)
    {
        nact += 1.0;
        if(colrow0[ac] >= 0 && Mcur->mf.reg[ac])
            nreg += 1.0;
    }

    dmax = pgc->globalmax(dmax);
    nreg = pgc->globalsum(nreg);
    nact = pgc->globalsum(nact);

    if(p->mpirank == 0)
        cout << "N 27 2: matrix-free A x against the rows: max over the rows of |difference| / sum |a_ij x_j| " << setprecision(3)
             << dmax << ", regular columns " << (nact > 0.0 ? 100.0 * nreg / nact : 0.0) << " %" << endl;
}

void reefmg::fillbackvec8(lexer *p, double *f)
{
    sc_level &L = mg.fine();

    PLAINLOOP
    {
        FPWDCHECK
        f[FIJK] = L.u[L.idx(i, j, k)];
    }
}

//  ---------------------------------------------------------------------------
//  REEF3D::CFD pressure Poisson equation, start(...,5)
//
//  The operator is poisson_pcorr: a 7-point stencil in 1/rho on the
//  cell-centred Cartesian grid, rows in LOOP order (flag4>0).  A face where
//  the normal velocity is prescribed - walls, the lid, the bed, embedded
//  solids, inflow and wave generation - is Neumann for the pressure
//  correction: its coupling is taken out of the row and out of the diagonal.
//  Only open boundaries (outflow, patch outlets) keep a fixed value on the
//  diagonal.  A closed domain is therefore the Neumann problem with one
//  pinned face, unlike the FNPF Laplace equation with its Dirichlet free
//  surface: nearly singular, and its smooth modes are left to the coarsest
//  level.  That level stops at 4-7 columns per rank, so it grows with the
//  ranks and its 16 sweeps do not resolve them.  On one rank BiCGStab makes
//  up for it; on several ranks it costs iterations (2D wave tank, 1600 x 80
//  cells: 4.0, 6.2, 8.9 and 14.4 iterations per solve on 1, 4, 8 and 16
//  ranks).  The agglomerated coarse solve, N 15 1, takes that back (4.0, 4.7,
//  5.3 and 6.0) and is the default for CFD (lexer_read); the solve runs on
//  the time-stepping hierarchy either way.  Since patch REEFMG/0020 it is
//  telescoped (reefmg_core.h), so that it stays cheap on many ranks: 1.84 M
//  cells on 31 x 4 ranks, 16 iterations, against 19 with the whole coarsest
//  level (139 k cells) on every rank and 40 without agglomeration.
//
//  Two things differ from FNPF:
//   - the active cells come from flag4, which changes with moving bodies
//     and topography updates, so rows are renumbered and rowmap/colrow0
//     rebuilt on every solve - one pass over the grid, as hypre_struct
//     does in fill_matrix4;
//   - a column can hold solid cells anywhere, e.g. under a variable bed.
//     They become identity rows, which the column solve passes through
//     and the coarsening leaves out (act = 0).
//  The density jump across the free surface lies mostly along the columns,
//  where the line solve treats it exactly.
//  ---------------------------------------------------------------------------

void reefmg::start_solver5(lexer *p, ghostcell *pgc, field &f, vec &rhs, matrix_diag &M)
{
    p->solveriter = 0;

    starttime = pgc->timer();
    fill_matrix5(p, f, rhs, M);
    p->matrixtime += pgc->timer() - starttime;

    mg.set_fine_exact(false);

    starttime = pgc->timer();
    mg.coarsen();
    coarsened = false;  //  not the var-8 hierarchy (keep_coarse)
    mkey_ok = false;
    const double coarsentime = pgc->timer() - starttime;

    starttime = pgc->timer();
    double relres = 1.0;
    p->solveriter = mg.solve_auto(p->N44, p->N46, relres, presweep, postsweep, solve_mode);
    const double solvetime = pgc->timer() - starttime;

    p->final_res = relres;

    fillbackvec5(p, f);

    if(p->mpirank == 0 && p->count % p->P12 == 0 && !solver_print_quiet())
        cout << "REEFMG cycles " << p->solveriter
             << "  res " << setprecision(3) << relres
             << "  coarsen " << setprecision(3) << coarsentime
             << " s  solve " << setprecision(3) << solvetime << " s" << endl;

    //  N 16: where the time of this coarsen and solve went (rank 0)
    if(mg.on_device())
    {
        if(p->mpirank == 0 && p->count % p->P12 == 0 && !solver_print_quiet())
            cout << "REEFMG device: " << mg.device_timing() << endl;
        mg.reset_timers();
    }

    if(p->solveriter >= p->N46 && p->mpirank == 0)
        cout << "REEFMG WARNING - iteration limit N 46 = " << p->N46 << " reached, res "
             << relres << endl;
}

void reefmg::fill_matrix5(lexer *p, field &f, vec &rhs, matrix_diag &M)
{
    sc_level &L = mg.fine();
    const bool fp32 = (mg.precision() == 32);

    Mcur = &M;
    mixed = false;

    //  First call: zero everything once, so the halo of the coefficients,
    //  f and act stays at zero for good.  Later calls reset the halo of u
    //  only; the interior is rewritten below.
    if(!fill_ini)
    {
        if(fp32)
        {
            std::fill(L.pf.begin(), L.pf.end(), 0.0f);
            std::fill(L.nf.begin(), L.nf.end(), 0.0f);
            std::fill(L.sf.begin(), L.sf.end(), 0.0f);
            std::fill(L.wf.begin(), L.wf.end(), 0.0f);
            std::fill(L.ef.begin(), L.ef.end(), 0.0f);
            std::fill(L.tf.begin(), L.tf.end(), 0.0f);
            std::fill(L.bf.begin(), L.bf.end(), 0.0f);
        }
        else
        {
            std::fill(L.p.begin(), L.p.end(), 0.0);
            std::fill(L.n.begin(), L.n.end(), 0.0);
            std::fill(L.s.begin(), L.s.end(), 0.0);
            std::fill(L.w.begin(), L.w.end(), 0.0);
            std::fill(L.e.begin(), L.e.end(), 0.0);
            std::fill(L.t.begin(), L.t.end(), 0.0);
            std::fill(L.b.begin(), L.b.end(), 0.0);
        }
        std::fill(L.u.begin(), L.u.end(), 0.0);
        std::fill(L.f.begin(), L.f.end(), 0.0);
        std::fill(L.act.begin(), L.act.end(), 0);

        fill_ini = true;
    }
    else
    {
        for(int ii = -1; ii <= L.nx; ++ii)
            for(int jj = -1; jj <= L.ny; ++jj)
                if(ii < 0 || ii >= L.nx || jj < 0 || jj >= L.ny)
                {
                    double *uc = &L.u[L.idx(ii, jj, 0)];
                    for(int kk = 0; kk < L.nz; ++kk)
                        uc[kk] = 0.0;
                }
    }

    //  same row numbering as poisson_f::start (LOOP), redone every solve
    //  because flag4 can change between time steps
    count = 0;
    LOOP
    {
        CVAL4[IJK] = count;
        ++count;
    }

    if(fp32)
    {
        if((long)rowmap.size() != L.size())
            rowmap.resize(L.size());
        std::fill(rowmap.begin(), rowmap.end(), -1);
    }
    rmap_ok = false;  // rowmap is not that of fill_matrix8 any more

    int err = 0;

    PLAINLOOP
    {
        const long q = L.idx(i, j, k);

        //  a zero diagonal would mean a row poisson_f left empty; keep it
        //  out of the problem rather than hand the smoother a zero pivot
        int r = -1;
        if(p->flag4[IJK] > 0)
        {
            r = CVAL4[IJK];
            if(M.p[r] == 0.0)
                r = -1;
        }

        if(r >= 0)
        {
            if(fp32)
            {
                L.pf[q] = (float)M.p[r];
                L.nf[q] = (float)M.n[r];  // i+1
                L.sf[q] = (float)M.s[r];  // i-1
                L.wf[q] = (float)M.w[r];  // j+1
                L.ef[q] = (float)M.e[r];  // j-1
                L.tf[q] = (float)M.t[r];  // k+1
                L.bf[q] = (float)M.b[r];  // k-1
                rowmap[q] = r;
            }
            else
            {
                L.p[q] = M.p[r];
                L.n[q] = M.n[r];  // i+1
                L.s[q] = M.s[r];  // i-1
                L.w[q] = M.w[r];  // j+1
                L.e[q] = M.e[r];  // j-1
                L.t[q] = M.t[r];  // k+1
                L.b[q] = M.b[r];  // k-1
            }

            const double fv = rhs.V[r], uv = f(i, j, k);
            L.f[q] = fv;
            L.u[q] = uv;
            L.act[q] = 1;

            if(uv != uv || fv != fv)
                err = 1;
        }
        else
        {
            //  solid, object or excluded cell: identity row
            if(fp32)
            {
                L.pf[q] = 1.0f;
                L.nf[q] = L.sf[q] = L.wf[q] = L.ef[q] = L.tf[q] = L.bf[q] = 0.0f;
            }
            else
            {
                L.p[q] = 1.0;
                L.n[q] = L.s[q] = L.w[q] = L.e[q] = L.t[q] = L.b[q] = 0.0;
            }

            L.f[q] = 0.0;
            L.u[q] = 0.0;
            L.act[q] = 0;
        }
    }

    if(err)
        p->solver_error = 1;

    if(fp32)
        build_colrow0(L);
}

void reefmg::fillbackvec5(lexer *p, field &f)
{
    sc_level &L = mg.fine();

    PLAINLOOP
    {
        const long q = L.idx(i, j, k);
        if(L.act[q])
            f(i, j, k) = L.u[q];
    }
}
