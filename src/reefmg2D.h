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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef REEFMG2D_H_
#define REEFMG2D_H_

#include "solver2D.h"
#include "increment.h"
#include "reefmg_core.h"
#include "reefamr_xzlu.h"
#include <vector>
#include <mpi.h>

class lexer;
class ghostcell;
class slice;
class matrix2D;
class vec2D;

using namespace std;

//  REEFMG for the depth-averaged solvers (REEF3D::SFLOW): the non-hydrostatic
//  pressure (sflow_pjm_lin, sflow_pjm_quad) and the potential-flow
//  initialisation (sflow_potential_f), selected with N 10 1 like the 3D
//  solver.
//
//  A connector, not a second multigrid: the 5-point slice matrix is handed to
//  the same reefmg_core with a single layer (nz = 1).  The column solve then
//  reduces to point Gauss-Seidel, while the x-y coarsening, the geometry-
//  weighted coarse operators, agglomeration, fp32 storage and the fused
//  BiCGStab are shared with FNPF, NHFLOW and CFD.
//
//  Two things are specific to the depth-averaged problems:
//   - the pressure operator -div(h grad q) + c/h q is screened: error modes
//     longer than l ~ h/2 are damped by the reaction term alone, so levels
//     much coarser than l only cost time.  With N 13 0 the hierarchy is
//     truncated per solve from the matrix itself (set_active_levels).
//   - hydrostatic, breaking and dry cells arrive as decoupled rows (no
//     off-diagonals).  They are solved directly, kept out of the multigrid,
//     and their couplings from active neighbours become Dirichlet data, so the
//     coarse operators see them as boundaries rather than as fluid.

class reefmg2D final : public solver2D, public increment, public sc_operator
{
public:

    reefmg2D(lexer*, ghostcell*);
    //  local: the grid of this rank alone (a block of a multi-block grid, nhflow_amr_si): a 1 x 1
    //  topology on MPI_COMM_SELF, no reductions over the ranks; for vcycle() as a preconditioner
    reefmg2D(lexer*, ghostcell*, bool local);
    //  host: the multigrid stays off the Metal GPU whatever N 16 (or N 60 1, which sets N 16 5) asks for (the
    //  reference devices of N 16 3 and 4 stay, for the regression cases): the V-cycles of the grids of the
    //  semi-implicit eta system with blocks or mesh refinement (reefamr::rsi_ras), many small grids that run in threads
    //  on the CPU; on the Metal GPU one V-cycle of all grids of the Tagus took 3.6 ms against 0.5 ms
    reefmg2D(lexer*, ghostcell*, bool local, bool host);
    virtual ~reefmg2D();

    void start(lexer*, ghostcell*, slice&, matrix2D&, vec2D&, vec2D&, int) override final;

    //  One V-cycle z = M^-1 r from a zero initial guess: the level-0 part of the
    //  preconditioner of the composite non-hydrostatic solve (SFLOW mesh
    //  refinement).  rebuild: M changed, coarsen again.
    void vcycle(lexer*, ghostcell*, slice&, matrix2D&, vec2D&, bool);

    //  vcycle() without rebuild makes no MPI call, no call of the ghostcell class and uses no static loop index
    //  (increment::i, j): grids of this rank may run their V-cycles in threads (reefamr::rsi_ras)
    bool cycle_local(const matrix2D &M) const { return keep_matrix && filled && Mcur==&M && mg.mpi_free() && !(xzon && xz.dist); }

    //  vcycle(): on a grid with one cell in y, the exact solve of the x line (several ranks: of all ranks)
    //  (reefamr_xzlu) in place of the V-cycle (SFLOW mesh refinement on a 2D grid)
    void set_exact_line(bool on) { exact_line = on; }

    //  vcycle() without rebuild: the matrix is the one of the last rebuild, only the right-hand side is copied
    //  (fill_rhs: the values of the decoupled rows and their Dirichlet data; the SI-NH preconditioner, whose
    //  matrices are fixed during a solve)
    void set_keep_matrix(bool on) { keep_matrix = on; }
    // start(): mode 1 BiCGStab with one V(sweeps,sweeps) cycle as preconditioner (default, one sweep), 2 V-cycles and
    // BiCGStab only where they stall (reefmg_core::solve_auto)
    void set_cycles(int mode, int sweeps) { solve_mode = mode; presweep = postsweep = sweeps; }

    //  sweeps of the coarsest level of vcycle() (default 16)
    void set_coarse_sweeps(int n) { mg.set_coarse_sweeps(n); }
    //  the parallel loop of the single-layer kernels (reefmg_core::set_par)
    void set_par(std::function<void(int,const std::function<void(int)>&)> f) { mg.set_par(std::move(f)); }

    //  exact fine operator for the Krylov iteration in fp32 mode (sc_operator)
    void fine_apply(const sc_level &L,const double *x,double *y) override;

private:

    void topology(lexer*, ghostcell*);
    void periodic_stop(lexer*, ghostcell*);
    bool no_periodic = false;     // a periodic grid: the solver is not set up

    //  Copies matrix2D into the fine level of core.  Returns the global
    //  maximum over active rows of the screening length in cells, l/dx
    //  (a large value for unscreened rows), and in singular whether no row
    //  anywhere carries a reaction or Dirichlet term (pure Neumann).
    double fill(lexer*, ghostcell*, reefmg_core&, slice&, matrix2D&, vec2D&, bool &singular);
    void fillback(lexer*, reefmg_core&, slice&);
    void fill_rhs(lexer*, ghostcell*, reefmg_core&, slice&, matrix2D&, vec2D&);

    void solve_neumann(lexer*, ghostcell*, slice&, matrix2D&, vec2D&, vec2D&, int);
    void solve_hypre(lexer*, ghostcell*, slice&, matrix2D&, vec2D&, vec2D&, int);

    int  screened_levels(double ldx, int nlev) const;

    reefmg_core mg;
    reefamr_xzlu xz;
    bool exact_line = false, xzon = false;
    bool keep_matrix = false, filled = false;

    matrix2D *Mcur;               // matrix of the current solve (fine_apply)
    std::vector<int> cval;        // slice index IJ -> matrix2D row, -1 if none
    std::vector<int> rowmap;      // fine cell -> matrix2D row, -1 inactive
    std::vector<unsigned char> nbm; // fine cell: couplings kept (1 n, 2 s, 4 w, 8 e)
    std::vector<double> dval;     // fine cell: value of a decoupled row, 0 otherwise
    std::vector<char> dflag;      // fine cell: 1 decoupled row, solved directly
    std::vector<double> amask;    // fine cell incl. halo: 1 active, 0 not
    std::vector<double> dhalo;    // fine cell incl. halo: decoupled values
    std::vector<long> arow, drow; // fill_rhs: the active and the decoupled fine cells
    std::vector<long> dq, dn;     // fill_rhs: the dropped couplings of the active rows, cell and neighbour
    std::vector<double> dc;       //           and their coefficients

    int solve_mode, presweep, postsweep;
    int npx,npy,ndir;
    bool local = false;
    MPI_Comm cartc = MPI_COMM_NULL;
    double starttime;
};

#endif
