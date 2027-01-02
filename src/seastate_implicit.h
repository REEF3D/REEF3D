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

#ifndef SEASTATE_IMPLICIT_H_
#define SEASTATE_IMPLICIT_H_

#include"increment.h"
#include<vector>
#include<functional>
#include<memory>
#include<cstdint>
#include<string>
#include<utility>

class lexer;
class ghostcell;
class fdm_seastate;
class seastate_store;
class seastate_exchange;
class seastate_source;
class seastate_device;
class slice;
class sliceint;

// spectra on the faces of the cells covered by a finer grid (REEFAMR, seastate_amr): face(i,j,s)
// is the spectrum that leaves covered cell (i,j) through its side s (0 x-, 1 x+, 2 y-, 3 y+),
// nullptr: the spectrum of the cell
struct seastate_faces
{
    virtual ~seastate_faces() {}
    virtual const float *face(int i, int j, int s) const = 0;
};

// Phase 17: values that the boundary tiles of the pipelined sweep (A 781 1) carry besides the halo cells of level 0
// (the composite sweep of the mesh refinement, seastate_amr): side s of the rank (0 i-, 1 i+, 2 j-, 3 j+), tile idx
// along it (tb cells in the order of quadrant q). size: the number of floats sent towards side s (send) or received
// from it; pack after the tile is solved (the thread that solved it), unpack before the tile downstream starts
struct seastate_kba_extra
{
    virtual ~seastate_kba_extra() {}
    virtual size_t kba_size(int q, int s, int idx, int tb, bool send) = 0;
    virtual void kba_pack(int q, int s, int idx, int tb, float *buf) = 0;
    virtual void kba_unpack(int q, int s, int idx, int tb, const float *buf) = 0;
};

using namespace std;

// neighbour of a cell: active cell, boundary with incoming spectrum, zero-gradient side, or nothing (land, open side)
struct seastate_neighbour
{
    const float *N = nullptr;     // spectrum (cell or boundary), nullptr: no inflow
    const float *cg = nullptr;    // group velocity, nullptr: no active cell
    double U = 0.0, V = 0.0;
    bool self = false;            // zero-gradient side: inflow of the cell's own spectrum
    const float *ca = nullptr;    // diffraction (A 718): Ca per frequency of the neighbour
    double tf = 1.0;              // obstacle on the face (A 722): energy transmission Kt^2
    const float *tff = nullptr;   // ... per frequency (structures, A 725), nullptr: tf
};

class seastate_grid;
class seastate_obstacle;

/*--------------------------------------------------------------------
The cells of a refined grid as one list (0127, seastate_amr_device.cpp):
the solver then works on a grid of its own, whose cell s at (s/W, s%W)
is leaf cell s of the hierarchy, and takes from here what the place of a
cell in its grid says on a uniform grid. Device sweeps only (N 60).
  nb    12 per cell (faces W, E, S, N): 0..3 the cell the inflow comes
        from: >= 0 a cell, -1 none, <= -10 entry -10-code of side (the
        edge of the domain); 4..7 the second cell of the face (>= 0: the
        mean of both, -2: half of the first, -1: the first alone); 8..11
        the row of c_g, U, V of the neighbour (>= n: xcg, xuv), -1 none
  so    8 per cell, second-order fluxes (A 796 2; empty: first order):
        the cells next to it and two away (W, E, S, N, WW, EE, SS, NN)
        that seastate_implicit::usable takes on the grid of the cell:
        >= 0 a cell, -2 one with zero spectrum, -1 none (0165)
  side  (side of the domain, cell along it)
  xcg, xuv  c_g (nsig) and U, V of the rows n, n+1, ...
  diag, start  per quadrant the cells in the order of the sweep and the
        starts of its steps: a cell comes after the cells its inflow
        comes from, the cells of a step do not depend on each other
  adj   (from adj0[s] to adj0[s+1]) the cells next to a cell (A 782)
--------------------------------------------------------------------*/
struct seastate_topology
{
    int n = 0, nx = 0;                  // cells, rows after them
    std::vector<int> nb, so;
    std::vector<std::pair<int,int>> side;
    std::vector<float> xcg, xuv;
    std::vector<float> rdx, rdy;        // 1/dx, 1/dy of a cell
    std::vector<int> diag[4], start[4];
    std::vector<int> adj0, adj;
};

/*--------------------------------------------------------------------
REEF3D::SEASTATE - implicit transport of the wave action density

  (N - N0)/dt + d(cx N)/dx + d(cy N)/dy + d(c_sig N)/dsig + d(c_theta N)/dtheta = 0

Finite volumes, first-order upwind in x, y, sigma and theta, implicit
(BDF1; stationary: 1/dt = 0). Face velocities: mean of the two cells
(geographic, sigma), analytic at the face angle (theta).

The matrix is an M-matrix: positive diagonal (1/dt + outflow
coefficients), non-positive off-diagonals (inflow coefficients), and
every column sums to 1/dt >= 0 (each outflow of a cell is the inflow of
its neighbour). Its inverse is non-negative, so N >= 0 without limiters
or clipping, for any time step.

Solver: Gauss-Seidel with four sweeps per iteration, one per directional
quadrant (theta in [q pi/2, (q+1) pi/2)), each in the downstream cell
order of its quadrant, so that geographic upwinding is exact within a
sweep. In each cell the directions of the quadrant are solved together
per frequency (tridiagonal in theta, Thomas algorithm); frequencies and
the directions of the other quadrants use the latest values. Halo
exchange after each sweep (block Gauss-Seidel across ranks; Phase 14:
pipelined across the ranks, see below).

Source terms (Phase 2, seastate_source): dN/dt = P - D N with P >= 0
added to the right-hand side and D >= 0 to the diagonal, computed per
cell from the latest spectrum in every sweep (Gauss-Seidel), so the
matrix stays an M-matrix. With the deep-water physics the change of N
per iteration is limited by the action density limiter of the source
terms (seastate_source::limit), which keeps N >= 0.

Boundaries: land (inactive cells) absorbs (outflow, no inflow). Domain
sides with side[s] = 1 (x-, x+, y-, y+) let the boundary spectrum Nb
enter; sides with side[s] = 2 are zero-gradient (the inflow spectrum
is the spectrum of the boundary cell itself, implicit as long as the
diagonal stays dominant, otherwise with the latest value); other sides
are open without incoming waves. Surfbeat (boundary_rows): the x- side
takes a spectrum per row j instead of Nb; with a boundary series (A 711 3,
boundary_sides) every side with side[s] = 1 takes a spectrum per boundary
cell. Frequency range ends: outflow only.

Surfbeat (second_order, A 775 2, cell_surfbeat): the wave groups travel
far compared with their length, so the transport is Crank-Nicolson in
time (theta = 1/2 with the old values N0 of the step) and the
geographic fluxes get a second-order correction
F2 - F1 = c/2 phi(r) (N_down - N_up) (van Leer limiter, r = (N_up -
N_upup)/(N_down - N_up)) between active cells, with the latest values
(deferred correction); the source terms stay implicit, N is clipped at
zero. The first-order path (cell) is unchanged.
Directions: periodic (full circle); with a computational sector (A 717,
Phase 10) the quadrant ranges m0..m1 hold only the active directions
(a quadrant without any is skipped), the directions outside hold zero.
Compact computational sector (A 717 on uniform directions, Phase 12):
the grid holds only the directions of the sector (seastate_grid::
compact_sector); the theta fluxes beyond its ends carry no inflow
(prev/next of the grid), the faces m - 1/2 are the lower faces of the
grid.
Source iterations (A 738, Phase 7b; fixed in Phase 10): the action
density limiter bounds the change from the spectrum of the cell before
its first solve; a cell that does not contract keeps its first solve.

Mesh refinement (Phase 5b, seastate_amr): the same solver runs on every
grid of the hierarchy. range() limits the sweeps to the interior of a
patch (the cells around it hold the spectra of the neighbour grids and
act as inflow); skip() leaves out the cells covered by a finer grid,
whose spectra are restricted from it, and faces() gives the spectra
that leave the finer grid through the faces of the covered cells (the
mean of the two fine cells next to the face), so that the coarse grid
takes the outflow of the fine grid. Without these calls the solver
works on the whole grid as before. Composite sweep (A 797 1): visit()
calls back for each covered cell in the sweep order, solve() solves
one cell.

Phase 7 (performance):
- Cell kernel in three passes over the frequencies: A assembles the
  tridiagonal theta systems of all frequencies (coefficients per
  direction and frequency computed once per cell, the bin loop
  branch-free and vectorised), B computes the elimination factors of
  all frequencies together (the inner loop over the frequencies hides
  the latency of the divisions), C substitutes. Frequency shift only
  where c_sigma can be nonzero (depth change in time or along a current,
  current gradients); then C is Gauss-Seidel in sigma, else the
  frequencies are independent.
- Spectral sparsity (A 795 > 0, stationary): per cell, quadrant and
  frequency the range of directions holding energy; bins below A 795
  times the energy of the cell are zero. A sweep solves per frequency
  only the window of the bins that can receive energy (own range, one
  more direction with refraction, the next frequencies with frequency
  shift, the feeding frequencies of the triads, the ranges of the four
  neighbours, the ends of the quadrant next to energy in the neighbouring
  quadrants; the whole quadrant with wind input or DIA). Where the
  estimated inflow into the bin beyond an end of the window exceeds the
  threshold, the window grows and the frequency is solved again (with
  its source terms). Cells and frequencies without energy around them
  cost a few integer operations.
- Second-order upwind geographic fluxes (A 796 2, as SWAN SORDUP):
  F = c (3/2 N_up - 1/2 N_upup), implicit in the cell (the upwind cells
  are solved before it in the sweep), first order where a face has no
  two active upwind cells; not monotone, the solution is clipped at zero;
  two halo layers.

Phase 12: threads (A 798) with persistent worker threads (spinning
shortly, then sleeping) and the copies of the solver and of the source
terms kept from sweep to sweep (copy_config before every sweep), so that
the many small sweeps of the refinement patches do not start threads and
copy the solver each time.

Phase 13: the sweeps go over tiles of 16 x 16 cells (smaller where the
grid holds too few tiles for the threads), also with one thread. A tile
waits for its two upwind tiles, inside it the cells follow the serial
order, so that every cell has its four neighbours solved before or after
it as in the serial sweep: the result is that of the serial sweep. The
upwind neighbours of a cell stay in the cache of its thread, which the
cell diagonals of Phase 7b did not (22 % more time per cell with 2
threads on the sparse swell spectra, 10 % less with one thread now).
The first visits of the cells (spectral sparsity) are shared out to the
threads as well.

Phase 14: the sweeps pipelined across the MPI ranks (A 781 1, the
default; grids without refinement, not the surfbeat model or the FAS
residuals). A tile at the upstream boundary of a rank waits for the
halo cells of the same sweep from the rank upstream of it (one message
per boundary tile and halo layers), and a tile at the downstream
boundary sends its cells as soon as it is solved: the tiles of all ranks
form one dependency graph, swept as a wavefront (KBA, Koch, Baker and
Alcouffe 1992). The halo downstream holds the values of the exchange
after the last sweep, which the serial sweep sees as well. So every cell
sees its neighbours as in the serial sweep of one rank, and the result
is that of one rank, bitwise, for any number of ranks and threads. The
thread 0 of a rank posts the messages. Before: each rank swept from the
halo of the last exchange (block Gauss-Seidel), and the stationary
iterations grew with the ranks.
Phase 17: also the composite sweep of the mesh refinement (A 797 1,
seastate_amr): the level-0 tiles visit their covered cells, and the
boundary tiles carry besides the halo cells what the patches of the rank
downstream read from the tile (seastate_kba_extra: the faces of the
covered boundary cells, the ring cells of the patches and their faces).
Phase 19: the tiles of the pipeline thin across the rank boundaries. A
rank downstream in i starts a sweep when the rank upstream has solved
its first strip of tiles (the tile row over all its columns), and the
rank upstream waits as long at the end: with nJ tile rows the last of P
ranks in i starts (P - 1)/nJ of a sweep late. The tiles keep 16 cells
along the sweep (the cache of the upwind neighbours) and get nJ >= 8
(P - 1) rows across it (the same in j), at most 16 cells. Per rank the
time of the sweeps (the work of the tiles, the waiting before the first
tile and between the tiles, the messages, the exchanges around the
sweeps) is reported at the end of a run (seastate_f::pipeline_report,
REEF3D_SEASTATE_Log/REEF3D_SEASTATE_pipeline.dat).
Phase 21b (A 767 1): the source terms of a cell once per iteration. In
the sweep of the first quadrant of an iteration the terms of a cell are
evaluated for all its directions and frequencies, and P and D of the
bins of the other quadrants are kept (floats per wet cell); the sweeps
of the other quadrants take them instead of evaluating the terms again.
The bins of those quadrants are the same at both times (only the bins
of the first quadrant were solved in between), so the terms differ from
the evaluation in every sweep only through the integral parameters, the
whitecapping and the DIA neighbours in direction, by the change of one
sweep; at the fixed point they are the same. The first quadrant sees the
terms as before (bitwise). Not in residual mode (FAS), with the surfbeat
model or in the composite sweep; a cell scaled to the maximum energy
(A 737 1) evaluates its terms again.
Phase 29: A 767 1 also with A 769 2: the conservative DIA of a cell once
per iteration for all its bins, its loss rates and gains (ratios 1) kept
with P and D, no second pass (cell). A 782: the settled cells of an
iteration are not solved again (active_set).
Phase 34 (N 60, seastate_device): the DIA quadruplets of all cells on
a device, the GPU of an Apple Silicon Mac (Metal) or the same kernels on
the threads of the CPU, in single precision. With A 767 1 the terms of a
cell are evaluated from its spectrum at the start of the iteration, so
they are evaluated for all cells before the sweeps (device_fill): the
DIA of the cells that are not settled on the device, the other terms and
the split into P and D per cell on the threads, P and D of all four
quadrants kept; every sweep takes them. A 769 2: the gains and loss
rates with ratios 1 from the device, the ratios of the second pass per
cell, the gains with them from the device again. A cell that the maximum
energy scales is evaluated by its solve as without the device. One rank,
uniform grid, no spectral sparsity, FAS or source iterations
(seastate_f::check_keys). Without N 60 nothing changes.
Stage 2 of the device (N 60, Dropbox Metal GPU/HANDOFF_11_SEASTATE_device.md):
where the device covers the source terms (not vegetation, A 754; 0101:
ST4, A 732 3, 4, as well) it computes all of them, the DIA (if any) and the
split into P and D included, and writes them straight into the kept
terms (source_cache::pd is its array); the threads only copy the
spectra in. Also without the DIA (A 733 0) with the wind input. A cell
that the maximum energy (A 737 1) would scale is left to its solve.
Phase 6 (seastate_obstacle): faces blocked by obstacles, structures or
reflecting coasts transmit Kt^2 of the inflow (per frequency for the
structures of A 725) and return Kr^2 of the outflow into the mirrored
direction (specular or diffuse); the spectral sparsity solves the whole
quadrant in a cell with a reflecting face, the second-order fluxes stay
first order next to a blocked face. Diffraction (A 718): face
velocities Ca c_g and the turning c_g dCa/dn.
--------------------------------------------------------------------*/

class seastate_implicit : public increment
{
public:
    seastate_implicit(lexer*, fdm_seastate*);

    void sources(seastate_source *s) {src = s;}

    // surfbeat: spectra of the x- boundary per row j (local, 0..knoy-1), nbin each, at the new
    // and the previous time level; nullptr: Nb
    // 0127: the cells of a refined grid (see seastate_topology); the boundary spectra and the wind of another solver.
    // topology_ready: at the start of a time step: the device takes the sweeps (else why)
    void topology(const seastate_topology *t) {top = t;}
    bool topology_ready(lexer*, fdm_seastate*, const seastate_store *N0, const vector<float> &Nb, const int side[4], bool fshift,
                        std::string &why);
    void boundary_from(const seastate_implicit &o) {for(int k=0; k<4; ++k) {Nbs[k] = o.Nbs[k]; Nbs0[k] = o.Nbs0[k];}}
    slice *wind_speed() const {return wU;}
    slice *wind_direction() const {return wD;}

    void boundary_rows(const vector<float> *rows, const vector<float> *rows_old) {Nbs[0] = rows; Nbs0[0] = rows_old;}

    // boundary spectra per side and boundary cell (A 711 3): x-, x+ per local row j, y-, y+ per
    // local column i, nbin each; nullptr: Nb
    void boundary_sides(const vector<float> *const s[4]) {for(int k=0; k<4; ++k) Nbs[k] = s[k];}

    // wind field (A 730 2): U10 [m/s] and direction [rad] per cell for the source terms
    void wind_field(slice *U10, slice *dir) {wU = U10; wD = dir;}

    // vegetation field (A 756 1): stems per m^2 per cell for the source terms
    void vegetation_field(slice *nv) {vN = nv;}

    // a loss rate of the energy [1/s] per cell (i ny + j) and frequency, besides the source terms: the companion solution of
    // the diffraction (A 718 4)
    void loss_field(const vector<float> *w, int ny) {wls = w; wlny = ny;}

    // ice floes (A 380): concentration, thickness and floe diameter of the ice of every cell
    void ice_field(slice *c, slice *h, slice *D) {icC = c; icH = h; icD = D;}

    // surfbeat (A 775 2): Crank-Nicolson, second-order geographic fluxes (cell_surfbeat);
    // needs N0 (2 iterations) and 2 halo layers
    void second_order(bool s) {second = s;}

    void iterate(lexer*, ghostcell*, fdm_seastate*, seastate_exchange*, const seastate_store *N0,
                 double rdt, const vector<float> &Nb, const int side[4], bool refraction, bool fshift);

    // one sweep of the directional quadrant q (iterate: q = 0..3, halo exchange after each)
    void sweep(lexer*, fdm_seastate*, int q, const seastate_store *N0, double rdt,
               const vector<float> &Nb, const int side[4], bool refraction, bool fshift);

    // mesh refinement: sweeps over [i0,i1]x[j0,j1] only; cells with skip(i,j) == 1 not solved;
    // spectra on the faces of the skipped cells
    void range(int i0_, int i1_, int j0_, int j1_) {ri0 = i0_; ri1 = i1_; rj0 = j0_; rj1 = j1_; ranged = true;}
    void unrange() {ranged = false;}
    // Phase 17: the ring layers around the range that hold the spectra of the cells beyond it (2: the cells two upwind of
    // the second-order fluxes, A 796 2)
    void ring_width(int w) {rwid = std::max(w,1);}
    void skip(sliceint *s) {skp = s;}
    void faces(const seastate_faces *f) {fcs = f;}
    // Phase 48: cells with hold(i,j) == 1 are not solved and keep their spectrum; for their neighbours they are cells as
    // the others (no covered cells of a finer grid, as skip)
    void hold(sliceint *s) {hld = s;}

    // Phase 7: spectral sparsity (A 795, threshold relative to the energy of the cell, 0 off; stationary)
    // and second-order geographic fluxes (A 796 2)
    void sparsity(double e_) {eps = e_;}
    void geographic_order(int o) {order2 = (o==2);}
    // FAS (A 758): residual mode (r = b - A N into R, no solve) and the coarse-grid source -tau (tau, the restricted
    // spectra Nt at the start of the coarse solve)
    void residual_out(seastate_store *R) {rout = R; raccum = false;}
    // ... added into the cell (i >> s, j >> s) of R instead (Phase 12, the FAS of a uniform grid: the sum over the
    // children of a coarse cell; s > 0 without threads); nullptr: off
    void residual_add(seastate_store *R, int s) {rout = R; raccum = (R!=nullptr); rshift = s;}
    // hold_zero (Phase 15, with the spectral sparsity A 795 of the finer grid): the bins that are zero in N_t are held at zero
    void fas_source(const seastate_store *tau, const seastate_store *Nt, bool hold_zero=false) {ftau = tau; ftil = Nt; fhold = hold_zero;}
    void source_iterations(int n, double tol) {nsrcit = std::max(n,1); srctol = tol;}
    // Phase 21b (A 767 1): the source terms of a cell evaluated once per iteration (see source_cache)
    void source_once(bool s) {sonce = s;}
    // ... the floats kept per cell (0: not used)
    size_t source_cache_floats() const;
    // N 60: the DIA quadruplets of all cells on a device (seastate_device), with A 767 1 on a uniform grid of one
    // rank. Before the sweeps of an iteration the device computes the DIA of every cell from its spectrum, the terms
    // of all quadrants are kept (device_fill) and every sweep takes them; nullptr: off
    void device(seastate_device *d) {sdev = d;}
    // ... the time of the fills [s] (the device included), their number and the cells filled
    double device_fill_seconds() const {return dvs.wall;}
    long device_fills() const {return dvs.fills;}
    double device_cells() const {return dvs.cells;}
    // N 60, stage 3: the sweeps on the device from n wet cells on (N 62), first order, one rank, without currents,
    // obstacles and diffraction; the cells, their order and the result are those of the sweep of the CPU (the cells of
    // a diagonal of the quadrant on the device at the same time, in single precision); a cell the maximum energy
    // scales (A 737 1) is solved by the CPU in its place in the sweep. The time of the sweeps on the device [s], their number, why the CPU sweeps (empty: it
    // does not, or it was not asked)
    void device_sweep_from(int n) {dsw.from = n;}
    double device_sweep_seconds() const {return dsw.wall;}
    long device_sweeps() const {return dsw.sweeps;}
    long device_sweeps_cpu() const {return dsw.cpu;}
    long device_sweep_cpu_cells() const {return dsw.cpucells;}
    long device_sweep_breaks() const {return dsw.breaks;}
    long device_sweep_rests() const {return dsw.rests;}
    long device_sweep_gpu_caps() const {return dsw.gcells;}
    long device_sweep_loads() const {return dsw.loads;}
    long device_sweep_stores() const {return dsw.stores;}
    // 0096: the spectra of the sweeps of the device back into the pool (where the quadrant blocks hold the iteration):
    // before anything reads the pool after the iterations of a step (parameters, output, a checkpoint)
    void device_spectra_out() {device_sweep_out();}
    // 0096: Hs of every wet cell of the rank (as seastate_param::hs) from the quadrant blocks of the sweeps, where they
    // hold the iteration: false where they do not (the pool holds it)
    bool device_hs(lexer*, fdm_seastate*, std::vector<double> &hs, int nt, double &hmax);
    const std::string &device_sweep_why() const {return dsw.why;}

    // threads per rank (A 798): the tiles of a quadrant sweep, a tile once its two upwind tiles are solved (Phase 13;
    // Phase 7b: the cells of one diagonal i+j = const at the same time); not the surfbeat model
    void threads(int n, int nmin = 1) {nthreads = std::max(n,1); thread_min = nmin;}

    // Phase 6: diffraction (A 718): Ca and its gradient per cell and frequency; obstacles (A 722)
    void diffraction(const seastate_store *ca, const seastate_store *cax, const seastate_store *cay) {dca = ca; dcax = cax; dcay = cay;}
    void obstacles(const seastate_obstacle *o) {pob = o;}

    // mesh refinement, composite sweep: solve the one cell (i,j) for quadrant q
    void solve(lexer*, fdm_seastate*, int q, int ci, int cj, const seastate_store *N0, double rdt,
               const vector<float> &Nb, const int side[4], bool refraction, bool fshift);

    // mesh refinement, composite sweep: called for the covered cells in the sweep order (else skipped)
    void visit(std::function<void(int,int)> *f) {vis = f;}
    // ... with threads (A 798): the visit of a covered cell gets the thread index (0 .. A 798 - 1) first
    void visit_threads(std::function<void(int,int,int)> *f) {visT = f;}
    int thread_count() const {return nthreads;}
    // spectral sparsity: the active ranges of all managed cells of the grid, set before a threaded sweep
    void preset_ranges(lexer*, fdm_seastate*);

    // Phase 12: the settings of another solver of the same grid (a copy that works a thread: everything the cell
    // kernel reads besides its own work arrays)
    void copy_config(const seastate_implicit &o);
    // Phase 48: the settings of the solver o for a second solution on the same grid with its own source terms s: its own
    // state of the settled cells, the ranges of the sparsity, the kept source terms and the wind input; no device
    void second_config(const seastate_implicit &o, seastate_source *s);
    int thread_minimum() const {return thread_min;}

    // Phase 12: f(t), t = 0 .. nt-1, t = 0 on the calling thread, the others on the persistent worker threads of the
    // threaded sweeps (not from within such a job)
    static void run_threads(int nt, const std::function<void(int)> &f);

    // Phase 14: the sweeps pipelined across the MPI ranks (A 781 1) on a grid without refinement. Collective: true when
    // every rank has aligned neighbours (the same rows as its i neighbours, the same columns as its j neighbours);
    // then the tiles at the boundary of a rank wait for the halo cells of the same sweep from the ranks upstream, and the
    // result is that of one rank. false: the ranks sweep from the halo of the last exchange as before
    bool pipeline(lexer*, ghostcell*);
    bool pipelined() const {return kpgc!=nullptr;}
    // Phase 17: the pipeline with the composite sweep of the mesh refinement (A 797 1): the halo exchange of the level-0
    // spectra and the values the boundary tiles carry for the patches (nullptr: none)
    void pipeline_refined(seastate_exchange *ex, seastate_kba_extra *x) {kex = ex; kext = x;}

    // Phase 19: the time of the pipelined sweeps of this rank [s], summed over the sweeps: their wall time, the work of the
    // tiles (the threads together), the waiting for a ready tile before the first one (the fill of the pipeline) and after
    // it (the threads together), the messages of thread 0, the end of a sweep (its sends completed), and the exchanges
    // around the sweeps (the halo after a sweep, the fills of the patches before one: pipeline_exchange)
    struct kba_stats {long sweeps = 0; double wall = 0.0, busy = 0.0, fill = 0.0, idle = 0.0, comm = 0.0, finish = 0.0, exch = 0.0;};
    const kba_stats &pipeline_stats() const {return kst;}
    void pipeline_exchange(double s) {kst.exch += s;}
    // Phase 19: the tile size of the pipelined sweeps along i (axis 0) and j (axis 1)
    int pipeline_tile(int axis) const {return axis==0 ? ktbI : ktbJ;}
    // Phase 33: the same times for the threaded sweeps of the whole grid on one rank (not pipelined): their wall time,
    // the work of the tiles, the waiting before the first tile and between the tiles (the threads together); the threads
    // and the tile size of the last sweep
    const kba_stats &thread_stats() const {return tst;}
    int thread_tile() const {return ttb;}
    int thread_used() const {return tnt;}

    // Phase 18: the measured work of the cells (the load map G 45 and the rebalance G 46): the time [s] of every solve of a
    // cell is added into w(i,j) (nullptr: not measured)
    void work_field(slice *w) {wfld = w;}

    // Phase 18: checkpoints (P 48, I 45): the active ranges of the spectral sparsity of a cell, as doubles (ranges_size
    // values; 0 without sparsity); ranges_put sets them (a cell not yet visited: rv 0)
    int ranges_size() const {return eps>0.0 ? 1+4+4*nsig : 0;}
    void ranges_get(lexer*, int ci, int cj, double *v);
    void ranges_put(lexer*, int ci, int cj, const double *v);

    // Phase 29 (A 782): the settled cells of an iteration are not solved again. Every solve of a cell adds the change of
    // its spectrum, sum |N_new - N_old| sig dsig over the bins of the quadrant, and its energy; after the four sweeps of
    // an iteration (iterate) a cell is marked as changed if the sum exceeds A 782 times its energy (at least 1e-4 of
    // the largest energy of the grid, the floor of the convergence tests on Hs). The marks of the cells next to a rank
    // boundary are exchanged. In the next iteration a cell is solved only if it or one of its four neighbours is
    // marked; a cell that is not solved keeps its spectrum and is not marked. active_reset(): the next iteration
    // solves all cells (the first iteration of a time step or of a stationary run: new old time level, wind, boundary
    // spectra). Uniform grids, not the surfbeat model
    void active_set(double tol, lexer *p);
    void active_reset() {sact->use = false;}
    // Phase 30: the steps of active_end one by one, for the grids of the mesh refinement (seastate_amr::active_end): the
    // changes of an iteration zeroed; the energies of the cells solved (returns the largest); the marks with the floor
    // of all grids; the marks of level 0 across the ranks; the cells to solve next. active_flag: the mark of a cell (a
    // covered cell takes those of its children, a ring cell that of its source); active_settled: not solved now
    void active_begin();
    double active_energy(lexer*, fdm_seastate*);
    void active_flags(lexer*, fdm_seastate*, double efloor);
    void active_halo(lexer*, ghostcell*);
    void active_need(lexer*);
    bool active_on() const {return sact->on;}
    uint8_t &active_flag(int ci, int cj) {return sact->flag[size_t(ci-sact->imin)*sact->nj + (cj-sact->jmin)];}
    bool active_settled(int ci, int cj) const
    {return sact->on && sact->use && !sact->need[size_t(ci-sact->imin)*sact->nj + (cj-sact->jmin)];}
    // the cells solved and the cells of all iterations so far (this rank)
    double active_solved() const {return sact->nsolved;}
    double active_cells() const {return sact->ncells;}

    // Phase 23 (A 768 1, nonstationary, A 732 3 and 4): ecWAM's state of the wind input per cell, the wave stress,
    // its direction and u* of the last time step: every evaluation of the cell in a time step starts from the state
    // of the time step before (lag_key: the time the step solves for, set by seastate_f before every step), the last
    // evaluation of the step leaves the state for the next one. Shared with the copies of the solver that work the
    // threads; in the checkpoints (lag_size() values per cell, lag_get, lag_put)
    void lagging(bool on, lexer *p);           // on: the state allocated for the cells of p (before any threads)
    // the runs with the state: A 732 3 or 4 with wind (A 730 1, 2), nonstationary, A 768 1, not the surfbeat model
    static bool lag_wanted(int A700, int A730, int A732, int A768, int A770)
    {return (A732==3 || A732==4) && (A730==1 || A730==2) && A700==1 && A768==1 && A770!=1;}
    bool lagging() const {return lagon;}
    static double lag_key;
    int lag_size() const {return lagon ? 3 : 0;}
    void lag_get(lexer*, int ci, int cj, double *v);
    void lag_put(lexer*, int ci, int cj, const double *v);

private:

    void cell(lexer*, fdm_seastate*, int q, int ci, int cj, const float *N0, double rdt,
              const vector<float> &Nb, const int side[4], bool refraction, bool fshift);
    // the same, its time added into wfld (Phase 18)
    void cellw(lexer*, fdm_seastate*, int q, int ci, int cj, const float *N0, double rdt,
               const vector<float> &Nb, const int side[4], bool refraction, bool fshift);
    slice *wfld = nullptr;
    kba_stats kst;                      // Phase 19
    kba_stats tst;                      // Phase 33
    int ttb = 0, tnt = 0;

    // Phase 29 (A 782): shared with the copies of the solver that work the threads (each cell is written by the thread
    // that solves it)
    struct shared_active
    {
    bool on = false, use = false;
    double tol = 0.0, nsolved = 0.0, ncells = 0.0;
    int ni = 0, nj = 0, imin = 0, jmin = 0;
    std::vector<float> dE, Ea, Et;      // change of the iteration, its energy per quadrant (4 per cell), the energy of the last solve
    std::vector<uint8_t> flag, need;    // changed in the last iteration (halo included); to be solved in the next
    };
    std::shared_ptr<shared_active> sact = std::make_shared<shared_active>();
    vector<float> actN;                 // the bins of the quadrant before the solve
    void active_end(lexer*, ghostcell*, fdm_seastate*);

    void sweep_threads(lexer*, fdm_seastate*, int q, const seastate_store *N0, double rdt,
                       const vector<float> &Nb, const int side[4], bool refraction, bool fshift);
    // Phase 12: the copies of the solver and of the source terms that work the threads, kept from sweep to sweep
    // (their settings are taken from this solver before every threaded sweep, copy_config); a copy of the solver
    // starts with none of its own
    struct worker_cache
    {
    std::vector<std::shared_ptr<seastate_implicit>> wk;
    std::vector<std::shared_ptr<seastate_source>> ws;
    const seastate_source *from = nullptr;
    worker_cache() = default;
    worker_cache(const worker_cache&) {}
    worker_cache &operator=(const worker_cache&) {return *this;}
    };
    worker_cache workers;
    // Phase 14: pipelined sweeps across the ranks (pipeline): communicator, the tile size of all ranks, the exchange of
    // iterate (halo layers), the first visits of the cells exchanged once
    ghostcell *kpgc = nullptr;
    int ktbI = 16, ktbJ = 16;           // Phase 19: the tile sizes along i and j (pipeline)
    seastate_exchange *kex = nullptr;
    seastate_kba_extra *kext = nullptr;
    bool kfirst = true;
    bool pipelined_sweep() const;
    int nthreads = 1;
    int thread_min = 1;                 // threads only on grids of at least this many cells
    const seastate_store *dca = nullptr, *dcax = nullptr, *dcay = nullptr;
    const seastate_obstacle *pob = nullptr;
    vector<double> cdp, cdm;            // diffraction: c_theta at the faces m+1/2, m-1/2 per frequency and direction

    void cell_surfbeat(lexer*, fdm_seastate*, int q, const seastate_store *N0, double rdt,
                       const vector<float> &Nb, const int side[4], bool refraction);

    const seastate_topology *top = nullptr;     // 0127
    bool source_kept() const;                   // the source terms of the sweeps once per iteration (A 767 1)
    int nsig, ndir;
    seastate_source *src;
    const vector<float> *Nbs[4], *Nbs0[4];
    slice *wU, *wD;
    slice *vN = nullptr;
    const vector<float> *wls = nullptr;
    int wlny = 0;
    slice *icC = nullptr, *icH = nullptr, *icD = nullptr;
    bool second;
    bool ranged = false;
    int ri0 = 0, ri1 = -1, rj0 = 0, rj1 = -1;
    int rwid = 1;
    sliceint *skp = nullptr;
    sliceint *hld = nullptr;
    const seastate_faces *fcs = nullptr;
    vector<double> P, D;                // source terms of the cell (src != nullptr)
    vector<double> Ar;                  // sig/sinh(2kd) of the cell per frequency
    vector<double> qc, qs, cur;         // cos, sin and current shear term per direction of the quadrant
    vector<double> rth;                 // 1/dth per direction of the quadrant
    vector<double> tAp, tCp, tAm, tCm;  // c_theta = A tA + tC at the faces m+1/2 (p) and m-1/2 (m)
    vector<double> csg;                 // c_sigma per frequency and direction of the quadrant (nsig x ndir)
    vector<float> zero;                 // zero spectrum (no inflow)
    vector<double> zerod;               // zero source terms
    vector<double> tdi, tla, tup, trh, tsi, trd, tcp, tdp, tso;   // theta systems of all frequencies [l*ndir+n]
    vector<double> mpG, mpG2, mpL, mpR, mpH;   // A 769 2: the gains of the two passes, the loss rates, r, trh before C
    vector<float> mpN;                          // A 769 2: the spectrum of the source terms of the cell
    vector<int> tok;                    // per frequency: 0 after a vanishing pivot
    void store(float *N, int l, int ma, int nq, double dmax, bool clip);
    const double *nup = nullptr;            // ST4: upper bound of N per frequency (ecWAM FLMAX), nullptr: none

    // spectral sparsity
    double eps = 0.0;
    bool order2 = false;
    seastate_store *rout = nullptr;
    bool raccum = false;                // residual_add
    int rshift = 0;
    const seastate_store *ftau = nullptr, *ftil = nullptr;
    bool fhold = false;
    int nsrcit = 1;                     // source iterations per cell and sweep (A 738)
    double srctol = 0.0;                // ... until the relative energy change of the cell is below this

    // Phase 21b (A 767 1): the source terms of a cell once per iteration. The sweep of the first quadrant of an
    // iteration (qfill) evaluates them for all directions of the cell and keeps P and D of the bins of the other
    // quadrants (floats, per wet cell of the grid); the sweeps of the other quadrants take them from there instead of
    // evaluating them again. Between the two the cell's own bins of those quadrants are unchanged (only the bins of
    // qfill were solved), so the lag is only in the coupling through the integral parameters and the DIA neighbours
    // in direction; at a fixed point it vanishes. Shared with the copies of the solver that work the threads.
    struct source_cache
    {
    bool ready = false;
    int qfill = -1;                     // the quadrant whose sweep evaluates the terms
    int wa = 0, wb = -1;                // the directions evaluated (all quadrants)
    int width = 0;                      // directions kept per frequency (the quadrants other than qfill)
    int qoff[4] = {-1,-1,-1,-1};        // offset of quadrant q in the directions kept, -1: not kept (its block: kp)
    int imin = 0, jmin = 0, ni = 0, nj = 0;
    std::vector<int> slot;              // per cell: its slot, -1 none (dry at the allocation, or not managed)
    std::vector<float> PD;              // per slot: 2 nsig width, a block per kept quadrant (kp, kd)
    float *pd = nullptr;                // ... where they are kept: PD, or (N 60, stage 2) the kept terms of the device
    std::vector<double> etot;           // per slot: E_tot of the evaluation (threshold of the spectral sparsity)
    std::vector<uint8_t> tri;           // per slot: the triads acted
    std::vector<int16_t> tail;          // per slot: the first bin of the diagnostic tail (A 732 3, 4), nsig none
    std::vector<float> hj;              // per slot: u* f_ref of the limiter of Hersbach and Janssen (A 769 1), 0 none
    std::vector<long> gen;              // per slot: the iteration of the evaluation (sgen), -1 none
    std::vector<float> ns;              // per slot (A 769 2, Phase 29): N* of the last evaluation for all bins, -1 none
    float *nsp = nullptr;               // ... where it is kept: ns, or (N 60) the state of the device; nullptr: not kept
    // N 60: the terms of all quadrants are kept (qfill as well); per slot 0 not filled by the device in this
    // iteration, 1 filled, 2 filled and the gains and loss rates of the conservative DIA still to add; the cells
    // act: the slots that the fill of this iteration evaluates (not dry, not settled), in the order of the device
    bool all = false;
    std::vector<uint8_t> dev;
    std::vector<int> ci, cj, act;
    // the kept terms of slot s, quadrant q (nq directions), frequency l: P, D (a block per quadrant, qoff*2*nsig in
    // the slot, nsig x nq of P then of D: a row of a quadrant is whole, for the sweeps of the device)
    float *kp(int s, int q, int l, int nsig, int nq) const
    {
    return pd + size_t(s)*2*nsig*width + size_t(qoff[q])*2*nsig + size_t(l)*nq;
    }
    float *kd(int s, int q, int l, int nsig, int nq) const
    {
    return kp(s,q,l,nsig,nq) + size_t(nsig)*nq;
    }
    int slot_of(int ci, int cj) const
    {
    if(!ready || ci<imin || ci>=imin+ni || cj<jmin || cj>=jmin+nj)
    return -1;
    return slot[size_t(ci-imin)*nj + (cj-jmin)];
    }
    };
    std::shared_ptr<source_cache> scache = std::make_shared<source_cache>();
    bool sonce = false;                 // A 767 1
    bool suse = false;                  // the current sweep evaluates or takes the kept terms
    long sgen = 0;                      // iterations counted by the sweeps of qfill
    void scache_alloc(lexer*, fdm_seastate*);
    // N 60
    seastate_device *sdev = nullptr;
    struct device_stats {double wall = 0.0, cells = 0.0; long fills = 0;};
    device_stats dvs;
    bool device_on() const;
    bool device_terms() const;          // N 60, stage 2: all source terms on the device (seastate_device::terms)
    void device_setup(fdm_seastate*);       // the arrays of the device (once, or when the cells change)
    void device_fill(lexer*, fdm_seastate*, const seastate_store *N0, double rdt);
    void device_cell(lexer*, fdm_seastate*, int cslot, int dcell, const float *N0c, double rdt);
    void device_add(fdm_seastate*, int cslot, int dcell);
    // N 60, stage 3: the state of the sweeps on the device. Per time step (key): whether the case is covered (on, why),
    // the arrays of the cells (k, c_g, refraction, the depth gradients, the neighbours), the boundary spectra; per
    // iteration (gen): the cells to solve, u* f_ref of the limiter
    struct device_sweep_state
    {
    int from = 40000;
    bool init = false, on = false;
    double key = -1.0e300;
    long gen = -1;
    std::string why;
    double wall = 0.0;
    long sweeps = 0, cpu = 0;
    bool cap = false;                           // A 737 1: the cells to scale are found before every sweep
    bool qc = true;                             // all quadrants at the same time (device_sweep_prepare)
    bool rest = false;                          // the CPU sweeps the rest of this iteration (too many cells for it)
    long cpucells = 0;                          // the cells the CPU solved within the sweeps on the device
    long breaks = 0;                            // ... the waits of the device for them (the diagonals or steps with them)
    long rests = 0;                             // the iterations whose rest the CPU swept (too many cells for it)
    std::vector<double> emx, et, we;            // per slot: the maximum energy (gamma d)^2/4, E_tot now; the weight of a
                                                // row in E_tot per frequency
    std::vector<char> cpuc;                     // per slot: not filled by the device in this iteration
    std::vector<int> kq;                        // the cells the CPU solves in this sweep
    std::vector<int> dpos[4];                   // per quadrant and slot: its diagonal
    int ndiag[4] = {0,0,0,0};
    long qgen = -1;                             // the iteration whose quadrants are all swept
    std::vector<int> aidx;                      // per slot: its cell in the settled-cell arrays (A 782)
    std::vector<std::pair<int,int>> bsrc;       // the boundary spectra: (side or -1 for the single spectrum, row)
    std::vector<int> qm, qw;                    // 0093: per direction its offset and the directions of its block in the
                                                // quadrant blocks of the spectra of the sweeps (sw_q)
    bool n0load = false;                        // ... N_old into them at the first sweep of the step
    bool qin = false;                           // ... the spectra of the sweeps hold the iteration (the pool does not)
    std::vector<int> syn;                       // ... the slots to bring into the pool for the cells of the CPU
    std::vector<int> fidx;                      // 0094: per slot its cell of the fill of the iteration (-1: none)
    long gcells = 0;                            // ... the cells the maximum energy scaled on the device in the sweeps
    bool jit = false;                           // 0107: no kept terms, the sweeps of the device evaluate P and D
    bool keep = false;                          // 0096: the quadrant blocks kept from iteration to iteration (the fill
                                                // reads them, the pool only at the end of the iterations of a step)
    long loads = 0, stores = 0;                 // ... the copies into the quadrant blocks and back into the pool
    bool cur = false, fs = false;               // 0099: currents in a wet cell, the frequency shift in a wet cell
    double hskey = -1.0;                        // 0097: the step whose wet cells all have a slot (hsok) was checked
    bool hsok = false;
    };
    device_sweep_state dsw;
    void device_sweep_prepare(lexer*, fdm_seastate*, const seastate_store *N0, const vector<float> &Nb, const int side[4],
                              bool fshift);
    bool device_sweep(lexer*, fdm_seastate*, int q, const seastate_store *N0, double rdt, const vector<float> &Nb,
                      const int side[4], bool refraction, bool fshift);
    bool device_sweep_step(lexer*, fdm_seastate*, const seastate_store *N0, const vector<float> &Nb, const int side[4],
                           bool fshift, std::string &why);
    // the cells the CPU solves within a sweep of the device at one diagonal (or step, the quadrants at the same time): (quadrant, slot), the
    // cells of a quadrant by threads (independent: no cell is a neighbour of another on its diagonal)
    void device_sweep_cpu(lexer*, fdm_seastate*, const std::vector<std::pair<int,int>> &L, const seastate_store *N0,
                          double rdt, const vector<float> &Nb, const int side[4], bool refraction, bool fshift);
    void device_sweep_out();                                                            // 0093: the spectra back into the pool
    void device_sweep_end();                    // 0096: after the last sweep of an iteration: back into the pool unless kept
    void device_sweep_sync(fdm_seastate*, const std::vector<int> &slots, bool to);      // 0093: slots to/from the pool
    vector<int> wlo, whi;               // window of directions solved per frequency (quadrant index)
    vector<double> thr;                 // threshold per frequency (action density)
    // the active ranges are shared with the copies of the solver that work the threads (A 798)
    struct shared_ranges
    {
    vector<uint16_t> rg, rv, rb;
    int rni = 0, rnj = 0, rimin = 0, rjmin = 0;
    };
    std::shared_ptr<shared_ranges> sr = std::make_shared<shared_ranges>();
    // Phase 23 (A 768 1): per cell the state of the last time step (tw, twd, us), the state of the step being solved
    // (nw, nwd, nus: written by every evaluation, the last one stays) and the step of the last write (key)
    struct shared_lag
    {
    vector<double> tw, twd, us, nw, nwd, nus, key;
    int ni = 0, nj = 0, imin = 0, jmin = 0;
    };
    std::shared_ptr<shared_lag> slag = std::make_shared<shared_lag>();
    // 0109: ST4 (A 732 3, 4), per cell tau_w and its direction of the last evaluation of the cell in the time step key:
    // the start of the fixed point of the next one in the same step (seastate_st4::warm, q[3], q[4] of the device). Not
    // carried over a time step, so that a run from a checkpoint is the run without it
    struct shared_warm
    {
    vector<float> tw, twd;
    vector<double> key;
    int ni = 0, nj = 0, imin = 0, jmin = 0;
    };
    std::shared_ptr<shared_warm> swarm = std::make_shared<shared_warm>();
    long warm_cell(int ci, int cj) const
    {
    const shared_warm &W = *swarm;
    if(W.tw.empty() || ci<W.imin || ci>=W.imin+W.ni || cj<W.jmin || cj>=W.jmin+W.nj)
    return -1;
    return long(ci-W.imin)*W.nj + (cj-W.jmin);
    }
    bool lagon = false;
    long lag_cell(lexer*, int ci, int cj);      // the index of the cell in slag, -1: outside; the step turned over
    void lag_start(lexer*, int ci, int cj);     // before a compute() of the source terms of the cell
    void lag_end(lexer*, int ci, int cj);       // after it
    vector<uint16_t> &rg = sr->rg;      // active ranges per cell, quadrant, frequency
    vector<uint16_t> &rv = sr->rv;      // per cell: 1 ranges set, 2 triads active, 4<<q quadrant q holds energy,
                                        // 64<<2q / 128<<2q energy in the first / last direction of quadrant q
    void summary(int ci, int cj, int q, const uint16_t *r);
    vector<double> rsum;                // row sums of the active ranges
    vector<float> Nsi0, Nsi1;           // source iterations: the spectrum of the cell before and after the first solve
    const float *Nlim = nullptr;        // ... the spectrum the action density limiter refers to (before the first solve)
    vector<uint16_t> &rb = sr->rb;      // per cell and quadrant: band of frequencies with energy (lo<<8 | hi)
    int lmin = 0, lmax = -1;            // band of the windows of the current cell
    int &rni = sr->rni, &rnj = sr->rnj, &rimin = sr->rimin, &rjmin = sr->rjmin;
    std::function<void(int,int)> *vis = nullptr;
    std::function<void(int,int,int)> *visT = nullptr;
    double energy(const seastate_grid&, const float *N) const;
    bool managed(lexer*, fdm_seastate*, int ci, int cj) const;
    uint16_t *ranges(lexer*, fdm_seastate*, int ci, int cj);
    void ranges_alloc(lexer*);
    void ranges_all(lexer*, fdm_seastate*, int ia, int ni, int ja, int nj, int nt);   // the first visits, by nt threads
    static int tile_size(int ni, int nj, int nt);
    void windows(lexer*, fdm_seastate*, int q, int ci, int cj, const float *N, const seastate_neighbour &W,
                 const seastate_neighbour &E, const seastate_neighbour &S, const seastate_neighbour &Nn, bool rf, bool fs,
                 bool all=false);
    void keep(lexer*, fdm_seastate*, int q, int ci, int cj);
    const float *usable(lexer*, fdm_seastate*, int ci, int cj) const;
    vector<int> m0, m1;                 // first and last direction of each quadrant
    vector<double> la, di, up, rhs, sol, cp, dp;   // tridiagonal system of one frequency
};

#endif
