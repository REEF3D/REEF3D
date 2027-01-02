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

#ifndef SEASTATE_DEVICE_H_
#define SEASTATE_DEVICE_H_

#include"seastate_source.h"
#include<string>
#include<vector>

class seastate_grid;

/*--------------------------------------------------------------------
REEF3D::SEASTATE - the DIA quadruplets of all cells on a device (N 60)

The quadruplets are the largest part of a wind-sea run and are computed
per cell from its own spectrum. With the source terms once per iteration
(A 767 1) the spectra they are computed from are those at the start of
the iteration, so the DIA of all cells can be computed at the same time,
before the sweeps (seastate_implicit::device_fill). A device does that:

  N 60 1   the GPU of an Apple Silicon Mac (Metal; seastate_device_metal)
  N 60 2   the reference device: the same kernels in loops on the
            threads of the CPU (every platform; development, regression)

in single precision (Apple GPUs have no double precision); the kernels
are seastate_device_kernels.h. The CPU path (N 60 0, the default) is
not touched. Results with a device differ from the CPU in the last
digits of single precision (the transfers agree within about 2e-6 of
the largest transfer of a cell).

One device for the grid of one rank, with arrays for all its cells. The
caller writes the spectra N, the wave numbers k and the depths of the n
cells to evaluate into the first n places of the arrays of the device
(the settled cells of A 782 are left out; shared memory on the Mac: no
copy to the GPU), calls evaluate(n) and reads the results of these n:

  A 733 1 with the limiters (A 769 0, 1), mp = false:
     a() = S, the transfers dN/dt, b() = L, their diagonal derivative
     dS/dN (seastate_source::dia), to be split into P and D with the
     other terms (seastate_source::compute with external_dia)
  A 769 2, mp = true (the conservative DIA, seastate_source::dia_mp, as
  Phase 29): the caller also writes per cell and bin A = N_old/dt + P
  and B = 1/dt + D of the other source terms (source_a, source_b) and
  per cell the slot of its state (slot; -1: the cell is left out). The
  device computes the gains and loss rates with ratios 1, from them
  Ns = (A + G)/(B + L) and the ratios r = (N/Ns_last) (Ns/N) of the
  second pass, and the gains with these ratios, in one call:
     a() = the gains of the second pass, b() = L, the loss rates;
     state() holds Ns per slot and bin (Ns_last of the next call)
  or in two steps, so that the caller computes A and B while the device
  works: start(n) after N, k and depth are written (the gains and loss
  rates with ratios 1; the GPU does not wait), then finish(n) after A, B
  and the slots are written (the ratios and the gains with them).

Stage 2 (Dropbox Metal GPU/HANDOFF_11_SEASTATE_device.md): the other
source terms on the device as well (terms(), fill()). seastate_source::
compute without vegetation (A 754): the wind input
(linear, Komen, Yan), the whitecapping (Komen, van der Westhuysen, with
the linearisation of A 769 2), the breaking (Battjes-Janssen,
Roelvink), the friction, the LTA triads, the DIA (A 733 1, also without
it) and the split into P and D, written by the device straight into the
kept terms of the solver (kept(): per slot P then D, nsig x width each,
the column of a direction in col). Per cell the caller writes N, k, cg,
the depth, u* and the direction of the wind (wind(): u*, cos, sin), the
slot of the cell (cslot()) and with A 769 2 N_old (n0()); fill(n, 1/dt)
does the rest in one call (A 769 2: both passes and the gains and loss
rates added). Per cell the device returns cell_par(): 0 E_tot, 1 flags
(1 the terms are filled; 0: the maximum energy of A 737 1 would scale
the spectrum, the cell is left to its solve; 2 the triads acted), 2 u*
f_ref of the limiter of A 769 1.

0101: the source terms of Ardhuin et al. (2010) and Janssen and Bidlot
(2023) (A 732 3, 4, seastate_st4) as well: per cell (st4(), 16 floats) the
caller writes U10 and the direction of the wind (0, 1) and, with the
state of the last time step of A 768 1, 1 and tau_w, its direction, u*
(2 .. 5); the device evaluates them (sds_wind, single precision) before
the other terms and returns the state of the cell (6 calm, 8 u*, 9 z0,
10 tau_w, 11 its direction, 12 f_m, 13 f_m,ws, 14 the first frequency of
the diagnostic tail, 15 the iterations of the fixed point); the sweeps
of the device set the tail after the solve of a cell (P.tail).

No lexer or MPI dependency (unit test Regression/unit/
seastate_device_test.cpp).
--------------------------------------------------------------------*/

// stage 3: the constants of one sweep (sdk_kern::sdw_par without the sizes and the dispatch)
struct seastate_sweep_par
{
    int q = 0, ma = 0, nq = 0, mlo = -1, mhi = -1, col0 = 0, refr = 0, lim = 0, hasnup = 0, act = 0, so = 0;
    int cur = 0, fs = 0;            // 0099: currents (sw_cu), the frequency shift (the frequencies of a cell in order)
    int comp = 0;                   // 0127: the cells of a refined grid (sw_nb: the second cells of the faces, the rows of cg, cu)
    int tail = 0;                   // 0101: the diagnostic tail of ST4 after the solve of a cell (the first frequency per slot
                                    // from the last fill, sds_wind)
    float rdt = 0.0f, limiter = 0.0f, limdt = 0.0f;
};

// 0094: a cell the maximum energy (A 737 1) scales within the sweeps of the device: its slot, its cell of the fill (the
// order of cslot()), the diagonal of its quadrant (the quadrants at the same time: the step), the quadrant; mode 3: the terms of all directions
// (the sweep of qfill, a cell the fill left), 2: of all directions where the cell is scaled (the sweep of qfill), 1: of
// the directions of its quadrant where it is scaled
struct seastate_cap
{
    int slot = 0, cell = 0, step = 0, q = 0, mode = 1;
};

class seastate_device
{
public:
    virtual ~seastate_device() {}

    // type 1: Metal, 2: the reference device with nthreads threads; nullptr and the reason in err
    static seastate_device *create(int type, int nthreads, std::string &err);

    virtual const char *name() const = 0;

    // the spectral grid, the most cells of an evaluation and the kind of DIA; allocates the arrays. false: err
    virtual bool setup(const seastate_grid &g, int ncell, bool mp, std::string &err) = 0;

    // the arrays per cell and bin (N, the results a and b, the scratch of the DIA), allocated by their first use: the
    // caller before it writes N(), evaluate, start and fill where the kernels need them; false: err
    virtual bool cell_arrays(std::string &err) = 0;

    // input per cell: N (nbin; after cell_arrays), k (nsig), depth
    float *N() {return pN;}
    float *k() {return pk;}
    float *depth() {return pd;}
    // A 769 2: per cell and bin N_old/dt + P and 1/dt + D of the other source terms; per cell the slot of its state,
    // -1: no conservative DIA for this cell; per slot (the cells of setup) and bin N* of the last evaluation, -1 none
    float *source_a() {return pSA;}
    float *source_b() {return pSB;}
    int *slot() {return pSlot;}
    float *state() {return pNS;}
    // results per cell and bin
    const float *a() const {return pA;}
    const float *b() const {return pB;}

    // the DIA of the first n cells from N, k, depth (A 769 2: and source_a, source_b, slot, state); false: err (the
    // results are not valid)
    virtual bool evaluate(int n, std::string &err) = 0;
    // A 769 2 in two steps: start(n) needs N, k and depth and returns while the device may still work (nothing of
    // these and no result may be touched until finish); finish(n) needs source_a, source_b and slot as well
    virtual bool start(int n, std::string &err) = 0;
    virtual bool finish(int n, std::string &err) = 0;

    // DIA on a device: uniform directions, the offsets of the interactions within the directions of a periodic grid;
    // dia false: the other terms alone (uniform directions, more than one frequency)
    static bool supported(const seastate_grid &g, std::string &why, bool dia = true);

    // stage 2: the source terms the device covers (not vegetation); false: why
    static bool terms_supported(const seastate_source_param &sp, std::string &why);
    // stage 2: after setup, the other source terms on the device as well: the physics, the kept terms of width
    // directions per frequency; col (2 ndir): col[m] the offset of P of direction m at the first frequency in the
    // kept terms of a slot (-1: not kept), col[ndir+m] the directions of its block (the rows of P and D of a block
    // follow each other: P of frequency l at col[m] + l*col[ndir+m], D at col[m] + (nsig+l)*col[ndir+m]); the sweeps
    // take the blocks of the quadrants (qoff*2*nsig, nsig x nq of P then of D); false: err
    virtual bool terms(const seastate_grid &g, const seastate_source_param &sp, int width, const int *col, std::string &err) = 0;
    bool has_terms() const {return tset;}
    // stage 2 inputs per cell: cg (nsig), u* cos sin of the wind (3), the slot of the kept terms, A 769 2: N_old (nbin)
    float *cg() {return pcg;}
    float *wind() {return pus;}
    int *cslot() {return pcs;}
    float *n0() {return pn0;}
    // 0104, 0126: the DIA per cell (A 769 2 sdm_*, A 769 0, 1 sdd_*), so that the fill reads the quadrant blocks and the sweeps evaluate the
    // cells they scale
    bool mp_cells() const {return mpdia;}
    // ... results: the kept terms (per slot of setup; allocated by the first fill that keeps them, 0107), per cell E_tot,
    // flags, u* f_ref (16 floats)
    float *kept() {if(pkept==nullptr) kept_make(); return pkept;}
    bool has_kept() const {return pkept!=nullptr;}
    // 0101 (ST4): per cell 16 floats, the inputs and the state of the cell (see above)
    float *st4() {return ps4;}
    const float *cell_par() const {return pcp;}
    // stage 2: all source terms of the first n cells into kept() (rdt = 1/dt; A 769 2: state() updated); false: err
    virtual bool fill(int n, float rdt, std::string &err) = 0;
    // stage 3: the sweeps on the device, on the spectra of the solver (the pools of seastate_store, Npool and with
    // N_old N0pool, the same pointers as long as the pools are not built again). sweep_init: nslot cells (the slots of the
    // kept terms), the table of the directions and frequencies (cos, sin, of the upper and lower faces, rdth/wth and wth
    // per direction; sig, dsig, the weight of a row in E_tot per frequency; 0093: per direction the offset of its first
    // frequency in the quadrant blocks of a slot, then the directions of its block), the FLMAX bound per frequency (empty: none), per quadrant the slots in the
    // order of its cell diagonals and the start of every diagonal (the last entry: the end). The arrays per slot
    // (sw_*) are written by the caller before a sweep; sweep(P,d0,d1) solves the diagonals d0 to d1-1 of quadrant P.q
    // and waits;
    // with P.act the change and the energy of every solved (slot, frequency) and the change of its E_tot in sw_act()
    // (3 floats)
    virtual bool sweep_init(int nslot, int width, const std::vector<float> &tab, const std::vector<float> &nup,
                            const std::vector<int> (&diag)[4], const std::vector<int> (&dstart)[4], std::string &err) = 0;
    bool has_sweep() const {return sset;}
    // 0127: before sweep_init: sw_cg() and sw_cu() with n rows after those of the slots (the c_g and currents of the cells
    // next to a refinement boundary as their own grid has them)
    // 0165: so: sw_nb() with 8 more entries per slot, the cells of the second-order fluxes (A 796 2)
    void sweep_rows(int n, bool so) {xrow = n; nbs = so ? 20 : 12;}
    virtual bool sweep_pools(float *Npool, size_t nN, const float *N0pool, size_t nN0, std::string &err) = 0;
    virtual float *sw_bnd(int nspec) = 0;
    int *sw_off() {return poff;}
    int *sw_off0() {return poff0;}
    float *sw_cg() {return pscg;}
    float *sw_k() {return psk;}
    float *sw_ar() {return par;}
    float *sw_dd() {return pdd;}
    // 0099: per slot U, V, dU/dx, dU/dy, dV/dx, dV/dy, dd/dt + U dd/dx + V dd/dy, flags (1 refraction, 2 frequency shift)
    float *sw_cu() {return pcu;}
    int *sw_nb() {return pnb;}
    float *sw_hj() {return phj;}
    int *sw_need() {return pneed;}
    const float *sw_act() const {return pact;}
    // 0106: act summed over the frequencies per slot by the device after the last diagonal of a sweep (3 floats per
    // slot: the change, the energy of the quadrant, the change of E_tot; the quadrants at the same time: of quadrant q at 3 q nslot)
    const float *sw_asum() const {return pasum;}
    // 0106: per slot and frequency the sum of the spectrum over the directions of each quadrant (4 floats), kept by the
    // device with the quadrant blocks (sweep_load, the sweeps, the scaled cells); the host updates the rows of the slots
    // it writes itself. The fill takes its rows from them and sweep_hs Hs, without another pass over the spectra; tab of
    // sweep_init holds per direction its quadrant after the entries of the blocks
    float *sw_rs() {return prs;}
    // ... sweep_sums(true): sweep_load computes them (the blocks are kept through the iterations of a step and read by
    // the fill and sweep_hs); false: not (the blocks are loaded for every iteration, the sums are not used)
    void sweep_sums(bool on) {rsload = on;}
    // 0107: no kept terms. Where the terms are local (terms_local: no DIA, no triads, no ST4) and sweep_jit(true) is set,
    // fill() evaluates the parameters of the cells alone and the sweeps evaluate P and D of their rows from them
    // (sdw_jrow); kept() is then not written (it is allocated by the first fill that keeps the terms, or when the caller
    // first asks for it: has_kept()). The caller writes before the sweeps of an iteration, per slot: sw_jx() 5 ints (the cell of the fill, -1:
    // none; then 0 per quadrant: the device marks there a cell it scaled for that quadrant alone) and sw_sc() 1 (the
    // device keeps the factor that scaled the spectrum since the fill). Not with the quadrants at the same time and scaled cells
    bool terms_local() const {return tlocal;}
    void sweep_jit(bool on) {jit = on && tlocal;}
    bool sweep_jit() const {return jit;}
    int *sw_jx() {return pjx;}
    float *sw_sc() {return psc;}
    // 0093: the sweeps work on a copy of the spectra in quadrant blocks (sw_q(): per slot nbin floats, the block of a
    // quadrant at qoff*nsig, nsig x nq, as the kept terms), so that a row of a quadrant is read whole: sweep_load
    // copies the pool of N into it (n0: N_old as well into a copy of its own, where it is another pool), sweep_store
    // back into the pool. Between them the pool of N is not the spectrum of the sweeps
    virtual bool sweep_load(bool n0, std::string &err) = 0;
    virtual bool sweep_store(std::string &err) = 0;
    float *sw_q() {return pq;}
    // 0098: Hs of every slot from the quadrant blocks (seastate_param::hs in single precision; hw: sig, dsig, the
    // direction weights, dtheta), into sw_hs()
    virtual bool sweep_hs(const std::vector<float> &hw, std::string &err) = 0;
    const float *sw_hs() const {return phs;}
    // 0094: the cells the maximum energy scales in the next sweep (sweep or sweep_qc), sorted by step and quadrant: the
    // device scales them and evaluates their source terms (all of them on the device, no DIA, not the limiter of
    // Hersbach and Janssen) before their diagonal, in the command buffer of the sweep, and solves them in it. After the
    // sweep per entry: cap_e() E_tot after the scaling, cap_s() 1 where scaled; cell_par() of the cells evaluated
    virtual bool cap_set(const std::vector<seastate_cap> &e, std::string &err) = 0;
    const float *cap_e() const {return pcapE;}
    const int *cap_s() const {return pcapS;}
    // the diagonals d0 <= d < d1 of quadrant P.q (d1 < 0: to the last), one command buffer, then the wait
    virtual bool sweep(const seastate_sweep_par &P, int d0, int d1, std::string &err) = 0;
    // all quadrants qs[0..nq) at the same time, step k holding diagonal k of every quadrant; the solves of a
    // step in place, the inflow at the theta ends from the spectra before the sweep (taken when k0 = 0); steps k0 to
    // k1-1 (k1 < 0: to the last), one command buffer, then the wait; the act of quadrant q at sw_act() + q*3*nslot*nsig
    virtual bool sweep_qc(const seastate_sweep_par *P, const int *qs, int nq, int k0, int k1, std::string &err)
    {
        (void)P; (void)qs; (void)nq; (void)k0; (void)k1;
        err = "the quadrants at the same time are not on this device";
        return false;
    }

    // stage 3: fill() takes N (A 769 2: N_old), k and c_g of the cells (slots of cslot()) from the pools and the sweep
    // arrays on the device, the caller copies only the depth, the wind and the slots
    void fill_from_pools(bool on) {gather = on;}
    // 0096: the fill reads the spectra from the quadrant blocks of the sweeps (they hold the iteration, the pool not;
    // with fill_from_pools, no DIA, not A 769 2)
    void fill_from_blocks(bool on) {qread = on;}

    // the constants of the terms (sdk_kern::sdt_par in T) and the tables per frequency and direction
    static void terms_tables(const seastate_grid &g, const seastate_source_param &sp, bool mp, int width, void *T,
                             std::vector<float> &tf);
    // 0101: the constants of ST4 (sdk_kern::sds_par in S, from seastate_st4::init) and its tables
    static void st4_tables(const seastate_grid &g, const seastate_source_param &sp, void *S, std::vector<float> &st);

    int cells() const {return nslot;}
    double megabytes() const {return bytes/1048576.0;}
    // time the caller spent in evaluate(), start() and finish() [s] (not the time the device worked after start()),
    // and the evaluations
    double seconds = 0.0;
    double sweep_seconds = 0.0;   // stage 3: the time of the sweeps on the device [s] (not in seconds)
    long calls = 0;

    // the constants of the kernels for a grid (seastate_source's constructor, SWAN FAC4WW): K is a sdk_kern::sdk_par
    static void tables(const seastate_grid &g, void *K, std::vector<float> &fr);
    // cells per dispatch: the scratch array of the interactions (nf floats per centre) below budget bytes
    static int batch(int nrow, int ndir, int nf, int ncell, double budget = 1024.0e6);

protected:
    virtual void kept_make() {}         // 0107: the kept terms, allocated when first asked for
    float *pN = nullptr, *pk = nullptr, *pd = nullptr, *pA = nullptr, *pB = nullptr;
    float *pSA = nullptr, *pSB = nullptr, *pNS = nullptr;
    int *pSlot = nullptr;
    float *pcg = nullptr, *pus = nullptr, *pn0 = nullptr, *pkept = nullptr, *pcp = nullptr, *ps4 = nullptr;
    int *pcs = nullptr;
    bool tset = false;
    int *poff = nullptr, *poff0 = nullptr, *pnb = nullptr, *pneed = nullptr;
    float *pscg = nullptr, *psk = nullptr, *par = nullptr, *pdd = nullptr, *phj = nullptr, *pact = nullptr, *pq = nullptr, *phs = nullptr, *pcu = nullptr;
    float *prs = nullptr, *pasum = nullptr, *psc = nullptr;
    int *pjx = nullptr;
    bool tlocal = false, jit = false, rsload = true;
    float *pcapE = nullptr;
    int *pcapS = nullptr;
    bool mpdia = false;
    bool sset = false, gather = false, qread = false;
    int nslot = 0, xrow = 0, nbs = 12;      // nbs: entries of sw_nb() per slot
    bool mp = false;
    double bytes = 0.0;
};

// seastate_device_metal.cpp; nullptr where Metal is not built in (not macOS, -DREEF3D_NO_METAL) or not available
seastate_device *seastate_device_metal_create(std::string &err);

#endif
