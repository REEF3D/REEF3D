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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef SFLOW_AMR_H_
#define SFLOW_AMR_H_

#include"reefamr.h"
#include"reefamr_xzlu.h"
#include"amr_grid_lookup.h"
#include"sediment_f.h"
#include"slice4.h"
#include"lagoon_store.h"
#include<vector>
#include<fstream>
#include<unordered_map>
#include<map>
#include<cstdint>

class lexer;
class reefckpt;
class fdm2D;
class ghostcell;
class slice;
class ioflow;
class ioflow_amr_block;
class sixdof;
class patchBC_interface;
class sflow_HLL;
class sflow_signal_speed;
class sflow_reconstruct;
class sflow_diffusion;
class sflow_pressure;
class sflow_fsf;
class sflow_forcing;
class sflow_momentum_RK3;
class sflow_momentum_SI;
class sflow_pressure_nh;
class reefmg_core;
class sflow_print_max;
class reefmg2D;
class vec2D;
class sixdof_sflow;
class sflow_amr_ship;
class solver2D;
class sflow_turbulence;
class sflow_turb_io;
class seastate_sflow;
class hydro_sflow;

#include<functional>

using namespace std;

//  Patch-based mesh refinement for REEF3D::SFLOW (hydrostatic HLL, A 220 0), the SFLOW
//  module of REEFAMR (reefamr.h: hierarchy, regridding, patch lexers, fill and exchange
//  plans, restriction map, flux matching registry, body zone).
//
//  Level 0 is the native SFLOW grid.  Each refined patch has its own fdm2D and its own
//  instances of the SFLOW classes, so the kernels run unchanged on every grid.
//
//   - a patch computes EXT cells beyond its box on every side (redundant work,
//     results discarded): the wall, wet-dry and limiter steps inside a stage that
//     need the new values of neighbour cells then see the same data as on one
//     large grid, so the patch layout does not change the solution
//   - all other cells of the patch arrays are filled before each stage: from a
//     patch of the same level, or prolonged from the next coarser level (well
//     balanced: the surface is interpolated, the depth follows the fine bed);
//     cells owned by another rank are computed there and sent
//   - after every RK3 stage a patch is restricted into the coarser level
//     (conservative averages of WL, UH, VH)
//   - a coarse face on a coarse-fine interface takes the mean of the two fine
//     face fluxes and face depths (sflow_HLL calls hll_hook between flux_bc and
//     the divergence); across a partition edge the fine values are sent
//   - one global time step, the stages of all grids in lockstep; with G 7 1
//     (sflow_amr_sub.cpp) every level takes two steps of half the size per step of the next
//     coarser level (Berger-Oliger): the cells around a patch are filled from the parent state
//     interpolated in time between the start and the end of its step, the coarse cells next to
//     a patch are corrected afterwards by the difference of the fine and coarse face fluxes
//     summed over the steps (flux registers, refluxing); the non-hydrostatic pressure and the
//     Boussinesq u_a are solved level by level, the body is taken linear in time
//     (sflow_amr_subnh.cpp, sflow_amr_ship.cpp)
//   - every G 2 steps the patches are rebuilt from refinement flags (G 20
//     surface jump, G 21 second difference of the surface, G 22 shoreline, G 23 breaking,
//     G 10 boxes) with a buffer of G 3 cells.  A fresh patch takes the breaking flags of the old
//     patch or of its parent with breaking persistence (A 248 1).
//     No refinement in the G 11 boxes, next to in- and outflow boundaries and in the
//     relaxation zones of the wave generation and the numerical beach (ioflow::relax_boxes):
//     the patches run without the in- and outflow, so the restriction would replace the
//     relaxed level-0 cells by unrelaxed ones.
//     The shoreline flag marks both sides of a wet-dry change; its buffer is at least the
//     distance the shoreline can travel until the next regrid (sflow_amr::tag).
//     Flags mark tiles of G 4 cells on the global index space of each level;
//     the tile maps are global, so the refined region does not depend on the
//     domain decomposition.  Marked tiles are merged into rectangles and cut at
//     the partition edges, or with G 40 1 placed for the load of the ranks
//     (parents and old patches on other ranks through the block plans and old_run
//     of the core: restrict_levels, ini_patch_old, ini_patch_prolong; with the moving
//     body the level-0 level set below a patch from the ranks that hold it,
//     ship_fs_exchange)
//   - Boussinesq (A 220 4): u_a is solved on the leaf cells of all levels together
//     (sflow_amr_bous.cpp), the patch stages stop before it and continue afterwards
//   - moving body (X 10 2/3): the body stays on level 0 (sixdof_sflow); the patches
//     evaluate it on their own cells (sflow_amr_ship.cpp): the level set is interpolated
//     from level 0, the draft is ray-cast from the hull triangles at the patch cell centres,
//     and the pressure (X 10 3) or the direct forcing (X 10 2) is applied in the patch
//     kernels.  G 12 refines a margin around the hull, G 13 a wake wedge behind the bow,
//     both moving with the body.

// G 7 1: state of a grid at the start of its step (WL, UH, VH, WH and the wet flags), the
// parent state of the time-interpolated fills
// (A 220 1-3: and the pressure; A 220 4: and UA, VA, MX, MY)
struct sflow_amr_told
{
    static const int NF = 9;        // WL UH VH WH press UA VA MX MY
    slice *f[NF] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
    vector<int> wet;
};

struct sflow_amr_patch : public reefamr_patch
{
    sediment_f *sed = nullptr;      // S 10: the sediment transport of the grid (sflow_amr_sed.cpp)
    int fsb = -1;                   // G 40 with the body: its box of the level-0 level set (fs0c)
    vector<double> sedrec[4];       // S 10: Exner face fluxes on the box faces, per side
    fdm2D *b;
    sflow_HLL *phll;
    sflow_signal_speed *pss;
    sflow_reconstruct *precon;
    sflow_diffusion *pdiff;
    sflow_pressure *ppress;
    sflow_fsf *pfsf;
    sflow_forcing *psfdf;
    sflow_momentum_RK3 *pmom;
    sflow_momentum_SI *psim = nullptr;     // semi-implicit free surface (A 210 12/13): the step of the grid (sflow_amr_si.cpp)

    // boundary face values recorded by hll_hook: rec[ipol][side][fine index]
    // side 0: low x, 1: high x, 2: low y, 3: high y; ipol 0 holds dfx/dfy
    vector<double> rec[5][4];

    // non-hydrostatic pressure (A 220 1), solved on all grids together
    sflow_pressure_nh *pnh = nullptr;
    vector<slice*> nv;              // Krylov vectors
    vector<signed char> act;        // -2 no row, -1 covered by a finer patch, 0 q = 0 row, 1 active
    vector<int> row;                // matrix row of a cell (SLICELOOP4 order), -1 none
    reefmg_core *mg = nullptr;      // patch-local multigrid of the preconditioner
    reefamr_xzlu xz;                // 2D grid: exact solve of the patch line in its place
    vector<double> qrec[4];         // boundary face gradients of q

    // moving body on the patch (X 10 2/3)
    sflow_amr_ship *pship = nullptr;

    // multi-block: in- and outflow of a block 1.. through its open faces (G 54), nullptr: walls
    ioflow_amr_block *pio = nullptr;

    // multi-block: the maxima of the run (P 112, P 115) on the block (sflow_amr_max.cpp), the fields of
    // sflow_print_max by lexer index; mxst: the window of P 113 has started
    vector<double> mx[10];
    bool mxst = false;
    bool mxwp = false;              // N 60: the host has started the wind and pressure fields of the block

    // its grid id (Boussinesq u_a, set by bq_setup)
    int bqid = -1;

    // line solver of the Boussinesq u_a inversion (A 220 4)
    solver2D *psolv = nullptr;

    // turbulence k-epsilon / k-omega (A 260 1/2, sflow_amr_turb.cpp): the model of the patch and its solver (the
    // cells around the patch as Dirichlet values)
    sflow_turbulence *pturb = nullptr;
    solver2D *ptsolv = nullptr;
    // regrid: blocks of a fresh patch that took the state of an old patch
    vector<char> blkold;

    // shoreline: offset of the water surface of a cell a finer patch covers at a shoreline (from its wet children,
    // restriction) from its mean water level plus mean bed, NaN where no child is dry or the cell is not covered
    // (lij index)
    vector<double> sfc;
    // the water level of the parent of the cells around the patch, NaN elsewhere (fdm2D::pwl)
    vector<double> pwl;

    // shoreline: water surface of the parent of a ghost cell (prolonged ghost cells), NaN where the parent is dry
    // or the cell is not a prolonged ghost cell (lij index)
    vector<double> gsf;

    // G 7 1: state at the start of the step, fine face fluxes summed over the steps of the
    // patch within one step of its parent (dt * RK weight), freg[ipol][side][fine index]
    sflow_amr_told told;
    vector<double> freg[5][4];

    // G 7 1, A 220 1-3: constraint residual at the end of the patch's own step (synchronisation)
    vector<double> rend;

    // the filled cells of the patch that are copies of cells of a grid of its level (sflow_amr::fill_bulk): runs of
    // cells in a row of the arrays (source grid, first source cell, first cell, length), and the other entries of fill
    struct frun { int g, sq, dq, n; };
    vector<frun> fcopy;
    vector<int> fother;
    long fgen = -1;
};

class sflow_amr : public reefamr, public amr_column_lookup, public sediment_grids
{
public:
    // A 750 2 on a multi-block grid: the blocks of level 0 on this rank, their lexer and fields (seastate_sflow::attach)
    void wave_grids(std::vector<std::pair<lexer*,fdm2D*>>&);
    // fine bed (G 60 1, sflow_amr_bed.cpp): the tiles of amr-bed.dat, the mean of the samples in a box, and the
    // level-0 bed from them (sflow_f::ini, before the water is set)
    struct fbed_tile { int nx=0, ny=0; double x0=0.0, y0=0.0, dx=0.0; vector<float> z; };
    static bool fbed_on(lexer*);
    static void fbed_load(lexer*, ghostcell*, vector<fbed_tile>&);
    static void fbed_file(lexer*, vector<fbed_tile>&, bool needed);
    static void fbed_geometry(lexer*, ghostcell*, vector<fbed_tile>&);
    static bool fbed_box(lexer*, const vector<fbed_tile>&, double, double, double, double, double&, double *zmin=nullptr, double *zmax=nullptr);
    static void fbed_level0(lexer*, fdm2D*, ghostcell*);

    // the output on the finest grid (amr_grid_lookup.h): the finest patch of this rank at (x,y)
    amr_rim block_rim() const override { return native_rim(); }
    int finest_column(double x, double y, lexer *&q, void *&f) const override
    {
        int id;
        const int L = finest_point(x,y,id);
        if(L>0)
        {
            q = P[id]->pp;
            f = static_cast<sflow_amr_patch*>(P[id])->b;
        }
        return L;
    }

    // the cells around the patches that a patch of the same level fills hold its end-of-step state when the
    // outputs read them (step_end, sub_level: fill_level before the wet-dry update; the face velocities at the
    // end of step_end; semi-implicit free surface: the end of si_step), so the outputs on the finest grid may interpolate
    // across them (reefamr::finest_point), as NHFLOW (fill_out).  Not on multi-block grids
    bool fills_current() const override { return nblk==0; }

    // SFLOW on a device (N 60, sflow_f_device_mb.cpp): the blocks 1.. of a multi-block grid (lev[0]) with their lexer,
    // fields and in- and outflow (open: open faces or zones of B 522); the cells around the blocks and the ring of the
    // native grid as 6 numbers per cell: grid (-1 the native grid, else the block's id), i, j, then the grid, i, j of
    // the cell it stands for, or -9, the level of the outside cell (eval_fill), 0
    // a block for the device: open (G 54, B 522); for the edge zones of the i faces (B 522 methods 3-6) the cells of
    // its grid beyond them left out (tlo, thi: EXT) and its semi-implicit step (the boundary faces of the step,
    // sflow_momentum_SI::device_edges); why: what of the open faces the device has not
    struct dev_block { int id; lexer *pp; fdm2D *b; ioflow *pflow; bool open; sflow_momentum_SI *psim; int tlo, thi; std::string why; };
    void device_blocks(vector<dev_block>&);
    void device_fillmap(vector<double>&);
    // the outputs of print without the fields on the host: the cells of the gauges; the cells and areas of the mass
    void device_gauges(lexer*, vector<int>&, vector<int>&, vector<int>&);
    void device_mass_cells(lexer*, vector<long>&, vector<double>&, vector<int>&, vector<vector<long>>&, vector<vector<double>>&);
    void device_mass(double);
    // the lexers of the blocks follow the native one before a step (dt, time, count: step_begin)
    void device_follow(lexer*);

    // the maxima of the run (P 112, P 115) on the blocks 1.. of a multi-block grid (sflow_amr_max.cpp): max_attach
    // gives the maxima of the native grid (sflow_print_max) its ring and the hooks for the blocks; max_update after a
    // step (from P 113 on); on a device (max_device) the blocks keep them there and give them with max_set
    bool max_on(lexer*) const;
    void max_attach(lexer*, sflow_print_max*);
    void max_update(lexer*);
    bool max_device = false;
    bool max_device_wp = false;
    void max_set(int id, long q, const double *v);

    // S 10: sediment transport on all grids (sflow_amr_sed.cpp): the level-0 sediment_f hands its step over
    void sed_attach(sediment*);
    void sediment_step_sflow(lexer*, fdm2D*, ghostcell*, ioflow*, sediment_f*) override;
    sflow_amr(lexer*, fdm2D*, ghostcell*, patchBC_interface*, sixdof*, ioflow*, sflow_HLL*, sflow_momentum_RK3*);
    virtual ~sflow_amr();

    void ini(lexer*, fdm2D*, ghostcell*);
    void bed_sweeps(lexer*, slice&, bool);      // A 209 on a multi-block grid: the sweeps of the bed over all blocks (before ini)
    void step_begin(lexer*, fdm2D*, ghostcell*);
    void stage_begin(lexer*, fdm2D*, ghostcell*, int);
    void stage_end(lexer*, fdm2D*, ghostcell*, int);
    void step_end(lexer*, fdm2D*, ghostcell*);
    void timestep(lexer*, fdm2D*, ghostcell*);
    void print(lexer*, fdm2D*, ghostcell*);
    // checkpoints (P 48, I 45; sflow_amr_ckpt.cpp) and the outputs before a rebalance stop (G 46)
    void ckpt_write(reefckpt&);
    bool ckpt_read(reefckpt&, string&);
    void flush_outputs() { gaugeout.flush(); logout.flush(); }
    // the arrays of the refinement on level 0 that carry over to the next step (shoreline offsets)
    void ckpt_fields0(const std::function<void(const char*, char, double*)> &fd, const std::function<void(const char*, char, int*)>&)
    { if(sfs0!=nullptr) fd("amr_sfs0",'S',sfs0->V); }
    void dump_grids(lexer*);        // REEF3D_AMR_DUMP: every grid of the rank (own cells) to <dir>/amr_r<rank>.bin (tests)

    // called by sflow_HLL between flux_bc and the divergence (ipol 1-4)
    void hll_hook(lexer*, fdm2D*, int, int);

    // called by sflow_momentum_func::stage after the update of the water level: the mass fluxes of the patch
    // edges after the positivity limiter (A 243) for the flux registers (G 7 1)
    void mass_hook(lexer*, fdm2D*, int);

    // semi-implicit free surface (A 210 12/13, sflow_amr_si.cpp): the level-0 object, the step of all grids with one eta
    // system over their leaf cells (reefamr_si.cpp)
    void si_attach(sflow_momentum_SI*);
    void si_step(lexer*, fdm2D*, ghostcell*);
    void sub_finish(lexer*, ghostcell*);        // A 237 1: the depth on the raster at the end of the run

    // turbulence k-epsilon / k-omega (A 260 1/2, sflow_amr_turb.cpp): the level-0 model, the step of the patches after
    // the step of level 0 (sflow_f::mainloop)
    void turb_attach(sflow_turbulence*);
    void turb_step(lexer*, fdm2D*, ghostcell*);

    // REEF3D::HYDRO (R 10 - R 50, sflow_amr_hydro.cpp): the sources of all grids before the momentum step, the losses
    // and the budget volumes over the leaf cells after it
    void hydro_prepare(lexer*, fdm2D*, ghostcell*);
    void hydro_sinks(lexer*, fdm2D*, ghostcell*);
    // X 10 3: the ship pressure of level 0 and the patches for the loads on the hull (sflow_amr_ship.cpp)
    void ship_loads(lexer*, ghostcell*);
    double hydro_storage(lexer*, ghostcell*);

    // R 100 2: the native grid and the blocks 1.. of a multi-block grid on this rank, with their hydro_sflow
    void hydro_grids(lexer*, ghostcell*, std::vector<std::pair<lexer*,fdm2D*>>&);

    // composite non-hydrostatic pressure, called by the level-0 sflow_pjm_lin after its assembly
    // (G 7 1: level 0 solves alone, the patches level by level in sflow_amr_sub.cpp)
    bool nh_patches() const { return maxlev>0 && patches_total>0 && nh==1 && sub==0; }
    void nh_solve(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&, double);
    // G 7 1: the level-0 pressure with the cells under level 1 fixed (sflow_amr_nh.cpp)
    bool nh_level0() const { return maxlev>0 && patches_total>0 && nh==1 && sub==1; }
    void nh_solve0(lexer*, fdm2D*, ghostcell*);

    // vector space of the composite solve (reefamr_krylov.h)
    void nh_apply(int, int);
    void nh_prec(int, int);
    double nh_dot(int, int);
    void op_start();
    void op_p(double, double);
    void op_s(double);
    void op_x(double, double);

    // level-0 non-hydrostatic pressure (G 7 1: the synchronisation projection assembles its rows)
    sflow_pressure_nh *pnh0 = nullptr;

    // Boussinesq u_a on the leaf cells of all levels, called by the level-0 stage after its rows
    // (sflow_momentum_func::stage); the patch stages continue afterwards
    bool bous_patches() const { return maxlev>0 && patches_total>0 && bous==1 && sub==0; }
    void bous_solve(ghostcell*);

    // vector space of the composite u_a solve (sflow_amr_bous.cpp)
    void bq_apply(int, int, int);
    void bq_prec(int, int, int);
    double bq_dot(int, int);
    void bq_start(int);
    void bq_p(double, double);
    void bq_s(double);
    void bq_x(double, double);
    void bq_restart();
    void cq_apply(int, int, bool, int);
    void cq_prec(int, int, int);
    double cq_dot(int, int, int);
    void cq_ops(int, double, double, int);

protected:
    // REEFAMR hooks
    reefamr_patch* patch_new() override;
    void patch_objects(reefamr_patch*, ghostcell*) override;
    void patch_delete(reefamr_patch*) override;
    void tag(int, vector<unsigned char>&) override;
    void regrid_prepare(ghostcell*) override;
    void regrid_ids() override;
    void regrid_static(ghostcell*) override;
    void regrid_state(ghostcell*, vector<reefamr_patch*>&) override;
    void regrid_finish(ghostcell*, int) override;
    double fill_aux(reefamr_patch*, int, int) override;
    double serve_aux(int, int, int) override;
    void zone_bodies(vector<sixdof_obj*>&) override;

    // semi-implicit free surface (sflow_amr_si.cpp)
    bool rsi_rows_of(int, rsi_rows&) override;
    void rsi_bound() override;

private:
    sflow_amr_patch* SP(int n) { return static_cast<sflow_amr_patch*>(P[n]); }

    // turbulence k-epsilon / k-omega (A 260 1/2, sflow_amr_turb.cpp)
    int turb = 0;                       // the patches have their own model (A 260 1/2, Cartesian, no multi-block)
    sflow_turbulence *tb0 = nullptr;    // the level-0 model
    sflow_turb_io* tio(int g);          // the model of grid g (-1: level 0)
    solver2D* turb_solver(lexer*, ghostcell*);
    void turb_objects(sflow_amr_patch&, ghostcell*);
    void turb_faces(sflow_amr_patch&);
    void turb_fill(ghostcell*, int);
    void turb_run(ghostcell*, sflow_amr_patch&);
    void turb_save(ghostcell*, sflow_amr_patch&);
    void turb_regrid(ghostcell*, int, vector<reefamr_patch*>&);

    // REEF3D::HYDRO (sflow_amr_hydro.cpp): the object of grid g (-1: level 0), of a patch, the fields of fresh patches
    hydro_sflow* hy(int g);
    void hydro_attach(int, ghostcell*);
    void hydro_regrid(ghostcell*, int, vector<reefamr_patch*>&);

    // SEASTATE coupling (A 750, sflow_amr_wave.cpp): the wave force, div(M) and Hs, Tp of the patches from their
    // parents after every change on level 0 and every regrid
    int wave_seen = -1;
    bool wave_dirty = true;
    void wave_sync(ghostcell*);
    void wave_fields(ghostcell*);
    seastate_sflow* wv(int g);

    // semi-implicit free surface (sflow_amr_si.cpp)
    int si = 0;                         // A 210 12/13
    bool si_lv = false;                 // patches in the step
    sflow_momentum_SI *psim0 = nullptr; // level 0
    ghostcell *sipgc = nullptr;
    sflow_momentum_SI* gsi(int g);
    template<class F> void si_level0(ghostcell*, F);
    template<class F> void si_level(ghostcell*, int, F);
    template<class F> void si_all(ghostcell*, F);
    void si_outfill(ghostcell*);
    void si_fillq(ghostcell*);
    void si_fillS(ghostcell*, int, int, const std::function<slice&(int,int)>&);
    double si_interp(lexer*, fdm2D*, slice&, int, int, int, int);
    void si_hooks(bool);
    void si_subfaces(ghostcell*);       // A 237 1: the discharges and velocities of the faces around the blocks
    void si_match(int);                 // 0: q^E, q^n before the right-hand sides; 1: q after the face update
    // A 220 2/3 (sflow_amr_si.cpp): the coupled eta-P system over the leaf cells of all grids (FGMRES, the
    // preconditioner of every grid on its own cells, the covered cells with the mean residual of their children)
    void si_nh_solve(lexer*, ghostcell*, rsi_result&);
    std::vector<std::vector<double>> nhV, nhZ;    // si_nh_solve: the Krylov vectors
    void si_nh_quad(const std::function<slice&(int)> &F, bool wetonly);   // quadratic prolongation into the cells around the patches
    void si_qrestrict();            // the face discharges of the covered coarse faces: the mean of the fine faces
    void si_timestep(lexer*, ghostcell*);
    void si_log(lexer*, ghostcell*);
    static sflow_amr_patch* SP(reefamr_patch *c) { return static_cast<sflow_amr_patch*>(c); }

    // composite non-hydrostatic solve (sflow_amr_nh.cpp)
    int nh;
    struct nhg { lexer *q; fdm2D *b; vector<signed char> *act; vector<int> *row; vector<slice*> *v; };
    nhg nh_grid(int);
    slice& nh_vec(int, int);        // grid, vector (-1: press)
    void nh_prepare(ghostcell*, bool);
    void nh_core(lexer*);
    void nh_prolong(int, int);
    double nh_eval_t(const reefamr_fill&, double, int);
    void nh_restrict_vec(int);
    void nh_sync(int);
    void nh_qfill(int, int);
    double nh_eval(const reefamr_fill&, int);
    template<class F> void nh_each(F);
    template<class F> void nh_rows(F);
    vector<signed char> nh0_act;
    vector<int> nh0_row;
    vector<slice*> nh0_v;
    reefmg2D *nhmg0 = nullptr;
    vec2D *nhr0 = nullptr;
    bool nh_rebuild0;
    long nh_it_total, nh_solves;
    // G 7 1: level window of the composite solve (wlo..wtop; all levels without subcycling), the
    // cells around the patches of level wlo > 0 fixed (nh_edge)
    int wlo = 0, whi = -1;
    int wtop() const { return whi<0 ? maxlev : whi; }
    bool nh_edge = false;
    vector<int> nh_gw;              // grids with rows in the solve (-1 level 0)
    // G 7 1: the level-0 part of the preconditioner in the solves of a window above level 0 (nh_coarse), chosen
    // per level from the iterations of its level solves with and without it (nh_level, nh_c0_choose): nh_c0[l]
    // the choice, nh_cn[l] the level solves of the cycle, nh_ci[l] the iterations of its first solves without
    // ([0]) and with ([1]) the choice
    bool nh_coarse = true;
    int nh_c0[8] = {1,1,1,1,1,1,1,1};
    int nh_cn[8] = {0,0,0,0,0,0,0,0};
    int nh_ci[8][2] = {{0,0},{0,0},{0,0},{0,0},{0,0},{0,0},{0,0},{0,0}};
    void nh_c0_choose(ghostcell*, int);
    bool nh_m0_new = true;          // level-0 rows changed since the last level-0 multigrid setup
    long sub_lv_it = 0, sub_lv_n = 0, sub_sy_it = 0, sub_sy_n = 0;
    vector<double> nh0_rend;
    long bq_it_total = 0, bq_solves = 0;
    int nh_it_last;

    // moving ship (X 10 2/3): body fields on the patches, refinement zone G 12/G 13
    int shipmode;                   // X 10 of the body, 0: none
    sixdof_sflow *ship6;
    void ship_fields(sflow_amr_patch&, bool);
    void ship_fields_curv(sflow_amr_patch&, bool);
    void ship_pbh(sflow_amr_patch&);
    void ship_patches(bool);
    void ship_press_up(lexer*, ghostcell*);
    slice& ship_rigid_press(lexer*, ghostcell*);
    void ship_cross(lexer*, ghostcell*, int);
    void ship_cross_SI(lexer*, ghostcell*);
    void ship_ini_level(ghostcell*, int);
    slice4 *shp0 = nullptr;         // the pressure of level 0 with the mean of the patches, for the loads
    // multi-block: the grids with the cells of the hull (sflow_hull_part), eta + draft of the native grid and of the
    // blocks with the cells around them, the solid heaviside of the hull on the blocks
    slice4 *shz0 = nullptr;
    vector<vector<double>> shzb, shhb;
    void ship_parts(ghostcell*, bool);
    double fs0_at(sflow_amr_patch&, int, int);
    // G 40 with the body: a placed patch may lie on another rank than the level-0 cells below it.  The
    // level-0 level set of the bodies around the patches of this rank, with the level-0 cell centres,
    // is taken from the ranks that hold it (ship_fs_exchange, collective) before the body fields are
    // evaluated; fs0_at reads it there.  Per patch (index into P): the global level-0 box
    struct fs0box { int i0 = 0, i1 = -1, j0 = 0, j1 = -1; vector<double> x, y, v; };
    vector<fs0box> fs0c;
    void ship_fs_exchange(int);
    void fs0_range(sflow_amr_patch&, int&, int&, int&, int&);
    double fs0_place(sflow_amr_patch&, int, int);
    // G 7 1: the level-0 body at the start of the level-0 step (hull triangles, level set, u, c);
    // the patches take it linear in time between the start and the end of that step
    struct shipsave { vector<double> t[3], fs; double u[6], c[3]; };
    vector<shipsave> sh_old, sh_new;
    double ship_th = -1.0;          // weight of the end of the level-0 step, < 0: the current body
    double sub_t0 = 0.0, sub_dt0 = 1.0;
    int sh_count = -1;                  // the step sh_old is the start of (ship_loads)
    bool sh_regrid = false;             // the patches changed since the last loads: those of the regrid have no pressure
    void ship_save(vector<shipsave>&);
    void ship_put(const vector<shipsave>&, const vector<shipsave>*, double);
    void ship_level(int, double, bool);

    // grid handles: id -1 is level 0, otherwise an index into P
    struct gh
    {
        lexer *q;
        fdm2D *b;
        sflow_momentum_RK3 *m;
        int oi,oj;    // local index = global index - oi
    };
    gh grid(int);

    // regridding
    void tag_level(int, vector<unsigned char>&);
    double bed_at(int, int, int);
    double block_bed(int, int, int);
    double native_bed(int, int);
    vector<vector<double>> swbed;               // [block]: the swept bed of its cells (A 209), empty without sweeps
    double swept_bed(int, int, int) const;
    double area_at(int, int, int);
    unordered_map<uint64_t,double> bedmemo;     // the bed is static (S 10 0)
    // fine bed of the refined levels (G 60 1, amr-bed.dat, sflow_amr_bed.cpp)
    vector<fbed_tile> fbed;
    void fbed_read(lexer*, ghostcell*);
    bool fbed_mean(int, int, int, double&);
    // G 60 2: the solid flags of the refined levels from the geometry of the grid file (sflow_amr_bed.cpp,
    // fsolid_build): per level, the cells around the solids with the flag a uniform grid of that spacing has
    // (DIVEMesh slice.cpp: solid where the centres of all its layers lie in a solid and the solid reaches the
    // top of the domain); the other cells take the flag of their level-0 cell (flagl)
    vector<unordered_map<uint64_t,signed char>> fsol;
    void fsolid_build(lexer*, ghostcell*);
    int flagl(int, int, int) override;
    void ini_patch_defaults(sflow_amr_patch&);
    // S 10 (sflow_amr_sed.cpp)
    sediment_f *sed0 = nullptr;
    sediment_f* gsed(int g) { return (g<0) ? sed0 : SP(g)->sed; }
    void sed_patch_ini(ghostcell*, sflow_amr_patch&);
    void sed_bed_regrid(ghostcell*, int, vector<reefamr_patch*>&);
    bool sed_fbed(int, int, int, double, double*);   // S 10 with G 60 1: the samples of the children of a cell
    void sed_fill_bed(ghostcell*, int);
    void sed_fill_bed0(ghostcell*);
    double sed_plin(slice&, lexer*, int, int, int, int);
    vector<vector<double>> sedr;
    void ini_patch_old(int, vector<reefamr_patch*>&);
    void ini_patch_prolong(int);
    void ini_block(sflow_amr_patch&, int, int, const double*);
    void shore_fit(sflow_amr_patch&, int, int, const double*);
    void ini_patch_finish(lexer*, sflow_amr_patch&);
    bool block_solid(sflow_amr_patch&, int, int);

    // coupling
    void cache_stage(int);
    void fill_level(ghostcell*, int, int);
    // multi-block level 0 (reefamr_block.cpp): the blocks 1.. run as level-0 patches
    bool active() const { return maxlev>=1 || nblk>0; }
    void blocks_ini(lexer*, ghostcell*);
    void fill_level0(ghostcell*, int);
    void store_native(int, int, const double*);
    // Boussinesq (A 220 4): u_a on the leaf cells of all levels (sflow_amr_bous.cpp)
    void bq_setup();
    void bq_sync(int, int);
    // curvilinear grid: the pairs (a, b) of the grid-aligned components, matrix-free operator
    void bous_window_curv(ghostcell*, int, double);
    slice& cq_vec(int, int, int);
    void cq_sync(int);
    int bq_layout = -1;
    // leaf cells, line segments (start, length), the fill entries of a patch next to a leaf cell
    // along x, y
    struct bqgrid { vector<int> leaf, seg[2]; };
    map<int,vector<bqgrid>> bqw;                  // per level window (G 7 1), [g+1]
    vector<bqgrid> *bqc = nullptr;                // the current one
    int nh_keep = -1;                             // vector whose fixed cells around the patches keep their values (nh_edge)
    // G 7 1: u_a of the level-l stage, the coarse u_a after a synchronisation
    void bous_level(lexer*, ghostcell*, int, int, int);
    void bous_sync(lexer*, ghostcell*, int, int);
    void bous_window(ghostcell*, int, double);
    void eval_fill(const reefamr_fill&, double*);
    void store_fill(sflow_amr_patch*, int, int, int, const double*);
    void prolong(int, int, int, int, int, double, double*);
    static const int NPR = 11;      // values of prolong_parts
    void prolong_parts(int, int, int, int, int, double*);
    // the parent part of a prolongation and its children (prolong_parts)
    struct pcent
    {
        int g = -2, ic = 0, jc = 0, indep = 1;
        double r[NPR], q[4], s[8], c0[4], mx[4], my[4], hc;
        bool full = false;
    };
    static const int PCN = 1024;
    vector<pcent> pcache = vector<pcent>(PCN);
    bool pc_on = false;
    void prolong_parent(int, int, int, pcent&);
    // the arrays of the source grid (eval_fill) and of the patch (store_fill) of the last filled cell
    struct fptr
    {
        int g = -99, imin = 0, jmin = 0, jmax = 0;
        double *WL = nullptr, *UH = nullptr, *VH = nullptr, *WH = nullptr, *eta = nullptr, *U = nullptr, *V = nullptr, *W = nullptr,
               *hp = nullptr, *UA = nullptr, *VA = nullptr, *MX = nullptr, *MY = nullptr, *gsf = nullptr, *sfcw = nullptr, *pwl = nullptr;
        const double *sfc = nullptr;
        int *wet = nullptr, *deep = nullptr;
    };
    fptr fsrc, fdst;
    void fill_plan(sflow_amr_patch&);
    void fill_bulk(sflow_amr_patch&, int);
    void prolong_child(const pcent&, int, int, double*);
    void prolong_finish(const double*, double, double*);

    // shoreline (well balanced at rest): the restricted water surface of the covered cells at a shoreline (sfc, as
    // the offset from the mean water level plus mean bed), level 0 (a slice: its halo) and the patches; children
    // of a dry parent whose bed lies above the surface of its wet neighbours are wet below that surface (the
    // initial hierarchy: dryfill)
    slice4 *sfs0 = nullptr;
    double *sfc_of(int);
    void sfc_reset(int);
    void sfc_stage(int);
    void si_pdep(sflow_amr_patch&);
    bool dryfill = false;
    // the water of a dry cell of the patches in a regrid: the film A 244, in the semi-implicit step none (si_water)
    double film = 0.0;
    bool si_water(const vector<reefamr_patch*>&);
    void si_water_new();
    double si_mass();
    bool ini_pass = false;          // the initial hierarchy (sflow_amr::ini)
    void apply_bc(ghostcell*, sflow_amr_patch&, int);
    void restrict_levels(lexer*, int);   // all patches into their parents, finest first (block plans)
    void restrict_level(lexer*, int, int);   // the level-l patches into their parents
    void exchange_level0(lexer*, fdm2D*, ghostcell*, int, bool=false);
    void exchange_fluxes(int);

    // G 7 1: subcycling (sflow_amr_sub.cpp)
    int sub;                        // 1: subcycled (G 7 1, hydrostatic)
    int hstage;                     // RK3 stage of the grids running (flux register weights)
    double tint;                    // fill time of the parent level in its step [0,1], <0: synchronous
    sflow_amr_told told0;           // level 0
    vector<vector<double>> cregL, cregR, rflux;   // [id+1]: coarse face fluxes summed over the step (5 per match / rmatch entry), received fine sums
    sflow_amr_told& told(int);
    void told_free(sflow_amr_told&);
    void sub_snapshot(int);
    void sub_creg_reset(int);
    void sub_dfx();
    void sub_begin(lexer*, fdm2D*, ghostcell*);
    void sub_end(lexer*, fdm2D*, ghostcell*);
    void sub_level(lexer*, ghostcell*, int, int, double, double);
    void sub_sync(lexer*, ghostcell*, int, int, double);
    void sub_reflux(int);
    double sub_face(lexer*, const reefamr_match&, int&, int&);
    // the faces next to finer patches per grid ([id+1]), in the order of the cells next to them (mass_hook)
    struct sflow_amr_subin { int q, side, dir, face; double f; };
    vector<vector<sflow_amr_subin>> subin;
    // the water of the cells next to finer patches for the steps of the patches, NaN elsewhere ([id+1]), and their indices
    vector<vector<double>> sbud;
    vector<vector<int>> sbudq;
    void sub_budget(int);
    long sub_steps[8] = {0,0,0,0,0,0,0,0};
    // steps of level l per step of level l-1 (msub[l], l >= 1).  2 on every level, or, where that costs less, as many
    // as the CFL number of the level needs with level 0 at its own step (sflow_amr::timestep, sub_choose)
    int msub[8] = {1,2,2,2,2,2,2,2};
    bool b95_fine = false;          // B 95 -1 with G 7 1: the reference step of the relaxation is the step of the finest level
    long sub_acc = 0;               // steps of the finest level since the last regrid (G 2 counts them)
    int sub_nfine() const { int n=1; for(int l=1; l<=maxlev && l<8; ++l) n *= msub[l]; return n; }
    void sub_choose(lexer*, ghostcell*, const vector<double>&, double);
    // A 220 1-3 (sflow_amr_subnh.cpp): level solves, synchronisation projection
    void nh_level(lexer*, ghostcell*, int, int, int);
    void nh_project(lexer*, ghostcell*, int, double);
    void nh_resid(int, vector<double>&);
    void nh_store_end(int);

    double mass(lexer*, fdm2D*, ghostcell*);
    void write_vtr(lexer*, sflow_amr_patch&, int);
    void write_vtr0(lexer*, fdm2D*);
    bool print_lagoon(lexer*, fdm2D*, ghostcell*);
    int cover0(int ii, int jj);                 // curvilinear: 0 a leaf cell, 1 under a patch, 2 in the ring of block 0
    int cover(reefamr_patch *q, int ii, int jj);
    void gauges(lexer*, fdm2D*, ghostcell*);
    void locate_gauges(lexer*);
    bool find_cell(lexer*, int, int, int, int, double, double, int&, int&);     // the cell of a point in a grid
    int locate_point(lexer*, double, double, int&, int&);                       // ... in the finest grid: -1 level 0, patch, -2
    void max_write(lexer*, ghostcell*, bool, bool);
    void max_store(lexer*, vector<lagoon_amr::grid>&, bool, bool);              // P 18
    bool max_point(lexer*, double, double, double*);
    void max_emax(lexer*, double&, double&, double&, double&);
    vector<int> gk_g, gk_i, gk_j;       // the grid and the cell of every gauge (locate_gauges)
    long gk_gen = -1;
    double dmass = 0.0;                 // the mass of the log from the devices (N 60: device_mass)
    bool dmass_set = false;
    ofstream gaugeout;

    double tol_eta;
    double tol_curv = 0.0;          // G 21: second difference of the surface
    double tol_bed = 0.0;           // G 61: the shoreline of the fine bed
    bool flagbreak = false;         // G 23 1: breaking cells (A 246 1/2)
    int shore;
    int nrelax = 0;                 // relaxation zones kept unrefined (ioflow::relax_boxes)

    // cached stage input arrays per grid (index id+1)
    vector<slice*> sWL,sUH,sVH,sWH;

    fdm2D *b0;
    sflow_HLL *phll0;
    sflow_momentum_RK3 *pmom0;
    patchBC_interface *pBC;
    sixdof *p6dof;
    ioflow *pflow_void;
    patchBC_interface *pBC_void = nullptr;
    ioflow *pflow_of(sflow_amr_patch*);     // the in- and outflow of a grid: its open faces (G 54) or none

    double m0, printtime_amr;
    double tm[10];
    // profile of a run (REEF3D_AMR_PROFILE=1 prints it with the timings, sflow_amr::profile_print):
    // tp [s]: 0 the stages of level 0, 1 the fills (fill_run), 2 the wall conditions after them, 3 cache_stage,
    //         4 the fill at the end of the step (part of tm[0]), 5 end of the step on the patches (rk_finish,
    //         depth_update), 6 their face velocities, 7 print (mass, gauges, files)
    // tlv [s]: the stages of the patches of a level
    // cu: cells times stages of a level: 0 the boxes of the patches (level 0: its cells), 1 the cells a patch
    //     computes (box and EXT cells), 2 its arrays with the ghost cells, 3 the filled cells copied from a
    //     grid of the level, 4 prolonged, 5 received from another rank
    static const int NPL = 8;
    double tp[8], tlv[NPL], cu[NPL][6], t_l0 = 0.0;
    long pstages = 0;
    vector<vector<long>> fkc;       // [l][kind]: fill entries of the level (profile_layout, after a regrid)
    void profile_layout();
    void profile_count();
    void profile_print(lexer*, ghostcell*);
    void stage_begin_run(lexer*, fdm2D*, ghostcell*, int);
    int printcount_amr;
    ofstream logout;
    const double eps;
    static const int NVMAX = 17;
    int NV;                         // values per filled cell: WL UH VH eta U V wet deep WH W (+ Boussinesq: UA VA MX MY), the parent water level, the parent surface, the shoreline offset
    int IPW;                        // index of the water level of the parent in the filled values (NV-3), NaN for a dry one and for copies
    int ISF;                        // index of the parent surface in the filled values (NV-2)
    int ISC;                        // index of the shoreline offset (sfc) of a cell filled from a grid of its level (NV-1)
    int bous;                       // Boussinesq (A 220 4): UH,VH hold V, u_a and M are filled as well
};

#endif
