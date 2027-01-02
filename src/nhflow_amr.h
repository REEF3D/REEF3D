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

#ifndef NHFLOW_AMR_H_
#define NHFLOW_AMR_H_

#include"reefamr.h"
#include"reefamr_xzlu.h"
#include"amr_grid_lookup.h"
#include"lexer.h"
#include"nhflow_momentum_func.h"
#include"nhflow_convection.h"
#include"nhflow_timestep.h"
#include"sediment_f.h"
#include"nhflow_breaking.h"
#include"breaking_crest3d.h"
#include<vector>
#include<fstream>
#include<unordered_map>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;
class nhflow_signal_speed;
class nhflow_reconstruct;
class nhflow_convection;
class nhflow_diffusion;
class nhflow_pressure;
class nhflow_fsf;
class nhflow_forcing;
class nhflow_force;
class nhflow_turbulence;
class nhflow_scalar_convection;
class vrans_nhflow;
class sixdof;
class sediment;
class sixdof_nhflow;
class solver;
class vec;
class matrix_diag;
class sixdof_obj;
class nhflow_momentum_SI;
class nhflow_longrun;
class reefmg2D;
class vec2D;
class ioflow;
class ioflow_amr_block;
class patchBC_interface;
class reefmg_core;
class solver;

using namespace std;

//  Patch-based mesh refinement for REEF3D::NHFLOW, the NHFLOW module of REEFAMR (reefamr.h:
//  hierarchy, patch lexers, fill and exchange plans, restriction map, flux matching registry).
//
//  Level 0 is the native NHFLOW grid.  A refined patch refines x and y by 2 per level, with the
//  same sigma layers, or with G 6 1 the sigma layers of its parent halved (nested: the coarse
//  nodes are nodes of the fine grid).  Each patch has its own lexer (horizontal geometry from the core, 3D flags
//  and the sigma arrays built here), its own fdm_nhf and its own instances of the NHFLOW classes
//  (momentum RK2/RK3, reconstruction, HLL/HLLC, free surface, pressure), so the kernels run
//  unchanged on every grid.
//
//  Time stepping: the level-0 momentum object hands the time step to this class (stage runner).
//  Per RK stage:
//   - the cells around the patches are filled with the stage input (coarse to fine): a patch of
//     the same level, or interpolated from the next coarser level (bicubic in x,y, layer by
//     layer; eta, U, V, W and P, then WL = eta + depth of the patch and UH = WL U ...; with
//     G 6 U, V, W linear in sigma within each coarse layer, minmod-limited slope, mean
//     preserving, and P at the midpoints between the coarse nodes linear)
//   - continuity and momentum part of the stage (phase_F, phase_M), finest patches first: the
//     flux hook of a patch records the face fluxes on its box faces (FEx/FEy, Fx/Fy of UH, VH,
//     WH, per sigma layer, and dfx/dfy), a coarse face next to a finer patch takes the mean of
//     its two fine faces (G 6: and of both fine layers) -> mass and momentum conserved across
//     the interfaces
//   - restriction of WL, eta, UH, VH, WH to the covered coarse cells (2x2 averages per layer,
//     G 6: 2x2x2)
//   - pressure projection on all grids together: the Poisson rows of every grid (nhflow_poisson,
//     assembled per grid), the unknowns are the leaf nodes; BiCGStab with a FAC preconditioner
//     (REEFMG V-cycle on level 0, patch-local reefmg_core), as the composite Laplace of FNPF AMR
//     (nhflow_amr_press.cpp)
//   - restriction of the corrected UH, VH, WH and P, relaxation zones and ghost cells
//   - one global time step from the finest grid (nhflow_timestep with the patch hook)
//  With G 7 1 (subcycling, nhflow_amr_sub.cpp) level l takes 2^l steps per level-0 step: level 0
//  steps alone with its own pressure, every finer level after it with fills interpolated in time,
//  flux registers, a pressure solve per level and stage, refluxing and a synchronisation projection
//  over the finer levels after each of its steps.  Floating bodies need the zone (G 12): the finest
//  level advances the body with its stages and loads, the coarser levels a predicted copy.
//
//  Floating bodies (6DOF_nhflow, X 10 1/2): the body is advanced on level 0, before the patches
//  take their forcing (G 7 1: by the finest level); every patch casts the hull on its own sigma
//  grid and adds the direct forcing of the rigid-body velocity (nhflow_amr_6dof); the loads are
//  integrated once, every hull triangle on the finest grid at its centroid (pressure, free
//  surface, shear).  G 12 refines around the wetted hull (margin G 12, rectangle aligned with x
//  and y; with G 13 L a oriented along the motion plus a wake wedge of length L and half angle
//  a, as SFLOW).  The hull triangles (X 185) are sized for the finest level, as on a uniform fine
//  grid, whatever puts the patch over the hull (zone, G 10 box, flags): horizontally, and with G 6 1
//  also vertically.  The zone follows the
//  body: a regrid every G 2 steps at the end of the step (G 2 0: static), the layout kept
//  while it covers the flagged tiles with at most 50 % excess, G 5 regrids of hysteresis.  A
//  fresh patch takes the state of the old patches of its level where they overlap; elsewhere it
//  is prolonged from its parent, conservatively (every 2x2 block keeps the water level and,
//  layer by layer, the momentum of its coarse cell).
//
//  Solution-adaptive refinement (as sflow_amr): a cell of level l flags level l+1 where its surface
//  jumps by more than G 20 to a neighbour or its second difference along x or y exceeds G 21;
//  G 3 buffer cells, regrid every G 2 steps with the machinery of the body zone (lazy layout,
//  G 5 hysteresis).  The hierarchy may be empty: the first patches appear with the first flags.
//  At t = 0 the patches take the initial water level boxes (F 72) on their own grid.
//
//  Fixed solids (A 581-590, direct forcing): every grid casts the solids on its own sigma grid and
//  forces them (the nhflow_forcing of the patch, nhflow_geometry::amr_ray_box), as level 0.  G 12
//  refines around them: the x-y extent of every solid grown by G 12 is a refinement box to the finest
//  level (solid_zone).  The forces (P 81, nhflow_force) are integrated on the finest grid: level 0
//  and every patch that reaches into a force box triangulate the surface of their solid field, every
//  piece is taken by the grid whose interior holds its centre and that no finer patch covers there
//  (force_leaf, solid_forces).  Not with subcycling (G 7 1), A 516 2/4 or the solids of the grid
//  file (A 580 1).
//
//  Scope of this version (checked in ini; otherwise the refinement is switched off with a message):
//  static refinement boxes, the body zone and the adaptive flags (G 1 levels, G 10 boxes, G 11 boxes
//  without refinement, G 4 tile width, G 3, G 20, G 21, G 12, G 13, G 2, G 5, G 6, G 7, G 22, G 23,
//  G 30, G 31, G 40), A 510 2/3, A 511 1/2, A 514 all, A 519 0/1, A 520 0/1/2, A 512 0/1/2, A 550 0/1
//  (with A 510 2/3; on a multi-block grid the blocks break as one grid), A 550 3/4/5 (one crest tracking over all grids), A 560 0/1/2/21/22 (turbulence on every grid, nhflow_amr_turb.cpp; not with
//  A 561, A 563; with G 7 1 every level steps its own with its time step), B 200 0, X 10 0/1/2 (X 60 1, X 16 0, A 516 0/1/3; X 15 8, the sharp
//  hull: on every grid, G 7 0/1, the zone around it (G 12, or implicit with G 10 boxes or flags),
//  A 520 1, one body), S 10 0/1 (bed load on every grid, nhflow_amr_sed.cpp; S 12 1 on multi-block grids without refinement, nhflow_amr_susp.cpp; S 51 0,
//  S 31 1/2, S 32 1/2), fixed solids A 581-590 (not with G 7 1 or A 516 2/4; not A 580 1), no
//  membranes (X 330), nets (X 320), DEM (E 10), particles (L 10), rods or FEM structures (Z 20,
//  Z 30).  Cartesian and curvilinear grids (G 50 2), 2D grids
//  (one cell in y) Cartesian only.  The multi-block grid (G 50 1 with DIVEMesh R 20 1,
//  nhflow_amr_block.cpp): the blocks 1.. are level-0 patches of the hierarchy, with or without
//  refinement (G 7 1: level 0 is the native grid with the blocks, sub_level0_blocks, without bodies),
//  not with X 10 > 2, or bodies with G 40 (nhflow_amr::blocks_check); the
//  hydrostatic semi-implicit free surface (A 510 12/13, nhflow_amr_si.cpp) on the multi-block grid
//  without refinement (A 510 12/13 with G 1 is refused by nhflow_momentum_SI::check).  Checkpoints
//  (P 48, I 45): nhflow_amr_ckpt.cpp.  Patches stay out of the relaxation zones (B 96), the in- and
//  outflow band and, without G 30 1 and checked at every regrid, 4 level-0 cells away from dry or
//  shallow cells (they are fully wet; level 0 keeps its wetting and drying).
//
//  Breaking (A 550 1, RK2): every grid detects breaking; the implicit diffusion with the breaking
//  viscosity (A 512 2) is one composite solve over the leaf cells of all grids (G 31 1, the
//  default: nhflow_amr_diff.cpp, a patch split in pieces gives the same result as the whole
//  patch), or with G 31 0 every grid solves its own (a bicgstab_ijk per patch, its global sums
//  local to the patch inside pscope).  With G 31 1 the viscous flux across a coarse-fine interface is
//  matched (the coarse face takes the sum of the fine faces, nhflow_amr_diff.cpp df_fix; single-block
//  grids), with G 31 0 and with G 7 1 (every grid its own) not.  G 23 1 flags the cells with breaking viscosity for the adaptive mode.
//  A 550 3, 4, 5: every grid makes its eddy viscosity from its own deta/dt, the breaking events go on across the edges of
//  the patches and into new patches (kennedy_patches); A 550 4, 5 with one crest tracking over all grids (crest_patches).
//
//  Wetting and drying in the patches (G 30 1): the patches may cover dry and shallow cells, the
//  NHFLOW wetting and drying (A 540) runs on every grid.  The coupling: the cells around a patch
//  take the flags of their source cell (a fine face on the patch box carries mass only where the
//  coarse face can) and are interpolated from wet source cells only (pressure: wet and deep), a
//  dry source cell gives a dry cell on the fine bed; a fresh patch is well balanced at the
//  shoreline (a 2x2 block with a dry child keeps the surface of its wet parent, without the
//  conservative shift; dry children have no momentum) and takes its flags from its water level
//  (or from the old patch); a covered coarse cell is wet if all its children are, deep follows the rule of
//  nhflow_fsf_f::wetdry; the restriction of the pressure uses the wet and deep children.

struct nhflow_amr_patch : public reefamr_patch
{
    static long count() { static long n = 0; return ++n; }
    const long uid = count();           // the number of the patch in the run (nhflow_device_mb: the patches a regrid keeps)
    fdm_nhf *d = nullptr;
    nhflow_momentum_func *pmom = nullptr;
    nhflow_signal_speed *pss = nullptr;
    nhflow_reconstruct *precon = nullptr;
    nhflow_convection *pconv = nullptr;
    nhflow_diffusion *pdiff = nullptr;
    solver *psolv = nullptr;
    nhflow_pressure *ppress = nullptr;
    nhflow_fsf *pfsf = nullptr;
    nhflow_forcing *pdf = nullptr;
    nhflow_turbulence *pturb = nullptr;
    // A 560: the turbulence of the grid, its scalar convection, diffusion and solver (nhflow_amr_turb.cpp)
    nhflow_scalar_convection *ptconv = nullptr;
    nhflow_diffusion *ptdiff = nullptr;
    solver *ptsolv = nullptr;
    vrans_nhflow *pvrans = nullptr;
    sixdof *p6dof = nullptr;
    sediment *psed = nullptr;
    sediment_f *sed = nullptr;      // S 10: the sediment transport of the grid (nhflow_amr_sed.cpp)
    vector<double> sedrec[4];       // S 10: Exner face fluxes on the box faces, per side (as rec)
    ioflow *pflow = nullptr;
    ioflow_amr_block *pio = nullptr;    // multi-block: in- and outflow of a block 1.. through its open faces (G 54)
    patchBC_interface *pBC = nullptr;
    nhflow_stage_obj S;
    vector<nhflow_force*> forces;   // fixed solids: the force objects of the boxes (P 81) the patch reaches into
    vector<int> wfix;               // G 30: flags of the filled cells, kept through wetdry (lexer::wetfix)
    vector<double> vbfill;          // A 550: breaking viscosity of the source of the filled cells (lexer::amrvb)

    // box faces recorded by the flux hook: rec[ipol][side][r*knoz+k], r fine face index along the
    // side, k layer of the patch; side 0 low x, 1 high x, 2 low y, 3 high y; ipol 0: dfx/dfy (r
    // only)
    vector<double> rec[5][4];

    // composite pressure
    vector<double*> kv;             // Krylov vectors, F layout
    vector<int> row;                // FIJK -> matrix row of the patch assembly, -1 none
    reefmg_core *mg = nullptr;      // patch-local multigrid of the preconditioner
    reefamr_xzlu xz;                // a 2D grid: the exact patch-local solve instead of the V-cycle
    long xzkey[3] = {-1,-1,-1};     // its factorisation: layout, level window, step (xz_keep)
    vector<char> xzact;             // the active rows it was made with
    vector<int> fill1;              // the entries of fill next to the patch (the reach of the pressure rows)
    vector<int> fill2;              // the entries of fill within two columns of the patch (the stencils of the prolongation into the next finer level)
    // the overlap of the patch multigrid (pr_overlap): columns across the sides x-, x+, y-, y+ where
    // a patch of the level is next to it; mo: those of the multigrid as built; kc7: the matrix rows
    // of the patch (p n s w e t b), filled into the columns around it from the patches there
    int ov[4] = {0,0,0,0};
    int mo[4] = {-1,-1,-1,-1};
    vector<double*> kc7;
    double *ptgt = nullptr;         // unknowns of the current solve (P or PCORR)

    // composite implicit diffusion (G 31 1): Krylov vectors, cell layout
    vector<vector<double>> dkv;

    // G 7 1: fine face fluxes summed over the steps of the patch within one step of its parent
    // (dt * RK weight), freg[ipol][side][r*knoz+k], ipol 1-4
    vector<double> freg[5][4];
    // G 7 1 with the non-hydrostatic pressure: the pressure on the box faces summed in the same way,
    // preg[side][r*knoz+k], the mean of the first cell and of the cell around the box (A 520 2: with its
    // correction, the parent pressure the solve held there)
    vector<double> preg[4];
};

class reefckpt;

class nhflow_amr : public reefamr, public amr_column_lookup, public nhflow_stage_runner, public nhflow_flux_hook, public nhflow_timestep_hook, public sediment_grids, public nhflow_crest_patches
{
    friend class nhflow_device_mb;     // the multi-block grid on a device (N 60): the grids, their fills
public:
    // checkpoints (P 48, I 45; nhflow_amr_ckpt.cpp): the arrays of nhflow_ckpt_fields and of the
    // turbulence model per patch (reefamr_ckpt.cpp)
    void ckpt_write(reefckpt&);
    bool ckpt_read(reefckpt&, std::string&);
    void flush_outputs() { gaugeout.flush(); logout.flush(); }   // a rebalance stop (G 46)
    // the output on the finest grid (amr_grid_lookup.h): the finest patch of this rank at (x,y)
    amr_rim block_rim() const override { return native_rim(); }
    int finest_column(double x, double y, lexer *&q, void *&f) const override
    {
        int id;
        const int L = finest_point(x,y,id);
        if(L>0)
        {
            q = P[id]->pp;
            f = static_cast<nhflow_amr_patch*>(P[id])->d;
        }
        return L;
    }

    // the forces on the fixed solids (P 81) on the finest grid (amr_grid_lookup.h)
    bool force_leaf(const void*, double, double) const override;
    void solid_forces(int, double*) const override;

    nhflow_amr(lexer*, fdm_nhf*, ghostcell*, nhflow_momentum*, nhflow_convection*, nhflow_timestep*, sixdof*);
    virtual ~nhflow_amr();

    void ini(lexer*, fdm_nhf*, ghostcell*);
    // the keys the refinement runs with: 1 on, 0 off, -1 off for the sharp hull (X 15 8)
    int keys_ok(lexer*);
    // S 10: sediment transport on all grids (nhflow_amr_sed.cpp): the level-0 sediment_f hands its step over
    void sed_attach(sediment*);
    // A 560: the turbulence of level 0 (the fields of the ring and of the covered cells)
    void turb_attach(nhflow_turbulence*);
    void sediment_step_nhflow(lexer*, fdm_nhf*, ghostcell*, ioflow*, sediment_f*) override;
    bool susp_step_nhflow(lexer*, fdm_nhf*, ghostcell*, ioflow*, solver*, sediment_f*) override;
    void print(lexer*, fdm_nhf*, ghostcell*);
    bool active() const { return (maxlev>0 && patches_total>0) || nblk>0; }

    // the time step of all grids (nhflow_momentum_RK2/RK3::start)
    void step(lexer*, fdm_nhf*, ghostcell*, nhflow_momentum_func*, nhflow_stage_obj&) override;

    // hydrostatic semi-implicit free surface on the multi-block grid (A 510 12/13, nhflow_amr_si.cpp): the
    // parts of the step of every block (nhflow_momentum_SI), the cells around the blocks filled in
    // between, one eta system over the cells of all blocks (BiCGStab, one REEFMG2D V-cycle per grid as preconditioner)
    void si_step(lexer*, fdm_nhf*, ghostcell*, nhflow_momentum_func*, nhflow_stage_obj&);


    // face fluxes of grid id (0: level 0, n: patch n-1) before the divergence
    void flux_hook(lexer*, fdm_nhf*, int, int, double*, double*) override;

    // time step: patch maxima and cell sizes
    double dt_local_max(int) override;
    void dt_cell_size(int, double&, double&) override;
    void dt_si_cmin(double, double&, double&) override;

    // REEF3D::SEASTATE remote waves (A 750 2) on a multi-block grid: the grids of the blocks 1.. on this rank (their
    // lexer and fdm; seastate_nhflow::attach gives each its own wave fields)
    void wave_grids(std::vector<std::pair<lexer*,fdm_nhf*>>&);

    // long-run statistics (P 160): the blocks 1.. of a multi-block grid as grids of nhflow_longrun
    void longrun_grids(nhflow_longrun*);
    // their sums in the checkpoints (P 48, I 45), with the patches under the tag "nhflow_longrun"
    void longrun_ckpt_write(reefckpt&, nhflow_longrun*);
    bool longrun_ckpt_read(reefckpt&, nhflow_longrun*, std::string&);

    // vector space of the composite pressure solve (nhflow_amr_press.cpp, reefamr_bicgstab)
    void pr_apply(int, int, bool d1=false);
    void pr_prec(int, int);
    double pr_dot(int, int);
    void pr_start();
    void pr_p(double, double);
    void pr_s(double);
    void pr_x(double, double);
    void pr_restart();

    // vector space of the composite implicit diffusion (nhflow_amr_diff.cpp, reefamr_bicgstab)
    void df_apply(int, int);
    void df_prec(int, int);
    double df_dot(int, int);
    void df_start();
    void df_p(double, double);
    void df_s(double);
    void df_x(double, double);
    void df_restart();

    // the matrix of a grid as nhflow_idiff assembles it (capture solver of phase_D)
    void df_capture(double*, vec&, matrix_diag&, int);

protected:
    // REEFAMR hooks
    reefamr_patch* patch_new() override;
    void patch_objects(reefamr_patch*, ghostcell*) override;
    void patch_delete(reefamr_patch*) override;
    void tag(int, vector<unsigned char>&) override;
    void regrid_prepare(ghostcell*) override;
    void regrid_change(ghostcell*) override;
    void regrid_ids() override;
    void regrid_static(ghostcell*) override;
    void regrid_state(ghostcell*, vector<reefamr_patch*>&) override;
    void regrid_finish(ghostcell*, int) override;
    void zone_bodies(vector<sixdof_obj*>&) override;
    bool cell_unfit(int, int) override;
    bool cell_unfit_patch(reefamr_patch*, int, int) override;

private:
    // a patch kernel runs: ghostcell exchange off and the fdm of the ghostcell on the patch (the
    // V-type wall conditions of ghostcell read eta, dfx, UH, U ... of the fdm it holds)
    struct pscope
    {
        ghostcell *g;
        fdm_nhf *dl0;
        bool old, oldlocal;
        pscope(ghostcell*, fdm_nhf*, fdm_nhf*);
        ~pscope();
    };

    nhflow_amr_patch* NP(int n) { return static_cast<nhflow_amr_patch*>(P[n]); }
    static nhflow_amr_patch* NP(reefamr_patch *c) { return static_cast<nhflow_amr_patch*>(c); }

    fdm_nhf* gfd(int g) { return (g<0) ? d0 : NP(g)->d; }
    nhflow_momentum_func* gmom(int g) { return (g<0) ? mom0 : NP(g)->pmom; }
    int fidx(lexer *q, int ii, int jj, int kk) const    // FIJK of lexer q
    { return (ii-q->imin)*q->jmax*q->kmaxF + (jj-q->jmin)*q->kmaxF + kk - q->kmin; }
    int cidx(lexer *q, int ii, int jj, int kk) const    // IJK of lexer q
    { return (ii-q->imin)*q->jmax*q->kmax + (jj-q->jmin)*q->kmax + kk - q->kmin; }

    // patch lexer: 3D flags, boundary list, sigma arrays
    void build_lexer3D(nhflow_amr_patch&);
    void open_lists(nhflow_amr_patch&, bool, bool, bool=false, bool=false);     // G 54: the 3D in- and outflow cells of the open faces of a block
    void free_lexer3D(nhflow_amr_patch&);

    // interpolation from the coarser grid g: cell (ic,jc), quadrant (ox,oy); the last argument
    // (G 30) selects the coarse cells the stencil may use: 0 fluid, 1 wet (surface, velocities),
    // 2 wet and deep (pressure)
    void pweights(lexer*, int, int, int, int, double*, int=0);
    double pqw(slice&, lexer*, int, int, const double*);
    double pq3w(const double*, lexer*, int, int, int, bool, const double*);
    double plin(slice&, lexer*, int, int, int, int);
    void pcol(int, int, int, int, int, const double*, int, double*, int=0);
    void vcell(lexer*, const double*, int, int, double*);

    // vertical refinement (G 6): the sigma layers doubled on every level (vr 2), nested
    int vr = 1;
    int klev(int l) const { return p0->knoz*((vr==2) ? (1<<l) : 1); }

    // stage input arrays of grid g at stage s (s<0: end of the step)
    struct stg { slice *WL; double *UH,*VH,*WH; };
    stg stage_in(int g, int s);
    stg stage_out(int g, int s);

    // fill, restriction
    void fill_stage(ghostcell*, int, int);
    void fill_corners0(int);
    // the end of the step: the cells around the patches that a patch of the same level fills take its
    // end-of-step eta, U, V, W, P (the outputs on the finest grid read them, fills_current)
    void fill_out(ghostcell*);
    bool fills_current() const override { return nblk==0; }
    void fill_bed(ghostcell*, int);
    void bc_patch(ghostcell*, nhflow_amr_patch&, int);
    void restrict_surface(int);
    void restrict_momentum(int, bool);
    void halo0(ghostcell*, int);
    void sib_covered(int);
    void exchange_fluxes(int);
    vector<vector<double>> rval;    // [target grid id+1][rmatch index * NF]: fine face values from other ranks
    vector<vector<double>> xrval;           // as rval for the faces of reefamr_param::ring (xrmatch)
    int NF = 0;                     // values per face entry: 4 variables x layers + dfx
    void prolong_patch(ghostcell*, int);         // fresh patches of level l
    void ini_boxes(int);
    template<class SEL> void fill_col(int, int, SEL);
    template<class SEL> void restrict_col(SEL);
    template<class SEL> void sib_col(int, int, SEL);
    void rcol_block(reefamr_patch*, int, const double*, int, double*);
    int pord = 4;                   // prolongation: 3 biquadratic, 4 bicubic

    // composite pressure (nhflow_amr_press.cpp)
    void press_solve(lexer*, ghostcell*, int);
    double* pvec(int, int);         // grid, vector (-1: the unknowns of the solve)
    void pr_core(lexer*, ghostcell*);
    void pr_prepare(ghostcell*);
    void pr_sync(int, bool d1=false);   // d1: the columns next to the patches only (the operator)
    void pr_rows();
    int pr_layout = -1;
    struct pgrid
    {
        vector<int> lq, lr;         // leaf unknowns: F index, matrix row (without the fixed rows)
        vector<int> cq;             // covered unknowns: F index
        vector<int> aq, ar;         // all leaf rows
        vector<int> aw;             // their column (slice index), for the wet flag
        vector<int> fq;             // identity rows of wet columns (shallow): P = 0 after the solve
    };
    vector<pgrid> pg;               // [g+1]
    vector<double*> kv0;            // level-0 Krylov vectors
    reefmg_core *mg0 = nullptr;     // level-0 multigrid of the preconditioner
    reefamr_xzlu xz0;               // a 2D grid: the exact level-0 solve instead of the V-cycle
    bool xz0on = false;
    long xz0key[3] = {-1,-1,-1};    // the level-0 factorisation: layout, level window, step (xz_keep)
    vector<char> xz0act;            // the active rows it was made with
    // a 2D grid: the factorisation of a grid made at the first pressure solve of the step is kept for
    // its other solves while the layout, the level window and the active rows are unchanged
    bool xz_keep(const long *key, const vector<char> &act0, const sc_level &L, int wkey) const;
    long xz_kept = 0, xz_made = 0;  // factorisations kept, made (log)
    vector<int> rowmap0;            // level 0: FIJK -> matrix row
    double *ptgt0 = nullptr;
    long pr_it_total = 0, pr_solves = 0;
    int pr_it_last = 0;
    double pr_res_last = 0.0;
    // BiCGStab restarts after a stagnation, solves stopped after a second stagnation below STAGTOL N 44,
    // solves that reached N 46 (reefamr_krylov.h)
    int pr_restarts = 0, pr_stalls = 0, pr_capped = 0;
    int layout_id = 0;

    // stencils and index lists of the composite solve, rebuilt in pr_prepare: they depend on the
    // layout and on the flags, wet and deep, which do not change during a solve.  The same
    // arithmetic in the same order as pcol and restrict_col.
    struct pstencil { int nw; int off[25]; double w[25]; };     // pcol: source offsets, weights
    void pst_make(int, int, int, int, int, pstencil&);
    void pst_col(const pstencil&, const double*, int, int, double*) const;
    struct prblock { int mode, src; bool inner; double wa[4]; };                // restriction of a 2x2 block
    vector<vector<prblock>> pr_rbk;         // [patch id][block]
    vector<vector<pstencil>> pr_pik;        // [l][4 key + child]: interior prolongation from the parent
    vector<vector<char>> pr_pik_ok;         // made
    std::unordered_map<const reefamr_fill*, pstencil> pr_fs;    // fills from the coarser grid
    vector<long> pr_l0a, pr_l0z;            // level 0: active MG index, F index; inactive F index
    vector<int> pr_l0f;
    struct pact { long lq; int qq, rw; };
    vector<vector<pact>> pr_pa;             // [patch id]: active unknowns of the patch MG
    vector<vector<pact>> pr_po;             // [patch id]: active overlap cells of the patch MG (qq in the patch arrays)
    bool pr_ovl = false;                    // some patch of some rank has overlap columns
    void pr_overlap();                      // the overlap columns of the patches (layout)
    void pr_kc7_fill();                     // the rows of the patches into the columns around them (siblings)
    template<class SEL> void pr_fill_sib(int, int, int, SEL);   // a fill from the patches of the level only
    bool pr_sib(const reefamr_patch*, int, int);                 // column (di,dj) of the patch lies in a patch of its level
    void pr_stencils();
    template<class SEL> void pr_restrict(SEL sel, bool sib=false);
    template<class SEL> void pr_fill(int, int, SEL, bool d1=false);
    template<class SEL> void pr_fill0(SEL);  // multi-block: the columns around the blocks and the ring
    int npass0 = 2;                          // multi-block: passes of the block-local V-cycles (G 51)
    // multi-block: coarse space across the blocks (G 53 w): aggregates of w x w columns of every
    // level-0 grid, the coarse operator summed from the rows, factorized on every rank; the
    // preconditioner corrects with it before the block-local V-cycles
    struct cs_impl;
    cs_impl *cs = nullptr;
    int csw = 0;
    int cs_n = 0;
    void cs_build(ghostcell*);
    void cs_correct(int, int);
    void cs_free();
    void pr_prolong(int, int);               // level, vector

    // composite implicit diffusion (G 31 1 with A 512 2, nhflow_amr_diff.cpp): phase_D of every
    // grid assembles the rows of one component (a capture solver records them), one BiCGStab
    // over the leaf cells of all grids, then phase_M with a diffusion object that keeps the result
    bool cdiff = false;
    void diff_solve(lexer*, ghostcell*, int);

    // breaking with G 31 1 (A 550 1): the patches run the detection, the flags and the viscosity
    // of nhflow_breaking as three parts after phase_F of all grids; between them the cells around
    // a patch that come from a sibling patch take its detection and flags of this stage (a patch
    // split in pieces breaks as the whole patch)
    bool brk_split = false;
    bool brk_sub = false;           // G 7 1: the same, level by level
    void breaking_patches(ghostcell*, int lb=0);
    void brk_exchange(int, int);

    // breaking with the eddy viscosity of Kennedy et al. (A 550 3, 4, 5) on the patches: the parts
    // of nhflow_breaking level by level after the continuity of all grids (nhflow_amr_diff.cpp); the cells around the patches take the events and, pass by pass of the band, the viscosity of the cells they stand for.  A 550 4, 5: one
    // crest tracking over all grids, run by level 0 (crest_patches), its seed and deep-water breakers painted on
    // every patch; with G 7 1 at every step of the level with the fronts moved on to its time
    bool brk_ken = false;
    void crest_track(lexer*, fdm_nhf*, ghostcell*, nhflow_stage_obj&);
    void kennedy_patches(ghostcell*, int l, double th);
    void ken_exchange(int l, int what, int qn, double th);
    void kennedy_restrict(int l);   // the events of the covered cells of level l-1 from the patches of level l
    void kennedy_regrid(int l, vector<reefamr_patch*>&);    // the events of the fresh patches
    bool crest_patches(lexer*, ghostcell*, std::vector<bc3_grid>&, std::vector<fdm_nhf*>&,
                       std::vector<nhflow_breaking*>&, bool&) override;
    void crest_mask();              // the covered cells and the cells around the patches (bc3_grid::cov)
    bc3_grid crest_grid(int);       // the grid of a patch without its fields
    vector<vector<char>> cmask;     // per grid id+1
    int cmask_layout = -1;
    nhflow_breaking* brk_obj(int g);

    // breaking on a multi-block grid (A 550 1): block 0 and the blocks 1.. run the three parts after
    // phase_F of level 0 as well; between them the ring of block 0 and the cells around the blocks take
    // the detection, the flags and the viscosity of the cells they stand for, so that the blocks break as
    // one grid (nhflow_amr_diff.cpp)
    bool brk0 = false;
    void breaking_level0(ghostcell*, int);
    void kennedy_level0(ghostcell*);    // A 550 3 on block 0 and the blocks
    void ken_exchange0(ghostcell*, int);
    void brk_exchange0(ghostcell*, int);
    void df_free();
    void df_core(lexer*);
    void df_sync(int);
    solver* df_capsolver();
    int df_lev = -1;                // G 7 1: the system of the patches of this level alone (diff_level), -1: all grids
    bool cdiff_sub = false;         // ... on
    bool diff_level(lexer*, ghostcell*, int l, int s);
    bool df_l0 = false;             // the system of level 0 alone (the turbulence of the blocks, turb_composite0)
    bool own0(int g, int ii, int jj);       // a column of the blocks that grid g (-1: the native grid) holds itself
    void df_grids0();               // the system of level 0 and the blocks: vectors, cell lists
    double* dvec(int, int);         // grid, vector (-1: the unknowns of the solve)
    struct dgrid
    {
        double *x = nullptr;        // UHDIFF, VHDIFF or WHDIFF of the grid
        vec *rhs = nullptr;
        matrix_diag *M = nullptr;
        int var = 0;
        vector<int> lq, lr;         // leaf cells: IJK, matrix row
        vector<int> aq;             // all computed cells (LOOP): IJK
        vector<int> row;            // IJK -> matrix row (the index in aq), -1 none
        slice *wl = nullptr;        // momenta: the level of the stage input; nullptr: a scalar, or a curvilinear grid
        fdm_nhf *fd = nullptr;      // ... the fields (breaking viscosity) and the component 0 u, 1 v, 2 w
        int comp = 0;
    };
    // the value of cell q (i,j,k) as it stands in the flux of its face to the cell o (io,jo) with the coefficient cf of o:
    // the stresses of a momentum Q = h q are those of q, those of the breaking viscosity of Q (nhflow_idiff_cons.h)
    static double df_ratio(lexer *pp, const dgrid &D, double cf, int q, int o, int i, int j, int k, int io, int jo);
    // the viscous flux across the coarse-fine interfaces (df_fix): the coarse face of a leaf cell next to a
    // finer patch takes the sum of the fine faces, so that the diffusion conserves momentum there
    void df_fix(int kx, int ky, double sg);
    double df_fine(int id, int side, int r, int K, int k, int kx);    // the fine faces of coarse layer k: sum V T
    vector<vector<double>> dfr;     // [grid id+1][rmatch index * K]: the fine sums from other ranks
    std::unordered_map<const reefamr_patch*,int> dfid;  // patch -> id
    vector<dgrid> dg;               // [g+1]
    int dcur = -1;                  // grid whose phase_D runs
    vector<vector<double>> dkv0;    // level-0 vectors
    struct dstencil { int nw; int off[25]; double w[25]; };     // fills from the coarser grid
    std::unordered_map<const reefamr_fill*, dstencil> df_fs;
    int df_stage = 0;
    solver *dcap = nullptr;         // capture solver
    nhflow_diffusion *dkeep = nullptr;  // diffusion object of phase_M: keeps UHDIFF ...
    long df_it_total = 0, df_solves = 0;
    int df_it_last = 0;
    int df_restarts = 0, df_stalls = 0, df_capped = 0;     // as pr_restarts ... (residual N 43)
    double tdiff = 0.0;

    // wetting and drying in the patches (G 30 1): wet-aware interpolation, the flags of fresh
    // patches and of the covered coarse cells
    bool shore = false;
    int nshore = 0;
    bool flagbreak = false;         // breaking flag (G 23): cells with breaking viscosity                 // shoreline flag (G 22): cells within nshore cells of the other wet state
    bool wet_at(lexer*, int, int, int);
    // level 0 behind the corners of the rank box, with sides also beside it (reefamr::corners0): slices, columns of K cells
    // and of K+1 nodes
    void rim_cols(const vector<slice*>&, const vector<double*>&, const vector<double*>&, int tag, bool sides=false);
    void dry_cell(lexer*, fdm_nhf*, slice&, double*, double*, double*, int, int);
    void patch_flags(nhflow_amr_patch&);
    void restrict_flags(ghostcell*, int);
    void deep_rule(lexer*, fdm_nhf*, slice&);
    void sync_wet(ghostcell*, int, int);

    // solution-adaptive flags (G 20 surface jump, G 21 second difference) and the regrid of a
    // step
    double tol_eta = 0.0, tol_curv = 0.0;
    bool adaptive = false;
    void regrid_step(lexer*, ghostcell*);

    // floating bodies (X 10 1/2): the level-0 bodies, the finest grid at (x,y) (local grid id, -1:
    // level 0), the hull on a patch, the loads from the finest grids
    sixdof_nhflow *b6 = nullptr;
    int finest_at(double, double);
    void body_patch(ghostcell*, nhflow_amr_patch&);
    void body_loads(lexer*, ghostcell*);

    // fixed solids (A 581-590): the refinement boxes around them (G 12), the solids on the sigma
    // grid of a fresh patch, the force objects of a patch
    bool solids = false;
    void solid_zone(lexer*, ghostcell*);
    void solid_patch(ghostcell*, nhflow_amr_patch&);
    void force_objects(nhflow_amr_patch*);

    // G 7 1: subcycling (nhflow_amr_sub.cpp)
    int sub = 0;                    // 1: subcycled
    bool hb = false;                // the hull as a sharp thin body (X 15 8) on every grid
    void hull_cover(lexer*, ghostcell*);    // X 15 8: the hull and its band on the finest level, else stop
    int hstage = 0;                 // RK stage of the grids running (flux register weights)
    int wlo = 0, whi = -1;          // level window of the restriction and of the composite solve (whi<0: maxlev)
    int wtop() const { return whi<0 ? maxlev : whi; }
    bool pr_edge = false;           // composite solve with its lowest level > 0: the parent columns are fixed
    bool pr_dir = false;            // pr_fill of a Krylov vector (the fixed parent columns are 0)
    double zr_user = 0.0;           // G 12 as given (G 7 1 with bodies widens the zone margin)
    double hb_zr = 0.0;             // X 15 8 with G 7 1: the margin for the added-mass flow around the hull
    int pr_wkey = -1;               // window of the current row lists
    struct tcol                     // parent columns read by the fills of the next level, their start-of-step values
    {
        vector<int> ci, cj;
        vector<double> old, live;
        int layout = -1;
    };
    vector<tcol> tc;                // [g+1]
    int tc_nv(int g);
    void tc_build(int);
    void tc_pack(int, int, double*);
    void tc_unpack(int, int, const double*);
    void sub_snapshot(int);
    void sub_swap_in(int, double);
    void sub_swap_out(int);
    void sub_fill(ghostcell*, int, int, double);
    vector<vector<double>> cregL, cregR, rflux;   // [id+1]: coarse face fluxes summed over the step (4 K per entry), received fine sums
    vector<vector<double>> pregL, pregR, rpres;   // [id+1]: the pressure on those faces from the coarse side (K per entry), received fine sums
    void sub_preg(int l, int s);    // the pressure on the coarse-fine faces after the pressure of stage s of level l
    vector<double> dtlev;           // step of each level in the current level-0 step
    void sub_creg_reset(int);
    void sub_dfx();
    void sub_step(lexer*, fdm_nhf*, ghostcell*, nhflow_momentum_func*, nhflow_stage_obj&);
    void sub_level0_blocks(lexer*, fdm_nhf*, ghostcell*, nhflow_momentum_func*, nhflow_stage_obj&);
    vector<int> level_grids(int) const;     // level 0: the native grid (-1) and the blocks 1..; else lev[l]
    void sub_level(lexer*, ghostcell*, int, int, double, double);
    void sub_sync(lexer*, ghostcell*, int);
    void sub_reflux(int);
    void sub_press_level(lexer*, ghostcell*, int, int, int);
    void sub_project(lexer*, ghostcell*, int);
    int bfin = 0;                   // finest steps of the level-0 step done (the bodies)
    void sub_body_stage(lexer*, ghostcell*, int, int, double, double);
    void sub_body_end(lexer*, ghostcell*);
    void sub_body_mask(lexer*, fdm_nhf*);
    long sub_lv_it = 0, sub_lv_n = 0, sub_sy_it = 0, sub_sy_n = 0;   // level and synchronisation solves: iterations, count
    double tsync = 0.0;
    double rkw(int) const;          // weight of stage s in the step
    double rkc(int) const;          // time of the input of stage s in the step
    double rko(int) const;          // time of the output of stage s in the step

    // multi-block level 0 (G 50 1 with DIVEMesh R 20 1, nhflow_amr_block.cpp): blocks 1.. are level-0
    // patches (lev[0]), block 0 the native grid with its ring; before every stage the cells around the
    // blocks and the ring take the stage input of the cells they stand for
    void blocks_check(lexer*);
    void blocks_ini(lexer*, ghostcell*);
    void fill_level0(ghostcell*, int);
    void fill_bed0(ghostcell*);
    void blocks_sigma(ghostcell*);
    void ring_halo(ghostcell*, int);
    void blocks_phase(ghostcell*, int, int);
    void dump_grids(lexer*);

    // turbulence (A 560 1/21 k-epsilon, 2/22 k-omega) on every grid (nhflow_amr_turb.cpp): every grid steps its own
    // k and epsilon/omega with the cells around it from its neighbours or from its parent, the covered cells take
    // the mean of their children
    int turb = 0;
    nhflow_turbulence *tb0 = nullptr;
    long tturb_n = 0;
    double tturb = 0.0;
    struct tfields { double *k = nullptr, *e = nullptr, *kn = nullptr, *en = nullptr; };
    static tfields tget(nhflow_turbulence*);
    double* tfield(int, int);       // grid, field (0 k, 1 epsilon/omega, 2 EV, 3 EV0, 4 d->KIN)
    void turb_objects(nhflow_amr_patch&, ghostcell*);
    void turb_free(nhflow_amr_patch&);
    void turb_run(ghostcell*, nhflow_amr_patch&);
    void turb_fill0(ghostcell*);
    void turb_fill(ghostcell*, int);
    void turb_restrict();
    void turb_bc(ghostcell*, int);  // wall ghost cells of the fields of grid g (-1 level 0)
    void turb_save(ghostcell*, nhflow_amr_patch&);
    void turb_blocks_ini(ghostcell*);
    void turb_regrid(ghostcell*, int, vector<reefamr_patch*>&);
    void turb_step(lexer*, ghostcell*);
    void turb_level(ghostcell*, int);     // G 7 1: the turbulence step of the level-l patches (their own step)
    void turb_sync(ghostcell*, int);      // G 7 1: the levels above l restricted into level l
    // the turbulence of level 0 and the blocks as one grid, from the step of level 0 (nhflow_turbulence::defer)
    bool turb_composite0(lexer*, fdm_nhf*, ghostcell*, nhflow_scalar_convection*, nhflow_diffusion*, solver*, ioflow*, vrans_nhflow*);
    int turb_c0count = -1;          // the step of the last composite turbulence of level 0
    void potential(lexer*, ghostcell*);     // I 11: potential flow initialisation over the blocks
    bool ring0(int ii, int jj) const { return nblk>0 && nring[(ii-p0->imin)*p0->jmax + (jj-p0->jmin)]==1; }

    // output
    // which cells another grid shows (the leaf cells of mass() are 0): 1 a finer patch covers the cell,
    // 2 the ring of block 0 (the blocks 1.. have its cells); of level 0 and of a patch
    int cover0(int ii, int jj);
    int cover(reefamr_patch *q, int ii, int jj);
    void write_vtr(lexer*, nhflow_amr_patch&, int);
    void write_vtr0(lexer*, fdm_nhf*);
    bool print_lagoon(lexer*, fdm_nhf*, ghostcell*);
    void gauges(lexer*, fdm_nhf*, ghostcell*);
    double mass(lexer*, fdm_nhf*, ghostcell*);
    ofstream gaugeout, logout;
    // P 51: the cell of every gauge in every grid (native, then P; -1 none), searched again for a new layout only
    vector<int> gauge_i, gauge_j;
    vector<lexer*> gauge_key;
    int gauge_layout=-1;

    fdm_nhf *d0;
    nhflow_momentum_func *mom0;
    nhflow_stage_obj *S0p = nullptr;

    // A 510 12/13 (nhflow_amr_si.cpp): the semi-implicit step of all grids (the native grid, the blocks 1.., the patches
    // of the levels), the eta system of all of them (reefamr_si.cpp)
    nhflow_momentum_SI* gsi(int);
    template<class F> void si_each(ghostcell*, F);          // the level-0 grids (native grid, blocks)
    template<class F> void si_level(ghostcell*, int, F);    // the patches of a level
    template<class F> void si_all(ghostcell*, F);           // all grids: level 0, then the levels
    template<class A> void si_fill3(ghostcell*, int, int, A);
    void si_fillF(ghostcell*);
    void si_fill_acc(ghostcell*);
    void si_fill2(ghostcell*, int, const std::function<slice&(int)>&);     // a slice around the grids, 0 beside a coarser grid
    int si_ho_uniform(ghostcell*);        // ho_uni
    void si_ho_begin(ghostcell*);         // the cells of the fourth-order stencils of all grids
    int ho_uni = -1;                      // bits: 1 uniform spacing in x, 2 in y on all level-0 grids (si_ho_begin: once)
    void si_tracer(lexer*, ghostcell*, int phase=0);   // tracers (A 600) of all blocks (phase: nhflow_tracer_SI::prepare)
    std::vector<double> sitr_dist;
    std::vector<int> sitr_cell, sitr_grid;
    bool sitr_mask = false;
    void si_solve(lexer*, ghostcell*);
    // the groups of dry columns of the level-0 grids whose open faces lead only to each other (nh_islands over the blocks);
    // pw: per grid (the native grid, then the blocks of this rank) and slice cell 0 dry, 1 wet; 2 for the cells of a group
public:
    int si_islands(std::vector<std::vector<char>> &pw, const std::function<bool(int ig, int dir, long q)> &open);
private:
    // the adaptive refinement with A 520 > 0: the state of the semi-implicit step across a regrid (the face discharges, the
    // transport, phi and the levels of the step before)
    void si_regrid_cover(ghostcell*);               // the covered faces of the coarser grids from the patches
    void si_regrid_state(ghostcell*, int l, vector<reefamr_patch*>&);      // the new patches of level l
    bool si_regrids();
    int si_acc(int, double**);                      // the acceleration of the step before (second-order time levels)
    bool si_regrids_acc();
    void si_regrid_acc_cover(ghostcell*);
    void si_regrid_acc(ghostcell*, int l, vector<reefamr_patch*>&);
    //  the faces of the new patches without a depth of the step before (-2 in nHxo, nHyo): the change of the depth over the
    //  step, made the depth of the step before with the depth of t^{n+1} (si_new_faces, after the regrid)
    std::vector<std::vector<double>> si_hxd, si_hyd;
    bool si_fresh = false;
    void si_new_faces(ghostcell*);
    void si_regrid_step(lexer*, ghostcell*);        // the end of si_step: regrid_step and the fills after it
    //  the step on a device (N 60, nhflow_device_runner): the device holds the state.  dev_state brings it to the objects of
    //  the grids, false: the water level and the flags (the layout of the patches), true: everything (a new layout)
    std::function<void(bool)> dev_state;
    bool regrid_due(lexer*);
    bool regrid_hold = false;                       // the check mode: the runner compares before the regrid
public:
    bool device_regrid(lexer*, ghostcell*, const std::function<void(bool)>&);    // the regrid of this step; true: new patches
    void hold(bool h) { regrid_hold = h; }
private:
    void si_nh_restrict();                          // the parts next to the patches
    void si_nh_prolong(int l, const std::function<double*(int,int,int)>&);
    void si_nh_match(const std::function<double*(int,int,int)>&);
    void si_nh_solve(lexer*, ghostcell*);  // A 520 > 0: the coupled eta-phi system over the level-0 grids (nhflow_amr_si.cpp)
    void si_hooks(bool);                  // the advection hooks of the grids (face matching with patches)
    void si_match_faces();                // q^E, q^n of the coarse faces next to the patches
    void si_match_layers();               // Q, T, q after the face update
    bool si_lv = false;                   // patches in the step
    ghostcell *sipgc = nullptr;
    bool rsi_rows_of(int, rsi_rows&) override;
    void rsi_bound() override;
    std::function<void()> si_edge;      // the NHFLOW device path: the cells behind the domain edges in rsi_bound
    void rsi_run(int, const std::function<void()>&) override;
    ioflow *pflowv;                 // objects shared by all patches (their NHFLOW calls do nothing)
    patchBC_interface *pBCv;
    sediment *psedv;
    nhflow_convection *pconv0;
    nhflow_timestep *pstep0;
    int cur_stage = -1;             // RK stage of the time step, -1: outside
    int gcval_eta;
    int bc5, bc6;                   // boundary types of the bed and the free surface (gcb4)
    double printtime_amr;
    int printcount_amr;
    double m0 = 0.0;
    double tm[8];
    
    // S 10 (nhflow_amr_sed.cpp)
    sediment_f *sed0 = nullptr;     // the sediment of level 0
    sediment_f* gsed(int g) { return (g<0) ? sed0 : NP(g)->sed; }
    void sed_patch_ini(ghostcell*, nhflow_amr_patch&);
    void sed_bed_ghosts(ghostcell*);
    void susp_fill0(ghostcell*);    // the concentration around the blocks and in the ring (nhflow_amr_susp.cpp)
    vector<vector<double>> sedr;    // remote matched faces: the fine flux of rmatch[g][n]
};

#endif
