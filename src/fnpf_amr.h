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

#ifndef FNPF_AMR_H_
#define FNPF_AMR_H_

#include"reefamr.h"
#include"amr_grid_lookup.h"
#include"fnpf_laplace.h"
#include"fnpf_breaking.h"
#include"breaking_crest3d.h"
#include"reefamr_xzlu.h"
#include<vector>
#include<fstream>

class lexer;
class fdm_fnpf;
class ghostcell;
class slice;
class slice4;
class solver;
class fnpf_fsf;
class fnpf_sigma;
class fnpf_fsf_update;
class fnpf_bed_update;
class fnpf_laplace_cds2;
class reefmg_core;
class fnpf_body;
struct fnpf_amr_theta;

using namespace std;

//  Patch-based mesh refinement for REEF3D::FNPF, the FNPF module of REEFAMR (reefamr.h).
//
//  Level 0 is the native FNPF grid.  A refined patch refines x and y by 2 per level and,
//  with G 6 1, also the sigma layers (nested: every coarse node is a fine node).  Each
//  patch has its own lexer (horizontal geometry from the core, sigma grid and flags built
//  here), its own fdm_fnpf and its own instances of the FNPF classes (free-surface
//  discretisation, sigma transformation, Laplace assembly), so the kernels run unchanged.
//
//  Time stepping (fnpf_RK3 with the hooks stage_surface and the decorated Laplace solver):
//   - every RK stage, after level 0 has formed its stage values of eta and Fifsf, the patches
//     form theirs from their own tendencies (kinematic and dynamic FSBC), the fine values are
//     restricted into the coarser levels (averages of the 2x2 children), and the cells around
//     the patches are filled: from a patch of the same level, or interpolated from the next
//     coarser level (biquadratic; in the vertical linear in sigma)
//   - the Laplace equation is solved on all grids together: the unknowns are the nodes of
//     the leaf columns; a row takes its neighbours outside the grid from the finer level
//     (covered columns: average of the children) or the coarser level (the columns around a
//     patch, interpolated as above).  BiCGStab (reefamr_bicgstab), preconditioned by one FAC
//     sweep: a REEFMG V-cycle on level 0, then level by level the interpolated coarse
//     correction and patch-local REEFMG V-cycles on the residual it leaves
//   - one global time step, the stages of all grids in lockstep
//
//  Resolved body (fnpf_6DOF, X 10 1): every grid carries the body at its own resolution (ray
//  cast, footprint, body band); the phi and psi solves are composite solves over all grids,
//  every hull triangle is integrated on the finest grid that holds its centroid.  G 12 r
//  refines a margin r around the wetted hull at t = 0.
//
//  Several ranks: the patches are cut at the level-0 rank boxes, or with G 40 1 placed for the
//  load of the ranks; parents and old patches on other ranks are then reached through the block
//  plans and old_run of the core (restrict_sl/col, prolong_interior_sl/col, regrid_state), the
//  hull triangles are taken by the rank of the finest grid at their centroid (owns_point).  A
//  rectangle at a body is placed whole (place_whole_zones): the footprint extension and the
//  interior fill of the body are local to a patch.  With a zone around the body (G 12) the patches
//  are therefore always placed (G 40 0 as G 40 1).
//
//  Regridding (G 2 steps, default 4) with the zone around the body (G 12) or the solution-adaptive
//  flags (tag): surface jump G 20, second difference G 21, the shoreline G 22 (with G 30 1) and the
//  breaking cells G 23 (with A 350 > 0).  The zone is aligned with x and y, and the layout is kept
//  while it covers the flagged tiles (lazy layout, reefamr_param::lazy), so that a moored body does
//  not rebuild its patches every few steps.  The hull of a body lies in one patch per level (body_whole,
//  reefamr::body_boxes): where a relaxation zone, an in- or outflow or the dry band comes too close to the hull
//  for that, the body is not refined on this level.
//
//  Coastline (A 343 1-3): the patches are fully wet; no patch within 4 level-0 cells (A 343 2, 3:
//  8) of a dry or thin-film cell or of the coastline damping band (cell_unfit), checked at every
//  regrid; the coastline itself stays on level 0.  With A 343 1 and G 30 1 the patches may cover the
//  static coastline: the patches run fnpf_fsfbc_wd (wet mask and coastline distance from the fine
//  bed, clamp, coastline relaxation and damping as on level 0), the interpolation from a coarser
//  grid uses its wet cells only (a dry coarse cell: the mean of its wet neighbours) and the
//  restriction the wet children only.
//
//  Breaking (A 350 1): on every grid as fnpf_RK3: the implicit damping of the stage values with
//  the breaking viscosity (one system over the patches of a level on all ranks, the cells around
//  them from the coarser grid hold its damped stage values), then the detection; the cells around
//  a patch take the viscosity of their source grid.  A new patch takes the viscosity of the old
//  patches or its parent, and with G 30 1 the coastline distance of the parent where the
//  coastline may lie outside it.
//
//  Scope of this version: refinement G 1 levels, G 10 boxes, G 11 boxes without
//  refinement, G 4 tile width, G 12 zone around the body, G 20-23 adaptive flags; RK3 (A 310 3) or theta-Robin (A 310 5, fnpf_amr_theta.cpp: no bodies, G 30 1
//  or G 7 1), wetting-drying
//  A 343 0-3 (patches off the coast; A 343 1 with G 30 1 also over it), breaking A 350 0-5 (4, 5: one crest tracking over all grids), X 10 0 or 1, no ice (A 380 0),
//  A 324 (Picard on the cross-derivatives) and A 328 1 (in the rows), 3D and 2D grids (Cartesian).
//  No refinement in the relaxation zones (B 96) and next to in- and outflow boundaries.

// the solutions kept on a grid for the start values of the composite solves, by the kind of the solve
// (fnpf_amr_start.cpp): SVM fields in single precision, each relative to its constant c
struct fnpf_amr_startgrid
{
    static const int SVM = 4;
    struct field
    {
        int n = 0;
        vector<float> f[SVM];
        double c[SVM] = {0.0,0.0,0.0,0.0};
    };
    vector<field> h;
};

struct fnpf_amr_patch : public reefamr_patch
{
    fdm_fnpf *c = nullptr;
    fnpf_fsf *pf = nullptr;         // fnpf_fsfbc, or fnpf_fsfbc_wd with the coastline in the patches (wd)
    fnpf_sigma *psig = nullptr;
    fnpf_fsf_update *pfu = nullptr;
    fnpf_bed_update *pbu = nullptr;
    fnpf_laplace_cds2 *plap = nullptr;

    // RK stage values and tendencies, as fnpf_RK3
    slice4 *erk1 = nullptr, *erk2 = nullptr, *frk1 = nullptr, *frk2 = nullptr;
    slice4 *ek = nullptr, *fk = nullptr;
    slice4 *en = nullptr;           // eta at the start of the step (breaking detection, A 350 1)
    vector<int> wfix;               // A 343 2, 3 with G 30 1: the fixed wet flags (lexer::wetfix)

    // columns with a solid neighbour (lexer index pairs): wall ghost nodes of Fi
    vector<int> wall;

    // composite Laplace
    vector<double*> kv;             // Krylov vectors, Fi layout
    vector<double*> kvw;            // X 36: those of the window solves (the solves on all grids read
                                    // entries of their vectors that they do not write: the window
                                    // solves keep theirs apart)
    vector<int> row;                // FIJK -> matrix row of the patch assembly, -1 none
    int serial = -1;                // unique number of the patch (body grids follow it)
    reefmg_core *mg = nullptr;      // patch-local multigrid of the preconditioner
    reefamr_xzlu xz;                // a 2D grid: the exact patch-local solve instead of the V-cycle
    long xzkey[3] = {-1,-1,-1};     // its factorisation: layout, window, step
    vector<int> fill1;              // the entries of fill next to the patch (the reach of the Laplace rows)
    vector<int> fill2;              // the entries of fill within two columns of the patch (the stencils of the prolongation into the next finer level)

    fnpf_amr_startgrid sv;          // the solutions kept for the start values

    fnpf_amr_theta *th = nullptr;   // theta-Robin (A 310 5): the state of the step on the patch (fnpf_amr_theta.cpp)
};

class reefckpt;
class reefmg_composite;

class fnpf_amr : public reefamr, public amr_column_lookup, public fnpf_crest_patches
{
public:
    // checkpoints (P 48, I 45; fnpf_amr_ckpt.cpp): the fields of the patches of this rank; the restart
    // fills the patches of the hierarchy built by ini (any decomposition) from the patches of the checkpoint
    void ckpt_write(reefckpt&);
    bool ckpt_read(reefckpt&, std::string&);
    void patch_fields(reefamr_patch*, const ckpt_visit&);
    void flush_outputs() { gaugeout.flush(); logout.flush(); }   // a rebalance stop (G 46)
    // the output on the finest grid (amr_grid_lookup.h): the finest patch of this rank at (x,y)
    int finest_column(double x, double y, lexer *&q, void *&f) const override
    {
        int id;
        const int L = finest_point(x,y,id);
        if(L>0)
        {
            q = P[id]->pp;
            f = static_cast<fnpf_amr_patch*>(P[id])->c;
        }
        return L;
    }
    // the cells around a patch that a patch of the same level fills hold its state of the end of the step (fill_out)
    bool fills_current() const override { return true; }

    fnpf_amr(lexer*, fdm_fnpf*, ghostcell*);
    virtual ~fnpf_amr();

    void ini(lexer*, fdm_fnpf*, ghostcell*);
    void timestep(lexer*, fdm_fnpf*, ghostcell*);
    void print(lexer*, fdm_fnpf*, ghostcell*);

    // fnpf_RK3: stage s (0,1,2), the level-0 tendencies are formed: those of the patches
    void stage_tendency(lexer*, fdm_fnpf*, ghostcell*, int);
    // fnpf_RK3: stage s (0,1,2) values eta, Fifsf of level 0 are formed
    void stage_surface(lexer*, fdm_fnpf*, ghostcell*, slice&, slice&, int);
    // fnpf_RK3: end of the time step
    void step_end(lexer*, fdm_fnpf*, ghostcell*);

    // theta-Robin (A 310 5, fnpf_theta; fnpf_amr_theta.cpp).  The patches take the step of level 0 with the
    // same formulas (no relaxation zones, coastline or bodies on the patches; breaking A 350 1-5), the Robin rows of
    // all grids are solved together (lap_core, with the in-column couplings xcol of the sz stencil):
    //   theta_predict    the tendencies at t^n, the nonlinear parts N, the predictor (s 0) and R of pass 0
    //   theta_surface    the state s (0 predictor, 1 corrector, 2 end of the step) of all grids consistent:
    //                    restriction into the covered columns, the cells around the patches filled
    //   theta_solve      the Robin rows of the patches (level 0: fnpf_theta::robin_build_mg), the composite
    //                    solve, Fifsf^n+1 and w^n+1 of the patches; the change of the patch columns in dmax, xmax
    //   theta_corrector  eta^n+1 of the last solution (s 1), N^n+1/2 and R of the next pass
    //   theta_final      eta^n+1, Fifsf^n+1 of the patches (s 2); theta_end the derived fields
    void theta_predict(lexer*, ghostcell*, double theta, double beta);
    void theta_surface(lexer*, ghostcell*, slice&, slice&, int);
    void theta_solve(lexer*, fdm_fnpf*, ghostcell*, double*, int, double beta, double&, double&);
    void theta_corrector(lexer*, ghostcell*, slice&, slice&, double theta, double beta);
    void theta_final(lexer*, ghostcell*, double theta);
    void theta_end(lexer*, ghostcell*);
    // A 350 1-5: the damping of eta and Fifsf of the patches with their breaking viscosity at the start of the step,
    // level by level after level 0 (returns true if a patch damped); the detection and the filters on the patches
    // at the end of the step (true if they changed eta or Fifsf of a patch: consistency solve)
    bool theta_damping(lexer*, ghostcell*);
    bool theta_breaking(lexer*, ghostcell*);

    // on around the assembly of the rows of all grids: without the stored rows of the regular columns where the solve
    // runs on a device (fnpf_amr_device.cpp)
    void col_mode(ghostcell*, bool on);

    // the Laplace solver for fnpf_RK3: level 0 assembled by plap0, then all grids together
    fnpf_laplace* laplace(fnpf_laplace *outer, fnpf_laplace_cds2 *plap0);
    bool active() const { return maxlev>0 && patches_total>0; }
    void lap_solve(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, double*, slice&);
    // a psi solve of the body loads on all grids: targets f[g+1] with free-surface data D[g+1];
    // boundary data are set by the caller
    // (slot: the kind of the solve, fnpf_6DOF::psi_slot, at the time t, for the start value; -1 none)
    void lap_solve_psi(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, double**, slice**, int slot=-1, double t=0.0);
    // X 36: a unit-mode psi solve of one body on the patches of its window only (out[id] 1: patch id is
    // outside the window): level 0 and the patches outside hold 0 (their targets f[g+1] are read only),
    // the columns at the edge of the window are 0.  key: the window (the body), with the layout it keys
    // the rows and the preconditioner kept between the solves of the same window
    void lap_solve_psi_window(lexer*, ghostcell*, double**, slice**, const vector<char> &out, const vector<char> &wgp, int key);
    // X 36: the window flags of the patches of all ranks (index into the global patch table: the
    // columns of a window patch covered by a finer patch outside the window are leaf columns of the
    // window); win[first[r]+id]: patch id of rank r in the window
    void window_gp(const vector<char> &win, const vector<int> &first, vector<char> &wgp);
    // the interior of patch n (x0, x1, y0, y1)
    void patch_box(int n, double&, double&, double&, double&);
    // the refinement zone of body nb (the box of its wetted hull grown by G 12 on every side): false
    // without one
    bool zone_box(int nb, double&, double&, double&, double&);

    // resolved bodies (fnpf_6DOF) on the hierarchy; sizes their hull triangles for the finest level
    void attach_body(fnpf_body*);
    // the run settings with which ini keeps the refinement on (A 310 3, ...)
    static bool keys_ok(lexer*);
    int patches() const { return (int)P.size(); }
    lexer* patch_lexer(int n) { return P[n]->pp; }
    fdm_fnpf* patch_fdm(int n) { return FP(n)->c; }
    fnpf_fsf* patch_fsf(int n);
    slice& patch_tendency(int n, int m);
    int patch_level(int n) { return P[n]->lev; }
    int patch_serial(int n) { return FP(n)->serial; }
    void patch_walls_fi(int n, double *f) { walls_fi(*FP(n),f); }
    int finest_at(double, double);      // local grid id whose interior holds (x,y), -1: level 0
    // the hull triangle with centroid (x,y) belongs to local grid id: the finest grid that holds
    // the point is grid id of this rank (with placed patches the patch may be on another rank)
    bool owns_point(double, double, int);
    // Fi-layout arrays of the patches with need[n] from their coarser grids, coarse to fine
    // (initial guess of the fresh body grids); f[g+1] is the array of grid g.  Collective: all
    // ranks call it (the parent may be on another rank)
    void prolong_cols(double **f, const vector<char> &need);
    int layout() const { return layout_id; }    // changes when the patch set changes

    // vector space of the composite Laplace (fnpf_amr_lap.cpp, reefamr_bicgstab)
    void lap_apply(int, int, bool d1=false);
    void lap_prec(int, int);
    void lap_local(int, int, int);
    double lap_dot(int, int);
    void lap_start();
    void lap_restart();
    void lap_p(double, double);
    void lap_s(double);
    void lap_x(double, double);

    // subcycling (G 7 1, fnpf_amr_sub.cpp): level l takes 2^l steps per level-0 step
    bool sub_on() const { return sub==1 && active(); }
    // the level-0 objects of fnpf_RK3 (free surface, sigma grid, boundary conditions)
    void attach_level0(fnpf_fsf*, fnpf_sigma*, fnpf_fsf_update*, fnpf_bed_update*);
    // a psi solve of the body loads on the level-l patches (their parent columns fixed): edge
    // values of f from the parent phi_t, set by sub_psi_edges
    void lap_solve_psi_level(lexer*, ghostcell*, int, double**, slice**);
    void sub_psi_edges(int, double**);

protected:
    // REEFAMR hooks
    reefamr_patch* patch_new() override;
    void patch_objects(reefamr_patch*, ghostcell*) override;
    void patch_delete(reefamr_patch*) override;
    void tag(int, vector<unsigned char>&) override;
    void regrid_prepare(ghostcell*) override;
    void regrid_static(ghostcell*) override;
    void regrid_state(ghostcell*, vector<reefamr_patch*>&) override;
    void regrid_finish(ghostcell*, int) override;
    void zone_bodies(vector<sixdof_obj*>&) override;
    double zone_level(double,double,double,double) override;
    bool cell_unfit(int, int) override;

private:
    fnpf_amr_patch* FP(int n) { return static_cast<fnpf_amr_patch*>(P[n]); }
    static fnpf_amr_patch* FP(reefamr_patch *c) { return static_cast<fnpf_amr_patch*>(c); }

    fdm_fnpf* gfd(int g) { return (g<0) ? c0 : FP(g)->c; }
    inline int fidx(lexer*, int, int, int) const;   // FIJK of lexer q (inline: fnpf_amr_fill.h)
    int gknoz(int g);                                // sigma layers of grid g

    // patch lexer: sigma grid, 3D flags, bed array
    void build_lexer3D(fnpf_amr_patch&);
    void free_lexer3D(fnpf_amr_patch&);
    void build_walls(fnpf_amr_patch&);
    void walls_fi(fnpf_amr_patch&, double*);

    // stage values of a grid: s 0,1: erk/frk of stage s, 2: eta/Fifsf; m 0 eta, 1 Fifsf
    slice& sval(int g, int s, int m);
    slice *Se0, *Sf0;               // level-0 stage values of the current stage
    int stg;

    // interpolation from the coarser grid g: cell (ic,jc), quadrant (ox,oy)
    double pq(slice&, lexer*, int, int, int, int);
    void pcol(int, int, int, int, int, const double*, int, double*);
    void pweights(lexer*, int, int, int, int, double*);

    // the weights of pcol per grid, coarse cell, quadrant and order (pord), kept until the next regrid: the
    // nonzero weights as (source offset in the column arrays, weight).  Not with wfill (the wet
    // cells change) and not with a body (its cells change the flags)
    struct pwcache
    {
        int stamp = -1;             // regrids, and the lexer of the grid (during a regrid the
        const lexer *q = nullptr;   // index g already names the new patches)
        vector<int> slot;           // (cell, quadrant) -> its pair in num, -1 not yet
        vector<int> num;            // pairs: first entry in off/wt, number of weights
        vector<int> off;
        vector<double> wt;
    };
    vector<pwcache> pwc;            // [g+1]
    int pw_get(int g, lexer *q, int ic, int jc, int ox, int oy, const int *&offs, const double *&ws);

    // fill and restriction of slices and Fi-layout arrays
    template<class SEL> void fill_sl(int, int, int, SEL);
    void fill_out();                // eta, Fifsf, Fi, U, V, W around the patches from the patches of the level: the end of the step
    template<class SEL> void corners_sl(int, SEL);
    void corners_col(double*);
    template<class SEL> void fill_col(int, int, SEL, bool d1=false);
    template<class SEL> void restrict_sl(int, SEL);
    // the blocks restricted with the cubic: rcub[id][k] where patches of the level hold the 4x4 cells around the block;
    // rsib[l]: such a stencil of level l reaches into another patch (the cells around the patches copied before)
    void rcub_blocks();
    vector<vector<char>> rcub;
    vector<char> rsib;
    long rcub_gen = -1;
    bool rcubic(lexer*, int, int);
    template<class F> double rc4(F);
    int rorder = 4;                 // restriction: 2 average of the children, 4 cubic
    int pord = 4;                   // prolongation: 3 biquadratic, 4 bicubic (the increment of the preconditioner: 3)
    template<class SEL> void restrict_col(SEL);
    template<class ND, class SEL> void prolong_interior_sl(int, ND, int, SEL);
    template<class ND, class SRC, class DST> void prolong_interior_col(int, ND, SRC, DST);
    int klev(int l) const;          // sigma layers of level l
    void walls_sl(fnpf_amr_patch&, slice&, int);

    int layout_id = 0;
    int serial_next = 0;

    // composite Laplace (fnpf_amr_lap.cpp)
    double* lvec(int, int);         // grid, vector (-1: the target of the solve, ltgt)
    vector<double*> ltgt;           // [g+1]: unknowns of the current solve (Fi or psi)
    void lap_core(lexer*, ghostcell*);
    template<class ASM> void lap_picard(lexer*, fdm_fnpf*, ghostcell*, fnpf_fsf*, ASM);   // A 324: Picard on the cross-derivatives
    vector<vector<double>> pold;    // A 324: the iterate before the solve, per grid
    bool lap_mix = false;           // A 328 1 (N 10 1): the cross-derivatives in the rows (lap_apply)
    void lap_prepare(ghostcell*);
    void lap_sync(int, bool d1=false);  // d1: the columns next to the patches only (the operator)
    void lap_rows();
    void lap_setup(ghostcell*);
    void lap_leaves(int g);
    int lap_layout = -1;
    int lap_wkey = 0;               // level window of the row lists (G 7 1)
    struct lgrid
    {
        vector<char> leaf;          // A 310 5: Fi index -> leaf row (the rows of the couplings xcol)
        vector<int> lq, lr;         // leaf unknowns: Fi index, matrix row
        vector<int> cq;             // covered unknowns: Fi index
        vector<int> aq, ar;         // all leaf rows (lq, lr: without the fixed rows)
        struct column {int ic, q, a, n;};   // number (i*knoy + j), Fi index of k = 0, its entries a .. a+n-1 of aq
        vector<column> col;         // the leaf columns
        vector<char> fix;           // the fixed rows of lq, lr by columns with a hull (lap_leaves)
        long stamp = -1;            // changes with lq
        vector<std::pair<int,int>> run;     // lq as runs of consecutive nodes: first node, length
    };
    vector<lgrid> lg;               // [g+1]
    vector<double*> kv0;            // level-0 Krylov vectors

    // the start values of the solves from the solutions of the steps before (fnpf_amr_start.cpp)
    typedef fnpf_amr_startgrid startgrid;
    static const int SVM = startgrid::SVM;
    static const int SVPSI = 14;    // psi kinds kept: psi_0 of the stages, the unit modes of the first body
    struct startkind
    {
        int n = 0, slot[SVM] = {0,1,2,3};
        double t[SVM] = {0.0,0.0,0.0,0.0};
        int form = 0, k = 0, m[2] = {0,0};
        double it[2] = {0.0,0.0}, lr[2] = {0.0,0.0};
    };
    vector<startkind> sv;           // 0-2 phi of the stages, 3 on psi
    startgrid sv0;                  // level 0
    int sv_kind = -1, sv_form = -1;
    double sv_time = 0.0;
    int start_kind(int slot) const;
    void start_values(lexer*, int kind, double t);
    void start_result(int kind, int it, double r0);
    void start_store(lexer*, int kind, double t);
    // the start value of a grid as weights of the kept solutions (start_values), x = xb x + cs + sum v[a] h[a] at the
    // unknowns: set on its own (start_apply) or while they are written to a device (comp_write). m = 0: x as it is
    struct startplan
    {
        int m = 0;
        double xb = 0.0, cs = 0.0, v[SVM] = {0.0};
        const float *h[SVM] = {nullptr};
    };
    vector<startplan> svp;          // [g+1]
    void start_apply();
    // the solution kept while it is read from the device (comp_read): the place for it, the nodes that are no
    // unknowns later (start_store)
    void start_slot(lexer*, int kind, double t);
    int sv_slot = -1;
    bool sv_again = false, sv_read = false;
    reefmg_core *mg0 = nullptr;     // level-0 multigrid of the preconditioner

    // N 16 2-5: the solves on all grids on a device (reefmg_composite), the residual and the convergence test here
    reefmg_composite *comp = nullptr;
    int comp_layout = -1;           // the layout of comp; compon: it could be set up
    bool compon = false, comprows = false;  // comprows: the last preparation wrote the rows of comp, not those of the multigrids
    bool comp_again = false;
    bool compnew = true;            // the core of level 0 used the memory of the device since the last rows of comp
    double comp_scale[2] = {1.0,1.0};       // 1 / |b| of the last solve (phi, psi): the residuals are written with it
    struct compgrid
    {
        long stamp = -2;            // of the leaf unknowns (lgrid::stamp) below
        struct column {int ic, q, r, d;};   // number, Fi index, matrix row and place in comp of k = 0
        vector<column> col;         // the leaf columns with an unknown in every layer
        vector<int> m, d;           // the other leaf unknowns: entry of lgrid::lq, place in comp
        vector<char> hz;            // per column: the coefficients that do not change in time are on the device
        vector<int> x0;             // per column: the first of its couplings xcol, -1 none
        vector<char> nb;            // per column: its numbers that do not change in time are on the device
        bool rb = false;            // the last rows had couplings xcol
    };
    vector<compgrid> cg;            // [g+1]
    long lap_stamp = 0;
    vector<int> comp_id;            // patch of this rank -> its number in comp
    int comp_kind();                // the device of N 16 (reefmg_core::set_device), 0 none
    int comp_auto = -1;             // N 16 1: the GPU where it pays, decided with the first layout
    bool comp_now() const;          // this solve on the device
    void comp_setup();
    void comp_rows(ghostcell*);
    double comp_residual(double sc, double *b2);
    void comp_correct(double s);
    // the outer iteration on the device as well (reefmg_composite::solve_outer)
    bool compout = false;           // this layout; checked against comp_residual in its first solve
    int compchk = 0;                // solves of this layout so far
    bool comp_cols = false;         // the last comp_rows wrote the numbers of the regular columns and the list of rows
    bool comp_told = false;
    void comp_xcol(int g);
    void comp_list();
    double comp_write();
    void comp_read(bool keep);
    void comp_count();
    void comp_store();              // the stored rows after all
    bool comp_solve(double &tol, int maxit, int &it, double &bn, double &rn, double &r0);
    reefamr_xzlu xz0;               // a 2D grid: the exact level-0 solve instead of the V-cycle
    bool xz0on = false;
    long xz0key[3] = {-1,-1,-1};
    // the factorisations kept for xz_every steps (layout, window and the fixed rows unchanged)
    bool xz_keep(long *key, bool on, int wkey);
    // the solves of a stage share the rows (phi, the psi solves of the body loads, the Picard
    // passes of A 324): the rows of the last preparation per grid; unchanged on every rank, the
    // preparation is skipped and the preconditioner kept (lap_same)
    struct lmrows
    {
        int layout = -1, wkey = -1;
        vector<double> m;           // the 7 coefficients of every row, coefficient by coefficient
        bool col = false;           // the regular columns without their rows: their numbers (matrix_diag::fnpf_columns)
        vector<double> cc;
        vector<char> reg;
        bool now = false;           // these numbers are still those of the matrix: cc takes them before the next assembly (col_mode)
    };
    vector<lmrows> lmr;             // [g+1]
    bool lap_same(ghostcell*, int);
    long lap_kept = 0;              // preparations skipped
    void lap_l0solve();
    vector<int> rowmap0;            // level 0: FIJK -> matrix row
    int rowmap0_layout = -1;        // the layout rowmap0 was numbered for
    long lap_it_total, lap_solves;
    int lap_it_last;
    double lap_res_last;
    int lap_kind = 0;               // solve of lap_core: 0 phi, 1 psi (body loads)
    int lap_it_phi_max = 0, lap_it_psi_max = 0, lap_solves_step = 0;   // this step (log)
    long lap_it_step = 0;
    long lap_it_psi = 0, lap_solves_psi = 0;    // the psi solves of the body loads (of lap_it_total, lap_solves)
    // the time of the rows and the preconditioner of a solve (assembly, lap_prepare): tm[7], psi tm[8]
    void lap_tsetup(double t) { tm[7] += t; if(lap_kind==1) tm[8] += t; }
    int lap_capped = 0;             // solves that reached N 46
    int lap_restarts = 0;           // BiCGStab restarts after stagnation
    int lap_stalls = 0;             // solves stopped after a second stagnation (STAGTOL)

    // output
    void write_vtr(lexer*, fnpf_amr_patch&, int);
    void write_vtr0(lexer*, fdm_fnpf*);
    bool print_lagoon(lexer*, fdm_fnpf*, ghostcell*);
    void gauges(lexer*, fdm_fnpf*, ghostcell*);
    ofstream gaugeout, logout;

    // subcycling (G 7 1, fnpf_amr_sub.cpp)
    int sub = 0;
    double zr_user = 0.0;           // G 12 as given (G 7 1 with a body widens the margin)
    int wlo = 0, whi = -1;          // level window of the Laplace solve, restriction and fills (whi<0: maxlev)
    int wtop() const { return whi<0 ? maxlev : whi; }
    bool lap_edge = false;          // window above level 0: the parent columns of its lowest level are fixed
    bool lap_dir = false;           // fill_col of a Krylov vector (the fixed parent columns are 0)
    // X 36: the window of a unit-mode solve (lap_solve_psi_window): the patches outside it (reefamr::skip),
    // no level-0 rows and no level-0 cycle in the preconditioner, the key of the window in wkey
    vector<char> lap_skip;
    const vector<char> *lap_wgp = nullptr;
    bool lap_nol0 = false;
    int lap_wextra = 0;
    int bfin = 0;                   // finest steps done in the level-0 step
    double tsub = 0.0;              // start time of the current subcycled step
    vector<double> dtlev;           // step of each level in the current level-0 step
    struct tcol
    {
        int layout = -1;
        vector<int> ci, cj;         // the columns of the grid the fills of the next level read
        vector<double> old, live;   // their eta, Fifsf, Fi at the start of the step / current
        double *pt = nullptr;       // phi_t of the step at these columns (psi edges of the body)
        int ptn = 0;
    };
    vector<tcol> tc;                // [g+1]
    fnpf_fsf *pf0 = nullptr;
    fnpf_sigma *psig0 = nullptr;
    fnpf_fsf_update *pfu0 = nullptr;
    fnpf_bed_update *pbu0 = nullptr;
    int tc_nv(int g);
    void tc_build(int);
    void tc_pack(int, int, double*);
    void tc_unpack(int, int, const double*);
    void sub_snapshot(int);
    void sub_swap_in(int, double);
    void sub_swap_out(int);
    void sub_step(lexer*, fdm_fnpf*, ghostcell*);
    void sub_level(lexer*, ghostcell*, int, int, double, double);
    void sub_stage(lexer*, ghostcell*, int, int, int, double);
    void sub_sync(lexer*, ghostcell*, int, double);
    void sub_derived(lexer*, ghostcell*, int, double);
    void lap_prec_win(int, int);
    double rko(int s) const { return (s==1) ? 0.5 : 1.0; }

    // wave breaking on the patches (A 350 1): the implicit damping of the stage values with the
    // breaking viscosity, one system over the patches of a level (the cells around them from the
    // coarser grid held), detection on the patch, the viscosity of the cells around the patches
    // from the source grid
    bool brk = false;
    bool theta_mode = false;        // A 310 5: the detection is at the end of the step (theta_breaking), not in lap_solve
    void level_damping(int, ghostcell*, int, int, int, double);
    void patch_breaking(int, ghostcell*, int, double);
    // A 350 4, 5: one crest tracking over level 0 and the patches (breaking_crest3d), run by level 0 once per step at
    // t^n with the grids of crest_patches; the patches are painted from its rays (patch_breaking), with G 7 1 at every
    // step of their level with the fronts moved on to its time
    bool crest_patches(lexer*, ghostcell*, double, std::vector<bc3_grid>&, std::vector<fdm_fnpf*>&,
                       std::vector<fnpf_breaking*>&, bool&) override;
    void crest_mask();              // the covered cells and the cells around the patches (bc3_grid::cov)
    bc3_grid crest_grid(int);       // the grid of a patch without its fields
    vector<vector<char>> cmask;     // per grid id+1
    int cmask_layout = -1;
    vector<double> cshift;          // per level: the time shift of the last painting
    fnpf_breaking* brk_obj(int g);
    bool crest() const { return p0->A350==4 || p0->A350==5; }

    // solution-adaptive refinement (tag): surface jump G 20, second difference G 21, shoreline
    // G 22 (with G 30 1), breaking G 23 (with A 350 1)
    bool adaptive = false;
    double tol_eta = 0.0, tol_curv = 0.0;
    int nshore = 0;
    bool flagbreak = false;

    // coastline (A 343 1-3): the patches stay off the dry cells and the coastline band of level 0
    double dist_coast = 0.0;
    bool thin_warned = false;

    // A 343 1 with G 30 1: the patches may cover the static coastline: fnpf_fsfbc_wd on the patches
    // (wet mask and coastline distance from the fine bed, the clamp and the coastline relaxation as
    // on level 0); the interpolation from a coarser grid and the restriction use wet cells only (wfill)
    bool wd = false;
    bool wfill = false;
    void patch_coast(fnpf_amr_patch&, ghostcell*, slice&, slice&);
    void patch_wd_ini(fnpf_amr_patch&, ghostcell*);

    // A 343 2, 3 with G 30 1 (dyn): the moving coastline in the patches.  The cells around a patch
    // take the wet flag of their source cell (fill_wet), dry ones the dry water level (ring_dry);
    // the covered cells of a coarser grid are wet only if all four children are (restrict_flags);
    // both keep these flags through the wetting and drying of their grid (lexer::wetfix)
    bool dyn = false;
    vector<int> wfix0;
    void fill_wet(int);
    void ring_dry(fnpf_amr_patch&, slice&);
    void restrict_flags(ghostcell*);
    void patch_coast_dist(fnpf_amr_patch&, const vector<double>&);

    // the damping and the coastline of the stage values read the cells around a patch: these are
    // filled with the stage values of the coarser grid first (not the lagged ones of the last fill)
    bool stage_ring() const { return brk || wd; }
    void stage_damp_coast(int, ghostcell*, int);

    // theta-Robin (A 310 5): the state of a patch
    void theta_delete(fnpf_amr_patch&);
    // checkpoints: the time level before of a patch; its step size in the slice hist (0: none yet), set before writing and
    // taken over after reading
    void theta_ckpt_fields(fnpf_amr_patch&, const std::function<void(const char*, char, double*)>&);
    void theta_ckpt_hist(bool write);
    void theta_rows(fnpf_amr_patch&, slice&, double);

    fdm_fnpf *c0;
    fnpf_laplace_cds2 *plap0 = nullptr;
    fnpf_body *body = nullptr;
    int vref;
    int gcval_eta, gcval_fifsf;
    double printtime_amr;
    int printcount_amr;
    // timings: 0 patch stages, 1 Laplace (all solves), 2 preconditioner, 3 operator, 4 regrid,
    // 5 setup of a layout, 6 psi solves (of 1), 7 assembly and coarsening of the solves (of 1),
    // 8 of which psi solves (of 6), 9 the V-cycles of level 0 (of 2), 10 those of the patches (of 2)
    double tm[11];
};

#endif
