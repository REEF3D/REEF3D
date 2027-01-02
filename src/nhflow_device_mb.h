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

#ifndef NHFLOW_DEVICE_MB_H_
#define NHFLOW_DEVICE_MB_H_

#include<string>
#include"reefamr.h"
#include"nhflow_device.h"
#include<vector>
#include<utility>
#include<array>

class lexer;
class fdm_nhf;
class ghostcell;
class nhflow_amr;
class ioflow;
class nhflow_device;
class nhflow_momentum_SI;
class nhflow_device_backend;
class reefmg_device;
struct nhf_arena;
struct nhflow_stage_obj;

//  NHFLOW on a device (N 60) on the multi-block grid (G 50 1 with the blocks of DIVEMesh R 20 1) and with refined patches
//  (G 1, static boxes G 10 or the adaptive refinement G 2 > 0: after a regrid new devices of all grids, create with old):
//  the semi-implicit step (A 510 12/13) of nhflow_amr::si_step on one rank, on the blocks with the
//  second-order time levels, the non-hydrostatic pressure (A 520 > 0: one coupled system of eta and phi for all blocks,
//  nhflow_device::nh_team_solve) and the relaxation and beach zones of the blocks (B 522 methods 1, 2).  Every grid
//  (the native grid, the blocks 1.., the patches of the levels 1..) has its own nhflow_device, all in one memory (nhf_arena),
//  so that the cells around the blocks and the ring of the native grid take the values of the cells they stand for on the
//  device (nhk_mbfill), and the patches their cells around them, the coarse faces next to them and the covered cells
//  (nhk_lvfill, nhk_lvmatch, nhk_lvrest).  The parts of the step run on every grid in the order of nhflow_amr::si_step; the
//  eta system of all grids and levels is one: without patches in single precision on one REEFMG device (gsolve), with
//  patches by the solver of the coupled system with one unknown per column (ev_solve), else by the host (nhflow_amr::si_solve
//  with the rows of the devices).
class nhflow_device_mb
{
public:
    //  why the device cannot run this multi-block case; empty if it can
    static std::string unsupported(lexer*,nhflow_amr*);

    //  the devices of all grids; nullptr and err if they cannot be made
    //  old: the devices of the grids before a regrid (G 2): deleted, the new ones take its backend and its counters
    static nhflow_device_mb* create(lexer*,fdm_nhf*,ghostcell*,ioflow*,nhflow_amr*,std::string &err,nhflow_device_mb *old=nullptr);
    ~nhflow_device_mb();

    void step(lexer*,ghostcell*);
    void push(lexer*);                      // the state of all grids from the CPU (and the objects of the step: si_push)
    void pull(lexer*,bool all);             // the state of all grids to the CPU (all: every field, else the level)
    void pull_regrid(lexer*);               // all that a regrid needs: the state and that of the step (pull, si_pull)
    void si_pull(lexer*);
    bool reduce(double *mx,bool &dry,double &wlmin);
    void reduce_queue(lexer*);              // the launches of reduce() and maxima() for the state as it is (after a regrid)
    void maxima(double &um,double &vm,double &wm,double &hm,double &cadv,double &cvis);
    void check(lexer*,std::vector<std::pair<std::string,double>>&);
    void cpu_step(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&);   // the check mode: the CPU step of all grids

    int grids() const {return int(dev.size());}
    nhflow_device* grid(int n) {return dev[n];}
    long cells() const;
    long memory_bytes() const;
    std::string name() const;
    std::string info() const;
    double dxmin() const {return dxm;}
    bool vcycles_on() const {return vdev;}
    bool ksolve_on() const {return kmg!=nullptr;}
    bool lev_on() const {return lve;}
    std::string failure() const;

private:
    nhflow_device_mb() {}

    nhflow_amr *amr=nullptr;
    nhflow_device_backend *be=nullptr;
    nhf_arena *ar=nullptr;
    std::vector<nhflow_device*> dev;        // 0 the native grid, then the blocks of lev[0]
    std::vector<int> gid;                   // their grid ids of nhflow_amr (-1 the native grid)
    std::vector<long> uid;                  // the number of every grid in the run (0 the native grid): what a regrid keeps
    struct slot { long a[3]={0,0,0}, e[3]={0,0,0}; };
    std::vector<slot> slots;                // their parts of F, B, I
    std::vector<lexer*> lx;
    std::vector<fdm_nhf*> fd;
    std::vector<nhflow_momentum_SI*> sm;
    double dxm = 1.0e20;

    // the fills (nhk_mbfill)
    enum {S_E0, S_WL, S_U, S_V, S_W, S_UH, S_VH, S_WH, S_P, S_OMF, S_SUD, S_SVD, S_WET, S_DEEP,
          // the refined patches: the flags, the depth, deta/dt, the fluxes, the faces of the eta system, the layer transport
          S_FS4, S_DEP, S_DET, S_FXU, S_FXV, S_FXW, S_FYU, S_FYV, S_FYW,
          S_SQXE, S_SQYE, S_SQXNS, S_SQYNS, S_SGX0, S_SGY0, S_SQX, S_SQY, S_STX, S_STY, S_SQXS, S_SQYS,
          // eta of the eta system (the solve on the GPU alone, gsolve)
          S_ETI,
          // ... its face coefficients (the coarse faces next to the patches)
          S_SAX, S_SAY,
          // the coupled system (A 520 > 0): the change of eta, phi
          S_CDE, S_CPH,
          // the fourth-order operators: phi extrapolated to the step, the cells of the stencils, eta of the estimate
          S_CPG, S_HOC, S_HOE,
          S_TC0, S_TC1, S_TX0, S_TX1, S_N};
    long nfill=0, offL=0, offT=0;
    bool hasP=false;                        // the pressure array (the projection)
    //  the tracers (A 600) and the density (A 620) of all grids in lockstep, as nhflow_amr::si_tracer: the substeps of
    //  the largest ratio of all grids, the cells around the blocks and the ring filled before the flushed layers, before
    //  the update and at the end; the log over the own cells of all grids, the gauges in the grid of their nearest cell
    int tnt = 0;
    int tnsub = 1;
    double trmax = 0.0;
    std::vector<int> tgown;                 // the gauges: the grid of each (-1: none)
    std::vector<double> tgdist;
    void tr_setup();
    void tr_fill(bool flushed);
    void tr_run(lexer*,int phase);
    void tr_log(lexer*);
    void fill(std::initializer_list<int> slots);
    bool hoon = false;                      // the fourth-order horizontal operators (nhflow_amr::si_ho_begin)
    void ho_setup();
    void ho_fill(int slot);                 // a slice around the grids (si_fill2; hoC stays 0 beside a coarser grid)
    void mbrun(long off, long n, std::initializer_list<int> slots);

    //  the refined patches (G 1; nhflow_amr::si_step with patches): every patch a grid after the blocks, coarse
    //  to fine.  The cells around the patches of a level (fill_stage, si_fill3, si_fillF: nhk_lvfill), the coarse faces next
    //  to the patches (si_hooks, si_match_faces, si_match_layers: nhk_lvmatch), the covered cells (restrict_surface,
    //  restrict_momentum: nhk_lvrest), the cells filled from a sibling at the end of the step (fill_out: nhk_mbfill)
    struct lvlist { long off=0, n=0, w=0; };
    std::vector<int> glev;                  // the level of every grid
    int maxlev = 0;
    std::vector<lvlist> lvf, lvo, lvr;      // per level 1 .. maxlev
    lvlist lvm;
    long offW = 0;                          // the weights of the children of the covered cells (F)
    bool lv_lists(const std::vector<int> &didx, std::vector<int> &LV, std::vector<int> &LO, std::vector<int> &LM,
                  std::vector<int> &LR, std::vector<double> &LW, std::string &err);
    void lv_fill(int l, int mode, std::initializer_list<int> slots);
    void lv_stage();                        // fill_stage of all levels, the ghost cells of the patches (bc_patch)
    void lv_match(int what);                // 0 the fluxes, 1 the faces of the eta system, 2 the layer transport, 3 ax, ay
    void lv_restrict();                     // the covered cells, the ghost cells of the native grid (halo0)
    void lv_out();
    bool lv_on() const {return maxlev>0;}
    void fill_state();                      // nhflow_amr::fill_level0 with bc_patch, and si_fillF
    void solve(lexer*,ghostcell*);          // the eta system of all grids (gsolve, ev_solve, else the host)
    //  single precision (N 60 1, 2): the V-cycles of the preconditioner of the eta system (reefamr::rsi_ras) on the
    //  REEFMG device of every grid (nhflow_device::srmg), the Krylov iteration of all grids on the host
    bool vdev = false;
    bool vcycles(std::vector<reefamr::rsi_vjob>&);
    long nvc = 0, nvcrows = 0;
    double tvc = 0.0;

    //  single precision (N 60 1, 2), without patches: the whole eta system of all level-0 grids on ONE REEFMG device
    //  (reefamr::rsi_kdev): the grids side by side in one level 0, apart by at least the coarsening of the hierarchy so
    //  that no coarse cell holds two grids (one V-cycle is the V-cycles of all grids: the preconditioner of rsi_ras),
    //  the cells around a grid that stand for cells of another grid read those in the operator of the Krylov solve
    //  (RMG_RS); BiCGStab with the scalars on the device (krylov_gpu).  REEF3D_NHFLOW_DEVICE_HOSTSOLVE: the host's
    struct kgrid { int n=0, x0=0, nx=0, ny=0; };
    reefmg_device *kmg = nullptr;
    std::vector<kgrid> kg;                  // the level-0 grids in the device (n: the index of dev)
    int klev = 0, kNX = 0, kNY = 0, ky0 = 0;
    //  krylov_gpu queues a batch of iterations before it first waits for the device; the queued ones past convergence
    //  still cost their launches (gated), a wait costs a round trip.  One record of the last 8 iteration counts for
    //  the first and for the later corrections; the batch is their least (REEF3D_NHFLOW_DEVICE_KBATCH: min, the
    //  default; last: the last count; a number: that many)
    //  the kinds: the first and the later corrections (ksolve), gsolve: 0 the first pass of the step, 2 the second, 3 the later
    //  passes of the wetting and drying
    int khist[4][8] = {{0}};
    int khn[4] = {0,0,0,0};
    int kpre = 1, kpost = 1;                // the sweeps of the V-cycle (REEF3D_NHFLOW_DEVICE_KSWEEPS=pre,post; validation 32)
    int kbatch_of(int kind) const;
    long ksi = 0, khh = 0, ksk = 0;
    long kring = 0, kopen = 0;              // the cells around the grids that read another grid; couplings to no cell
    long ksolves = 0, kits = 0, kfail = 0;
    double kt = 0.0, kworst = 0.0;
    double ktp[4] = {0.0,0.0,0.0,0.0};        // the rows and the residual into the device, coarsen, krylov_gpu, d out
    long kits1 = 0, kn1 = 0;                // the iterations and the number of the later corrections
    std::string kmsg;
    long kq(int X, int Y) const {return (X+1)*ksi + ((X+Y)&1)*khh + ((Y+1)>>1);}
    long klayout(lexer*);
    bool kbuild(lexer*, void *ext0, std::string &err);
    std::vector<std::pair<int,int>> krat;   // the coarsening of the levels (klayout)
    long klay0 = 0;                         // the bytes of level 0, in B at kB0 (0: not in B)
    long kB0 = 0;
    bool kinb = false;                      // level 0 is in B
    bool kshare = false;                    // one queue and one buffer for the step and the solve (nhflow_device::one_queue)
    std::string kbmsg;

    //  the eta system of all level-0 grids on the GPU alone (gsolve, single precision without patches): the rows of the own
    //  cells from the arrays of the grids into level 0 (nhk_krows), the Krylov solve of kmg from the residual of the start,
    //  the correction added to eta (nhk_kupd), the cells around the grids filled (S_ETI) and the ghost cells of the faces of
    //  the open water level set (nhk_kbcl), all queued; the host waits for the device before the solve and, with the wetting
    //  and drying iteration (A 537 1), after each pass for the new wet pattern.  The lists are made before the first solve
    //  (gfirst, glists), the wet pattern goes into the checkpoints (gwpat); REEF3D_NHFLOW_DEVICE_GSOLVE=0: the host's solve
    //  with kmg as before
    long gcap = 0, gbcap = 0;               // the room of the lists (create)
    long gI = 0, gT = 0, gBI = 0;           // in I: the entries (4 each), the table of the grids (8 each), the ghost cells (2)
    long gF = 0, gW = 0, gBV = 0;           // in F: the face factors (4 each), the wet pattern, the levels of the ghost cells
    long gn = 0, gnb = 0;                   // own cells, ghost cells
    long gN = 0, gR = 0;                    // in I: the neighbours of the entries (4 each), the reach of the dry islands
    long gW0 = 0, gP = 0, gS = 0;           // in F: the pattern of the pass before, the partial counts, the counts
    long gwdhost = 0;                       // passes whose dry islands the host settled (not all dry rows reached)
    int gstate = 0;                         // 0 the lists not made, 1 gsolve, -1 off
    std::vector<std::vector<int>> gown;     // per grid (index of dev): its own cells, i j and the entry
    struct gbcell { int n, i, j; };
    std::vector<gbcell> gbc;
    void glists(std::vector<reefamr::rsi_kgrid>&);
    void gfirst();
    bool gwpat(bool back);
    bool gsolve(lexer*);
    void gwet(lexer*, int pass, std::vector<int> &chg);
    long gsolves = 0, gits = 0, gpasses = 0, gfail = 0;
    double gt = 0.0;
    double gtp[5] = {0.0,0.0,0.0,0.0,0.0}; // the rows queued and the wait, the levels of the ghost cells, krylov_gpu, the update, the wet pattern
    double gr0 = 0.0;                      // the residual of the start of the first solve of the step
    std::string gmsg;

    //  the coupled system of eta and the pressure (A 520 > 0) of all level-0 grids (nhflow_device::nh_team_solve), as
    //  nhflow_amr::si_nh_solve: the columns around the grids and those they stand for (nhk_cfill), their places in I
    struct cring { int sn; long sq, sc; int dn; long dq, dc; };   // the source (sn -1: none) and the target: grid, slice, layers
    std::vector<cring> cr;
    std::vector<std::array<int,4>> cbox;    // the own columns of every grid (i0, j0, nx, ny)
    int cnlev = 0;                          // the levels of the multigrid
    //  the places of the lists of a solver with KB unknowns per column (cs[0] the coupled system, cs[1] the eta system alone)
    struct cset
    {
        int KB = 1;
        std::vector<std::array<long,2>> cl; // per level: the first entry of its list and their number
        long cL = 0, cT = 0;                // in I: the lists, the starts of the vectors and of the scalars per grid
        long oLI=0, oLT=0, oLF=0, oLC=0, oLD=0; // in I: the lists, the table of the grids; in F: the weights, the coefficients, the differences
        long endI = 0, endF = 0;            // the first places behind them
    };
    cset cs[2];
    bool c_boxes(lexer*, std::string &err);
    void c_attach(cset&, long at, long atF);
    void c_team(nhf_team&, int s);
    void nh_solve();
    //  ... with refined patches (nhflow_device_mb_lv.cpp): the lists of the patches, made with their places in the vectors of the
    //  solver before the memory is there (cl_lists), their places in I and F (cl_attach), the parts of the solve (cl_team)
    std::vector<int> clI;                   // the lists, one behind the other
    std::vector<double> clF;                // the weights of phi around the patches, of the children of the covered columns
    std::vector<lvlist> clc, clr, clp, cls; // per level: copies from patches of the same level, the columns around the patches, the
                                            // columns of the patches from the coarser level, the covered columns (w: their weights)
    lvlist cla, clm;                        // the coarse columns next to the patches, the coarse faces
    long clsrc=0, clw=0, clnf=0;            // the sources of phi and their weights, the coarse faces
    bool cl_lists(const std::vector<int> &didx, const std::vector<int> &LR, const std::vector<double> &LW, std::string &err);
    void cl_attach(cset&, long at, long atF);
    void cl_team(nhf_team&, int s);
    void cl_state();
    void cl_around(int what);
    bool haspat = false;                    // the memory holds the wet pattern of a solve (gsolve, ev_solve)
    //  the eta system of all grids and levels on the device alone (nhflow_device_mb_ev.cpp: the estimate of the coupled step, the
    //  two solves of the hydrostatic step), as reefamr::rsi_solve: the solver of the coupled system with one unknown per column
    //  (nhflow_device::ev).  REEF3D_NHFLOW_DEVICE_GSOLVE=0, or where it cannot be made (emsg): the host's
    bool lve = false;
    std::string emsg;
    long eM = 0;                            // in I: the kinds of the columns of all grids (nhk_cest ..)
    std::vector<long> eMn;                  // ... the first one of every grid
    long ecap = 0;
    long esolves = 0, eits = 0, epasses = 0, efail = 0;
    double et = 0.0, eworst = 0.0;
    double er0 = 0.0;                       // the residual of the start of the first solve of the step
    bool ev_attach(long at, long atF, std::string &err);
    bool ev_solve(lexer*);
    bool ev_wpat(bool back);                // the wet pattern to the CPU objects (the checkpoints), or from them
    template<class R> void c_around(int what);
    template<class R> void c_islands();

    //  the launches of every grid in one part of the step as one dispatch per kernel (nhf_rec; REEF3D_NHFLOW_DEVICE_NOBATCH:
    //  one per kernel and grid, as before)
    nhf_rec rec;
    bool batch = true;
    void grids(const std::function<void(int)> &f);
    long nlaunch_all() const;
    int ksolve(std::vector<reefamr::rsi_kgrid>&, bool rebuild, double tol, int maxit, double &rel);

    // the blocks with open faces (G 54, B 522: ioflow_amr_block): their boundary values from the host (nhflow_device::hbc)
    struct hostbc
    {
        int n = 0;                          // the grid
        std::vector<int> cols;              // the columns the boundary routines read or write (the edge cells, the ghost cells)
        std::vector<int> ghost;             // ... of them the ghost cells (the stage arrays, rkinflow_nhflow)
        std::vector<double> te;             // eta kept (fsfinflow_nhflow)
    };
    std::vector<hostbc> hb;
    void host_bc(hostbc&,int);
    void host_bc_ahead();                   // the boundary values of all blocks before the first launch of the step
    bool filled = false;                    // the cells around the grids hold the state since the end of the step before
    long nhbc = 0;
    double thbc = 0.0;

    long ssolves=0;
    double ssolve_t=0.0;
    long nl0 = 0;                           // the launches of the patches before the last regrid
    void counters(const nhflow_device_mb&, long launches);
    ghostcell *pgc=nullptr;
};

#endif
