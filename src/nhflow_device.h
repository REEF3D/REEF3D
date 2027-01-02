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

#ifndef NHFLOW_DEVICE_H_
#define NHFLOW_DEVICE_H_

#include"nhflow_device_waves.h"
#include <string>
#include <cstdlib>
#include <vector>
#include <map>
#include <functional>
#include <initializer_list>

class lexer;
class fdm_nhf;
class ghostcell;
class ioflow;
class solver;
class reefmg_device;
class nhflow_turbulence;
class nhflow_momentum_SI;
class slice;
struct nhf_host_par;

//  NHFLOW on a device (N 60): the explicit hydrostatic step (A 510 2/3,
//  A 520 0) on one rank, in single precision on the GPU.
//
//  The device holds the state - level, momenta, velocities, omega - in its
//  own arrays, with the layout of the CPU arrays of the rank, and runs every
//  stage of the step on them with the kernels of nhflow_device_kernels.h.
//  Between two outputs nothing comes back to the host but the maxima of the
//  time step and the level (wave gauges): the fields of fdm_nhf are filled
//  by pull() when an output is due (nhflow_device_runner.cpp).
//
//    N 60 1  Metal - the GPU of an Apple Silicon Mac (nhflow_device_metal.cpp,
//             in every macOS build)
//    N 60 2  reference - the same kernels in loops on the CPU, single
//             precision; for testing the device path on any machine
//    N 60 3  reference in double - the CPU step to round-off; tells a
//             difference of the scheme from one of the precision
//
//  The relaxation zones (B 98 2, B 99 1/2; ioflow::nhflow_device_zones): the
//  device evaluates the wave of the generation zone itself at the start of
//  a step (nhk_wtarget, the targets of iowave::nhflow_precalc_relax), the
//  level is relaxed in nhk_level (WL_relax), the velocities and momenta in
//  nhk_wrelax (U_relax, V_relax, W_relax); the host only hands over the
//  phase and the ramp of the step.
//
//  The ghost cells: the device does not know the boundary conditions.  At
//  the start it calls the ghost cell routines of the CPU (ghostcell::start4V,
//  start1V/2V/3V, start7S, gcsl_start4 with the values of gcval the CPU step
//  uses) on probe fields and takes from the result, for every ghost cell
//  they write, the cell it is copied from and the sign (and a constant):
//  a gather list the device applies where the CPU calls the routine.  The
//  walls, the bed and the top of the CPU, whatever they are, are so the
//  device's.  A routine that is not such a copy (an extrapolation, a value
//  that depends on the state) is refused.

//  arrays of the device in the block of numbers
enum nhf_array {NA_U=0, NA_V, NA_W,
                NA_UH0, NA_VH0, NA_WH0,         // momenta of the state at the start of the step ...
                NA_UH1, NA_VH1, NA_WH1,         // ... of the output of stage 1 ...
                NA_UH2, NA_VH2, NA_WH2,         // ... of stage 2 (RK3)
                NA_FXE, NA_FXU, NA_FXV, NA_FXW, // fluxes of the x-faces: continuity, U, V, W equation
                NA_FYE, NA_FYU, NA_FYV, NA_FYW, // ... of the y-faces
                NA_FZU, NA_FZV, NA_FZW,         // vertical fluxes of the three momenta
                NA_SXL, NA_SXR, NA_SYL, NA_SYR, // signal speeds (only with REEF3D_NHFLOW_DEVICE_CHECK)
                NA_OMF,                         // omega (faces in sigma, FIJK)
                NA_E0, NA_E1, NA_E2,            // eta of the three states
                NA_WL, NA_DET, NA_DEP,          // water depth of the current state, deta/dt of the stage, still water depth
                NA_DFX, NA_DFY,                 // still water depth of the faces (reconstruct_2D_WL)
                NA_DFXD, NA_DFYD,               // ... in the step: the depth of the wet side at a dry column (wetdry_fluxes)
                NA_ETS, NA_ETN, NA_ETE, NA_ETW, NA_DS, NA_DN, NA_DE, NA_DW,
                NA_CX, NA_CY,                   // WENO coefficients of the faces, 36 numbers per index
                NA_DXN, NA_DXP, NA_DYN, NA_DYP, NA_DZN, NA_DZP,
                NA_WVC,                         // the relaxation zones: the constants of the wave (nhk_wtarget) ...
                NA_ZRG, NA_ZRB, NA_ZPH, NA_ZET, // ... per zone column: relax4_wg, relax4_nb, k x, eta of the wave ...
                NA_TU, NA_TV, NA_TW,            // ... per cell of a zone column: u, v, w of the wave
                NA_ICP, NA_ICS, NA_ISS, NA_ITM, // ... an irregular wave: its components, the spatial phases, the times
                NA_BED, NA_ZP,                  // the bed, ZP (the sigma levels of the cells)
                NA_KS,                          // the roughness of the bed (A 519, nhflow_bcmom)
                NA_VISC, NA_EV,                 // the implicit diffusion (A 512 2): the viscosities of the cells ...
                NA_FU, NA_FV, NA_FW,            // ... F, G, H of the stage ...
                NA_XU, NA_XV, NA_XW,            // ... the solutions of the three systems
                NA_SIG, NA_SGX, NA_SGY, NA_SGXX,// the projection (A 520 2): sig, the metrics sigx, sigy, sigxx (F) ...
                NA_SGZ, NA_BX, NA_BY, NA_BXX, NA_BYY,   // ... sigz, the slopes and curvatures of the depth (slices) ...
                NA_EF, NA_EFB, NA_FK,           // ... the filtered level, its buffer, the coefficients of the filter ...
                NA_P, NA_PC, NA_RHS,            // ... the pressure, its correction, the right-hand side (F) ...
                NA_MP, NA_MN, NA_MS, NA_MW, NA_ME, NA_MT, NA_MB,   // ... the matrix (F)
                NA_KIN, NA_EPS, NA_KN, NA_EN,   // the turbulence model (A 560 1, 21, 2, 22): k, epsilon / omega, of the
                                                // time level ...
                NA_EV0, NA_EVH,                 // ... the eddy viscosity without the stabilisation, the horizontal one
                                                // (A 561) ...
                NA_PK, NA_PK0, NA_PKB,          // ... the production of k with EV, EV0, the buoyancy (A 566) ...
                NA_TQ,                          // ... the six extra stresses of QCR / EARSM (A 563, A 559), N each ...
                NA_WDH, NA_WDS,                 // ... the side wall distances of the SST F2 (A 564 2) and of A 567 5 ...
                NA_SOL,                         // ... SOLID (the distance to solids, sst_walldist) ...
                NA_TWD, NA_TWK, NA_TWU,         // ... of the wall-function cells: the wall distance, its roughness, the
                                                // tangential velocity ...
                NA_TX, NA_TX0,                  // ... the solution of a system, the field the solve starts from ...
                NA_TRX,                         // ... the factor of the relaxation zones of the cells ...
                NA_TC,                          // ... the constants (nhf_tci) ...
                NA_ZN,                          // ... ZN, the level of the state at the start of the step (the d->WL
                NA_WLN, NA_WLI,                         //     of the CPU in the stages before the last), the level of the stage input for the diffusion
                NA_ZBE, NA_ZBU,                 // the background of the zone columns (B 523): its levels, velocities
                NA_EBG, NA_EBF, NA_EDQ,         // the open edges (B 520 3-6): the background at the faces, its profile,
                                                // r(t) Q of a side ...
                NA_EDH,                         // ... the ghost level of the step (iowave::edge_h)
                NA_ECG,                         // ... the curvilinear grid: normals and lengths of the edge faces
                NA_FC,                          // the Coriolis parameter of the columns (W 211)
                NA_CG,                          // the geometry of the columns of the curvilinear grid (NHF_CG per column)
                // the semi-implicit step (A 510 12/13, nhflow_device_si.cpp; nhflow_momentum_SI): cell arrays ...
                NA_SU0, NA_SV0, NA_SW0,         // ... the momenta of t^n (UH0, VH0, WH0) ...
                NA_SUP, NA_SVP, NA_SWP,         // ... the output of the predictor (UHp, VHp, WHp) ...
                NA_SQX, NA_SQY, NA_SQXN, NA_SQYN,   // ... the layer face discharges of the step and of t^n ...
                NA_STX, NA_STY,                 // ... the layer transport ...
                NA_SQAX, NA_SQAY, NA_SRX, NA_SRY,   // ... the columns of the faces: the predictor, r = A^-1 1 ...
                NA_SUD, NA_SVD,                 // ... the cell predictor (UHD, VHD) ...
                NA_SE0, NA_SWL0,                // ... slices: eta0, WL0 ...
                NA_SHX, NA_SHY, NA_SQXS, NA_SQYS, NA_SQXNS, NA_SQYNS,   // ... the face depths, q, q^n ...
                NA_SGMX, NA_SGMY, NA_SGMC,      // ... the bed friction rates ...
                NA_SGX0, NA_SGY0, NA_SCX0, NA_SCY0, NA_SALX, NA_SALY,   // ... the face gradients of eta^n, alpha_f ...
                NA_SQXE, NA_SQYE, NA_SKX, NA_SKY, NA_SAX, NA_SAY,       // ... q^E, the dissipation, the coefficients ...
                NA_SBD, NA_SRW, NA_SETI,        // ... bdiag, rhsW, etaI ...
                NA_SWLB, NA_SETB,               // ... the copies of WL, eta for the flags of nhflow_fsf_f::wetdry ...
                NA_SGE,                         // ... the geometry of the columns (NHF_SG per column)
                NA_SRED,                        // ... the time step: per part of a row the maxima and limits (nhk_sred)
                NA_SBF, NA_SBN, NA_SBQ,         // ... the boundary faces: their geometry, the numbers of the step, its layers
                NA_SGF, NA_SGW,                 // ... the eta system on the GPU alone (si_gsolve): the face factors, the wet pattern
                NA_TLAU, NA_TLAV, NA_TLAW,      // ... the second-order time levels of one grid (tl2): the acceleration of the step ...
                NA_TLFX, NA_TLFY,               // ... the sources of the predictor ...
                NA_TLOM,                        // ... omega of the step before (omegaF layout) ...
                NA_TLMX, NA_TLMY, NA_TLHX, NA_TLHY,     // ... the face depths of the mass flux, of the step before (slices) ...
                NA_TLHC, NA_TLHE, NA_TLDT,      // ... the cells of the fourth-order stencils, eta of the estimate, deta/dt ...
                NA_TLWD,                        // ... the wall sides of the cells (4 per column) ...
                // the relaxation zones in the semi-implicit step (nhk_srz): the rates and the target of eta (4 per column), the
                // targets or the changes of UH, VH (cells), deta/dt without the damping (slice); per zone column -ln of the factors
                NA_RZS, NA_RZU, NA_RZV, NA_RZD, NA_RZG, NA_RZB,
                // the non-hydrostatic pressure in the semi-implicit step (A 520 > 0, nhflow_device_nh.cpp): slices ...
                NA_CWH, NA_CWO, NA_CAC, NA_CPW, NA_CDE, NA_CEP, // ... the depth at t^{n+1/2}, of t^{n-1}, the non-hydrostatic
                                                // columns, the wet area of the mass rows, eta^{n+1} - eta^n, eta^{n-1} ...
                NA_CWS, NA_CPH, NA_CPO, NA_CPG, NA_CCX, NA_CCY, // ... cells: w*, phi, phi of the step before, the extrapolated phi ...
                NA_CNX, NA_CNY,                 // ... the discharges of phi on the faces ...
                NA_CZN, NA_CMG,                 // ... sigma of the interfaces, the matrix, the levels and the vectors of the solve
                NA_HDX, NA_HDR, NA_HDP, NA_HDA, // ... the implicit horizontal diffusion of one grid (A 512 2, si_hdiff): the
                NA_HDF, NA_HDD, NA_HDS, NA_HDPS,    // vectors of the CG, the face coefficients, the diagonal, the scalars, the sums
                // the tracers and the density of the semi-implicit step (A 600, A 620; nhflow_device_tr.cpp): ...
                NA_TRC0, NA_TRC1,               // ... salinity, temperature ...
                NA_TRCO0, NA_TRCO1, NA_TRCX0, NA_TRCX1,     // ... the values at the start of a substep, of the flushed layers ...
                NA_TRFX0, NA_TRFX1, NA_TRFY0, NA_TRFY1,     // ... the face values ...
                NA_TRTX, NA_TRTY,               // ... the transport of the predictor of the density ...
                NA_TRWN0, NA_TRWN1, NA_TRWL0, NA_TRWL1,     // ... the depths of the step (slices) ...
                NA_TROM, NA_TRBV,               // ... omega of the transport (K+1 per column), the boundary values ...
                NA_TRMN0, NA_TRMN1, NA_TRMX0, NA_TRMX1,     // ... the ranges of the columns ...
                NA_TRKV,                        // ... the tracer diffusivity of A 623 ...
                NA_TRTH, NA_TRTC0, NA_TRTC1,    // ... the Thatcher-Harleman state ...
                NA_TRRED,                       // ... the ratio of the substeps per part of a row ...
                NA_TRRO, NA_TRBFX, NA_TRBFY, NA_TRBX, NA_TRBY,  // ... the density, its pressure gradient (faces, cells) ...
                NA_TRZB, NA_TRN2,               // ... the bed of the density, N^2 (A 623) ...
                NA_TRSV0, NA_TRSV1,             // ... the saved tracers (the predictor) ...
                NA_TRBIN, NA_TRCLP, NA_TRVIO,   // ... per column the inflow, the clipped mass, the clipped values ...
                NA_TRST, NA_TRGV,               // ... the sums of the log, the values of the gauges
                NA_VB, NA_VBW,                  // wave breaking (A 550; nhflow_device_brk.cpp): the breaking viscosity, its work array ...
                NA_AGE, NA_AGEN,                // ... the ages of the events, at the end of the last step (A 550 3) ...
                NA_ETF, NA_ETFW,                // ... deta/dt filtered over A 542 h, its work array ...
                NA_EX, NA_EY,                   // ... the slopes of the level of the stage input ...
                NA_BRR,                         // ... the results of nhk_brrow
                NA_XU0, NA_XV0, NA_XW0,         // the forces of CORAL's nets on the water (net_forces), cells: two sets, of the step
                NA_XU1, NA_XV1, NA_XW1,         // and of the one before
                NA_RED,                         // results of nhk_reduce
                NA_GC,                          // constants of the ghost cell lists
                NA_GT,                          // values of a list where a source is also a target
                NA_N};

//  arrays of bytes
enum nhf_byte {NB_F1=0, NB_F2, NB_F3, NB_F4, NB_F7, NB_DF,
               NB_DZ0,                          // the cells whose vertical slope the CPU sets to 0 (reconstruct_3D_z)
               NB_IO,                           // the projection: IO of the cells (0 wall, 1 inflow, 2 outflow edge)
               NB_SXOK,                         // ... the nodes where sigxx is formed (SOLID above and below, F)
               NB_RMG,                          // ... level 0 of the REEFMG device hierarchy of the solve (N 60 1/2)
               NB_SRMG,                         // ... level 0 of the hierarchy of the eta system of the semi-implicit step
               NB_WET, NB_DEEP, NB_FS1, NB_FS2, NB_FS4,
               NB_FSN,                          // flagslice4 < 0 (nhflow_drywall::cliff)
               NB_WTMP,                         // the new flags of nhflow_fsf_f::wetdry
               NB_DRY,
               NB_ZFL,                          // the flags of the zone columns (nhflow_device_waves::flag)
               NB_WALL,                         // the wall faces of the cells (A 519 2, nhflow_wall_faces)
               NB_WALLF,                        // the turbulence model: the wall-function cells ...
               NB_WETN,                         // ... WETN of the columns (0, 1; 2 for -1) ...
               NB_TFLAG,                        // ... a column was wetted (nhk_tpk, nhk_twet) ...
               NB_TSOL,                         // ... the horizontal faces of a cell at solids (nhflow_turb_solid)
               NB_TRMK,                         // the tracers on the multi-block grid: the fluid mask, also around a block
               NB_TROWN,                        // ... the own cells of the log (not the ring of the native grid)
               NB_HOM,                          // the cells for the fourth-order stencils (the own ones no patch covers)
               NB_BRF, NB_BRD, NB_BRZ,          // wave breaking: the flags, the detection / the onsets, the relaxation zones
               NB_N};

//  arrays of integers
enum nhf_int {NI_TOPK=0, NI_BEDK, NI_GL, NI_GW,
              NI_ZCI, NI_ZCJ,                   // i, j of the zone columns
              NI_ZIX,                           // per column of the grid: its zone column, -1 none
              NI_EDG,                           // the open edges: the edge cells (i, j, side) ...
              NI_EDM,                           // ... per side the method, B 525 Q given, B 513 profile ...
              NI_OFL,                           // ... the open faces of the fluxes (nhk_oflux, 5 numbers each)
              NI_PAIR,                          // the curvilinear grid: the ghost cells of the side walls (nhk_pair)
              NI_SBW,                           // the semi-implicit step: the boundary faces of the edges (10 numbers each) ...
              NI_SBC,                           // ... the cells with radiating faces (q, n, the faces)
              NI_TRF,                           // the tracers: the boundary face of an x-, y-face of a slice ...
              NI_TRG,                           // ... the cells of the gauges P 51 ...
              NI_TRC,                           // ... the boundary cells and their faces (5 numbers each)
              NI_CNB,                           // the coupled system (A 520 > 0): the boundary faces of the columns (4 each)
              NI_SGE,                           // the eta system on the GPU alone (si_gsolve): the cells (nhk_krows), the table
              NI_N};

//  the ghost cell lists: the routine of the CPU and its gcval
enum nhf_ghost {NG_U=0, NG_V, NG_W, NG_UH, NG_VH, NG_WH,
                NG_FXE, NG_FXU, NG_FXV, NG_FXW,
                NG_FYE, NG_FYU, NG_FYV, NG_FYW,
                NG_FZU, NG_FZV, NG_FZW,
                NG_ETA, NG_DET, NG_OMF,
                NG_P,                           // the pressure and its correction (start7P 540)
                NG_WET,                         // the wet and deep flags (gcsl_start4Vint 50, a byte slice)
                NG_KIN,                         // k (start20V 20)
                NG_EPS,                         // epsilon / omega (start30V 30)
                NG_EVT,                         // the eddy viscosities and the extra stresses (start24V 24)
                NG_N};

class nhflow_device_backend
{
public:
    virtual ~nhflow_device_backend(){}

    //  "Metal GPU Apple M3 Max", "reference (CPU, single precision)"
    virtual std::string name() const=0;

    //  32 or 64: the size of a number in the arrays
    virtual int bits() const=0;

    //  the numbers in half precision (nhf_h of nhflow_device_kernels_nh.h) in the place of one number of the arrays
    virtual int half_div() const {return 1;}

    //  the three blocks of zeroed memory: numbers (bits()), bytes, integers; false with a message
    virtual bool alloc(long nf,long nb,long ni,void *&F,unsigned char *&B,int *&I,std::string &err)=0;

    //  queue a kernel
    virtual void launch(int kernel,const nhf_host_par &P)=0;

    //  queue n launches of one kernel as one (the grids of the multi-block grid, every one its parameters and work items;
    //  nhf_rec): by default one by one; Metal runs them in one dispatch (the kb_ entries)
    virtual void launch_batch(int kernel,const nhf_host_par *const *P,int n)
    {
        for(int m=0; m<n; ++m)
        launch(kernel,*P[m]);
    }

    //  called first by sync() and flush(): the launches nhf_rec holds back go to the device before
    std::function<void()> pre;

    //  the dispatches the device ran (a batch of launches counts once)
    long dispatches() const {return ndisp;}

    //  the launches from now on in the queue of the REEFMG devices, in the order of the commits of both: a solve then
    //  needs a flush() before it, no sync().  false: the device keeps its own queue (sync() before a solve)
    virtual bool share_queue() {return false;}

    //  the buffer object of the bytes B (Metal: the MTLBuffer), for reefmg_device::use_buffer
    virtual void* bytes_buffer() {return nullptr;}

    //  wait for everything queued; false with a message if the device failed
    virtual bool sync(std::string &err)=0;
    //  the launches so far start on the device, without waiting for them
    virtual void flush() {}
    //  the launches so far start (flush), and a wait for them alone: launches queued after mark() may still run
    virtual long mark() {flush(); return 0;}
    virtual bool wait(long m, std::string &err) {(void)m; return sync(err);}

    //  the kernels of the solver of the coupled system for one unknown per column (the launches with knoz 0: the eta system of
    //  the refined grids, nhflow_device_mb_ev.cpp); false with a message if the device cannot have them
    virtual bool scalar_kernels(std::string &err) {(void)err; return true;}

    //  seconds the device was busy; 0 where not measured
    virtual double busy() const {return 0.0;}

    //  Metal with REEF3D_NHFLOW_DEVICE_PROFILE=1: every launch committed and timed on its own (slow, for analysis
    //  only); the GPU time per kernel, per step of steps steps
    virtual std::string profile_report(double steps) const {return "";}

protected:
    long ndisp=0;
};

//  the launches of the grids of the multi-block grid held back while every grid queues the same part of the step
//  (nhflow_device_mb::grids): then the launches of one kernel of all grids go to the device as one (launch_batch), every
//  grid's launches in their order.  Within such a part a grid reads and writes only its own arrays (the fills between the
//  grids come after it), so the order between the grids does not matter.  A sync or flush of the device first sends what
//  is held back (nhflow_device_backend::pre).  One dispatch per kernel instead of one per kernel and grid: the
//  dispatches of a small grid cost more than its work (the Tagus: 1300 of about 8 us per step, validation 35)
struct nhf_rec
{
    bool on=false;
    nhflow_device_backend *be=nullptr;
    std::vector<std::vector<int>> qk;               // per grid: the kernels held back,
    std::vector<std::vector<double>> qp;            // their parameters (nhf_host_par, as numbers: it is incomplete here)
    long batches=0, held=0;
    void flush();
};

#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
#define REEF3D_NHFLOW_METAL 1
//  knoz: the layers of the grid (the unknowns per column of the coupled system, a constant of the compilation)
nhflow_device_backend* nhflow_device_metal_create(std::string &err,int knoz=0);
#else
#define REEF3D_NHFLOW_METAL 0
#endif

//  several grids in one memory of the device (the multi-block grid, nhflow_device_mb.cpp): one backend and one F, B, I for
//  all, every grid its part.  Pass 1 (sizing) records the sizes of the grids (the devices are not made), pass 2 gives each
//  its part: the offsets of a grid are those of the whole memory, so that a kernel can read one grid and write another.
//  jobs of the host on arrays of n numbers, in threads if they are large
void nhf_jobs(const std::vector<std::function<void()>> &J, long n);

//  the lists that the constructor of nhflow_device finds by running the boundary routines of the CPU (probe, pair_list): they
//  depend on the grid alone, and for a large grid they take most of the time of the constructor
struct nhf_probes
{
    std::vector<long> gn, gnt;
    std::vector<int> gtwo, ofl, pairs, pair_lev, rivs, gwx, gwy;
    std::vector<char> ofmark;
    std::vector<std::vector<int>> l;
    std::vector<std::vector<double>> c;
};

struct nhf_arena
{
    std::map<long,nhf_probes> probes;       // of the grids (key: the number of the grid made next, -1 none)
    long key=-1;
    long gF=0, gB=0, gI=0;          // the end of the part of the grids, behind it the lists of nhflow_device_mb ...
    long cF=0, cB=0, cI=0;          // ... and the end of the memory
    nhflow_device_backend *be=nullptr;
    bool sizing=true;
    long nF=0, nB=0, nI=0;          // pass 1: the sums; pass 2: the parts given out
    void *F=nullptr;
    unsigned char *B=nullptr;
    int *I=nullptr;
    // the coupled system of eta and the pressure: the columns of the solver of the grid made next (i0, j0, nx, ny: its own
    // ones), the levels of the multigrid of all grids
    int cbox[4]={0,0,0,0};
    int cnlev=0;                    // (-1: a refined patch, its columns alone)
    bool clv=false;                 // refined patches: one more vector (nh_precond)
    bool ceta=false;                // ... and the solver of the eta system alone (nhflow_device::ev)
};

//  the grids of one coupled solve of eta and the pressure (nhflow_device_nh.cpp): one grid, the level-0 grids of a multi-block
//  grid, or these and the refined patches (nhflow_device_mb)
class nhflow_device;
struct nhf_team
{
    std::vector<nhflow_device*> g;
    std::vector<lexer*> p;
    std::function<void(const std::function<void(nhflow_device&,lexer*)>&)> each;   // the launches of f of all grids
    std::function<void(int l, int v)> fill;             // vector v of level l: the columns around the grids from those they stand for
    std::function<void()> state;                        // eta, its change and phi of the grids: the same
    std::function<void()> ext;                          // phi extrapolated to the step: the same (the fourth-order operators)
    std::function<void(int slot, int n, int form)> gsum;// the scalars slot .. slot+n of all grids: the sum (form 1: the second the largest)
    std::function<void()> islands;                      // the groups of dry columns over all grids (nh_islands)
    std::function<void(int what)> around;               // the host: 0 the wet pattern, 1 the hydrostatic columns around the grids
    // with refined patches (maxlev > 0; g: the level-0 grids first, then the patches coarse to fine; nhflow_device_mb_lv.cpp)
    int maxlev = 0;
    std::function<void(int l, const std::function<void(nhflow_device&,lexer*)>&)> eachl;      // the grids of level l
    std::function<void(int v)> covered;                 // vector v: the covered columns the mean of their children, finest level first
    std::function<void(int v)> zero;                    // ... the covered columns 0 (they have no row)
    std::function<void(int l, int v, int what)> ring;   // ... the columns around the patches of level l: 1 from patches of the same
                                                        // level, 2 from the coarser level, 3 both
    std::function<void(int l, int v)> prolong;          // ... the columns of the patches of level l from level l-1
    std::function<void()> coef;                         // the coefficients of the faces next to the patches
    std::function<void(int v, int w, int form)> match;  // the product w = A v of the coarse columns there with the fine discharges
    std::function<void()> faces;                        // the discharges of the state there
};

class nhflow_device
{
public:
    //  why N 60 cannot run this case; empty if it can.  After the initialisation of NHFLOW
    //  mb: a grid of the multi-block grid (nhflow_device_mb)
    static std::string unsupported(lexer*,fdm_nhf*,ioflow*,bool mb=false);

    //  the backend of N 60, the arrays, the static fields and the ghost cell lists; err if not available
    nhflow_device(lexer*,fdm_nhf*,ghostcell*,ioflow*,std::string &err,nhflow_turbulence *pturb=nullptr,nhf_arena *ar=nullptr);
    static nhflow_device_backend* make_backend(lexer*,std::string &err);

    //  the projection (A 520 2): the solver of the CPU and its ghost cells, for the solve on the host (set before
    //  every step)
    void set_solver(ghostcell *g, solver *s) {hpgc=g; hsolv=s;}
    void set_dsolver(solver *s) {dsolv=s;}   // the implicit momentum diffusion on the host (N 60 3)
    ~nhflow_device();

    bool ok() const {return be!=nullptr;}
    std::string name() const;

    //  the state of fdm_nhf to the device: eta, WL, UH, VH, WH, U, V, W, omega
    void push(lexer*,fdm_nhf*);

    //  one time step p->dt (queued): stages() stages of SSP-RK2/RK3
    void step(lexer*);

    //  waits for the device; the maxima of the state (0 |U|, 1 |V|, 2 |W|, 3 WL, 4 |omega|), dry: a cell fell below
    //  A 544 in the step.  False if the device failed or the state is not finite
    bool reduce(double *mx,bool &dry,double &wlmin);

    //  the state of the device to fdm_nhf: all: eta, WL, detadt, UH, VH, WH, U, V, W, omegaF; otherwise the slices
    //  (eta, WL, detadt) only
    void pull(lexer*,fdm_nhf*,bool all);
    bool nopress = false;         // ... without the pressure for the output (for a regrid, nhflow_device_mb::pull)

    //  REEF3D::CORAL (Z 40) beside the device.  net_forces: before a step, the forces of its nets on the water
    //  (momentum_sink) to the device; the first stage takes those of the step before, the others the new ones, as the CPU
    //  step (forcing() after the momentum of a stage).  points: after a step, the level and the velocities in the columns
    //  around the points xyz (3 values each) to fdm_nhf, for the sampling of its kinematics
    bool nets() const {return xnets;}
    void net_forces(lexer*,fdm_nhf*,ghostcell*);
    void points(lexer*,fdm_nhf*,const std::vector<double> &xyz);

    //  REEF3D_NHFLOW_DEVICE_CHECK: the arrays of the device against the CPU step (the stage 1 output, the fluxes of the
    //  last stage), the largest difference of each
    void check(lexer*,fdm_nhf*,double *UH1,double *VH1,double *WH1,double *WL1,std::vector<std::pair<std::string,double>>&);

    double busy_time() const;
    //  REEF3D_NHFLOW_DEVICE_PROFILE=1 (Metal): the GPU time per kernel; with REEFMG_DEVICE_PROFILE=1 that of the solve
    std::string profile_report(double steps) const;
    double wait_time() const {return twait;}
    double lateral_time() const {return tlat;}
    long launches() const {return nlaunch;}
    //  the multi-block grid: the launches of this grid held back by rec (on) as lane lane
    nhf_rec *rec=nullptr;
    int lane=0;
    long syncs() const {return nsync;}
    long memory_bytes() const {return bytes;}
    int ghost_entries() const;
    //  ... of them the ones the step runs (the layers above and below the columns no kernel reads left out)
    long ghost_entries_step() const;
    long zone_columns() const {return nz;}
    const std::string& failure() const {return fail;}
    double dxmin() const {return dxm;}
    double dxmin_x() const {return dxm_x;}   // of the two horizontal directions (nhflow_timestep::limit_xy)
    double dxmin_y() const {return dxm_y;}
    //  the turbulence model of the device: 0 none, 1 k-epsilon, 2 k-omega
    int turbulence_model() const {return tm;}

private:
    void stage(lexer*,int s);
    void wave_targets(lexer*, double t);  // at the time t
    void ghost(int g,int a,bool rest=false,long off=0);   // off: a sub-array of a (the extra stresses)
    void ghosts(const int *g,const int *a,int m);         // the lists g[] on the arrays a[], up to six in one launch
    //  a byte slice (NB_WET, NB_DEEP) with the list NG_WET
    void ghostb(int b);
    //  nhflow_fsf_f::wetdry after the level of a stage (A 540 1): Eo the level of the output, UHi .. the momenta of the
    //  input
    void wetdry(int Eo, int UHi, int VHi, int WHi, int WLa=NA_WL, bool fluxes=true);
    void wallp(int f,int e,int dd,int first,int n);

    //  the tides and currents (B 510-514, B 520-525, B 530; nhflow_device_kernels_edge.h): every step the background of
    //  the zones and the edges (and with B 530 the wave), the ghost cells of the open edges at the start of the step,
    //  the ghost level of the open edges in a stage, the fluxes of their boundary faces (part 0, 1)
    nhflow_device_waves wv;
    long ne=0;                    // the edge cells
    bool zbg=false;               // a zone column with a background
    bool fcon=false;              // the Coriolis force (W 211)
    bool curv=false;              // the curvilinear grid (G 50)
    std::vector<int> pairs;       // its side walls: ghost cell, source, column of the face, 1 i-face 2 j-face (nhk_pair)
    std::vector<int> pair_lev;    // ... the first entry of every pass of nhk_pair and the end
    std::vector<int> rivs;        // the river outflow (B 60, a block with G 54 2): cell, cell before, column, 0 (nhk_rivout)
public:
    double riv_uo = 0.0;          // ... its mean outflow velocity (p->Uo of the block, set by the host each step)
    double riv_dt = 0.0;          // ... the time step
private:
    void pair(int u,int v);
    bool pair_list(lexer*,std::string&);
    std::vector<int> ofl;         // the open faces: face, ghost cell of the state, its column, the column of the depth, x 0 y 1
    std::vector<char> ofmark;     // ... per face of the probes: 1 an open x-face, 2 an open y-face
    void background(lexer*);
    void wave_consts(const nhflow_device_waves &zw);
    void edges(lexer*);
    void edgewl(int Eo, int WLa=NA_WL);
    void oflux(int part,int Eo);
public:
    //  the edge mass balance (B 529): the continuity fluxes and the level of the device to fdm_nhf
    void balance(lexer*,fdm_nhf*);

    //  the semi-implicit step (A 510 12/13, A 520 0; nhflow_device_si.cpp): why the device cannot run the step of this
    //  case (empty if it can), the CPU object of the step (the eta solve on the host, the check mode), the state of the
    //  CPU object to the device (the check mode: the face discharges and the transport of the step before), the device
    //  against the CPU step (intermediate arrays of the last pass)
    static std::string si_unsupported(lexer*,fdm_nhf*,bool mb=false);
    bool si_attach(lexer*,fdm_nhf*,ghostcell*,nhflow_momentum_SI*,std::string &err);
    void si_push(lexer*);
    void si_pull(lexer*);        // ... and back to it (the checkpoints)
    void si_check(lexer*,fdm_nhf*,std::vector<std::pair<std::string,double>>&);
    bool si_on() const {return si!=nullptr;}
    //  after reduce(): the maxima of nhflow_timestep_SI (|U|, |V|, |W| of the wet cells, the water depth) and its smallest
    //  advective and viscous limits
    void si_maxima(double &um,double &vm,double &wm,double &hm,double &cadv,double &cvis);
private:
    void run(int kernel,nhf_host_par &H);
    void cells(nhf_host_par &H,int i0,int i1,int j0,int j1,int k0,int k1);
    void columns(nhf_host_par &H);
    template<class R> void put(int a,const double *v,long n);
    template<class R> void get(int a,double *v,long n) const;
    template<class R> void put_all(lexer*,fdm_nhf*);
    template<class R> void get_all(lexer*,fdm_nhf*,bool all);
    void around(lexer*,const std::vector<double> &xyz,int w,std::vector<int> &c) const;
    template<class R> void get_points(lexer*,fdm_nhf*,const std::vector<int> &c);
    template<class R> void put_nets(const std::vector<double> *x);
    bool xnets = false;
    int xset = 0;                                // the set of the step (NA_XU0 + 3 xset)
    bool xfirst = true;
    std::vector<double> xfo[3], xpt;             // the forces of the nets on the cells (0 between two calls), their points
    std::vector<std::pair<int,int>> xce[2], xcn; // the cells of the two sets that are not 0
    std::vector<int> xco;
    bool probe(lexer*,ghostcell*,int g,std::string &err);
    fdm_nhf *pd=nullptr;          // (the probes: the state of the pressure of the walls)
    ioflow *pflow=nullptr;        // the relaxation zones: the phase and the ramp of a step
    bool nh=false;                // the projection (A 520 2)
    bool dif=false;               // the implicit momentum diffusion (A 512 2, nhflow_idiff)
    bool dfuse=false;             // ... its rows straight into level 0 of the REEFMG hierarchy (else the solve on the host)
    solver *dsolv=nullptr;        // ... the solver of the CPU (N 60 3, or no REEFMG device)
    long dsolves=0, diters=0;     // ... the device solves and their iterations
    int dsweeps=2;                // ... the preconditioner: zebra sweeps of vertical lines on the fine level (REEF3D_NHFLOW_DEVICE_DSWEEPS)
    int dbatch=1, pbatch=2;       // the iterations krylov_gpu queues at first, for the diffusion and the projection
    double dworst=0.0;
    void diffuse(lexer*,const nhf_host_par &H,int UHi,int VHi,int WHi,int UHo,int VHo,int WHo);

    //  the turbulence model (A 560 1, 21, 2, 22; nhflow_device_kernels_turb.h): the step at the start of the time step
    //  (nhflow_k*_IM1::start), the solve of the k (c 0) or epsilon / omega (c 1) system, the arrays of the model on the
    //  host (nhflow_turbulence::device_arrays)
    int tm=0;
    bool tqon=false;              // the extra stresses (QCR A 563, EARSM A 559)
    void turbulence(lexer*);

    //  wave breaking (A 550 1, 3; nhflow_device_brk.cpp, nhflow_device_kernels_brk.h): brk_unsupported why the device cannot
    //  run the breaking model of this case, brk_ini the relaxation zones, brk_slope the slopes of the level of the stage
    //  input, breaking the viscosity of stage s (nhflow_breaking::breaking), Eo the level of the output
    static std::string brk_unsupported(lexer*);
    void brk_ini(lexer*);
    void brk_slope(lexer*,int Ei);
    void breaking(lexer*,int s,int Eo);
    bool brk=false;
    bool brks=false;             // ... with the slopes (A 550 1 with A 551 2, 3; A 582)
    void tsolve(lexer*,const nhf_host_par &H,int c);
    double *tkin=nullptr, *teps=nullptr, *tkn=nullptr, *ten=nullptr, *ttq[6]={nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
    int *twetn=nullptr;
    long tsolves=0, titers=0;
    double tworst=0.0;
    int tbatch=1;
    double ttol=1.0e-6;           // the relative residual of the solves of the turbulence model (REEF3D_NHFLOW_DEVICE_TTOL)
    int sgh=1;                    // the half width of the filter of sigma_update (nhflow_filter)
    ghostcell *hpgc=nullptr;      // the projection: the solve on the host (set_solver)

    // the open sides of a coast (iowave_nhflow_lateral.cpp): the host relaxes their columns (lci, lcj; lz: zone, else
    // only read, the strips next to the zones) and sets the ghost cells of their edges
    std::vector<int> lci, lcj;
    std::vector<unsigned char> lz;
    double tlat=0.0;              // time of the host in them
    void lateral_start(lexer*);
    void lateral_level(lexer*, int Eo);
    void lateral_vel(lexer*, int UHo, int VHo, int WHo);
    template<class R> void lateral_columns(lexer*, int a, double *v, bool in, bool zone);
    void lateral_sync(lexer*);
    solver *hsolv=nullptr;
    std::vector<double> hpc;      // ... its correction
    std::vector<double> hrows;    // REEF3D_NHFLOW_DEVICE_CHECK: the rows of the last solve
    bool chk_rows = getenv("REEF3D_NHFLOW_DEVICE_CHECK")!=nullptr;
    void sigma(lexer*,int Ei);    // the sigma metrics of the stage input
    void project(lexer*,int UHo,int VHo,int WHo,double alpha);
    void vel_arrays(int *a,int UHo,int VHo,int WHo) const;  // the ten arrays of velcalc (nhk_vel, nhk_momv, nhk_pvelv)
    void host_solve(lexer*);
    void device_solve(lexer*);

    //  the solve on the device (N 60 1/2): a REEFMG device hierarchy (reefmg_device.h) whose level 0 lies in B at
    //  rmgoff (page aligned), BiCGStab in single precision preconditioned by V-cycles, to the relative residual ptol
    reefmg_device *rmg=nullptr;
    int rmglev=0;
    long rmgoff=0;
    long rmgsk=0, rmgsi=0, rmghh=0;
    long rmgaoff[64]={0};
    double ptol=1.0e-4;
    int pmaxit=50;
    //  the Krylov solve with the scalars on the host and a wait at every dot product (reefmg_device::krylov), not
    //  on the device (krylov_gpu)
    bool khost = getenv("REEF3D_NHFLOW_DEVICE_HOSTKRYLOV")!=nullptr;
    // fused launches of the explicit step (several ghost cell lists, nhk_mom + nhk_vel, nhk_pvel + nhk_vel, nhk_rmgback +
    // nhk_padd); REEF3D_NHFLOW_DEVICE_UNFUSED=1: one launch each, as before (timing; the same numbers)
    bool fuse = getenv("REEF3D_NHFLOW_DEVICE_UNFUSED")==nullptr;
    // the coarse levels and factorisations of the pressure hierarchy from the first stage of the step in its later
    // stages, while no column is dry (with wetting and drying the active rows change between the stages); BiCGStab
    // keeps the rows of the stage; a solve that misses its tolerance is done again with a new hierarchy, and one that
    // needs over one iteration more than the solve of the first stage turns the lag off for the next 20 steps; not
    // while the diffusion or the turbulence model solve on the same device in between
    // (REEF3D_NHFLOW_DEVICE_PLAG=0: a new hierarchy at every solve, as before)
    bool plag = getenv("REEF3D_NHFLOW_DEVICE_PLAG")==nullptr || atoi(getenv("REEF3D_NHFLOW_DEVICE_PLAG"))!=0;
    long plagre=0;          // solves done again with a new hierarchy
    long pdiv=0;                 // pressure solves that ended above their start
    bool rmgother=true;     // the REEFMG device holds the factorisation of another system (diffusion, turbulence model)
    int plagit=0;           // the iterations of the solve of the first stage
    int plagwait=0;         // steps without the lag after a solve that needed more iterations with it
    // the launches of the step in the queue of the REEFMG devices, no wait before a solve (REEF3D_NHFLOW_DEVICE_ONEQUEUE=0: not).
    // Only where the REEFMG device binds the buffer of B itself (reefmg_device::use_buffer): with a second buffer around the
    // same memory Metal does not order the launches of the two, and the solve read rows not yet written (validation 52)
    bool qshare=false;
    static bool one_queue();    // on (REEF3D_NHFLOW_DEVICE_ONEQUEUE=0: not)
    static bool early();        // the launches of a predictor stage committed at its end (REEF3D_NHFLOW_DEVICE_EARLY=0: not)
    void before_solve();    // the launches so far on their way before a REEFMG solve
    bool anydry=true;       // a dry column at the end of the step before (reduce)
    int pstage=0;           // the stage of the step
    bool rmgfuse=false;     // nhk_pmat writes the rows into level 0 of the hierarchy (no nhk_rmgrows)
    long psolves=0, piters=0;
    double pworst=0.0;
    std::string rmgmsg;
public:
    std::string solve_info() const;
private:
    //  the semi-implicit step: the CPU object, its passes and stages, the boundary faces, the solve on the host
    nhflow_momentum_SI *si=nullptr;
    ghostcell *spgc=nullptr;
    fdm_nhf *sd=nullptr;
    int srk=2;
    long sbw=0;                   // the boundary faces of the edges
    long sbc=0;                   // ... the cells with radiating faces (their part of bdiag)
    // the eta system on the device (N 60 1/2): a REEFMG hierarchy with one layer (BiCGStab in single precision with V-cycles)
    // for the correction of the guess; the Newton iteration of the wetting and drying on the host (si_eta2D)
    reefmg_device *srmg=nullptr;
    int srmglev=0;
    long srmgoff=0, srmgsk=0, srmgsi=0, srmghh=0;
    long srmgaoff[64]={0};
    std::string srmgmsg;
    double stol=1.0e-6;
    long sdsolves=0, sditers=0;
    long sdbatch[3]={1,1,1};            // the iterations queued before the first wait: the first pass of the step, the second, a later
                                        // pass of the wetting and drying (as many as the last solve of the kind needed)
    double sdworst=0.0;
    int si_wetdry(lexer*,int itmax,int &dry);
    //  the eta system on the GPU alone (as nhflow_device_mb::gsolve): the rows of the cells into level 0 of srmg
    //  (nhk_krows), the Krylov solve, the correction added to eta (nhk_kupd), all queued; with the wetting and drying
    //  iteration the host waits after each pass for the new wet pattern (si_eta2D::wd_update).  REEF3D_NHFLOW_DEVICE_GSOLVE=0:
    //  the rows on the host as before (si_wetdry)
    bool sgalloc=false;                 // the lists have memory (single precision, srmg, one grid)
    int sgstate=0;                      // 0 the lists not made, 1 si_gsolve, -1 off
    long sgn=0;                         // cells
    long sgsolves=0, sgpasses=0, sgfail=0, sgwdhost=0;
    int spre=1, spost=1;                // the sweeps of the V-cycle (REEF3D_NHFLOW_DEVICE_KSWEEPS=pre,post, as the blocks)
    int sipass=0;                       // the pass of the step (0 the estimate)
    double sgr0=0.0;                    // the residual of the start of the first solve of the step
    bool sgfloor=true;                  // the stop at N 44 |b| (REEF3D_NHFLOW_DEVICE_SFLOOR=0: stol of the start only)
    bool sgallwet=false;                // every cell wet in the pattern of the last solve
    long sgquick=0;                     // passes whose pattern the host found all wet without the kernels of the pattern
    std::string sgmsg;
    bool si_glists(lexer*);
    bool si_gsolve(lexer*,int itmax,int &dry,int &passes);
    bool si_allwet(long ub) const;
    //  A 512 2 on one grid: the implicit horizontal diffusion of the predictor (nhflow_momentum_SI::hdiffusion_implicit)
    bool hdon=false;
    bool stl=false;              // the second-order time levels (tl2 of the CPU object) ...
    bool tlh=false;              // ... or of a refined grid with the non-hydrostatic pressure (tp2): of them the depths and omega at t^{n+1/2}
    bool tlini=false;            // ... omega of the step before exists ...
    bool sblk=false;            // ... a grid of nhflow_device_mb (without the fourth-order operators, as the CPU)
    bool scvn=false;            // ... one curvilinear grid that is not orthogonal (cvE): the non-orthogonal part of the gradients
    void si_dry_level(lexer *p);                 // eta of the solve as the level of the explicit gradient terms (dry_level)
    void si_curv_corr(lexer *p, bool rhs);       // curv_corr_update
    bool houx=false, houy=false; // ... uniform spacing in x, y: the fourth-order operators
    void si_omega(const nhf_host_par &H, int det);
    // the relaxation zones of the step (nhflow_momentum_SI::rz_targets, relax): szon 0 none, 1 after the solve (A 505 0), 2 in
    // the step (A 505 1); szg, szb the factors of the zones of one reference step, szf the exponent they are on the device for
    int szon=0;
    double szf=-1.0, szfb=-1.0;      // ... of the generation zone and of the beach
    std::vector<double> szg, szb;
    void si_zones(lexer*);
    void si_zone_run(const nhf_host_par &H, int form);
    void si_relax(lexer*, const nhf_host_par &H);

    // the non-hydrostatic pressure in the semi-implicit step (nhflow_device_nh.cpp)
    struct nh_level {int nx=0, ny=0, rx=1, ry=1, par=0; long D=0, O=0, V=0, b=0, x=0, H=0, S=0;};   // (par: the colour of column (0,0); H, S: O in half precision, its scales)
    bool cnh=false;              // A 520 > 0 with the semi-implicit step of one grid ...
    bool chist=false;            // ... a step before exists (the extrapolation of the start) ...
    static const int cm=16;      // ... the vectors of FGMRES before a restart ...
    std::vector<nh_level> cl;
    // the smoother in half precision (single precision, more than one unknown per column; REEF3D_NHFLOW_DEVICE_HALF=0: not)
    bool chalf=false;
    std::vector<long> cV, cZ;
    long czero=0, cpart=0, csc=0, cparts=0, cW=0;
    static const int cnv=2*cm+4; // ... the vectors b, x, V, Z and one more (cvec -2 .. 2 cm+1)
    double cy[4]={0.0,0.0,0.0,0.0};
    std::vector<char> clag;      // ... the kind of the columns when the hierarchy was built
    bool cfresh=false, cwasfresh=false;
    int clagc=0, clagit=0, cit1=0;
    double clagdt=0.0, ctime=0.0, cworst=0.0;
    long csolves=0, cpasses=0, siters_nh=0, creb=0, cnconv=0;
    long nh_levels(lexer *p, const nhf_arena *ar, long KB, long o);
    // the solver once more with one unknown per column: the eta system of the refined grids alone (nhflow_device_mb_ev.cpp).
    // nh_swap exchanges the members of the solver for these and back
    struct nh_store
    {
        std::vector<nh_level> cl;
        std::vector<long> cV, cZ;
        long czero=0, cpart=0, csc=0, cparts=0, cW=0, creb=0;
        bool cfresh=false, cwasfresh=false, chalf=false;
        int csolve=0, cnb=1;
        int clast[4]={0,0,0,0};
    };
    nh_store ev;
    int cnb=0;                                              // the unknowns of a column: 0 K+1, 1 the eta system alone
    long epw=0;                                             // ... its wet pattern, one number per column (in NA_CMG)
    void nh_swap();
    static int nh_nlevels(lexer *p, const int box[4]);      // the levels a grid needs down to 2 x 2 columns
    static void nh_spacing(lexer *p, double &hx, double &hy);
    int ci0=0, cj0=0;                                       // the first column of the solver
    void nh_attach(lexer *p);
    void nh_run(int kernel, int l, std::initializer_list<long> a, long n, int form=0, int col=0, int first=0, int slot=0);
    void nh_build();
    static void nh_vcycle(nhf_team &T, int vb, int vx);
    static void nh_precond(nhf_team &T, int vb, int vx);
    static void nh_product(nhf_team &T, int v, int w, int form);
    void nh_sum(int n, int form, int slot);
    double nh_scalar(int m) const;
    long cvec(int v) const {return v==-9 ? czero : (v==2*cm+1 ? cW : v==-1 ? cl[0].b : (v==-2 ? cl[0].x : (v<=cm ? cV[v] : cZ[v-cm-1])));}
    static int nh_krylov(nhf_team &T, double r0, double beta, double stop, bool refresh, bool ahead, double &res);
    static void nh_ahead(nhf_team &T, bool refresh);         // the first iteration before the residual of the start is known
    bool cmat=false;                                        // the blocks of a solve before are in the memory
    int csolve=0;                                           // the solve of the step (nco)
    int clast[4]={0,0,0,0};                                 // the iterations of the solves of the step before (what is queued ahead)
    static void nh_team_solve(nhf_team &T, int nco);
    void nh_begin(lexer *p, const nhf_host_par &H, int nco);
    int cteam=0;                                            // the place in the team of the solve
    std::vector<char> cown;                                 // several grids: the own columns (empty: all)
    // the non-orthogonal part of the face gradients: one grid cvE, the blocks A 539 1 (nhflow_momentum_SI: cvN)
    bool sicorr(lexer *p) const;
    void nh_box(nhf_host_par &K) const;
    void nh_faces(const nhf_host_par &H);
    void nh_rows(const nhf_host_par &H, int kernel);
    void nh_solve(lexer *p);
    void nh_solve1(lexer *p, int nco);
    void nh_curv_corr(const nhf_host_par&);
    void nh_pattern0(lexer *p, int itwd);
    void nh_allwet();
    void nh_dryrows();
    void nh_reset();
    template<class R> int nh_islands(lexer *p);
    template<class R> int nh_pattern(lexer *p);
    template<class R> void nh_wdhyd(lexer *p, bool sw);     // the columns next to a dry one hydrostatic
    std::vector<char> csw;                                  // the columns that changed in nh_pattern
    template<class R> int nh_lagpat(lexer *p, bool set, long &nact);
    std::string nh_info() const;
    void si_tlbegin(lexer *p);
    void si_tlwalls(lexer *p);
    int hdnc=0, hdns=0, hdnblk=0, hdbatch=2;
    bool hdzero=false;
    long hdcalls=0, hdits=0, hdsyncs=0;
    void si_hdiff(lexer*);
    //  REEF3D_NHFLOW_DEVICE_PHASES: the time of the parts of the semi-implicit step (1: the host's time between the marks, 2: a
    //  wait at every mark, so the time of a part is its host and device time; the busy time of the device per part)
    int phmode = getenv("REEF3D_NHFLOW_DEVICE_PHASES")!=nullptr ? atoi(getenv("REEF3D_NHFLOW_DEVICE_PHASES")) : 0;
    int phcur = -1;
    double phlast = 0.0, phbusy = 0.0;
    long phsync = 0;
    double pht[16] = {0.0}, phb[16] = {0.0};
    long phs[16] = {0};
    void phase(int id);
    void si_rmgsolve(lexer*,slice &rhs,slice &eta,slice &r);
    bool sqini=false;
    bool svisc=false;
    long ssolves=0, siters=0, swd=0;
    double ssolve_t=0.0;
    void si_step(lexer*);
    void si_pass(lexer*,int pass);
    void si_solve(lexer*);
    void si_geometry(lexer*);
    nhf_host_par si_par(lexer*);
public:
    std::string si_info() const;
    //  the parts of the semi-implicit step (si_step: one grid; nhflow_device_mb: all grids with the fills between them)
    void si_copy(lexer*,long n,std::initializer_list<int> pairs);
    void si_begin(lexer*);
    void si_corrector(lexer*);
    void si_stage_vel(lexer*,int pass,int s);
    void si_stage_rhs(lexer*,int s);
    void si_stage_flux(lexer*,int s);       // si_stage_rhs in two: the fluxes of the faces ...
    void si_stage_div(lexer*,int s);        // ... their divergence and the stage update (the refined patches between them)
    void si_pend(lexer*,int pass);
    void si_assemble(lexer*);
    void si_asm_faces(lexer*);              // si_assemble in two: the faces ...
    void si_asm_rhs(lexer*,bool warm=false);                // ... the right-hand side (the refined patches between them)
    void si_faces(lexer*,bool last=false);  // last: after the coupled solve (inflow or outflow of the open faces from q^{n+1})
    void si_end(lexer*);
    void si_reduce(lexer*);
    int si_stages() const {return srk;}
    int sred_win[4] = {0,-1,0,-1};
    //  rhsW of the eta system to the host (single precision: the device holds rhsW - depth, the depth added in double)
    void get_rhsw(double *v, const double *depth)
    {
        if(bits==64) { get<double>(NA_SRW,v,NS); return; }
        get<float>(NA_SRW,v,NS);
        for(long q=0; q<NS; ++q)
        v[q] += depth[q];
    }
    //  a block of the multi-block grid with open faces (G 54, B 522: ioflow_amr_block): its boundary values from the host
    //  (si_begin: hbc(0) the ghost cells of the velocities after the edges, hbc(1) the ghost level after its copies); the
    //  faces of the in- and outflow as the CPU sets their type (bc_setup)
    std::function<void(int)> hbc;
    bool hbc_done = false;     // both stages done before the step (nhflow_device_mb::step), SWLB and SETB with them
    bool hbc_faces = false;    // the cells of the time step (i0 i1 j0 j1, -1: knox, knoy): a block its own cells
    friend class nhflow_device_mb;
private:
    //  the tracers and the density (A 600, A 620; nhflow_device_tr.cpp)
    int tnt=0;                    // the tracers
    int tnsub=1;                  // the substeps of the step, its ratio (the log)
    long tbc=0;                   // the boundary cells of the tracers
    double trmax=0.0;
    std::vector<int> tgcell;      // the gauges: their cells, distances
    std::vector<double> tgdist;
    static bool tr_kv(lexer*);
    double tr_ro0(lexer*) const;
    nhf_host_par tr_par(lexer*,const nhf_host_par &H,int phase);
    void tr_attach(lexer*,fdm_nhf*);
    void tr_push(lexer*,fdm_nhf*);
    void tr_pull(lexer*,fdm_nhf*);
    void tr_n2(lexer*,const nhf_host_par &H);
    void tr_step(lexer*,const nhf_host_par &H,int phase);
    void tr_density(lexer*,const nhf_host_par &H);
    void tr_log(lexer*);
    //  the parts of tr_step and tr_density, for the grids of the multi-block grid in lockstep (nhflow_device_mb::tr_run)
    void tr_prep(lexer*,const nhf_host_par &K,int phase);     // the step before the substeps (launches)
    double tr_ratio(lexer*);                                    // ... its largest ratio (after a wait)
    void tr_flush(lexer*,const nhf_host_par &K,int s,int ns);  // a substep: the start values, the flushed layers
    void tr_sub(lexer*,const nhf_host_par &K,int s,int ns);    // ... the ranges, the face values, the update
    void tr_fin(lexer*,const nhf_host_par &K,int phase);       // the ghost values; the log sums, the gauges (phase 0)
    void tr_dens_a(lexer*,const nhf_host_par &H);              // tr_density before the tracer predictor ...
    void tr_dens_b(lexer*,const nhf_host_par &H);              // ... and after it
    nhf_host_par tr_host(lexer*,int phase);                    // the parameters of the step of the tracers
    //  the multi-block grid: the tracer parts of si_pend, si_end and si_reduce run from nhflow_device_mb
    bool tr_mb=false;
    long tr_mask=-1, tr_own=-1;   // the byte arrays NB_TRMK, NB_TROWN (-1: the single grid)
    long nz=0;                    // the zone columns (0: no relaxation zones)
    std::vector<double> irrwe;    // an irregular wave of the zones: w, e of the components (the time of the targets)
    int wsw=0;                    // the switches of the zones (nhf_par::wsw without the time window)

    nhflow_device_backend *be=nullptr;
    bool owns_be=true;            // false: the backend of an arena (several grids)
    void *F=nullptr;
    unsigned char *B=nullptr;
    int *I=nullptr;
    long offF[NA_N+1], offB[NB_N+1], offI[NI_N+1];
    long bytes=0;
    int bits=32;
    long N=0, NF=0, NS=0;         // cell arrays, sigma face arrays, slices
    int rk=2;                     // stages
    nhf_host_par *H0=nullptr;     // the grid part of the parameters
    std::vector<long> gn, gl, gc; // the ghost lists: entries, first entry in I, first constant in F (2 per entry)
    std::vector<int> gtwo;        // ... a list where a source is also a target: two passes
    std::vector<long> gnt;        // ... the entries the step needs (the front of the list; the rest: layers above and
                                  // below the columns no kernel reads, for pull)
    //  all of every list in the step (the check mode, which compares ghost cells; REEF3D_NHFLOW_DEVICE_FULLGHOSTS=1)
    bool gfull = getenv("REEF3D_NHFLOW_DEVICE_CHECK")!=nullptr || getenv("REEF3D_NHFLOW_DEVICE_FULLGHOSTS")!=nullptr;
    //  the walls of the x- and y-faces in the fluxes of U (start1V 10) and V (start2V 11): the hydrostatic pressure of a
    //  ghost cell, 0.5 g eta^2 + g eta d (ghostcell::start1V/2V), three numbers each: face, eta cell, depth face
    std::vector<int> gwx, gwy;
    long gtmax=0;
    double dxm=0.0;
    double dxm_x=0.0, dxm_y=0.0;
    double twait=0.0;
    long nlaunch=0, nsync=0;
    std::string fail;
    bool keep_speeds=false;       // REEF3D_NHFLOW_DEVICE_CHECK: the signal speeds are kept (NA_SXL ...)
    std::vector<std::vector<int>> probe_l;      // the lists of the probes until the arrays exist
    std::vector<std::vector<double>> probe_c;
};

#endif
