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

#ifndef FNPF_DEVICE_H_
#define FNPF_DEVICE_H_

#include <string>
#include <map>
#include <vector>
#include <utility>
#include <functional>

class lexer;
class fdm_fnpf;
class ghostcell;
class ioflow;
class slice;
class fnpf_fsf;
class reefmg_device;
struct fnk_host_par;

//  FNPF on a device (N 60): the RK3 time step of a plain wave basin on one
//  rank - the free-surface conditions, the relaxation zones, the sigma grid,
//  the Laplace equation and its solve - on the GPU.
//
//  The device holds the state: eta, Fifsf and the potential Fi, in
//  double-float (two single-precision numbers per value, see
//  fnpf_device_kernels.h), and runs every stage of fnpf_RK3 on them.  The
//  Laplace equation is that of fnpf_laplace_cds2 with every column in the
//  matrix-free form of N 27 (the column data of matrix_diag::fnpf_columns,
//  here formed on the device, a wall as the zero of a horizontal coupling);
//  it is solved by the REEFMG device of N 16 / N 28 (reefmg_device.h): the
//  V-cycles in single precision and the outer BiCGStab in double-float, on
//  level 0 of a hierarchy that lies in the memory of this device.  Fi, the
//  right-hand side and the column data are formed there, nothing is copied.
//  Between two outputs only the slices come back to the host
//  (pull): the wave gauges, the free-surface outputs and the time step read
//  them; the potential when an output of the fields is due.
//
//    N 60 1  Metal - the GPU of an Apple Silicon Mac (fnpf_device_metal.cpp,
//             in every macOS build)
//    N 60 2  reference - the same kernels in loops on the CPU, single
//             precision and the REEFMG reference device; for testing the
//             device path on any machine
//    N 60 3  reference in double - the CPU step to round-off, the Laplace
//             equation solved on the host by the solver of the CPU step; the
//             kernels of the Laplace equation are compared with the assembly
//             of the CPU in every stage (the largest differences in the
//             summary).  Tells a difference of the scheme from one of the
//             precision
//
//  The relaxation zones: iowave::eta_relax and fifsf_relax are linear in the
//  value they relax, f -> A f + B.  The device takes A and B of every step
//  from the CPU routines themselves, called on slices of zeros and ones
//  after the wave generation of the step (zones()), and applies
//  f += (1 - A) (B / (1 - A) - f) at the columns of the zones.  The wave
//  theory, the ramp and the beach of the CPU are so the device's, whatever
//  they are.
//
//  The ghost cells of eta and Fifsf: a gather list from the ghost cell
//  routine of the CPU called on probe slices (as nhflow_device).

//  arrays of the device in the block of numbers
enum fnf_array {FA_E0=0, FA_E1, FA_E2,          // eta of the time level and of the stages (double-float slices)
                FA_F0, FA_F1, FA_F2,            // Fifsf
                FA_KE, FA_KF,                   // the tendencies of the stage
                FA_FX, FA_FY, FA_EX, FA_EY, FA_EXX, FA_EYY,
                FA_EXU, FA_EYU,                 // the symmetric slope of eta, of |grad eta|^2 in the tendencies
                FA_FZ, FA_WL,
                FA_DEP,                         // the still water depth wd - bed
                FA_BX, FA_BY, FA_BXX, FA_BYY,
                FA_SGZ,                         // sigz
                FA_CS,                          // bx/W, ex/W, by/W, ey/W of the columns (four slices)
                FA_BG,                          // Fi of the ghost node below the bed, minus Fi of the bed node
                FA_US, FA_VS, FA_WS,
                FA_TX, FA_TY,                   // the tables of x and y (FNK_TW numbers per index, -3 .. n+2)
                FA_ZB, FA_ZT,                   // ZN, DZN (and DZN, DZP below) of the bed node and of the surface node
                FA_ZK,                          // per layer ZN, DZN + DZN below
                FA_SZW,                         // the weights of fnpf_sz_weights
                FA_ZTE, FA_ZWE,                 // the zones of eta: targets (double-float), weights 1 - A
                FA_ZTF, FA_ZWF,                 // ... of Fifsf
                FA_FN,                          // Fi of the time level (A 321; the layout of level 0, double-float)
                FA_SH,                          // A 321: the solutions of each stage in the steps before (start_history)
                FA_BS, FA_BR,                   // A 430: the sums of fnk_rhs per column (6), of fnk_bsum per row (6)
                FA_X, FA_R, FA_MC, FA_ML,       // N 60 3: Fi, the right-hand side, the column data, the layers
                FA_WC, FA_WT,                   // the wave theory on the device (fnk_wave): the constants of the components,
                FA_WCS, FA_WSS, FA_WK,          // cos, sin of - w t - e; cos, sin of the phases; the factors of the columns
                FA_EN,                          // breaking (A 350 1): eta of the time level (double-float),
                FA_VC,                          // ... the least viscosity of the coastline (A 358 1, slice)
                FA_BRK, FA_KX, FA_KY, FA_KD,    // the flags breaking, steepness x, y, depth (numbers, slices),
                FA_VB, FA_RM,                   // the breaking viscosity; per row its largest value and the breaking cells
                FA_J0, FA_J1,                   // the sweeps of the damping (double-float slices)
                FA_VM,                          // per row the largest |Us|, |Vs|, |Ws| (the time step)
                FA_WDK, FA_DL, FA_CR,           // the static coastline (A 343 1): A 344, 1.1 A 344 (double-float), the low
                                                // parts of the depth, the factors of the coastline (eta, Fifsf, Fz and u)
                FA_DV, FA_NW, FA_DFF, FA_CF,    // ... the clamp of wetdry: the volume, the donors, Fifsf, 1 where clamped
                FA_XD,                          // ... the potential of the dry columns (double-float; A 343 2: room for
                                                // every column that may be dry)
                FA_WCN,                         // ... A 343 2: per row the cells whose flag can change in the step
                FA_PA,                          // A 350 5: the coefficient of the absorbing pressure (absorb)
                FA_UIN, FA_UIO,                 // B 98 3, 4: Uin of the inflow face (planes k = 0 .. knoz of the
                                                // slice), of the stage and of the stage before
                FA_MSB,                         // ... the south coupling of the bed row at the inflow face
                FA_PD,                          // X 10: the free-surface value of a psi solve (double-float slice),
                FA_PB,                          // ... Fi kept during the psi solves (the layout of level 0, double-float),
                FA_PV,                          // ... the velocity of the body for that value (fnk_psid, double-float),
                FA_PS,                          // ... the last solution of every kind of psi solve (1 + 6 per body)
                FA_TWN, FA_TNE, FA_TNF,         // A 310 5 (fnpf_theta, fnk_th): w^n, Ne, Nf of the step,
                FA_TNEO, FA_TNFO, FA_TEKO, FA_TFKO, // ... Ne, Nf, ek, fk of the step before,
                FA_TNEM, FA_TNFM, FA_TNEP, FA_TNFP, // ... N at t^n+1/2 of this pass and of the pass before,
                FA_TRE,                         // ... the factor of the zones of eta (f -> R f + T),
                FA_TTE, FA_TR0, FA_TRS,         // ... their source T, R0 and Rs of the Robin rows (double-float)
                FA_TRF, FA_TTF,                 // ... the zones of Fifsf in the Robin rows: factor, source (double-float),
                FA_TGA, FA_TBD,                 // ... A/D and B/D of the Robin rows (double-float, fnk_rob),
                FA_TCH, FA_TXO,                 // ... the change of a pass per column (2), Fi of the pass before (a float per cell),
                FA_TRG, FA_TTG,                 // ... the zones of Fifsf of the predicted state: factor, source (double-float),
                FA_TA0, FA_TA1,                 // ... the sweeps of precond_adv (fnk_adv, 2 per column),
                FA_TCR,                         // ... per row the surface Courant number, the change and the size of a
                                                // pass (2), and the largest Courant number (fnk_adr)
                FA_TSD,                         // the time step of the cut-off mode (fnk_rate): kx^2, pi/dx of the
                                                // rows, ky^2, pi/dy of the columns, the table of the discrete
                                                // Dirichlet-to-Neumann operator, umax and vmax, the cell of every row
                FA_TSE, FA_TSF,                 // A 310 5, a step that is repeated (A 406): eta and Fifsf at t^n (double-
                                                // float), Neo, Nfo, eko, fko of FA_TNEO .. and the breaking viscosity
                FA_TSN, FA_TSM, FA_TSJ, FA_TSK, FA_TSV,
                FA_N};

//  arrays of bytes
enum fnf_byte {FB_WALL=0,                       // the walls of the columns: 1 i-1, 2 i+1, 4 j-1, 8 j+1; 16 the
                                                // wall i-1 is the inflow face of B 98 3, 4
               FB_RMG,                          // level 0 of the REEFMG device hierarchy (N 60 1/2)
               FB_WD,                           // the coastline (A 343 1, 2): the cells (fnk_wdb)
               FB_WD2,                          // ... A 343 2: 1 may wet and dry (wetcoast), 2 wet at the start of the step
               FB_N};

//  arrays of integers
enum fnf_int {FI_GE=0, FI_GF,                   // the ghost cell lists of eta and Fifsf (target, source)
              FI_ZE, FI_ZF,                     // the cells of the zone columns of eta and of Fifsf
              FI_WS,                            // the places of the columns of the wave among the targets (eta, Fifsf)
              FI_GZ, FI_G1,                     // the ghost cell lists of the flags (gcsl 50) and of vb (gcsl 1)
              FI_DRY,                           // the dry columns (A 343 1): i, j
              FI_N};

class fnpf_device_backend
{
public:
    virtual ~fnpf_device_backend(){}

    //  "Metal GPU Apple M3 Max", "reference (CPU, single precision)"
    virtual std::string name() const=0;

    //  32 or 64: the size of a number in the arrays
    virtual int bits() const=0;

    //  the three blocks of zeroed memory: numbers (bits()), bytes, integers; false with a message
    virtual bool alloc(long nf,long nb,long ni,void *&F,unsigned char *&B,int *&I,std::string &err)=0;

    //  queue a kernel
    virtual void launch(int kernel,const fnk_host_par &P)=0;

    //  wait for everything queued; false with a message if the device failed
    virtual bool sync(std::string &err)=0;
    //  the launches so far start on the device, without waiting for them
    virtual void flush() {}

    //  seconds the device was busy; 0 where not measured
    virtual double busy() const {return 0.0;}

    //  Metal with REEF3D_FNPF_DEVICE_PROFILE=1: every launch committed and timed on its own (slow, for analysis
    //  only); the GPU time per kernel, per step of steps steps
    virtual std::string profile_report(double steps) const {return "";}
};

#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
#define REEF3D_FNPF_METAL 1
fnpf_device_backend* fnpf_device_metal_create(std::string &err);
#else
#define REEF3D_FNPF_METAL 0
#endif

struct fnpf_device_waves;

class fnpf_device
{
public:
    //  why N 60 cannot run this case; empty if it can.  After the initialisation of FNPF
    static std::string unsupported(lexer*,fdm_fnpf*);

    //  the backend of N 60, the arrays, the static fields, the ghost cell lists and the zones; err if not available
    fnpf_device(lexer*,fdm_fnpf*,ghostcell*,ioflow*,std::string &err);
    ~fnpf_device();

    bool ok() const {return be!=nullptr;}
    std::string name() const;
    //  the text of fsfdisc in use: 0 the stride of y a literal, 1 from the parameters
    int disc_text() const {return dvar;}
    //  N 60 3: the Laplace equation is solved on the host
    bool host_solve() const {return rmg==nullptr;}

    //  the state of fdm_fnpf to the device: eta, Fifsf, the gradients of fsfdisc, Fz, Fi
    void push(lexer*,fdm_fnpf*);
    //  Fi of fdm_fnpf to the device (N 60 3: after the solve of the host)
    void push_fi(lexer*,fdm_fnpf*);

    //  the relaxation zones of this step from the routines of the CPU (after its wave generation of the step);
    //  false with failure() if they are not what the device has
    bool zones(lexer*,ghostcell*,ioflow*);

    //  stage s (0, 1, 2) of fnpf_RK3 (queued): the tendencies, the stage values, the zones, the ghost cells, fsfdisc,
    //  the sigma metrics and the Laplace equation of the stage values (the column data, the right-hand side from the
    //  current Fi, the start value of the solve)
    void stage(lexer*,int s);
    //  the solve of the stage on the device; false with failure()
    bool solve(lexer*,int s);
    //  ... with or without the coarse levels set up first
    bool solve_x(lexer*,bool coarsen);
    //  Fz of the stage values from the solved Fi (queued)
    void fz(int s);

    // A 310 5 (fnpf_theta::device_step, fnpf_device_theta.cpp): the parts of the theta-Robin step
    bool theta() const {return th;}
    void th_damp(lexer*);
    void th_tend(int E);
    void th_predict(lexer*,double ab0,double ab1,double TL,double BL);
    void th_eta(lexer*,int out,double TL);
    void th_disc(int E,int F);
    void th_corr(lexer*,int E);
    void th_rs(lexer*,double TL);
    void th_end(lexer*);
    void th_save();                                       // the state at t^n of a step that may be repeated (A 406)
    void th_restore();                                    // ... back
    bool finite() const;                                  // no nan or inf in the largest surface velocities of the rows
    void th_break(lexer*);
    void th_grid(lexer*,int E,int F);
    // ... the Robin problem of a pass on the device (N 60 1, 2): the sigma grid of E, the rows, the right-hand side
    // with Fifsf = F, the solve (tol < 0: relative to the start residual) and Fs, w from it; the change of the pass
    // relative to the size, < 0: the solve failed. beta: that of the Fifsf update
    double th_robin(lexer*,int pass,int E,int F,double beta,double tol);
    // ... the consistency solve (Dirichlet with Fifsf of F0, the grid of th_grid)
    bool th_dirichlet(lexer*);
    int last_iterations() const {return last_it;}
    // ... the zones of the step as affine maps f -> R f + T (fnpf_theta::relax_affine) from the targets and weights that
    // zones() has set (queued): of eta and in the Robin rows with the strength s of A 303 (rk3: of RK3 steps,
    // fnpf_theta::relax_scale), of Fifsf of the predicted state per step
    void th_zones(double s,bool rk3);
    // ... the zones of the predicted state (eta, Fifsf), its ghost cells and those of Rs (queued)
    void th_pred_zones();
    // ... precond_adv of the change of N in a corrector pass, where the surface Courant number is above 0.5 (queued);
    // after the wait of the pass (th_robin) th_courant() is that number
    void th_adv(lexer*);
    double th_courant() const {return th_cs;}
    // ... the launches so far start on the device
    void flush() {be->flush();}
    // fnpf_timestep, the rules of the cut-off mode: i, j and WL of the cell with the largest rate of every row
    // (false: not from the device)
    bool step_cells(lexer*,std::vector<double>&);
    //  the surface velocities at the end of the step (queued)
    void velocities(lexer*);

    //  wait for the device
    bool sync();

    //  resolved bodies (X 10): called by stage() after a sync, phase 0 after the tendencies (FA_KE, FA_KF) and before the
    //  stage values, phase 1 after the stage values (their zones and ghost cells) and before breaking and fsfdisc
    //  (fnpf_RK3_device.cpp: the hooks of fnpf_body, stage() and surface())
    std::function<void(int s,int phase)> body_hook;
    //  the arrays of the stage values of stage s, and of the tendencies
    static int stage_e(int s) {return s==0 ? FA_E1 : (s==1 ? FA_E2 : FA_E0);}
    static int stage_f(int s) {return s==0 ? FA_F1 : (s==1 ? FA_F2 : FA_F0);}
    //  a slice of the device (every entry, the ghost cells too) to the host and back; df: the state in double-float
    void slice_to_host(int a,bool df,slice &f) const;
    void slice_to_device(int a,bool df,const slice &f);
    double slice_value(int a,bool df,long q) const {return df ? vald(a,q) : val(a,q);}

    //  X 10 with the solve on the device (N 60 1, 2): the bodies (fnpf_6DOF) stay on the host with its state over
    //  the whole grid; a column with a body node or a body face is an irregular column of level 0 whose rows and
    //  right-hand side come from the assembly of the host (fnpf_laplace_cds2 with assemble_only, c->M and c->rhsvec)
    bool bodies() const {return bod;}
    //  the columns at a body from c->FBF (a node of the column or of a neighbour column inside a body): their rows and
    //  right-hand side to level 0 (the columns that are no longer at a body regular again); with the solve of the stage
    void body_rows(lexer*,fdm_fnpf*);
    //  ... the right-hand side alone (the psi solves: the rows of the stage are those of its phi solve)
    void body_rhs(lexer*,fdm_fnpf*);
    //  Fi of the device (the nodes below the free surface) to f of the host, and f to the device; mask: only the
    //  columns whose mask is at most r
    void x_to_host(lexer*,double *f,const signed char *mask=nullptr,int r=0);
    void x_from_host(lexer*,const double *f,const signed char *mask=nullptr,int r=0);
    //  a psi solve of fnpf_6DOF on the device: start value f, the free-surface value D (outside the footprints), the
    //  rows of the last phi solve, the right-hand side of the regular columns by the device (fnk_bedg, fnk_rhs on f),
    //  that of the body columns from c->rhsvec; the solution to f. The potential of the device is f afterwards (the
    //  caller puts Fi back, x_from_host). data: 0 D of the host, 1 D of psi_data, 2 D is 0. False with failure()
    bool psi_solve(lexer*,fdm_fnpf*,double *f,const slice &D,const signed char *mask=nullptr,int r=0,int data=0);
    //  the free-surface value of the psi_0 solve of stage s on the device (fnk_psid): v the velocity of the body, its
    //  rotation rate and its centre (nullptr: several bodies, without V . grad phi). D of the host is that of the
    //  columns whose mask is at most rh and goes to the device, the columns with rh < mask <= r take that of the device
    void psi_data(lexer*,int s,slice &D,const double *v,const signed char *mask,int rh,int r);
    //  the operator of the state as pushed (the column data, fnk_col) and its coarse levels after body_rows: the psi
    //  solves of the first stage come before the first stage's own (fnpf_body::stage after the tendencies)
    void operator_init(lexer*);
    void coarsen();
    //  the velocities at the free-surface node (fnk_vels into Us, Vs, Ws) of the input of stage s and to the host: U, V,
    //  W of the free-surface nodes of the columns whose mask is larger than r (fnpf_6DOF reads them on the whole free
    //  surface, sixdof_obj_fnpf::chi_fsf)
    void surface_vel(lexer*,int s,fdm_fnpf*,const signed char *mask,int r);

    //  the stage values of stage s to slices of the host, and the fields of fsfdisc to fdm_fnpf (N 60 3)
    void pull_stage(lexer*,fdm_fnpf*,int s,slice &e,slice &f);
    //  the state of the device to fdm_fnpf: the slices of the time step and the gauges; all: the gradients of
    //  fsfdisc and Fi (the nodes below the free surface) as well
    void pull(lexer*,fdm_fnpf*,bool all);
    // pull, all, only in the columns whose mask is at most r (fdm_fnpf::vel3D_local)
    void pull_cols(lexer*,fdm_fnpf*,const signed char *mask,int r);

    //  N 60 3: the kernels of the Laplace equation against the CPU (after its stage solve): the bed ghost nodes,
    //  the right-hand side, the rows of the operator from the column data, Fz; the largest differences are kept
    void check(lexer*,fdm_fnpf*);
    void check_bed(lexer*,fdm_fnpf*);
    void check_fz(lexer*,fdm_fnpf*);
    //  ... name, largest difference, the largest value it is compared with
    struct diff {std::string name; double d, v;};
    const std::vector<diff>& differences() const {return dif;}
    std::string details() const {std::string r; for(const auto &x : dets) if(!x.second.second.empty()) r += "FNPF device check detail: "+x.second.second+"\n"; return r;}

    double busy_time() const;
    std::string profile_report(double steps) const;
    std::string solve_info() const;
    double wait_time() const {return twait;}
    long launches() const {return nlaunch;}
    long syncs() const {return nsync;}
    long memory_bytes() const {return bytes;}
    long zone_columns() const {return nze + nzf;}
    //  the static coastline: the dry columns, the cells of the coastline band
    long dry_columns() const {return ndry;}
    long coast_cells() const {return ncoast;}
    bool static_coast() const {return wd;}
    //  dynamic wetting and drying (A 343 2): the flags of the step by the routine of the CPU (fnpf_fsf::wd_flags)
    bool dynamic_coast() const {return dyn;}
    void set_fsf(lexer*,fnpf_fsf*);
    long flag_changes() const {return nchg;}
    long flag_updates() const {return nflag;}
    long quiet_updates() const {return nquiet;}
    double wd_host_time() const {return twd;}
    //  after the wait at the end of a step: umax, vmax, wmax (as fnpf_timestep takes them) and viscmax
    void step_max(lexer*,double *m);
    //  eta alone to the host
    void pull_eta(fdm_fnpf*);
    //  the wave theory of the generation zone: what was decided about it since the last call (to print), empty if nothing
    std::string wave_note() {std::string s; s.swap(wnote); return s;}
    //  breaking: after a wait, the largest viscosity and the number of breaking cells of the last call
    void break_info();
    long breaking_cells() const {return nbrk;}
    bool has_breaking() const {return brk;}
    bool has_inflow() const {return inflow;}
    double inflow_time() const {return tinflow;}
    //  B 98 3, 4: ZSN of the inflow columns from WL of the last fsfdisc (the wave theory of the step reads them)
    void inflow_zsn(lexer*);
    //  ... the sweeps of the damping per damped field, and the damped fields
    double damp_sweeps() const {return ndamp>0 ? double(nsweep)/double(ndamp) : 0.0;}
    long damp_fields() const {return ndamp;}
    //  ... back to the CPU (the device is given up)
    void waves_off();
    const std::string& failure() const {return fail;}

private:
    bool th=false;               // A 310 5
    double th_gamma=0.0;         // ... gamma of the breaking by eta > gamma h during th_break
    double th_tol=0.0;           // ... the tolerance of the solve of a pass (solve_x), 0: that of the stage solves
    double th_cs=-1.0;           // ... the largest surface Courant number of the last corrector pass (-1: none yet)
    bool th_adv_on=false;        // ... that of the pass under way is computed (th_adv)
    int nrate=0;                 // entries of the table of fnk_rate (0: the cells of the time step are not on the device)
    double rlq0=0.0, rdlq=1.0;   // ... its first entry and spacing
    void rate_ini(lexer*);
    int last_it=0;               // the iterations of the last solve
    void run(int kernel,fnk_host_par &H);
    void columns(fnk_host_par &H);
    //  an array of level 0 in the parameters of a launch
    int l0(int rmg_array,int fa) const;
    void ghost(int e,int list);
    bool probe(lexer*,ghostcell*,int gcv,std::vector<int> &L,std::string &err);
    bool zones_ini(lexer*,ghostcell*,ioflow*,std::string &err);
    void note(const char *name,double d,double v);

    template<class R> void put(int a,long q,double v);
    template<class R> double get(int a,long q) const;
    template<class R> void putd(int a,long q,double v);
    template<class R> double getd(int a,long q) const;
    void set(int a,long q,double v);
    double val(int a,long q) const;
    void setd(int a,long q,double v);
    double vald(int a,long q) const;
    //  ... of an array of level 0 (the REEFMG array, or the array of the numbers with N 60 3)
    void set0(int ra,int fa,long q,double v,bool df);
    double val0(int ra,int fa,long q,bool df) const;

    fnpf_device_backend *be=nullptr;
    void *F=nullptr;
    unsigned char *B=nullptr;
    int *I=nullptr;
    long offF[FA_N+1], offB[FB_N+1], offI[FI_N+1];
    long bytes=0;
    int bits=32;
    long NS=0;                    // entries of a slice
    fnk_host_par *H0=nullptr;     // the grid part of the parameters

    //  the layout of level 0 (rmg_layout)
    int hh=0, si=0, sk=0;
    long n0=0;                    // entries of a field of level 0

    //  the solve on the device (N 60 1/2): a REEFMG device hierarchy (reefmg_device.h) whose level 0 lies in B at
    //  rmgoff (page aligned): the V-cycles in single precision, the outer BiCGStab in double-float (N 28)
    reefmg_device *rmg=nullptr;
    int rmglev=0;
    long rmgoff=0;
    long rmgaoff[64]={0};         // the arrays of level 0, in numbers from its start
    long solves=0, iters=0;
    // per stage (solve_info): solves, the sum of log10 |r0|/|b|, the V-cycles needed
    long st_n[3]={0,0,0}, st_vc[3]={0,0,0};
    double st_log[3]={0.0,0.0,0.0};
    int st_cur=-1;      // the stage of the solve under way (-1: a solve of the bodies)

    // A 430: the stage solves stop at |r| <= A 430 |bm|, bm the right-hand side without the mean fm of the surface
    // potential (fnpf_laplace_cds2). a430: in use; bs_ref: the constant of the sums of fnk_rhs (the last fm);
    // tol_n, tol_log: the solves with it and the sum of log10 of their tolerance relative to |b|
    bool a430=false;
    double bs_ref=0.0, tol_log=0.0;
    long tol_n=0;
    double stage_tolerance(lexer*);
    double worst=0.0;
    std::string rmgmsg;

    //  the ghost cell lists and the zones
    long nge=0, ngf=0, nze=0, nzf=0;
    std::vector<int> zce, zcf;    // the cells of the zone columns

    //  the wave theory of the generation zone on the device (fnpf_device_waves.h, fnk_wave): wmode 0 the targets from
    //  the CPU (the probes of zones), 1 from the device.  It starts with the CPU; at the first step with the ramp above
    //  1e-6 the targets of the device are compared with those of the CPU and taken from then on if they agree
    ::fnpf_device_waves *wv=nullptr;
    ioflow *pfl=nullptr;
    long ngw=0;
    int wmode=0;
    bool wtried=false;
    std::string wnote;
    void wave_try(lexer*,ghostcell*,ioflow*);

    //  breaking (A 350 1, fnpf_breaking::breaking_baquet_wd) and the implicit damping (fnpf_fsfbc::damping) on the device.
    //  vbmax, nbrk: the largest viscosity and the breaking cells of the last breaking call, read after a wait
    bool brk=false;
    long ngz=0, ng1=0;
    double vbmax=0.0, cgeo=0.0, wdc=0.0;
    double sv_vbmax=0.0;         // vbmax of the state of th_save
    long nbrk=0, nsweep=0, ndamp=0;
    void breaking(lexer*,int s,int Eo);
    void damping(lexer*,int f,double alpha,double alpha_eta);
    void wave_launch(lexer*,ioflow*);

    //  the static coastline (A 343 1, fnpf_fsfbc_wd): the wet mask of the run does not change; dry columns are
    //  not solved, a dry neighbour is a wall
    bool wd=false;
    long ndry=0, ncoast=0;
    void wetdry(lexer*,int Eo,int Fo,bool host);

    //  dynamic wetting and drying (A 343 2): the flag update of the first stage of a step on the host by the CPU's
    //  own routine (fnpf_fsf::wd_flags) from the stage values of the device, the cells it changed back to the device;
    //  after a change of the flags the masks of the device again (wd_mask). cap: the room of the dry list
    //  breaking A 350 4, 5 (crest tracking): the CPU's breaking on the host every stage, from the stage values of the
    //  device, the viscosity, the flags, the filtered stage values (and the pressure of A 350 5) back (breaking_host);
    //  the filters A 352 1 to 3 of A 350 1 on the host (filter_host: the few breaking cells, in the order of the CPU)
    bool cvis=false;            // A 350 1 on the device with A 358 1: FA_VC
    bool hbrk=false;
    slice *hbe=nullptr, *hbf=nullptr, *hbn=nullptr;

    //  B 98 3, 4: the wave generation at the inflow face (iowave::inflow_fnpf) on the host in every stage
    bool inflow=false;
    bool bod=false;               // X 10 (N 60 1, 2)
    std::vector<int> bcol;        // ... the columns at a body (i, j) of the last body_rows
    long npsi=0;                  // ... the room for psi solutions (FA_PS), and the kinds of psi solve in it
    std::map<const double*,long> pslot;
    long n0x=0;                   // ... the entries of level 0 (Fi)
    void svcopy(int sv,int a);    // fnk_sv: 2 array a = Fi, 4 Fi = array a (element offset)
    slice *hie=nullptr, *hif=nullptr;
    double tinflow=0.0;
    void inflow_host(lexer*,int Eo,int Fo);
    void breaking_host(lexer*,int s,int Eo);
    void filter_host(lexer*,int Eo);
    void filter_cell(lexer*,int f,int i,int j);

    bool dyn=false;
    long cap=0, actb=-1, nchg=0, nflag=0, nquiet=0;
    double twd=0.0;                 // the time of wd_update
    int lastchg=0;
    std::vector<int> chg;           // i, j of the cells whose flag changed in the last flag update
    fdm_fnpf *cc=nullptr;
    ghostcell *pgcc=nullptr;
    fnpf_fsf *pfs=nullptr;
    slice *we=nullptr, *wf=nullptr;
    std::vector<double> bxr, byr;  // the bed curvature without the coast rule
    bool wd_update(lexer*,int Eo,int Fo);
    //  the bytes of the cells, the dry list, the walls, the couplings and the activity of the columns from p->wet;
    //  wd_local: after a flag update only around the cells it changed (now) and those of the one before (last)
    void wd_mask(lexer*,bool cols);
    void coast_floor(lexer*);
    void wd_local(lexer*,const std::vector<int> &now,const std::vector<int> &last);
    void wd_bytes0(lexer*);
    void wd_bytes(lexer*,int i,int j);
    void wd_bytes2(lexer*,int i,int j);
    void wd_bed(lexer*,int i,int j);
    void wd_drylist(lexer*);
    //  A 343 2 in double-float: the cells whose flag the flag update of this step can change (a superset)
    long wd_candidates(lexer*,int Eo);
    void couplings(lexer*,int i,int j);
    slice *z0=nullptr, *z1=nullptr;

    //  the start value of the solves (fnpf_laplace_cds2::start_value)
    double sv_dt=0.0;

    // A 321 on the device: the start value of a stage solve from the solutions kept of the stages in the steps
    // before (svh + 1 per stage; 0: none kept, the start values of the CPU step from Fn), see start_history. Each
    // stage keeps its solutions in single precision less a constant (the value at one cell, so that a mean of the
    // potential that grows in time costs no digits), in FA_SH: slot, stage, cell of level 0. sh_slot: the slots of
    // a stage, the newest first. sh_form: the form in use per stage, sh_use: that of the solve under way (-1: none),
    // sh_r0, sh_vc, sh_rn: the running means of log10 |r0|/|b| and of the V-cycles needed per stage and form and
    // their number, sh_k: the solves of a stage, sh_nf: per form
    int svh=0;
    int sh_n[3]={0,0,0}, sh_slot[3][4]={{0,1,2,3},{0,1,2,3},{0,1,2,3}};
    double sh_c[3][4]={}, sh_t[3][4]={};
    long sh_q0=0;
    int sh_form[3]={0,0,0}, sh_use[3]={-1,-1,-1}, sh_rn[3][2]={};
    long sh_k[3]={0,0,0}, sh_nf[2]={0,0};
    double sh_r0[3][2]={}, sh_vc[3][2]={};
    bool start_history(lexer*,int s);
    void store_history(lexer*,int s);

    std::vector<double> hst;      // the horizontal couplings of the columns (planes 0 .. 4 of the column data)
    std::vector<diff> dif;
    double twait=0.0;
    long nlaunch=0, nsync=0;
    std::string fail;

    // REEF3D_FNPF_DEVICE_CHECK=1 (N 60 1/2, small cases): every launch is repeated by the kernels in loops on the
    // CPU from a copy of the arrays taken before it, and the arrays are compared after it (the largest difference per
    // kernel); after every solve the residual of the equations of the device is formed on the host in double
    bool chk=false;
    bool chkvar=false;
    int dvar=0;
    std::map<std::string,std::pair<double,std::string> > dets;
    long rmgbytes=0;
    std::vector<unsigned char> shF, shB;
    void check_solve();
};

#endif
