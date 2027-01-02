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

#ifndef REEFMG_DEVICE_H_
#define REEFMG_DEVICE_H_

#include <string>
#include <vector>
#include <algorithm>
#include <functional>

namespace rmg_kern {struct rmg_lp; struct rmg_tp; struct rmg_tail; struct rmg_dfp; struct rmg_tile;}

//  The REEFMG preconditioner on a device (N 16).
//
//  A device holds ONE multigrid hierarchy of the WHOLE domain, in single
//  precision and in the device layout of reefmg_device_kernels.h, and runs
//  everything of the preconditioner on it: the coarse operators, the column
//  factorisations and the V-cycle - and with N 16 2 and 4 a whole Krylov
//  solve in single precision (krylov()).  reefmg_core keeps the outer
//  Krylov method (BiCGStab, or GCR around krylov()), the exact operator and
//  the convergence test on the CPU ranks, in double; the ranks
//  write their blocks of the right-hand side straight into the device's fine
//  level and read the correction back (an MPI shared-memory window on one
//  node, see reefmg_core::device_setup).
//
//  Work is queued in order and completed at sync(); the arrays returned by
//  arr() are host-visible (unified memory on Apple Silicon) and may be used
//  by the host only between sync() and the next queued kernel.
//
//  With N 28 the outer BiCGStab runs on the device as well, in double-float
//  (outer_df()): the ranks write b and x once per solve and read x back.
//
//  Devices (reefmg_device_create; N 16 1 and 2 the first, 3 and 4 the
//  second - 2 and 4 with the Krylov solve on the device, krylov()):
//    1  Metal - the GPU of an Apple Silicon Mac (reefmg_device_metal.cpp,
//       in every macOS build: CodeLite, make or cmake, nothing to switch on)
//    2  reference - the same kernels in plain loops on the CPU, single
//       threaded; for testing the device path on any machine

//  arrays of a level
//  RMG_HN .. RMG_HC: the smoother's couplings in half precision (N 21 16,
//  rmg_smooth_h), held instead of RMG_TC
//  RMG_KR .. RMG_KT: the vectors of the Krylov solve on the device (N 16 2
//  and 4, krylov()), level 0 only: residual, search direction, A y, the
//  preconditioned direction y, the preconditioned residual z, A z (the
//  shadow residual is RMG_F); RMG_KD: the partial sums of the dot products
//  (RMG_DOTG per product)
enum rmg_array {RMG_P=0, RMG_N, RMG_S, RMG_W, RMG_E, RMG_T, RMG_B, RMG_TC, RMG_TI,
                RMG_U, RMG_F, RMG_R, RMG_ACT, RMG_HX, RMG_HY,
                RMG_HN, RMG_HS, RMG_HW, RMG_HE, RMG_HB, RMG_HC,
                RMG_KR, RMG_KP, RMG_KV, RMG_KY, RMG_KZ, RMG_KT, RMG_KD, RMG_MC, RMG_ML,
                RMG_PL, RMG_NL, RMG_SL, RMG_WL, RMG_EL, RMG_TL, RMG_BL, RMG_MCL, RMG_MLL,
                RMG_DX, RMG_DB, RMG_DR, RMG_DV, RMG_DT,
                RMG_DP, RMG_DH, RMG_DS, RMG_DY, RMG_DZ, RMG_DD, RMG_RS, RMG_U2, RMG_NARRAY};

//  RMG_U2: the second u of a level for the tiled smoothing (k_tile), which writes u into the other one of
//  U and U2 (its tiles read the halos of their neighbours)

//  RMG_MC, RMG_ML: level 0 without its stored rows (N 27, FNPF): RMG_MCN planes of one
//  layer of per-column data, and the per-layer factors (4 nz floats), see rmg_mf_row in
//  reefmg_device_kernels.h
const int RMG_MCN=20;   // 16 .. 19: the Robin top row of FNPF A 310 5 (rmg_mf_row), 0 without

//  N 27 on level 0 (rmg_level_desc::mf): 1 the regular columns are smoothed from their column data
//  (rmg_smooth_mf) and not factored, their rows are still uploaded and read by the restriction, the
//  coarsening and the Krylov products; 2 their rows are not uploaded at all: the restriction
//  (rmg_restrict_residual_mfc, one thread per coarse column), the coarsening and the Krylov products
//  (rmg_apply_mf) take their couplings from the column data too. A regular column has act 2.

//  The outer iteration on the device in double-float (N 28, outer_df()), level 0 only:
//  RMG_PL..RMG_BL the low parts of the stored rows (row = RMG_P.. + RMG_PL.., float(d) and
//  float(d - float(d)) of the double row), RMG_MCL, RMG_MLL those of RMG_MC, RMG_ML; the
//  double-float vectors (two floats per entry, rmg_kern::rmg_df) x, b, r (and s), A y, A z:
//  RMG_DX, RMG_DB, RMG_DR, RMG_DV, RMG_DT; the single ones p, the shadow residual, s, y = V p,
//  z = V s: RMG_DP, RMG_DH, RMG_DS, RMG_DY, RMG_DZ; RMG_DD the partial sums (2 RMG_DOTG pairs)

//  RMG_RS: level 0 of several grids in one hierarchy (rmg_level_desc::ring, NHFLOW multi-block eta system on a
//  device): for every place of the level the place whose value the operator of the Krylov solve (k_apply) reads
//  there instead of its own, -1 none; the cells around a grid that stand for cells of another grid.  The V-cycle
//  does not read it (the grids are uncoupled there: one V-cycle of every grid at once)
//  work items of a dot product, each summing every RMG_DOTG-th entry
const int RMG_DOTG=16384;
//  floats after the partial sums in RMG_KD: the scalars of krylov_gpu (rmg_kern::RMG_KS_*) and the sums of k_ksum
const int RMG_KSN=640;
//  work items of the outer_df kernels: RMG_DOTG unless REEFMG_DF_ITEMS (environment) sets
//  another number, up to RMG_DFGMAX (the size of RMG_DD)
const int RMG_DFGMAX=65536;
//  floats after the partial sums in RMG_DD: the scalars of outer_df_gpu (rmg_kern::RMG_DFS_*)
const int RMG_DFSN=64;
//  the threadgroup of k_df_step (outer_df_gpu)
const unsigned RMG_DFSTEP_TG=256;

//  Byte offsets of the arrays of one level in a single block of memory, each
//  aligned to 256 bytes; floats, except RMG_ACT (one byte per cell) and the
//  half-precision couplings (two bytes), with the row layout of
//  reefmg_device_kernels.h (the two colours of a row in separate halves).
//  h16: the smoother's coefficients in half precision (RMG_HN .. RMG_HC
//  instead of RMG_TC); kry: the vectors of the Krylov solve (RMG_KR ..
//  RMG_KD, level 0 of N 16 2 and 4).  The host computes the same layout for
//  the fine level it shares with the device.
struct rmg_layout
{
    long off[RMG_NARRAY];
    long bytes;

    int hh,si;   // entries per colour of a row, row length (see reefmg_device_kernels.h)
    long sk;     // plane

    rmg_layout(int nx,int ny,int nz,bool h16,bool kry=false,bool mf=false,bool df=false,bool ring=false)
    {
        hh=(ny+3)/2;
        si=2*hh;
        sk=(long)(nx+2)*si;
        const long N=sk*nz;
        long o=0;
        for(int a=0;a<RMG_NARRAY;++a)
        {
            off[a]=o;
            long n=N*4;
            if(a==RMG_ACT) n=N;
            if(a==RMG_R)   n=0;     // the residual is not stored (k_restrict computes it)
            if(a==RMG_HX)  n=(long)(nx+2)*4;
            if(a==RMG_HY)  n=(long)(ny+2)*4;
            if(a==RMG_TC && h16) n=0;
            if(a>=RMG_HN && a<=RMG_HC) n=h16? N*2 : 0;
            if(a>=RMG_KR && a<=RMG_KT) n=kry? N*4 : 0;
            if(a==RMG_KD) n=kry? 2L*RMG_DOTG*4 + RMG_KSN*4L : 0;
            if(a==RMG_MC) n=mf? (long)RMG_MCN*sk*4 : 0;
            if(a==RMG_ML) n=mf? 4L*nz*4 : 0;
            if(a>=RMG_PL && a<=RMG_BL) n=df? N*4 : 0;
            if(a==RMG_MCL) n=(df && mf)? (long)RMG_MCN*sk*4 : 0;
            if(a==RMG_MLL) n=(df && mf)? 4L*nz*4 : 0;
            if(a>=RMG_DX && a<=RMG_DT) n=df? N*8 : 0;
            if(a>=RMG_DP && a<=RMG_DZ) n=df? N*4 : 0;
            if(a==RMG_DD) n=df? 2L*RMG_DFGMAX*8 + RMG_DFSN*4L : 0;
            if(a==RMG_RS) n=ring? N*4 : 0;
            o+=(n+255)/256*256;
        }
        bytes=o;
    }
};

struct rmg_level_desc
{
    int nx,ny,nz;   // extent
    int rx,ry;      // coarsening ratio from the level above (1 or 2), ignored for level 0
    int kry;        // level 0: the vectors of the Krylov solve (krylov()), 0 or 1
    int mf=0;       // level 0: the per-column data of N 27 (RMG_MC, RMG_ML): 0, 1 or 2, see RMG_MCN
    int df=0;       // level 0: the arrays of the outer iteration in double-float (N 28, outer_df())
    int ring=0;     // level 0: the ring sources of the Krylov operator (RMG_RS)
};

//  The memory of the outer iteration of the composite solve (reefmg_composite::solve_outer) for level 0 of a device: byte
//  offsets in one block of the caller: x and b (double-float), the numbers of the regular columns (RMG_MCN planes) and the
//  factors of the layers with their low parts, one class byte per column (rmg_kern::rmg_dx_resid)
struct rmg_dxlay
{
    long x=0, b=0, mc=0, mcl=0, ml=0, mll=0, cls=0, bytes=0;

    rmg_dxlay() {}
    rmg_dxlay(const rmg_layout &L,int nz)
    {
        auto put=[this](long n) {const long o=bytes; bytes+=(n+255)/256*256; return o;};
        x=put(L.sk*nz*8);
        b=put(L.sk*nz*8);
        mc=put(L.sk*RMG_MCN*4);
        mcl=put(L.sk*RMG_MCN*4);
        ml=put(4L*nz*4);
        mll=put(4L*nz*4);
        cls=put(L.sk);
    }
};

class reefmg_device
{
public:
    reefmg_device();
    virtual ~reefmg_device(){}

    //  "Metal GPU Apple M3 Max", "reference (CPU, single threaded)"
    virtual std::string name() const=0;

    //  The hierarchy, level 0 first; h16: half-precision smoother
    //  coefficients (N 21).  ext0: if not null, level 0 lives in this host
    //  memory (rmg_layout(level 0).bytes, aligned to the VM page size),
    //  shared with the caller; returns false with a message if the device
    //  cannot use it (the caller retries with ext0 = null and copies).  The
    //  levels from 1 on are one block of memory (for the tail, below).
    virtual bool build(const std::vector<rmg_level_desc> &lv,int perx,int pery,bool h16,void *ext0,std::string &err)=0;

    //  host-visible array a of level l
    virtual void* arr(int l,int a)=0;

    //  coarse operators and the factorisations of levels 0 .. nuse-1 from
    //  the fine coefficients and activity (queued)
    void coarsen(int nuse);

    //  u(0) = V-cycle applied to f(0), from u(0) = 0 (queued).  Pre- and
    //  post-smoothing as reefmg_core with ordering 1 (red-black): red then
    //  black before the coarse correction, black then red after it; the
    //  coarsest used level gets coarse_sweeps symmetric sweeps.
    //  ncycle > 1: that many V-cycles, each starting from the result of the
    //  previous one (stationary multigrid on the fp32 operator)
    void vcycle(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle=1);

    //  The Krylov solve on the device (N 16 2 and 4): u(0) = A^-1 f(0) with
    //  the device's single-precision fine operator, by BiCGStab from u = 0,
    //  right-preconditioned by ncycle V-cycles (as vcycle), until the
    //  residual has fallen by tol or after maxit iterations.  The scalars
    //  are summed and kept in double on the host, which waits for the device
    //  at every dot product.  Needs the Krylov vectors on level 0
    //  (rmg_level_desc::kry).  Returns the iterations; relres the residual
    //  reduction reached (in single precision).  f(0) is not changed.
    int krylov(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
               double tol,int maxit,double &relres);

    //  krylov() with the scalars and the stop on the device: the sums of the dot products and the scalars of
    //  BiCGStab are kernels (k_ksum, k_kstep: single precision, in RMG_KD after the partial sums), and every
    //  kernel of an iteration after the stop does nothing (the gate, kgate). The host queues a batch of
    //  iterations (as many as the last solve needed, at least 1) and waits once; if the iteration has not
    //  stopped, one more at a time (polls). The same iteration as krylov() but for the scalars in single
    //  precision; x starts as 0. Not with the column data of N 27 (krylov() then).
    int krylov_gpu(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                   double tol,int maxit,double &relres);
    //  krylov_gpu's waits for the stop since the last reset_vcycles()
    long krylov_polls() const {return npoll;}
    long krylov_queued() const {return nkq;}    // the iterations krylov_gpu queued (gated ones included)
    //  the iterations krylov_gpu queues before its first poll (the count of the last solve): a caller with two kinds
    //  of solve on one device (NHFLOW: the projection and the diffusion) keeps one count for each
    int batch() const {return kbatch;}
    void set_batch(int b){kbatch=std::max(b,1);}
    //  krylov_gpu stops at the reduction max(tol, floor |b| / |f(0)|), |b| the norm of array a of level 0 (the right-hand
    //  side of the system of which f(0) is the residual; 0 elsewhere): the residual of the system below floor |b| (as
    //  N 44 of the host's solves).  0: tol alone (the default)
    void set_floor(float floor,int a=RMG_KT){kfloor=floor; kfarr=a;}
    //  The next solve from the start value x0 (level 0, 0 in the cells that are not active): the right-hand side b becomes
    //  b - A x0, a copy of b goes to RMG_KT for set_floor; the solution is x0 plus RMG_U. The device must be idle
    void start_from(const std::function<void(float*)> &x0);
    //  krylov_gpu stops at the residual target (2-norm of the rows of level 0) as well, however small the residual of
    //  the start is (0: off); krylov_start: that of the start of the last krylov_gpu (after its wait)
    void set_target(float target){ktarget=target;}
    double krylov_start();
    //  the scalars "done" and |r| of krylov_gpu in the memory of level 0: a kernel of the caller queued behind the
    //  solve reads there whether it has stopped (done not 0) and with a finite residual
    const float* krylov_done();
    const float* krylov_norm();
    //  krylov_gpu calls f with its iterations on their way, before it waits for the stop: launches of the caller that
    //  follow the solve, gated by krylov_done (it is called again if more iterations follow). Only with one queue and
    //  one buffer for both (use_buffer). An empty f: none
    void set_after(const std::function<void()> &f){kafter=f;}

    //  The method of krylov_gpu: 0 BiCGStab (the default), two V-cycles per iteration; 1 the residual minimised along
    //  y = V r with the last two directions taken out (orthomin(2)), one V-cycle per iteration: for a symmetric system with a
    //  V-cycle that converges well the same reduction with fewer V-cycles, since it stops after any of them. It ends
    //  without the reduction where it does not get on (relres above tol): the caller then takes method 0. The six
    //  vectors: those of BiCGStab and RMG_U2 of level 0, so only without the tiled smoothing (set_sides)
    void set_method(int m){kmethod=m;}

    //  Coarse levels that keep the level of the whole domain: the sides with a fixed value beyond the domain (bits:
    //  1 x-, 2 x+, 4 y-, 8 y+) with their distance (rmg_coarsen), and the residuals of the children of the last coarse
    //  cell weighted with their widths (rmg_restrict_residual), which differ by up to a factor 4 where an odd number
    //  of cells is halved. After the widths of the levels are set (RMG_HX, RMG_HY), before coarsen(). -1 (the
    //  default): neither. Not with the column data of N 27, not with the tiled smoothing
    void set_sides(int mask);

    //  The composite solve of a refined grid (reefmg_composite): one device per refinement level.  join: the kernels of
    //  this device are queued with those of m, in one order, sync() of either waits for both, and the scalars and the gate
    //  of the Krylov solve (krylov_gpu's) are those of m.  aux: memory of the
    //  device number id, visible to the host (allocated anew where bytes is larger than before; bytes 0: as it is)
    virtual void join(reefmg_device *m)=0;
    virtual void* aux(int id,long bytes)=0;
    //  memory of the caller (page aligned) as number id; p null: number id is given back. false: the device cannot use it
    virtual bool aux_use(int id,void *p,long bytes)=0;
    //  the regular columns of level 0 without their rows, from the numbers in aux id (rmg_dxlay: mc, plane 4 = 0 for every
    //  other column, and ml), as with rmg_level_desc::mf 2; act 2 in these columns before coarsen(). id -1: the rows of
    //  every column. Up to 64 layers
    void set_columns(int id,const rmg_dxlay &D=rmg_dxlay()){colid=id; cold=D;}
    //  the kernels of the outer iteration are available (Metal: a library of their own, compiled on the first call)
    virtual bool dx_ready(std::string &) {return true;}

    //  level 0 lies at the byte offset off of the caller's buffer b (Metal: an MTLBuffer), the memory ext0 of the next
    //  build(): the device binds that buffer itself. Metal orders launches by the buffers they use: with a buffer
    //  of its own around the same memory (build without this) the launches of the caller and of the solve are not
    //  ordered, whatever the order of their commits (validation 52 of NHFLOW, 18_wave_passes of FNPF)
    void use_buffer(void *b,long off){extbuf=b; extoff=off;}
    //  build() has bound the buffer of use_buffer (the reference device: the memory itself, always)
    virtual bool one_buffer() const {return true;}

    //  what is queued so far starts (flush); mark: its number, wait_mark: the device has done everything up to it (true
    //  at once where nothing is left to wait for)
    virtual long mark(){flush(); return 0;}
    virtual void wait_mark(long){}

    //  N 28, the outer iteration on the device: x = A^-1 b with the exact operator (the stored
    //  rows and the column data of level 0 in double-float, see RMG_PL), by BiCGStab of
    //  reefmg_core::solve, right-preconditioned by ncycle V-cycles (as vcycle), from x in RMG_DX,
    //  b in RMG_DB, until |r| <= tol |b| (tol < 0: |r| <= -tol |r0|) or maxit iterations; x
    //  (RMG_DX) holds the solution.  The scalars are summed and kept in double on the host,
    //  which waits for the device at every dot product.  Returns the iterations, relres the
    //  residual reduction |r| / |b| of the recurrence, bn |b| (0: b = 0, x is not changed);
    //  -1 if the device failed (the caller's sync reports it).  Needs rmg_level_desc::df.
    int outer_df(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                 double tol,int maxit,double &relres,double &bn);
    //  outer_df() with the scalars and the stop on the device, as krylov_gpu for krylov(): the sums of the partial
    //  sums and the scalar arithmetic of every step in one kernel (k_df_step, double-float, in the scalar area
    //  after the partial sums of RMG_DD), the kernels of an iteration after the stop gated (kgate on that area),
    //  the update kernels reading their scalars there (dfp's sc). The host queues a batch of iterations (as many
    //  as the last solve needed) and waits once instead of at every dot product. The same iteration as outer_df
    //  but for the scalars in double-float (about 48 bits) instead of double. Same arguments and results.
    int outer_df_gpu(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                     double tol,int maxit,double &relres,double &bn);
    int df_items() const {return dfg;}
    //  the last outer_df / outer_df_gpu solve: |r0| / |b| of its start value, and the applications of the
    //  preconditioner it needed (two per iteration, one in an iteration that stopped at s; without the gated ones
    //  that vcycles() counts with the scalars on the device)
    double outer_start_residual() const {return r0rel;}
    int applications() const {return lastapp;}
    //  outer_df's iterations since the last reset_vcycles()
    long outer_iterations() const {return nouter;}

    //  wait for everything queued; false with a message if the device failed
    virtual bool sync(std::string &err)=0;
    //  what is queued so far starts on the device, without a wait (Metal: the command buffer is committed and
    //  the next kernel opens a new one). vcycle() does it after every V-cycle unless REEFMG_DEVICE_FLUSH=0, so
    //  the device works while the host queues the next one. Only the device's own kernels are ordered by this:
    //  a caller with kernels of its own on the same memory through other buffers (fnpf_device) has to wait
    //  (sync) where the work goes from one to the other - Metal orders command buffers by the buffers they
    //  use, and ran such launches and the solve out of order without the wait (18_wave_passes, run 1).
    virtual void flush(){}

    //  bytes held by the device (without an external level 0)
    virtual long memory_bytes() const=0;

    //  seconds the device was busy (Metal: GPU start to end of every command
    //  buffer) since the last reset; 0 where not measured
    virtual double gpu_time() const {return 0.0;}
    virtual void reset_gpu_time(){}

    //  Metal with the environment variable REEFMG_DEVICE_PROFILE=1: every
    //  kernel is committed and timed on its own (slow, for analysis only);
    //  this reports the GPU time per kind of kernel
    virtual std::string profile_report() const {return "";}

    //  V-cycles run since the last reset (vcycle and krylov)
    long vcycles() const {return nvc;}
    void reset_vcycles(){nvc=0; nouter=0; npoll=0; nkq=0;}

    int levels() const {return (int)desc.size();}
    const rmg_level_desc& level(int l) const {return desc[l];}
    bool half() const {return h16;}

    //  The tail: the small coarse levels at the bottom of a V-cycle run as
    //  ONE unit of work (Metal: one dispatch of one threadgroup) instead of
    //  one dispatch per step - a dispatch costs a few microseconds however
    //  little it does, and the steps of a level of a few thousand columns do
    //  less than that.  It starts at the first level from 1 on whose columns
    //  of one colour, nx*hh, are at most tail_columns; the coarsest level
    //  alone if it has up to 4096.  Default 2048, environment variable
    //  REEFMG_DEVICE_TAIL to try others (0: the coarsest level only, -1: no
    //  tail, every step its own dispatch).
    void set_tail_columns(long c){tailcols=c;}
    long tail_columns() const {return tailcols;}

    //  The tiled smoothing (rmg_tile_run): on a level of at least tile_min columns (nx ny) that is coarsened
    //  by 2 in x and y, not periodic and above the tail, the pre-smoothing with the residual-restriction is
    //  one launch and the prolongation with the post-smoothing another, instead of one launch per half-sweep:
    //  each tile of columns does every half-sweep in threadgroup memory with a halo of its neighbours, so the
    //  level is read and written once per launch. The same arithmetic per column; u ends in the other one of
    //  U and U2 after each launch (two per level and V-cycle: back in U). Off by default: on the M3 Max the
    //  tiles (18 x 18 columns in 32 kB) are slower than the half-sweeps one launch each (FNPF basin 1200 x 1200
    //  x 12: level 0 3.3 ms per launch against 3.0 ms for the ten launches it replaces, the coarse levels 1.5 to
    //  2 times slower), the smoother reads its couplings again in every half-sweep either way.
    //  REEFMG_DEVICE_TILE=1 (or set_tile(1)) switches it on, REEFMG_DEVICE_TILE_MIN sets tile_min (default
    //  4096).
    //  Skip (REEFMG_DEVICE_SKIP, default 1): the second and later V-cycles of vcycle() leave out their first
    //  half-sweep on level 0 when it smooths the colour the last half-sweep of the previous V-cycle smoothed
    //  (f unchanged): red-black line smoothing does not read the old values of the colour it smooths, so it
    //  would give the same values again.
    void set_tile(int t){tile=t;}
    int tile_mode() const {return tile;}
    void set_skip(int s){skip=s;}
    //  Half prolongation (REEFMG_DEVICE_HALF_PROLONG, default 1): red-black line smoothing writes the colour of
    //  a half-sweep without reading its old values, so the coarse correction added to the colour of the first
    //  post-smoothing half-sweep is never read: rmg_prolong writes the other colour only (rmg_tp::pc). The same
    //  u after that half-sweep, bit for bit; every level, the tail too.
    //  Half residual (REEFMG_DEVICE_HALF_RESIDUAL, default 1): after the last pre-smoothing half-sweep the
    //  residual of its colour is the round-off of the column solves where smoother and residual use the same
    //  couplings: the regular columns of level 0 with N 27 (rmg_smooth_mf, rmg_resid_at_mf). The restriction
    //  takes it as zero there and reads nothing of those columns (rmg_tp::rc); every other column and level as
    //  before (their smoother has the couplings in half precision). Changes the correction by round-off.
    void set_half_prolong(int s){halfpro=s;}
    void set_half_residual(int s){halfres=s;}
    //  the tile side of level l (0: not tiled), from the last V-cycle queued
    int tile_side(int l) const {return (l>=0 && l<(int)tside.size())? tside[l] : 0;}
    //  "  tiled smoothing: levels 0-2 (18 x 18 columns)" or "" (none tiled)
    std::string tile_info() const;
    //  first level of the tail of a hierarchy of nuse levels; nuse if none
    int tail_level(int nuse) const;

protected:
    friend class reefmg_composite;

    //  queued kernels, implemented by each device
    //  y = A u (f < 0) or f - A u at the cells of level 0 where the bytes of aux im are not 0 (im < 0: RMG_ACT), else 0
    virtual void k_apply_mask(int f,int u,int y,int im)=0;
    //  array a of level 0 at the n columns of the list (rmg_gather) from array b of level 0 of s; the list in aux
    //  il (places) and il+1 (weights), nm sources per column, mode 0 set, 1 add
    virtual void k_gather(int a,reefmg_device *s,int b,int il,int n,int nm,int mode)=0;
    //  the outer iteration of the composite solve, the memory D of level 0 in aux id (rmg_dxlay): x at the columns of a
    //  list (as k_gather, from s) ; RMG_F = sc (b - A x) in the regular leaf columns, and at the rows of a list (aux ir:
    //  places, then the coefficients at the byte offset oc); x += s RMG_U at the bytes of aux im that are not 0; the couplings
    //  RMG_P.. of the regular columns
    virtual void k_dx_gather(int id,const rmg_dxlay &D,reefmg_device *s,const rmg_dxlay &S,int il,int n,int nm)=0;
    virtual void k_dx_resid(int id,const rmg_dxlay &D,float sc)=0;
    virtual void k_dx_rows(int id,const rmg_dxlay &D,int ir,long oi,long oc,int n,int w,int cap,float sc)=0;
    virtual void k_dx_add(int id,const rmg_dxlay &D,float s,int im)=0;
    virtual void k_dx_coef(int id,const rmg_dxlay &D,int full)=0;
    //  the partial sums (RMG_KD) of s added to those of this device
    virtual void k_kadd(reefmg_device *s)=0;
    reefmg_device *mst=this;     //  join: the device with the scalars
    //  set_columns
    int colid=-1;
    rmg_dxlay cold;
    bool cols(int l) const {return l==0 && colid>=0;}
    //  zero: first half-sweep from u = 0 (the other colour not read, set to 0)
    virtual void k_smooth(int l,int colour,int zero)=0;
    virtual void k_restrict(int l)=0;        // f(l+1) = R (f - A u)(l), u(l+1) = 0
    virtual void k_prolong(int l)=0;         // u(l) += P u(l+1)
    virtual void k_coarsen(int l)=0;         // level l+1 from level l
    virtual void k_factor(int l)=0;
    virtual void k_wrap(int l,int a)=0;      // periodic halo of array a of level l
    virtual void k_zero(int l,int a)=0;
    //  every tile of level l (rmg_tile_run): u from array uin, into array uout (both as they are, no amap)
    virtual void k_tile(int l,const rmg_kern::rmg_tile &X,int uin,int uout)=0;
    //  the Krylov solve, level 0 (arrays of level l):
    //  y = A u (f < 0) or y = f - A u, at every cell of the level
    virtual void k_apply(int l,int f,int u,int y)=0;
    //  w = c0 w + c1 a + c2 b, every entry of the level (w not read if c0 = 0)
    virtual void k_axpy3(int l,int w,float c0,int a,float c1,int b,float c2)=0;
    //  the partial sums of (a,b) and (c,d) into RMG_KD
    virtual void k_dot2(int l,int a,int b,int c,int d)=0;
    //  k_axpy3, and the partial sums of (w,w) and (w,h) of the new w into RMG_KD
    virtual void k_axpy3_dot(int l,int w,float c0,int a,float c1,int b,float c2,int h)=0;
    //  krylov_gpu: the sums of the partial sums of RMG_KD (256 work items), and one step of the scalars
    //  (rmg_kern::rmg_kstep, one work item); k_axpy3 and k_axpy3_dot with c0, c1, c2 from the scalars at ks
    virtual void k_ksum()=0;
    virtual void k_kstep(int op,int first,float tol,float maxit)=0;
    //  k_ksum and k_kstep in one launch; begin: with the start of the next iteration (RMG_KOP_BEGIN) after the step
    virtual void k_kred(int op,int first,float tol,float maxit,bool begin)
    {
        k_ksum();
        k_kstep(op,first,tol,maxit);
        if(begin) k_kstep(1,first,0.0f,0.0f);    // rmg_kern::RMG_KOP_BEGIN
    }
    virtual void k_axpy3k(int l,int w,int a,int b,int ks)=0;
    virtual void k_axpy3k_dot(int l,int w,int a,int b,int h,int ks)=0;
    //  the gate of krylov_gpu: kernels queued while kgate >= 0 do nothing where the scalar kgate is 0
    //  (k_ksum and k_kstep are never gated); true where the reference device skips such a kernel now
    int kgate=-1;
    float kfloor=0.0f;   //  set_floor
    int kmethod=0;       //  set_method
    int sides=-1;        //  set_sides, and the shares of the first child per level
    std::vector<float> wlx, wly;
    int edges=0;         //  rmg_tp::ed of level 0
    void queue_min(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,int q);
    float ktarget=0.0f;  //  set_target
    int kfarr=RMG_KT;
    bool gated();
    //  outer_df() on level 0 (rmg_kern::rmg_df_resid ..): r = b - A x (x, b, r of RMG_DX, RMG_DB,
    //  RMG_DR; RMG_DH, RMG_DP = r single); y = A u of a single u into the double-float y, with the
    //  partial sums of (y,h) (mode 0, h = RMG_DH) or (y,y) and (y,s) (mode 1, s = RMG_DR); s = r -
    //  alpha v (RMG_DR, RMG_DV), its single copy RMG_DS; x += alpha y + omega z, r -= omega t
    //  (mode 1; mode 0 x += alpha y); p = r + beta (p - omega v)
    virtual void k_df_resid()=0;
    virtual void k_df_apply(int u,int y,int mode)=0;
    virtual void k_df_supd(double alpha)=0;
    virtual void k_df_xr(double alpha,double omega,int mode)=0;
    virtual void k_df_p(double beta,double omega)=0;
    //  the scalars of an outer_df kernel: alpha, omega (or beta, omega) in double-float; with dfsc set
    //  (outer_df_gpu) the kernels read them from the scalar area instead
    rmg_kern::rmg_dfp dfp(int mode,double a,double b) const;
    int dfsc=0;
    //  outer_df_gpu: the sum of the partial sums of the last kernel and one step of the scalars (one
    //  threadgroup; never gated)
    virtual void k_df_step(int op,int first,double tol,int tolrel,int maxit)=0;
    //  the scalar area of outer_df_gpu, and the area the gate reads: RMG_KD's (krylov_gpu) or RMG_DD's
    float* df_scalars(){return (float*)arr(0,RMG_DD)+4L*RMG_DFGMAX;}
    int gsel=0;
    //  sync, then the partial sums of RMG_DD in double
    bool dfdots(double &d1,double &d2);

    //  the V-cycle of levels lt .. nuse-1 (lt >= 1) as one unit of work,
    //  from the parameters of tail_params; by default step by step
    virtual void k_tail(int lt,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps);

    //  the arrays the kernels use for f and u of level 0: RMG_F and RMG_U,
    //  or two of the Krylov vectors while krylov() applies the V-cycle to
    //  them; amap() gives the array a kernel binds for array a of level l
    int fa=RMG_F, ua=RMG_U;
    int amap(int l,int a) const
    {
        if(a==RMG_U && l<(int)ualt.size() && ualt[l]) return RMG_U2;
        if(l==0 && a==RMG_F) return fa;
        if(l==0 && a==RMG_U) return ua;
        return a;
    }
    //  k_tile: u of level l in RMG_U2 (between the two tiled launches of a V-cycle)
    std::vector<char> ualt;
    //  k_tile's parameters for n half-sweeps of the colours col (bit s), mode 0 (pre-smoothing, zero: from
    //  u = 0) or 1 (post-smoothing); false if level l is not tiled
    bool tile_plan(int l,int nuse,int n,int col,bool zero,int mode,rmg_kern::rmg_tile &X) const;
    //  the tiled launch: u from the current array into the other one
    void tile_run(int l,const rmg_kern::rmg_tile &X);

    //  krylov(): y = V(x) with the V-cycle of vcycle(), and the two dot
    //  products queued last (sync, then the partial sums in double)
    void kprecond(int x,int y,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle);
    bool kdots(double &d1,double &d2);

    //  skip_first: leave out the first half-sweep (see set_skip)
    void smooth(int l,int sweeps,int dir,bool from_zero=false,bool skip_first=false);
    void cycle(int l,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,bool from_zero=false,
               bool skip_first=false);

    //  build(): the layouts, and the byte offset of every level from 1 on
    //  in the block of the coarse levels; returns the block's size
    long plan_levels(const std::vector<rmg_level_desc> &lv,int px,int py,bool half16);
    //  the tail's parameters, offsets from the start of level lt
    void tail_params(int lt,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,rmg_kern::rmg_tail &X) const;
    rmg_kern::rmg_lp lp(int l) const;
    rmg_kern::rmg_tp tp(int l) const;

    std::vector<rmg_level_desc> desc;
    std::vector<rmg_layout> lay;
    std::vector<long> lbase;    // byte offset of level l in the coarse block (0 for level 0)
    int perx=0, pery=0;
    bool h16=false;
    long tailcols=2048;
    int tail0=-1;               // tail of the V-cycle being queued
    int tile=0;                 // see set_tile
    int skip=1;                 // see set_skip
    int halfpro=1;              // see set_half_prolong
    int halfres=1;              // see set_half_residual
    int pcol=-1, rcol=-1;       // the colours of tp() while cycle() queues the prolongation, the restriction
    int prolong_colour(int post,int dpost) const;
    long tilemin=4096;
    std::vector<int> tside;     // see tile_side
    long nvc=0;                 // see vcycles()
    long nouter=0;              // see outer_iterations()
    long npoll=0;               // see krylov_polls()
    long nkq=0;                 // see krylov_queued()
    int kbatch=2;               // krylov_gpu: the iterations queued at first (the last solve's)
    int vflush=1;               // see flush()
    //  krylov_gpu: the next iteration queued while the last one runs, if the residual of the one before and its mean
    //  reduction say that the last one does not reach the stop (REEFMG_DEVICE_KAHEAD=0: a wait first)
    int kahead=1;
    std::function<void()> kafter;   // see set_after
    void *extbuf=nullptr;       // see use_buffer
    long extoff=0;
    int dfbatch=2;              // outer_df_gpu: the same
    double r0rel=0.0;           // see outer_start_residual()
    int lastapp=0;              // see applications()
    int dfg=RMG_DOTG;           // work items of the outer_df kernels (REEFMG_DF_ITEMS)
};

//  kind 1 Metal, 2 reference.  Returns 0 with a message in err if the kind
//  is not available (not built in, no GPU).
reefmg_device* reefmg_device_create(int kind,std::string &err);

//  The Metal device (reefmg_device_metal.cpp) is part of every macOS build;
//  -DREEF3D_NO_METAL leaves it out.
#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
#define REEF3D_METAL 1
reefmg_device* reefmg_device_metal_create(std::string &err);
//  the MTLDevice and the MTLCommandQueue of all REEFMG devices of the process (ids), for a device path that puts its
//  own launches on the same queue: a queue runs its command buffers in the order of their commits, so a solve needs
//  no wait for the launches before it.  false if there is no Metal GPU
bool reefmg_device_metal_shared(void *&device,void *&queue);
#else
#define REEF3D_METAL 0
#endif

#endif
