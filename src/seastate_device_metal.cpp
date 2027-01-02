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


//  SEASTATE device for the Apple Silicon GPU (N 60 1), in plain C++, built as reefmg_device_metal.cpp:
//
//  Compiled into every build; active on macOS (reefmg_device.h: REEF3D_METAL, off with -DREEF3D_NO_METAL),
//  elsewhere this file only says that Metal is not there. No build setting, no framework to link and no
//  Objective-C compiler is needed:
//  - The Objective-C runtime (libobjc) and the Metal framework are opened with dlopen() when N 60 1 asks
//    for the GPU, and Metal is driven through objc_msgSend with the method names of its Objective-C API.
//  - The kernels are the text of seastate_device_kernels.h plus the entry points below, compiled at run
//    time (newLibraryWithSource): no offline Metal compiler.
//  - The arrays of the device are MTLBuffers in shared storage: the solver writes the spectra into them and
//    reads the results from them, nothing is copied to or from the GPU.
//  - evaluate() is one command buffer: the moments of the cells, then per batch of cells the interactions into
//    the scratch array and the transfers from it (seastate_device::batch).
//  - A 769 2: start() commits a command buffer with the moments and, per batch, the interactions and the gains
//    and loss rates with ratios 1, and returns: the GPU works while the solver computes the other source terms
//    on the threads of the CPU. finish() waits for it and runs a second one with the ratios and the gains with
//    them, from the same interactions when the cells fit one batch (the scratch array: up to 4 GB and an eighth
//    of the memory Metal recommends), else computed again. (A short call right after the CPU cores were busy
//    takes the GPU more than twice as long as in a row of calls, Dropbox SEASTATE/Metal/phase0/results/
//    gpu_idle.txt: this way nobody waits for the first one.)

#include"seastate_device.h"
#include"reefmg_device.h"

#if REEF3D_METAL

#include"gpu_filler.h"
#include"seastate_device_kernels.h"
#include"seastate_grid.h"
#include"seastate_dispersion.h"

#include<dlfcn.h>
#include<unistd.h>
#include<cstdint>
#include<algorithm>
#include<chrono>
#include<cstring>
#include<string>
#include<vector>

namespace
{
    //  ------------------------------------------- Objective-C runtime, by hand
    //  (as reefmg_device_metal.cpp)
    typedef void* obj;
    typedef void* sel;
    typedef unsigned long nsuint;
    struct mtl_size {nsuint w, h, d;};
    const nsuint MTL_STORAGE_SHARED = 0;
    const long MTL_CB_STATUS_ERROR = 5;

    struct objc_rt
    {
        bool ok = false;
        std::string err;
        obj (*get_class)(const char*) = nullptr;
        sel (*sel_reg)(const char*) = nullptr;
        void (*msg_send)() = nullptr;
        void* (*pool_push)() = nullptr;
        void (*pool_pop)(void*) = nullptr;
        obj (*create_device)() = nullptr;
    };

    objc_rt& rt()
    {
        static objc_rt r;
        static bool init = false;
        if(init) return r;
        init = true;
        void *ho = dlopen("/usr/lib/libobjc.A.dylib",RTLD_NOW|RTLD_GLOBAL);
        void *hf = dlopen("/System/Library/Frameworks/Foundation.framework/Foundation",RTLD_NOW|RTLD_GLOBAL);
        void *hm = dlopen("/System/Library/Frameworks/Metal.framework/Metal",RTLD_NOW|RTLD_GLOBAL);
        if(!ho || !hf || !hm)
        {
            r.err = std::string("cannot load ")+(!ho ? "libobjc" : (!hf ? "Foundation" : "Metal"));
            return r;
        }
        r.get_class = (obj(*)(const char*))dlsym(ho,"objc_getClass");
        r.sel_reg = (sel(*)(const char*))dlsym(ho,"sel_registerName");
        r.msg_send = (void(*)())dlsym(ho,"objc_msgSend");
        r.pool_push = (void*(*)())dlsym(ho,"objc_autoreleasePoolPush");
        r.pool_pop = (void(*)(void*))dlsym(ho,"objc_autoreleasePoolPop");
        r.create_device = (obj(*)())dlsym(hm,"MTLCreateSystemDefaultDevice");
        r.ok = (r.get_class && r.sel_reg && r.msg_send && r.pool_push && r.pool_pop && r.create_device);
        if(!r.ok) r.err = "Objective-C runtime or Metal entry points not found";
        return r;
    }

    template<class R,class... A>
    R msg(obj o, sel s, A... a)
    {
        typedef R (*fn)(obj,sel,A...);
        return ((fn)rt().msg_send)(o,s,a...);
    }

    #define SDK_SEL(name) ([]{ static sel s_ = rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,SDK_SEL("release"));}
    obj nsstring(const char *s){return msg<obj>(rt().get_class("NSString"),SDK_SEL("stringWithUTF8String:"),s);}
    std::string cstr(obj s)
    {
        if(!s) return std::string();
        const char *c = msg<const char*>(s,SDK_SEL("UTF8String"));
        return c ? std::string(c) : std::string();
    }
    std::string describe(obj e){return e ? cstr(msg<obj>(e,SDK_SEL("localizedDescription"))) : std::string("unknown error");}
    struct pool
    {
        void *p;
        pool() : p(rt().pool_push()) {}
        ~pool(){rt().pool_pop(p);}
    };

    //  the names seastate_device_kernels.h leaves to the MSL side
    const char *sdk_prelude = R"MSL(

inline float sdk_sqrt(float x){return sqrt(x);}
inline float sdk_exp(float x){return exp(x);}
inline float sdk_max(float a, float b){return max(a,b);}
inline float sdk_min(float a, float b){return min(a,b);}
// 0103: tanh of the fast math overflows for large arguments (exp(2x)); it is 1 in single precision from about 9 on
inline float sdk_tanh(float x){return tanh(clamp(x,-20.0f,20.0f));}
inline float sdk_pow(float x, float y){return pow(x,y);}
inline float sdk_sinh(float x){return sinh(x);}
inline float sdk_sin(float x){return sin(x);}
inline float sdk_log(float x){return log(x);}
inline float sdk_cos(float x){return cos(x);}
inline float sdk_atan2(float y, float x){return atan2(y,x);}
inline float sdk_fabs(float x){return fabs(x);}
inline float sdk_floor(float x){return floor(x);}
// 0101: the sums and maxima over the lanes of a SIMD group (one cell of k_swind), the same value on every lane
inline float sdk_ssum(float x){return simd_sum(x);}
inline float sdk_smax(float x){return simd_max(x);}
inline void sdk_sbar() {simdgroup_barrier(mem_flags::mem_threadgroup);}

)MSL";

    const char *sdk_entries = R"MSL(

kernel void k_moments(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                      const device float *fr [[buffer(2)]], const device float *kc [[buffer(3)]],
                      const device float *depth [[buffer(4)]], device float *cons [[buffer(5)]],
                      uint g [[thread_position_in_grid]])
{
    sdk_moments(P,int(g),N,fr,kc,depth,cons);
}

kernel void k_sa(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                 const device float *fr [[buffer(2)]], const device float *cons [[buffer(5)]],
                 device float *W [[buffer(8)]],
                 uint3 g [[thread_position_in_grid]])
{
    sdk_sa_all(P,int(g.x),int(g.y),int(g.z),N,fr,cons,W);
}

kernel void k_gather(constant sdk_par &P [[buffer(0)]], const device float *fr [[buffer(2)]],
                     const device float *W [[buffer(8)]],
                     device float *Sout [[buffer(6)]], device float *Lout [[buffer(7)]],
                     uint3 g [[thread_position_in_grid]])
{
    sdk_gather(P,int(g.x),int(g.y),int(g.z),fr,W,Sout,Lout);
}

kernel void k_mpc(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                  const device float *fr [[buffer(2)]], const device float *cons [[buffer(5)]],
                  device float *W [[buffer(8)]],
                  uint3 g [[thread_position_in_grid]])
{
    sdk_mp_all(P,int(g.x),int(g.y),int(g.z),N,fr,cons,W);
}

kernel void k_mpg(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                  const device float *fr [[buffer(2)]], const device float *W [[buffer(8)]],
                  const device float *R [[buffer(9)]],
                  device float *Gout [[buffer(6)]], device float *Lout [[buffer(7)]],
                  uint3 g [[thread_position_in_grid]])
{
    sdk_mp_gather(P,int(g.x),int(g.y),int(g.z),N,fr,W,R,Gout,Lout);
}

kernel void k_mpr(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                  const device float *G [[buffer(6)]], const device float *L [[buffer(7)]],
                  device float *R [[buffer(9)]],
                  const device float *A [[buffer(10)]], const device float *B [[buffer(11)]],
                  const device int *slot [[buffer(12)]], device float *NS [[buffer(13)]],
                  uint3 g [[thread_position_in_grid]])
{
    sdk_mp_ratio(P,int(g.x),int(g.y),int(g.z),N,A,B,G,L,slot,NS,R);
}

kernel void k_tgather(constant sdt_par &T [[buffer(0)]], device float *N [[buffer(1)]], device float *kc [[buffer(3)]],
                      const device int *cs [[buffer(16)]], device float *cg [[buffer(14)]], device float *N0 [[buffer(17)]],
                      const device float *Np [[buffer(24)]], const device float *N0p [[buffer(25)]],
                      const device int *off [[buffer(26)]], const device int *off0 [[buffer(27)]],
                      const device float *swk [[buffer(28)]], const device float *swcg [[buffer(29)]],
                      uint2 g [[thread_position_in_grid]])
{
    sdt_gather(T,int(g.y),int(g.x),cs,Np,N0p,off,off0,swk,swcg,N,N0,kc,cg);
}

kernel void k_trows(constant sdt_par &T [[buffer(0)]], const device float *N [[buffer(1)]],
                    const device int *cs [[buffer(16)]], device float *rows [[buffer(21)]],
                    const device float *Np [[buffer(24)]], const device int *off [[buffer(26)]],
                    const device float *qt [[buffer(30)]],
                    uint2 g [[thread_position_in_grid]])
{
    sdt_rows(T,int(g.y),int(g.x),T.pool!=0 ? Np : N,cs,off,qt,rows);
}

// 0106: the rows of the fill from the sums of the quadrant blocks (T.pool 2) in place of k_trows
kernel void k_trsum(constant sdt_par &T [[buffer(0)]], const device int *cs [[buffer(16)]], device float *rows [[buffer(21)]],
                    const device float *rs [[buffer(24)]],
                    uint2 g [[thread_position_in_grid]])
{
    sdt_rsrows(T,int(g.y),int(g.x),cs,rs,rows);
}

kernel void k_tcell(constant sdt_par &T [[buffer(0)]], const device float *kc [[buffer(3)]],
                    const device float *depth [[buffer(4)]], const device float *s4 [[buffer(8)]],
                    device int *slot [[buffer(12)]],
                    const device float *cg [[buffer(14)]], const device float *us [[buffer(15)]],
                    const device int *cs [[buffer(16)]], const device float *tf [[buffer(18)]],
                    device float *cp [[buffer(19)]], device float *rc [[buffer(20)]],
                    const device float *rows [[buffer(21)]],
                    uint g [[thread_position_in_grid]])
{
    sdt_cell(T,int(g),rows,kc,cg,depth,us,cs,tf,cp,rc,slot,s4);
}

// 0101: ST4 (A 732 3, 4) before the other terms, one SIMD group per cell (sds_wind): S its constants, T those of the
// terms (the spectra: T.pool), s4 the state per cell, stail the first frequency of the tail per slot, st the tables; the
// threadgroup memory sds_floats per SIMD group
kernel void k_swind(constant sds_par &S [[buffer(0)]], constant sdt_par &T [[buffer(10)]], const device float *N [[buffer(1)]],
                    const device float *kc [[buffer(3)]], device float *s4 [[buffer(8)]], device float *stail [[buffer(9)]],
                    const device float *st [[buffer(13)]], const device float *cg [[buffer(14)]], device float *us [[buffer(15)]],
                    const device int *cs [[buffer(16)]], const device float *rows [[buffer(21)]],
                    device float *kept [[buffer(22)]], const device int *col [[buffer(23)]],
                    const device float *Np [[buffer(24)]], const device int *off [[buffer(26)]],
                    const device float *qt [[buffer(30)]], threadgroup float *tg [[threadgroup(0)]],
                    uint gi [[threadgroup_position_in_grid]], uint sgi [[simdgroup_index_in_threadgroup]],
                    uint nsg [[simdgroups_per_threadgroup]], uint lane [[thread_index_in_simdgroup]],
                    uint W [[threads_per_simdgroup]])
{
    const int c = int(gi)*int(nsg) + int(sgi);
    if(c>=S.ncell)
    return;
    sds_wind(S,T,c,int(lane),int(W),st,T.pool!=0 ? Np : N,cs,off,qt,kc,cg,rows,s4,us,stail,col,kept,tg + int(sgi)*((sds_floats(S)+3)/4*4));
}

kernel void k_tbins(constant sdt_par &T [[buffer(0)]], const device float *N [[buffer(1)]],
                    const device float *kc [[buffer(3)]], const device float *Sd [[buffer(6)]],
                    const device float *Ld [[buffer(7)]], device float *A [[buffer(10)]], device float *B [[buffer(11)]],
                    const device float *us [[buffer(15)]], const device int *cs [[buffer(16)]],
                    const device float *N0 [[buffer(17)]], const device float *tf [[buffer(18)]],
                    const device float *cp [[buffer(19)]], const device float *rc [[buffer(20)]],
                    device float *kept [[buffer(22)]], const device int *col [[buffer(23)]],
                    const device float *Np [[buffer(24)]], const device float *N0p [[buffer(25)]],
                    const device int *off [[buffer(26)]], const device int *off0 [[buffer(27)]],
                    const device float *qt [[buffer(30)]],
                    uint2 g [[thread_position_in_grid]])
{
    sdt_bins(T,int(g.y),int(g.x),T.pool!=0 ? Np : N,T.pool!=0 ? N0p : N0,off,off0,kc,us,cs,tf,col,cp,rc,Sd,Ld,qt,kept,A,B);
}

kernel void k_sweep(constant sdw_par &P [[buffer(0)]], device float *Np [[buffer(1)]], const device float *N0p [[buffer(2)]],
                    const device int *off [[buffer(3)]], const device int *off0 [[buffer(4)]],
                    const device float *kept [[buffer(5)]], const device float *cg [[buffer(6)]],
                    const device float *ks [[buffer(7)]], const device float *Ar [[buffer(8)]],
                    const device float *dd [[buffer(9)]], const device int *nb [[buffer(10)]],
                    const device float *B [[buffer(11)]], const device float *hj [[buffer(12)]],
                    const device float *tab [[buffer(13)]], const device float *nup [[buffer(14)]],
                    const device int *need [[buffer(15)]], device float *act [[buffer(16)]],
                    const device int *dg [[buffer(17)]], const device float *cu [[buffer(18)]],
                    device float *rs [[buffer(20)]], constant sdt_par &T [[buffer(21)]], const device float *tf [[buffer(22)]],
                    const device float *jcp [[buffer(23)]], const device float *jrc [[buffer(24)]],
                    const device float *jus [[buffer(25)]], const device int *jx [[buffer(26)]],
                    const device float *jsc [[buffer(27)]], const device float *jcp2 [[buffer(28)]],
                    const device float *jrc2 [[buffer(29)]],
                    uint g [[thread_position_in_grid]])
{
    // a 1D grid of the cells of the diagonal x the frequencies (the 2D grid, frequencies x cells in threadgroups of
    // 31 x 8, made the sweeps of t50n four times slower on the M3 Max: 7.1 s against 1.7 s, stage 4 of handoff 11)
    const int k = int(g)/P.nsig, l = int(g) - k*P.nsig;
    if(k>=P.cnt)
    return;
    sdw_solve(P,dg[P.off + k],l,Np,N0p,kept,cg,ks,Ar,dd,nb,B,hj,tab,nup,need,act,N0p,cu,nullptr,rs,T,tf,jcp,jrc,jus,jx,jsc,jcp2,jrc2);   // P.snap 0: no Te
}

// 0099: with the frequency shift (P.fs) the work items of a cell (its frequencies, in one threadgroup) take the rows of
// its quadrant before the solve into the threadgroup memory, a barrier, then solve as k_sweep with the inflows from
// l-1 and l+1 from there (Jacobi in the frequencies within the sweep)
kernel void k_sweepf(constant sdw_par &P [[buffer(0)]], device float *Np [[buffer(1)]], const device float *N0p [[buffer(2)]],
                     const device int *off [[buffer(3)]], const device int *off0 [[buffer(4)]],
                     const device float *kept [[buffer(5)]], const device float *cg [[buffer(6)]],
                     const device float *ks [[buffer(7)]], const device float *Ar [[buffer(8)]],
                     const device float *dd [[buffer(9)]], const device int *nb [[buffer(10)]],
                     const device float *B [[buffer(11)]], const device float *hj [[buffer(12)]],
                     const device float *tab [[buffer(13)]], const device float *nup [[buffer(14)]],
                     const device int *need [[buffer(15)]], device float *act [[buffer(16)]],
                     const device int *dg [[buffer(17)]], const device float *cu [[buffer(18)]],
                     const device float *stail [[buffer(19)]], device float *rs [[buffer(20)]],
                     constant sdt_par &T [[buffer(21)]], const device float *tf [[buffer(22)]],
                     const device float *jcp [[buffer(23)]], const device float *jrc [[buffer(24)]],
                     const device float *jus [[buffer(25)]], const device int *jx [[buffer(26)]],
                     const device float *jsc [[buffer(27)]], const device float *jcp2 [[buffer(28)]],
                     const device float *jrc2 [[buffer(29)]],
                     threadgroup float *tg [[threadgroup(0)]],
                     uint g [[thread_position_in_grid]], uint tl [[thread_index_in_threadgroup]])
{
    const int k = int(g)/P.nsig, l = int(g) - k*P.nsig;
    const bool on = k<P.cnt;
    const int s = on ? dg[P.off + k] : 0;
    threadgroup float *X = tg + (int(tl)/P.nsig)*P.nsig*P.nq;
    if(P.fs!=0)
    {
        if(on)
        {
            const device float *Nr = Np + long(s)*P.nbin + P.col0*P.nsig + l*P.nq;
            for(int n=0; n<P.nq; ++n)
            X[l*P.nq + n] = Nr[n];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    // 0101: the rows from the first frequency of the tail of ST4 on are not solved but set after the others (barrier)
    const int lt = (P.tail!=0 && on) ? int(stail[s]) : P.nsig;
    if(on && l<lt)
    sdw_solve(P,s,l,Np,N0p,kept,cg,ks,Ar,dd,nb,B,hj,tab,nup,need,act,N0p,cu,P.fs!=0 ? X : nullptr,rs,T,tf,jcp,jrc,jus,jx,jsc,jcp2,jrc2);
    if(P.tail!=0)
    {
        threadgroup_barrier(mem_flags::mem_device);
        if(on)
        sdw_tail(P,s,l,lt,Np,cg,ks,tab,need,act,rs);
    }
}

struct sdw_step
{
    int off, cnt, astr, pad;
};

kernel void k_sweepq(constant sdw_par *PP [[buffer(0)]], device float *Np [[buffer(1)]], const device float *N0p [[buffer(2)]],
                     const device int *off [[buffer(3)]], const device int *off0 [[buffer(4)]],
                     const device float *kept [[buffer(5)]], const device float *cg [[buffer(6)]],
                     const device float *ks [[buffer(7)]], const device float *Ar [[buffer(8)]],
                     const device float *dd [[buffer(9)]], const device int *nb [[buffer(10)]],
                     const device float *B [[buffer(11)]], const device float *hj [[buffer(12)]],
                     const device float *tab [[buffer(13)]], const device float *nup [[buffer(14)]],
                     const device int *need [[buffer(15)]], device float *act [[buffer(16)]],
                     const device float *Te [[buffer(18)]], const device int *iq [[buffer(19)]],
                     const device int *is [[buffer(20)]], constant sdw_step &S [[buffer(21)]],
                     const device float *cu [[buffer(22)]], device float *rs [[buffer(23)]],
                     constant sdt_par &T [[buffer(24)]], const device float *tf [[buffer(25)]],
                     const device float *jcp [[buffer(26)]], const device float *jrc [[buffer(27)]],
                     const device float *jus [[buffer(28)]], const device int *jx [[buffer(29)]],
                     const device float *jsc [[buffer(30)]],
                     uint g [[thread_position_in_grid]])
{
    const int ns = PP[0].nsig;
    const int k = int(g)/ns, l = int(g) - k*ns;
    if(k>=S.cnt)
    return;
    const int it = S.off + k, q = iq[it];
    sdw_solve(PP[q],is[it],l,Np,N0p,kept,cg,ks,Ar,dd,nb,B,hj,tab,nup,need,act + q*S.astr,Te,cu,nullptr,rs,T,tf,jcp,jrc,jus,jx,jsc,jcp,jrc);
}

kernel void k_snap(constant sdw_par &P [[buffer(0)]], const device float *Np [[buffer(1)]], const device float *tab [[buffer(13)]],
                   const device int *need [[buffer(15)]], device float *Te [[buffer(18)]],
                   uint g [[thread_position_in_grid]])
{
    const int s = int(g)/P.nsig, l = int(g) - s*P.nsig;
    if(s>=P.nslot)
    return;
    sdw_snap(P,s,l,Np,tab,need,Te);
}

// 0093: the pool of the solver into the quadrant blocks of the sweeps (k_qload) and back (k_qstore), one bin per item
// (a grid of bins x slots)
kernel void k_qload(constant sdw_par &P [[buffer(0)]], const device float *Np [[buffer(1)]], const device int *off [[buffer(3)]],
                    const device float *tab [[buffer(13)]], device float *Nq [[buffer(22)]],
                    uint2 g [[thread_position_in_grid]])
{
    sdw_load(P,int(g.y),int(g.x),Np,off,tab,Nq);
}

kernel void k_qstore(constant sdw_par &P [[buffer(0)]], device float *Np [[buffer(1)]], const device int *off [[buffer(3)]],
                     const device float *tab [[buffer(13)]], const device float *Nq [[buffer(22)]],
                     uint2 g [[thread_position_in_grid]])
{
    sdw_store(P,int(g.y),int(g.x),Np,off,tab,Nq);
}

// 0106: the sums of the rows of the quadrant blocks per quadrant after their load (a grid of nsig x slots); Hs of the
// slots from them (k_hrs in place of k_hrow); act of a sweep summed over the frequencies per slot (k_asum)
kernel void k_rsum(constant sdw_par &P [[buffer(0)]], const device float *Nq [[buffer(1)]], const device float *tab [[buffer(13)]],
                   device float *rs [[buffer(20)]],
                   uint2 g [[thread_position_in_grid]])
{
    sdw_rsum(P,int(g.y),int(g.x),Nq,tab,rs);
}

kernel void k_hrs(constant sdw_par &P [[buffer(0)]], const device float *rs [[buffer(1)]], const device float *hw [[buffer(3)]],
                  device float *part [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sdh_rs(P,int(g.y),int(g.x),rs,hw,part);
}

kernel void k_asum(constant sdw_par &P [[buffer(0)]], const device float *act [[buffer(16)]], device float *asum [[buffer(21)]],
                   uint g [[thread_position_in_grid]])
{
    sdw_asum(P,int(g),act,asum);
}

// 0098: Hs of the slots from the quadrant blocks: per slot and frequency (a grid of nsig x slots), then per slot
kernel void k_hrow(constant sdw_par &P [[buffer(0)]], const device float *Nq [[buffer(1)]], const device float *tab [[buffer(2)]],
                   const device float *hw [[buffer(3)]], device float *part [[buffer(4)]],
                   uint2 g [[thread_position_in_grid]])
{
    sdh_row(P,int(g.y),int(g.x),Nq,tab,hw,part);
}

kernel void k_hslot(constant sdw_par &P [[buffer(0)]], const device float *part [[buffer(4)]], device float *hs [[buffer(5)]],
                    uint g [[thread_position_in_grid]])
{
    sdh_slot(P,int(g),part,hs);
}

// 0094: the cells the maximum energy scales within a sweep (entries ce: slot, cell of the fill, step, quadrant, mode; the
// entries G.off .. G.off+G.cnt-1 of one step and quadrant): scaled (one threadgroup per cell), then their source terms as
// the fill evaluates them (k_crows, k_ccell, k_cbins), where the mode asks for them
struct sdc_grp
{
    int off, cnt, ma, nq;
};

inline bool sdc_do(const device int *ce, const device int *capS, int e)
{
    return ce[5*e+4]==3 || capS[e]!=0;
}

kernel void k_cscale(constant sdw_par &P [[buffer(0)]], constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]],
                     device float *Nq [[buffer(3)]], device float *Np [[buffer(4)]], const device int *off [[buffer(5)]],
                     const device float *tab [[buffer(6)]], const device float *depth [[buffer(7)]],
                     const device float *tf [[buffer(8)]], const device int *ce [[buffer(9)]],
                     device float *capE [[buffer(10)]], device int *capS [[buffer(11)]], device float *cp [[buffer(17)]],
                     device float *rs [[buffer(12)]], device float *sc [[buffer(13)]],
                     threadgroup float *tg [[threadgroup(0)]],
                     uint i [[threadgroup_position_in_grid]], uint t [[thread_position_in_threadgroup]],
                     uint nt [[threads_per_threadgroup]])
{
    const int e = G.off + int(i), s = ce[5*e], c = ce[5*e+1];
    for(int l=int(t); l<P.nsig; l+=int(nt))
    sdc_row(P,s,l,Nq,tab,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if(t==0)
    {
    sdc_factor(T,c,depth,tf,tg,capE+e,capS+e);
    cp[16*c+14] = tg[P.nsig];
    // 0107: the factor that scaled the spectrum since the parameters of the cell were written
    if(tg[P.nsig]<1.0f)
    sc[s] *= tg[P.nsig];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for(int b=int(t); b<P.nbin; b+=int(nt))
    sdc_scale(P,s,b,tab,Nq,Np,off,tg);
    // 0106: the sums of the rows of the scaled cell
    for(int l=int(t); l<P.nsig; l+=int(nt))
    sdc_rs(P,s,l,tg[P.nsig],rs);
}

kernel void k_crows(constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]], const device float *Np [[buffer(4)]],
                    const device int *off [[buffer(5)]], const device int *ce [[buffer(9)]], const device int *capS [[buffer(11)]],
                    const device int *cs [[buffer(12)]], device float *rows [[buffer(13)]],
                    const device float *tab [[buffer(6)]],
                    uint2 g [[thread_position_in_grid]])
{
    const int e = G.off + int(g.y);
    if(int(g.y)>=G.cnt || !sdc_do(ce,capS,e))
    return;
    sdt_rows(T,ce[5*e+1],int(g.x),Np,cs,off,tab,rows);
}

kernel void k_ccell(constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]], const device float *depth [[buffer(7)]],
                    const device float *tf [[buffer(8)]], const device int *ce [[buffer(9)]], const device int *capS [[buffer(11)]],
                    const device int *cs [[buffer(12)]], const device float *rows [[buffer(13)]], const device float *kc [[buffer(14)]],
                    const device float *cg [[buffer(15)]], const device float *us [[buffer(16)]], device float *cp [[buffer(17)]],
                    device float *rc [[buffer(18)]], device int *slot [[buffer(19)]], device float *hj [[buffer(20)]],
                    const device float *s4 [[buffer(27)]], device int *jx [[buffer(3)]], device float *sc [[buffer(4)]],
                    device float *cp2 [[buffer(5)]], device float *rc2 [[buffer(6)]],
                    uint g [[thread_position_in_grid]])
{
    const int e = G.off + int(g);
    if(int(g)>=G.cnt || !sdc_do(ce,capS,e))
    return;
    const int c = ce[5*e+1];
    // 0107 (no kept terms): scaled for this quadrant alone, the parameters for its sweep beside those of the cell
    if(T.jit!=0 && ce[5*e+4]<2)
    {
    sdc_cellalt(T,e,ce[5*e],c,ce[5*e+3],rows,kc,cg,depth,us,cs,tf,cp,slot,s4,jx,cp2,rc2);
    return;
    }
    if(T.jit!=0)
    sc[ce[5*e]] = 1.0f;                             // the parameters of the cell are those of the scaled spectrum now
    sdt_cell(T,c,rows,kc,cg,depth,us,cs,tf,cp,rc,slot,s4);
    sdc_unscale(T,c,cp);
    if(T.mp!=0)
    slot[c] = cp[c*16]>0.0f ? cs[c] : -1;           // 0104: scaled to the maximum, its DIA evaluated (k_cmpcell)
    cp[c*16+1] = float(int(cp[c*16+1]) | 1);        // filled: the terms of the scaled spectrum are written
    if(ce[5*e+4]>=2)
    hj[ce[5*e]] = cp[c*16+2];
}

// 0101: ST4 of a scaled cell (k_swind; the directions k_cbins writes)
kernel void k_cswind(constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]], const device float *Np [[buffer(4)]],
                     const device int *off [[buffer(5)]], const device float *tab [[buffer(6)]], const device int *ce [[buffer(9)]],
                     const device int *capS [[buffer(11)]], const device int *cs [[buffer(12)]], const device float *rows [[buffer(13)]],
                     const device float *kc [[buffer(14)]], const device float *cg [[buffer(15)]], device float *us [[buffer(16)]],
                     device float *kept [[buffer(21)]], const device int *col [[buffer(22)]],
                     device float *s4 [[buffer(27)]], device float *stail [[buffer(28)]], const device float *st [[buffer(29)]],
                     constant sds_par &S [[buffer(30)]], threadgroup float *tg [[threadgroup(0)]],
                     uint gi [[threadgroup_position_in_grid]], uint sgi [[simdgroup_index_in_threadgroup]],
                     uint nsg [[simdgroups_per_threadgroup]], uint lane [[thread_index_in_simdgroup]],
                     uint W [[threads_per_simdgroup]])
{
    const int i = int(gi)*int(nsg) + int(sgi), e = G.off + i;
    if(i>=G.cnt || !sdc_do(ce,capS,e))
    return;
    sds_par Sc = S;
    if(ce[5*e+4]<2)
    {
        Sc.wa = G.ma;
        Sc.wb = G.ma+G.nq-1;
    }
    sds_wind(Sc,T,ce[5*e+1],int(lane),int(W),st,Np,cs,off,tab,kc,cg,rows,s4,us,stail,col,kept,tg + int(sgi)*((sds_floats(S)+3)/4*4));
}

kernel void k_cbins(constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]], const device float *Np [[buffer(4)]],
                    const device float *N0p [[buffer(0)]], const device int *off0 [[buffer(10)]],
                    const device int *off [[buffer(5)]], const device float *tf [[buffer(8)]], const device int *ce [[buffer(9)]],
                    const device int *capS [[buffer(11)]], const device int *cs [[buffer(12)]], const device float *kc [[buffer(14)]],
                    const device float *us [[buffer(16)]], const device float *cp [[buffer(17)]], const device float *rc [[buffer(18)]],
                    device float *kept [[buffer(21)]], const device int *col [[buffer(22)]], const device float *Sd [[buffer(23)]],
                    const device float *Ld [[buffer(24)]], device float *A [[buffer(25)]], device float *B [[buffer(26)]],
                    const device float *tab [[buffer(6)]],
                    uint2 g [[thread_position_in_grid]])
{
    const int e = G.off + int(g.y), m = int(g.x);
    if(int(g.y)>=G.cnt || m>=T.ndir || !sdc_do(ce,capS,e))
    return;
    // 0104: with the DIA of A 769 2 the terms of all directions (A, B), those of the quadrant kept (mode 1)
    sdt_par Tc = T;
    Tc.wa = G.ma;
    Tc.wn = ce[5*e+4]>=2 ? 0 : G.nq;
    if(T.mp==0 && !sdt_kw(Tc,m))
    return;
    sdt_bins(Tc,ce[5*e+1],m,Np,T.mp!=0 ? N0p : Np,off,T.mp!=0 ? off0 : off,kc,us,cs,tf,col,cp,rc,Sd,Ld,tab,kept,A,B);
}

// stage 8: the DIA of A 769 2 of one cell per threadgroup (sdm_* of seastate_device_kernels.h), cells cell0 + the
// threadgroup; the threadgroup memory: sdm_floats(P) floats; sdm_nj(P) ndir threads, thread t: direction t mod ndir and
// the rows t/ndir and t/ndir + sdm_nj(P)
kernel void k_mpcell(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                     const device float *fr [[buffer(2)]], const device float *A [[buffer(10)]],
                     const device float *B [[buffer(11)]], const device int *slot [[buffer(12)]],
                     device float *NS [[buffer(13)]], const device int *cs [[buffer(16)]],
                     const device float *cp [[buffer(19)]], device float *kept [[buffer(22)]], const device int *col [[buffer(23)]],
                     const device float *Np [[buffer(24)]], const device int *off [[buffer(26)]],
                     const device float *qt [[buffer(29)]],
                     constant sdt_par &T [[buffer(30)]], threadgroup float *tg [[threadgroup(0)]],
                     uint gc [[threadgroup_position_in_grid]], uint t [[thread_position_in_threadgroup]])
{
    const int c = P.cell0 + int(gc);
    if(c>=P.ncell || slot[c]<0)
    return;

    const device float *Nc = (T.pool!=0 ? Np : N) + sdt_nb(T,c,cs,off);
    const int m = int(t)-int(t)/P.ndir*P.ndir, j = int(t)/P.ndir, l = j + sdm_nj(P);
    const sdm_col x = sdm_cols(P,m);
    sdm_load(P,T,4,j,m,Nc,qt,fr,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sdm_own o = sdm_inter(P,x,j,m,cp[16*c+8],fr,tg);
    sdm_own u = sdm_inter(P,x,l,m,cp[16*c+8],fr,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    o = sdm_pass1(P,T,x,c,j,m,fr,A,B,slot[c],NS,cs,col,kept,tg,o);
    u = sdm_pass1(P,T,x,c,l,m,fr,A,B,slot[c],NS,cs,col,kept,tg,u);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sdm_fold(P,j,m,o,tg);
    sdm_fold(P,l,m,u,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sdm_pass2(P,T,x,c,j,m,fr,cs,col,kept,tg,o);
    sdm_pass2(P,T,x,c,l,m,fr,cs,col,kept,tg,u);
}

// 0104: k_mpcell of the cells the maximum energy scales within the sweeps (after k_cbins): the spectra from the pool
kernel void k_cmpcell(constant sdk_par &P [[buffer(0)]], constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]],
                      const device float *Np [[buffer(4)]], const device int *off [[buffer(5)]], const device float *tab [[buffer(6)]],
                      const device int *ce [[buffer(9)]], const device int *capS [[buffer(11)]],
                      const device int *cs [[buffer(12)]], const device float *cp [[buffer(17)]], const device int *slot [[buffer(19)]],
                      device float *kept [[buffer(21)]], const device int *col [[buffer(22)]], const device float *fr [[buffer(23)]],
                      device float *NS [[buffer(24)]], const device float *A [[buffer(25)]], const device float *B [[buffer(26)]],
                      threadgroup float *tg [[threadgroup(0)]],
                      uint i [[threadgroup_position_in_grid]], uint t [[thread_position_in_threadgroup]])
{
    const int e = G.off + int(i), c = ce[5*e+1];
    if(!sdc_do(ce,capS,e) || slot[c]<0)
    return;

    sdt_par Tc = T;
    Tc.wa = G.ma;
    Tc.wn = ce[5*e+4]>=2 ? 0 : G.nq;
    const device float *Nc = Np + sdt_nb(T,c,cs,off);
    const int m = int(t)-int(t)/P.ndir*P.ndir, j = int(t)/P.ndir, l = j + sdm_nj(P);
    const sdm_col x = sdm_cols(P,m);
    sdm_load(P,Tc,4,j,m,Nc,tab,fr,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sdm_own o = sdm_inter(P,x,j,m,cp[16*c+8],fr,tg);
    sdm_own u = sdm_inter(P,x,l,m,cp[16*c+8],fr,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    o = sdm_pass1(P,Tc,x,c,j,m,fr,A,B,slot[c],NS,cs,col,kept,tg,o);
    u = sdm_pass1(P,Tc,x,c,l,m,fr,A,B,slot[c],NS,cs,col,kept,tg,u);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sdm_fold(P,j,m,o,tg);
    sdm_fold(P,l,m,u,tg);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sdm_pass2(P,Tc,x,c,j,m,fr,cs,col,kept,tg,o);
    sdm_pass2(P,Tc,x,c,l,m,fr,cs,col,kept,tg,u);
}

// 0126: the DIA of A 769 0, 1 of one cell per threadgroup (sdd_*), before k_tbins, which reads S and L; the threads as
// k_mpcell
kernel void k_dcell(constant sdk_par &P [[buffer(0)]], const device float *N [[buffer(1)]],
                    const device float *fr [[buffer(2)]], device float *S [[buffer(6)]], device float *L [[buffer(7)]],
                    const device int *cs [[buffer(16)]], const device float *cp [[buffer(19)]],
                    const device float *Np [[buffer(24)]], const device int *off [[buffer(26)]],
                    const device float *qt [[buffer(29)]],
                    constant sdt_par &T [[buffer(30)]], threadgroup float *tg [[threadgroup(0)]],
                    uint gc [[threadgroup_position_in_grid]], uint t [[thread_position_in_threadgroup]])
{
    const int c = P.cell0 + int(gc);
    if(c>=P.ncell)
    return;

    const device float *Nc = (T.pool!=0 ? Np : N) + sdt_nb(T,c,cs,off);
    const int m = int(t)-int(t)/P.ndir*P.ndir, j = int(t)/P.ndir, l = j + sdm_nj(P);
    const sdm_col x = sdm_cols(P,m);
    sdd_sum a, b;
    a.s = 0.0f; a.l = 0.0f; b.s = 0.0f; b.l = 0.0f;
    sdm_load(P,T,3,j,m,Nc,qt,fr,tg);
    for(int h=0; h<2; ++h)
    {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        a = sdd_inter(P,x,h,j,m,cp[16*c+8],fr,tg,a);
        b = sdd_inter(P,x,h,l,m,cp[16*c+8],fr,tg,b);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        a = sdd_gather(P,x,h,j,tg,a);
        b = sdd_gather(P,x,h,l,tg,b);
    }
    sdd_out(P,c,j,m,fr,a,S,L);
    sdd_out(P,c,l,m,fr,b,S,L);
}

// 0126: k_dcell of the cells the maximum energy scales within the sweeps, before k_cbins
kernel void k_cdcell(constant sdk_par &P [[buffer(0)]], constant sdt_par &T [[buffer(1)]], constant sdc_grp &G [[buffer(2)]],
                     const device float *Np [[buffer(4)]], const device int *off [[buffer(5)]], const device float *tab [[buffer(6)]],
                     const device int *ce [[buffer(9)]], const device int *capS [[buffer(11)]],
                     const device int *cs [[buffer(12)]], const device float *cp [[buffer(17)]],
                     device float *S [[buffer(23)]], device float *L [[buffer(24)]], const device float *fr [[buffer(25)]],
                     threadgroup float *tg [[threadgroup(0)]],
                     uint i [[threadgroup_position_in_grid]], uint t [[thread_position_in_threadgroup]])
{
    const int e = G.off + int(i), c = ce[5*e+1];
    if(!sdc_do(ce,capS,e))
    return;

    const device float *Nc = Np + sdt_nb(T,c,cs,off);
    const int m = int(t)-int(t)/P.ndir*P.ndir, j = int(t)/P.ndir, l = j + sdm_nj(P);
    const sdm_col x = sdm_cols(P,m);
    sdd_sum a, b;
    a.s = 0.0f; a.l = 0.0f; b.s = 0.0f; b.l = 0.0f;
    sdm_load(P,T,3,j,m,Nc,tab,fr,tg);
    for(int h=0; h<2; ++h)
    {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        a = sdd_inter(P,x,h,j,m,cp[16*c+8],fr,tg,a);
        b = sdd_inter(P,x,h,l,m,cp[16*c+8],fr,tg,b);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        a = sdd_gather(P,x,h,j,tg,a);
        b = sdd_gather(P,x,h,l,tg,b);
    }
    sdd_out(P,c,j,m,fr,a,S,L);
    sdd_out(P,c,l,m,fr,b,S,L);
}

kernel void k_tadd(constant sdt_par &T [[buffer(0)]], const device float *G [[buffer(6)]],
                   const device float *L [[buffer(7)]], const device int *slot [[buffer(12)]],
                   const device int *cs [[buffer(16)]], device float *kept [[buffer(22)]],
                   const device int *col [[buffer(23)]],
                   uint2 g [[thread_position_in_grid]])
{
    sdt_add(T,int(g.y),int(g.x),cs,col,slot,G,L,kept);
}

)MSL";

    enum {PS_MOMENTS, PS_SA, PS_GATHER, PS_MPC, PS_MPG, PS_MPR, PS_TROWS, PS_TCELL, PS_TBINS, PS_TADD, PS_SWEEP, PS_TGATHER, PS_SWEEPQ, PS_SNAP, PS_MPCELL, PS_QLOAD, PS_QSTORE, PS_CSCALE, PS_CROWS, PS_CCELL, PS_CBINS, PS_HROW, PS_HSLOT, PS_SWEEPF, PS_SWIND, PS_CSWIND, PS_CMPCELL, PS_TRSUM, PS_RSUM, PS_HRS, PS_ASUM, PS_DCELL, PS_CDCELL, PS_N};
    const char *ps_names[PS_N] = {"k_moments","k_sa","k_gather","k_mpc","k_mpg","k_mpr","k_trows","k_tcell","k_tbins","k_tadd",
                                  "k_sweep","k_tgather","k_sweepq","k_snap","k_mpcell","k_qload","k_qstore","k_cscale",
                                  "k_crows","k_ccell","k_cbins","k_hrow","k_hslot","k_sweepf","k_swind","k_cswind","k_cmpcell",
                                  "k_trsum","k_rsum","k_hrs","k_asum","k_dcell","k_cdcell"};

    //  device, queue and kernels: once per process
    struct metal_ctx
    {
        obj device = nullptr, queue = nullptr;
        obj ps[PS_N] = {};
        std::string err, name;
        bool ok = false;
    };

    metal_ctx& context()
    {
        static metal_ctx c;
        static bool init = false;
        if(init) return c;
        init = true;

        objc_rt &r = rt();
        if(!r.ok)
        {
            c.err = r.err;
            return c;
        }

        pool p;
        c.device = r.create_device();
        if(!c.device)
        {
            c.err = "no Metal GPU found";
            return c;
        }
        c.name = cstr(msg<obj>(c.device,SDK_SEL("name")));
        c.queue = msg<obj>(c.device,SDK_SEL("newCommandQueue"));

        std::string src = "#include <metal_stdlib>\nusing namespace metal;\n";
        src += sdk_prelude;
        src += "\n";
        src += sdk_kernel_source;
        src += "\n";
        src += sdk_entries;

        obj opts = msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),SDK_SEL("alloc")),SDK_SEL("init"));
        obj e = nullptr;
        obj lib = msg<obj>(c.device,SDK_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
        release(opts);
        if(!lib)
        {
            c.err = "Metal kernel compilation failed: "+describe(e);
            return c;
        }

        c.ok = true;
        for(int k=0; k<PS_N && c.ok; ++k)
        {
            obj fn = msg<obj>(lib,SDK_SEL("newFunctionWithName:"),nsstring(ps_names[k]));
            if(!fn)
            {
                c.err = std::string("Metal kernel ")+ps_names[k]+" not found";
                c.ok = false;
                break;
            }
            obj pe = nullptr;
            c.ps[k] = msg<obj>(c.device,SDK_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
            release(fn);
            if(!c.ps[k])
            {
                c.err = std::string("Metal pipeline ")+ps_names[k]+": "+describe(pe);
                c.ok = false;
            }
        }
        release(lib);
        return c;
    }

    class seastate_device_metal final : public seastate_device
    {
    public:
        explicit seastate_device_metal(metal_ctx &c) : ctx(c)
        {
            label = "Metal GPU ("+c.name+")";
        }

        ~seastate_device_metal() override
        {
            if(pending)
            {
                msg<void>(pending,SDK_SEL("waitUntilCompleted"));
                release(pending);
            }
            for(obj b : bufs)
            release(b);
            if(bpN0 && bpN0!=bpN) release(bpN0);
            if(bpN) release(bpN);
        }

        const char *name() const override {return label.c_str();}

        bool setup(const seastate_grid &g, int ns, bool mp_, std::string &err) override
        {
            if(!supported(g,err,false))
            return false;

            nslot = ns;
            mp = mp_;
            std::vector<float> fr;
            tables(g,&K,fr);
            K.ncell = ns;
            nf = mp ? 6 : 8;
            //  the scratch array: A 769 2 keeps the interactions of all cells between start() and finish() if it may
            double budget = 1024.0e6;
            if(mp)
            {
                const double rec = double(msg<nsuint>(ctx.device,SDK_SEL("recommendedMaxWorkingSetSize")));
                const double mxb = double(msg<nsuint>(ctx.device,SDK_SEL("maxBufferLength")));
                budget = std::max(budget,std::min(std::min(4096.0e6,rec/8.0),mxb));
            }
            nbatch = batch(K.nrow,K.ndir,nf,ns,budget);
            //  stage 8: the DIA of A 769 2 per cell in the threadgroup memory, where it fits
            tgbytes = ((size_t(sdk_kern::sdm_floats(K))*4 + 15)/16)*16;
            const nsuint mpt = nsuint(sdk_kern::sdm_nj(K)*K.ndir);
            mpcell = mp && sdk_kern::sdm_fits(K)!=0
                  && mpt<=msg<nsuint>(ctx.ps[PS_MPCELL],SDK_SEL("maxTotalThreadsPerThreadgroup"))
                  && mpt<=msg<nsuint>(ctx.ps[PS_CMPCELL],SDK_SEL("maxTotalThreadsPerThreadgroup"))
                  && tgbytes<=size_t(msg<nsuint>(ctx.device,SDK_SEL("maxThreadgroupMemoryLength")));
            mpdia = mpcell;

            const size_t nb = size_t(ns)*g.nbin;
            //  N, the DIA results (S and L, A 769 2: G and L) per cell and bin and the scratch of the interactions from
            //  their first use on (cell_arrays): the fill that reads the spectra from the pools without the DIA needs
            //  none of them (Widar 250 m: 16 GB)
            bk = buffer(size_t(ns)*g.nsig*4,err);
            bd = buffer(size_t(ns)*4,err);
            bc = buffer(size_t(ns)*4,err);
            bdum = buffer(16,err);
            bR = buffer(mp ? nb*4 : 16,err);
            bSA = buffer(mp ? nb*4 : 16,err);
            bSB = buffer(mp ? nb*4 : 16,err);
            bNS = buffer(mp ? nb*4 : 16,err);
            bSl = buffer(mp ? size_t(ns)*4 : 16,err);
            //  the scratch of the interactions (mpc, mpg): not with k_mpcell, unless the DIA alone is evaluated (wbuf)
            bW = buffer(16,err);
            wfull = false;
            bfr = buffer(fr.size()*4,err);
            if(!bk || !bd || !bc || !bdum || !bR || !bSA || !bSB || !bNS || !bSl || !bW || !bfr)
            return false;

            std::memcpy(contents(bfr),fr.data(),fr.size()*4);
            pk = (float*)contents(bk);
            pd = (float*)contents(bd);
            if(mp)
            {
                pSA = (float*)contents(bSA);
                pSB = (float*)contents(bSB);
                pNS = (float*)contents(bNS);
                pSlot = (int*)contents(bSl);
                for(size_t n=0; n<nb; ++n)
                pNS[n] = -1.0f;
                for(int n=0; n<ns; ++n)
                pSlot[n] = -1;
            }
            return true;
        }

        bool cell_arrays(std::string &err) override
        {
            if(bN!=nullptr)
            return true;
            const size_t nb = size_t(nslot)*size_t(K.nbin);
            bN = buffer(nb*4,err);
            bA = buffer(nb*4,err);
            bB = buffer(nb*4,err);
            if(!bN || !bA || !bB)
            return false;
            pN = (float*)contents(bN);
            pA = (float*)contents(bA);
            pB = (float*)contents(bB);
            return mpcell || wbuf(err);
        }

        bool evaluate(int n, std::string &err) override
        {
            if(!cell_arrays(err))
            return false;

            if(mp)
            return start(n,err) && finish(n,err);

            if(!wbuf(err))
            return false;
            const auto t0 = std::chrono::steady_clock::now();
            obj cb = encode(std::min(n,nslot),0);
            const bool ok = wait(cb,err);
            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            ++calls;
            return ok;
        }

        bool start(int n, std::string &err) override
        {
            if(!mp || n<=0)
            return true;
            if(!cell_arrays(err) || !wbuf(err))
            return false;

            const auto t0 = std::chrono::steady_clock::now();
            bool ok = true;
            if(pending)
            ok = wait(pending,err);
            pending = encode(std::min(n,nslot),1);
            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return ok;
        }

        bool finish(int n, std::string &err) override
        {
            if(!mp || n<=0)
            return true;
            if(!wbuf(err))
            return false;

            const auto t0 = std::chrono::steady_clock::now();
            bool ok = true;
            if(pending)
            ok = wait(pending,err);
            pending = nullptr;
            if(ok)
            ok = wait(encode(std::min(n,nslot),2),err);
            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            ++calls;
            return ok;
        }

        bool terms(const seastate_grid &g, const seastate_source_param &sp, int width, const int *col, std::string &err) override
        {
            if(!terms_supported(sp,err))
            return false;

            std::vector<float> tf;
            terms_tables(g,sp,mp,width,&T,tf);
            T.ncell = nslot;

            bcg = buffer(size_t(nslot)*g.nsig*4,err);
            bus = buffer(3*size_t(nslot)*4,err);
            bcs = buffer(size_t(nslot)*4,err);
            bn0 = buffer(mp ? size_t(nslot)*g.nbin*4 : 16,err);
            btf = buffer(tf.size()*4,err);
            bcp = buffer(16*size_t(nslot)*4,err);
            brc = buffer(4*size_t(nslot)*g.nsig*4,err);
            brows = buffer(size_t(nslot)*g.nsig*4,err);
            // 0107: the kept terms from the first fill that keeps them (kept_alloc)
            nkept = size_t(nslot)*2*g.nsig*size_t(width);
            bkept = nullptr;
            pkept = nullptr;
            tlocal = (T.dia==0 && !mp && T.tri==0 && T.st4==0);
            bcol = buffer(2*size_t(g.ndir)*4,err);
            if(!bcg || !bus || !bcs || !bn0 || !btf || !bcp || !brc || !brows || !bcol)
            return false;

            std::memcpy(contents(btf),tf.data(),tf.size()*4);
            std::memcpy(contents(bcol),col,2*size_t(g.ndir)*4);
            // 0101: ST4, the state per cell, the first frequency of the tail per slot, the tables
            bs4 = buffer(16*size_t(nslot)*4,err);
            if(!bs4)
            return false;
            ps4 = (float*)contents(bs4);
            if(T.st4!=0)
            {
                std::vector<float> st;
                st4_tables(g,sp,&S4,st);
                S4.ncell = nslot;
                bstail = buffer(size_t(nslot)*4,err);
                bst4 = buffer(st.size()*4,err);
                if(!bstail || !bst4)
                return false;
                std::memcpy(contents(bst4),st.data(),st.size()*4);
                float *t = (float*)contents(bstail);
                for(int i=0; i<nslot; ++i)
                t[i] = float(g.nsig);
            }
            pcg = (float*)contents(bcg);
            pus = (float*)contents(bus);
            pcs = (int*)contents(bcs);
            pn0 = (float*)contents(bn0);
            pcp = (float*)contents(bcp);
            // 0126: the DIA of A 769 0, 1 in one threadgroup per cell (sdd_*)
            dgbytes = ((size_t(sdk_kern::sdd_floats(K))*4 + 15)/16)*16;
            const nsuint ddt = nsuint(sdk_kern::sdm_nj(K)*K.ndir);
            dcell = T.dia!=0 && !mp && sdk_kern::sdd_fits(K)!=0
                 && ddt<=msg<nsuint>(ctx.ps[PS_DCELL],SDK_SEL("maxTotalThreadsPerThreadgroup"))
                 && ddt<=msg<nsuint>(ctx.ps[PS_CDCELL],SDK_SEL("maxTotalThreadsPerThreadgroup"))
                 && dgbytes<=size_t(msg<nsuint>(ctx.device,SDK_SEL("maxThreadgroupMemoryLength")));
            mpdia = mpcell || dcell;
            tset = true;
            return true;
        }

        bool fill(int n, float rdt, std::string &err) override
        {
            n = std::min(n,nslot);
            if(n<=0)
            return true;

            const auto t0 = std::chrono::steady_clock::now();
            bool ok = true;
            if(pending)
            {
                ok = wait(pending,err);
                pending = nullptr;
            }
            //  the arrays per cell and bin where the kernels take the spectra from them or evaluate the DIA
            if(ok && (!pool_read() || T.dia!=0 || mp))
            ok = cell_arrays(err);
            // 0107: the kept terms, unless the sweeps evaluate them (jit)
            if(ok && !jit)
            ok = kept_alloc(err);
            if(ok)
            ok = wait(encode_terms(n,rdt),err);
            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            ++calls;
            return ok;
        }

        //  stage 3: the sweeps
        bool sweep_init(int nslot_, int width, const std::vector<float> &tab, const std::vector<float> &nup,
                        const std::vector<int> (&diag)[4], const std::vector<int> (&dstart)[4], std::string &err) override
        {
            if(!tset)
            {
                err = "the sweeps need the source terms on the device";
                return false;
            }
            swn = nslot_;
            swidth = width;
            const size_t ns = size_t(K.nsig);
            boff = buffer(size_t(swn)*4,err);
            boff0 = buffer(size_t(swn)*4,err);
            bnb = buffer(size_t(nbs)*swn*4,err);     //  4 per slot: the neighbours; 8: the cells of A 796 2 (0165: refined grid 4, 8, 8)
            bneed = buffer(size_t(swn)*4,err);
            bscg = buffer(size_t(swn+xrow)*ns*4,err);
            bsk = buffer(size_t(swn)*ns*4,err);
            bar = buffer(size_t(swn)*ns*4,err);
            bdd = buffer(4*size_t(swn)*4,err);
            bcu = buffer(8*size_t(swn+xrow)*4,err);
            bhj = buffer(size_t(swn)*4,err);
            bact = buffer(12*size_t(swn)*ns*4,err);
            //  0106: the sums of the rows per quadrant, act summed per slot (4 quadrants, at the same time)
            //  0107: per slot the cell of the fill and the marks of the scaled cells, the factor of the scaling
            bjx = buffer(5*size_t(swn)*4,err);
            bsc = buffer(size_t(swn)*4,err);
            brs = buffer(4*size_t(swn)*ns*4,err);
            basum = buffer(12*size_t(swn)*4,err);
            btab = buffer(tab.size()*4,err);
            bnup = buffer(std::max<size_t>(1,nup.size())*4,err);
            for(int q=0; q<4; ++q)
            bdg[q] = buffer(std::max<size_t>(1,diag[q].size())*4,err);
            //  0093: the spectra of the sweeps in quadrant blocks (and N_old where it is another pool: by sweep_load)
            bNq = buffer(size_t(swn)*size_t(K.nbin)*4,err);
            if(!boff || !boff0 || !bnb || !bneed || !bscg || !bsk || !bar || !bdd || !bcu || !bhj || !bact || !btab || !bnup
               || !bdg[0] || !bdg[1] || !bdg[2] || !bdg[3] || !bNq || !brs || !basum || !bjx || !bsc)
            return false;
            pjx = (int*)contents(bjx);
            psc = (float*)contents(bsc);
            for(int n=0; n<swn; ++n)
            {
                pjx[5*n] = -1;
                psc[n] = 1.0f;
            }
            prs = (float*)contents(brs);
            pasum = (float*)contents(basum);
            pq = (float*)contents(bNq);
            pcu = (float*)contents(bcu);

            std::memcpy(contents(btab),tab.data(),tab.size()*4);
            if(!nup.empty())
            std::memcpy(contents(bnup),nup.data(),nup.size()*4);
            for(int q=0; q<4; ++q)
            {
                if(!diag[q].empty())
                std::memcpy(contents(bdg[q]),diag[q].data(),diag[q].size()*4);
                wds[q] = dstart[q];
                wdg[q] = diag[q];
            }
            poff = (int*)contents(boff); poff0 = (int*)contents(boff0); pnb = (int*)contents(bnb); pneed = (int*)contents(bneed);
            pscg = (float*)contents(bscg); psk = (float*)contents(bsk); par = (float*)contents(bar); pdd = (float*)contents(bdd);
            phj = (float*)contents(bhj); pact = (float*)contents(bact);
            for(int n=0; n<4*swn; ++n)
            pnb[n] = -1;
            sset = true;
            return true;
        }

        //  the pools of the store taken as they are (unified memory): page-aligned, the length in whole pages
        bool sweep_pools(float *Npool, size_t nN, const float *N0pool, size_t nN0, std::string &err) override
        {
            if(Npool==wNp && nN==wNn && N0pool==wN0p && nN0==wN0n && bpN && bpN0)
            return true;

            if(bpN0 && bpN0!=bpN) release(bpN0);
            if(bpN) release(bpN);
            bpN = bpN0 = nullptr;
            wNp = nullptr; wN0p = nullptr;

            bpN = wrap(Npool,nN,err);
            if(!bpN)
            return false;
            bpN0 = (N0pool==Npool) ? bpN : wrap(const_cast<float*>(N0pool),nN0,err);
            if(!bpN0)
            return false;

            wNp = Npool; wNn = nN; wN0p = N0pool; wN0n = nN0;
            return true;
        }

        float *sw_bnd(int nspec) override
        {
            const size_t n = std::max<size_t>(1,size_t(nspec))*size_t(K.nbin);
            if(!bbnd || nbnd<n)
            {
                std::string err;
                obj b = buffer(n*4,err);
                if(!b)
                return nullptr;
                bbnd = b;
                nbnd = n;
            }
            return (float*)contents(bbnd);
        }

        //  one command buffer per quadrant: a dispatch per cell diagonal (the dispatches of a compute encoder run
        //  one after the other), then the wait
        bool sweep(const seastate_sweep_par &Q, int d0, int d1, std::string &err) override
        {
            {
                // (0106: not where act is still to be summed after the last diagonal)
                const std::vector<int> &st = wds[Q.q];
                const size_t de = (d1<0) ? st.size()-1 : std::min(st.size()-1,size_t(d1));
                if((st.empty() || size_t(std::max(d0,0))>=de) && !(Q.act!=0 && d1<0 && !st.empty()))
                return true;
            }
            const auto t0 = std::chrono::steady_clock::now();
            if(!bbnd) sw_bnd(1);
            if(pending)
            {
                if(!wait(pending,err))
                return false;
                pending = nullptr;
            }

            sdk_kern::sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
            P.q = Q.q; P.ma = Q.ma; P.nq = Q.nq; P.mlo = Q.mlo; P.mhi = Q.mhi; P.col0 = Q.col0; P.refr = Q.refr;
            P.lim = Q.lim; P.hasnup = Q.hasnup; P.act = Q.act; P.so = Q.so; P.cur = Q.cur; P.fs = Q.fs; P.comp = Q.comp;
            P.tail = (Q.tail!=0 && T.st4!=0 && bstail) ? 1 : 0;
            P.jit = jit ? 1 : 0;
            std::vector<std::pair<int,float>> tkeep;
            if(T.st4!=0 && bstail)
            for(const seastate_cap &x : capv)
            if(x.mode==1)
            tkeep.push_back({x.slot,((const float*)contents(bstail))[x.slot]});
            P.rdt = Q.rdt; P.limiter = Q.limiter; P.limdt = Q.limdt;
            P.grav = float(seastate_gravity); P.pi = 3.14159265358979323846f;

            obj cb;
            {
                pool pl;
                cb = msg<obj>(ctx.queue,SDK_SEL("commandBuffer"));
                obj e = msg<obj>(cb,SDK_SEL("computeCommandEncoder"));
                // 0099: with the frequency shift k_sweepf (the frequencies of a cell in one threadgroup); 0101: so with the
                // tail of ST4
                const int kps = (P.fs!=0 || P.tail!=0) ? PS_SWEEPF : PS_SWEEP;
                auto bind_sweep = [&]()
                {
                    msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[kps]);
                    bind(e,bNq,1); bind(e,n0q(),2); bind(e,boff,3); bind(e,boff0,4); bind(e,orb(bkept),5); bind(e,bscg,6);
                    bind(e,bsk,7); bind(e,bar,8); bind(e,bdd,9); bind(e,bnb,10); bind(e,bbnd,11); bind(e,bhj,12);
                    bind(e,btab,13); bind(e,bnup,14); bind(e,bneed,15); bind(e,bact,16); bind(e,bdg[Q.q],17);
                    bind(e,bcu,18); bind(e,orb(bstail),19); bind(e,brs,20);
                    bind_jit(e,21,true);
                };
                // 0094: the cells the maximum energy scales; 0103: all before the first diagonal: the scaling and the terms of
                // a cell need its own spectrum alone, and the cells of the diagonals before it do not read it (upwind)
                if(!capv.empty())
                encode_caps(e,0,int(capv.size()),Q.ma,Q.nq,P.rdt);
                bind_sweep();

                nsuint w = msg<nsuint>(ctx.ps[kps],SDK_SEL("maxTotalThreadsPerThreadgroup"));
                if(w>256) w = 256;
                const std::vector<int> &st = wds[Q.q];
                const size_t de = (d1<0) ? st.size()-1 : std::min(st.size()-1,size_t(d1));
                for(size_t d=size_t(std::max(d0,0)); d<de; ++d)
                {
                    P.off = st[d];
                    P.cnt = st[d+1]-st[d];
                    msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
                    const nsuint n1 = nsuint(P.cnt)*nsuint(K.nsig);
                    // 0099: k_sweepf, the frequencies of a cell in one threadgroup, the rows of its quadrant in its memory
                    nsuint wf = w;
                    if(P.fs!=0 || P.tail!=0)
                    {
                        const nsuint cpt = std::max(nsuint(1),std::min(w,nsuint(256))/nsuint(K.nsig));
                        wf = cpt*nsuint(K.nsig);
                        const nsuint tgl = P.fs!=0 ? ((wf*nsuint(P.nq)*4+15)/16)*16 : nsuint(16);
                        msg<void>(e,SDK_SEL("setThreadgroupMemoryLength:atIndex:"),tgl,(nsuint)0);
                    }
                    const mtl_size grid = {n1,1,1}, group = {std::min(wf,n1),1,1};
                    msg<void>(e,SDK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
                }
                // 0106: act summed per slot after the last diagonal
                if(P.act!=0 && d1<0)
                {
                    msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_ASUM]);
                    msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
                    bind(e,bact,16); bind(e,basum,21);
                    dispatch1(e,PS_ASUM,swn);
                }
                msg<void>(e,SDK_SEL("endEncoding"));
                msg<void>(cb,SDK_SEL("commit"));
                gpu_filler::launched(cb);
                msg<obj>(cb,SDK_SEL("retain"));
            }
            const bool ok = wait(cb,err);
            // 0101: a cell scaled in a quadrant after the first (mode 1) takes the tail of ST4 of its new terms in this
            // sweep only, the later sweeps that of the fill (as seastate_implicit::cell)
            for(const auto &x : tkeep)
            ((float*)contents(bstail))[x.first] = x.second;
            capv.clear();
            sweep_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return ok;
        }

        //  the quadrants at the same time (see seastate_device::sweep_qc): the snapshot of the theta ends, then
        //  one dispatch per step (diagonal k of every quadrant), one command buffer
        bool sweep_qc(const seastate_sweep_par *Q, const int *qs, int nq, int k0, int k1, std::string &err) override
        {
            const auto t0 = std::chrono::steady_clock::now();
            if(!bbnd) sw_bnd(1);
            if(!bTe)
            {
                bTe = buffer(size_t(swn)*4*K.nsig*2*4,err);
                if(!bTe)
                return false;
            }
            int mask = 0;
            for(int k=0; k<nq; ++k)
            mask |= 1<<qs[k];
            if(mask!=qcmask)
            {
                std::vector<int> iq, is;
                qcst.clear();
                int nst = 0;
                for(int k=0; k<nq; ++k)
                nst = std::max(nst,int(wds[qs[k]].size())-1);
                for(int d=0; d<nst; ++d)
                {
                    qcst.push_back(int(is.size()));
                    for(int k=0; k<nq; ++k)
                    {
                        const std::vector<int> &sv = wds[qs[k]];
                        if(d+1<int(sv.size()))
                        for(int x=sv[d]; x<sv[d+1]; ++x)
                        {
                            iq.push_back(qs[k]);
                            is.push_back(wdg[qs[k]][size_t(x)]);
                        }
                    }
                }
                qcst.push_back(int(is.size()));
                biq = buffer(std::max<size_t>(1,iq.size())*4,err);
                bis = buffer(std::max<size_t>(1,is.size())*4,err);
                if(!biq || !bis)
                return false;
                if(!iq.empty())
                {
                    std::memcpy(contents(biq),iq.data(),iq.size()*4);
                    std::memcpy(contents(bis),is.data(),is.size()*4);
                }
                qcmask = mask;
            }
            if(pending)
            {
                if(!wait(pending,err))
                return false;
                pending = nullptr;
            }

            sdk_kern::sdw_par PP[4];
            std::memset(PP,0,sizeof(PP));
            for(int k=0; k<nq; ++k)
            {
                const seastate_sweep_par &R = Q[qs[k]];
                sdk_kern::sdw_par &P = PP[qs[k]];
                P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
                P.q = R.q; P.ma = R.ma; P.nq = R.nq; P.mlo = R.mlo; P.mhi = R.mhi; P.col0 = R.col0; P.refr = R.refr;
                P.lim = R.lim; P.hasnup = R.hasnup; P.act = R.act; P.so = R.so; P.snap = 1; P.cur = R.cur; P.fs = 0; P.comp = R.comp;
                P.jit = jit ? 1 : 0;
                P.rdt = R.rdt; P.limiter = R.limiter; P.limdt = R.limdt;
                P.grav = float(seastate_gravity); P.pi = 3.14159265358979323846f;
            }
            for(int q=0; q<4; ++q)
            if(PP[q].nsig==0)
            PP[q].nsig = K.nsig;

            const int nst = int(qcst.size())-1;
            const int e1 = (k1<0) ? nst : std::min(nst,k1);
            bool qact = false;                  // 0106: act still to be summed after the last step
            for(int k=0; k<nq; ++k)
            qact = qact || (k1<0 && PP[qs[k]].act!=0);
            if(std::max(k0,0)>=e1 && k0>0 && !qact)
            return true;

            obj cb;
            {
                pool pl;
                cb = msg<obj>(ctx.queue,SDK_SEL("commandBuffer"));
                obj e = msg<obj>(cb,SDK_SEL("computeCommandEncoder"));
                bind(e,bNq,1); bind(e,n0q(),2); bind(e,boff,3); bind(e,boff0,4); bind(e,orb(bkept),5); bind(e,bscg,6);
                bind(e,bsk,7); bind(e,bar,8); bind(e,bdd,9); bind(e,bnb,10); bind(e,bbnd,11); bind(e,bhj,12);
                bind(e,btab,13); bind(e,bnup,14); bind(e,bneed,15); bind(e,bact,16); bind(e,bTe,18); bind(e,biq,19); bind(e,bcu,22); bind(e,brs,23);
                bind(e,bis,20);
                bind_jit(e,24,false);
                const nsuint w1 = std::min<nsuint>(256,msg<nsuint>(ctx.ps[PS_SWEEPQ],SDK_SEL("maxTotalThreadsPerThreadgroup")));
                const nsuint w2 = std::min<nsuint>(256,msg<nsuint>(ctx.ps[PS_SNAP],SDK_SEL("maxTotalThreadsPerThreadgroup")));

                if(k0<=0)
                {
                    msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_SNAP]);
                    for(int k=0; k<nq; ++k)
                    {
                        msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&PP[qs[k]],(nsuint)sizeof(sdk_kern::sdw_par),(nsuint)0);
                        const nsuint n1 = nsuint(swn)*nsuint(K.nsig);
                        const mtl_size grid = {n1,1,1}, group = {std::min(w2,n1),1,1};
                        msg<void>(e,SDK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
                    }
                }

                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_SWEEPQ]);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)PP,(nsuint)sizeof(PP),(nsuint)0);
                size_t ci = 0;
                for(int k=std::max(k0,0); k<e1; ++k)
                {
                    // 0094: the cells the maximum energy scales at this step, quadrant after quadrant, before it
                    while(ci<capv.size() && capv[ci].step<k)
                    ++ci;
                    if(ci<capv.size() && capv[ci].step==k)
                    {
                        while(ci<capv.size() && capv[ci].step==k)
                        {
                            size_t cj = ci;
                            const int qq = capv[ci].q;
                            while(cj<capv.size() && capv[cj].step==k && capv[cj].q==qq)
                            ++cj;
                            encode_caps(e,int(ci),int(cj),Q[qq].ma,Q[qq].nq,Q[qq].rdt);
                            ci = cj;
                        }
                        bind(e,bNq,1); bind(e,n0q(),2); bind(e,boff,3); bind(e,boff0,4); bind(e,orb(bkept),5); bind(e,bscg,6);
                        bind(e,bsk,7); bind(e,bar,8); bind(e,bdd,9); bind(e,bnb,10); bind(e,bbnd,11); bind(e,bhj,12);
                        bind(e,btab,13); bind(e,bnup,14); bind(e,bneed,15); bind(e,bact,16); bind(e,bTe,18); bind(e,biq,19); bind(e,bcu,22); bind(e,brs,23);
                        bind(e,bis,20);
                        bind_jit(e,24,false);
                        msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_SWEEPQ]);
                        msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)PP,(nsuint)sizeof(PP),(nsuint)0);
                    }
                    struct {int off, cnt, astr, pad;} S = {qcst[size_t(k)],qcst[size_t(k)+1]-qcst[size_t(k)],3*swn*K.nsig,0};
                    if(S.cnt<=0)
                    continue;
                    msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&S,(nsuint)sizeof(S),(nsuint)21);
                    const nsuint n1 = nsuint(S.cnt)*nsuint(K.nsig);
                    const mtl_size grid = {n1,1,1}, group = {std::min(w1,n1),1,1};
                    msg<void>(e,SDK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
                }
                // 0106: act of every quadrant summed per slot after the last step
                if(qact)
                {
                    msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_ASUM]);
                    for(int k=0; k<nq; ++k)
                    if(PP[qs[k]].act!=0)
                    {
                        const nsuint q = nsuint(qs[k]);
                        msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&PP[qs[k]],(nsuint)sizeof(sdk_kern::sdw_par),(nsuint)0);
                        msg<void>(e,SDK_SEL("setBuffer:offset:atIndex:"),bact,(nsuint)(q*nsuint(3)*nsuint(swn)*nsuint(K.nsig)*4),(nsuint)16);
                        msg<void>(e,SDK_SEL("setBuffer:offset:atIndex:"),basum,(nsuint)(q*nsuint(3)*nsuint(swn)*4),(nsuint)21);
                        dispatch1(e,PS_ASUM,swn);
                    }
                }
                msg<void>(e,SDK_SEL("endEncoding"));
                msg<void>(cb,SDK_SEL("commit"));
                gpu_filler::launched(cb);
                msg<obj>(cb,SDK_SEL("retain"));
            }
            const bool ok = wait(cb,err);
            capv.clear();
            sweep_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return ok;
        }

        //  0094: the cells the maximum energy scales in the next sweep
        bool cap_set(const std::vector<seastate_cap> &v, std::string &err) override
        {
            capv = v;
            if(v.empty())
            return true;
            if(!bce || nce<v.size())
            {
                const size_t n = std::max<size_t>(v.size(),size_t(1024));
                bce = buffer(5*n*4,err);
                bcapE = buffer(n*4,err);
                bcapS = buffer(n*4,err);
                if(!bce || !bcapE || !bcapS)
                return false;
                nce = n;
                pcapE = (float*)contents(bcapE);
                pcapS = (int*)contents(bcapS);
            }
            // 0107: the parameters of a cell scaled for one quadrant alone, per entry
            if(jit && (!bcp2 || ncp2<v.size()))
            {
                const size_t n = std::max<size_t>(v.size(),size_t(1024));
                bcp2 = buffer(16*n*4,err);
                brc2 = buffer(4*n*size_t(K.nsig)*4,err);
                if(!bcp2 || !brc2)
                return false;
                ncp2 = n;
            }
            int *ce = (int*)contents(bce);
            for(size_t i=0; i<v.size(); ++i)
            {
                ce[5*i] = v[i].slot; ce[5*i+1] = v[i].cell; ce[5*i+2] = v[i].step; ce[5*i+3] = v[i].q; ce[5*i+4] = v[i].mode;
                pcapE[i] = 0.0f;
                pcapS[i] = 0;
            }
            return true;
        }

        //  0093: the pools into the quadrant blocks of the sweeps (n0: N_old as well, where it is another pool) and back
        bool sweep_load(bool n0, std::string &err) override
        {
            if(!sset || !bpN)
            {
                err = "sweep_load before sweep_init and sweep_pools";
                return false;
            }
            if(n0 && bpN0!=bpN && !bN0q)
            {
                bN0q = buffer(size_t(swn)*size_t(K.nbin)*4,err);
                if(!bN0q)
                return false;
            }
            return qcopy(PS_QLOAD,bpN,boff,bNq,err) && (!n0 || bpN0==bpN || qcopy(PS_QLOAD,bpN0,boff0,bN0q,err));
        }

        bool sweep_store(std::string &err) override
        {
            return qcopy(PS_QSTORE,bpN,boff,bNq,err);
        }

        // 0098: Hs of every slot from the quadrant blocks (k_hrow, k_hslot), into sw_hs()
        bool sweep_hs(const std::vector<float> &hw, std::string &err) override
        {
            const auto t0 = std::chrono::steady_clock::now();
            if(pending)
            {
                if(!wait(pending,err))
                return false;
                pending = nullptr;
            }
            if(!bNq || !btab)
            {
                err = "sweep_hs: no quadrant blocks";
                return false;
            }
            if(nhs!=swn || !bhw || !bhpart || !bhs)
            {
                bhw = buffer(hw.size()*4,err);
                bhpart = buffer(size_t(swn)*size_t(K.nsig)*4,err);
                bhs = buffer(size_t(std::max(swn,1))*4,err);
                if(!bhw || !bhpart || !bhs)
                {
                    if(err.empty())
                    err = "sweep_hs: buffers";
                    return false;
                }
                nhs = swn;
                phs = (float*)contents(bhs);
            }
            std::memcpy(contents(bhw),hw.data(),hw.size()*4);
            sdk_kern::sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
            obj cb;
            {
                pool pl;
                cb = msg<obj>(ctx.queue,SDK_SEL("commandBuffer"));
                obj e = msg<obj>(cb,SDK_SEL("computeCommandEncoder"));
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
                // 0106: from the sums of the rows (k_hrs) where they are kept, not the spectra (k_hrow)
                bind(e,rsload ? brs : bNq,1); bind(e,btab,2); bind(e,bhw,3); bind(e,bhpart,4); bind(e,bhs,5);
                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[rsload ? PS_HRS : PS_HROW]);
                dispatch2(e,rsload ? PS_HRS : PS_HROW,K.nsig,swn);
                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_HSLOT]);
                dispatch1(e,PS_HSLOT,swn);
                msg<void>(e,SDK_SEL("endEncoding"));
                msg<void>(cb,SDK_SEL("commit"));
                gpu_filler::launched(cb);
                msg<obj>(cb,SDK_SEL("retain"));
            }
            const bool ok = wait(cb,err);
            sweep_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return ok;
        }

    private:

        obj bNq = nullptr, bN0q = nullptr;
        obj bhw = nullptr, bhpart = nullptr, bhs = nullptr;     // 0098: Hs of the slots
        int nhs = -1;

        //  N_old of the sweeps: its own quadrant blocks, or those of N (N_old is the spectrum itself: stationary)
        obj n0q() const {return (bpN0!=bpN && bN0q) ? bN0q : bNq;}

        bool qcopy(int k, obj pn, obj of, obj q, std::string &err)
        {
            const auto t0 = std::chrono::steady_clock::now();
            if(pending)
            {
                if(!wait(pending,err))
                return false;
                pending = nullptr;
            }
            sdk_kern::sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
            obj cb;
            {
                pool pl;
                cb = msg<obj>(ctx.queue,SDK_SEL("commandBuffer"));
                obj e = msg<obj>(cb,SDK_SEL("computeCommandEncoder"));
                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[k]);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
                bind(e,pn,1); bind(e,of,3); bind(e,btab,13); bind(e,q,22);
                dispatch2(e,k,K.nbin,swn);
                // 0106: the sums of the rows of the blocks of N just loaded
                if(k==PS_QLOAD && q==bNq && rsload)
                {
                    msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_RSUM]);
                    bind(e,bNq,1); bind(e,brs,20);
                    dispatch2(e,PS_RSUM,K.nsig,swn);
                }
                msg<void>(e,SDK_SEL("endEncoding"));
                msg<void>(cb,SDK_SEL("commit"));
                gpu_filler::launched(cb);
                msg<obj>(cb,SDK_SEL("retain"));
            }
            const bool ok = wait(cb,err);
            sweep_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return ok;
        }

        std::vector<seastate_cap> capv;
        obj bce = nullptr, bcapE = nullptr, bcapS = nullptr;
        size_t nce = 0;

        //  0094: the entries a .. b-1 (one step and quadrant: directions ma .. ma+nq-1): scaled, then their terms
        void encode_caps(obj e, int a, int b, int ma, int nq, float rdt)
        {
            const int cnt = b-a;
            if(cnt<=0)
            return;
            sdk_kern::sdw_par P;
            std::memset(&P,0,sizeof(P));
            P.nslot = swn; P.nsig = K.nsig; P.ndir = K.ndir; P.nbin = K.nbin; P.width = swidth;
            sdk_kern::sdt_par Tn = T;
            Tn.pool = 1;
            Tn.rdt = rdt;
            Tn.jit = jit ? 1 : 0;
            struct {int off, cnt, ma, nq;} G = {a,cnt,ma,nq};
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&Tn,(nsuint)sizeof(Tn),(nsuint)1);
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&G,(nsuint)sizeof(G),(nsuint)2);
            bind(e,bNq,3); bind(e,bpN,4); bind(e,boff,5); bind(e,btab,6); bind(e,bd,7); bind(e,btf,8); bind(e,bce,9);
            bind(e,bcapE,10); bind(e,bcapS,11); bind(e,bcs,12); bind(e,brows,13); bind(e,bk,14); bind(e,bcg,15);
            bind(e,bus,16); bind(e,bcp,17); bind(e,brc,18); bind(e,orb(bSl),19); bind(e,bhj,20); bind(e,orb(bkept),21);
            bind(e,bcol,22); bind(e,bdum,23); bind(e,bdum,24); bind(e,bdum,25); bind(e,bdum,26);
            bind(e,bs4,27); bind(e,orb(bstail),28); bind(e,orb(bst4),29);
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&S4,(nsuint)sizeof(S4),(nsuint)30);

            msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CSCALE]);
            const nsuint tgb = nsuint(((size_t(K.nsig)+1)*4 + 15)/16*16);
            msg<void>(e,SDK_SEL("setThreadgroupMemoryLength:atIndex:"),tgb,(nsuint)0);
            nsuint w = msg<nsuint>(ctx.ps[PS_CSCALE],SDK_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w = 256;
            const mtl_size grid = {(nsuint)cnt,1,1}, group = {w,1,1};
            bind(e,brs,12);                 // 0106: k_cscale, the sums of the rows of the scaled cells
            bind(e,bsc,13);                 // 0107: ... the factor of their scaling
            msg<void>(e,SDK_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
            bind(e,bcs,12);
            bind(e,brows,13);

            msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CROWS]);
            dispatch2(e,PS_CROWS,K.nsig,cnt);
            // 0101: ST4 of the scaled cells
            if(T.st4!=0)
            {
                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CSWIND]);
                dispatch_simd(e,PS_CSWIND,cnt,size_t((sdk_kern::sds_floats(S4)+3)/4)*16);
            }
            // 0107: k_ccell, the marks and the parameters of the cells scaled for one quadrant alone
            bind(e,bjx,3); bind(e,bsc,4); bind(e,orb(bcp2),5); bind(e,orb(brc2),6);
            msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CCELL]);
            dispatch1(e,PS_CCELL,cnt);
            bind(e,bNq,3); bind(e,bpN,4); bind(e,boff,5); bind(e,btab,6);
            if(Tn.jit!=0)
            return;                         // no kept terms: no k_cbins
            // 0104: N_old for A of A 769 2 (k_cbins), then its DIA of the scaled cells, one threadgroup per cell
            const bool dmp = mp && mpcell;
            if(dmp)
            {
                bind(e,bpN0,0); bind(e,boff0,10); bind(e,bSA,25); bind(e,bSB,26);
            }
            else
            {
                // 0126: the DIA of A 769 0, 1 of the scaled cells, read by k_cbins
                if(dcell)
                {
                    msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CDCELL]);
                    msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&K,(nsuint)sizeof(K),(nsuint)0);
                    bind(e,bA,23); bind(e,bB,24); bind(e,bfr,25);
                    dispatch_dia(e,cnt);
                    bind(e,bdum,25);
                }
                bind(e,bpN,0); bind(e,boff,10);
            }
            msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CBINS]);
            dispatch2(e,PS_CBINS,K.ndir,cnt);
            if(dmp)
            {
                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_CMPCELL]);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&K,(nsuint)sizeof(K),(nsuint)0);
                bind(e,bfr,23); bind(e,bNS,24);
                msg<void>(e,SDK_SEL("setThreadgroupMemoryLength:atIndex:"),(nsuint)tgbytes,(nsuint)0);
                const mtl_size gridm = {(nsuint)cnt,1,1}, groupm = {nsuint(sdk_kern::sdm_nj(K)*K.ndir),1,1};
                msg<void>(e,SDK_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),gridm,groupm);
            }
        }

        obj bTe = nullptr, biq = nullptr, bis = nullptr;
        int qcmask = -1;
        std::vector<int> qcst;
        std::vector<int> wdg[4];

        obj wrap(float *ptr, size_t nfloat, std::string &err)
        {
            const size_t page = size_t(getpagesize());
            const size_t len = ((std::max<size_t>(nfloat,1)*4 + page - 1)/page)*page;
            if(reinterpret_cast<uintptr_t>(ptr)%page!=0)
            {
                err = "the pool of the spectra is not page-aligned";
                return nullptr;
            }
            obj b = msg<obj>(ctx.device,SDK_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),(void*)ptr,(nsuint)len,
                             MTL_STORAGE_SHARED,(void*)nullptr);
            if(!b)
            err = "Metal could not take the pool of the spectra ("+std::to_string(len)+" bytes)";
            return b;
        }

        int swn = 0, swidth = 0;
        obj boff = nullptr, boff0 = nullptr, bnb = nullptr, bneed = nullptr, bscg = nullptr, bsk = nullptr, bar = nullptr;
        obj bdd = nullptr, bcu = nullptr, bhj = nullptr, bact = nullptr, btab = nullptr, bnup = nullptr, bbnd = nullptr;
        obj brs = nullptr, basum = nullptr;     // 0106
        obj bjx = nullptr, bsc = nullptr, bcp2 = nullptr, brc2 = nullptr;      // 0107
        size_t nkept = 0, ncp2 = 0;

        void kept_make() override {std::string err; kept_alloc(err);}

        //  0107: the kept terms, from the first fill that keeps them
        bool kept_alloc(std::string &err)
        {
            if(bkept || nkept==0)
            return true;
            bkept = buffer(nkept*4,err);
            if(!bkept)
            return false;
            pkept = (float*)contents(bkept);
            return true;
        }

        //  0107: the constants of the terms and the parameters of the cells for the rows of a sweep (P.jit), from index i0
        void bind_jit(obj e, int i0, bool alt)
        {
            sdk_kern::sdt_par Tn = T;
            Tn.jit = jit ? 1 : 0;
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&Tn,(nsuint)sizeof(Tn),(nsuint)i0);
            bind(e,orb(btf),i0+1); bind(e,orb(bcp),i0+2); bind(e,orb(brc),i0+3); bind(e,orb(bus),i0+4);
            bind(e,bjx,i0+5); bind(e,bsc,i0+6);
            if(alt)
            {
                bind(e,orb(bcp2),i0+7); bind(e,orb(brc2),i0+8);
            }
        }
        obj bdg[4] = {nullptr,nullptr,nullptr,nullptr};
        obj bpN = nullptr, bpN0 = nullptr;
        size_t nbnd = 0, wNn = 0, wN0n = 0;
        float *wNp = nullptr;
        const float *wN0p = nullptr;
        std::vector<int> wds[4];

        //  stage 2: all source terms of the first n cells in one command buffer: the rows, the parameters of the
        //  cells, the DIA (A 733 1 with the limiters), the terms of the bins into the kept terms; A 769 2: both passes
        //  of the conservative DIA and the gains and loss rates added
        //  the full scratch of the interactions, allocated when first needed (k_mpcell does without it)
        bool wbuf(std::string &err)
        {
            if(wfull)
            return true;
            if(pending)
            {
                if(!wait(pending,err))
                return false;
                pending = nullptr;
            }
            // 0111: out of the list of the buffers too: the destructor released it a second time (a crash at the end
            // of a device that had evaluated the DIA alone or A 769 2 without k_mpcell)
            bufs.erase(std::remove(bufs.begin(),bufs.end(),bW),bufs.end());
            release(bW);
            bW = buffer(size_t(nbatch)*K.nrow*K.ndir*size_t(nf)*4,err);
            wfull = bW!=nullptr;
            return wfull;
        }

        obj encode_terms(int n, float rdt)
        {
            pool pl;
            sdk_kern::sdk_par Kn = K;
            Kn.ncell = n;
            sdk_kern::sdt_par Tn = T;
            Tn.ncell = n;
            Tn.rdt = rdt;
            Tn.jit = jit ? 1 : 0;                   // 0107: no kept terms, no k_tbins
            Tn.pool = pool_read() ? 1 : 0;
            if(Tn.pool==1 && qread && (!mp || mpcell) && bNq && btab)
            Tn.pool = 2;                            // 0096: the spectra from the quadrant blocks of the sweeps
            const bool fromp = gather && sset && bpN;
            obj cb = msg<obj>(ctx.queue,SDK_SEL("commandBuffer"));
            obj e = msg<obj>(cb,SDK_SEL("computeCommandEncoder"));

            bind(e,orb(bN),1); bind(e,bfr,2); bind(e,bk,3); bind(e,bd,4); bind(e,bc,5);
            bind(e,orb(bA),6); bind(e,orb(bB),7); bind(e,bW,8); bind(e,bR,9);
            bind(e,bSA,10); bind(e,bSB,11); bind(e,bSl,12); bind(e,bNS,13);
            bind(e,bcg,14); bind(e,bus,15); bind(e,bcs,16); bind(e,bn0,17); bind(e,btf,18);
            bind(e,bcp,19); bind(e,brc,20); bind(e,brows,21); bind(e,orb(bkept),22); bind(e,bcol,23);

            // stage 3: the spectra, N_old, k and c_g from the pools and the sweep arrays
            if(fromp)
            {
                bind(e,Tn.pool==2 ? bNq : bpN,24); bind(e,Tn.pool==2 ? n0q() : bpN0,25); bind(e,boff,26); bind(e,boff0,27); bind(e,bsk,28); bind(e,bscg,29);
                bind(e,btab ? btab : bdum,30);
                kernel_t(e,PS_TGATHER,Tn);
                dispatch2(e,PS_TGATHER,Tn.pool!=0 ? T.nsig : T.nbin,n);
            }
            else
            {
                bind(e,orb(bN),24); bind(e,bn0,25); bind(e,bcs,26); bind(e,bcs,27);   // not read (Tn.pool 0)
                bind(e,bdum,30);
            }

            // 0106: from the quadrant blocks the rows are the sums the sweeps keep (k_trsum)
            if(Tn.pool==2 && brs && rsload)
            {
                bind(e,brs,24);
                kernel_t(e,PS_TRSUM,Tn);
                dispatch2(e,PS_TRSUM,T.nsig,n);
                bind(e,bNq,24);
            }
            else
            {
                kernel_t(e,PS_TROWS,Tn);
                dispatch2(e,PS_TROWS,T.nsig,n);
            }

            // 0101: ST4 (A 732 3, 4) before the other terms: one SIMD group per cell; k_tcell takes its state (8), the
            // places of the DIA's scratch (8, 9, 13) and of A (10) bound back after it
            bind(e,bs4,8);
            if(T.st4!=0)
            {
                sdk_kern::sds_par Sn = S4;
                Sn.ncell = n;
                msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[PS_SWIND]);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&Sn,(nsuint)sizeof(Sn),(nsuint)0);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&Tn,(nsuint)sizeof(Tn),(nsuint)10);
                bind(e,bstail,9); bind(e,bst4,13);
                dispatch_simd(e,PS_SWIND,n,size_t((sdk_kern::sds_floats(S4)+3)/4)*16);
                bind(e,bSA,10); bind(e,bR,9); bind(e,bNS,13);
            }

            kernel_t(e,PS_TCELL,Tn);
            dispatch1(e,PS_TCELL,n);
            bind(e,bW,8);

            if(dcell)
            {
                bind(e,btab ? btab : bdum,29);
                kernel(e,PS_DCELL,Kn);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&Tn,(nsuint)sizeof(Tn),(nsuint)30);
                dispatch_dia(e,n);
                bind(e,btab ? btab : bdum,30);
            }
            else if(T.dia!=0 && !mp)
            {
                kernel(e,PS_MOMENTS,Kn);
                dispatch1(e,PS_MOMENTS,n);
                for(int c0=0; c0<n; c0+=nbatch)
                {
                    sdk_kern::sdk_par Kb = Kn;
                    Kb.cell0 = c0;
                    const int nb = std::min(nbatch,n-c0);
                    kernel(e,PS_SA,Kb);
                    dispatch3(e,PS_SA,K.ndir,K.nrow,nb);
                    kernel(e,PS_GATHER,Kb);
                    dispatch3(e,PS_GATHER,K.ndir,K.nsig,nb);
                }
            }

            if(Tn.jit==0)
            {
                kernel_t(e,PS_TBINS,Tn);
                dispatch2(e,PS_TBINS,T.ndir,n);
            }

            if(mp && mpcell)
            {
                //  stage 8: one threadgroup per cell, the moments, both passes, the ratios and the add in it
                bind(e,btab ? btab : bdum,29);
                kernel(e,PS_MPCELL,Kn);
                msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&Tn,(nsuint)sizeof(Tn),(nsuint)30);
                msg<void>(e,SDK_SEL("setThreadgroupMemoryLength:atIndex:"),(nsuint)tgbytes,(nsuint)0);
                //  (with about 27 kB of threadgroup memory one threadgroup runs on a GPU core at a time)
                const mtl_size grid = {(nsuint)n,1,1}, group = {nsuint(sdk_kern::sdm_nj(K)*K.ndir),1,1};
                msg<void>(e,SDK_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
            }
            else if(mp)
            {
                kernel(e,PS_MOMENTS,Kn);
                dispatch1(e,PS_MOMENTS,n);
                for(int c0=0; c0<n; c0+=nbatch)
                {
                    sdk_kern::sdk_par Kb = Kn;
                    Kb.cell0 = c0;
                    const int nb = std::min(nbatch,n-c0);
                    kernel(e,PS_MPC,Kb);
                    dispatch3(e,PS_MPC,K.ndir,K.nrow,nb);
                    Kb.gonly = 0;
                    kernel(e,PS_MPG,Kb);
                    dispatch3(e,PS_MPG,K.ndir,K.nsig,nb);
                    kernel(e,PS_MPR,Kb);
                    dispatch3(e,PS_MPR,K.ndir,K.nsig,nb);
                    Kb.gonly = 1;
                    kernel(e,PS_MPG,Kb);
                    dispatch3(e,PS_MPG,K.ndir,K.nsig,nb);
                }
                kernel_t(e,PS_TADD,Tn);
                dispatch2(e,PS_TADD,T.ndir,n);
            }

            msg<void>(e,SDK_SEL("endEncoding"));
            msg<void>(cb,SDK_SEL("commit"));
            gpu_filler::launched(cb);
            return msg<obj>(cb,SDK_SEL("retain"));
        }

        //  0126: one threadgroup of the DIA (sdd_*) per cell (the pipeline state is set)
        void dispatch_dia(obj e, int n)
        {
            msg<void>(e,SDK_SEL("setThreadgroupMemoryLength:atIndex:"),(nsuint)dgbytes,(nsuint)0);
            const mtl_size grid = {(nsuint)n,1,1}, group = {nsuint(sdk_kern::sdm_nj(K)*K.ndir),1,1};
            msg<void>(e,SDK_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
        }

        void kernel_t(obj e, int k, const sdk_kern::sdt_par &P)
        {
            msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[k]);
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
        }

        //  0101: one SIMD group per cell (k_swind, k_cswind): threadgroups of four SIMD groups, tgb bytes of threadgroup
        //  memory per SIMD group (the pipeline state is set)
        void dispatch_simd(obj e, int k, long n, size_t tgb)
        {
            nsuint sw = msg<nsuint>(ctx.ps[k],SDK_SEL("threadExecutionWidth"));
            nsuint w = msg<nsuint>(ctx.ps[k],SDK_SEL("maxTotalThreadsPerThreadgroup"));
            if(sw<1) sw = 32;
            nsuint ng = w/sw;
            if(ng>4) ng = 4;
            while(ng>1 && ng*tgb>32768)          // the threadgroup memory of the GPU
            --ng;
            if(ng<1) ng = 1;
            msg<void>(e,SDK_SEL("setThreadgroupMemoryLength:atIndex:"),(nsuint)((ng*tgb + 15)/16*16),(nsuint)0);
            const mtl_size grid = {(nsuint)((n + long(ng) - 1)/long(ng)),1,1}, group = {ng*sw,1,1};
            msg<void>(e,SDK_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
        }

        //  a grid (x, cells) of work items
        void dispatch2(obj e, int k, long nx, long ny)
        {
            nsuint w = msg<nsuint>(ctx.ps[k],SDK_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w = 256;
            nsuint tx = (nsuint)(nx<64 ? nx : 64);
            nsuint ty = w/tx; if(ty<1) ty = 1; if(ty>(nsuint)ny) ty = (nsuint)ny;
            const mtl_size grid = {(nsuint)nx,(nsuint)ny,1}, group = {tx,ty,1};
            msg<void>(e,SDK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
        }

        //  the kernels of the fill read the spectra and N_old from the pools (the gather only k and c_g): with k_mpcell,
        //  and without the DIA (the other source terms alone)
        bool pool_read() const
        {
            return gather && sset && bpN && (mp ? mpcell : (T.dia==0 || dcell));
        }

        //  an array not allocated (not read by the kernels bound to it): a buffer of 16 bytes in its place
        obj orb(obj b) const {return b!=nullptr ? b : bdum;}

        obj buffer(size_t n, std::string &err)
        {
            n = std::max<size_t>(n,16);
            obj b = msg<obj>(ctx.device,SDK_SEL("newBufferWithLength:options:"),(nsuint)n,MTL_STORAGE_SHARED);
            if(!b)
            {
                err = "Metal buffer allocation of "+std::to_string(n)+" bytes failed";
                return nullptr;
            }
            //  (cleared with zeros by Metal: newBufferWithLength:options:)
            bufs.push_back(b);
            bytes += double(n);
            return b;
        }

        static void *contents(obj b){return msg<void*>(b,SDK_SEL("contents"));}

        static void bind(obj e, obj b, int index)
        {
            msg<void>(e,SDK_SEL("setBuffer:offset:atIndex:"),b,(nsuint)0,(nsuint)index);
        }

        void kernel(obj e, int k, const sdk_kern::sdk_par &P)
        {
            msg<void>(e,SDK_SEL("setComputePipelineState:"),ctx.ps[k]);
            msg<void>(e,SDK_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
        }

        void dispatch1(obj e, int k, long n)
        {
            nsuint w = msg<nsuint>(ctx.ps[k],SDK_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w = 256;
            if(w>(nsuint)n) w = (nsuint)n;
            const mtl_size grid = {(nsuint)n,1,1}, group = {w,1,1};
            msg<void>(e,SDK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
        }

        //  a grid (directions, frequencies, cells) of work items
        void dispatch3(obj e, int k, long nx, long ny, long nz)
        {
            nsuint w = msg<nsuint>(ctx.ps[k],SDK_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w = 256;
            nsuint tx = (nsuint)(nx<64 ? nx : 64);
            nsuint ty = w/tx; if(ty<1) ty = 1; if(ty>(nsuint)ny) ty = (nsuint)ny;
            nsuint tz = w/(tx*ty); if(tz<1) tz = 1; if(tz>(nsuint)nz) tz = (nsuint)nz;
            const mtl_size grid = {(nsuint)nx,(nsuint)ny,(nsuint)nz}, group = {tx,ty,tz};
            msg<void>(e,SDK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
        }

        //  a command buffer for the first n cells, committed (retained: wait() releases it).
        //  part 0: the moments and the DIA (A 733 1 with the limiters); A 769 2: part 1 the moments and the gains and
        //  loss rates with ratios 1, part 2 the ratios and the gains with them
        obj encode(int n, int part)
        {
            pool pl;
            sdk_kern::sdk_par Kn = K;
            Kn.ncell = n;
            obj cb = msg<obj>(ctx.queue,SDK_SEL("commandBuffer"));
            obj e = msg<obj>(cb,SDK_SEL("computeCommandEncoder"));

            bind(e,bN,1); bind(e,bfr,2); bind(e,bk,3); bind(e,bd,4); bind(e,bc,5);
            bind(e,bA,6); bind(e,bB,7); bind(e,bW,8); bind(e,bR,9);
            bind(e,bSA,10); bind(e,bSB,11); bind(e,bSl,12); bind(e,bNS,13);

            if(part!=2)
            {
                kernel(e,PS_MOMENTS,Kn);
                dispatch1(e,PS_MOMENTS,n);
            }

            //  the interactions of part 1 are still in the scratch array (one batch)
            const bool kept = (part==2 && n<=nbatch);

            for(int c0=0; c0<n; c0+=nbatch)
            {
                sdk_kern::sdk_par Kb = Kn;
                Kb.cell0 = c0;
                const int nb = std::min(nbatch,n-c0);

                if(part==0)
                {
                    kernel(e,PS_SA,Kb);
                    dispatch3(e,PS_SA,K.ndir,K.nrow,nb);
                    kernel(e,PS_GATHER,Kb);
                    dispatch3(e,PS_GATHER,K.ndir,K.nsig,nb);
                }
                else if(part==1)
                {
                    kernel(e,PS_MPC,Kb);
                    dispatch3(e,PS_MPC,K.ndir,K.nrow,nb);
                    kernel(e,PS_MPG,Kb);
                    dispatch3(e,PS_MPG,K.ndir,K.nsig,nb);
                }
                else
                {
                    if(!kept)
                    {
                        kernel(e,PS_MPC,Kb);
                        dispatch3(e,PS_MPC,K.ndir,K.nrow,nb);
                    }
                    kernel(e,PS_MPR,Kb);
                    dispatch3(e,PS_MPR,K.ndir,K.nsig,nb);
                    Kb.gonly = 1;
                    kernel(e,PS_MPG,Kb);
                    dispatch3(e,PS_MPG,K.ndir,K.nsig,nb);
                }
            }

            msg<void>(e,SDK_SEL("endEncoding"));
            msg<void>(cb,SDK_SEL("commit"));
            gpu_filler::launched(cb);
            return msg<obj>(cb,SDK_SEL("retain"));
        }

        //  the end of a command buffer of encode(); false: its error
        bool wait(obj cb, std::string &err)
        {
            msg<void>(cb,SDK_SEL("waitUntilCompleted"));
            bool ok = true;
            if(msg<long>(cb,SDK_SEL("status"))==MTL_CB_STATUS_ERROR)
            {
                pool pl;
                err = "Metal command buffer failed: "+describe(msg<obj>(cb,SDK_SEL("error")));
                ok = false;
            }
            release(cb);
            return ok;
        }

        metal_ctx &ctx;
        std::string label;
        sdk_kern::sdk_par K;
        int nf = 8, nbatch = 1;
        bool mpcell = false;                // stage 8: the DIA of A 769 2 per cell (k_mpcell)
        bool wfull = false;                 // bW holds the scratch of the interactions
        size_t tgbytes = 0;
        bool dcell = false;                 // 0126: the DIA of A 769 0, 1 per cell (k_dcell)
        size_t dgbytes = 0;
        obj bdum = nullptr, bN = nullptr, bk = nullptr, bd = nullptr, bc = nullptr, bA = nullptr, bB = nullptr, bR = nullptr, bW = nullptr, bfr = nullptr;
        obj bSA = nullptr, bSB = nullptr, bNS = nullptr, bSl = nullptr;
        obj bcg = nullptr, bus = nullptr, bcs = nullptr, bn0 = nullptr, btf = nullptr, bcp = nullptr, brc = nullptr;
        obj brows = nullptr, bkept = nullptr, bcol = nullptr;
        obj bs4 = nullptr, bstail = nullptr, bst4 = nullptr;    // 0101: ST4 (k_swind)
        sdk_kern::sds_par S4;
        sdk_kern::sdt_par T;
        obj pending = nullptr;     // the command buffer of start(), until finish()
        std::vector<obj> bufs;
    };
}

seastate_device *seastate_device_metal_create(std::string &err)
{
    metal_ctx &c = context();
    if(!c.ok)
    {
        err = c.err;
        return nullptr;
    }
    return new seastate_device_metal(c);
}

#else

seastate_device *seastate_device_metal_create(std::string &err)
{
    err = "Metal is not part of this build (macOS only)";
    return nullptr;
}

#endif
