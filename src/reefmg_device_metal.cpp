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

//  REEFMG device for the Apple Silicon GPU (N 16 1 and 2), in plain C++.
//
//  Compiled into every build; active on macOS (reefmg_device.h: REEF3D_METAL,
//  off with -DREEF3D_NO_METAL), elsewhere this file is empty.  No build
//  setting, no framework to link and no Objective-C compiler is needed - the
//  CodeLite project, the Makefile and CMake build it like any other source,
//  precompiled header included:
//
//  - The Objective-C runtime (libobjc) and the Metal framework are opened
//    with dlopen() when N 16 1 or 2 asks for the GPU, and Metal is driven through
//    objc_msgSend with the method names of its Objective-C API (the way
//    Apple's metal-cpp does it).  Objects are reference counted by hand:
//    what new.../alloc returns is released, what a command buffer hands out
//    is retained while it is used.
//  - The kernels are the text of reefmg_device_kernels.h plus the entry
//    points below, compiled at run time (newLibraryWithSource), once per
//    process and shared by every hierarchy: no offline Metal compiler.
//  - The fine level is one MTLBuffer in shared storage, its arrays at the
//    offsets of rmg_layout; it can be the caller's memory (the MPI shared
//    window of reefmg_core), wrapped without a copy.  The coarse levels are
//    one more buffer, every level at its offset in it.
//  - Kernels are queued into one compute encoder of serial dispatch type; the
//    command buffer is committed without a wait at flush() (after every
//    V-cycle, reefmg_device::vcycle) and waited for at sync().
//    The small coarse levels at the bottom of the V-cycle run as one
//    dispatch of one threadgroup (k_tail, see reefmg_device::tail_level).

#include "reefmg_device.h"

#if REEF3D_METAL

#include "gpu_filler.h"
#include "reefmg_device_kernels.h"

#include <dlfcn.h>
#include <unistd.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace
{
    //  the four names reefmg_device_kernels.h leaves to the MSL side
    const char *rmg_metal_prelude = R"MSL(

typedef half rmg_h;
inline float rmg_hf(rmg_h x){return float(x);}
inline rmg_h rmg_toh(float x){return rmg_h(x);}
inline void rmg_barrier(){threadgroup_barrier(mem_flags::mem_device);}
inline void rmg_tbarrier(){threadgroup_barrier(mem_flags::mem_threadgroup);}
inline float rmg_fma(float a, float b, float c){return fma(a,b,c);}
inline float rmg_sqrt(float x){return sqrt(x);}

)MSL";

    //  N 28: the outer iteration in double-float, a library of its own compiled with fast math
    //  off (rmg_two_sum's error terms must not be reassociated away)
    const char *rmg_metal_df_entries = R"MSL(

kernel void k_df_resid(constant rmg_dfp &P [[buffer(0)]],
                       const device rmg_df *b [[buffer(1)]], const device rmg_df *x [[buffer(2)]],
                       device rmg_df *r [[buffer(3)]], device float *h [[buffer(4)]], device float *p [[buffer(5)]],
                       const device unsigned char *act [[buffer(6)]],
                       const device float *cp [[buffer(7)]], const device float *cn [[buffer(8)]],
                       const device float *cs [[buffer(9)]], const device float *cw [[buffer(10)]],
                       const device float *ce [[buffer(11)]], const device float *ct [[buffer(12)]],
                       const device float *cb [[buffer(13)]],
                       const device float *lp [[buffer(14)]], const device float *ln [[buffer(15)]],
                       const device float *ls [[buffer(16)]], const device float *lw [[buffer(17)]],
                       const device float *le [[buffer(18)]], const device float *lt [[buffer(19)]],
                       const device float *lb [[buffer(20)]],
                       const device float *mc [[buffer(21)]], const device float *mcl [[buffer(22)]],
                       const device float *ml [[buffer(23)]], const device float *mll [[buffer(24)]],
                       device rmg_df *part [[buffer(25)]],
                       uint t [[thread_position_in_grid]])
{
    rmg_df_resid(P,t,b,x,r,h,p,act,cp,cn,cs,cw,ce,ct,cb,lp,ln,ls,lw,le,lt,lb,mc,mcl,ml,mll,part);
}

kernel void k_df_apply(constant rmg_dfp &P [[buffer(0)]],
                       const device float *u [[buffer(1)]], device rmg_df *y [[buffer(2)]],
                       const device float *h [[buffer(3)]], const device rmg_df *s [[buffer(4)]],
                       const device unsigned char *act [[buffer(5)]],
                       const device float *cp [[buffer(6)]], const device float *cn [[buffer(7)]],
                       const device float *cs [[buffer(8)]], const device float *cw [[buffer(9)]],
                       const device float *ce [[buffer(10)]], const device float *ct [[buffer(11)]],
                       const device float *cb [[buffer(12)]],
                       const device float *lp [[buffer(13)]], const device float *ln [[buffer(14)]],
                       const device float *ls [[buffer(15)]], const device float *lw [[buffer(16)]],
                       const device float *le [[buffer(17)]], const device float *lt [[buffer(18)]],
                       const device float *lb [[buffer(19)]],
                       const device float *mc [[buffer(20)]], const device float *mcl [[buffer(21)]],
                       const device float *ml [[buffer(22)]], const device float *mll [[buffer(23)]],
                       device rmg_df *part [[buffer(24)]],
                       constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                       uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_df_apply(P,t,u,y,h,s,act,cp,cn,cs,cw,ce,ct,cb,lp,ln,ls,lw,le,lt,lb,mc,mcl,ml,mll,part);
}

kernel void k_df_supd(constant rmg_dfp &P [[buffer(0)]],
                      device rmg_df *r [[buffer(1)]], const device rmg_df *v [[buffer(2)]],
                      device float *s1 [[buffer(3)]], device rmg_df *part [[buffer(4)]],
                      constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                      uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_df_supd(P,t,r,v,s1,part,ks);
}

kernel void k_df_xr(constant rmg_dfp &P [[buffer(0)]],
                    device rmg_df *x [[buffer(1)]], const device float *y [[buffer(2)]],
                    const device float *z [[buffer(3)]], device rmg_df *r [[buffer(4)]],
                    const device rmg_df *tv [[buffer(5)]], const device float *h [[buffer(6)]],
                    device rmg_df *part [[buffer(7)]],
                    constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                    uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_df_xr(P,t,x,y,z,r,tv,h,part,ks);
}

kernel void k_df_p(constant rmg_dfp &P [[buffer(0)]],
                   device float *p [[buffer(1)]], const device rmg_df *r [[buffer(2)]],
                   const device rmg_df *v [[buffer(3)]],
                   constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                   uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_df_p(P,t,p,r,v,ks);
}

//  outer_df_gpu: the sums and the scalars of one step, one threadgroup (never gated; s is the scalar area)
kernel void k_df_step(constant rmg_dfk &K [[buffer(0)]], const device rmg_df *part [[buffer(1)]],
                      device float *s [[buffer(2)]],
                      uint tid [[thread_position_in_threadgroup]], uint tg [[threads_per_threadgroup]])
{
    threadgroup rmg_df sh[512];
    rmg_df_step(K,tid,tg,part,s,sh);
}

//  the outer iteration of the composite solve of a refined grid
kernel void k_dx_resid(constant rmg_lp &P [[buffer(0)]], constant float &sc [[buffer(1)]],
                       const device rmg_df *b [[buffer(2)]], const device rmg_df *x [[buffer(3)]], device float *f [[buffer(4)]],
                       const device unsigned char *cls [[buffer(5)]],
                       const device float *mc [[buffer(6)]], const device float *mcl [[buffer(7)]],
                       const device float *ml [[buffer(8)]], const device float *mll [[buffer(9)]],
                       uint3 g [[thread_position_in_grid]])
{
    rmg_dx_resid(P,sc,int(g.x),int(g.y),b,x,f,cls,mc,mcl,ml,mll);
}

kernel void k_dx_rows(constant rmg_dxr &G [[buffer(0)]], const device int *li [[buffer(1)]], const device rmg_df *cf [[buffer(2)]],
                      const device rmg_df *b [[buffer(3)]], const device rmg_df *x [[buffer(4)]], device float *f [[buffer(5)]],
                      uint t [[thread_position_in_grid]])
{
    rmg_dx_rows(G,int(t),li,cf,b,x,f);
}

kernel void k_dx_gather(constant rmg_gp &G [[buffer(0)]], device rmg_df *d [[buffer(1)]], const device rmg_df *s [[buffer(2)]],
                        const device int *li [[buffer(3)]], const device float *lw [[buffer(4)]],
                        uint3 g [[thread_position_in_grid]])
{
    rmg_dx_gather(G,int(g.x),int(g.y),d,s,li,lw);
}

kernel void k_dx_add(constant float &s [[buffer(0)]], device rmg_df *x [[buffer(1)]], const device float *u [[buffer(2)]],
                     const device unsigned char *lf [[buffer(3)]], uint t [[thread_position_in_grid]])
{
    rmg_dx_add(int(t),s,x,u,lf);
}

kernel void k_dx_coef(constant rmg_lp &P [[buffer(0)]], constant int &full [[buffer(1)]],
                      const device unsigned char *cls [[buffer(2)]], const device float *mc [[buffer(3)]],
                      const device float *ml [[buffer(4)]],
                      device float *cp [[buffer(5)]], device float *cn [[buffer(6)]], device float *cs [[buffer(7)]],
                      device float *cw [[buffer(8)]], device float *ce [[buffer(9)]], device float *ct [[buffer(10)]],
                      device float *cb [[buffer(11)]], uint3 g [[thread_position_in_grid]])
{
    rmg_dx_coef(P,full,int(g.x),int(g.y),cls,mc,ml,cp,cn,cs,cw,ce,ct,cb);
}

)MSL";

    const char *rmg_metal_entries = R"MSL(

kernel void k_smooth(constant rmg_lp &P [[buffer(0)]], constant int2 &cz [[buffer(1)]],
                     const device float *f [[buffer(2)]], device float *u [[buffer(3)]],
                     const device float *cn [[buffer(4)]], const device float *cs [[buffer(5)]],
                     const device float *cw [[buffer(6)]], const device float *ce [[buffer(7)]],
                     const device float *cb [[buffer(8)]], const device float *ctc [[buffer(9)]],
                     const device float *cti [[buffer(10)]], const device unsigned char *act [[buffer(11)]],
                     constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                     uint2 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_smooth(P,cz.x,int(g.x),int(g.y),cz.y,f,u,cn,cs,cw,ce,cb,ctc,cti,act);
}

kernel void k_smooth_h(constant rmg_lp &P [[buffer(0)]], constant int2 &cz [[buffer(1)]],
                       const device float *f [[buffer(2)]], device float *u [[buffer(3)]],
                       const device half *an [[buffer(4)]], const device half *as [[buffer(5)]],
                       const device half *aw [[buffer(6)]], const device half *ae [[buffer(7)]],
                       const device half *ab [[buffer(8)]], const device half *hc [[buffer(9)]],
                       const device float *cti [[buffer(10)]], const device unsigned char *act [[buffer(11)]],
                       constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                       uint2 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_smooth_h(P,cz.x,int(g.x),int(g.y),cz.y,f,u,an,as,aw,ae,ab,hc,cti,act);
}

kernel void k_tail(constant rmg_tail &X [[buffer(0)]], device char *B [[buffer(1)]],
                   constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                   uint tid [[thread_position_in_threadgroup]], uint tg [[threads_per_threadgroup]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_tail_run(X,B,tid,tg);
}

kernel void k_restrict(constant rmg_tp &T [[buffer(0)]], constant rmg_lp &F [[buffer(1)]],
                       const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                       const device float *cp [[buffer(4)]], const device float *cn [[buffer(5)]],
                       const device float *cs [[buffer(6)]], const device float *cw [[buffer(7)]],
                       const device float *ce [[buffer(8)]], const device float *ct [[buffer(9)]],
                       const device float *cb [[buffer(10)]],
                       device float *cf [[buffer(11)]], device float *cu [[buffer(12)]],
                       constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                       uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_restrict_residual(T,F,int(g.x),int(g.y),int(g.z),f,u,cp,cn,cs,cw,ce,ct,cb,cf,cu);
}

kernel void k_prolong(constant rmg_tp &T [[buffer(0)]],
                      const device float *cu [[buffer(2)]], device float *fu [[buffer(3)]],
                      const device unsigned char *act [[buffer(4)]],
                      constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                      uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_prolong(T,int(g.x),int(g.y),int(g.z),cu,fu,act);
}

kernel void k_coarsen(constant rmg_tp &T [[buffer(0)]],
                      const device float *fp [[buffer(2)]], const device float *fn [[buffer(3)]],
                      const device float *fs [[buffer(4)]], const device float *fw [[buffer(5)]],
                      const device float *fe [[buffer(6)]], const device float *ft [[buffer(7)]],
                      const device float *fb [[buffer(8)]], const device unsigned char *fact [[buffer(9)]],
                      const device float *fhx [[buffer(10)]], const device float *fhy [[buffer(11)]],
                      device float *cp [[buffer(12)]], device float *cn [[buffer(13)]],
                      device float *cs [[buffer(14)]], device float *cw [[buffer(15)]],
                      device float *ce [[buffer(16)]], device float *ct [[buffer(17)]],
                      device float *cb [[buffer(18)]], device unsigned char *cact [[buffer(19)]],
                      const device float *chx [[buffer(20)]], const device float *chy [[buffer(21)]],
                      const device float *mc [[buffer(22)]], const device float *ml [[buffer(23)]],
                      uint3 g [[thread_position_in_grid]])
{
    rmg_coarsen(T,int(g.x),int(g.y),int(g.z),fp,fn,fs,fw,fe,ft,fb,fact,fhx,fhy,cp,cn,cs,cw,ce,ct,cb,cact,chx,chy,mc,ml);
}

kernel void k_factor(constant rmg_lp &P [[buffer(0)]],
                     const device float *cp [[buffer(2)]], const device float *ct [[buffer(3)]],
                     const device float *cb [[buffer(4)]], device float *ctc [[buffer(5)]],
                     device float *cti [[buffer(6)]], const device unsigned char *act [[buffer(7)]],
                     uint2 g [[thread_position_in_grid]])
{
    rmg_factor(P,int(g.x),int(g.y),cp,ct,cb,ctc,cti,act);
}

kernel void k_factor_h(constant rmg_lp &P [[buffer(0)]],
                       const device float *cp [[buffer(2)]], const device float *cn [[buffer(3)]],
                       const device float *cs [[buffer(4)]], const device float *cw [[buffer(5)]],
                       const device float *ce [[buffer(6)]], const device float *ct [[buffer(7)]],
                       const device float *cb [[buffer(8)]], device float *cti [[buffer(9)]],
                       device half *an [[buffer(10)]], device half *as [[buffer(11)]],
                       device half *aw [[buffer(12)]], device half *ae [[buffer(13)]],
                       device half *ab [[buffer(14)]], device half *hc [[buffer(15)]],
                       const device unsigned char *act [[buffer(16)]],
                       uint2 g [[thread_position_in_grid]])
{
    rmg_factor_h(P,int(g.x),int(g.y),cp,cn,cs,cw,ce,ct,cb,cti,an,as,aw,ae,ab,hc,act);
}

kernel void k_wrap(constant rmg_lp &P [[buffer(0)]], device float *u [[buffer(2)]],
                   constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                   uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_wrap(P,t,u);
}

kernel void k_zero(device float *a [[buffer(2)]],
                   constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                   uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_zero(t,a);
}

kernel void k_apply(constant rmg_lp &P [[buffer(0)]], constant int &mode [[buffer(1)]],
                    const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                    device float *y [[buffer(4)]],
                    const device float *cp [[buffer(5)]], const device float *cn [[buffer(6)]],
                    const device float *cs [[buffer(7)]], const device float *cw [[buffer(8)]],
                    const device float *ce [[buffer(9)]], const device float *ct [[buffer(10)]],
                    const device float *cb [[buffer(11)]],
                    constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                    uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_apply(P,int(g.x),int(g.y),int(g.z),mode,f,u,y,cp,cn,cs,cw,ce,ct,cb);
}

kernel void k_apply_mask(constant rmg_lp &P [[buffer(0)]], constant int &mode [[buffer(1)]],
                         const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                         device float *y [[buffer(4)]],
                         const device float *cp [[buffer(5)]], const device float *cn [[buffer(6)]],
                         const device float *cs [[buffer(7)]], const device float *cw [[buffer(8)]],
                         const device float *ce [[buffer(9)]], const device float *ct [[buffer(10)]],
                         const device float *cb [[buffer(11)]], const device unsigned char *lf [[buffer(12)]],
                         constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                         uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_apply_mask(P,int(g.x),int(g.y),int(g.z),mode,f,u,y,cp,cn,cs,cw,ce,ct,cb,lf);
}

kernel void k_apply_mask_mf(constant rmg_lp &P [[buffer(0)]], constant int &mode [[buffer(1)]],
                            const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                            device float *y [[buffer(4)]],
                            const device float *cp [[buffer(5)]], const device float *cn [[buffer(6)]],
                            const device float *cs [[buffer(7)]], const device float *cw [[buffer(8)]],
                            const device float *ce [[buffer(9)]], const device float *ct [[buffer(10)]],
                            const device float *cb [[buffer(11)]], const device unsigned char *lf [[buffer(12)]],
                            const device float *mc [[buffer(13)]], const device float *ml [[buffer(14)]],
                            constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                            uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_apply_mask_mf(P,int(g.x),int(g.y),mode,f,u,y,cp,cn,cs,cw,ce,ct,cb,lf,mc,ml);
}

kernel void k_gather(constant rmg_gp &G [[buffer(0)]], device float *d [[buffer(1)]], const device float *s [[buffer(2)]],
                     const device int *li [[buffer(3)]], const device float *lw [[buffer(4)]],
                     constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                     uint2 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_gather(G,int(g.x),int(g.y),d,s,li,lw);
}

kernel void k_kadd(device float *d [[buffer(1)]], const device float *s [[buffer(2)]],
                   uint t [[thread_position_in_grid]])
{
    rmg_kadd(int(t),d,s);
}

kernel void k_apply_ring(constant rmg_lp &P [[buffer(0)]], constant int &mode [[buffer(1)]],
                         const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                         device float *y [[buffer(4)]],
                         const device float *cp [[buffer(5)]], const device float *cn [[buffer(6)]],
                         const device float *cs [[buffer(7)]], const device float *cw [[buffer(8)]],
                         const device float *ce [[buffer(9)]], const device float *ct [[buffer(10)]],
                         const device float *cb [[buffer(11)]], const device int *rs [[buffer(12)]],
                         constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                         uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_apply_ring(P,int(g.x),int(g.y),int(g.z),mode,f,u,y,cp,cn,cs,cw,ce,ct,cb,rs);
}

kernel void k_smooth_mf(constant rmg_lp &P [[buffer(0)]], constant int2 &cz [[buffer(1)]],
                        const device float *f [[buffer(2)]], device float *u [[buffer(3)]],
                        const device half *an [[buffer(4)]], const device half *as [[buffer(5)]],
                        const device half *aw [[buffer(6)]], const device half *ae [[buffer(7)]],
                        const device half *ab [[buffer(8)]], const device half *hc [[buffer(9)]],
                        const device float *cti [[buffer(10)]], const device unsigned char *act [[buffer(11)]],
                        const device float *cn [[buffer(12)]], const device float *cs [[buffer(13)]],
                        const device float *cw [[buffer(14)]], const device float *ce [[buffer(15)]],
                        const device float *cb [[buffer(16)]], const device float *ctc [[buffer(17)]],
                        const device float *mc [[buffer(18)]], const device float *ml [[buffer(19)]],
                        constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                        uint2 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_smooth_mf(P,cz.x,int(g.x),int(g.y),cz.y,f,u,an,as,aw,ae,ab,hc,cti,act,cn,cs,cw,ce,cb,ctc,mc,ml);
}

kernel void k_restrict_mfc(constant rmg_tp &T [[buffer(0)]], constant rmg_lp &F [[buffer(1)]],
                           const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                           const device float *cp [[buffer(4)]], const device float *cn [[buffer(5)]],
                           const device float *cs [[buffer(6)]], const device float *cw [[buffer(7)]],
                           const device float *ce [[buffer(8)]], const device float *ct [[buffer(9)]],
                           const device float *cb [[buffer(10)]],
                           device float *cf [[buffer(11)]], device float *cu [[buffer(12)]],
                           const device float *mc [[buffer(13)]], const device float *ml [[buffer(14)]],
                           constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                           uint2 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_restrict_residual_mfc(T,F,int(g.x),int(g.y),f,u,cp,cn,cs,cw,ce,ct,cb,cf,cu,mc,ml);
}

kernel void k_restrict_mf(constant rmg_tp &T [[buffer(0)]], constant rmg_lp &F [[buffer(1)]],
                          const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                          const device float *cp [[buffer(4)]], const device float *cn [[buffer(5)]],
                          const device float *cs [[buffer(6)]], const device float *cw [[buffer(7)]],
                          const device float *ce [[buffer(8)]], const device float *ct [[buffer(9)]],
                          const device float *cb [[buffer(10)]],
                          device float *cf [[buffer(11)]], device float *cu [[buffer(12)]],
                          const device float *mc [[buffer(13)]], const device float *ml [[buffer(14)]],
                          constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                          uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_restrict_residual_mf(T,F,int(g.x),int(g.y),int(g.z),f,u,cp,cn,cs,cw,ce,ct,cb,cf,cu,mc,ml);
}

kernel void k_apply_mf(constant rmg_lp &P [[buffer(0)]], constant int &mode [[buffer(1)]],
                       const device float *f [[buffer(2)]], const device float *u [[buffer(3)]],
                       device float *y [[buffer(4)]],
                       const device float *cp [[buffer(5)]], const device float *cn [[buffer(6)]],
                       const device float *cs [[buffer(7)]], const device float *cw [[buffer(8)]],
                       const device float *ce [[buffer(9)]], const device float *ct [[buffer(10)]],
                       const device float *cb [[buffer(11)]],
                       const device float *mc [[buffer(12)]], const device float *ml [[buffer(13)]],
                       constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                       uint3 g [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_apply_mf(P,int(g.x),int(g.y),int(g.z),mode,f,u,y,cp,cn,cs,cw,ce,ct,cb,mc,ml);
}

kernel void k_axpy3(constant rmg_vp &V [[buffer(0)]], device float *w [[buffer(2)]],
                    const device float *a [[buffer(3)]], const device float *b [[buffer(4)]],
                    constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                    uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_axpy3(V,t,w,a,b);
}

kernel void k_axpy3_dot(constant rmg_vp &V [[buffer(0)]], device float *w [[buffer(2)]],
                        const device float *a [[buffer(3)]], const device float *b [[buffer(4)]],
                        const device float *h [[buffer(5)]], device float *part [[buffer(6)]],
                        constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                        uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_axpy3_dot(V,t,w,a,b,h,part);
}

kernel void k_dot2(constant rmg_vp &V [[buffer(0)]],
                   const device float *a [[buffer(2)]], const device float *b [[buffer(3)]],
                   const device float *c [[buffer(4)]], const device float *d [[buffer(5)]],
                   device float *part [[buffer(6)]],
                   constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                   uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_dot2(V,t,a,b,c,d,part);
}

kernel void k_ksum(constant rmg_kp &K [[buffer(0)]], device float *part [[buffer(2)]],
                   uint t [[thread_position_in_grid]])
{
    rmg_ksum(K,t,part,part+2*K.g);
}

kernel void k_kstep(constant rmg_kp &K [[buffer(0)]], device float *part [[buffer(2)]],
                    uint t [[thread_position_in_grid]])
{
    if(t==0)
    rmg_kstep(K,part+2*K.g);
}

//  k_ksum and k_kstep in one launch: one threadgroup of 256 threads, the sums of the threads before the barrier, the step of
//  the first thread after it (K.pad 1: and the start of the next iteration)
kernel void k_kred(constant rmg_kp &K [[buffer(0)]], device float *part [[buffer(2)]],
                   uint t [[thread_index_in_threadgroup]])
{
    rmg_ksum(K,t,part,part+2*K.g);
    threadgroup_barrier(mem_flags::mem_device);
    if(t==0)
    rmg_kstep2(K,part+2*K.g);
}

kernel void k_axpy3k(constant rmg_vp &V [[buffer(0)]], device float *w [[buffer(2)]],
                     const device float *a [[buffer(3)]], const device float *b [[buffer(4)]],
                     constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                     uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_axpy3k(V,t,w,a,b,ks);
}

kernel void k_axpy3k_dot(constant rmg_vp &V [[buffer(0)]], device float *w [[buffer(2)]],
                         const device float *a [[buffer(3)]], const device float *b [[buffer(4)]],
                         const device float *h [[buffer(5)]], device float *part [[buffer(6)]],
                         constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                         uint t [[thread_position_in_grid]])
{
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_axpy3k_dot(V,t,w,a,b,h,part,ks);
}

)MSL";

    //  the tiled smoothing (rmg_tile_run), a library of its own: built when a hierarchy is built with it on, and
    //  if it does not build, the half-sweeps one launch each as before
    const char *rmg_metal_tile_entries = R"MSL(

kernel void k_tile(constant rmg_tile &X [[buffer(0)]],
                   const device float *f [[buffer(1)]], const device float *u [[buffer(2)]],
                   device float *uo [[buffer(3)]],
                   const device half *an [[buffer(4)]], const device half *as [[buffer(5)]],
                   const device half *aw [[buffer(6)]], const device half *ae [[buffer(7)]],
                   const device half *ab [[buffer(8)]], const device half *hc [[buffer(9)]],
                   const device float *cti [[buffer(10)]], const device unsigned char *act [[buffer(11)]],
                   const device float *cp [[buffer(12)]], const device float *cn [[buffer(13)]],
                   const device float *cs [[buffer(14)]], const device float *cw [[buffer(15)]],
                   const device float *ce [[buffer(16)]], const device float *ct [[buffer(17)]],
                   const device float *cb [[buffer(18)]], const device float *ctc [[buffer(19)]],
                   const device float *mc [[buffer(20)]], const device float *ml [[buffer(21)]],
                   device float *cf [[buffer(22)]], device float *cu [[buffer(23)]],
                   constant int &gate [[buffer(29)]], const device float *ks [[buffer(30)]],
                   threadgroup float *U [[threadgroup(0)]],
                   uint2 gid [[threadgroup_position_in_grid]], uint2 tid [[thread_position_in_threadgroup]],
                   uint2 tg [[threads_per_threadgroup]])
{
    //  the position attributes all of one vector type (the Metal compiler takes no mix of uint and uint2);
    //  the threadgroup is one-dimensional
    if(gate>=0 && ks[gate]==0.0f) return;
    rmg_tile_run(X,int(gid.x),int(gid.y),tid.x,tg.x,U,f,u,uo,an,as,aw,ae,ab,hc,cti,act,
                 cp,cn,cs,cw,ce,ct,cb,ctc,mc,ml,cf,cu);
}

)MSL";

    enum {PS_SMOOTH=0, PS_SMOOTH_H, PS_TAIL, PS_RESTRICT, PS_PROLONG, PS_COARSEN, PS_FACTOR, PS_FACTOR_H,
          PS_WRAP, PS_ZERO, PS_APPLY, PS_AXPY3, PS_DOT2, PS_AXPY3_DOT,
          PS_SMOOTH_MF, PS_RESTRICT_MF, PS_APPLY_MF, PS_RESTRICT_MFC,
          PS_KSUM, PS_KSTEP, PS_AXPY3K, PS_AXPY3K_DOT, PS_APPLY_RING, PS_KRED, PS_APPLY_MASK, PS_GATHER, PS_KADD,
          PS_APPLY_MASK_MF,
          PS_N1,                                        // the kernels of the first library
          PS_DF_RESID=PS_N1, PS_DF_APPLY, PS_DF_SUPD, PS_DF_XR, PS_DF_P, PS_DF_STEP,
          PS_DX_RESID, PS_DX_ROWS, PS_DX_GATHER, PS_DX_ADD, PS_DX_COEF,
          PS_N2,                                        // the double-float library ends, the tile's begins
          PS_TILE=PS_N2, PS_N};
    const char *ps_names[PS_N]={"k_smooth","k_smooth_h","k_tail","k_restrict","k_prolong",
                                "k_coarsen","k_factor","k_factor_h","k_wrap","k_zero",
                                "k_apply","k_axpy3","k_dot2","k_axpy3_dot",
                                "k_smooth_mf","k_restrict_mf","k_apply_mf","k_restrict_mfc",
                                "k_ksum","k_kstep","k_axpy3k","k_axpy3k_dot","k_apply_ring","k_kred","k_apply_mask","k_gather","k_kadd",
                                "k_apply_mask_mf",
                                "k_df_resid","k_df_apply","k_df_supd","k_df_xr","k_df_p","k_df_step",
                                "k_dx_resid","k_dx_rows","k_dx_gather","k_dx_add","k_dx_coef","k_tile"};

    //  ------------------------------------------- Objective-C runtime, by hand
    typedef void* obj;                 // id
    typedef void* sel;                 // SEL
    typedef unsigned long nsuint;      // NSUInteger
    struct mtl_size {nsuint w, h, d;}; // MTLSize
    struct ns_range {nsuint loc, len;};// NSRange

    const nsuint MTL_STORAGE_SHARED=0;     // MTLResourceStorageModeShared
    const long   MTL_CB_STATUS_COMPLETED=4; // MTLCommandBufferStatusCompleted
    const long   MTL_CB_STATUS_ERROR=5;    // MTLCommandBufferStatusError

    struct objc_rt
    {
        bool ok=false;
        std::string err;
        obj (*get_class)(const char*)=nullptr;
        sel (*sel_reg)(const char*)=nullptr;
        void (*msg_send)()=nullptr;
        void* (*pool_push)()=nullptr;
        void (*pool_pop)(void*)=nullptr;
        obj (*create_device)()=nullptr;
    };

    objc_rt& rt()
    {
        static objc_rt r;
        static bool init=false;
        if(init) return r;
        init=true;

        void *ho=dlopen("/usr/lib/libobjc.A.dylib",RTLD_NOW|RTLD_GLOBAL);
        void *hf=dlopen("/System/Library/Frameworks/Foundation.framework/Foundation",RTLD_NOW|RTLD_GLOBAL);
        void *hm=dlopen("/System/Library/Frameworks/Metal.framework/Metal",RTLD_NOW|RTLD_GLOBAL);
        if(!ho || !hf || !hm)
        {
            r.err=std::string("cannot load ")+(!ho? "libobjc" : (!hf? "Foundation" : "Metal"))+": "+(dlerror()? dlerror() : "");
            return r;
        }
        r.get_class=(obj(*)(const char*))dlsym(ho,"objc_getClass");
        r.sel_reg=(sel(*)(const char*))dlsym(ho,"sel_registerName");
        r.msg_send=(void(*)())dlsym(ho,"objc_msgSend");
        r.pool_push=(void*(*)())dlsym(ho,"objc_autoreleasePoolPush");
        r.pool_pop=(void(*)(void*))dlsym(ho,"objc_autoreleasePoolPop");
        r.create_device=(obj(*)())dlsym(hm,"MTLCreateSystemDefaultDevice");
        r.ok=(r.get_class && r.sel_reg && r.msg_send && r.pool_push && r.pool_pop && r.create_device);
        if(!r.ok) r.err="Objective-C runtime or Metal entry points not found";
        return r;
    }

    //  [o name:args...] - objc_msgSend called through a pointer of the exact
    //  type of the method, as the arm64 calling convention requires
    template<class R,class... A>
    R msg(obj o,sel s,A... a)
    {
        typedef R (*fn)(obj,sel,A...);
        return ((fn)rt().msg_send)(o,s,a...);
    }

    //  selector, registered once per call site
    #define RMG_SEL(name) ([]{ static sel s_=rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,RMG_SEL("release"));}
    obj  retain(obj o){return o? msg<obj>(o,RMG_SEL("retain")) : o;}

    //  autoreleased NSString
    obj nsstring(const char *s)
    {
        return msg<obj>(rt().get_class("NSString"),RMG_SEL("stringWithUTF8String:"),s);
    }

    std::string cstr(obj nsstr)
    {
        if(!nsstr) return std::string();
        const char *c=msg<const char*>(nsstr,RMG_SEL("UTF8String"));
        return c? std::string(c) : std::string();
    }

    std::string describe(obj nserror)
    {
        return nserror? cstr(msg<obj>(nserror,RMG_SEL("localizedDescription"))) : std::string("unknown error");
    }

    struct pool
    {
        void *p;
        pool() : p(rt().pool_push()) {}
        ~pool(){rt().pool_pop(p);}
    };

    //  ------------------------------------------------------------ context
    struct metal_ctx
    {
        obj device=nullptr;
        obj queue=nullptr;
        obj ps[PS_N]={};
        std::string err;
        bool ok=false;
        int dfstate=0;          // the library of the double-float kernels: 0 not built, 1 built, -1 failed
        std::string dferr;
        int tilestate=0;        // the library of k_tile, the same
        std::string tileerr;
    };

    //  the pipelines k0 .. k1-1 from the library of src, with fast math on or off
    bool make_pipelines(metal_ctx &c,const std::string &src,bool fast,int k0,int k1,std::string &err);

    //  device, queue and kernels: once per process
    metal_ctx& context()
    {
        static metal_ctx c;
        static bool init=false;
        if(init) return c;
        init=true;

        objc_rt &r=rt();
        if(!r.ok)
        {
            c.err=r.err;
            return c;
        }

        pool p;
        c.device=r.create_device();
        if(!c.device)
        {
            c.err="no Metal GPU found";
            return c;
        }
        c.queue=msg<obj>(c.device,RMG_SEL("newCommandQueue"));

        std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
        src+=rmg_metal_prelude;
        src+="\n";
        src+=rmg_kernel_source;
        src+="\n";
        src+=rmg_metal_entries;

        c.ok=make_pipelines(c,src,true,0,PS_N1,c.err);
        return c;
    }

    bool make_pipelines(metal_ctx &c,const std::string &src,bool fast,int k0,int k1,std::string &err)
    {
        objc_rt &r=rt();
        pool p;
        obj opts=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),RMG_SEL("alloc")),RMG_SEL("init"));
        if(!fast)
        {
            msg<void>(opts,RMG_SEL("setFastMathEnabled:"),false);
            //  macOS 15: MTLMathModeSafe (0) as well, where the option exists
            if(msg<bool>(opts,RMG_SEL("respondsToSelector:"),RMG_SEL("setMathMode:")))
            msg<void>(opts,RMG_SEL("setMathMode:"),(long)0);
        }
        obj e=nullptr;
        obj lib=msg<obj>(c.device,RMG_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
        release(opts);
        if(!lib)
        {
            err="Metal kernel compilation failed: "+describe(e);
            return false;
        }

        bool ok=true;
        for(int k=k0;k<k1 && ok;++k)
        {
            obj fn=msg<obj>(lib,RMG_SEL("newFunctionWithName:"),nsstring(ps_names[k]));
            if(!fn)
            {
                err=std::string("Metal kernel ")+ps_names[k]+" not found";
                ok=false;
                break;
            }
            obj pe=nullptr;
            c.ps[k]=msg<obj>(c.device,RMG_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
            release(fn);
            if(!c.ps[k])
            {
                err=std::string("Metal pipeline ")+ps_names[k]+": "+describe(pe);
                ok=false;
            }
        }
        release(lib);
        return ok;
    }

    //  N 28: the double-float kernels, once per process when a hierarchy first needs them
    bool df_pipelines(metal_ctx &c,std::string &err)
    {
        if(c.dfstate==0)
        {
            std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
            src+=rmg_metal_prelude;
            src+="\n";
            src+=rmg_kernel_source;
            src+="\n";
            src+=rmg_metal_df_entries;
            c.dfstate=make_pipelines(c,src,false,PS_N1,PS_N2,c.dferr)? 1 : -1;
        }
        if(c.dfstate<0) err=c.dferr;
        return c.dfstate>0;
    }

    //  the tiled smoothing, once per process when a hierarchy is first built with it
    bool tile_pipelines(metal_ctx &c,std::string &err)
    {
        if(c.tilestate==0)
        {
            std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
            src+=rmg_metal_prelude;
            src+="\n";
            src+=rmg_kernel_source;
            src+="\n";
            src+=rmg_metal_tile_entries;
            c.tilestate=make_pipelines(c,src,true,PS_N2,PS_N,c.tileerr)? 1 : -1;
        }
        if(c.tilestate<0) err=c.tileerr;
        return c.tilestate>0;
    }

    nsuint max_threads(obj pipeline)
    {
        return msg<nsuint>(pipeline,RMG_SEL("maxTotalThreadsPerThreadgroup"));
    }

    //  -------------------------------------------------------------- device
    class reefmg_device_metal final : public reefmg_device
    {
    public:

        explicit reefmg_device_metal(metal_ctx &c) : ctx(c)
        {
            const char *e=getenv("REEFMG_DEVICE_PROFILE");
            profile=(e && e[0]=='1');
            for(int k=0;k<PS_N;++k){prof[k]=0.0; profn[k]=0; prof0[k]=0.0; prof0n[k]=0;}
        }

        ~reefmg_device_metal() override
        {
            std::string e;
            sync(e);
            free_buffers();
            for(obj x : auxb) release(x);
        }

        std::string name() const override
        {
            pool p;
            return "Metal GPU "+cstr(msg<obj>(ctx.device,RMG_SEL("name")));
        }

        bool build(const std::vector<rmg_level_desc> &lv,int px,int py,bool half16,void *ext0,std::string &err) override
        {
            free_buffers();
            if(!lv.empty() && lv[0].df && !df_pipelines(ctx,err))
            return false;
            if(tile!=0)
            {
                std::string te;
                if(!tile_pipelines(ctx,te))
                {
                    static bool said=false;
                    if(!said) std::printf("REEFMG device: the tiled smoothing is off (%s)\n",te.c_str());
                    said=true;
                    tile=0;
                }
            }
            const long nb=plan_levels(lv,px,py,half16);
            bytes=0;
            for(size_t l=0;l<lv.size();++l)
            if(lay[l].sk*lv[l].nz>=2147483647L)
            {
                err="level too large for 32-bit indexing";
                return false;
            }

            obj b=nullptr;
            const long len=lay[0].bytes;
            onebuf=false;
            if(ext0 && extbuf && msg<obj>((obj)extbuf,RMG_SEL("device"))==ctx.device)
            {
                //  the caller's buffer itself (use_buffer): one buffer for its launches and the solve
                b=retain((obj)extbuf);
                lbase[0]=extoff;
                onebuf=true;
            }
            else
            if(ext0)
            {
                const long page=sysconf(_SC_PAGESIZE)>0? sysconf(_SC_PAGESIZE) : 16384;
                const long wlen=(len+page-1)/page*page;
                b=msg<obj>(ctx.device,RMG_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),
                           ext0,(nsuint)wlen,MTL_STORAGE_SHARED,(void*)nullptr);
                if(!b)
                {
                    err="Metal cannot use the shared fine level without a copy";
                    return false;
                }
            }
            else
            {
                b=new_buffer(len,err);
                if(!b) return false;
                bytes+=len;
            }
            buf.assign(lv.size(),b);

            if(nb>0)
            {
                blk=new_buffer(nb,err);
                if(!blk) return false;
                bytes+=nb;
                for(size_t l=1;l<lv.size();++l) buf[l]=blk;
            }
            profl.assign(lv.size(),0.0);
            return true;
        }

        void* arr(int l,int a) override
        {
            return (char*)contents(buf[l])+lbase[l]+lay[l].off[a];
        }

        bool sync(std::string &err) override
        {
            if(failed)
            {
                err=fail;
                return false;
            }
            if(!st->enc && st->done.empty()) return true;

            commit_and_wait();

            if(failed)
            {
                err=fail;
                return false;
            }
            return true;
        }

        long memory_bytes() const override {return bytes;}

        void join(reefmg_device *m) override
        {
            mst=m;
            st=static_cast<reefmg_device_metal*>(m)->st;
        }

        void* aux(int id,long nb) override
        {
            if(id>=(int)auxb.size()) auxb.resize(id+1,nullptr);
            if(nb>0 && (!auxb[id] || (long)msg<nsuint>(auxb[id],RMG_SEL("length"))<nb))
            {
                std::string e;
                release(auxb[id]);
                auxb[id]=new_buffer(nb,e);
                if(!auxb[id]){failed=true; fail=e;}
            }
            return auxb[id]? contents(auxb[id]) : nullptr;
        }

        bool aux_use(int id,void *p,long nb) override
        {
            if(id>=(int)auxb.size()) auxb.resize(id+1,nullptr);
            release(auxb[id]);
            auxb[id]=nullptr;
            if(!p) return true;
            const long page=sysconf(_SC_PAGESIZE)>0? sysconf(_SC_PAGESIZE) : 16384;
            auxb[id]=msg<obj>(ctx.device,RMG_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),
                              p,(nsuint)((nb+page-1)/page*page),MTL_STORAGE_SHARED,(void*)nullptr);
            return auxb[id]!=nullptr;
        }

        bool dx_ready(std::string &err) override {return df_pipelines(ctx,err);}

        //  the outer iteration of the composite solve: memory of aux id at byte offset o as buffer i
        void bind_aux(obj e,int id,long o,int i)
        {
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),auxb[id],(nsuint)o,(nsuint)i);
        }

        //  the numbers of the regular columns and the layers of level 0 as buffers i, i+1 (desc mf, set_columns)
        void bind_columns(obj e,int i)
        {
            if(cols(0))
            {
                bind_aux(e,colid,cold.mc,i);
                bind_aux(e,colid,cold.ml,i+1);
                return;
            }
            const int am[]={RMG_MC,RMG_ML};
            bind(e,0,am,2,i);
        }

        void k_dx_gather(int id,const rmg_dxlay &D,reefmg_device *s,const rmg_dxlay &S,int il,int n,int nm) override
        {
            if(n<=0) return;
            reefmg_device_metal *G0=static_cast<reefmg_device_metal*>(s);
            const rmg_kern::rmg_gp G={n,nm,0,(int)lay[0].sk,(int)G0->lay[0].sk};
            obj e=begin(PS_DX_GATHER,0);
            bytes_at(e,&G,sizeof(G),0);
            bind_aux(e,id,D.x,1);
            G0->bind_to(e,id,S.x,2);
            bind_aux(e,il,0,3);
            bind_aux(e,il+1,0,4);
            dispatch3(e,PS_DX_GATHER,n,desc[0].nz,1);
        }

        void bind_to(obj e,int id,long o,int i) {bind_aux(e,id,o,i);}

        void k_dx_resid(int id,const rmg_dxlay &D,float sc) override
        {
            const rmg_kern::rmg_lp P=lp(0);
            obj e=begin(PS_DX_RESID,0);
            bytes_at(e,&P,sizeof(P),0);
            bytes_at(e,&sc,sizeof(sc),1);
            bind_aux(e,id,D.b,2);
            bind_aux(e,id,D.x,3);
            const int v[]={RMG_F};
            bind(e,0,v,1,4);
            bind_aux(e,id,D.cls,5);
            bind_aux(e,id,D.mc,6);
            bind_aux(e,id,D.mcl,7);
            bind_aux(e,id,D.ml,8);
            bind_aux(e,id,D.mll,9);
            dispatch3(e,PS_DX_RESID,P.hh,2*P.nx,1);
        }

        void k_dx_rows(int id,const rmg_dxlay &D,int ir,long oi,long oc,int n,int w,int cap,float sc) override
        {
            if(n<=0) return;
            const rmg_kern::rmg_dxr G={n,w,cap,sc};
            obj e=begin(PS_DX_ROWS,0);
            bytes_at(e,&G,sizeof(G),0);
            bind_aux(e,ir,oi,1);
            bind_aux(e,ir,oc,2);
            bind_aux(e,id,D.b,3);
            bind_aux(e,id,D.x,4);
            const int v[]={RMG_F};
            bind(e,0,v,1,5);
            dispatch1(e,PS_DX_ROWS,n);
        }

        void k_dx_add(int id,const rmg_dxlay &D,float s,int im) override
        {
            obj e=begin(PS_DX_ADD,0);
            bytes_at(e,&s,sizeof(s),0);
            bind_aux(e,id,D.x,1);
            const int v[]={RMG_U};
            bind(e,0,v,1,2);
            bind_aux(e,im,0,3);
            dispatch1(e,PS_DX_ADD,lay[0].sk*desc[0].nz);
        }

        void k_dx_coef(int id,const rmg_dxlay &D,int full) override
        {
            const rmg_kern::rmg_lp P=lp(0);
            obj e=begin(PS_DX_COEF,0);
            bytes_at(e,&P,sizeof(P),0);
            bytes_at(e,&full,sizeof(full),1);
            bind_aux(e,id,D.cls,2);
            bind_aux(e,id,D.mc,3);
            bind_aux(e,id,D.ml,4);
            const int c[]={RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B};
            bind(e,0,c,7,5);
            dispatch3(e,PS_DX_COEF,P.hh,2*P.nx,1);
        }

        bool one_buffer() const override {return onebuf;}

        //  the number of the command buffers on their way (done keeps them until the next sync)
        long mark() override
        {
            flush();
            return (long)st->done.size();
        }

        void wait_mark(long m) override
        {
            if(m<1 || m>(long)st->done.size()) return;
            const auto t0=std::chrono::steady_clock::now();
            while(msg<long>(st->done[m-1],RMG_SEL("status"))<MTL_CB_STATUS_COMPLETED)
            if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>0.2)
            {
                msg<void>(st->done[m-1],RMG_SEL("waitUntilCompleted"));
                break;
            }
        }

        double gpu_time() const override {return gpu;}
        void reset_gpu_time() override {gpu=0.0;}

        std::string profile_report() const override
        {
            if(!profile) return "";
            std::string r;
            double tot=0.0;
            for(int k=0;k<PS_N;++k) tot+=prof[k];
            char b[160];
            for(int k=0;k<PS_N;++k)
            if(profn[k]>0)
            {
                snprintf(b,sizeof(b),"    %-11s %8ld launches %9.3f ms  %5.1f %%\n",ps_names[k],profn[k],1.0e3*prof[k],
                         tot>0.0? 100.0*prof[k]/tot : 0.0);
                r+=b;
            }
            //  level 0 by kernel, with the memory traffic of a byte model (HANDOFF_7 step 3): bytes per
            //  cell of level 0 that a launch must move at least, from the arrays it reads and writes
            //  (u of the neighbours and the coarse level counted once, from the caches); GB/s = model /
            //  GPU time. k_axpy3 streams four arrays and shows what the memory gives.
            if(!desc.empty())
            {
                const double cells=double(desc[0].nx)*desc[0].ny*desc[0].nz;
                //  per cell of the launch: k_smooth(_h) does one colour (half the cells)
                double bpc[PS_N]={};
                bpc[PS_SMOOTH]=0.5*(4+7*4+1+4+4);       // f, cn..cb ctc cti, act, u written, u of the other colour
                bpc[PS_SMOOTH_H]=0.5*(4+4+6*2+1+4+4);   // f, cti, 6 couplings in half precision, act, u, u other colour
                bpc[PS_RESTRICT]=4+4+7*4;               // f, u, the 7 coefficients
                bpc[PS_PROLONG]=4+4+1;                  // u read and written, act
                bpc[PS_COARSEN]=7*4+1;                  // the 7 coefficients, act
                bpc[PS_FACTOR]=7*4+2*4;                 // the coefficients, ctc and cti written
                bpc[PS_FACTOR_H]=7*4+6*2+4;             // the coefficients, 6 couplings and cti written
                bpc[PS_APPLY]=7*4+4+4+4;                // the coefficients, u, f, y
                bpc[PS_APPLY_RING]=7*4+4+4+4+4;         // and the ring sources
                bpc[PS_AXPY3]=4*4;                      // w read and written, a, b
                bpc[PS_AXPY3_DOT]=5*4;                  // and h
                //  N 27, regular columns: f, u written, u of the other colour, the column data (RMG_MCN floats)
                const double mcb=4.0*RMG_MCN/(desc[0].nz>0? desc[0].nz : 1);
                bpc[PS_SMOOTH_MF]=0.5*(4+4+4+mcb);
                bpc[PS_RESTRICT_MF]=4+4+mcb;            // f, u, the column data
                bpc[PS_RESTRICT_MFC]=4+4+mcb;
                bpc[PS_APPLY_MF]=4+4+4+mcb;             // f, u, y, the column data
                bpc[PS_DOT2]=4*4;
                bpc[PS_ZERO]=4;
                //  N 28 (double-float vectors 8 bytes): the operator's act, and the column data of
                //  a regular column in double-float; the stored rows of the others not counted
                bpc[PS_DF_RESID]=8+8+8+4+4+1+2*mcb;     // b, x, r written, h, p, act, column data
                bpc[PS_DF_APPLY]=4+8+8+1+2*mcb;         // u, y written, s (mode 1; h mode 0: 4), act
                bpc[PS_DF_SUPD]=8+8+8+4;                // r read and written, v, s single
                bpc[PS_DF_XR]=8+8+4+4+8+8+8+4;          // x, y, z, r, t, h
                bpc[PS_DF_P]=4+4+8+8;                   // p read and written, r, v
                bool head=false;
                for(int k=0;k<PS_N;++k)
                if(prof0n[k]>0)
                {
                    if(!head)
                    {
                        snprintf(b,sizeof(b),"    level 0 (%.2f M cells) by kernel: launches, ms per launch, bytes per cell of the model, GB/s\n",1.0e-6*cells);
                        r+=b;
                        head=true;
                    }
                    const double per=prof0[k]/prof0n[k];
                    if(bpc[k]>0.0)
                    snprintf(b,sizeof(b),"      %-11s %7ld %9.3f ms %6.1f B %8.1f GB/s\n",ps_names[k],prof0n[k],1.0e3*per,bpc[k],
                             bpc[k]*cells/per*1.0e-9);
                    else
                    snprintf(b,sizeof(b),"      %-11s %7ld %9.3f ms\n",ps_names[k],prof0n[k],1.0e3*per);
                    r+=b;
                }
            }
            //  by level; the tail is counted with its first level
            for(size_t l=0;l<profl.size();++l)
            if(profl[l]>0.0)
            {
                snprintf(b,sizeof(b),"    level %-2d %5d x %5d x %3d  %9.3f ms  %5.1f %%%s\n",(int)l,desc[l].nx,desc[l].ny,
                         desc[l].nz,1.0e3*profl[l],tot>0.0? 100.0*profl[l]/tot : 0.0,
                         ((int)l==proftail)? "  (tail: this level and below)" : "");
                r+=b;
            }
            return r;
        }

    protected:

        void k_smooth(int l,int colour,int zero) override
        {
            const rmg_kern::rmg_lp P=lp(l);
            if(l==0 && (desc[0].mf || cols(0)))
            {
                obj e=begin(PS_SMOOTH_MF,l);
                const int cz[2]={colour,zero};
                bytes_at(e,&P,sizeof(P),0);
                bytes_at(e,cz,sizeof(cz),1);
                const int a1[]={RMG_F,RMG_U,RMG_HN,RMG_HS,RMG_HW,RMG_HE,RMG_HB,RMG_HC,RMG_TI,RMG_ACT};
                const int a2[]={RMG_N,RMG_S,RMG_W,RMG_E,RMG_B,RMG_TC};
                bind(e,l,a1,10,2);
                bind(e,l,a2,6,12);
                bind_columns(e,18);
                dispatch3(e,PS_SMOOTH_MF,P.hh,P.nx,1);
                return;
            }
            const int ps=h16? PS_SMOOTH_H : PS_SMOOTH;
            obj e=begin(ps,l);
            const int cz[2]={colour,zero};
            bytes_at(e,&P,sizeof(P),0);
            bytes_at(e,cz,sizeof(cz),1);
            const int a32[]={RMG_F,RMG_U,RMG_N,RMG_S,RMG_W,RMG_E,RMG_B,RMG_TC,RMG_TI,RMG_ACT};
            const int a16[]={RMG_F,RMG_U,RMG_HN,RMG_HS,RMG_HW,RMG_HE,RMG_HB,RMG_HC,RMG_TI,RMG_ACT};
            bind(e,l,h16? a16 : a32,10,2);
            dispatch3(e,ps,P.hh,P.nx,1);
        }

        //  every tile of level l in one launch, one threadgroup per tile (rmg_tile_run)
        void k_tile(int l,const rmg_kern::rmg_tile &X,int uin,int uout) override
        {
            const int ntx=(X.P.nx+X.TT-1)/X.TT, nty=(X.P.ny+X.TT-1)/X.TT;
            obj e=begin(PS_TILE,l);
            bytes_at(e,&X,sizeof(X),0);
            const int a1[]={RMG_F};
            bind(e,l,a1,1,1);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),buf[l],(nsuint)(lbase[l]+lay[l].off[uin]),(nsuint)2);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),buf[l],(nsuint)(lbase[l]+lay[l].off[uout]),(nsuint)3);
            const int a2[]={RMG_HN,RMG_HS,RMG_HW,RMG_HE,RMG_HB,RMG_HC,RMG_TI,RMG_ACT,
                            RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B,RMG_TC};
            bind(e,l,a2,16,4);
            const bool mf=(l==0 && desc[0].mf);
            const int a3[]={mf? RMG_MC : RMG_P,mf? RMG_ML : RMG_P};
            bind(e,l,a3,2,20);
            const int a4[]={RMG_F,RMG_U};
            bind(e,l+1,a4,2,22);
            const long tgb=((long)X.W*X.W*X.P.nz*4+15)/16*16;
            msg<void>(e,RMG_SEL("setThreadgroupMemoryLength:atIndex:"),(nsuint)tgb,(nsuint)0);
            nsuint w=max_threads(ctx.ps[PS_TILE]);
            if(w>1024) w=1024;
            if(w>(nsuint)(X.W*X.W)) w=(nsuint)(X.W*X.W);
            const mtl_size grid={(nsuint)ntx,(nsuint)nty,1}, group={w,1,1};
            msg<void>(e,RMG_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
            if(profile) flush_profile(PS_TILE);
        }

        //  levels lt .. nuse-1 in one threadgroup, from the block of the
        //  coarse levels at level lt
        void k_tail(int lt,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps) override
        {
            rmg_kern::rmg_tail X;
            tail_params(lt,nuse,pre,post,sweepstyle,coarse_sweeps,X);
            obj e=begin(PS_TAIL,lt);
            bytes_at(e,&X,sizeof(X),0);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),blk,(nsuint)lbase[lt],(nsuint)1);
            nsuint w=max_threads(ctx.ps[PS_TAIL]);
            if(w>1024) w=1024;
            const mtl_size grid={1,1,1}, group={w,1,1};
            msg<void>(e,RMG_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
            proftail=lt;
            if(profile) flush_profile(PS_TAIL);
        }

        void k_restrict(int l) override
        {
            const rmg_kern::rmg_tp T=tp(l);
            const rmg_kern::rmg_lp F=lp(l);
            //  N 27 without the rows of the regular columns: one thread per coarse column (REEFMG_MF_RESTRICT=1:
            //  one per coarse cell, rmg_restrict_residual_mf)
            const bool mf=(l==0 && (desc[0].mf==2 || cols(0)));
            static const bool percell=(getenv("REEFMG_MF_RESTRICT")!=nullptr && atoi(getenv("REEFMG_MF_RESTRICT"))==1);
            const int ps=mf? (percell? PS_RESTRICT_MF : PS_RESTRICT_MFC) : PS_RESTRICT;
            obj e=begin(ps,l);
            bytes_at(e,&T,sizeof(T),0);
            bytes_at(e,&F,sizeof(F),1);
            const int af[]={RMG_F,RMG_U,RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B};
            const int ac[]={RMG_F,RMG_U};
            bind(e,l,af,9,2);
            bind(e,l+1,ac,2,11);
            if(mf) bind_columns(e,13);
            if(ps==PS_RESTRICT_MFC) dispatch3(e,ps,T.chh,2*T.cnx,1);
            else                    dispatch3(e,ps,T.chh,2*T.cnx,T.nz);
        }

        void k_prolong(int l) override
        {
            const rmg_kern::rmg_tp T=tp(l);
            obj e=begin(PS_PROLONG,l);
            bytes_at(e,&T,sizeof(T),0);
            const int ac[]={RMG_U};
            const int af[]={RMG_U,RMG_ACT};
            bind(e,l+1,ac,1,2);
            bind(e,l,af,2,3);
            dispatch3(e,PS_PROLONG,T.fhh,2*T.fnx,T.nz);
        }

        void k_coarsen(int l) override
        {
            const rmg_kern::rmg_tp T=tp(l);
            obj e=begin(PS_COARSEN,l);
            bytes_at(e,&T,sizeof(T),0);
            const int af[]={RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B,RMG_ACT,RMG_HX,RMG_HY};
            bind(e,l,af,10,2);
            bind(e,l+1,af,10,12);
            //  N 27: the column data of level 0 (any array elsewhere: not read, no act 2 there)
            const int am[]={RMG_P,RMG_P};
            if(l==0 && (desc[0].mf || cols(0))) bind_columns(e,22);
            else bind(e,l,am,2,22);
            dispatch3(e,PS_COARSEN,T.chh,2*T.cnx,T.nz);
        }

        void k_factor(int l) override
        {
            const rmg_kern::rmg_lp P=lp(l);
            if(h16)
            {
                obj e=begin(PS_FACTOR_H,l);
                bytes_at(e,&P,sizeof(P),0);
                const int a[]={RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B,RMG_TI,
                               RMG_HN,RMG_HS,RMG_HW,RMG_HE,RMG_HB,RMG_HC,RMG_ACT};
                bind(e,l,a,15,2);
                dispatch3(e,PS_FACTOR_H,P.hh,2*P.nx,1);
                return;
            }
            obj e=begin(PS_FACTOR,l);
            bytes_at(e,&P,sizeof(P),0);
            const int a[]={RMG_P,RMG_T,RMG_B,RMG_TC,RMG_TI,RMG_ACT};
            bind(e,l,a,6,2);
            dispatch3(e,PS_FACTOR,P.hh,2*P.nx,1);
        }

        void k_wrap(int l,int v) override
        {
            const rmg_kern::rmg_lp P=lp(l);
            obj e=begin(PS_WRAP,l);
            bytes_at(e,&P,sizeof(P),0);
            const int a[]={v};
            bind(e,l,a,1,2);
            dispatch1(e,PS_WRAP,rmg_kern::rmg_nwrap(P));
        }

        //  the Krylov solve (reefmg_device::krylov)
        void k_apply(int l,int f,int u,int y) override
        {
            const rmg_kern::rmg_lp P=lp(l);
            const int mode=(f>=0)? 1 : 0;
            const bool mf=(l==0 && desc[0].mf==2);
            const bool rg=(!mf && l==0 && desc[0].ring!=0);
            const int ps=mf? PS_APPLY_MF : (rg? PS_APPLY_RING : PS_APPLY);
            obj e=begin(ps,l);
            bytes_at(e,&P,sizeof(P),0);
            bytes_at(e,&mode,sizeof(mode),1);
            const int v[]={(f>=0)? f : u,u,y};
            const int c[]={RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B};
            const int am[]={RMG_MC,RMG_ML};
            bind(e,l,v,3,2);
            bind(e,l,c,7,5);
            if(mf) bind(e,l,am,2,12);
            const int ar[]={RMG_RS};
            if(rg) bind(e,l,ar,1,12);
            dispatch3(e,ps,P.hh,2*P.nx,P.nz);
        }

        void k_apply_mask(int f,int u,int y,int im) override
        {
            const rmg_kern::rmg_lp P=lp(0);
            const int mode=(f>=0)? 1 : 0;
            const int ps=cols(0)? PS_APPLY_MASK_MF : PS_APPLY_MASK;
            obj e=begin(ps,0);
            bytes_at(e,&P,sizeof(P),0);
            bytes_at(e,&mode,sizeof(mode),1);
            const int v[]={(f>=0)? f : u,u,y};
            const int c[]={RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B};
            const int ac[]={RMG_ACT};
            bind(e,0,v,3,2);
            bind(e,0,c,7,5);
            if(im<0) bind(e,0,ac,1,12);
            else msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),auxb[im],(nsuint)0,(nsuint)12);
            if(cols(0)) bind_columns(e,13);
            dispatch3(e,ps,P.hh,2*P.nx,cols(0)? 1 : P.nz);
        }

        void k_kadd(reefmg_device *s) override
        {
            reefmg_device_metal *S=static_cast<reefmg_device_metal*>(s);
            obj e=begin(PS_KADD,0);
            const int v[]={RMG_KD};
            bind(e,0,v,1,1);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),S->buf[0],(nsuint)(S->lbase[0]+S->lay[0].off[RMG_KD]),(nsuint)2);
            dispatch1(e,PS_KADD,2L*RMG_DOTG);
        }

        void k_gather(int a,reefmg_device *s,int b,int il,int n,int nm,int mode) override
        {
            if(n<=0) return;
            reefmg_device_metal *S=static_cast<reefmg_device_metal*>(s);
            const rmg_kern::rmg_gp G={n,nm,mode,(int)lay[0].sk,(int)S->lay[0].sk};
            obj e=begin(PS_GATHER,0);
            bytes_at(e,&G,sizeof(G),0);
            const int va[]={a};
            bind(e,0,va,1,1);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),S->buf[0],
                      (nsuint)(S->lbase[0]+S->lay[0].off[S->amap(0,b)]),(nsuint)2);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),auxb[il],(nsuint)0,(nsuint)3);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),auxb[il+1],(nsuint)0,(nsuint)4);
            dispatch3(e,PS_GATHER,n,desc[0].nz,1);
        }

        void k_axpy3(int l,int w,float c0,int a,float c1,int b,float c2) override
        {
            rmg_kern::rmg_vp V;
            V.c0=c0; V.c1=c1; V.c2=c2; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG;
            obj e=begin(PS_AXPY3,l);
            bytes_at(e,&V,sizeof(V),0);
            const int v[]={w,a,b};
            bind(e,l,v,3,2);
            dispatch1(e,PS_AXPY3,V.n);
        }

        void k_dot2(int l,int a,int b,int c,int d) override
        {
            rmg_kern::rmg_vp V;
            V.c0=V.c1=V.c2=0.0f; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG;
            obj e=begin(PS_DOT2,l);
            bytes_at(e,&V,sizeof(V),0);
            const int v[]={a,b,c,d,RMG_KD};
            bind(e,l,v,5,2);
            dispatch1(e,PS_DOT2,V.g);
        }

        void k_axpy3_dot(int l,int w,float c0,int a,float c1,int b,float c2,int h) override
        {
            rmg_kern::rmg_vp V;
            V.c0=c0; V.c1=c1; V.c2=c2; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG;
            obj e=begin(PS_AXPY3_DOT,l);
            bytes_at(e,&V,sizeof(V),0);
            const int v[]={w,a,b,h,RMG_KD};
            bind(e,l,v,5,2);
            dispatch1(e,PS_AXPY3_DOT,V.g);
        }

        void k_ksum() override
        {
            rmg_kern::rmg_kp K;
            K.op=0; K.first=0; K.g=RMG_DOTG; K.pad=0; K.tol=K.maxit=K.pad2=K.pad3=0.0f;
            obj e=begin(PS_KSUM,0);
            bytes_at(e,&K,sizeof(K),0);
            const int v[]={RMG_KD};
            bind(e,0,v,1,2);
            dispatch1(e,PS_KSUM,256);
        }

        void k_kstep(int op,int first,float tol,float maxit) override
        {
            rmg_kern::rmg_kp K;
            K.op=op; K.first=first; K.g=RMG_DOTG; K.pad=0; K.tol=tol; K.maxit=maxit; K.pad2=K.pad3=0.0f;
            if(op==rmg_kern::RMG_KOP_INIT) {K.pad2=kfloor; K.pad3=ktarget;}
            obj e=begin(PS_KSTEP,0);
            bytes_at(e,&K,sizeof(K),0);
            const int v[]={RMG_KD};
            bind(e,0,v,1,2);
            dispatch1(e,PS_KSTEP,1);
        }

        //  one threadgroup of 256 threads (REEFMG_DEVICE_KRED=0, or fewer threads in a group: k_ksum and k_kstep)
        void k_kred(int op,int first,float tol,float maxit,bool begin_next) override
        {
            static const bool on=!(getenv("REEFMG_DEVICE_KRED") && getenv("REEFMG_DEVICE_KRED")[0]=='0');
            if(!on || max_threads(ctx.ps[PS_KRED])<256)
            {
                reefmg_device::k_kred(op,first,tol,maxit,begin_next);
                return;
            }
            rmg_kern::rmg_kp K;
            K.op=op; K.first=first; K.g=RMG_DOTG; K.pad=begin_next? 1 : 0; K.tol=tol; K.maxit=maxit; K.pad2=K.pad3=0.0f;
            if(op==rmg_kern::RMG_KOP_INIT) {K.pad2=kfloor; K.pad3=ktarget;}
            obj e=begin(PS_KRED,0);
            bytes_at(e,&K,sizeof(K),0);
            const int v[]={RMG_KD};
            bind(e,0,v,1,2);
            const mtl_size grid={1,1,1}, group={256,1,1};
            msg<void>(e,RMG_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
            if(profile) flush_profile(PS_KRED);
        }

        void k_axpy3k(int l,int w,int a,int b,int ks) override
        {
            rmg_kern::rmg_vp V;
            V.c0=V.c1=V.c2=0.0f; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG; V.ks=ks;
            obj e=begin(PS_AXPY3K,l);
            bytes_at(e,&V,sizeof(V),0);
            const int v[]={w,a,b};
            bind(e,l,v,3,2);
            dispatch1(e,PS_AXPY3K,V.n);
        }

        void k_axpy3k_dot(int l,int w,int a,int b,int h,int ks) override
        {
            rmg_kern::rmg_vp V;
            V.c0=V.c1=V.c2=0.0f; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG; V.ks=ks;
            obj e=begin(PS_AXPY3K_DOT,l);
            bytes_at(e,&V,sizeof(V),0);
            const int v[]={w,a,b,h,RMG_KD};
            bind(e,l,v,5,2);
            dispatch1(e,PS_AXPY3K_DOT,V.g);
        }

        void k_zero(int l,int v) override
        {
            obj e=begin(PS_ZERO,l);
            const int a[]={v};
            bind(e,l,a,1,2);
            dispatch1(e,PS_ZERO,lay[l].sk*desc[l].nz);
        }

        //  the outer iteration in double-float (N 28), level 0, RMG_DOTG work items each
        void bind_operator(obj e,int first)
        {
            const int c[]={RMG_ACT,RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B,
                           RMG_PL,RMG_NL,RMG_SL,RMG_WL,RMG_EL,RMG_TL,RMG_BL};
            const bool mf=desc[0].mf!=0;
            const int m[]={mf? RMG_MC : RMG_P,mf? RMG_MCL : RMG_P,mf? RMG_ML : RMG_P,mf? RMG_MLL : RMG_P};
            bind(e,0,c,15,first);
            bind(e,0,m,4,first+15);
        }

        void k_df_resid() override
        {
            const rmg_kern::rmg_dfp P=dfp(0,0.0,0.0);
            obj e=begin(PS_DF_RESID,0);
            bytes_at(e,&P,sizeof(P),0);
            const int v[]={RMG_DB,RMG_DX,RMG_DR,RMG_DH,RMG_DP};
            bind(e,0,v,5,1);
            bind_operator(e,6);
            const int d[]={RMG_DD};
            bind(e,0,d,1,25);
            dispatch1(e,PS_DF_RESID,P.g);
        }

        void k_df_apply(int u,int y,int mode) override
        {
            const rmg_kern::rmg_dfp P=dfp(mode,0.0,0.0);
            obj e=begin(PS_DF_APPLY,0);
            bytes_at(e,&P,sizeof(P),0);
            const int v[]={u,y,RMG_DH,RMG_DR};
            bind(e,0,v,4,1);
            bind_operator(e,5);
            const int d[]={RMG_DD};
            bind(e,0,d,1,24);
            dispatch1(e,PS_DF_APPLY,P.g);
        }

        void k_df_supd(double alpha) override
        {
            const rmg_kern::rmg_dfp P=dfp(0,alpha,0.0);
            obj e=begin(PS_DF_SUPD,0);
            bytes_at(e,&P,sizeof(P),0);
            const int v[]={RMG_DR,RMG_DV,RMG_DS,RMG_DD};
            bind(e,0,v,4,1);
            dispatch1(e,PS_DF_SUPD,P.g);
        }

        void k_df_xr(double alpha,double omega,int mode) override
        {
            const rmg_kern::rmg_dfp P=dfp(mode,alpha,omega);
            obj e=begin(PS_DF_XR,0);
            bytes_at(e,&P,sizeof(P),0);
            const int v[]={RMG_DX,RMG_DY,RMG_DZ,RMG_DR,RMG_DT,RMG_DH,RMG_DD};
            bind(e,0,v,7,1);
            dispatch1(e,PS_DF_XR,P.g);
        }

        void k_df_p(double beta,double omega) override
        {
            const rmg_kern::rmg_dfp P=dfp(0,beta,omega);
            obj e=begin(PS_DF_P,0);
            bytes_at(e,&P,sizeof(P),0);
            const int v[]={RMG_DP,RMG_DR,RMG_DV};
            bind(e,0,v,3,1);
            dispatch1(e,PS_DF_P,P.g);
        }

        void k_df_step(int op,int first,double tol,int tolrel,int maxit) override
        {
            rmg_kern::rmg_dfk K;
            K.op=op; K.first=first; K.g=dfg; K.tolrel=tolrel;
            K.th=(float)tol; K.tl=(float)(tol-(double)K.th); K.maxit=(float)maxit; K.pad=0.0f;
            obj e=begin(PS_DF_STEP,0);
            bytes_at(e,&K,sizeof(K),0);
            const int v[]={RMG_DD};
            bind(e,0,v,1,1);
            msg<void>(e,RMG_SEL("setBuffer:offset:atIndex:"),buf[0],
                      (nsuint)(lbase[0]+lay[0].off[RMG_DD]+2L*RMG_DFGMAX*8),(nsuint)2);
            const mtl_size grid={1,1,1}, group={(nsuint)RMG_DFSTEP_TG,1,1};
            msg<void>(e,RMG_SEL("dispatchThreadgroups:threadsPerThreadgroup:"),grid,group);
            if(profile) flush_profile(PS_DF_STEP);
        }

    private:

        static void* contents(obj b)
        {
            return msg<void*>(b,RMG_SEL("contents"));
        }

        void free_buffers()
        {
            if(!buf.empty()) release(buf[0]);
            release(blk);
            buf.clear();
            blk=nullptr;
        }

        obj new_buffer(long len,std::string &err)
        {
            obj b=msg<obj>(ctx.device,RMG_SEL("newBufferWithLength:options:"),(nsuint)len,MTL_STORAGE_SHARED);
            if(!b)
            {
                err="Metal buffer allocation of "+std::to_string(len)+" bytes failed";
                return nullptr;
            }
            std::memset(contents(b),0,(size_t)len);
            return b;
        }

        //  the current compute encoder, set to kernel k (of level l, for the
        //  profile)
        obj begin(int k,int l)
        {
            curlev=l;
            if(!st->enc)
            {
                pool p;
                st->cb=retain(msg<obj>(ctx.queue,RMG_SEL("commandBuffer")));
                st->enc=retain(msg<obj>(st->cb,RMG_SEL("computeCommandEncoder")));
            }
            msg<void>(st->enc,RMG_SEL("setComputePipelineState:"),ctx.ps[k]);

            //  the gate of krylov_gpu (buffer 29) and its scalars (30): every kernel of the first library that
            //  takes them does nothing where the scalar kgate is 0
            const int gate=kgate;
            bytes_at(st->enc,&gate,sizeof(gate),29);
            //  outer_df_gpu (gsel 1): the scalar area after the partial sums of RMG_DD
            const nsuint ko=(gsel==1 && desc[0].df && !lay.empty())?
                            (nsuint)(lbase[0]+lay[0].off[RMG_DD]+2L*RMG_DFGMAX*8) :
                            ((desc[0].kry && !lay.empty())?
                            (nsuint)(lbase[0]+lay[0].off[RMG_KD]+2L*RMG_DOTG*4) : (nsuint)lbase[0]);
            //  a joined device (join): the scalars of the device it is joined to
            const reefmg_device_metal *M=static_cast<const reefmg_device_metal*>(mst);
            if(M!=this)
            msg<void>(st->enc,RMG_SEL("setBuffer:offset:atIndex:"),M->buf[0],
                      (nsuint)(M->lbase[0]+M->lay[0].off[RMG_KD]+2L*RMG_DOTG*4),(nsuint)30);
            else
            msg<void>(st->enc,RMG_SEL("setBuffer:offset:atIndex:"),buf[0],ko,(nsuint)30);
            return st->enc;
        }

        static void bytes_at(obj e,const void *p,size_t n,int index)
        {
            msg<void>(e,RMG_SEL("setBytes:length:atIndex:"),p,(nsuint)n,(nsuint)index);
        }

        //  arrays a[0..n-1] of level l at buffer indices first, first+1, ...
        void bind(obj e,int l,const int *a,int n,int first)
        {
            obj b[16];
            nsuint o[16];
            for(int m=0;m<n;++m){b[m]=buf[l]; o[m]=(nsuint)(lbase[l]+lay[l].off[amap(l,a[m])]);}
            const ns_range r={(nsuint)first,(nsuint)n};
            msg<void>(e,RMG_SEL("setBuffers:offsets:withRange:"),(const obj*)b,(const nsuint*)o,r);
        }

        void dispatch1(obj e,int k,long n)
        {
            if(n<=0) return;
            nsuint w=max_threads(ctx.ps[k]);
            if(w>256) w=256;
            const mtl_size grid={(nsuint)n,1,1}, group={w,1,1};
            msg<void>(e,RMG_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
            if(profile) flush_profile(k);
        }

        //  a grid (nx_, ny_, nz_) of work items: groups of up to 64 along the
        //  first, contiguous, dimension and 256 work items in all
        void dispatch3(obj e,int k,long nx_,long ny_,long nz_)
        {
            if(nx_<=0 || ny_<=0 || nz_<=0) return;
            nsuint w=max_threads(ctx.ps[k]);
            if(w>256) w=256;
            nsuint tx=(nsuint)(nx_<64? nx_ : 64);
            nsuint ty=w/tx; if(ty<1) ty=1; if(ty>(nsuint)ny_) ty=(nsuint)ny_;
            nsuint tz=w/(tx*ty); if(tz<1) tz=1; if(tz>(nsuint)nz_) tz=(nsuint)nz_;
            const mtl_size grid={(nsuint)nx_,(nsuint)ny_,(nsuint)nz_}, group={tx,ty,tz};
            msg<void>(e,RMG_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
            if(profile) flush_profile(k);
        }

        //  The command buffer so far is committed without waiting, the next kernel starts a new one: the queue
        //  runs them in the order of their commits, so the GPU works on a V-cycle while the host encodes the next
        //  (reefmg_device::vcycle). sync() waits for all of them.
        void flush() override
        {
            if(!st->enc) return;
            pool p;
            msg<void>(st->enc,RMG_SEL("endEncoding"));
            msg<void>(st->cb,RMG_SEL("commit"));
            gpu_filler::launched(st->cb);
            release(st->enc);
            st->done.push_back(st->cb);
            st->enc=nullptr;
            st->cb=nullptr;
        }

        //  commit what is queued and wait for every command buffer not waited for yet; their GPU time and an
        //  error of one of them
        double commit_and_wait()
        {
            flush();
            if(st->done.empty()) return 0.0;
            pool p;
            //  poll the status for up to 0.2 s before sleeping in waitUntilCompleted: a host that sleeps wakes late,
            //  and the Krylov solve on the device waits at every dot product (REEFMG_DEVICE_SPIN=0: sleep at once)
            static const bool spin=!(getenv("REEFMG_DEVICE_SPIN") && getenv("REEFMG_DEVICE_SPIN")[0]=='0');
            if(spin && !profile)
            {
                const auto t0=std::chrono::steady_clock::now();
                while(msg<long>(st->done.back(),RMG_SEL("status"))<MTL_CB_STATUS_COMPLETED)
                if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>0.2)
                break;
            }
            double t=0.0;
            for(obj c : st->done)
            {
                msg<void>(c,RMG_SEL("waitUntilCompleted"));
                t+=msg<double>(c,RMG_SEL("GPUEndTime"))-msg<double>(c,RMG_SEL("GPUStartTime"));

                if(msg<long>(c,RMG_SEL("status"))==MTL_CB_STATUS_ERROR && !failed)
                {
                    fail="command buffer failed: "+describe(msg<obj>(c,RMG_SEL("error")));
                    failed=true;
                }
                release(c);
            }
            st->done.clear();
            gpu+=t;
            return t;
        }

        //  profiling: this kernel alone in a command buffer, timed on the GPU
        void flush_profile(int k)
        {
            const double t=commit_and_wait();
            prof[k]+=t;
            ++profn[k];
            if(curlev>=0 && curlev<(int)profl.size()) profl[curlev]+=t;
            if(curlev==0){prof0[k]+=t; ++prof0n[k];}
        }

        metal_ctx &ctx;
        std::vector<obj> buf;      // buffer of every level: level 0's, then blk
        obj blk=nullptr;           // the coarse levels
        //  the command buffer being encoded and those committed; joined devices (join) use one of them
        struct stream
        {
            obj cb=nullptr;
            obj enc=nullptr;
            std::vector<obj> done;     // committed command buffers not waited for yet (flush)
        };
        stream own;
        stream *st=&own;
        std::vector<obj> auxb;         // aux()
        long bytes=0;
        bool onebuf=false;         // level 0 in the buffer of the caller (use_buffer)
        bool failed=false;
        std::string fail;
        double gpu=0.0;
        bool profile=false;
        double prof[PS_N];
        long profn[PS_N];
        double prof0[PS_N];        // level 0 by kernel
        long prof0n[PS_N];
        std::vector<double> profl;
        int curlev=-1, proftail=-1;
    };

    #undef RMG_SEL
}

bool reefmg_device_metal_shared(void *&device,void *&queue)
{
    metal_ctx &c=context();
    if(!c.ok)
    return false;
    device=c.device;
    queue=c.queue;
    return device!=nullptr && queue!=nullptr;
}

reefmg_device* reefmg_device_metal_create(std::string &err)
{
    metal_ctx &c=context();
    if(!c.ok)
    {
        err=c.err;
        return 0;
    }
    return new reefmg_device_metal(c);
}

#endif
