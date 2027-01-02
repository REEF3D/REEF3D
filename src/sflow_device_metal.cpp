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

//  SFLOW device for the Apple Silicon GPU (N 60 1), in plain C++.
//
//  Compiled into every build; active on macOS (sflow_device.h:
//  REEF3D_SFLOW_METAL, off with -DREEF3D_NO_METAL), elsewhere this file is
//  empty.  The way of reefmg_device_metal.cpp: the Objective-C runtime and
//  the Metal framework are opened with dlopen() when N 60 1 asks for the
//  GPU, Metal is driven through objc_msgSend, and the kernels are the text
//  of sflow_device_kernels.h plus the entry points below, compiled at run
//  time - no build setting, no framework to link, no offline Metal compiler.
//
//  - All arrays are one MTLBuffer in shared storage (unified memory: the
//    host reads and writes it without a copy, between sync() and the next
//    launch).
//  - Launches are queued into one compute encoder of serial dispatch type
//    and committed at sync(): a time step is one command buffer and one
//    wait.
//  - The kernels are compiled without fast math: the two-float sum of eta
//    does not survive it.  The exception are the face kernels of the
//    explicit step (k_xface, k_yface), taken from a second compilation with
//    fast math: 1.17 to 1.24 times faster per step on the M3 Max, as close
//    to the CPU as without (validation 66 of the Metal GPU work).
//    REEF3D_SFLOW_DEVICE_FASTMATH=0: no fast math in any kernel (the numbers
//    of the reference device in single precision); 1: in all kernels (for
//    timing only).

#include "sflow_device.h"

#if REEF3D_SFLOW_METAL

#include "gpu_filler.h"
#include "sflow_device_si_kernels.h"

#include <dlfcn.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <algorithm>

namespace
{
    //  the names sflow_device_kernels.h leaves to the MSL side
    const char *sfl_metal_prelude = R"MSL(
#define SFL_INL inline
#define SFL_BARRIER() threadgroup_barrier(mem_flags::mem_device)
typedef float sfr;
typedef uchar sfl_u8;
inline float sfl_sqrt(float x){return sqrt(x);}
inline float sfl_exp(float x){return exp(x);}
inline float sfl_log(float x){return log(x);}
inline float sfl_cbrt(float x){return pow(x,1.0f/3.0f);}
)MSL";

    const char *sfl_metal_entries = R"MSL(

kernel void k_xface(constant sfl_par &P [[buffer(0)]],
                    const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                    const device float *U [[buffer(3)]], const device float *UH [[buffer(4)]],
                    const device float *VH [[buffer(5)]], const device float *dep [[buffer(6)]],
                    const device uchar *wet [[buffer(7)]], const device float *cx [[buffer(8)]],
                    device float *FE [[buffer(9)]], device float *FU [[buffer(10)]], device float *FV [[buffer(11)]],
                    const device uchar *fl [[buffer(12)]], const device float *dwx [[buffer(13)]],
                    const device float *sp [[buffer(14)]], const device float *V [[buffer(15)]],
                    const device float *met [[buffer(16)]], const device float *lid [[buffer(17)]],
                    const device float *ed [[buffer(18)]], const device uchar *mld [[buffer(19)]],
                    uint2 g [[thread_position_in_grid]])
{
    sfl_xface(P,int(g.x),int(g.y),eta,el,U,UH,VH,dep,wet,cx,FE,FU,FV,fl,dwx,sp,V,met,lid,ed,mld);
}

kernel void k_yface(constant sfl_par &P [[buffer(0)]],
                    const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                    const device float *V [[buffer(3)]], const device float *UH [[buffer(4)]],
                    const device float *VH [[buffer(5)]], const device float *dep [[buffer(6)]],
                    const device uchar *wet [[buffer(7)]], const device float *cy [[buffer(8)]],
                    device float *FE [[buffer(9)]], device float *FU [[buffer(10)]], device float *FV [[buffer(11)]],
                    const device uchar *fl [[buffer(12)]], const device float *dwy [[buffer(13)]],
                    const device float *sp [[buffer(14)]], const device float *U [[buffer(15)]],
                    const device float *met [[buffer(16)]], const device float *lid [[buffer(17)]],
                    const device float *ed [[buffer(18)]], const device uchar *mld [[buffer(19)]],
                    uint2 g [[thread_position_in_grid]])
{
    sfl_yface(P,int(g.x),int(g.y),eta,el,V,UH,VH,dep,wet,cy,FE,FU,FV,fl,dwy,sp,U,met,lid,ed,mld);
}

kernel void k_limit(constant sfl_par &P [[buffer(0)]],
                    const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                    const device float *dep [[buffer(3)]],
                    const device float *FEx [[buffer(4)]], const device float *FEy [[buffer(5)]],
                    const device float *rdx [[buffer(6)]], const device float *rdy [[buffer(7)]],
                    device float *KL [[buffer(8)]], const device float *met [[buffer(9)]],
                    const device float *hsr [[buffer(10)]],
                    uint2 g [[thread_position_in_grid]])
{
    sfl_limit(P,int(g.x),int(g.y),eta,el,dep,FEx,FEy,rdx,rdy,KL,met,hsr);
}

kernel void k_eta(constant sfl_par &P [[buffer(0)]],
                  const device float *eta0 [[buffer(1)]], const device float *el0 [[buffer(2)]],
                  const device float *etas [[buffer(3)]], const device float *els [[buffer(4)]],
                  device float *etao [[buffer(5)]], device float *elo [[buffer(6)]],
                  const device uchar *wet [[buffer(7)]],
                  const device float *FEx [[buffer(8)]], const device float *FEy [[buffer(9)]],
                  const device float *KL [[buffer(10)]],
                  const device float *rdx [[buffer(11)]], const device float *rdy [[buffer(12)]],
                  const device float *met [[buffer(13)]],
                  const device float *wvf [[buffer(14)]], const device float *hsr [[buffer(15)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_eta(P,int(g.x),int(g.y),eta0,el0,etas,els,etao,elo,wet,FEx,FEy,KL,rdx,rdy,met,wvf,hsr);
}

kernel void k_wetdry_a(constant sfl_par &P [[buffer(0)]],
                       const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                       const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                       device uchar *T [[buffer(5)]], const device uchar *fl [[buffer(6)]],
                       const device uchar *ew [[buffer(7)]],
                       uint2 g [[thread_position_in_grid]])
{
    sfl_wetdry_a(P,int(g.x),int(g.y),eta,el,dep,wet,T,fl,ew);
}

kernel void k_wetdry_b(constant sfl_par &P [[buffer(0)]],
                       device float *eta [[buffer(1)]], device float *el [[buffer(2)]],
                       const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                       const device uchar *T [[buffer(5)]], device uchar *wetn [[buffer(6)]],
                       const device uchar *fl [[buffer(7)]],
                       const device uchar *ew [[buffer(8)]],
                       uint2 g [[thread_position_in_grid]])
{
    sfl_wetdry_b(P,int(g.x),int(g.y),eta,el,dep,wet,T,wetn,fl,ew);
}

kernel void k_mom(constant sfl_par &P [[buffer(0)]],
                  const device float *etas [[buffer(1)]], const device float *els [[buffer(2)]],
                  const device float *etao [[buffer(3)]], const device float *elo [[buffer(4)]],
                  device float *uh0 [[buffer(5)]], const device float *uhs [[buffer(6)]], device float *uho [[buffer(7)]],
                  device float *vh0 [[buffer(8)]], const device float *vhs [[buffer(9)]], device float *vho [[buffer(10)]],
                  device float *U [[buffer(11)]], device float *V [[buffer(12)]],
                  const device float *dep [[buffer(13)]], const device uchar *wet [[buffer(14)]],
                  const device uchar *wetn [[buffer(15)]],
                  const device float *FUx [[buffer(16)]], const device float *FVx [[buffer(17)]],
                  const device float *FUy [[buffer(18)]], const device float *FVy [[buffer(19)]],
                  const device float *rdx [[buffer(20)]], const device float *rdy [[buffer(21)]],
                  const device float *ks2 [[buffer(22)]], const device float *fc [[buffer(23)]],
                  const device uchar *fl [[buffer(24)]], const device float *dwx [[buffer(25)]],
                  const device float *dwy [[buffer(26)]], const device float *fdx [[buffer(27)]],
                  const device float *fdy [[buffer(28)]], const device float *sp [[buffer(29)]],
                  const device float *met [[buffer(30)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_mom(P,int(g.x),int(g.y),etas,els,etao,elo,uh0,uhs,uho,vh0,vhs,vho,U,V,dep,wet,wetn,FUx,FVx,FUy,FVy,rdx,rdy,ks2,fc,fl,dwx,dwy,fdx,fdy,sp,met);
}

kernel void k_edge_x(constant sfl_par &P [[buffer(0)]],
                     device float *eta [[buffer(1)]], device float *el [[buffer(2)]], device float *uh [[buffer(3)]],
                     device float *vh [[buffer(4)]], device float *U [[buffer(5)]], device float *V [[buffer(6)]],
                     const device float *dep [[buffer(7)]], const device float *ed [[buffer(8)]],
                     const device float *met [[buffer(9)]], const device uchar *wet [[buffer(10)]],
                     const device float *eta0 [[buffer(11)]], const device float *el0 [[buffer(12)]],
                     uint2 g [[thread_position_in_grid]])
{
    sfl_edge_x(P,int(g.x),int(g.y),eta,el,uh,vh,U,V,dep,ed,met,wet,eta0,el0);
}

kernel void k_edge_y(constant sfl_par &P [[buffer(0)]],
                     device float *eta [[buffer(1)]], device float *el [[buffer(2)]], device float *uh [[buffer(3)]],
                     device float *vh [[buffer(4)]], device float *U [[buffer(5)]], device float *V [[buffer(6)]],
                     const device float *dep [[buffer(7)]], const device float *ed [[buffer(8)]],
                     const device float *met [[buffer(9)]], const device uchar *wet [[buffer(10)]],
                     const device float *eta0 [[buffer(11)]], const device float *el0 [[buffer(12)]],
                     uint2 g [[thread_position_in_grid]])
{
    sfl_edge_y(P,int(g.x),int(g.y),eta,el,uh,vh,U,V,dep,ed,met,wet,eta0,el0);
}

kernel void k_reduce(constant sfl_par &P [[buffer(0)]],
                     const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                     const device float *dep [[buffer(3)]],
                     const device float *U [[buffer(4)]], const device float *V [[buffer(5)]],
                     const device uchar *wet [[buffer(6)]],
                     const device float *rdx [[buffer(7)]], const device float *rdy [[buffer(8)]],
                     device float *red [[buffer(9)]], const device float *met [[buffer(10)]], const device float *lid [[buffer(11)]],
                     uint2 g [[thread_position_in_grid]])
{
    sfl_reduce(P,int(g.x),int(g.y),eta,el,dep,U,V,wet,rdx,rdy,red,met,lid);
}

kernel void k_dry(constant sfl_par &P [[buffer(0)]],
                  device float *uh [[buffer(1)]], device float *vh [[buffer(2)]],
                  device float *U [[buffer(3)]], device float *V [[buffer(4)]],
                  const device uchar *wet [[buffer(5)]], device float *us [[buffer(6)]],
                  device float *vs [[buffer(7)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_dry(P,int(g.x),int(g.y),uh,vh,U,V,wet,us,vs);
}

)MSL";

    //  the entry points of the semi-implicit step and its eta solve (sflow_device_si_kernels.h)
    const char *sfl_metal_si_entries = R"MSL(

kernel void k_sis_xface_a(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device float *uh [[buffer(6)]],
                  const device float *ks [[buffer(7)]], device float *qx [[buffer(8)]],
                  device float *hxo [[buffer(9)]], device float *qxo [[buffer(10)]],
                  device float *hx [[buffer(11)]], device float *alx [[buffer(12)]],
                  device float *mfx [[buffer(13)]], device float *qxa [[buffer(14)]],
                  device float *qxn [[buffer(15)]], const device float *ed [[buffer(16)]],
                  const device uchar *fl [[buffer(17)]], const device float *U [[buffer(18)]],
                  const device float *vh [[buffer(19)]], const device float *met [[buffer(20)]],
                  device float *qxd [[buffer(21)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xface_a(P,int(g.x),int(g.y),eta,el,dep,wet,V,uh,ks,qx,hxo,qxo,hx,alx,mfx,qxa,qxn,ed,fl,U,vh,met,qxd);
}

kernel void k_sis_yface_a(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *U [[buffer(5)]], const device float *vh [[buffer(6)]],
                  const device float *ks [[buffer(7)]], device float *qy [[buffer(8)]],
                  device float *hyo [[buffer(9)]], device float *qyo [[buffer(10)]],
                  device float *hy [[buffer(11)]], device float *aly [[buffer(12)]],
                  device float *mfy [[buffer(13)]], device float *qya [[buffer(14)]],
                  device float *qyn [[buffer(15)]], const device float *ed [[buffer(16)]],
                  const device uchar *fl [[buffer(17)]], const device float *V [[buffer(18)]],
                  const device float *uh [[buffer(19)]], const device float *met [[buffer(20)]],
                  device float *qyd [[buffer(21)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_yface_a(P,int(g.x),int(g.y),eta,el,dep,wet,U,vh,ks,qy,hyo,qyo,hy,aly,mfy,qya,qyn,ed,fl,V,uh,met,qyd);
}

kernel void k_sis_cell_a(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  device float *U [[buffer(5)]], device float *V [[buffer(6)]],
                  const device float *uh [[buffer(7)]], const device float *vh [[buffer(8)]],
                  const device float *ks2 [[buffer(9)]], device float *wlo [[buffer(10)]],
                  device float *wlh [[buffer(11)]], device float *alc [[buffer(12)]],
                  device uchar *hoc [[buffer(13)]], device uchar *bca [[buffer(14)]],
                  const device float *rdx [[buffer(15)]], const device float *rdy [[buffer(16)]],
                  device float *wlq [[buffer(17)]], device float *fwc [[buffer(18)]],
                  const device uchar *dwc [[buffer(19)]], const device uchar *fl [[buffer(20)]],
                  const device float *met [[buffer(21)]], device float *thg [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_cell_a(P,int(g.x),int(g.y),eta,el,dep,wet,U,V,uh,vh,ks2,wlo,wlh,alc,hoc,bca,rdx,rdy,wlq,fwc,dwc,fl,met,thg);
}

kernel void k_sis_xflux(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *bca [[buffer(4)]],
                  const device float *U [[buffer(5)]], const device float *V [[buffer(6)]],
                  const device float *hx [[buffer(7)]], const device float *hy [[buffer(8)]],
                  const device float *qxa [[buffer(9)]], const device float *qya [[buffer(10)]],
                  const device float *qxn [[buffer(11)]], device float *fxu [[buffer(12)]],
                  device float *fxv [[buffer(13)]], const device float *rdx [[buffer(14)]],
                  const device float *dpx [[buffer(15)]], const device float *dpy [[buffer(16)]],
                  const device float *edx [[buffer(17)]], const device float *edy [[buffer(18)]],
                  const device uchar *fl [[buffer(19)]], const device float *sps [[buffer(20)]],
                  const device float *met [[buffer(21)]], const device float *cg [[buffer(22)]],
                  const device uchar *sts [[buffer(23)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xflux(P,int(g.x),int(g.y),eta,el,dep,bca,U,V,hx,hy,qxa,qya,qxn,fxu,fxv,rdx,dpx,dpy,edx,edy,fl,sps,met,cg,sts);
}

kernel void k_sis_yflux(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *bca [[buffer(4)]],
                  const device float *U [[buffer(5)]], const device float *V [[buffer(6)]],
                  const device float *hx [[buffer(7)]], const device float *hy [[buffer(8)]],
                  const device float *qxa [[buffer(9)]], const device float *qya [[buffer(10)]],
                  const device float *qyn [[buffer(11)]], device float *fyu [[buffer(12)]],
                  device float *fyv [[buffer(13)]], const device float *rdy [[buffer(14)]],
                  const device float *dpx [[buffer(15)]], const device float *dpy [[buffer(16)]],
                  const device float *edx [[buffer(17)]], const device float *edy [[buffer(18)]],
                  const device uchar *fl [[buffer(19)]], const device float *sps [[buffer(20)]],
                  const device float *met [[buffer(21)]], const device float *cg [[buffer(22)]],
                  const device uchar *sts [[buffer(23)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_yflux(P,int(g.x),int(g.y),eta,el,dep,bca,U,V,hx,hy,qxa,qya,qyn,fyu,fyv,rdy,dpx,dpy,edx,edy,fl,sps,met,cg,sts);
}

kernel void k_sis_pred(constant sfl_par &P [[buffer(0)]],
                  const device float *uh [[buffer(1)]], const device float *vh [[buffer(2)]],
                  const device float *uhs [[buffer(3)]], const device float *vhs [[buffer(4)]],
                  const device uchar *wet [[buffer(5)]], const device float *fxu [[buffer(6)]],
                  const device float *fxv [[buffer(7)]], const device float *fyu [[buffer(8)]],
                  const device float *fyv [[buffer(9)]], device float *uhp [[buffer(10)]],
                  device float *vhp [[buffer(11)]], device float *fsx [[buffer(12)]],
                  device float *fsy [[buffer(13)]], const device float *rdx [[buffer(14)]],
                  const device float *rdy [[buffer(15)]], const device float *fc [[buffer(16)]],
                  const device float *uhd [[buffer(17)]], const device float *vhd [[buffer(18)]],
                  const device float *met [[buffer(19)]], const device float *eta [[buffer(20)]],
                  const device float *el [[buffer(21)]], const device float *dep [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_pred(P,int(g.x),int(g.y),uh,vh,uhs,vhs,wet,fxu,fxv,fyu,fyv,uhp,vhp,fsx,fsy,rdx,rdy,fc,uhd,vhd,met,eta,el,dep);
}

kernel void k_sis_xasm(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *deta [[buffer(3)]], const device uchar *hoc [[buffer(4)]],
                  const device float *uhp [[buffer(5)]], const device float *hx [[buffer(6)]],
                  const device float *alx [[buffer(7)]], device float *gx0 [[buffer(8)]],
                  device float *cx0 [[buffer(9)]], device float *qxe [[buffer(10)]],
                  device float *ax [[buffer(11)]], device float *axs [[buffer(12)]],
                  const device float *rdy [[buffer(13)]], const device float *dpx [[buffer(14)]],
                  const device float *ed [[buffer(15)]], const device float *sps [[buffer(16)]],
                  const device float *vhp [[buffer(17)]], const device float *met [[buffer(18)]],
                  const device float *cg [[buffer(19)]], const device float *qxn [[buffer(20)]],
                  const device float *dep [[buffer(21)]], const device uchar *bca [[buffer(22)]],
                  const device float *rdx [[buffer(23)]], const device uchar *fl [[buffer(24)]],
                  const device float *thg [[buffer(25)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xasm(P,int(g.x),int(g.y),eta,el,deta,hoc,uhp,hx,alx,gx0,cx0,qxe,ax,axs,rdy,dpx,ed,sps,vhp,met,cg,qxn,dep,bca,rdx,fl,thg);
}

kernel void k_sis_yasm(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *deta [[buffer(3)]], const device uchar *hoc [[buffer(4)]],
                  const device float *vhp [[buffer(5)]], const device float *hy [[buffer(6)]],
                  const device float *aly [[buffer(7)]], device float *gy0 [[buffer(8)]],
                  device float *cy0 [[buffer(9)]], device float *qye [[buffer(10)]],
                  device float *ay [[buffer(11)]], device float *ays [[buffer(12)]],
                  const device float *rdx [[buffer(13)]], const device float *dpy [[buffer(14)]],
                  const device float *ed [[buffer(15)]], const device float *sps [[buffer(16)]],
                  const device float *uhp [[buffer(17)]], const device float *met [[buffer(18)]],
                  const device float *cg [[buffer(19)]], const device float *qyn [[buffer(20)]],
                  const device float *dep [[buffer(21)]], const device uchar *bca [[buffer(22)]],
                  const device float *rdy [[buffer(23)]], const device uchar *fl [[buffer(24)]],
                  const device float *thg [[buffer(25)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_yasm(P,int(g.x),int(g.y),eta,el,deta,hoc,vhp,hy,aly,gy0,cy0,qye,ay,ays,rdx,dpy,ed,sps,uhp,met,cg,qyn,dep,bca,rdy,fl,thg);
}

kernel void k_sis_rhs(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *qxe [[buffer(3)]], const device float *qye [[buffer(4)]],
                  const device float *qxn [[buffer(5)]], const device float *qyn [[buffer(6)]],
                  const device float *ax [[buffer(7)]], const device float *ay [[buffer(8)]],
                  device float *res [[buffer(9)]], device float *rr [[buffer(10)]],
                  device float *bd [[buffer(11)]], const device float *rdx [[buffer(12)]],
                  const device float *rdy [[buffer(13)]], const device float *edx [[buffer(14)]],
                  const device float *edy [[buffer(15)]], const device float *met [[buffer(16)]],
                  const device float *wvs [[buffer(17)]], const device float *hsr [[buffer(18)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_rhs(P,int(g.x),int(g.y),eta,el,qxe,qye,qxn,qyn,ax,ay,res,rr,bd,rdx,rdy,edx,edy,met,wvs,hsr);
}

kernel void k_sis_xqnew(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *d [[buffer(3)]], const device float *hx [[buffer(4)]],
                  const device float *qxe [[buffer(5)]], const device float *ax [[buffer(6)]],
                  device float *qx [[buffer(7)]], const device float *ed [[buffer(8)]],
                  const device float *qnh [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xqnew(P,int(g.x),int(g.y),eta,el,d,hx,qxe,ax,qx,ed,qnh);
}

kernel void k_sis_yqnew(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *d [[buffer(3)]], const device float *hy [[buffer(4)]],
                  const device float *qye [[buffer(5)]], const device float *ay [[buffer(6)]],
                  device float *qy [[buffer(7)]], const device float *ed [[buffer(8)]],
                  const device float *qnh [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_yqnew(P,int(g.x),int(g.y),eta,el,d,hy,qye,ay,qy,ed,qnh);
}

kernel void k_sis_eta(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *qx [[buffer(4)]],
                  const device float *qy [[buffer(5)]], const device float *qxn [[buffer(6)]],
                  const device float *qyn [[buffer(7)]], device float *etao [[buffer(8)]],
                  device float *elo [[buffer(9)]], device float *deta [[buffer(10)]],
                  const device float *rdx [[buffer(11)]], const device float *rdy [[buffer(12)]],
                  const device float *met [[buffer(13)]],
                  const device float *wvs [[buffer(14)]], const device float *stq [[buffer(15)]],
                  const device float *hsr [[buffer(16)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_eta(P,int(g.x),int(g.y),eta,el,dep,qx,qy,qxn,qyn,etao,elo,deta,rdx,rdy,met,wvs,stq,hsr);
}

kernel void k_sis_xmom(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *d [[buffer(3)]], const device float *dep [[buffer(4)]],
                  const device float *etan [[buffer(5)]], const device float *eln [[buffer(6)]],
                  const device uchar *wetn [[buffer(7)]], const device uchar *hoc [[buffer(8)]],
                  const device float *uhp [[buffer(9)]], const device float *fsx [[buffer(10)]],
                  const device float *hx [[buffer(11)]], const device float *mfx [[buffer(12)]],
                  const device float *gx0 [[buffer(13)]], const device float *cx0 [[buffer(14)]],
                  const device float *wlh [[buffer(15)]], const device float *alc [[buffer(16)]],
                  device float *uh [[buffer(17)]], device float *U [[buffer(18)]],
                  const device float *dpx [[buffer(19)]], const device float *edx [[buffer(20)]],
                  const device float *qxnh [[buffer(21)]], device float *dnx [[buffer(22)]],
                  const device uchar *dwc [[buffer(23)]], const device uchar *fl [[buffer(24)]],
                  const device float *sps [[buffer(25)]], const device float *thg [[buffer(26)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xmom(P,int(g.x),int(g.y),eta,el,d,dep,etan,eln,wetn,hoc,uhp,fsx,hx,mfx,gx0,cx0,wlh,alc,uh,U,dpx,edx,qxnh,dnx,dwc,fl,sps,thg);
}

kernel void k_sis_ymom(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *d [[buffer(3)]], const device float *dep [[buffer(4)]],
                  const device float *etan [[buffer(5)]], const device float *eln [[buffer(6)]],
                  const device uchar *wetn [[buffer(7)]], const device uchar *hoc [[buffer(8)]],
                  const device float *vhp [[buffer(9)]], const device float *fsy [[buffer(10)]],
                  const device float *hy [[buffer(11)]], const device float *mfy [[buffer(12)]],
                  const device float *gy0 [[buffer(13)]], const device float *cy0 [[buffer(14)]],
                  const device float *wlh [[buffer(15)]], const device float *alc [[buffer(16)]],
                  device float *vh [[buffer(17)]], device float *V [[buffer(18)]],
                  const device float *dpy [[buffer(19)]], const device float *edy [[buffer(20)]],
                  const device float *qynh [[buffer(21)]], device float *dny [[buffer(22)]],
                  const device uchar *dwc [[buffer(23)]], const device uchar *fl [[buffer(24)]],
                  const device float *sps [[buffer(25)]], const device float *thg [[buffer(26)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_ymom(P,int(g.x),int(g.y),eta,el,d,dep,etan,eln,wetn,hoc,vhp,fsy,hy,mfy,gy0,cy0,wlh,alc,vh,V,dpy,edy,qynh,dny,dwc,fl,sps,thg);
}

kernel void k_sis_cmom(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *d [[buffer(3)]], const device float *dep [[buffer(4)]],
                  const device float *etan [[buffer(5)]], const device float *eln [[buffer(6)]],
                  const device uchar *wetn [[buffer(7)]], const device float *uhp [[buffer(8)]],
                  const device float *vhp [[buffer(9)]], const device float *fsx [[buffer(10)]],
                  const device float *fsy [[buffer(11)]], const device float *hx [[buffer(12)]],
                  const device float *hy [[buffer(13)]], const device float *mfx [[buffer(14)]],
                  const device float *mfy [[buffer(15)]], const device float *gx0 [[buffer(16)]],
                  const device float *gy0 [[buffer(17)]], const device float *wlh [[buffer(18)]],
                  const device float *alc [[buffer(19)]], device float *uh [[buffer(20)]],
                  device float *vh [[buffer(21)]], device float *U [[buffer(22)]],
                  device float *V [[buffer(23)]], const device float *edx [[buffer(24)]],
                  const device float *edy [[buffer(25)]], const device uchar *fl [[buffer(26)]],
                  const device float *met [[buffer(27)]], const device float *cg [[buffer(28)]],
                  const device float *dnx [[buffer(29)]], const device float *dny [[buffer(30)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_cmom(P,int(g.x),int(g.y),eta,el,d,dep,etan,eln,wetn,uhp,vhp,fsx,fsy,hx,hy,mfx,mfy,gx0,gy0,wlh,alc,uh,vh,U,V,edx,edy,fl,met,cg,dnx,dny);
}

kernel void k_sis_reduce(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device uchar *wet [[buffer(6)]],
                  const device float *eto [[buffer(7)]], const device float *elo [[buffer(8)]],
                  const device float *d [[buffer(9)]], const device float *ax [[buffer(10)]],
                  const device float *ay [[buffer(11)]], const device float *rdx [[buffer(12)]],
                  const device float *rdy [[buffer(13)]], device float *red [[buffer(14)]],
                  const device float *met [[buffer(15)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_reduce(P,int(g.x),int(g.y),eta,el,dep,U,V,wet,eto,elo,d,ax,ay,rdx,rdy,red,met);
}

kernel void k_sil_diag(constant sfl_par &P [[buffer(0)]],
                  const device float *ax [[buffer(1)]], const device float *ay [[buffer(2)]],
                  const device float *rr [[buffer(3)]], device float *dg [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_diag(P,int(g.x),int(g.y),ax,ay,rr,dg);
}

kernel void k_sil_coarsen(constant sfl_par &P [[buffer(0)]],
                  const device float *axf [[buffer(1)]], const device float *ayf [[buffer(2)]],
                  const device float *rrf [[buffer(3)]], device float *axc [[buffer(4)]],
                  device float *ayc [[buffer(5)]], device float *rrc [[buffer(6)]],
                  device float *dgc [[buffer(7)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_coarsen(P,int(g.x),int(g.y),axf,ayf,rrf,axc,ayc,rrc,dgc);
}

kernel void k_sil_smooth0(constant sfl_par &P [[buffer(0)]],
                  device float *x [[buffer(1)]], const device float *b [[buffer(2)]],
                  const device float *dg [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_smooth0(P,int(g.x),int(g.y),x,b,dg);
}

kernel void k_sil_smooth(constant sfl_par &P [[buffer(0)]],
                  device float *x [[buffer(1)]], const device float *b [[buffer(2)]],
                  const device float *ax [[buffer(3)]], const device float *ay [[buffer(4)]],
                  const device float *dg [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_smooth(P,int(g.x),int(g.y),x,b,ax,ay,dg);
}

kernel void k_sil_resrest(constant sfl_par &P [[buffer(0)]],
                  const device float *xf [[buffer(1)]], const device float *bf [[buffer(2)]],
                  const device float *axf [[buffer(3)]], const device float *ayf [[buffer(4)]],
                  const device float *dgf [[buffer(5)]], device float *bc [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_resrest(P,int(g.x),int(g.y),xf,bf,axf,ayf,dgf,bc);
}

kernel void k_sil_prolong(constant sfl_par &P [[buffer(0)]],
                  const device float *xc [[buffer(1)]], device float *xf [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_prolong(P,int(g.x),int(g.y),xc,xf);
}

kernel void k_sil_ap(constant sfl_par &P [[buffer(0)]],
                  const device float *p [[buffer(1)]], const device float *ax [[buffer(2)]],
                  const device float *ay [[buffer(3)]], const device float *dg [[buffer(4)]],
                  device float *ap [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_ap(P,int(g.x),int(g.y),p,ax,ay,dg,ap);
}

kernel void k_sil_dot(constant sfl_par &P [[buffer(0)]],
                  const device float *a [[buffer(1)]], const device float *b [[buffer(2)]],
                  device float *part [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_dot(P,int(g.x),int(g.y),a,b,part);
}

kernel void k_sil_dot2(constant sfl_par &P [[buffer(0)]],
                  const device float *a [[buffer(1)]], const device float *b [[buffer(2)]],
                  device float *part [[buffer(3)]], device float *part2 [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_dot2(P,int(g.x),int(g.y),a,b,part,part2);
}

kernel void k_sil_sum1(constant sfl_par &P [[buffer(0)]],
                  const device float *part [[buffer(1)]], device float *row [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_sum1(P,int(g.x),part,row);
}

kernel void k_sil_sum2(constant sfl_par &P [[buffer(0)]],
                  const device float *row [[buffer(1)]], device float *sc [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_sum2(P,row,sc);
}

kernel void k_sil_sum2a(constant sfl_par &P [[buffer(0)]],
                  device float *row [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_sum2a(P,int(g.x),row);
}

kernel void k_sis_solid_ghost_p(constant sfl_par &P [[buffer(0)]],
                  const device float *gt [[buffer(1)]], device float *U [[buffer(2)]],
                  device float *V [[buffer(3)]], const device float *gn [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_solid_ghost_p(P,int(g.x),int(g.y),gt,U,V,gn);
}

kernel void k_nhs_rows_f(constant sfl_par &P [[buffer(0)]],
                  const device float *e [[buffer(1)]], const device float *p [[buffer(2)]],
                  const device float *lp [[buffer(3)]], const device float *cx [[buffer(4)]],
                  const device float *cy [[buffer(5)]], const device float *cc [[buffer(6)]],
                  const device float *pw [[buffer(7)]], device float *ye [[buffer(8)]],
                  device float *yp [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_rows_f(P,int(g.x),int(g.y),e,p,lp,cx,cy,cc,pw,ye,yp);
}

kernel void k_nhs_pre_br(constant sfl_par &P [[buffer(0)]],
                  const device float *ve [[buffer(1)]], const device float *vp [[buffer(2)]],
                  const device float *cc [[buffer(3)]], const device float *cx [[buffer(4)]],
                  const device float *cy [[buffer(5)]], device float *r [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pre_br(P,int(g.x),int(g.y),ve,vp,cc,cx,cy,r);
}

kernel void k_nhs_pre_zb(constant sfl_par &P [[buffer(0)]],
                  const device float *ve [[buffer(1)]], const device float *vp [[buffer(2)]],
                  const device float *z [[buffer(3)]], const device float *cc [[buffer(4)]],
                  device float *ze [[buffer(5)]], device float *zp [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pre_zb(P,int(g.x),int(g.y),ve,vp,z,cc,ze,zp);
}

kernel void k_nhs_pack(constant sfl_par &P [[buffer(0)]],
                  const device float *m [[buffer(1)]], device float *mp [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pack(P,int(g.x),int(g.y),m,mp);
}

kernel void k_nhs_smooth_p(constant sfl_par &P [[buffer(0)]],
                  device float *x [[buffer(1)]], const device float *b [[buffer(2)]],
                  const device float *mp [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_smooth_p(P,int(g.x),int(g.y),x,b,mp);
}

kernel void k_sfl_solid_ghost_e(constant sfl_par &P [[buffer(0)]],
                  const device float *gl [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], device float *U [[buffer(4)]],
                  device float *V [[buffer(5)]], device float *UH [[buffer(6)]],
                  device float *VH [[buffer(7)]], const device float *dep [[buffer(8)]],
                  const device float *gn [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_solid_ghost_e(P,int(g.x),int(g.y),gl,eta,el,U,V,UH,VH,dep,gn);
}

kernel void k_sfl_solid_ghost_ep(constant sfl_par &P [[buffer(0)]],
                  const device float *gx [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], device float *U [[buffer(4)]],
                  device float *V [[buffer(5)]], device float *UH [[buffer(6)]],
                  device float *VH [[buffer(7)]], const device float *dep [[buffer(8)]],
                  const device float *gn [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_solid_ghost_ep(P,int(g.x),int(g.y),gx,eta,el,U,V,UH,VH,dep,gn);
}

kernel void k_sfl_outlevel(constant sfl_par &P [[buffer(0)]],
                  const device float *ol [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  device float *olv [[buffer(5)]], const device float *dep [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_outlevel(P,int(g.x),int(g.y),ol,eta,el,wet,olv,dep);
}

kernel void k_nhs_cvec(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *d [[buffer(3)]], const device float *dep [[buffer(4)]],
                  const device uchar *wetn [[buffer(5)]], const device float *hx [[buffer(6)]],
                  const device float *hy [[buffer(7)]], const device float *edx [[buffer(8)]],
                  const device float *edy [[buffer(9)]], const device uchar *fl [[buffer(10)]],
                  const device float *met [[buffer(11)]], const device float *qxnh [[buffer(12)]],
                  const device float *qynh [[buffer(13)]], device float *dnx [[buffer(14)]],
                  device float *dny [[buffer(15)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_cvec(P,int(g.x),int(g.y),eta,el,d,dep,wetn,hx,hy,edx,edy,fl,met,qxnh,qynh,dnx,dny);
}

kernel void k_sil_coarse(constant sfl_par &P [[buffer(0)]],
                  device float *x0 [[buffer(1)]], device float *b0 [[buffer(2)]],
                  const device float *ax0 [[buffer(3)]], const device float *ay0 [[buffer(4)]],
                  const device float *dg0 [[buffer(5)]], device float *x1 [[buffer(6)]],
                  device float *b1 [[buffer(7)]], const device float *ax1 [[buffer(8)]],
                  const device float *ay1 [[buffer(9)]], const device float *dg1 [[buffer(10)]],
                  device float *x2 [[buffer(11)]], device float *b2 [[buffer(12)]],
                  const device float *ax2 [[buffer(13)]], const device float *ay2 [[buffer(14)]],
                  const device float *dg2 [[buffer(15)]], device float *x3 [[buffer(16)]],
                  device float *b3 [[buffer(17)]], const device float *ax3 [[buffer(18)]],
                  const device float *ay3 [[buffer(19)]], const device float *dg3 [[buffer(20)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_coarse(P,int(g.x),int(g.y),x0,b0,ax0,ay0,dg0,x1,b1,ax1,ay1,dg1,x2,b2,ax2,ay2,dg2,x3,b3,ax3,ay3,dg3);
}

kernel void k_sil_sums(constant sfl_par &P [[buffer(0)]],
                  const device float *part [[buffer(1)]], device float *row [[buffer(2)]],
                  device float *sc [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_sums(P,int(g.x),int(g.y),part,row,sc);
}

kernel void k_sil_mask(constant sfl_par &P [[buffer(0)]],
                  device float *v [[buffer(1)]], const device uchar *m [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_mask(P,int(g.x),int(g.y),v,m);
}

kernel void k_sil_pupdm(constant sfl_par &P [[buffer(0)]],
                  const device float *sc [[buffer(1)]], const device float *z [[buffer(2)]],
                  device float *p [[buffer(3)]], const device uchar *m [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_pupdm(P,int(g.x),int(g.y),sc,z,p,m);
}

kernel void k_sis_mcell(constant sfl_par &P [[buffer(0)]],
                  const device float *st [[buffer(1)]], const device float *r0 [[buffer(2)]],
                  const device float *r1 [[buffer(3)]], device float *fc [[buffer(4)]],
                  device float *muv [[buffer(5)]],
                  const device float *wvf [[buffer(6)]], const device float *z0c [[buffer(7)]], 
                  uint2 g [[thread_position_in_grid]])
{
    sis_mcell(P,int(g.x),int(g.y),st,r0,r1,fc,muv,wvf,z0c);
}

kernel void k_sis_mgrad(constant sfl_par &P [[buffer(0)]],
                  const device float *gg [[buffer(1)]], const device float *muv [[buffer(2)]],
                  device float *fc [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_mgrad(P,int(g.x),int(g.y),gg,muv,fc);
}

kernel void k_sil_xcp(constant sfl_par &P [[buffer(0)]],
                  const device float *qd [[buffer(1)]], const device float *qs [[buffer(2)]],
                  device float *d0 [[buffer(3)]], const device float *s0 [[buffer(4)]],
                  device float *d1 [[buffer(5)]], const device float *s1 [[buffer(6)]],
                  device float *d2 [[buffer(7)]], const device float *s2 [[buffer(8)]],
                  device float *d3 [[buffer(9)]], const device float *s3 [[buffer(10)]],
                  device float *d4 [[buffer(11)]], const device float *s4 [[buffer(12)]],
                  device float *d5 [[buffer(13)]], const device float *s5 [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_xcp(P,int(g.x),int(g.y),qd,qs,d0,s0,d1,s1,d2,s2,d3,s3,d4,s4,d5,s5);
}

kernel void k_sil_xcpb(constant sfl_par &P [[buffer(0)]],
                  const device float *qd [[buffer(1)]], const device float *qs [[buffer(2)]],
                  device uchar *d0 [[buffer(3)]], const device uchar *s0 [[buffer(4)]],
                  device uchar *d1 [[buffer(5)]], const device uchar *s1 [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_xcpb(P,int(g.x),int(g.y),qd,qs,d0,s0,d1,s1);
}

kernel void k_sil_xfpp(constant sfl_par &P [[buffer(0)]],
                  const device float *qd [[buffer(1)]], const device float *qs [[buffer(2)]],
                  device float *p [[buffer(3)]], const device float *ps [[buffer(4)]],
                  const device float *zs [[buffer(5)]], const device float *scs [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_xfpp(P,int(g.x),int(g.y),qd,qs,p,ps,zs,scs);
}

kernel void k_sil_xsum(constant sfl_par &P [[buffer(0)]],
                  device float *s0 [[buffer(1)]], device float *s1 [[buffer(2)]],
                  device float *s2 [[buffer(3)]], device float *s3 [[buffer(4)]],
                  device float *s4 [[buffer(5)]], device float *s5 [[buffer(6)]],
                  device float *s6 [[buffer(7)]], device float *s7 [[buffer(8)]],
                  device float *s8 [[buffer(9)]], device float *s9 [[buffer(10)]],
                  device float *s10 [[buffer(11)]], device float *s11 [[buffer(12)]],
                  device float *s12 [[buffer(13)]], device float *s13 [[buffer(14)]],
                  device float *s14 [[buffer(15)]], device float *s15 [[buffer(16)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_xsum(P,int(g.x),int(g.y),s0,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15);
}

kernel void k_sil_apm(constant sfl_par &P [[buffer(0)]],
                  const device float *p [[buffer(1)]], const device float *ax [[buffer(2)]],
                  const device float *ay [[buffer(3)]], const device float *dg [[buffer(4)]],
                  device float *ap [[buffer(5)]], const device uchar *m [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_apm(P,int(g.x),int(g.y),p,ax,ay,dg,ap,m);
}

kernel void k_sil_sums2(constant sfl_par &P [[buffer(0)]],
                  const device float *part [[buffer(1)]], device float *row [[buffer(2)]],
                  const device float *part2 [[buffer(3)]], device float *row2 [[buffer(4)]],
                  device float *sc [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_sums2(P,int(g.x),int(g.y),part,row,part2,row2,sc);
}

kernel void k_sil_smooth01(constant sfl_par &P [[buffer(0)]],
                  device float *x [[buffer(1)]], const device float *b [[buffer(2)]],
                  const device float *ax [[buffer(3)]], const device float *ay [[buffer(4)]],
                  const device float *dg [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_smooth01(P,int(g.x),int(g.y),x,b,ax,ay,dg);
}

kernel void k_sis_max(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device uchar *wet [[buffer(6)]],
                  const device uchar *fl [[buffer(7)]], const device float *sc [[buffer(8)]],
                  device float *me [[buffer(9)]], device float *mte [[buffer(10)]],
                  device float *mh [[buffer(11)]], device float *mu [[buffer(12)]],
                  device float *mtu [[buffer(13)]], device float *md [[buffer(14)]],
                  device float *mdl [[buffer(15)]], device float *mf [[buffer(16)]],
                  device float *mc [[buffer(17)]], const device float *muv [[buffer(18)]],
                  device float *mw [[buffer(19)]], device float *mpa [[buffer(20)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_max(P,int(g.x),int(g.y),eta,el,dep,U,V,wet,fl,sc,me,mte,mh,mu,mtu,md,mdl,mf,mc,muv,mw,mpa);
}

kernel void k_sis_guess(constant sfl_par &P [[buffer(0)]],
                  device float *d [[buffer(1)]], const device float *eta [[buffer(2)]],
                  const device float *el [[buffer(3)]], const device float *dep [[buffer(4)]],
                  const device uchar *wet [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_guess(P,int(g.x),int(g.y),d,eta,el,dep,wet);
}

kernel void k_sfx_wvf(constant sfl_par &P [[buffer(0)]],
                  device float *fc [[buffer(1)]], const device float *wvf [[buffer(2)]],
                  const device uchar *wet [[buffer(3)]], device float *wvs [[buffer(4)]],
                  device float *wvj [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wvf(P,int(g.x),int(g.y),fc,wvf,wet,wvs,wvj);
}

kernel void k_sfx_wvj(constant sfl_par &P [[buffer(0)]],
                  device float *fc [[buffer(1)]], device float *wvj [[buffer(2)]],
                  const device float *wvf [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device uchar *wet [[buffer(6)]],
                  const device uchar *fl [[buffer(7)]], const device float *rdx [[buffer(8)]],
                  const device float *rdy [[buffer(9)]], const device float *met [[buffer(10)]],
                  const device float *eta [[buffer(11)]], const device float *el [[buffer(12)]],
                  const device float *dep [[buffer(13)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wvj(P,int(g.x),int(g.y),fc,wvj,wvf,U,V,wet,fl,rdx,rdy,met,eta,el,dep);
}

kernel void k_sis_hull(constant sfl_par &P [[buffer(0)]],
                  const device float *hk [[buffer(1)]], const device float *hs [[buffer(2)]],
                  device float *res [[buffer(3)]], device float *rr [[buffer(4)]],
                  const device float *rdx [[buffer(5)]], const device float *rdy [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_hull(P,int(g.x),int(g.y),hk,hs,res,rr,rdx,rdy);
}

kernel void k_sis_struc_f(constant sfl_par &P [[buffer(0)]],
                  const device float *stf [[buffer(1)]], device float *hx [[buffer(2)]],
                  device float *hxo [[buffer(3)]], device float *alx [[buffer(4)]],
                  device float *mfx [[buffer(5)]], device float *qxn [[buffer(6)]],
                  device float *qx [[buffer(7)]], device float *qxo [[buffer(8)]],
                  device float *qxa [[buffer(9)]], device float *hy [[buffer(10)]],
                  device float *hyo [[buffer(11)]], device float *aly [[buffer(12)]],
                  device float *mfy [[buffer(13)]], device float *qyn [[buffer(14)]],
                  device float *qy [[buffer(15)]], device float *qyo [[buffer(16)]],
                  device float *qya [[buffer(17)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_struc_f(P,int(g.x),stf,hx,hxo,alx,mfx,qxn,qx,qxo,qxa,hy,hyo,aly,mfy,qyn,qy,qyo,qya);
}

kernel void k_sis_struc_c(constant sfl_par &P [[buffer(0)]],
                  const device float *stc [[buffer(1)]], device float *alc [[buffer(2)]],
                  device uchar *hoc [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_struc_c(P,int(g.x),stc,alc,hoc);
}

kernel void k_sis_struc_u(constant sfl_par &P [[buffer(0)]],
                  const device float *stf [[buffer(1)]], const device float *qxa [[buffer(2)]],
                  const device float *qya [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], device float *fxu [[buffer(6)]],
                  device float *fxv [[buffer(7)]], device float *fyu [[buffer(8)]],
                  device float *fyv [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_struc_u(P,int(g.x),stf,qxa,qya,U,V,fxu,fxv,fyu,fyv);
}

kernel void k_sis_struc_q(constant sfl_par &P [[buffer(0)]],
                  const device float *stf [[buffer(1)]], const device float *stv [[buffer(2)]],
                  device float *qx [[buffer(3)]], device float *qy [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_struc_q(P,int(g.x),stf,stv,qx,qy);
}

kernel void k_sis_gwave(constant sfl_par &P [[buffer(0)]],
                  device float *gen [[buffer(1)]], const device float *dep [[buffer(2)]],
                  const device float *ph [[buffer(3)]], const device float *cp [[buffer(4)]],
                  const device float *tm [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_gwave(P,int(g.x),gen,dep,ph,cp,tm);
}

kernel void k_sfx_brk(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *eo [[buffer(4)]],
                  const device float *lo [[buffer(5)]], const device uchar *fl [[buffer(6)]],
                  const device float *gs [[buffer(7)]], const device uchar *bsh [[buffer(8)]],
                  device uchar *brk [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_brk(P,int(g.x),int(g.y),eta,el,dep,eo,lo,fl,gs,bsh,brk);
}

kernel void k_sfx_brkend(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *eo [[buffer(4)]],
                  const device float *lo [[buffer(5)]], device uchar *brk [[buffer(6)]],
                  device uchar *bpr [[buffer(7)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_brkend(P,int(g.x),int(g.y),eta,el,dep,eo,lo,brk,bpr);
}

kernel void k_sis_wd_back(constant sfl_par &P [[buffer(0)]],
                  device float *pw [[buffer(1)]], const device float *pw0 [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_wd_back(P,int(g.x),int(g.y),pw,pw0);
}

kernel void k_nhs_coarse(constant sfl_par &P [[buffer(0)]],
                  device float *x0 [[buffer(1)]], device float *b0 [[buffer(2)]],
                  const device float *mp0 [[buffer(3)]], const device float *m0 [[buffer(4)]],
                  device float *x1 [[buffer(5)]], device float *b1 [[buffer(6)]],
                  const device float *mp1 [[buffer(7)]], const device float *m1 [[buffer(8)]],
                  device float *x2 [[buffer(9)]], device float *b2 [[buffer(10)]],
                  const device float *mp2 [[buffer(11)]], const device float *m2 [[buffer(12)]],
                  device float *x3 [[buffer(13)]], device float *b3 [[buffer(14)]],
                  const device float *mp3 [[buffer(15)]], const device float *m3 [[buffer(16)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_coarse(P,int(g.x),int(g.y),x0,b0,mp0,m0,x1,b1,mp1,m1,x2,b2,mp2,m2,x3,b3,mp3,m3);
}

kernel void k_sfl_outrestore(constant sfl_par &P [[buffer(0)]],
                  const device float *ol [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], const device float *olv [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_outrestore(P,int(g.x),int(g.y),ol,eta,el,olv);
}

kernel void k_sfl_relax_eta(constant sfl_par &P [[buffer(0)]],
                  const device float *nb [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_relax_eta(P,int(g.x),int(g.y),nb,eta,el,wet);
}

kernel void k_sfl_relax_mom(constant sfl_par &P [[buffer(0)]],
                  const device float *nb [[buffer(1)]], device float *uh [[buffer(2)]],
                  device float *vh [[buffer(3)]], device float *U [[buffer(4)]],
                  device float *V [[buffer(5)]], const device float *eta [[buffer(6)]],
                  const device float *el [[buffer(7)]], const device float *dep [[buffer(8)]],
                  const device uchar *wet [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_relax_mom(P,int(g.x),int(g.y),nb,uh,vh,U,V,eta,el,dep,wet);
}

kernel void k_sfx_begin(constant sfl_par &P [[buffer(0)]],
                  const device float *eta0 [[buffer(1)]], const device float *el0 [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *uh0 [[buffer(4)]],
                  const device float *vh0 [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  device float *un [[buffer(9)]], device float *vn [[buffer(10)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_begin(P,int(g.x),int(g.y),eta0,el0,dep,uh0,vh0,U,V,fl,un,vn);
}

kernel void k_sfx_wxface(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *U [[buffer(3)]], const device float *WH [[buffer(4)]],
                  const device float *dep [[buffer(5)]], const device uchar *wet [[buffer(6)]],
                  const device float *cx [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  device float *FW [[buffer(9)]], const device float *sp [[buffer(10)]],
                  const device float *V [[buffer(11)]], const device float *met [[buffer(12)]], const device float *lid [[buffer(13)]],
                  const device uchar *mld [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wxface(P,int(g.x),int(g.y),eta,el,U,WH,dep,wet,cx,fl,FW,sp,V,met,lid,mld);
}

kernel void k_sfx_wyface(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *V [[buffer(3)]], const device float *WH [[buffer(4)]],
                  const device float *dep [[buffer(5)]], const device uchar *wet [[buffer(6)]],
                  const device float *cy [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  device float *FW [[buffer(9)]], const device float *sp [[buffer(10)]],
                  const device float *U [[buffer(11)]], const device float *met [[buffer(12)]], const device float *lid [[buffer(13)]],
                  const device uchar *mld [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wyface(P,int(g.x),int(g.y),eta,el,V,WH,dep,wet,cy,fl,FW,sp,U,met,lid,mld);
}

kernel void k_sfx_act(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *gs [[buffer(6)]],
                  const device float *dpx [[buffer(7)]], const device float *dpy [[buffer(8)]],
                  const device float *rdx [[buffer(9)]], const device float *rdy [[buffer(10)]],
                  device uchar *act [[buffer(11)]], const device uchar *brk [[buffer(12)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_act(P,int(g.x),int(g.y),eta,el,dep,wet,fl,gs,dpx,dpy,rdx,rdy,act,brk);
}

kernel void k_sfx_grad(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device uchar *wet [[buffer(3)]], const device uchar *fl [[buffer(4)]],
                  const device float *dpx [[buffer(5)]], const device float *dpy [[buffer(6)]],
                  device float *gx [[buffer(7)]], device float *gy [[buffer(8)]],
                  const device float *sp [[buffer(9)]], const device float *cg [[buffer(10)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_grad(P,int(g.x),int(g.y),eta,el,wet,fl,dpx,dpy,gx,gy,sp,cg);
}

kernel void k_sfx_hx(constant sfl_par &P [[buffer(0)]],
                  device float *f [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_hx(P,int(g.x),int(g.y),f);
}

kernel void k_sfx_hy(constant sfl_par &P [[buffer(0)]],
                  device float *f [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_hy(P,int(g.x),int(g.y),f);
}

kernel void k_sfx_sneu(constant sfl_par &P [[buffer(0)]],
                  const device float *gx [[buffer(1)]], device float *f [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_sneu(P,int(g.x),int(g.y),gx,f);
}

kernel void k_sfx_sneu1(constant sfl_par &P [[buffer(0)]],
                  const device float *gl [[buffer(1)]], device float *f [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_sneu1(P,int(g.x),int(g.y),gl,f);
}

kernel void k_sfx_ld(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device uchar *act [[buffer(6)]],
                  const device uchar *xw [[buffer(7)]], const device float *gx [[buffer(8)]],
                  const device float *gy [[buffer(9)]], const device float *dpx [[buffer(10)]],
                  const device float *dpy [[buffer(11)]], device float *ld [[buffer(12)]],
                  const device float *cg [[buffer(13)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_ld(P,int(g.x),int(g.y),eta,el,dep,wet,fl,act,xw,gx,gy,dpx,dpy,ld,cg);
}

kernel void k_sfx_disp(constant sfl_par &P [[buffer(0)]],
                  const device float *ld [[buffer(1)]], const device uchar *wet [[buffer(2)]],
                  const device uchar *fl [[buffer(3)]], const device uchar *act [[buffer(4)]],
                  const device float *dpx [[buffer(5)]], const device float *dpy [[buffer(6)]],
                  device float *fdx [[buffer(7)]], device float *fdy [[buffer(8)]],
                  const device float *cg [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_disp(P,int(g.x),int(g.y),ld,wet,fl,act,dpx,dpy,fdx,fdy,cg);
}

kernel void k_sfx_wmom(constant sfl_par &P [[buffer(0)]],
                  const device float *etao [[buffer(1)]], const device float *elo [[buffer(2)]],
                  device float *wh0 [[buffer(3)]], const device float *whs [[buffer(4)]],
                  device float *who [[buffer(5)]], device float *W [[buffer(6)]],
                  const device float *dep [[buffer(7)]], const device uchar *wet [[buffer(8)]],
                  const device uchar *wetn [[buffer(9)]], const device float *FWx [[buffer(10)]],
                  const device float *FWy [[buffer(11)]], const device float *rdx [[buffer(12)]],
                  const device float *rdy [[buffer(13)]], const device uchar *fl [[buffer(14)]],
                  const device float *whd [[buffer(15)]], const device float *met [[buffer(16)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wmom(P,int(g.x),int(g.y),etao,elo,wh0,whs,who,W,dep,wet,wetn,FWx,FWy,rdx,rdy,fl,whd,met);
}

kernel void k_sfx_wghost(constant sfl_par &P [[buffer(0)]],
                  const device float *gx [[buffer(1)]], device float *W [[buffer(2)]],
                  device float *WH [[buffer(3)]], const device float *eta [[buffer(4)]],
                  const device float *el [[buffer(5)]], const device float *dep [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wghost(P,int(g.x),int(g.y),gx,W,WH,eta,el,dep);
}

kernel void k_sfx_wghost1(constant sfl_par &P [[buffer(0)]],
                  const device float *gl [[buffer(1)]], device float *W [[buffer(2)]],
                  device float *WH [[buffer(3)]], const device float *eta [[buffer(4)]],
                  const device float *el [[buffer(5)]], const device float *dep [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_wghost1(P,int(g.x),int(g.y),gl,W,WH,eta,el,dep);
}

kernel void k_sfx_whx(constant sfl_par &P [[buffer(0)]],
                  device float *W [[buffer(1)]], device float *WH [[buffer(2)]],
                  const device float *eta [[buffer(3)]], const device float *el [[buffer(4)]],
                  const device float *dep [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_whx(P,int(g.x),int(g.y),W,WH,eta,el,dep);
}

kernel void k_sfx_why(constant sfl_par &P [[buffer(0)]],
                  device float *W [[buffer(1)]], device float *WH [[buffer(2)]],
                  const device float *eta [[buffer(3)]], const device float *el [[buffer(4)]],
                  const device float *dep [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_why(P,int(g.x),int(g.y),W,WH,eta,el,dep);
}

kernel void k_sfx_quad(constant sfl_par &P [[buffer(0)]],
                  const device uchar *act [[buffer(1)]], const device float *uh [[buffer(2)]],
                  const device float *vh [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device float *eta [[buffer(6)]],
                  const device float *el [[buffer(7)]], const device float *dep [[buffer(8)]],
                  const device uchar *wet [[buffer(9)]], const device uchar *fl [[buffer(10)]],
                  const device float *pn [[buffer(11)]], const device float *dpx [[buffer(12)]],
                  const device float *dpy [[buffer(13)]], device float *ue [[buffer(14)]],
                  device float *ve [[buffer(15)]], const device float *cg [[buffer(16)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_quad(P,int(g.x),int(g.y),act,uh,vh,U,V,eta,el,dep,wet,fl,pn,dpx,dpy,ue,ve,cg);
}

kernel void k_sfx_phi(constant sfl_par &P [[buffer(0)]],
                  const device uchar *act [[buffer(1)]], const device float *ue [[buffer(2)]],
                  const device float *ve [[buffer(3)]], const device float *un [[buffer(4)]],
                  const device float *vn [[buffer(5)]], const device float *dep [[buffer(6)]],
                  const device uchar *wet [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  const device float *dpx [[buffer(9)]], const device float *dpy [[buffer(10)]],
                  const device float *rdx [[buffer(11)]], const device float *rdy [[buffer(12)]],
                  device float *phi [[buffer(13)]], const device float *cg [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_phi(P,int(g.x),int(g.y),act,ue,ve,un,vn,dep,wet,fl,dpx,dpy,rdx,rdy,phi,cg);
}

kernel void k_sfx_rows(constant sfl_par &P [[buffer(0)]],
                  const device uchar *act [[buffer(1)]], const device float *U [[buffer(2)]],
                  const device float *V [[buffer(3)]], const device float *W [[buffer(4)]],
                  const device float *eta [[buffer(5)]], const device float *el [[buffer(6)]],
                  const device float *dep [[buffer(7)]], const device uchar *wet [[buffer(8)]],
                  const device uchar *fl [[buffer(9)]], const device uchar *xw [[buffer(10)]],
                  const device float *phi [[buffer(11)]], const device float *dpx [[buffer(12)]],
                  const device float *dpy [[buffer(13)]], const device float *rdx [[buffer(14)]],
                  const device float *rdy [[buffer(15)]], device float *ax [[buffer(16)]],
                  device float *ay [[buffer(17)]], device float *rr [[buffer(18)]],
                  device float *rb [[buffer(19)]], const device float *pn [[buffer(20)]],
                  const device float *met [[buffer(21)]], const device float *cg [[buffer(22)]],
                  const device float *kv [[buffer(23)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_rows(P,int(g.x),int(g.y),act,U,V,W,eta,el,dep,wet,fl,xw,phi,dpx,dpy,rdx,rdy,ax,ay,rr,rb,pn,met,cg,kv);
}

kernel void k_sfx_res(constant sfl_par &P [[buffer(0)]],
                  const device float *pn [[buffer(1)]], const device float *rb [[buffer(2)]],
                  const device float *ax [[buffer(3)]], const device float *ay [[buffer(4)]],
                  const device float *dg [[buffer(5)]], device float *r [[buffer(6)]],
                  device float *d [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_res(P,int(g.x),int(g.y),pn,rb,ax,ay,dg,r,d,fl);
}

kernel void k_sfx_pupd(constant sfl_par &P [[buffer(0)]],
                  const device float *d [[buffer(1)]], const device uchar *act [[buffer(2)]],
                  const device uchar *fl [[buffer(3)]], const device float *nb [[buffer(4)]],
                  device float *pn [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_pupd(P,int(g.x),int(g.y),d,act,fl,nb,pn);
}

kernel void k_sfx_corr(constant sfl_par &P [[buffer(0)]],
                  const device uchar *act [[buffer(1)]], const device float *pn [[buffer(2)]],
                  const device float *phi [[buffer(3)]], const device float *eta [[buffer(4)]],
                  const device float *el [[buffer(5)]], const device float *dep [[buffer(6)]],
                  const device uchar *wet [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  const device float *dpx [[buffer(9)]], const device float *dpy [[buffer(10)]],
                  device float *uh [[buffer(11)]], device float *vh [[buffer(12)]],
                  device float *wh [[buffer(13)]], const device float *cg [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_corr(P,int(g.x),int(g.y),act,pn,phi,eta,el,dep,wet,fl,dpx,dpy,uh,vh,wh,cg);
}

kernel void k_sfx_vel(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *nb [[buffer(6)]],
                  device float *uh [[buffer(7)]], device float *vh [[buffer(8)]],
                  device float *wh [[buffer(9)]], device float *U [[buffer(10)]],
                  device float *V [[buffer(11)]], device float *W [[buffer(12)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_vel(P,int(g.x),int(g.y),eta,el,dep,wet,fl,nb,uh,vh,wh,U,V,W);
}

kernel void k_sfx_dryw(constant sfl_par &P [[buffer(0)]],
                  device float *wh [[buffer(1)]], device float *W [[buffer(2)]],
                  const device uchar *wet [[buffer(3)]], const device uchar *fl [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_dryw(P,int(g.x),int(g.y),wh,W,wet,fl);
}

kernel void k_sfx_dtd(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *rdx [[buffer(5)]], const device float *rdy [[buffer(6)]],
                  device float *red [[buffer(7)]], const device float *met [[buffer(8)]], const device float *lid [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_dtd(P,int(g.x),int(g.y),eta,el,dep,wet,rdx,rdy,red,met,lid);
}

kernel void k_sfx_prelax(constant sfl_par &P [[buffer(0)]],
                  const device uchar *fl [[buffer(1)]], const device float *nb [[buffer(2)]],
                  device float *pn [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_prelax(P,int(g.x),int(g.y),fl,nb,pn);
}

kernel void k_sfx_dadd(constant sfl_par &P [[buffer(0)]],
                  const device float *uhd [[buffer(1)]], const device float *vhd [[buffer(2)]],
                  const device float *uhs [[buffer(3)]], const device float *vhs [[buffer(4)]],
                  device float *fdx [[buffer(5)]], device float *fdy [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_dadd(P,int(g.x),int(g.y),uhd,vhd,uhs,vhs,fdx,fdy);
}

kernel void k_sfx_cgini(constant sfl_par &P [[buffer(0)]],
                  device float *sc [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_cgini(P,int(g.x),int(g.y),sc);
}

kernel void k_sfx_cgsave(constant sfl_par &P [[buffer(0)]],
                  device float *sc [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_cgsave(P,int(g.x),int(g.y),sc);
}

kernel void k_nhs_gini(constant sfl_par &P [[buffer(0)]],
                  device float *sc [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_gini(P,int(g.x),int(g.y),sc);
}

kernel void k_nhs_givens(constant sfl_par &P [[buffer(0)]],
                  device float *sc [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_givens(P,int(g.x),int(g.y),sc);
}

kernel void k_nhs_ysolve(constant sfl_par &P [[buffer(0)]],
                  device float *sc [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_ysolve(P,int(g.x),int(g.y),sc);
}

kernel void k_nhs_adds(constant sfl_par &P [[buffer(0)]],
                  const device float *sc [[buffer(1)]], const device float *ze [[buffer(2)]],
                  const device float *zp [[buffer(3)]], device float *xe [[buffer(4)]],
                  device float *xp [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_adds(P,int(g.x),int(g.y),sc,ze,zp,xe,xp);
}

kernel void k_sfx_copy(constant sfl_par &P [[buffer(0)]],
                  const device float *a [[buffer(1)]], device float *b [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_copy(P,int(g.x),int(g.y),a,b);
}

kernel void k_sfx_copyb(constant sfl_par &P [[buffer(0)]],
                  const device uchar *a [[buffer(1)]], device uchar *b [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfx_copyb(P,int(g.x),int(g.y),a,b);
}

kernel void k_sfl_gen_eta(constant sfl_par &P [[buffer(0)]],
                  const device float *gen [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_gen_eta(P,int(g.x),int(g.y),gen,eta,el);
}
kernel void k_sfl_gen_mom(constant sfl_par &P [[buffer(0)]],
                  const device float *gen [[buffer(1)]], device float *uh [[buffer(2)]],
                  device float *vh [[buffer(3)]], device float *wh [[buffer(4)]],
                  device float *U [[buffer(5)]], device float *V [[buffer(6)]],
                  device float *W [[buffer(7)]], const device float *eta [[buffer(8)]],
                  const device float *el [[buffer(9)]], const device float *dep [[buffer(10)]],
                  const device uchar *wet [[buffer(11)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_gen_mom(P,int(g.x),int(g.y),gen,uh,vh,wh,U,V,W,eta,el,dep,wet);
}
kernel void k_sis_gen_eta(constant sfl_par &P [[buffer(0)]],
                  const device float *gen [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], device float *deta [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_gen_eta(P,int(g.x),int(g.y),gen,eta,el,deta);
}
kernel void k_sis_gen_mom(constant sfl_par &P [[buffer(0)]],
                  const device float *gen [[buffer(1)]], device float *uh [[buffer(2)]],
                  device float *vh [[buffer(3)]], device float *U [[buffer(4)]],
                  device float *V [[buffer(5)]], device float *duh [[buffer(6)]],
                  device float *dvh [[buffer(7)]], device float *wh [[buffer(8)]],
                  const device float *eta [[buffer(9)]], const device float *el [[buffer(10)]],
                  const device float *dep [[buffer(11)]], const device uchar *wet [[buffer(12)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_gen_mom(P,int(g.x),int(g.y),gen,uh,vh,U,V,duh,dvh,wh,eta,el,dep,wet);
}

kernel void k_sil_xr(constant sfl_par &P [[buffer(0)]],
                  device float *sc [[buffer(1)]], const device float *p [[buffer(2)]],
                  const device float *ap [[buffer(3)]], device float *x [[buffer(4)]],
                  device float *r [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_xr(P,int(g.x),int(g.y),sc,p,ap,x,r);
}

kernel void k_sil_pupd(constant sfl_par &P [[buffer(0)]],
                  const device float *sc [[buffer(1)]], const device float *z [[buffer(2)]],
                  device float *p [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sil_pupd(P,int(g.x),int(g.y),sc,z,p);
}

kernel void k_sis_accel(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *bca [[buffer(5)]], const device float *uh [[buffer(6)]],
                  const device float *vh [[buffer(7)]], const device float *alc [[buffer(8)]],
                  device float *acu [[buffer(9)]], device float *acv [[buffer(10)]],
                  const device float *dpx [[buffer(11)]], const device float *dpy [[buffer(12)]],
                  const device float *edx [[buffer(13)]], const device float *edy [[buffer(14)]],
                  const device float *dnx [[buffer(15)]], const device float *dny [[buffer(16)]],
                  const device uchar *dwc [[buffer(17)]], const device uchar *fl [[buffer(18)]],
                  const device float *sps [[buffer(19)]], const device float *cg [[buffer(20)]],
                  const device uchar *sts [[buffer(21)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_accel(P,int(g.x),int(g.y),eta,el,dep,wet,bca,uh,vh,alc,acu,acv,dpx,dpy,edx,edy,dnx,dny,dwc,fl,sps,cg,sts);
}

kernel void k_sis_stage_vel(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *uhs [[buffer(5)]], const device float *vhs [[buffer(6)]],
                  const device float *acu [[buffer(7)]], const device float *acv [[buffer(8)]],
                  const device float *wlh [[buffer(9)]], const device float *wlq [[buffer(10)]],
                  const device float *fwc [[buffer(11)]], const device float *qxn [[buffer(12)]],
                  const device float *qyn [[buffer(13)]], device float *U [[buffer(14)]],
                  device float *V [[buffer(15)]], const device float *rdx [[buffer(16)]],
                  const device float *rdy [[buffer(17)]], const device float *met [[buffer(18)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_stage_vel(P,int(g.x),int(g.y),eta,el,dep,wet,uhs,vhs,acu,acv,wlh,wlq,fwc,qxn,qyn,U,V,rdx,rdy,met);
}

kernel void k_sis_xflux_rk(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *U [[buffer(3)]], const device float *V [[buffer(4)]],
                  const device float *uhs [[buffer(5)]], const device float *uh0 [[buffer(6)]],
                  const device float *fwc [[buffer(7)]], const device float *alx [[buffer(8)]],
                  const device float *hx [[buffer(9)]], const device float *qxo [[buffer(10)]],
                  const device float *qxn [[buffer(11)]], device float *fxu [[buffer(12)]],
                  device float *fxv [[buffer(13)]], const device float *cx [[buffer(14)]],
                  const device float *dpx [[buffer(15)]], const device float *edx [[buffer(16)]],
                  const device float *vhs [[buffer(17)]], const device float *vh0 [[buffer(18)]],
                  const device float *met [[buffer(19)]], const device float *cg [[buffer(20)]],
                  const device float *ed [[buffer(21)]], const device float *dep [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xflux_rk(P,int(g.x),int(g.y),eta,el,U,V,uhs,uh0,fwc,alx,hx,qxo,qxn,fxu,fxv,cx,dpx,edx,vhs,vh0,met,cg,ed,dep);
}

kernel void k_sis_yflux_rk(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *U [[buffer(3)]], const device float *V [[buffer(4)]],
                  const device float *vhs [[buffer(5)]], const device float *vh0 [[buffer(6)]],
                  const device float *fwc [[buffer(7)]], const device float *aly [[buffer(8)]],
                  const device float *hy [[buffer(9)]], const device float *qyo [[buffer(10)]],
                  const device float *qyn [[buffer(11)]], device float *fyu [[buffer(12)]],
                  device float *fyv [[buffer(13)]], const device float *cy [[buffer(14)]],
                  const device float *dpy [[buffer(15)]], const device float *edy [[buffer(16)]],
                  const device float *uhs [[buffer(17)]], const device float *uh0 [[buffer(18)]],
                  const device float *met [[buffer(19)]], const device float *cg [[buffer(20)]],
                  const device float *ed [[buffer(21)]], const device float *dep [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_yflux_rk(P,int(g.x),int(g.y),eta,el,U,V,vhs,vh0,fwc,aly,hy,qyo,qyn,fyu,fyv,cy,dpy,edy,uhs,uh0,met,cg,ed,dep);
}

kernel void k_sis_wd_rows(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *r1 [[buffer(4)]],
                  const device float *rr1 [[buffer(5)]], const device float *bd [[buffer(6)]],
                  device float *pw [[buffer(7)]], const device float *d [[buffer(8)]],
                  const device float *ax [[buffer(9)]], const device float *ay [[buffer(10)]],
                  device float *r [[buffer(11)]], device float *rr [[buffer(12)]],
                  const device float *rdx [[buffer(13)]], const device float *rdy [[buffer(14)]],
                  const device float *met [[buffer(15)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_wd_rows(P,int(g.x),int(g.y),eta,el,dep,r1,rr1,bd,pw,d,ax,ay,r,rr,rdx,rdy,met);
}

kernel void k_sis_wd_update(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *d [[buffer(4)]],
                  const device float *ax [[buffer(5)]], const device float *ay [[buffer(6)]],
                  const device float *bd [[buffer(7)]], device float *pw [[buffer(8)]],
                  device float *pw0 [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_wd_update(P,int(g.x),int(g.y),eta,el,dep,d,ax,ay,bd,pw,pw0);
}

kernel void k_sis_wd_seed(constant sfl_par &P [[buffer(0)]],
                  const device float *ax [[buffer(1)]], const device float *ay [[buffer(2)]],
                  const device float *bd [[buffer(3)]], const device float *pw [[buffer(4)]],
                  device float *rch [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_wd_seed(P,int(g.x),int(g.y),ax,ay,bd,pw,rch);
}

kernel void k_sis_wd_reach(constant sfl_par &P [[buffer(0)]],
                  const device float *ax [[buffer(1)]], const device float *ay [[buffer(2)]],
                  device float *rch [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_wd_reach(P,int(g.x),int(g.y),ax,ay,rch);
}

kernel void k_sis_wd_count(constant sfl_par &P [[buffer(0)]],
                  const device float *pw [[buffer(1)]], const device float *pw0 [[buffer(2)]],
                  const device float *rch [[buffer(3)]], device float *part [[buffer(4)]],
                  device float *part2 [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_wd_count(P,int(g.x),int(g.y),pw,pw0,rch,part,part2);
}

kernel void k_nhs_pre(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *wh [[buffer(5)]], device float *awo [[buffer(6)]],
                  device float *whp [[buffer(7)]], const device float *qx [[buffer(8)]],
                  const device float *qy [[buffer(9)]], const device float *uh [[buffer(10)]],
                  const device float *vh [[buffer(11)]], device float *nu [[buffer(12)]],
                  device float *nv [[buffer(13)]], device float *um1 [[buffer(14)]],
                  device float *vm1 [[buffer(15)]], device float *act [[buffer(16)]],
                  const device float *rdx [[buffer(17)]], const device float *rdy [[buffer(18)]],
                  device float *pw [[buffer(19)]], const device uchar *dwc [[buffer(20)]],
                  const device uchar *fl [[buffer(21)]], const device float *met [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pre(P,int(g.x),int(g.y),eta,el,dep,wet,wh,awo,whp,qx,qy,uh,vh,nu,nv,um1,vm1,act,rdx,rdy,pw,dwc,fl,met);
}

kernel void k_nhs_phi(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device float *nu [[buffer(6)]],
                  const device float *nv [[buffer(7)]], device float *um1 [[buffer(8)]],
                  device float *vm1 [[buffer(9)]], const device float *act [[buffer(10)]],
                  const device float *wlh [[buffer(11)]], const device float *wlq [[buffer(12)]],
                  const device float *whp [[buffer(13)]], device float *phi [[buffer(14)]],
                  device float *lc0 [[buffer(15)]], device float *cc [[buffer(16)]],
                  device float *cst [[buffer(17)]], const device float *rdx [[buffer(18)]],
                  const device float *rdy [[buffer(19)]], const device float *dpx [[buffer(20)]],
                  const device float *dpy [[buffer(21)]], const device uchar *wet [[buffer(22)]],
                  const device uchar *fl [[buffer(23)]], const device float *met [[buffer(24)]],
                  const device float *cg [[buffer(25)]], const device float *sps [[buffer(26)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_phi(P,int(g.x),int(g.y),eta,el,dep,U,V,nu,nv,um1,vm1,act,wlh,wlq,whp,phi,lc0,cc,cst,rdx,rdy,dpx,dpy,wet,fl,met,cg,sps);
}

kernel void k_nhs_xcoef(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *hx [[buffer(4)]],
                  const device float *alx [[buffer(5)]], const device float *ax [[buffer(6)]],
                  const device float *qxe [[buffer(7)]], const device float *wlh [[buffer(8)]],
                  const device float *wlq [[buffer(9)]], const device float *phi [[buffer(10)]],
                  const device float *lc0 [[buffer(11)]], const device float *act [[buffer(12)]],
                  device float *cx [[buffer(13)]], device float *k1 [[buffer(14)]],
                  device float *k2 [[buffer(15)]], const device float *dpx [[buffer(16)]],
                  const device float *ed [[buffer(17)]], const device uchar *hoc [[buffer(18)]],
                  const device float *p [[buffer(19)]], const device float *po [[buffer(20)]],
                  const device float *met [[buffer(21)]], const device float *cg [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_xcoef(P,int(g.x),int(g.y),eta,el,dep,hx,alx,ax,qxe,wlh,wlq,phi,lc0,act,cx,k1,k2,dpx,ed,hoc,p,po,met,cg);
}

kernel void k_nhs_ycoef(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *hy [[buffer(4)]],
                  const device float *aly [[buffer(5)]], const device float *ay [[buffer(6)]],
                  const device float *qye [[buffer(7)]], const device float *wlh [[buffer(8)]],
                  const device float *wlq [[buffer(9)]], const device float *phi [[buffer(10)]],
                  const device float *lc0 [[buffer(11)]], const device float *act [[buffer(12)]],
                  device float *cy [[buffer(13)]], device float *k1 [[buffer(14)]],
                  device float *k2 [[buffer(15)]], const device float *dpy [[buffer(16)]],
                  const device float *ed [[buffer(17)]], const device uchar *hoc [[buffer(18)]],
                  const device float *p [[buffer(19)]], const device float *po [[buffer(20)]],
                  const device float *met [[buffer(21)]], const device float *cg [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_ycoef(P,int(g.x),int(g.y),eta,el,dep,hy,aly,ay,qye,wlh,wlq,phi,lc0,act,cy,k1,k2,dpy,ed,hoc,p,po,met,cg);
}

kernel void k_nhs_mat(constant sfl_par &P [[buffer(0)]],
                  const device float *cc [[buffer(1)]], const device float *cx [[buffer(2)]],
                  const device float *cy [[buffer(3)]], const device float *pw [[buffer(4)]],
                  device float *m5 [[buffer(5)]], device float *m2 [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_mat(P,int(g.x),int(g.y),cc,cx,cy,pw,m5,m2);
}

kernel void k_nhs_rhs(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *pw [[buffer(4)]],
                  const device float *r1 [[buffer(5)]], const device float *k1x [[buffer(6)]],
                  const device float *k1y [[buffer(7)]], const device float *k2x [[buffer(8)]],
                  const device float *k2y [[buffer(9)]], const device float *cc [[buffer(10)]],
                  const device float *cst [[buffer(11)]], const device float *dl [[buffer(12)]],
                  device float *be [[buffer(13)]], device float *bp [[buffer(14)]],
                  device float *d [[buffer(15)]], device float *p [[buffer(16)]],
                  device float *po [[buffer(17)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_rhs(P,int(g.x),int(g.y),eta,el,dep,pw,r1,k1x,k1y,k2x,k2y,cc,cst,dl,be,bp,d,p,po);
}

kernel void k_nhs_lap(constant sfl_par &P [[buffer(0)]],
                  const device float *e [[buffer(1)]], const device float *cc [[buffer(2)]],
                  device float *lp [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_lap(P,int(g.x),int(g.y),e,cc,lp);
}

kernel void k_nhs_xface(constant sfl_par &P [[buffer(0)]],
                  const device float *e [[buffer(1)]], const device float *p [[buffer(2)]],
                  const device float *lp [[buffer(3)]], const device float *cx [[buffer(4)]],
                  device float *fx [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_xface(P,int(g.x),int(g.y),e,p,lp,cx,fx);
}

kernel void k_nhs_yface(constant sfl_par &P [[buffer(0)]],
                  const device float *e [[buffer(1)]], const device float *p [[buffer(2)]],
                  const device float *lp [[buffer(3)]], const device float *cy [[buffer(4)]],
                  device float *fy [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_yface(P,int(g.x),int(g.y),e,p,lp,cy,fy);
}

kernel void k_nhs_rows(constant sfl_par &P [[buffer(0)]],
                  const device float *e [[buffer(1)]], const device float *p [[buffer(2)]],
                  const device float *fx [[buffer(3)]], const device float *fy [[buffer(4)]],
                  const device float *cc [[buffer(5)]], const device float *pw [[buffer(6)]],
                  device float *ye [[buffer(7)]], device float *yp [[buffer(8)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_rows(P,int(g.x),int(g.y),e,p,fx,fy,cc,pw,ye,yp);
}

kernel void k_nhs_res(constant sfl_par &P [[buffer(0)]],
                  const device float *be [[buffer(1)]], const device float *bp [[buffer(2)]],
                  const device float *ye [[buffer(3)]], const device float *yp [[buffer(4)]],
                  device float *ve [[buffer(5)]], device float *vp [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_res(P,int(g.x),int(g.y),be,bp,ye,yp,ve,vp);
}

kernel void k_nhs_pre_b(constant sfl_par &P [[buffer(0)]],
                  const device float *ve [[buffer(1)]], const device float *vp [[buffer(2)]],
                  const device float *cc [[buffer(3)]], device float *ce [[buffer(4)]],
                  device float *cp [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pre_b(P,int(g.x),int(g.y),ve,vp,cc,ce,cp);
}

kernel void k_nhs_pre_r(constant sfl_par &P [[buffer(0)]],
                  const device float *ve [[buffer(1)]], const device float *ce [[buffer(2)]],
                  const device float *fx [[buffer(3)]], const device float *fy [[buffer(4)]],
                  const device float *cc [[buffer(5)]], device float *r [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pre_r(P,int(g.x),int(g.y),ve,ce,fx,fy,cc,r);
}

kernel void k_nhs_smooth(constant sfl_par &P [[buffer(0)]],
                  device float *x [[buffer(1)]], const device float *b [[buffer(2)]],
                  const device float *m [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_smooth(P,int(g.x),int(g.y),x,b,m);
}

kernel void k_nhs_coarsen(constant sfl_par &P [[buffer(0)]],
                  const device float *mf [[buffer(1)]], device float *mc [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_coarsen(P,int(g.x),int(g.y),mf,mc);
}

kernel void k_nhs_resrest(constant sfl_par &P [[buffer(0)]],
                  const device float *x [[buffer(1)]], const device float *b [[buffer(2)]],
                  const device float *m [[buffer(3)]], device float *bc [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_resrest(P,int(g.x),int(g.y),x,b,m,bc);
}

kernel void k_nhs_prolong(constant sfl_par &P [[buffer(0)]],
                  const device float *xc [[buffer(1)]], device float *x [[buffer(2)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_prolong(P,int(g.x),int(g.y),xc,x);
}

kernel void k_nhs_pre_z(constant sfl_par &P [[buffer(0)]],
                  const device float *ce [[buffer(1)]], const device float *cp [[buffer(2)]],
                  const device float *z [[buffer(3)]], const device float *cc [[buffer(4)]],
                  device float *ze [[buffer(5)]], device float *zp [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_pre_z(P,int(g.x),int(g.y),ce,cp,z,cc,ze,zp);
}

kernel void k_nhs_dot(constant sfl_par &P [[buffer(0)]],
                  const device float *ae [[buffer(1)]], const device float *ap [[buffer(2)]],
                  const device float *be [[buffer(3)]], const device float *bp [[buffer(4)]],
                  device float *part [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_dot(P,int(g.x),int(g.y),ae,ap,be,bp,part);
}

kernel void k_nhs_axpy(constant sfl_par &P [[buffer(0)]],
                  const device float *sc [[buffer(1)]], const device float *we [[buffer(2)]],
                  const device float *wp [[buffer(3)]], device float *ve [[buffer(4)]],
                  device float *vp [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_axpy(P,int(g.x),int(g.y),sc,we,wp,ve,vp);
}

kernel void k_nhs_scale(constant sfl_par &P [[buffer(0)]],
                  const device float *sc [[buffer(1)]], device float *ve [[buffer(2)]],
                  device float *vp [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_scale(P,int(g.x),int(g.y),sc,ve,vp);
}

kernel void k_nhs_add(constant sfl_par &P [[buffer(0)]],
                  const device float *ze [[buffer(1)]], const device float *zp [[buffer(2)]],
                  device float *xe [[buffer(3)]], device float *xp [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_add(P,int(g.x),int(g.y),ze,zp,xe,xp);
}

kernel void k_nhs_xqn(constant sfl_par &P [[buffer(0)]],
                  const device float *p [[buffer(1)]], const device float *lp [[buffer(2)]],
                  const device float *cx [[buffer(3)]], const device float *k1 [[buffer(4)]],
                  device float *qn [[buffer(5)]], const device float *met [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_xqn(P,int(g.x),int(g.y),p,lp,cx,k1,qn,met);
}

kernel void k_nhs_yqn(constant sfl_par &P [[buffer(0)]],
                  const device float *p [[buffer(1)]], const device float *lp [[buffer(2)]],
                  const device float *cy [[buffer(3)]], const device float *k1 [[buffer(4)]],
                  device float *qn [[buffer(5)]], const device float *met [[buffer(6)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_yqn(P,int(g.x),int(g.y),p,lp,cy,k1,qn,met);
}

kernel void k_nhs_fin(constant sfl_par &P [[buffer(0)]],
                  const device uchar *wetn [[buffer(1)]], const device float *whp [[buffer(2)]],
                  const device float *cc [[buffer(3)]], device float *p [[buffer(4)]],
                  const device float *wlq [[buffer(5)]], const device float *phi [[buffer(6)]],
                  device float *wh [[buffer(7)]], const device float *etan [[buffer(8)]],
                  const device float *eln [[buffer(9)]], const device float *dep [[buffer(10)]],
                  const device uchar *fl [[buffer(11)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_fin(P,int(g.x),int(g.y),wetn,whp,cc,p,wlq,phi,wh,etan,eln,dep,fl);
}

kernel void k_sis_jump(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *fl [[buffer(4)]],
                  const device float *uh [[buffer(5)]], const device float *vh [[buffer(6)]],
                  const device float *U [[buffer(7)]], const device float *V [[buffer(8)]],
                  const device float *hx [[buffer(9)]], const device float *hy [[buffer(10)]],
                  device float *fxu [[buffer(11)]], device float *fxv [[buffer(12)]],
                  device float *fyu [[buffer(13)]], device float *fyv [[buffer(14)]],
                  const device float *dpx [[buffer(15)]], const device float *dpy [[buffer(16)]],
                  const device float *met [[buffer(17)]], const device float *cg [[buffer(18)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_jump(P,int(g.x),int(g.y),eta,el,dep,fl,uh,vh,U,V,hx,hy,fxu,fxv,fyu,fyv,dpx,dpy,met,cg);
}

kernel void k_sis_cliff(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *rdx [[buffer(5)]], const device float *rdy [[buffer(6)]],
                  device uchar *dwc [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_cliff(P,int(g.x),int(g.y),eta,el,dep,wet,rdx,rdy,dwc,fl);
}

kernel void k_sis_solid_ghost(constant sfl_par &P [[buffer(0)]],
                  const device float *gl [[buffer(1)]], device float *U [[buffer(2)]],
                  device float *V [[buffer(3)]], const device float *gn [[buffer(4)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_solid_ghost(P,int(g.x),int(g.y),gl,U,V,gn);
}

kernel void k_sis_relax(constant sfl_par &P [[buffer(0)]],
                  const device float *nb [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], const device float *dep [[buffer(4)]],
                  const device uchar *wet [[buffer(5)]], device float *uh [[buffer(6)]],
                  device float *vh [[buffer(7)]], device float *U [[buffer(8)]],
                  device float *V [[buffer(9)]], device float *duh [[buffer(10)]],
                  device float *dvh [[buffer(11)]], const device uchar *fl [[buffer(12)]],
                  device float *deta [[buffer(13)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_relax(P,int(g.x),int(g.y),nb,eta,el,dep,wet,uh,vh,U,V,duh,dvh,fl,deta);
}

kernel void k_sis_xrelax(constant sfl_par &P [[buffer(0)]],
                  const device float *hx [[buffer(1)]], const device float *duh [[buffer(2)]],
                  device float *qx [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_xrelax(P,int(g.x),int(g.y),hx,duh,qx);
}

kernel void k_sis_yrelax(constant sfl_par &P [[buffer(0)]],
                  const device float *hy [[buffer(1)]], const device float *dvh [[buffer(2)]],
                  device float *qy [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_yrelax(P,int(g.x),int(g.y),hy,dvh,qy);
}

kernel void k_nhs_relax(constant sfl_par &P [[buffer(0)]],
                  const device float *nb [[buffer(1)]], device float *wh [[buffer(2)]],
                  device float *p [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    nhs_relax(P,int(g.x),int(g.y),nb,wh,p);
}

kernel void k_sis_dset(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device float *rdx [[buffer(8)]],
                  const device float *rdy [[buffer(9)]], const device float *dpx [[buffer(10)]],
                  const device float *dpy [[buffer(11)]], device float *ce [[buffer(12)]],
                  device float *cw [[buffer(13)]], device float *cn [[buffer(14)]],
                  device float *cs [[buffer(15)]], device float *dg [[buffer(16)]],
                  device float *rh [[buffer(17)]], device float *f0 [[buffer(18)]],
                  const device uchar *brk [[buffer(19)]], const device float *nut [[buffer(20)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_dset(P,int(g.x),int(g.y),eta,el,dep,wet,fl,U,V,rdx,rdy,dpx,dpy,ce,cw,cn,cs,dg,rh,f0,brk,nut);
}

kernel void k_sis_djac(constant sfl_par &P [[buffer(0)]],
                  const device float *ce [[buffer(1)]], const device float *cw [[buffer(2)]],
                  const device float *cn [[buffer(3)]], const device float *cs [[buffer(4)]],
                  const device float *dg [[buffer(5)]], const device float *rh [[buffer(6)]],
                  const device float *f0 [[buffer(7)]], device float *f1 [[buffer(8)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_djac(P,int(g.x),int(g.y),ce,cw,cn,cs,dg,rh,f0,f1);
}

kernel void k_sis_dfin(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *U [[buffer(5)]], const device float *V [[buffer(6)]],
                  const device float *mh [[buffer(7)]], const device float *f [[buffer(8)]],
                  device float *md [[buffer(9)]],
                  uint2 g [[thread_position_in_grid]])
{
    sis_dfin(P,int(g.x),int(g.y),eta,el,dep,wet,U,V,mh,f,md);
}

)MSL";

    //  the entry points of the turbulence models and their diffusion (sflow_device_turb_kernels.h)
    const char *sfl_metal_tu_entries = R"MSL(

kernel void k_stu_grad(constant sfl_par &P [[buffer(0)]],
                  const device float *U [[buffer(1)]], const device float *V [[buffer(2)]],
                  const device uchar *wet [[buffer(3)]], const device uchar *fl [[buffer(4)]],
                  const device float *dpx [[buffer(5)]], const device float *dpy [[buffer(6)]],
                  const device float *cg [[buffer(7)]], device float *gr [[buffer(8)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_grad(P,int(g.x),int(g.y),U,V,wet,fl,dpx,dpy,cg,gr);
}

kernel void k_stu_alg(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device float *rdx [[buffer(8)]],
                  const device float *rdy [[buffer(9)]], const device float *dpx [[buffer(10)]],
                  const device float *dpy [[buffer(11)]], const device float *ks2 [[buffer(12)]],
                  const device float *gr [[buffer(13)]], const device float *cn [[buffer(14)]],
                  device float *nut [[buffer(15)]],
                  const device float *edx [[buffer(16)]],
                  const device float *edy [[buffer(17)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_alg(P,int(g.x),int(g.y),eta,el,dep,wet,fl,U,V,rdx,rdy,dpx,dpy,ks2,gr,cn,nut,edx,edy);
}

kernel void k_stu_dexp(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device float *rdx [[buffer(8)]],
                  const device float *rdy [[buffer(9)]], const device float *dpx [[buffer(10)]],
                  const device float *dpy [[buffer(11)]], const device float *nut [[buffer(12)]],
                  const device uchar *brk [[buffer(13)]], const device float *mh [[buffer(14)]],
                  device float *md [[buffer(15)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_dexp(P,int(g.x),int(g.y),eta,el,dep,wet,fl,U,V,rdx,rdy,dpx,dpy,nut,brk,mh,md);
}

kernel void k_stu_dcurv(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device float *gr [[buffer(8)]],
                  const device float *met [[buffer(9)]], const device float *cg [[buffer(10)]],
                  const device float *kv [[buffer(11)]], const device float *nut [[buffer(12)]],
                  const device uchar *brk [[buffer(13)]], const device float *uh [[buffer(14)]],
                  const device float *vh [[buffer(15)]], device float *ud [[buffer(16)]],
                  device float *vd [[buffer(17)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_dcurv(P,int(g.x),int(g.y),eta,el,dep,wet,fl,U,V,gr,met,cg,kv,nut,brk,uh,vh,ud,vd);
}

kernel void k_stu_dcset(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device float *gr [[buffer(8)]],
                  const device float *met [[buffer(9)]], const device float *cg [[buffer(10)]],
                  const device float *kv [[buffer(11)]], const device float *nut [[buffer(12)]],
                  const device uchar *brk [[buffer(13)]], device float *ce [[buffer(14)]],
                  device float *cw [[buffer(15)]], device float *cn [[buffer(16)]],
                  device float *cs [[buffer(17)]], device float *dg [[buffer(18)]],
                  device float *rh [[buffer(19)]], device float *f0 [[buffer(20)]],
                  const device float *mh [[buffer(21)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_dcset(P,int(g.x),int(g.y),eta,el,dep,wet,fl,U,V,gr,met,cg,kv,nut,brk,ce,cw,cn,cs,dg,rh,f0,mh);
}

kernel void k_stu_src(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device uchar *fl [[buffer(5)]], const device float *U [[buffer(6)]],
                  const device float *V [[buffer(7)]], const device float *rdx [[buffer(8)]],
                  const device float *rdy [[buffer(9)]], const device float *dpx [[buffer(10)]],
                  const device float *dpy [[buffer(11)]], const device float *ks2 [[buffer(12)]],
                  const device float *gr [[buffer(13)]], const device float *cn [[buffer(14)]],
                  const device float *nut [[buffer(15)]], device float *K [[buffer(16)]],
                  device float *E [[buffer(17)]], device float *KN [[buffer(18)]],
                  device float *EN [[buffer(19)]], device float *PK [[buffer(20)]],
                  device float *SS [[buffer(21)]], device float *US [[buffer(22)]],
                  device float *CF [[buffer(23)]],
                  const device float *edx [[buffer(24)]],
                  const device float *edy [[buffer(25)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_src(P,int(g.x),int(g.y),eta,el,dep,wet,fl,U,V,rdx,rdy,dpx,dpy,ks2,gr,cn,nut,K,E,KN,EN,PK,SS,US,CF,edx,edy);
}

kernel void k_stu_rate(constant sfl_par &P [[buffer(0)]],
                  const device float *K [[buffer(1)]], const device float *E [[buffer(2)]],
                  device float *rk [[buffer(3)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_rate(P,int(g.x),int(g.y),K,E,rk);
}

kernel void k_stu_rmax1(constant sfl_par &P [[buffer(0)]],
                  const device float *rk [[buffer(1)]], const device uchar *wet [[buffer(2)]],
                  const device uchar *fl [[buffer(3)]], const device float *cn [[buffer(4)]],
                  device float *rw [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_rmax1(P,int(g.x),rk,wet,fl,cn,rw);
}

kernel void k_stu_rmax2(constant sfl_par &P [[buffer(0)]],
                  device float *rw [[buffer(1)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_rmax2(P,rw);
}

kernel void k_stu_row(constant sfl_par &P [[buffer(0)]],
                  const device float *f [[buffer(1)]], const device float *g [[buffer(2)]],
                  const device float *fn [[buffer(3)]], const device float *U [[buffer(4)]],
                  const device float *V [[buffer(5)]], const device float *nut [[buffer(6)]],
                  const device float *rk [[buffer(7)]], const device float *PK [[buffer(8)]],
                  const device float *US [[buffer(9)]], const device float *CF [[buffer(10)]],
                  const device float *eta [[buffer(11)]], const device float *el [[buffer(12)]],
                  const device float *dep [[buffer(13)]], const device uchar *wet [[buffer(14)]],
                  const device uchar *fl [[buffer(15)]], const device float *rdx [[buffer(16)]],
                  const device float *rdy [[buffer(17)]], const device float *met [[buffer(18)]],
                  const device float *cg [[buffer(19)]], const device float *cn [[buffer(20)]],
                  const device float *rw [[buffer(21)]], device float *co [[buffer(22)]],
                  device float *dg [[buffer(23)]], device float *rh [[buffer(24)]],
                  const device float *edx [[buffer(25)]],
                  const device float *edy [[buffer(26)]],
                  uint2 gid [[thread_position_in_grid]])
{
    stu_row(P,int(gid.x),int(gid.y),f,g,fn,U,V,nut,rk,PK,US,CF,eta,el,dep,wet,fl,rdx,rdy,met,cg,cn,rw,co,dg,rh,edx,edy);
}

kernel void k_stu_rb(constant sfl_par &P [[buffer(0)]],
                  const device float *co [[buffer(1)]], const device float *dg [[buffer(2)]],
                  const device float *rh [[buffer(3)]], const device float *rw [[buffer(4)]],
                  device float *f [[buffer(5)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_rb(P,int(g.x),int(g.y),co,dg,rh,rw,f);
}

kernel void k_stu_visc(constant sfl_par &P [[buffer(0)]],
                  const device uchar *wet [[buffer(1)]], const device uchar *fl [[buffer(2)]],
                  const device float *SS [[buffer(3)]], const device float *cn [[buffer(4)]],
                  device float *K [[buffer(5)]], device float *E [[buffer(6)]],
                  device float *nut [[buffer(7)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_visc(P,int(g.x),int(g.y),wet,fl,SS,cn,K,E,nut);
}

kernel void k_stu_red(constant sfl_par &P [[buffer(0)]],
                  const device float *nut [[buffer(1)]], const device uchar *wet [[buffer(2)]],
                  const device uchar *fl [[buffer(3)]], const device uchar *brk [[buffer(4)]],
                  const device float *rdx [[buffer(5)]], const device float *rdy [[buffer(6)]],
                  const device float *met [[buffer(7)]], const device float *co [[buffer(8)]],
                  const device float *rk [[buffer(9)]], const device float *E [[buffer(10)]],
                  const device float *cn [[buffer(11)]], device float *red [[buffer(12)]],
                  uint2 g [[thread_position_in_grid]])
{
    stu_red(P,int(g.x),int(g.y),nut,wet,fl,brk,rdx,rdy,met,co,rk,E,cn,red);
}

)MSL";

    //  the entry points of the subgrid bathymetry (sflow_device_sub_kernels.h)
    const char *sfl_metal_sg_entries = R"MSL(

kernel void k_sgs_xface(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device uchar *fl [[buffer(3)]], const device float *fi [[buffer(4)]],
                  const device float *fv [[buffer(5)]], const device float *ci [[buffer(6)]],
                  const device float *ks [[buffer(7)]], const device float *uf [[buffer(8)]],
                  const device float *T [[buffer(9)]], const device float *mh [[buffer(10)]],
                  device float *qf [[buffer(11)]], device float *hf [[buffer(12)]],
                  device float *alf [[buffer(13)]], device float *qfn [[buffer(14)]],
                  const device float *dpx [[buffer(15)]], const device float *ed [[buffer(16)]],
                  device float *t1 [[buffer(17)]], device float *t2 [[buffer(18)]],
                  device float *t3 [[buffer(19)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_xface(P,int(g.x),int(g.y),eta,el,fl,fi,fv,ci,ks,uf,T,mh,qf,hf,alf,qfn,dpx,ed,t1,t2,t3);
}

kernel void k_sgs_yface(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device uchar *fl [[buffer(3)]], const device float *fi [[buffer(4)]],
                  const device float *fv [[buffer(5)]], const device float *ci [[buffer(6)]],
                  const device float *ks [[buffer(7)]], const device float *uf [[buffer(8)]],
                  const device float *T [[buffer(9)]], const device float *mh [[buffer(10)]],
                  device float *qf [[buffer(11)]], device float *hf [[buffer(12)]],
                  device float *alf [[buffer(13)]], device float *qfn [[buffer(14)]],
                  const device float *dpy [[buffer(15)]], const device float *ed [[buffer(16)]],
                  device float *t1 [[buffer(17)]], device float *t2 [[buffer(18)]],
                  device float *t3 [[buffer(19)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_yface(P,int(g.x),int(g.y),eta,el,fl,fi,fv,ci,ks,uf,T,mh,qf,hf,alf,qfn,dpy,ed,t1,t2,t3);
}

kernel void k_sgs_src(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device uchar *wet [[buffer(3)]], const device float *uh [[buffer(4)]],
                  const device float *vh [[buffer(5)]], const device float *fc [[buffer(6)]],
                  const device float *wl [[buffer(7)]], const device float *owe [[buffer(8)]],
                  const device float *ci [[buffer(9)]], const device float *cv [[buffer(10)]],
                  device float *fsx [[buffer(11)]], device float *fsy [[buffer(12)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_src(P,int(g.x),int(g.y),eta,el,wet,uh,vh,fc,wl,owe,ci,cv,fsx,fsy);
}

kernel void k_sgs_xvel(constant sfl_par &P [[buffer(0)]],
                  const device float *uf [[buffer(1)]], const device float *hx [[buffer(2)]],
                  const device float *qx [[buffer(3)]], const device float *qy [[buffer(4)]],
                  const device float *wl [[buffer(5)]], const device float *owe [[buffer(6)]],
                  const device uchar *fl [[buffer(7)]], const device float *dpx [[buffer(8)]],
                  const device float *rdy [[buffer(9)]], device float *us [[buffer(10)]],
                  const device float *nut [[buffer(11)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_xvel(P,int(g.x),int(g.y),uf,hx,qx,qy,wl,owe,fl,dpx,rdy,us,nut);
}

kernel void k_sgs_yvel(constant sfl_par &P [[buffer(0)]],
                  const device float *vf [[buffer(1)]], const device float *hy [[buffer(2)]],
                  const device float *qy [[buffer(3)]], const device float *qx [[buffer(4)]],
                  const device float *wl [[buffer(5)]], const device float *owe [[buffer(6)]],
                  const device uchar *fl [[buffer(7)]], const device float *dpy [[buffer(8)]],
                  const device float *rdx [[buffer(9)]], device float *vs [[buffer(10)]],
                  const device float *nut [[buffer(11)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_yvel(P,int(g.x),int(g.y),vf,hy,qy,qx,wl,owe,fl,dpy,rdx,vs,nut);
}

kernel void k_sgs_xasm(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *us [[buffer(3)]], const device float *fsx [[buffer(4)]],
                  const device float *hx [[buffer(5)]], const device float *alx [[buffer(6)]],
                  const device float *qxn [[buffer(7)]], const device float *dep [[buffer(8)]],
                  const device float *wl [[buffer(9)]], const device uchar *wet [[buffer(10)]],
                  const device uchar *fl [[buffer(11)]], const device float *fi [[buffer(12)]],
                  const device float *ci [[buffer(13)]], device float *qxe [[buffer(14)]],
                  device float *ax [[buffer(15)]], device float *axs [[buffer(16)]],
                  device float *kx [[buffer(17)]], device float *kjx [[buffer(18)]],
                  const device float *rdx [[buffer(19)]], const device float *rdy [[buffer(20)]],
                  const device float *dpx [[buffer(21)]], const device float *ed [[buffer(22)]],
                  const device float *uf [[buffer(23)]], const device float *qx [[buffer(24)]],
                  const device float *owe [[buffer(25)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_xasm(P,int(g.x),int(g.y),eta,el,us,fsx,hx,alx,qxn,dep,wl,wet,fl,fi,ci,qxe,ax,axs,kx,kjx,rdx,rdy,dpx,ed,uf,qx,owe);
}

kernel void k_sgs_yasm(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *vs [[buffer(3)]], const device float *fsy [[buffer(4)]],
                  const device float *hy [[buffer(5)]], const device float *aly [[buffer(6)]],
                  const device float *qyn [[buffer(7)]], const device float *dep [[buffer(8)]],
                  const device float *wl [[buffer(9)]], const device uchar *wet [[buffer(10)]],
                  const device uchar *fl [[buffer(11)]], const device float *fi [[buffer(12)]],
                  const device float *ci [[buffer(13)]], device float *qye [[buffer(14)]],
                  device float *ay [[buffer(15)]], device float *ays [[buffer(16)]],
                  device float *ky [[buffer(17)]], device float *kjy [[buffer(18)]],
                  const device float *rdx [[buffer(19)]], const device float *rdy [[buffer(20)]],
                  const device float *dpy [[buffer(21)]], const device float *ed [[buffer(22)]],
                  const device float *vf [[buffer(23)]], const device float *qy [[buffer(24)]],
                  const device float *owe [[buffer(25)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_yasm(P,int(g.x),int(g.y),eta,el,vs,fsy,hy,aly,qyn,dep,wl,wet,fl,fi,ci,qye,ay,ays,ky,kjy,rdx,rdy,dpy,ed,vf,qy,owe);
}

kernel void k_sgs_rows(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *r1 [[buffer(3)]], const device float *bd [[buffer(4)]],
                  const device float *owe [[buffer(5)]], device float *pe [[buffer(6)]],
                  device float *dk [[buffer(7)]], const device float *d [[buffer(8)]],
                  const device float *ax [[buffer(9)]], const device float *ay [[buffer(10)]],
                  device float *r [[buffer(11)]], device float *rr [[buffer(12)]],
                  const device float *rdx [[buffer(13)]], const device float *rdy [[buffer(14)]],
                  const device float *ci [[buffer(15)]], const device float *cv [[buffer(16)]],
                  const device uchar *fl [[buffer(17)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_rows(P,int(g.x),int(g.y),eta,el,r1,bd,owe,pe,dk,d,ax,ay,r,rr,rdx,rdy,ci,cv,fl);
}

kernel void k_sgs_count(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *pe [[buffer(3)]], const device float *dk [[buffer(4)]],
                  const device float *d [[buffer(5)]], const device float *ci [[buffer(6)]],
                  const device float *cv [[buffer(7)]], const device uchar *fl [[buffer(8)]],
                  device float *part [[buffer(9)]], device float *part2 [[buffer(10)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_count(P,int(g.x),int(g.y),eta,el,pe,dk,d,ci,cv,fl,part,part2);
}

kernel void k_sgs_eta(constant sfl_par &P [[buffer(0)]],
                  const device float *eta [[buffer(1)]], const device float *el [[buffer(2)]],
                  const device float *qx [[buffer(3)]], const device float *qy [[buffer(4)]],
                  const device float *qxn [[buffer(5)]], const device float *qyn [[buffer(6)]],
                  device float *etao [[buffer(7)]], device float *elo [[buffer(8)]],
                  device float *deta [[buffer(9)]], const device float *rdx [[buffer(10)]],
                  const device float *rdy [[buffer(11)]], const device float *stq [[buffer(12)]],
                  device float *owe [[buffer(13)]], device float *wl [[buffer(14)]],
                  device float *dpe [[buffer(15)]], device float *em [[buffer(16)]],
                  const device float *ci [[buffer(17)]], const device float *cv [[buffer(18)]],
                  const device uchar *fl [[buffer(19)]], device uchar *w0 [[buffer(20)]],
                  device uchar *w1 [[buffer(21)]], const device float *hsr [[buffer(22)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_eta(P,int(g.x),int(g.y),eta,el,qx,qy,qxn,qyn,etao,elo,deta,rdx,rdy,stq,owe,wl,dpe,em,ci,cv,fl,w0,w1,hsr);
}

kernel void k_sfl_qout(constant sfl_par &P [[buffer(0)]],
                  device float *s [[buffer(1)]], const device float *eta [[buffer(2)]],
                  const device float *el [[buffer(3)]], const device uchar *wet [[buffer(4)]],
                  const device float *FEx [[buffer(5)]], const device float *FEy [[buffer(6)]],
                  device float *qo [[buffer(7)]], uint2 g [[thread_position_in_grid]])
{
    sfl_qout(P,int(g.x),int(g.y),s,eta,el,wet,FEx,FEy,qo);
}

kernel void k_sfl_hsink(constant sfl_par &P [[buffer(0)]],
                  device float *eta [[buffer(1)]], device float *el [[buffer(2)]],
                  const device float *dep [[buffer(3)]], const device float *hsr [[buffer(4)]],
                  device float *hyp [[buffer(5)]], device float *wl [[buffer(6)]],
                  device float *dpe [[buffer(7)]], const device float *ci [[buffer(8)]],
                  const device float *cv [[buffer(9)]], device float *em [[buffer(10)]],
                  device uchar *wt [[buffer(11)]], device float *uh [[buffer(12)]],
                  device float *vh [[buffer(13)]], device float *U [[buffer(14)]],
                  device float *V [[buffer(15)]], device float *us [[buffer(16)]],
                  device float *vs [[buffer(17)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_hsink(P,int(g.x),int(g.y),eta,el,dep,hsr,hyp,wl,dpe,ci,cv,em,wt,uh,vh,U,V,us,vs);
}

kernel void k_sfl_hadd(constant sfl_par &P [[buffer(0)]],
                  const device float *hx [[buffer(1)]], device float *eta [[buffer(2)]],
                  device float *el [[buffer(3)]], device float *uh [[buffer(4)]],
                  device float *vh [[buffer(5)]], device float *wh [[buffer(6)]],
                  device float *wl [[buffer(7)]], device float *dpe [[buffer(8)]],
                  const device float *ci [[buffer(9)]], const device float *cv [[buffer(10)]],
                  device float *em [[buffer(11)]],
                  device uchar *wt [[buffer(12)]], device float *U [[buffer(13)]],
                  device float *V [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sfl_hadd(P,int(g.x),hx,eta,el,uh,vh,wh,wl,dpe,ci,cv,em,wt,U,V);
}

kernel void k_sgs_xuf(constant sfl_par &P [[buffer(0)]],
                  const device float *qx [[buffer(1)]], const device float *hx [[buffer(2)]],
                  const device float *kx [[buffer(3)]], device float *kjx [[buffer(4)]],
                  const device float *d [[buffer(5)]], const device float *eta [[buffer(6)]],
                  const device float *el [[buffer(7)]], const device float *en [[buffer(8)]],
                  const device float *ln [[buffer(9)]], device float *uf [[buffer(10)]],
                  const device float *us [[buffer(11)]], const device float *ed [[buffer(12)]],
                  const device float *fi [[buffer(13)]], const device float *fv [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_xuf(P,int(g.x),int(g.y),qx,hx,kx,kjx,d,eta,el,en,ln,uf,us,ed,fi,fv);
}

kernel void k_sgs_yuf(constant sfl_par &P [[buffer(0)]],
                  const device float *qy [[buffer(1)]], const device float *hy [[buffer(2)]],
                  const device float *ky [[buffer(3)]], device float *kjy [[buffer(4)]],
                  const device float *d [[buffer(5)]], const device float *eta [[buffer(6)]],
                  const device float *el [[buffer(7)]], const device float *en [[buffer(8)]],
                  const device float *ln [[buffer(9)]], device float *vf [[buffer(10)]],
                  const device float *vs [[buffer(11)]], const device float *ed [[buffer(12)]],
                  const device float *fi [[buffer(13)]], const device float *fv [[buffer(14)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_yuf(P,int(g.x),int(g.y),qy,hy,ky,kjy,d,eta,el,en,ln,vf,vs,ed,fi,fv);
}

kernel void k_sgs_struc(constant sfl_par &P [[buffer(0)]],
                  const device float *stf [[buffer(1)]], const device float *qx [[buffer(2)]],
                  const device float *qy [[buffer(3)]], const device float *en [[buffer(4)]],
                  const device float *ln [[buffer(5)]], const device float *xi [[buffer(6)]],
                  const device float *xv [[buffer(7)]], const device float *yi [[buffer(8)]],
                  const device float *yv [[buffer(9)]], device float *uf [[buffer(10)]],
                  device float *vf [[buffer(11)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_struc(P,int(g.x),stf,qx,qy,en,ln,xi,xv,yi,yv,uf,vf);
}

kernel void k_sgs_cell(constant sfl_par &P [[buffer(0)]],
                  const device uchar *wet [[buffer(1)]], const device float *qx [[buffer(2)]],
                  const device float *qy [[buffer(3)]], const device float *kjx [[buffer(4)]],
                  const device float *kjy [[buffer(5)]], const device float *uf [[buffer(6)]],
                  const device float *vf [[buffer(7)]], const device float *hx [[buffer(8)]],
                  const device float *hy [[buffer(9)]], device float *uh [[buffer(10)]],
                  device float *vh [[buffer(11)]], device float *U [[buffer(12)]],
                  device float *V [[buffer(13)]],
                  uint2 g [[thread_position_in_grid]])
{
    sgs_cell(P,int(g.x),int(g.y),wet,qx,qy,kjx,kjy,uf,vf,hx,hy,uh,vh,U,V);
}

)MSL";

    //  in the order of sfl_kernel and sfl_si_kernel (sflow_device_si_kernels.h)
    const char *const *ps_names=sfl_kernel_names;

    //  ------------------------------------------- Objective-C runtime, by hand
    typedef void* obj;                 // id
    typedef void* sel;                 // SEL
    typedef unsigned long nsuint;      // NSUInteger
    struct mtl_size {nsuint w, h, d;}; // MTLSize
    struct ns_range {nsuint loc, len;};// NSRange

    const nsuint MTL_STORAGE_SHARED=0;     // MTLResourceStorageModeShared
    const long   MTL_CB_STATUS_COMPLETED=4;    // MTLCommandBufferStatusCompleted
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

    #define SFL_SEL(name) ([]{ static sel s_=rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,SFL_SEL("release"));}
    obj  retain(obj o){return o? msg<obj>(o,SFL_SEL("retain")) : o;}

    obj nsstring(const char *s)
    {
        return msg<obj>(rt().get_class("NSString"),SFL_SEL("stringWithUTF8String:"),s);
    }

    std::string cstr(obj nsstr)
    {
        if(!nsstr) return std::string();
        const char *c=msg<const char*>(nsstr,SFL_SEL("UTF8String"));
        return c? std::string(c) : std::string();
    }

    std::string describe(obj nserror)
    {
        return nserror? cstr(msg<obj>(nserror,SFL_SEL("localizedDescription"))) : std::string("unknown error");
    }

    struct pool
    {
        void *p;
        pool() : p(rt().pool_push()) {}
        ~pool(){rt().pool_pop(p);}
    };

    //  ------------------------------------------------------------ backend
    class sflow_device_metal final : public sflow_device_backend
    {
    public:

        //  ok() false with error() if there is no GPU or the kernels do not compile
        sflow_device_metal()
        {
            objc_rt &r=rt();
            if(!r.ok)
            {
                err=r.err;
                return;
            }

            pool p;
            dev=r.create_device();
            if(!dev)
            {
                err="no Metal GPU found";
                return;
            }
            queue=msg<obj>(dev,SFL_SEL("newCommandQueue"));

            std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
            src+=sfl_metal_prelude;
            src+="\n";
            src+=sfl_kernel_source;
            src+="\n";
            src+=sfl_si_kernel_source;
            src+="\n";
            src+=sfl_tu_kernel_source;
            src+="\n";
            src+=sfl_sg_kernel_source;
            src+="\n";
            src+=sfl_metal_entries;
            src+="\n";
            src+=sfl_metal_si_entries;
            src+="\n";
            src+=sfl_metal_tu_entries;
            src+="\n";
            src+=sfl_metal_sg_entries;

            obj opts=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),SFL_SEL("alloc")),SFL_SEL("init"));
            const char *fm=getenv("REEF3D_SFLOW_DEVICE_FASTMATH");
            fast=(fm && fm[0]=='1');
            fluxfast=(fm==nullptr || fm[0]=='2');
            msg<void>(opts,SFL_SEL("setFastMathEnabled:"),(bool)fast);
            obj e=nullptr;
            obj lib=msg<obj>(dev,SFL_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
            release(opts);
            if(!lib)
            {
                err="Metal kernel compilation failed: "+describe(e);
                return;
            }

            //  The default (REEF3D_SFLOW_DEVICE_FASTMATH unset or 2; 0: no fast math in any kernel, the numbers of the
            //  reference device in single precision): the same text compiled a second time with fast math, for the face kernels
            //  of the explicit step only (k_xface, k_yface: the WENO states and the HLL fluxes, most of the arithmetic of
            //  a stage); the level of the cells (the two-float sum), the momenta, wetting and drying and the solves stay
            //  without it
            obj libf=nullptr;
            if(fluxfast)
            {
                obj optf=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),SFL_SEL("alloc")),SFL_SEL("init"));
                msg<void>(optf,SFL_SEL("setFastMathEnabled:"),(bool)true);
                obj ef=nullptr;
                libf=msg<obj>(dev,SFL_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),optf,&ef);
                release(optf);
                if(!libf)
                {
                    err="Metal kernel compilation (fast math) failed: "+describe(ef);
                    release(lib);
                    return;
                }
            }

            good=true;
            for(int k=0;k<SIK_N && good;++k)
            {
                const bool ff=(libf!=nullptr && (k==SFK_XFACE || k==SFK_YFACE));
                obj fn=msg<obj>(ff ? libf : lib,SFL_SEL("newFunctionWithName:"),nsstring(ps_names[k]));
                if(!fn)
                {
                    err=std::string("Metal kernel ")+ps_names[k]+" not found";
                    good=false;
                    break;
                }
                obj pe=nullptr;
                ps[k]=msg<obj>(dev,SFL_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
                release(fn);
                if(!ps[k])
                {
                    err=std::string("Metal pipeline ")+ps_names[k]+": "+describe(pe);
                    good=false;
                }
            }
            release(lib);
            if(libf)
            release(libf);
        }

        ~sflow_device_metal() override
        {
            std::string e;
            if(good) sync(e);
            //  a grid of a shared stream: out of its lead's list; the lead: its grids back on their own queues
            if(lead)
            {
                auto &f=lead->fol;
                f.erase(std::remove(f.begin(),f.end(),this),f.end());
            }
            for(sflow_device_metal *m : fol)
            m->lead=nullptr;
            release(buf);
        }

        bool ok() const {return good;}
        const std::string& error() const {return err;}

        std::string name() const override
        {
            pool p;
            return "Metal GPU "+cstr(msg<obj>(dev,SFL_SEL("name")))+(fast? " (fast math)" : (fluxfast? " (fast math in the face kernels)" : ""));
        }

        int bits() const override {return 32;}

        char* alloc(long bytes,std::string &e) override
        {
            sync(e);
            release(buf);
            buf=msg<obj>(dev,SFL_SEL("newBufferWithLength:options:"),(nsuint)bytes,MTL_STORAGE_SHARED);
            if(!buf)
            {
                e="Metal buffer allocation of "+std::to_string(bytes)+" bytes failed";
                return nullptr;
            }
            char *c=(char*)msg<void*>(buf,SFL_SEL("contents"));
            std::memset(c,0,(size_t)bytes);
            return c;
        }

        void launch(const sfl_host_par &H,const sfl_launch &L,const long *off) override
        {
            obj b[32];
            nsuint o[32];
            for(int n=0;n<L.na;++n)
            {
                b[n]=buf;
                o[n]=(nsuint)off[L.a[n]];
            }
            encode(H,L,b,o);
        }

        //  the arrays of other grids (multi-block): the memory of their backends (of the same stream)
        void launch_x(const sfl_host_par &H,const sfl_launch &L,const long *aoff,sflow_device_backend *const *own) override
        {
            obj b[32];
            nsuint o[32];
            for(int n=0;n<L.na;++n)
            {
                b[n]=own[n]!=nullptr ? static_cast<sflow_device_metal*>(own[n])->buf : buf;
                o[n]=(nsuint)aoff[n];
            }
            encode(H,L,b,o,true);
        }

        //  the launches of this backend into the command buffers of lead (one queue: in order with the other grids)
        void share(sflow_device_backend *l) override
        {
            std::string e;
            sync(e);
            sflow_device_metal *m=static_cast<sflow_device_metal*>(l);
            if(m==this || m==nullptr)
            return;
            //  the lead's next command buffer starts with a concurrent encoder (all launches so far waited for)
            m->sync(e);
            lead=m;
            m->fol.push_back(this);
            qi=(int)m->fol.size();
            m->pq.resize(m->fol.size()+1);
        }

        //  Several grids in one stream (the lead with followers): the launches of every grid are collected and put into a
        //  concurrent encoder in rounds - the next launch of every grid, then a barrier - so that the grids run side by side
        //  and every grid still runs its own launches in order. A launch with the arrays of other grids (launch_x) waits
        //  for all before it and the ones after it wait for it. Without followers a serial encoder, as before
        //  (REEF3D_SFLOW_DEVICE_MBCONC=0: also with them).
        struct pend
        {
            obj pipe;
            sfk32::sfl_par Q;
            int na;
            obj b[32];
            nsuint o[32];
            long gx, gy;
            int one;
        };

        void encode(const sfl_host_par &H,const sfl_launch &L,const obj *b,const nsuint *o,bool cross=false)
        {
            pend r;
            r.pipe=ps[L.k];
            sfl_par_from<sfk32::sfl_par,float>(r.Q,H);
            r.na=L.na;
            for(int n=0;n<L.na;++n)
            {
                r.b[n]=b[n];
                r.o[n]=o[n];
            }
            sfl_grid(L.k,H.nx,H.ny,H.rb,r.gx,r.gy);
            if(L.k>=SFK_N)
            {
                r.gx=L.gx;
                r.gy=L.gy;
            }
            r.one=L.one;

            sflow_device_metal &S=lead ? *lead : *this;
            if(S.fol.empty() || !S.conc)
            {
                S.emit(r);
                return;
            }
            if(cross)
            {
                //  copies between the grids one after the other (sil_xcp, sil_xcpb, sil_xfpp: each writes the cells around
                //  its target grid and reads cells of its source grid that no copy writes) run side by side, one barrier
                //  after the last
                const bool grp=(L.k==SIK_XCP || L.k==SIK_XCPB || L.k==SIK_XFPP);
                bool empty=true;
                for(auto &v : S.pq)
                empty=empty && v.empty();
                if(grp && S.xopen && empty)
                {
                    S.emit(r);
                    return;
                }
                S.drain();
                S.emit(r);
                if(grp)
                {
                    S.xopen=true;
                    return;
                }
                S.barrier();
                //  the launches so far start on the GPU while the host queues the next ones (REEF3D_SFLOW_DEVICE_MBCOMMIT:
                //  after at least this many launches, default 64; 0 only at the waits)
                if(S.ncommit>0 && S.nenc>=S.ncommit)
                S.commit();
                return;
            }
            S.pq[lead ? qi : 0].push_back(r);
        }

        void begin()
        {
            if(!enc)
            {
                pool p;
                cb=retain(msg<obj>(queue,SFL_SEL("commandBuffer")));
                if(fol.empty() || !conc)
                enc=retain(msg<obj>(cb,SFL_SEL("computeCommandEncoder")));
                else
                enc=retain(msg<obj>(cb,SFL_SEL("computeCommandEncoderWithDispatchType:"),(nsuint)1));
            }
        }

        void barrier()
        {
            if(enc)
            msg<void>(enc,SFL_SEL("memoryBarrierWithScope:"),(nsuint)1);
        }

        //  the collected launches in rounds, a barrier after each
        void drain()
        {
            if(xopen)
            {
                barrier();
                xopen=false;
            }
            size_t n=0;
            for(auto &v : pq)
            n=std::max(n,v.size());
            for(size_t i=0;i<n;++i)
            {
                for(auto &v : pq)
                if(i<v.size())
                emit(v[i]);
                barrier();
            }
            for(auto &v : pq)
            v.clear();
        }

        void emit(pend &r)
        {
            begin();
            ++nenc;
            msg<void>(enc,SFL_SEL("setComputePipelineState:"),r.pipe);

            const ns_range rg={(nsuint)1,(nsuint)r.na};
            msg<void>(enc,SFL_SEL("setBuffers:offsets:withRange:"),(const obj*)r.b,(const nsuint*)r.o,rg);

            nsuint w=msg<nsuint>(r.pipe,SFL_SEL("maxTotalThreadsPerThreadgroup"));

            //  one group of work items (sfl_launch::one): as many as the kernel allows, up to gx; the kernel learns
            //  their number from P.tg
            if(r.one!=0)
            {
                nsuint t=(nsuint)r.gx<w ? (nsuint)r.gx : w;
                if(t<1) t=1;
                r.Q.tg=(int)t;
                msg<void>(enc,SFL_SEL("setBytes:length:atIndex:"),(const void*)&r.Q,(nsuint)sizeof(r.Q),(nsuint)0);
                const mtl_size grid={t,1,1}, group={t,1,1};
                msg<void>(enc,SFL_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
                return;
            }

            msg<void>(enc,SFL_SEL("setBytes:length:atIndex:"),(const void*)&r.Q,(nsuint)sizeof(r.Q),(nsuint)0);

            //  groups of up to 64 along the fast, contiguous, index and 256 work items in all
            if(w>256) w=256;
            nsuint tx=(nsuint)(r.gx<64? r.gx : 64);
            if(tx<1) tx=1;
            nsuint ty=w/tx; if(ty<1) ty=1; if(ty>(nsuint)r.gy) ty=(nsuint)r.gy;
            if(ty<1) ty=1;
            const mtl_size grid={(nsuint)r.gx,(nsuint)r.gy,1}, group={tx,ty,1};
            msg<void>(enc,SFL_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
        }

        //  the command buffer so far is committed without waiting; the next launch starts a new one (the queue runs
        //  them in order)
        void flush() override
        {
            if(lead)
            {
                lead->flush();
                return;
            }
            drain();
            commit();
        }

        void commit()
        {
            nenc=0;
            xopen=false;
            if(enc)
            {
                pool p;
                msg<void>(enc,SFL_SEL("endEncoding"));
                msg<void>(cb,SFL_SEL("commit"));
                gpu_filler::launched(cb);
                release(enc);
                done.push_back(cb);
                enc=nullptr;
                cb=nullptr;
            }
        }

        bool sync(std::string &e) override
        {
            if(lead)
            return lead->sync(e);

            flush();

            if(!done.empty())
            {
                pool p;

                // the host polls the status of the last command buffer before it waits (REEF3D_SFLOW_DEVICE_SPIN,
                // default 1; 0: it sleeps in waitUntilCompleted). Sleeping made the steps slower on the M3 Max (the
                // ship case, explicit step: 7.2 -> 6.8 ms per step with polling): the host wakes up late, and an
                // idle host runs its next work and the GPU slower
                if(spin)
                while(msg<long>(done.back(),SFL_SEL("status"))<MTL_CB_STATUS_COMPLETED)
                {
                }

                msg<void>(done.back(),SFL_SEL("waitUntilCompleted"));

                for(obj c : done)
                {
                    msg<void>(c,SFL_SEL("waitUntilCompleted"));
                    gpu+=msg<double>(c,SFL_SEL("GPUEndTime"))-msg<double>(c,SFL_SEL("GPUStartTime"));
                    if(msg<long>(c,SFL_SEL("status"))==MTL_CB_STATUS_ERROR && !failed)
                    {
                        fail="command buffer failed: "+describe(msg<obj>(c,SFL_SEL("error")));
                        failed=true;
                    }
                    release(c);
                }

                done.clear();
            }
            if(failed)
            {
                e=fail;
                return false;
            }
            return true;
        }

        double busy() const override {return lead ? lead->gpu : gpu;}

    private:
        obj dev=nullptr, queue=nullptr, buf=nullptr, cb=nullptr, enc=nullptr;
        std::vector<obj> done;      //  committed command buffers not waited for yet (flush)
        sflow_device_metal *lead=nullptr;           //  the backend whose command stream this one uses (share)
        std::vector<sflow_device_metal*> fol;       //  the backends that use this one's
        std::vector<std::vector<pend>> pq=std::vector<std::vector<pend>>(1);//  the lead: the launches collected per grid (0 its own, k follower k)
        int qi=0;                                   //  a follower: its list in the lead's pq
        long nenc=0;                                //  launches put into the command buffer since the last commit
        bool xopen=false;                           //  copies between the grids put in without the barrier after them yet
        const long ncommit=[](){const char *e=getenv("REEF3D_SFLOW_DEVICE_MBCOMMIT"); return e==nullptr ? 64L : atol(e);}();
        //  the grids side by side (REEF3D_SFLOW_DEVICE_MBCONC=0: one after the other in a serial encoder)
        const bool conc=[](){const char *e=getenv("REEF3D_SFLOW_DEVICE_MBCONC"); return e==nullptr || atoi(e)>0;}();
        obj ps[SIK_N]={};
        bool good=false, fast=false, fluxfast=false, failed=false;
        const bool spin=[](){const char *e=getenv("REEF3D_SFLOW_DEVICE_SPIN"); return e==nullptr || atoi(e)>0;}();
        std::string err, fail;
        double gpu=0.0;
    };

    #undef SFL_SEL
}

sflow_device_backend* sflow_device_metal_create(std::string &err)
{
    sflow_device_metal *d=new sflow_device_metal();
    if(!d->ok())
    {
        err=d->error();
        delete d;
        return nullptr;
    }
    return d;
}

#endif
