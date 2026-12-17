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


#ifndef CFD_DEVICE_KERNELS_H_
#define CFD_DEVICE_KERNELS_H_

#include <cmath>

//  The kernels of the CFD device path (N 60), written once and compiled three
//  times (the pattern of nhflow_device_kernels.h):
//
//    - as Metal Shading Language for the Apple GPU: the text below,
//      stringified into cfd_kernel_source (no Metal backend yet: it comes
//      with the step that stays on the device),
//    - as C++ in namespace cfk32 (sfr = float): the reference device
//      (N 60 2), the same arithmetic in loops on the CPU,
//    - as C++ in namespace cfk64 (sfr = double): the same scheme in double
//      (N 60 3), which gives the numbers of the CPU code.
//
//  The text stays inside the common subset of C++ and MSL: int, sfr, cfk_u8,
//  structs, no long, no double, no library calls, no preprocessor
//  directives, no comments.  A constant that is not exact in single
//  precision comes in the parameters, so that the double device has the
//  CPU's numbers.
//
//  The arrays have the layout of the CPU fields of the rank (lexer imin,
//  jmin, kmin, imax, jmax, kmax: field_base::operator()), all in one block of
//  numbers F with the offsets of cfk_par, the flags of the grid in one block
//  of bytes B.  The ghost cells are the CPU's: the host hands over fields
//  with their ghost cells filled.
//
//  The Godunov convection of the one-step schemes (godunov::start, N 40 5 and
//  6; N 59 0, N 65 0): the same operations in the same order as godunov.cpp.
//    cfk_gslope   one control volume of the extended range (the cells and
//                 two layers around them): the advecting velocity, the
//                 limited slope and the upwind transverse term of the three
//                 directions; N 56: the slopes zero in the air away from the
//                 free surface
//    cfk_gterm    one control volume of the loops (ULOOP, VLOOP, WLOOP, LOOP):
//                 the face states at the half step and the convection term
//
//  The spacings come from the host in double, one array of differences of the
//  positions and one of widths per direction, for the staggered and for the
//  centred variable (godunov::pos, godunov::width): entry idx + mg holds
//  pos(idx) - pos(idx-1) and width(idx).  In single precision a difference of
//  two coordinates taken on the device would lose the digits of the cell size.

#define CFK_INL inline __attribute__((always_inline))

#define CFD_DEVICE_SOURCE(...)                                               \
    static const char *const cfd_kernel_source = #__VA_ARGS__;               \
    namespace cfk32 { typedef float sfr; typedef unsigned char cfk_u8;       \
                      __VA_ARGS__ }                                          \
    namespace cfk64 { typedef double sfr; typedef unsigned char cfk_u8;      \
                      __VA_ARGS__ }

#define device

CFD_DEVICE_SOURCE(

struct cfk_par
{
    int imin, jmin, kmin;
    int imax, jmax, kmax;
    int si, sj;
    int knox, knoy, knoz;
    int ulast, vlast, wlast;
    int jdir;
    int mg;
    int ipol;
    int i0, j0, k0, ni, nj, nk;
    int n56;
    int aF, aU, aV, aW, aPHI;
    int aSX, aSY, aSZ, aUC, aVC, aWC, aTX, aTY, aTZ;
    int aOUT;
    int aDX, aDY, aDZ, aWX, aWY, aWZ;
    int bFLAG;
    int pad0;
    sfr hdt;
    sfr vn56;
    sfr half;
    sfr two;
};

struct cfk_pair
{
    sfr a;
    sfr b;
};

CFK_INL int cfk_q(const cfk_par P, int i, int j, int k)
{
    return (i-P.imin)*P.si + (j-P.jmin)*P.sj + (k-P.kmin);
}

CFK_INL sfr cfk_abs(sfr x)
{
    return x<0 ? -x : x;
}

CFK_INL sfr cfk_min(sfr x, sfr y)
{
    return y<x ? y : x;
}

CFK_INL sfr cfk_mc(const cfk_par P, sfr dl, sfr dr)
{
    if(dl*dr<=0)
    return 0;

    const sfr s = (dl>0) ? 1 : -1;
    return s*cfk_min(cfk_min(P.two*cfk_abs(dl),P.two*cfk_abs(dr)),P.half*cfk_abs(dl+dr));
}

CFK_INL cfk_pair cfk_vx(const cfk_par P, const device sfr *u, int q)
{
    cfk_pair r;
    r.a = 0;
    r.b = 0;
    if(P.ipol==1)
    {
    r.a = P.half*(u[q]+u[q-P.si]);
    r.b = P.half*(u[q]+u[q+P.si]);
    }
    if(P.ipol==2)
    {
    r.a = P.half*(u[q-P.si]+u[q-P.si+P.sj]);
    r.b = P.half*(u[q]+u[q+P.sj]);
    }
    if(P.ipol==3)
    {
    r.a = P.half*(u[q-P.si]+u[q-P.si+1]);
    r.b = P.half*(u[q]+u[q+1]);
    }
    if(P.ipol==4)
    {
    r.a = u[q-P.si];
    r.b = u[q];
    }
    return r;
}

CFK_INL cfk_pair cfk_vy(const cfk_par P, const device sfr *v, int q)
{
    cfk_pair r;
    r.a = 0;
    r.b = 0;
    if(P.ipol==1)
    {
    r.a = P.half*(v[q-P.sj]+v[q+P.si-P.sj]);
    r.b = P.half*(v[q]+v[q+P.si]);
    }
    if(P.ipol==2)
    {
    r.a = P.half*(v[q]+v[q-P.sj]);
    r.b = P.half*(v[q]+v[q+P.sj]);
    }
    if(P.ipol==3)
    {
    r.a = P.half*(v[q-P.sj]+v[q-P.sj+1]);
    r.b = P.half*(v[q]+v[q+1]);
    }
    if(P.ipol==4)
    {
    r.a = v[q-P.sj];
    r.b = v[q];
    }
    return r;
}

CFK_INL cfk_pair cfk_vz(const cfk_par P, const device sfr *w, int q)
{
    cfk_pair r;
    r.a = 0;
    r.b = 0;
    if(P.ipol==1)
    {
    r.a = P.half*(w[q-1]+w[q+P.si-1]);
    r.b = P.half*(w[q]+w[q+P.si]);
    }
    if(P.ipol==2)
    {
    r.a = P.half*(w[q-1]+w[q+P.sj-1]);
    r.b = P.half*(w[q]+w[q+P.sj]);
    }
    if(P.ipol==3)
    {
    r.a = P.half*(w[q]+w[q-1]);
    r.b = P.half*(w[q]+w[q+1]);
    }
    if(P.ipol==4)
    {
    r.a = w[q-1];
    r.b = w[q];
    }
    return r;
}

CFK_INL void cfk_gslope(const cfk_par P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int kk = P.k0 + g%P.nk;
    const int jj = P.j0 + (g/P.nk)%P.nj;
    const int ii = P.i0 + g/(P.nk*P.nj);
    const int q = cfk_q(P,ii,jj,kk);

    const device sfr *f = F + P.aF;
    const sfr fc = f[q];
    cfk_pair v;

    const sfr xl = (fc-f[q-P.si])/F[P.aDX + ii+P.mg];
    const sfr xr = (f[q+P.si]-fc)/F[P.aDX + ii+1+P.mg];
    v = cfk_vx(P,F+P.aU,q);
    const sfr uc = P.half*(v.a+v.b);
    sfr sx = cfk_mc(P,xl,xr);
    const sfr tx = uc*((uc>0) ? xl : xr);

    sfr vc = 0;
    sfr sy = 0;
    sfr ty = 0;
    if(P.jdir==1)
    {
    const sfr yl = (fc-f[q-P.sj])/F[P.aDY + jj+P.mg];
    const sfr yr = (f[q+P.sj]-fc)/F[P.aDY + jj+1+P.mg];
    v = cfk_vy(P,F+P.aV,q);
    vc = P.half*(v.a+v.b);
    sy = cfk_mc(P,yl,yr);
    ty = vc*((vc>0) ? yl : yr);
    }

    const sfr zl = (fc-f[q-1])/F[P.aDZ + kk+P.mg];
    const sfr zr = (f[q+1]-fc)/F[P.aDZ + kk+1+P.mg];
    v = cfk_vz(P,F+P.aW,q);
    const sfr wc = P.half*(v.a+v.b);
    sfr sz = cfk_mc(P,zl,zr);
    const sfr tz = wc*((wc>0) ? zl : zr);

    if(P.n56!=0)
    {
        const device sfr *phi = F + P.aPHI;
        sfr ph = phi[q];
        if(P.ipol==1)
        ph = P.half*(ph+phi[q+P.si]);
        if(P.ipol==2)
        ph = P.half*(ph+phi[q+P.sj]);
        if(P.ipol==3)
        ph = P.half*(ph+phi[q+1]);

        sfr h = cfk_min(F[P.aWX + ii+P.mg],F[P.aWZ + kk+P.mg]);
        if(P.jdir==1)
        h = cfk_min(h,F[P.aWY + jj+P.mg]);

        if(ph < -P.vn56*h)
        {
        sx = 0;
        sy = 0;
        sz = 0;
        }
    }

    F[P.aUC + q] = uc;
    F[P.aVC + q] = vc;
    F[P.aWC + q] = wc;
    F[P.aSX + q] = sx;
    F[P.aSY + q] = sy;
    F[P.aSZ + q] = sz;
    F[P.aTX + q] = tx;
    F[P.aTY + q] = ty;
    F[P.aTZ + q] = tz;
}

CFK_INL sfr cfk_gstate(const cfk_par P, const device sfr *sf, const device sfr *sl, const device sfr *cv,
                       const device sfr *t1, const device sfr *t2, int qa, int qb, sfr wa, sfr wb, sfr un)
{
    const sfr fa = sf[qa] + (P.half*wa - P.hdt*cv[qa])*sl[qa] - P.hdt*(t1[qa]+t2[qa]);
    const sfr fb = sf[qb] - (P.half*wb + P.hdt*cv[qb])*sl[qb] - P.hdt*(t1[qb]+t2[qb]);

    if(un>0)
    return fa;

    if(un<0)
    return fb;

    return P.half*(fa+fb);
}

CFK_INL void cfk_gterm(const cfk_par P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    int in = 1;
    if(P.ipol==1 && i>=P.knox-P.ulast)
    in = 0;
    if(P.ipol==2 && j>=P.knoy-P.vlast)
    in = 0;
    if(P.ipol==3 && k>=P.knoz-P.wlast)
    in = 0;
    if(B[P.bFLAG + q]==0)
    in = 0;

    if(in==0)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    const device sfr *sf = F + P.aF;
    cfk_pair v;
    sfr L = 0;

    {
    v = cfk_vx(P,F+P.aU,q);
    const sfr w = F[P.aWX + i+P.mg];
    const sfr wl = F[P.aWX + i-1+P.mg];
    const sfr wr = F[P.aWX + i+1+P.mg];
    const sfr fe = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,q,q+P.si,w,wr,v.b);
    const sfr fw = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,q-P.si,q,wl,w,v.a);
    L -= P.half*(v.a+v.b)*(fe-fw)/w;
    }

    if(P.jdir==1)
    {
    v = cfk_vy(P,F+P.aV,q);
    const sfr w = F[P.aWY + j+P.mg];
    const sfr wl = F[P.aWY + j-1+P.mg];
    const sfr wr = F[P.aWY + j+1+P.mg];
    const sfr fn = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,q,q+P.sj,w,wr,v.b);
    const sfr fs = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,q-P.sj,q,wl,w,v.a);
    L -= P.half*(v.a+v.b)*(fn-fs)/w;
    }

    {
    v = cfk_vz(P,F+P.aW,q);
    const sfr w = F[P.aWZ + k+P.mg];
    const sfr wl = F[P.aWZ + k-1+P.mg];
    const sfr wr = F[P.aWZ + k+1+P.mg];
    const sfr ft = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,q,q+1,w,wr,v.b);
    const sfr fb = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,q-1,q,wl,w,v.a);
    L -= P.half*(v.a+v.b)*(ft-fb)/w;
    }

    F[P.aOUT + q] = L;
}

)

#undef device

//  the kernels: name
#define CFK_KERNELS(X) X(gslope) X(gterm)

enum cfk_kernel {
#define CFK_ENUM(name) CFK_##name,
CFK_KERNELS(CFK_ENUM)
#undef CFK_ENUM
CFK_N};

//  the parameters of a launch, in double; a backend converts them to its precision
struct cfd_host_par
{
    int imin=0, jmin=0, kmin=0, imax=0, jmax=0, kmax=0, si=0, sj=0;
    int knox=0, knoy=0, knoz=0, ulast=0, vlast=0, wlast=0, jdir=0, mg=0;
    int ipol=0, i0=0, j0=0, k0=0, ni=0, nj=0, nk=0, n56=0;
    int aF=0, aU=0, aV=0, aW=0, aPHI=0;
    int aSX=0, aSY=0, aSZ=0, aUC=0, aVC=0, aWC=0, aTX=0, aTY=0, aTZ=0, aOUT=0;
    int aDX=0, aDY=0, aDZ=0, aWX=0, aWY=0, aWZ=0;
    int bFLAG=0;
    double hdt=0.0, vn56=0.0;
};

template<class PAR,class REAL> void cfk_par_from(PAR &Q,const cfd_host_par &H)
{
    Q.imin=H.imin; Q.jmin=H.jmin; Q.kmin=H.kmin; Q.imax=H.imax; Q.jmax=H.jmax; Q.kmax=H.kmax; Q.si=H.si; Q.sj=H.sj;
    Q.knox=H.knox; Q.knoy=H.knoy; Q.knoz=H.knoz; Q.ulast=H.ulast; Q.vlast=H.vlast; Q.wlast=H.wlast;
    Q.jdir=H.jdir; Q.mg=H.mg; Q.ipol=H.ipol;
    Q.i0=H.i0; Q.j0=H.j0; Q.k0=H.k0; Q.ni=H.ni; Q.nj=H.nj; Q.nk=H.nk; Q.n56=H.n56;
    Q.aF=H.aF; Q.aU=H.aU; Q.aV=H.aV; Q.aW=H.aW; Q.aPHI=H.aPHI;
    Q.aSX=H.aSX; Q.aSY=H.aSY; Q.aSZ=H.aSZ; Q.aUC=H.aUC; Q.aVC=H.aVC; Q.aWC=H.aWC;
    Q.aTX=H.aTX; Q.aTY=H.aTY; Q.aTZ=H.aTZ; Q.aOUT=H.aOUT;
    Q.aDX=H.aDX; Q.aDY=H.aDY; Q.aDZ=H.aDZ; Q.aWX=H.aWX; Q.aWY=H.aWY; Q.aWZ=H.aWZ;
    Q.bFLAG=H.bFLAG; Q.pad0=0;
    Q.hdt=REAL(H.hdt); Q.vn56=REAL(H.vn56); Q.half=REAL(0.5); Q.two=REAL(2.0);
}

//  the work items of a launch
inline long cfk_items(int kernel,const cfd_host_par &H)
{
    if(kernel==CFK_gslope)
    return long(H.ni)*H.nj*H.nk;

    return long(H.knox)*H.knoy*H.knoz;
}

//  the kernels in loops on the CPU (the reference device), in both precisions: work items g0 .. g1-1
#define CFK_HOST_LOOPS                                                                       \
inline void cfk_run(int kernel,const cfk_par &P,sfr *F,const cfk_u8 *B,long g0,long g1)      \
{                                                                                            \
    switch(kernel)                                                                           \
    {                                                                                        \
    case CFK_gslope: for(long g=g0;g<g1;++g) cfk_gslope(P,int(g),F,B); break;                \
    case CFK_gterm:  for(long g=g0;g<g1;++g) cfk_gterm(P,int(g),F,B); break;                 \
    default: break;                                                                          \
    }                                                                                        \
}

namespace cfk32 { CFK_HOST_LOOPS }
namespace cfk64 { CFK_HOST_LOOPS }

#endif
