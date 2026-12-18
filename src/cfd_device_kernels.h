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
//  structs, no long, no double, no library calls but cfk_sqrt and cfk_sin
//  (defined per backend), no preprocessor directives, no comments.  A constant that is not exact in single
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
//  N 59 1, 2 (the momentum carried with the mass flux, term_cons of godunov):
//    cfk_grho     the density of a control volume of the extended range, from
//                 the level set at the start of the mass transport (rho_cv,
//                 heaviside_face of interface_width.h)
//    cfk_grslope  its limited slopes and transverse terms
//    cfk_gtermc   the update u* = (rho u - dt div(m u))/(rho - dt div(m)) of a
//                 control volume: the mass flux with the Godunov state of the
//                 density (N 59 1, and N 59 2 without a level set before the
//                 transport) or with the density of the level set at the half
//                 step of its transport on the face (N 59 2), then the first-
//                 order update, then the advective form, as godunov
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
                      CFK_INL sfr cfk_sqrt(sfr x){return std::sqrt(x);}      \
                      CFK_INL sfr cfk_sin(sfr x){return std::sin(x);}        \
                      __VA_ARGS__ }                                          \
    namespace cfk64 { typedef double sfr; typedef unsigned char cfk_u8;      \
                      CFK_INL sfr cfk_sqrt(sfr x){return std::sqrt(x);}      \
                      CFK_INL sfr cfk_sin(sfr x){return std::sin(x);}        \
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
    int hls;
    int aRF, aRX, aRY, aRZ, aRTX, aRTY, aRTZ;
    int aPH0, aPHN, aCPH;
    int aNX, aNY, aNZ, aPX, aPY, aPZ;
    sfr hdt;
    sfr vn56;
    sfr half;
    sfr two;
    sfr quarter;
    sfr third;
    sfr psirho;
    sfr f45;
    sfr w1;
    sfr w3;
    sfr pi;
    sfr ipi;
    sfr tiny;
    sfr onep;
    sfr dtu;
    sfr rmin;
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

CFK_INL sfr cfk_max(sfr x, sfr y)
{
    return x<y ? y : x;
}

CFK_INL int cfk_imin(int x, int y)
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

CFK_INL int cfk_inloop(const cfk_par P, int i, int j, int k, int q, const device cfk_u8 *B)
{
    if(P.ipol==1 && i>=P.knox-P.ulast)
    return 0;
    if(P.ipol==2 && j>=P.knoy-P.vlast)
    return 0;
    if(P.ipol==3 && k>=P.knoz-P.wlast)
    return 0;
    if(B[P.bFLAG + q]==0)
    return 0;
    return 1;
}

CFK_INL sfr cfk_gterm_val(const cfk_par P, int i, int j, int k, int q, const device sfr *F)
{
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

    return L;
}

CFK_INL void cfk_gterm(const cfk_par P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(cfk_inloop(P,i,j,k,q,B)==0)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    F[P.aOUT + q] = cfk_gterm_val(P,i,j,k,q,F);
}

CFK_INL sfr cfk_iwidth(const cfk_par P, const device sfr *F, const device sfr *f, int i, int j, int k)
{
    if(P.psirho>0)
    return P.psirho;

    const int q = cfk_q(P,i,j,k);
    const sfr dx = F[P.aNX + i+P.mg];
    const sfr dy = F[P.aNY + j+P.mg];
    const sfr dz = F[P.aNZ + k+P.mg];

    const sfr nx = (f[q+P.si]-f[q-P.si])/F[P.aPX + i+P.mg];
    sfr ny = 0;
    if(P.jdir==1)
    ny = (f[q+P.sj]-f[q-P.sj])/F[P.aPY + j+P.mg];
    const sfr nz = (f[q+1]-f[q-1])/F[P.aPZ + k+P.mg];

    const sfr g2 = nx*nx + ny*ny + nz*nz;

    if(g2<P.tiny)
    {
        if(P.jdir==0)
        return P.f45*P.half*(dx + dz);

        return P.f45*P.third*(dx + dy + dz);
    }

    const sfr h2 = (nx*nx*dx*dx + ny*ny*dy*dy + nz*nz*dz*dz)/g2;

    return P.f45*cfk_sqrt(h2);
}

CFK_INL sfr cfk_heavi(const cfk_par P, sfr x, sfr e)
{
    if(x>e)
    return 1;

    if(x<-e)
    return 0;

    return P.half*(1 + x/e + P.ipi*cfk_sin((P.pi*x)/e));
}

CFK_INL sfr cfk_hface(const cfk_par P, const device sfr *F, const device sfr *f, sfr x, int i, int j, int k, int aa, int bb, int cc)
{
    sfr h = cfk_max(cfk_max(F[P.aNX + i+P.mg],F[P.aNZ + k+P.mg]),cfk_max(F[P.aNX + i+aa+P.mg],F[P.aNZ + k+cc+P.mg]));

    if(P.jdir==1)
    h = cfk_max(h,cfk_max(F[P.aNY + j+P.mg],F[P.aNY + j+bb+P.mg]));

    if(P.psirho>0)
    h = P.psirho/P.f45;

    if(cfk_abs(x) > P.f45*h*P.onep)
    return x>0 ? 1 : 0;

    return cfk_heavi(P,x,P.half*(cfk_iwidth(P,F,f,i,j,k) + cfk_iwidth(P,F,f,i+aa,j+bb,k+cc)));
}

CFK_INL sfr cfk_rho(const cfk_par P, sfr H)
{
    return P.w1*H + P.w3*(1-H);
}

CFK_INL void cfk_grho(const cfk_par P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int kk = P.k0 + g%P.nk;
    const int jj = P.j0 + (g/P.nk)%P.nj;
    const int ii = P.i0 + g/(P.nk*P.nj);

    const int i = cfk_imin(ii,P.knox);
    const int j = (P.jdir==1) ? cfk_imin(jj,P.knoy) : jj;
    const int k = cfk_imin(kk,P.knoz);

    const int aa = (P.ipol==1) ? 1 : 0;
    const int bb = (P.ipol==2) ? 1 : 0;
    const int cc = (P.ipol==3) ? 1 : 0;

    const device sfr *f = F + P.aPH0;
    const int q = cfk_q(P,i,j,k);
    const sfr x = P.half*(f[q] + f[q + aa*P.si + bb*P.sj + cc]);

    F[P.aRF + cfk_q(P,ii,jj,kk)] = cfk_rho(P,cfk_hface(P,F,f,x,i,j,k,aa,bb,cc));
}

CFK_INL void cfk_grslope(const cfk_par P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int kk = P.k0 + g%P.nk;
    const int jj = P.j0 + (g/P.nk)%P.nj;
    const int ii = P.i0 + g/(P.nk*P.nj);
    const int q = cfk_q(P,ii,jj,kk);

    sfr rx = 0;
    sfr ry = 0;
    sfr rz = 0;
    sfr rtx = 0;
    sfr rty = 0;
    sfr rtz = 0;

    int inner = 1;
    if(ii==P.i0 || ii==P.i0+P.ni-1 || kk==P.k0 || kk==P.k0+P.nk-1)
    inner = 0;
    if(P.jdir==1 && (jj==P.j0 || jj==P.j0+P.nj-1))
    inner = 0;

    if(inner==1)
    {
        const device sfr *rf = F + P.aRF;
        const sfr rc = rf[q];
        const sfr uc = F[P.aUC + q];
        const sfr vc = F[P.aVC + q];
        const sfr wc = F[P.aWC + q];

        const sfr xl = (rc-rf[q-P.si])/F[P.aDX + ii+P.mg];
        const sfr xr = (rf[q+P.si]-rc)/F[P.aDX + ii+1+P.mg];
        rx = cfk_mc(P,xl,xr);
        rtx = uc*((uc>0) ? xl : xr);

        if(P.jdir==1)
        {
        const sfr yl = (rc-rf[q-P.sj])/F[P.aDY + jj+P.mg];
        const sfr yr = (rf[q+P.sj]-rc)/F[P.aDY + jj+1+P.mg];
        ry = cfk_mc(P,yl,yr);
        rty = vc*((vc>0) ? yl : yr);
        }

        const sfr zl = (rc-rf[q-1])/F[P.aDZ + kk+P.mg];
        const sfr zr = (rf[q+1]-rc)/F[P.aDZ + kk+1+P.mg];
        rz = cfk_mc(P,zl,zr);
        rtz = wc*((wc>0) ? zl : zr);
    }

    F[P.aRX + q] = rx;
    F[P.aRY + q] = ry;
    F[P.aRZ + q] = rz;
    F[P.aRTX + q] = rtx;
    F[P.aRTY + q] = rty;
    F[P.aRTZ + q] = rtz;
}

CFK_INL sfr cfk_phh(const cfk_par P, const device sfr *F, int q)
{
    return P.half*(F[P.aCPH + q] + F[P.aPHN + q]);
}

CFK_INL sfr cfk_hdens(const cfk_par P, const device sfr *F, int d, int ii, int jj, int kk)
{
    const int s = P.ipol-1;
    const int e0 = (s==0) ? 1 : 0;
    const int e1 = (s==1) ? 1 : 0;
    const int e2 = (s==2) ? 1 : 0;
    const int d0 = (d==0) ? 1 : 0;
    const int d1 = (d==1) ? 1 : 0;
    const int d2 = (d==2) ? 1 : 0;
    const device sfr *phi = F + P.aPHN;
    const int q = cfk_q(P,ii,jj,kk);
    const int os = e0*P.si + e1*P.sj + e2;
    const int od = d0*P.si + d1*P.sj + d2;
    sfr x;
    sfr H;

    if(d==s)
    {
        x = cfk_phh(P,F,q+os);
        H = cfk_hface(P,F,phi,x,ii+e0,jj+e1,kk+e2,0,0,0);
    }
    else
    {
        x = P.quarter*(cfk_phh(P,F,q) + cfk_phh(P,F,q+os) + cfk_phh(P,F,q+od) + cfk_phh(P,F,q+os+od));
        H = cfk_hface(P,F,phi,x,ii,jj,kk,e0,e1,e2);
    }

    return cfk_rho(P,H);
}

CFK_INL void cfk_gtermc(const cfk_par P, int g, device sfr *F, const device cfk_u8 *B)
{
    const int k = g%P.knoz;
    const int j = (g/P.knoz)%P.knoy;
    const int i = g/(P.knoz*P.knoy);
    const int q = cfk_q(P,i,j,k);

    if(cfk_inloop(P,i,j,k,q,B)==0)
    {
    F[P.aOUT + q] = 0;
    return;
    }

    const device sfr *sf = F + P.aF;
    const device sfr *rf = F + P.aRF;
    const sfr fq = sf[q];
    const sfr rq = rf[q];
    cfk_pair v;
    sfr Dm = 0;
    sfr Du = 0;
    sfr Dv = 0;
    sfr umin = fq;
    sfr umax = fq;

    {
    v = cfk_vx(P,F+P.aU,q);
    const int qe = q+P.si;
    const int qw = q-P.si;
    const sfr w = F[P.aWX + i+P.mg];
    const sfr wl = F[P.aWX + i-1+P.mg];
    const sfr wr = F[P.aWX + i+1+P.mg];
    const sfr m2 = v.b*((P.hls==1) ? cfk_hdens(P,F,0,i,j,k) : cfk_gstate(P,rf,F+P.aRX,F+P.aUC,F+P.aRTY,F+P.aRTZ,q,qe,w,wr,v.b));
    const sfr m1 = v.a*((P.hls==1) ? cfk_hdens(P,F,0,i-1,j,k) : cfk_gstate(P,rf,F+P.aRX,F+P.aUC,F+P.aRTY,F+P.aRTZ,qw,q,wl,w,v.a));
    Dm += (m2-m1)/w;
    const sfr u2 = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,q,qe,w,wr,v.b);
    const sfr u1 = cfk_gstate(P,sf,F+P.aSX,F+P.aUC,F+P.aTY,F+P.aTZ,qw,q,wl,w,v.a);
    umin = cfk_min(umin,cfk_min(u1,u2));
    umax = cfk_max(umax,cfk_max(u1,u2));
    Du += (m2*u2 - m1*u1)/w;
    Dv += (v.b-v.a)/w;
    }

    if(P.jdir==1)
    {
    v = cfk_vy(P,F+P.aV,q);
    const int qn = q+P.sj;
    const int qs = q-P.sj;
    const sfr w = F[P.aWY + j+P.mg];
    const sfr wl = F[P.aWY + j-1+P.mg];
    const sfr wr = F[P.aWY + j+1+P.mg];
    const sfr m2 = v.b*((P.hls==1) ? cfk_hdens(P,F,1,i,j,k) : cfk_gstate(P,rf,F+P.aRY,F+P.aVC,F+P.aRTX,F+P.aRTZ,q,qn,w,wr,v.b));
    const sfr m1 = v.a*((P.hls==1) ? cfk_hdens(P,F,1,i,j-1,k) : cfk_gstate(P,rf,F+P.aRY,F+P.aVC,F+P.aRTX,F+P.aRTZ,qs,q,wl,w,v.a));
    Dm += (m2-m1)/w;
    const sfr u2 = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,q,qn,w,wr,v.b);
    const sfr u1 = cfk_gstate(P,sf,F+P.aSY,F+P.aVC,F+P.aTX,F+P.aTZ,qs,q,wl,w,v.a);
    umin = cfk_min(umin,cfk_min(u1,u2));
    umax = cfk_max(umax,cfk_max(u1,u2));
    Du += (m2*u2 - m1*u1)/w;
    Dv += (v.b-v.a)/w;
    }

    {
    v = cfk_vz(P,F+P.aW,q);
    const int qt = q+1;
    const int qb = q-1;
    const sfr w = F[P.aWZ + k+P.mg];
    const sfr wl = F[P.aWZ + k-1+P.mg];
    const sfr wr = F[P.aWZ + k+1+P.mg];
    const sfr m2 = v.b*((P.hls==1) ? cfk_hdens(P,F,2,i,j,k) : cfk_gstate(P,rf,F+P.aRZ,F+P.aWC,F+P.aRTX,F+P.aRTY,q,qt,w,wr,v.b));
    const sfr m1 = v.a*((P.hls==1) ? cfk_hdens(P,F,2,i,j,k-1) : cfk_gstate(P,rf,F+P.aRZ,F+P.aWC,F+P.aRTX,F+P.aRTY,qb,q,wl,w,v.a));
    Dm += (m2-m1)/w;
    const sfr u2 = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,q,qt,w,wr,v.b);
    const sfr u1 = cfk_gstate(P,sf,F+P.aSZ,F+P.aWC,F+P.aTX,F+P.aTY,qb,q,wl,w,v.a);
    umin = cfk_min(umin,cfk_min(u1,u2));
    umax = cfk_max(umax,cfk_max(u1,u2));
    Du += (m2*u2 - m1*u1)/w;
    Dv += (v.b-v.a)/w;
    }

    const sfr rnew = rq - P.dtu*(Dm - rq*Dv);

    if(rnew >= P.rmin && rnew >= P.half*rq)
    {
        const sfr un = (rq*fq - P.dtu*(Du - rq*fq*Dv))/rnew;

        if(un >= umin && un <= umax)
        {
        F[P.aOUT + q] = (un - fq)/P.dtu;
        return;
        }
    }

    {
        sfr Dm1 = 0;
        sfr Du1 = 0;
        int q2;
        int q1;
        sfr w;

        v = cfk_vx(P,F+P.aU,q);
        q2 = (v.b>=0) ? q : q+P.si;
        q1 = (v.a>=0) ? q-P.si : q;
        w = F[P.aWX + i+P.mg];
        Dm1 += (v.b*rf[q2] - v.a*rf[q1])/w;
        Du1 += (v.b*rf[q2]*sf[q2] - v.a*rf[q1]*sf[q1])/w;

        if(P.jdir==1)
        {
        v = cfk_vy(P,F+P.aV,q);
        q2 = (v.b>=0) ? q : q+P.sj;
        q1 = (v.a>=0) ? q-P.sj : q;
        w = F[P.aWY + j+P.mg];
        Dm1 += (v.b*rf[q2] - v.a*rf[q1])/w;
        Du1 += (v.b*rf[q2]*sf[q2] - v.a*rf[q1]*sf[q1])/w;
        }

        v = cfk_vz(P,F+P.aW,q);
        q2 = (v.b>=0) ? q : q+1;
        q1 = (v.a>=0) ? q-1 : q;
        w = F[P.aWZ + k+P.mg];
        Dm1 += (v.b*rf[q2] - v.a*rf[q1])/w;
        Du1 += (v.b*rf[q2]*sf[q2] - v.a*rf[q1]*sf[q1])/w;

        const sfr rnew1 = rq - P.dtu*(Dm1 - rq*Dv);

        if(rnew1 >= P.rmin)
        {
        F[P.aOUT + q] = ((rq*fq - P.dtu*(Du1 - rq*fq*Dv))/rnew1 - fq)/P.dtu;
        return;
        }
    }

    F[P.aOUT + q] = cfk_gterm_val(P,i,j,k,q,F);
}

)

#undef device

//  the kernels: name
#define CFK_KERNELS(X) X(gslope) X(gterm) X(grho) X(grslope) X(gtermc)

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
    int hls=0;
    int aRF=0, aRX=0, aRY=0, aRZ=0, aRTX=0, aRTY=0, aRTZ=0;
    int aPH0=0, aPHN=0, aCPH=0;
    int aNX=0, aNY=0, aNZ=0, aPX=0, aPY=0, aPZ=0;
    double hdt=0.0, vn56=0.0;
    double psirho=0.0, f45=0.0, w1=0.0, w3=0.0, pi=0.0, dtu=0.0, rmin=0.0;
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
    Q.bFLAG=H.bFLAG; Q.hls=H.hls;
    Q.aRF=H.aRF; Q.aRX=H.aRX; Q.aRY=H.aRY; Q.aRZ=H.aRZ; Q.aRTX=H.aRTX; Q.aRTY=H.aRTY; Q.aRTZ=H.aRTZ;
    Q.aPH0=H.aPH0; Q.aPHN=H.aPHN; Q.aCPH=H.aCPH;
    Q.aNX=H.aNX; Q.aNY=H.aNY; Q.aNZ=H.aNZ; Q.aPX=H.aPX; Q.aPY=H.aPY; Q.aPZ=H.aPZ;
    Q.hdt=REAL(H.hdt); Q.vn56=REAL(H.vn56); Q.half=REAL(0.5); Q.two=REAL(2.0);
    Q.quarter=REAL(0.25); Q.third=REAL(1.0/3.0);
    Q.psirho=REAL(H.psirho); Q.f45=REAL(H.f45); Q.w1=REAL(H.w1); Q.w3=REAL(H.w3);
    Q.pi=REAL(H.pi); Q.ipi=REAL(1.0/H.pi); Q.tiny=REAL(1.0e-20); Q.onep=REAL(1.0+1.0e-9);
    Q.dtu=REAL(H.dtu); Q.rmin=REAL(H.rmin);
}

//  the work items of a launch
inline long cfk_items(int kernel,const cfd_host_par &H)
{
    if(kernel==CFK_gslope || kernel==CFK_grho || kernel==CFK_grslope)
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
    case CFK_grho:   for(long g=g0;g<g1;++g) cfk_grho(P,int(g),F,B); break;                  \
    case CFK_grslope: for(long g=g0;g<g1;++g) cfk_grslope(P,int(g),F,B); break;              \
    case CFK_gtermc: for(long g=g0;g<g1;++g) cfk_gtermc(P,int(g),F,B); break;                \
    default: break;                                                                          \
    }                                                                                        \
}

namespace cfk32 { CFK_HOST_LOOPS }
namespace cfk64 { CFK_HOST_LOOPS }

#endif
