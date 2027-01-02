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
--------------------------------------------------------------------
The kernels follow seastate_source::dia and dia_mp, which hold C++
translations of the SWAN 41.51 routines FAC4WW and SWSNL1 (DIA
quadruplets).
SWAN: Copyright (C) 1993-2024 Delft University of Technology, GNU GPL
version 3 or later (see seastate_source.cpp).
--------------------------------------------------------------------*/

#ifndef SEASTATE_DEVICE_KERNELS_H_
#define SEASTATE_DEVICE_KERNELS_H_

//  The kernels of the SEASTATE device path (N 60): the DIA quadruplets of seastate_source in single
//  precision, with one work item per cell (the moments) or per bin of a cell (the interactions and the
//  transfers), so that all cells of the grid are computed at the same time.
//
//  Written once and compiled twice, as the kernels of REEFMG (reefmg_device_kernels.h):
//    - as C++ in namespace sdk_kern, for the reference device (N 60 2) that runs them in plain loops
//      on the CPU, and
//    - as Metal Shading Language for the Apple GPU (N 60 1): the same text, stringified into
//      sdk_kernel_source and compiled at run time by the Metal framework (seastate_device_metal.cpp adds
//      the entry points). No offline Metal compiler is needed.
//  The text stays inside the common subset of C++ and MSL: int, float, structs of them, no double (Apple
//  GPUs have no fp64), no library calls, no preprocessor directives, no string literals. 'device' and
//  'constant' are the MSL address spaces (defined away, and const, in C++). These names are defined
//  outside the text for both sides: sdk_sqrt, sdk_exp, sdk_max, sdk_min, sdk_tanh, sdk_pow, sdk_sinh, sdk_sin,
//  sdk_log, sdk_cos, sdk_atan2, sdk_fabs, sdk_floor, and (0101) sdk_ssum, sdk_smax: the sum and the maximum over the
//  lanes of a SIMD group (MSL simd_sum, simd_max; C++: the value, one lane), sdk_sbar: a barrier of the SIMD group for
//  the threadgroup memory.
//
//  Per cell: N[nbin] (direction fastest, as seastate_store), kc[nsig], depth. Directions periodic
//  (per = 1) or a compact sector (A 717, per = 0: no energy and no interaction beyond its ends, as
//  seastate_source::dia). Tables per frequency in fr (seastate_device::tables):
//      fr[l]         l = 0 .. nsig-1        sig dtheta dsig                      (moments)
//      fr[otps+l]    l = 0 .. lhi           2 pi sig; above the grid the tail: 2 pi sig_max fachfr^(l-nsig+1),
//                                           to be multiplied by N of the last frequency
//      fr[ors+l]     l = 0 .. nsig-1        1/(2 pi sig)
//      fr[oaf+l]     l = 0 .. nrow-1        f^11 C  (the centres of the interactions, nrow = nsig - ism1)
//      fr[omp+16 l+k]     k = 0 .. 7        cg2 c[k]: the gain of side bin k per d r of the centre (dia_mp)
//      fr[omp+16 l+8+k]   k = 0 .. 7        h[k]: the gain of the centre per rate, E and r of side bin k
//
//  sdk_moments   the integral parameters of a cell that the DIA needs (k_WAM, as seastate_source::
//                moments): the factor of its interactions, 0 without energy
//  The DIA of A 733 1 (seastate_source::dia):
//  sdk_sa_all    the interactions SA1, SA2 of a centre and their derivatives (8 floats) into a scratch array
//  sdk_gather    the transfer S = dN/dt of a bin and its diagonal derivative L = dS/dN from them
//  The conservative DIA of A 769 2 (seastate_source::dia_mp, modified Patankar):
//  sdk_mp_all    the transfer d and the rates |d|/E+ and |d|/E- of both halves of every centre (6 floats)
//  sdk_mp_gather the loss rate and the gain of a bin (the CPU code scatters them from the centres): as the
//                centre of two half-interactions, and as one of the eight side bins of sixteen others;
//                gonly = 0: the loss rate and the gain with ratios 1 (the first pass of dia_mp); gonly = 1: the
//                gain alone, with the ratios N_new/N of the bins in R (the second pass)
//  sdk_mp_ratio  the ratios of the second pass (Phase 29, seastate_implicit::cell): N* = (A + G)/(B + L) with
//                A = N_old/dt + P and B = 1/dt + D of the other source terms, r = (N/N*_last) N*/N with the
//                factor within 1/4 .. 4; N* is kept per slot of the solver (NS); a cell with slot -1 is left out
//
//  The other source terms (stage 2 of Dropbox Metal GPU/HANDOFF_11_SEASTATE_device.md; seastate_source::compute
//  without vegetation; ST4 in sds_wind, 0101), with sdt_par and the tables of seastate_device::terms:
//  sdt_rows      the row sum of a frequency of a cell (the sum over the directions, uniform directions)
//  sdt_cell      the integral parameters of a cell from its rows (seastate_source::moments, with the sig^-4 tail),
//                the maximum energy test (A 737 1), and per frequency the coefficients of the whitecapping (Komen,
//                van der Westhuysen, Phase 25 linearised), the bottom friction and the LTA triads; per cell the
//                breaking (Battjes-Janssen, Roelvink), the limiter of Hersbach and Janssen and the slot of the DIA
//                of A 769 2 (-1: no conservative DIA)
//  sdt_bins      for one direction of a cell all frequencies: wind input (linear, Komen, Yan), whitecapping,
//                breaking, the DIA transfers (A 733 1 with the limiters), triads, friction, the split into P and D,
//                written into the kept terms of the solver (seastate_implicit::source_cache); A 769 2: also
//                A = N_old/dt + P and B = 1/dt + D for sdk_mp_ratio
//  sdt_add       A 769 2: the gains of the second pass and the loss rates into the kept terms
//
//  Per cell inputs: N, N0 (A 769 2), kc, cg, depth, us (u*, cos and sin of the wind direction), cs (the slot of the
//  cell in the kept terms). Outputs per cell: cp (16 floats: 0 E_tot, 1 flags (1 filled, 2 triads acted), 2 u* f_ref
//  of A 769 1, 3 .. the scalars of the terms), rc (4 floats per frequency).
//
//  The sweeps (stage 3): sdw_solve solves one cell (a slot of the kept terms) and one frequency in the sweep of
//  quadrant q, as seastate_implicit::cell on its first-order path (implicit upwind, refraction, zero-gradient sides,
//  the kept P and D, the limiter and FLMAX bounds), on the spectra where the solver keeps them (the pool of
//  seastate_store; off: the offset of a slot). tab: cos, sin, cos and sin of the upper and of the lower theta faces,
//  rdth/wth and wth per direction; sig, dsig and the weight of a row in E_tot (the tail included) per frequency. The
//  cells of a diagonal of the quadrant (i + j constant in its sweep order) do not depend on each other: one dispatch
//  per diagonal gives the serial sweep. nb: W E S N per slot, >= 0 a slot, <= -3 the boundary spectrum -3-code, -2
//  the cell itself (a zero-gradient side, A 711 2), -1 none. dd: per slot d/dx and d/dy of the depth, 1/dx and 1/dy.
//  A diagonal: cnt cells from off in the list. act (P.act): per slot and frequency the change and the energy of the
//  quadrant (A 782) and the change of E_tot (A 737 1). P.snap: all quadrants at the same time, the inflow at
//  the theta ends of a quadrant from the spectrum of the cell before the sweep (Te, sdw_snap), so that the solves of
//  the quadrants of a cell do not read each other's bins.

#define SDK_DEVICE_SOURCE(...)                                               \
    static const char *const sdk_kernel_source = #__VA_ARGS__;               \
    namespace sdk_kern { __VA_ARGS__ }

#include <cmath>

namespace sdk_kern
{
    inline float sdk_sqrt(float x){return std::sqrt(x);}
    inline float sdk_exp(float x){return std::exp(x);}
    inline float sdk_max(float a, float b){return a>b ? a : b;}
    inline float sdk_min(float a, float b){return a<b ? a : b;}
    inline float sdk_tanh(float x){return std::tanh(x);}
    inline float sdk_pow(float x, float y){return std::pow(x,y);}
    inline float sdk_sinh(float x){return std::sinh(x);}
    inline float sdk_sin(float x){return std::sin(x);}
    // 0101 (ST4 on the device): the reference device runs a SIMD group as one lane over all directions (sdk_ssum and
    // sdk_smax the value itself)
    inline float sdk_log(float x){return std::log(x);}
    inline float sdk_cos(float x){return std::cos(x);}
    inline float sdk_atan2(float y, float x){return std::atan2(y,x);}
    inline float sdk_fabs(float x){return std::fabs(x);}
    inline float sdk_floor(float x){return std::floor(x);}
    inline float sdk_ssum(float x){return x;}
    inline float sdk_smax(float x){return x;}
    inline void sdk_sbar() {}
}

#define device
#define constant const
#define threadgroup

SDK_DEVICE_SOURCE(

struct sdk_par
{
    int ncell, nsig, ndir, nbin;
    int isp, isp1, ism, ism1;
    int idp, idp1, idm, idm1;
    int nrow, otps, ors, oaf;
    int cell0, gonly, omp, per;
    float awg[8];
    float swg[8];
    float dal1, dal2, dal3, grav4inv;
    float tail_e, tail_k, cs1, cs2;
    float cs3, padf0, padf1, padf2;
};

struct sdk_sa
{
    float s, dc, dp, dm;
};

inline int sdk_dir(const sdk_par P, int m)
{
    if(P.per!=0)
    return m<0 ? m+P.ndir : (m>=P.ndir ? m-P.ndir : m);

    return (m>=0 && m<P.ndir) ? m : -1;
}

inline float sdk_e(const sdk_par P, const device float *N, const device float *fr, int l, int m)
{
    if(l<0)
    return 0.0f;

    const int mm = sdk_dir(P,m);

    if(mm<0)
    return 0.0f;

    const int lr = l<P.nsig ? l : P.nsig-1;
    return fr[P.otps+l]*N[lr*P.ndir + mm];
}

inline sdk_sa sdk_half(const sdk_par P, const device float *N, const device float *fr, float cons, int l, int m, int sg)
{
    sdk_sa r;
    r.s = 0.0f;
    r.dc = 0.0f;
    r.dp = 0.0f;
    r.dm = 0.0f;

    if(l<0)
    return r;

    const float e00 = sdk_e(P,N,fr,l,m);

    if(!(e00>0.0f))
    return r;

    const float ca = cons*fr[P.oaf+l];
    const int a1 = m + sg*P.idp1, a0 = m + sg*P.idp;
    const int b1 = m - sg*P.idm1, b0 = m - sg*P.idm;

    const float ep = P.awg[0]*sdk_e(P,N,fr,l+P.isp1,a1) + P.awg[1]*sdk_e(P,N,fr,l+P.isp1,a0)
                   + P.awg[2]*sdk_e(P,N,fr,l+P.isp,a1)  + P.awg[3]*sdk_e(P,N,fr,l+P.isp,a0);
    const float em = P.awg[4]*sdk_e(P,N,fr,l+P.ism1,b1) + P.awg[5]*sdk_e(P,N,fr,l+P.ism1,b0)
                   + P.awg[6]*sdk_e(P,N,fr,l+P.ism,b1)  + P.awg[7]*sdk_e(P,N,fr,l+P.ism,b0);

    const float factor = ca*e00;
    const float saa = e00*(ep*P.dal1 + em*P.dal2);
    const float sab = saa - ep*em*P.dal3;

    r.s = factor*sab;
    r.dc = ca*(saa + sab);
    r.dp = factor*(P.dal1*e00 - P.dal3*em);
    r.dm = factor*(P.dal2*e00 - P.dal3*ep);
    return r;
}

inline int sdk_row(const sdk_par P, int k)
{
    return k<2 ? P.isp1 : (k<4 ? P.isp : (k<6 ? P.ism1 : P.ism));
}

inline int sdk_off(const sdk_par P, int k)
{
    return k<4 ? ((k&1)!=0 ? P.idp : P.idp1) : ((k&1)!=0 ? P.idm : P.idm1);
}

inline void sdk_moments(const sdk_par P, int c, const device float *Nall, const device float *fr,
                        const device float *kc, const device float *depth, device float *cons)
{
    const device float *N = Nall + c*P.nbin;
    const device float *k = kc + c*P.nsig;
    float etot = 0.0f, edrk = 0.0f, elast = 0.0f;

    for(int l=0; l<P.nsig; ++l)
    {
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
    const device float *Nl = N + l*P.ndir;
    int m = 0;

        for(; m+4<=P.ndir; m+=4)
        {
        s0 += Nl[m];
        s1 += Nl[m+1];
        s2 += Nl[m+2];
        s3 += Nl[m+3];
        }
        for(; m<P.ndir; ++m)
        s0 += Nl[m];

    const float el = ((s0+s1)+(s2+s3))*fr[l];
    etot += el;
    edrk += el/sdk_sqrt(sdk_max(k[l],1.0e-12f));
    elast = el;
    }

    etot += elast*P.tail_e;
    edrk += elast*P.tail_k/sdk_sqrt(sdk_max(k[P.nsig-1],1.0e-12f));

    float cn = 0.0f;

    if(etot>0.0f && edrk>0.0f)
    {
    const float km = (etot/edrk)*(etot/edrk);
    const float x = sdk_max(0.75f*depth[c]*km,0.5f);
    cn = P.grav4inv*(1.0f + P.cs1/x*(1.0f - P.cs2*x)*sdk_exp(P.cs3*x));
    }

    cons[c] = cn;
}

inline void sdk_sa_all(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *fr,
                       const device float *cons, device float *W)
{
    const int c = P.cell0 + cb;
    const device float *N = Nall + c*P.nbin;
    const float cn = cons[c];
    const int q = ((cb*P.nrow + l)*P.ndir + m)*8;

    const sdk_sa c1 = sdk_half(P,N,fr,cn,l,m,1);
    const sdk_sa c2 = sdk_half(P,N,fr,cn,l,m,-1);

    W[q]   = c1.s;
    W[q+1] = c1.dc;
    W[q+2] = c1.dp;
    W[q+3] = c1.dm;
    W[q+4] = c2.s;
    W[q+5] = c2.dc;
    W[q+6] = c2.dp;
    W[q+7] = c2.dm;
}

inline void sdk_gather(const sdk_par P, int m, int l, int cb, const device float *fr,
                       const device float *W, device float *Sout, device float *Lout)
{
    const int c = P.cell0 + cb;
    const device float *Wc = W + cb*P.nrow*P.ndir*8;
    const int q0 = (l*P.ndir + m)*8;

    float sE = -2.0f*(Wc[q0] + Wc[q0+4]);
    float lv = -2.0f*(Wc[q0+1] + Wc[q0+5]);

    for(int k=0; k<8; ++k)
    {
    const int lr = l - sdk_row(P,k);

        if(lr>=0)
        {
        const int d = k<4 ? -sdk_off(P,k) : sdk_off(P,k);
        const int ma = sdk_dir(P,m+d), mb = sdk_dir(P,m-d);
        const int o = k<4 ? 2 : 3;

            if(ma>=0)
            {
            const int qa = (lr*P.ndir + ma)*8;
            sE += P.awg[k]*Wc[qa];
            lv += P.swg[k]*Wc[qa+o];
            }

            if(mb>=0)
            {
            const int qb = (lr*P.ndir + mb)*8 + 4;
            sE += P.awg[k]*Wc[qb];
            lv += P.swg[k]*Wc[qb+o];
            }
        }
    }

    const int q = c*P.nbin + l*P.ndir + m;
    Sout[q] = sE*fr[P.ors+l];
    Lout[q] = lv;
}

struct sdk_mp
{
    float s, ap, am;
};

inline sdk_mp sdk_mp_half(const sdk_par P, const device float *N, const device float *fr, float cons, int l, int m, int sg)
{
    sdk_mp r;
    r.s = 0.0f;
    r.ap = 0.0f;
    r.am = 0.0f;

    if(l<0)
    return r;

    const float e00 = sdk_e(P,N,fr,l,m);

    if(!(e00>0.0f))
    return r;

    const float ca = cons*fr[P.oaf+l];
    const int a1 = m + sg*P.idp1, a0 = m + sg*P.idp;
    const int b1 = m - sg*P.idm1, b0 = m - sg*P.idm;

    const float ep = P.awg[0]*sdk_e(P,N,fr,l+P.isp1,a1) + P.awg[1]*sdk_e(P,N,fr,l+P.isp1,a0)
                   + P.awg[2]*sdk_e(P,N,fr,l+P.isp,a1)  + P.awg[3]*sdk_e(P,N,fr,l+P.isp,a0);
    const float em = P.awg[4]*sdk_e(P,N,fr,l+P.ism1,b1) + P.awg[5]*sdk_e(P,N,fr,l+P.ism1,b0)
                   + P.awg[6]*sdk_e(P,N,fr,l+P.ism,b1)  + P.awg[7]*sdk_e(P,N,fr,l+P.ism,b0);

    const float saa = e00*(ep*P.dal1 + em*P.dal2);
    const float s = ca*e00*(saa - ep*em*P.dal3);
    const float dm = s<0.0f ? -s : 0.0f;

    r.s = s;
    r.ap = ep>0.0f ? dm/ep : 0.0f;
    r.am = em>0.0f ? dm/em : 0.0f;
    return r;
}

inline void sdk_mp_all(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *fr,
                       const device float *cons, device float *W)
{
    const int c = P.cell0 + cb;
    const device float *N = Nall + c*P.nbin;
    const float cn = cons[c];
    const int q = ((cb*P.nrow + l)*P.ndir + m)*6;

    const sdk_mp c1 = sdk_mp_half(P,N,fr,cn,l,m,1);
    const sdk_mp c2 = sdk_mp_half(P,N,fr,cn,l,m,-1);

    W[q]   = c1.s;
    W[q+1] = c1.ap;
    W[q+2] = c1.am;
    W[q+3] = c2.s;
    W[q+4] = c2.ap;
    W[q+5] = c2.am;
}

inline void sdk_mp_gather(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *fr,
                          const device float *W, const device float *Rall, device float *Gout, device float *Lout)
{
    const int c = P.cell0 + cb;
    const device float *N = Nall + c*P.nbin;
    const device float *R = Rall + c*P.nbin;
    const device float *Wc = W + cb*P.nrow*P.ndir*6;
    const int q0 = (l*P.ndir + m)*6;
    const float ec = sdk_e(P,N,fr,l,m);
    float g = 0.0f, lv = 0.0f;

    for(int h=0; h<2; ++h)
    {
    const int sg = 1 - 2*h;
    const float s = Wc[q0+3*h];

        if(s>0.0f && ec>0.0f)
        lv += 2.0f*s/ec;

        if(s<0.0f)
        for(int k=0; k<8; ++k)
        {
        const int ls = l + sdk_row(P,k);

            if(ls>=0 && ls<P.nsig)
            {
            const int ms = sdk_dir(P,m + (k<4 ? sg : -sg)*sdk_off(P,k));

                if(ms>=0)
                g += Wc[q0+3*h+(k<4 ? 1 : 2)]*fr[P.omp+16*l+8+k]*sdk_e(P,N,fr,ls,ms)*(P.gonly!=0 ? R[ls*P.ndir+ms] : 1.0f);
            }
        }

        for(int k=0; k<8; ++k)
        {
        const int lc = l - sdk_row(P,k);

            if(lc>=0)
            {
            const int mc = sdk_dir(P,m - (k<4 ? sg : -sg)*sdk_off(P,k));

                if(mc>=0)
                {
                const int qc = (lc*P.ndir + mc)*6 + 3*h;
                const float sc = Wc[qc];

                lv += Wc[qc+(k<4 ? 1 : 2)];

                    if(sc>0.0f && lc<P.nsig)
                    g += fr[P.omp+16*lc+k]*sc*(P.gonly!=0 ? R[lc*P.ndir+mc] : 1.0f);
                }
            }
        }
    }

    const int q = c*P.nbin + l*P.ndir + m;
    Gout[q] = g;

    if(P.gonly==0)
    Lout[q] = lv;
}

inline void sdk_mp_ratio(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *A,
                         const device float *B, const device float *G, const device float *L, const device int *slot,
                         device float *NS, device float *R)
{
    const int c = P.cell0 + cb;
    const int q = c*P.nbin + l*P.ndir + m;
    const int s = slot[c];

    if(s<0)
    {
    R[q] = 1.0f;
    return;
    }

    const float n = Nall[q];
    const float den = B[q] + L[q];
    const float nstar = den>0.0f ? (A[q] + G[q])/den : n;
    const int qs = s*P.nbin + l*P.ndir + m;
    float r = 1.0f;

    if(n>0.0f)
    {
    const float old = NS[qs];
    float cf = 1.0f;

        if(old>0.0f)
        {
        cf = n/old;
        cf = cf<0.25f ? 0.25f : (cf>4.0f ? 4.0f : cf);
        }

    r = cf*nstar/n;
    }

    NS[qs] = nstar;
    R[q] = r;
}

struct sdt_par
{
    int ncell, nsig, ndir, nbin;
    int width, wind, komen, westh;
    int wcn, brk, emax, fric;
    int tri, mp, lim1, dia;
    int tsm, tsm1, tsp, tsp1;
    int osig, odsig, ocos, osin;
    float alin, rho, cds2, br;
    float alpha, gamma, nroel, cb;
    float alphaEB, cutfr, urcrit, urslim;
    float grav, pi, rdt, f0;
    float twm, twm1, twp, twp1;
    float dtheta, te1, te0, te2;
    float tek, padf0, padf1, padf2;
    int pool, st4, brkn, padi2;             // pool 1: the spectra and N_old of a cell read from the pools (sdt_nb); 2 (0096):
                                            // the spectra from the quadrant blocks of the sweeps (no N_old); st4 (0101): the
                                            // terms of ST4 (A 732 3, 4) on the device (sds_wind before sdt_cell, sdt_bins)
    int wa, wn, jit, padw1;                 // 0104: wn > 0: only the kept terms of the directions wa .. wa + wn - 1 written
                                            // (a cell scaled in a later quadrant, the DIA of A 769 2 over all directions)
                                            // 0107: jit: no kept terms, the sweeps evaluate P and D of their rows (sdw_jrow)
};

inline bool sdt_kw(const sdt_par P, int m)
{
    return P.wn<=0 || (m>=P.wa && m<P.wa+P.wn);
}

// the spectrum of cell c: in the pools (off[cs[c]], with P.pool) or in the fill arrays (c nbin); 0096: in the quadrant
// blocks of the sweeps (P.pool 2: slot cs[c], nbin floats a slot)
inline long sdt_nb(const sdt_par P, int c, const device int *cs, const device int *off)
{
    return P.pool==2 ? long(cs[c])*long(P.nbin) : (P.pool!=0 ? long(off[cs[c]]) : long(c)*long(P.nbin));
}

// 0096: bin (l,m) of a spectrum the fill reads is at sdt_i0 + l sdt_st: rows of ndir, or (P.pool 2) the quadrant blocks
// of the sweeps (tab of the sweeps: after its 8 ndir + 3 nsig entries per direction the offset of its first frequency
// and the width of its quadrant, as sdw_qi)
inline int sdt_i0(const sdt_par P, const device float *qt, int m)
{
    return P.pool==2 ? int(qt[8*P.ndir + 3*P.nsig + m]) : m;
}

inline int sdt_st(const sdt_par P, const device float *qt, int m)
{
    return P.pool==2 ? int(qt[9*P.ndir + 3*P.nsig + m]) : P.ndir;
}

// stage 3: the inputs of the fill of cell c (slot cs[c]) taken on the device from the pools of the solver and the
// arrays of the sweeps (one bin b per work item; b < nsig also k and c_g): no copies by the CPU
inline void sdt_gather(const sdt_par P, int c, int b, const device int *cs, const device float *Np, const device float *N0p,
                       const device int *off, const device int *off0, const device float *swk, const device float *swcg,
                       device float *N, device float *N0, device float *kc, device float *cg)
{
    const int s = cs[c];
        if(P.pool==0)
        {
        N[c*P.nbin + b] = Np[off[s] + b];
        if(P.mp!=0)
        N0[c*P.nbin + b] = N0p[off0[s] + b];
        }
        if(b<P.nsig)
        {
        kc[c*P.nsig + b] = swk[s*P.nsig + b];
        cg[c*P.nsig + b] = swcg[s*P.nsig + b];
        }
}

inline void sdt_rows(const sdt_par P, int c, int l, const device float *Nall, const device int *cs, const device int *off,
                     const device float *qt, device float *rows)
{
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
    int m = 0;

    // 0096: from the quadrant blocks (the same sums in the same order)
    if(P.pool==2)
    {
    const device float *Nc = Nall + sdt_nb(P,c,cs,off);
        for(; m+4<=P.ndir; m+=4)
        {
        s0 += Nc[sdt_i0(P,qt,m) + l*sdt_st(P,qt,m)];
        s1 += Nc[sdt_i0(P,qt,m+1) + l*sdt_st(P,qt,m+1)];
        s2 += Nc[sdt_i0(P,qt,m+2) + l*sdt_st(P,qt,m+2)];
        s3 += Nc[sdt_i0(P,qt,m+3) + l*sdt_st(P,qt,m+3)];
        }
        for(; m<P.ndir; ++m)
        s0 += Nc[sdt_i0(P,qt,m) + l*sdt_st(P,qt,m)];
    rows[c*P.nsig + l] = (s0+s1)+(s2+s3);
    return;
    }

    const device float *Nl = Nall + sdt_nb(P,c,cs,off) + l*P.ndir;
    for(; m+4<=P.ndir; m+=4)
    {
    s0 += Nl[m];
    s1 += Nl[m+1];
    s2 += Nl[m+2];
    s3 += Nl[m+3];
    }
    for(; m<P.ndir; ++m)
    s0 += Nl[m];

    rows[c*P.nsig + l] = (s0+s1)+(s2+s3);
}

// 0106: the rows of cell c from the sums of the quadrant blocks (sdw_rsum), with P.pool 2
inline void sdt_rsrows(const sdt_par P, int c, int l, const device int *cs, const device float *rs, device float *rows)
{
    const device float *r = rs + (cs[c]*P.nsig + l)*4;
    rows[c*P.nsig + l] = (r[0]+r[1])+(r[2]+r[3]);
}

inline float sdt_qb(float Hrms, float Hm)
{
    const float b = (Hm>0.0f && Hrms>=0.0f) ? Hrms/Hm : 0.0f;

    if(b<=0.2f)
    return 0.0f;

    if(b>=1.0f)
    return 1.0f;

    const float q0 = (b<=0.5f) ? 0.0f : (2.0f*b-1.0f)*(2.0f*b-1.0f);
    const float b2 = b*b;
    const float z = sdk_exp((q0-1.0f)/b2);

    return q0 - b2*(q0-z)/(b2-z);
}

// (0107: sdt_cellq writes the 16 floats of the cell to q and the 4 per frequency to r; sdt_cell to those of cell c)
inline void sdt_cellq(const sdt_par P, int c, const device float *rows, const device float *kc, const device float *cg,
                      const device float *depth, const device float *us, const device int *cs, const device float *tf,
                      device float *q, device float *r, device int *slot, const device float *s4)
{
    const device float *row = rows + c*P.nsig;
    const device float *k = kc + c*P.nsig;
    const device float *cgc = cg + c*P.nsig;
    const device float *sig = tf + P.osig;
    const device float *dsig = tf + P.odsig;
    const float d = depth[c];
    const float ust = us[3*c];
    float etot = 0.0f, actot = 0.0f, etot1 = 0.0f, edrk = 0.0f, elast = 0.0f;

    for(int l=0; l<P.nsig; ++l)
    {
    const float el = row[l]*sig[l]*P.dtheta;
    const float ds = dsig[l];
    etot += el*ds;
    actot += el/sig[l]*ds;
    etot1 += el*sig[l]*ds;
    edrk += el/sdk_sqrt(sdk_max(k[l],1.0e-12f))*ds;
    elast = el;
    }

    if(P.nsig>1)
    {
    etot += elast*P.te1;
    actot += elast*P.te0;
    etot1 += elast*P.te2;
    edrk += elast*P.tek/sdk_sqrt(sdk_max(k[P.nsig-1],1.0e-12f));
    }

    float s01 = 0.0f, s_10 = 0.0f, km = 0.0f, urs = 0.0f;

    if(etot>0.0f)
    {
    s01 = etot1/etot;
    s_10 = etot/actot;
    km = (etot/edrk)*(etot/edrk);
    if(d>0.0f)
    urs = P.grav*4.0f*sdk_sqrt(etot)/(2.0f*sdk_sqrt(2.0f)*s01*s01*d*d);
    }

    int cap = 0;
    if(P.emax!=0 && P.brk==1 && d>0.0f)
    {
    const float hm = P.gamma*d;
    cap = (etot>0.25f*hm*hm) ? 1 : 0;
    }

    for(int l=0; l<P.nsig; ++l)
    {
    r[4*l] = 0.0f;
    r[4*l+1] = 0.0f;
    r[4*l+2] = 0.0f;
    r[4*l+3] = 0.0f;
    }

    // whitecapping: per frequency the addition to D (0) and the coefficient of N in P (1)
    if(etot>0.0f && P.westh!=0 && km>0.0f)
    {
    const float stp = km*sdk_sqrt(etot)/sdk_sqrt(3.02e-3f);
    const float ck = 3.0e-5f*stp*stp*stp*stp;

        for(int l=0; l<P.nsig; ++l)
        {
        const float sg = sig[l], kl = k[l];
        const float El = row[l]*sg*P.dtheta;
        const float B = cgc[l]*kl*kl*kl*El;
        const float th = sdk_tanh(10.0f*(sdk_sqrt(B/P.br) - 1.0f));
        const float fbr = 0.5f*(1.0f + th);
        const float pp = 3.0f + sdk_tanh(25.76f*(ust*kl/sg - 0.1f));
        const float fac1 = sdk_pow(B/P.br,0.5f*pp), fac2 = sdk_sqrt(P.grav*kl);
        const float wb = fbr*P.cds2*fac1*sdk_pow(fac2/sg,0.5f*pp-1.0f)*fac2;
        const float wn = (1.0f-fbr)*ck*s_10*(kl/km);
        float wq = 0.0f;

            if(P.wcn!=0)
            {
            const float bdf = 2.5f*(1.0f - th*th)*sdk_sqrt(B/P.br);
            const float base = (fbr>0.0f) ? wb/fbr : 0.0f;
            wq = sdk_max(0.0f,0.5f*pp*wb + bdf*base + 2.0f*wn - ((1.0f-fbr)>0.0f ? bdf*wn/(1.0f-fbr) : 0.0f));
            }

        r[4*l] = wb + wn + wq;
        r[4*l+1] = wq;
        }
    }
    else if(etot>0.0f && P.komen!=0 && km>0.0f)
    {
    const float stp = km*sdk_sqrt(etot)/sdk_sqrt(3.02e-3f);
    const float ck = 2.36e-5f*stp*stp*stp*stp;

        for(int l=0; l<P.nsig; ++l)
        {
        const float rr = k[l]/km;
        const float w = ck*rr*s_10*rr;
        r[4*l] = P.wcn!=0 ? 3.0f*w : w;
        r[4*l+1] = P.wcn!=0 ? 2.0f*w : 0.0f;
        }
    }

    // bottom friction (2)
    if(P.fric!=0 && d>0.0f)
    for(int l=0; l<P.nsig; ++l)
    {
    const float kd = sdk_min(30.0f,k[l]*d);
    const float sv = sig[l]/sdk_sinh(kd);
    r[4*l+2] = P.cb/(P.grav*P.grav)*sv*sv;
    }

    // LTA triads: the interaction coefficient (3) up to ismax
    int ismax = -1;
    float sinbph = 0.0f;
    if(etot>0.0f && P.tri!=0 && urs>=P.urslim && d>0.0f && s01>0.0f)
    {
    const float biph = 0.5f*P.pi*(sdk_tanh(P.urcrit/urs) - 1.0f);
    sinbph = sdk_sin(-biph);

        for(int l=0; l<P.nsig; ++l)
        if(sig[l]<P.cutfr*s01)
        ismax = l;

    const float d2 = d*d, d3 = d2*d;

        for(int l=0; l<=ismax; ++l)
        if(l+P.tsm1>=0)
        {
        const float w0 = sig[l], wn0 = k[l];
        const float wm = P.twm*sig[l+P.tsm1] + P.twm1*sig[l+P.tsm];
        const float wnm = P.twm*k[l+P.tsm1] + P.twm1*k[l+P.tsm];

            if(wnm<=0.0f || wn0<=0.0f)
            continue;

        const float c0 = w0/wn0;
        const float R = (0.5f + wm*wm/(P.grav*d*wnm*wnm))*(2.0f*wnm)*(2.0f*wnm);
        const float Sd = (-2.0f/P.grav)*(P.grav*d*wn0 + 2.0f/15.0f*P.grav*d3*wn0*wn0*wn0 - 2.0f/5.0f*d2*wn0*w0*w0);

            if(Sd==0.0f)
            continue;

        const float J = R/Sd;
        r[4*l+3] = P.alphaEB*cgc[l]*c0*J*J*sinbph;
        }
    }

    // depth-induced breaking: Roelvink (D 3), Battjes-Janssen (ws 4, sbrd 5)
    float brk = 0.0f, ws = 0.0f, sbrd = 0.0f;
    if(etot>0.0f && P.brk==2 && d>0.0f)
    {
    const float H = sdk_sqrt(8.0f*etot);
    const float arg = sdk_pow(H/(P.gamma*d),P.nroel);
    const float qb = sdk_min(1.0f,1.0f-sdk_exp(-sdk_min(arg,100.0f)));
    brk = 2.0f*P.alpha*P.f0*qb*H/d;
    }
    else if(etot>0.0f && P.brk==1 && d>0.0f)
    {
    const float Hm = P.gamma*d;
    const float bb = 8.0f*etot/(Hm*Hm);
    const float qb = sdt_qb(sdk_sqrt(8.0f*etot),Hm);
    ws = (bb<1.0f) ? P.alpha/P.pi*qb*s01/bb : P.alpha/P.pi*s01;
    // brkn (0103, A 767 1): above full breaking the slope of just below it (seastate_source::compute)
    sbrd = (bb<1.0f && bb-qb>1.0e-12f) ? ws*(1.0f-qb)/(bb-qb) : (P.brkn!=0 ? 2.0f*ws : 0.0f);
    }

    // A 769 1: u* f_ref (0101, ST4: u* of sds_wind, f_ref the larger of its mean frequencies f_m and f_m,ws)
    float hj = 0.0f;
    if(P.lim1!=0)
    {
    const float fref = P.st4!=0 ? sdk_max(s4[16*c+12],s4[16*c+13]) : s_10/(2.0f*P.pi);
    hj = (ust>0.0f && fref>0.0f) ? ust*fref : 0.0f;
    }

    q[0] = etot;
    q[1] = (cap!=0 ? 0.0f : 1.0f) + ((P.tri!=0 && urs>=P.urslim) ? 2.0f : 0.0f);
    q[2] = hj;
    q[3] = brk;
    q[4] = ws;
    q[5] = sbrd;
    q[6] = float(ismax);
    q[7] = etot>0.0f ? 1.0f : 0.0f;
    // 0106: the factor of the interactions of the DIA (as sdk_moments)
    const float xk = sdk_max(0.75f*d*km,0.5f);
    q[8] = ((P.mp!=0 || P.dia!=0) && km>0.0f) ? (1.0f + 5.5f/xk*(1.0f - 0.833f*xk)*sdk_exp(-1.25f*xk))/(P.grav*P.grav*P.grav*P.grav) : 0.0f;
    q[15] = 1.0f;                           // 0103: 1 over the scaling to the maximum energy (sdc_unscale)

    if(P.mp!=0)
    slot[c] = (cap==0 && etot>0.0f) ? cs[c] : -1;
}

inline void sdt_cell(const sdt_par P, int c, const device float *rows, const device float *kc, const device float *cg,
                     const device float *depth, const device float *us, const device int *cs, const device float *tf,
                     device float *cp, device float *rc, device int *slot, const device float *s4)
{
    sdt_cellq(P,c,rows,kc,cg,depth,us,cs,tf,cp + c*16,rc + c*P.nsig*4,slot,s4);
}

inline float sdt_sal(const sdt_par P, int l, int ismax, const device float *N, const device float *sig,
                     const device float *r, int i0, int st)
{
    if(l>ismax || l+P.tsm1<0 || l>=P.nsig)
    return 0.0f;

    const float e0 = 2.0f*P.pi*sig[l]*N[i0 + l*st];
    const float em = P.twm*2.0f*P.pi*sig[l+P.tsm1]*N[i0 + (l+P.tsm1)*st] + P.twm1*2.0f*P.pi*sig[l+P.tsm]*N[i0 + (l+P.tsm)*st];

    return sdk_max(0.0f,r[4*l+3]*(em*(em-e0) - e0*em));
}

inline void sdt_bins(const sdt_par P, int c, int m, const device float *Nall, const device float *N0all,
                     const device int *off, const device int *off0,
                     const device float *kc, const device float *us, const device int *cs, const device float *tf,
                     const device int *col, const device float *cp, const device float *rc, const device float *Sd,
                     const device float *Ld, const device float *qt, device float *kept, device float *A, device float *B)
{
    const device float *N = Nall + sdt_nb(P,c,cs,off);
    const device float *N0 = N0all + (P.pool==2 ? long(cs[c])*long(P.nbin) : (P.pool!=0 ? long(off0[cs[c]]) : long(c)*long(P.nbin)));
    const device float *k = kc + c*P.nsig;
    const device float *sig = tf + P.osig;
    const device float *q = cp + c*16;
    const device float *r = rc + c*P.nsig*4;
    const float ust = us[3*c], cw = us[3*c+1], sw = us[3*c+2];
    const float cosdif = tf[P.ocos+m]*cw + tf[P.osin+m]*sw;
    const int filled = (int(q[1])&1)!=0 ? 1 : 0;
    const int energy = q[7]>0.0f ? 1 : 0;
    const int ismax = int(q[6]);
    const int cl = col[m], cn = col[P.ndir + m];
    const float spm = ust>0.0f ? P.grav/(28.0f*ust) : 0.0f;
    const float ta = P.alin/(P.grav*P.grav*2.0f*P.pi);
    device float *kp = kept + long(cs[c])*long(2*P.nsig*P.width);

    const int i0 = sdt_i0(P,qt,m), st = sdt_st(P,qt,m);
    for(int l=0; l<P.nsig; ++l)
    {
    const int b = l*P.ndir + m;
    const float v = N[i0 + l*st], sg = sig[l];
    // 0101: the terms of ST4 (wind input, swell damping, whitecapping) are in the kept terms already (sds_wind)
    float p = (P.st4!=0 && cl>=0) ? kp[cl + l*cn] : 0.0f;
    float dd = (P.st4!=0 && cl>=0) ? kp[cl + (P.nsig + l)*cn] : 0.0f;
    float s = 0.0f, lv = 0.0f;

        // wind input
        if(P.wind!=0 && ust>0.0f)
        {
        const float argu = sdk_min(2.0f,spm/sg);
        const float filter = sdk_exp(-argu*argu*argu*argu);
        const float freq = sg/(2.0f*P.pi);
        const float reduc = (freq>1.0f) ? 1.0f/(freq*freq*freq) : 1.0f;
        const float cinv = k[l]/sg;

            if(P.alin>0.0f && cosdif>0.0f && sg>=0.7f*spm)
            {
            const float t = ust*cosdif;
            p += reduc*ta/sg*t*t*t*t*filter;
            }

            if(P.komen!=0 && P.westh==0)
            p += sdk_max(0.0f,0.25f*P.rho*(28.0f*ust*cinv*cosdif - 1.0f))*sg*v;

            if(P.westh!=0)
            {
            const float u = ust*cinv;
            const float yan = (0.04f*u*u + 0.00552f*u + 0.000052f)*cosdif - 0.000302f;
            p += sdk_max(0.0f,yan*sg)*v;
            }
        }

        if(energy!=0)
        {
        // whitecapping
        dd += r[4*l];
        p += q[15]*r[4*l+1]*v;

        // breaking
        dd += q[3];
        dd += q[4] + q[5];
        p += q[15]*q[5]*v;

        // the DIA transfers (not A 769 2)
            if(P.dia!=0 && P.mp==0)
            {
            s += Sd[c*P.nbin + b];
            lv += Ld[c*P.nbin + b];
            }

            // triads
            if(ismax>=0)
            {
            const float stri = sdt_sal(P,l,ismax,N,sig,r,i0,st) - 2.0f*(P.twp*sdt_sal(P,l+P.tsp1,ismax,N,sig,r,i0,st)
                             + P.twp1*sdt_sal(P,l+P.tsp,ismax,N,sig,r,i0,st));
            s += stri/(2.0f*P.pi*sg);
            }
        }

    // friction
    dd += r[4*l+2];

    // the split
    const float neg = (s<0.0f && v>0.0f) ? -s/v : 0.0f;
    const float ln = lv<0.0f ? lv : 0.0f;
    p += (s>0.0f ? s : 0.0f) - ln*v;
    dd += neg - ln;

        if(filled!=0 && cl>=0 && sdt_kw(P,m))
        {
        kp[cl + l*cn] = p;
        kp[cl + (P.nsig + l)*cn] = dd;
        }

        if(P.mp!=0)
        {
        const int qb = c*P.nbin + b;
        A[qb] = cl>=0 ? P.rdt*N0[i0 + l*st] + p : 0.0f;
        B[qb] = cl>=0 ? P.rdt + dd : 1.0f;
        }
    }
}

// 0101: the source terms of Ardhuin et al. (2010) and Janssen and Bidlot (2023) (A 732 3, 4; seastate_st4, ecWAM IPHYS
// 1) on the device: sds_wind evaluates one cell as seastate_st4::wind and add do (u* and the wave stress from the fixed
// point or, A 768 1, from the state of the last time step; the growth rates with the sheltering, the swell damping,
// the saturation-based whitecapping) and writes the terms into the kept terms of the slot (P = gamma N, D = swell
// damping + whitecapping), before sdt_cell and sdt_bins add the other terms. One SIMD group per cell: the lanes share
// the directions (m = lane, lane + W, ...), the sums over the directions are sdk_ssum (the same value on every lane),
// the scalar parts (TAUT_Z0, the tail stress, the frequency loop of the sheltering) run on every lane alike. On the
// reference device one lane (W = 1) does it all, in the order of seastate_st4. Single precision.
//   S: the constants (sds_par, seastate_device::st4_tables), st the tables: per frequency (ofr) sig, f, DFIM,
//   RHOWG_DFIM; per direction (odir) cos, sin; the saturation integral (osat): per direction nw indices (as floats, -1
//   none) then nw weights; the gravity-capillary waves (ogc, A 732 4): xk, 1/xk, omega, 1/c, omega/xk^3, c^2/sqrt(vg),
//   (1/xk)/(c^2/sqrt(vg)), omega^3/(g xk), DELKCC_GC_NS, DELKCC_OMXKM3_GC (nwgc each); SWELLFT (oswt, 0..200); the
//   weights of TAU_PHI_HF (ohf, 19)
//   per cell s4 (16 floats): in 0 U10, 1 the direction of the wind, 2 lagged (A 768 1), 3 tau_w, 4 its direction, 5 u*
//   of the last time step; out 6 calm (no wind input), 8 u*, 9 z0, 10 tau_w, 11 its direction, 12 f_m, 13 f_m,ws, 14 the
//   first frequency of the diagnostic tail (nsig: none), 15 the iterations of the fixed point; us[3c] = u* (the linear
//   growth and A 769 1 of sdt_cell, sdt_bins); stail[slot] the first frequency of the tail (the sweeps)
//   tg (sds_floats): 3 nsig floats per cell (the stress of the input per frequency, x and y, and the wind-sea sums), then
//   the saturation of a frequency (ndir), its row with nsat directions more on both sides (ndir + 2 nsat) and the nsat+1
//   weights of the saturation integral (the same for every direction)
//   0103, no work where the terms are zero: the sums of the input over the downwind directions only (sds_win: one pass
//   of 32 lanes for up to about 54 directions), none for a frequency without input in any direction (kappa/(u*/c + z_alp)
//   + ln(k z0) >= 0) or without energy; no saturation integral where the energy of the frequency cannot reach the
//   threshold; the direction of the sheltered stress by its components (no atan2, sin, cos per frequency)

struct sds_par
{
    int ncell, nsig, ndir, nbin;
    int gc, normagam, shelter, swell;
    int tail, capchnk, maxit, nsat;
    int nw, nwgc, ofr, odir;
    int osat, ogc, oswt, ohf;
    int wind, wa, wb, full;                 // wa, wb: the directions whose kept terms are written; full: the whole circle
    float satw, spad0, spad1, spad2;        // satw: the largest weight of the saturation integral
    float betamax, zalp, alpha, alphamin;
    float chnkmin_u, tauwshelter, swellf4, swellf7;
    float z0rat, z0tubmax, tailfactor, tailfactor_pm;
    float rhoa, rhow, nu, sdsbr;
    float ssdsc2, ssdsc4, ssdsc6, dthrn_a;
    float dthrn_u, rn1_rn, delta_theta_rn, ang_gc_a;
    float ang_gc_b, ang_gc_c, tol, alphapmax;
    float grav, rnum, raorw, constn;
    float bmaxokap, gamnconst, x0tauhf, sqrtgosurft;
    float xlogkratiom1_gc, dtheta, lratio, pi;
};

struct sds_tz
{
    float us, z0, z0b, chr;
};

struct sds_sw
{
    float temp2, pturb, pvisc, pad;
};

inline int sds_nint(float x)
{
    return x>=0.0f ? int(sdk_floor(x+0.5f)) : -int(sdk_floor(-x+0.5f));
}

inline float sds_N(const sdt_par T, const device float *Nc, const device float *qt, int l, int m)
{
    return Nc[sdt_i0(T,qt,m) + l*sdt_st(T,qt,m)];
}

inline float sds_chnkmin(const sds_par S, float u10)
{
    return S.alphamin + (S.alpha-S.alphamin)*0.5f*(1.0f - sdk_tanh(u10-S.chnkmin_u));
}

inline float sds_cdm(float u)
{
    return sdk_max(sdk_min(0.0006f+0.00008f*u,0.001f+0.0018f*sdk_exp(-0.05f*(u-33.0f))),0.001f);
}

// NS_GC
inline int sds_ns_gc(const sds_par S, const device float *st, float ustar)
{
    const float xks = S.sqrtgosurft/(1.48f + 2.05f*ustar);
    const int i = int(sdk_log(sdk_max(xks*st[S.ogc + S.nwgc],1.0f))*S.xlogkratiom1_gc) + 1;
    return i<S.nwgc-1 ? i : S.nwgc-1;
}

// STRESS_GC (the gravity-capillary wave numbers shared by the lanes)
inline float sds_stress_gc(const sds_par S, const device float *st, float ang, float ustar, float zz0, float z0min, float hp,
                           float rf, int lane, int W)
{
    const int ns = sds_ns_gc(S,st,ustar);
    const int n = S.nwgc;
    const device float *xk = st + S.ogc, *cm = st + S.ogc + 3*n, *omxkm3 = st + S.ogc + 4*n, *c2v = st + S.ogc + 5*n;
    const device float *xkv = st + S.ogc + 6*n, *om3 = st + S.ogc + 7*n, *dns = st + S.ogc + 8*n, *dom = st + S.ogc + 9*n;
    const float r = (ustar*(z0min/zz0));
    const float tauwcg_min = r*r;
    const float u2 = ustar*ustar;
    const float xlambda = 1.0f + 0.25f*sdk_tanh(4.0f*u2*u2);
    const float bk2 = S.betamax/(0.4f*0.4f);
    const float zabhrc = ang*bk2*hp*c2v[ns-1];
    const float cst = S.normagam!=0 ? rf*S.bmaxokap*hp*c2v[ns-1]/sdk_max(ustar,1.0e-6f) : 0.0f;
    const float llam = sdk_log(xlambda);
    float tauwcg = 0.0f;

    for(int i=ns-1+lane; i<n; i+=W)
    {
    const float x = ustar*cm[i];
    const float xlog = sdk_log(xk[i]*zz0) + 0.4f/(x + S.zalp);
    const float zlog = sdk_min(xlog-llam,0.0f);
    const float zlog2x = zlog*zlog*x;
    const float gw = zlog2x*zlog2x*sdk_exp(xlog)*om3[i];
    const float zn = cst*xkv[i]*gw;
    const float gn = (1.0f + S.rn1_rn*zn)/(1.0f + zn);
    tauwcg += (i==ns-1) ? gw*dns[i]*omxkm3[i]*gn : gw*dom[i]*gn;
    }
    tauwcg = sdk_ssum(tauwcg);

    return sdk_max(zabhrc*tauwcg,tauwcg_min);
}

// TAUT_Z0 with the gravity-capillary model (LLGCBZ0)
inline sds_tz sds_taut_gc(const sds_par S, const device float *st, int iusfg, float utop, float tauwact, int llcosdiff,
                          float ustar, float halp, float rnfac, int lane, int W)
{
    const int niter = 18;
    const float pmax = 0.99f, z0min = 0.000001f;
    const float gm1 = 1.0f/S.grav;
    const float rnukappam1 = 0.04f*S.nu/0.4f;
    const float pce_gc = iusfg!=0 ? 0.001f : 0.005f;
    const float alphaog = S.capchnk!=0 ? sds_chnkmin(S,utop)*gm1 : 0.0f;
    const float usmax = sdk_max(-0.21339f + 0.093698f*utop - 0.0020944f*utop*utop + 5.5091e-5f*utop*utop*utop,0.03f);
    const float tauweff = sdk_min(tauwact*(1.0f + 0.00001f),usmax*usmax);
    sds_tz r;
    r.us = ustar; r.z0 = 0.0f; r.z0b = 0.0f; r.chr = 0.0f;

    if(iusfg==0)
    {
    float cdfg;
        if(utop<1.0f)
        cdfg = 0.002f;
        else if(llcosdiff!=0)
        {
        const float ue = sdk_max(r.us,1.0e-6f);
        const float x = sdk_min(tauwact/(ue*ue),pmax);
        float zchar = sdk_min(S.alpha*gm1*r.us*r.us/sdk_sqrt(1.0f-x),0.05f*sdk_exp(-0.05f*(utop-35.0f)));
        zchar = sdk_min(zchar,0.11f);
        cdfg = 0.0008f + 0.00047f*sdk_sqrt(zchar)*utop;
        }
        else
        cdfg = sds_cdm(utop);
    r.us = utop*sdk_sqrt(cdfg);
    }

    const float w1 = 0.85f - 0.05f*(sdk_tanh(10.0f*(utop-5.0f)) + 1.0f);
    const float xkutop = 0.4f*utop;
    float ustold = r.us, tauold = ustold*ustold, tauunr = 0.0f;
    int it;

    for(it=1; it<=niter; ++it)
    {
    r.z0 = sdk_max(10.0f/(sdk_exp(sdk_min(xkutop/ustold,50.0f))-1.0f),z0min);
    const float tauv = rnukappam1*ustold/r.z0;
    const float ang = S.ang_gc_a + S.ang_gc_b*sdk_tanh(S.ang_gc_c*tauold);
    tauunr = sds_stress_gc(S,st,ang,r.us,r.z0,z0min,halp,rnfac,lane,W);
    const float taunew = tauweff + tauv + tauunr;
    const float ustnew = sdk_sqrt(taunew);
    r.us = w1*ustold + (1.0f-w1)*ustnew;
    const float del = r.us-ustold;
    if(sdk_fabs(del)<pce_gc*r.us)
    break;
    tauold = r.us*r.us;
    ustold = r.us;
    }

    float x = tauweff/tauold;
    if(it>niter && x>=pmax)
    {
    r.us = utop*sdk_sqrt(sds_cdm(utop));
    const float z0minrst = r.us*r.us*S.alpha*gm1;
    r.z0 = sdk_max(10.0f/(sdk_exp(xkutop/r.us)-1.0f),z0minrst);
    r.z0b = z0minrst;
    }
    else
    {
    r.z0 = sdk_max(10.0f/(sdk_exp(xkutop/r.us)-1.0f),z0min);
    r.z0b = r.z0*sdk_sqrt(tauunr/tauold);
    }

    if(x<pmax)
    {
    const float usnrf = r.us, z0nrf = r.z0, z0bnrf = r.z0b;
    ustold = r.us;
    tauold = sdk_max(ustold*ustold,tauweff);
    const float alpog = sdk_max(sdk_min(r.z0b/tauold,0.11f),alphaog);
    float ustm1 = 0.0f;
        for(it=1; it<=niter; ++it)
        {
        x = sdk_min(tauweff/tauold,pmax);
        ustm1 = 1.0f/sdk_max(ustold,1.0e-6f);
        const float z0vis = S.rnum*ustm1;
        const float hz = 0.5f*z0vis/(1.0f-x);
        r.z0b = alpog*tauold;
        r.z0 = hz + sdk_sqrt(hz*hz + r.z0b*r.z0b/(1.0f-x));
        const float xologz0 = 1.0f/sdk_log(10.0f/r.z0+1.0f);
        const float f = ustold - xkutop*xologz0;
        const float zz = 2.0f*ustm1*(3.0f*r.z0b*r.z0b + 0.5f*z0vis*r.z0 - r.z0*r.z0)/(2.0f*r.z0*r.z0*(1.0f-x) - z0vis*r.z0);
        const float delf = 1.0f - xkutop*xologz0*xologz0*zz;
        if(delf!=0.0f)
        r.us = ustold - f/delf;
        const float taunew = sdk_max(r.us*r.us,tauweff);
        r.us = sdk_sqrt(taunew);
        const float del = taunew-tauold;
        if(sdk_fabs(del)<pce_gc*tauold)
        break;
        tauold = taunew;
        ustold = r.us;
        }
        if(it>niter)
        {
        r.us = usnrf;
        r.z0 = z0nrf;
        r.z0b = z0bnrf;
        ustm1 = 1.0f/sdk_max(r.us,1.0e-6f);
        r.chr = sdk_max(S.grav*(r.z0-S.rnum*ustm1)*ustm1*ustm1,S.alphamin);
        }
        else
        {
        const float ue = sdk_max(r.us,1.0e-6f);
        r.chr = sdk_max(S.grav*(r.z0b/sdk_sqrt(1.0f-x))/(ue*ue),S.alphamin);
        }
    }
    else
    {
    const float ustm1 = 1.0f/sdk_max(r.us,1.0e-6f);
    r.chr = sdk_max(S.grav*(r.z0-S.rnum*ustm1)*ustm1*ustm1,S.alphamin);
    }
    return r;
}

// TAUT_Z0 (seastate_st4::taut_z0); ustar: u* of before (iusfg 1)
inline sds_tz sds_taut(const sds_par S, const device float *st, int iusfg, float utop, float udir, float tw, float twdir,
                       float ustar, float halp, float rnfac, int lane, int W)
{
    const float cosdiff = sdk_cos(udir-twdir);
    const float tauwact = sdk_max(tw*cosdiff,1.0e-33f);

    if(S.gc!=0)
    return sds_taut_gc(S,st,iusfg,utop,tauwact,cosdiff>0.9f ? 1 : 0,ustar,halp,rnfac,lane,W);

    const int niter = 18;
    const float tauweff = tauwact*(1.0f + 0.00001f);
    const float gm1 = 1.0f/S.grav;
    float xmin, alphaog;
    if(S.capchnk!=0)
    {
    const float cm = sds_chnkmin(S,utop);
    xmin = 0.15f*(S.alpha-cm);
    alphaog = cm*gm1;
    }
    else
    {
    xmin = 0.0f;
    alphaog = S.alpha*gm1;
    }

    const float xkutop = 0.4f*utop;
    const float xlogxl = sdk_log(10.0f);
    const float ustold = iusfg!=0 ? ustar : utop*sdk_sqrt(sdk_min(8.0e-4f + 8.0e-5f*utop,0.0025f));
    float tauold = sdk_max(ustold*ustold,tauweff);
    sds_tz r;
    r.us = sdk_sqrt(tauold);
    float ustm1 = 1.0f/sdk_max(r.us,1.0e-6f);
    float z0ch = 0.0f;

    for(int it=0; it<niter; ++it)
    {
    const float x = sdk_max(tauwact/tauold,xmin);
    z0ch = alphaog*tauold/sdk_sqrt(1.0f-x);
    const float z0vis = S.rnum*ustm1;
    const float z0tot = z0ch + z0vis;
    const float xologz0 = 1.0f/(xlogxl - sdk_log(z0tot));
    const float f = r.us - xkutop*xologz0;
    const float zz = ustm1*(z0ch*(2.0f-3.0f*x)/(1.0f-x) - z0vis)/z0tot;
    const float delf = 1.0f - xkutop*xologz0*xologz0*zz;
    if(delf!=0.0f)
    r.us = r.us - f/delf;
    const float taunew = sdk_max(r.us*r.us,tauweff);
    r.us = sdk_sqrt(taunew);
    if(taunew==tauold)
    break;
    ustm1 = 1.0f/sdk_max(r.us,1.0e-6f);
    tauold = taunew;
    }

    r.z0 = z0ch;
    r.z0b = alphaog*tauold;
    r.chr = sdk_max(S.grav*r.z0*ustm1*ustm1,S.alphamin);
    return r;
}

// HALPHAP: 1/2 the Phillips parameter of the downwind half of the spectrum (MEANSQS_LF, FEMEAN)
inline float sds_halphap(const sds_par S, const sdt_par T, const device float *st, const device float *Nc,
                         const device float *qt, const device float *k, float cw, float sw, int lane, int W)
{
    const int ns = S.nsig;
    const device float *sig = st + S.ofr, *fr = st + S.ofr + ns, *dfim = st + S.ofr + 2*ns;
    const device float *cs = st + S.odir, *sn = st + S.odir + S.ndir;
    float xmss = 0.0f, em = 0.0f, fmv = 0.0f, temp2 = 0.0f, f1d = 0.0f;

    for(int l=0; l<ns; ++l)
    {
    const float fs = 2.0f*S.pi*sig[l];
    float s = 0.0f, t = 0.0f;
        for(int m=lane; m<S.ndir; m+=W)
        {
        const float c = cs[m]*cw + sn[m]*sw;
        const float F = (c>=0.0f) ? fs*sds_N(T,Nc,qt,l,m) : 0.0f;
        s += F;
        t += sdk_max(F,1.0e-33f);
        }
    s = sdk_ssum(s);
    t = sdk_ssum(t);
    xmss += dfim[l]*k[l]*k[l]*s;
    temp2 = t;
    em += t*dfim[l];
    fmv += dfim[l]/fr[l]*t;
    if(l==ns-1)
    f1d = s*S.dtheta;
    }

    em += 0.25f*fr[ns-1]*S.dtheta*temp2;
    fmv += 0.2f*S.dtheta*temp2;
    const float fmean = sdk_max(em/fmv,fr[0]);
    const float fl = fr[ns-1];
    const float fr5 = fl*fl*fl*fl*fl;
    const float zpi2 = 4.0f*S.pi*S.pi;
    const float zpi4gm2 = zpi2*zpi2/(S.grav*S.grav);
    float alphap;

    if(em>0.0f && ns>=3 && fmean<fr[ns-3])
    {
    alphap = xmss/(sdk_log(fr[ns-1]) - sdk_log(fmean));
    if(alphap>S.alphapmax)
    alphap = zpi4gm2*fr5*f1d;
    }
    else
    alphap = zpi4gm2*fr5*f1d;

    return 0.5f*sdk_min(alphap,S.alphapmax);
}

// the threadgroup memory of a cell in floats
inline int sds_floats(const sds_par S)
{
    return 4*S.nsig + 2*S.ndir + 3*S.nsat + 1;         // 0109: + nsig, the renormalisation per frequency (sds_input)
}

// the weights of the saturation integral into the threadgroup memory (those of any direction: j = 0 .. nsat off it)
inline void sds_satw(const sds_par S, const device float *st, threadgroup float *tg, int lane, int W)
{
    // the direction nsat of the table: its interval is whole on a sector too
    const device float *wx = st + S.osat + S.ndir*S.nw + S.nsat*S.nw + S.nsat;
    threadgroup float *w = tg + 3*S.nsig + 2*S.ndir + 2*S.nsat;
    for(int j=lane; j<=S.nsat; j+=W)
    w[j] = wx[j];
}

// the saturation of all directions of frequency l (SDISSIP_ARD: k^3 c_g int E cos^2 over +-80 deg) into the threadgroup
// memory (tg 3 nsig + m, read again by the lane that wrote it); returns its largest value. 0 where the energy of the
// frequency cannot bring any direction to the threshold (no whitecapping: sds_wc is 0 then)
inline float sds_sat(const sds_par S, const sdt_par T, const device float *Nc, const device float *qt, float rowl, float facsat,
                     int l, threadgroup float *tg, int lane, int W)
{
    const int nd = S.ndir, n = S.nsat;
    threadgroup float *B = tg + 3*S.nsig;
    threadgroup float *X = B + nd;
    const threadgroup float *w = X + nd + 2*n;

    if(!(1.001f*facsat*rowl*S.satw>S.ssdsc4*S.sdsbr))
    {
    for(int m=lane; m<nd; m+=W)
    B[m] = 0.0f;
    return 0.0f;
    }

    // the row with nsat directions more on both sides (the whole circle: periodic; a sector: 0)
    for(int m=lane; m<nd; m+=W)
    {
    const float v = sds_N(T,Nc,qt,l,m);
    X[n+m] = v;
    if(m>=nd-n)
    X[m-(nd-n)] = S.full!=0 ? v : 0.0f;
    if(m<n)
    X[n+nd+m] = S.full!=0 ? v : 0.0f;
    }
    sdk_sbar();

    float b0 = 0.0f;
    for(int m=lane; m<nd; m+=W)
    {
    const threadgroup float *x = X + n + m;
    float v = w[0]*x[0];
    for(int j=1; j<=n; ++j)
    v += w[j]*(x[-j] + x[j]);
    v *= facsat;
    B[m] = v;
    b0 = sdk_max(b0,v);
    }
    return sdk_smax(b0);
}

// the whitecapping rate (>= 0) of bin (l, m) with the largest saturation bth0 of its frequency
inline float sds_wc(const sds_par S, float sg, float bth, float bth0)
{
    const float tmp03 = 1.0f/S.sdsbr;
    const float c2 = S.ssdsc2*sg;
    const float a0 = sdk_max(0.0f,bth0*tmp03-S.ssdsc4);
    const float a = sdk_max(0.0f,bth*tmp03-S.ssdsc4);
    return -(c2*S.ssdsc6*a0*a0 + c2*(1.0f-S.ssdsc6)*a*a);
}

// the growth rate of Janssen (1991) of bin (l, m) (SINPUT_ARD): g the rate, w 1 where the bin takes wind input (the
// wind-sea sums)
struct sds_g
{
    float g, w;
};

inline sds_g sds_gm(float coslp, float ucn, float zcn, float ucnzalpd, float cnsn)
{
    sds_g r;
    r.g = 0.0f;
    r.w = 0.0f;
    if(!(coslp>0.01f))
    return r;
    const float x = coslp*ucn;
    const float zlog = zcn + ucnzalpd/coslp;
    if(!(zlog<0.0f))
    return r;
    const float zlog2x = zlog*zlog*x;
    r.g = sdk_exp(zlog)*zlog2x*zlog2x*cnsn;
    r.w = 1.0f;
    return r;
}

// the directions of the sums of the input: cnt from m0 on (periodic), a whole number of passes of the lanes about the
// direction of the wind that holds every direction within 90 deg of a stress up to acos(cmin) off the wind; all
// directions on a sector or where that is no less (cmin 2: always all)
struct sds_wn
{
    int m0, cnt;
    float cmin;
};

inline sds_wn sds_win(const sds_par S, const device float *st, float wdir, int W)
{
    sds_wn r;
    r.m0 = 0;
    r.cnt = S.ndir;
    r.cmin = 2.0f;
    const int need = S.ndir/2 + 7;              // the half circle and three directions on both sides
    const int cnt = ((need + W - 1)/W)*W;
    if(S.full==0 || cnt>=S.ndir)
    return r;
    const float x = (wdir - sdk_atan2(st[S.odir + S.ndir],st[S.odir]))/S.dtheta;      // the wind in directions from m = 0
    int m = sds_nint(x) - cnt/2;
    m -= S.ndir*int(sdk_floor(float(m)/float(S.ndir)));
    r.m0 = m<0 ? m+S.ndir : (m>=S.ndir ? m-S.ndir : m);
    r.cnt = cnt;
    r.cmin = sdk_cos((float(cnt/2) - 1.5f)*S.dtheta - 0.5f*S.pi);
    return r;
}

// SINPUT_ARD for all bins (seastate_st4::input): the stress of the input per frequency (tg 3l, 3l+1) and the wind-sea
// sums (tg 3l+2); fin: the final evaluation, the terms P = gamma N and D = swell damping + whitecapping written into the
// kept terms of the slot (kp, the directions wa .. wb with a column)
inline void sds_input(const sds_par S, const sdt_par T, const device float *st, const device float *Nc, const device float *qt,
                      const device float *k, const device float *cg, const device float *row, float us, float zz0, float cw,
                      float sw, const sds_wn wn, int sneg, const sds_sw sw4, float rnfac, int fin, const device int *col,
                      device float *kp, threadgroup float *tg, int lane, int W, int reuse)
{
    // 0109: reuse (with fin, after the fixed point has converged): u* and z0 are those of the pass before, so its sums
    // over the directions (tg[3l..]) and its renormalisation (tgn[l]) are taken as they are, not added up again
    threadgroup float *tgn = tg + 3*S.nsig + 2*S.ndir + 3*S.nsat + 1;
    const int ns = S.nsig, nd = S.ndir;
    const device float *sig = st + S.ofr, *dfim = st + S.ofr + 2*ns;
    const device float *cs = st + S.odir, *sn = st + S.odir + nd;
    const float shelter = sdk_fabs(S.tauwshelter);
    const float const1 = S.betamax/(0.4f*0.4f);
    const float rogoroair = S.grav/S.raorw;
    const float fu = 0.022f, fud = -0.018f;
    const float taux = us*us*cw, tauy = us*us*sw;
    float xs = 0.0f, ys = 0.0f;
    float ustp = us, cl = cw, sl = sw;
    const float aird_pvisc = sw4.pvisc*S.raorw;
    const float lz0 = sdk_log(zz0);

    for(int l=0; l<ns; ++l)
    {
    const float sg = sig[l], kl = k[l];
    const float cinv = kl/sg;
    float constf = 0.0f;

        if(S.shelter!=0)
        {
        const float taupx = taux - shelter*xs, taupy = tauy - shelter*ys;
        const float t = sdk_sqrt(taupx*taupx + taupy*taupy);
        const float rt = t>0.0f ? 1.0f/t : 0.0f;
        cl = t>0.0f ? taupx*rt : 1.0f;
        sl = taupy*rt;
        ustp = sdk_sqrt(t);
        constf = rogoroair*cinv*dfim[l];
        }

    const float ucn = ustp*cinv;
    const float ucnzalpd = 0.4f/(ucn + S.zalp);
    const float zcn = sdk_log(kl) + lz0;
    const float cnsn = sg*const1*S.raorw;
    const float fs = 2.0f*S.pi*sg;

    float gamn = 1.0f;
    float ws = 0.0f, sx = 0.0f, sy = 0.0f;

        // no input in any direction (cos <= 1) or no energy: nothing to add up
        const bool on = zcn+ucnzalpd<0.0f && row[l]>0.0f;
        if(on && reuse!=0)
        {
        sx = tg[3*l];
        sy = tg[3*l+1];
        ws = tg[3*l+2];
        gamn = tgn[l];
        }
        else if(on)
        {
        const bool win = cl*cw + sl*sw>=wn.cmin;
        const int m0 = win ? wn.m0 : 0, cnt = win ? wn.cnt : nd;
        float sumf = 0.0f, sumfsin2 = 0.0f;
            for(int j=lane; j<cnt; j+=W)
            {
            const int m = m0+j<nd ? m0+j : m0+j-nd;
            const float cm = cs[m], sm = sn[m];
            const float F = fs*sds_N(T,Nc,qt,l,m);
            const sds_g gg = sds_gm(cm*cl + sm*sl,ucn,zcn,ucnzalpd,cnsn);
            const float slp = gg.g*F;
            ws += gg.w*F;
            sx += slp*cm;
            sy += slp*sm;
                if(S.normagam!=0)
                {
                const float sd = sm*cw - cm*sw;
                sumf += slp;
                sumfsin2 += slp*sd*sd;
                }
            }
        ws = sdk_ssum(ws);
        sx = sdk_ssum(sx);
        sy = sdk_ssum(sy);

            // Janssen and Bidlot (2023): the renormalisation of the growth rate by the slope of the waves of this
            // frequency, (1 + N1)/(1 + N2), N1 from the crosswind part (LLNORMAGAM)
            if(S.normagam!=0)
            {
            sumf = sdk_ssum(sumf);
            sumfsin2 = sdk_ssum(sumfsin2);
            const float znz = S.constn*rnfac/S.raorw*kl*kl*cg[l]/sdk_max(ustp,1.0e-6f);
            gamn = (1.0f + znz*sumfsin2)/(1.0f + znz*sumf);
            sx *= gamn;
            sy *= gamn;
            }
        }

        // the final evaluation: the terms of the bins, with the whitecapping of the frequency
        if(fin!=0)
        {
        float dstab1 = 0.0f, temp1 = 0.0f;
            if(sneg!=0)
            {
            const float coef = -0.66f*16.0f*sg*sg/S.grav;
            const float coef5 = -1.2f*2.0f*sdk_sqrt(2.0f*S.nu*sg);
            dstab1 = coef5*aird_pvisc*kl;
            temp1 = coef*S.raorw;
            }
        const threadgroup float *B = tg + 3*ns;
        const float bth0 = sds_sat(S,T,Nc,qt,row[l],kl*kl*kl*cg[l]*sg,l,tg,lane,W);

            for(int m=lane; m<nd; m+=W)
            if(m>=S.wa && m<=S.wb && col[m]>=0)
            {
            const float coslp = cs[m]*cl + sn[m]*sl;
            const float gm = on ? sds_gm(coslp,ucn,zcn,ucnzalpd,cnsn).g*gamn : 0.0f;
            const float dst = sneg!=0 ? -(dstab1 + sw4.pturb*temp1*(sw4.temp2 + (fu + fud*coslp)*ustp)) : 0.0f;
            const int cl0 = col[m], cn = col[nd + m];
            kp[cl0 + l*cn] = gm*sds_N(T,Nc,qt,l,m);
            kp[cl0 + (ns + l)*cn] = dst + sds_wc(S,sg,B[m],bth0);
            }
        }

    tg[3*l] = sx;
    tg[3*l+1] = sy;
    tg[3*l+2] = ws;
    tgn[l] = gamn;

        if(S.shelter!=0)
        {
        xs += sx*constf;
        ys += sy*constf;
        }
    }
}

// FKMEAN (FM1) and FEMEANWS with the tails of ecWAM, FRCUTINDEX: the mean frequencies and the cut-off frequency lc
struct sds_cut
{
    float fm, fmws;
    int lc, pad;
};

inline sds_cut sds_cutoff(const sds_par S, const device float *st, const device float *row, const threadgroup float *tg, float us)
{
    const int ns = S.nsig;
    const device float *sig = st + S.ofr, *fr = st + S.ofr + ns, *dfim = st + S.ofr + 2*ns;
    float em = 1.0e-33f, fmv = 1.0e-33f, ew = 1.0e-33f, fw = 1.0e-33f, temp = 0.0f, tw = 0.0f;

    for(int l=0; l<ns; ++l)
    {
    temp = 2.0f*S.pi*sig[l]*row[l];
    tw = tg[3*l+2];
    em += dfim[l]*temp;
    fmv += dfim[l]/fr[l]*temp;
    ew += dfim[l]*tw;
    fw += dfim[l]/fr[l]*tw;
    }

    const float delt25 = 0.25f*fr[ns-1]*S.dtheta, delt2 = 0.2f*S.dtheta;
    em += delt25*temp;
    fmv += delt2*temp;
    ew += delt25*tw;
    fw += delt2*tw;
    sds_cut r;
    r.fm = em/fmv;
    r.fmws = ew/fw;
    r.pad = 0;

    const float fpmh = S.tailfactor/fr[0];
    const float fppm = S.tailfactor_pm*S.grav/(28.0f*sig[0]);
    const float fm2 = sdk_max(r.fmws,r.fm)*fpmh;
    const float fpm = fppm/sdk_max(us,1.0e-33f);
    const float fpm4 = sdk_max(fm2,fpm);
    int mij = sds_nint(sdk_log(fpm4)/S.lratio) + 1;
    mij = mij<1 ? 1 : (mij>ns ? ns : mij);
    r.lc = mij-1;
    return r;
}

// TAU_PHI_HF: the stress of the f^-5 tail above the cut-off m (seastate_st4::tau_hf); ust: u* of the sheltering
inline float sds_tau_hf(const sds_par S, const sdt_par T, const device float *st, const device float *Nc, const device float *qt,
                        int m, float us, float zz0, float cw, float sw, float ust, float rnfac, int lane, int W)
{
    const int ns = S.nsig;
    const device float *sig = st + S.ofr, *fr = st + S.ofr + ns;
    const device float *cs = st + S.odir, *sn = st + S.odir + S.ndir;
    const float gm1 = 1.0f/S.grav;
    const float x0g = S.x0tauhf*S.grav;
    const float xloggz0 = sdk_log(S.grav*zz0);
    const float omegacc = sdk_max(sig[m],x0g/ust);
    const float sqrtz0og = sdk_sqrt(zz0*gm1);
    const float sqrtgz0 = 1.0f/sqrtz0og;
    const float yc = omegacc*sqrtz0og;
    const float zinf = sdk_log(yc);
    const float fm = fr[m];
    const float fr5 = fm*fm*fm*fm*fm;
    const float zpi2 = 4.0f*S.pi*S.pi;
    const float consttau = zpi2*zpi2*gm1*gm1*fr5;
    const float fs = 2.0f*S.pi*sig[m];

    float f1dcos3 = 0.0f, f1dsin2 = 0.0f, f1d = 0.0f;
    for(int k=lane; k<S.ndir; k+=W)
    {
    const float F = fs*sds_N(T,Nc,qt,m,k);
    const float cosw = sdk_max(cs[k]*cw + sn[k]*sw,0.0f);
    f1dcos3 += F*cosw*cosw*cosw;
        if(S.normagam!=0)
        {
        const float sd = sn[k]*cw - cs[k]*sw;
        f1dsin2 += F*sd*sd;
        f1d += F;
        }
    }
    f1dcos3 = sdk_ssum(f1dcos3)*S.dtheta;

    // LLNORMAGAM: the renormalisation of the growth rate in the tail (CONST1, CONST2), LLGCBZ0: the tail ends at the
    // gravity-capillary cut-off (OMEGAGC)
    float c1 = 0.0f, c2 = 0.0f;
    if(S.normagam!=0)
    {
    f1dsin2 = sdk_ssum(f1dsin2);
    f1d = sdk_ssum(f1d);
    const float confg = S.gamnconst*fr5*rnfac*sqrtgz0;
    c1 = confg*f1dsin2*S.dtheta;
    c2 = confg*f1d*S.dtheta;
    }
    const float zsup = S.gc!=0 ? sdk_min(sdk_log(st[S.ogc + 2*S.nwgc + sds_ns_gc(S,st,us)-1]*sqrtz0og),0.0f) : 0.0f;

    float taul = ust*ust;
    const float delz = sdk_max((zsup-zinf)/18.0f,0.0f);
    const device float *wt = st + S.ohf;
    float tauhf = 0.0f;
    float u = ust;

    if(S.shelter!=0)
    {
        for(int j=0; j<19; ++j)
        {
        const float y = sdk_exp(zinf + float(j)*delz);
        const float omega = y*sqrtgz0;
        const float cm1 = omega*gm1;
        const float zx = u*cm1 + S.zalp;
        const float zarg = 0.4f/zx;
        const float zlog = sdk_min(xloggz0 + 2.0f*sdk_log(cm1) + zarg,0.0f);
        const float zbeta = zlog*zlog*zlog*zlog*sdk_exp(zlog);
        const float znz = zbeta*u*y;
        const float gn = (1.0f + c1*znz)/(1.0f + c2*znz);
        const float fnc2 = f1dcos3*consttau*zbeta*taul*wt[j]*delz*gn;
        taul = sdk_max(taul - S.tauwshelter*fnc2,0.0f);
        u = sdk_sqrt(taul);
        tauhf += fnc2;
        }
    }
    else
    {
        for(int j=0; j<19; ++j)
        {
        const float y = sdk_exp(zinf + float(j)*delz);
        const float omega = y*sqrtgz0;
        const float cm1 = omega*gm1;
        const float zx = u*cm1 + S.zalp;
        const float zarg = 0.4f/zx;
        const float zlog = sdk_min(xloggz0 + 2.0f*sdk_log(cm1) + zarg,0.0f);
        const float zbeta = zlog*zlog*zlog*zlog*sdk_exp(zlog);
        const float znz = zbeta*u*y;
        tauhf += zbeta*wt[j]*((1.0f + c1*znz)/(1.0f + c2*znz));
        }
    tauhf = f1dcos3*consttau*taul*tauhf*delz;
    }

    return tauhf;
}

// STRESSO: the wave stress of the prognostic part (up to the cut-off lc, half there) and of the tail: tau_w, its
// direction
struct sds_tw
{
    float tw, twd;
};

inline sds_tw sds_stress(const sds_par S, const sdt_par T, const device float *st, const device float *Nc, const device float *qt,
                         const device float *k, int lc, float us, float zz0, float cw, float sw, float rnfac,
                         const threadgroup float *tg, int lane, int W)
{
    const int ns = S.nsig;
    const device float *sig = st + S.ofr, *rhowg = st + S.ofr + 3*ns;
    float xs = 0.0f, ys = 0.0f;

    for(int l=0; l<=lc; ++l)
    {
    float w = rhowg[l];
    if(l==lc && lc!=ns-1)
    w *= 0.5f;
    const float c = w*k[l]/sig[l];
    xs += c*tg[3*l];
    ys += c*tg[3*l+1];
    }

    const float ra = sdk_max(S.rhoa,1.0f);
    xs /= ra;
    ys /= ra;

    float cu = cw, su = sw, ust = us;
    if(S.shelter!=0)
    {
    const float taupx = us*us*cw - S.tauwshelter*xs;
    const float taupy = us*us*sw - S.tauwshelter*ys;
    const float t = sdk_sqrt(taupx*taupx + taupy*taupy);
    cu = t>0.0f ? taupx/t : 1.0f;
    su = t>0.0f ? taupy/t : 0.0f;
    ust = sdk_sqrt(t);
    }

    const float tauhf = sds_tau_hf(S,T,st,Nc,qt,lc,us,zz0,cw,sw,ust,rnfac,lane,W);
    xs += tauhf*cu;
    ys += tauhf*su;
    sds_tw r;
    r.tw = sdk_max(sdk_sqrt(xs*xs + ys*ys),0.0f);
    r.twd = sdk_atan2(ys,xs);
    if(S.gc==0)
    r.tw = sdk_min(r.tw,us*us/(1.0f+0.00001f));
    return r;
}

// the swell damping of the cell (SINPUT_ARD with LLSNEG): from the orbital velocity, amplitude and Reynolds number
inline sds_sw sds_swell(const sds_par S, const device float *st, const device float *row, float us, float zz0)
{
    const int ns = S.nsig;
    const device float *sig = st + S.ofr, *dfim = st + S.ofr + 2*ns;
    float uorbt = 1.0e-33f, aorb = 1.0e-33f;
    for(int l=0; l<ns; ++l)
    {
    const float sg = sig[l];
    const float temp = 2.0f*S.pi*sg*row[l];
    uorbt += dfim[l]*sg*sg*temp;
    aorb += dfim[l]*temp;
    }
    uorbt = 2.0f*sdk_sqrt(uorbt);
    aorb = 2.0f*sdk_sqrt(aorb);
    const float re = 4.0f/S.nu*uorbt*aorb;
    const float z0vis = S.rnum/sdk_max(us,0.0001f);
    const float z0tub = S.z0rat*sdk_min(S.z0tubmax,zz0);
    const float z0noz = sdk_max(z0vis,z0tub);
    const float zorb = aorb/z0noz;
    const float delabm1 = 200.0f/(8.0f-0.3f);
    const float xi = (sdk_log(sdk_max(zorb,3.0f))/sdk_log(10.0f) - 0.3f)*delabm1;
    // (as seastate_st4: a spectrum that is not finite gives xi = NaN: the first entry)
    const int ind = (xi>=0.0f) ? (int(sdk_min(xi,200.0f))<199 ? int(sdk_min(xi,200.0f)) : 199) : 0;
    const float deli1 = sdk_min(1.0f,xi-float(ind)), deli2 = 1.0f-deli1;
    const float fww = st[S.oswt + ind]*deli2 + st[S.oswt + ind + 1]*deli1;
    sds_sw r;
    r.temp2 = fww*uorbt;
    r.pad = 0.0f;
    const float re_c = S.swellf4;
    if(S.swellf7>0.0f)
    {
    const float smooth = 0.5f*sdk_tanh((re-re_c)/S.swellf7);
    r.pturb = 0.5f + smooth;
    r.pvisc = 0.5f - smooth;
    }
    else
    {
    r.pturb = (re<=re_c) ? 0.0f : 0.5f;
    r.pvisc = (re<=re_c) ? 0.5f : 0.0f;
    }
    return r;
}

// one cell c of the fill (seastate_st4::wind, add): u* and the wave stress, the terms into the kept terms of its slot
inline void sds_wind(const sds_par S, const sdt_par T, int c, int lane, int W, const device float *st, const device float *Nall,
                     const device int *cs, const device int *off, const device float *qt, const device float *kc,
                     const device float *cg, const device float *rows, device float *s4, device float *us,
                     device float *stail, const device int *col, device float *kept, threadgroup float *tg)
{
    // 0109: the fixed point starts from the root of the last evaluation of the cell in this time step (q[3], q[4]: tau_w
    // and its direction, 0: none, < 0: never), as seastate_st4::wind after warm(), and leaves its root there for a
    // second evaluation after the fill (a scaled cell). After it has converged the last pass is not repeated
    const int ns = S.nsig, nd = S.ndir;
    const device float *Nc = Nall + sdt_nb(T,c,cs,off);
    const device float *k = kc + c*ns;
    const device float *cgc = cg + c*ns;
    const device float *row = rows + c*ns;
    device float *q = s4 + 16*c;
    device float *kp = kept + long(cs[c])*long(2*ns*T.width);
    const float U10 = q[0], wdir = q[1];
    const float cw = sdk_cos(wdir), sw = sdk_sin(wdir);
    const device float *sig = st + S.ofr;

    sds_satw(S,st,tg,lane,W);
    sdk_sbar();

    // no wind (or calm): the whitecapping alone where the cell holds energy, no tail
    if(!(S.wind!=0 && U10>0.0f))
    {
        for(int l=0; l<ns; ++l)
        {
        const float kl = k[l];
        const threadgroup float *B = tg + 3*ns;
        const float bth0 = sds_sat(S,T,Nc,qt,row[l],kl*kl*kl*cgc[l]*sig[l],l,tg,lane,W);
            for(int m=lane; m<nd; m+=W)
            if(m>=S.wa && m<=S.wb && col[m]>=0)
            {
            const int cl0 = col[m], cn = col[nd + m];
            kp[cl0 + l*cn] = 0.0f;
            kp[cl0 + (ns + l)*cn] = sds_wc(S,sig[l],B[m],bth0);
            }
        }
    q[6] = 1.0f;
    q[8] = 0.0f; q[9] = 0.0f; q[10] = 0.0f; q[11] = 0.0f; q[12] = 0.0f; q[13] = 0.0f;
    q[14] = float(ns);
    q[15] = 0.0f;
    if(q[2]<0.5f && q[3]>0.0f)
    q[3] = 0.0f;
    us[3*c] = 0.0f;
    stail[cs[c]] = float(ns);
    return;
    }

    const sds_wn wn = sds_win(S,st,wdir,W);

    // Janssen and Bidlot (2023): the factor of the renormalisation (strong winds) and the Phillips parameter of the
    // resolved spectrum for the gravity-capillary waves
    const float rnfac = (S.normagam!=0 && S.capchnk!=0) ? 1.0f + S.dthrn_a*(1.0f + sdk_tanh(U10-S.dthrn_u)) : 1.0f;
    const float halp = S.gc!=0 ? sds_halphap(S,T,st,Nc,qt,k,cw,sw,lane,W) : 0.0f;

    sds_sw sw0;
    sw0.temp2 = 0.0f; sw0.pturb = 0.0f; sw0.pvisc = 0.0f; sw0.pad = 0.0f;
    float tw = 0.0f, twd = wdir, us0 = 0.0f;
    sds_tz tz;
    tz.us = 0.0f; tz.z0 = 0.0f; tz.z0b = 0.0f; tz.chr = 0.0f;
    sds_cut cu;
    sds_tw tv;
    int it = 0;
    int conv = 0;

    if(q[2]>0.5f)
    {
    // ecWAM (A 768 1): u* from tau_w of the last time step, the wave stress of the spectrum with it, u* from that stress
    tz = sds_taut(S,st,0,U10,wdir,q[3],q[4],q[5],halp,rnfac,lane,W);
    sds_input(S,T,st,Nc,qt,k,cgc,row,tz.us,tz.z0,cw,sw,wn,0,sw0,rnfac,0,col,kp,tg,lane,W,0);
    cu = sds_cutoff(S,st,row,tg,tz.us);
    tv = sds_stress(S,T,st,Nc,qt,k,cu.lc,tz.us,tz.z0,cw,sw,rnfac,tg,lane,W);
    tw = tv.tw;
    twd = tv.twd;
    tz = sds_taut(S,st,1,U10,wdir,tw,twd,tz.us,halp,rnfac,lane,W);
    it = 2;
    }
    else
    {
    // the fixed point tau_w = H(tau_w) (seastate_st4::wind): secant steps upwards from 0, then regula falsi
    // (Illinois) in the bracket
    float tlo = 0.0f, glo = 0.0f, thi = -1.0f, ghi = 0.0f;
    float tp = 0.0f, gp = 0.0f;
    int kside = 0;                  // Illinois: +1 the lower end kept last, -1 the upper end
    int nlo = 0;                    // 0109: a point below the root is known (g > 0 there)

    // 0109: the start
        if(q[3]>0.0f)
        {
        tw = q[3];
        twd = q[4];
        }

        for(it=0; it<S.maxit; ++it)
        {
        tz = sds_taut(S,st,it>0 ? 1 : 0,U10,wdir,tw,twd,tz.us,halp,rnfac,lane,W);
        sds_input(S,T,st,Nc,qt,k,cgc,row,tz.us,tz.z0,cw,sw,wn,0,sw0,rnfac,0,col,kp,tg,lane,W,0);
        cu = sds_cutoff(S,st,row,tg,tz.us);
        tv = sds_stress(S,T,st,Nc,qt,k,cu.lc,tz.us,tz.z0,cw,sw,rnfac,tg,lane,W);
        const float h = tv.tw;
        const float gv = h-tw;
        twd = tv.twd;

            if(sdk_fabs(gv)<=S.tol*sdk_max(tz.us*tz.us,1.0e-12f))
            {
            conv = 1;
            ++it;
            break;
            }

            if(gv>0.0f)
            {
            tlo = tw; glo = gv;
            if(kside==1 && thi>=0.0f) ghi *= 0.5f;
            kside = 1;
            nlo = 1;
            }
            else
            {
            thi = tw; ghi = gv;
            if(kside==-1) glo *= 0.5f;
            kside = -1;
            }

        float tn;
            if(thi<0.0f)
            {
            tn = tw+gv;
                if(it>0)
                {
                if(gv<gp)
                tn = sdk_max(tn,tw - gv*(tw-tp)/(gv-gp));
                if(gv>0.5f*gp)
                tn = sdk_max(tn,tw + 2.0f*(tw-tp));
                }
            }
            else if(nlo==0 && tw>0.0f)
            {
            // 0109: started above the root (g < 0, no point below it yet): downwards as upwards from 0, to 0 at the least
            tn = tw+gv;
                if(tp>tw)
                {
                if(gv>gp)
                tn = sdk_min(tn,tw - gv*(tw-tp)/(gv-gp));
                if(gv<0.5f*gp)
                tn = sdk_min(tn,tw + 2.0f*(tw-tp));
                }
            tn = sdk_max(tn,0.0f);
            }
            else
            {
            tn = (tlo*ghi - thi*glo)/(ghi-glo);
            if(!(tn>tlo && tn<thi))
            tn = 0.5f*(tlo+thi);
                if(thi-tlo<=S.tol*thi)
                {
                tw = tn;
                ++it;
                break;
                }
            }
        tp = tw;
        gp = gv;
        tw = tn;
        }

    if(conv==0)
    tz = sds_taut(S,st,1,U10,wdir,tw,twd,tz.us,halp,rnfac,lane,W);
    }
    us0 = tz.us;

    if(S.swell!=0)
    sw0 = sds_swell(S,st,row,us0,tz.z0);

    // 0109: converged: u* and z0 are those of the last pass: its sums, cut-off and stress stand
    sds_input(S,T,st,Nc,qt,k,cgc,row,us0,tz.z0,cw,sw,wn,S.swell,sw0,rnfac,1,col,kp,tg,lane,W,conv);
        if(conv==0)
        {
        cu = sds_cutoff(S,st,row,tg,us0);
        tv = sds_stress(S,T,st,Nc,qt,k,cu.lc,us0,tz.z0,cw,sw,rnfac,tg,lane,W);
        }

    const int lt = (S.tail==0 || !(us0>0.0f)) ? ns : cu.lc+1;
    q[6] = 0.0f;
    q[8] = us0;
    q[9] = tz.z0;
    q[10] = tv.tw;
    q[11] = tv.twd;
    q[12] = cu.fm;
    q[13] = cu.fmws;
    q[14] = float(lt);
    q[15] = float(it);
        // 0109: the root, for a second evaluation of the cell after the fill
        if(q[2]<0.5f && q[3]>=0.0f)
        {
        q[3] = tv.tw;
        q[4] = tv.twd;
        }
    us[3*c] = us0;
    stail[cs[c]] = float(lt);
}

struct sdw_par
{
    int nslot, nsig, ndir, nbin;
    int width, q, ma, nq;
    int mlo, mhi, col0, refr;
    int lim, hasnup, cnt, off;
    int act, snap, so, jit;                 // so: second-order geographic fluxes (A 796 2); 0107: jit: P and D of the
                                            // row from the parameters of its cell (sdw_jrow), no kept terms
    float rdt, limiter, limdt, grav;
    float pi, pad3, pad4, pad5;
    int cur, fs, tail, comp;                // 0099: currents (cu read), the frequency shift (c_sigma, l in order); 0101:
                                            // the diagnostic tail of ST4 (sdw_tail, the first frequency per slot); 0127: the
                                            // cells of a refined grid (nb[4 nslot + 8 s + 0..3] the second cell of a face,
                                            // sdw_nb2; 4..7 the row of cg and cu of the neighbour, -1 none; 0165: with
                                            // so the cells of the second-order fluxes at nb[12 nslot + 8 s], sdw_so)
};

// 0093: the sweeps work on a copy of the spectra in quadrant blocks (Nq: per slot nbin floats, the block of quadrant q
// at qoff*nsig, nsig x nq, as the kept terms): a work item reads its rows whole. tab holds after the 8 ndir + 3 nsig
// entries of before, per direction m, the offset of its first frequency in a slot (qoff*nsig + m - ma) and the
// directions of its block: bin (l, m) at sdw_qi
inline int sdw_qi(const sdw_par P, const device float *tab, int l, int m)
{
    const int t = 8*P.ndir + 3*P.nsig;
    return int(tab[t + m]) + l*int(tab[t + P.ndir + m]);
}

// 0098: Hs of the slots from the quadrant blocks of the sweeps (seastate_param::hs in single precision; the grid weights
// hw: sig (nsig), dsig (nsig), the direction weights wth (ndir), dtheta): per slot and frequency the sum over the
// directions (sdh_row, in the order of the directions), then per slot over the frequencies (sdh_slot)
inline void sdh_row(const sdw_par P, int s, int l, const device float *Nq, const device float *tab, const device float *hw,
                    device float *part)
{
    if(s>=P.nslot || l>=P.nsig)
    return;
    const device float *N = Nq + long(s)*long(P.nbin);
    const float sg = hw[l];
    float e1 = 0.0f;
    for(int m=0; m<P.ndir; ++m)
    e1 += sg*N[sdw_qi(P,tab,l,m)]*hw[2*P.nsig + m];
    e1 *= hw[2*P.nsig + P.ndir];
    part[long(s)*long(P.nsig) + l] = e1*hw[P.nsig + l];
}

inline void sdh_slot(const sdw_par P, int s, const device float *part, device float *hs)
{
    if(s>=P.nslot)
    return;
    float m0 = 0.0f;
    for(int l=0; l<P.nsig; ++l)
    m0 += part[long(s)*long(P.nsig) + l];
    hs[s] = m0>0.0f ? 4.0f*sdk_sqrt(m0) : 0.0f;
}

// the spectrum of a neighbour: a slot (its block, qb) or a boundary spectrum (rows of the solver, rb)
inline float sdw_nb(const sdw_par P, int code, int qb, int rb, const device float *Nq, const device float *B)
{
    if(code>=0)
    return Nq[long(code)*P.nbin + qb];

    if(code<=-3)
    return B[(-3-code)*P.nbin + rb];

    return 0.0f;
}

// 0127: the inflow through a face of a refined grid: code as sdw_nb, b >= 0 the mean with a second (finer) cell, -2 half
// of the first one (the other fine cell is dry), -1 the first cell alone
inline float sdw_nb2(const sdw_par P, int code, int b, int qb, int rb, const device float *Nq, const device float *B)
{
    if(code<0 || b==-1)
    return sdw_nb(P,code,qb,rb,Nq,B);

    const float v = Nq[long(code)*P.nbin + qb];
    return b>=0 ? 0.5f*(v + Nq[long(b)*P.nbin + qb]) : 0.5f*v;
}

// 0165: a cell of the second-order fluxes (A 796 2): code >= 0 its slot, -2 zero (refined grid: a wet ring cell of a
// patch over a dry cell of the coarser level; the caller has left out -1, no such cell)
inline float sdw_so(const sdw_par P, int code, int qb, const device float *Nq)
{
    return code>=0 ? Nq[long(code)*P.nbin + qb] : 0.0f;
}

// the copies between the pool of the solver (rows of ndir, at off[s]) and the quadrant blocks: bin b of slot s
inline void sdw_load(const sdw_par P, int s, int b, const device float *Np, const device int *off, const device float *tab,
                     device float *Nq)
{
    const int l = b/P.ndir, m = b - l*P.ndir;
    Nq[long(s)*P.nbin + sdw_qi(P,tab,l,m)] = Np[off[s] + b];
}

inline void sdw_store(const sdw_par P, int s, int b, device float *Np, const device int *off, const device float *tab,
                      const device float *Nq)
{
    const int l = b/P.ndir, m = b - l*P.ndir;
    Np[off[s] + b] = Nq[long(s)*P.nbin + sdw_qi(P,tab,l,m)];
}

// 0106: the sums of the rows of the quadrant blocks. rs holds per slot and frequency the sum of the spectrum over the
// directions of each quadrant (4 floats; an empty quadrant 0), kept up to date by whatever writes the blocks: sdw_rsum
// after the load from the pool (tab: after the entries of sdw_qi per direction its quadrant), sdw_solve and sdw_tail
// for the rows of their quadrant, sdc_rs for a scaled cell, the host for the cells it solves. From them, without
// another pass over the spectra: the rows of the fill (sdt_rsrows for sdt_rows; the directions are uniform, weight 1)
// and Hs of the convergence test (sdh_rs for sdh_row). They differ from the sums of sdt_rows and sdh_row in the order
// of the additions (the last digits of single precision)
inline void sdw_rsum(const sdw_par P, int s, int l, const device float *Nq, const device float *tab, device float *rs)
{
    if(s>=P.nslot || l>=P.nsig)
    return;
    const device float *N = Nq + long(s)*long(P.nbin);
    const int t = 10*P.ndir + 3*P.nsig;
    float a0 = 0.0f, a1 = 0.0f, a2 = 0.0f, a3 = 0.0f;
    for(int m=0; m<P.ndir; ++m)
    {
    const int q = int(tab[t + m]);
    const float v = N[sdw_qi(P,tab,l,m)];
    if(q==0) a0 += v;
    else if(q==1) a1 += v;
    else if(q==2) a2 += v;
    else if(q==3) a3 += v;
    }
    device float *r = rs + (s*P.nsig + l)*4;
    r[0] = a0; r[1] = a1; r[2] = a2; r[3] = a3;
}

inline void sdh_rs(const sdw_par P, int s, int l, const device float *rs, const device float *hw, device float *part)
{
    if(s>=P.nslot || l>=P.nsig)
    return;
    const device float *r = rs + (s*P.nsig + l)*4;
    float e1 = hw[l]*((r[0]+r[1])+(r[2]+r[3]));
    e1 *= hw[2*P.nsig + P.ndir];
    part[long(s)*long(P.nsig) + l] = e1*hw[P.nsig + l];
}

// a cell the maximum energy scaled by f (sdc_scale): the sums of its row l
inline void sdc_rs(const sdw_par P, int s, int l, float f, device float *rs)
{
    if(!(f<1.0f))
    return;
    device float *r = rs + (s*P.nsig + l)*4;
    r[0] *= f; r[1] *= f; r[2] *= f; r[3] *= f;
}

// 0106: act of a sweep (sdw_solve, sdw_tail) summed over the frequencies of slot s on the device: asum 3 floats per
// slot (the change, the energy of the quadrant, the change of E_tot), read by the host in place of act
inline void sdw_asum(const sdw_par P, int s, const device float *act, device float *asum)
{
    if(s>=P.nslot)
    return;
    const device float *x = act + long(s)*long(P.nsig)*3;
    float a = 0.0f, e = 0.0f, d = 0.0f;
    for(int l=0; l<P.nsig; ++l)
    {
    a += x[3*l];
    e += x[3*l+1];
    d += x[3*l+2];
    }
    asum[3*s] = a;
    asum[3*s+1] = e;
    asum[3*s+2] = d;
}

// 0099: currents and a depth changing in time (as seastate_implicit::cell). cu per slot: U, V, dU/dx, dU/dy, dV/dx,
// dV/dy, dep = dd/dt + U dd/dx + V dd/dy, flags (1: refraction of the cell, kin; 2: frequency shift in the cell). With
// P.cur the face velocities cg cos + U, cg sin + V (U, V of the faces: the mean of the cell and the wet neighbour) and
// the refraction by the current shear (tC of the theta faces); with P.fs c_sigma = k Ar dep - cg k (cos^2 dU/dx + sin
// cos (dU/dy + dV/dx) + sin^2 dV/dy) at the sigma faces (the mean of the frequencies): the outflow on the diagonal, the
// inflow from l+1 (its value before the solve of the cell) and from l-1 (its value just solved: the frequencies of a
// cell in order, k_sweepf)
inline float sdw_csig(const sdw_par P, int s, int l, int m, const device float *cg, const device float *ks,
                      const device float *Ar, const device float *cu, const device float *tab)
{
    const int nd = P.ndir, ns = P.nsig;
    const float cs = tab[m], sn = tab[nd+m];
    const device float *u = cu + 8*s;
    const float cr = cs*cs*u[2] + sn*cs*(u[3]+u[4]) + sn*sn*u[5];
    const float kl = ks[s*ns + l];
    return kl*Ar[s*ns + l]*u[6] - cg[s*ns + l]*kl*cr;
}

// 0107: no kept terms. Without the DIA, the triads and ST4 the terms sdt_bins keeps for a bin are functions of the bin
// itself, of the 4 floats of its frequency (rc) and the 16 of its cell (cp) from sdt_cell, u* and the direction of the
// wind: D is the same for all directions of a row, P is linear in the bin plus the linear growth. A sweep reads the bins
// of its quadrant before it solves them, and they are those the fill saw (only the sweep of the quadrant writes them),
// so with P.jit sdw_solve evaluates P and D of its row as sdt_bins would have kept them (the same operations in the same
// order) and the kept terms are not written, kept or read.
//   jx per slot (5 ints): the cell of the fill of this iteration (-1: none), then per quadrant e + 1 where the maximum
//   energy (A 737 1) scaled the cell for this quadrant alone (mode 1): the terms of that sweep from the parameters of the
//   scaled spectrum (jcp2, jrc2: 16 and 4 nsig floats per entry e of the cells to scale), as sdt_bins wrote them for the
//   directions of the quadrant; 0: the parameters of the cell (jcp, jrc);
//   sc per slot: the product of the factors that scaled the spectrum since these parameters were written (1: none). The
//   kept terms of a later quadrant were those of the spectrum before the scaling: the bin over sc gives them again.
struct sdw_jit
{
    float d, a0, fil, cinv;
    float yc, w1, w2, sg;
    float cw, sw, ust, sc;
    int wind, lin, en, pad;
};

inline sdw_jit sdw_jrow(const sdt_par T, int l, float kl, const device float *us3, const device float *q, const device float *r,
                        const device float *tf, float sc, int on)
{
    sdw_jit J;
    const float ust = us3[0];
    const float sg = tf[T.osig + l];
    J.d = 0.0f; J.a0 = 0.0f; J.fil = 0.0f; J.cinv = 0.0f; J.yc = 0.0f; J.w1 = 0.0f; J.w2 = 0.0f;
    J.sg = sg; J.cw = us3[1]; J.sw = us3[2]; J.ust = ust; J.sc = sc;
    J.wind = 0; J.lin = 0; J.en = 0; J.pad = 0;
    if(on==0)
    return J;

        // wind input (as sdt_bins)
        if(T.wind!=0 && ust>0.0f)
        {
        const float spm = T.grav/(28.0f*ust);
        const float ta = T.alin/(T.grav*T.grav*2.0f*T.pi);
        const float argu = sdk_min(2.0f,spm/sg);
        const float freq = sg/(2.0f*T.pi);
        const float reduc = (freq>1.0f) ? 1.0f/(freq*freq*freq) : 1.0f;
        const float u = ust*(kl/sg);
        J.wind = 1;
        J.fil = sdk_exp(-argu*argu*argu*argu);
        J.cinv = kl/sg;
        J.lin = (T.alin>0.0f && sg>=0.7f*spm) ? 1 : 0;
        J.a0 = reduc*ta/sg;
        J.yc = 0.04f*u*u + 0.00552f*u + 0.000052f;
        }

    // whitecapping, breaking, friction
    float dd = 0.0f;
        if(q[7]>0.0f)
        {
        J.en = 1;
        dd += r[0];
        dd += q[3];
        dd += q[4] + q[5];
        J.w1 = q[15]*r[1];
        J.w2 = q[15]*q[5];
        }
    dd += r[2];
    J.d = dd;
    return J;
}

// P of the bin v in direction m (cosdif: the cosine of its angle to the wind)
inline float sdw_jp(const sdt_par T, const sdw_jit J, float cosdif, float vn)
{
    const float v = J.sc!=1.0f ? vn/J.sc : vn;
    float p = 0.0f;
        if(J.wind!=0)
        {
            if(J.lin!=0 && cosdif>0.0f)
            {
            const float t = J.ust*cosdif;
            p += J.a0*t*t*t*t*J.fil;
            }

            if(T.komen!=0 && T.westh==0)
            p += sdk_max(0.0f,0.25f*T.rho*(28.0f*J.ust*J.cinv*cosdif - 1.0f))*J.sg*v;

            if(T.westh!=0)
            {
            const float yan = J.yc*cosdif - 0.000302f;
            p += sdk_max(0.0f,yan*J.sg)*v;
            }
        }

        if(J.en!=0)
        {
        p += J.w1*v;
        p += J.w2*v;
        }
    return p;
}

// 0099: with the frequency shift (P.fs, k_sweepf) the inflows from l-1 and l+1 take their values before the sweep of
// the cell (Jacobi in the frequencies within a sweep of the device; Gauss-Seidel on the CPU, the same fixed point): Nsg
// the rows of the quadrant of the cell before its solve (nq floats a frequency, the threadgroup memory of k_sweepf).
// Without it the rows of the blocks (the CPU order where the frequencies of a cell are solved in order)
inline void sdw_solve(const sdw_par P, int s, int l, device float *Npool, const device float *N0pool, const device float *kept, const device float *cg, const device float *ks,
                      const device float *Ar, const device float *dd, const device int *nb, const device float *B,
                      const device float *hj, const device float *tab, const device float *nup, const device int *need,
                      device float *act, const device float *Te, const device float *cu, const threadgroup float *Nsg,
                      device float *rs, const sdt_par T, const device float *tf, const device float *jcp,
                      const device float *jrc, const device float *jus, const device int *jx, const device float *jsc,
                      const device float *jcp2, const device float *jrc2)
{
    if(need[s]==0)
    return;

    const int nd = P.ndir, ns = P.nsig;
    // Npool, N0pool: the quadrant blocks of the spectra (0093); N0pool is Npool when N_old is the spectrum itself
    device float *N = Npool + long(s)*P.nbin;
    const device float *N0 = N0pool + long(s)*P.nbin;
    const float cgl = cg[s*ns + l];
    const int cW = nb[4*s], cE = nb[4*s+1], cS = nb[4*s+2], cN = nb[4*s+3];
    // 0127: on a refined grid the second cells of the faces and the rows of cg and cu of the neighbours
    int bW = -1, bE = -1, bS = -1, bN = -1, gW = cW, gE = cE, gS = cS, gN = cN;
    if(P.comp!=0)
    {
    const device int *x = nb + 4*P.nslot + 8*s;
    bW = x[0]; bE = x[1]; bS = x[2]; bN = x[3];
    gW = x[4]; gE = x[5]; gS = x[6]; gN = x[7];
    }
    const float cgW = gW>=0 ? 0.5f*(cgl + cg[gW*ns + l]) : cgl;
    const float cgE = gE>=0 ? 0.5f*(cgl + cg[gE*ns + l]) : cgl;
    const float cgS = gS>=0 ? 0.5f*(cgl + cg[gS*ns + l]) : cgl;
    const float cgN = gN>=0 ? 0.5f*(cgl + cg[gN*ns + l]) : cgl;
    const float A = P.refr!=0 ? Ar[s*ns + l] : 0.0f;
    const float ddx = dd[4*s], ddy = dd[4*s+1], rdx = dd[4*s+2], rdy = dd[4*s+3];
    // 0099: the currents of the faces, the current shear, the frequency shift of the cell
    float UW = 0.0f, UE = 0.0f, VS = 0.0f, VN = 0.0f;
    int cfl = 0;
    if(P.cur!=0)
    {
    const device float *u = cu + 8*s;
    UW = gW>=0 ? 0.5f*(u[0] + cu[8*gW]) : u[0];
    UE = gE>=0 ? 0.5f*(u[0] + cu[8*gE]) : u[0];
    VS = gS>=0 ? 0.5f*(u[1] + cu[8*gS + 1]) : u[1];
    VN = gN>=0 ? 0.5f*(u[1] + cu[8*gN + 1]) : u[1];
    cfl = int(u[7]);
    }
    const bool fsc = P.fs!=0 && (cfl & 2)!=0;
    const float rdsig = 1.0f/tab[8*nd + ns + l];
    // the kept terms of the quadrant: a block of the slot (P then D, nsig x nq each), so a row is read whole
    const device float *kp = kept + (long(s)*long(2*ns*P.width) + long(2*ns*P.col0 + l*P.nq));
    const device float *kd = kp + ns*P.nq;
    const int bl = P.col0*ns + l*P.nq;        // the row of the quadrant in the blocks of N, N_old (and of the neighbours)
    const int rl = l*nd + P.ma;               // ... in the rows of the boundary spectra
    const float sg = tab[8*nd + l];

    // the bound of the change per iteration: the SWAN limiter (1), Hersbach and Janssen (2, from u* f_ref)
    float dmax = -1.0f;
    if(P.lim==1)
    {
    const float kl = sdk_max(ks[s*ns + l],1.0e-12f);
    dmax = P.limiter*0.0081f/(2.0f*sg*kl*kl*kl*sdk_max(cgl,1.0e-12f));
    }
    else if(P.lim==2 && hj[s]>0.0f)
    {
    const float f = sg/(2.0f*P.pi);
    dmax = 5.0e-7f*P.grav/(f*f*f*f)*hj[s]*P.limdt/(2.0f*P.pi*sg);
    }
    const float up_ = P.hasnup!=0 ? nup[l] : -1.0f;

    float cp[40];
    float dp[40];
    float cpp = 0.0f, dpp = 0.0f;
    int ok = 1;

    // 0107: P and D of the row from the parameters of its cell (no kept terms)
    sdw_jit J;
    if(P.jit!=0)
    {
    const int c = jx[5*s], e = jx[5*s + 1 + P.q] - 1;
    const int cc = c>=0 ? c : 0;
        if(e>=0)
        J = sdw_jrow(T,l,ks[s*ns + l],jus + 3*cc,jcp2 + 16*e,jrc2 + (e*ns + l)*4,tf,1.0f,c>=0 ? 1 : 0);
        else
        J = sdw_jrow(T,l,ks[s*ns + l],jus + 3*cc,jcp + 16*cc,jrc + (cc*ns + l)*4,tf,jsc[s],c>=0 ? 1 : 0);
    }

    for(int n=0; n<P.nq; ++n)
    {
    const int m = P.ma + n;
    const float cs = tab[m], sn = tab[nd+m];
    float ctp = A*(tab[3*nd+m]*ddx - tab[2*nd+m]*ddy);
    float ctm = A*(tab[5*nd+m]*ddx - tab[4*nd+m]*ddy);
        // 0099: the refraction by the current shear (where the cell refracts)
        if(P.cur!=0 && P.refr!=0 && (cfl & 1)!=0)
        {
        const device float *u = cu + 8*s;
        const float spf = tab[3*nd+m], cpf = tab[2*nd+m], sml = tab[5*nd+m], cml = tab[4*nd+m];
        ctp += spf*cpf*(u[2]-u[5]) + spf*spf*u[4] - cpf*cpf*u[3];
        ctm += sml*cml*(u[2]-u[5]) + sml*sml*u[4] - cml*cml*u[3];
        }
    const float r = tab[6*nd+m];
    float cxw = cgW*cs, cxe = cgE*cs, cys = cgS*sn, cyn = cgN*sn;
        if(P.cur!=0)
        {
        cxw += UW; cxe += UE; cys += VS; cyn += VN;
        }
    const float pw = cxw>0.0f ? cxw : 0.0f, ne = cxe<0.0f ? cxe : 0.0f;
    const float ps = cys>0.0f ? cys : 0.0f, nn = cyn<0.0f ? cyn : 0.0f;
    const float ptp = ctp>0.0f ? ctp : 0.0f, ntp = ctp<0.0f ? ctp : 0.0f;
    const float ptm = ctm>0.0f ? ctm : 0.0f, ntm = ctm<0.0f ? ctm : 0.0f;

    // 0099: the frequency shift: c_sigma at the faces l+1/2, l-1/2 (at the ends of the frequency range the cell's own):
    // the outflow on the diagonal, the inflow from l+1 (before the solve) and from l-1 (just solved: k_sweepf)
    float dsg = 0.0f, rsg = 0.0f;
        if(fsc)
        {
        const float csc = sdw_csig(P,s,l,m,cg,ks,Ar,cu,tab);
        const float csu = l<ns-1 ? 0.5f*(csc + sdw_csig(P,s,l+1,m,cg,ks,Ar,cu,tab)) : csc;
        const float csl = l>0 ? 0.5f*(csc + sdw_csig(P,s,l-1,m,cg,ks,Ar,cu,tab)) : csc;
        dsg = ((csu>0.0f ? csu : 0.0f) - (csl<0.0f ? csl : 0.0f))*rdsig;
        if(l<ns-1)
        rsg -= (csu<0.0f ? csu : 0.0f)*rdsig*(Nsg ? Nsg[(l+1)*P.nq + n] : N[bl + P.nq + n]);
        if(l>0)
        rsg += (csl>0.0f ? csl : 0.0f)*rdsig*(Nsg ? Nsg[(l-1)*P.nq + n] : N[bl - P.nq + n]);
        }

    const float di = P.rdt + ((cxe>0.0f ? cxe : 0.0f) - (cxw<0.0f ? cxw : 0.0f))*rdx
                   + ((cyn>0.0f ? cyn : 0.0f) - (cys<0.0f ? cys : 0.0f))*rdy + (P.jit!=0 ? J.d : kd[n]) + (ptp - ntm)*r + dsg;

    // the neighbours whose flux into the cell is zero (the downwind ones of the quadrant) are not read: their term
    // is +0 either way, so the result is the same, without their spectra from the main memory
    const float kpn = P.jit!=0 ? sdw_jp(T,J,tf[T.ocos+m]*J.cw + tf[T.osin+m]*J.sw,N[bl+n]) : kp[n];
    float rh = P.rdt*N0[bl+n] + kpn
             + (pw!=0.0f ? pw*rdx*sdw_nb2(P,cW,bW,bl+n,rl+n,Npool,B) : 0.0f) - (ne!=0.0f ? ne*rdx*sdw_nb2(P,cE,bE,bl+n,rl+n,Npool,B) : 0.0f)
             + (ps!=0.0f ? ps*rdy*sdw_nb2(P,cS,bS,bl+n,rl+n,Npool,B) : 0.0f) - (nn!=0.0f ? nn*rdy*sdw_nb2(P,cN,bN,bl+n,rl+n,Npool,B) : 0.0f);
    rh += rsg;
    float la = -ptm*r;
    float up = ntp*r;

    // zero-gradient sides: the inflow of the cell's own spectrum, implicit while the non-theta part of the diagonal
    // stays at least half of its value, else with the latest value
    float dg_ = di;
    const float asf = (cW==-2 ? pw*rdx : 0.0f) - (cE==-2 ? ne*rdx : 0.0f) + (cS==-2 ? ps*rdy : 0.0f) - (cN==-2 ? nn*rdy : 0.0f);
        if(asf>0.0f)
        {
        const float dg = dg_ - (ptp - ntm)*r;
        if(dg-asf>=0.5f*dg)
        dg_ -= asf;
        else
        rh += asf*N[bl+n];
        }

        // second-order upwind geographic fluxes (A 796 2, as seastate_implicit::cell, SWAN SORDUP): the face value
        // from the two upwind cells, F = c (3/2 N_up - 1/2 N_upup), with the wet cells next to the cell (nb[4 nslot +
        // 8 s + 0..3]: W, E, S, N) and two away (4..7: WW, EE, SS, NN); faces without them stay first order. 0165: on a
        // refined grid they come after the 12 per cell of 0127
        if(P.so!=0)
        {
        const device int *u = nb + (P.comp!=0 ? 12 : 4)*P.nslot + 8*s;
        float dd2 = 0.0f, rr2 = 0.0f;
        if(cxe>0.0f && u[0]!=-1)               {dd2 += 0.5f*cxe*rdx;  rr2 += 0.5f*cxe*rdx*sdw_so(P,u[0],bl+n,Npool);}
        if(cxe<0.0f && u[1]!=-1 && u[5]!=-1)   {rr2 -= 0.5f*cxe*rdx*(sdw_so(P,u[1],bl+n,Npool) - sdw_so(P,u[5],bl+n,Npool));}
        if(cxw>0.0f && u[0]!=-1 && u[4]!=-1)   {rr2 += 0.5f*cxw*rdx*(sdw_so(P,u[0],bl+n,Npool) - sdw_so(P,u[4],bl+n,Npool));}
        if(cxw<0.0f && u[1]!=-1)               {dd2 -= 0.5f*cxw*rdx;  rr2 -= 0.5f*cxw*rdx*sdw_so(P,u[1],bl+n,Npool);}
        if(cyn>0.0f && u[2]!=-1)               {dd2 += 0.5f*cyn*rdy;  rr2 += 0.5f*cyn*rdy*sdw_so(P,u[2],bl+n,Npool);}
        if(cyn<0.0f && u[3]!=-1 && u[7]!=-1)   {rr2 -= 0.5f*cyn*rdy*(sdw_so(P,u[3],bl+n,Npool) - sdw_so(P,u[7],bl+n,Npool));}
        if(cys>0.0f && u[2]!=-1 && u[6]!=-1)   {rr2 += 0.5f*cys*rdy*(sdw_so(P,u[2],bl+n,Npool) - sdw_so(P,u[6],bl+n,Npool));}
        if(cys<0.0f && u[3]!=-1)               {dd2 -= 0.5f*cys*rdy;  rr2 -= 0.5f*cys*rdy*sdw_so(P,u[3],bl+n,Npool);}
        dg_ += dd2;
        rh += rr2;
        }

        if(n==0)
        {
        if(P.mlo>=0)
        rh += ptm*r*(P.snap!=0 ? Te[((s*4 + P.q)*ns + l)*2] : N[sdw_qi(P,tab,l,P.mlo)]);
        la = 0.0f;
        }

        if(n==P.nq-1)
        {
        if(P.mhi>=0)
        rh -= ntp*r*(P.snap!=0 ? Te[((s*4 + P.q)*ns + l)*2 + 1] : N[sdw_qi(P,tab,l,P.mhi)]);
        up = 0.0f;
        }

    const float den = dg_ - (n>0 ? la*cpp : 0.0f);

        if(!(den>1.0e-30f))
        {
        ok = 0;
        cpp = 0.0f;
        dpp = 0.0f;
        }
        else
        {
        const float rd = 1.0f/den;
        cpp = up*rd;
        dpp = (rh - (n>0 ? la*dpp : 0.0f))*rd;
        }

    cp[n] = cpp;
    dp[n] = dpp;
    }

    float so = 0.0f, da = 0.0f, ea = 0.0f, de = 0.0f, sn = 0.0f;

    for(int n=P.nq-1; n>=0; --n)
    {
    so = (n<P.nq-1) ? dp[n] - cp[n]*so : dp[n];
    const float o = N[bl+n];
    float v = so;

    if(dmax>=0.0f)
    v = sdk_min(sdk_max(v,o-dmax),o+dmax);

    // A 796 2: not monotone, the solution clipped at zero (as seastate_implicit::store)
    if(P.so!=0)
    v = sdk_max(v,0.0f);

    if(up_>=0.0f)
    v = sdk_min(v,up_);

    v = ok!=0 ? v : 0.0f;
    N[bl+n] = v;
    sn += v;
    const float wt = tab[7*nd + P.ma + n];
    da += (v>o ? v-o : o-v)*wt;
    ea += v*wt;
    de += (v-o)*wt;
    }

    // 0106: the sum of the row over the directions of the quadrant (sdw_rsum)
    rs[(s*ns + l)*4 + P.q] = sn;

    // A 782: the change and the energy of this frequency in the quadrant; A 737 1: the change of the total energy (the
    // weight of the frequency in E_tot, the tail included)
    if(P.act!=0)
    {
    const float w = sg*tab[8*nd + ns + l];
    act[(s*ns + l)*3] = da*w;
    act[(s*ns + l)*3 + 1] = ea*w;
    act[(s*ns + l)*3 + 2] = de*tab[8*nd + 2*ns + l];
    }
}

// 0101: the diagnostic tail of ST4 (A 732 3, 4) after the solve of a cell, as seastate_st4::project: the rows of the
// quadrant from the first frequency of the tail lt on (that of the terms of the cell, sds_wind) are set to the
// saturation of the cut-off lt-1, F(f) = F(f_c) k_c^3 c_g,c / (k^3 c_g); these rows are not solved (their solve would be
// replaced; with the frequency shift the rows below take the values of before the solve from l+1 either way). The
// change and the energy of the row (act) as sdw_solve
inline void sdw_tail(const sdw_par P, int s, int l, int lt, device float *Npool, const device float *cg, const device float *ks,
                     const device float *tab, const device int *need, device float *act, device float *rs)
{
    if(need[s]==0 || l<lt || lt<1 || lt>=P.nsig)
    return;

    const int nd = P.ndir, ns = P.nsig, lc = lt-1;
    device float *N = Npool + long(s)*P.nbin;
    const float kc = ks[s*ns + lc], kl = ks[s*ns + l];
    const float r = kc*kc*kc*cg[s*ns + lc]/(kl*kl*kl*cg[s*ns + l])*(tab[8*nd + lc]/tab[8*nd + l]);
    const int bl = P.col0*ns + l*P.nq, bc = P.col0*ns + lc*P.nq;
    float da = 0.0f, ea = 0.0f, de = 0.0f, sn = 0.0f;

    for(int n=0; n<P.nq; ++n)
    {
    const float o = N[bl+n];
    const float v = r*N[bc+n];
    N[bl+n] = v;
    sn += v;
    const float wt = tab[7*nd + P.ma + n];
    da += (v>o ? v-o : o-v)*wt;
    ea += v*wt;
    de += (v-o)*wt;
    }

    rs[(s*ns + l)*4 + P.q] = sn;

    if(P.act!=0)
    {
    const float w = tab[8*nd + l]*tab[8*nd + ns + l];
    act[(s*ns + l)*3] = da*w;
    act[(s*ns + l)*3 + 1] = ea*w;
    act[(s*ns + l)*3 + 2] = de*tab[8*nd + 2*ns + l];
    }
}

// 0094: a cell the maximum energy (A 737 1) scales, within the sweeps of the device (one threadgroup per cell, before
// the diagonal of the cell): as seastate_implicit::cell does on the CPU (seastate_source::cap, then the source terms of
// the scaled spectrum). sdc_row: row l of slot s from the quadrant blocks into tg[l]; sdc_factor (one thread): E_tot as
// sdt_cell from the rows (T: the constants of the terms, c: the cell of the fill), tg[nsig] the factor (gamma d)^2/4 /
// E_tot where E_tot is above it, else 1; capE the E_tot after it, capS 1 where scaled; sdc_scale: bin b scaled in the
// blocks and written into the pool (the terms read it there: sdt_rows, sdt_cell, sdt_bins with T.pool 1)
inline void sdc_row(const sdw_par P, int s, int l, const device float *Nq, const device float *tab, threadgroup float *tg)
{
    const device float *N = Nq + long(s)*P.nbin;
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
    int m = 0;
    for(; m+4<=P.ndir; m+=4)
    {
    s0 += N[sdw_qi(P,tab,l,m)];
    s1 += N[sdw_qi(P,tab,l,m+1)];
    s2 += N[sdw_qi(P,tab,l,m+2)];
    s3 += N[sdw_qi(P,tab,l,m+3)];
    }
    for(; m<P.ndir; ++m)
    s0 += N[sdw_qi(P,tab,l,m)];
    tg[l] = (s0+s1)+(s2+s3);
}

inline void sdc_factor(const sdt_par T, int c, const device float *depth, const device float *tf, threadgroup float *tg,
                       device float *capE, device int *capS)
{
    const device float *sig = tf + T.osig;
    const device float *dsig = tf + T.odsig;
    float etot = 0.0f, elast = 0.0f;
    for(int l=0; l<T.nsig; ++l)
    {
    const float el = tg[l]*sig[l]*T.dtheta;
    etot += el*dsig[l];
    elast = el;
    }
    if(T.nsig>1)
    etot += elast*T.te1;

    const float d = depth[c];
    float f = 1.0f;
    if(T.emax!=0 && T.brk==1 && d>0.0f)
    {
    const float hm = T.gamma*d;
    const float em = 0.25f*hm*hm;
    if(etot>em)
    f = em/etot;
    }
    tg[T.nsig] = f;
    capE[0] = etot*f;
    capS[0] = (f<1.0f) ? 1 : 0;
}

// 0103 (A 767 1): the terms of the linearisations in P with the spectrum before the scaling, so that they cancel in the
// converged state of a cell scaled in every iteration too: the factor f kept in cp (14), after sdt_cell 1/f in cp (15)
inline void sdc_unscale(const sdt_par T, int c, device float *cp)
{
    cp[16*c+15] = (T.brkn!=0 && cp[16*c+14]>0.0f) ? 1.0f/cp[16*c+14] : 1.0f;
}

// 0107 (no kept terms, T.jit): a cell scaled for the sweep of quadrant q alone (mode 1, entry e of the cells to scale):
// the parameters of its scaled spectrum for that sweep (cp2, rc2 of the entry, marked in jx); those of the cell stay
// for the later quadrants, as their kept terms did
inline void sdc_cellalt(const sdt_par T, int e, int s, int c, int q, const device float *rows, const device float *kc,
                        const device float *cg, const device float *depth, const device float *us, const device int *cs,
                        const device float *tf, const device float *cp, device int *slot, const device float *s4,
                        device int *jx, device float *cp2, device float *rc2)
{
    device float *a = cp2 + 16*e;
    sdt_cellq(T,c,rows,kc,cg,depth,us,cs,tf,a,rc2 + e*T.nsig*4,slot,s4);
    a[15] = (T.brkn!=0 && cp[16*c+14]>0.0f) ? 1.0f/cp[16*c+14] : 1.0f;
    jx[5*s + 1 + q] = e + 1;
}

inline void sdc_scale(const sdw_par P, int s, int b, const device float *tab, device float *Nq, device float *Np,
                      const device int *off, const threadgroup float *tg)
{
    const int l = b/P.ndir, m = b - l*P.ndir;
    const float f = tg[P.nsig];
    const long q = long(s)*P.nbin + sdw_qi(P,tab,l,m);
    float v = Nq[q];
    if(f<1.0f)
    {
    v *= f;
    Nq[q] = v;
    }
    Np[off[s] + b] = v;
}

// The quadrants at the same time: the spectrum at the theta ends of quadrant P.q of cell s before the sweep
inline void sdw_snap(const sdw_par P, int s, int l, const device float *Npool, const device float *tab, const device int *need,
                     device float *Te)
{
    if(need[s]==0)
    return;

    const device float *N = Npool + long(s)*P.nbin;
    const int i = ((s*4 + P.q)*P.nsig + l)*2;
    Te[i] = P.mlo>=0 ? N[sdw_qi(P,tab,l,P.mlo)] : 0.0f;
    Te[i+1] = P.mhi>=0 ? N[sdw_qi(P,tab,l,P.mhi)] : 0.0f;
}

inline void sdt_add(const sdt_par P, int c, int m, const device int *cs, const device int *col, const device int *slot,
                    const device float *G, const device float *L, device float *kept)
{
    const int cl = col[m], cw = col[P.ndir + m];

    if(slot[c]<0 || cl<0)
    return;

    device float *kp = kept + long(cs[c])*long(2*P.nsig*P.width);

    for(int l=0; l<P.nsig; ++l)
    {
    const int qb = c*P.nbin + l*P.ndir + m;
    kp[cl + l*cw] += G[qb];
    kp[cl + (P.nsig + l)*cw] += L[qb];
    }
}


// stage 8: the conservative DIA of A 769 2 of one cell in one threadgroup (sdm_*), the same scheme as sdk_moments,
// sdk_mp_all, sdk_mp_gather (both passes), sdk_mp_ratio and sdt_add, without the arrays W, G, L and R in the main
// memory. 0106: with a third of the operations:
//   - the threadgroup memory (sdm_floats) holds E = 2 pi sig N in rows -1 .. nrow-1+isp1, the tail included, and of
//     each half (h) of every centre two floats a and b (planes 2h and 2h+1, rows -1 .. nrow-1); row -1 is zero, and
//     without periodic directions one more column, also zero: a bin beyond the spectrum is a load of zero, no test. The
//     rows and the wrapped directions of the sides of an interaction are worked out once per item (sdm_cols, sdm_rows)
//   - a half with s > 0: a = cg2 s (cg2: the row constant of seastate_source::dia_mp) and b = 0, its sides gain
//     awg rsg a; with s < 0: a = -|s|/E+ and b = |s|/E-, the rates of its sides; what the centre gains from side k,
//     rate h_k E_k, is rsg E_k rate, since dsig is proportional to sig (rsg = 1/(2 pi sig) of the bin that gains)
//   - what a centre itself gains and loses in the first pass comes with its interaction (sdm_own, kept by the item)
//   - before the second pass every bin takes its ratio into E and into its a > 0 (sdm_fold)
// The integral parameters of the cell come from sdt_cell (cp[8], the factor of the interactions). An item owns the
// centres (l,m) and (l+nj,m), l < nj = sdm_nj(P), m < ndir. The phases, with a barrier after each: sdm_load, sdm_inter,
// sdm_pass1 (the first pass, the ratio, the loss rate into the kept terms), sdm_fold, sdm_pass2 (the gain into the kept
// terms). A cell without the conservative DIA (slot -1) is left out as a whole.
inline int sdm_width(const sdk_par P)
{
    return P.per!=0 ? P.ndir : P.ndir+1;
}

inline int sdm_nj(const sdk_par P)
{
    return (P.nrow+1)/2;
}

inline int sdm_floats(const sdk_par P)
{
    return ((P.nrow + P.isp1 + 1) + 4*(P.nrow + 1))*sdm_width(P);
}

// the DIA of a cell fits into the threadgroup memory of the GPU (32 kB; the reference device takes the same limit) and
// the items of a cell into a threadgroup
inline int sdm_fits(const sdk_par P)
{
    return (sdm_floats(P)<=8192 && sdm_nj(P)*P.ndir<=1024) ? 1 : 0;
}

struct sdm_own
{
    float e, g, lv, r;
    float a0, b0, a1, b1;
};

// the columns of the directions m + idp1, m + idp, m - idp1, m - idp, m + idm1, m + idm, m - idm1, m - idm
struct sdm_col
{
    int p1, p0, q1, q0, u1, u0, v1, v0;
};

inline int sdm_wrap(const sdk_par P, int m)
{
    const int mm = sdk_dir(P,m);
    return mm<0 ? P.ndir : mm;
}

inline sdm_col sdm_cols(const sdk_par P, int m)
{
    sdm_col c;
    c.p1 = sdm_wrap(P,m+P.idp1);
    c.p0 = sdm_wrap(P,m+P.idp);
    c.q1 = sdm_wrap(P,m-P.idp1);
    c.q0 = sdm_wrap(P,m-P.idp);
    c.u1 = sdm_wrap(P,m+P.idm1);
    c.u0 = sdm_wrap(P,m+P.idm);
    c.v1 = sdm_wrap(P,m-P.idm1);
    c.v0 = sdm_wrap(P,m-P.idm);
    return c;
}

// the first float of row l of a plane (l < 0: the zero row)
inline int sdm_rw(int w, int l)
{
    return (l<0 ? 0 : l+1)*w;
}

// (np: the planes after E, 4 with sdm_*, 3 with sdd_*)
// E of the rows j, j + nj, ... in direction m (0104: Nc in rows or, T.pool 2, in the quadrant blocks of the sweeps)
inline void sdm_load(const sdk_par P, const sdt_par T, int np, int j, int m, const device float *Nc, const device float *qt,
                     const device float *fr, threadgroup float *tg)
{
    const int w = sdm_width(P), nj = sdm_nj(P), ne = P.nrow + P.isp1;
    const int i0 = sdt_i0(T,qt,m), st = sdt_st(T,qt,m);
    const int S0 = (ne+1)*w, sp = (P.nrow+1)*w;

    for(int l=j; l<ne; l+=nj)
    {
    tg[(l+1)*w + m] = fr[P.otps+l]*Nc[i0 + (l<P.nsig ? l : P.nsig-1)*st];
        if(P.per==0 && m==0)
        {
        tg[(l+1)*w + P.ndir] = 0.0f;
            if(l<P.nrow)
            for(int k=0; k<np; ++k)
            tg[S0 + k*sp + (l+1)*w + P.ndir] = 0.0f;
        }
    }

    if(j==0)
    {
    tg[m] = 0.0f;
        for(int k=0; k<np; ++k)
        tg[S0 + k*sp + m] = 0.0f;
        if(P.per==0 && m==0)
        {
        tg[P.ndir] = 0.0f;
            for(int k=0; k<np; ++k)
            tg[S0 + k*sp + P.ndir] = 0.0f;
        }
    }
}

struct sdm_h
{
    float a, b, g, lv;
};

// one half of an interaction from E of its centre and of its sides (e1 .. e8 in the order of awg)
inline sdm_h sdm_half(const sdk_par P, float e00, float ca, float cg2, float v1, float v0, float e1, float e2, float e3,
                      float e4, float e5, float e6, float e7, float e8)
{
    sdm_h r;
    const float ep = P.awg[0]*e1 + P.awg[1]*e2 + P.awg[2]*e3 + P.awg[3]*e4;
    const float em = P.awg[4]*e5 + P.awg[5]*e6 + P.awg[6]*e7 + P.awg[7]*e8;
    const float x = ca*(e00*(ep*P.dal1 + em*P.dal2) - ep*em*P.dal3);        // s/E of the centre
    const float s = e00*x;
    const float dm = s<0.0f ? -s : 0.0f;
    const float rp = ep>0.0f ? dm/ep : 0.0f, rm = em>0.0f ? dm/em : 0.0f;
    r.a = s>0.0f ? cg2*s : -rp;
    r.b = rm;
    r.g = rp*(v1*(e1+e2) + v0*(e3+e4)) + rm*((e5+e6) + (e7+e8));
    r.lv = s>0.0f ? 2.0f*x : 0.0f;
    return r;
}

// both halves of centre (l,m)
inline sdm_own sdm_inter(const sdk_par P, const sdm_col c, int l, int m, float cons, const device float *fr,
                         threadgroup float *tg)
{
    sdm_own o;
    o.e = 0.0f; o.g = 0.0f; o.lv = 0.0f; o.r = 1.0f;
    o.a0 = 0.0f; o.b0 = 0.0f; o.a1 = 0.0f; o.b1 = 0.0f;
    if(l>=P.nrow)
    return o;

    const int w = sdm_width(P);
    const threadgroup float *Up1 = tg + sdm_rw(w,l+P.isp1);
    const threadgroup float *Up = tg + sdm_rw(w,l+P.isp);
    const threadgroup float *Dn1 = tg + sdm_rw(w,l+P.ism1);
    const threadgroup float *Dn = tg + sdm_rw(w,l+P.ism);
    // the rows of the tail give nothing
    const float v1 = l+P.isp1<P.nsig ? 1.0f : 0.0f, v0 = l+P.isp<P.nsig ? 1.0f : 0.0f;
    const float e00 = tg[(l+1)*w + m];
    const float ca = e00>0.0f ? cons*fr[P.oaf+l] : 0.0f, cg2 = fr[P.omp+16*P.nrow+l];

    const sdm_h x = sdm_half(P,e00,ca,cg2,v1,v0,Up1[c.p1],Up1[c.p0],Up[c.p1],Up[c.p0],Dn1[c.v1],Dn1[c.v0],Dn[c.v1],Dn[c.v0]);
    const sdm_h y = sdm_half(P,e00,ca,cg2,v1,v0,Up1[c.q1],Up1[c.q0],Up[c.q1],Up[c.q0],Dn1[c.u1],Dn1[c.u0],Dn[c.u1],Dn[c.u0]);

    const int sp = (P.nrow+1)*w;
    threadgroup float *S = tg + (P.nrow+P.isp1+1)*w + (l+1)*w + m;
    S[0] = x.a;
    S[sp] = x.b;
    S[2*sp] = y.a;
    S[3*sp] = y.b;

    o.e = e00;
    o.g = x.g + y.g;
    o.lv = x.lv + y.lv;
    o.a0 = x.a; o.b0 = x.b; o.a1 = y.a; o.b1 = y.b;
    return o;
}

inline float sdm_pos(float a)
{
    return sdk_max(a,0.0f);
}

// the first pass of bin (l,m) of cell c (slot s >= 0), the ratio of the second pass (sdk_mp_ratio) as r of the result, and the
// loss rate into the kept terms (sdt_add)
inline sdm_own sdm_pass1(const sdk_par P, const sdt_par T, const sdm_col x, int c, int l, int m, const device float *fr,
                         const device float *A, const device float *B, int s, device float *NS, const device int *cs,
                         const device int *col, device float *kept, const threadgroup float *tg, sdm_own o)
{
    if(l>=P.nsig)
    return o;

    const int w = sdm_width(P), sp = (P.nrow+1)*w;
    const threadgroup float *S = tg + (P.nrow+P.isp1+1)*w;
    const threadgroup float *Up1 = S + sdm_rw(w,l-P.isp1);
    const threadgroup float *Up = S + sdm_rw(w,l-P.isp);
    const threadgroup float *Dn1 = S + sdm_rw(w,l-P.ism1);
    const threadgroup float *Dn = S + sdm_rw(w,l-P.ism);

    // the bin as side 0 .. 3 (its centres below) of both halves, then as side 4 .. 7 (its centres above)
    const float a1 = Up1[x.q1], a2 = Up1[x.q0], a3 = Up[x.q1], a4 = Up[x.q0];
    const float c1 = Up1[2*sp+x.p1], c2 = Up1[2*sp+x.p0], c3 = Up[2*sp+x.p1], c4 = Up[2*sp+x.p0];
    float g = P.awg[0]*(sdm_pos(a1) + sdm_pos(c1)) + P.awg[1]*(sdm_pos(a2) + sdm_pos(c2))
            + P.awg[2]*(sdm_pos(a3) + sdm_pos(c3)) + P.awg[3]*(sdm_pos(a4) + sdm_pos(c4));
    float lv = ((sdm_pos(-a1) + sdm_pos(-c1)) + (sdm_pos(-a2) + sdm_pos(-c2)))
             + ((sdm_pos(-a3) + sdm_pos(-c3)) + (sdm_pos(-a4) + sdm_pos(-c4)));
    g += P.awg[4]*(sdm_pos(Dn1[x.u1]) + sdm_pos(Dn1[2*sp+x.v1])) + P.awg[5]*(sdm_pos(Dn1[x.u0]) + sdm_pos(Dn1[2*sp+x.v0]))
       + P.awg[6]*(sdm_pos(Dn[x.u1]) + sdm_pos(Dn[2*sp+x.v1])) + P.awg[7]*(sdm_pos(Dn[x.u0]) + sdm_pos(Dn[2*sp+x.v0]));
    lv += ((Dn1[sp+x.u1] + Dn1[3*sp+x.v1]) + (Dn1[sp+x.u0] + Dn1[3*sp+x.v0]))
        + ((Dn[sp+x.u1] + Dn[3*sp+x.v1]) + (Dn[sp+x.u0] + Dn[3*sp+x.v0]));
    lv += o.lv;
    const float rs = fr[P.ors+l];
    g = (g + o.g)*rs;

    const int b = l*P.ndir + m;
    const int q = c*P.nbin + b;
    const float n = o.e*rs;
    const float den = B[q] + lv;
    const float nstar = den>0.0f ? (A[q] + g)/den : n;
    const int qs = s*P.nbin + b;

    if(n>0.0f)
    {
    const float old = NS[qs];
    float cf = 1.0f;

        if(old>0.0f)
        {
        cf = n/old;
        cf = cf<0.25f ? 0.25f : (cf>4.0f ? 4.0f : cf);
        }

    o.r = cf*nstar/n;
    }

    NS[qs] = nstar;

    const int cl = col[m];

    if(cl>=0 && sdt_kw(T,m))
    kept[long(cs[c])*long(2*T.nsig*T.width) + cl + (T.nsig + l)*col[P.ndir + m]] += lv;

    return o;
}

// the ratio of bin (l,m) into its E (the rows beyond the spectrum: 0) and into what its interactions give
inline void sdm_fold(const sdk_par P, int l, int m, const sdm_own o, threadgroup float *tg)
{
    if(l>=P.nrow)
    return;

    const int w = sdm_width(P), i = (l+1)*w + m, S0 = (P.nrow+P.isp1+1)*w;
    tg[i] = l<P.nsig ? o.e*o.r : 0.0f;
    tg[S0 + i] = o.a0>0.0f ? o.a0*o.r : 0.0f;
    tg[S0 + 2*(P.nrow+1)*w + i] = o.a1>0.0f ? o.a1*o.r : 0.0f;
}

// the second pass of bin (l,m) of cell c: the gain into the kept terms (sdt_add)
inline void sdm_pass2(const sdk_par P, const sdt_par T, const sdm_col x, int c, int l, int m, const device float *fr,
                      const device int *cs, const device int *col, device float *kept, const threadgroup float *tg,
                      const sdm_own o)
{
    const int cl = col[m];

    if(l>=P.nsig || cl<0 || !sdt_kw(T,m))
    return;

    const int w = sdm_width(P), s2 = 2*(P.nrow+1)*w;
    const threadgroup float *S = tg + (P.nrow+P.isp1+1)*w;
    const threadgroup float *Up1 = S + sdm_rw(w,l-P.isp1);
    const threadgroup float *Up = S + sdm_rw(w,l-P.isp);
    const threadgroup float *Dn1 = S + sdm_rw(w,l-P.ism1);
    const threadgroup float *Dn = S + sdm_rw(w,l-P.ism);

    float g = P.awg[0]*(Up1[x.q1] + Up1[s2+x.p1]) + P.awg[1]*(Up1[x.q0] + Up1[s2+x.p0])
            + P.awg[2]*(Up[x.q1] + Up[s2+x.p1]) + P.awg[3]*(Up[x.q0] + Up[s2+x.p0])
            + P.awg[4]*(Dn1[x.u1] + Dn1[s2+x.v1]) + P.awg[5]*(Dn1[x.u0] + Dn1[s2+x.v0])
            + P.awg[6]*(Dn[x.u1] + Dn[s2+x.v1]) + P.awg[7]*(Dn[x.u0] + Dn[s2+x.v0]);

    const threadgroup float *Eu1 = tg + sdm_rw(w,l+P.isp1);
    const threadgroup float *Eu = tg + sdm_rw(w,l+P.isp);
    const threadgroup float *Ed1 = tg + sdm_rw(w,l+P.ism1);
    const threadgroup float *Ed = tg + sdm_rw(w,l+P.ism);

    g += sdm_pos(-o.a0)*((Eu1[x.p1] + Eu1[x.p0]) + (Eu[x.p1] + Eu[x.p0]))
       + o.b0*((Ed1[x.v1] + Ed1[x.v0]) + (Ed[x.v1] + Ed[x.v0]))
       + sdm_pos(-o.a1)*((Eu1[x.q1] + Eu1[x.q0]) + (Eu[x.q1] + Eu[x.q0]))
       + o.b1*((Ed1[x.u1] + Ed1[x.u0]) + (Ed[x.u1] + Ed[x.u0]));

    kept[long(cs[c])*long(2*T.nsig*T.width) + cl + l*col[P.ndir + m]] += g*fr[P.ors+l];
}

// 0126: the DIA of A 769 0, 1 (seastate_source::dia) of one cell in one threadgroup (sdd_*), as sdk_sa_all and sdk_gather,
// with E of the cell as sdm_*. The two halves of the interactions one after the other: the threadgroup memory holds E, then
// three planes of the present half per centre (s, dS/dE+ and dS/dE-, rows -1 .. nrow-1, row -1 zero). An item owns the
// centres and bins (l,m), (l+nj,m) as with sdm_* and keeps the sums of its bins (sdd_sum). The phases, a barrier after
// each: sdm_load, then per half h sdd_inter and sdd_gather; sdd_out writes S and L = dS/dN of the bins for sdt_bins.
struct sdd_sum
{
    float s, l;
};

inline int sdd_floats(const sdk_par P)
{
    return ((P.nrow + P.isp1 + 1) + 3*(P.nrow + 1))*sdm_width(P);
}

inline int sdd_fits(const sdk_par P)
{
    return (sdd_floats(P)<=8192 && sdm_nj(P)*P.ndir<=1024) ? 1 : 0;
}

// half h of centre (l,m): its interaction and the two derivatives into the planes, what the centre itself loses into r
inline sdd_sum sdd_inter(const sdk_par P, const sdm_col c, int h, int l, int m, float cons, const device float *fr,
                         threadgroup float *tg, sdd_sum r)
{
    if(l>=P.nrow)
    return r;

    const int w = sdm_width(P), sp = (P.nrow+1)*w;
    const threadgroup float *Up1 = tg + sdm_rw(w,l+P.isp1);
    const threadgroup float *Up = tg + sdm_rw(w,l+P.isp);
    const threadgroup float *Dn1 = tg + sdm_rw(w,l+P.ism1);
    const threadgroup float *Dn = tg + sdm_rw(w,l+P.ism);
    const int a1 = h==0 ? c.p1 : c.q1, a0 = h==0 ? c.p0 : c.q0, b1 = h==0 ? c.v1 : c.u1, b0 = h==0 ? c.v0 : c.u0;
    const float e00 = tg[(l+1)*w + m];
    const float ca = e00>0.0f ? cons*fr[P.oaf+l] : 0.0f;
    const float ep = P.awg[0]*Up1[a1] + P.awg[1]*Up1[a0] + P.awg[2]*Up[a1] + P.awg[3]*Up[a0];
    const float em = P.awg[4]*Dn1[b1] + P.awg[5]*Dn1[b0] + P.awg[6]*Dn[b1] + P.awg[7]*Dn[b0];
    const float factor = ca*e00;
    const float saa = e00*(ep*P.dal1 + em*P.dal2);
    const float sab = saa - ep*em*P.dal3;
    const float s = factor*sab;

    threadgroup float *S = tg + (P.nrow+P.isp1+1)*w + (l+1)*w + m;
    S[0] = s;
    S[sp] = factor*(P.dal1*e00 - P.dal3*em);
    S[2*sp] = factor*(P.dal2*e00 - P.dal3*ep);

    r.s -= 2.0f*s;
    r.l -= 2.0f*(ca*(saa + sab));
    return r;
}

// what bin (l,m) takes from the centres of half h whose sides it is on
inline sdd_sum sdd_gather(const sdk_par P, const sdm_col c, int h, int l, const threadgroup float *tg, sdd_sum r)
{
    if(l>=P.nsig)
    return r;

    const int w = sdm_width(P), sp = (P.nrow+1)*w;
    const threadgroup float *S = tg + (P.nrow+P.isp1+1)*w;
    const threadgroup float *Up1 = S + sdm_rw(w,l-P.isp1);
    const threadgroup float *Up = S + sdm_rw(w,l-P.isp);
    const threadgroup float *Dn1 = S + sdm_rw(w,l-P.ism1);
    const threadgroup float *Dn = S + sdm_rw(w,l-P.ism);
    const int a1 = h==0 ? c.q1 : c.p1, a0 = h==0 ? c.q0 : c.p0, b1 = h==0 ? c.u1 : c.v1, b0 = h==0 ? c.u0 : c.v0;

    r.s += P.awg[0]*Up1[a1] + P.awg[1]*Up1[a0] + P.awg[2]*Up[a1] + P.awg[3]*Up[a0]
         + P.awg[4]*Dn1[b1] + P.awg[5]*Dn1[b0] + P.awg[6]*Dn[b1] + P.awg[7]*Dn[b0];
    r.l += P.swg[0]*Up1[sp+a1] + P.swg[1]*Up1[sp+a0] + P.swg[2]*Up[sp+a1] + P.swg[3]*Up[sp+a0]
         + P.swg[4]*Dn1[2*sp+b1] + P.swg[5]*Dn1[2*sp+b0] + P.swg[6]*Dn[2*sp+b1] + P.swg[7]*Dn[2*sp+b0];
    return r;
}

inline void sdd_out(const sdk_par P, int c, int l, int m, const device float *fr, const sdd_sum r, device float *Sout,
                    device float *Lout)
{
    if(l>=P.nsig)
    return;

    Sout[c*P.nbin + l*P.ndir + m] = r.s*fr[P.ors+l];
    Lout[c*P.nbin + l*P.ndir + m] = r.l;
}

)

#undef device
#undef constant
#undef threadgroup

#endif
