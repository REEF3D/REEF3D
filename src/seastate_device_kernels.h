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
//  outside the text for both sides: sdk_sqrt, sdk_exp, sdk_max, sdk_min, sdk_tanh, sdk_pow, sdk_sinh, sdk_sin.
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
//  without ST4 and vegetation), with sdt_par and the tables of seastate_device::terms:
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
//  quadrant (A 782) and the change of E_tot (A 737 1). N 69 1 (P.snap): all quadrants at the same time, the inflow at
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
    int pool, padi0, padi1, padi2;          // 1: the spectra and N_old of a cell read from the pools (sdt_nb); 2 (0096):
                                            // the spectra from the quadrant blocks of the sweeps (no N_old)
};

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

inline void sdt_cell(const sdt_par P, int c, const device float *rows, const device float *kc, const device float *cg,
                     const device float *depth, const device float *us, const device int *cs, const device float *tf,
                     device float *cp, device float *rc, device int *slot)
{
    const device float *row = rows + c*P.nsig;
    const device float *k = kc + c*P.nsig;
    const device float *cgc = cg + c*P.nsig;
    const device float *sig = tf + P.osig;
    const device float *dsig = tf + P.odsig;
    device float *q = cp + c*16;
    device float *r = rc + c*P.nsig*4;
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
    sbrd = (bb<1.0f && bb-qb>1.0e-12f) ? ws*(1.0f-qb)/(bb-qb) : 0.0f;
    }

    // A 769 1: u* f_ref
    float hj = 0.0f;
    if(P.lim1!=0)
    {
    const float fref = s_10/(2.0f*P.pi);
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

    if(P.mp!=0)
    slot[c] = (cap==0 && etot>0.0f) ? cs[c] : -1;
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
    const device float *N0 = N0all + (P.pool==2 ? 0L : (P.pool!=0 ? long(off0[cs[c]]) : long(c)*long(P.nbin)));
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
    float p = 0.0f, dd = 0.0f, s = 0.0f, lv = 0.0f;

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
        p += r[4*l+1]*v;

        // breaking
        dd += q[3];
        dd += q[4] + q[5];
        p += q[5]*v;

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

        if(filled!=0 && cl>=0)
        {
        kp[cl + l*cn] = p;
        kp[cl + (P.nsig + l)*cn] = dd;
        }

        if(P.mp!=0)
        {
        const int qb = c*P.nbin + b;
        A[qb] = cl>=0 ? P.rdt*N0[b] + p : 0.0f;
        B[qb] = cl>=0 ? P.rdt + dd : 1.0f;
        }
    }
}

struct sdw_par
{
    int nslot, nsig, ndir, nbin;
    int width, q, ma, nq;
    int mlo, mhi, col0, refr;
    int lim, hasnup, cnt, off;
    int act, snap, so, pad2;                // so: second-order geographic fluxes (A 796 2)
    float rdt, limiter, limdt, grav;
    float pi, pad3, pad4, pad5;
    int cur, fs, pad6, pad7;                // 0099: currents (cu read), the frequency shift (c_sigma, l in order)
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

// 0099: with the frequency shift (P.fs, k_sweepf) the inflows from l-1 and l+1 take their values before the sweep of
// the cell (Jacobi in the frequencies within a sweep of the device; Gauss-Seidel on the CPU, the same fixed point): Nsg
// the rows of the quadrant of the cell before its solve (nq floats a frequency, the threadgroup memory of k_sweepf).
// Without it the rows of the blocks (the CPU order where the frequencies of a cell are solved in order)
inline void sdw_solve(const sdw_par P, int s, int l, device float *Npool, const device float *N0pool, const device float *kept, const device float *cg, const device float *ks,
                      const device float *Ar, const device float *dd, const device int *nb, const device float *B,
                      const device float *hj, const device float *tab, const device float *nup, const device int *need,
                      device float *act, const device float *Te, const device float *cu, const threadgroup float *Nsg)
{
    if(need[s]==0)
    return;

    const int nd = P.ndir, ns = P.nsig;
    // Npool, N0pool: the quadrant blocks of the spectra (0093); N0pool is Npool when N_old is the spectrum itself
    device float *N = Npool + long(s)*P.nbin;
    const device float *N0 = N0pool + long(s)*P.nbin;
    const float cgl = cg[s*ns + l];
    const int cW = nb[4*s], cE = nb[4*s+1], cS = nb[4*s+2], cN = nb[4*s+3];
    const float cgW = cW>=0 ? 0.5f*(cgl + cg[cW*ns + l]) : cgl;
    const float cgE = cE>=0 ? 0.5f*(cgl + cg[cE*ns + l]) : cgl;
    const float cgS = cS>=0 ? 0.5f*(cgl + cg[cS*ns + l]) : cgl;
    const float cgN = cN>=0 ? 0.5f*(cgl + cg[cN*ns + l]) : cgl;
    const float A = P.refr!=0 ? Ar[s*ns + l] : 0.0f;
    const float ddx = dd[4*s], ddy = dd[4*s+1], rdx = dd[4*s+2], rdy = dd[4*s+3];
    // 0099: the currents of the faces, the current shear, the frequency shift of the cell
    float UW = 0.0f, UE = 0.0f, VS = 0.0f, VN = 0.0f;
    int cfl = 0;
    if(P.cur!=0)
    {
    const device float *u = cu + 8*s;
    UW = cW>=0 ? 0.5f*(u[0] + cu[8*cW]) : u[0];
    UE = cE>=0 ? 0.5f*(u[0] + cu[8*cE]) : u[0];
    VS = cS>=0 ? 0.5f*(u[1] + cu[8*cS + 1]) : u[1];
    VN = cN>=0 ? 0.5f*(u[1] + cu[8*cN + 1]) : u[1];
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
                   + ((cyn>0.0f ? cyn : 0.0f) - (cys<0.0f ? cys : 0.0f))*rdy + kd[n] + (ptp - ntm)*r + dsg;

    // the neighbours whose flux into the cell is zero (the downwind ones of the quadrant) are not read: their term
    // is +0 either way, so the result is the same, without their spectra from the main memory
    float rh = P.rdt*N0[bl+n] + kp[n]
             + (pw!=0.0f ? pw*rdx*sdw_nb(P,cW,bl+n,rl+n,Npool,B) : 0.0f) - (ne!=0.0f ? ne*rdx*sdw_nb(P,cE,bl+n,rl+n,Npool,B) : 0.0f)
             + (ps!=0.0f ? ps*rdy*sdw_nb(P,cS,bl+n,rl+n,Npool,B) : 0.0f) - (nn!=0.0f ? nn*rdy*sdw_nb(P,cN,bl+n,rl+n,Npool,B) : 0.0f);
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
        // 8 s + 0..3]: W, E, S, N) and two away (4..7: WW, EE, SS, NN); faces without them stay first order
        if(P.so!=0)
        {
        const device int *u = nb + 4*P.nslot + 8*s;
        float dd2 = 0.0f, rr2 = 0.0f;
        if(cxe>0.0f && u[0]>=0)                {dd2 += 0.5f*cxe*rdx;  rr2 += 0.5f*cxe*rdx*Npool[long(u[0])*P.nbin + bl+n];}
        if(cxe<0.0f && u[1]>=0 && u[5]>=0)     {rr2 -= 0.5f*cxe*rdx*(Npool[long(u[1])*P.nbin + bl+n] - Npool[long(u[5])*P.nbin + bl+n]);}
        if(cxw>0.0f && u[0]>=0 && u[4]>=0)     {rr2 += 0.5f*cxw*rdx*(Npool[long(u[0])*P.nbin + bl+n] - Npool[long(u[4])*P.nbin + bl+n]);}
        if(cxw<0.0f && u[1]>=0)                {dd2 -= 0.5f*cxw*rdx;  rr2 -= 0.5f*cxw*rdx*Npool[long(u[1])*P.nbin + bl+n];}
        if(cyn>0.0f && u[2]>=0)                {dd2 += 0.5f*cyn*rdy;  rr2 += 0.5f*cyn*rdy*Npool[long(u[2])*P.nbin + bl+n];}
        if(cyn<0.0f && u[3]>=0 && u[7]>=0)     {rr2 -= 0.5f*cyn*rdy*(Npool[long(u[3])*P.nbin + bl+n] - Npool[long(u[7])*P.nbin + bl+n]);}
        if(cys>0.0f && u[2]>=0 && u[6]>=0)     {rr2 += 0.5f*cys*rdy*(Npool[long(u[2])*P.nbin + bl+n] - Npool[long(u[6])*P.nbin + bl+n]);}
        if(cys<0.0f && u[3]>=0)                {dd2 -= 0.5f*cys*rdy;  rr2 -= 0.5f*cys*rdy*Npool[long(u[3])*P.nbin + bl+n];}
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

    float so = 0.0f, da = 0.0f, ea = 0.0f, de = 0.0f;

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
    const float wt = tab[7*nd + P.ma + n];
    da += (v>o ? v-o : o-v)*wt;
    ea += v*wt;
    de += (v-o)*wt;
    }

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

// N 69 1 (the quadrants at the same time): the spectrum at the theta ends of quadrant P.q of cell s before the sweep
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


// stage 8: the conservative DIA of A 769 2 of one cell in one threadgroup (sdm_*), the same arithmetic as sdk_moments,
// sdk_mp_all, sdk_mp_gather (both passes), sdk_mp_ratio and sdt_add, without the arrays W, G, L and R in the main
// memory. The threadgroup memory of a cell (sdm_floats): Nt the spectrum (nbin), Rt the ratios of the second pass
// (nbin), St two floats per half of every centre (4 nrow ndir), Et the energy of every row and the factor of the
// interactions (nsig + 1). A half with s > 0 needs only s, one with s < 0 only its rates |s|/E+ and |s|/E- (as
// sdk_mp_half): St holds (s, 0) for s > 0 and (-|s|/E+, |s|/E-) else. The phases, with a barrier after each:
//   sdm_load (per bin, from the spectrum Nc of the cell), sdm_row (per frequency), sdm_cons (one item), sdm_s (per
//   centre), sdm_pass1 (per bin: the
//   first pass, the ratio and the loss rate into the kept terms), sdm_pass2 (per bin: the gain into the kept terms).
// A cell without the conservative DIA (slot -1) is left out as a whole.
inline int sdm_floats(const sdk_par P)
{
    return 2*P.nbin + 4*P.nrow*P.ndir + P.nsig + 1;
}

// the DIA of a cell fits into the threadgroup memory of the GPU (32 kB; the reference device takes the same limit)
inline int sdm_fits(const sdk_par P)
{
    return sdm_floats(P)<=8192 ? 1 : 0;
}

inline float sdm_e(const sdk_par P, const threadgroup float *N, const device float *fr, int l, int m)
{
    if(l<0)
    return 0.0f;

    const int mm = sdk_dir(P,m);

    if(mm<0)
    return 0.0f;

    const int lr = l<P.nsig ? l : P.nsig-1;
    return fr[P.otps+l]*N[lr*P.ndir + mm];
}

inline float sdm_ep(const sdk_par P, const threadgroup float *N, const device float *fr, int l, int m, int sg)
{
    const int a1 = m + sg*P.idp1, a0 = m + sg*P.idp;
    return P.awg[0]*sdm_e(P,N,fr,l+P.isp1,a1) + P.awg[1]*sdm_e(P,N,fr,l+P.isp1,a0)
         + P.awg[2]*sdm_e(P,N,fr,l+P.isp,a1)  + P.awg[3]*sdm_e(P,N,fr,l+P.isp,a0);
}

inline float sdm_em(const sdk_par P, const threadgroup float *N, const device float *fr, int l, int m, int sg)
{
    const int b1 = m - sg*P.idm1, b0 = m - sg*P.idm;
    return P.awg[4]*sdm_e(P,N,fr,l+P.ism1,b1) + P.awg[5]*sdm_e(P,N,fr,l+P.ism1,b0)
         + P.awg[6]*sdm_e(P,N,fr,l+P.ism,b1)  + P.awg[7]*sdm_e(P,N,fr,l+P.ism,b0);
}

inline void sdm_load(int b, const device float *Nc, threadgroup float *tg)
{
    tg[b] = Nc[b];
}

inline void sdm_row(const sdk_par P, int l, const device float *fr, threadgroup float *tg)
{
    const threadgroup float *Nl = tg + l*P.ndir;
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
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

    tg[2*P.nbin + 4*P.nrow*P.ndir + l] = ((s0+s1)+(s2+s3))*fr[l];
}

inline void sdm_cons(const sdk_par P, int c, const device float *kc, const device float *depth, threadgroup float *tg)
{
    const threadgroup float *Et = tg + 2*P.nbin + 4*P.nrow*P.ndir;
    const device float *k = kc + c*P.nsig;
    float etot = 0.0f, edrk = 0.0f, elast = 0.0f;

    for(int l=0; l<P.nsig; ++l)
    {
    const float el = Et[l];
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

    tg[2*P.nbin + 4*P.nrow*P.ndir + P.nsig] = cn;
}

// both halves of centre i = l ndir + m (l < nrow), as sdk_mp_half: (s, 0) for s > 0, (-|s|/E+, |s|/E-) else
inline void sdm_s(const sdk_par P, int i, const device float *fr, threadgroup float *tg)
{
    const threadgroup float *N = tg;
    const int l = i/P.ndir, m = i - l*P.ndir;
    const float cons = tg[2*P.nbin + 4*P.nrow*P.ndir + P.nsig];
    threadgroup float *St = tg + 2*P.nbin;

    for(int h=0; h<2; ++h)
    {
    const int sg = 1 - 2*h;
    float a = 0.0f, b = 0.0f;
    const float e00 = sdm_e(P,N,fr,l,m);

        if(e00>0.0f)
        {
        const float ca = cons*fr[P.oaf+l];
        const float ep = sdm_ep(P,N,fr,l,m,sg);
        const float em = sdm_em(P,N,fr,l,m,sg);
        const float saa = e00*(ep*P.dal1 + em*P.dal2);
        const float s = ca*e00*(saa - ep*em*P.dal3);

            if(s>0.0f)
            a = s;
            else
            {
            const float dm = s<0.0f ? -s : 0.0f;
            a = -(ep>0.0f ? dm/ep : 0.0f);
            b = em>0.0f ? dm/em : 0.0f;
            }
        }

    St[4*i + 2*h] = a;
    St[4*i + 2*h + 1] = b;
    }
}

struct sdm_gl
{
    float g, lv;
};

// the gain (and with gonly = 0 the loss rate) of bin l ndir + m, as sdk_mp_gather; gonly = 1: the ratios Rt
inline sdm_gl sdm_gather(const sdk_par P, int l, int m, const device float *fr, const threadgroup float *tg, int gonly)
{
    const threadgroup float *N = tg;
    const threadgroup float *Rt = tg + P.nbin;
    const threadgroup float *St = tg + 2*P.nbin;
    const float ec = sdm_e(P,N,fr,l,m);
    sdm_gl r;
    r.g = 0.0f;
    r.lv = 0.0f;

    for(int h=0; h<2; ++h)
    {
    const int sg = 1 - 2*h;
    const float a = St[4*(l*P.ndir + m) + 2*h];

        if(gonly==0 && a>0.0f && ec>0.0f)
        r.lv += 2.0f*a/ec;

    const float rp = a>0.0f ? 0.0f : -a;
    const float rm = a>0.0f ? 0.0f : St[4*(l*P.ndir + m) + 2*h + 1];

        if(rp>0.0f || rm>0.0f)
        {
            for(int k=0; k<8; ++k)
            {
            const int ls = l + sdk_row(P,k);

                if(ls>=0 && ls<P.nsig)
                {
                const int ms = sdk_dir(P,m + (k<4 ? sg : -sg)*sdk_off(P,k));

                    if(ms>=0)
                    r.g += (k<4 ? rp : rm)*fr[P.omp+16*l+8+k]*sdm_e(P,N,fr,ls,ms)*(gonly!=0 ? Rt[ls*P.ndir+ms] : 1.0f);
                }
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
                const float ac = St[4*(lc*P.ndir + mc) + 2*h];

                    if(ac>0.0f)
                    {
                    if(lc<P.nsig)
                    r.g += fr[P.omp+16*lc+k]*ac*(gonly!=0 ? Rt[lc*P.ndir+mc] : 1.0f);
                    }
                    else if(gonly==0)
                    r.lv += k<4 ? -ac : St[4*(lc*P.ndir + mc) + 2*h + 1];
                }
            }
        }
    }

    return r;
}

// the first pass of bin b of cell c (slot >= 0), the ratio of the second pass (sdk_mp_ratio) into Rt, and the loss
// rate into the kept terms (sdt_add)
inline void sdm_pass1(const sdk_par P, const sdt_par T, int c, int b, const device float *fr, const device float *A,
                      const device float *B, const device int *slot, device float *NS, const device int *cs,
                      const device int *col, device float *kept, threadgroup float *tg)
{
    const int l = b/P.ndir, m = b - l*P.ndir;
    const sdm_gl gl = sdm_gather(P,l,m,fr,tg,0);
    const int q = c*P.nbin + b;
    const int s = slot[c];
    const float n = tg[b];
    const float den = B[q] + gl.lv;
    const float nstar = den>0.0f ? (A[q] + gl.g)/den : n;
    const int qs = s*P.nbin + b;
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
    tg[P.nbin + b] = r;

    const int cl = col[m];

    if(cl>=0)
    kept[long(cs[c])*long(2*T.nsig*T.width) + cl + (T.nsig + l)*col[P.ndir + m]] += gl.lv;
}

// the second pass of bin b of cell c: the gain into the kept terms (sdt_add)
inline void sdm_pass2(const sdk_par P, const sdt_par T, int c, int b, const device float *fr, const device int *cs,
                      const device int *col, device float *kept, const threadgroup float *tg)
{
    const int l = b/P.ndir, m = b - l*P.ndir;
    const int cl = col[m];

    if(cl<0)
    return;

    const sdm_gl gl = sdm_gather(P,l,m,fr,tg,1);
    kept[long(cs[c])*long(2*T.nsig*T.width) + cl + l*col[P.ndir + m]] += gl.g;
}

)

#undef device
#undef constant
#undef threadgroup

#endif
