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

//  The kernels of the SEASTATE device path (A 759): the DIA quadruplets of seastate_source in single
//  precision, with one work item per cell (the moments) or per bin of a cell (the interactions and the
//  transfers), so that all cells of the grid are computed at the same time.
//
//  Written once and compiled twice, as the kernels of REEFMG (reefmg_device_kernels.h):
//    - as C++ in namespace sdk_kern, for the reference device (A 759 2) that runs them in plain loops
//      on the CPU, and
//    - as Metal Shading Language for the Apple GPU (A 759 1): the same text, stringified into
//      sdk_kernel_source and compiled at run time by the Metal framework (seastate_device_metal.cpp adds
//      the entry points). No offline Metal compiler is needed.
//  The text stays inside the common subset of C++ and MSL: int, float, structs of them, no double (Apple
//  GPUs have no fp64), no library calls, no preprocessor directives, no string literals. 'device' and
//  'constant' are the MSL address spaces (defined away, and const, in C++). Three names are defined
//  outside the text for both sides: sdk_sqrt, sdk_exp, sdk_max.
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

#define SDK_DEVICE_SOURCE(...)                                 \
    static const char *const sdk_kernel_source = #__VA_ARGS__; \
    namespace sdk_kern {                                       \
    __VA_ARGS__                                                \
    }

#include <cmath>

namespace sdk_kern {
inline float sdk_sqrt(float x) { return std::sqrt(x); }
inline float sdk_exp(float x) { return std::exp(x); }
inline float sdk_max(float a, float b) { return a > b ? a : b; }
}  // namespace sdk_kern

#define device
#define constant const

SDK_DEVICE_SOURCE(

    struct sdk_par {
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

    struct sdk_sa {
        float s, dc, dp, dm;
    };

    inline int sdk_dir(const sdk_par P, int m) {
        if(P.per != 0)
            return m < 0 ? m + P.ndir : (m >= P.ndir ? m - P.ndir : m);

        return (m >= 0 && m < P.ndir) ? m : -1;
    }

    inline float sdk_e(const sdk_par P, const device float *N, const device float *fr, int l, int m) {
        if(l < 0)
            return 0.0f;

        const int mm = sdk_dir(P, m);

        if(mm < 0)
            return 0.0f;

        const int lr = l < P.nsig ? l : P.nsig - 1;
        return fr[P.otps + l] * N[lr * P.ndir + mm];
    }

    inline sdk_sa sdk_half(const sdk_par P, const device float *N, const device float *fr, float cons, int l, int m, int sg) {
        sdk_sa r;
        r.s = 0.0f;
        r.dc = 0.0f;
        r.dp = 0.0f;
        r.dm = 0.0f;

        if(l < 0)
            return r;

        const float e00 = sdk_e(P, N, fr, l, m);

        if(!(e00 > 0.0f))
            return r;

        const float ca = cons * fr[P.oaf + l];
        const int a1 = m + sg * P.idp1, a0 = m + sg * P.idp;
        const int b1 = m - sg * P.idm1, b0 = m - sg * P.idm;

        const float ep = P.awg[0] * sdk_e(P, N, fr, l + P.isp1, a1) + P.awg[1] * sdk_e(P, N, fr, l + P.isp1, a0) + P.awg[2] * sdk_e(P, N, fr, l + P.isp, a1) + P.awg[3] * sdk_e(P, N, fr, l + P.isp, a0);
        const float em = P.awg[4] * sdk_e(P, N, fr, l + P.ism1, b1) + P.awg[5] * sdk_e(P, N, fr, l + P.ism1, b0) + P.awg[6] * sdk_e(P, N, fr, l + P.ism, b1) + P.awg[7] * sdk_e(P, N, fr, l + P.ism, b0);

        const float factor = ca * e00;
        const float saa = e00 * (ep * P.dal1 + em * P.dal2);
        const float sab = saa - ep * em * P.dal3;

        r.s = factor * sab;
        r.dc = ca * (saa + sab);
        r.dp = factor * (P.dal1 * e00 - P.dal3 * em);
        r.dm = factor * (P.dal2 * e00 - P.dal3 * ep);
        return r;
    }

    inline int sdk_row(const sdk_par P, int k) {
        return k < 2 ? P.isp1 : (k < 4 ? P.isp : (k < 6 ? P.ism1 : P.ism));
    }

    inline int sdk_off(const sdk_par P, int k) {
        return k < 4 ? ((k & 1) != 0 ? P.idp : P.idp1) : ((k & 1) != 0 ? P.idm : P.idm1);
    }

    inline void sdk_moments(const sdk_par P, int c, const device float *Nall, const device float *fr,
                            const device float *kc, const device float *depth, device float *cons) {
        const device float *N = Nall + c * P.nbin;
        const device float *k = kc + c * P.nsig;
        float etot = 0.0f, edrk = 0.0f, elast = 0.0f;

        for(int l = 0; l < P.nsig; ++l)
        {
            float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
            const device float *Nl = N + l * P.ndir;
            int m = 0;

            for(; m + 4 <= P.ndir; m += 4)
            {
                s0 += Nl[m];
                s1 += Nl[m + 1];
                s2 += Nl[m + 2];
                s3 += Nl[m + 3];
            }
            for(; m < P.ndir; ++m)
                s0 += Nl[m];

            const float el = ((s0 + s1) + (s2 + s3)) * fr[l];
            etot += el;
            edrk += el / sdk_sqrt(sdk_max(k[l], 1.0e-12f));
            elast = el;
        }

        etot += elast * P.tail_e;
        edrk += elast * P.tail_k / sdk_sqrt(sdk_max(k[P.nsig - 1], 1.0e-12f));

        float cn = 0.0f;

        if(etot > 0.0f && edrk > 0.0f)
        {
            const float km = (etot / edrk) * (etot / edrk);
            const float x = sdk_max(0.75f * depth[c] * km, 0.5f);
            cn = P.grav4inv * (1.0f + P.cs1 / x * (1.0f - P.cs2 * x) * sdk_exp(P.cs3 * x));
        }

        cons[c] = cn;
    }

    inline void sdk_sa_all(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *fr,
                           const device float *cons, device float *W) {
        const int c = P.cell0 + cb;
        const device float *N = Nall + c * P.nbin;
        const float cn = cons[c];
        const int q = ((cb * P.nrow + l) * P.ndir + m) * 8;

        const sdk_sa c1 = sdk_half(P, N, fr, cn, l, m, 1);
        const sdk_sa c2 = sdk_half(P, N, fr, cn, l, m, -1);

        W[q] = c1.s;
        W[q + 1] = c1.dc;
        W[q + 2] = c1.dp;
        W[q + 3] = c1.dm;
        W[q + 4] = c2.s;
        W[q + 5] = c2.dc;
        W[q + 6] = c2.dp;
        W[q + 7] = c2.dm;
    }

    inline void sdk_gather(const sdk_par P, int m, int l, int cb, const device float *fr,
                           const device float *W, device float *Sout, device float *Lout) {
        const int c = P.cell0 + cb;
        const device float *Wc = W + cb * P.nrow * P.ndir * 8;
        const int q0 = (l * P.ndir + m) * 8;

        float sE = -2.0f * (Wc[q0] + Wc[q0 + 4]);
        float lv = -2.0f * (Wc[q0 + 1] + Wc[q0 + 5]);

        for(int k = 0; k < 8; ++k)
        {
            const int lr = l - sdk_row(P, k);

            if(lr >= 0)
            {
                const int d = k < 4 ? -sdk_off(P, k) : sdk_off(P, k);
                const int ma = sdk_dir(P, m + d), mb = sdk_dir(P, m - d);
                const int o = k < 4 ? 2 : 3;

                if(ma >= 0)
                {
                    const int qa = (lr * P.ndir + ma) * 8;
                    sE += P.awg[k] * Wc[qa];
                    lv += P.swg[k] * Wc[qa + o];
                }

                if(mb >= 0)
                {
                    const int qb = (lr * P.ndir + mb) * 8 + 4;
                    sE += P.awg[k] * Wc[qb];
                    lv += P.swg[k] * Wc[qb + o];
                }
            }
        }

        const int q = c * P.nbin + l * P.ndir + m;
        Sout[q] = sE * fr[P.ors + l];
        Lout[q] = lv;
    }

    struct sdk_mp {
        float s, ap, am;
    };

    inline sdk_mp sdk_mp_half(const sdk_par P, const device float *N, const device float *fr, float cons, int l, int m, int sg) {
        sdk_mp r;
        r.s = 0.0f;
        r.ap = 0.0f;
        r.am = 0.0f;

        if(l < 0)
            return r;

        const float e00 = sdk_e(P, N, fr, l, m);

        if(!(e00 > 0.0f))
            return r;

        const float ca = cons * fr[P.oaf + l];
        const int a1 = m + sg * P.idp1, a0 = m + sg * P.idp;
        const int b1 = m - sg * P.idm1, b0 = m - sg * P.idm;

        const float ep = P.awg[0] * sdk_e(P, N, fr, l + P.isp1, a1) + P.awg[1] * sdk_e(P, N, fr, l + P.isp1, a0) + P.awg[2] * sdk_e(P, N, fr, l + P.isp, a1) + P.awg[3] * sdk_e(P, N, fr, l + P.isp, a0);
        const float em = P.awg[4] * sdk_e(P, N, fr, l + P.ism1, b1) + P.awg[5] * sdk_e(P, N, fr, l + P.ism1, b0) + P.awg[6] * sdk_e(P, N, fr, l + P.ism, b1) + P.awg[7] * sdk_e(P, N, fr, l + P.ism, b0);

        const float saa = e00 * (ep * P.dal1 + em * P.dal2);
        const float s = ca * e00 * (saa - ep * em * P.dal3);
        const float dm = s < 0.0f ? -s : 0.0f;

        r.s = s;
        r.ap = ep > 0.0f ? dm / ep : 0.0f;
        r.am = em > 0.0f ? dm / em : 0.0f;
        return r;
    }

    inline void sdk_mp_all(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *fr,
                           const device float *cons, device float *W) {
        const int c = P.cell0 + cb;
        const device float *N = Nall + c * P.nbin;
        const float cn = cons[c];
        const int q = ((cb * P.nrow + l) * P.ndir + m) * 6;

        const sdk_mp c1 = sdk_mp_half(P, N, fr, cn, l, m, 1);
        const sdk_mp c2 = sdk_mp_half(P, N, fr, cn, l, m, -1);

        W[q] = c1.s;
        W[q + 1] = c1.ap;
        W[q + 2] = c1.am;
        W[q + 3] = c2.s;
        W[q + 4] = c2.ap;
        W[q + 5] = c2.am;
    }

    inline void sdk_mp_gather(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *fr,
                              const device float *W, const device float *Rall, device float *Gout, device float *Lout) {
        const int c = P.cell0 + cb;
        const device float *N = Nall + c * P.nbin;
        const device float *R = Rall + c * P.nbin;
        const device float *Wc = W + cb * P.nrow * P.ndir * 6;
        const int q0 = (l * P.ndir + m) * 6;
        const float ec = sdk_e(P, N, fr, l, m);
        float g = 0.0f, lv = 0.0f;

        for(int h = 0; h < 2; ++h)
        {
            const int sg = 1 - 2 * h;
            const float s = Wc[q0 + 3 * h];

            if(s > 0.0f && ec > 0.0f)
                lv += 2.0f * s / ec;

            if(s < 0.0f)
                for(int k = 0; k < 8; ++k)
                {
                    const int ls = l + sdk_row(P, k);

                    if(ls >= 0 && ls < P.nsig)
                    {
                        const int ms = sdk_dir(P, m + (k < 4 ? sg : -sg) * sdk_off(P, k));

                        if(ms >= 0)
                            g += Wc[q0 + 3 * h + (k < 4 ? 1 : 2)] * fr[P.omp + 16 * l + 8 + k] * sdk_e(P, N, fr, ls, ms) * (P.gonly != 0 ? R[ls * P.ndir + ms] : 1.0f);
                    }
                }

            for(int k = 0; k < 8; ++k)
            {
                const int lc = l - sdk_row(P, k);

                if(lc >= 0)
                {
                    const int mc = sdk_dir(P, m - (k < 4 ? sg : -sg) * sdk_off(P, k));

                    if(mc >= 0)
                    {
                        const int qc = (lc * P.ndir + mc) * 6 + 3 * h;
                        const float sc = Wc[qc];

                        lv += Wc[qc + (k < 4 ? 1 : 2)];

                        if(sc > 0.0f && lc < P.nsig)
                            g += fr[P.omp + 16 * lc + k] * sc * (P.gonly != 0 ? R[lc * P.ndir + mc] : 1.0f);
                    }
                }
            }
        }

        const int q = c * P.nbin + l * P.ndir + m;
        Gout[q] = g;

        if(P.gonly == 0)
            Lout[q] = lv;
    }

    inline void sdk_mp_ratio(const sdk_par P, int m, int l, int cb, const device float *Nall, const device float *A,
                             const device float *B, const device float *G, const device float *L, const device int *slot,
                             device float *NS, device float *R) {
        const int c = P.cell0 + cb;
        const int q = c * P.nbin + l * P.ndir + m;
        const int s = slot[c];

        if(s < 0)
        {
            R[q] = 1.0f;
            return;
        }

        const float n = Nall[q];
        const float den = B[q] + L[q];
        const float nstar = den > 0.0f ? (A[q] + G[q]) / den : n;
        const int qs = s * P.nbin + l * P.ndir + m;
        float r = 1.0f;

        if(n > 0.0f)
        {
            const float old = NS[qs];
            float cf = 1.0f;

            if(old > 0.0f)
            {
                cf = n / old;
                cf = cf < 0.25f ? 0.25f : (cf > 4.0f ? 4.0f : cf);
            }

            r = cf * nstar / n;
        }

        NS[qs] = nstar;
        R[q] = r;
    }

)

#undef device
#undef constant

#endif
