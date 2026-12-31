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

#ifndef NHFLOW_DEVICE_KERNELS_H_
#define NHFLOW_DEVICE_KERNELS_H_

#include <cmath>

//  The kernels of the NHFLOW device path (A 500): the explicit hydrostatic
//  step (A 510 2/3, A 520 0), written once and compiled three times (the
//  pattern of sflow_device_kernels.h):
//
//    - as Metal Shading Language for the Apple GPU (A 500 1): the text below,
//      stringified into nhf_kernel_source and compiled at run time
//      (nhflow_device_metal.cpp adds the entry points),
//    - as C++ in namespace nhk32 (sfr = float): the reference device
//      (A 500 2), the same arithmetic in loops on the CPU,
//    - as C++ in namespace nhk64 (sfr = double): the same scheme in double
//      (A 500 3), which agrees with the CPU step to round-off.
//
//  The text stays inside the common subset of C++ and MSL: int, sfr, nhf_u8,
//  structs, no long, no double, no library calls but nhf_sqrt, nhf_cos,
//  nhf_sin and nhf_exp (the waves of the relaxation zones), no
//  preprocessor directives.  A constant that is not exact in single
//  precision (9.81, 1/3, the weights of a stage) comes in the parameters, so
//  that the double device has the CPU's numbers.
//
//  The arrays have the layout of the CPU arrays of the rank (lexer imin, jmin,
//  kmin, imax, jmax, kmax, kmaxF: IJK, IJ, FIJK), the flags of the grid are
//  the CPU's (flag1-4, flag7, the slice flags, DF, wet, deep as bytes), the
//  loops of a kernel are those of the CPU code (ULOOP, VLOOP, WLOOP, LOOP,
//  SLICELOOP1/2/4 with their checks).  The ghost cells are not written by
//  the kernels: the device applies the gather lists nhflow_device took from
//  the CPU's own ghost cell routines (nhk_ghost).
//
//  The scheme is the one of nhflow_momentum_RK2/RK3 with A 520 0, A 511 1
//  (HLL), A 514 4 (WENO5-JS in x and y, limited slopes in sigma), A 512 0,
//  A 519 0, A 540 1 with all cells wet:
//    nhk_etaface   nhflow_reconstruct_weno::reconstruct_2D_x/_y (with
//                  wetdry_x/_y) and reconstruct_2D_WL (Ds, Dn, De, Dw)
//    nhk_xface     reconstruct_3D_x of U, UH, VH, WH, nhflow_signal_speed,
//                  the four HLL fluxes of an x-face (nhflow_HLL aij_E,
//                  aij_U, aij_V, aij_W with nhflow_flux_face.h)
//    nhk_yface     the same for a y-face
//    nhk_fzero     aij_E: no continuity flux next to a dry cell
//    nhk_level     nhflow_fsf_f::rk2_step1/2, rk3_step1/2/3: the column
//                  divergence and the level of the stage
//    nhk_omega     nhflow_sigma::omega_update
//    nhk_fz        reconstruct_3D_z (A 514 4) of U, V, W and
//                  nhflow_face::zflux
//    nhk_mom       nhflow_pjm_hs::upgrad/vpgrad, the divergence of the
//                  fluxes and the update of the stage (UH, VH, WH)
//    nhk_vel       nhflow_momentum_func::velcalc (twice: phase_P1 and P2)
//    nhk_ghost     a ghost cell list f[g] = c0 + c1 f[s]
//    nhk_reduce    a row: the largest |U|, |V|, |W|, WL, |omega|, a dry
//                  cell, a value that is not finite (nhflow_timestep)
//    nhk_wtarget   iowave::nhflow_precalc_relax: the wave of the generation
//                  zone at the start of the step, eta of a column and u, v, w
//                  of its cells at z = ZSP - phimean, from harmonics
//                  (wave_harm, nhflow_device_waves.h)
//    nhk_wrelax    iowave::U_relax, V_relax, W_relax: the generation zone and
//                  the beach on U, UH, V, VH, W, WH (phase_E); WL_relax is part
//                  of nhk_level
//
//  What differs from the CPU, by design: eta, the deviation from still
//  water, is the prognostic level (eta_s = a eta0 + (1-a) eta_i + (1-a) dt K)
//  and WL = eta + depth; the CPU steps WL and takes eta = WL - depth.  In
//  double the two agree to round-off, in single precision the level of a
//  small wave on deep water keeps its digits.

#define NHF_INL inline __attribute__((always_inline))

//  cells of a row per work item of nhk_reduce: the rows are the i of the grid
#define NHF_RED 8

#define NHF_DEVICE_SOURCE(...)                                 \
    static const char *const nhf_kernel_source = #__VA_ARGS__; \
    namespace nhk32 {                                          \
    typedef float sfr;                                         \
    typedef unsigned char nhf_u8;                              \
    NHF_INL sfr nhf_sqrt(sfr x) { return std::sqrt(x); }       \
    NHF_INL sfr nhf_cos(sfr x) { return std::cos(x); }         \
    NHF_INL sfr nhf_sin(sfr x) { return std::sin(x); }         \
    NHF_INL sfr nhf_exp(sfr x) { return std::exp(x); }         \
    NHF_INL sfr nhf_log(sfr x) { return std::log(x); }         \
    __VA_ARGS__                                                \
    }                                                          \
    namespace nhk64 {                                          \
    typedef double sfr;                                        \
    typedef unsigned char nhf_u8;                              \
    NHF_INL sfr nhf_sqrt(sfr x) { return std::sqrt(x); }       \
    NHF_INL sfr nhf_cos(sfr x) { return std::cos(x); }         \
    NHF_INL sfr nhf_sin(sfr x) { return std::sin(x); }         \
    NHF_INL sfr nhf_exp(sfr x) { return std::exp(x); }         \
    NHF_INL sfr nhf_log(sfr x) { return std::log(x); }         \
    __VA_ARGS__                                                \
    }

#define device
#define thread

NHF_DEVICE_SOURCE(

    struct nhf_par {
        int imin, jmin, kmin;  // the layout of the rank (lexer)
        int imax, jmax, kmax, kmaxF;
        int sjk, sjf;  // jmax kmax, jmax kmaxF
        int mg;        // marge: index of cell i in DXN, DXP .. is i + mg
        int knox, knoy, knoz;
        int ulast, vlast, wlast;
        int jdir;        // j_dir
        int i0, j0, k0;  // the first cell of the launch
        int ni, nj, nk;  // its extent (k fastest, then j, then i)
        int n;           // work items of a list launch (nhk_ghost)
        int form;        // nhk_level: 0 a eta0 + (1-a) eta_i + (1-a) dt K, 1 the increment form of RK3 stage 3
        int a532;        // Froude number limiter area (A 532)
        int zero;        // the cell value 0 (scalars of the reduction rows)
        int fric;        // A 519 (nhflow_bcmom): 1 the bed friction of the bottom cells after the update of the stage,
                         // 2 the friction of the wall faces (A 519 2) in the momenta
        int wsw;         // the relaxation zones (nhk_level, nhk_wtarget, nhk_wrelax): 1 the level, 2 u, 4 v, 8 w
                         // are relaxed in the generation zone (iowave h_switch, u_, v_, w_switch), 16 the wave
                         // is inside its time window
        int nlim;        // nhk_vel: the Froude limiter once (the two velcalc of a stage with the projection) or twice
        int xsl;         // the projection (nhk_pmat): 1 the x- side, 2 the x+ side is a slip wall (nhflow_xwall_slip)
        int dw;          // A 541 > 0: a dry column of the grid next to a non-hydrostatic one is a wall (nhflow_drywall.h)
        int dif;         // the implicit momentum diffusion (A 512 2, nhflow_idiff): 1 on, 2 A 518 2 (no-slip bed),
                         // 4 the bed friction of A 519 in the system (bed_implicit), 8 A 513 2 (else 1), 16 the vertical
                         // faces of u, v split into the horizontal and vertical viscosities (A 561, A 556 < 1)
        sfr g;           // |W 22|
        sfr g981;        // 9.81 (signal speeds, limiter)
        sfr dt;
        sfr c0, c1;  // weights of the stage: of the state of the start of the step, of the input of the stage
        sfr cdt;     // (1-a) dt as the CPU forms it
        sfr ydir;    // y_dir
        sfr a544, a531;
        sfr psi, eps;  // WENO5-JS (weno_nug_func: psi 1e-6, epsilon 0)
        sfr wdc;       // A 544 + 1e-6: below it a cell dries (nhflow_fsf_f::wetdry, eps)
        sfr wph;       // the phase of the wave at the time of the targets, - omega t + phase0 in [0, 2 pi)
        sfr wrp;       // the ramp of the generation zone (iowave::ramp, B 101)
        sfr w1;        // the projection: W 1 (the density), 1 / W 1 as the CPU forms it, alpha of the stage
        sfr rw1;
        sfr alf;
        sfr wdeep;  // A 545 A 544: no non-hydrostatic pressure at or below this water depth (nhflow_fsf_f::wetdry)
        sfr a541;   // A 541: the depth of a cliff column in horizontal cells (nhflow_drywall::cliff)
        sfr b57;    // B 57: the roughness of side and top walls (A 519 2)
        sfr pad5;
        int a[48];  // the arrays of the launch (element offsets in their block)
    };

    NHF_INL int nhf_c(const nhf_par P, int i, int j, int k) {
        return (i - P.imin) * P.sjk + (j - P.jmin) * P.kmax + (k - P.kmin);
    }

    //  a dry column of the grid next to a non-hydrostatic one is a wall with A 541 (nhflow_drywall::wall)
    //  fs4: flagslice4 > 0 (byte), wt: wet
    NHF_INL bool nhf_dwall(const nhf_par P, const device nhf_u8 *fs4, const device nhf_u8 *wt, int q) {
        return P.dw != 0 && fs4[q] == 1 && wt[q] == 0;
    }

    NHF_INL int nhf_s(const nhf_par P, int i, int j) {
        return (i - P.imin) * P.jmax + (j - P.jmin);
    }

    NHF_INL int nhf_f(const nhf_par P, int i, int j, int k) {
        return (i - P.imin) * P.sjf + (j - P.jmin) * P.kmaxF + (k - P.kmin);
    }

    NHF_INL sfr nhf_min(sfr a, sfr b) { return a < b ? a : b; } NHF_INL sfr nhf_max(sfr a, sfr b) { return a > b ? a : b; } NHF_INL sfr nhf_abs(sfr a) { return a < 0.0f ? -a : a; }

    //  WENO5-JS of weno_nug_func with the coefficients of one face: c the 36 numbers of the index (qf[6][2], isf[6][3],
    //  cf[6] of row i + marge, nhflow_device::weno_tables); up 0 the left state of the face from q1..q5 = f[-2..2], 3 the right state
    //  from q1..q5 = f[-1..3] (nhflow_reconstruct_weno.cpp: weno_face)
    NHF_INL sfr nhf_weno(const device sfr *c, int up, sfr q1, sfr q2, sfr q3, sfr q4, sfr q5, sfr psi, sfr eps) {
        const sfr dq12 = q1 - q2;
        const sfr dq23 = q2 - q3;
        const sfr dq32 = q3 - q2;
        const sfr dq34 = q3 - q4;
        const sfr dq43 = q4 - q3;
        const sfr dq54 = q5 - q4;

        const device sfr *s = c + 12;
        const sfr is1 = s[3 * up + 0] * dq54 * dq54 + s[3 * up + 1] * (dq54) * (dq34) + s[3 * up + 2] * dq34 * dq34;
        const sfr is2 = s[3 * up + 3] * dq23 * dq23 + s[3 * up + 4] * (dq43) * (dq23) + s[3 * up + 5] * dq43 * dq43;
        const sfr is3 = s[3 * up + 6] * dq12 * dq12 + s[3 * up + 7] * (dq32) * (dq12) + s[3 * up + 8] * dq32 * dq32;

        const sfr c1 = c[30 + up];
        const sfr c2 = c[31 + up];
        const sfr c3 = c[32 + up];

        const sfr a1 = is1 + psi;
        const sfr a2 = is2 + psi;
        const sfr a3 = is3 + psi;

        const sfr w1 = c1 / (eps + (a1 * a1) * (c1 / (a1 * a1) + c2 / (a2 * a2) + c3 / (a3 * a3)));
        const sfr w2 = c2 / (eps + (a2 * a2) * (c1 / (a1 * a1) + c2 / (a2 * a2) + c3 / (a3 * a3)));
        const sfr w3 = c3 / (eps + (a3 * a3) * (c1 / (a1 * a1) + c2 / (a2 * a2) + c3 / (a3 * a3)));

        const device sfr *q = c + 2 * up;

        if(up == 0)
            return w1 * (q4 + q[0] * (q3 - q4) - q[1] * (q5 - q4)) + w2 * (q3 + q[2] * (q4 - q3) - q[3] * (q2 - q3)) + w3 * (q2 + q[4] * (q1 - q2) + q[5] * (q3 - q2));

        return w1 * (q4 + q[0] * (q3 - q4) + q[1] * (q5 - q4)) + w2 * (q3 + q[2] * (q2 - q3) - q[3] * (q4 - q3)) + w3 * (q2 + q[4] * (q3 - q2) - q[5] * (q1 - q2));
    }

    //  the left and right state at the face between f[0] and f[st]
    NHF_INL void nhf_weno_face(const device sfr *c, const device sfr *f, int st, sfr psi, sfr eps, thread sfr &fs, thread sfr &fn) {
        fs = nhf_weno(c, 0, f[-2 * st], f[-st], f[0], f[st], f[2 * st], psi, eps);
        fn = nhf_weno(c, 3, f[-st], f[0], f[st], f[2 * st], f[3 * st], psi, eps);
    }

    //  the limited slope of nhflow_gradient / nhflow_fsf_f::limiter
    NHF_INL sfr nhf_lim2(sfr v1, sfr v2) {
        sfr denom = nhf_abs(v1) + nhf_abs(v2);
        denom = nhf_abs(denom) > 1.0e-10f ? denom : 1.0e10f;
        return (v1 * nhf_abs(v2) + nhf_abs(v1) * v2) / denom;
    }

    //  the limiter of nhflow_reconstruct_weno::reconstruct_3D_z (A 514 4)
    NHF_INL sfr nhf_limz(sfr v1, sfr v2) {
        const sfr r = v2 / (nhf_abs(v1) > 1.0e-10f ? v1 : 1.0e20f);
        sfr phi = 0.0f;

        if(r >= 0.0f && r < 0.5f)
            phi = 2.0f * r;

        if(r >= 0.5f && r < 1.0f)
            phi = 1.0f;

        if(r >= 1.0f)
            phi = nhf_min(nhf_min(r, 2.0f), 2.0f / (1.0f + r));

        return 0.5f * phi * (v1 + v2);
    }

    //  the HLL flux of a face
    NHF_INL sfr nhf_hll(sfr SL, sfr SR, sfr fl, sfr fr, sfr dq) {
        if(SL >= 0.0f)
            return fl;

        if(SR <= 0.0f)
            return fr;

        sfr denom = SR - SL;
        denom = nhf_abs(denom) > 1.0e-10f ? denom : 1.0e10f;

        return (SR * fl - SL * fr + SR * SL * dq) / denom;
    }

    //  the wet run of the stencil of a face state (nhflow_reconstruct_weno::wetdry_x/_y)
    NHF_INL int nhf_wetrun(const device nhf_u8 *wet, int q, int st, int a, int b) {
        for(int m = a; m <= b; ++m)
            if(wet[q + m * st] == 0)
                return 0;
        return 1;
    }

    //  slope_wd of nhflow_reconstruct_weno: the van Leer slope, 0 in a dry cell and next to one
    NHF_INL sfr nhf_slope_wd(const nhf_par P, const device nhf_u8 *wet, int q, sfr fm, sfr f0, sfr fp, sfr dm, sfr dp) {
        if(wet[q] == 0 || wet[q + P.jmax] == 0 || wet[q - P.jmax] == 0 || (P.jdir == 1 && (wet[q + 1] == 0 || wet[q - 1] == 0)))
            return 0.0f;

        const sfr v1 = (fp - f0) / dp;
        const sfr v2 = (f0 - fm) / dm;
        sfr d = nhf_abs(v1) + nhf_abs(v2);
        d = nhf_abs(d) > 1.0e-10f ? d : 1.0e10f;
        return (v1 * nhf_abs(v2) + nhf_abs(v1) * v2) / d;
    }

    //  eta at the faces of a column (2D): one work item per (i,j), i 0..knox-1, j 0..knoy-1
    //  a: eta, depth, ETAs, ETAn, ETAe, ETAw, Ds, Dn, De, Dw, CX, CY, DXP, DYP; b: wet, flagslice1, flagslice2; a[17] WL,
    //  [18] the still water depth of the x-faces, [19] the depth of the x-faces of the step (out: the depth of the wet side
    //  at a dry column, nhflow_fsf_f::wetdry_fluxes), [20], [21] of the y-faces
    NHF_INL void nhk_etaface(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        const device sfr *eta = F + P.a[0];
        const device sfr *dep = F + P.a[1];
        const device sfr *dxp = F + P.a[12];
        const device sfr *dyp = F + P.a[13];
        const device nhf_u8 *wet = B + P.a[14];
        const int sx = P.jmax;

        if(i < P.knox - P.ulast && B[P.a[15] + q] > 0)
        {
            const device sfr *c = F + P.a[10] + 36 * (i + P.mg);
            sfr fs, fn;
            nhf_weno_face(c, eta + q, sx, P.psi, P.eps, fs, fn);

            const int ip = i + P.mg;

            if(nhf_wetrun(wet, q, sx, -2, 2) == 0)
                fs = eta[q] + 0.5f * dxp[ip - 1] * nhf_slope_wd(P, wet, q, eta[q - sx], eta[q], eta[q + sx], dxp[ip - 1], dxp[ip]);

            if(nhf_wetrun(wet, q, sx, -1, 3) == 0)
                fn = eta[q + sx] - 0.5f * dxp[ip] * nhf_slope_wd(P, wet, q + sx, eta[q], eta[q + sx], eta[q + 2 * sx], dxp[ip], dxp[ip + 1]);

            sfr Ds = nhf_max(fs + 0.5f * (dep[q + sx] + dep[q]), P.a544);
            sfr Dn = nhf_max(fn + 0.5f * (dep[q + sx] + dep[q]), P.a544);
            sfr dfx = F[P.a[18] + q];

            // the faces of a dry column (nhflow_fsf_f::wetdry_fluxes): the level and the depth of the wet side
            const int w0 = wet[q], w1 = wet[q + sx];

            if(w0 == 1 && w1 == 0)
            {
                fs = fn = eta[q];
                Ds = Dn = F[P.a[17] + q];
                dfx = dep[q];
            }

            else if(w0 == 0 && w1 == 1)
            {
                fs = fn = eta[q + sx];
                Ds = Dn = F[P.a[17] + q + sx];
                dfx = dep[q + sx];
            }

            else if(w0 == 0 && w1 == 0)
            {
                fs = eta[q];
                Ds = F[P.a[17] + q];
                fn = eta[q + sx];
                Dn = F[P.a[17] + q + sx];
            }

            F[P.a[2] + q] = fs;
            F[P.a[3] + q] = fn;
            F[P.a[6] + q] = Ds;
            F[P.a[7] + q] = Dn;
            F[P.a[19] + q] = dfx;
        }

        if(P.jdir == 1 && j < P.knoy - P.vlast && B[P.a[16] + q] > 0)
        {
            const device sfr *c = F + P.a[11] + 36 * (j + P.mg);
            sfr fe, fw;
            nhf_weno_face(c, eta + q, 1, P.psi, P.eps, fe, fw);

            const int jp = j + P.mg;

            if(nhf_wetrun(wet, q, 1, -2, 2) == 0)
                fe = eta[q] + 0.5f * dyp[jp - 1] * nhf_slope_wd(P, wet, q, eta[q - 1], eta[q], eta[q + 1], dyp[jp - 1], dyp[jp]);

            if(nhf_wetrun(wet, q, 1, -1, 3) == 0)
                fw = eta[q + 1] - 0.5f * dyp[jp] * nhf_slope_wd(P, wet, q + 1, eta[q], eta[q + 1], eta[q + 2], dyp[jp], dyp[jp + 1]);

            sfr De = nhf_max(fe + 0.5f * (dep[q + 1] + dep[q]), P.a544);
            sfr Dw = nhf_max(fw + 0.5f * (dep[q + 1] + dep[q]), P.a544);
            sfr dfy = F[P.a[20] + q];

            const int w0 = wet[q], w1 = wet[q + 1];

            if(w0 == 1 && w1 == 0)
            {
                fe = fw = eta[q];
                De = Dw = F[P.a[17] + q];
                dfy = dep[q];
            }

            else if(w0 == 0 && w1 == 1)
            {
                fe = fw = eta[q + 1];
                De = Dw = F[P.a[17] + q + 1];
                dfy = dep[q + 1];
            }

            else if(w0 == 0 && w1 == 0)
            {
                fe = eta[q];
                De = F[P.a[17] + q];
                fw = eta[q + 1];
                Dw = F[P.a[17] + q + 1];
            }

            F[P.a[4] + q] = fe;
            F[P.a[5] + q] = fw;
            F[P.a[8] + q] = De;
            F[P.a[9] + q] = Dw;
            F[P.a[21] + q] = dfy;
        }
    }

    //  the signal speeds of a face (nhflow_signal_speed): s, n the left and right state; wP, wN wet flags; dP, dN the
    //  codes of DF (1: DF 1, 2: DF < 0, 0 otherwise)
    NHF_INL void nhf_speeds(const nhf_par P, sfr us, sfr un, sfr Ds, sfr Dn, int wP, int wN, int dP, int dN,
                            thread sfr &SL, thread sfr &SR) {
        const sfr cs = nhf_sqrt(P.g981 * Ds);
        const sfr cn = nhf_sqrt(P.g981 * Dn);
        const sfr usx = 0.5f * (us + un) + cs - cn;
        const sfr dsx = 0.5f * (cs + cn) + 0.25f * (us - un);

        SL = 0.0f;
        SR = 0.0f;

        if((wP == 1 && wN == 1) && (dP == 1 && dN == 1))
        {
            SL = nhf_min(us - cs, usx - dsx);
            SR = nhf_max(un + cn, usx + dsx);
        }

        else if((wP == 0 && wN == 1) || (dP == 2 && dN == 1))
        {
            SL = un - 2.0f * cn;
            SR = un + cn;
        }

        else if((wP == 1 && wN == 0) || (dP == 1 && dN == 2))
        {
            SL = us - cs;
            SR = us + 2.0f * cs;
        }
    }

    //  one x-face (ULOOP): i 0..knox-ulast-1, all j, k
    //  a: U, UH, VH, WH, Ds, Dn, ETAs, ETAn, dfx, CX, FXE, FXU, FXV, FXW, Ss (-1: not kept); b: flag1, wet, DF; a[18]: Sn
    NHF_INL void nhk_xface(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[15] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        const int st = P.sjk;
        const device sfr *c = F + P.a[9] + 36 * (i + P.mg);

        sfr us, un, uhs, uhn, vhs, vhn, whs, whn;
        nhf_weno_face(c, F + P.a[0] + n, st, P.psi, P.eps, us, un);
        nhf_weno_face(c, F + P.a[1] + n, st, P.psi, P.eps, uhs, uhn);
        nhf_weno_face(c, F + P.a[2] + n, st, P.psi, P.eps, vhs, vhn);
        nhf_weno_face(c, F + P.a[3] + n, st, P.psi, P.eps, whs, whn);

        // a face of a dry column: no velocities (nhflow_fsf_f::wetdry_fluxes)
        if(B[P.a[16] + q] == 0 || B[P.a[16] + q + P.jmax] == 0)
            us = un = uhs = uhn = vhs = vhn = whs = whn = 0.0f;

        const sfr Ds = F[P.a[4] + q];
        const sfr Dn = F[P.a[5] + q];
        const sfr es = F[P.a[6] + q];
        const sfr en = F[P.a[7] + q];
        const sfr df = F[P.a[8] + q];

        sfr SL, SR;
        nhf_speeds(P, us, un, Ds, Dn, B[P.a[16] + q], B[P.a[16] + q + P.jmax], B[P.a[17] + n], B[P.a[17] + n + st], SL, SR);

        //  nhflow_flux_face: U_s, U_n (pressure terms as the CPU forms them), V_s, W_s
        const sfr fUs = uhs * us + 0.5f * P.g * es * es + P.g * es * df;
        const sfr fUn = uhn * un + 0.5f * P.g * en * en + P.g * en * df;

        F[P.a[10] + n] = nhf_hll(SL, SR, uhs, uhn, Dn - Ds);
        F[P.a[11] + n] = nhf_hll(SL, SR, fUs, fUn, uhn - uhs);
        F[P.a[12] + n] = nhf_hll(SL, SR, us * vhs, un * vhn, vhn - vhs);
        F[P.a[13] + n] = nhf_hll(SL, SR, us * whs, un * whn, whn - whs);

        if(P.a[14] >= 0)
        {
            F[P.a[14] + n] = SL;
            F[P.a[18] + n] = SR;
        }
    }

    //  one y-face (VLOOP): all i, j 0..knoy-vlast-1, all k
    //  a: V, UH, VH, WH, De, Dw, ETAe, ETAw, dfy, CY, FYE, FYU, FYV, FYW, Se; b: flag2, wet, DF; a[18]: Sw
    NHF_INL void nhk_yface(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[15] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        const int st = P.kmax;
        const device sfr *c = F + P.a[9] + 36 * (j + P.mg);

        sfr ve, vw, uhe, uhw, vhe, vhw, whe, whw;
        nhf_weno_face(c, F + P.a[0] + n, st, P.psi, P.eps, ve, vw);
        nhf_weno_face(c, F + P.a[1] + n, st, P.psi, P.eps, uhe, uhw);
        nhf_weno_face(c, F + P.a[2] + n, st, P.psi, P.eps, vhe, vhw);
        nhf_weno_face(c, F + P.a[3] + n, st, P.psi, P.eps, whe, whw);

        if(B[P.a[16] + q] == 0 || B[P.a[16] + q + 1] == 0)
            ve = vw = uhe = uhw = vhe = vhw = whe = whw = 0.0f;

        const sfr De = F[P.a[4] + q];
        const sfr Dw = F[P.a[5] + q];
        const sfr ee = F[P.a[6] + q];
        const sfr ew = F[P.a[7] + q];
        const sfr df = F[P.a[8] + q];

        sfr SL, SR;
        nhf_speeds(P, ve, vw, De, Dw, B[P.a[16] + q], B[P.a[16] + q + 1], B[P.a[17] + n], B[P.a[17] + n + st], SL, SR);

        const sfr fVe = vhe * ve + 0.5f * P.g * ee * ee + P.g * ee * df;
        const sfr fVw = vhw * vw + 0.5f * P.g * ew * ew + P.g * ew * df;

        F[P.a[10] + n] = nhf_hll(SL, SR, vhe, vhw, Dw - De);
        F[P.a[11] + n] = nhf_hll(SL, SR, ve * uhe, vw * uhw, uhw - uhe);
        F[P.a[12] + n] = nhf_hll(SL, SR, fVe, fVw, vhw - vhe);
        F[P.a[13] + n] = nhf_hll(SL, SR, ve * whe, vw * whw, whw - whe);

        if(P.a[14] >= 0)
        {
            F[P.a[14] + n] = SL;
            F[P.a[18] + n] = SR;
        }
    }

    //  no continuity flux through the faces of a wet cell to a dry one (nhflow_HLL::aij_E; LOOP WETDRY)
    //  a: FXE, FYE; b: flag4, wet
    NHF_INL void nhk_fzero(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const device nhf_u8 *wet = B + P.a[3];

        if(B[P.a[2] + n] == 0 || wet[q] == 0)
            return;

        if(wet[q + P.jmax] == 0)
            F[P.a[0] + n] = 0.0f;

        if(wet[q - P.jmax] == 0)
            F[P.a[0] + n - P.sjk] = 0.0f;

        if(wet[q + 1] == 0)
            F[P.a[1] + n] = 0.0f;

        if(wet[q - 1] == 0)
            F[P.a[1] + n - P.kmax] = 0.0f;
    }

    //  the level of the stage in a column (SLICELOOP4): i 0..knox-1, j 0..knoy-1
    //  a: FXE, FYE, eta0 (state of the start of the step), etai (input of the stage), etao (output), WL, depth, detadt,
    //  DXN, DYN, DZN; b: flag4, wet, flagslice4, dry (marks of a cell that would dry); [21] the background levels of the zone
    //  columns (2 z: the generation zone, the beach)
    NHF_INL void nhk_level(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        if(B[P.a[13] + q] == 0)
            return;

        const device sfr *fx = F + P.a[0];
        const device sfr *fy = F + P.a[1];
        const device sfr *dxn = F + P.a[8];
        const device sfr *dyn = F + P.a[9];
        const device sfr *dzn = F + P.a[10];
        const int ip = i + P.mg;
        const int jp = j + P.mg;

        sfr K = 0.0f;

        if(B[P.a[12] + q] == 1)
            for(int k = 0; k < P.knoz; ++k)
            {
                const int n = nhf_c(P, i, j, k);

                if(B[P.a[11] + n] > 0)
                    K += -dzn[k + P.mg] * ((fx[n] - fx[n - P.sjk]) / dxn[ip] + (fy[n] - fy[n - P.kmax]) / dyn[jp] * P.ydir);
            }

        const sfr e0 = F[P.a[2] + q];
        const sfr ei = F[P.a[3] + q];
        sfr eo;

        if(P.form == 0)
            eo = P.c0 * e0 + P.c1 * ei + P.cdt * K;
        else
            eo = ei + (P.c0 * (e0 - ei) + P.cdt * K);

        // the relaxation zones (iowave::WL_relax on the level of the stage): the generation zone to the still water depth
        // plus the ramped wave, the beach to still water; as deviations from still water (the level is eta)
        const int zi = (P.a[15] >= 0) ? I[P.a[15] + q] : -1;

        if(zi >= 0)
        {
            const int fl = B[P.a[16] + zi];
            const int wet = B[P.a[12] + q];

            if((fl & 1) != 0 && (P.wsw & 1) != 0 && wet == 1 && B[P.a[20] + q] == 1)
            {
                const sfr r = F[P.a[17] + zi];

                // with a background (B 523): its level plus the ramped wave
                if((fl & 8) != 0)
                    eo = (1.0f - r) * (F[P.a[21] + 2 * zi] + P.wrp * F[P.a[19] + zi]) + r * eo;
                else
                    eo = (1.0f - r) * (P.wrp * F[P.a[19] + zi]) + r * eo;
            }

            if((fl & 2) != 0 && wet == 1)
            {
                // with a background: to its level instead of still water
                if((fl & 16) != 0)
                {
                    const sfr rb = F[P.a[18] + zi];
                    eo = (1.0f - rb) * F[P.a[21] + 2 * zi + 1] + rb * eo;
                }
                else
                    eo = F[P.a[18] + zi] * eo;
            }
        }

        sfr wl = eo + F[P.a[6] + q];

        // single precision: a dry column (K = 0) at the level of A 544 keeps WL = A 544 (the CPU steps WL, which stays
        // A 544 in a column that dried, nhflow_fsf_f::wetdry). WL = eta + depth carries the round-off of eta = A 544 - depth,
        // half a unit of the last place of the depth (5e-7 m at 4 m, 4e-6 m at 60 m), and a column that wets again with WL
        // above A 544 + 1e-6 got U = UH/WL where the CPU has 0 (velcalc)
        if(sizeof(sfr) == 4 && B[P.a[12] + q] == 0)
        {
            const sfr dep = F[P.a[6] + q];
            const sfr cl = P.a544 - dep;

            if(nhf_abs(eo - cl) <= 4.0e-7f * (nhf_abs(dep) + 1.0f))
            {
                eo = cl;
                wl = P.a544;
            }
        }

        F[P.a[4] + q] = eo;
        F[P.a[5] + q] = wl;
        F[P.a[7] + q] = K;

        if(wl <= P.wdc)
            B[P.a[14] + q] = 1;
    }

    //  the targets of the generation zone (iowave::nhflow_precalc_relax with wave_eta_c and wave_uvw_c of a wave_harm): work
    //  item g = zone column z * knoz + k, columns that are not in the generation zone do nothing
    //  a: i, j of the zone columns (I), their flags (B), the constants of the wave (WVC), k x of the columns, eta of the
    //  columns (out), u, v, w of the cells (out, z knoz + k), WL, bed, ZP
    //  WVC: 0 k, 1 wD, 2 phimean, 3 cos, 4 sin of the direction, 5 pi, 6 2 pi, 7 harmonics, 8-12 E, 13-17 A,
    //  18-22 1/(1 + exp(-2 n k d)), 23 d (the depth of the theory); 24 1: a first-order irregular wave
    //  (wave_lib_irregular_1st) of 25 M components, 26 mu, 27 mv (the factors of u and v);
    //  [12] its 9 constants per component, [13] cos, [14] sin of the spatial phase per zone column and component,
    //  [15] cos, sin of - w t - e per component (the time of the targets)
    NHF_INL void nhk_wtarget(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk;
        const int z = g / P.nk;

        if((B[P.a[2] + z] & 1) == 0)
            return;

        const int i = I[P.a[0] + z];
        const int j = I[P.a[1] + z];
        const int q = nhf_s(P, i, j);
        const device sfr *W = F + P.a[3];

        sfr th = F[P.a[4] + z] + P.wph;

        if(th > W[5])
            th -= W[6];
        if(th > W[5])
            th -= W[6];

        const sfr c1 = nhf_cos(th);
        const sfr s1 = nhf_sin(th);

        // z of the cell (wave_interface::wave_uvw_c: not below -wD)
        sfr zc = F[P.a[11] + k + P.mg] * F[P.a[9] + q] + F[P.a[10] + q] - W[2];

        if(zc < -W[1])
            zc = -W[1];

        // a first-order irregular wave (wave_lib_irregular_1st::eta_c, uvw_c): the sums over the components
        if(W[24] > 0.5f)
        {
            const int M = int(W[25] + 0.5f);
            const device sfr *cp = F + P.a[12];
            const device sfr *cs = F + P.a[13] + z * M;
            const device sfr *ss = F + P.a[14] + z * M;
            const device sfr *tm = F + P.a[15];
            sfr eta = 0.0f, au = 0.0f, av = 0.0f, aw = 0.0f;

            for(int m = 0; m < M; ++m)
            {
                const device sfr *c = cp + 9 * m;
                const sfr ct = tm[2 * m];
                const sfr st = tm[2 * m + 1];
                const sfr pc = cs[m] * ct - ss[m] * st;
                const sfr ps = ss[m] * ct + cs[m] * st;
                const sfr e = nhf_exp(c[0] * zc);
                const sfr r = c[1] / e;
                const sfr ch = (e + r) * c[2];
                const sfr sh = (e - r) * c[2];

                eta += c[3] * pc;

                if(P.jdir == 1)
                {
                    const sfr cc = ch * pc;
                    au += c[4] * cc;
                    av += c[5] * cc;
                }
                else
                    au += c[4] * ch * pc;

                aw += c[6] * sh * ps;
            }

            if((P.wsw & 16) == 0)
            {
                eta = 0.0f;
                au = av = aw = 0.0f;
            }

            if(k == 0)
                F[P.a[5] + z] = eta;

            const int t = z * P.knoz + k;
            F[P.a[6] + t] = au * W[26];
            F[P.a[7] + t] = av * W[27];
            F[P.a[8] + t] = aw;
            return;
        }

        const sfr kz = W[0] * zc;
        const sfr kh = W[0] * (W[23] + zc);
        const sfr e1 = nhf_exp(kz);
        const sfr m1 = nhf_exp(-(kh + kh));

        sfr cn = c1, sn = s1, cm = 1.0f, sm = 0.0f, en = e1, mn = m1;
        sfr eta = 0.0f, uh = 0.0f, ww = 0.0f;
        const int nh = int(W[7] + 0.5f);

        for(int n = 0; n < nh; ++n)
        {
            eta += W[8 + n] * cn;
            uh += W[13 + n] * ((en * (1.0f + mn)) * W[18 + n]) * cn;
            ww += W[13 + n] * ((en * (1.0f - mn)) * W[18 + n]) * sn;

            const sfr cx = (c1 + c1) * cn - cm;
            const sfr sx = (c1 + c1) * sn - sm;
            cm = cn;
            sm = sn;
            cn = cx;
            sn = sx;
            en *= e1;
            mn *= m1;
        }

        if((P.wsw & 16) == 0)
        {
            eta = 0.0f;
            uh = 0.0f;
            ww = 0.0f;
        }

        if(k == 0)
            F[P.a[5] + z] = eta;

        const int t = z * P.knoz + k;
        F[P.a[6] + t] = W[3] * uh;
        F[P.a[7] + t] = W[4] * uh;
        F[P.a[8] + t] = ww;
    }

    //  the relaxation zones on the velocities and momenta of the output of a stage (iowave::U_relax, V_relax, W_relax in
    //  phase_E, before the ghost cells of the momenta): work item g = zone column z * knoz + k
    //  a: i, j, flags of the zone columns, relax4_wg, relax4_nb, eta of the wave, u, v, w of the wave (z knoz + k), depth,
    //  U, V, W, UH, VH, WH of the stage output, flag4, wet, deep, P (-1: no projection), flag7, [21] the background levels
    //  of the zone columns (2 z: the generation zone, the beach), [22] the background velocities (4 (z knoz + k))
    NHF_INL void nhk_wrelax(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk;
        const int z = g / P.nk;
        const int fl = B[P.a[2] + z];
        const int i = I[P.a[0] + z];
        const int j = I[P.a[1] + z];
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[16] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        device sfr *U = F + P.a[10];
        device sfr *V = F + P.a[11];
        device sfr *Wv = F + P.a[12];
        device sfr *UH = F + P.a[13];
        device sfr *VH = F + P.a[14];
        device sfr *WH = F + P.a[15];

        // with a background (B 523, iowave_nhflow_relax.cpp): the target is the current of the background (profile of
        // B 513) plus the ramped wave on the depth of the background level plus the ramped wave
        if((fl & 9) == 9 && B[P.a[17] + q] == 1 && B[P.a[18] + q] == 1)
        {
            const sfr r = F[P.a[3] + z];
            const int t = z * P.knoz + k;
            const sfr ht = F[P.a[9] + q] + F[P.a[21] + 2 * z] + P.wrp * F[P.a[5] + z];
            const sfr omr = 1.0f - r;

            if((P.wsw & 2) != 0)
            {
                const sfr ut = F[P.a[22] + 4 * t] + P.wrp * F[P.a[6] + t];
                U[n] = omr * ut + r * U[n];
                UH[n] = (omr * ht) * ut + r * UH[n];
            }

            if((P.wsw & 4) != 0 && P.jdir == 1)
            {
                const sfr vt = F[P.a[22] + 4 * t + 1] + P.wrp * F[P.a[7] + t];
                V[n] = omr * vt + r * V[n];
                VH[n] = (omr * ht) * vt + r * VH[n];
            }

            if((P.wsw & 8) != 0)
            {
                const sfr tw = F[P.a[8] + t];
                Wv[n] = (omr * P.wrp) * tw + r * Wv[n];
                WH[n] = ((omr * ht) * P.wrp) * tw + r * WH[n];
            }
        }
        else if((fl & 1) != 0 && B[P.a[17] + q] == 1 && B[P.a[18] + q] == 1)
        {
            const sfr r = F[P.a[3] + z];
            const sfr a = (1.0f - r) * P.wrp;
            const sfr h = F[P.a[5] + z] + F[P.a[9] + q];
            const int t = z * P.knoz + k;

            if((P.wsw & 2) != 0)
            {
                const sfr tu = F[P.a[6] + t];
                U[n] = a * tu + r * U[n];
                UH[n] = a * (h * tu) + r * UH[n];
            }

            if((P.wsw & 4) != 0 && P.jdir == 1)
            {
                const sfr tv = F[P.a[7] + t];
                V[n] = a * tv + r * V[n];
                VH[n] = a * (h * tv) + r * VH[n];
            }

            if((P.wsw & 8) != 0)
            {
                const sfr tw = F[P.a[8] + t];
                Wv[n] = a * tw + r * Wv[n];
                WH[n] = a * (h * tw) + r * WH[n];
            }
        }

        if((fl & 4) != 0)
        {
            const sfr rb = F[P.a[4] + z];

            // with a background: to its current (profile of B 513) on the depth of its level
            if((fl & 16) != 0)
            {
                const int t = z * P.knoz + k;
                const sfr hb = F[P.a[9] + q] + F[P.a[21] + 2 * z + 1];
                const sfr omr = 1.0f - rb;
                const sfr ub = F[P.a[22] + 4 * t + 2];
                const sfr vb = F[P.a[22] + 4 * t + 3];

                U[n] = rb * U[n] + omr * ub;
                UH[n] = rb * UH[n] + (omr * ub) * hb;

                if(P.jdir == 1)
                {
                    V[n] = rb * V[n] + omr * vb;
                    VH[n] = rb * VH[n] + (omr * vb) * hb;
                }
            }
            else
            {
                U[n] = rb * U[n];
                UH[n] = rb * UH[n];

                if(P.jdir == 1)
                {
                    V[n] = rb * V[n];
                    VH[n] = rb * VH[n];
                }
            }

            Wv[n] = rb * Wv[n];
            WH[n] = rb * WH[n];

            // the projection: the pressure of the beach (iowave::P_relax, the nodes k = 0 .. knoz)
            if(P.a[19] >= 0)
            {
                device sfr *pr = F + P.a[19];
                const device nhf_u8 *f7 = B + P.a[20];
                const int f = nhf_f(P, i, j, k);

                if(f7[f] > 0)
                    pr[f] = rb * pr[f];

                if(k == P.knoz - 1 && f7[f + 1] > 0)
                    pr[f + 1] = rb * pr[f + 1];
            }
        }
    }

    //  ---------------------------------------------------------------------------------------------------------------
    //  the projection (A 520 2, nhflow_pjm_corr, nhflow_poisson_pcorr) and the sigma metrics it needs (nhflow_sigma::
    //  sigma_update): launches over columns with nk = 1 (work item g = i nj + j) or over the nodes of the pressure
    //  (k = 0 .. knoz-1 or knoz, the F arrays)
    //  ---------------------------------------------------------------------------------------------------------------

    //  the filtered level of sigma_update (nhflow_filter::filter_sg): a: the level, the filtered level (out)
    NHF_INL void nhk_efcopy(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        F[P.a[1] + q] = F[P.a[0] + q];
    }

    //  one pass of the Savitzky-Golay filter into a buffer (the CPU writes back after the pass): a: f, buffer (out), the
    //  coefficients (window rows dv outer, du inner), flagslice4, a[4] the half width, a[5] 1: the window has rows in y
    NHF_INL void nhk_sgf(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        if(B[P.a[3] + q] == 0)
            return;

        const device sfr *f = F + P.a[0];
        const device sfr *c = F + P.a[2];
        const int hw = P.a[4];
        const int ym = P.a[5];
        sfr val = 0.0f;
        int m = 0;

        for(int dv = -hw; dv <= hw; ++dv)
            for(int du = -hw; du <= hw; ++du)
            {
                val += c[m] * f[q + du * P.jmax + ym * dv];
                ++m;
            }

        F[P.a[1] + q] = val;
    }

    //  ... the buffer back: a: buffer, f, flagslice4
    NHF_INL void nhk_sgw(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        if(B[P.a[2] + q] != 0)
            F[P.a[1] + q] = F[P.a[0] + q];
    }

    //  the limited gradient of nhflow_gradient (A 524 2)
    NHF_INL sfr nhf_glim(sfr v1, sfr v2) {
        sfr den = nhf_abs(v1) + nhf_abs(v2);
        den = nhf_abs(den) > 1.0e-10f ? den : 1.0e10f;
        return (v1 * nhf_abs(v2) + nhf_abs(v1) * v2) / den;
    }

    //  sigx, sigy, sigz, sigxx of the level of the stage input (nhflow_sigma::sigma_update, A 524 2): a column
    //  a: eta, the filtered eta, Bx, By, Bxx, Byy (the depth: constant), WL, sig (F), sigx, sigy, sigxx (F, out), sigz (out),
    //  DXP, DYP, DXN, DYN; b: wet, flag7, the nodes where sigxx is formed (SOLID of the cells above and below)
    NHF_INL void nhk_sigma(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);
        const device sfr *e = F + P.a[0];
        const device sfr *ef = F + P.a[1];
        const device sfr *dxp = F + P.a[13];
        const device sfr *dyp = F + P.a[14];
        const sfr dxn = F[P.a[15] + i + P.mg];
        const sfr dyn = F[P.a[16] + j + P.mg];
        const int wet = B[P.a[17] + q];

        sfr ex = nhf_glim((e[q + P.jmax] - e[q]) / dxp[i + P.mg], (e[q] - e[q - P.jmax]) / dxp[i - 1 + P.mg]);
        sfr ey = 0.0f;
        const sfr exx = ((ef[q + P.jmax] - ef[q]) / dxp[i + P.mg] - (ef[q] - ef[q - P.jmax]) / dxp[i - 1 + P.mg]) / dxn;
        sfr eyy = 0.0f;

        if(P.jdir == 1)
        {
            ey = nhf_glim((e[q + 1] - e[q]) / dyp[j + P.mg], (e[q] - e[q - 1]) / dyp[j - 1 + P.mg]);
            eyy = ((ef[q + 1] - ef[q]) / dyp[j + P.mg] - (ef[q] - ef[q - 1]) / dyp[j - 1 + P.mg]) / dyn;
        }

        if(wet == 0)
        {
            ex = 0.0f;
            ey = 0.0f;
        }

        const sfr wr = F[P.a[6] + q];
        const sfr wl = nhf_abs(wr) > P.a544 ? wr : P.a544;  // WLVL of nhflow_sigma_update.cpp
        const sfr bx = F[P.a[2] + q];
        const sfr by = F[P.a[3] + q];
        const sfr bxx = F[P.a[4] + q];
        const sfr byy = F[P.a[5] + q];

        F[P.a[12] + q] = wet == 1 ? 1.0f / wl : 0.0f;

        const sfr bxw = bx / wl;
        const sfr exw = ex / wl;
        const sfr byw = by / wl;
        const sfr eyw = ey / wl;
        const sfr axx = bxx - (bx * bx) / wl;
        const sfr cxx_ = exx - (ex * ex) / wl;
        const sfr cxx = bx + ex;
        const sfr dxx = bx * ex;
        const sfr ayy = byy - (by * by) / wl;
        const sfr cyy_ = eyy - (ey * ey) / wl;
        const sfr cyy = by + ey;
        const sfr dyy = by * ey;
        const sfr wl2 = wl * wl;
        const int f0 = nhf_f(P, i, j, 0);

        for(int k = 0; k < P.knoz + 1; ++k)
            if(B[P.a[18] + f0 + k] > 0)
            {
                const int f = f0 + k;
                const sfr sg = F[P.a[7] + f];
                sfr sx = 0.0f, sy = 0.0f, sxx = 0.0f;

                if(wet == 1)
                {
                    sx = (1.0f - sg) * bxw - sg * exw;
                    sy = (1.0f - sg) * byw - sg * eyw;
                }

                if(wet == 1 && B[P.a[19] + f] != 0)
                    sxx = ((1.0f - sg) / wl) * axx - (sg / wl) * cxx_ - (sx / wl) * cxx - ((1.0f - 2.0f * sg) / wl2) * dxx + ((1.0f - sg) / wl) * ayy - (sg / wl) * cyy_ - (sy / wl) * cyy - ((1.0f - 2.0f * sg) / wl2) * dyy;

                F[P.a[8] + f] = sx;
                F[P.a[9] + f] = sy;
                F[P.a[10] + f] = sxx;
            }
    }

    //  the right-hand side of the pressure correction at a node (nhflow_pjm_corr::rhs; k = 0 .. knoz-1, the bed node
    //  k = 0 takes the velocities below the bed as 0); 0 where the column is not wet and deep
    //  a: U, V, W, sigx, sigy, sigz, DXP, DYP, DZN, DZP, the right-hand side (out, F); b: flag4, wet, deep, flagslice4 > 0
    NHF_INL void nhk_prhs(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int f = nhf_f(P, i, j, k);

        if(B[P.a[11] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        sfr r = 0.0f;

        if(B[P.a[12] + q] == 1 && B[P.a[13] + q] == 1)
        {
            const device sfr *U = F + P.a[0];
            const device sfr *V = F + P.a[1];
            const device sfr *W = F + P.a[2];
            const device sfr *dzn = F + P.a[8];
            const bool bed = (k == 0);
            const sfr ub1 = bed ? 0.0f : U[n - P.sjk - 1], ub2 = bed ? 0.0f : U[n + P.sjk - 1];
            const sfr vb1 = bed ? 0.0f : V[n - P.kmax - 1], vb2 = bed ? 0.0f : V[n + P.kmax - 1];
            const sfr ubc = bed ? 0.0f : U[n - 1], vbc = bed ? 0.0f : V[n - 1];
            const sfr fac = dzn[k - 1 + P.mg] / (dzn[k + P.mg] + dzn[k - 1 + P.mg]);
            sfr u1 = (1.0f - fac) * U[n - P.sjk] + fac * ub1;
            sfr u2 = (1.0f - fac) * U[n + P.sjk] + fac * ub2;
            sfr v1 = (1.0f - fac) * V[n - P.kmax] + fac * vb1;
            sfr v2 = (1.0f - fac) * V[n + P.kmax] + fac * vb2;

            // dry land next to deep water (A 541): a wall, the normal velocity mirrored (nhflow_drywall::mirror)
            if(P.dw != 0)
            {
                const device nhf_u8 *fs4 = B + P.a[14];
                const device nhf_u8 *wt = B + P.a[12];
                const sfr uc = (1.0f - fac) * U[n] + fac * ubc;
                const sfr vc = (1.0f - fac) * V[n] + fac * vbc;

                if(nhf_dwall(P, fs4, wt, q - P.jmax))
                    u1 = -uc;
                if(nhf_dwall(P, fs4, wt, q + P.jmax))
                    u2 = -uc;

                if(P.jdir == 1)
                {
                    if(nhf_dwall(P, fs4, wt, q - 1))
                        v1 = -vc;
                    if(nhf_dwall(P, fs4, wt, q + 1))
                        v2 = -vc;
                }
            }
            const sfr dzp = F[P.a[9] + k - 1 + P.mg];
            const sfr dudz = (U[n] - ubc) / dzp;
            const sfr dvdz = (V[n] - vbc) / dzp;
            const sfr dwdz = F[P.a[5] + q] * (W[n] - W[n - 1] - 0.0f) / dzp;
            const sfr dudx = (u2 - u1) / (F[P.a[6] + i + P.mg] + F[P.a[6] + i - 1 + P.mg]);
            const sfr dvdy = (v2 - v1) / (F[P.a[7] + j + P.mg] + F[P.a[7] + j - 1 + P.mg]);

            r = -(dudx + F[P.a[3] + f] * dudz + dvdy + F[P.a[4] + f] * dvdz + dwdz) / (P.alf * P.dt);
        }

        F[P.a[10] + f] = r;
    }

    //  the matrix of the pressure correction at a node (nhflow_poisson_pcorr::start, the Cartesian grid without porosity,
    //  membranes) with its boundary rows, the dry walls of A 541 too; the right-hand side gets the terms of the open edges (the total
    //  pressure P there)
    //  a: sigx, sigy, sigz, sigxx, DXP, DXN, DYP, DYN, DZP, DZN, M p, n, s, w, e, t, b (out, F), the right-hand side (F), P;
    //  b: flag4, flag7, wet, deep, IO (cells); [24] the byte offset of level 0 of the REEFMG hierarchy to write the rows
    //  straight there instead of into M (-1: into M), [25] the float offset of RMG_P in it, [26] the floats from one
    //  coefficient array to the next, [27] of RMG_F, [28] the byte offset of RMG_ACT, [29] sk, [30] si, [31] hh; [32] flagslice4 > 0 (b)
    NHF_INL void nhk_pmat(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int f = nhf_f(P, i, j, k);

        const int q = nhf_s(P, i, j);
        const device nhf_u8 *f7 = B + P.a[20];
        const device nhf_u8 *wt = B + P.a[21];

        // the rows straight into level 0 of the REEFMG hierarchy (a[24] >= 0, as nhk_rmgrows writes them)
        const int r = k * P.a[29] + (i + 1) * P.a[30] + ((i + j) & 1) * P.a[31] + ((j + 1) >> 1);

        if(B[P.a[19] + n] == 0)
        {
            if(P.a[24] >= 0)
            {
                device float *G = (device float *)(B + P.a[24]);
                for(int m = 0; m < 7; ++m)
                    G[P.a[25] + m * P.a[26] + r] = m == 0 ? 1.0f : 0.0f;
                G[P.a[27] + r] = 0.0f;
                B[P.a[24] + P.a[28] + r] = 0;
            }
            return;
        }

        const device nhf_u8 *dp = B + P.a[22];
        const device nhf_u8 *io = B + P.a[23];
        device sfr *rhs = F + P.a[17];

        sfr mp = 1.0f, mn = 0.0f, ms = 0.0f, mw = 0.0f, me = 0.0f, mt = 0.0f, mb = 0.0f;

        if(wt[q] == 1 && dp[q] == 1 && f7[f] > 0)
        {
            const sfr sx = F[P.a[0] + f];
            const sfr sy = F[P.a[1] + f];
            const sfr sz = F[P.a[2] + q];
            const sfr s2 = sx * sx + sy * sy + sz * sz;
            const sfr dxpp = F[P.a[4] + i + P.mg], dxpm = F[P.a[4] + i - 1 + P.mg], dxn = F[P.a[5] + i + P.mg];
            const sfr dypp = F[P.a[6] + j + P.mg], dypm = F[P.a[6] + j - 1 + P.mg], dyn = F[P.a[7] + j + P.mg];
            const sfr dzpm = F[P.a[8] + k - 1 + P.mg], dznp = F[P.a[9] + k + P.mg], dznm = F[P.a[9] + k - 1 + P.mg];
            const sfr w1 = P.w1;
            const sfr sxx = F[P.a[3] + f];

            mp = 1.0f / (w1 * dxpp * dxn) + 1.0f / (w1 * dxpm * dxn) + 1.0f / (w1 * dypp * dyn) * P.ydir + 1.0f / (w1 * dypm * dyn) * P.ydir + 1.0f * (s2) / (w1 * dzpm * dznp) + 1.0f * (s2) / (w1 * dzpm * dznm);

            mn = -1.0f / (w1 * dxpp * dxn);
            ms = -1.0f / (w1 * dxpm * dxn);
            mw = -1.0f / (w1 * dypp * dyn) * P.ydir;
            me = -1.0f / (w1 * dypm * dyn) * P.ydir;
            mt = -1.0f * s2 / (w1 * dzpm * dznp) - 1.0f * sxx / (w1 * (dznp + dznm));
            mb = -1.0f * s2 / (w1 * dzpm * dznm) + 1.0f * sxx / (w1 * (dznp + dznm));

            const sfr pf = F[P.a[18] + f];
            const int fs = f - P.sjf, fn = f + P.sjf;
            const int ns = n - P.sjk, nn = n + P.sjk;
            const int qs = q - P.jmax, qn = q + P.jmax;

            // South: a slip wall dp/dn = 0; a wall that is not one, a dry or shallow neighbour: p = 0 (the correction is
            // 0 there); an inflow edge: the total pressure there is 0
            if(f7[fs] == 0 && io[ns] == 0 && (P.xsl & 1) != 0)
            {
                mp += ms;
                ms = 0.0f;
            }

            // dry land next to deep water (A 541, nhflow_drywall.h): a wall, dp/dn = 0
            const device nhf_u8 *fs4 = B + P.a[32];

            if(nhf_dwall(P, fs4, wt, qs) && io[ns] == 0)
            {
                mp += ms;
                ms = 0.0f;
            }

            if((f7[fs] == 0 || wt[qs] == 0 || dp[qs] == 0) && io[ns] == 0)
                ms = 0.0f;

            if((f7[fs] == 0 || wt[qs] == 0 || dp[qs] == 0) && io[ns] == 1)
            {
                rhs[f] -= ms * (-pf + 0.0f);
                ms = 0.0f;
            }

            // North
            if(f7[fn] == 0 && io[nn] == 0 && (P.xsl & 2) != 0)
            {
                mp += mn;
                mn = 0.0f;
            }

            if(nhf_dwall(P, fs4, wt, qn) && io[nn] == 0)
            {
                mp += mn;
                mn = 0.0f;
            }

            if((f7[fn] == 0 || wt[qn] == 0 || dp[qn] == 0) && io[nn] == 0)
                mn = 0.0f;

            if(f7[fn] == 0 && io[nn] == 2)
            {
                rhs[f] -= mn * (-pf + 0.0f);
                mn = 0.0f;
            }

            // East, West: walls dp/dn = 0, dry or shallow neighbours p = 0
            if(f7[f - P.kmaxF] == 0 && P.jdir == 1)
            {
                mp += me;
                me = 0.0f;
            }

            if(nhf_dwall(P, fs4, wt, q - 1) && P.jdir == 1)
            {
                mp += me;
                me = 0.0f;
            }

            if(wt[q - 1] == 0 || dp[q - 1] == 0)
                me = 0.0f;

            if(f7[f + P.kmaxF] == 0 && P.jdir == 1)
            {
                mp += mw;
                mw = 0.0f;
            }

            if(nhf_dwall(P, fs4, wt, q + 1) && P.jdir == 1)
            {
                mp += mw;
                mw = 0.0f;
            }

            if(wt[q + 1] == 0 || dp[q + 1] == 0)
                mw = 0.0f;

            // the bed; the node below the free surface (the surface node is p = 0)
            if(f7[f - 1] == 0)
                mb = 0.0f;

            if(f7[f + 2] == 0 && f7[f + 1] > 0)
                mt = 0.0f;
        }

        else
            rhs[f] = 0.0f;

        if(P.a[24] >= 0)
        {
            device float *G = (device float *)(B + P.a[24]);
            const bool act = f7[f] > 0 && wt[q] == 1;
            const int st = P.a[26];
            device float *R = G + P.a[25] + r;
            R[0] = act ? float(mp) : 1.0f;
            R[st] = act ? float(mn) : 0.0f;
            R[2 * st] = act ? float(ms) : 0.0f;
            R[3 * st] = act ? float(mw) : 0.0f;
            R[4 * st] = act ? float(me) : 0.0f;
            R[5 * st] = act ? float(mt) : 0.0f;
            R[6 * st] = act ? float(mb) : 0.0f;
            G[P.a[27] + r] = act ? float(rhs[f]) : 0.0f;
            B[P.a[24] + P.a[28] + r] = act ? 1 : 0;
            return;
        }

        F[P.a[10] + f] = mp;
        F[P.a[11] + f] = mn;
        F[P.a[12] + f] = ms;
        F[P.a[13] + f] = mw;
        F[P.a[14] + f] = me;
        F[P.a[15] + f] = mt;
        F[P.a[16] + f] = mb;
    }

    //  P += PCORR (nhflow_pjm_corr::presscorr; the nodes k = 0 .. knoz): a: P, PCORR; b: flag7, wet, deep
    NHF_INL void nhk_padd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int f = nhf_f(P, i, j, k);
        const int q = nhf_s(P, i, j);

        if(B[P.a[2] + f] > 0 && B[P.a[3] + q] == 1 && B[P.a[4] + q] == 1)
            F[P.a[0] + f] += F[P.a[1] + f];
    }

    //  the horizontal gradient of a pressure at the cell centre: f the node below the cell, s the stride of the
    //  neighbour in the nodes, t in the slice, den the sum of the two DXP (DYP); a dry column of A 541 is a wall, dp/dn = 0
    //  there (nhflow_drywall::gradx, grady)
    NHF_INL sfr nhf_pgrad(const nhf_par P, const device sfr *pr, int f, int s, int q, int t, sfr den,
                          const device nhf_u8 *fs4, const device nhf_u8 *wt) {
        const sfr m0 = 0.5f * (pr[f + 1] + pr[f]);
        const sfr mp = nhf_dwall(P, fs4, wt, q + t) ? m0 : 0.5f * (pr[f + s + 1] + pr[f + s]);
        const sfr mm = nhf_dwall(P, fs4, wt, q - t) ? m0 : 0.5f * (pr[f - s + 1] + pr[f - s]);

        return (mp - mm) / den;
    }

    //  the corrections of the momenta (nhflow_pjm_corr::ucorr, vcorr, wcorr): a: PCORR, sigx, sigy, DXP, DYP, DZN, WL (of
    //  the stage output), UH, VH, WH; b: flag4, wet, deep, flagslice4 > 0 (dry walls of A 541: dp/dn = 0, nhflow_drywall::gradx)
    NHF_INL void nhk_pvel(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[10] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);

        if(B[P.a[11] + q] != 1 || B[P.a[12] + q] != 1)
            return;

        const int f = nhf_f(P, i, j, k);
        const device sfr *pc = F + P.a[0];
        const sfr dzn = F[P.a[5] + k + P.mg];
        const sfr dpz = (pc[f + 1] - pc[f]) / dzn;
        const sfr wl = F[P.a[6] + q];
        const sfr c = P.alf * P.dt * wl * P.rw1;

        const device nhf_u8 *fs4 = B + P.a[13];
        const device nhf_u8 *wt = B + P.a[11];
        const sfr dpdx = nhf_pgrad(P, pc, f, P.sjf, q, P.jmax, F[P.a[3] + i + P.mg] + F[P.a[3] + i - 1 + P.mg], fs4, wt);

        F[P.a[7] + n] -= c * (dpdx + 0.5f * (F[P.a[1] + f] + F[P.a[1] + f + 1]) * dpz);

        if(P.jdir == 1)
        {
            const sfr dpdy = nhf_pgrad(P, pc, f, P.kmaxF, q, 1, F[P.a[4] + j + P.mg] + F[P.a[4] + j - 1 + P.mg], fs4, wt);
            F[P.a[8] + n] -= c * (dpdy + 0.5f * (F[P.a[2] + f] + F[P.a[2] + f + 1]) * dpz);
        }

        F[P.a[9] + n] -= P.alf * P.dt * P.rw1 * dpz;
    }

    //  the device solve of the projection (A 500 1/2): the rows of the pressure correction into level 0 of the REEFMG device
    //  hierarchy (reefmg_device_kernels.h: q = k sk + (i+1) si + c hh + (j+1)/2, c = (i+j)&1; float rows, act a byte), which
    //  lives in the byte array of this device; nodes k = 0 .. knoz-1
    //  a: M p .. b (7, F), the right-hand side (F), [10] the byte offset of level 0 in B, [11..17] the float offsets of
    //  RMG_P .. RMG_B in it, [18] of RMG_F, [19] the byte offset of RMG_ACT, [20] sk, [21] si, [22] hh; b: flag7, wet
    NHF_INL void nhk_rmgrows(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int f = nhf_f(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const int r = k * P.a[20] + (i + 1) * P.a[21] + ((i + j) & 1) * P.a[22] + ((j + 1) >> 1);
        device float *G = (device float *)(B + P.a[10]);
        device nhf_u8 *A = B + P.a[10] + P.a[19];
        const bool act = B[P.a[23] + f] > 0 && B[P.a[24] + q] == 1;

        for(int m = 0; m < 7; ++m)
            G[P.a[11 + m] + r] = act ? float(F[P.a[m] + f]) : (m == 0 ? 1.0f : 0.0f);

        G[P.a[18] + r] = act ? float(F[P.a[7] + f]) : 0.0f;
        A[r] = act ? 1 : 0;
    }

    //  ... the solution back into the correction: a: PCORR (F, out), [10] the byte offset of level 0, [11] the float offset
    //  of RMG_U, [19] of RMG_ACT (bytes), [20] sk, [21] si, [22] hh
    NHF_INL void nhk_rmgback(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int f = nhf_f(P, i, j, k);
        const int r = k * P.a[20] + (i + 1) * P.a[21] + ((i + j) & 1) * P.a[22] + ((j + 1) >> 1);
        const device float *G = (const device float *)(B + P.a[10]);
        const device nhf_u8 *A = B + P.a[10] + P.a[19];

        F[P.a[0] + f] = A[r] != 0 ? sfr(G[P.a[11] + r]) : 0.0f;

        if(k == P.knoz - 1)
            F[P.a[0] + f + 1] = 0.0f;
    }

    //  omega of a column (nhflow_sigma::omega_update): i 0..knox-1, j 0..knoy-1
    //  a: omegaF, FXE, FYE, detadt, DXN, DYN, DZN; b: flag4, flag7, wet; i: the k of the top and of the bed entry of the
    //  column in the boundary list (gcb4 side 6 type 3, side 5 type 21), -10000 none
    NHF_INL void nhk_omega(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        device sfr *om = F + P.a[0];
        const device sfr *fx = F + P.a[1];
        const device sfr *fy = F + P.a[2];
        const sfr det = F[P.a[3] + q];
        const device sfr *dxn = F + P.a[4];
        const device sfr *dyn = F + P.a[5];
        const device sfr *dzn = F + P.a[6];
        const int ip = i + P.mg;
        const int jp = j + P.mg;
        const int f0 = nhf_f(P, i, j, 0);
        const int c0 = nhf_c(P, i, j, 0);

        for(int k = 0; k < P.knoz + 1; ++k)
            if(B[P.a[8] + f0 + k] > 0)
                om[f0 + k] = 0.0f;

        for(int k = 0; k < P.knoz; ++k)
            if(B[P.a[7] + c0 + k] > 0)
                om[f0 + k + 1] = om[f0 + k] - dzn[k + P.mg] * (det + (fx[c0 + k] - fx[c0 + k - P.sjk]) / dxn[ip] + (fy[c0 + k] - fy[c0 + k - P.kmax]) / dyn[jp] * P.ydir);

        const int kt = I[P.a[10] + q];

        if(kt > -10000)
        {
            const int k = kt + 1;
            om[f0 + k] = 0.0f;
            om[f0 + k + 1] = 0.0f;
            if(k + 2 < P.kmin + P.kmaxF)
                om[f0 + k + 2] = 0.0f;
            if(k + 3 < P.kmin + P.kmaxF)
                om[f0 + k + 3] = 0.0f;
        }

        const int kb = I[P.a[11] + q];

        if(kb > -10000)
        {
            const int k = kb;
            om[f0 + k] = 0.0f;
            om[f0 + k - 1] = 0.0f;
            if(k - 2 >= P.kmin)
                om[f0 + k - 2] = 0.0f;
            if(k - 3 >= P.kmin)
                om[f0 + k - 3] = 0.0f;
        }

        if(B[P.a[9] + q] == 0)
            for(int k = 0; k < P.knoz + 1; ++k)
                if(B[P.a[8] + f0 + k] > 0)
                    om[f0 + k] = 0.0f;
    }

    //  the vertical fluxes of the three momenta at the top face of cell k (WLOOP): i, j all, k 0..knoz-wlast-1
    //  a: U, V, W, omegaF, DZN, DZP, FZU, FZV, FZW; b: flag3, flag4, wet, the cells without a slope (the CPU's start3V on
    //  the slopes, DFDX, sets those of the top cells to 0: with the relaxation zones the ghost cells above the top cell are
    //  no longer copies of it)
    NHF_INL sfr nhf_dz(const nhf_par P, const device sfr *f, const device sfr *dzp, const device nhf_u8 *f4,
                       const device nhf_u8 *z0, int wet, int n, int k) {
        if(f4[n] <= 0 || wet == 0 || z0[n] != 0)
            return 0.0f;

        const sfr vp = (f[n + 1] - f[n]) / dzp[k + P.mg];
        const sfr vm = (f[n] - f[n - 1]) / dzp[k - 1 + P.mg];
        return nhf_limz(vp, vm);
    }

    NHF_INL sfr nhf_zface(const nhf_par P, const device sfr *f, const device sfr *dzn, const device sfr *dzp, const device nhf_u8 *f4,
                          const device nhf_u8 *z0, int wet, int n, int k, sfr om) {
        if(om >= 0.0f)
            return om * (f[n] + 0.5f * dzn[k + P.mg] * nhf_dz(P, f, dzp, f4, z0, wet, n, k));

        return om * (f[n + 1] - 0.5f * dzn[k + 1 + P.mg] * nhf_dz(P, f, dzp, f4, z0, wet, n + 1, k + 1));
    }

    NHF_INL void nhk_fz(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[9] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        const sfr om = F[P.a[3] + nhf_f(P, i, j, k + 1)];
        const device sfr *dzn = F + P.a[4];
        const device sfr *dzp = F + P.a[5];
        const device nhf_u8 *f4 = B + P.a[10];
        const device nhf_u8 *z0 = B + P.a[12];
        const int wet = B[P.a[11] + q];

        F[P.a[6] + n] = nhf_zface(P, F + P.a[0], dzn, dzp, f4, z0, wet, n, k, om);
        F[P.a[7] + n] = nhf_zface(P, F + P.a[1], dzn, dzp, f4, z0, wet, n, k, om);
        F[P.a[8] + n] = nhf_zface(P, F + P.a[2], dzn, dzp, f4, z0, wet, n, k, om);
    }

    //  the log law of a wall (nhflow_bcmom): 1 / u+^2 of a cell centre dn/2 off the wall with roughness ks
    NHF_INL sfr nhf_rup2(sfr dn, sfr ks) {
        if(ks <= 0.0f)
            ks = 1.0f / 10000.0f;

        sfr z0 = 0.5f * dn;

        if(30.0f * z0 < ks)
            z0 = ks / 30.0f;

        const sfr l = nhf_log(30.0f * (z0 / ks));
        const sfr up = 2.5f * (l > 1.0f ? l : 1.0f);  // 1/kappa, kappa 0.4

        return up * up;
    }

    //  the shear stress of a wall face on a velocity component, per unit volume, for the WL-weighted momentum
    //  (nhflow_wall_drag): |u_t| u WL / (u+^2 dn)
    NHF_INL sfr nhf_wdrag(sfr vel, sfr ut, sfr dn, sfr ks, sfr wl) {
        return ut * vel * wl / (nhf_rup2(dn, ks) * dn);
    }

    //  the momenta of the stage (LOOP): F = pressure gradient - divergence of the fluxes, out = c0 S0 + c1 Si + (c1 dt) F
    //  a: UH0, VH0, WH0, UHi, VHi, WHi, UHo, VHo, WHo, eta (of the stage output), dfx, dfy, FXU, FXV, FXW, FYU, FYV, FYW,
    //  FZU, FZV, FZW, DXN, DYN, DZN; b: flag4, wet; [26] P (-1: none), sigx, sigy, WL, deep (b), DXP, DYP, [33] flagslice4 > 0 (b);
    //  [34] ks (slice), [35] the wall faces of the cells (b, A 519 2: bits 0-5 x-, x+, y-, y+, bed, top), [36] U, [37] V, [38] W;
    //  [39], [40], [41] F, G, H out instead of the update (A 512 2; -1: the update)
    NHF_INL sfr nhf_div(const nhf_par P, const device sfr *fx, const device sfr *fy, const device sfr *fz, int n, sfr dxn, sfr dyn, sfr dzn) {
        return (fx[n] - fx[n - P.sjk]) / dxn + (fy[n] - fy[n - P.kmax]) / dyn * P.ydir + (fz[n] - fz[n - 1]) / dzn;
    }

    //  the turbulence models (nhflow_device_kernels_turb.h): their constants, the derivatives of nhflow_gradient and the
    //  momentum sources, which nhk_mom uses
    enum nhf_tci{TC_MODEL = 0,  // 1 k-epsilon, 2 k-omega
                 TC_URANS,      // 1 A 560 21, 22
                 TC_A564, TC_A565, TC_A566, TC_A567, TC_A559, TC_A561, TC_T33, TC_B11, TC_A519, TC_A518,
                 TC_QCR,   // A 563 > 0
                 TC_A563,  // C_cr1
                 TC_CMU, TC_KAPPA, TC_SIGK, TC_SIGE,
                 TC_C1,  // k-epsilon c1e, k-omega alpha
                 TC_C2,  // k-epsilon c2e, k-omega beta
                 TC_T31, TC_T42, TC_T37, TC_A568, TC_CS, TC_NUB, TC_SSTA1,
                 TC_CM25,   // cmu^0.25
                 TC_CM75,   // cmu^0.75
                 TC_CM25N,  // cmu^-0.25
                 TC_THIRD,  // 1/3
                 TC_TWO3,   // 2/3
                 TC_SIXTH,  // 1/6
                 TC_FIVE6,  // 5/6
                 TC_BUOYC,  // (1/0.85) (1/W 1)
                 TC_BUOYT,  // W 22 (W 3 - W 1)
                 TC_E4,     // 0.0001
                 TC_E6,     // 1e-6
                 TC_E10,    // 1e-10
                 TC_E12,    // 1e-12
                 TC_E20,    // 1e-20
                 TC_P19,    // 1e19
                 TC_P20,    // 1e20
                 TC_EC1,    // EARSM c1' 1.8
                 TC_E045,   // 0.45
                 TC_E09,    // 0.9
                 TC_JDIR,
                 TC_N};

    NHF_INL int nhf_ti(const device sfr *tc, int m) {
        return int(tc[m] + 0.5f);
    }

    //  the metrics of a cell for the derivatives of nhflow_gradient (sigma chain rule, A 524 2)
    struct nhf_tgeo {
        int n, sx, sy, k, bed;
        sfr sxc, syc, sz, dx2, dy2, dz2, dzpm, dzn, wl, ks;
    };

    //  d f / d sigma of the bed cell of the wall-function bed from the log law (nhflow_gradient::dfdsig_bed)
    NHF_INL sfr nhf_tdsigbed(sfr fv, sfr wl, sfr ks, sfr dzn, const device sfr *tc) {
        if(ks <= 0.0f)
            ks = tc[TC_E4];

        sfr z = 0.5f * dzn * wl;

        if(30.0f * z < ks)
            z = ks / 30.0f;

        const sfr l = nhf_log(30.0f * (z / ks));
        const sfr up = 2.5f * (l > 1.0f ? l : 1.0f);

        return wl * fv / (tc[TC_KAPPA] * z * up);
    }

    //  the derivative of f in direction b (0 x, 1 y, 2 z) at the cell (nhflow_gradient::dudx, dudy, dudz): bw 1 for U and
    //  V (the log law in the bed cell of the wall-function bed)
    NHF_INL sfr nhf_tg(const device sfr *f, const nhf_tgeo G, int b, int bw, const device sfr *tc) {
        const int n = G.n;

        if(b == 2)
        {
            if(bw == 1 && G.bed == 1)
                return G.sz * nhf_tdsigbed(f[n], G.wl, G.ks, G.dzn, tc);

            if(G.k == 0)
                return G.sz * (f[n] - f[n - 1]) / G.dzpm;

            return G.sz * (f[n + 1] - f[n - 1]) / G.dz2;
        }

        const sfr ds = (bw == 1 && G.bed == 1) ? nhf_tdsigbed(f[n], G.wl, G.ks, G.dzn, tc) : (f[n + 1] - f[n - 1]) / G.dz2;

        if(b == 0)
            return (f[n + G.sx] - f[n - G.sx]) / G.dx2 + G.sxc * ds;

        return (f[n + G.sy] - f[n - G.sy]) / G.dy2 + G.syc * ds;
    }

    //  the velocity gradient g[3 a + b] = d u_a / d x_b (0 in 2D where the CPU has none)
    NHF_INL void nhf_tgradu(const device sfr *U, const device sfr *V, const device sfr *W, const nhf_tgeo G, int jdir,
                            const device sfr *tc, thread sfr *g) {
        g[0] = nhf_tg(U, G, 0, 1, tc);
        g[1] = jdir == 1 ? nhf_tg(U, G, 1, 1, tc) : 0.0f;
        g[2] = nhf_tg(U, G, 2, 1, tc);
        g[3] = jdir == 1 ? nhf_tg(V, G, 0, 1, tc) : 0.0f;
        g[4] = jdir == 1 ? nhf_tg(V, G, 1, 1, tc) : 0.0f;
        g[5] = jdir == 1 ? nhf_tg(V, G, 2, 1, tc) : 0.0f;
        g[6] = nhf_tg(W, G, 0, 0, tc);
        g[7] = jdir == 1 ? nhf_tg(W, G, 1, 0, tc) : 0.0f;
        g[8] = nhf_tg(W, G, 2, 0, tc);
    }

    //  the metrics of cell (i, j, k)
    //  a: SGX, SGY (F), SGZ (slice), DXP, DYP, DZP, DZN, WL, KS (offsets given), f4: flag4 (bed ghost)
    NHF_INL nhf_tgeo nhf_tgeo_of(const nhf_par P, const device sfr *F, const device nhf_u8 *f4, int i, int j, int k,
                                 int asx, int asy, int asz, int adxp, int adyp, int adzp, int adzn, int awl, int aks,
                                 const device sfr *tc) {
        nhf_tgeo G;
        const int n = nhf_c(P, i, j, k);
        const int f = nhf_f(P, i, j, k);
        const int q = nhf_s(P, i, j);
        G.n = n;
        G.sx = P.sjk;
        G.sy = P.kmax;
        G.k = k;
        G.sxc = 0.5f * (F[asx + f] + F[asx + f + 1]);
        G.syc = 0.5f * (F[asy + f] + F[asy + f + 1]);
        G.sz = F[asz + q];
        G.dx2 = F[adxp + i + P.mg] + F[adxp + i - 1 + P.mg];
        G.dy2 = F[adyp + j + P.mg] + F[adyp + j - 1 + P.mg];
        G.dz2 = F[adzp + k + P.mg] + F[adzp + k - 1 + P.mg];
        G.dzpm = F[adzp + k - 1 + P.mg];
        G.dzn = F[adzn + k + P.mg];
        G.wl = F[awl + q];
        G.ks = F[aks + q];
        G.bed = (k == 0 && nhf_ti(tc, TC_A518) == 1 && nhf_ti(tc, TC_A519) > 0 && f4[n - 1] == 0) ? 1 : 0;
        return G;
    }

    //  the momentum sources of the turbulence model (isource, jsource, ksource): T 33 1 -(2/3) D grad k and the divergence
    //  of the extra stresses of QCR / EARSM (qcr_fx, qcr_fy, qcr_fz), for nhk_mom
    //  t33: K is k; tq: TQ holds the six arrays (nc cells each); wlt the d->WL of the CPU at the stage
    NHF_INL void nhf_tsrc(const nhf_par P, const device sfr *K, int t33, const device sfr *TQ, int tq, int nc,
                          const nhf_tgeo G, int wet, int dfn, sfr wlt, const device sfr *tc,
                          thread sfr &fu, thread sfr &fv, thread sfr &fw) {
        const int n = G.n;

        if(t33 == 1)
        {
            const sfr t = -tc[TC_TWO3];
            fu = t * wlt * ((K[n + G.sx] - K[n - G.sx]) / G.dx2 + G.sxc * (K[n + 1] - K[n - 1]) / G.dz2);
            fv = t * wlt * ((K[n + G.sy] - K[n - G.sy]) / G.dy2 + G.syc * (K[n + 1] - K[n - 1]) / G.dz2) * P.ydir;
            fw = t * (K[n + 1] - K[n - 1]) / G.dz2;
        }

        if(tq == 1 && wet == 1 && dfn != 2)
        {
            const device sfr *T11 = TQ;
            const device sfr *T22 = TQ + nc;
            const device sfr *T33 = TQ + 2 * nc;
            const device sfr *T12 = TQ + 3 * nc;
            const device sfr *T13 = TQ + 4 * nc;
            const device sfr *T23 = TQ + 5 * nc;

            fu += wlt * (nhf_tg(T11, G, 0, 0, tc) + (P.jdir == 1 ? nhf_tg(T12, G, 1, 0, tc) : 0.0f) + nhf_tg(T13, G, 2, 0, tc));

            if(P.jdir == 1)
                fv += (wlt * (nhf_tg(T12, G, 0, 0, tc) + nhf_tg(T22, G, 1, 0, tc) + nhf_tg(T23, G, 2, 0, tc))) * P.ydir;

            fw += wlt * (nhf_tg(T13, G, 0, 0, tc) + (P.jdir == 1 ? nhf_tg(T23, G, 1, 0, tc) : 0.0f) + nhf_tg(T33, G, 2, 0, tc));
        }
    }

    NHF_INL void nhk_mom(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[24] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        const int wet = B[P.a[25] + q];
        const sfr dxn = F[P.a[21] + i + P.mg];
        const sfr dyn = F[P.a[22] + j + P.mg];
        const sfr dzn = F[P.a[23] + k + P.mg];

        sfr fu = 0.0f;
        sfr fv = 0.0f;
        sfr fw = 0.0f;

        // the turbulence model (isource, jsource, ksource; nhflow_device_kernels_turb.h): [42] KIN (T 33 1, else -1),
        // [43] the extra stresses TQ (-1 none), [44] d->WL of the CPU at this stage, [45] DZP, [46] SGZ, [47] the constants
        if(P.a[42] >= 0 || P.a[43] >= 0)
        {
            const device sfr *tc = F + P.a[47];
            const nhf_tgeo G = nhf_tgeo_of(P, F, B + P.a[24], i, j, k, P.a[27], P.a[28], P.a[46], P.a[31], P.a[32], P.a[45], P.a[23], P.a[44], P.a[34], tc);
            nhf_tsrc(P, F + (P.a[42] >= 0 ? P.a[42] : 0), P.a[42] >= 0 ? 1 : 0, F + (P.a[43] >= 0 ? P.a[43] : 0), P.a[43] >= 0 ? 1 : 0,
                     P.imax * P.sjk, G, wet, 0, G.wl, tc, fu, fv, fw);
        }

        if(wet == 1)
        {
            const sfr e = F[P.a[9] + q];
            const device sfr *dfx = F + P.a[10];
            const device sfr *dfy = F + P.a[11];

            fu += e * P.g * (dfx[q] - dfx[q - P.jmax]) / dxn;
            fv += e * P.g * (dfy[q] - dfy[q - 1]) / dyn;

            // the non-hydrostatic pressure of the last projection (nhflow_pjm_corr::upgrad, vpgrad, wpgrad): the WL of the stage
            // output, the sigma metrics of the stage input
            if(P.a[26] >= 0 && B[P.a[30] + q] == 1)
            {
                const device sfr *pr = F + P.a[26];
                const device sfr *sx = F + P.a[27];
                const device sfr *sy = F + P.a[28];
                const sfr wl = F[P.a[29] + q];
                const int f = nhf_f(P, i, j, k);
                const sfr dpz = (pr[f + 1] - pr[f]) / dzn;
                const device nhf_u8 *fs4 = B + P.a[33];
                const device nhf_u8 *wt = B + P.a[25];
                const sfr dpdx = nhf_pgrad(P, pr, f, P.sjf, q, P.jmax, F[P.a[31] + i + P.mg] + F[P.a[31] + i - 1 + P.mg], fs4, wt);

                fu -= P.rw1 * wl * (dpdx + 0.5f * (sx[f] + sx[f + 1]) * dpz);

                if(P.jdir == 1)
                {
                    const sfr dpdy = nhf_pgrad(P, pr, f, P.kmaxF, q, 1, F[P.a[32] + j + P.mg] + F[P.a[32] + j - 1 + P.mg], fs4, wt);
                    fv -= P.rw1 * wl * (dpdy + 0.5f * (sy[f] + sy[f + 1]) * dpz);
                }

                fw -= P.rw1 * dpz;
            }

            // the friction of the wall faces (A 519 2, nhflow_bcmom::wall_friction): the velocity components tangential to a face
            if((P.fric & 2) != 0)
            {
                const int w = B[P.a[35] + n];

                if(w != 0)
                {
                    const sfr u = F[P.a[36] + n];
                    const sfr v = F[P.a[37] + n];
                    const sfr ww = F[P.a[38] + n];
                    const sfr wl = F[P.a[29] + q];
                    const sfr dz = dzn * wl;
                    const sfr dx = dxn;
                    const sfr dy = dyn;
                    const int nx = (w & 1) + ((w >> 1) & 1);
                    const int ny = ((w >> 2) & 1) + ((w >> 3) & 1);

                    // x walls: v, w
                    if(nx > 0)
                    {
                        fv -= sfr(nx) * nhf_wdrag(v, nhf_sqrt(v * v + ww * ww), dx, P.b57, wl);
                        fw -= sfr(nx) * nhf_wdrag(ww, nhf_sqrt(v * v + ww * ww), dx, P.b57, wl);
                    }

                    // y walls: u, w
                    if(ny > 0)
                    {
                        fu -= sfr(ny) * nhf_wdrag(u, nhf_sqrt(u * u + ww * ww), dy, P.b57, wl);
                        fw -= sfr(ny) * nhf_wdrag(ww, nhf_sqrt(u * u + ww * ww), dy, P.b57, wl);
                    }

                    // the bed of a cell above a solid (the bottom layer: after the update), a solid above: u, v
                    if((w & 16) != 0 && k > 0 && (P.fric & 1) != 0)
                    {
                        fu -= nhf_wdrag(u, nhf_sqrt(u * u + v * v), dz, F[P.a[34] + q], wl);
                        fv -= nhf_wdrag(v, nhf_sqrt(u * u + v * v), dz, F[P.a[34] + q], wl);
                    }

                    if((w & 32) != 0)
                    {
                        fu -= nhf_wdrag(u, nhf_sqrt(u * u + v * v), dz, P.b57, wl);
                        fv -= nhf_wdrag(v, nhf_sqrt(u * u + v * v), dz, P.b57, wl);
                    }
                }
            }

            fu -= nhf_div(P, F + P.a[12], F + P.a[15], F + P.a[18], n, dxn, dyn, dzn);
            if(P.jdir == 1)
                fv -= nhf_div(P, F + P.a[13], F + P.a[16], F + P.a[19], n, dxn, dyn, dzn);
            fw -= nhf_div(P, F + P.a[14], F + P.a[17], F + P.a[20], n, dxn, dyn, dzn);
        }

        // the implicit diffusion (A 512 2): F of the stage for the systems of nhk_dmat and the update of nhk_mupd
        if(P.a[39] >= 0)
        {
            F[P.a[39] + n] = fu;
            F[P.a[40] + n] = fv;
            F[P.a[41] + n] = fw;
            return;
        }

        F[P.a[6] + n] = P.c0 * F[P.a[0] + n] + P.c1 * F[P.a[3] + n] + P.cdt * fu;
        F[P.a[7] + n] = P.c0 * F[P.a[1] + n] + P.c1 * F[P.a[4] + n] + P.cdt * fv;
        F[P.a[8] + n] = P.c0 * F[P.a[2] + n] + P.c1 * F[P.a[5] + n] + P.cdt * fw;

        // the bed friction of the bottom cells (A 519, nhflow_bcmom::bed_friction_update): implicit, after the update,
        // UH (1 + alpha dt gamma) = UH of the stage, gamma = |u| / (u+^2 dn) of the velocity of the stage input
        if((P.fric & 1) != 0 && k == 0 && wet == 1)
        {
            const sfr dn = dzn * F[P.a[29] + q];

            if(dn >= 1.0e-12f)
            {
                const sfr u = F[P.a[36] + n];
                const sfr v = F[P.a[37] + n];
                const sfr gm = nhf_sqrt(u * u + v * v) / (nhf_rup2(dn, F[P.a[34] + q]) * dn);
                const sfr r = 1.0f + P.alf * P.dt * gm;

                F[P.a[6] + n] /= r;
                F[P.a[7] + n] /= r;
            }
        }
    }

    //  the implicit momentum diffusion (A 512 2, nhflow_idiff::diff_u, diff_v, diff_w; A 513 1, 2; the bed of A 518 and
    //  the bed friction of A 519 in the system, the free surface zero gradient): the row of a cell, k = 0 .. knoz-1
    //  a: VISC, EV, UH, VH, WH (the stage input), F of the component, sigx, sigy (F), sigz (slice), sigxx (F), DXP, DXN,
    //  DYP, DYN, DZP, DZN, WL (of the stage output), U, V (the stage input), ks; b: flag4, DF (1 DF 1, 2 DF < 0), wet;
    //  [23] the component 0 u, 1 v, 2 w; out: [24] >= 0 the byte offset of level 0 of the REEFMG hierarchy, [25] RMG_P,
    //  [26] the floats from one coefficient array to the next, [27] RMG_F, [28] RMG_ACT (byte), [29] sk, [30] si, [31] hh:
    //  the row and the right-hand side minus the row times the stage input (the solve gives the increment); [24] < 0:
    //  [32] .. [38] M p .. b, [39] the right-hand side (cell index)
    NHF_INL sfr nhf_dvisc(const device sfr *vi, const device sfr *ev, sfr c, int m) {
        return 0.5f * (c + vi[m] + ev[m]);
    }

    NHF_INL void nhk_dmat(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int f = nhf_f(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const int c = P.a[23];

        const device sfr *vi = F + P.a[0];
        const device sfr *ev = F + P.a[1];
        const device sfr *UH = F + P.a[2];
        const device sfr *VH = F + P.a[3];
        const device sfr *WH = F + P.a[4];
        const device sfr *X = c == 0 ? UH : (c == 1 ? VH : WH);
        const device nhf_u8 *f4 = B + P.a[20];
        const device nhf_u8 *df = B + P.a[21];

        const int sx = P.sjk, sy = P.kmax;
        sfr mp = 1.0f, mn = 0.0f, ms = 0.0f, mw = 0.0f, me = 0.0f, mt = 0.0f, mb = 0.0f, r = 0.0f;

        // the row and the right-hand side without the terms 1/dt and X/dt (the solve of the increment on the device: no
        // difference of two terms X/dt)
        sfr mv = 0.0f, rx = 0.0f;
        const bool act = B[P.a[22] + q] == 1 && df[n] == 1 && f4[n] == 1;

        if(act)
        {
            const sfr dxpp = F[P.a[10] + i + P.mg], dxpm = F[P.a[10] + i - 1 + P.mg], dxn = F[P.a[11] + i + P.mg];
            const sfr dypp = F[P.a[12] + j + P.mg], dypm = F[P.a[12] + j - 1 + P.mg], dyn = F[P.a[13] + j + P.mg];
            const sfr dzpp = F[P.a[14] + k + P.mg], dzpm = F[P.a[14] + k - 1 + P.mg], dzn = F[P.a[15] + k + P.mg];
            const sfr sxb = F[P.a[6] + f], sxt = F[P.a[6] + f + 1];
            const sfr syb = F[P.a[7] + f], syt = F[P.a[7] + f + 1];
            const sfr sz = F[P.a[8] + q];
            const sfr sxx = F[P.a[9] + f];
            const sfr y = P.ydir;
            const sfr rdt = 1.0f / (1.0f * P.dt);

            // the HLES split (A 561): the horizontal stresses of u and v with EVH ([40], EV without it)
            const device sfr *eh = c == 2 ? ev : F + P.a[40];
            const sfr vIP = vi[n] + ev[n];
            const sfr vIPh = vi[n] + eh[n];
            const sfr vIM1 = nhf_dvisc(vi, eh, c == 2 ? vIP : vIPh, n - sx);
            const sfr vIP1 = nhf_dvisc(vi, eh, c == 2 ? vIP : vIPh, n + sx);
            const sfr vJM1 = nhf_dvisc(vi, eh, c == 2 ? vIP : vIPh, n - sy);
            const sfr vJP1 = nhf_dvisc(vi, eh, c == 2 ? vIP : vIPh, n + sy);
            sfr vKM1 = nhf_dvisc(vi, ev, vIP, n - 1);
            const sfr vKP1 = nhf_dvisc(vi, ev, vIP, n + 1);
            sfr vKM1h = nhf_dvisc(vi, eh, vIPh, n - 1);
            const sfr vKP1h = nhf_dvisc(vi, eh, vIPh, n + 1);

            // A 518 2: the bed face with the molecular viscosity of the cell (u, v)
            if(c < 2 && (P.dif & 2) != 0 && f4[n - 1] == 0)
                vKM1 = vKM1h = vi[n];

            sfr s2b = sxb * sxb + syb * syb + sz * sz;
            sfr s2t = sxt * sxt + syt * syt + sz * sz;

            // w: the transpose stress adds sigz^2 once more
            if(c == 2)
            {
                s2b = s2b + sz * sz;
                s2t = s2t + sz * sz;
            }

            sfr cvt = vKP1 * s2t;
            sfr cvb = vKM1 * s2b;

            // the HLES split (A 561) or A 556 < 1 (u, v): the sigx, sigy parts of the sigma faces with the horizontal viscosity
            if(c < 2 && (P.dif & 16) != 0)
            {
                cvt = vKP1h * (sxt * sxt + syt * syt) + vKP1 * (sz * sz);
                cvb = vKM1h * (sxb * sxb + syb * syb) + vKM1 * (sz * sz);
            }
            const sfr fx = c == 0 ? 2.0f : 1.0f;
            const sfr fy = c == 1 ? 2.0f : 1.0f;

            mv = fx * vIP1 / (dxpp * dxn) + fx * vIM1 / (dxpm * dxn) + fy * vJP1 / (dypp * dyn) * y + fy * vJM1 / (dypm * dyn) * y + cvt / (dzpp * dzn) + cvb / (dzpm * dzn);
            mp = mv + 1.0f * rdt;

            mn = -fx * vIP1 / (dxpp * dxn);
            ms = -fx * vIM1 / (dxpm * dxn);
            mw = -fy * vJP1 / (dypp * dyn) * y;
            me = -fy * vJM1 / (dypm * dyn) * y;

            const sfr vt = c == 2 ? vKP1 : vKP1h;
            const sfr vb = c == 2 ? vKM1 : vKM1h;
            mt = -cvt / (dzpp * dzn) - vt * sxx / ((dzpp + dzpm));
            mb = -cvb / (dzpm * dzn) + vb * sxx / ((dzpp + dzpm));

            const sfr dx2 = dxpp + dxpm, dy2 = dypp + dypm, dz2 = dzpp + dzpm;

            // the terms of the right-hand side of nhflow_idiff: t1 + t2 + X/dt + t3 + t4
            sfr t1, t2, t3, t4;

            if(c == 0)
            {
                t1 = vIPh * ((VH[n + sx + sy] - VH[n - sx + sy]) - (VH[n + sx - sy] - VH[n - sx - sy])) / (dx2 * dy2) * y;
                t2 = vIP * ((WH[n + sx + 1] - WH[n - sx + 1]) - (WH[n + sx - 1] - WH[n - sx - 1])) / (dx2 * dz2) * sz;
                t3 = vIPh * 2.0f * 0.5f * (sxb + sxt) * (UH[n + sx + 1] - UH[n - sx + 1] - UH[n + sx - 1] + UH[n - sx - 1]) / (dx2 * dz2);
                t4 = vIPh * 2.0f * 0.5f * (syb + syt) * (UH[n + sy + 1] - UH[n - sy + 1] - UH[n + sy - 1] + UH[n - sy - 1]) / (dy2 * dz2) * y;
            }
            else if(c == 1)
            {
                t1 = vIPh * ((UH[n + sx + sy] - UH[n + sx - sy]) - (UH[n - sx + sy] - UH[n - sx - sy])) / (dy2 * dx2);
                t2 = vIP * ((WH[n + sy + 1] - WH[n - sy + 1]) - (WH[n + sy - 1] - WH[n - sy - 1])) / (dy2 * dz2) * sz;
                t3 = vIPh * 2.0f * 0.5f * (sxb + sxt) * (VH[n + sx + 1] - VH[n - sx + 1] - VH[n + sx - 1] + VH[n - sx - 1]) / (dx2 * dz2);
                t4 = vIPh * 2.0f * 0.5f * (syb + syt) * (VH[n + sy + 1] - VH[n - sy + 1] - VH[n + sy - 1] + VH[n - sy - 1]) / (dy2 * dz2) * y;
            }
            else
            {
                t1 = vIP * ((UH[n + sx + 1] - UH[n + sx - 1]) - (UH[n - sx + 1] - UH[n - sx - 1])) / (dz2 * dx2) * sz;
                t2 = vIP * ((VH[n + sy + 1] - VH[n + sy - 1]) - (VH[n - sy + 1] - VH[n - sy - 1])) / (dy2 * dz2) * sz;
                t3 = vIP * 2.0f * 0.5f * (sxb + sxt) * (WH[n + sx + 1] - WH[n - sx + 1] - WH[n + sx - 1] + WH[n - sx - 1]) / (dx2 * dz2);
                t4 = vIP * 2.0f * 0.5f * (syb + syt) * (WH[n + sy + 1] - WH[n - sy + 1] - WH[n + sy - 1] + WH[n - sy - 1]) / (dy2 * dz2) * y;
            }

            r = t1 + t2 + (1.0f * X[n]) / (1.0f * P.dt) + t3 + t4;
            rx = t1 + t2 + t3 + t4;

            // the bed face (u, v): A 518 2 u = 0 on the face for X + dt F; else zero gradient and the bed friction of A 519
            if(c < 2 && f4[n - 1] == 0)
            {
                const sfr fc = F[P.a[5] + n];

                if((P.dif & 2) != 0)
                {
                    mp -= mb;
                    mv -= mb;
                    r += 2.0f * mb * P.dt * fc;
                    rx += 2.0f * mb * P.dt * fc;
                }
                else
                {
                    mp += mb;
                    mv += mb;

                    if(k == 0 && (P.dif & 4) != 0)
                    {
                        const sfr dn = dzn * F[P.a[16] + q];
                        sfr gam = 0.0f;

                        if(dn >= 1.0e-12f)
                        {
                            const sfr u = F[P.a[17] + n];
                            const sfr v = F[P.a[18] + n];
                            gam = nhf_sqrt(u * u + v * v) / (nhf_rup2(dn, F[P.a[19] + q]) * dn);
                        }

                        mp += gam;
                        mv += gam;
                        r -= gam * P.dt * fc;
                        rx -= gam * P.dt * fc;
                    }
                }

                mb = 0.0f;
            }

            // the free surface (u, v): zero gradient
            if(c < 2 && k == P.knoz - 1)
            {
                mp += mt;
                mv += mt;
                mt = 0.0f;
            }

            // faces to solid or ghost cells (A 513): 1 the value of the cell, 2 the neighbour, at a solid inside the domain the
            // mirrored value (the normal component antisymmetric)
            const bool a2 = (P.dif & 8) != 0;
            const sfr xc = X[n];

            if(f4[n - sx] == 0 || df[n - sx] == 2)
            {
                r -= ms * (a2 ? ((df[n - sx] == 2 && f4[n - sx] == 1) ? (c == 0 ? -xc : xc) : X[n - sx]) : xc);
                rx -= ms * (a2 ? ((df[n - sx] == 2 && f4[n - sx] == 1) ? (c == 0 ? -xc : xc) : X[n - sx]) : xc);
                ms = 0.0f;
            }

            if(f4[n + sx] == 0 || df[n + sx] == 2)
            {
                r -= mn * (a2 ? ((df[n + sx] == 2 && f4[n + sx] == 1) ? (c == 0 ? -xc : xc) : X[n + sx]) : xc);
                rx -= mn * (a2 ? ((df[n + sx] == 2 && f4[n + sx] == 1) ? (c == 0 ? -xc : xc) : X[n + sx]) : xc);
                mn = 0.0f;
            }

            if(f4[n - sy] == 0 || df[n - sy] == 2)
            {
                r -= me * (a2 ? ((df[n - sy] == 2 && f4[n - sy] == 1) ? (c == 1 ? -xc : xc) : X[n - sy]) : xc) * y;
                rx -= me * (a2 ? ((df[n - sy] == 2 && f4[n - sy] == 1) ? (c == 1 ? -xc : xc) : X[n - sy]) : xc) * y;
                me = 0.0f;
            }

            if(f4[n + sy] == 0 || df[n + sy] == 2)
            {
                r -= mw * (a2 ? ((df[n + sy] == 2 && f4[n + sy] == 1) ? (c == 1 ? -xc : xc) : X[n + sy]) : xc) * y;
                rx -= mw * (a2 ? ((df[n + sy] == 2 && f4[n + sy] == 1) ? (c == 1 ? -xc : xc) : X[n + sy]) : xc) * y;
                mw = 0.0f;
            }

            if(f4[n - 1] == 0 || df[n - 1] == 2)
            {
                r -= mb * (a2 ? ((df[n - 1] == 2 && f4[n - 1] == 1) ? (c == 2 ? -xc : xc) : X[n - 1]) : xc);
                rx -= mb * (a2 ? ((df[n - 1] == 2 && f4[n - 1] == 1) ? (c == 2 ? -xc : xc) : X[n - 1]) : xc);
                mb = 0.0f;
            }

            if(f4[n + 1] == 0 || df[n + 1] == 2)
            {
                r -= mt * (a2 ? (c < 2 ? xc : ((df[n + 1] == 2 && f4[n + 1] == 1) ? -xc : X[n + 1])) : xc);
                rx -= mt * (a2 ? (c < 2 ? xc : ((df[n + 1] == 2 && f4[n + 1] == 1) ? -xc : X[n + 1])) : xc);
                mt = 0.0f;
            }
        }

        if(P.a[24] >= 0)
        {
            device float *G = (device float *)(B + P.a[24]);
            const int rr = k * P.a[29] + (i + 1) * P.a[30] + ((i + j) & 1) * P.a[31] + ((j + 1) >> 1);
            const int st = P.a[26];
            device float *R = G + P.a[25] + rr;

            // the right-hand side of the increment: r - M X (X the stage input), without the terms X/dt
            const sfr ax = act ? mv * X[n] + mn * X[n + sx] + ms * X[n - sx] + mw * X[n + sy] + me * X[n - sy] + mt * X[n + 1] + mb * X[n - 1] : 0.0f;

            R[0] = float(mp);
            R[st] = float(mn);
            R[2 * st] = float(ms);
            R[3 * st] = float(mw);
            R[4 * st] = float(me);
            R[5 * st] = float(mt);
            R[6 * st] = float(mb);
            G[P.a[27] + rr] = act ? float(rx - ax) : 0.0f;
            B[P.a[24] + P.a[28] + rr] = act ? 1 : 0;
            return;
        }

        F[P.a[32] + n] = mp;
        F[P.a[33] + n] = mn;
        F[P.a[34] + n] = ms;
        F[P.a[35] + n] = mw;
        F[P.a[36] + n] = me;
        F[P.a[37] + n] = mt;
        F[P.a[38] + n] = mb;
        F[P.a[39] + n] = r;
    }

    //  ... the solution of the device solve back: X = the stage input + the increment, 0 in a row that is not active
    //  a: X (out), the stage input, [10] the byte offset of level 0, [11] the float offset of RMG_U, [19] RMG_ACT (byte),
    //  [20] sk, [21] si, [22] hh
    NHF_INL void nhk_dback(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int r = k * P.a[20] + (i + 1) * P.a[21] + ((i + j) & 1) * P.a[22] + ((j + 1) >> 1);
        const device float *G = (const device float *)(B + P.a[10]);
        const device nhf_u8 *A = B + P.a[10] + P.a[19];

        F[P.a[0] + n] = A[r] != 0 ? F[P.a[1] + n] + sfr(G[P.a[11] + r]) : 0.0f;
    }

    //  the update of the stage with the implicit diffusion (nhflow_momentum_RK2/RK3: c0 S0 + c1 X + (c1 dt) F)
    //  a: UH0, VH0, WH0, X of u, v, w, out UH, VH, WH, F, G, H; b: flag4
    NHF_INL void nhk_mupd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[12] + n] == 0)
            return;

        F[P.a[6] + n] = P.c0 * F[P.a[0] + n] + P.c1 * F[P.a[3] + n] + P.cdt * F[P.a[9] + n];
        F[P.a[7] + n] = P.c0 * F[P.a[1] + n] + P.c1 * F[P.a[4] + n] + P.cdt * F[P.a[10] + n];
        F[P.a[8] + n] = P.c0 * F[P.a[2] + n] + P.c1 * F[P.a[5] + n] + P.cdt * F[P.a[11] + n];
    }

    //  the Froude number limiter of the stage output and the velocities (LOOP; velcalc, twice)
    //  a: UH, VH, WH, U, V, W, WL; b: flag4, wet, deep
    NHF_INL void nhf_limit(thread sfr &uh, thread sfr &vh, thread sfr &wh, sfr lim) {
        const sfr m2 = uh * uh + vh * vh;

        if(m2 > lim * lim)
        {
            if(vh == 0.0f)
                uh = uh > 0.0f ? lim : -lim;

            else if(uh == 0.0f)
                vh = vh > 0.0f ? lim : -lim;

            else
            {
                const sfr fac = lim / nhf_sqrt(m2);
                uh *= fac;
                vh *= fac;
            }
        }

        wh = nhf_max(nhf_min(wh, lim), -lim);
    }

    NHF_INL void nhk_vel(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(B[P.a[7] + n] == 0)
            return;

        const int q = nhf_s(P, i, j);
        const int wet = B[P.a[8] + q];
        const sfr wl = F[P.a[6] + q];

        sfr uh = F[P.a[0] + n];
        sfr vh = F[P.a[1] + n];
        sfr wh = F[P.a[2] + n];

        if(wet == 1 && (P.a532 == 1 || (P.a532 == 2 && B[P.a[9] + q] == 0)))
        {
            const sfr lim = P.a531 * wl * nhf_sqrt(P.g981 * wl);
            nhf_limit(uh, vh, wh, lim);
            if(P.nlim == 2)
                nhf_limit(uh, vh, wh, lim);
        }

        F[P.a[0] + n] = uh;
        F[P.a[1] + n] = vh;
        F[P.a[2] + n] = wh;

        if(wet == 1)
        {
            const sfr w = nhf_abs(wl) > P.wdc ? wl : 1.0e20f;  // WLVL of nhflow_momentum_func.cpp: A 544 + 1e-6

            F[P.a[3] + n] = uh / w;
            F[P.a[4] + n] = vh / w;
            F[P.a[5] + n] = wh / w;
        }

        else
        {
            F[P.a[3] + n] = 0.0f;
            F[P.a[4] + n] = 0.0f;
            F[P.a[5] + n] = 0.0f;
        }
    }

    //  ---------------------------------------------------------------------------------------------- wetting and drying
    //  nhflow_fsf_f::wetdry (A 540 1) after the level of a stage, column kernels (i 0..knox-1, j 0..knoy-1); the flags are
    //  bytes of the slices

    //  the flags of the stage output into tmp: a dry column next to a wet one with a higher level and water above A 544
    //  gets wet; a wet column at or below A 544 (+ 1e-6) dries, its level is set to A 544 (eta and WL)
    //  a: eta (out), WL (out), depth; b: wet, tmp
    NHF_INL void nhk_wd1(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        device sfr *eta = F + P.a[0];
        device sfr *wl = F + P.a[1];
        const device nhf_u8 *wet = B + P.a[3];
        device nhf_u8 *tmp = B + P.a[4];
        const int sx = P.jmax;

        int t = wet[q];

        if(wet[q] == 0)
        {
            if(wet[q + sx] == 1 && eta[q] < eta[q + sx] && wl[q + sx] > P.wdc)
                t = 1;

            if(wet[q - sx] == 1 && eta[q] < eta[q - sx] && wl[q - sx] > P.wdc)
                t = 1;

            if(P.jdir == 1 && wet[q + 1] == 1 && eta[q] < eta[q + 1] && wl[q + 1] > P.wdc)
                t = 1;

            if(P.jdir == 1 && wet[q - 1] == 1 && eta[q] < eta[q - 1] && wl[q - 1] > P.wdc)
                t = 1;
        }

        else if(wl[q] <= P.wdc)
        {
            t = 0;
            eta[q] = P.a544 - F[P.a[2] + q];
            wl[q] = P.a544;
        }

        tmp[q] = (nhf_u8)t;
    }

    //  a byte slice from another: b: to, from
    NHF_INL void nhk_wdcopy(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        B[P.a[0] + q] = B[P.a[1] + q];
    }

    //  no isolated wet column: a wet column closed in by dry columns or the edge of the grid in x (and in y with more than
    //  one cell in y) dries
    //  b: wet, tmp (out), flagslice4
    NHF_INL void nhk_wd3(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        const device nhf_u8 *w = B + P.a[0];
        const device nhf_u8 *fs = B + P.a[2];
        const int sx = P.jmax;

        int t = w[q];

        if(w[q] == 1)
        {
            const bool cx = (w[q - sx] == 0 && (w[q + sx] == 0 || fs[q + sx] == 0)) || (w[q + sx] == 0 && fs[q - sx] == 0);
            const bool cy = (w[q - 1] == 0 && (w[q + 1] == 0 || fs[q + 1] == 0)) || (w[q + 1] == 0 && fs[q - 1] == 0);

            if(P.jdir == 1 ? (cx && cy) : cx)
                t = 0;
        }

        B[P.a[1] + q] = (nhf_u8)t;
    }

    //  a dry column: its velocities, the momenta of the stage input and omega are 0
    //  a: U, V, W, UH, VH, WH, omegaF; b: wet
    NHF_INL void nhk_wd5(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        if(B[P.a[7] + q] != 0)
            return;

        const int c0 = nhf_c(P, i, j, 0);
        const int f0 = nhf_f(P, i, j, 0);

        for(int k = 0; k < P.knoz; ++k)
            for(int m = 0; m < 6; ++m)
                F[P.a[m] + c0 + k] = 0.0f;

        for(int k = 0; k < P.knoz + 1; ++k)
            F[P.a[6] + f0 + k] = 0.0f;
    }

    //  the faces of a dry column after the level (nhflow_fsf_f::wetdry_fluxes with the flags and the level of the stage
    //  output): the level and depth of the wet side, the momentum fluxes of the x-faces (aij_U, _V, _W of the stage) from
    //  states without velocity and the signal speeds of the stage
    //  a: eta, WL, depth, ETAs, ETAn, Ds, Dn, the depth of the faces of the step, FXU, FXV, FXW, SL, SR; b: wet, flag1
    NHF_INL void nhk_wdfx(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);
        const int sx = P.jmax;

        const device nhf_u8 *wet = B + P.a[13];
        const int w0 = wet[q], w1 = wet[q + sx];

        if(w0 == 1 && w1 == 1)
            return;

        const device sfr *eta = F + P.a[0];
        const device sfr *wl = F + P.a[1];
        const device sfr *dep = F + P.a[2];
        sfr es, en;

        if(w0 == 1 && w1 == 0)
        {
            es = en = eta[q];
            F[P.a[5] + q] = F[P.a[6] + q] = wl[q];
            F[P.a[7] + q] = dep[q];
        }

        else if(w0 == 0 && w1 == 1)
        {
            es = en = eta[q + sx];
            F[P.a[5] + q] = F[P.a[6] + q] = wl[q + sx];
            F[P.a[7] + q] = dep[q + sx];
        }

        else
        {
            es = eta[q];
            F[P.a[5] + q] = wl[q];
            en = eta[q + sx];
            F[P.a[6] + q] = wl[q + sx];
        }

        F[P.a[3] + q] = es;
        F[P.a[4] + q] = en;

        const sfr df = F[P.a[7] + q];
        const sfr zero = 0.0f;
        const sfr fUs = zero * zero + 0.5f * P.g * es * es + P.g * es * df;
        const sfr fUn = zero * zero + 0.5f * P.g * en * en + P.g * en * df;
        const int c0 = nhf_c(P, i, j, 0);

        for(int k = 0; k < P.knoz; ++k)
            if(B[P.a[14] + c0 + k] > 0)
            {
                const sfr SL = F[P.a[11] + c0 + k];
                const sfr SR = F[P.a[12] + c0 + k];
                F[P.a[8] + c0 + k] = nhf_hll(SL, SR, fUs, fUn, zero);
                F[P.a[9] + c0 + k] = nhf_hll(SL, SR, zero, zero, zero);
                F[P.a[10] + c0 + k] = nhf_hll(SL, SR, zero, zero, zero);
            }
    }

    //  ... of the y-faces: a: eta, WL, depth, ETAe, ETAw, De, Dw, the depth of the faces of the step, FYU, FYV, FYW, SL, SR;
    //  b: wet, flag2
    NHF_INL void nhk_wdfy(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        const device nhf_u8 *wet = B + P.a[13];
        const int w0 = wet[q], w1 = wet[q + 1];

        if(w0 == 1 && w1 == 1)
            return;

        const device sfr *eta = F + P.a[0];
        const device sfr *wl = F + P.a[1];
        const device sfr *dep = F + P.a[2];
        sfr ee, ew;

        if(w0 == 1 && w1 == 0)
        {
            ee = ew = eta[q];
            F[P.a[5] + q] = F[P.a[6] + q] = wl[q];
            F[P.a[7] + q] = dep[q];
        }

        else if(w0 == 0 && w1 == 1)
        {
            ee = ew = eta[q + 1];
            F[P.a[5] + q] = F[P.a[6] + q] = wl[q + 1];
            F[P.a[7] + q] = dep[q + 1];
        }

        else
        {
            ee = eta[q];
            F[P.a[5] + q] = wl[q];
            ew = eta[q + 1];
            F[P.a[6] + q] = wl[q + 1];
        }

        F[P.a[3] + q] = ee;
        F[P.a[4] + q] = ew;

        const sfr df = F[P.a[7] + q];
        const sfr zero = 0.0f;
        const sfr fVe = zero * zero + 0.5f * P.g * ee * ee + P.g * ee * df;
        const sfr fVw = zero * zero + 0.5f * P.g * ew * ew + P.g * ew * df;
        const int c0 = nhf_c(P, i, j, 0);

        for(int k = 0; k < P.knoz; ++k)
            if(B[P.a[14] + c0 + k] > 0)
            {
                const sfr SL = F[P.a[11] + c0 + k];
                const sfr SR = F[P.a[12] + c0 + k];
                F[P.a[8] + c0 + k] = nhf_hll(SL, SR, zero, zero, zero);
                F[P.a[9] + c0 + k] = nhf_hll(SL, SR, fVe, fVw, zero);
                F[P.a[10] + c0 + k] = nhf_hll(SL, SR, zero, zero, zero);
            }
    }

    //  the columns with the non-hydrostatic pressure (deep): wet, no dry column within 2 cells in x and y and on the
    //  diagonals (unless a cliff of A 541), the water deeper than A 545 A 544
    //  a: WL; b: wet, deep (out); bed (F), flagslice4 < 0 (b), DXN, DYN
    NHF_INL void nhk_wd6(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int j = g % P.nj + P.j0;
        const int i = g / P.nj + P.i0;
        const int q = nhf_s(P, i, j);

        const device nhf_u8 *w = B + P.a[1];
        const int sx = P.jmax;

        int dp = w[q];

        // dry land next to deep water (A 541, nhflow_drywall::cliff): a column deeper than A 541 horizontal cells keeps its
        // non-hydrostatic pressure when every dry column of the band is land above its level (no solid column)
        bool cliff = false;

        if(P.dw != 0)
        {
            const sfr wl = F[P.a[0] + q];
            const sfr dx = F[P.a[6] + i + P.mg];
            const sfr dy = P.jdir == 1 ? F[P.a[7] + j + P.mg] : 0.0f;

            if(wl > P.a541 * (dx > dy ? dx : dy))
            {
                const device sfr *bed = F + P.a[3];
                const device nhf_u8 *fsn = B + P.a[4];
                const sfr level = bed[q] + wl;

                cliff = true;

                for(int m = 0; m < 12 && cliff; ++m)
                {
                    // x: +1, +2, -1, -2; y: +1, +2, -1, -2; the diagonals
                    const int a = m < 4   ? (m == 0 ? 1 : m == 1 ? 2
                                                      : m == 2   ? -1
                                                                 : -2)
                                  : m < 8 ? 0
                                          : (m < 10 ? 1 : -1);
                    const int b = m < 4 ? 0 : m < 8 ? (m == 4 ? 1 : m == 5 ? 2
                                                                : m == 6   ? -1
                                                                           : -2)
                                                    : ((m & 1) == 0 ? 1 : -1);

                    if(m >= 4 && P.jdir != 1)
                        break;

                    const int r = q + a * sx + b;

                    if(w[r] == 0 && (fsn[r] == 1 || bed[r] <= level))
                        cliff = false;
                }
            }
        }

        if(!cliff)
        {
            if(w[q + sx] == 0 || w[q + 2 * sx] == 0 || w[q - sx] == 0 || w[q - 2 * sx] == 0)
                dp = 0;

            if(P.jdir == 1)
            {
                if(w[q + 1] == 0 || w[q + 2] == 0 || w[q - 1] == 0 || w[q - 2] == 0)
                    dp = 0;

                if(w[q + sx + 1] == 0 || w[q + sx - 1] == 0 || w[q - sx + 1] == 0 || w[q - sx - 1] == 0)
                    dp = 0;
            }
        }

        if(F[P.a[0] + q] <= P.wdeep)
            dp = 0;

        B[P.a[2] + q] = (nhf_u8)dp;
    }

    //  a ghost cell list of a byte slice (gcsl_start4Vint): b[g] = b[s], s < 0: c0
    //  a: the slice (B), list (g, s pairs in I), constants (F)
    NHF_INL void nhk_ghostb(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I) {
        const int gg = I[P.a[1] + 2 * e];
        const int s = I[P.a[1] + 2 * e + 1];

        B[P.a[0] + gg] = s >= 0 ? B[P.a[0] + s] : (nhf_u8)(int)F[P.a[2] + 2 * e];
    }

    //  a ghost cell list (the gather list of a ghost cell routine of the CPU): f[g] = c0 + c1 f[s], s < 0: c0
    //  a: f, list (g, s pairs in I), constants (c0, c1 pairs in F); one-pass lists only (no source is a target)
    NHF_INL void nhk_ghost(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I) {
        device sfr *f = F + P.a[0];
        const int gg = I[P.a[1] + 2 * e];
        const int s = I[P.a[1] + 2 * e + 1];
        const sfr c0 = F[P.a[2] + 2 * e];
        const sfr c1 = F[P.a[2] + 2 * e + 1];

        f[gg] = s >= 0 ? c0 + c1 * f[s] : c0;
    }

    //  ... a list where a source is also a target: the values first (into t), then the targets
    NHF_INL void nhk_ghost_a(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I) {
        const device sfr *f = F + P.a[0];
        const int s = I[P.a[1] + 2 * e + 1];
        const sfr c0 = F[P.a[2] + 2 * e];
        const sfr c1 = F[P.a[2] + 2 * e + 1];

        F[P.a[3] + e] = s >= 0 ? c0 + c1 * f[s] : c0;
    }

    NHF_INL void nhk_ghost_b(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I) {
        F[P.a[0] + I[P.a[1] + 2 * e]] = F[P.a[3] + e];
    }

    //  the pressure of a wall in a ghost face of the fluxes of U (V): 0.5 g e^2 + g e d (ghostcell::start1V 10, start2V 11)
    //  a: f, eta, depth of the faces, list (face, eta cell, depth face)
    NHF_INL void nhk_wallp(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I) {
        const int n = I[P.a[3] + 3 * e];
        const sfr et = F[P.a[1] + I[P.a[3] + 3 * e + 1]];
        const sfr dd = F[P.a[2] + I[P.a[3] + 3 * e + 2]];

        F[P.a[0] + n] = 0.5f * P.g * et * et + P.g * et * dd;
    }

    //  the time step and the checks of a row of cells: one work item per i (0..knox-1) and part of j (NHF_RED parts)
    //  a: U, V, W, WL, omegaF, red; b: flag4, flag7, flagslice4, dry
    //  red[8*(i*NHF_RED + part) + m]: 0 max|U|, 1 max|V|, 2 max|W|, 3 max WL, 4 max|omega|, 5 a cell dried, 6 not finite,
    //  7 min WL
    NHF_INL void nhk_reduce(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int part = g % NHF_RED;
        const int i = g / NHF_RED;
        const int jn = (P.knoy + NHF_RED - 1) / NHF_RED;
        const int ja = part * jn;
        const int jb = (ja + jn < P.knoy) ? ja + jn : P.knoy;

        sfr um = 0.0f, vm = 0.0f, wm = 0.0f, hm = 0.0f, om = 0.0f, hn = 1.0e20f;
        int dry = 0, bad = 0;

        for(int j = ja; j < jb; ++j)
        {
            const int q = nhf_s(P, i, j);

            if(B[P.a[8] + q] > 0)
            {
                const sfr wl = F[P.a[3] + q];
                hm = nhf_max(hm, wl);
                hn = nhf_min(hn, wl);
                if(!(wl == wl) || nhf_abs(wl) > 1.0e20f)
                    bad = 1;
                if(B[P.a[9] + q] != 0)
                    dry = 1;
            }

            for(int k = 0; k < P.knoz; ++k)
            {
                const int n = nhf_c(P, i, j, k);

                if(B[P.a[6] + n] > 0)
                {
                    const sfr u = F[P.a[0] + n];
                    const sfr v = F[P.a[1] + n];
                    const sfr w = F[P.a[2] + n];
                    um = nhf_max(um, nhf_abs(u));
                    vm = nhf_max(vm, nhf_abs(v));
                    wm = nhf_max(wm, nhf_abs(w));
                    if(!(u == u) || !(v == v) || !(w == w))
                        bad = 1;
                }
            }

            for(int k = 0; k < P.knoz + 1; ++k)
            {
                const int f = nhf_f(P, i, j, k);

                if(B[P.a[7] + f] > 0)
                    om = nhf_max(om, nhf_abs(F[P.a[4] + f]));
            }
        }

        device sfr *red = F + P.a[5] + 8 * (i * NHF_RED + part);
        red[0] = um;
        red[1] = vm;
        red[2] = wm;
        red[3] = hm;
        red[4] = om;
        red[5] = dry;
        red[6] = (bad == 1 || !(um < 1.0e30f) || !(vm < 1.0e30f) || !(wm < 1.0e30f)) ? 1.0f : 0.0f;
        red[7] = hn;
    }

)

#include "nhflow_device_kernels_edge.h"
#include "nhflow_device_kernels_turb.h"

#undef device
#undef thread

//  the kernels: name, kind of launch (3: cells k fastest, 2: columns, 1: a list)
#define NHF_KERNELS(X)                                                                                                           \
    X(etaface, 2)                                                                                                                \
    X(xface, 3) X(yface, 3) X(fzero, 3) X(level, 2) X(omega, 2) X(fz, 3) X(mom, 3) X(vel, 3)                                     \
        X(ghost, 1) X(ghost_a, 1) X(ghost_b, 1) X(wallp, 1) X(reduce, 1) X(wtarget, 3) X(wrelax, 3)                              \
            X(efcopy, 3) X(sgf, 3) X(sgw, 3) X(sigma, 3) X(prhs, 3) X(pmat, 3) X(padd, 3) X(pvel, 3) X(rmgrows, 3) X(rmgback, 3) \
                X(wd1, 2) X(wdcopy, 2) X(wd3, 2) X(wd5, 2) X(wdfx, 2) X(wdfy, 2) X(wd6, 2) X(ghostb, 1)                          \
                    X(dmat, 3) X(dback, 3) X(mupd, 3)                                                                            \
                        X(tpk, 3) X(twet, 1) X(tmat, 3) X(tpost, 3) X(tev, 3) X(trelax, 3) X(thles, 3) X(tqcr, 3)                \
                            X(edge, 1) X(edgewl, 1) X(oflux, 1)

enum nhf_kernel {
#define NHF_ENUM(name, kind) NHK_##name,
    NHF_KERNELS(NHF_ENUM)
#undef NHF_ENUM
        NHK_N
};

//  the parameters of a launch, in double; a backend converts them to its precision
struct nhf_host_par
{
    int imin = 0, jmin = 0, kmin = 0, imax = 0, jmax = 0, kmax = 0, kmaxF = 0, sjk = 0, sjf = 0, mg = 0;
    int knox = 0, knoy = 0, knoz = 0, ulast = 0, vlast = 0, wlast = 0, jdir = 0;
    int i0 = 0, j0 = 0, k0 = 0, ni = 0, nj = 0, nk = 0, n = 0, form = 0, a532 = 0, zero = 0, fric = 0, wsw = 0, nlim = 2, xsl = 0, dw = 0, dif = 0;
    double g = 9.81, g981 = 9.81, dt = 0.0, c0 = 0.0, c1 = 1.0, cdt = 0.0, ydir = 1.0, a544 = 0.001, a531 = 3.0, psi = 1.0e-6, eps = 0.0, wdc = 0.001;
    double wph = 0.0, wrp = 0.0, w1 = 1000.0, rw1 = 0.001, alf = 1.0, wdeep = 0.0, a541 = 0.0, b57 = 0.0;
    int a[48] = {0};
};

template<class PAR, class REAL>
void nhf_par_from(PAR &Q, const nhf_host_par &H)
{
    Q.imin = H.imin;
    Q.jmin = H.jmin;
    Q.kmin = H.kmin;
    Q.imax = H.imax;
    Q.jmax = H.jmax;
    Q.kmax = H.kmax;
    Q.kmaxF = H.kmaxF;
    Q.sjk = H.sjk;
    Q.sjf = H.sjf;
    Q.mg = H.mg;
    Q.knox = H.knox;
    Q.knoy = H.knoy;
    Q.knoz = H.knoz;
    Q.ulast = H.ulast;
    Q.vlast = H.vlast;
    Q.wlast = H.wlast;
    Q.jdir = H.jdir;
    Q.i0 = H.i0;
    Q.j0 = H.j0;
    Q.k0 = H.k0;
    Q.ni = H.ni;
    Q.nj = H.nj;
    Q.nk = H.nk;
    Q.n = H.n;
    Q.form = H.form;
    Q.a532 = H.a532;
    Q.zero = H.zero;
    Q.fric = H.fric;
    Q.wsw = H.wsw;
    Q.nlim = H.nlim;
    Q.xsl = H.xsl;
    Q.dw = H.dw;
    Q.dif = H.dif;
    Q.g = REAL(H.g);
    Q.g981 = REAL(H.g981);
    Q.dt = REAL(H.dt);
    Q.c0 = REAL(H.c0);
    Q.c1 = REAL(H.c1);
    Q.cdt = REAL(H.cdt);
    Q.ydir = REAL(H.ydir);
    Q.a544 = REAL(H.a544);
    Q.a531 = REAL(H.a531);
    Q.psi = REAL(H.psi);
    Q.eps = REAL(H.eps);
    Q.wdc = REAL(H.wdc);
    Q.wph = REAL(H.wph);
    Q.wrp = REAL(H.wrp);
    Q.w1 = REAL(H.w1);
    Q.rw1 = REAL(H.rw1);
    Q.alf = REAL(H.alf);
    Q.wdeep = REAL(H.wdeep);
    Q.a541 = REAL(H.a541);
    Q.b57 = REAL(H.b57);
    Q.pad5 = REAL(0.0);
    for(int m = 0; m < 48; ++m)
        Q.a[m] = H.a[m];
}

//  the work items of a launch
inline long nhf_items(int kernel, const nhf_host_par &H)
{
    if(kernel == NHK_ghost || kernel == NHK_ghost_a || kernel == NHK_ghost_b || kernel == NHK_wallp || kernel == NHK_ghostb || kernel == NHK_twet || kernel == NHK_edge || kernel == NHK_edgewl || kernel == NHK_oflux)
        return H.n;
    if(kernel == NHK_reduce)
        return long(H.knox) * NHF_RED;
    if(kernel == NHK_etaface || kernel == NHK_level || kernel == NHK_omega || kernel == NHK_wd1 || kernel == NHK_wdcopy || kernel == NHK_wd3 || kernel == NHK_wd5 || kernel == NHK_wdfx || kernel == NHK_wdfy || kernel == NHK_wd6)
        return long(H.ni) * H.nj;
    return long(H.ni) * H.nj * H.nk;
}

//  The kernels in loops on the CPU (the reference device), in both precisions: work items g0 .. g1-1
#define NHF_HOST_LOOPS                                                                             \
    inline void nhf_run(int kernel, const nhf_par &P, sfr *F, nhf_u8 *B, int *I, long g0, long g1) \
    {                                                                                              \
        switch(kernel)                                                                             \
        {                                                                                          \
        case NHK_etaface:                                                                          \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_etaface(P, int(g), F, B, I);                                                   \
            break;                                                                                 \
        case NHK_xface:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_xface(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_yface:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_yface(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_fzero:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_fzero(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_level:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_level(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_omega:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_omega(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_fz:                                                                               \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_fz(P, int(g), F, B, I);                                                        \
            break;                                                                                 \
        case NHK_mom:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_mom(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_vel:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_vel(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_ghost:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_ghost(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_ghost_a:                                                                          \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_ghost_a(P, int(g), F, B, I);                                                   \
            break;                                                                                 \
        case NHK_ghost_b:                                                                          \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_ghost_b(P, int(g), F, B, I);                                                   \
            break;                                                                                 \
        case NHK_wallp:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wallp(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_reduce:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_reduce(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_wtarget:                                                                          \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wtarget(P, int(g), F, B, I);                                                   \
            break;                                                                                 \
        case NHK_wrelax:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wrelax(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_efcopy:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_efcopy(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_sgf:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_sgf(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_sgw:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_sgw(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_sigma:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_sigma(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_prhs:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_prhs(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_pmat:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_pmat(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_padd:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_padd(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_pvel:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_pvel(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_rmgrows:                                                                          \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_rmgrows(P, int(g), F, B, I);                                                   \
            break;                                                                                 \
        case NHK_rmgback:                                                                          \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_rmgback(P, int(g), F, B, I);                                                   \
            break;                                                                                 \
        case NHK_wd1:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wd1(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_wdcopy:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wdcopy(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_wd3:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wd3(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_wd5:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wd5(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_wdfx:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wdfx(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_wdfy:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wdfy(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_wd6:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_wd6(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_ghostb:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_ghostb(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_dmat:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_dmat(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_dback:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_dback(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_mupd:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_mupd(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_tpk:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_tpk(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_twet:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_twet(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_tmat:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_tmat(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_tpost:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_tpost(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_tev:                                                                              \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_tev(P, int(g), F, B, I);                                                       \
            break;                                                                                 \
        case NHK_trelax:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_trelax(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_thles:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_thles(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        case NHK_tqcr:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_tqcr(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_edge:                                                                             \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_edge(P, int(g), F, B, I);                                                      \
            break;                                                                                 \
        case NHK_edgewl:                                                                           \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_edgewl(P, int(g), F, B, I);                                                    \
            break;                                                                                 \
        case NHK_oflux:                                                                            \
            for(long g = g0; g < g1; ++g)                                                          \
                nhk_oflux(P, int(g), F, B, I);                                                     \
            break;                                                                                 \
        default:                                                                                   \
            break;                                                                                 \
        }                                                                                          \
    }

namespace nhk32 {
NHF_HOST_LOOPS
}
namespace nhk64 {
NHF_HOST_LOOPS
}

#endif
