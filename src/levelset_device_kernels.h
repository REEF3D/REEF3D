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

#ifndef LEVELSET_DEVICE_KERNELS_H_
#define LEVELSET_DEVICE_KERNELS_H_

//  The kernels of the level set on a device (F 49), written once and compiled
//  twice, as reefmg_device_kernels.h:
//
//    - as C++ in namespace lsd_kern, for the reference device (F 49 2) that
//      runs them in plain loops on the CPU, and
//    - as Metal Shading Language (MSL) for the Apple GPU (F 49 1): the same
//      text, stringified into lsd_kernel_source and compiled at run time
//      (levelset_device_metal.cpp adds the entry points).
//
//  The text stays inside the common subset of C++ and MSL: int, float,
//  structs of int and float, no double (Apple GPUs have no fp64), no library
//  calls, no preprocessor directives, no comments.  Pointers to device arrays
//  carry the MSL address space 'device', defined away in C++.  One name is
//  defined outside the text: lsd_sqrt.
//
//  Device layout: the WHOLE grid of all ranks, nx x ny x nz cells, with a halo
//  of 3 cells in x and z and of hy cells in y (3, or 0 on a 2D grid), k
//  fastest as in the fields of REEF3D:
//
//      q = (i+3)*si + (j+hy)*sj + (k+3),   sj = nz+6,  si = (ny+2*hy)*sj.
//
//  The sides of the grid: across a side with zero gradient (the ghost cells
//  of REEF3D filled by ghostcell::neumann) an index is clamped to the grid
//  and the halo is not read; across the others the halo holds the ghost
//  values (inflow and outflow, kept by the host).
//
//  The WENO coefficients of the non-uniform grid (weno_nug_func: qf, cf, isf)
//  and the spacings are one table per direction, LSD_TW floats per index and
//  3 indices of halo; row of index i at (i+3)*LSD_TW:
//
//      0..11 qf[6][2]   12..17 cf[6]   18..35 isf[6][3]   36 1/DXP   37 DXN   38 DXP
//
//  One work item:
//    lsd_reini_stage   one cell, one stage of the reinitialisation
//                      (reini_RK3), fused:  fo = a f0 + b fs + c dt L(fs)
//                      with L of reinidisc_f::disc and ddweno_nug (upwind
//                      choice, WENO5-HJ with the WENO-JS weights, smoothed
//                      sign).  A cell outside the narrow band (F 48, mask
//                      0) takes f0.
//                        stage 1  frk1 = f + dt L(f)                       (0, 1, 1)
//                        stage 2  frk2 = 3/4 f + 1/4 frk1 + 1/4 dt L(frk1)
//                        stage 3  f = 1/3 f + 2/3 frk2 + 2/3 dt L(frk2), in place

#include <cmath>

#define LSD_TW 40

namespace lsd_kern {
inline float lsd_sqrt(float x) { return std::sqrt(x); }
}  // namespace lsd_kern

#define LSD_DEVICE_SOURCE(...)                                 \
    static const char *const lsd_kernel_source = #__VA_ARGS__; \
    namespace lsd_kern {                                       \
    __VA_ARGS__                                                \
    }

#define device

LSD_DEVICE_SOURCE(

    struct lsd_gp {
        int nx, ny, nz;
        int si, sj;
        int hy;
        int twod;
        int band;
        int nxlo, nxhi, nylo, nyhi, nzlo, nzhi;
        float a, b, c;
        float cfl;
        float psi;
        float dfac;
    };

    inline int lsd_nb(int m, int n, int lo, int hi) {
        return (m < 0 && lo != 0) ? 0 : ((m >= n && hi != 0) ? n - 1 : m);
    }

    inline float lsd_weno(const device float *T, int r, float q1, float q2, float q3, float q4, float q5, float psi) {
        const float dq12 = q1 - q2;
        const float dq23 = q2 - q3;
        const float dq32 = q3 - q2;
        const float dq34 = q3 - q4;
        const float dq43 = q4 - q3;
        const float dq54 = q5 - q4;

        const int s = 18 + 3 * r;
        const float is1 = T[s] * dq54 * dq54 + T[s + 1] * dq54 * dq34 + T[s + 2] * dq34 * dq34;
        const float is2 = T[s + 3] * dq23 * dq23 + T[s + 4] * dq43 * dq23 + T[s + 5] * dq43 * dq43;
        const float is3 = T[s + 6] * dq12 * dq12 + T[s + 7] * dq32 * dq12 + T[s + 8] * dq32 * dq32;

        const float c1 = T[12 + r];
        const float c2 = T[13 + r];
        const float c3 = T[14 + r];
        const float a1 = (is1 + psi) * (is1 + psi);
        const float a2 = (is2 + psi) * (is2 + psi);
        const float a3 = (is3 + psi) * (is3 + psi);
        const float sum = c1 / a1 + c2 / a2 + c3 / a3;
        const float w1 = c1 / (a1 * sum);
        const float w2 = c2 / (a2 * sum);
        const float w3 = c3 / (a3 * sum);

        const int m = 2 * r;
        if(r == 0)
            return w1 * (q4 + T[m] * (q3 - q4) - T[m + 1] * (q5 - q4)) + w2 * (q3 + T[m + 2] * (q4 - q3) - T[m + 3] * (q2 - q3)) + w3 * (q2 + T[m + 4] * (q1 - q2) + T[m + 5] * (q3 - q2));

        return w1 * (q4 + T[m] * (q3 - q4) + T[m + 1] * (q5 - q4)) + w2 * (q3 + T[m + 2] * (q2 - q3) - T[m + 3] * (q4 - q3)) + w3 * (q2 + T[m + 4] * (q3 - q2) - T[m + 5] * (q1 - q2));
    }

    inline float lsd_dir(const device float *fs, const device float *T, int q, int st, int i, int n, int lo, int hi, float sg, float psi) {
        const float v0 = fs[q + (lsd_nb(i - 3, n, lo, hi) - i) * st];
        const float v1 = fs[q + (lsd_nb(i - 2, n, lo, hi) - i) * st];
        const float v2 = fs[q + (lsd_nb(i - 1, n, lo, hi) - i) * st];
        const float v3 = fs[q];
        const float v4 = fs[q + (lsd_nb(i + 1, n, lo, hi) - i) * st];
        const float v5 = fs[q + (lsd_nb(i + 2, n, lo, hi) - i) * st];
        const float v6 = fs[q + (lsd_nb(i + 3, n, lo, hi) - i) * st];

        const float d0 = (v1 - v0) * T[(i) * 40 + 36];
        const float d1 = (v2 - v1) * T[(i + 1) * 40 + 36];
        const float d2 = (v3 - v2) * T[(i + 2) * 40 + 36];
        const float d3 = (v4 - v3) * T[(i + 3) * 40 + 36];
        const float d4 = (v5 - v4) * T[(i + 4) * 40 + 36];
        const float d5 = (v6 - v5) * T[(i + 5) * 40 + 36];

        const float xmin = d2 * sg;
        const float xplus = d3 * sg;

        float g = 0.0f;

        if(xmin > 0.0f && xplus > -xmin)
            g = lsd_weno(T + (i + 3) * 40, 0, d0, d1, d2, d3, d4, psi);

        if(xplus < 0.0f && xmin < -xplus)
            g = lsd_weno(T + (i + 3) * 40, 3, d1, d2, d3, d4, d5, psi);

        return g;
    }

    inline void lsd_reini_stage(const lsd_gp P, int i, int j, int k,
                                const device float *f0, const device float *fs, device float *fo,
                                const device unsigned char *mk,
                                const device float *tx, const device float *ty, const device float *tz) {
        const int q = (i + 3) * P.si + (j + P.hy) * P.sj + (k + 3);

        if(P.band != 0 && mk[q] == 0)
        {
            fo[q] = f0[q];
            return;
        }

        const float lsv = fs[q];
        const float sg = lsv < 0.0f ? -1.0f : 1.0f;

        const float dx = lsd_dir(fs, tx, q, P.si, i, P.nx, P.nxlo, P.nxhi, sg, P.psi);
        float dy = 0.0f;
        if(P.twod == 0)
            dy = lsd_dir(fs, ty, q, P.sj, j, P.ny, P.nylo, P.nyhi, sg, P.psi);
        const float dz = lsd_dir(fs, tz, q, 1, k, P.nz, P.nzlo, P.nzhi, sg, P.psi);

        const float dnorm = lsd_sqrt(dx * dx + dy * dy + dz * dz);

        const float hx = tx[(i + 3) * 40 + 38];
        const float hz = tz[(k + 3) * 40 + 38];
        float deltax = tx[(i + 3) * 40 + 37] + tz[(k + 3) * 40 + 37];
        float hmin = hx < hz ? hx : hz;
        if(P.twod == 0)
        {
            const float hy = ty[(j + 3) * 40 + 38];
            deltax += ty[(j + 3) * 40 + 37];
            hmin = hmin < hy ? hmin : hy;
        }
        deltax *= P.dfac;

        const float den = lsd_sqrt(lsv * lsv + dnorm * dnorm * deltax * deltax);
        const float sn = den > 0.0f ? lsv / den : 1.0f;

        const float L = sn - sn * dnorm;

        fo[q] = P.a * f0[q] + P.b * lsv + P.c * P.cfl * hmin * L;
    }

)

#undef device

#endif
