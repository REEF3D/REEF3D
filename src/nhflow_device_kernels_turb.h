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

#ifndef NHFLOW_DEVICE_KERNELS_TURB_H_
#define NHFLOW_DEVICE_KERNELS_TURB_H_

//  The turbulence models of NHFLOW on a device (A 500): k-epsilon (A 560 1, 21) and k-omega (A 560 2, 22) of
//  nhflow_kepsilon_IM1 / nhflow_komega_IM1 with their options (A 559 EARSM, A 561 HLES split, A 563 QCR, A 564 0/1/2,
//  A 565 1, A 566 1, A 567 1-5, T 33), included by nhflow_device_kernels.h after the kernels of the momentum step and
//  written in the same subset of C++ and MSL (stringified into nhf_kernel_source_turb for the Metal GPU).
//
//    nhk_tpk     nhflow_strain::wallf_update, Pk_update, Pk_b_update: the wall-function cells with the distance,
//                roughness and tangential velocity of their wall (nhflow_turb_wall), the production of k
//    nhk_twet    nhflow_rans_io::wetting_ini, in the order of the CPU loop (one work item)
//    nhk_tmat    the row of the k (c 0) or the epsilon / omega (c 1) system of a cell: the convection
//                (nhflow_scalar_ifou, advective form), the diffusion (nhflow_idiff::diff_scalar), the sources
//                (kinsource, epssource), the time term, the wall functions and the boundary rows (nhflow_k*_bc)
//    nhk_tpost   after the solve: k >= 0 (c 0); epsfsf (A 567), length_limit and WETN (c 1)
//    nhk_tev     eddyvisc (the limiters A 564, the SST F2, the URANS filter, the stabilisation A 565, EARSM A 559)
//    nhk_trelax  turb_relax_nhflow of the relaxation zones; the values of the time level (ktimesave, etimesave)
//    nhk_thles   nhflow_strain::hles_update (A 561)
//    nhk_tqcr    nhflow_strain::qcr_update (A 563)
//
//  The constants come in an array of the device (nhf_tci), in the precision of the device, formed on the host as the
//  CPU forms them; the switches are in it as small whole numbers.

#define NHF_DEVICE_SOURCE_TURB(...)                                 \
    static const char *const nhf_kernel_source_turb = #__VA_ARGS__; \
    namespace nhk32 {                                               \
    NHF_INL sfr nhf_pow(sfr x, sfr y) { return std::pow(x, y); }    \
    NHF_INL sfr nhf_tanh(sfr x) { return std::tanh(x); }            \
    NHF_INL sfr nhf_cbrt(sfr x) { return std::cbrt(x); }            \
    NHF_INL sfr nhf_acos(sfr x) { return std::acos(x); }            \
    __VA_ARGS__                                                     \
    }                                                               \
    namespace nhk64 {                                               \
    NHF_INL sfr nhf_pow(sfr x, sfr y) { return std::pow(x, y); }    \
    NHF_INL sfr nhf_tanh(sfr x) { return std::tanh(x); }            \
    NHF_INL sfr nhf_cbrt(sfr x) { return std::cbrt(x); }            \
    NHF_INL sfr nhf_acos(sfr x) { return std::acos(x); }            \
    __VA_ARGS__                                                     \
    }

NHF_DEVICE_SOURCE_TURB(

    //  |S| = sqrt(2 s11^2 + 2 s22^2 + 2 s33^2 + s12^2 + s13^2 + s23^2) (nhflow_strain::strainterm)
    NHF_INL sfr nhf_tstrain(const thread sfr *g, int jdir) {
        const sfr s11 = g[0];
        const sfr s22 = jdir == 1 ? g[4] : 0.0f;
        const sfr s33 = g[8];
        const sfr s12 = jdir == 1 ? (g[1] + g[3]) : 0.0f;
        const sfr s13 = g[2] + g[6];
        const sfr s23 = jdir == 1 ? (g[5] + g[7]) : 0.0f;

        return nhf_sqrt(2.0f * s11 * s11 + 2.0f * s22 * s22 + 2.0f * s33 * s33 + s12 * s12 + s13 * s13 + s23 * s23);
    }

    //  |Omega| of nhflow_strain::rotationterm (the fdm version)
    NHF_INL sfr nhf_trot(const thread sfr *g, int jdir) {
        const sfr r12 = jdir == 1 ? (g[1] - g[3]) : 0.0f;
        const sfr r13 = g[2] - g[6];
        const sfr r23 = jdir == 1 ? (g[5] - g[7]) : 0.0f;

        return nhf_sqrt(r12 * r12 + r13 * r13 + r23 * r23);
    }

    //  the vertical shear of the HLES split (nhflow_strain::strainterm_v)
    NHF_INL sfr nhf_tstrainv(const thread sfr *g, int jdir) {
        const sfr uz = g[2];
        const sfr vz = jdir == 1 ? g[5] : 0.0f;

        return nhf_sqrt(uz * uz + vz * vz);
    }

    //  the wall of a cell with a wall function (nhflow_turb_wall, nhflow_wall.h): wm the wall faces of nhflow_wall_faces
    //  (bits 0 x-, 1 x+, 2 y-, 3 y+, 4 bed, 5 top), sm the horizontal faces at solids and dry land (nhflow_turb_solid,
    //  bits 0-3); 1 and dist, ks, ut if the cell has one
    NHF_INL int nhf_twall(int wm, int sm, int dfn, sfr u, sfr v, sfr w, sfr dzn, sfr wl, sfr dxn, sfr dyn, sfr ksb,
                          sfr b57, const device sfr *tc, thread sfr &dist, thread sfr &ks, thread sfr &ut) {
        if(nhf_ti(tc, TC_B11) != 1 || dfn == 2)
            return 0;

        const sfr dz = 0.5f * dzn * wl;
        int found = 0;

        dist = tc[TC_P20];
        ks = 0.0f;
        ut = 0.0f;

        if((wm & 16) != 0)
        {
            dist = dz;
            ks = ksb;
            ut = nhf_sqrt(u * u + v * v);
            found = 1;
        }

        if(nhf_ti(tc, TC_A519) == 2)
        {
            if((wm & 3) != 0 && 0.5f * dxn < dist)
            {
                dist = 0.5f * dxn;
                ks = b57;
                ut = nhf_sqrt(v * v + w * w);
                found = 1;
            }

            if((wm & 12) != 0 && 0.5f * dyn < dist)
            {
                dist = 0.5f * dyn;
                ks = b57;
                ut = nhf_sqrt(u * u + w * w);
                found = 1;
            }

            if((wm & 32) != 0 && dz < dist)
            {
                dist = dz;
                ks = b57;
                ut = nhf_sqrt(u * u + v * v);
                found = 1;
            }
        }

        if((sm & 3) != 0 && 0.5f * dxn < dist)
        {
            dist = 0.5f * dxn;
            ks = b57;
            ut = nhf_sqrt(v * v + w * w);
            found = 1;
        }

        if((sm & 12) != 0 && 0.5f * dyn < dist)
        {
            dist = 0.5f * dyn;
            ks = b57;
            ut = nhf_sqrt(u * u + w * w);
            found = 1;
        }

        if(found == 1 && ks <= 0.0f)
            ks = tc[TC_E4];

        return found;
    }

    //  the wall-function cells, their wall, the production of k (nhflow_strain::wallf_update, Pk_update, Pk_b_update);
    //  the columns that are wet and were not (wetting_ini: a mark for nhk_twet)
    //  a: U, V, W, EV, EV0, PK, PK0 (out), PKB (out, -1 none), SGX, SGY, SGZ, DXP, DYP, DZP, DZN, WL, KS, TC, DXN, DYN, BED,
    //  TWD, TWK, TWU (out: dist, ks, ut); b: [24] flag4, [25] DF (1, 2 < 0), [26] the wall faces, [27] the faces at solids,
    //  [28] flagslice4, [29] wet, [30] WALLF (out), [31] the mark of the wetted columns (one byte), [32] WETN
    NHF_INL void nhk_tpk(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const device sfr *tc = F + P.a[17];
        const device nhf_u8 *f4 = B + P.a[24];

        if(k == 0 && B[P.a[28] + q] == 1 && B[P.a[32] + q] == 0 && B[P.a[29] + q] == 1)
            B[P.a[31]] = 1;

        if(f4[n] == 0)
            return;

        const int jdir = P.jdir;
        const nhf_tgeo G = nhf_tgeo_of(P, F, f4, i, j, k, P.a[8], P.a[9], P.a[10], P.a[11], P.a[12], P.a[13], P.a[14], P.a[15], P.a[16], tc);
        const device sfr *U = F + P.a[0];
        const device sfr *V = F + P.a[1];
        const device sfr *W = F + P.a[2];

        // the wall of the cell
        const sfr dxn = F[P.a[18] + i + P.mg];
        const sfr dyn = F[P.a[19] + j + P.mg];
        const sfr wl = G.wl;
        int sm = B[P.a[27] + n];

        if(P.a541 > 0.0f)
        {
            const sfr level = F[P.a[20] + q] + wl;
            const bool deep = wl > P.a541 * nhf_max(dxn, jdir == 1 ? dyn : 0.0f);
            const device nhf_u8 *fs4 = B + P.a[28];
            const device nhf_u8 *wt = B + P.a[29];
            const device sfr *bed = F + P.a[20];

            if(deep)
            {
                const int qm = q - P.jmax, qp = q + P.jmax;
                if(fs4[qm] == 1 && wt[qm] == 0 && bed[qm] > level)
                    sm |= 1;
                if(fs4[qp] == 1 && wt[qp] == 0 && bed[qp] > level)
                    sm |= 2;

                if(jdir == 1)
                {
                    if(fs4[q - 1] == 1 && wt[q - 1] == 0 && bed[q - 1] > level)
                        sm |= 4;
                    if(fs4[q + 1] == 1 && wt[q + 1] == 0 && bed[q + 1] > level)
                        sm |= 8;
                }
            }
        }

        sfr dist, ks, ut;
        const int wf = nhf_twall(B[P.a[26] + n], sm, B[P.a[25] + n], U[n], V[n], W[n], G.dzn, wl, dxn, dyn, G.ks, P.b57, tc, dist, ks, ut);

        B[P.a[30] + n] = wf == 1 ? 1 : 0;
        F[P.a[21] + n] = dist;
        F[P.a[22] + n] = ks;
        F[P.a[23] + n] = ut;

        // the production
        sfr gr[9];
        nhf_tgradu(U, V, W, G, jdir, tc, gr);

        sfr s11 = gr[0];
        sfr s22 = jdir == 1 ? gr[4] : 0.0f;
        sfr s33 = gr[8];
        sfr s12 = jdir == 1 ? (gr[1] + gr[3]) : 0.0f;
        sfr s13 = gr[2] + gr[6];
        sfr s23 = jdir == 1 ? (gr[5] + gr[7]) : 0.0f;

        if(nhf_ti(tc, TC_A561) == 1)
        {
            s11 = s22 = s33 = s12 = 0.0f;
            s13 = gr[2];
            s23 = jdir == 1 ? gr[5] : 0.0f;
        }

        const sfr ss = 2.0f * s11 * s11 + 2.0f * s22 * s22 + 2.0f * s33 * s33 + s12 * s12 + s13 * s13 + s23 * s23;
        F[P.a[6] + n] = F[P.a[4] + n] * ss;
        F[P.a[5] + n] = F[P.a[3] + n] * ss;

        if(P.a[7] >= 0)
        {
            sfr val = 0.0f;

            if(k == P.knoz - 1)
                val = tc[TC_BUOYC] * F[P.a[4] + n] * (tc[TC_BUOYT] / (G.dzn * wl));

            F[P.a[7] + n] = val;
        }
    }

    //  nhflow_rans_io::wetting_ini: a column that is wet and was not (WETN 0, wet 1) takes k and epsilon / omega of the mean
    //  of its wet neighbours that have k > 0 and epsilon / omega > 0, in its layers with DF > 0; one work item, the loop of
    //  the CPU (i, then j), so that a column sees the new values of the columns before it
    //  a: KIN, EPS, KN, EN; b: [4] WETN (0, 1, 2 for -1), [5] wet, [6] flagslice4, [7] flag4, [8] DF, [9] the mark of nhk_tpk
    NHF_INL void nhk_twet(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        if(g != 0 || B[P.a[9]] == 0)
            return;

        device sfr *K = F + P.a[0];
        device sfr *E = F + P.a[1];
        device sfr *KN = F + P.a[2];
        device sfr *EN = F + P.a[3];
        const device nhf_u8 *wn = B + P.a[4];
        const device nhf_u8 *wt = B + P.a[5];
        const device nhf_u8 *fs4 = B + P.a[6];
        const device nhf_u8 *f4 = B + P.a[7];
        const device nhf_u8 *df = B + P.a[8];
        const int nnb = P.jdir == 1 ? 4 : 2;

        for(int i = 0; i < P.knox; ++i)
            for(int j = 0; j < P.knoy; ++j)
            {
                const int q = nhf_s(P, i, j);

                if(fs4[q] == 0 || wn[q] != 0 || wt[q] != 1)
                    continue;

                for(int k = 0; k < P.knoz; ++k)
                {
                    const int n = nhf_c(P, i, j, k);

                    if(df[n] != 1)
                        continue;

                    sfr ksum = 0.0f, esum = 0.0f, cnt = 0.0f;

                    for(int m = 0; m < nnb; ++m)
                    {
                        const int nb = m == 0 ? n - P.sjk : (m == 1 ? n + P.sjk : (m == 2 ? n - P.kmax : n + P.kmax));
                        const int qb = m == 0 ? q - P.jmax : (m == 1 ? q + P.jmax : (m == 2 ? q - 1 : q + 1));

                        if(wt[qb] == 1 && f4[nb] == 1 && df[nb] == 1 && K[nb] > 0.0f && E[nb] > 0.0f)
                        {
                            ksum += K[nb];
                            esum += E[nb];
                            cnt += 1.0f;
                        }
                    }

                    if(cnt > 0.0f)
                    {
                        K[n] = ksum / cnt;
                        KN[n] = K[n];
                        E[n] = esum / cnt;
                        EN[n] = E[n];
                    }
                }
            }

        B[P.a[9]] = 0;
    }

    //  the value of a neighbour as the solver of the CPU starts from it: 0 in a cell of a dry column or a solid
    //  (nhflow_k*_bc: the identity rows), the field otherwise
    NHF_INL sfr nhf_tx0(const device sfr *X, const device nhf_u8 *f4, const device nhf_u8 *df, const device nhf_u8 *wt,
                        int m, int qm) {
        if(f4[m] == 1 && (df[m] != 1 || wt[qm] == 0))
            return 0.0f;

        return X[m];
    }

    //  the row of the k (c 0) or epsilon / omega (c 1) system of a cell (nhflow_kepsilon_IM1 / nhflow_komega_IM1::start_part
    //  0 and 1): clearrhs, the implicit first-order upwind convection (nhflow_scalar_ifou, advective), diff_scalar
    //  (nhflow_idiff, nhflow_idiff_2D), kinsource / epssource, timesource, the wall functions (bckomega_start,
    //  bckepsilon_start) and the boundary rows (bckin_matrix, bcomega_matrix, bcepsilon_matrix, wall_law_kin_diss)
    //  a: [0] KIN, [1] EPS, [2] KN / EN, [3] U, [4] V, [5] omegaF, [6] EV0, [7] VISC, [8] PK, [9] PK0, [10] PKB (-1 none),
    //  [11] SGX, [12] SGY, [13] SGZ, [14] SGXX, [15] DXP, [16] DXN, [17] DYP, [18] DYN, [19] DZP, [20] DZN, [21] WL,
    //  [22] TWD, [23] TWK; out: [24] >= 0 the rows into level 0 of the REEFMG hierarchy as nhk_dmat ([25] .. [31]), the
    //  right-hand side minus the row times X0, the wall values of epsilon / omega as identity rows; [24] < 0: [32] .. [38]
    //  M p .. b, [39] the right-hand side, the wall values with the weight 1e20 of the CPU; [40] X0 (out: the field the
    //  solver starts from); [41] c; b: [42] flag4, [43] DF, [44] wet, [45] WALLF; [46] TC, [47] TWU
    NHF_INL void nhk_tmat(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int f = nhf_f(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const int c = P.a[41];
        const device sfr *tc = F + P.a[46];
        const device nhf_u8 *f4 = B + P.a[42];
        const device nhf_u8 *df = B + P.a[43];
        const device nhf_u8 *wt = B + P.a[44];
        const device sfr *K = F + P.a[0];
        const device sfr *E = F + P.a[1];
        const device sfr *X = c == 0 ? K : E;
        const int ke = nhf_ti(tc, TC_MODEL) == 1 ? 1 : 0;

        const int sx = P.sjk, sy = P.kmax;
        const sfr y = P.ydir;
        sfr mp = 1.0f, mn = 0.0f, ms = 0.0f, mw = 0.0f, me = 0.0f, mt = 0.0f, mb = 0.0f, r = 0.0f;
        int wall = 0;  // c 1: the wall value of epsilon / omega
        sfr estar = 0.0f;
        const bool loop = f4[n] == 1;
        const bool act = loop && df[n] == 1 && wt[q] == 1;

        if(loop)
        {
            const sfr dxn = F[P.a[16] + i + P.mg], dyn = F[P.a[18] + j + P.mg], dzn = F[P.a[20] + k + P.mg];
            const sfr wl = F[P.a[21] + q];

            // the convection (nhflow_scalar_advec_CDS2 face velocities, advective form)
            {
                const device sfr *U = F + P.a[3];
                const device sfr *V = F + P.a[4];
                const device sfr *OM = F + P.a[5];
                sfr iv1 = 0.5f * (U[n] + U[n - sx]);
                sfr iv2 = 0.5f * (U[n] + U[n + sx]);
                sfr jv1 = 0.5f * (V[n] + V[n - sy]);
                sfr jv2 = 0.5f * (V[n] + V[n + sy]);
                const sfr kv1 = OM[f];
                const sfr kv2 = OM[f + 1];

                if(i > 0 && df[n - sx] == 2)
                    iv1 = 0.0f;

                if(i < P.knox - 1 && df[n + sx] == 2)
                    iv2 = 0.0f;

                if(j == 0 || df[n - sy] == 2)
                    jv1 = 0.0f;

                if(j == P.knoy - 1 || df[n + sy] == 2)
                    jv2 = 0.0f;

                const sfr up1 = nhf_max(iv1, 0.0f);
                const sfr um2 = nhf_min(iv2, 0.0f);
                const sfr vp1 = nhf_max(jv1, 0.0f);
                const sfr vm2 = nhf_min(jv2, 0.0f);
                const sfr wp1 = nhf_max(kv1, 0.0f);
                const sfr wm2 = nhf_min(kv2, 0.0f);
                const sfr dzc = dzn * (wl > tc[TC_E20] ? wl : tc[TC_P20]);

                mp = (up1 - um2) / dxn + ((vp1 - vm2) / dyn) * y + (wp1 - wm2) / dzc;
                ms = -up1 / dxn;
                mn = um2 / dxn;
                me = -vp1 / dyn * y;
                mw = vm2 / dyn * y;
                mb = -wp1 / dzc;
                mt = wm2 / dzc;
            }

            // the diffusion with nu + nu_t0 / sigma
            {
                const device sfr *vi = F + P.a[7];
                const device sfr *e0 = F + P.a[6];
                const sfr sig = c == 0 ? tc[TC_SIGK] : tc[TC_SIGE];
                const sfr dxpp = F[P.a[15] + i + P.mg], dxpm = F[P.a[15] + i - 1 + P.mg];
                const sfr dypp = F[P.a[17] + j + P.mg], dypm = F[P.a[17] + j - 1 + P.mg];
                const sfr dzpp = F[P.a[19] + k + P.mg], dzpm = F[P.a[19] + k - 1 + P.mg];
                const sfr dznm = F[P.a[20] + k - 1 + P.mg];
                const sfr sxb = F[P.a[11] + f], sxt = F[P.a[11] + f + 1];
                const sfr syb = F[P.a[12] + f], syt = F[P.a[12] + f + 1];
                const sfr sz = F[P.a[13] + q];
                const sfr sxx = F[P.a[14] + f];

                const sfr vIP = vi[n] + e0[n] / sig;
                const sfr vIM1 = 0.5f * (vIP + vi[n - sx] + e0[n - sx] / sig);
                const sfr vIP1 = 0.5f * (vIP + vi[n + sx] + e0[n + sx] / sig);
                const sfr vKM1 = 0.5f * (vIP + vi[n - 1] + e0[n - 1] / sig);
                const sfr vKP1 = 0.5f * (vIP + vi[n + 1] + e0[n + 1] / sig);

                if(P.jdir == 1)
                {
                    const sfr vJM1 = 0.5f * (vIP + vi[n - sy] + e0[n - sy] / sig);
                    const sfr vJP1 = 0.5f * (vIP + vi[n + sy] + e0[n + sy] / sig);
                    const sfr ax = 0.5f * (sxb + sxt);
                    const sfr ay = 0.5f * (syb + syt);
                    const sfr s2 = ax * ax + ay * ay + sz * sz;

                    mp += vIP1 / (dxn * dxpp) + vIM1 / (dxn * dxpm) + vJP1 / (dyn * dypp) * y + vJM1 / (dyn * dypm) * y + (vKP1 * s2) / (dzn * dzpp) + (vKM1 * s2) / (dzn * dzpm);

                    mn -= vIP1 / (dxpp * dxn);
                    ms -= vIM1 / (dxpm * dxn);
                    mw -= vJP1 / (dypp * dyn) * y;
                    me -= vJM1 / (dypm * dyn) * y;
                    mt -= (vKP1 * s2) / (dzpp * dzn) + vKP1 * sxx / (dzn + dznm);
                    mb -= (vKM1 * s2) / (dzpm * dzn) - vKM1 * sxx / (dzn + dznm);

                    r += vIP * 2.0f * 0.5f * (sxb + sxt) * (X[n + sx + 1] - X[n - sx + 1] - X[n + sx - 1] + X[n - sx - 1]) / ((dxpp + dxpm) * (dzn + dznm)) + vIP * 2.0f * 0.5f * (syb + syt) * (X[n + sy + 1] - X[n - sy + 1] - X[n + sy - 1] + X[n - sy - 1]) / ((dypp + dypm) * (dzn + dznm)) * y;
                }
                else
                {
                    const sfr s2 = sxb * sxb + syb * syb + sz * sz;

                    mp += vIP1 / (dxn * dxpp) + vIM1 / (dxn * dxpm) + (vKP1 * s2) / (dzn * dzpp) + (vKM1 * s2) / (dzn * dzpm);

                    mn -= vIP1 / (dxpp * dxn);
                    ms -= vIM1 / (dxpm * dxn);
                    mt -= (vKP1 * s2) / (dzpp * dzn) + vKP1 * sxx / (dzn + dznm);
                    mb -= (vKM1 * s2) / (dzpm * dzn) - vKM1 * sxx / (dzn + dznm);

                    r += vIP * 2.0f * 0.5f * (sxb + sxt) * (X[n + sx + 1] - X[n - sx + 1] - X[n + sx - 1] + X[n - sx - 1]) / ((dxpp + dxpm) * (dzn + dznm));
                }
            }

            // the sources
            const sfr kv = K[n];
            const sfr ev = E[n];
            const int wf = B[P.a[45] + n];

            if(c == 0)
            {
                if(wf == 0)
                {
                    if(ke == 1)
                        mp += nhf_max(ev, 0.0f) / (kv > tc[TC_E10] ? kv : tc[TC_E10]);
                    else
                        mp += tc[TC_CMU] * nhf_max(ev, 0.0f);

                    r += F[P.a[8] + n];
                }

                // buoyancy (A 566 1): a sink implicitly, a source explicitly
                if(P.a[10] >= 0)
                {
                    const sfr gb = -F[P.a[10] + n];

                    if(gb < 0.0f)
                        mp += -gb / nhf_max(kv, tc[TC_E10]);

                    if(gb > 0.0f)
                        r += gb;
                }
            }
            else
            {
                const sfr e0 = F[P.a[6] + n];
                const sfr pk0 = F[P.a[9] + n];
                const sfr ratio = nhf_max(ev, 0.0f) / (kv > tc[TC_E10] ? nhf_abs(kv) : tc[TC_P20]);

                if(ke == 1)
                {
                    mp += tc[TC_C2] * nhf_max(ev, 0.0f) / (kv > tc[TC_E10] ? nhf_abs(kv) : tc[TC_P20]);

                    const sfr kpos = nhf_max(kv, 0.0f);

                    if(ratio * e0 <= tc[TC_CMU] * kpos || e0 <= tc[TC_E20])
                        r += tc[TC_C1] * ratio * pk0;
                    else
                        r += tc[TC_C1] * tc[TC_CMU] * kpos * pk0 / e0;
                }
                else
                {
                    mp += tc[TC_C2] * nhf_max(ev, 0.0f);

                    if(ratio * e0 <= 1.0f || e0 <= tc[TC_E20])
                        r += tc[TC_C1] * ratio * pk0;
                    else
                        r += tc[TC_C1] * pk0 / e0;
                }
            }

            // the time term
            mp += 1.0f / P.dt;
            r += F[P.a[2] + n] / P.dt;

            // the wall function: the production of k (wall_law_kin); the wall value of epsilon / omega (wall_law_epsilon,
            // wall_law_omega) after the boundary rows
            const sfr dist = F[P.a[22] + n];
            const sfr ksw = F[P.a[23] + n];
            const sfr ut = F[P.a[47] + n];

            if(c == 0 && wf == 1)
            {
                sfr dd = dist;

                if(30.0f * dd < ksw)
                    dd = ksw / 30.0f;

                const sfr l = nhf_log(30.0f * (dd / ksw));
                const sfr up = 2.5f * (l > 1.0f ? l : 1.0f);
                const sfr tau = (ut * ut) / (up * up);

                r += (tau * ut) / dd;
            }

            // the boundary rows: zero gradient at walls, solids and ghost cells (implicit)
            if(df[n] == 1)
            {
                if(f4[n - sx] == 0 || df[n - sx] == 2)
                {
                    mp += ms;
                    ms = 0.0f;
                }
                if(f4[n + sx] == 0 || df[n + sx] == 2)
                {
                    mp += mn;
                    mn = 0.0f;
                }
                if(P.jdir == 1 && (f4[n - sy] == 0 || df[n - sy] == 2))
                {
                    mp += me;
                    me = 0.0f;
                }
                if(P.jdir == 1 && (f4[n + sy] == 0 || df[n + sy] == 2))
                {
                    mp += mw;
                    mw = 0.0f;
                }
                if(f4[n - 1] == 0 || df[n - 1] == 2)
                {
                    mp += mb;
                    mb = 0.0f;
                }
                if(f4[n + 1] == 0 || df[n + 1] == 2)
                {
                    mp += mt;
                    mt = 0.0f;
                }
            }

            // the wet/dry front: zero gradient towards a dry column
            if(df[n] == 1 && wt[q] == 1)
            {
                if(f4[n - sx] == 1 && df[n - sx] == 1 && wt[q - P.jmax] == 0)
                {
                    mp += ms;
                    ms = 0.0f;
                }
                if(f4[n + sx] == 1 && df[n + sx] == 1 && wt[q + P.jmax] == 0)
                {
                    mp += mn;
                    mn = 0.0f;
                }
                if(P.jdir == 1 && f4[n - sy] == 1 && df[n - sy] == 1 && wt[q - 1] == 0)
                {
                    mp += me;
                    me = 0.0f;
                }
                if(P.jdir == 1 && f4[n + sy] == 1 && df[n + sy] == 1 && wt[q + 1] == 0)
                {
                    mp += mw;
                    mw = 0.0f;
                }
            }

            // a dry column or a solid: the identity, 0
            if(!act)
            {
                mp = 1.0f;
                mn = ms = mw = me = mt = mb = 0.0f;
                r = 0.0f;
            }

            // the implicit dissipation of the wall function of k with k* of the cell's own equation (nhflow_wall_kstar)
            if(c == 0 && act && wf == 1)
            {
                sfr dd = dist;

                if(30.0f * dd < ksw)
                    dd = ksw / 30.0f;

                const sfr l = nhf_log(30.0f * (dd / ksw));
                const sfr up = 2.5f * (l > 1.0f ? l : 1.0f);
                const sfr cw = tc[TC_CM75] * up / dd;

                const sfr R = r - mn * nhf_tx0(K, f4, df, wt, n + sx, q + P.jmax) - ms * nhf_tx0(K, f4, df, wt, n - sx, q - P.jmax) - mw * nhf_tx0(K, f4, df, wt, n + sy, q + 1) - me * nhf_tx0(K, f4, df, wt, n - sy, q - 1) - mt * nhf_tx0(K, f4, df, wt, n + 1, q) - mb * nhf_tx0(K, f4, df, wt, n - 1, q);
                const sfr a = mp > 0.0f ? mp : 0.0f;
                sfr kstar;

                if(R <= 0.0f || cw <= 0.0f)
                    kstar = kv > 0.0f ? kv : 0.0f;
                else
                {
                    sfr s = nhf_cbrt(R / cw);

                    if(a > 0.0f)
                        s = nhf_min(s, nhf_sqrt(R / a));

                    for(int it = 0; it < 30; ++it)
                    {
                        const sfr fs = (cw * s + a) * s * s - R;
                        const sfr dfs = (3.0f * cw * s + 2.0f * a) * s;

                        if(dfs <= 0.0f)
                            break;

                        const sfr ds = fs / dfs;
                        s -= ds;

                        if(nhf_abs(ds) <= tc[TC_E10] * s)
                            break;
                    }

                    kstar = s > 0.0f ? s * s : 0.0f;
                }

                mp += cw * nhf_sqrt(kstar);
            }

            // the wall value of epsilon / omega (dist > 0)
            if(c == 1 && wf == 1 && dist > 0.0f)
            {
                const sfr kp = nhf_max(kv, 0.0f);

                if(ke == 1)
                    estar = (tc[TC_CM75] * nhf_pow(kp, 1.5f)) / (tc[TC_KAPPA] * dist);
                else
                    estar = nhf_pow(kp, 0.5f) / (tc[TC_KAPPA] * dist * tc[TC_CM25]);

                wall = 1;
            }
        }

        // the field the solver starts from
        if(loop)
            F[P.a[40] + n] = act ? X[n] : 0.0f;

        if(P.a[24] >= 0)
        {
            device float *G = (device float *)(B + P.a[24]);
            const int rr = k * P.a[29] + (i + 1) * P.a[30] + ((i + j) & 1) * P.a[31] + ((j + 1) >> 1);
            const int st = P.a[26];
            device float *R = G + P.a[25] + rr;
            const bool on = act || (wall == 1 && loop);

            if(wall == 1)
            {
                mp = 1.0f;
                mn = ms = mw = me = mt = mb = 0.0f;
                r = estar;
            }

            // the right-hand side of the increment over X0
            sfr ax = 0.0f;

            if(on)
                ax = mp * (act ? X[n] : 0.0f) + mn * nhf_tx0(X, f4, df, wt, n + sx, q + P.jmax) + ms * nhf_tx0(X, f4, df, wt, n - sx, q - P.jmax) + mw * nhf_tx0(X, f4, df, wt, n + sy, q + 1) + me * nhf_tx0(X, f4, df, wt, n - sy, q - 1) + mt * nhf_tx0(X, f4, df, wt, n + 1, q) + mb * nhf_tx0(X, f4, df, wt, n - 1, q);

            R[0] = float(on ? mp : 1.0f);
            R[st] = float(on ? mn : 0.0f);
            R[2 * st] = float(on ? ms : 0.0f);
            R[3 * st] = float(on ? mw : 0.0f);
            R[4 * st] = float(on ? me : 0.0f);
            R[5 * st] = float(on ? mt : 0.0f);
            R[6 * st] = float(on ? mb : 0.0f);
            G[P.a[27] + rr] = on ? float(r - ax) : 0.0f;
            B[P.a[24] + P.a[28] + rr] = on ? 1 : 0;
            return;
        }

        if(!loop)
            return;

        if(wall == 1)
        {
            mp += tc[TC_P20];
            r += estar * tc[TC_P20];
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

    //  after the solve: c 0 k = max(X, 0); c 1 epsilon / omega = X, the free-surface value (epsfsf, A 567), the
    //  length-scale limit (length_limit) and WETN of the columns
    //  a: [0] X (the solution), [1] KIN, [2] EPS, [3] WL, [4] ZP, [5] WDS (-1 none), [6] TC, [7] c; b: [8] flag4, [9] DF,
    //  [10] wet, [11] flagslice4, [12] WETN
    NHF_INL void nhk_tpost(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const int c = P.a[7];
        const device sfr *tc = F + P.a[6];
        const device nhf_u8 *df = B + P.a[9];

        if(c == 1 && k == 0 && B[P.a[11] + q] == 1)
            B[P.a[12] + q] = B[P.a[10] + q];

        if(B[P.a[8] + n] == 0)
            return;

        if(c == 0)
        {
            F[P.a[1] + n] = nhf_max(F[P.a[0] + n], 0.0f);
            return;
        }

        const sfr kv = F[P.a[1] + n];
        const sfr wl = F[P.a[3] + q];
        const int ke = nhf_ti(tc, TC_MODEL) == 1 ? 1 : 0;
        const int a567 = nhf_ti(tc, TC_A567);
        sfr e = F[P.a[0] + n];

        // the free-surface value: a lower bound
        const sfr ka = nhf_abs(kv);
        const sfr kf = ke == 1 ? 2.5f * tc[TC_CM75] * nhf_pow(ka, 1.5f) : 2.5f * tc[TC_CM25N] * nhf_pow(ka, 0.5f);

        if(a567 == 5 && k == P.knoz - 1 && B[P.a[11] + q] == 1 && df[n] == 1)
        {
            const sfr ly = tc[TC_T37] * wl;
            const sfr wds = F[P.a[5] + n];
            const sfr inv = (ly > tc[TC_E20] ? 1.0f / ly : tc[TC_P20]) + (wds < tc[TC_P19] ? 1.0f / nhf_max(wds, tc[TC_E20]) : 0.0f);

            e = nhf_max(e, kf * inv);
        }

        if(a567 == 4 && df[n] == 1)
        {
            const sfr yy = tc[TC_T37] + (1.0f - F[P.a[4] + k + P.mg]) * nhf_max(wl, 0.0f);

            e = nhf_max(e, kf / (yy > tc[TC_E20] ? yy : tc[TC_E20]));
        }

        if(a567 >= 1 && a567 <= 3 && k == P.knoz - 1 && B[P.a[11] + q] == 1 && df[n] == 1)
        {
            sfr ly;

            if(ke == 1)
                ly = a567 == 2 ? tc[TC_T37] : tc[TC_T37] * wl;
            else
                ly = a567 == 3 ? tc[TC_T37] * wl : tc[TC_T37];

            e = nhf_max(e, kf / (ly > tc[TC_E20] ? ly : tc[TC_E20]));
        }

        // the length-scale limit l <= kappa h
        if(B[P.a[10] + q] == 1 && df[n] == 1 && kv > 0.0f && wl > tc[TC_E6])
        {
            const sfr lmax = tc[TC_KAPPA] * wl;

            if(ke == 1)
                e = nhf_max(e, tc[TC_CM75] * nhf_pow(kv, 1.5f) / lmax);
            else
                e = nhf_max(e, nhf_sqrt(kv) / (tc[TC_CM25] * lmax));
        }

        F[P.a[2] + n] = e;
    }

    //  3 x 3: C = A B
    NHF_INL void nhf_tmul3(const thread sfr *A, const thread sfr *Bm, thread sfr *C) {
        for(int a = 0; a < 3; ++a)
            for(int b = 0; b < 3; ++b)
            {
                sfr s = 0.0f;
                for(int c = 0; c < 3; ++c)
                    s += A[3 * a + c] * Bm[3 * c + b];
                C[3 * a + b] = s;
            }
    }

    //  the eddy viscosity (nhflow_kepsilon_func / nhflow_komega_func::eddyvisc): EV0 with the limiters of A 564 (the SST
    //  F2 with the wall distance of sst_walldist) and the URANS filter, EV with the stabilisation of A 565; EARSM (A 559 1):
    //  EV0 = EV and the extra stresses TQ instead
    //  a: [0] KIN, [1] EPS, [2] U, [3] V, [4] W, [5] VISC, [6] EV (out), [7] EV0 (out), [8] SGX, [9] SGY, [10] SGZ, [11] DXP,
    //  [12] DYP, [13] DZP, [14] DXN, [15] DYN, [16] DZN, [17] WL, [18] BED, [19] ZP, [20] ZN, [21] KS, [22] SOLID, [23] WDH
    //  (-1 none), [24] TWD, [25] TQ (-1 none; six arrays of n cells), [26] TC, [27] the cells per array of TQ; b: [28] flag4,
    //  [29] DF, [30] wet, [31] WALLF
    NHF_INL void nhk_tev(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const device sfr *tc = F + P.a[26];
        const device nhf_u8 *f4 = B + P.a[28];
        const device nhf_u8 *df = B + P.a[29];

        if(f4[n] == 0)
            return;

        const int jdir = P.jdir;
        const int ke = nhf_ti(tc, TC_MODEL) == 1 ? 1 : 0;
        const int a564 = nhf_ti(tc, TC_A564);
        const int urans = nhf_ti(tc, TC_URANS);
        const nhf_tgeo G = nhf_tgeo_of(P, F, f4, i, j, k, P.a[8], P.a[9], P.a[10], P.a[11], P.a[12], P.a[13], P.a[16], P.a[17], P.a[21], tc);
        const sfr wl = G.wl;
        const sfr kin = F[P.a[0] + n];
        const sfr eps = F[P.a[1] + n];
        const sfr visc = F[P.a[5] + n];

        sfr gr[9];
        nhf_tgradu(F + P.a[2], F + P.a[3], F + P.a[4], G, jdir, tc, gr);

        // the filter width of URANS
        sfr dxm = 1.0f;

        if(urans == 1)
        {
            const sfr dxn = F[P.a[14] + i + P.mg], dyn = F[P.a[15] + j + P.mg];

            if(jdir == 0)
                dxm = nhf_pow(dxn * G.dzn * wl, 0.5f);
            else
                dxm = nhf_pow(dxn * dyn * G.dzn * wl, tc[TC_THIRD]);
        }

        // EARSM (A 559 1, k-omega)
        if(nhf_ti(tc, TC_A559) > 0)
        {
            device sfr *TQ = F + P.a[25];
            const int nc = P.a[27];

            for(int m = 0; m < 6; ++m)
                TQ[m * nc + n] = 0.0f;

            const sfr kval = nhf_max(kin, 0.0f);
            const sfr wval = eps;

            if(B[P.a[30] + q] == 0 || df[n] == 2 || wval < tc[TC_E20] || kval < tc[TC_E20])
            {
                F[P.a[6] + n] = tc[TC_E4] * visc;
                F[P.a[7] + n] = F[P.a[6] + n];
                return;
            }

            const sfr c1 = tc[TC_EC1];
            const sfr cmu = tc[TC_CMU];
            sfr tau = nhf_max(1.0f / (cmu * wval), 6.0f * nhf_sqrt(visc / (cmu * kval * wval)));

            // single precision: tau |grad u| at most 1e4. With omega near 0 (a start from rest) tau |grad u| reaches 1e10 and
            // the invariants of the cubic for N (up to the 6th power of it) overflow; nu_t = -b1 k tau / 2 and the extra
            // anisotropy go to their limits for tau |grad u| >> 1 (b1 ~ 1 / (tau |S|)), so the bound does not change them
            if(sizeof(sfr) == 4)
            {
                sfr gm = 0.0f;
                for(int m = 0; m < 9; ++m)
                    gm += gr[m] * gr[m];
                gm = nhf_sqrt(gm);

                if(tau * gm > 1.0e4f)
                    tau = 1.0e4f / gm;
            }

            sfr S[9], O[9], S2[9], O2[9], SO[9], OS[9], SO2[9], O2S[9], OSO2[9], O2SO[9];

            for(int a = 0; a < 3; ++a)
                for(int b = 0; b < 3; ++b)
                {
                    S[3 * a + b] = 0.5f * tau * (gr[3 * a + b] + gr[3 * b + a]);
                    O[3 * a + b] = 0.5f * tau * (gr[3 * a + b] - gr[3 * b + a]);
                }

            const sfr trS = (S[0] + S[4] + S[8]) / 3.0f;
            S[0] -= trS;
            S[4] -= trS;
            S[8] -= trS;

            nhf_tmul3(S, S, S2);
            nhf_tmul3(O, O, O2);
            nhf_tmul3(S, O, SO);
            nhf_tmul3(O, S, OS);
            nhf_tmul3(S, O2, SO2);
            nhf_tmul3(O2, S, O2S);
            nhf_tmul3(O, SO2, OSO2);
            nhf_tmul3(O2S, O, O2SO);

            sfr IIS = 0.0f, IIO = 0.0f, IV = 0.0f, V5 = 0.0f;
            for(int a = 0; a < 3; ++a)
            {
                IIS += S2[3 * a + a];
                IIO += O2[3 * a + a];
                IV += SO2[3 * a + a];
                for(int b = 0; b < 3; ++b)
                    V5 += S2[3 * a + b] * O2[3 * b + a];
            }

            const sfr P1 = (c1 * c1 / 27.0f + tc[TC_E045] * IIS - tc[TC_TWO3] * IIO) * c1;
            const sfr P2 = P1 * P1 - nhf_pow(c1 * c1 / 9.0f + tc[TC_E09] * IIS + tc[TC_TWO3] * IIO, 3.0f);
            sfr N;

            if(P2 >= 0.0f)
                N = c1 / 3.0f + nhf_cbrt(P1 + nhf_sqrt(P2)) + nhf_cbrt(P1 - nhf_sqrt(P2));
            else
            {
                const sfr arg = nhf_max(-1.0f, nhf_min(1.0f, P1 / nhf_sqrt(P1 * P1 - P2)));
                N = c1 / 3.0f + 2.0f * nhf_pow(P1 * P1 - P2, tc[TC_SIXTH]) * nhf_cos(nhf_acos(arg) / 3.0f);
            }

            const sfr D = 20.0f * nhf_pow(N, 4.0f) * (N - 0.5f * c1) - IIO * (10.0f * N * N * N + 15.0f * c1 * N * N) + 10.0f * c1 * IIO * IIO;

            if(nhf_abs(D) > tc[TC_E12])
                N += 162.0f * (IV * IV + (V5 - 0.5f * IIS * IIO) * N * N) / D;

            N = nhf_max(N, c1 / 3.0f);

            const sfr Q = tc[TC_FIVE6] * (N * N - 2.0f * IIO) * (2.0f * N * N - IIO);
            const sfr b1 = -N * (2.0f * N * N - IIO) / Q;
            const sfr b3 = -12.0f * IV / (N * Q);
            const sfr b4 = -2.0f * (N * N - 2.0f * IIO) / Q;
            const sfr b6 = -6.0f * N / Q;
            const sfr b9 = 6.0f / Q;

            sfr T[9];
            for(int a = 0; a < 3; ++a)
                for(int b = 0; b < 3; ++b)
                {
                    const sfr del = (a == b) ? 1.0f : 0.0f;
                    const int m = 3 * a + b;

                    T[m] = b3 * (O2[m] - IIO * del / 3.0f) + b4 * (SO[m] - OS[m]) + b6 * (SO2[m] + O2S[m] - IIO * S[m] - tc[TC_TWO3] * IV * del) + b9 * (OSO2[m] - O2SO[m]);
                }

            sfr ev = -0.5f * b1 * kval * tau;
            sfr kf = kval;

            if(urans == 1)
            {
                const sfr fu = nhf_min(1.0f, dxm * tc[TC_A568] * cmu * wval / nhf_sqrt(kval));
                ev *= fu;
                kf *= fu;
            }

            F[P.a[6] + n] = nhf_max(ev, tc[TC_E4] * visc);
            F[P.a[7] + n] = F[P.a[6] + n];

            TQ[n] = -kf * T[0];
            TQ[nc + n] = -kf * T[4];
            TQ[2 * nc + n] = -kf * T[8];
            TQ[3 * nc + n] = -kf * T[1];
            TQ[4 * nc + n] = -kf * T[2];
            TQ[5 * nc + n] = -kf * T[5];
            return;
        }

        const sfr kval = nhf_max(kin, 0.0f);
        const sfr Sval = nhf_ti(tc, TC_A561) == 1 ? nhf_tstrainv(gr, jdir) : nhf_tstrain(gr, jdir);
        const sfr cmu = tc[TC_CMU];
        sfr ev;

        if(ke == 1)
            ev = eps > tc[TC_E20] ? cmu * kval * kval / eps : 0.0f;
        else
            ev = eps > tc[TC_E20] ? kval / eps : 0.0f;

        if(a564 == 1)
            ev = nhf_min(ev, tc[TC_T31] * kval / (Sval > tc[TC_E20] ? Sval : tc[TC_E20]));

        if(a564 == 2 && eps > tc[TC_E20])
        {
            const sfr wv = ke == 1 ? eps / (cmu * (kval > tc[TC_E20] ? kval : tc[TC_E20])) : eps;
            const sfr a1 = tc[TC_SSTA1];

            // the wall distance (sst_walldist)
            const sfr zp = F[P.a[19] + k + P.mg] * wl + F[P.a[18] + q];
            sfr yw = zp - F[P.a[18] + q];

            if(F[P.a[22] + n] > 0.0f)
                yw = nhf_min(yw, F[P.a[22] + n]);

            if(P.a[23] >= 0)
                yw = nhf_min(yw, F[P.a[23] + n]);

            if(nhf_ti(tc, TC_A519) == 2)
                for(int kk = k; kk < P.knoz - 1; ++kk)
                {
                    const int m = nhf_c(P, i, j, kk);

                    if(f4[m + 1] == 0 || df[m + 1] == 2)
                    {
                        const sfr ztop = F[P.a[20] + kk + 1 + P.mg] * wl + F[P.a[18] + q];
                        yw = nhf_min(yw, ztop - zp);
                        break;
                    }
                }

            if(B[P.a[31] + n] == 1)
                yw = nhf_min(yw, F[P.a[24] + n]);

            yw = nhf_max(yw, tc[TC_E10]);

            // F2
            const sfr kf2 = nhf_max(kval, 0.0f);
            const sfr wf2 = nhf_max(wv, tc[TC_E20]);
            sfr arg2 = nhf_max(2.0f * nhf_sqrt(kf2) / (cmu * wf2 * yw), 500.0f * visc / (yw * yw * wf2));
            arg2 = nhf_min(arg2, 25.0f);
            const sfr F2 = nhf_tanh(arg2 * arg2);

            sfr den = a1 * wv;
            const sfr sLim = F2 * Sval;
            const sfr rLim = (a1 / tc[TC_T31]) * Sval;
            if(sLim > den)
                den = sLim;
            if(rLim > den)
                den = rLim;

            ev = a1 * kval / (den > tc[TC_E20] ? den : tc[TC_E20]);
        }

        if(urans == 1)
        {
            sfr fu;

            if(ke == 1)
                fu = nhf_min(1.0f, dxm * tc[TC_A568] * eps / nhf_pow(kin > tc[TC_E20] ? kin : tc[TC_P20], 1.5f));
            else
                fu = nhf_min(1.0f, dxm * tc[TC_A568] * cmu * eps / nhf_pow(kin > tc[TC_E20] ? kin : tc[TC_P20], 0.5f));

            ev *= fu;
        }

        const sfr e0 = nhf_max(ev, tc[TC_E4] * visc);
        F[P.a[7] + n] = e0;

        sfr e1 = e0;

        if(nhf_ti(tc, TC_A565) == 1)
        {
            const sfr s = nhf_tstrain(gr, jdir);
            const sfr s2 = s * s;

            if(s2 > tc[TC_E20])
            {
                const sfr r = nhf_trot(gr, jdir);
                const sfr q2 = r * r;

                if(ke == 1)
                    e1 = nhf_min(e0, cmu * nhf_max(kin * kin / (eps > tc[TC_E20] ? eps : tc[TC_P20]), 0.0f) * (tc[TC_C1] * q2) / (tc[TC_T42] * tc[TC_C2] * s2));
                else
                    e1 = nhf_min(e0, nhf_max(kin / (eps > tc[TC_E20] ? eps : tc[TC_P20]), 0.0f) * (cmu * tc[TC_C1] * q2) / (tc[TC_T42] * tc[TC_C2] * s2));
            }
        }

        F[P.a[6] + n] = e1;
    }

    //  the relaxation zones (turb_relax_nhflow, the factor of the cell: the CPU routine on a field of ones) on k, epsilon (k-
    //  epsilon) and the eddy viscosities; then the values of the time level KN = k, EN = epsilon / omega
    //  a: [0] the factors (-1 no zones), [1] KIN, [2] EPS, [3] EV, [4] EV0, [5] KN, [6] EN, [7] 1 the factor on EPS; b: [8] flag4
    NHF_INL void nhk_trelax(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);

        if(P.a[0] >= 0)
        {
            const sfr fa = F[P.a[0] + n];
            F[P.a[1] + n] = fa * F[P.a[1] + n];
            F[P.a[3] + n] = fa * F[P.a[3] + n];
            F[P.a[4] + n] = fa * F[P.a[4] + n];

            if(P.a[7] == 1)
                F[P.a[2] + n] = fa * F[P.a[2] + n];
        }

        if(B[P.a[8] + n] == 0)
            return;

        F[P.a[5] + n] = F[P.a[1] + n];
        F[P.a[6] + n] = F[P.a[2] + n];
    }

    //  the HLES split (nhflow_strain::hles_update, A 561): the horizontal eddy viscosity
    //  a: [0] U, [1] V, [2] EV, [3] EVH (out), [4] SGX, [5] SGY, [6] SGZ, [7] DXP, [8] DYP, [9] DZP, [10] DZN, [11] WL, [12] KS,
    //  [13] DXN, [14] DYN, [15] TC; b: [16] flag4, [17] DF, [18] wet
    NHF_INL void nhk_thles(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const device sfr *tc = F + P.a[15];
        const device nhf_u8 *f4 = B + P.a[16];

        if(f4[n] == 0)
            return;

        sfr nusgs = 0.0f;

        if(B[P.a[18] + q] == 1 && B[P.a[17] + n] == 1)
        {
            const nhf_tgeo G = nhf_tgeo_of(P, F, f4, i, j, k, P.a[4], P.a[5], P.a[6], P.a[7], P.a[8], P.a[9], P.a[10], P.a[11], P.a[12], tc);
            const device sfr *U = F + P.a[0];
            const device sfr *V = F + P.a[1];
            const sfr dxn = F[P.a[13] + i + P.mg];
            const sfr sh11 = nhf_tg(U, G, 0, 1, tc);
            sfr sh22 = 0.0f;
            sfr sh12 = 0.0f;
            sfr dh2 = dxn * dxn;

            if(P.jdir == 1)
            {
                sh22 = nhf_tg(V, G, 1, 1, tc);
                sh12 = nhf_tg(U, G, 1, 1, tc) + nhf_tg(V, G, 0, 1, tc);
                dh2 = dxn * F[P.a[14] + j + P.mg];
            }

            const sfr Sh = nhf_sqrt(2.0f * sh11 * sh11 + 2.0f * sh22 * sh22 + sh12 * sh12);

            nusgs = tc[TC_CS] * tc[TC_CS] * dh2 * Sh;
        }

        if(nhf_ti(tc, TC_A561) == 1)
            F[P.a[3] + n] = F[P.a[2] + n] + nusgs + tc[TC_NUB];
        else
            F[P.a[3] + n] = nusgs + tc[TC_NUB];

        if(B[P.a[17] + n] == 2)
            F[P.a[3] + n] = 0.0f;
    }

    //  QCR (nhflow_strain::qcr_update, A 563): the extra stresses, lagged by one step
    //  a: [0] U, [1] V, [2] W, [3] EV, [4] TQ (out, six arrays), [5] SGX, [6] SGY, [7] SGZ, [8] DXP, [9] DYP, [10] DZP, [11] DZN,
    //  [12] WL, [13] KS, [14] TC, [15] the cells per array of TQ; b: [16] flag4, [17] DF, [18] wet
    NHF_INL void nhk_tqcr(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I) {
        const int k = g % P.nk + P.k0;
        const int j = (g / P.nk) % P.nj + P.j0;
        const int i = g / (P.nk * P.nj) + P.i0;
        const int n = nhf_c(P, i, j, k);
        const int q = nhf_s(P, i, j);
        const device sfr *tc = F + P.a[14];
        const device nhf_u8 *f4 = B + P.a[16];
        device sfr *TQ = F + P.a[4];
        const int nc = P.a[15];

        if(f4[n] == 0)
            return;

        for(int m = 0; m < 6; ++m)
            TQ[m * nc + n] = 0.0f;

        if(B[P.a[18] + q] == 0 || B[P.a[17] + n] == 2)
            return;

        const nhf_tgeo G = nhf_tgeo_of(P, F, f4, i, j, k, P.a[5], P.a[6], P.a[7], P.a[8], P.a[9], P.a[10], P.a[11], P.a[12], P.a[13], tc);
        sfr gr[9];
        nhf_tgradu(F + P.a[0], F + P.a[1], F + P.a[2], G, P.jdir, tc, gr);

        sfr gn = 0.0f;
        for(int m = 0; m < 9; ++m)
            gn += gr[m] * gr[m];

        gn = nhf_sqrt(gn);

        if(gn < tc[TC_E10])
            return;

        const sfr nut = F[P.a[3] + n];
        sfr tau[9], O[9], dt[9];

        for(int a = 0; a < 3; ++a)
            for(int b = 0; b < 3; ++b)
            {
                tau[3 * a + b] = nut * (gr[3 * a + b] + gr[3 * b + a]);
                O[3 * a + b] = (gr[3 * a + b] - gr[3 * b + a]) / gn;
            }

        for(int a = 0; a < 3; ++a)
            for(int b = 0; b < 3; ++b)
            {
                sfr s = 0.0f;
                for(int c = 0; c < 3; ++c)
                    s += O[3 * a + c] * tau[3 * b + c] + O[3 * b + c] * tau[3 * a + c];

                dt[3 * a + b] = -tc[TC_A563] * s;
            }

        TQ[n] = dt[0];
        TQ[nc + n] = dt[4];
        TQ[2 * nc + n] = dt[8];
        TQ[3 * nc + n] = dt[1];
        TQ[4 * nc + n] = dt[2];
        TQ[5 * nc + n] = dt[5];
    }

)

#endif
