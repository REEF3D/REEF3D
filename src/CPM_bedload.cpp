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

#include "CPM.h"
#include "bedshear.h"
#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"
#include "sediment_fdm.h"
#include "turbulence.h"
#include <algorithm>
#include <vector>

/*--------------------------------------------------------------------
sub-grid bedload layer (Q 58 1, S 10 1)

The bedload layer is a few grains thick, far below the grid scale. The parcels of the
layer are not moved by the resolved drag and the grid-limited step, but by a sub-grid
closure for each bed column, while they still carry the sediment mass (bed evolution,
grading, slopes and exchange with the suspension follow from the parcels):

  Shields vector of a grain d in a bed column, with the bed slope (gravity along the bed):
      theta = tau_b/((rho_s-rho_f) g d) - theta_c,d/mu_s grad(z_b)
      tau_b       : bed shear stress, log law at the first fluid cell at least 0.5 h above the bed
                    (distance from the bed level set, ks = S 21 d50); Q 68 1: at least 0.3 rho k
      theta_c,d   : Q 60 (d/d50)^(-0.8)  (hiding of the small grains, equal mobility tendency)
                    graded sediment (S 51): Q 60 times the hiding and exposure factor of Wu, Wang & Jia
                    (2000) with the composition of the surface of the column (S 54, S 55)
      mu_s        : static friction Q 36
      the slope term is limited to tan(beta) = 0.9 mu_s: without flow the layer stays at rest,
      slopes beyond the angle of repose avalanche through the packed-bed stress
      grad(z_b)   : central difference over the two neighbour columns. It does not see a bed level that
                    alternates from column to column, and the pickup and deposition of whole parcels
                    make one: 1.2 mm rms on 5 mm cells after 40 min near the threshold (validation 55).
                    Q 90 1: the difference to the column the bed shear stress points to. A grain on a
                    high column descends to the next one and is picked up sooner, a grain in a low
                    column has to climb and is picked up later

  grain velocity (Fernandez Luque & van Beek 1976):
      u_b = Q 59 sqrt(R g d) (sqrt|theta| - 0.7 sqrt(theta_c,d)),  along theta

  moving volume per bed area at equilibrium (Bagnold 1956: the moving grains carry the excess
  shear stress with the dynamic friction mu_d = mu_s):
      V_m* = (|theta| - theta_c,d) d/mu_s

  pickup and deposition (Einstein 1950): a grain is picked up from the exposed top layer, travels
  a hop of length L (exponential distribution, mean Q 62 d) with u_b and is deposited on the
  bed; a grain in a column below the threshold is deposited at once. Pickup rate per bed area
      E = V_m* u_b/L     ->  equilibrium V_m = V_m*,  q = V_m* u_b,
  out of equilibrium the transport adapts over the hop length L. With Q 59 = 6.5, mu_s = 0.63
  the equilibrium rate follows Meyer-Peter & Mueller within 8 % for 0.06 < theta < 0.5
  (Wong & Parker 2006: Q 59 = 3.2).

  The exposed grains of a column (exposure_update) share the pickup of the column by their
  share of the bed area, expo V_parcel/(theta_0 d). A parcel holds many grains, a column holds
  a fraction of a parcel at the equilibrium: the pickup is accumulated per column and a parcel
  is picked up when the accumulated volume reaches the parcel volume.

  Q 58 2, pickup into the suspension: where u* > w_s (Bagnold's criterion), parcels of the
  bedload layer are released into the resolved flow 0.5 h above the bed with the van Rijn (1984)
  reference concentration,
      E_s = w_s c_a,   c_a = 0.015 d50 T^1.5/(a D*^0.3),  a = 0.5 h,  T = theta/theta_c - 1
  the resolved suspension (drag, settling, turbulent dispersion Q 52) brings them back to the bed.

The flow moves the bed through the layer only:
  - the exposed grains are fully sheltered (fluid at rest at the grain level, Q 57 off), grains
    resting within one cell above the bed level see no resolved flow and no turbulent dispersion;
    moving grains near the bed (settling, avalanches) see the resolved flow reduced as delta/h
  - the jumps of the layer parcels (pickup, hops, deposition) bypass the grid-limited step and
    are placed into the first cell with free volume (capacity as in the grid-limited step)
  - bed surfaces (CPM_bedchange.cpp): the layer uses a single valued bed level per column from the
    resting parcels of the top cells (no staircase of the iso-surface); the fluid sees this level
    relaxed in time (Q 63, 10 s), so that single parcels moving in and out of the top cells do not
    switch fluid cells on and off; the parcels keep the iso-surface of the solid fraction for
    exposure, the near-bed closure, the pressure and their own forcing inside the bed
--------------------------------------------------------------------*/

// bed column of a position: periodic sides wrap, beyond the local domain the edge column
void CPM::bedload_column(lexer *p, double x, double y, int &ic, int &jc, int q)
{
    if(perx == 1)
    {
        double Lx = p->global_xmax - p->global_xmin;
        if(x >= p->global_xmax)
            x -= Lx;
        if(x < p->global_xmin)
            x += Lx;
    }

    if(pery == 1)
    {
        double Ly = p->global_ymax - p->global_ymin;
        if(y >= p->global_ymax)
            y -= Ly;
        if(y < p->global_ymin)
            y += Ly;
    }

    ic = MAX(0, MIN(p->knox - 1, pci(p, q, x)));
    jc = p->j_dir == 1 ? MAX(0, MIN(p->knoy - 1, pcj(p, q, y))) : 0;
}

// bed shear stress vector and bed slope per column
//   log law of the wall at the centre of the first fluid cell at least 0.5 h above the bed, with the distance
//   from the wall of the fluid's wall law (Q 79 1) or from the topo level set (Q 79 0); the linear
//   interpolation towards the solid cells below must not be used
void CPM::bedload_columns(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s)
{
    // the bed shear stress of the column, shared with the Eulerian bed shear stress S 16 10 (bedshear::column_tau):
    // log law at the first cell centre at least half a cell above the bed level set, or Q 66 cells above the bed,
    // the distance measured from the face under the first fluid cell (Q 79 1: the wall of the fluid's k-omega wall
    // law; Q 79 0: from the bed level set); Q 68 1: max(log law, 0.3 rho k) with k of the first fluid cell
    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            double tx = 0.0, ty = 0.0, hc = 0.0;
            bool rest = false;

            // roughness: S 21 d50; graded sediment: the grain size S 56 of the surface of the column
            const double ks = MAX(mx_nf > 0 ? mixture_ks(p, i, j) : p->S21 * p->S20, 1.0e-6);

            if(mx_nf > 0 && p->S56 > 0)
                ksbed(i, j) = ks;

            // CPM on the mesh refinement: where the fluid comes from a coarser grid, the velocity and k at least at its
            // first cell. k is taken at the reference height only where that first cell sets it (above Q 66): with a
            // higher Q 66 the stress is that of one grid, with k of the first fluid cell as without refinement (k at the
            // reference height 2 cells above the bed, with Q 68 1, scoured the pipeline 0.09 D deeper with G 27 than with
            // a static box, validation 32). Q 86 1 (the second cell of the coarser grid): k of the first fluid cell
            const double ha = amr_href.empty() ? 0.0 : amr_href[(size_t)i * p->knoy + j];
            const double href = MAX(p->Q66, ha);

            bedshear::column_tau(p, a, pturb_, i, j, s->bedzh(i, j), ks, href, (p->Q68 == 1 || p->Q68 == 2) ? p->Q68 : 0, p->W1, tx, ty, hc, rest, p->Q79 == 1 ? 1 : 0, (ha > p->Q66 && p->Q86 != 1) ? 1 : 0);

            blTx(i, j) = tx;
            blTy(i, j) = ty;
            blH(i, j) = hc;
        }

    // bed slope, central differences; periodic sides wrap, walls one-sided
    auto zb = [&](int ii, int jj, bool &ok) -> double
    {
        ok = true;

        if(ii < 0 || ii >= p->knox)
        {
            if(perx == 1)
                ii = ii < 0 ? ii + p->knox : ii - p->knox;

            else if((ii < 0 && p->nb1 < 0) || (ii >= p->knox && p->nb4 < 0))
                ok = false;
        }

        if(jj < 0 || jj >= p->knoy)
        {
            if(pery == 1)
                jj = jj < 0 ? jj + p->knoy : jj - p->knoy;

            else if((jj < 0 && p->nb3 < 0) || (jj >= p->knoy && p->nb2 < 0))
                ok = false;
        }

        return ok ? zbl(s, ii, jj) : 0.0;
    };

    const size_t njc = size_t(p->knoy + 2);

    if(p->Q90 == 1)
    {
        const size_t nc = size_t(p->knox + 2) * njc;
        blGxp.assign(nc, 0.0);
        blGxm.assign(nc, 0.0);
        blGyp.assign(nc, 0.0);
        blGym.assign(nc, 0.0);
    }

    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            bool okm, okp;
            double zc = zbl(s, i, j);
            double zm = zb(i - 1, j, okm);
            double zp = zb(i + 1, j, okp);
            double dx = (okm ? p->DXP[IM1] : 0.0) + (okp ? p->DXP[IP] : 0.0);

            blGx(i, j) = dx > 0.0 ? ((okp ? zp : zc) - (okm ? zm : zc)) / dx : 0.0;

            if(p->Q90 == 1)
            {
                const size_t c = size_t(i + 1) * njc + j + 1;

                blGxp[c] = okp ? (zp - zc) / p->DXP[IP] : 0.0;
                blGxm[c] = okm ? (zc - zm) / p->DXP[IM1] : 0.0;

                if(p->j_dir == 1)
                {
                    bool okm2, okp2;
                    double zm2 = zb(i, j - 1, okm2);
                    double zp2 = zb(i, j + 1, okp2);

                    blGyp[c] = okp2 ? (zp2 - zc) / p->DYP[JP] : 0.0;
                    blGym[c] = okm2 ? (zc - zm2) / p->DYP[JM1] : 0.0;
                }
            }

            blGy(i, j) = 0.0;

            if(p->j_dir == 1)
            {
                zm = zb(i, j - 1, okm);
                zp = zb(i, j + 1, okp);
                double dy = (okm ? p->DYP[JM1] : 0.0) + (okp ? p->DYP[JP] : 0.0);

                blGy(i, j) = dy > 0.0 ? ((okp ? zp : zc) - (okm ? zm : zc)) / dy : 0.0;
            }
        }
}

// grain velocity (ub,vb) and excess Shields number te of a grain d in the column (ic,jc), true if mobile
bool CPM::bedload_grain(lexer *p, int ic, int jc, double d, double &ub, double &vb, double &te)
{
    const double gmag = sqrt(p->W20 * p->W20 + p->W21 * p->W21 + p->W22 * p->W22);
    const double R = (p->S22 - p->W1) / p->W1;

    d = MAX(d, 1.0e-9);

    double rg = (p->S22 - p->W1) * gmag * d;
    // graded sediment: hiding and exposure with the composition of the surface of the column (S 54)
    double tc = mx_nf > 0 ? p->Q60 * mixture_hiding(p, ic, jc, d) : p->Q60 * pow(d / p->S20, -0.8);

    // bed slope, at most 0.9 mu_s: beyond the angle of repose the packed bed avalanches by itself,
    // the layer only adds the slope effect to the transport by the flow
    double gx = blGx(ic, jc), gy = p->j_dir == 1 ? blGy(ic, jc) : 0.0;

    // Q 90: the slope to the column the bed shear stress points to
    if(p->Q90 == 1 && !blGxp.empty())
    {
        const size_t c = size_t(ic + 1) * size_t(p->knoy + 2) + jc + 1;

        if(blTx(ic, jc) > 0.0)
            gx = blGxp[c];

        else if(blTx(ic, jc) < 0.0)
            gx = blGxm[c];

        if(p->j_dir == 1 && blTy(ic, jc) > 0.0)
            gy = blGyp[c];

        else if(p->j_dir == 1 && blTy(ic, jc) < 0.0)
            gy = blGym[c];
    }

    double gm = sqrt(gx * gx + gy * gy);

    if(gm > 0.9 * mu_s)
    {
        gx *= 0.9 * mu_s / gm;
        gy *= 0.9 * mu_s / gm;
    }

    double tx = blTx(ic, jc) / rg - tc / mu_s * gx;
    double ty = p->j_dir == 1 ? blTy(ic, jc) / rg - tc / mu_s * gy : 0.0;
    double tm = sqrt(tx * tx + ty * ty);

    te = tm - tc;

    double sp = p->Q59 * sqrt(R * gmag * d) * MAX(0.0, sqrt(tm) - 0.7 * sqrt(tc));

    ub = tm > 1.0e-12 ? sp * tx / tm : 0.0;
    vb = tm > 1.0e-12 ? sp * ty / tm : 0.0;

    return te > 0.0 && sp > 0.0;
}

// settling velocity, Ferguson & Church (2004) for spheres
double CPM::settling_velocity(lexer *p, double d)
{
    const double gmag = sqrt(p->W20 * p->W20 + p->W21 * p->W21 + p->W22 * p->W22);
    const double R = (p->S22 - p->W1) / p->W1;

    return R * gmag * d * d / (18.0 * p->W2 + sqrt(0.75 * 0.4 * R * gmag * d * d * d));
}

// occupancy of the cells (nearest cell, as the grid-limited step) for the jumps of the layer parcels:
// pickup to the bed surface, deposition into the bed and the hops bypass the grid-limited step and must
// keep the cells within their capacity
void CPM::bedload_occupancy(lexer *p)
{
    const double vpar = P.ParcelFactor * Vp;

    for(i = -1; i < p->knox + 1; ++i)
        for(j = -1; j < p->knoy + 1; ++j)
            for(k = -1; k < p->knoz + 1; ++k)
                Locc(i, j, k) = 0.0;

    for(n = 0; n < P.index; ++n)
        if(P.Flag[n] >= ACTIVE)
        {
            int ic, jc;
            bedload_column(p, P.X[n], P.Y[n], ic, jc, n);
            int kc = MAX(0, MIN(p->knoz - 1, pck(p, n, P.Z[n])));
            Locc(ic, jc, kc) += vpar * P.Wt[n];
        }
}

// a layer parcel leaves its cell at (x,y,z) and is placed at the level zl of the column (ic,jc):
// the cell of zl if it has room, else the next cell above with room; returns the new z
double CPM::bedload_place(lexer *p, fdm *a, double x, double y, double z, int ic, int jc, double zl, double d, double w)
{
    const double vbase = P.ParcelFactor * Vp;
    const double vpar = vbase * w;
    int is, js;

    bedload_column(p, x, y, is, js);
    int ks = MAX(0, MIN(p->knoz - 1, p->posc_k(z)));
    Locc(is, js, ks) -= vpar;

    int kc = MAX(0, MIN(p->knoz - 1, p->posc_k(zl)));

    // a level inside a solid body (half a grain below the bed level on a fixed floor, a column of a pier) goes up to the
    // first cell above the solid; the parcel stayed in the solid cell without a capacity check (37 parcels and growing in
    // a cell at the top of a fixed floor behind the sand). A column that is solid up to the top keeps the old rule.
    if(p->solidread > 0)
    {
        int ks0 = kc;

        while(kc < p->knoz - 1 && a->solid(ic, jc, kc) < 0.0)
            ++kc;

        if(a->solid(ic, jc, kc) < 0.0)
            kc = ks0;

        else if(kc > ks0)
            zl = MAX(zl, p->ZN[kc + marge] + 0.5 * MIN(d, p->DZN[kc + marge]));
    }

    const int kc1 = kc;
    const double zl1 = zl;

    while(kc < p->knoz - 1)
    {
        int ii = ic, jj = jc, kk = kc;

        // never into a solid body: the parcel stays at the bed level (cell over-filled)
        if(p->solidread > 0 && a->solid(ii, jj, kk) < 0.0)
        {
            kc = kc1;
            zl = zl1;
            break;
        }

        double V = p->DXN[ii + marge] * p->DYN[jj + marge] * p->DZN[kk + marge];
        double t0 = p->Q12 == 2 ? T0e(ii, jj, kk) : theta_0;
        double cap = MAX((t0 + theta_max - theta_0) * V, t0 * V + vbase * wcell(p, ii, jj, kk) * (1.0 + 1.0e-6));

        if(Locc(ii, jj, kk) + vpar <= cap)
            break;

        ++kc;
        zl = MAX(zl, p->ZN[kc + marge] + 0.5 * MIN(d, p->DZN[kc + marge]));
    }

    Locc(ic, jc, kc) += vpar;

    return zl;
}

// Q 75: sand slide of the bed surface. Where the bed level of the layer drops from a column to its neighbour by more
// than Q75 (tan of the angle of repose) times their distance, the top grains of the higher column (at rest in
// the bed, not hopping, not released) are moved onto the bed of the lower column until the slope is Q75. The
// packed bed alone held a deposition face of 40-45 degrees at the crest of a pipeline mound (validation 21):
// grains deposited by the layer come to rest on the face and the jammed bed below the mobile layer (Q 64) does
// not fail. Pairs of columns within the subdomain; the slide is instantaneous (no time scale, also with Q 65).
void CPM::bedload_slide(lexer *p, fdm *a, sediment_fdm *s)
{
    if(p->Q75 <= 0.0 || p->S10 == 2)
        return;

    const int nj = p->knoy;
    const double vpar = P.ParcelFactor * Vp;

    // the bed levels of the columns are computed from the parcels once per fluid step (topo_update), the slide runs
    // in every sub-step: the moves of the earlier sub-steps are kept in bl_dz (without them the same excess slope
    // was relaxed again in every sub-step, and the slide moved more grains the more sub-steps a fluid step had:
    // pipeline mound 16, 20 and 24 mm with 10, 5 and 3 sub-steps, validation 61)
    if(bl_dz_nx != p->knox || bl_dz_ny != nj)
    {
        bl_dz_nx = p->knox;
        bl_dz_ny = nj;
        bl_dz.assign(size_t(p->knox) * nj, 0.0);
    }

    // bed level of the columns (updated by the moves) and the bed grains of each column, top first
    const size_t ncol = size_t(p->knox) * nj;
    std::vector<double> zc(ncol);

    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < nj; ++j)
            zc[size_t(i) * nj + j] = zbl(s, i, j);

    // the slope is taken from the bed level smoothed over the columns (two passes of a 1-2-1 filter within the
    // subdomain): between single columns the parcel noise alone makes slopes of 0.5 on 2.5 mm columns, and the
    // slide reshuffled hundreds of grains per step on a bed far below the angle of repose
    std::vector<double> zs(zc), tmp(zc);

    for(int qn = 0; qn < 2; ++qn)
    {
        for(i = 0; i < p->knox; ++i)
            for(j = 0; j < nj; ++j)
            {
                const size_t c = size_t(i) * nj + j;
                double v = 0.25 * zs[size_t(MAX(i - 1, 0)) * nj + j] + 0.5 * zs[c] + 0.25 * zs[size_t(MIN(i + 1, p->knox - 1)) * nj + j];

                if(p->j_dir == 1)
                    v = 0.5 * (v + 0.25 * zs[size_t(i) * nj + MAX(j - 1, 0)] + 0.5 * zs[c] + 0.25 * zs[size_t(i) * nj + MIN(j + 1, nj - 1)]);

                tmp[c] = v;
            }

        zs = tmp;
    }

    int ic, jc;

    // the cell height at the bed level of each column
    std::vector<double> &hz = sl_hz;
    hz.resize(ncol);

    for(size_t c = 0; c < ncol; ++c)
        hz[c] = p->DZN[MAX(0, MIN(p->knoz - 1, p->posc_k(zc[c]))) + marge];

    // the grains of the bed surface of each column (within a cell of its bed level), in flat lists in the order
    // of the parcels, then sorted from the top; a column's list is used from its head on
    std::vector<int> &cn = sl_cn;
    cn.assign(P.index, -1);
    sl_off.assign(ncol + 1, 0);

    for(n = 0; n < P.index; ++n)
        if(P.Flag[n] == ACTIVE && P.Hop[n] == 0.0)
        {
            bedload_column(p, P.X[n], P.Y[n], ic, jc, n);

            if(ic < 0 || ic >= p->knox || jc < 0 || jc >= nj)
                continue;

            const size_t c = size_t(ic) * nj + jc;

            // grains of the bed surface: within a cell below the bed level of the column
            double zb = zc[c];

            if(P.Z[n] > zb - hz[c] && P.Z[n] < zb + hz[c])
            {
                cn[n] = int(c);
                ++sl_off[c + 1];
            }
        }

    for(size_t c = 0; c < ncol; ++c)
        sl_off[c + 1] += sl_off[c];

    sl_list.resize(sl_off[ncol]);
    sl_head.assign(sl_off.begin(), sl_off.end() - 1);

    for(n = 0; n < P.index; ++n)
        if(cn[n] >= 0)
            sl_list[sl_head[cn[n]]++] = int(n);

    sl_head.assign(sl_off.begin(), sl_off.end() - 1);

    for(size_t c = 0; c < ncol; ++c)
        std::sort(sl_list.begin() + sl_off[c], sl_list.begin() + sl_off[c + 1], [&](int q1, int q2)
                  { return P.Z[q1] > P.Z[q2]; });

    auto pair = [&](int i1, int j1, int i2, int j2, double dist)
    {
        double &z1 = zs[size_t(i1) * nj + j1];
        double &z2 = zs[size_t(i2) * nj + j2];

        int ih = z1 >= z2 ? i1 : i2, jh = z1 >= z2 ? j1 : j2;
        int il = z1 >= z2 ? i2 : i1, jl = z1 >= z2 ? j2 : j1;
        double &zh = z1 >= z2 ? z1 : z2;
        double &zl = z1 >= z2 ? z2 : z1;
        const double zlc = zc[size_t(il) * nj + jl];

        // no slide into or out of a solid body (a pipeline resting on the bed)
        if(p->solidread > 0)
        {
            int kh = MAX(0, MIN(p->knoz - 1, p->posc_k(zh)));
            int kl = MAX(0, MIN(p->knoz - 1, p->posc_k(zl)));

            if(a->solid(ih, jh, kh) < 0.0 || a->solid(il, jl, kl) < 0.0)
                return;
        }

        const double Ah = p->DXN[ih + marge] * p->DYN[jh + marge];
        const double Al = p->DXN[il + marge] * p->DYN[jl + marge];
        const size_t ch = size_t(ih) * nj + jh;

        while(zh - zl > p->Q75 * dist && sl_head[ch] < sl_off[ch + 1])
        {
            int q = sl_list[sl_head[ch]];
            ++sl_head[ch];

            double xs = p->XN[il + marge] + (0.25 + 0.5 * double(q % 97) / 96.0) * p->DXN[il + marge];
            double ys = p->j_dir == 1 ? p->YN[jl + marge] + (0.25 + 0.5 * double(q % 89) / 88.0) * p->DYN[jl + marge] : P.Y[q];

            P.Z[q] = P.ZRK1[q] = bedload_place(p, a, P.X[q], P.Y[q], P.Z[q], il, jl, zlc + 0.5 * P.D[q], P.D[q], P.Wt[q]);
            P.X[q] = P.XRK1[q] = xs;
            P.Y[q] = P.YRK1[q] = ys;
            P.U[q] = P.V[q] = P.W[q] = 0.0;
            P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;

            // the smoothed level of a column changes by 0.375 of its raw level (weight 0.5 per pass, two passes)
            zh -= 0.375 * (vpar * P.Wt[q]) / (theta_0 * Ah);
            zl += 0.375 * (vpar * P.Wt[q]) / (theta_0 * Al);
            ++bl_nslide;

            // the raw levels for the next sub-steps of this fluid step
            bl_dz[ch] -= (vpar * P.Wt[q]) / (theta_0 * Ah);
            bl_dz[size_t(il) * nj + jl] += (vpar * P.Wt[q]) / (theta_0 * Al);
        }
    };

    for(i = 0; i + 1 < p->knox; ++i)
        for(j = 0; j < nj; ++j)
            pair(i, j, i + 1, j, p->DXP[i + marge]);

    if(p->j_dir == 1)
        for(i = 0; i < p->knox; ++i)
            for(j = 0; j + 1 < nj; ++j)
                pair(i, j, i, j + 1, p->DYP[j + marge]);
}

// pickup from the exposed top layer and release into the suspension, once per sub-step
void CPM::bedload_exchange(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s, double dt)
{
    const int nj = p->knoy + 2;
    const int nc = (p->knox + 2) * nj;
    const double vpar = P.ParcelFactor * Vp;
    const bool hasexpo = expo.size() == size_t(P.index);

    // per column: the exposed candidates with their pickup rates and the moving parcels (kept between the
    // sub-steps, emptied here)
    if(bx_cand.size() != size_t(nc))
    {
        bx_cand.assign(nc, std::vector<int>());
        bx_mov.assign(nc, std::vector<int>());
        bx_rate.assign(nc, std::vector<double>());
    }

    std::vector<std::vector<int>> &cand = bx_cand, &mov = bx_mov;
    std::vector<std::vector<double>> &rate = bx_rate;

    for(int c = 0; c < nc; ++c)
    {
        cand[c].clear();
        mov[c].clear();
        rate[c].clear();
    }

    int ic, jc;
    double ub, vb, te;

    bedload_occupancy(p);

    bedload_slide(p, a, s);

    for(n = 0; n < P.index; ++n)
        if(P.Flag[n] == ACTIVE)
        {
            bedload_column(p, P.X[n], P.Y[n], ic, jc, n);
            int c = (ic + 1) * nj + jc + 1;

            if(P.Hop[n] > 0.0)
            {
                mov[c].push_back(n);
                continue;
            }

            if(!hasexpo || expo[n] <= 0.0)
                continue;

            if(!bedload_grain(p, ic, jc, P.D[n], ub, vb, te))
                continue;

            // share of the bed area times V_m* u_b/L
            double r = expo[n] * (vpar * P.Wt[n]) / (theta_0 * P.D[n]) * (te * P.D[n] / mu_s) * sqrt(ub * ub + vb * vb) / (p->Q62 * P.D[n]);

            cand[c].push_back(n);
            rate[c].push_back(r);
        }

    std::uniform_real_distribution<double> uni(0.0, 1.0);

    // suspension
    const double ws = settling_velocity(p, p->S20);
    const double gmag = sqrt(p->W20 * p->W20 + p->W21 * p->W21 + p->W22 * p->W22);
    const double R = (p->S22 - p->W1) / p->W1;
    const double Dst = p->S20 * pow(R * gmag / (p->W2 * p->W2), 1.0 / 3.0);

    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            int c = (i + 1) * nj + j + 1;
            auto &cn = cand[c];
            auto &rn = rate[c];

            double rsum = 0.0;
            for(double r : rn)
                rsum += r;

            // morphological factor Q 65: the bed evolves Q 65 times faster than the flow (bedload only)
            blC(i, j) += p->Q65 * rsum * dt;

            while(blC(i, j) >= vpar && !cn.empty())
            {
                // weighted choice among the exposed parcels
                double tot = 0.0;
                for(double r : rn)
                    tot += r;

                double u = uni(rng) * tot;
                size_t q = 0;

                for(q = 0; q + 1 < cn.size(); ++q)
                {
                    u -= rn[q];
                    if(u <= 0.0)
                        break;
                }

                n = cn[q];

                // hop length, exponential with the mean Q 62 d
                P.Hop[n] = -p->Q62 * P.D[n] * log(MAX(1.0 - uni(rng), 1.0e-12));
                P.Z[n] = bedload_place(p, a, P.X[n], P.Y[n], P.Z[n], i, j, zbl(s, i, j) + 0.5 * P.D[n], P.D[n], P.Wt[n]);
                P.U[n] = P.V[n] = P.W[n] = 0.0;
                mov[c].push_back(n);
                ++bl_npick;

                cn.erase(cn.begin() + q);
                rn.erase(rn.begin() + q);

                blC(i, j) -= vpar * P.Wt[n];
            }

            // no grains to pick up: no credit beyond one parcel
            blC(i, j) = MIN(blC(i, j), vpar);

            // below the threshold the remainder decays (1 s)
            if(rsum <= 0.0)
                blC(i, j) *= MAX(0.0, 1.0 - dt / 1.0);

            // erodible parcels of the column (hybrid suspension Q 58 3: no erosion without them)
            blNc(i, j) = double(cn.size() + mov[c].size());

            // hybrid suspension (Q 58 3): the net exchange with the concentration (susp_flux) moves
            // whole parcels between the bed and the suspension
            // graded sediment: per fraction, the parcels of that fraction leave the layer, parcels of its grain size settle
            if(p->Q58 >= 3 && !mxC.empty())
                for(int qf = 0; qf < mx_nf; ++qf)
                {
                    slice4 &Cs = *mxCs[qf];

                    Cs(i, j) += (*mxSr[qf])(i, j) * dt;

                    // erosion: a parcel of the fraction in the layer (moving, else exposed) goes into its concentration
                    while(Cs(i, j) >= vpar)
                    {
                        auto &mn = mov[c];
                        std::vector<size_t> mq;
                        int q = -1;

                        for(size_t qq = 0; qq < mn.size(); ++qq)
                            if(mixture_fraction(P.D[mn[qq]]) == qf)
                                mq.push_back(qq);

                        if(!mq.empty())
                        {
                            size_t qq = mq[MIN(mq.size() - 1, size_t(uni(rng) * mq.size()))];
                            q = mn[qq];
                            mn.erase(mn.begin() + qq);
                        }
                        else
                        {
                            for(size_t qq = 0; qq < cn.size(); ++qq)
                                if(mixture_fraction(P.D[cn[qq]]) == qf)
                                    mq.push_back(qq);

                            if(!mq.empty())
                            {
                                size_t qq = mq[MIN(mq.size() - 1, size_t(uni(rng) * mq.size()))];
                                q = cn[qq];
                                cn.erase(cn.begin() + qq);
                                rn.erase(rn.begin() + qq);
                            }
                        }

                        if(q < 0)
                            break;

                        int is, js;
                        bedload_column(p, P.X[q], P.Y[q], is, js, q);
                        int ks = MAX(0, MIN(p->knoz - 1, p->posc_k(P.Z[q])));
                        Locc(is, js, ks) -= vpar * P.Wt[q];
                        Cs(i, j) -= vpar * P.Wt[q];

                        P.remove(q);
                        ++bl_nsus;
                    }

                    // no parcel to give: no credit beyond one parcel
                    Cs(i, j) = MIN(Cs(i, j), vpar);

                    // deposition: a parcel of the fraction settles on the bed of the column, at rest
                    while(Cs(i, j) <= -vpar)
                    {
                        if(P.index_empty <= 0)
                            P.resize(p, P.capacity + 1000);

                        --P.index_empty;
                        n = P.Empty[P.index_empty];

                        double xs = p->XN[IP] + p->DXN[IP] * uni(rng);
                        double ys = p->j_dir == 1 ? p->YN[JP] + p->DYN[JP] * uni(rng) : p->YP[JP];

                        P.X[n] = P.XRK1[n] = xs;
                        P.Y[n] = P.YRK1[n] = ys;
                        P.D[n] = mx_d[qf];
                        P.RO[n] = p->S22;
                        P.Z[n] = zbl(s, i, j) + 0.5 * P.D[n];
                        Locc(i, j, MAX(0, MIN(p->knoz - 1, p->posc_k(P.Z[n])))) += vpar;
                        P.Z[n] = P.ZRK1[n] = bedload_place(p, a, xs, ys, P.Z[n], i, j, P.Z[n], P.D[n], 1.0);
                        P.U[n] = P.V[n] = P.W[n] = 0.0;
                        P.URK1[n] = P.VRK1[n] = P.WRK1[n] = 0.0;
                        P.Uf[n] = P.Vf[n] = P.Wf[n] = 0.0;
                        P.Test[n] = 0.0;
                        P.Hop[n] = 0.0;
                        P.Wt[n] = 1.0;
                        P.Flag[n] = ACTIVE;

                        if(size_t(n) < expo.size())
                            expo[n] = 0.0;

                        ++bl_nset;
                        Cs(i, j) += vpar;
                    }
                }

            if(p->Q58 >= 3 && mxC.empty())
            {
                blCs(i, j) += blSr(i, j) * dt;

                // erosion: a parcel of the layer (moving, else exposed) goes into the concentration
                while(blCs(i, j) >= vpar)
                {
                    auto &mn = mov[c];
                    int q = -1;

                    if(!mn.empty())
                    {
                        size_t qq = MIN(mn.size() - 1, size_t(uni(rng) * mn.size()));
                        q = mn[qq];
                        mn.erase(mn.begin() + qq);
                    }
                    else if(!cn.empty())
                    {
                        size_t qq = MIN(cn.size() - 1, size_t(uni(rng) * cn.size()));
                        q = cn[qq];
                        cn.erase(cn.begin() + qq);
                        rn.erase(rn.begin() + qq);
                    }

                    if(q < 0)
                        break;

                    int is, js;
                    bedload_column(p, P.X[q], P.Y[q], is, js, q);
                    int ks = MAX(0, MIN(p->knoz - 1, p->posc_k(P.Z[q])));
                    Locc(is, js, ks) -= vpar * P.Wt[q];
                    blCs(i, j) -= vpar * P.Wt[q];

                    P.remove(q);
                    ++bl_nsus;
                }

                // no parcel to give: no credit beyond one parcel
                blCs(i, j) = MIN(blCs(i, j), vpar);

                // deposition: a parcel settles on the bed of the column, at rest
                while(blCs(i, j) <= -vpar)
                {
                    if(P.index_empty <= 0)
                        P.resize(p, P.capacity + 1000);

                    --P.index_empty;
                    n = P.Empty[P.index_empty];

                    double xs = p->XN[IP] + p->DXN[IP] * uni(rng);
                    double ys = p->j_dir == 1 ? p->YN[JP] + p->DYN[JP] * uni(rng) : p->YP[JP];

                    P.X[n] = P.XRK1[n] = xs;
                    P.Y[n] = P.YRK1[n] = ys;
                    P.D[n] = p->S20;
                    P.RO[n] = p->S22;
                    P.Z[n] = zbl(s, i, j) + 0.5 * P.D[n];
                    Locc(i, j, MAX(0, MIN(p->knoz - 1, p->posc_k(P.Z[n])))) += vpar;
                    P.Z[n] = P.ZRK1[n] = bedload_place(p, a, xs, ys, P.Z[n], i, j, P.Z[n], P.D[n], 1.0);
                    P.U[n] = P.V[n] = P.W[n] = 0.0;
                    P.URK1[n] = P.VRK1[n] = P.WRK1[n] = 0.0;
                    P.Uf[n] = P.Vf[n] = P.Wf[n] = 0.0;
                    P.Test[n] = 0.0;
                    P.Hop[n] = 0.0;
                    P.Wt[n] = 1.0;
                    P.Flag[n] = ACTIVE;

                    if(size_t(n) < expo.size())
                        expo[n] = 0.0;

                    ++bl_nset;
                    blCs(i, j) += vpar;
                }
            }

            // release into the suspension, graded sediment: per fraction with its grain size, its threshold and its
            // share F_q of the bed surface, c_a,q = F_q c_a(d_q); the moving parcels of the fraction are released
            if(p->Q58 == 2 && mx_nf > 0)
            {
                const double tm = sqrt(blTx(i, j) * blTx(i, j) + blTy(i, j) * blTy(i, j));
                const double ustar = sqrt(tm / p->W1);
                const double ha = 0.5 * blH(i, j);
                auto &mn = mov[c];

                for(int qf = 0; qf < mx_nf; ++qf)
                {
                    slice4 &Cs = *mxCs[qf];
                    const double d = mx_d[qf];
                    const double wsq = settling_velocity(p, d);
                    const double Dsq = d * pow(R * gmag / (p->W2 * p->W2), 1.0 / 3.0);
                    const double T = tm / ((p->S22 - p->W1) * gmag * d * p->Q60 * mixture_hiding(p, i, j, d)) - 1.0;
                    const double ucs = (Dsq <= 10.0 ? 4.0 / MAX(Dsq, 1.0) : 0.4) * wsq;

                    if(ustar > ucs && T > 0.0)
                    {
                        double ca = MIN(0.05, 0.015 * d * pow(T, 1.5) / (ha * pow(Dsq, 0.3)));

                        Cs(i, j) += p->Q65 * mx_F[size_t(c) * mx_nf + qf] * wsq * ca * p->DXN[IP] * p->DYN[JP] * dt;

                        while(Cs(i, j) >= vpar)
                        {
                            // the moving parcels of the fraction
                            std::vector<size_t> mq;

                            for(size_t q = 0; q < mn.size(); ++q)
                                if(mixture_fraction(P.D[mn[q]]) == qf)
                                    mq.push_back(q);

                            if(mq.empty())
                                break;

                            size_t q = mq[MIN(mq.size() - 1, size_t(uni(rng) * mq.size()))];
                            n = mn[q];

                            double zr = zbl(s, i, j) + ha;

                            P.Hop[n] = -1.0;  // in the flow, deposited when it settles back onto the bed
                            P.Z[n] = bedload_place(p, a, P.X[n], P.Y[n], P.Z[n], i, j, zr, P.D[n], P.Wt[n]);
                            P.U[n] = p->ccipol1c(a->u, P.X[n], P.Y[n], zr);
                            P.V[n] = p->j_dir == 1 ? p->ccipol2c(a->v, P.X[n], P.Y[n], zr) : 0.0;
                            P.W[n] = 0.0;
                            ++bl_nsus;

                            mn.erase(mn.begin() + q);
                            Cs(i, j) -= vpar * P.Wt[n];
                        }

                        Cs(i, j) = MIN(Cs(i, j), vpar);
                    }
                }
            }

            // release into the suspension
            if(p->Q58 == 2 && mx_nf == 0)
            {
                double tm = sqrt(blTx(i, j) * blTx(i, j) + blTy(i, j) * blTy(i, j));
                double ustar = sqrt(tm / p->W1);
                double T = tm / ((p->S22 - p->W1) * gmag * p->S20 * p->Q60) - 1.0;

                // onset of suspension after van Rijn (1984): u* > 4 w_s/D* (1 < D* <= 10), 0.4 w_s (D* > 10)
                double ucs = (Dst <= 10.0 ? 4.0 / MAX(Dst, 1.0) : 0.4) * ws;

                if(ustar > ucs && T > 0.0)
                {
                    double ha = 0.5 * blH(i, j);
                    double ca = MIN(0.05, 0.015 * p->S20 * pow(T, 1.5) / (ha * pow(Dst, 0.3)));

                    // morphological factor Q 65: the suspended parcels act on the bed only (no feedback on the
                    // flow with S 10 1), so the release is scaled as the pickup, the deposition follows
                    blCs(i, j) += p->Q65 * ws * ca * p->DXN[IP] * p->DYN[JP] * dt;

                    auto &mn = mov[c];

                    while(blCs(i, j) >= vpar && !mn.empty())
                    {
                        size_t q = MIN(mn.size() - 1, size_t(uni(rng) * mn.size()));
                        n = mn[q];

                        double zr = zbl(s, i, j) + ha;

                        P.Hop[n] = -1.0;  // in the flow, deposited when it settles back onto the bed
                        P.Z[n] = bedload_place(p, a, P.X[n], P.Y[n], P.Z[n], i, j, zr, P.D[n], P.Wt[n]);
                        P.U[n] = p->ccipol1c(a->u, P.X[n], P.Y[n], zr);
                        P.V[n] = p->j_dir == 1 ? p->ccipol2c(a->v, P.X[n], P.Y[n], zr) : 0.0;
                        P.W[n] = 0.0;
                        ++bl_nsus;

                        mn.erase(mn.begin() + q);
                        blCs(i, j) -= vpar * P.Wt[n];
                    }

                    blCs(i, j) = MIN(blCs(i, j), vpar);
                }
            }
        }
}

// a parcel of the bedload layer: hop along the bed with the grain velocity, deposition at the end of the hop
// or below the threshold; tentative position and velocity in XRK1, URK1 (Test = -1 marks the parcel as done);
// a hop into a solid body (solid level set < d/2 at the target) ends where the parcel is
void CPM::bedload_move(lexer *p, fdm *a, sediment_fdm *s, int q, double dt)
{
    int ic, jc;
    double ub, vb, te;

    bedload_column(p, P.X[q], P.Y[q], ic, jc, q);

    bool mob = bedload_grain(p, ic, jc, P.D[q], ub, vb, te);

    // morphological factor Q 65: the pickup is Q 65 times faster (bedload_exchange), and so is the hop:
    // the bed evolves on the clock Q 65 t for both. With the pickup alone the volume of the grains in transit
    // (q/u_b) was Q 65 times the physical one and was missing from the bed level seen by the fluid
    // (pipeline, Q 65 50: 40 times more grains in the layer, 9 mm of bed over 1.5 D)
    const double mf = p->Q65 > 0.0 ? p->Q65 : 1.0;
    double sp = mf * sqrt(ub * ub + vb * vb);
    double f = 1.0;

    bool dep = !mob || P.Hop[q] <= sp * dt;

    if(mob && dep && sp * dt > 1.0e-20)
        f = P.Hop[q] / (sp * dt);

    if(!mob)
        f = 0.0;

    P.XRK1[q] = P.X[q] + f * dt * mf * ub;
    P.YRK1[q] = p->j_dir == 1 ? P.Y[q] + f * dt * mf * vb : P.Y[q];

    bedload_column(p, P.XRK1[q], P.YRK1[q], ic, jc, q);
    double zb = zbl(s, ic, jc);

    if(p->solidread > 0 && p->ccipol4_b(a->solid, P.XRK1[q], P.YRK1[q], zb + 0.5 * P.D[q]) < 0.5 * P.D[q])
    {
        P.XRK1[q] = P.X[q];
        P.YRK1[q] = P.Y[q];
        bedload_column(p, P.X[q], P.Y[q], ic, jc, q);
        zb = zbl(s, ic, jc);
        dep = true;
    }

    P.Test[q] = -1.0;

    if(dep)
    {
        // deposited on the bed, just inside the bed surface (or the first cell above with room)
        double zl = zb - deposit_depth(P.D[q]);

        if(p->nb5 < 0)
            zl = MAX(zl, p->ZN[0 + marge] + 0.5 * P.D[q]);

        P.Hop[q] = 0.0;
        P.ZRK1[q] = bedload_place(p, a, P.X[q], P.Y[q], P.Z[q], ic, jc, zl, P.D[q], P.Wt[q]);
        P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
        ++bl_ndep;
    }
    else
    {
        P.Hop[q] -= sp * dt;
        P.ZRK1[q] = bedload_place(p, a, P.X[q], P.Y[q], P.Z[q], ic, jc, zb + 0.5 * P.D[q], P.D[q], P.Wt[q]);
        P.URK1[q] = ub;
        P.VRK1[q] = vb;
        P.WRK1[q] = 0.0;
    }
}

// a parcel settling from the flow onto the bed (suspension, ejected grains) is deposited where its
// tentative step reaches the bed level of the layer, as at the end of a hop (placed just inside the
// bed surface, at rest). The bed absorbs the arriving grains: the deposition flux is the settling
// flux at the bed, w_s c_b, as for the Eulerian suspension. Without it a grain that reached the bed
// stayed in the flow above the top cell when that cell was full: it skated with the near-bed flow
// (u delta/h), was not at rest and was dispersed into the flow again (the suspension of rung 8 was
// 3.6 x van Rijn's c_a). The rule holds for the parcels released into the suspension (Hop = -1 from
// the release until they settle back); grains of the bed, of the surface layer and of avalanches are
// not affected (on a steep face a grain is more than a cell above the bed level of the next column).
bool CPM::bedload_settle(lexer *p, fdm *a, sediment_fdm *s, int q)
{
    if(P.Hop[q] >= 0.0 || P.Test[q] < 0.0)
        return false;

    int ic, jc;

    bedload_column(p, P.XRK1[q], P.YRK1[q], ic, jc, q);
    double zb = zbl(s, ic, jc);

    // the bed level, or a quarter cell above it: the top cell of the bed can be full above the
    // level, the grid-limited step then holds the grain there (released half a cell above the level)
    if(P.ZRK1[q] - 0.5 * P.D[q] > zb + 0.25 * blH(ic, jc))
        return false;

    P.Hop[q] = 0.0;

    // never into a solid body
    if(p->solidread > 0 && p->ccipol4_b(a->solid, P.XRK1[q], P.YRK1[q], zb + 0.5 * P.D[q]) < 0.5 * P.D[q])
        return false;

    double zl = zb - deposit_depth(P.D[q]);

    if(p->nb5 < 0)
        zl = MAX(zl, p->ZN[0 + marge] + 0.5 * P.D[q]);

    P.ZRK1[q] = bedload_place(p, a, P.X[q], P.Y[q], P.Z[q], ic, jc, zl, P.D[q], P.Wt[q]);
    P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
    P.Test[q] = -1.0;
    ++bl_ndep;

    return true;
}

// no turbulent dispersion: grains at rest, and with the suspension of the layer the grains within one cell
// above the bed level that were not released into the suspension (Hop = 0): the release (Q 58 2) is the
// only path into the suspension. Without it the grains of the top cell that move with the near-bed flow
// were dispersed into the flow as a second, uncontrolled pickup, and never deposited by bedload_settle.
// resting grains of the jammed bed sleep (validation 22). With the bedload layer (Q 58, S 10 1) the parcel
// update multiplies the new velocity of a grain by 1 - Hjam, Hjam = 1 below the mobile surface layer
// (topo + 1.5 psi <= -0.5 psi, psi = Q 64 h; the solid level set only lowers it). Such a grain gets zero
// velocity and stays in place whatever the drag, stress and friction are, and it is not dispersed (below
// the bed surface). The update is skipped for it: the result is the same, up to the sign of a zero velocity.
// Not with the seepage (Q 69), which makes Hjam smaller than 1 in the bed. With the column yield (Q 67) Hjam is
// 1 where the yield weight of the grain is 1 (yield ratio Yr <= 0.95). With Q 91 > 0 a grain sleeps as well where
// the yield ratio is at most Q 91, otherwise (Q 91 0) every grain is updated with Q 67. With the friction on the
// grid (Q 88) the horizontal motion of the packed bed comes from the friction solve, where the sleeping grains are
// rigid: the yield ratio of the column does not see the thrust from upslope, so a margin below the yield is needed
// (0.95: the 50 degree wedge collapsed in 4 s instead of 1 s; 0.5 as without Q 91, validation 59).
bool CPM::bed_asleep(lexer *p, fdm *a, int q, double xp, double yp, double zp)
{
    ++bl_nupd;

    if(p->Q58 <= 0 || p->S10 != 1 || (p->Q67 > 0 && p->Q91 <= 0.0) || p->Q69 > 0 || P.Hop[q] != 0.0)
        return false;

    i = pci(p, q, xp);
    j = pcj(p, q, yp);
    k = pck(p, q, zp);

    double psi = p->Q64 * p->DZN[KP];
    double phi = ptopo_p(p, a, q, xp, yp, zp);

    if(phi + 1.5 * psi <= -0.5 * psi)
    {
        // Q 67, Q 91: only where the yield ratio of the column is at most Q 91 (and the jam weight 1)
        if(p->Q67 > 0 && (yield_weight(p, xp, yp, zp) < 1.0 || cip4a(p, Yr, xp, yp, zp) > p->Q91))
            return false;

        ++bl_nsleep;
        return true;
    }

    return false;
}

bool CPM::bedload_nodisp(lexer *p, fdm *a, int q)
{
    if(bedload_rest(p, a, q))
        return true;

    if(P.Hop[q] < 0.0)
        return false;

    // Q 74 1: bed grains that were not released are not dispersed at any height
    if(p->Q74 == 1)
        return true;

    i = pci(p, q, P.X[q]);
    j = pcj(p, q, P.Y[q]);
    k = pck(p, q, P.Z[q]);

    double h = p->DZN[KP];

    return ptopo(p, a, P.X[q], P.Y[q], P.Z[q]) < h;
}

// a grain at rest in the bed or on the bed surface (within one cell above the bed level): with the
// bedload layer it is moved by the layer only (no resolved drag, no turbulent dispersion)
bool CPM::bedload_rest(lexer *p, fdm *a, int q)
{
    double topo = ptopo(p, a, P.X[q], P.Y[q], P.Z[q]);

    if(topo < 0.0)
        return true;

    i = pci(p, q, P.X[q]);
    j = pcj(p, q, P.Y[q]);
    k = pck(p, q, P.Z[q]);

    double h = p->DZN[KP];
    double sp = sqrt(P.U[q] * P.U[q] + P.V[q] * P.V[q] + P.W[q] * P.W[q]);

    return topo < h && sp < 0.1 * settling_velocity(p, P.D[q]);
}

// bed level of a column for the layer: the actual level from the parcels (the fluid sees it relaxed in time, Q 63)
double CPM::zbl(sediment_fdm *s, int ic, int jc)
{
    const double dz = (ic >= 0 && ic < bl_dz_nx && jc >= 0 && jc < bl_dz_ny) ? bl_dz[size_t(ic) * bl_dz_ny + jc] : 0.0;

    return (zbl_ok ? blZb(ic, jc) : s->bedzh(ic, jc)) + dz;
}
