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

#include "fdm_fnpf.h"
#include "fnpf_laplace_cds2.h"
#include "fnpf_sigma_col.h"
#include "lexer.h"
#include <mpi.h>

// A 320 2: the horizontal derivatives of the Laplace equation of fourth order.
//
// The rows of the matrix stay those of cds2 (7-point, or 15-point with A 328 1), which REEFMG solves; the
// difference between the fourth-order and the second-order horizontal operator goes to the right-hand side,
// evaluated with the start value of the solve (deferred correction):
//
//   d2Fi/dx2          five-point stencil on the nodes XP (Fornberg weights: non-uniform grids as well)
//                     instead of ((Fi_i+1 - Fi_i)/DXP_i - (Fi_i - Fi_i-1)/DXP_i-1)/DXN_i
//   2 sigx d2Fi/dxds  the x difference of dFi/ds over five columns instead of two
//
// and the same in y. The start value is the time-extrapolated one of A 321 (fnpf_laplace_cds2::start_value),
// second-order accurate in time, so the correction is that of the solution to (k dx)^2/12 times the error of
// the start value; with the Picard passes of A 324 it is that of the iterate. One pass of the correction
// alone takes its error down by 1/3 or better (the fourth-order symbol is at most 4/3 of the cds2 symbol).
//
// At a plain wall (dFi/dn = 0) the stencil takes the mirror image of the solution at the wall face. Rows keep
// cds2 where one of the four neighbour columns of a direction is a dry column, or lies behind the wave maker
// (B 98 3/4) or the active beach (B 99 3/4). The halo columns of the partition are read (two on each side):
// the result does not depend on the decomposition.

namespace {
// weights of the derivative of order m at x0 on the nodes x[0..4] (Fornberg 1988)
void o4_fornberg(double x0, const double *x, int m, double *w)
{
    const int n = 5;
    double c[5][3];

    for(int a = 0; a < n; ++a)
        for(int b = 0; b < 3; ++b)
            c[a][b] = 0.0;

    double c1 = 1.0, c4 = x[0] - x0;
    c[0][0] = 1.0;

    for(int a = 1; a < n; ++a)
    {
        const int mn = a < m ? a : m;
        double c2 = 1.0;
        const double c5 = c4;
        c4 = x[a] - x0;

        for(int b = 0; b < a; ++b)
        {
            const double c3 = x[a] - x[b];
            c2 *= c3;

            if(b == a - 1)
            {
                for(int d = mn; d > 0; --d)
                    c[a][d] = c1 * (double(d) * c[a - 1][d - 1] - c5 * c[a - 1][d]) / c2;

                c[a][0] = -c1 * c5 * c[a - 1][0] / c2;
            }

            for(int d = mn; d > 0; --d)
                c[b][d] = (c4 * c[b][d] - double(d) * c[b][d - 1]) / c3;

            c[b][0] = c4 * c[b][0] / c3;
        }
        c1 = c2;
    }

    for(int a = 0; a < n; ++a)
        w[a] = c[a][m];
}
}  // namespace

void fnpf_laplace_cds2::o4_weights(lexer *p)
{
    o4_xx.assign(5 * p->knox, 0.0);
    o4_x.assign(5 * p->knox, 0.0);
    o4_yy.assign(5 * p->knoy, 0.0);
    o4_y.assign(5 * p->knoy, 0.0);

    for(i = 0; i < p->knox; ++i)
    {
        const double x[5] = {p->XP[IM2], p->XP[IM1], p->XP[IP], p->XP[IP1], p->XP[IP2]};
        o4_fornberg(x[2], x, 2, &o4_xx[5 * i]);
        o4_fornberg(x[2], x, 1, &o4_x[5 * i]);
    }

    if(p->j_dir == 1)
        for(j = 0; j < p->knoy; ++j)
        {
            const double y[5] = {p->YP[JM2], p->YP[JM1], p->YP[JP], p->YP[JP1], p->YP[JP2]};
            o4_fornberg(y[2], y, 2, &o4_yy[5 * j]);
            o4_fornberg(y[2], y, 1, &o4_y[5 * j]);
        }
}

void fnpf_laplace_cds2::o4_rhs(lexer *p, fdm_fnpf *c, const double *f, double *rhs)
{
    if(o4_xx.empty())
        o4_weights(p);

    const int sI = p->jmax * p->kmaxF;
    const int sJ = p->kmaxF;
    const int knoz = p->knoz;
    const int *const flag7 = p->flag7;
    const bool ydir = (p->j_dir == 1);

    // the start value of this solve where A 321 sets one (the unknowns and the ghost node below the bed);
    // the free-surface node holds the surface potential of the stage. In o4_f, with the two halo columns
    const double *v0 = f;

    if(sv_on)
    {
        if(o4_f.size() != fn.size())
            o4_f.assign(fn.size(), 0.0);

        const double sa = sv_a, sb = sv_b;
        const double *const __restrict fr = fn.data();
        double *const __restrict fo = o4_f.data();

        const int jlo = ydir ? -2 : 0;
        const int jhi = ydir ? p->knoy + 2 : p->knoy;

        for(i = -2; i < p->knox + 2; ++i)
            for(j = jlo; j < jhi; ++j)
            {
                k = 0;
                const int c0 = FIJK;

                for(int kk = -1; kk < knoz; ++kk)
                    fo[c0 + kk] = sa * f[c0 + kk] + sb * fr[c0 + kk];

                fo[c0 + knoz] = f[c0 + knoz];
            }

        v0 = fo;
    }

    const double *const __restrict v = v0;

    // the five values of a stencil along one direction: st the index step, w[m] whether column m-2 is wet,
    // pl[0..3] whether a non-fluid node at m-2 = -2, -1, 1, 2 is a plain wall (dFi/dn = 0, as the row of the
    // matrix has it): the values behind a wall are the mirror image at its face. false: no fourth-order
    // stencil here (a dry column, the wave maker or an open boundary among the four neighbours)
    auto stencil = [&](int c0, int kk, int st, const bool *w, const bool *pl, int *src)
    {
        const int q = c0 + kk;
        auto fl = [&](int m)
        { return w[m + 2] && flag7[q + m * st] > 0; };

        src[0] = -2;
        src[1] = -1;
        src[2] = 0;
        src[3] = 1;
        src[4] = 2;

        if(!fl(-1))
        {
            if(!(pl[1] && flag7[q - st] < 0))
                return false;
            src[1] = 0;
            src[0] = 1;
        }
        else if(!fl(-2))
        {
            if(!(pl[0] && flag7[q - 2 * st] < 0))
                return false;
            src[0] = -1;
        }

        if(!fl(1))
        {
            if(!(pl[2] && flag7[q + st] < 0))
                return false;
            src[3] = 0;
            src[4] = -1;
        }
        else if(!fl(2))
        {
            if(!(pl[3] && flag7[q + 2 * st] < 0))
                return false;
            src[4] = 1;
        }

        for(int m = 0; m < 5; ++m)
            if(!fl(src[m]))
                return false;

        return true;
    };

    if(int(o4_hx.size()) != knoz + 2)
    {
        o4_hx.assign(knoz + 2, 0.0);
        o4_hy.assign(knoz + 2, 0.0);
        o4_dx.assign(knoz + 2, 0.0);
        o4_dy.assign(knoz + 2, 0.0);
    }

    double *const __restrict hx = o4_hx.data(), *const __restrict hy = o4_hy.data();
    double *const __restrict dx = o4_dx.data(), *const __restrict dy = o4_dy.data();

    n = 0;
    ILOOP
    JLOOP
    {
        k = 0;
        const int c0 = FIJK;

        const bool wP = (p->wet[IJ] == 1);
        const bool wx[5] = {p->wet[Im2J] == 1, p->wet[Im1J] == 1, wP, p->wet[Ip1J] == 1, p->wet[Ip2J] == 1};
        const bool wy[5] = {ydir && p->wet[IJm2] == 1, ydir && p->wet[IJm1] == 1, wP, ydir && p->wet[IJp1] == 1, ydir && p->wet[IJp2] == 1};

        // plain walls in x as ghostcell::fivec and the rows have them (not the wave maker B 98 3/4, not the
        // active beach B 99 3/4); in y every boundary is one
        const bool px[4] = {(p->B98 < 3 || c->bc(i - 2, j) == 0), (p->B98 < 3 || c->bc(i - 1, j) == 0),
                            (p->B99 < 3 && c->bc(i + 1, j) != 2), (p->B99 < 3 && c->bc(i + 2, j) != 2)};
        const bool py[4] = {true, true, true, true};

        if(!wP)
        {
            KLOOP
            if(p->flag4[IJK] > 0)
                ++n;

            continue;
        }

        // the stencils of the column: the flags of the sigma grid are those of the column (no bodies here),
        // taken from its bottom and its top row
        int sx5[5], sy5[5], tmp[5];
        bool xon = stencil(c0, 0, sI, wx, px, sx5) && stencil(c0, knoz - 1, sI, wx, px, tmp);
        bool yon = ydir && stencil(c0, 0, sJ, wy, py, sy5) && stencil(c0, knoz - 1, sJ, wy, py, tmp);

        if(!xon && !yon)
        {
            KLOOP
            if(p->flag4[IJK] > 0)
                ++n;

            continue;
        }

        // per direction: d = (D4 - D2) v of the second derivative, h = (D4 - D2) v of the first derivative
        // without the vertical difference; the correction of row k is d(k) + 2 sig (h(k+1) - h(k-1))/dzc
        if(xon)
        {
            const double dxn = 1.0 / (p->DXP[IP] * p->DXN[IP]);
            const double dxs = 1.0 / (p->DXP[IM1] * p->DXN[IP]);
            const double dxc = p->DXP[IP] + p->DXP[IM1];
            // weights on XP; with a wall in the stencil on the mirror images of the nodes at the wall face (the
            // ghost cells of a stretched grid are not the mirror image of the cells in front of the wall)
            const double *w2 = &o4_xx[5 * i];
            const double *w1 = &o4_x[5 * i];
            double m2[5], m1[5];

            if(sx5[0] != -2 || sx5[1] != -1 || sx5[3] != 1 || sx5[4] != 2)
            {
                const double fs = (sx5[1] != -1) ? p->XN[IP] : p->XN[IM1];  // face of a wall on the low side
                const double fn = (sx5[3] != 1) ? p->XN[IP1] : p->XN[IP2];  // on the high side
                double x[5];

                for(int m = 0; m < 5; ++m)
                {
                    const double xs = p->XP[IP + sx5[m]];
                    x[m] = (sx5[m] != m - 2) ? ((m < 2) ? 2.0 * fs - xs : 2.0 * fn - xs) : xs;
                }

                o4_fornberg(x[2], x, 2, m2);
                o4_fornberg(x[2], x, 1, m1);
                w2 = m2;
                w1 = m1;
            }
            const double a2[5] = {w2[0], w2[1] - dxs, w2[2] + dxn + dxs, w2[3] - dxn, w2[4]};
            const double a1[5] = {w1[0], w1[1] + 1.0 / dxc, w1[2], w1[3] - 1.0 / dxc, w1[4]};
            const double *const v0p = v + c0 + sx5[0] * sI, *const v1p = v + c0 + sx5[1] * sI, *const v2p = v + c0 + sx5[2] * sI,
                                *const v3p = v + c0 + sx5[3] * sI, *const v4p = v + c0 + sx5[4] * sI;

            // d has one entry more at each end than is read
            for(int kk = -1; kk <= knoz; ++kk)
            {
                const double u0 = v0p[kk], u1 = v1p[kk], u2 = v2p[kk], u3 = v3p[kk], u4 = v4p[kk];
                hx[kk + 1] = a1[0] * u0 + a1[1] * u1 + a1[2] * u2 + a1[3] * u3 + a1[4] * u4;
                dx[kk + 1] = a2[0] * u0 + a2[1] * u1 + a2[2] * u2 + a2[3] * u3 + a2[4] * u4;
            }
        }

        if(yon)
        {
            const double dyw = 1.0 / (p->DYP[JP] * p->DYN[JP]);
            const double dye = 1.0 / (p->DYP[JM1] * p->DYN[JP]);
            const double dyc = p->DYP[JP] + p->DYP[JM1];
            const double *w2 = &o4_yy[5 * j];
            const double *w1 = &o4_y[5 * j];
            double m2[5], m1[5];

            if(sy5[0] != -2 || sy5[1] != -1 || sy5[3] != 1 || sy5[4] != 2)
            {
                const double fs = (sy5[1] != -1) ? p->YN[JP] : p->YN[JM1];
                const double fn = (sy5[3] != 1) ? p->YN[JP1] : p->YN[JP2];
                double y[5];

                for(int m = 0; m < 5; ++m)
                {
                    const double ys = p->YP[JP + sy5[m]];
                    y[m] = (sy5[m] != m - 2) ? ((m < 2) ? 2.0 * fs - ys : 2.0 * fn - ys) : ys;
                }

                o4_fornberg(y[2], y, 2, m2);
                o4_fornberg(y[2], y, 1, m1);
                w2 = m2;
                w1 = m1;
            }
            const double a2[5] = {w2[0], w2[1] - dye, w2[2] + dyw + dye, w2[3] - dyw, w2[4]};
            const double a1[5] = {w1[0], w1[1] + 1.0 / dyc, w1[2], w1[3] - 1.0 / dyc, w1[4]};
            const double *const v0p = v + c0 + sy5[0] * sJ, *const v1p = v + c0 + sy5[1] * sJ, *const v2p = v + c0 + sy5[2] * sJ,
                                *const v3p = v + c0 + sy5[3] * sJ, *const v4p = v + c0 + sy5[4] * sJ;

            // d has one entry more at each end than is read
            for(int kk = -1; kk <= knoz; ++kk)
            {
                const double u0 = v0p[kk], u1 = v1p[kk], u2 = v2p[kk], u3 = v3p[kk], u4 = v4p[kk];
                hy[kk + 1] = a1[0] * u0 + a1[1] * u1 + a1[2] * u2 + a1[3] * u3 + a1[4] * u4;
                dy[kk + 1] = a2[0] * u0 + a2[1] * u1 + a2[2] * u2 + a2[3] * u3 + a2[4] * u4;
            }
        }

        fnpf_sigma_col col;

        if(p->sigx == nullptr)
            col.set(p, c, i, j);

        KLOOP
        if(p->flag4[IJK] > 0)
        {
            const int q = c0 + k;

            if(flag7[q] > 0)
            {
                const double dzc = p->DZN[KP] + p->DZN[KM1];
                double corr = 0.0;

                if(xon)
                {
                    const double sx = p->sigx != nullptr ? p->sigx[q] : col.sx(p->ZN[KP]);
                    corr += dx[k + 1] + 2.0 * sx * (hx[k + 2] - hx[k]) / dzc;
                }

                if(yon)
                {
                    const double sy = p->sigy != nullptr ? p->sigy[q] : col.sy(p->ZN[KP]);
                    corr += dy[k + 1] + 2.0 * sy * (hy[k + 2] - hy[k]) / dzc;
                }

                rhs[n] += corr;
            }

            ++n;
        }
    }
}
