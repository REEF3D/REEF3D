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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include "definitions.h"
#include "fnpf_iwave.h"
#include "lexer.h"
#include <algorithm>
#include <cmath>

//  Fornberg (1988) weights for the derivatives 0..m at x0 on the nodes
//  x[0..n-1].  Result c[d*n + j]: weight of node j for derivative d.
void fnpf_iwave::fornberg(int m, double x0, const double *x, int n, double *c)
{
    for(int q = 0; q < (m + 1) * n; ++q)
        c[q] = 0.0;

    double c1 = 1.0, c4 = x[0] - x0;
    c[0] = 1.0;

    for(int i = 1; i < n; ++i)
    {
        const int mn = (i < m ? i : m);
        double c2 = 1.0;
        const double c5 = c4;
        c4 = x[i] - x0;

        for(int j = 0; j < i; ++j)
        {
            const double c3 = x[i] - x[j];
            c2 *= c3;

            if(j == i - 1)
            {
                for(int d = mn; d >= 1; --d)
                    c[d * n + i] = c1 * (d * c[(d - 1) * n + i - 1] - c5 * c[d * n + i - 1]) / c2;

                c[i] = -c1 * c5 * c[i - 1] / c2;
            }

            for(int d = mn; d >= 1; --d)
                c[d * n + j] = (c4 * c[d * n + j] - d * c[(d - 1) * n + j]) / c3;

            c[j] = c4 * c[j] / c3;
        }
        c1 = c2;
    }
}

//  Weights of the m-th derivative at x0 of the polynomial through the values
//  at x[0..n-1] and, with hasd, also through the first derivative at xd
//  (weight w[n]).  Small dense solve, n <= 6.
void fnpf_iwave::polyweights(const double *x, int n, double x0, int m, bool hasd, double xd, double *w)
{
    const int N = n + (hasd ? 1 : 0);
    double V[7][7], I[7][7];

    for(int r = 0; r < N; ++r)
        for(int c = 0; c < N; ++c)
        {
            V[r][c] = 0.0;
            I[r][c] = (r == c ? 1.0 : 0.0);
        }

    for(int r = 0; r < n; ++r)
    {
        double v = 1.0;
        for(int c = 0; c < N; ++c)
        {
            V[r][c] = v;
            v *= (x[r] - x0);
        }
    }

    if(hasd)
    {
        double v = 1.0;
        V[n][0] = 0.0;
        for(int c = 1; c < N; ++c)
        {
            V[n][c] = double(c) * v;
            v *= (xd - x0);
        }
    }

    // Gauss-Jordan with partial pivoting: I = V^-1
    for(int c = 0; c < N; ++c)
    {
        int piv = c;
        for(int r = c + 1; r < N; ++r)
            if(fabs(V[r][c]) > fabs(V[piv][c]))
                piv = r;
        for(int q = 0; q < N; ++q)
        {
            std::swap(V[c][q], V[piv][q]);
            std::swap(I[c][q], I[piv][q]);
        }

        const double d = V[c][c];
        for(int q = 0; q < N; ++q)
        {
            V[c][q] /= d;
            I[c][q] /= d;
        }

        for(int r = 0; r < N; ++r)
            if(r != c)
            {
                const double fct = V[r][c];
                for(int q = 0; q < N; ++q)
                {
                    V[r][q] -= fct * V[c][q];
                    I[r][q] -= fct * I[c][q];
                }
            }
    }

    // p(x) = sum_c a_c (x-x0)^c with a = V^-1 values: d^m p(x0) = m! a_m
    double fac = 1.0;
    for(int q = 2; q <= m; ++q)
        fac *= double(q);

    for(int r = 0; r < N; ++r)
        w[r] = fac * I[m][r];
}

//  The two sigma grids, independent of the single-layer FNPF grid.
//  A 455 0: uniform.  A 455 1: clustered as in Latheef & Kong Yi Ting (2026):
//  the lower layer towards the interface (sine map), the upper layer
//  towards both the interface and the free surface (cosine map).
void fnpf_iwave::grid_ini(lexer *p)
{
    const double pi = 3.14159265358979323846;

    sgl.resize(Nl + 1);
    sgu.resize(Nu + 1);

    for(int j = 0; j <= Nl; ++j)
        sgl[j] = (stretch == 1) ? sin(0.5 * pi * double(j) / double(Nl)) : double(j) / double(Nl);

    for(int j = 0; j <= Nu; ++j)
        sgu[j] = (stretch == 1) ? 0.5 * (1.0 - cos(pi * double(j) / double(Nu))) : double(j) / double(Nu);

    sgl[0] = 0.0;
    sgl[Nl] = 1.0;
    sgu[0] = 0.0;
    sgu[Nu] = 1.0;

    // 3-point weights at the interior nodes (first and second derivative)
    auto interior = [&](const std::vector<double> &s, int N,
                        std::vector<double> &d1m, std::vector<double> &d10, std::vector<double> &d1p,
                        std::vector<double> &d2m, std::vector<double> &d20, std::vector<double> &d2p)
    {
        d1m.assign(N + 1, 0.0);
        d10.assign(N + 1, 0.0);
        d1p.assign(N + 1, 0.0);
        d2m.assign(N + 1, 0.0);
        d20.assign(N + 1, 0.0);
        d2p.assign(N + 1, 0.0);

        double c[9];
        for(int j = 1; j < N; ++j)
        {
            const double xs[3] = {s[j - 1], s[j], s[j + 1]};
            fornberg(2, s[j], xs, 3, c);
            d1m[j] = c[3];
            d10[j] = c[4];
            d1p[j] = c[5];
            d2m[j] = c[6];
            d20[j] = c[7];
            d2p[j] = c[8];
        }
    };

    interior(sgl, Nl, l1m, l10, l1p, l2m, l20, l2p);
    interior(sgu, Nu, u1m, u10, u1p, u2m, u20, u2p);

    // one-sided first derivatives with up to 4 nodes
    auto onesided = [&](const double *xs, int n, double x0, double *w)
    {
        double c[12];
        fornberg(1, x0, xs, n, c);
        for(int q = 0; q < n; ++q)
            w[q] = c[n + q];
    };

    // one-sided derivatives: 4 nodes for the second-order operator, 5 for A 470 4
    const int nos = (vorder == 4 ? 5 : 4);

    nS = MIN(nos, Nu + 1);
    nIU = nS;
    nIL = MIN(nos, Nl + 1);
    nB = nIL;

    double xs[6];
    for(int q = 0; q < nS; ++q)
        xs[q] = sgu[Nu - q];
    onesided(xs, nS, 1.0, wS);

    for(int q = 0; q < nIU; ++q)
        xs[q] = sgu[q];
    onesided(xs, nIU, 0.0, wIU);

    for(int q = 0; q < nIL; ++q)
        xs[q] = sgl[Nl - q];
    onesided(xs, nIL, 1.0, wIL);

    for(int q = 0; q < nB; ++q)
        xs[q] = sgl[q];
    onesided(xs, nB, 0.0, wB);

    // fourth-order interior weights: 5-point windows, shifted at the layer ends
    npt = MIN(5, MIN(Nl, Nu) + 1);

    auto windows = [&](const std::vector<double> &sg, int N, std::vector<int> &lo,
                       std::vector<double> &h1, std::vector<double> &h2)
    {
        lo.assign(N + 1, 0);
        h1.assign((N + 1) * npt, 0.0);
        h2.assign((N + 1) * npt, 0.0);

        double w[7];
        for(int jn = 0; jn <= N; ++jn)
        {
            int l0 = jn - npt / 2;
            l0 = MAX(0, MIN(l0, N - npt + 1));
            lo[jn] = l0;

            polyweights(&sg[l0], npt, sg[jn], 1, false, 0.0, w);
            for(int q = 0; q < npt; ++q)
                h1[jn * npt + q] = w[q];

            polyweights(&sg[l0], npt, sg[jn], 2, false, 0.0, w);
            for(int q = 0; q < npt; ++q)
                h2[jn * npt + q] = w[q];
        }
    };

    windows(sgl, Nl, lol, h1l, h2l);
    windows(sgu, Nu, lou, h1u, h2u);

    // bed: d2/dsigma2 from nodes 0..3 and the Neumann derivative at sigma=0
    {
        double w[7];
        const int nb = MIN(4, Nl + 1);
        polyweights(&sgl[0], nb, 0.0, 2, true, 0.0, w);
        for(int q = 0; q < 4; ++q)
            hb2[q] = (q < nb ? w[q] : 0.0);
        hb2d = w[nb];
    }
}
