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

#include "fnpf_iwave.h"
#include "ghostcell.h"
#include "lexer.h"
#include <algorithm>
#include <cmath>

//  Node values of the two layers, read from the REEFMG solution vector.
//  Lower layer: nodes 0..Nl-1 are unknowns, node Nl is the interface and is
//  eliminated with the dynamic condition phi_l^I = R X - psi.
//  Upper layer: node 0 is the interface unknown X, node Nu the free surface.
double fnpf_iwave::phiL(int ii, int jj, int jl, slice &s)
{
    const sc_level &L = mg.fine();

    if(jl < Nl)
        return L.u[L.idx(ii, jj, jl)];

    return R * L.u[L.idx(ii, jj, Nl)] - s(ii, jj);
}

double fnpf_iwave::phiU(int ii, int jj, int ju, slice &f)
{
    const sc_level &L = mg.fine();

    if(ju < Nu)
        return L.u[L.idx(ii, jj, Nl + ju)];

    return f(ii, jj);
}

//  Halo of the solution: neighbour ranks through REEFMG, walls by the same
//  zero-gradient condition the operator uses.
void fnpf_iwave::solution_halo(lexer *p)
{
    sc_level &L = mg.fine();
    mg.halo(L);

    const int nx = L.nx, ny = L.ny;

    for(j = 0; j < ny; ++j)
    {
        i = 0;
        if(p->flagslice4[Im1J] < 0)
            for(int k = 0; k < NZ; ++k)
                L.u[L.idx(-1, j, k)] = L.u[L.idx(0, j, k)];

        i = nx - 1;
        if(p->flagslice4[Ip1J] < 0)
            for(int k = 0; k < NZ; ++k)
                L.u[L.idx(nx, j, k)] = L.u[L.idx(nx - 1, j, k)];
    }

    for(i = 0; i < nx; ++i)
    {
        j = 0;
        if(p->flagslice4[IJm1] < 0 || p->j_dir == 0)
            for(int k = 0; k < NZ; ++k)
                L.u[L.idx(i, -1, k)] = L.u[L.idx(i, 0, k)];

        j = ny - 1;
        if(p->flagslice4[IJp1] < 0 || p->j_dir == 0)
            for(int k = 0; k < NZ; ++k)
                L.u[L.idx(i, ny, k)] = L.u[L.idx(i, ny - 1, k)];
    }

    // interior solid columns (flagslice4<0 inside the box): mirror from the
    // fluid side is not defined uniquely; their rows are identity rows and
    // the Neumann coefficients below never read them.
}

void fnpf_iwave::laplace(lexer *p, ghostcell *pgc, slice &e, slice &f, slice &l, slice &s)
{
    const double t0 = pgc->timer();

    // the first solve starts from zero: converge the lagged terms
    const int nouter = first_solve ? 10 : 1 + picard;
    curf = &f;
    curs = &s;
    first_solve = false;

    for(int qo = 0; qo < nouter; ++qo)
    {
        solution_halo(p);

        assemble(p, e, f, l, s);

        mg.coarsen();

        double relres = 1.0;
        const int it = mg.solve_auto(p->N44, p->N46, relres, 1, 1, solve_mode);

        itsum += it;
        ++nsolve;

        if(it >= p->N46 && p->mpirank == 0)
            cout << "FNPF-IW REEFMG WARNING - iteration limit N 46 reached, res " << relres << endl;
    }

    solution_halo(p);
    velocities(p, pgc, e, f, l, s);

    tsolve += pgc->timer() - t0;
}

//  Transformed Laplace equation in either layer,
//      Phi_xx + Phi_yy + lap(sigma) Phi_s + 2 grad(sigma).grad(Phi_s) + S Phi_ss = 0,
//      S = |grad sigma|^2 + sigma_z^2,
//  with the cross derivatives lagged into the right-hand side.  Rows in the
//  REEF3D convention: positive diagonal, off-diagonals of the negated
//  operator; n/s = i+1/i-1, w/e = j+1/j-1, t/b = k+1/k-1.
void fnpf_iwave::assemble(lexer *p, slice &e, slice &f, slice &l, slice &s)
{
    sc_level &L = mg.fine();
    const double ydir = p->j_dir == 1 ? 1.0 : 0.0;
    const bool fp32 = (mg.precision() == 32);

    // the second-order rows: the matrix of the V-cycle (fp32 for A 470 4) or
    // of the whole solve (fp64)
    auto setrow = [&](long q, double mp, double mn, double ms, double mw, double me, double mt, double mb)
    {
        if(fp32)
        {
            L.pf[q] = float(mp);
            L.nf[q] = float(mn);
            L.sf[q] = float(ms);
            L.wf[q] = float(mw);
            L.ef[q] = float(me);
            L.tf[q] = float(mt);
            L.bf[q] = float(mb);
        }
        else
        {
            L.p[q] = mp;
            L.n[q] = mn;
            L.s[q] = ms;
            L.w[q] = mw;
            L.e[q] = me;
            L.t[q] = mt;
            L.b[q] = mb;
        }
    };

    // d/dsigma at a node from the current iterate: interior 3-point weights,
    // one-sided at the bed and at the interface
    auto dsL = [&](int ii, int jj, int jl) -> double
    {
        if(jl == 0)
        {
            double v = 0.0;
            for(int q = 0; q < nB; ++q)
                v += wB[q] * phiL(ii, jj, q, s);
            return v;
        }
        if(jl == Nl)
        {
            double v = 0.0;
            for(int q = 0; q < nIL; ++q)
                v += wIL[q] * phiL(ii, jj, Nl - q, s);
            return v;
        }
        if(vorder == 4)
        {
            double v = 0.0;
            const int l0 = lol[jl];
            for(int q = 0; q < npt; ++q)
                v += h1l[jl * npt + q] * phiL(ii, jj, l0 + q, s);
            return v;
        }
        return l1m[jl] * phiL(ii, jj, jl - 1, s) + l10[jl] * phiL(ii, jj, jl, s) + l1p[jl] * phiL(ii, jj, jl + 1, s);
    };

    auto dsU = [&](int ii, int jj, int ju) -> double
    {
        if(ju == 0)
        {
            double v = 0.0;
            for(int q = 0; q < nIU; ++q)
                v += wIU[q] * phiU(ii, jj, q, f);
            return v;
        }
        if(vorder == 4)
        {
            double v = 0.0;
            const int l0 = lou[ju];
            for(int q = 0; q < npt; ++q)
                v += h1u[ju * npt + q] * phiU(ii, jj, l0 + q, f);
            return v;
        }
        return u1m[ju] * phiU(ii, jj, ju - 1, f) + u10[ju] * phiU(ii, jj, ju, f) + u1p[ju] * phiU(ii, jj, ju + 1, f);
    };

    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            const long c0 = L.idx(i, j, 0);

            if(p->flagslice4[IJ] < 0)
            {
                for(int k = 0; k < NZ; ++k)
                {
                    const long q = c0 + k;
                    setrow(q, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    L.f[q] = 0.0;
                    L.u[q] = 0.0;
                    L.act[q] = 0;
                }
                continue;
            }

            const bool wS_ = p->flagslice4[Im1J] < 0;
            const bool wN_ = p->flagslice4[Ip1J] < 0;
            const bool wE_ = p->flagslice4[IJm1] < 0 || p->j_dir == 0;
            const bool wW_ = p->flagslice4[IJp1] < 0 || p->j_dir == 0;

            const double dxn = 1.0 / (p->DXP[IP] * p->DXN[IP]);
            const double dxs = 1.0 / (p->DXP[IM1] * p->DXN[IP]);
            const double dyw = 1.0 / (p->DYP[JP] * p->DYN[JP]) * ydir;
            const double dye = 1.0 / (p->DYP[JM1] * p->DYN[JP]) * ydir;
            const double hxy = dxn + dxs + dyw + dye;

            const double dxc = p->DXP[IP] + p->DXP[IM1];
            const double dyc = p->DYP[JP] + p->DYP[JM1];

            const double Du = du(i, j), Dl = dl(i, j);
            const double Ex = ex(i, j), Ey = ey(i, j) * ydir, Exx = exx(i, j), Eyy = eyy(i, j) * ydir;
            const double Lx = lx(i, j), Ly = ly(i, j) * ydir, Lxx = lxx(i, j), Lyy = lyy(i, j) * ydir;
            const double Bx = bx(i, j), By = by(i, j) * ydir, Bxx = bxx(i, j), Byy = byy(i, j) * ydir;

            // Neumann walls: the neighbour value equals the own value
            auto walls = [&](double &mp, double &mn, double &ms, double &mw, double &me)
            {
                if(wS_)
                {
                    mp += ms;
                    ms = 0.0;
                }
                if(wN_)
                {
                    mp += mn;
                    mn = 0.0;
                }
                if(wE_)
                {
                    mp += me;
                    me = 0.0;
                }
                if(wW_)
                {
                    mp += mw;
                    mw = 0.0;
                }
            };

            // ---------------------------------------------------------- lower layer
            for(int jl = 0; jl < Nl; ++jl)
            {
                const long q = c0 + jl;
                const double sg = sgl[jl];

                const double sx = -((1.0 - sg) * Bx + sg * Lx) / Dl;
                const double sy = -((1.0 - sg) * By + sg * Ly) / Dl;
                const double sxx = -((1.0 - sg) * Bxx + sg * Lxx) / Dl - 2.0 * sx * (Lx - Bx) / Dl;
                const double syy = -((1.0 - sg) * Byy + sg * Lyy) / Dl - 2.0 * sy * (Ly - By) / Dl;
                const double sz = 1.0 / Dl;
                const double S = sx * sx + sy * sy + sz * sz;
                const double Ls = sxx + syy;

                double mp, mn, ms, mw, me, mt, mb, rv;

                // lagged cross derivatives
                rv = 2.0 * sx * (dsL(i + 1, j, jl) - dsL(i - 1, j, jl)) / dxc + 2.0 * sy * (dsL(i, j + 1, jl) - dsL(i, j - 1, jl)) / dyc * ydir;

                const double mcross = rv;

                if(jl == 0)
                {
                    // bed: ghost node removed with the bed Neumann condition
                    //   Phi_s = G (Bx Phi_x + By Phi_y),  G = d_l/(1+|grad zb|^2)
                    const double d1 = sgl[1];
                    const double Gb = Dl / (1.0 + Bx * Bx + By * By);
                    const double C = Ls - 2.0 * S / d1;

                    mp = hxy + 2.0 * S / (d1 * d1);
                    mt = -2.0 * S / (d1 * d1);
                    mb = 0.0;
                    mn = -dxn - C * Gb * Bx / dxc;
                    ms = -dxs + C * Gb * Bx / dxc;
                    mw = -dyw - C * Gb * By / dyc * ydir;
                    me = -dye + C * Gb * By / dyc * ydir;
                }
                else
                {
                    mp = hxy - S * l20[jl] - Ls * l10[jl];
                    mt = -(S * l2p[jl] + Ls * l1p[jl]);
                    mb = -(S * l2m[jl] + Ls * l1m[jl]);
                    mn = -dxn;
                    ms = -dxs;
                    mw = -dyw;
                    me = -dye;
                }

                // node below the interface: phi_l^I = R X - psi
                if(jl == Nl - 1)
                {
                    rv += mt * s(i, j);
                    mt *= R;
                }

                walls(mp, mn, ms, mw, me);

                setrow(q, mp, mn, ms, mw, me, mt, mb);
                L.f[q] = rv;
                L.act[q] = 1;

                // fourth order: the Krylov solve is on the five-point operator
                if(vorder == 4)
                    L.f[q] = mcross - row4(p, i, j, jl, 0, f, s);
            }

            // ------------------------------------------------------------ interface
            //  Upper equation at sigma_u=0 and lower equation at sigma_l=1, each with
            //  a mirror ghost node.  Solving each for its sigma derivative and
            //  inserting both into normal-flux continuity,
            //      (1+|grad zeta|^2)(Phi_u,s/d_u - Phi_l,s/d_l) = grad zeta.((1-R) grad X + grad psi),
            //  gives one equation for X in terms of the node above, the node below
            //  and the horizontal neighbours.  It is scaled so that its horizontal
            //  Laplacian has unit weight, like every other row.
            {
                const long q = c0 + Nl;
                const double Dsu = sgu[1];
                const double Dsl = 1.0 - sgl[Nl - 1];

                const double sxu = -Lx / Du, syu = -Ly / Du;
                const double Su = sxu * sxu + syu * syu + 1.0 / (Du * Du);
                const double Lsu = (-Lxx / Du - 2.0 * sxu * (Ex - Lx) / Du) + (-Lyy / Du - 2.0 * syu * (Ey - Ly) / Du);

                const double sxl = -Lx / Dl, syl = -Ly / Dl;
                const double Sl = sxl * sxl + syl * syl + 1.0 / (Dl * Dl);
                const double Lsl = (-Lxx / Dl - 2.0 * sxl * (Lx - Bx) / Dl) + (-Lyy / Dl - 2.0 * syl * (Ly - By) / Dl);

                const double Au = 2.0 * Su / Dsu - Lsu;
                const double Al = 2.0 * Sl / Dsl + Lsl;
                const double Gi = 1.0 + Lx * Lx + Ly * Ly;

                const double wuu = Gi / (Au * Du);
                const double wll = Gi / (Al * Dl);
                const double W = wuu + R * wll;

                const double cu = 2.0 * Su * wuu / (Dsu * Dsu * W);
                const double cl = 2.0 * Sl * wll / (Dsl * Dsl * W);

                const double qx = (1.0 - R) * Lx / (W * dxc);
                const double qy = (1.0 - R) * Ly / (W * dyc) * ydir;

                double mp = hxy + cu + R * cl;
                double mt = -cu;
                double mb = -cl;
                double mn = -dxn + qx;
                double ms = -dxs - qx;
                double mw = -dyw + qy;
                double me = -dye - qy;

                // lagged cross derivatives of both layers at the interface
                const double Mu = 2.0 * sxu * (dsU(i + 1, j, 0) - dsU(i - 1, j, 0)) / dxc + 2.0 * syu * (dsU(i, j + 1, 0) - dsU(i, j - 1, 0)) / dyc * ydir;
                const double Ml = 2.0 * sxl * (dsL(i + 1, j, Nl) - dsL(i - 1, j, Nl)) / dxc + 2.0 * syl * (dsL(i, j + 1, Nl) - dsL(i, j - 1, Nl)) / dyc * ydir;

                // known psi terms
                const double lapsi = dxn * (s(i + 1, j) - s(i, j)) - dxs * (s(i, j) - s(i - 1, j)) + dyw * (s(i, j + 1) - s(i, j)) - dye * (s(i, j) - s(i, j - 1));
                const double gzgp = Lx * (s(i + 1, j) - s(i - 1, j)) / dxc + Ly * (s(i, j + 1) - s(i, j - 1)) / dyc * ydir;

                double rv = (wuu * Mu + wll * (Ml - lapsi + 2.0 * Sl * s(i, j) / (Dsl * Dsl)) - gzgp) / W;

                walls(mp, mn, ms, mw, me);

                setrow(q, mp, mn, ms, mw, me, mt, mb);
                L.f[q] = rv;
                L.act[q] = 1;

                // fourth order: the Krylov solve is on the five-point operator
                if(vorder == 4)
                    L.f[q] = -row4(p, i, j, Nl, 0, f, s);
            }

            // ---------------------------------------------------------- upper layer
            for(int ju = 1; ju < Nu; ++ju)
            {
                const long q = c0 + Nl + ju;
                const double sg = sgu[ju];

                const double sx = -((1.0 - sg) * Lx + sg * Ex) / Du;
                const double sy = -((1.0 - sg) * Ly + sg * Ey) / Du;
                const double sxx = -((1.0 - sg) * Lxx + sg * Exx) / Du - 2.0 * sx * (Ex - Lx) / Du;
                const double syy = -((1.0 - sg) * Lyy + sg * Eyy) / Du - 2.0 * sy * (Ey - Ly) / Du;
                const double sz = 1.0 / Du;
                const double S = sx * sx + sy * sy + sz * sz;
                const double Ls = sxx + syy;

                double mp = hxy - S * u20[ju] - Ls * u10[ju];
                double mt = -(S * u2p[ju] + Ls * u1p[ju]);
                double mb = -(S * u2m[ju] + Ls * u1m[ju]);
                double mn = -dxn;
                double ms = -dxs;
                double mw = -dyw;
                double me = -dye;

                double rv = 2.0 * sx * (dsU(i + 1, j, ju) - dsU(i - 1, j, ju)) / dxc + 2.0 * sy * (dsU(i, j + 1, ju) - dsU(i, j - 1, ju)) / dyc * ydir;

                const double mcross = rv;

                // free surface: Dirichlet Phi_s
                if(ju == Nu - 1)
                {
                    rv -= mt * f(i, j);
                    mt = 0.0;
                }

                walls(mp, mn, ms, mw, me);

                setrow(q, mp, mn, ms, mw, me, mt, mb);
                L.f[q] = rv;
                L.act[q] = 1;

                // fourth order: the Krylov solve is on the five-point operator
                if(vorder == 4)
                    L.f[q] = mcross - row4(p, i, j, Nl + ju, 0, f, s);
            }

            // column ends: nothing beyond the bed and the surface
            if(fp32)
            {
                L.bf[c0] = 0.0f;
                L.tf[c0 + NZ - 1] = 0.0f;
            }
            else
            {
                L.b[c0] = 0.0;
                L.t[c0 + NZ - 1] = 0.0;
            }
        }
}

//  Vertical velocities at the free surface and on both sides of the
//  interface, one-sided in sigma (up to four nodes).
void fnpf_iwave::velocities(lexer *p, ghostcell *pgc, slice &e, slice &f, slice &l, slice &s)
{
    SLICELOOP4
    {
        const sc_level &Lv = mg.fine();
        X(i, j) = Lv.u[Lv.idx(i, j, Nl)];

        double v = 0.0;
        for(int q = 0; q < nS; ++q)
            v += wS[q] * phiU(i, j, Nu - q, f);
        ws(i, j) = v / du(i, j);

        v = 0.0;
        for(int q = 0; q < nIU; ++q)
            v += wIU[q] * phiU(i, j, q, f);
        wu(i, j) = v / du(i, j);

        v = 0.0;
        for(int q = 0; q < nIL; ++q)
            v += wIL[q] * phiL(i, j, Nl - q, s);
        wl(i, j) = v / dl(i, j);
    }

    bc_slice(p, pgc, X);
    bc_slice(p, pgc, ws);
    bc_slice(p, pgc, wu);
    bc_slice(p, pgc, wl);
}

//  Fourth-order vertical operator (A 470 4).  One row of the Laplace equation
//  (nodes), of the bed-Neumann Laplace equation (k=0) or of normal-flux
//  continuity (interface), with five-point sigma stencils and the same
//  horizontal operator and row scaling as the second-order rows.
//    x != 0: linear part, unknowns from x, the known values (Phi_s, psi) zero
//    x == 0: known part only, unknowns zero
//  The Krylov iteration of REEFMG runs on this operator (fine_apply), the
//  V-cycle preconditioner on the second-order matrix, so the fourth-order
//  system is solved to tolerance in every solve, without any lag.
double fnpf_iwave::row4(lexer *p, int ii, int jj, int k, const double *x, slice &f, slice &s)
{
    const sc_level &L = mg.fine();
    const double ydir = p->j_dir == 1 ? 1.0 : 0.0;

    i = ii;
    j = jj;

    // neighbours, Neumann walls: own column
    const int ip = (p->flagslice4[Ip1J] < 0 ? i : i + 1);
    const int im = (p->flagslice4[Im1J] < 0 ? i : i - 1);
    const int jp = (p->j_dir == 0 || p->flagslice4[IJp1] < 0 ? j : j + 1);
    const int jm = (p->j_dir == 0 || p->flagslice4[IJm1] < 0 ? j : j - 1);

    auto vL = [&](int a, int b, int jl) -> double
    {
        if(x)
            return (jl < Nl ? x[L.idx(a, b, jl)] : R * x[L.idx(a, b, Nl)]);
        return (jl < Nl ? 0.0 : -s(a, b));
    };
    auto vU = [&](int a, int b, int ju) -> double
    {
        if(x)
            return (ju < Nu ? x[L.idx(a, b, Nl + ju)] : 0.0);
        return (ju < Nu ? 0.0 : f(a, b));
    };

    const double dxn = 1.0 / (p->DXP[IP] * p->DXN[IP]);
    const double dxs = 1.0 / (p->DXP[IM1] * p->DXN[IP]);
    const double dyw = 1.0 / (p->DYP[JP] * p->DYN[JP]) * ydir;
    const double dye = 1.0 / (p->DYP[JM1] * p->DYN[JP]) * ydir;
    const double dxc = p->DXP[IP] + p->DXP[IM1];
    const double dyc = p->DYP[JP] + p->DYP[JM1];

    const double Du = du(i, j), Dl = dl(i, j);
    const double Ex = ex(i, j), Ey = ey(i, j) * ydir, Exx = exx(i, j), Eyy = eyy(i, j) * ydir;
    const double Lx = lx(i, j), Ly = ly(i, j) * ydir, Lxx = lxx(i, j), Lyy = lyy(i, j) * ydir;
    const double Bx = bx(i, j), By = by(i, j) * ydir, Bxx = bxx(i, j), Byy = byy(i, j) * ydir;

    // ------------------------------------------------------------ lower layer
    if(k < Nl)
    {
        const int jl = k;
        const double sg = sgl[jl];
        const double sx = -((1.0 - sg) * Bx + sg * Lx) / Dl;
        const double sy = -((1.0 - sg) * By + sg * Ly) / Dl;
        const double sxx = -((1.0 - sg) * Bxx + sg * Lxx) / Dl - 2.0 * sx * (Lx - Bx) / Dl;
        const double syy = -((1.0 - sg) * Byy + sg * Lyy) / Dl - 2.0 * sy * (Ly - By) / Dl;
        const double S = sx * sx + sy * sy + 1.0 / (Dl * Dl);
        const double Ls = sxx + syy;

        const double v0 = vL(i, j, jl);
        const double lh = dxn * (vL(ip, j, jl) - v0) - dxs * (v0 - vL(im, j, jl)) + dyw * (vL(i, jp, jl) - v0) - dye * (v0 - vL(i, jm, jl));
        double d1 = 0.0, d2 = 0.0;

        if(jl == 0)
        {
            const double Gb = Dl / (1.0 + Bx * Bx + By * By);
            d1 = Gb * (Bx * (vL(ip, j, 0) - vL(im, j, 0)) / dxc + By * (vL(i, jp, 0) - vL(i, jm, 0)) / dyc * ydir);
            for(int q = 0; q < 4; ++q)
                d2 += hb2[q] * vL(i, j, q);
            d2 += hb2d * d1;
        }
        else
        {
            const int l0 = lol[jl];
            for(int q = 0; q < npt; ++q)
            {
                const double v = vL(i, j, l0 + q);
                d1 += h1l[jl * npt + q] * v;
                d2 += h2l[jl * npt + q] * v;
            }
        }
        return -(lh + S * d2 + Ls * d1);
    }

    // -------------------------------------------------------------- interface
    if(k == Nl)
    {
        const double Dsu = sgu[1];
        const double Dsl = 1.0 - sgl[Nl - 1];
        const double sxu = -Lx / Du, syu = -Ly / Du;
        const double Su = sxu * sxu + syu * syu + 1.0 / (Du * Du);
        const double Lsu = (-Lxx / Du - 2.0 * sxu * (Ex - Lx) / Du) + (-Lyy / Du - 2.0 * syu * (Ey - Ly) / Du);
        const double sxl = -Lx / Dl, syl = -Ly / Dl;
        const double Sl = sxl * sxl + syl * syl + 1.0 / (Dl * Dl);
        const double Lsl = (-Lxx / Dl - 2.0 * sxl * (Lx - Bx) / Dl) + (-Lyy / Dl - 2.0 * syl * (Ly - By) / Dl);
        const double Au = 2.0 * Su / Dsu - Lsu;
        const double Al = 2.0 * Sl / Dsl + Lsl;
        const double Gi = 1.0 + Lx * Lx + Ly * Ly;
        const double W = Gi / (Au * Du) + R * Gi / (Al * Dl);

        double dpu = 0.0, dpl = 0.0;
        for(int q = 0; q < nIU; ++q)
            dpu += wIU[q] * vU(i, j, q);
        for(int q = 0; q < nIL; ++q)
            dpl += wIL[q] * vL(i, j, Nl - q);

        const double Xx = (vU(ip, j, 0) - vU(im, j, 0)) / dxc;
        const double Xy = (vU(i, jp, 0) - vU(i, jm, 0)) / dyc * ydir;
        const double px = x ? 0.0 : (s(ip, j) - s(im, j)) / dxc;
        const double py = x ? 0.0 : (s(i, jp) - s(i, jm)) / dyc * ydir;

        return -(Gi * (dpu / Du - dpl / Dl) - (Lx * ((1.0 - R) * Xx + px) + Ly * ((1.0 - R) * Xy + py))) / W;
    }

    // ------------------------------------------------------------ upper layer
    const int ju = k - Nl;
    const double sg = sgu[ju];
    const double sx = -((1.0 - sg) * Lx + sg * Ex) / Du;
    const double sy = -((1.0 - sg) * Ly + sg * Ey) / Du;
    const double sxx = -((1.0 - sg) * Lxx + sg * Exx) / Du - 2.0 * sx * (Ex - Lx) / Du;
    const double syy = -((1.0 - sg) * Lyy + sg * Eyy) / Du - 2.0 * sy * (Ey - Ly) / Du;
    const double S = sx * sx + sy * sy + 1.0 / (Du * Du);
    const double Ls = sxx + syy;

    const double v0 = vU(i, j, ju);
    const double lh = dxn * (vU(ip, j, ju) - v0) - dxs * (v0 - vU(im, j, ju)) + dyw * (vU(i, jp, ju) - v0) - dye * (v0 - vU(i, jm, ju));
    double d1 = 0.0, d2 = 0.0;
    const int l0 = lou[ju];
    for(int q = 0; q < npt; ++q)
    {
        const double v = vU(i, j, l0 + q);
        d1 += h1u[ju * npt + q] * v;
        d2 += h2u[ju * npt + q] * v;
    }
    return -(lh + S * d2 + Ls * d1);
}

//  y = A4 x for REEFMG's Krylov iteration (sc_operator, fp32 mode).
void fnpf_iwave::fine_apply(const sc_level &L, const double *x, double *y)
{
    lexer *p = pl;

    for(int a = 0; a < L.nx; ++a)
        for(int b = 0; b < L.ny; ++b)
        {
            i = a;
            j = b;
            const long c0 = L.idx(a, b, 0);

            if(p->flagslice4[IJ] < 0)
            {
                for(int k = 0; k < NZ; ++k)
                    y[c0 + k] = x[c0 + k];
                continue;
            }

            for(int k = 0; k < NZ; ++k)
                y[c0 + k] = row4(p, a, b, k, x, *curf, *curs);
        }
}
