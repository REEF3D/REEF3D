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

#include "fdm2D.h"
#include "lexer.h"
#include "sflow_curv.h"
#include "sflow_device.h"
#include "sflow_device_si_kernels.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <vector>

//  The explicit step (A 210 2/3) with the non-hydrostatic pressure A 220 2/3 on the device: the projection of
//  sflow_pjm_quad after each stage (Uest, the bed acceleration phi, the pressure P = p/W 1 of the rows divided by the
//  water depth: symmetric on a uniform grid, solved by the conjugate gradients of the semi-implicit step with its
//  multigrid), the vertical momentum WH with its HLL flux (A 214 1), the dispersion term of A 220 3 (A 224).
//  Curvilinear grids (G 50): the gradients by the chain rule (sflow_curv::grad5), the rows times the cell area as well
//  (L/dn of the faces: symmetric), the non-orthogonal part of the operator on the pressure of before in the right-hand
//  side (sflow_curv::kflux), the flux of WH with the normal velocity of the faces.

//  the set-up: the walls of the cells as the CPU step holds them, the cell a solid copies its wet flag from, the
//  distances of the cell centres, the levels of the solver
void sflow_device::ex_ini(lexer *p, fdm2D *b)
{
    const int mg = increment::marge;

    P.nh = p->A220;
    P.dw = (p->A221 == 2 && p->geo_curv == 0) ? 1 : 0;
    P.adisp = (p->A220 == 3) ? std::max(p->A224, 1.0) : 1.0;
    P.bdisp = (P.adisp - 1.0) / 3.0;
    P.cwn = 1.5 / P.adisp;
    P.nb = snb;

    for(int n = 0; n < ni; ++n)
        set(SIA_DPX, n, p->DXP[std::min(std::max(n - 3, -3), nx + 2) + mg]);
    for(int n = 0; n < nj; ++n)
        set(SIA_DPY, n, p->DYP[std::min(std::max(n - 3, -3), ny + 2) + mg]);

    //  the walls (sflow_pressure_nh::poisson, sflow_pjm_quad::upgrad): 1 x+ closed, 2 x- closed, 4 x+ in- or outflow,
    //  8 x- in- or outflow, 16 y+ outside the fluid, 32 y- outside
    unsigned char *xw = (unsigned char *)(base + off[XNA_XW]);
    for(long q = 0; q < N; ++q)
    {
        xw[q] = 0;
        const int i = int(q / nj) - 3, j = int(q % nj) - 3;

        if(i < 0 || i >= nx || j < 0 || j >= ny)
            continue;

        const long e = q + nj, w = q - nj;
        if(p->flagslice4[e] < 0)
            xw[q] |= (p->IOSL[e] == 0) ? 1 : 4;
        if(p->flagslice4[w] < 0)
            xw[q] |= (p->IOSL[w] == 0) ? 2 : 8;
        if(p->flagslice4[q + 1] < 0)
            xw[q] |= 16;
        if(p->flagslice4[q - 1] < 0)
            xw[q] |= 32;
    }

    //  the cell a solid inside the grid copies its wet flag from (gcsl_start4Vint: the cell of the last entry of the
    //  boundary list, then the corners: a cell with a solid in x and in y gives its flag to the diagonal solid)
    std::vector<double> gs((size_t)N, -1.0);
    for(int n = 0; n < p->gcbsl4_count; ++n)
    {
        const int i = p->gcbsl4[n][0], j = p->gcbsl4[n][1], cs = p->gcbsl4[n][3];
        const int di = (cs == 1) ? -1 : (cs == 4 ? 1 : 0), dj = (cs == 3) ? -1 : (cs == 2 ? 1 : 0);
        const int d = p->gcbsl4[n][2];
        const int gd = (d > 0 && d < 3) ? d : 3;
        const long q = (long)(i + 3) * nj + j + 3;

        for(int k = 1; k <= gd; ++k)
        {
            const int a = i + k * di, c = j + k * dj;
            if(a >= 0 && a < nx && c >= 0 && c < ny)
                gs[(size_t)((long)(a + 3) * nj + c + 3)] = (double)q;
        }
    }
    for(int i = 0; i < nx; ++i)
        for(int j = 0; j < ny; ++j)
        {
            const long q = (long)(i + 3) * nj + j + 3;
            const int *f = p->flagslice4;

            if(f[q] <= 0)
                continue;

            const bool xm = f[q - nj] < 0, xp = f[q + nj] < 0, ym = f[q - 1] < 0, yp = f[q + 1] < 0;

            if(!xm && !xp)
                continue;

            if(xm && ym && f[q - nj - 1] < 0)
                gs[(size_t)(q - nj - 1)] = (double)q;
            if(xm && yp && f[q - nj + 1] < 0)
                gs[(size_t)(q - nj + 1)] = (double)q;
            if(xp && ym && f[q + nj - 1] < 0)
                gs[(size_t)(q + nj - 1)] = (double)q;
            if(xp && yp && f[q + nj + 1] < 0)
                gs[(size_t)(q + nj + 1)] = (double)q;
        }
    for(long q = 0; q < N; ++q)
    {
        const int i = int(q / nj) - 3, j = int(q % nj) - 3;
        set(XNA_GS, q, (i >= 0 && i < nx && j >= 0 && j < ny) ? gs[(size_t)q] : -1.0);
    }

    for(long q = 0; q < N; ++q)
    {
        set(NHA_P, q, 0.0);
        set(NHA_PHI, q, 0.0);
        set(XNA_FDX, q, 0.0);
        set(XNA_FDY, q, 0.0);
    }

    //  curvilinear grid: the Jacobian of the cell gradients and the face distances (sflow_curv::grad5, dnorm), the
    //  non-orthogonal vectors of the x+ and y+ face of each cell (sflow_curv::kvec, for kflux)
    if(p->geo_curv == 1)
    {
        curv_cg(p);

        for(long q = 0; q < N; ++q)
            for(int k = 0; k < 4; ++k)
                set(XNA_KV, 4 * q + k, 0.0);

        for(int i = -2; i < nx + 2; ++i)
            for(int j = -2; j < ny + 2; ++j)
            {
                const long q = (long)(i + 3) * nj + j + 3;
                double kx, ky;
                sflow_curv::kvec(p, 1, i, j, kx, ky);
                set(XNA_KV, 4 * q, std::isfinite(kx) ? kx : 0.0);
                set(XNA_KV, 4 * q + 1, std::isfinite(ky) ? ky : 0.0);
                sflow_curv::kvec(p, 2, i, j, kx, ky);
                set(XNA_KV, 4 * q + 2, std::isfinite(kx) ? kx : 0.0);
                set(XNA_KV, 4 * q + 3, std::isfinite(ky) ? ky : 0.0);
            }
    }

    //  the relative tolerance of the pressure, as the semi-implicit step (sflow_device_si.cpp)
    xtol = (bits == 32) ? 1.0e-5 : 1.0e-12;
    if(const char *e = getenv("REEF3D_SFLOW_DEVICE_XSYNC"))
        xsync = atoi(e) != 0;
    if(const char *e = getenv("REEF3D_SFLOW_DEVICE_XTOL"))
        xtol = atof(e);
}

//  the state of the CPU: WH, W, the pressure
void sflow_device::ex_push(lexer *p, fdm2D *b)
{
    for(long q = 0; q < N; ++q)
    {
        set(NHA_WH, q, b->WH.V[q]);
        set(XNA_W, q, b->W.V[q]);
        set(NHA_P, q, b->press.V[q] / p->W1);
    }
}

//  a field outside the fluid as the CPU fills it with a Neumann condition (gcsl_start4, labels 4: the cell next to
//  it; the corners of dgcslpol4)
void sflow_device::ex_neu(int a)
{
    {
        const int x[1] = {a};
        launch(XK_HX, x, 1, ny, 6);
    }
    {
        const int x[1] = {a};
        launch(XK_HY, x, 1, 6, nx);
    }

    if(ngl + ndg == 0)
        return;

    if(gpar)
    {
        const int x[2] = {SIA_GX, a};
        launch(XK_SNEU, x, 2, ngx, 1);
    }
    else
    {
        const int x[2] = {SIA_GL, a};
        launch(XK_SNEU1, x, 2, 1, 1);
    }
}

//  the ghost cells of W, WH of the state lv: solids, the closed edges of the grid
void sflow_device::ex_wghost(int lv)
{
    const int E = SFA_ETA0 + lv, L = SFA_EL0 + lv, WH = ex_wh(lv);

    {
        const int a[5] = {XNA_W, WH, E, L, SFA_DEP};
        launch(XK_WHX, a, 5, ny, 6);
    }
    {
        const int a[5] = {XNA_W, WH, E, L, SFA_DEP};
        launch(XK_WHY, a, 5, 6, nx);
    }

    if(ngl == 0)
        return;

    if(gpar)
    {
        const int a[6] = {SIA_GX, XNA_W, WH, E, L, SFA_DEP};
        launch(XK_WGHOST, a, 6, ngx, 1);
    }
    else
    {
        const int a[6] = {SIA_GL, XNA_W, WH, E, L, SFA_DEP};
        launch(XK_WGHOST1, a, 6, 1, 1);
    }
}

//  the start of a stage (state in): Un, Vn, the non-hydrostatic cells, the flux of WH, the dispersion term
void sflow_device::ex_pre(int in)
{
    const int W = SFA_WET0 + wc;
    const int E = SFA_ETA0 + in, L = SFA_EL0 + in;

    {
        const int a[11] = {SFA_ETA0, SFA_EL0, SFA_DEP, SFA_UH0, SFA_VH0, SFA_U, SFA_V, SFA_FL, XNA_UN, XNA_VN, XNA_UN};
        launch(XK_BEGIN, a, 10, ny, nx);
    }

    {
        const int a[12] = {E, L, SFA_U, ex_wh(in), SFA_DEP, W, SFA_CX, SFA_FL, XNA_FWX, shp(), SFA_V, SFA_MET};
        launch(XK_WXFACE, a, 12, ny, nx + 1);
    }
    {
        const int a[12] = {E, L, SFA_V, ex_wh(in), SFA_DEP, W, SFA_CY, SFA_FL, XNA_FWY, shp(), SFA_U, SFA_MET};
        launch(XK_WYFACE, a, 12, ny + 1, nx);
    }

    if(P.bdisp > 0.0)
    {
        {
            const int a[14] = {E, L, SFA_DEP, W, SFA_FL, XNA_GS, SIA_DPX, SIA_DPY, SFA_RDX, SFA_RDY, XNA_ACT};
            launch(XK_ACT, a, 11, ny, nx);
        }
        {
            const int a[10] = {E, L, W, SFA_FL, SIA_DPX, SIA_DPY, XNA_GX, XNA_GY, shp(), SIA_CG};
            launch(XK_GRAD, a, 10, ny, nx);
        }
        ex_neu(XNA_GX);
        ex_neu(XNA_GY);
        {
            const int a[13] = {E, L, SFA_DEP, W, SFA_FL, XNA_ACT, XNA_XW, XNA_GX, XNA_GY, SIA_DPX, SIA_DPY, XNA_LD, SIA_CG};
            launch(XK_LD, a, 13, ny, nx);
        }
        ex_neu(XNA_LD);
        {
            const int a[9] = {XNA_LD, W, SFA_FL, XNA_ACT, SIA_DPX, SIA_DPY, XNA_FDX, XNA_FDY, SIA_CG};
            launch(XK_DISP, a, 9, ny, nx);
        }
    }
}

//  after the momenta of the stage (state in, output out, the wet flags after the stage Wn): WH, the ghost cells, the
//  projection, the velocities, the numerical beach, the ghost cells again
void sflow_device::ex_post(int in, int out)
{
    const int W = SFA_WET0 + wc, Wn = SFA_WET0 + 1 - wc;
    const int E = SFA_ETA0 + out, L = SFA_EL0 + out, UH = SFA_UH0 + out, VH = SFA_VH0 + out, WH = ex_wh(out);

    {
        const int a[16] = {E, L, NHA_WH, ex_wh(in), WH, XNA_W, SFA_DEP, W, Wn, XNA_FWX, XNA_FWY, SFA_RDX, SFA_RDY, SFA_FL, xdf ? SIA_UHD : SFA_DEP,
                           SFA_MET};
        launch(XK_WMOM, a, 16, ny, nx);
    }

    solid_ghosts_e(out);
    ex_wghost(out);
    edges(out, 2);

    //  the non-hydrostatic cells after the stage, Uest, phi
    {
        const int a[14] = {E, L, SFA_DEP, Wn, SFA_FL, XNA_GS, SIA_DPX, SIA_DPY, SFA_RDX, SFA_RDY, XNA_ACT};
        launch(XK_ACT, a, 11, ny, nx);
    }
    {
        const int a[16] = {XNA_ACT, UH, VH, SFA_U, SFA_V, E, L, SFA_DEP, Wn, SFA_FL, NHA_P, SIA_DPX, SIA_DPY, XNA_UE, XNA_VE, SIA_CG};
        launch(XK_QUAD, a, 16, ny, nx);
    }
    {
        const int a[16] = {XNA_ACT, XNA_UE, XNA_VE, XNA_UN, XNA_VN, SFA_DEP, Wn, SFA_FL, SIA_DPX, SIA_DPY, SFA_RDX, SFA_RDY, NHA_PHI, SIA_CG};
        launch(XK_PHI, a, 14, ny, nx);
    }

    //  the rows, the operators of the levels, the residual of the pressure of before
    {
        const int a[23] = {XNA_ACT, SFA_U, SFA_V, XNA_W, E, L, SFA_DEP, Wn, SFA_FL, XNA_XW, NHA_PHI, SIA_DPX, SIA_DPY, SFA_RDX, SFA_RDY,
                           SIA_AXS, SIA_AYS, SIA_RR, XNA_RB, NHA_P, SFA_MET, SIA_CG, XNA_KV};
        launch(XK_ROWS, a, 23, ny, nx);
    }
    si_level(0);
    {
        const int a[4] = {SIA_AXS, SIA_AYS, SIA_RR, SIA_DG};
        launch(SIK_DIAG, a, 4, ny, nx);
    }
    for(int l = 1; l < (int)slx.size(); ++l)
    {
        si_level(l);
        P.j2 = sly[l - 1] + (l == 1 ? 6 : 2);
        P.g2 = (l == 1) ? 3 : 1;
        const int c[7] = {si_la(l - 1, 0), si_la(l - 1, 1), si_la(l - 1, 2), si_la(l, 0), si_la(l, 1), si_la(l, 2), si_la(l, 3)};
        launch(SIK_COARSEN, c, 7, sly[l], slx[l]);
    }
    si_level(0);
    {
        const int a[8] = {NHA_P, XNA_RB, SIA_AXS, SIA_AYS, SIA_DG, SIA_R, SIA_D, SFA_FL};
        launch(XK_RES, a, 8, ny, nx);
    }

    //  the conjugate gradients of the semi-implicit step, with the tolerance of the projection
    if(!ex_cg() && fail.empty())
        fail = "the pressure of the explicit step did not converge";

    {
        const int a[5] = {SIA_D, XNA_ACT, SFA_FL, SIA_NB, NHA_P};
        launch(XK_PUPD, a, 5, ny, nx);
    }
    ex_neu(NHA_P);

    {
        const int a[16] = {XNA_ACT, NHA_P, NHA_PHI, E, L, SFA_DEP, Wn, SFA_FL, SIA_DPX, SIA_DPY, UH, VH, WH, SIA_CG};
        launch(XK_CORR, a, 14, ny, nx);
    }
    {
        const int a[16] = {E, L, SFA_DEP, Wn, SFA_FL, SIA_NB, UH, VH, WH, SFA_U, SFA_V, XNA_W};
        launch(XK_VEL, a, 12, ny, nx);
    }

    if(beach)
    {
        {
            const int a[9] = {SIA_NB, UH, VH, SFA_U, SFA_V, E, L, SFA_DEP, Wn};
            launch(SFK_RLXM, a, 9, ny, nx);
        }
        {
            const int a[3] = {SFA_FL, SIA_NB, NHA_P};
            launch(XK_PRELAX, a, 3, ny, nx);
        }
    }

    //  the relaxation wave generation (B 98 2): the momenta and velocities of the wet cells of the generation zone, W too
    if(gen && (P.gsw & 14) != 0)
    {
        const int a[11] = {SIA_GEN, UH, VH, WH, SFA_U, SFA_V, XNA_W, E, L, SFA_DEP, Wn};
        launch(SFK_GENM, a, 11, P.ngen, 1);
    }

    solid_ghosts_e(out);
    ex_wghost(out);
}

//  the end of the step: a cell that dried has no vertical momentum
void sflow_device::ex_end()
{
    const int Wn = SFA_WET0 + 1 - wc;
    {
        const int a[4] = {NHA_WH, XNA_W, Wn, SFA_FL};
        launch(XK_DRYW, a, 4, ny, nx);
    }
}

//  the time step of the dispersion term of A 220 3: 1/max (1/dx^2 + 1/dy^2) sqrt(g B h^3) of the wet cells, times 1.2
double sflow_device::ex_dtd()
{
    double m = 0.0;
    const long nr = (long)nx * nb;
    for(long r = 0; r < nr; ++r)
        m = std::max(m, get(XNA_RD, r));

    return m > 0.0 ? 1.2 / m : 1.0e20;
}

//  The conjugate gradients of the projection (si_cg with its multigrid) without waiting for the device between
//  iterations: the device stops changing x and r once r.r <= tol^2 r0.r0 (sil_xr with P.ctol), so a predicted number of
//  iterations is queued at once (the most of the last solves plus one), without a wait in the step: r.r, r0.r0 and the
//  iterations of each solve are read at the wait of the time step (ex_check), a solve above the tolerance raises the
//  prediction and is counted. xsync (and the first solve of a run): one wait after the predicted iterations, then
//  iterations two by two until converged (as si_cg). Mac, ship case at dx 0.075 m: 13.8 ms per step before, 10.6 with
//  xsync, 7.4 without.
namespace {
double ex_now()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
}  // namespace

void sflow_device::ex_iter(int &cur)
{
    si_level(0);
    {
        const int a[5] = {SIA_PP, SIA_AXS, SIA_AYS, SIA_DG, SIA_AP};
        launch(SIK_AP, a, 5, ny, nx);
    }
    {
        const int a[3] = {SIA_PP, SIA_AP, SIA_PART1};
        launch(SIK_DOT, a, 3, snb, nx);
    }
    si_sums(SIA_PART1, SIA_ROW1, 0);
    {
        si_level(0);
        P.slot = cur;
        const int a[5] = {SIA_SC, SIA_PP, SIA_AP, SIA_D, SIA_R};
        launch(SIK_XR, a, 5, ny, nx);
    }
    si_vcycle();
    si_dots(SIA_R, SIA_Z, 5 - cur);
    {
        si_level(0);
        P.col = 0;
        P.slot = cur;
        const int a[3] = {SIA_SC, SIA_Z, SIA_PP};
        launch(SIK_PUPD, a, 3, ny, nx);
    }
    cur = 5 - cur;
}

//  the iterations of a solve into the prediction of the next ones
void sflow_device::ex_count(int it)
{
    xit = it;
    xhist.push_back(it);
    if(xhist.size() > 20)
        xhist.erase(xhist.begin());
    xpred = 1 + *std::max_element(xhist.begin(), xhist.end());
    ++xsolves;
}

bool sflow_device::ex_cg()
{
    const int maxit = 200;
    int cur = 2, it = 0;

    si_vcycle();
    si_dots(SIA_R, SIA_Z, cur);
    {
        si_level(0);
        P.col = 1;
        P.slot = cur;
        const int a[3] = {SIA_SC, SIA_Z, SIA_PP};
        launch(SIK_PUPD, a, 3, ny, nx);
    }
    P.c = -1.0;
    {
        const int a[1] = {SIA_SC};
        launch(XK_CGINI, a, 1, 1, 1);
    }
    P.c = 0.0;

    P.ctol = xtol * xtol;

    for(int k = 0; k < xpred; ++k, ++it)
        ex_iter(cur);

    bool good = true;

    //  without waits only once the prediction has iterations of solves behind it, and not when the step runs again
    if(xsync || !xsaved || xredo)
    {
        //  the host work of the step while the device runs the first solve
        if(xmid)
        {
            be->flush();
            xmid();
            xmid = nullptr;
        }

        for(;;)
        {
            const double t0 = ex_now();
            good = be->sync(fail);
            twait += ex_now() - t0;
            ++nsync;

            const double rr = get(SIA_SC, 1), r0 = get(SIA_SC, 6);
            const bool conv = !(rr > xtol * xtol * r0);

            if(!good || conv || it >= maxit || !std::isfinite(rr))
            {
                ex_count(int(get(SIA_SC, 8)));
                good = good && std::isfinite(rr) && !(it >= maxit && rr > 1.0e6 * xtol * xtol * r0);
                break;
            }

            ex_iter(cur);
            ex_iter(cur);
            it += 2;
        }
    }
    else
    {
        P.slot = xns;
        {
            const int a[1] = {SIA_SC};
            launch(XK_CGSAVE, a, 1, 1, 1);
        }
        ++xns;
    }

    P.ctol = 0.0;
    return good;
}

//  the solves of the step without waits, after the wait of the time step: 0 all converged, 1 one above the tolerance
//  (the step runs again from its start with waits, ex_save), 2 one not finite
int sflow_device::ex_check()
{
    int res = 0;

    for(int k = 0; k < xns; ++k)
    {
        const double rr = get(SIA_SC, 9 + 3 * k), r0 = get(SIA_SC, 10 + 3 * k);
        const int it = int(get(SIA_SC, 11 + 3 * k));
        ex_count(it);

        if(!std::isfinite(rr))
            res = 2;

        if(res == 0 && rr > xtol * xtol * r0)
        {
            const double rel = sqrt(rr / r0);
            ++xmiss;
            xmaxrel = std::max(xmaxrel, rel);
            xpred = std::max(xpred, it + 3);
            res = 1;
        }
    }

    if(res == 2 && fail.empty())
        fail = "the pressure of the explicit step did not converge";

    xns = 0;
    return res;
}

//  the state of the start of a step (back false) or back to it (true): level, momenta, velocities, WH, W, P, wet flags
void sflow_device::ex_save(bool back)
{
    const int f[9] = {SFA_ETA0, SFA_EL0, SFA_UH0, SFA_VH0, SFA_U, SFA_V, NHA_WH, XNA_W, NHA_P};

    for(int k = 0; k < 9; ++k)
    {
        const int a[2] = {back ? XNA_S0 + k : f[k], back ? f[k] : XNA_S0 + k};
        launch(XK_COPY, a, 2, nj, ni);
    }

    for(int k = 0; k < 2; ++k)
    {
        const int a[2] = {back ? XNA_SW0 + k : SFA_WET0 + k, back ? SFA_WET0 + k : XNA_SW0 + k};
        launch(XK_COPYB, a, 2, nj, ni);
    }

    if(back)
        wc = xwc;
    else
        xwc = wc;
}
