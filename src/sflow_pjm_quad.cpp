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

#include "sflow_pjm_quad.h"
#include "gcsl_yskip.h"

// (one cell in y, gcsl_yskip: the y ghost cells are not kept; the y derivatives, 0 on such a grid, are
// taken as 0)
#define ysk gcsl_yskip(p)
#include "fdm2D.h"
#include "ghostcell.h"
#include "ioflow.h"
#include "lexer.h"
#include "patchBC_interface.h"
#include "sflow_amr.h"
#include "sflow_curv.h"
#include "slide2D.h"
#include "solver2D.h"

#define HP (WL(i, j) > 1.0e-20 ? WL(i, j) : 1.0e20)

sflow_pjm_quad::sflow_pjm_quad(lexer *p, fdm2D *b, ghostcell *ppgc, patchBC_interface *ppBC) : cb(1.5), phi(p), Uest(p), Vest(p), Ld(p), Gx(p), Gy(p)
{
    pgc = ppgc;

    // dispersion parameter
    adisp = 1.0;

    if(p->A220 == 3)
        adisp = MAX(p->A224, 1.0);

    cw = cb / adisp;

    // the cells next to a steep step of the bed hydrostatic (sflow_pressure_nh::active)
    steep = true;
    Bdisp = (adisp - 1.0) / 3.0;

    // (not for the patches of the mesh refinement, whose lexer has no domain origin)
    if(p->mpirank == 0 && p->A220 == 3 && p->origin_i > -1000000)
        cout << "SFLOW quadratic non-hydrostatic pressure with improved dispersion, alpha: " << adisp << endl;

    pBC = ppBC;

    gcval_press = 40;
}

sflow_pjm_quad::~sflow_pjm_quad()
{
}

void sflow_pjm_quad::start(lexer *p, fdm2D *b, ghostcell *pgc, solver2D *psolv, ioflow *pflow,
                           slice &UH, slice &VH, slice &WH, slice &WL, slice &Un, slice &Vn, double alpha)
{
    if(p->mpirank == 0 && (p->count % p->P12 == 0))
        cout << ".";

    starttime = pgc->timer();

    quad_calc(p, b, pgc, UH, VH, WL, Un, Vn, alpha);
    rhs(p, b, WL, alpha);
    poisson(p, b, WL, cw);

    solvtime = pgc->timer();

    // mesh refinement: one pressure for level 0 and the patches
    if(amr != nullptr && amr->nh_patches())
        amr->nh_solve(p, b, pgc, UH, VH, WH, WL, alpha);

    else
        // G 7 1: level 0 alone, the cells under the patches fixed at their restricted pressure
        if(amr != nullptr && amr->nh_level0())
            amr->nh_solve0(p, b, pgc);

        else
            psolv->start(p, pgc, b->press, b->M, b->xvec, b->rhsvec, 4);

    p->poissontime = pgc->timer() - solvtime;

    pflow->pm_relax(p, pgc, b->press);
    pgc->gcsl_start4(p, b->press, gcval_press);

    ucorr(p, b, UH, WL, alpha);
    vcorr(p, b, VH, WL, alpha);
    wcorr(p, b, WH, WL, alpha);

    // the slide layer (W 150, W 163): the bed pressure of the quadratic pressure, as in ucorr, for the force on the slide
    if(b->slide != nullptr && p->W163 > 0)
    {
        SLICELOOP4
        b->slide->pnb(i, j) = active(p, b) == 1 ? (cb * b->press(i, j) + adisp * 0.25 * p->W1 * WL(i, j) * phi(i, j)) / p->W1 : 0.0;

        pgc->gcsl_start4(p, b->slide->pnb, 50);
    }

    p->poissoniter = p->solveriter;

    ptime = pgc->timer() - starttime;

    if(p->mpirank == 0 && (p->count % p->P12 == 0))
        cout << "piter: " << p->solveriter << "  solvtime: " << setprecision(3) << p->poissontime << "  ptime: " << setprecision(3) << ptime << endl;
}

void sflow_pjm_quad::assemble(lexer *p, fdm2D *b, ghostcell *ppgc, slice &UH, slice &VH, slice &WL, slice &Un, slice &Vn, double alpha)
{
    quad_calc(p, b, ppgc, UH, VH, WL, Un, Vn, alpha);
    rhs(p, b, WL, alpha);
    poisson(p, b, WL, cw);
}

void sflow_pjm_quad::correct(lexer *p, fdm2D *b, slice &UH, slice &VH, slice &WH, slice &WL, double alpha)
{
    ucorr(p, b, UH, WL, alpha);
    vcorr(p, b, VH, WL, alpha);
    wcorr(p, b, WH, WL, alpha);
}

void sflow_pjm_quad::quad_calc(lexer *p, fdm2D *b, ghostcell *pgc, slice &UH, slice &VH, slice &WL, slice &Un, slice &Vn, double alpha)
{
    double dx, dy;
    double dddx, dddy, dddxx, dddyy, dddxy;
    double dudt, dvdt;

    // estimate of the corrected velocities with the previous pressure
    SLICELOOP4
    {
        Uest(i, j) = b->U(i, j);
        Vest(i, j) = b->V(i, j);
    }

    if(p->geo_curv == 1)
    {
        quad_calc_curv(p, b, pgc, UH, VH, WL, Un, Vn, alpha);
        return;
    }

    SLICELOOP4
    if(active(p, b) == 1)
    {
        dx = p->DXP[IP] + p->DXP[IM1];
        dy = p->DYP[JP] + p->DYP[JM1];

        Uest(i, j) = (UH(i, j) - alpha * p->dt * (1.0 / p->W1) * ((hqx(p, b, WL, 1) - hqx(p, b, WL, -1)) / dx - cb * b->press(i, j) * (nbx(p, b->depth, 1) - nbx(p, b->depth, -1)) / dx)) / HP;

        if(p->j_dir == 1)
            Vest(i, j) = (VH(i, j) - alpha * p->dt * (1.0 / p->W1) * ((hqy(p, b, WL, 1) - hqy(p, b, WL, -1)) / dy - cb * b->press(i, j) * (nby(p, b->depth, 1) - nby(p, b->depth, -1)) / dy)) / HP;
    }

    // ghost cells: boundary velocities
    GCSL4LOOP
    {
        i = p->gcbsl4[n][0];
        j = p->gcbsl4[n][1];

        // the solid depth: not into the fluid behind a thin solid (gcb_seed)
        for(q = 1; q <= ((p->gcbsl4[n][2] > 0 && p->gcbsl4[n][2] < 3) ? p->gcbsl4[n][2] : 3); ++q)
        {
            if(p->gcbsl4[n][3] == 1)
            {
                Uest(i - q, j) = b->U(i - q, j);
                Vest(i - q, j) = b->V(i - q, j);
            }

            if(p->gcbsl4[n][3] == 4)
            {
                Uest(i + q, j) = b->U(i + q, j);
                Vest(i + q, j) = b->V(i + q, j);
            }

            if(p->gcbsl4[n][3] == 2)
            {
                Uest(i, j + q) = b->U(i, j + q);
                Vest(i, j + q) = b->V(i, j + q);
            }

            if(p->gcbsl4[n][3] == 3)
            {
                Uest(i, j - q) = b->U(i, j - q);
                Vest(i, j - q) = b->V(i, j - q);
            }
        }
    }

    pgc->gcsl_start4(p, Uest, 10);
    pgc->gcsl_start4(p, Vest, 10);

    // bed acceleration phi = Dw_b/Dt,  w_b = -u.grad(d)
    SLICELOOP4
    {
        phi(i, j) = 0.0;

        if(active(p, b) == 1)
        {
            dx = p->DXP[IP] + p->DXP[IM1];
            dy = p->DYP[JP] + p->DYP[JM1];

            dddx = (nbx(p, b->depth, 1) - nbx(p, b->depth, -1)) / dx;
            dddxx = ((nbx(p, b->depth, 1) - b->depth(i, j)) / p->DXP[IP] - (b->depth(i, j) - nbx(p, b->depth, -1)) / p->DXP[IM1]) / p->DXN[IP];

            dudt = (Uest(i, j) - Un(i, j)) / (alpha * p->dt) + Uest(i, j) * (nbx(p, Uest, 1, -1.0) - nbx(p, Uest, -1, -1.0)) / dx + (ysk ? 0.0 : Vest(i, j) * (nby(p, Uest, 1) - nby(p, Uest, -1)) / dy * p->y_dir);

            phi(i, j) = -dudt * dddx - Uest(i, j) * Uest(i, j) * dddxx;

            if(p->j_dir == 1)
            {
                dddy = (nby(p, b->depth, 1) - nby(p, b->depth, -1)) / dy;
                dddyy = ((nby(p, b->depth, 1) - b->depth(i, j)) / p->DYP[JP] - (b->depth(i, j) - nby(p, b->depth, -1)) / p->DYP[JM1]) / p->DYN[JP];

                dddxy = 0.0;

                if(p->flagslice4[Ip1Jp1] > 0 && p->flagslice4[Ip1Jm1] > 0 && p->flagslice4[Im1Jp1] > 0 && p->flagslice4[Im1Jm1] > 0)
                    if(!(sflow_drywall::wall(p, i + 1, j + 1) || sflow_drywall::wall(p, i + 1, j - 1) || sflow_drywall::wall(p, i - 1, j + 1) || sflow_drywall::wall(p, i - 1, j - 1)))
                        dddxy = (b->depth(i + 1, j + 1) - b->depth(i + 1, j - 1) - b->depth(i - 1, j + 1) + b->depth(i - 1, j - 1)) / (dx * dy);

                dvdt = (Vest(i, j) - Vn(i, j)) / (alpha * p->dt) + Uest(i, j) * (nbx(p, Vest, 1) - nbx(p, Vest, -1)) / dx + Vest(i, j) * (nby(p, Vest, 1, -1.0) - nby(p, Vest, -1, -1.0)) / dy;

                phi(i, j) += -dvdt * dddy - Vest(i, j) * Vest(i, j) * dddyy - 2.0 * Uest(i, j) * Vest(i, j) * dddxy;
            }
        }
    }
}

void sflow_pjm_quad::ucorr(lexer *p, fdm2D *b, slice &UH, slice &WL, double alpha)
{
    double dx, qb;

    // curvilinear grid: central gradients by the chain rule
    if(p->geo_curv == 1)
    {
        double gx, gy, dx_, dy_;

        SLICELOOP4
        if(active(p, b) == 1)
        {
            grad_q(p, b, WL, gx, gy);
            sflow_curv::grad(p, b->depth, i, j, dx_, dy_);

            qb = cb * b->press(i, j) + adisp * 0.25 * p->W1 * WL(i, j) * phi(i, j);

            UH(i, j) -= alpha * p->dt * (1.0 / p->W1) * (gx - qb * dx_);
        }
        return;
    }

    SLICELOOP4
    if(active(p, b) == 1)
    {
        dx = p->DXP[IP] + p->DXP[IM1];

        qb = cb * b->press(i, j) + adisp * 0.25 * p->W1 * WL(i, j) * phi(i, j);

        UH(i, j) -= alpha * p->dt * (1.0 / p->W1) * ((hqx(p, b, WL, 1) - hqx(p, b, WL, -1)) / dx - qb * (nbx(p, b->depth, 1) - nbx(p, b->depth, -1)) / dx);
    }
}

void sflow_pjm_quad::vcorr(lexer *p, fdm2D *b, slice &VH, slice &WL, double alpha)
{
    double dy, qb;

    // curvilinear grid: central gradients by the chain rule
    if(p->geo_curv == 1)
    {
        double gx, gy, dx_, dy_;

        SLICELOOP4
        if(active(p, b) == 1)
        {
            grad_q(p, b, WL, gx, gy);
            sflow_curv::grad(p, b->depth, i, j, dx_, dy_);

            qb = cb * b->press(i, j) + adisp * 0.25 * p->W1 * WL(i, j) * phi(i, j);

            VH(i, j) -= alpha * p->dt * (1.0 / p->W1) * (gy - qb * dy_);
        }
        return;
    }

    if(p->j_dir == 1)
        SLICELOOP4
    if(active(p, b) == 1)
    {
        dy = p->DYP[JP] + p->DYP[JM1];

        qb = cb * b->press(i, j) + adisp * 0.25 * p->W1 * WL(i, j) * phi(i, j);

        VH(i, j) -= alpha * p->dt * (1.0 / p->W1) * ((hqy(p, b, WL, 1) - hqy(p, b, WL, -1)) / dy - qb * (nby(p, b->depth, 1) - nby(p, b->depth, -1)) / dy);
    }
}

void sflow_pjm_quad::wcorr(lexer *p, fdm2D *b, slice &WH, slice &WL, double alpha)
{
    SLICELOOP4
    if(active(p, b) == 1)
        WH(i, j) += alpha * p->dt * ((1.0 / p->W1) * cw * b->press(i, j) + 0.25 * WL(i, j) * phi(i, j));
}

void sflow_pjm_quad::rhs(lexer *p, fdm2D *b, slice &WL, double alpha)
{
    double dx, dy, dudx, dvdy, dddx, dddy;

    b->rhsvec.reset();

    // curvilinear grid: chain-rule gradients, the non-orthogonal part of the operator on the
    // previous pressure (deferred correction)
    if(p->geo_curv == 1)
    {
        double ux, uy, vx, vy;

        n = 0;
        SLICELOOP4
        {
            if(active(p, b) == 1)
            {
                sflow_curv::grad(p, b->U, i, j, ux, uy);
                sflow_curv::grad(p, b->V, i, j, vx, vy);
                sflow_curv::grad(p, b->depth, i, j, dddx, dddy);

                b->rhsvec.V[n] = -(WL(i, j) * (ux + vy) + 2.0 * (b->W(i, j) + b->U(i, j) * dddx + b->V(i, j) * dddy)) / (alpha * p->dt) - 0.5 * phi(i, j);

                const int si = i, sj = j;
                const double kf = sflow_curv::kflux(p, b->press, si, sj, [&](int a, int c)
                                                    {
                              if(p->flagslice4[(a-p->imin)*p->jmax+(c-p->jmin)]<0) return false;
                              i=a; j=c; const int r=active(p,b); i=si; j=sj;
                              return r==1; });
                b->rhsvec.V[n] += WL(i, j) / p->W1 * kf;
            }
            ++n;
        }
        return;
    }

    n = 0;
    SLICELOOP4
    {
        if(active(p, b) == 1)
        {
            dx = p->DXP[IP] + p->DXP[IM1];
            dy = p->DYP[JP] + p->DYP[JM1];

            dudx = (nbx(p, b->U, 1, -1.0) - nbx(p, b->U, -1, -1.0)) / dx;
            dvdy = ysk ? 0.0 : (nby(p, b->V, 1, -1.0) - nby(p, b->V, -1, -1.0)) / dy * p->y_dir;

            dddx = (nbx(p, b->depth, 1) - nbx(p, b->depth, -1)) / dx;
            dddy = ysk ? 0.0 : (nby(p, b->depth, 1) - nby(p, b->depth, -1)) / dy * p->y_dir;

            // the moving bed of the slide layer (W 150): w_b = dz_b/dt - u.grad(d)
            const double wbt = b->slide != nullptr ? b->slide->wb(i, j) : 0.0;

            b->rhsvec.V[n] = -(WL(i, j) * (dudx + dvdy) + 2.0 * (b->W(i, j) + b->U(i, j) * dddx + b->V(i, j) * dddy - wbt)) / (alpha * p->dt) - 0.5 * phi(i, j);
        }
        ++n;
    }
}

void sflow_pjm_quad::upgrad(lexer *p, fdm2D *b, slice &eta)
{
    bedslope_x(p, b, eta);

    // dispersion correction (A 220 3): B g grad(h^3 div(grad(eta)))
    // all derivatives central: the collocated projection only acts through central
    // gradients, a compact Laplacian here would limit the time step to dt ~ dx^2 much earlier
    if(Bdisp > 0.0 && p->geo_curv == 1)
    {
        double h, a1, a2, lx, ly;

        // X 402 1: the long-wave acceleration -g grad(zeta) includes the hull pressure head
        // (Ld holds zeta here, it is overwritten below)
        const double psw = (p->X10 == 3 && p->X402 == 1) ? 1.0 : 0.0;

        for(i = p->imin; i < p->imin + p->imax; ++i)
            for(j = p->jmin; j < p->jmin + p->jmax; ++j)
                Ld(i, j) = eta(i, j) - psw * b->pbh(i, j);

        // a dry cell holds its bed level as eta: the mean level of the wet cells next to it in its place (as on the
        // Cartesian grid below)
        for(i = p->imin + 1; i < p->imin + p->imax - 1; ++i)
            for(j = p->jmin + 1; j < p->jmin + p->jmax - 1; ++j)
                if(sflow_drywall::dry(p, i, j))
                {
                    double s = 0.0;
                    int nw = 0;

                    for(int qd = 0; qd < 4; ++qd)
                    {
                        const int a = i + (qd == 0 ? 1 : (qd == 1 ? -1 : 0)), c = j + (qd == 2 ? 1 : (qd == 3 ? -1 : 0));
                        const int q = (a - p->imin) * p->jmax + (c - p->jmin);

                        if(p->flagslice4[q] > 0 && p->wet[q] == 1)
                        {
                            s += eta(a, c) - psw * b->pbh(a, c);
                            ++nw;
                        }
                    }

                    if(nw > 0)
                        Ld(i, j) = s / double(nw);
                }

        SLICELOOP4
        sflow_curv::grad(p, Ld, i, j, Gx(i, j), Gy(i, j));

        pgc->gcsl_start4(p, Gx, 1);
        pgc->gcsl_start4(p, Gy, 1);

        SLICELOOP4
        {
            Ld(i, j) = 0.0;

            if(active(p, b) == 1)
            {
                h = MAX(eta(i, j) + b->depth(i, j), 0.0);
                sflow_curv::grad(p, Gx, i, j, lx, a1);
                sflow_curv::grad(p, Gy, i, j, a2, ly);
                Ld(i, j) = h * h * h * (lx + ly);
            }
        }

        pgc->gcsl_start4(p, Ld, 1);

        SLICELOOP4
        if(active(p, b) == 1)
            b->F(i, j) += Bdisp * fabs(p->W22) * sflow_curv::ddx(p, Ld, i, j);

        return;
    }

    if(Bdisp > 0.0)
    {
        double h;

        SLICELOOP4
        {
            // X 402 1: the long-wave acceleration -g grad(zeta) includes the hull pressure head
            const double ps = (p->X10 == 3 && p->X402 == 1) ? 1.0 : 0.0;
            // a dry cell holds its bed level as eta: the level of the cell itself in its place (no slope towards the land;
            // with the bed level of dry land 2 m above the water in front of 10 m deep water the term raised the water
            // at rest by 0.7 m at the land)
            const bool de = sflow_drywall::dry(p, i + 1, j), dw = sflow_drywall::dry(p, i - 1, j);
            const bool dn = sflow_drywall::dry(p, i, j + 1), ds = sflow_drywall::dry(p, i, j - 1);
            const int ie = de ? i : i + 1, iw = dw ? i : i - 1, jn = dn ? j : j + 1, js = ds ? j : j - 1;

            Gx(i, j) = (eta(ie, j) - ps * b->pbh(ie, j) - eta(iw, j) + ps * b->pbh(iw, j)) / (p->DXP[IP] + p->DXP[IM1]);
            Gy(i, j) = ysk ? 0.0 : (eta(i, jn) - ps * b->pbh(i, jn) - eta(i, js) + ps * b->pbh(i, js)) / (p->DYP[JP] + p->DYP[JM1]) * p->y_dir;
        }

        pgc->gcsl_start4(p, Gx, 1);
        pgc->gcsl_start4(p, Gy, 1);

        SLICELOOP4
        {
            Ld(i, j) = 0.0;

            if(active(p, b) == 1)
            {
                h = MAX(eta(i, j) + b->depth(i, j), 0.0);

                // the slope normal to a wall is odd about it: the walls of the grid and of solids (the ghost cells of Gx, Gy
                // are even), and a wall of dry land (A 221 2)
                auto wx = [&](int a)
                { const int q = (i+a-p->imin)*p->jmax + (j-p->jmin); return (p->flagslice4[q]<0 && p->IOSL[q]==0) || sflow_drywall::wall(p,i+a,j); };
                auto wy = [&](int a)
                { const int q = (i-p->imin)*p->jmax + (j+a-p->jmin); return p->flagslice4[q]<0 || sflow_drywall::wall(p,i,j+a); };

                Ld(i, j) = h * h * h * (((wx(1) ? -Gx(i, j) : Gx(i + 1, j)) - (wx(-1) ? -Gx(i, j) : Gx(i - 1, j))) / (p->DXP[IP] + p->DXP[IM1]) + (ysk ? 0.0 : ((wy(1) ? -Gy(i, j) : Gy(i, j + 1)) - (wy(-1) ? -Gy(i, j) : Gy(i, j - 1))) / (p->DYP[JP] + p->DYP[JM1]) * p->y_dir));
            }
        }

        pgc->gcsl_start4(p, Ld, 1);

        SLICELOOP4
        if(active(p, b) == 1)
            b->F(i, j) += Bdisp * fabs(p->W22) * (nbx(p, Ld, 1) - nbx(p, Ld, -1)) / (p->DXP[IP] + p->DXP[IM1]);
    }
}

void sflow_pjm_quad::vpgrad(lexer *p, fdm2D *b, slice &eta)
{
    bedslope_y(p, b, eta);

    // dispersion correction (A 220 3), Ld from upgrad
    if(Bdisp > 0.0 && p->geo_curv == 1)
    {
        SLICELOOP4
        if(active(p, b) == 1)
            b->G(i, j) += Bdisp * fabs(p->W22) * sflow_curv::ddy(p, Ld, i, j);
        return;
    }

    if(Bdisp > 0.0 && p->j_dir == 1)
        SLICELOOP4
    if(active(p, b) == 1)
        b->G(i, j) += Bdisp * fabs(p->W22) * (nby(p, Ld, 1) - nby(p, Ld, -1)) / (p->DYP[JP] + p->DYP[JM1]);
}

void sflow_pjm_quad::wpgrad(lexer *p, fdm2D *b, slice &eta)
{
}

// curvilinear grid: gradient of h q at cell (i,j)
void sflow_pjm_quad::grad_q(lexer *p, fdm2D *b, slice &WL, double &gx, double &gy)
{
    sflow_curv::grad5(p, i, j, WL(i + 1, j) * b->press(i + 1, j), WL(i - 1, j) * b->press(i - 1, j),
                      WL(i, j + 1) * b->press(i, j + 1), WL(i, j - 1) * b->press(i, j - 1), gx, gy);
}

// curvilinear grid: quad_calc with chain-rule gradients; the second derivatives of the depth as
// gradients of its gradient (wide stencil)
void sflow_pjm_quad::quad_calc_curv(lexer *p, fdm2D *b, ghostcell *pgc, slice &UH, slice &VH, slice &WL, slice &Un, slice &Vn, double alpha)
{
    double gx, gy, dddx, dddy, dddxx, dddyy, dddxy, ux, uy, vx, vy, dudt, dvdt, a1, a2;

    SLICELOOP4
    if(active(p, b) == 1)
    {
        grad_q(p, b, WL, gx, gy);
        sflow_curv::grad(p, b->depth, i, j, dddx, dddy);

        Uest(i, j) = (UH(i, j) - alpha * p->dt * (1.0 / p->W1) * (gx - cb * b->press(i, j) * dddx)) / HP;
        Vest(i, j) = (VH(i, j) - alpha * p->dt * (1.0 / p->W1) * (gy - cb * b->press(i, j) * dddy)) / HP;
    }

    // ghost cells: boundary velocities
    GCSL4LOOP
    {
        i = p->gcbsl4[n][0];
        j = p->gcbsl4[n][1];

        // the solid depth: not into the fluid behind a thin solid (gcb_seed)
        for(q = 1; q <= ((p->gcbsl4[n][2] > 0 && p->gcbsl4[n][2] < 3) ? p->gcbsl4[n][2] : 3); ++q)
        {
            int a = i, c = j;
            if(p->gcbsl4[n][3] == 1)
                a = i - q;
            if(p->gcbsl4[n][3] == 4)
                a = i + q;
            if(p->gcbsl4[n][3] == 2)
                c = j + q;
            if(p->gcbsl4[n][3] == 3)
                c = j - q;
            Uest(a, c) = b->U(a, c);
            Vest(a, c) = b->V(a, c);
        }
    }

    pgc->gcsl_start4(p, Uest, 10);
    pgc->gcsl_start4(p, Vest, 10);

    // depth gradient, for its second derivatives
    SLICELOOP4
    sflow_curv::grad(p, b->depth, i, j, Gx(i, j), Gy(i, j));

    pgc->gcsl_start4(p, Gx, 1);
    pgc->gcsl_start4(p, Gy, 1);

    // bed acceleration phi = Dw_b/Dt,  w_b = -u.grad(d)
    SLICELOOP4
    {
        phi(i, j) = 0.0;

        if(active(p, b) == 1)
        {
            dddx = Gx(i, j);
            dddy = Gy(i, j);
            sflow_curv::grad(p, Gx, i, j, dddxx, a1);
            sflow_curv::grad(p, Gy, i, j, a2, dddyy);
            dddxy = 0.0;

            if(p->flagslice4[Ip1Jp1] > 0 && p->flagslice4[Ip1Jm1] > 0 && p->flagslice4[Im1Jp1] > 0 && p->flagslice4[Im1Jm1] > 0)
                dddxy = 0.5 * (a1 + a2);

            sflow_curv::grad(p, Uest, i, j, ux, uy);
            sflow_curv::grad(p, Vest, i, j, vx, vy);

            dudt = (Uest(i, j) - Un(i, j)) / (alpha * p->dt) + Uest(i, j) * ux + Vest(i, j) * uy;
            dvdt = (Vest(i, j) - Vn(i, j)) / (alpha * p->dt) + Uest(i, j) * vx + Vest(i, j) * vy;

            phi(i, j) = -dudt * dddx - Uest(i, j) * Uest(i, j) * dddxx - dvdt * dddy - Vest(i, j) * Vest(i, j) * dddyy - 2.0 * Uest(i, j) * Vest(i, j) * dddxy;
        }
    }
}
