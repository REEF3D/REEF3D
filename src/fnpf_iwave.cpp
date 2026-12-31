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
#include "fdm_fnpf.h"
#include "ghostcell.h"
#include "lexer.h"
#include <algorithm>
#include <cmath>

fnpf_iwave::fnpf_iwave(lexer *p, fdm_fnpf *c, ghostcell *pgc) : eta(p), fis(p), etal(p), psi(p),
                                                                eta0(p), fis0(p), etal0(p), psi0(p),
                                                                Ke(p), Kf(p), Kl(p), Kp(p),
                                                                Se(p), Sf(p), Sl(p), Sp(p),
                                                                es(p), fs(p), ls(p), ps(p),
                                                                bed(p), du(p), dl(p),
                                                                ex(p), ey(p), exx(p), eyy(p), lx(p), ly(p), lxx(p), lyy(p), bx(p), by(p), bxx(p), byy(p),
                                                                X(p), ws(p), wu(p), wl(p),
                                                                rgen(p), rbeach(p),
                                                                vx1(p), vy1(p), vz1(p), vx2(p), vy2(p), vz2(p), vx3(p), vy3(p), vz3(p), phl(p)
{
    // the single-layer FNPF sets the still water depth in the wave generation;
    // without B 90 nobody else does
    if(p->B90 == 0)
        p->wd = p->phimean;

    wd = p->wd;
    g = fabs(p->W22);

    hu = p->A451;
    R = p->A452;
    Nu = MAX(p->A453, 2);
    Nl = MAX(p->A454, 2);
    stretch = p->A455;
    wtype = p->A456;
    amp = p->A457;
    wT = p->A458;
    xs = p->A459;
    mode = p->A460;
    fullini = p->A461;
    tramp = p->A462;
    picard = MAX(p->A463, 0);
    dtprint = p->A464;
    filtn = p->A465;
    vorder = (p->A470 == 4 ? 4 : 2);
    first_solve = true;

    NZ = Nl + Nu;

    if(R <= 0.0 || R >= 1.0 || hu <= 0.0)
    {
        if(p->mpirank == 0)
            cout << "FNPF-IW: invalid layers - need 0 < R = rho_u/rho_l < 1 (A 452) and h_u > 0 (A 451)" << endl;
        MPI_Abort(MPI_COMM_WORLD, -4501);
    }

    grid_ini(p);

    //  REEFMG on the stacked two-layer column: never coarsened in the vertical,
    //  each column solved exactly by the line smoother.  A 470 4: fp32 hierarchy
    //  of the second-order matrix as preconditioner, BiCGStab on the exact
    //  fourth-order operator through fine_apply().
    pl = p;
    curf = curs = nullptr;
    solve_mode = 1;
    mg.set_precision(vorder == 4 ? 32 : 64);
    mg.set_fine_operator(this);
    mg.set_sweepstyle(p->N12 == 1 ? 1 : 0);
    mg.set_agglomeration(p->N15 == 1 ? 1 : 0);

    if(!mg.setup(pgc->cart(), p->knox, p->knoy, NZ, p->gknox, p->gknoy, p->N13,
                 p->DXN + p->marge - 1, p->DYN + p->marge - 1))
    {
        if(p->mpirank == 0)
            cout << "FNPF-IW REEFMG: " << mg.err() << endl;
        MPI_Abort(MPI_COMM_WORLD, -4502);
    }

    tsolve = 0.0;
    nsolve = itsum = 0;

    if(p->mpirank == 0)
    {
        cout << "FNPF-IW two-layer model: h_u " << hu << "  R " << R
             << "  sigma layers (lower, upper) " << Nl << " " << Nu
             << (stretch == 1 ? "  clustered" : "  uniform")
             << "  vertical order " << vorder << endl;
        cout << "FNPF-IW REEFMG local box " << p->knox << " x " << p->knoy << " x " << NZ
             << ", levels " << mg.levels() << endl;
    }
}

fnpf_iwave::~fnpf_iwave()
{
    gout.close();
    eout.close();
}

void fnpf_iwave::ini(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    // bed: the same smoothed bed the single-layer model uses
    SLICELOOP4
    bed(i, j) = c->bed(i, j);

    bc_slice(p, pgc, bed);

    SLICELOOP4
    {
        bx(i, j) = ddx(p, bed, i, j);
        by(i, j) = ddy(p, bed, i, j);
        bxx(i, j) = ddxx(p, bed, i, j);
        byy(i, j) = ddyy(p, bed, i, j);
    }
    bc_slice(p, pgc, bx);
    bc_slice(p, pgc, by);
    bc_slice(p, pgc, bxx);
    bc_slice(p, pgc, byy);

    // lower layer must exist everywhere
    double hlmin = 1.0e20;
    SLICELOOP4
    hlmin = MIN(hlmin, wd - hu - bed(i, j));
    hlmin = pgc->globalmin(hlmin);

    if(hlmin <= 0.0)
    {
        if(p->mpirank == 0)
            cout << "FNPF-IW: the bed rises above the interface (min h_l = " << hlmin << ").  "
                 << "Wetting and drying of the lower layer is not supported." << endl;
        MPI_Abort(MPI_COMM_WORLD, -4503);
    }

    relax_ini(p, pgc);
    theory_ini(p, pgc);

    // initial state: still water or the theory everywhere
    SLICELOOP4
    {
        eta(i, j) = fis(i, j) = etal(i, j) = psi(i, j) = 0.0;

        if((fullini == 1 && wtype > 0) || wtype == 3)
            theory(p, p->XP[IP], p->YP[JP], 0.0, eta(i, j), fis(i, j), etal(i, j), psi(i, j));
    }

    relax(p, pgc, 0.0, eta, fis, etal, psi);

    // first solve: the diagnostics at t=0
    stage(p, pgc, 0.0, eta, fis, etal, psi);

    SLICELOOP4
    {
        c->eta(i, j) = eta(i, j);
        c->Fifsf(i, j) = fis(i, j);
    }
    pgc->gcsl_start4(p, c->eta, 50);
    pgc->gcsl_start4(p, c->Fifsf, 50);

    print_ini(p, pgc);
    energy(p, pgc);
    print(p, c, pgc);
}

//  Classical RK4 on (eta, Phi_s, eta_l, psi), followed by the relaxation
//  zones, integrated exactly over the step (fnpf_iwave_theory.cpp).
void fnpf_iwave::start(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    const double t = p->simtime;
    const double dt = p->dt;

    SLICELOOP4
    {
        eta0(i, j) = eta(i, j);
        fis0(i, j) = fis(i, j);
        etal0(i, j) = etal(i, j);
        psi0(i, j) = psi(i, j);
    }

    // stage 1: the tendencies at t^n are those of the last solve if the state
    // has not changed since, but the step can have been filtered - solve again
    stage(p, pgc, t, eta, fis, etal, psi);

    // energy of the state at t^n (needs its tendencies)
    energy(p, pgc);

    SLICELOOP4
    {
        Se(i, j) = Ke(i, j);
        Sf(i, j) = Kf(i, j);
        Sl(i, j) = Kl(i, j);
        Sp(i, j) = Kp(i, j);

        es(i, j) = eta0(i, j) + 0.5 * dt * Ke(i, j);
        fs(i, j) = fis0(i, j) + 0.5 * dt * Kf(i, j);
        ls(i, j) = etal0(i, j) + 0.5 * dt * Kl(i, j);
        ps(i, j) = psi0(i, j) + 0.5 * dt * Kp(i, j);
    }

    // stage 2
    stage(p, pgc, t + 0.5 * dt, es, fs, ls, ps);

    SLICELOOP4
    {
        Se(i, j) += 2.0 * Ke(i, j);
        Sf(i, j) += 2.0 * Kf(i, j);
        Sl(i, j) += 2.0 * Kl(i, j);
        Sp(i, j) += 2.0 * Kp(i, j);

        es(i, j) = eta0(i, j) + 0.5 * dt * Ke(i, j);
        fs(i, j) = fis0(i, j) + 0.5 * dt * Kf(i, j);
        ls(i, j) = etal0(i, j) + 0.5 * dt * Kl(i, j);
        ps(i, j) = psi0(i, j) + 0.5 * dt * Kp(i, j);
    }

    // stage 3
    stage(p, pgc, t + 0.5 * dt, es, fs, ls, ps);

    SLICELOOP4
    {
        Se(i, j) += 2.0 * Ke(i, j);
        Sf(i, j) += 2.0 * Kf(i, j);
        Sl(i, j) += 2.0 * Kl(i, j);
        Sp(i, j) += 2.0 * Kp(i, j);

        es(i, j) = eta0(i, j) + dt * Ke(i, j);
        fs(i, j) = fis0(i, j) + dt * Kf(i, j);
        ls(i, j) = etal0(i, j) + dt * Kl(i, j);
        ps(i, j) = psi0(i, j) + dt * Kp(i, j);
    }

    // stage 4
    stage(p, pgc, t + dt, es, fs, ls, ps);

    SLICELOOP4
    {
        eta(i, j) = eta0(i, j) + (dt / 6.0) * (Se(i, j) + Ke(i, j));
        fis(i, j) = fis0(i, j) + (dt / 6.0) * (Sf(i, j) + Kf(i, j));
        etal(i, j) = etal0(i, j) + (dt / 6.0) * (Sl(i, j) + Kl(i, j));
        psi(i, j) = psi0(i, j) + (dt / 6.0) * (Sp(i, j) + Kp(i, j));
    }

    if(filtn > 0 && p->count % filtn == 0)
    {
        filter(p, pgc, eta);
        filter(p, pgc, fis);
        filter(p, pgc, etal);
        filter(p, pgc, psi);
    }

    relax(p, pgc, t + dt, eta, fis, etal, psi);

    // surface to the single-layer arrays: standard FNPF surface output
    SLICELOOP4
    {
        c->eta(i, j) = eta(i, j);
        c->Fifsf(i, j) = fis(i, j);
        c->WL(i, j) = wd + eta(i, j) - bed(i, j);
    }
    pgc->gcsl_start4(p, c->eta, 50);
    pgc->gcsl_start4(p, c->Fifsf, 50);

    if(p->mpirank == 0 && (p->count % p->P12 == 0))
        cout << "FNPF-IW Laplace: " << nsolve << " solves, mean iterations "
             << setprecision(3) << double(itsum) / double(MAX(nsolve, 1))
             << "  time " << setprecision(3) << tsolve << " s" << endl;

    p->laplacetime = tsolve;
    tsolve = 0.0;
    nsolve = itsum = 0;

    // output at t^n+1 (the diagnostics are those of the last stage)
    p->simtime += dt;
    print(p, c, pgc);
    p->simtime -= dt;
}

//  One RK stage: ghost cells, geometry, Laplace, tendencies.
void fnpf_iwave::stage(lexer *p, ghostcell *pgc, double t, slice &e, slice &f, slice &l, slice &s)
{
    bc_slice(p, pgc, e);
    bc_slice(p, pgc, f);
    bc_slice(p, pgc, l);
    bc_slice(p, pgc, s);

    geometry(p, pgc, e, l);

    laplace(p, pgc, e, f, l, s);

    rhs(p, pgc, e, f, l, s, Ke, Kf, Kl, Kp);
}

void fnpf_iwave::geometry(lexer *p, ghostcell *pgc, slice &e, slice &l)
{
    SLICELOOP4
    {
        ex(i, j) = ddx(p, e, i, j);
        ey(i, j) = ddy(p, e, i, j);
        exx(i, j) = ddxx(p, e, i, j);
        eyy(i, j) = ddyy(p, e, i, j);

        lx(i, j) = ddx(p, l, i, j);
        ly(i, j) = ddy(p, l, i, j);
        lxx(i, j) = ddxx(p, l, i, j);
        lyy(i, j) = ddyy(p, l, i, j);

        du(i, j) = hu + e(i, j) - l(i, j);
        dl(i, j) = wd - hu + l(i, j) - bed(i, j);
    }

    int err = 0;
    SLICELOOP4
    if(du(i, j) <= 0.0 || dl(i, j) <= 0.0)
        err = 1;

    err = pgc->globalimax(err);

    if(err > 0)
    {
        if(p->mpirank == 0)
            cout << "FNPF-IW: a layer has vanished (the interface has reached the "
                 << "surface or the bed) - the wave is too large for the layers." << endl;
        MPI_Abort(MPI_COMM_WORLD, -4504);
    }

    bc_slice(p, pgc, ex);
    bc_slice(p, pgc, ey);
    bc_slice(p, pgc, exx);
    bc_slice(p, pgc, eyy);
    bc_slice(p, pgc, lx);
    bc_slice(p, pgc, ly);
    bc_slice(p, pgc, lxx);
    bc_slice(p, pgc, lyy);
    bc_slice(p, pgc, du);
    bc_slice(p, pgc, dl);
}

//  Zakharov form for both boundaries.
//    surface:   eta_t   = -grad eta . grad Phi_s + w_s (1+|grad eta|^2)
//               Phi_s_t = -g eta - |grad Phi_s|^2/2 + w_s^2 (1+|grad eta|^2)/2
//    interface: eta_l_t = w (1+|grad eta_l|^2) - grad eta_l . grad phi^I     (either layer)
//               psi_t   = g(1-R) eta_l + |grad phi_l^I|^2/2 - (1+|grad eta_l|^2) w_l^2/2
//                         - R (|grad phi_u^I|^2/2 - (1+|grad eta_l|^2) w_u^2/2)
//  with phi_u^I = X and phi_l^I = R X - psi.
void fnpf_iwave::rhs(lexer *p, ghostcell *pgc, slice &e, slice &f, slice &l, slice &s,
                     slice &TE, slice &TF, slice &TL, slice &TP)
{
    SLICELOOP4
    {
        const double fx = ddx(p, f, i, j), fy = ddy(p, f, i, j);
        const double Xx = ddx(p, X, i, j), Xy = ddy(p, X, i, j);
        const double sx = ddx(p, s, i, j), sy = ddy(p, s, i, j);

        const double Ex = ex(i, j), Ey = ey(i, j);
        const double Lx = lx(i, j), Ly = ly(i, j);

        const double Gs = 1.0 + Ex * Ex + Ey * Ey;
        const double Gi = 1.0 + Lx * Lx + Ly * Ly;

        const double w = ws(i, j);
        const double Wu = wu(i, j);
        const double Wl = wl(i, j);

        // lower-layer trace gradient
        const double plx = R * Xx - sx;
        const double ply = R * Xy - sy;

        TE(i, j) = -(Ex * fx + Ey * fy) + w * Gs;
        TF(i, j) = -g * e(i, j) - 0.5 * (fx * fx + fy * fy) + 0.5 * w * w * Gs;

        // both layers give eta_l_t; they agree up to the discretisation - average
        const double ku = Wu * Gi - (Lx * Xx + Ly * Xy);
        const double kl = Wl * Gi - (Lx * plx + Ly * ply);
        TL(i, j) = 0.5 * (ku + kl);

        TP(i, j) = g * (1.0 - R) * l(i, j) + 0.5 * (plx * plx + ply * ply) - 0.5 * Gi * Wl * Wl - R * (0.5 * (Xx * Xx + Xy * Xy) - 0.5 * Gi * Wu * Wu);
    }
}

//  Ghost cells: halo exchange, then even mirror at the walls, i.e. the
//  zero-gradient condition that matches the Neumann rows of the Laplace
//  operator and keeps the fourth-order stencils symmetric.
void fnpf_iwave::bc_slice(lexer *p, ghostcell *pgc, slice &f)
{
    pgc->gcsl_start4(p, f, 50);

    for(int qq = 0; qq < p->gcbsl4_count; ++qq)
    {
        const int ii = p->gcbsl4[qq][0];
        const int jj = p->gcbsl4[qq][1];
        const int cs = p->gcbsl4[qq][3];

        if(cs == 1)
            for(int q = 0; q < 3; ++q)
                f(ii - q - 1, jj) = f(ii + MIN(q, p->knox - 1 - ii), jj);

        if(cs == 4)
            for(int q = 0; q < 3; ++q)
                f(ii + q + 1, jj) = f(ii - MIN(q, ii), jj);

        if(cs == 2)
            for(int q = 0; q < 3; ++q)
                f(ii, jj + q + 1) = (p->j_dir == 0 ? f(ii, jj) : f(ii, jj - MIN(q, jj)));

        if(cs == 3)
            for(int q = 0; q < 3; ++q)
                f(ii, jj - q - 1) = (p->j_dir == 0 ? f(ii, jj) : f(ii, jj + MIN(q, p->knoy - 1 - jj)));
    }
}

//  Horizontal derivatives: fourth-order central on locally uniform spacing,
//  second-order three-point otherwise.
double fnpf_iwave::ddx(lexer *p, slice &f, int ii, int jj)
{
    i = ii;
    j = jj;
    const double dxm = p->DXP[IM1], dxp = p->DXP[IP];

    if(fabs(dxp - dxm) < 1.0e-6 * dxp && fabs(p->DXP[IP1] - dxp) < 1.0e-6 * dxp && fabs(p->DXP[IM2] - dxm) < 1.0e-6 * dxp)
        return (-f(i + 2, j) + 8.0 * f(i + 1, j) - 8.0 * f(i - 1, j) + f(i - 2, j)) / (12.0 * dxp);

    return (dxm * dxm * (f(i + 1, j) - f(i, j)) + dxp * dxp * (f(i, j) - f(i - 1, j))) / (dxm * dxp * (dxm + dxp));
}

double fnpf_iwave::ddy(lexer *p, slice &f, int ii, int jj)
{
    if(p->j_dir == 0)
        return 0.0;

    i = ii;
    j = jj;
    const double dym = p->DYP[JM1], dyp = p->DYP[JP];

    if(fabs(dyp - dym) < 1.0e-6 * dyp && fabs(p->DYP[JP1] - dyp) < 1.0e-6 * dyp && fabs(p->DYP[JM2] - dym) < 1.0e-6 * dyp)
        return (-f(i, j + 2) + 8.0 * f(i, j + 1) - 8.0 * f(i, j - 1) + f(i, j - 2)) / (12.0 * dyp);

    return (dym * dym * (f(i, j + 1) - f(i, j)) + dyp * dyp * (f(i, j) - f(i, j - 1))) / (dym * dyp * (dym + dyp));
}

double fnpf_iwave::ddxx(lexer *p, slice &f, int ii, int jj)
{
    i = ii;
    j = jj;
    const double dxm = p->DXP[IM1], dxp = p->DXP[IP];

    if(fabs(dxp - dxm) < 1.0e-6 * dxp && fabs(p->DXP[IP1] - dxp) < 1.0e-6 * dxp && fabs(p->DXP[IM2] - dxm) < 1.0e-6 * dxp)
        return (-f(i + 2, j) + 16.0 * f(i + 1, j) - 30.0 * f(i, j) + 16.0 * f(i - 1, j) - f(i - 2, j)) / (12.0 * dxp * dxp);

    return 2.0 * ((f(i + 1, j) - f(i, j)) / dxp - (f(i, j) - f(i - 1, j)) / dxm) / (dxp + dxm);
}

double fnpf_iwave::ddyy(lexer *p, slice &f, int ii, int jj)
{
    if(p->j_dir == 0)
        return 0.0;

    i = ii;
    j = jj;
    const double dym = p->DYP[JM1], dyp = p->DYP[JP];

    if(fabs(dyp - dym) < 1.0e-6 * dyp && fabs(p->DYP[JP1] - dyp) < 1.0e-6 * dyp && fabs(p->DYP[JM2] - dym) < 1.0e-6 * dyp)
        return (-f(i, j + 2) + 16.0 * f(i, j + 1) - 30.0 * f(i, j) + 16.0 * f(i, j - 1) - f(i, j - 2)) / (12.0 * dyp * dyp);

    return 2.0 * ((f(i, j + 1) - f(i, j)) / dyp - (f(i, j) - f(i, j - 1)) / dym) / (dyp + dym);
}

//  Optional fourth-order low-pass filter (A 465 n: every n steps), removes
//  the two-grid-interval mode only: f -= (d^4 f)/16 in x and y.
void fnpf_iwave::filter(lexer *p, ghostcell *pgc, slice &f)
{
    bc_slice(p, pgc, f);

    SLICELOOP4
    Ke(i, j) = f(i, j) - (f(i - 2, j) - 4.0 * f(i - 1, j) + 6.0 * f(i, j) - 4.0 * f(i + 1, j) + f(i + 2, j)) / 16.0;

    SLICELOOP4
    f(i, j) = Ke(i, j);

    if(p->j_dir == 1)
    {
        bc_slice(p, pgc, f);

        SLICELOOP4
        Ke(i, j) = f(i, j) - (f(i, j - 2) - 4.0 * f(i, j - 1) + 6.0 * f(i, j) - 4.0 * f(i, j + 1) + f(i, j + 2)) / 16.0;

        SLICELOOP4
        f(i, j) = Ke(i, j);
    }

    bc_slice(p, pgc, f);
}
