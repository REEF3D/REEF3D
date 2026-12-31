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
#include <cmath>

//  Two-layer wave theories for generation and initialisation (A 456).
//
//  1: linear regular wave, Lamb (1932), in the form of Latheef & Kong Yi
//     Ting (2026) eqs. (33)-(38):
//       omega^4 (R + coth(k h_u) coth(k h_l)) - omega^2 g k (coth(k h_u) + coth(k h_l))
//       + g^2 k^2 (1-R) = 0,
//     the smaller root is the internal (baroclinic) mode, A 460 0, the larger
//     the surface (barotropic) mode, A 460 1.  A 457 is the interface
//     amplitude for the internal mode and the surface amplitude for the
//     surface mode.
//
//  3: interface hump a exp(-r^2/r0^2) released from rest (A 459, A 468, A 469),
//     initial condition only (A 461 1); relaxation zones then only absorb.
//
//  2: internal solitary wave, KdV, eta_l = a sech^2((x - x_s - c t)/lambda),
//       c = c_0 + alpha a/3,  lambda^2 = 12 beta/(alpha a),
//     alpha and beta of the two-layer rigid-lid KdV (non-Boussinesq), c_0 the
//     free-surface long-wave speed of the internal mode.  a < 0 is a wave of
//     depression, which is the solitary wave when h_u < R h_l.  The surface
//     follows the internal long-wave mode, eta = gamma eta_l with
//     gamma = c_0^2/(c_0^2 - g h_u), and the potentials are those of the
//     layer-mean velocities u = c eta/(h + eta), expanded to second order.

static double sech2(double x)
{
    if(fabs(x) > 300.0)
        return 0.0;
    const double c = cosh(x);
    return 1.0 / (c * c);
}

void fnpf_iwave::theory_ini(lexer *p, ghostcell *pgc)
{
    const double pi = 3.14159265358979323846;

    // lower-layer depth of the theory: the deepest column of the generation
    // zone (of the whole domain without one)
    double hl = -1.0e20;

    SLICELOOP4
    if(rgen(i, j) > 0.0 || p->B96_1 <= 0.0)
        hl = MAX(hl, wd - hu - bed(i, j));

    hl = pgc->globalmax(hl);
    hlth = hl;

    kw = ww = cw = asurf = ai = 0.0;

    c0 = alpha = beta = lam = gam = 0.0;
    Gu = Gl = 0.0;

    if(wtype == 1)
    {
        ww = 2.0 * pi / wT;

        // omega(k) of the chosen mode is monotonic in k: bisection in log k
        auto omega = [&](double k) -> double
        {
            const double Cu = 1.0 / tanh(k * hu), Cl = 1.0 / tanh(k * hl);
            const double A = R + Cu * Cl, B = Cu + Cl;
            const double disc = sqrt(MAX(B * B - 4.0 * A * (1.0 - R), 0.0));
            const double w2 = g * k * (mode == 1 ? (B + disc) : (B - disc)) / (2.0 * A);
            return sqrt(MAX(w2, 0.0));
        };

        double k0 = 1.0e-6, k1 = 1.0e4;
        for(int it = 0; it < 200; ++it)
        {
            const double km = sqrt(k0 * k1);
            if(omega(km) < ww)
                k0 = km;
            else
                k1 = km;
        }
        kw = sqrt(k0 * k1);
        cw = ww / kw;

        const double ratio = cosh(kw * hu) - g * kw / (ww * ww) * sinh(kw * hu);  // b/a, eq. (37)

        if(mode == 1)
        {
            asurf = amp;
            ai = amp * ratio;
        }
        else
        {
            ai = amp;
            asurf = amp / ratio;
        }

        // potentials: Phi_s = Gs sin(theta), phi_u^I = Gu sin, phi_l^I = Gl sin
        Gu = g * asurf * cosh(kw * hu) / ww - ww * asurf * sinh(kw * hu) / kw;
        Gl = ww * ai * cosh(kw * hl) / (kw * sinh(kw * hl));

        if(p->mpirank == 0)
            cout << "FNPF-IW linear " << (mode == 1 ? "surface" : "internal") << " wave: T " << wT
                 << "  L " << 2.0 * pi / kw << "  c " << cw << "  k h_u " << kw * hu << "  k h_l " << kw * hl
                 << "  interface amp " << ai << "  surface amp " << asurf << endl;
    }

    if(wtype == 2)
    {
        const double H = hu + hl;

        c0 = sqrt(0.5 * g * (H - sqrt(H * H - 4.0 * (1.0 - R) * hu * hl)));  // free-surface internal mode
        const double c0rl = sqrt(g * (1.0 - R) * hu * hl / (hu + R * hl));   // rigid lid

        alpha = 1.5 * c0rl * (hu * hu - R * hl * hl) / (hu * hl * (R * hl + hu));
        beta = c0rl * hu * hl * (R * hu + hl) / (6.0 * (R * hl + hu));

        ai = amp;

        if(alpha * ai <= 0.0)
        {
            if(p->mpirank == 0)
                cout << "FNPF-IW: no KdV solitary wave of this polarity - alpha = " << alpha
                     << ", so the interface amplitude A 457 must be "
                     << (alpha < 0.0 ? "negative (depression)" : "positive (elevation)") << endl;
            MPI_Abort(MPI_COMM_WORLD, -4505);
        }

        lam = sqrt(12.0 * beta / (alpha * ai));
        cw = c0 + alpha * ai / 3.0;
        gam = c0 * c0 / (c0 * c0 - g * hu);

        if(p->mpirank == 0)
            cout << "FNPF-IW KdV internal solitary wave: a " << ai << "  lambda " << lam
                 << "  c0 " << c0 << " (rigid lid " << c0rl << ")  c " << cw
                 << "  alpha " << alpha << "  beta " << beta << "  surface/interface " << gam << endl;
    }

    if(wtype == 3)
    {
        const double H = hu + hl;
        const double ci = sqrt(0.5 * g * (H - sqrt(H * H - 4.0 * (1.0 - R) * hu * hl)));

        if(p->mpirank == 0)
            cout << "FNPF-IW interface hump: amplitude " << amp << "  radius " << p->A469
                 << "  centre " << xs << " " << p->A468 << "  internal long-wave speed " << ci << endl;
    }

    // relaxation rates: A 467 e-foldings over the crossing time of each zone
    {
        const double H = hu + hl;
        const double ci = sqrt(0.5 * g * (H - sqrt(H * H - 4.0 * (1.0 - R) * hu * hl)));
        const double cz = (wtype == 1 || wtype == 2) ? cw : ci;

        mugen = p->A467 * cz / MAX(p->B96_1, 1.0e-6);
        mubeach = p->A467 * cz / MAX(p->B96_2, 1.0e-6);
    }

    if(p->mpirank == 0 && (p->B96_1 > 0.0 || p->B96_2 > 0.0))
        cout << "FNPF-IW relaxation zones: gen " << p->B96_1 << " m, beach " << p->B96_2
             << " m, rates " << mugen << " " << mubeach << " 1/s" << endl;
}

double fnpf_iwave::rampf(double t)
{
    const double pi = 3.14159265358979323846;

    if(tramp <= 0.0 || t >= tramp)
        return 1.0;

    if(t <= 0.0)
        return 0.0;

    return 0.5 * (1.0 - cos(pi * t / tramp));
}

void fnpf_iwave::theory(lexer *p, double x, double y, double t,
                        double &e, double &f, double &l, double &s)
{
    e = f = l = s = 0.0;

    if(wtype == 1)
    {
        const double th = kw * (x - xmin) - ww * t;
        const double r = rampf(t);
        const double sn = sin(th), cs = cos(th);

        e = r * asurf * cs;
        l = r * ai * cs;
        f = r * (g * asurf / ww) * sn;
        s = r * (R * Gu - Gl) * sn;
    }

    if(wtype == 2)
    {
        const double H1 = hu;

        const double xi = (x - xs - cw * t) / lam;
        const double th = (fabs(xi) > 300.0 ? (xi > 0.0 ? 1.0 : -1.0) : tanh(xi));
        const double s2 = sech2(xi);

        l = ai * s2;
        e = gam * l;

        //  int_{+inf}^{x} sech^2 = lam (tanh - 1)
        //  int_{+inf}^{x} sech^4 = lam (tanh - tanh^3/3 - 2/3)
        const double I2 = lam * (th - 1.0);
        const double I4 = lam * (th - th * th * th / 3.0 - 2.0 / 3.0);

        const double hlt = hlth;
        const double gm1 = gam - 1.0;

        const double phil = cw * ai / hlt * I2 - cw * ai * ai / (hlt * hlt) * I4;
        const double phiu = cw * gm1 * ai / H1 * I2 - cw * gm1 * gm1 * ai * ai / (H1 * H1) * I4;

        f = phiu;
        s = R * phiu - phil;
    }

    // interface hump released from rest (initial condition only)
    if(wtype == 3)
    {
        const double yc = p->A468;
        const double r0 = p->A469;
        const double r2 = (x - xs) * (x - xs) + (p->j_dir == 1 ? (y - yc) * (y - yc) : 0.0);

        l = amp * exp(-r2 / (r0 * r0));
    }
}

//  Relaxation zones of the numerical wave tank, B 96 L_gen L_beach:
//  generation from x_min over L_gen towards the theory, absorption over
//  L_beach before x_max towards still water, with the square of the REEF3D
//  weight, G = (1 - (exp(xi^3.5)-1)/(exp(1)-1))^2, i.e. a quadratic rather
//  than linear onset at the zone entrance.
//
//  Internal waves are slow: a period spans hundreds to thousands of time
//  steps, set by the surface-mode CFL.  Blending with weight G at every step
//  or stage then relaxes at a rate that grows with 1/dt, and the zone
//  entrance acts as a wall.  Here the zones are a relaxation term
//      df/dt = -mu G(x) (f - f_target),   mu = A 467 * c / L_zone,
//  integrated exactly once per time step,
//      f <- f_target + (f - f_target) exp(-mu G dt),
//  so the absorption does not depend on the time step.  The rate grows
//  without bound towards the outer boundary, mu G/(1-G), so the theory (or
//  still water) is imposed exactly there, while near the zone entrance it
//  is mu G, small, which keeps the entrance from reflecting.  With the rate
//  scaled by the crossing time of the zone, L_zone/c (c the wave celerity,
//  or the internal long-wave speed without a wave), A 467 is the number of
//  e-foldings a wave receives in the zone.  A 467 4 with zones of one to two
//  wavelengths gives about 1% reflection.
void fnpf_iwave::relax_ini(lexer *p, ghostcell *pgc)
{
    xmin = p->xcoormin;
    xmax = p->xcoormax;
    ymin = p->ycoormin;
    ymax = p->ycoormax;

    const double e1 = exp(1.0) - 1.0;

    SLICELOOP4
    {
        rgen(i, j) = rbeach(i, j) = 0.0;

        const double x = p->XP[IP];

        if(p->B96_1 > 0.0 && x - xmin < p->B96_1)
        {
            const double xi = (x - xmin) / p->B96_1;
            rgen(i, j) = pow(1.0 - (exp(pow(xi, 3.5)) - 1.0) / e1, 2.0);
        }

        if(p->B96_2 > 0.0 && xmax - x < p->B96_2)
        {
            const double xi = (xmax - x) / p->B96_2;
            rbeach(i, j) = pow(1.0 - (exp(pow(xi, 3.5)) - 1.0) / e1, 2.0);
        }
    }
}

void fnpf_iwave::relax(lexer *p, ghostcell *pgc, double t, slice &e, slice &f, slice &l, slice &s)
{
    // dt<=0: plain blending with G, used for the initial state
    const double dtr = p->dt;

    SLICELOOP4
    {
        const double rg = rgen(i, j), rb = rbeach(i, j);

        // waves 1 and 2 are generated; without a wave the zone absorbs
        if(rg > 0.0 && (wtype == 1 || wtype == 2))
        {
            double te, tf, tl, ts;
            theory(p, p->XP[IP], p->YP[JP], t, te, tf, tl, ts);

            const double wg = (t <= 0.0 && p->count == 0) ? rg : 1.0 - exp(-mugen * rg / MAX(1.0 - rg, 1.0e-6) * dtr);

            e(i, j) = wg * te + (1.0 - wg) * e(i, j);
            f(i, j) = wg * tf + (1.0 - wg) * f(i, j);
            l(i, j) = wg * tl + (1.0 - wg) * l(i, j);
            s(i, j) = wg * ts + (1.0 - wg) * s(i, j);
        }

        if(rg > 0.0 && !(wtype == 1 || wtype == 2) && !(t <= 0.0 && p->count == 0))
        {
            const double wa = 1.0 - exp(-mugen * rg / MAX(1.0 - rg, 1.0e-6) * dtr);
            e(i, j) *= (1.0 - wa);
            f(i, j) *= (1.0 - wa);
            l(i, j) *= (1.0 - wa);
            s(i, j) *= (1.0 - wa);
        }

        if(rb > 0.0)
        {
            const double wb = (t <= 0.0 && p->count == 0) ? rb : 1.0 - exp(-mubeach * rb / MAX(1.0 - rb, 1.0e-6) * dtr);

            e(i, j) *= (1.0 - wb);
            f(i, j) *= (1.0 - wb);
            l(i, j) *= (1.0 - wb);
            s(i, j) *= (1.0 - wb);
        }
    }

    bc_slice(p, pgc, e);
    bc_slice(p, pgc, f);
    bc_slice(p, pgc, l);
    bc_slice(p, pgc, s);
}
