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
Authors: Hans Bihs, Fabian Knoblauch
--------------------------------------------------------------------*/

#include "komega_func_PLIC.h"
#include "fdm.h"
#include "ghostcell.h"
#include "ioflow.h"
#include "lexer.h"
#include "vrans.h"

komega_func_PLIC::komega_func_PLIC(lexer *p, fdm *a, ghostcell *pgc) : rans_io(p, a), komega_bc(p)
{
    if(p->j_dir == 0)
        epsi = p->T38 * (1.0 / 2.0) * (p->DXM + p->DZM);

    if(p->j_dir == 1)
        epsi = p->T38 * (1.0 / 3.0) * (p->DXM + p->DYM + p->DZM);
}

komega_func_PLIC::~komega_func_PLIC()
{
}

void komega_func_PLIC::clearfield(lexer *p, fdm *a, field &b)
{
    LOOP
        b(i, j, k) = 0.0;
}

void komega_func_PLIC::isource(lexer *p, fdm *a)
{
    if(p->T33 == 0)
        ULOOP
    a->F(i, j, k) = 0.0;

    if(p->T33 == 1)
        ULOOP
    a->F(i, j, k) = -(2.0 / 3.0) * (kin(i + 1, j, k) - kin(i, j, k)) / p->DXP[IP];
}

void komega_func_PLIC::jsource(lexer *p, fdm *a)
{
    if(p->T33 == 0)
        VLOOP
    a->G(i, j, k) = 0.0;

    if(p->T33 == 1)
        VLOOP
    a->G(i, j, k) = -(2.0 / 3.0) * (kin(i, j + 1, k) - kin(i, j, k)) / p->DYP[JP];
}

void komega_func_PLIC::ksource(lexer *p, fdm *a)
{
    if(p->T33 == 0)
        WLOOP
    a->H(i, j, k) = 0.0;

    if(p->T33 == 1)
        WLOOP
    a->H(i, j, k) = -(2.0 / 3.0) * (kin(i, j, k + 1) - kin(i, j, k)) / p->DZP[KP];
}

void komega_func_PLIC::eddyvisc(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans)
{
    double factor;
    double H;
    int n;

    if(p->T34 == 0)
        LOOP
        {
            eddyv0(i, j, k) = MAX(MAX(kin(i, j, k) / ((eps(i, j, k)) > (1.0e-20) ? (eps(i, j, k)) : (1.0e20)), 0.0),
                                  0.0001 * a->visc(i, j, k));
        }

    if(p->T34 == 1)
        LOOP
            eddyv0(i, j, k) = MAX(MIN(MAX(kin(i, j, k) / ((eps(i, j, k)) > (1.0e-20) ? (eps(i, j, k)) : (1.0e20)), 0.0), fabs(p->T31 * kin(i, j, k)) / (strainterm(p, a) + 1.0e-20)),
                                  0.0001 * a->visc(i, j, k));

    // URANS
    if(p->T10 == 22)
        LOOP
        {
            if(p->j_dir == 0)
                dxm = pow(p->DXN[IP] * p->DZN[KP], (1.0 / 2.0));

            if(p->j_dir == 1)
                dxm = pow(p->DXN[IP] * p->DYN[JP] * p->DZN[KP], (1.0 / 3.0));

            if(p->T34 == 0)
                eddyv0(i, j, k) = MIN(1.0, dxm * p->cmu * p->T23 * MAX(eps(i, j, k), 0.0) / pow((kin(i, j, k) > (1.0e-20) ? (kin(i, j, k)) : (1.0e20)), 0.5))

                                  * MAX(MAX(kin(i, j, k) / ((eps(i, j, k)) > (1.0e-20) ? (eps(i, j, k)) : (1.0e20)), 0.0), 0.0001 * a->visc(i, j, k));

            if(p->T34 == 1)
                eddyv0(i, j, k) = MIN(1.0, dxm * p->cmu * p->T23 * MAX(eps(i, j, k), 0.0) / pow((kin(i, j, k) > (1.0e-20) ? (kin(i, j, k)) : (1.0e20)), 0.5))

                                  * MAX(MIN(MAX(kin(i, j, k) / ((eps(i, j, k)) > (1.0e-20) ? (eps(i, j, k)) : (1.0e20)), 0.0), fabs(p->T31 * kin(i, j, k)) / (strainterm(p, a) + 1.0e-20)),
                                        0.0001 * a->visc(i, j, k));
        }

    // stabilization
    if(p->T41 == 0)
        LOOP
            a->eddyv(i, j, k) = eddyv0(i, j, k);

    if(p->T41 == 1)
        LOOP
        {
            double Sij2_val = Sij2(p, a);

            if(Sij2_val > 1.0e-20)
                a->eddyv(i, j, k) = MIN(eddyv0(i, j, k), MAX(kin(i, j, k) / ((eps(i, j, k)) > (1.0e-20) ? (eps(i, j, k)) : (1.0e20)), 0.0) * (p->cmu * kw_alpha * Qij2(p, a)) / (p->T42 * kw_beta * Sij2_val));

            else
                a->eddyv(i, j, k) = eddyv0(i, j, k);
        }

    if(p->B98 == 3 || p->B98 == 4 || p->B99 == 3 || p->B99 == 4 || p->B99 == 5)
    {
        for(int q = 0; q < 5; ++q)
            for(n = 0; n < p->gcin_count; ++n)
            {
                i = p->gcin[n][0] + q;
                j = p->gcin[n][1];
                k = p->gcin[n][2];

                if(i >= p->knox || p->flag4[IJK] < 0)  // stay inside the local subdomain and the fluid
                    continue;

                // no eddy viscosity in the air next to the boundary; the water keeps the value from above (it was
                // set back to the T 34 1 value here, without the URANS factor T 10 22 and the stabilization T 41)
                if(a->phi(i, j, k) < 0.0)
                    a->eddyv(i, j, k) = MIN(a->eddyv(i, j, k), 1.0e-4);
            }
    }

    // free surface eddyv minimum
    if(p->T39 == 1)
    {
        double sgs_val;
        double c_sgs = 0.2;
        double factor = 1.0;

        LOOP
        {
            epsi = p->T38 * (1.0 / 3.0) * (p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);

            if(p->j_dir == 0)
                epsi = p->T38 * (1.0 / 2.0) * (p->DXN[IP] + p->DZN[KP]);

            // dimensionless weight, 1 at vof = 0.5
            if(a->vof(i, j, k) > p->F93 && a->vof(i, j, k) < p->F94)
                dirac = 0.5 * (1.0 + cos(2.0 * PI * (a->vof(i, j, k) - 0.5)));

            else
                dirac = 0.0;

            if(dirac > 0.0)
            {
                sgs_val = pow(c_sgs, 2.0) * (p->j_dir == 1 ? pow(p->DXN[IP] * p->DYN[JP] * p->DZN[KP], 2.0 / 3.0) : p->DXN[IP] * p->DZN[KP]) * strainterm(p, a->u, a->v, a->w);  // strainterm is already sqrt(2 Sij Sij)

                a->eddyv(i, j, k) = MAX(a->eddyv(i, j, k), dirac * sgs_val);
            }
        }
    }

    pvrans->eddyv_func(p, a);

    pgc->start4(p, eddyv0, 24);
    pgc->start4(p, a->eddyv, 24);
}

void komega_func_PLIC::kinsource(lexer *p, fdm *a, vrans *pvrans)
{
    int count = 0;

    LOOP
    {
        if(wallf(i, j, k) == 0)
        {
            a->M.p[count] += p->cmu * MAX(eps(i, j, k), 0.0);
            a->rhsvec.V[count] += pk(p, a, a->eddyv);
        }

        ++count;
    }

    count = 0;

    // buoyancy (T 45 1), G_b = -pk_b: a sink (stable stratification) is taken implicitly as (-G_b/k) k, so it
    // cannot drive k negative (Patankar); a source goes to the right-hand side
    if(p->T45 == 1)
        LOOP
        {
            const double gb = -pk_b(p, a, a->eddyv);

            if(gb < 0.0)
                a->M.p[count] += -gb / MAX(kin(i, j, k), 1.0e-10);

            if(gb > 0.0)
                a->rhsvec.V[count] += gb;

            ++count;
        }

    pvrans->kw_source(p, a, kin);
}

void komega_func_PLIC::epssource(lexer *p, fdm *a, vrans *pvrans, field &kin)
{
    count = 0;
    double dirac;

    LOOP
    {
        a->M.p[count] += kw_beta * MAX(eps(i, j, k), 0.0);

        // production of omega alpha S^2, S^2 = 2 Sij Sij: the form with the unlimited nu_t = k/omega
        // (Wilcox 1988; Menter's SST). With the limited eddy viscosity, alpha omega/k nu_t0 S^2, the production
        // was proportional to omega wherever the limiter T 34 was active (omega < S/T31): omega could not grow
        // from a small value, k had no dissipation and grew at the rate T31 S (free surface, start from rest)
        const double pk0 = pk(p, a, eddyv0);

        // (where omega was not above 0 when nu_t0 was taken, nu_t0 is 0 and pk0/nu_t0 0/0: the production
        // alpha S^2 itself. With the quotient the right-hand side was not a number and the solve of omega
        // left omega as it was: the weir of validation CFD AMR speed/31, a level-1 cell next to the sill)
        if(eddyv0(i, j, k) > 0.0)
            a->rhsvec.V[count] += kw_alpha * pk0 / eddyv0(i, j, k);
        else
            a->rhsvec.V[count] += kw_alpha * Sij2(p, a);
        ++count;
    }

    pvrans->omega_source(p, a, kin, eps);
}

void komega_func_PLIC::epsfsf(lexer *p, fdm *a, ghostcell *pgc, ioflow *pflow)
{
    pflow->waterlevel_update(p, a, pgc);

    // free-surface damping (T 36 > 0): turbulence length scale y' at the interface (Celik & Rodi 1984)
    //   omega_s = k^0.5/(cmu^0.25 kappa y'),  T36 1: y' = T37,  2: 1/y' = 1/T37 + 1/walld,  3: y' = T37 h (h local water depth)
    // applied as a lower bound omega = max(omega, w omega_s) with the dimensionless weight
    // w = 0.5(1 + cos(pi phi/epsi)) in the band |phi| < epsi (w = 1 at the interface, 0 at the band edge),
    // so the damping only ever lowers nu_t and does not depend on the grid spacing
    if(p->T36 > 0)
        LOOP
        {
            epsi = p->T38 * (1.0 / 3.0) * (p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);

            if(p->j_dir == 0)
                epsi = p->T38 * (1.0 / 2.0) * (p->DXN[IP] + p->DZN[KP]);

            double w = 0.0;

            if(a->vof(i, j, k) > p->F93 && a->vof(i, j, k) < p->F94)
                w = 0.5 * (1.0 + cos(2.0 * PI * (a->vof(i, j, k) - 0.5)));

            if(w > 0.0)
            {
                double ly = p->T37;

                if(p->T36 == 2)
                    ly = 1.0 / (1.0 / p->T37 + 1.0 / (a->walld(i, j, k) > 1.0e-20 ? a->walld(i, j, k) : 1.0e20));

                if(p->T36 == 3)
                {
                    const double h = fsf_depth(p, a);
                    ly = (h > 0.0) ? p->T37 * h : -1.0;  // no interface in this rank's column: no damping
                }

                if(ly > 0.0)
                {
                    ly = MAX(ly, 0.5 * p->DZN[KP]);

                    const double eps_s = 2.5 * pow(p->cmu, -0.25) * pow(fabs(kin(i, j, k)), 0.5) / (ly > 1.0e-20 ? ly : 1.0e-20);

                    eps(i, j, k) = MAX(eps(i, j, k), w * eps_s);
                }
            }
        }
}

