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

#include "etimestep.h"
#include "cfd_airband_dt.h"
#include "cfd_gravitywave_dt.h"
#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"
#include "turbulence.h"
#include <iomanip>

etimestep::etimestep(lexer *p) : epsi(1.0e-19), c0_orig(p->N47)
{
}

etimestep::~etimestep()
{
}

void etimestep::start(fdm *a, lexer *p, ghostcell *pgc, turbulence *pturb)
{
    p->umax = p->vmax = p->wmax = p->viscmax = irsm = jrsm = krsm = 0.0;
    p->epsmax = p->kinmax = p->pressmax = 0.0;
    p->pressmin = 1.0e9;

    p->umax = p->vmax = p->wmax = p->viscmax = 0.0;
    p->dt_old = p->dt;

    p->umax = MAX(p->W11_u, p->umax);
    p->umax = MAX(p->W12_u, p->umax);
    p->umax = MAX(p->W13_u, p->umax);
    p->umax = MAX(p->W14_u, p->umax);
    p->umax = MAX(p->W15_u, p->umax);
    p->umax = MAX(p->W16_u, p->umax);

    p->vmax = MAX(p->W11_v, p->vmax);
    p->vmax = MAX(p->W12_v, p->vmax);
    p->vmax = MAX(p->W13_v, p->vmax);
    p->vmax = MAX(p->W14_v, p->vmax);
    p->vmax = MAX(p->W15_v, p->vmax);
    p->vmax = MAX(p->W16_v, p->vmax);

    p->wmax = MAX(p->W11_w, p->wmax);
    p->wmax = MAX(p->W12_w, p->wmax);
    p->wmax = MAX(p->W13_w, p->wmax);
    p->wmax = MAX(p->W14_w, p->wmax);
    p->wmax = MAX(p->W15_w, p->wmax);
    p->wmax = MAX(p->W16_w, p->wmax);

    sqd = 1.0 / (p->DXM * p->DXM);

    // maximum values: local first, then one reduction over all ranks
    ULOOP
    p->umax = MAX(p->umax, fabs(a->u(i, j, k)));

    VLOOP
    p->vmax = MAX(p->vmax, fabs(a->v(i, j, k)));

    WLOOP
    p->wmax = MAX(p->wmax, fabs(a->w(i, j, k)));

    LOOP
        p->viscmax = MAX(p->viscmax, a->visc(i, j, k) + a->eddyv(i, j, k));

    LOOP
        p->kinmax = MAX(p->kinmax, pturb->kinval(i, j, k));

    LOOP
        p->epsmax = MAX(p->epsmax, pturb->epsval(i, j, k));

    LOOP
    {
        p->pressmax = MAX(p->pressmax, a->press(i, j, k));
        p->pressmin = MIN(p->pressmin, a->press(i, j, k));
    }

    {
        double gmax[12] = {p->umax, p->vmax, p->wmax, a->maxF, a->maxG, a->maxH, 0.0,
                           p->viscmax, p->kinmax, p->epsmax, p->pressmax, -p->pressmin};

        pgc->globalmax(gmax, 12);

        p->umax = gmax[0];
        p->vmax = gmax[1];
        p->wmax = gmax[2];
        a->maxF = gmax[3];
        a->maxG = gmax[4];
        a->maxH = gmax[5];
        p->viscmax = gmax[7];
        p->kinmax = gmax[8];
        p->epsmax = gmax[9];
        p->pressmax = gmax[10];
        p->pressmin = -gmax[11];
    }

    // with the mesh refinement (G 1) cfd_amr::timestep prints them, over the finest grids
    if(p->mpirank == 0 && (p->count % p->P12 == 0) && p->amr_cfd == 0)
    {
        cout << "umax: " << setprecision(3) << p->umax << " \t utime: " << p->utime << endl;
        cout << "vmax: " << setprecision(3) << p->vmax << " \t vtime: " << p->vtime << endl;
        cout << "wmax: " << setprecision(3) << p->wmax << " \t wtime: " << p->wtime << endl;
    }

    p->umax = MAX(p->umax, p->ufbmax);
    p->vmax = MAX(p->vmax, p->vfbmax);
    p->wmax = MAX(p->wmax, p->wfbmax);

    velmax = max(p->umax, p->vmax, p->wmax);

    if(p->mpirank == 0 && (p->count % p->P12 == 0))
        cout << "viscmax: " << p->viscmax << endl;

    if(p->mpirank == 0 && (p->count % p->P12 == 0))
        cout << "kinmax: " << p->kinmax << endl;

    if(p->mpirank == 0 && (p->count % p->P12 == 0))
        cout << "epsmax: " << p->epsmax << endl;

    // maximum reynolds stress source term
    visccrit = p->viscmax * (6.0 / pow(p->DXM, 2.0));

    // N 57 (with the level set): the criterion of the time step with the velocities of the water and of
    // a band of N 57 cells into the air; the air beyond the band gets its stability limit below
    // (cfd_airband_dt.h). The global maxima are restored for the logs after the time step.
    const bool airband = (p->N57 > 0.0 && p->F30 > 0);
    const double umax_all = p->umax, vmax_all = p->vmax, wmax_all = p->wmax;
    cfd_airband ab;

    if(airband)
    {
        ab = cfd_airband_dt().compute(p, a, pgc);
        p->umax = MAX(ab.uw, p->ufbmax);
        p->vmax = MAX(ab.vw, p->vfbmax);
        p->wmax = MAX(ab.ww, p->wfbmax);

        for(double wi : {p->W11_u, p->W12_u, p->W13_u, p->W14_u, p->W15_u, p->W16_u})
            p->umax = MAX(p->umax, wi);

        for(double wi : {p->W11_v, p->W12_v, p->W13_v, p->W14_v, p->W15_v, p->W16_v})
            p->vmax = MAX(p->vmax, wi);

        for(double wi : {p->W11_w, p->W12_w, p->W13_w, p->W14_w, p->W15_w, p->W16_w})
            p->wmax = MAX(p->wmax, wi);
    }

    cu = 1.0e10;
    cv = 1.0e10;
    cw = 1.0e10;

    if(p->N50 == 1)
        LOOP
        {
            dx = MIN3(p->DXP[IP], p->DYN[JP], p->DZN[KP]);

            visc = 0.5 * (a->eddyv(i, j, k) + a->eddyv(i + 1, j, k)) + 0.5 * (a->visc(i, j, k) + a->visc(i + 1, j, k));

            cu = MIN(cu, 2.0 / ((sqrt(p->umax * p->umax + p->vmax * p->vmax + p->wmax * p->wmax) / dx + visc * (6.0 / pow(dx, 2.0)))

                                + sqrt(pow(sqrt(p->umax * p->umax + p->vmax * p->vmax + p->wmax * p->wmax) / dx + visc * (6.0 / pow(dx, 2.0)), 2.0)

                                       + (4.0 * fabs(MAX3(a->maxF, a->maxG, a->maxH))) / dx)));
        }

    if(p->N50 == 2)
        LOOP
        {
            dx = MIN3(p->DXP[IP], p->DYN[JP], p->DZN[KP]);

            visc = 0.5 * (a->eddyv(i, j, k) + a->eddyv(i + 1, j, k)) + 0.5 * (a->visc(i, j, k) + a->visc(i + 1, j, k));

            cu = MIN(cu, 2.0 / ((sqrt(p->umax * p->umax) / p->DXP[IP] + visc * (6.0 / pow(p->DXP[IP], 2.0)))

                                + sqrt(pow(sqrt(p->umax * p->umax) / p->DXP[IP] + visc * (6.0 / pow(p->DXP[IP], 2.0)), 2.0)

                                       + (4.0 * fabs(a->maxF)) / p->DXN[IP])));

            cv = MIN(cv, 2.0 / ((sqrt(p->vmax * p->vmax) / p->DYN[JP] + visc * (6.0 / pow(p->DYN[JP], 2.0)))

                                + sqrt(pow(sqrt(p->vmax * p->vmax) / p->DYN[JP] + visc * (6.0 / pow(p->DYN[JP], 2.0)), 2.0)

                                       + (4.0 * fabs(a->maxG)) / p->DYN[JP])));

            cw = MIN(cw, 2.0 / ((sqrt(p->wmax * p->wmax) / p->DZN[KP] + visc * (6.0 / pow(p->DZN[KP], 2.0)))

                                + sqrt(pow(sqrt(p->wmax * p->wmax) / p->DZN[KP] + visc * (6.0 / pow(p->DZN[KP], 2.0)), 2.0)

                                       + (4.0 * fabs(a->maxH)) / p->DZN[KP])));
        }

    cu = MIN3(cu, cv, cw);

    // minimum over all ranks
    cu = pgc->globalmin(cu);

    p->dt = p->N47 * cu;

    // N 54: the gravity-wave limit (the acceleration term is without gravity then)
    if(p->N54 > 0.0)
    {
        double dxg = 1.0e10;
        LOOP
            dxg = MIN(dxg, (p->j_dir == 1) ? MIN3(p->DXN[IP], p->DYN[JP], p->DZN[KP]) : MIN(p->DXN[IP], p->DZN[KP]));
        dxg = pgc->globalmin(dxg);
        p->dt = MIN(p->dt, cfd_gravitywave_dt(p->N54, p->W20, p->W21, p->W22, dxg));
    }

    // N 57: the air beyond the band, dt <= N 58 / max(|u|/dx + |v|/dy + |w|/dz)
    if(airband)
    {
        const double dtw = p->dt;
        p->dt = MIN(p->dt, ab.dta);

        if(p->mpirank == 0 && (p->count % p->P12 == 0))
            cout << "N 57 dt: water and band " << setprecision(4) << dtw << "  air beyond the band " << ab.dta
                 << " (largest air speed " << setprecision(3) << ab.ua << ", in the band " << MAX3(ab.uw, ab.vw, ab.ww) << ")"
                 << ((ab.dta < dtw) ? "  -> air" : "  -> water and band") << endl;

        p->umax = umax_all;
        p->vmax = vmax_all;
        p->wmax = wmax_all;
    }

    a->maxF = 0.0;
    a->maxG = 0.0;
    a->maxH = 0.0;
}

void etimestep::ini(fdm *a, lexer *p, ghostcell *pgc)
{

    p->umax = p->vmax = p->wmax = p->viscmax = -1e19;

    p->umax = MAX(p->W10, p->umax);
    p->viscmax = MAX(p->W2, p->W4);

    p->umax = MAX(p->W11_u, p->umax);
    p->umax = MAX(p->W12_u, p->umax);
    p->umax = MAX(p->W13_u, p->umax);
    p->umax = MAX(p->W14_u, p->umax);
    p->umax = MAX(p->W15_u, p->umax);
    p->umax = MAX(p->W16_u, p->umax);

    p->vmax = MAX(p->W11_v, p->vmax);
    p->vmax = MAX(p->W12_v, p->vmax);
    p->vmax = MAX(p->W13_v, p->vmax);
    p->vmax = MAX(p->W14_v, p->vmax);
    p->vmax = MAX(p->W15_v, p->vmax);
    p->vmax = MAX(p->W16_v, p->vmax);

    p->wmax = MAX(p->W11_w, p->wmax);
    p->wmax = MAX(p->W12_w, p->wmax);
    p->wmax = MAX(p->W13_w, p->wmax);
    p->wmax = MAX(p->W14_w, p->wmax);
    p->wmax = MAX(p->W15_w, p->wmax);
    p->wmax = MAX(p->W16_w, p->wmax);

    ULOOP
    p->umax = MAX(p->umax, fabs(a->u(i, j, k)));

    p->umax = pgc->globalmax(p->umax);

    VLOOP
    p->vmax = MAX(p->vmax, fabs(a->v(i, j, k)));

    p->vmax = pgc->globalmax(p->vmax);

    WLOOP
    p->wmax = MAX(p->wmax, fabs(a->w(i, j, k)));

    p->wmax = pgc->globalmax(p->wmax);

    p->umax = MAX(p->umax, 2.0 * p->ufbmax);
    p->umax = MAX(p->umax, 2.0 * p->vfbmax);
    p->umax = MAX(p->umax, 2.0 * p->wfbmax);

    p->umax = MAX(p->umax, 2.0 * p->X210_u);
    p->umax = MAX(p->umax, 2.0 * p->X210_v);
    p->umax = MAX(p->umax, 2.0 * p->X210_w);

    p->umax = MAX(p->umax, 2.0);

    p->umax += 2.0;

    p->dt = p->DXM / (p->umax + epsi);

    LOOP
        p->viscmax = MAX(p->viscmax, a->visc(i, j, k) + a->eddyv(i, j, k));

    visccrit = (p->viscmax * (6.0 / pow(p->DXM, 2.0)));

    dx = p->DXM;
    cu = 1.0e10;

    LOOP
    {
        dx = MIN3(p->DXN[IP], p->DYN[JP], p->DZN[KP]);

        cu = MIN(cu, 2.0 / ((sqrt(p->umax * p->umax + p->vmax * p->vmax + p->wmax * p->wmax)) / dx

                            + sqrt((4.0 * fabs(MAX3(a->maxF, a->maxG, a->maxH))) / dx)));
    }
    cu = pgc->globalmin(cu);

    p->dt = p->N47 * cu * 0.25;
    p->dt_old = p->dt;

    // the accelerations of the first step: gravity and the pressure gradient W 29 (from rest without gravity
    // the criterion saw no force at all, and the first step diverged)
    a->maxF = fabs(a->gi + p->W29_x);
    a->maxG = fabs(a->gj + p->W29_y);
    a->maxH = fabs(a->gk + p->W29_z);
}

double etimestep::max(double val1, double val2, double val3)
{
    double maxi;

    maxi = val1;

    if(maxi < val2)
        maxi = val2;

    if(maxi < val3)
        maxi = val3;

    if(maxi < 0.0)
        maxi = 0.0;

    return maxi;
}
