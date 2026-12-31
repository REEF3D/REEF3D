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

#include "fdm_nhf.h"
#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"

void iowave::nhflow_precalc_dirichlet(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double etaval = 0.0;
    double Dact, uwave, vwave, wwave;

    p->wavetime = p->simtime;

    // B 533 (A 515 2): the flux over the actual depth brings the mean mass flux M of the waves in; the
    // return current -M / h (ramped like M, with the square of the ramp) takes it out again, so the edge
    // brings no net water and keeps the slow modulation of the wave flux (bound long waves)
    double umx = 0.0, umy = 0.0;
    if(p->B533 == 1)
    {
        double Mx, My;
        const bool ok = wave_mass_flux(p, Mx, My);

        if(!ok && p->mpirank == 0 && p->count == 0)
            cout << "iowave: B 533: the wave type gives no mean mass flux, none taken out" << endl;

        const double r = ramp(p);
        umx = r * Mx;
        umy = r * My;
    }

    for(n = 0; n < p->gcslin_count; n++)
    {
        i = p->gcslin[n][0];
        j = p->gcslin[n][1];

        xg = xgen(p);
        yg = ygen(p);

        etaval = wave_eta(p, pgc, xg, yg);

        eta(i - 1, j) = etaval;
        eta(i - 2, j) = etaval;
        eta(i - 3, j) = etaval;
    }

    count = 0;
    for(n = 0; n < p->gcin_count; n++)
    {
        i = p->gcin[n][0];
        j = p->gcin[n][1];
        k = p->gcin[n][2];

        x = xgen(p);
        y = ygen(p);

        if(p->A515 == 4)
        {
            // mass-conservative wavemaker:
            // - paddle kinematics sampled at the still-water sigma positions, so the
            //   layer fluxes integrate to the paddle's still-water stroke flux
            //   (piston: u*h, flap: theta_dot*int(z+l)dz over the still-water depth)
            // - wave flux over the still-water depth -> zero-mean flux, no net
            //   second-order (Stokes) mass input <u_p*eta> through the boundary
            // - current flux over the actual depth
            // - ghost velocity consistent with the actual depth: U = UH/D
            Dact = MAX(d->eta(i, j) + d->depth(i, j), p->A544);

            z = p->ZP[KP] * d->depth(i, j) + d->bed(i, j) - p->phimean;

            uwave = wave_u(p, pgc, x, y, z);
            vwave = wave_v(p, pgc, x, y, z);

            // moving paddle: 2nd-order Taylor terms of the paddle BC (B119)
            if(p->B119 == 1 && (p->B92 == 21 || p->B92 == 22 || p->B92 == 23))
                uwave += wave_paddle_Q(p, pgc, z);
            wwave = wave_w(p, pgc, x, y, z);

            // U
            UHval[count] = d->depth(i, j) * uwave + Dact * p->Ui;
            uval[count] = UHval[count] / Dact;

            // V
            VHval[count] = d->depth(i, j) * vwave;
            vval[count] = VHval[count] / Dact;

            // W
            wval[count] = wwave;
            WHval[count] = Dact * wval[count];
        }

        else
        {
            if(p->A515 == 1)
                etaval = 0.0;

            if(p->A515 == 2)
                etaval = d->eta(i, j);

            if(p->A515 == 3)
                etaval = eta(i - 1, j);

            z = p->ZSP[IJK] - p->phimean;

            // U
            uval[count] = wave_u(p, pgc, x, y, z) + p->Ui;

            // B 533: minus the return current of the waves' mass flux
            if(p->B533 == 1 && p->A515 == 2)
                uval[count] -= umx / MAX(d->depth(i, j), 1.0e-6);

            // moving paddle: 2nd-order Taylor terms of the paddle BC (B119)
            if(p->B119 == 1 && (p->B92 == 21 || p->B92 == 22 || p->B92 == 23))
                uval[count] += wave_paddle_Q(p, pgc, z);
            UHval[count] = (etaval + d->depth(i, j)) * uval[count];

            // V
            vval[count] = wave_v(p, pgc, x, y, z);

            if(p->B533 == 1 && p->A515 == 2)
                vval[count] -= umy / MAX(d->depth(i, j), 1.0e-6);

            VHval[count] = (etaval + d->depth(i, j)) * vval[count];

            // W
            wval[count] = wave_w(p, pgc, x, y, z);
            WHval[count] = (etaval + d->depth(i, j)) * wval[count];
        }

        ++count;
    }
}

