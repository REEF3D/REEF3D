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

#include "fdm2D.h"
#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"

void iowave::wavegen2D(lexer *p, fdm2D *b, ghostcell *pgc, slice &P, slice &Q, slice &bed, slice &eta)
{
    double uval, vval, wval;
    double deltaz;

    p->wavetime = p->simtime;

    // B 98 8 (SIRW, arc_sirw; runs as B 98 4): the reflected wave of the band from two gauges in front of the inlet
    // leaves through it with its own velocity (depth average of the filter levels); what the prediction does not
    // explain (the deviation of the first cell from the target minus the predicted reflected wave: long waves below
    // the band, nonlinear parts) leaves with the shallow-water velocity. Unlike FNPF (iowave_fnpf_dirichlet-wavegen.cpp)
    // without a low pass: the depth-averaged model has no near field at the inlet, and the low pass let a long
    // pulse through (non-hydrostatic SFLOW, A 220 1: 10.6 mm of a 20 mm pulse came back from the inlet, without
    // it 0.13 mm). In the hydrostatic SFLOW the shallow-water velocity is exact at every frequency, and B 98 8 is
    // the shallow-water absorption u = u_T - sqrt(g/h) (eta - eta_T); with the pressure the filters add the
    // dispersion of the band. The surface at the inlet takes the
    // computed one (zero gradient) instead of the target, so the reflected wave is not held at the inlet.
    // Hydrostatic SFLOW (A 220 0): shallow-water dispersion in the filters (arc_sirw::swdisp). Without a band (B 534,
    // B 528 or the period of the B 92 wave: the eta time series of B 92 20 has none) the filters are off and the
    // shallow-water absorption alone runs.
    const bool absorb = sirw_in_req;

    if(sirw_in.on)
        sirw_in.update(p, pgc, eta, p->simtime);

    for(n = 0; n < p->gcslin_count; n++)
    {
        i = p->gcslin[n][0];
        j = p->gcslin[n][1];

        x = xgen(p);
        y = ygen(p);
        x1 = xgen1(p);
        y2 = ygen2(p);

        // u
        deltaz = (0.5 * (eta(i, j) + eta(i + 1, j)) + p->wd - 0.5 * (bed(i, j) + bed(i + 1, j))) / (double(p->B160));

        uval = 0.0;
        z = -p->wd;
        for(int qn = 0; qn <= p->B160; ++qn)
        {
            uval += wave_u(p, pgc, x1, y, z);

            z += deltaz;
        }
        uval /= double(p->B160 + 1);

        // v
        deltaz = (0.5 * (eta(i, j) + eta(i, j + 1)) + p->wd - 0.5 * (bed(i, j) + bed(i, j + 1))) / (double(p->B160));

        vval = 0.0;
        z = -p->wd;
        for(int qn = 0; qn <= p->B160; ++qn)
        {
            vval += wave_v(p, pgc, x, y2, z);

            z += deltaz;
        }
        vval /= double(p->B160 + 1);

        // w at the inflow
        z = eta(i, j);

        wval = wave_w(p, pgc, x, y, z);

        if(absorb)
        {
            const double hc = MAX(b->depth(i, j) + eta(i, j), 1.0e-6);
            const double etaT = wave_eta(p, pgc, x, y);
            const double etaR = sirw_in.on ? sirw_in.eta(p->simtime) : 0.0;

            // the velocity of the predicted reflected wave, depth average over the levels of the target velocity
            deltaz = (eta(i, j) + p->wd - bed(i, j)) / (double(p->B160));
            double uR = 0.0;
            z = -p->wd + bed(i, j);
            if(sirw_in.on)
            {
                for(int qn = 0; qn <= p->B160; ++qn)
                {
                    uR += sirw_in.velocity(p->simtime, z);
                    z += deltaz;
                }
                uR /= double(p->B160 + 1);
            }

            uval += uR - (eta(i, j) - etaT - etaR) * sqrt(9.81 / hc);
        }

        P(i - 1, j) = uval + p->Ui;
        P(i - 2, j) = uval + p->Ui;
        P(i - 3, j) = uval + p->Ui;

        Q(i - 1, j) = vval;
        Q(i - 2, j) = vval;
        Q(i - 3, j) = vval;

        b->ws(i - 1, j) = wval;
        b->ws(i - 2, j) = wval;
        b->ws(i - 3, j) = wval;

        if(absorb)
        {
            eta(i - 1, j) = eta(i, j);
            eta(i - 2, j) = eta(i, j);
            eta(i - 3, j) = eta(i, j);
        }
        else
        {
            eta(i, j) = wave_eta(p, pgc, x, y);
            eta(i - 1, j) = wave_eta(p, pgc, x, y);
            eta(i - 2, j) = wave_eta(p, pgc, x, y);
            eta(i - 3, j) = wave_eta(p, pgc, x, y);
        }
    }
}
