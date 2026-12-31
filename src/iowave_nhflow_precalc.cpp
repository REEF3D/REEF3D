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
#include "nhflow_rankprof.h"

void iowave::wavegen_precalc_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    starttime = pgc->timer();

    // time of this step for wave_prestep (HDC reads its time levels there)
    p->wavetime = p->simtime;
    wave_prestep(p, pgc);

    // piston/flap wavemakers: 2nd-order set-up (B113, B119) with the depth at the paddle
    nhflow_paddle_setup(p, d, pgc);

    // tidal / current background (B 510-514)
    nhflow_bg_update(p, d, pgc);

    // the semi-implicit step on one grid (A 534 1, no mesh refinement or blocks) with B 95: the relaxation targets come
    // from wavegen_stage_nhflow at t^{n+1} in the step (rz_targets, or relax at its end) before anything reads them, so
    // those of t^n are not computed here (1.5 % of a 1D run with 2 layers). The arrays then hold the targets of t^n from
    // the step before, the same numbers. Not before the first step (nhf_stage_done): the initialisation (and a restart)
    // relaxes the fields with the targets of this call
    const bool si_stage = nhf_stage_done && p->A534 == 1 && p->G1 == 0 && p->geo_mb == 0 && p->B95 != 0.0 && p->B98 == 2;

    if(p->B89 == 0)
    {
        // the NHFLOW device (A 500) computes the targets itself (nhflow_device_waves)
        if(p->B98 == 2 && !si_stage && !nhf_dev_targets)
            nhflow_precalc_relax(p, d, pgc);

        if(p->B98 == 3 || p->B98 == 4)
            nhflow_precalc_dirichlet(p, d, pgc);
    }

    if(p->B89 == 1)
    {
        // waves on the background (B 530): the spatial parts again with the k of this step, every
        // B 530 N steps (when nhflow_wave_background sets a new target), at the current levels of the cells
        if(p->B530 > 0 && p->count > 0 && p->count % (p->B530_N > 1 ? p->B530_N : 1) == 0)
        {
            if(p->B98 == 2)
                nhflow_wavegen_precalc_decomp_space(p, pgc);

            if(p->B98 == 3 || p->B98 == 4)
                nhflow_wavegen_precalc_decomp_space_dirichlet(p, pgc);
        }

        if(p->B98 == 2 && !si_stage)
        {
            nhflow_wavegen_precalc_decomp_time(p, pgc);
            nhflow_wavegen_precalc_decomp_relax(p, d, pgc);
        }

        if(p->B98 == 3 || p->B98 == 4)
        {
            nhflow_wavegen_precalc_decomp_time(p, pgc);
            nhflow_wavegen_precalc_decomp_dirichlet(p, pgc);
        }
    }

    const double tw = pgc->timer();
    p->wavecalctime += tw - starttime;
    nhflow_rankprof::t[nhflow_rankprof::precalc] += tw - starttime;

    pgc->gcsync();

    nhflow_rankprof::t[nhflow_rankprof::precalc_wait] += pgc->timer() - tw;
}

void iowave::wavegen_precalc_ini_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    p->wavetime = p->simtime;
    wave_prestep(p, pgc);

    nhflow_paddle_setup(p, d, pgc);

    nhflow_bg_update(p, d, pgc);

    if(p->B98 == 2)
        nhflow_precalc_relax_ini(p, d, pgc);

    if(p->B98 == 3 || p->B98 == 4)
        nhflow_precalc_dirichlet_ini(p, d, pgc);
}

void iowave::nhflow_paddle_setup(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the paddle sits at the inflow boundary: use the still-water depth there
    // (e.g. a wavemaker pit), unless the wave theory depth is given with B 94
    if(paddle_setup == 1 || !(p->B92 == 21 || p->B92 == 22 || p->B92 == 23))
        return;

    double depth = 0.0;
    for(n = 0; n < p->gcslin_count; n++)
    {
        i = p->gcslin[n][0];
        j = p->gcslin[n][1];

        depth = MAX(depth, d->depth(i, j));
    }

    depth = pgc->globalmax(depth);

    if(p->B94 == 1)
        depth = p->B94_wdt;

    // depth not available yet: try again at the next call
    if(depth <= 0.0)
        return;

    wave_paddle_setup(p, pgc, depth);
    paddle_setup = 1;
}
