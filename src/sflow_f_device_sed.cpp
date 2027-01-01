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

#include"sflow_f.h"
#include"sflow_device.h"
#include"sediment.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"

// Sediment transport (S 10) with SFLOW on a device (N 60). The bed changes every S 44 steps or S 46 seconds; the sediment
// objects stay on the host. In a step with a bed update the device stops after its last stage, before the wetting and
// drying sweep at the end of the step: there the CPU step calls sediment::start_sflow too. The host takes the fields,
// moves the bed, and gives the device the new still water depth; the water column of the cells stays. Then the sweep
// goes on with the new bed (sflow_eta::depth_update). The steps in between do not touch the host.
// The cell loops of the update and of the exchange run in the threads of the host (host_threads.h), with the result of one.

void sflow_f::device_sediment_set(lexer *p, fdm2D *b, ghostcell *pgc)
{
    pdev->bed_step = nullptr;

    if(p->S10>0 && psed->due_sflow(p))
    pdev->bed_step = [this,p,b,pgc](){device_sediment(p,b,pgc);};
}

void sflow_f::device_sediment(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double t0 = pgc->timer();
    const bool threads = host_par_on();

    // the bed update in the free cores of the host (sediment_rows.h)
    host_par_use(true);

    pdev->bed_pull(p,b);
    device_fields(p,b,pgc,true);
    device_turb(p,b,pgc,false);

    // a multi-block grid: the blocks, whose step is complete
    if(pdmb!=nullptr)
    device_mb_sed_pull(p,b,pgc);

    psed->start_sflow(p,b,pgc,pflow,b->P,b->Q);

    sed_rows(p,[&](int i0, int i1)
    {
    SLICEROWS4
    b->depth(i,j) = p->wd - b->bed(i,j);
    });

    pgc->gcsl_start4(p,b->depth,50);

    pdev->bed_set(p,b);
    device_walls(p,b,pgc);

    if(pdmb!=nullptr)
    device_mb_sed_set(pgc);

    host_par_use(threads);

    ++device_sed_n;
    device_sed_t += pgc->timer()-t0;
}
