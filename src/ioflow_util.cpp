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

#include"ioflow_gcio.h"
#include"ioflow_f.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"vrans.h"
#include"patchBC_interface.h"

void ioflow_f::gcio_update(lexer *p, fdm *a, ghostcell *pgc)
{
    ioflow_gcio_lists(p,p->flagsf4,nullptr);

    if(p->I10==1 && p->count==0)
    velini(p,a,pgc);

    ioflow_gcio_marks(p,p->flagsf4,pBC);
}


void ioflow_f::gcio_update_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    ioflow_gcio_lists(p,p->DF,p->wet);

    ioflow_gcio_marks(p,p->DF,pBC);
}

// the log profile of the inflow and outflow (B 61 2, 4, 5) takes the distance to the wall from a->walld at its cells.
// It was stored here at the start, in the order of the list of the inflow cells (gcin): when a bed at the inflow (sediment)
// passes a cell centre, gcio_update makes the list anew and the cells took the distance of other cells, the last ones a value
// from beyond the array (velocities of the inflow different from run to run)
void ioflow_f::inflow_walldist(lexer *p, fdm *a, ghostcell *pgc, convection *pconvec, reini *preini, ioflow *pflow)
{
}

// Distance to the wall for the log profile of the inflow and outflow (B 61 2, 4, 5), wd the distance to the faces of the
// grid (a->walld). The sediment bed or topography is a level set inside the grid, walldistance() does not know it:
// with the height above the grid bottom the profile was nearly uniform down to the bed, with several times the bed shear
// stress of the flow behind it. The height above the bed is that of the present bed: a->walld is set once at the start, and
// where the bed at the inflow moves (sediment) the profile kept the height above the first bed
double ioflow_f::bed_distance(lexer *p, fdm *a, double wd, int ii, int jj, int kk)
{
    if(p->toporead==0)
    return wd;

    const double h = a->topo(ii,jj,kk);

    return h>0.0 ? MIN(wd,h) : wd;
}

void ioflow_f::veltimesave(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans)
{
    pvrans->veltimesave(p,a,pgc);
}

void ioflow_f::vrans_sed_update(lexer *p,fdm *a,ghostcell *pgc, vrans *pvrans)
{
    pvrans->sed_update(p,a,pgc);
}


