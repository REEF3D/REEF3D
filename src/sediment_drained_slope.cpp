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

#include"sediment_f.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"sandslide.h"

/*--------------------------------------------------------------------
Stable slope of a draining sand face for the sand slide (NHFLOW: swash zone, dune foot, banks under falling water).

A bed that was under water a moment ago is still saturated when the water draws down. The pore water then drains
along the slope, and the infinite slope with seepage parallel to its surface stands at
    tan(beta) = tan(phi) gamma'/gamma_sat,     gamma'/gamma_sat = (1-n)(rho_s - rho)/((1-n) rho_s + n rho),
about half the angle of repose (n = S 24; 0.35 for phi = 35 deg and n = 0.4), instead of at tan(phi).

Exposed:   the bed is above the water surface, or the dry bed, of its lowest neighbour.
Saturated: under water within the last n 0.1 m/K, the time in which the uppermost 0.1 m drain,
           K as for the seepage (S 151, default Hazen 0.01 (d50[mm])^2 m/s).
Everywhere else (below the water surface, on dry sand) the angle of repose is unchanged.

Called between slope_cds, which sets phi, and the sand slide; not in the checkpoint: after a restart a column counts
as saturated from its next wetting on. One grid (Cartesian or curvilinear), not
on the patches of the mesh refinement and the blocks (sediment_amr.cpp).
--------------------------------------------------------------------*/

void sediment_f::drained_slope_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->S90==0)
    return;

    if(ds_twet.size()==0)
    ds_twet.assign(size_t(p->imax)*size_t(p->jmax), -1.0e20);

    const double n = p->S24;
    const double rho = p->W1;
    const double ratio = (1.0-n)*(p->S22-rho)/((1.0-n)*p->S22 + n*rho);
    const double K = p->S151>0.0 ? p->S151 : 0.01*pow(p->S20*1000.0,2.0);
    const double tdrain = 0.1*n/K;
    const double hwet = 2.0*MAX(p->A544, 1.0e-4);

    // water surface, or the bed where it is dry
    auto surface = [&](int ii, int jj)
    {
        const double h = s->waterlevel(ii,jj);
        return s->bedzh(ii,jj) + (h>hwet ? h : 0.0);
    };

    SEDSLICELOOP
    {
        if(s->waterlevel(i,j)>hwet)
        ds_twet[IJ] = p->simtime;

        if(p->simtime-ds_twet[IJ]>tdrain)
        continue;

        double low = 1.0e20;

        if(p->DFBED[Im1J]>0 && SLIDE_NB(-1,0))
        low = MIN(low, surface(i-1,j));

        if(p->DFBED[Ip1J]>0 && SLIDE_NB(1,0))
        low = MIN(low, surface(i+1,j));

        if(p->DFBED[IJm1]>0 && SLIDE_NB(0,-1))
        low = MIN(low, surface(i,j-1));

        if(p->DFBED[IJp1]>0 && SLIDE_NB(0,1))
        low = MIN(low, surface(i,j+1));

        if(s->bedzh(i,j)>low)
        s->phi(i,j) = atan(ratio*tan(s->phi(i,j)));
    }
}
