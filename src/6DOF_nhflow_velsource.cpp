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

#include "6DOF_nhflow.h"
#include "fdm.h"
#include "fdm2D.h"
#include "fdm_nhf.h"
#include "ghostcell.h"
#include "lexer.h"

void sixdof_nhflow::isource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_nhflow::jsource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_nhflow::ksource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_nhflow::isource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    // actuator disks of the load models (ship propellers)
    for(int nb = 0; nb < number6DOF; ++nb)
        fb_obj[nb]->actuator_source(p, d, pgc, WL, 0, d->F);

    if(p->X10 == 3)
        LOOP
        {
            dfdx_plus = (press(i + 1, j) - press(i, j)) / p->DXP[IP];
            dfdx_min = (press(i, j) - press(i - 1, j)) / p->DXP[IM1];

            dfdx = WL(i, j) * (press(i + 1, j) - press(i - 1, j)) / (p->DXP[IP] + p->DXP[IM1]);

            // curvilinear grid (G 50): the physical x-gradient (chain rule on the cell centres)
            if(p->geo_curv == 1)
            {
                double gx, gy;
                p->geo_grad(i, j, press(i + 1, j), press(i - 1, j), press(i, j + 1), press(i, j - 1), gx, gy);
                dfdx = WL(i, j) * gx;
            }

            d->F[IJK] += dfdx / p->W1;
        }
}

void sixdof_nhflow::jsource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    // actuator disks of the load models (ship propellers)
    for(int nb = 0; nb < number6DOF; ++nb)
        fb_obj[nb]->actuator_source(p, d, pgc, WL, 1, d->G);

    if(p->X10 == 3)
        LOOP
        {
            dfdy_plus = (press(i, j + 1) - press(i, j)) / p->DYP[JP];
            dfdy_min = (press(i, j) - press(i, j - 1)) / p->DYP[JM1];

            dfdy = WL(i, j) * (press(i, j + 1) - press(i, j - 1)) / (p->DYP[JP] + p->DYP[JM1]);

            // curvilinear grid (G 50): the physical y-gradient
            if(p->geo_curv == 1)
            {
                double gx, gy;
                p->geo_grad(i, j, press(i + 1, j), press(i - 1, j), press(i, j + 1), press(i, j - 1), gx, gy);
                dfdy = WL(i, j) * gy;
            }

            d->G[IJK] += dfdy / p->W1;
        }
}

void sixdof_nhflow::ksource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    // actuator disks of the load models (ship propellers)
    for(int nb = 0; nb < number6DOF; ++nb)
        fb_obj[nb]->actuator_source(p, d, pgc, WL, 2, d->H);
}

bool sixdof_nhflow::nhflow_press(lexer *p, slice &ps)
{
    if(p->X10 != 3)
        return false;

    for(int ii = p->imin; ii < p->imin + p->imax; ++ii)
        for(int jj = p->jmin; jj < p->jmin + p->jmax; ++jj)
            ps(ii, jj) = press(ii, jj);

    return true;
}

void sixdof_nhflow::isource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

void sixdof_nhflow::jsource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

