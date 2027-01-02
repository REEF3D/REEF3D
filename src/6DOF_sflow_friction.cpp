/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
Authors: Hans Bihs, Tobias Martin
--------------------------------------------------------------------*/

// Ship waves of SFLOW (X 10 3) with friction (A 218 1): the hull and the water below it.
//
// The bed friction (sflow_rough_manning) acts on the velocity u of the water. The hull moves with U and drags the water
// below it along,
//
//     tau/rho = - c_f/2 |u - U| (u - U) S,
//
// S = sqrt(1 + |grad d|^2) the wetted surface of the hull over the area of the cell (d the draft: bottom and sides). The
// reaction is the frictional resistance of the ship (6DOF_obj_2D_squat.cpp: the viscous columns of REEF3D_6DOF_forces),
// CORAL gets it with the loads (Z 40).
//
// c_f is that of a smooth surface: ITTC 1957, 0.075/(log10 Re - 2)^2 with the length of the hull, or where it is larger
// that of the flow between two walls, 0.073 Re_h^(-1/4) with the depth h below the keel (Dean 1978), both with the
// relative velocity and the viscosity W 2. In shallow water with a small keel clearance the stress takes a good part of
// the velocity below the hull. Explicit in time (dt c_f |u - U|/h is small below a hull, and limited).

#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"slice.h"

void sixdof_sflow::sflow_hull_friction(lexer *p, fdm2D *b, int comp)
{
    if(p->X10!=3 || p->A218!=1 || (p->X400!=2 && p->X400!=10))
    return;

    double tx,ty;
    slice &f = comp==0 ? (slice&)b->F : (slice&)b->G;

    SLICELOOP4
    WETDRY
    if(hull_stress(p,b,shape_level0(p),i,j,tx,ty))
    f(i,j) += comp==0 ? tx : ty;
}

void sixdof_sflow::sflow_hull_shear(lexer *p, fdm2D *b, slice &tx, slice &ty)
{
    // several ships: the rectangles at the place of the ships
    if(number6DOF>1)
    hull_boxes(p);

    for(int nb=0; nb<number6DOF; ++nb)
    {
    const sflow_cells w = cells_of(p,nb);

        for(i=w.i0; i<w.i1; ++i)
        for(j=w.j0; j<w.j1; ++j)
        {
        double sx = 0.0, sy = 0.0;

            PSLICECHECK4
            WETDRY
            hull_stress(p,b,shape_level0(p),i,j,sx,sy);

        tx(i,j) = sx;
        ty(i,j) = sy;
        }
    }
}

int sixdof_sflow::hull_of(lexer *p, double x, double y)
{
    if(hbox.empty())
    hull_boxes(p);

    int nb = 0;
    if(number6DOF>1)
    {
        double dm = 1.0e20;
        for(int n=0; n<number6DOF; ++n)
        {
            const double d = hbox[n].distance(x,y);
            if(d<dm)
            {
            dm = d;
            nb = n;
            }
        }
    }

    return nb;
}

bool sixdof_sflow::hull_stress(lexer *p, fdm2D *b, slice &pr, int ii, int jj, double &tx, double &ty)
{
    if(pr(ii,jj)>=0.0)
    return false;

    const double rg = p->W1*fabs(p->W22);
    const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
    const double x = p->geo_curv==1 ? p->XC2D[q] : p->XP[ii+marge];
    const double y = p->geo_curv==1 ? p->YC2D[q] : p->YP[jj+marge];

    const int nb = hull_of(p,x,y);

    const double h = b->WL(ii,jj);
    if(h<=10.0*p->A244)
    return false;

    // the water relative to the hull
    const sixdof_obj_2D *o = fb_obj[nb];
    const double ur = b->U(ii,jj) - (o->amr_u(0) - o->amr_u(5)*(y - o->amr_c(1)));
    const double vr = (b->V(ii,jj) - (o->amr_u(1) + o->amr_u(5)*(x - o->amr_c(0))))*p->y_dir;
    const double ua = sqrt(ur*ur + vr*vr);

    // the slope of the hull
    double gx,gy;
    if(p->geo_curv==1)
    p->geo_grad(ii,jj,pr(ii+1,jj),pr(ii-1,jj),pr(ii,jj+1),pr(ii,jj-1),gx,gy);

    else
    {
    gx = (pr(ii+1,jj) - pr(ii-1,jj))/(p->DXP[ii+marge] + p->DXP[ii+marge-1]);
    gy = (pr(ii,jj+1) - pr(ii,jj-1))/(p->DYP[jj+marge] + p->DYP[jj+marge-1])*p->y_dir;
    }

    const double S = sqrt(1.0 + (gx*gx + gy*gy)/(rg*rg));

    const double L = hbox[nb].x1 - hbox[nb].x0;
    const double lr = log10(MAX(ua*L/p->W2,1.0e5)) - 2.0;
    const double cf = MAX(0.075/(lr*lr), 0.073*pow(MAX(ua*h/p->W2,3.0e3),-0.25));

    // not more than the water can lose in half a time step
    const double c = MIN(0.5*cf*S*ua, 0.5*h/p->dt);

    tx = -c*ur;
    ty = -c*vr;

    return true;
}
