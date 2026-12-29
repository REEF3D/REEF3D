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
Authors: Hans Bihs, Tobias Martin
--------------------------------------------------------------------*/

#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"fdm2D.h"
#include"ghostcell.h"

void sixdof_sflow::isource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_sflow::jsource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_sflow::ksource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_sflow::isource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the pressure of the step (A 210 11/12/13: at the time of its water level, sflow_press_step)
    auto pv = [&](int a, int c) { return mid ? p->A227*press(a,c) + (1.0-p->A227)*press_n(a,c) : press(a,c); };

    // pressure of the moving body, cell centred source of the conserved momentum
    // (X 402 1: the pressure head is part of the HLL hydrostatic flux, see sixdof_sflow::pressure_head)
    if(p->X10==3 && p->X402==0)
	SLICELOOP4
    {
    dfdx = (pv(i+1,j)-pv(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);

    // curvilinear grid (G 50): the physical gradient (chain rule on the cell centres)
    if(p->geo_curv==1)
    {
    double gx,gy;
    p->geo_grad(i,j,pv(i+1,j),pv(i-1,j),pv(i,j+1),pv(i,j-1),gx,gy);
    dfdx = gx;
    }
    
    b->F(i,j) += b->WL(i,j)*dfdx/p->W1;
    }
    
    SLICELOOP4
    b->test(i,j) = press(i,j);
}

void sixdof_sflow::jsource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
    auto pv = [&](int a, int c) { return mid ? p->A227*press(a,c) + (1.0-p->A227)*press_n(a,c) : press(a,c); };

    if(p->X10==3 && p->X402==0)
	SLICELOOP4
    {
    dfdy = (pv(i,j+1)-pv(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);

    if(p->geo_curv==1)
    {
    double gx,gy;
    p->geo_grad(i,j,pv(i+1,j),pv(i-1,j),pv(i,j+1),pv(i,j-1),gx,gy);
    dfdy = gy;
    }
    
    b->G(i,j) += b->WL(i,j)*dfdy/p->W1;
    }
}

void sixdof_sflow::isource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_sflow::jsource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_sflow::ksource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

// The pressure of the step. The semi-implicit step takes the gradient of theta eta^{n+1} + (1-theta) eta^n (theta A 227), so the
// ship pressure of the same time, theta p^{n+1} + (1-theta) p^n: with the mean of the two the ship was (theta-1/2) U dt off its
// own hollow, a drag that grew with the time step (a hull moved sideways at 0.2 m/s with dt 0.043 s: 13 N/m instead of 4, 3 in
// small steps; validation 67).
bool sixdof_sflow::sflow_press_step(lexer *p, slice &ps)
{
    if(p->X10!=3)
    return false;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    ps(ii,jj) = mid ? p->A227*press(ii,jj) + (1.0-p->A227)*press_n(ii,jj) : press(ii,jj);

    return true;
}

bool sixdof_sflow::sflow_press_start(lexer *p, slice &ps)
{
    if(p->X10!=3)
    return false;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    ps(ii,jj) = mid ? press_n(ii,jj) : press(ii,jj);

    return true;
}
