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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"bedshear.h"
#include"sediment_curv.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"sflow_vegetation.h"

#define HP (fabs(b->hp(i,j))>1.0e-20?b->hp(i,j):1.0e20)

// SFLOW
void bedshear::taubed(lexer *p, fdm2D *b, ghostcell *pgc, sediment_fdm *s)
{
    double density=p->W1;

    sed_rows(p,[&](int i0, int i1)
    {
        double uabs,cf,manning,tau;
    double U,V;

    SEDROWS
    {
    tau = 0.0;

    // cell velocity (curvilinear grid G 50: sediment_curv.h)
    if(p->geo_curv==1)
    sediment_curv::cellvel(p,s,i,j,U,V);
    else
    {
    U = 0.5*(s->P(i,j) + s->P(i-1,j));
    V = 0.5*(s->Q(i,j) + s->Q(i,j-1));
    }

    uabs = sqrt(U*U + V*V);

    // S 16 1: Manning-Strickler with the grain roughness ks = S 21 d50, 1/n = 8.1 sqrt(g)/ks^(1/6) = 25.4/ks^(1/6)
    // (as NHFLOW S 16 6). With n = ks^(1/6)/20, the coefficient of the bed friction of the flow (A 218, B 50),
    // the stress was 1.6 times that of the rough log law for the same ks (S 16 2).
    manning = pow(s->ks(i,j),1.0/6.0)/(8.1*sqrt(9.81));

    if(p->S16==1)
    {
    // (not below the depth where the log laws below are clamped, 12h/ks = e: a cell that the front has just reached holds
    // almost no water in the semi-implicit step of SFLOW, and h^(-1/3) had no bound there: 0 for no water, 5e5 for 1e-17 m)
    cf = pow(manning,2.0)/pow(MAX(b->hp(i,j),2.718281828459045/12.0*s->ks(i,j)),1.0/3.0);

    tau = p->W1*9.81*cf*uabs*uabs;
    }

    // Keulegan: U/u* = 2.5 ln(12h/ks), tau = rho U^2/(U/u*)^2, 12h/ks clamped to e as in the 3D log laws (no
    // singular shear in thin water)
    if(p->S16==2 || p->S16==3)
    {
    cf = 2.5*log(MAX(12.0*b->hp(i,j)/s->ks_eff(i,j),2.718281828459045));

    tau = p->W1*uabs*uabs/(cf*cf);
    }

    if(p->S16==4)
    {
    tau=p->W1*b->kin(i,j)*0.3;
    }

    // vegetation (A 239 1): the slower flow between the plants on the bed
    if(b->veg!=nullptr && HP<1.0e19)
    tau *= b->veg->bed_share(i,j,fabs(p->W22)*pow(b->ks(i,j),1.0/3.0)/400.0/pow(HP,1.0/3.0),HP);

    s->tau_eff(i,j) = tau;
    s->tau_i(i,j) = tau;     // depth-averaged: no separate grain shear stress
    s->shearvel_eff(i,j) = sqrt(tau/density);
    s->shields_eff(i,j) = tau/((p->S22-density)*fabs(p->W22)*p->S20);
    }
    });
}

void bedshear::taucritbed(lexer *p, fdm2D *b, ghostcell *pgc, sediment_fdm *s)
{
	double density = p->W1;
    
    sed_rows(p,[&](int i0, int i1)
    {
        double tauc;

    SEDROWS
    {
    tauc = (p->S30*fabs(p->W22)*(p->S22-p->W1))*p->S20*s->reduce(i,j);
  
    s->tau_crit(i,j) = tauc;
    s->shearvel_crit(i,j) = sqrt(tauc/density);
    s->shields_crit(i,j) = tauc/((p->S22-density)*fabs(p->W22)*p->S20);
    
    s->MOB(i,j) = s->shields_eff(i,j)/(fabs(s->shields_crit(i,j))>1.0e-10?s->shields_crit(i,j):1.0e10);
    }
    });
}
