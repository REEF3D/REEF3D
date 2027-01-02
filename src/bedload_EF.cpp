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

#include"bedload_EF.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"sediment_fdm.h"

bedload_EF::bedload_EF(lexer *p)
{
    g=9.81;
    d50=p->S20;
    mu_d = p->S18;
}

bedload_EF::~bedload_EF()
{
}

void bedload_EF::start(lexer* p, ghostcell* pgc, sediment_fdm *s)
{
    
    d50 = s->dk;
	
    sed_rows(p,[&](int i0, int i1)
    {
        double qb,Ts,Tb,p_EF,Ub;

	SEDROWS
    {
        qb=0.0;   // also for a NaN shear stress, where neither branch below applies
        
        Ts = s->shields_crit(i,j);
        Tb = s->shields_eff(i,j);
        
        if(s->active(i,j)==1 && Tb>Ts)
        {
        Ub = (1.0 - 0.7*sqrt(Ts/Tb)) * 10.0*s->shearvel_eff(i,j);
        
        p_EF = pow(1.0 + pow((1.0/6.0)*PI*mu_d/(Tb-Ts),4.0), -1.0/4.0);
        
        qb = 1.0/6.0 * PI * d50 * p_EF * Ub;
        }
        
        
    
        if(s->active(i,j)==0 || Tb<=Ts)
        qb=0.0;
	
        s->qbe(i,j) = qb;
	}
    });
    
    pgc->gcsl_start4(p,s->qbe,1);
}
