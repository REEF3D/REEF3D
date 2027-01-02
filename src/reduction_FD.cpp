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

#include"reduction_FD.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"ghostcell.h"
#include"sediment_fdm.h"

reduction_FD::reduction_FD(lexer *p) : bedslope(p)
{
}

reduction_FD::~reduction_FD()
{
}

void reduction_FD::start(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    
    sed_rows(p,[&](int i0, int i1)
    {
        double r=1.0;

    SEDROWS
    {
    // longitudinal
    r = cos(s->teta(i,j))*(1.0 - tan(s->teta(i,j))/tan(s->phi(i,j)));
    
    // transversal
    r*= cos(s->alpha(i,j))*sqrt(1.0 - pow(tan(s->alpha(i,j)),2.0)/pow(tan(s->phi(i,j)),2.0));
        
        // limiter
        if( 1.0-s->teta(i,j)/s->phi(i,j) < 0.0 || 1.0-s->alpha(i,j)/s->phi(i,j)< 0.0)
        if(p->S84==2)
        r = 0.1/(fabs(s->gamma(i,j)) + 0.0000001)+0.1;
    
    
    r=MAX(r,0.01);
    r=MIN(r,2.0);   // adverse slope at the angle of repose: 2 cos(phi), 1.73 for phi = 30 deg (1.5 cut slopes above 27 deg)

	if(sed_x(p,i,j)<p->S71)
	r=1.0;

	if(sed_x(p,i,j)>p->S72)
	r=10.0;
	
    s->reduce(i,j)=r;
    }
    });
}




