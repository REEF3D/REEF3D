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

#include"nhflow_force_ale.h"
#include"gauge_ckpt.h"
#include"gradient.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<sys/stat.h>
#include<sys/types.h>

nhflow_force_ale::nhflow_force_ale(lexer* p, fdm_nhf *d, ghostcell *pgc, int qn) : nhflow_gradient(p), ID(qn){}

nhflow_force_ale::~nhflow_force_ale(){}

void nhflow_force_ale::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    force_aleprintcount=0;

    // Read cylinder force input - xc,yc,rc,cd,cm
    xc = p->P85_x[ID];
	yc = p->P85_y[ID];
    rc = p->P85_r[ID];
	cd = p->P85_cd[ID];
	cm = p->P85_cm[ID];

    // Open files
    print_ini(p,d,pgc);

    // Ini arrays
	p->Darray(un, p->knoz);
    p->Darray(unn, p->knoz);
	p->Darray(vn, p->knoz);
    p->Darray(vnn, p->knoz);

    // Ini eta
	eta_n=0.0;

    // Ini time

    // Ini processor boundaries
	xstart = p->originx;
	ystart = p->originy;
	xend = p->endx;
	yend = p->endy;
    nk = p->knoz;
}

void nhflow_force_ale::ckpt_state(std::vector<double> &v, ghostcell *pgc)
{
    gauge_ckpt_put(v,pgc,here(),{{un,nk},{vn,nk},{&eta_n,1}});
}

void nhflow_force_ale::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    last = gauge_ckpt_get(v,k,here(),{{un,nk},{vn,nk},{&eta_n,1}});
}

void nhflow_force_ale::start(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if (xc >= xstart && xc < xend && yc >= ystart && yc < yend) // cylinder in processor
    {
        i = p->posc_i(xc);
        j = p->posc_j(yc);

        // Calculate force
        force_ale_force(p,d,pgc);
    }
    
    else
    {
        Fx = Fy = 0.0;
    }

    // the first step has no velocities before it, so no acceleration: not written
    const bool first = !last;
    last = true;

    // every step for the acceleration, written every P 80 steps
    if(first || p->count%p->P80!=0)
    return;

    // Sum up to distribute forces
    Fx = pgc->globalsum(Fx);
    Fy = pgc->globalsum(Fy);

    // Print
    if(p->mpirank==0)
    print_force_ale(p,d,pgc);
}
