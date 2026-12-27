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

#include"sflow_vegetation.h"
#include"vegetation_map.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"

using namespace std;

bool sflow_vegetation::on(const lexer *p)
{
    return p->A10==2 && p->A239==1;
}

sflow_vegetation::sflow_vegetation(lexer *p, fdm2D *b, ghostcell *pgc) : K(p), hv(p), pl(p)
{
    const char *m = nullptr;

    if(p->A218!=1)
    m = "the bed friction A 218 1 is needed (roughness B 50)";

    if(p->G1>0 || p->geo_mb>0)
    m = "not with mesh refinement and multi-block grids";

    if(p->N60>0)
    m = "not on the device (N 60)";

    if(m!=nullptr)
    {
        if(p->mpirank==0)
        cout<<endl<<"!!! SFLOW vegetation (A 239 1): "<<m<<" !!!"<<endl<<endl;

        pgc->final(true);
        exit(1);
    }

    const vegetation_map map(p,pgc);

    SLICEBASELOOP
    K(i,j) = hv(i,j) = pl(i,j) = 0.0;

    double area = 0.0, kmax = 0.0;

    SLICELOOP4
    {
        double k, h;
        bool w;

        if(!map.cell(p,i,j,k,h,w))
        continue;

        K(i,j) = k;
        hv(i,j) = h;
        pl(i,j) = w ? 1.0 : 0.0;
        area += p->DXN[IP]*p->DYN[JP];
        kmax = MAX(kmax,k);
    }

    pgc->gcsl_start4(p,K,50);
    pgc->gcsl_start4(p,hv,50);
    pgc->gcsl_start4(p,pl,50);

    area = pgc->globalsum(area);
    kmax = pgc->globalmax(kmax);

    if(p->mpirank==0)
    {
        cout<<"SFLOW vegetation (A 239 1): ";

        if(p->geo_curv==0)
        cout<<"cells with plants "<<area<<" m2, ";

        cout<<"largest 1/2 C_D m D "<<kmax<<" 1/m"<<endl;
    }

    (void)b;
}
