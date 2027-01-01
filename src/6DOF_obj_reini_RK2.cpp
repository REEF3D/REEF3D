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

#include"6DOF_obj_cfd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reinidisc_f.h"
#include"6DOF_prof.h"
#include<algorithm>

// The cells whose distance to the hull can be told from the cut-off (10 cells, ray_cast), and as many around them as the
// stencil of the stages reaches: beyond, the distance is one value, with no slope, and nothing of it gets to the hull.
// On a large tank that is most of the cells, and they took a tenth of a time step.  b: is, ie, js, je, ks, ke on this rank
void sixdof_obj_cfd::hull_cells(lexer *p, ghostcell *pgc, int reach, int *b)
{
    double lo[3] = {1.0e20,1.0e20,1.0e20}, hi[3] = {-1.0e20,-1.0e20,-1.0e20};
    double **t[3] = {tri_x,tri_y,tri_z};

    for(int n=0; n<tricount; ++n)
    for(int d=0; d<3; ++d)
    for(int q=0; q<3; ++q)
    {
        lo[d] = MIN(lo[d],t[d][n][q]);
        hi[d] = MAX(hi[d],t[d][n][q]);
    }

    const double *const X[3] = {p->XP,p->YP,p->ZP};
    const double *const D[3] = {p->DXN,p->DYN,p->DZN};
    const int kn[3] = {p->knox,p->knoy,p->knoz};

    for(int d=0; d<3; ++d)
    {
        // (the largest cell of the grid in this direction: a stretched grid keeps the cells it needs)
        double h = 0.0;
        for(int q=0; q<kn[d]; ++q)
        h = MAX(h,D[d][q+marge]);
        h = pgc->globalmax(h);

        const double r = 11.0*p->DXM + double(reach+1)*h;

        b[2*d] = 0;
        b[2*d+1] = kn[d];

        if(d==1 && p->j_dir==0)
        continue;

        while(b[2*d]<kn[d] && X[d][b[2*d]+marge]<lo[d]-r)
        ++b[2*d];

        while(b[2*d+1]>b[2*d] && X[d][b[2*d+1]-1+marge]>hi[d]+r)
        --b[2*d+1];
    }

    for(int d=0; d<3; ++d)
    if(b[2*d]>=b[2*d+1])
    {
        for(int q=0; q<6; ++q)
        b[q] = 0;
        return;
    }
}

void sixdof_obj_cfd::reini_RK2(lexer* p, fdm* a, ghostcell* pgc, field &f)
{	
    sixdof_prof::scope ps_(sixdof_prof::reini);

    LOOP
	{
    if(p->j_dir==0)
    dt.V[IJK] = p->F43*MIN(p->DXP[IP],p->DZP[KP]);
    
    if(p->j_dir==1)
	dt.V[IJK] = p->F43*MIN3(p->DXP[IP],p->DYP[JP],p->DZP[KP]);
	}
	
	reiniter=5;
	
	if(p->count==0)
	{
    if(p->mpirank==0)
	cout<<endl<<"initializing fb..."<<endl<<endl;
	reiniter=5;
	}

    reinidisc_f *const prd = static_cast<reinidisc_f*>(prdisc);      // (ini_cfd)

    // three cells per stage, two stages per iteration
    int b[6];
    hull_cells(p,pgc,6*reiniter,b);

    #define HULLLOOP for(i=b[0]; i<b[1]; ++i) for(j=b[2]; j<b[3]; ++j) for(k=b[4]; k<b[5]; ++k) PCHECK

    // the cells outside: no slope, the distance grows by the step of every stage
    const auto outside = [&]() { return i<b[0] || i>=b[1] || j<b[2] || j>=b[3] || k<b[4] || k>=b[5]; };

    LOOP
    if(outside())
    {
        const double l = (f.V[IJK]<0.0) ? -1.0 : 1.0;

        for(int q=0; q<reiniter; ++q)
        {
            const double f1 = f.V[IJK] + dt.V[IJK]*l;
            f.V[IJK] = 0.5*f.V[IJK] + 0.5*f1 + 0.5*dt.V[IJK]*l;
        }

        frk1.V[IJK] = f.V[IJK];
    }

    for(int q=0;q<reiniter;++q)
	{
        // Step 1
		prd->start_box(p,a,pgc,f,L,b);

		HULLLOOP
		frk1.V[IJK] = f.V[IJK] + dt.V[IJK]*L.V[IJK];

         pgc->start4a(p,frk1,50);
        
        
        // Step 2
		prd->start_box(p,a,pgc,frk1,L,b);

		HULLLOOP
		f.V[IJK] = 0.5*f.V[IJK] + 0.5*frk1.V[IJK] + 0.5*dt.V[IJK]*L.V[IJK];

        pgc->start4a(p,f,50);
	}

    #undef HULLLOOP
}
