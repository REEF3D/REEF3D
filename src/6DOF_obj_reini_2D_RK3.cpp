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

#include"6DOF_obj_2D.h"
#include"6DOF_geometry.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"slice.h"

void sixdof_obj_2D::reini_2D(lexer *p, ghostcell *pgc, slice &f)
{
    // curvilinear grid (G 50): fs is the exact distance already (ray_cast_2D_curv)
    if(p->geo_curv==1)
    return;

	if(p->count==0)
	{
	reiniter=2*int(p->maxlength/(1.0*p->DXM));
    
    if(p->mpirank==0)
	cout<<"initializing 6DOF... "<<endl<<endl;
	}

	if(p->count>0)
	reiniter=p->G541;

    for(int q=0;q<reiniter;++q)
    {
	// Step 1
    reini_stage(p,f,f,lrk1,1.0,0.0,1.0);

	wgcsl(p,pgc,lrk1);

    // Step 2
    reini_stage(p,f,lrk1,lrk2,0.75,0.25,0.25);

	wgcsl(p,pgc,lrk2);

    // Step 3
    reini_stage(p,f,lrk2,f,1.0/3.0,2.0/3.0,2.0/3.0);

	wgcsl(p,pgc,f);
	}

    wgcsl(p,pgc,f);
}

// one stage, r = a f + b g + c dts K(g): the rows on the threads of the ship with the window of SFLOW on a device. A cell
// takes the neighbours from g, so r may be f, but not g
void sixdof_obj_2D::reini_stage(lexer *p, slice &f, slice &g, slice &r, double a, double b, double c)
{
    const int nj = p->jmax, mg = marge;
    const long o = -long(p->imin)*nj - p->jmin;
    const double *const F = f.V, *const G = g.V, *const DT = dts.V;
    const double *const DXP = p->DXP, *const DYP = p->DYP, *const DXN = p->DXN, *const DYN = p->DYN;
    double *const R = r.V, *const KV = K.V;
    const int *const flag = p->flagslice4;
    const bool two = p->j_dir==1;

    // the upwind WENO derivative of ddweno_f_nug::dswenox/dswenoy, along one grid line: v the value of the cell, st from cell
    // to cell, D the distances of the cell centres, m the cell in the tables
    auto weno = [&](const double *v, long st, const double *D, int m, double ****qf, double ***cf, double ****isf, bool up)
    {
        if(up)
        return weno5_nug(qf[m][uf],cf[m][uf],isf[m][uf],0,(v[-2*st]-v[-3*st])/D[m-3],(v[-st]-v[-2*st])/D[m-2],
                         (v[0]-v[-st])/D[m-1],(v[st]-v[0])/D[m],(v[2*st]-v[st])/D[m+1],weno_nug_func::psi,weno_nug_func::epsilon,wtype,teno_ct);

        return weno5_nug(qf[m][uf],cf[m][uf],isf[m][uf],3,(v[-st]-v[-2*st])/D[m-2],(v[0]-v[-st])/D[m-1],
                         (v[st]-v[0])/D[m],(v[2*st]-v[st])/D[m+1],(v[3*st]-v[2*st])/D[m+2],weno_nug_func::psi,weno_nug_func::epsilon,wtype,teno_ct);
    };

    auto diff = [&](const double *v, long st, const double *D, int m, double ****qf, double ***cf, double ****isf, double sg)
    {
        const double dm = (v[0]-v[-st])/D[m-1];
        const double dp = (v[st]-v[0])/D[m];
        double d = 0.0;

        if(dm*sg>0.0 && dp*sg>-dm*sg)
        d = weno(v,st,D,m,qf,cf,isf,true);

        if(dp*sg<0.0 && dm*sg<-dp*sg)
        d = weno(v,st,D,m,qf,cf,isf,false);

        if(dp*sg>0.0 && dm*sg<0.0)
        d = 0.0;

        return d;
    };

    auto row = [&](int ii)
    {
        for(int jj=wj0; jj<wj1; ++jj)
        {
        const long q = long(ii)*nj + jj + o;

            if(flag[q]<=0)
            continue;

        const double v = G[q];
        const double sg = fabs(v)<1.0e-8 ? 1.0 : v/sqrt(v*v);
        const double dx = diff(G+q,nj,DXP,ii+mg,qfx,cfx,isfx,sg);
        const double dy = two ? diff(G+q,1,DYP,jj+mg,qfy,cfy,isfy,sg) : 0.0;

        const double dnorm = sqrt(dx*dx + dy*dy);
        const double deltax = 0.5*(DXN[ii+mg] + DYN[jj+mg]);
        const double sign = v/sqrt(v*v + dnorm*dnorm*deltax*deltax);

        KV[q] = -(sign*dnorm - sign);
        R[q] = a*F[q] + b*v + c*DT[q]*KV[q];
        }
    };

    const int nw = wi1-wi0;
    const int T = wwin ? MAX(1,MIN(ship_threads(),nw*(wj1-wj0)/4000+1)) : 1;

    if(T==1)
    {
    for(int ii=wi0; ii<wi1; ++ii)
    row(ii);

    return;
    }

    sixdof_geometry::parallel(T,[&](int t)
    {
    const int i0 = wi0 + int(long(nw)*t/T), i1 = wi0 + int(long(nw)*(t+1)/T);

    for(int ii=i0; ii<i1; ++ii)
    row(ii);
    });
}

void sixdof_obj_2D::time_preproc_2D(lexer* p)
{	
    n=0;
	SLICELOOP4
	{
	dts(i,j) = p->F43*MIN(p->DXP[IP],p->DYP[JP]);
	++n;
	}
}

