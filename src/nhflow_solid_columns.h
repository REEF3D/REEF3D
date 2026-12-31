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

#ifndef NHFLOW_SOLID_COLUMNS_H_
#define NHFLOW_SOLID_COLUMNS_H_

// The fixed solids (d->SOLID: A 580 1, A 581-590) as vertical walls, for the open cell faces of the semi-implicit
// (nhflow_momentum_SI_cut.cpp) and of the explicit schemes (nhflow_forcing_open.cpp).
//
// S: the distance of every column to the solid. Over the depth it is the same outside of a vertical wall; inside, the lower
// and the upper end of the solid are nearer than the wall in the end layers, the largest distance counts.
// Returns false, on all ranks, where a solid covers a part of the depth only (its distance changes over the depth by more
// than that of the wall of a battered pier): then S is no wall.

#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include"increment.h"
#include<cmath>

inline bool nhflow_solid_columns(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &S)
{
    const int marge = increment::marge;
    int i,j,k;
    int part=0;

    SLICELOOP4
    {
    double s=0.0, mn=1.0e20, mx=-1.0e20;

        for(k=0;k<p->knoz;++k)
        {
        const double f = d->SOLID[IJK];
        s += p->DZN[KP]*f;
        mn = MIN(mn,f);
        mx = MAX(mx,f);
        }

    const double dx = 0.5*(p->DXN[IP]+p->DYN[JP]);
    S(i,j) = mn<0.0 && mx<=0.0 ? mn : s;

        // water above or below a solid in one column, or a distance that runs with the depth next to a solid
        if((mn<-0.75*dx && mx>0.25*dx) || (mn<0.0 && mx>1.5*dx) || (mn>=0.0 && mn<0.75*dx && mx-mn>1.5*dx))
        part = 1;
    }

    if(pgc->globalisum(part)>0)
    return false;

    // the ghost columns: a wall of the domain mirrors
    SLICELOOP4
    {
        if(p->flagslice4[Im1J]<0) S(i-1,j)=S(i-2,j)=S(i-3,j)=S(i,j);
        if(p->flagslice4[Ip1J]<0) S(i+1,j)=S(i+2,j)=S(i+3,j)=S(i,j);
    }

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    {
    S(ii,-1)=S(ii,-2)=S(ii,-3)=S(ii,0);
    S(ii,p->knoy)=S(ii,p->knoy+1)=S(ii,p->knoy+2)=S(ii,p->knoy-1);
    }

    return true;
}

// the distance S of column (a,b) for the corners of the columns (the mean of the four columns around a corner): without the
// part of the curvature of the level set in that mean (h^2/8 of the Laplacian) and with the mean distance between a curved
// wall and its chord in a cell (h^2/12), so that the plan area of a pile is that of the circle, not of the polygon in it
inline double nhflow_solid_column_wall(lexer *p, slice &S, int a, int b)
{
    const int m = increment::marge;
    const double dx = 0.5*(p->DXN[a+m]+p->DYN[b+m]);
    const double c = (1.0/8.0 + 1.0/12.0)*((S(a+1,b)-2.0*S(a,b)+S(a-1,b)) + (S(a,b+1)-2.0*S(a,b)+S(a,b-1)));
    return S(a,b) - MAX(MIN(c,0.1*dx),-0.1*dx);
}

// columns with less open part than this are solid, faces with less than the second are closed
const double nhflow_solid_cutmin = 0.05;
const double nhflow_solid_facemin = 0.02;

// open part of an edge (of a face in plan) with the distances a, b at its ends
inline double nhflow_solid_open1(double a, double b)
{
    if(a>=0.0 && b>=0.0)
    return 1.0;

    if(a<=0.0 && b<=0.0)
    return 0.0;

    return a>0.0 ? a/(a-b) : b/(b-a);
}

// open part of the unit square (of a column in plan) with the distances c0 (0,0), c1 (1,0), c2 (1,1), c3 (0,1) at its corners
inline double nhflow_solid_open2(const double *c)
{
    const double X[4] = {0.0,1.0,1.0,0.0}, Y[4] = {0.0,0.0,1.0,1.0};
    double px[8],py[8];
    int n=0;

    for(int q=0;q<4;++q)
    {
    const int r=(q+1)%4;

        if(c[q]>=0.0)
        {
        px[n]=X[q]; py[n]=Y[q]; ++n;
        }

        if((c[q]>=0.0)!=(c[r]>=0.0))
        {
        const double t=c[q]/(c[q]-c[r]);
        px[n]=X[q]+t*(X[r]-X[q]); py[n]=Y[q]+t*(Y[r]-Y[q]); ++n;
        }
    }

    double s=0.0;
    for(int q=0;q<n;++q)
    {
    const int r=(q+1)%n;
    s += px[q]*py[r]-px[r]*py[q];
    }

    return n>2 ? 0.5*fabs(s) : 0.0;
}

#endif
