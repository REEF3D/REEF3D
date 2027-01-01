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
#include<vector>

// the mean width of a column, and the distance between the centres of its two neighbours along the grid line in x (dir 1) or
// y (dir 2); curvilinear grid (G 50): physical
inline double nhflow_solid_width(lexer *p, int a, int b)
{
    const int m = increment::marge;
    return p->geo_curv==1 ? p->geo_width(a,b) : 0.5*(p->DXN[a+m]+p->DYN[b+m]);
}

inline double nhflow_solid_span(lexer *p, int dir, int a, int b)
{
    const int m = increment::marge;

    if(p->geo_curv==1)
    {
    const int q = (a-p->imin)*p->jmax + (b-p->jmin), s = dir==1 ? p->jmax : 1;
    const double dx = p->XC2D[q+s]-p->XC2D[q-s], dy = p->YC2D[q+s]-p->YC2D[q-s];
    return sqrt(dx*dx+dy*dy);
    }

    return dir==1 ? p->DXP[a+m]+p->DXP[a+m-1] : p->DYP[b+m]+p->DYP[b+m-1];
}

// the normal of the wall in column (a,b), towards the water, along the two grid lines
inline void nhflow_solid_normal(lexer *p, slice &S, int a, int b, double &n1, double &n2)
{
    n1 = (S(a+1,b)-S(a-1,b))/nhflow_solid_span(p,1,a,b);
    n2 = (S(a,b+1)-S(a,b-1))/nhflow_solid_span(p,2,a,b);
    const double nn = sqrt(n1*n1+n2*n2);
    n1 = nn>1.0e-10 ? n1/nn : 0.0;
    n2 = nn>1.0e-10 ? n2/nn : 0.0;
}

// Dry columns have no layers to measure the distance in (nhflow_geometry::ray_cast: no solid there). They take it from Sd
// (nhflow_geometry::column_distance), so that a pier on dry ground is the same pier when the water arrives.
inline bool nhflow_solid_columns(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &S, const std::vector<double> &Sd)
{
    const int marge = increment::marge;
    int i,j,k;
    int part=0;

    SLICELOOP4
    {
        if(p->wet[IJ]==0 && !Sd.empty())
        {
        S(i,j) = Sd[IJ];
        continue;
        }

    double s=0.0, mn=1.0e20, mx=-1.0e20;

        for(k=0;k<p->knoz;++k)
        {
        const double f = d->SOLID[IJK];
        s += p->DZN[KP]*f;
        mn = MIN(mn,f);
        mx = MAX(mx,f);
        }

    const double dx = nhflow_solid_width(p,i,j);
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
    const double dx = nhflow_solid_width(p,a,b);
    const double c = (1.0/8.0 + 1.0/12.0)*((S(a+1,b)-2.0*S(a,b)+S(a-1,b)) + (S(a,b+1)-2.0*S(a,b)+S(a,b-1)));
    return S(a,b) - MAX(MIN(c,0.1*dx),-0.1*dx);
}

// A column with its centre in the solid that has no solid column behind it: the solid is about one and a half cells thick or
// less there (a slab, a thin pier, the nose of a pier). The corners of the columns, a mean of four distances, do not see such
// a wall: of a wall one cell thick half the width was open, and in 6 of 7 positions on the grid water went through it. And
// where two cut columns stand back to back, the explicit scheme took the difference of their levels for a slope of the water:
// one ran dry and was filled up again in every step (basins with 0.6 and 0.4 m of water, wall one cell thick, 5 s: 5.1 m3
// became of 4.0 m3). These columns are solid as with whole cells
inline bool nhflow_solid_thin(lexer *p, slice &S, int a, int b)
{
    const double dx = nhflow_solid_width(p,a,b);

    if(S(a,b)>1.0e-6*dx)
    return false;

    double nx,ny;
    nhflow_solid_normal(p,S,a,b,nx,ny);

    // the distance one cell farther into the solid
    const int ia = nx>0.0 ? a-1 : a+1, jb = ny>0.0 ? b-1 : b+1;
    const double u = fabs(nx), v = fabs(ny);

    return (1.0-u)*(1.0-v)*S(a,b) + u*(1.0-v)*S(ia,b) + (1.0-u)*v*S(a,jb) + u*v*S(ia,jb) > -0.5*dx;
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
