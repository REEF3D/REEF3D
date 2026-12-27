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

#ifndef CFD_AMR_CARRIED_H_
#define CFD_AMR_CARRIED_H_

#include<algorithm>
#include<cmath>
#include<vector>
#include"lexer.h"
#include"fdm.h"
#include"field.h"
#include"increment.h"
#include"heaviside.h"
#include"interface_width.h"
#include"cell_index.h"

// CFD mesh refinement, the hydrostatic columns of the patch edges (cfd_amr::pr_hydro,
// cfd_amr::restrict_press_hydro): the share of the weight of the fluid that the pressure carries,
// between two cells of a column of a patch.
//
// The two levels smear the free surface over different widths, and the columns take what their
// weights differ by out of the pressure.  That is in the pressure as far as the pressure carries the
// fluid: all of it at rest, none of it in free fall.  Water that falls through a patch (a plunging jet,
// the run-down of a wave, a splash) left a pressure on the edge faces below it that was never there:
// under a falling block of 0.1 m pairs of air jets of 11 m/s (one grid: 5 m/s), at twice the steps.
//
// dp: the pressure difference over a window of the column, dh: the weight of the fluid in it.  All of the
// difference of the two columns down to 3/4 of the weight (water at rest and waves: to the last digit as
// without this), none from 1/2 down: a few Pa that are not in the pressure are 100 m/s2 on a face in the air,
// so what is left of a column that is hardly carried does more harm than good.  The window stays on one side
// of the plane on top of a patch: across it the two levels weigh the smeared surface differently at rest as
// well (30 Pa with 239 Pa of mixture in the window)
inline double cfd_amr_carried_share(double dp, double dh)
{
    if(!(dh>1.0e-9))
    return 1.0;

    return std::min(1.0,std::max(0.0,4.0*dp/dh-2.0));
}

// a cell whose pressure does not tell: in a solid, the bed or a body of the direct forcing (its cells hold no
// gravity), in a porous structure (the drag carries as well)
inline bool cfd_amr_carried_out(lexer *q, fdm *a, int i, int j, int k)
{
    const int marge = increment::marge;
    const double h = 0.5*q->DZN[k+marge];
    return (q->solidread>0 && a->solid(i,j,k)<=h) || (q->topoforcing>0 && a->topo(i,j,k)<=h)
        || (q->X10>0 && a->fb(i,j,k)<=h) || a->porosity(i,j,k)<1.0-1.0e-10;
}

// P: the pressure, H: the discrete hydrostatic pressure of the grid, from the top down, out: the cells above;
// the share around the entry m of the column, mw entries to each side
inline double cfd_amr_carried(const std::vector<double> &P, const std::vector<double> &H, const std::vector<char> &out, int m, int mw)
{
    const int n = int(P.size());
    if(out[m])
    return 1.0;
    int a = m, b = m;
    while(a>0 && a>m-mw && !out[a-1])
    --a;
    while(b<n-1 && b<m+mw && !out[b+1])
    ++b;
    if(a==b)
    return 1.0;

    return cfd_amr_carried_share(P[b]-P[a],H[b]-H[a]);
}

// the half width of the window, in interface bands of the coarser grid
constexpr double cfd_amr_carried_band = 1.2;

// the same on one side of the plane on top of a patch, from the level set and the pressure of one grid: from its
// cell k at the plane upwards (dir 1: the coarser grid) or downwards (dir -1: the patch).  What the two grids
// differ by at the plane is in the pressure as far as the fluid on both sides is carried: the smaller of the two
inline double cfd_amr_carried_at(lexer *q, fdm *f, field &phi, field &press, int i, int j, int k, int dir, double g)
{
    const int marge = increment::marge;
    const int m = q->margin;
    const int mw = std::max(2,int(std::ceil(cfd_amr_carried_band*interface_band(q)/q->DZN[k+marge])));

    // (the widths read one cell around)
    if(i<-m+1 || i>q->knox+m-2 || (q->j_dir==1 && (j<-m+1 || j>q->knoy+m-2)))
    return 1.0;
    if(cfd_amr_carried_out(q,f,i,j,k))
    return 1.0;

    double dh = 0.0;
    int a = k;
    while(abs(a-k)<mw && a+dir>=-m+1 && a+dir<=q->knoz+m-2 && q->flag4[cell_index(q,i,j,a+dir)]>0 && !cfd_amr_carried_out(q,f,i,j,a+dir))
    {
        const int n = std::min(a,a+dir);
        const double H = heaviside_face(q,phi,0.5*(phi(i,j,n)+phi(i,j,n+1)),i,j,n,0,0,1);
        dh += g*(q->W1*H + q->W3*(1.0-H))*q->DZP[n+marge];
        a += dir;
    }

    return cfd_amr_carried_share(double(dir)*(press(i,j,k)-press(i,j,a)),dh);
}

#endif
