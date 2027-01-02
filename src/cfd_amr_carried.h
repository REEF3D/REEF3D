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
// The share is taken over windows of a column (cfd_amr::pr_carried): dp the pressure difference over the
// window, dh the weight of the fluid in it.  All of the difference of the two columns down to 3/4 of the weight
// (water at rest and waves: to the last digit as without this), none from 1/2 down: a few Pa that are not in
// the pressure are 100 m/s2 on a face in the air, so what is left of a column that is hardly carried does
// more harm than good
inline double cfd_amr_carried_share(double dp, double dh)
{
    return std::min(1.0,std::max(0.0,4.0*dp/dh-2.0));
}

// the half width of the window, in interface bands of the coarser grid
constexpr double cfd_amr_carried_band = 1.2;

// the least part of a window that has to be water
constexpr double cfd_amr_carried_water = 0.1;

// a cell whose pressure does not tell: in a solid, the bed or a body of the direct forcing (its cells hold no
// gravity), in a porous structure (the drag carries as well)
inline bool cfd_amr_carried_out(lexer *q, fdm *a, int i, int j, int k)
{
    const double h = 0.5*q->DZN[k+increment::marge];
    return (q->solidread>0 && a->solid(i,j,k)<=h) || (q->topoforcing>0 && a->topo(i,j,k)<=h)
        || (q->X10>0 && a->fb(i,j,k)<=h) || a->porosity(i,j,k)<1.0-1.0e-10;
}

// next to a solid, the bed or a body (within two cells h of the coarser grid, as G 9 in cfd_amr::pr_weights): all of the
// difference.  A thin layer of water in a gap or a corner tears off or stays there by the last Pa.  Water hanging
// under a closed deck, the patch edge 15 mm behind a beam: with the shares it stayed in the corner of the beam and
// the deck in every second run, and the air came in under the beam at 20 to 32 m/s; without them it leaves, 10 m/s
// (Regression: cfd_2d_deck_hanging_water_amr)
inline bool cfd_amr_carried_wall(lexer *q, fdm *a, int i, int j, int k, double h)
{
    return (q->solidread>0 && a->solid(i,j,k)<2.0*h) || (q->topoforcing>0 && a->topo(i,j,k)<2.0*h)
        || (q->X10>0 && a->fb(i,j,k)<2.0*h);
}

// The shares of a patch, on the cells of the coarser level under and around it (global indices).  A window
// with next to no water in it does not tell: the coarser level smears the water over twice the width, so
// there are cells where it has water and the patch has air alone, and in the air the ram pressure of a
// falling block passes for its weight (47 Pa too much per row beside a block of 0.1 m, two levels: 9 m/s below
// it, one grid 3 m/s).  Such a cell has the smallest share of the cells within the interface band that do tell
class cfd_amr_carried_field
{
public:
    // cells lo to hi, reach r in cells
    void set(const int *l, const int *h, int r, bool d3)
    {
        for(int d=0; d<3; ++d)
        {
            lo[d] = l[d];
            n[d] = h[d]-l[d]+1;
            reach[d] = r;
        }
        if(!d3)
        reach[1] = 0;
        any = false;
        own.assign(size_t(n[0])*n[1]*n[2],2.0f);
    }

    void put(int I, int J, int K, double s)
    {
        if(!in(I,J,K))
        return;
        float &v = own[ix(I,J,K)];
        v = std::min(v,float(s));
        any = any || s<1.0;
    }

    double at(int I, int J, int K) const
    {
        if(!any || !in(I,J,K))
        return 1.0;
        float &v = own[ix(I,J,K)];
        if(v<=1.0f)
        return v;
        // (3 and more: looked up before)
        if(v>=3.0f)
        return v-3.0f;
        float s = 1.0f;
        for(int i=std::max(I-reach[0],lo[0]); i<=std::min(I+reach[0],lo[0]+n[0]-1); ++i)
        for(int j=std::max(J-reach[1],lo[1]); j<=std::min(J+reach[1],lo[1]+n[1]-1); ++j)
        for(int k=std::max(K-reach[2],lo[2]); k<=std::min(K+reach[2],lo[2]+n[2]-1); ++k)
        s = std::min(s,own[ix(i,j,k)]);
        v = 3.0f+s;
        return s;
    }

    bool any = false;       // a share below 1 anywhere

private:
    bool in(int I, int J, int K) const
    {return I>=lo[0] && I<lo[0]+n[0] && J>=lo[1] && J<lo[1]+n[1] && K>=lo[2] && K<lo[2]+n[2];}
    size_t ix(int I, int J, int K) const {return (size_t(I-lo[0])*n[1]+(J-lo[1]))*n[2]+(K-lo[2]);}

    int lo[3] = {0,0,0}, n[3] = {0,0,0}, reach[3] = {0,0,0};
    mutable std::vector<float> own;
};

#endif
