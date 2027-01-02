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

#ifndef REEFAMR_RIM_H_
#define REEFAMR_RIM_H_

// Output of the native grid of a multi-block grid (G 50 1): the cells beyond the outer line of its ring.
//
// The ring of the native grid lies in the neighbour blocks and holds their values, filled at the end of the step. The
// ghost cells beyond it are those of a wall, set before that fill: the normal velocity mirrored, the other fields those
// of the ring before the fill. The nodes on the outer line of the ring are means over both, so the surface had a wrong
// level and wrong velocities there, a line in the neighbour block; the same above and below the ring in a volume.
//
// While an object of this class exists the fields given to it have
//  - beyond the outer line the value the ring has there on a straight line through its last two cells (limited; next to
//    dry cells the value of the last one),
//  - above the surface, below the bed and at walls next to the ring what the boundary condition gives for the cell of the
//    ring as it is now: the same value or the mirrored one, as at the native cells next to the ring.
// The destructor puts the values back, so the next step is the same with and without an output.

#include"amr_grid_lookup.h"
#include"lexer.h"
#include"slice.h"
#include<algorithm>
#include<utility>
#include<vector>

class reefamr_rim
{
public:
    reefamr_rim(lexer *pp, const amr_rim &r) : p(pp), s(pp->j_dir==1 ? r.sides : 0), R(r) {}
    reefamr_rim(const reefamr_rim&) = delete;
    reefamr_rim& operator=(const reefamr_rim&) = delete;

    ~reefamr_rim()
    {
        for(size_t n=sd.size(); n>0; --n)
        *sd[n-1].first = sd[n-1].second;

        for(size_t n=si.size(); n>0; --n)
        *si[n-1].first = si[n-1].second;
    }

    bool on() const {return (s & 15)!=0;}

    // cells of a layer grid (IJK), the nodes of the layers (FIJK), a slice, flags of the columns (IJ)
    void cells(double *f) {if(on() && f!=nullptr) column(f,p->kmax,-1,p->knoz,true,sd);}
    void nodes(double *f) {if(on() && f!=nullptr) column(f,p->kmaxF,0,p->knoz,false,sd);}
    void plane(slice &f) {if(on()) column(f.V,1,0,0,false,sd);}
    void plane(int *f) {if(on() && f!=nullptr) column(f,1,0,0,false,si);}

    // face discharges or velocities of the x faces (x true: f(i,j) at i+1/2) or the y faces: the outer line of the ring is
    // a line of faces there, which takes the value of the line before
    void faces(slice &f, bool x)
    {
        plane(f);

        const int n = x ? p->knox : p->knoy, m = x ? p->knoy : p->knox;

        if(on() && ((s>>(x ? 1 : 3)) & 1) && n>1)
        for(int a=-1; a<=m; ++a)
        if(x)
        set(f(n-1,a),f(n-2,a),sd);
        else
        set(f(a,n-1),f(a,n-2),sd);
    }

private:
    enum {LINES=3};

    template<class T> void set(T &a, T v, std::vector<std::pair<T*,T> > &save)
    {
        if(a==v)
        return;

        save.push_back(std::make_pair(&a,a));
        a = v;
    }

    // a boundary value g of the cell c as the one g0 of the cell c0 was made: the same, mirrored, or another condition
    template<class T> void as(T &g, T c, T g0, T c0, std::vector<std::pair<T*,T> > &save)
    {
        if(g0==c0)
        set(g,c,save);

        else if(g0==-c0)
        set(g,T(-c),save);
    }

    // the three lines next to the outer line are wet at place a along side q
    bool wet(bool x, int q, int a) const
    {
        for(int r=0; r<LINES; ++r)
        {
            const int l = (q%2==0) ? r : (x ? p->knox : p->knoy)-1-r;
            const int i = x ? l : a, j = x ? a : l;

            if(p->wet[(i-p->imin)*p->jmax + (j-p->jmin)]!=1)
            return false;
        }

        return true;
    }

    // the value beyond a, b, c (from the outer line inwards): on the line through a and b, its slope at most twice the one
    // before and none at an extremum; the node between, the mean with a, keeps the sign of a field without a change of sign
    static double beyond(double a, double b, double c)
    {
        const double s = a-b, t = b-c;

        if(s*t<=0.0)
        return a;

        const double g = a + (s>0.0 ? std::min(s,2.0*t) : std::max(s,2.0*t));

        if((a>=0.0 && b>=0.0 && c>=0.0 && g<-a) || (a<=0.0 && b<=0.0 && c<=0.0 && g>-a))
        return -a;

        return g;
    }

    static int beyond(int a, int, int) {return a;}

    // nk values per column, k0 .. k1 of them; ends: with those below and above the layers, k0 and k1
    template<class T> void column(T *f, int nk, int k0, int k1, bool ends, std::vector<std::pair<T*,T> > &save)
    {
        const int nx=p->knox, ny=p->knoy;

        auto at = [&](int i, int j, int k) -> T&
        {return f[((long(i)-p->imin)*p->jmax + (j-p->jmin))*nk + (nk>1 ? k-p->kmin : 0)];};

        for(int q=0; q<4; ++q)
        if((s>>q) & 1)
        {
            const bool x = q<2;
            const int n = x ? nx : ny, m = x ? ny : nx;

            // cell a along the side, line r from the outer line inwards (-1: beyond it)
            auto c = [&](int a, int r, int k) -> T&
            {
                const int l = (q%2==0) ? r : n-1-r;
                return x ? at(l,a,k) : at(a,l,k);
            };

            // the ring at this side, lines 0 to rw-1, and the native cells next to it: line rw, places a0 to a1
            const int rw = std::min(R.width[q],n-1);
            const int a0 = std::min(x ? (s&4 ? R.width[2] : 0) : (s&1 ? R.width[0] : 0), m-1);
            const int a1 = std::max(m-1 - (x ? (s&8 ? R.width[3] : 0) : (s&2 ? R.width[1] : 0)), a0);

            if(ends)
            for(int a=-1; a<=m; ++a)
            {
            const int b = std::max(a0,std::min(a,a1));

                for(int r=0; r<rw; ++r)
                {
                as(c(a,r,k0),c(a,r,k0+1),c(b,rw,k0),c(b,rw,k0+1),save);
                as(c(a,r,k1),c(a,r,k1-1),c(b,rw,k1),c(b,rw,k1-1),save);
                }
            }

            // the walls at the two ends of the side
            const int e = x ? 2 : 0;
            for(int w=0; w<2; ++w)
            if((s>>(4+e+w)) & 1)
            for(int r=0; r<rw; ++r)
            for(int k=k0; k<=k1; ++k)
            {
            const int b = w==0 ? 0 : m-1, g = w==0 ? -1 : m;
            as(c(g,r,k),c(b,r,k),c(g,rw,k),c(b,rw,k),save);
            }

            for(int a=-1; a<=m; ++a)
            {
            const bool w = rw>=LINES && wet(x,q,a);

                for(int k=k0; k<=k1; ++k)
                set(c(a,-1,k),w ? beyond(c(a,0,k),c(a,1,k),c(a,2,k)) : c(a,0,k),save);
            }
        }
    }

    lexer *p;
    const int s;
    const amr_rim R;
    std::vector<std::pair<double*,double> > sd;
    std::vector<std::pair<int*,int> > si;
};

#endif
