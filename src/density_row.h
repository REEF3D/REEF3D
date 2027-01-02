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

#ifndef DENSITY_ROW_H_
#define DENSITY_ROW_H_

#include"interface_width.h"
#include"lexer.h"
#include"field.h"
#include<cmath>
#include<vector>
#include<algorithm>

// The density of two phases, W1 H + W3 (1-H), for a row of cells, faces or edges along z: H = heaviside_face(x, ..) of
// interface_width.h, to the last bit.  Away from the interface H is 0 or 1 and the whole row is made at once; the few values
// within the widest band (band) take the width of the interface and the smoothed step one by one (near(k): that width)
template<class N>
inline void density_row(const int n, const double *__restrict const x, const double *__restrict const band,
                        const double r1, const double r3, double *__restrict const ro, const N &near)
{
    int any = 0;

    #pragma omp simd reduction(+:any)
    for(int k=0; k<n; ++k)
    {
        ro[k] = x[k]>0.0 ? r1 : r3;
        any += std::fabs(x[k])>band[k] ? 0 : 1;
    }

    if(any>0)
    for(int k=0; k<n; ++k)
    if(!(std::fabs(x[k])>band[k]))
    {
        const double H = heaviside(x[k],near(k));
        ro[k] = r1*H + r3*(1.0-H);
    }
}

// the widest band of the faces (i+aa, j+bb, k+cc) of a row of n cells from i,j,k on (heaviside_face)
inline void density_band(lexer *p, const int i, const int j, const int k, const int n, const int aa, const int bb, const int cc, double *__restrict const band)
{
    const int marge = increment::marge;

    if(p->psi_rho>0.0)
    {
        const double h = p->psi_rho/p->F45;
        for(int q=0; q<n; ++q)
        band[q] = p->F45*h*(1.0+1.0e-9);
        return;
    }

    double hx = std::max(p->DXN[IP],p->DXN[IP+aa]);
    if(p->j_dir==1)
    hx = std::max(hx,std::max(p->DYN[JP],p->DYN[JP+bb]));

    const double *const dz = p->DZN+KP;
    for(int q=0; q<n; ++q)
    band[q] = p->F45*std::max(hx,std::max(dz[q],dz[q+cc]))*(1.0+1.0e-9);
}

// The width of the interface (interface_width) of the cells of one level set, each worked out when it is first asked for:
// the faces and edges around a cell near the interface ask for it up to twenty times
class interface_width_store
{
public:
    void reset(lexer *p, field &f)
    {
        w.assign(size_t(p->imax)*p->jmax*p->kmax,-1.0);
        ptr = f.V;
    }

    bool holds(lexer *p, const field &f) const {return ptr==f.V && w.size()==size_t(p->imax)*p->jmax*p->kmax;}
    void drop() {ptr = nullptr;}

    inline double at(lexer *p, field &f, int i, int j, int k)
    {
        double &v = w[size_t((i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin)];
        if(v<0.0)
        v = interface_width(p,f,i,j,k);
        return v;
    }

private:
    std::vector<double> w;
    const double *ptr = nullptr;
};

#endif
