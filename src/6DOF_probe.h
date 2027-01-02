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

#ifndef SIXDOF_PROBE_H_
#define SIXDOF_PROBE_H_

#include"lexer.h"
#include"field.h"
#include"increment.h"
#include<cmath>

// The value of a cell field at a probe point off the hull (the loads on the triangles, X 60 1, and the added mass X 14 11):
// linear in the cells, as interpolation::ccipol4a, also where the point lies in the cells around the grid.
//
// ccipol4a ends at the grid: below its lowest cell centre it carries the two cells above on (posf_k keeps the index at 0; at
// the other sides at the first cell outside).  At the bed and at the walls that is right.  At the edge to the neighbour rank
// or to the next patch of the mesh refinement the fluid goes on, and the cells around the grid hold it.  With the hull just
// above such an edge the two cells above are cells inside the hull, whose pressure the closed projection (X 49) does not
// solve: the pressure under the keel came from there.  The added mass of a box in heave doubled as its bottom passed the
// edge between two patches, and the loads on a ship in a lock grew from step to step to several kN from the moment its keel
// had risen to that height (validation CFD Direct Forcing/18)
//
// sixdof_probe_cells: the lower of the two cells around the point in each direction; true where they are not those of ccipol4a
inline bool sixdof_probe_cells(lexer *p0, lexer *q, double x, double y, double z, int *c)
{
    const int m = increment::marge;
    const double xs[3] = {x,y,z};
    const double *C[3] = {q->XP,q->YP,q->ZP};
    const int n[3] = {q->knox,q->knoy,q->knoz};
    
    // the cells c, c+1 around the point and the weight of c; out: the point is outside of the cell centres at a side where the
    // fluid goes on, the edge to a neighbour rank or a side of a patch that is not the boundary of the domain
    c[0] = q->posf_i(x);
    c[1] = q->posf_j(y);
    c[2] = q->posf_k(z);
    bool out = false;
    
    for(int d=0; d<3; ++d)
    {
        if(d==1 && q->j_dir==0)
        continue;
        
        const bool lo = xs[d]<C[d][m], hi = xs[d]>=C[d][n[d]-1+m];
        bool open = false;
        
        if(q==p0 && lo)
        open = (d==0 ? q->nb1 : (d==1 ? q->nb3 : q->nb5))>=0;
        
        if(q==p0 && hi)
        open = (d==0 ? q->nb4 : (d==1 ? q->nb2 : q->nb6))>=0;
        
        if(q!=p0 && (lo || hi))
        {
            const double *N = d==0 ? q->XN : (d==1 ? q->YN : q->ZN);
            const double g0 = d==0 ? p0->global_xmin : (d==1 ? p0->global_ymin : p0->global_zmin);
            const double g1 = d==0 ? p0->global_xmax : (d==1 ? p0->global_ymax : p0->global_zmax);
            const double eps = 1.0e-6*(N[m+1]-N[m]);
            
            open = lo ? N[m]>g0+eps : N[n[d]+m]<g1-eps;
        }
        
        if(!open)
        continue;
        
        int s = -m;
        
        while(s<n[d]+m-2 && xs[d]>=C[d][s+1+m])
        ++s;
        
        out = out || s!=c[d];
        c[d] = s;
    }
    
    return out;
}

inline double sixdof_probe(lexer *p0, lexer *q, field &f, double x, double y, double z)
{
    const int m = increment::marge;
    const double xs[3] = {x,y,z};
    const double *C[3] = {q->XP,q->YP,q->ZP};
    int c[3];
    const bool out = sixdof_probe_cells(p0,q,x,y,z,c);
    
    if(!out)
    return q->ccipol4a(f,x,y,z);
    
    double w[3] = {1.0,1.0,1.0};
    
    for(int d=0; d<3; ++d)
    if(d!=1 || q->j_dir==1)
    w[d] = (C[d][c[d]+1+m]-xs[d])/(C[d][c[d]+1+m]-C[d][c[d]+m]);
    
    double v = 0.0;
    
    for(int e=0; e<8; ++e)
    {
        const int a = e&1, b = (e>>1)&1, h = (e>>2)&1;
        
        if(b==1 && q->j_dir==0)
        continue;
        
        v += (a ? 1.0-w[0] : w[0])*(b ? 1.0-w[1] : w[1])*(h ? 1.0-w[2] : w[2])*f(c[0]+a,c[1]+b,c[2]+h);
    }
    
    return v;
}

#endif
