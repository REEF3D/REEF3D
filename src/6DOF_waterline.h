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

#ifndef SIXDOF_WATERLINE_H_
#define SIXDOF_WATERLINE_H_

#include"6DOF_probe.h"
#include"interface_width.h"
#include"fdm.h"
#include<cmath>
#include<algorithm>

// The pressure of the water at the hull near the waterline, two phases (the loads on the triangles, X 60 1 with X 34 3).
//
// The density is smeared over F 45 cells to each side of the free surface.  In still water the smeared density weighs as much
// as the sharp one well below the surface, but around the surface the pressure is higher, by up to 0.15 rho g times the half
// width.  The hull then floats in its displacement averaged over the height of the interface: the waterplane of a sphere comes
// out smaller by (s/r)^2, s^2 = 0.131 (F 45 dx)^2, and with it the stiffness in heave (2 % at 12 cells per diameter, 6 % at 6),
// and the draft at rest is off where the sides are not vertical.
//
// sixdof_press_excess: by how much the pressure of the smeared density at the point is above that of a sharp surface.  The
// hydrostatic pressure of the smeared density is taken off in the cells, where it was solved, and that of the sharp one put
// back at the point: in between, the interpolation does not see the bend of the pressure

// int from -inf to x of heaviside(.,e) - step
inline double sixdof_smear_excess(double x, double e)
{
    x = -std::fabs(x);
    
    if(x<=-e)
    return 0.0;
    
    return 0.5*(x+e) + 0.25*(x*x-e*e)/e - 0.5*e/(PI*PI)*(1.0 + std::cos(PI*x/e));
}

inline double sixdof_press_excess(lexer *p0, lexer *q, fdm *a, double x, double y, double z)
{
    const int m = increment::marge;
    const double xs[3] = {x,y,z};
    const double *C[3] = {q->XP,q->YP,q->ZP};
    const int n[3] = {q->knox,q->knoy,q->knoz};
    int c[3];
    sixdof_probe_cells(p0,q,x,y,z,c);
    
    // the width of the interface and the gradient of the level set in the nearest cell of the grid
    double w[3] = {1.0,1.0,1.0};
    int s[3] = {0,0,0};
    
    for(int d=0; d<3; ++d)
    if(d!=1 || q->j_dir==1)
    {
        w[d] = (C[d][c[d]+1+m]-xs[d])/(C[d][c[d]+1+m]-C[d][c[d]+m]);
        s[d] = MAX(0,MIN(n[d]-1,c[d] + (w[d]<0.5 ? 1 : 0)));
    }
    
    double f[8], fm = 1.0e20, fp = 0.0, sgn = 0.0;
    
    for(int e=0; e<8; ++e)
    {
        const int i1 = e&1, j1 = (e>>1)&1, k1 = (e>>2)&1;
        
        if(j1==1 && q->j_dir==0)
        continue;
        
        f[e] = a->phi(c[0]+i1,c[1]+j1,c[2]+k1);
        fm = MIN(fm,std::fabs(f[e]));
        fp += (i1 ? 1.0-w[0] : w[0])*(j1 ? 1.0-w[1] : w[1])*(k1 ? 1.0-w[2] : w[2])*f[e];
        sgn += f[e]>0.0 ? 1.0 : -1.0;
    }
    
    const bool same = std::fabs(sgn) > (q->j_dir==0 ? 3.5 : 7.5);
    
    if(same && fm>=interface_band_widest(q,s[0],s[1],s[2]))
    return 0.0;
    
    const double e0 = interface_width(q,a->phi,s[0],s[1],s[2]);
    
    // the pressure rises with the depth below the surface by rho g.grad(phi)/|grad(phi)|^2 (none at a vertical front)
    const int i = s[0], j = s[1], k = s[2];
    const double px = (a->phi(i+1,j,k)-a->phi(i-1,j,k))/(C[0][i+1+m]-C[0][i-1+m]);
    const double py = q->j_dir==1 ? (a->phi(i,j+1,k)-a->phi(i,j-1,k))/(C[1][j+1+m]-C[1][j-1+m]) : 0.0;
    const double pz = (a->phi(i,j,k+1)-a->phi(i,j,k-1))/(C[2][k+1+m]-C[2][k-1+m]);
    const double gn = MAX(0.0,a->gi*px + a->gj*py + a->gk*pz)/MAX(0.5,px*px + py*py + pz*pz);
    
    double v = -MAX(fp,0.0);
    
    for(int e=0; e<8; ++e)
    {
        const int i1 = e&1, j1 = (e>>1)&1, k1 = (e>>2)&1;
        
        if(j1==1 && q->j_dir==0)
        continue;
        
        v += (i1 ? 1.0-w[0] : w[0])*(j1 ? 1.0-w[1] : w[1])*(k1 ? 1.0-w[2] : w[2])*(MAX(f[e],0.0) + sixdof_smear_excess(f[e],e0));
    }
    
    return (q->W1-q->W3)*gn*v;
}

// the sharp density, mean over the way from a point with the level set f0 to one with f1
inline double sixdof_density_way(lexer *p, double f0, double f1)
{
    double s = 1.0;
    
    if(f0<=0.0 && f1<=0.0)
    s = 0.0;
    
    else
    if(f0*f1<0.0)
    s = MAX(f0,f1)/std::fabs(f0-f1);
    
    return p->W3 + (p->W1-p->W3)*s;
}

#endif
