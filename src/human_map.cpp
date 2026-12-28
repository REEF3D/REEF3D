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

#include"human_map.h"
#include<cmath>
#include<algorithm>

double human_map::ground(double x, double y) const
{
    const double fx = (x-x0)/dx-0.5, fy = (y-y0)/dy-0.5;
    int i0 = int(std::floor(fx)), j0 = int(std::floor(fy));
    const double a = fx-i0, b = fy-j0;
    const double zc = zg[at(x,y)];

    double s = 0.0, w = 0.0;
    for(int m=0; m<2; ++m)
    for(int n=0; n<2; ++n)
    {
        const int i = std::max(0,std::min(nx-1,i0+m)), j = std::max(0,std::min(ny-1,j0+n));
        double z = zg[id(i,j)];
        if(std::fabs(z-zc)>hstep) z = zc;
        const double q = (m==0 ? 1.0-a : a)*(n==0 ? 1.0-b : b);
        s += q*z; w += q;
    }
    return w>0.0 ? s/w : zc;
}

void human_map::contact(const human_body::vec &x, human_body::ground &g) const
{
    typedef human_body::vec vec;
    const double e = 0.25*std::min(dx,slab ? dx : dy);
    const double z = ground(x(0),x(1));

    g.p = vec(x(0),x(1),z);
    const double sx = std::max(-1.0,std::min(1.0,(ground(x(0)+e,x(1))-ground(x(0)-e,x(1)))/(2.0*e)));
    const double sy = slab ? 0.0 : std::max(-1.0,std::min(1.0,(ground(x(0),x(1)+e)-ground(x(0),x(1)-e))/(2.0*e)));
    g.n = vec(-sx,-sy,1.0).normalized();
    g.dw = 1.0e20;
    g.nw = vec::UnitX();
    g.pw = x;
    g.car = -1;
    g.roof = false;

    // walls: a cell next to the point whose top is higher than the point and than a step
    const int i = ci(x(0)), j = cj(x(1));
    auto wall = [&](double d, const vec &n) {if(d<g.dw) {g.dw = d; g.nw = n; g.pw = x;}};
    const double top = zg[id(i,j)];
    double low = top;
    for(int m=-1; m<=1; ++m)
    for(int n=-1; n<=1; ++n)
    low = std::min(low,zg[id(std::max(0,std::min(nx-1,i+m)),std::max(0,std::min(ny-1,j+n)))]);

    const double xl = x0+i*dx, yl = y0+j*dy;
    const double dl[4] = {x(0)-xl,xl+dx-x(0),x(1)-yl,yl+dy-x(1)};
    const int di[4] = {-1,1,0,0}, dj[4] = {0,0,-1,1};

    bool in = top>low+hstep && x(2)<top-hstep;
    // below the edge of a wall, but nearer to its side than to its top
    if(!in && top>low+hstep && x(2)<top-0.03)
    for(int k=0; k<(slab ? 2 : 4); ++k)
    {
        const int ii = i+di[k], jj = j+dj[k];
        if(ii>=0 && ii<nx && jj>=0 && jj<ny && zg[id(ii,jj)]<top-hstep && dl[k]<top-x(2)) in = true;
    }

    if(in)
    {
        // in the wall: out by the nearest side with lower ground; the ground is that one
        double best = 1.0e20; int kb = -1;
        for(int k=0; k<(slab ? 2 : 4); ++k)
        for(int r=1; r<=3; ++r)
        {
            const int ii = i+r*di[k], jj = j+r*dj[k];
            if(ii<0 || ii>=nx || jj<0 || jj>=ny) break;
            if(zg[id(ii,jj)]<x(2)-0.0 || zg[id(ii,jj)]<top-hstep)
            {
                const double d = dl[k] + (r-1)*(k<2 ? dx : dy);
                if(d<best) {best = d; kb = k; g.p(2) = zg[id(ii,jj)]; g.n = vec::UnitZ();}
                break;
            }
        }
        if(kb>=0) wall(-best,vec(di[kb],dj[kb],0.0));
    }
    else
    for(int k=0; k<(slab ? 2 : 4); ++k)
    {
        const int ii = i+di[k], jj = j+dj[k];
        if(ii<0 || ii>=nx || jj<0 || jj>=ny) continue;
        const double t = zg[id(ii,jj)];
        if(t>top+hstep && t>x(2)) wall(dl[k],vec(-di[k],-dj[k],0.0));
    }

    // the closed borders of the domain
    if(!open[0]) wall(x(0)-x0,vec(1.0,0.0,0.0));
    if(!open[1]) wall(x0+nx*dx-x(0),vec(-1.0,0.0,0.0));
    if(!slab)
    {
        if(!open[2]) wall(x(1)-y0,vec(0.0,1.0,0.0));
        if(!open[3]) wall(y0+ny*dy-x(1),vec(0.0,-1.0,0.0));
    }
}
