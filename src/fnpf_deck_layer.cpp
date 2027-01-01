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

#include"fnpf_deck_layer.h"
#include<algorithm>
#include<cmath>

namespace
{
    const double hdry = 1.0e-6;     // below this depth (in cells) a cell is dry
    const double cfl  = 0.4;
    const double gmin = 0.05*9.81;  // a deck that falls away faster than the water: the least gravity in the wave speed
    
    // HLL flux normal to a face; u normal, v along the face
    void hll(double hl, double ul, double vl, double hr, double ur, double vr, double g, double *f)
    {
        f[0] = f[1] = f[2] = 0.0;
        if(hl<=0.0 && hr<=0.0)
        return;
        
        const double cl = std::sqrt(g*std::max(hl,0.0)), cr = std::sqrt(g*std::max(hr,0.0));
        double sl, sr;
        
        if(hl<=0.0)
        {
        sl = ur - 2.0*cr;
        sr = ur + cr;
        }
        else if(hr<=0.0)
        {
        sl = ul - cl;
        sr = ul + 2.0*cl;
        }
        else
        {
        const double us = 0.5*(ul+ur) + cl - cr, cs = std::max(0.5*(cl+cr) + 0.25*(ul-ur),0.0);
        sl = std::min(ul-cl,us-cs);
        sr = std::max(ur+cr,us+cs);
        }
        
        const double fl[2] = {hl*ul, hl*ul*ul + 0.5*g*hl*hl};
        const double fr[2] = {hr*ur, hr*ur*ur + 0.5*g*hr*hr};
        
        if(sl>=0.0)
        {
        f[0] = fl[0];
        f[1] = fl[1];
        }
        else if(sr<=0.0)
        {
        f[0] = fr[0];
        f[1] = fr[1];
        }
        else
        {
        f[0] = (sr*fl[0] - sl*fr[0] + sl*sr*(hr-hl))/(sr-sl);
        f[1] = (sr*fl[1] - sl*fr[1] + sl*sr*(hr*ur-hl*ul))/(sr-sl);
        }
        
        f[2] = f[0]*(f[0]>0.0 ? vl : vr);
    }
}

void fnpf_deck_layer::set(int nx_, int ny_, double x0_, double y0_, double dx_, double dy_, const std::vector<signed char> &deck_, const std::vector<double> &zb_)
{
    nx = nx_; ny = ny_; x0 = x0_; y0 = y0_; dx = dx_; dy = dy_;
    deck = deck_; zb = zb_;
    edge.clear();
    
    int count = 0;
    for(int j=0; j<ny; ++j)
    for(int i=0; i<nx; ++i)
    {
        const int q = j*nx+i;
        if(!deck[q])
        continue;
        
        ++count;
        if(i==0    || !deck[q-1])  edge.push_back({q,0});
        if(i==nx-1 || !deck[q+1])  edge.push_back({q,1});
        // one row of cells: 2D, no water across
        if(ny>1 && (j==0    || !deck[q-nx]))  edge.push_back({q,2});
        if(ny>1 && (j==ny-1 || !deck[q+nx]))  edge.push_back({q,3});
    }
    
    n = count>0 ? nx*ny : 0;
    
    // a state of the same size stays (checkpoint)
    if((int)h.size()!=n || (int)hu.size()!=n || (int)hv.size()!=n)
    {
    h.assign(n,0.0);
    hu.assign(n,0.0);
    hv.assign(n,0.0);
    }
}

void fnpf_deck_layer::cell_point(int q, double *x) const
{
    x[0] = x0 + (double(q%nx)+0.5)*dx;
    x[1] = y0 + (double(q/nx)+0.5)*dy;
    x[2] = zb[q];
}

void fnpf_deck_layer::rim_point(int e, double *x) const
{
    cell_point(edge[e].q,x);
    const int d = edge[e].d;
    x[d/2] += (d%2==0 ? -0.5 : 0.5)*(d/2==0 ? dx : dy);
}

bool fnpf_deck_layer::dry() const
{
    for(double a : h)
    if(a>0.0)
    return false;
    
    return true;
}

double fnpf_deck_layer::volume() const
{
    double v=0.0;
    for(double a : h)
    v += a;
    
    return v*dx*dy;
}

void fnpf_deck_layer::step(double dt, const std::vector<state> &out, const std::vector<double> &g)
{
    rin.assign(edge.size(),0.0);
    
    if(n==0)
    return;
    
    double t = 0.0;
    for(int m=0; m<100000 && t<dt*(1.0-1.0e-12); ++m)
    t += substep(dt-t,out,g);
}

double fnpf_deck_layer::substep(double tleft, const std::vector<state> &out, const std::vector<double> &g)
{
    const double hmin = hdry*std::min(dx,ny>1 ? dy : dx);
    auto vel = [&](int q, double &u, double &v)
    {
        u = h[q]>hmin ? hu[q]/h[q] : 0.0;
        v = h[q]>hmin ? hv[q]/h[q] : 0.0;
    };
    auto grav = [&](double a) {return std::max(a,gmin);};
    
    // the time step
    double s = 0.0;
    for(int q=0; q<n; ++q)
    if(deck[q] && h[q]>hmin)
    {
        double u,v;
        vel(q,u,v);
        const double c = std::sqrt(grav(g[3*q+2])*h[q]);
        s = std::max(s,(std::fabs(u)+c)/dx + (ny>1 ? (std::fabs(v)+c)/dy : 0.0));
    }
    
    for(size_t e=0; e<edge.size(); ++e)
    if(!out[e].wall && out[e].h>0.0)
    {
        const int q = edge[e].q;
        const double c = std::sqrt(grav(g[3*q+2])*out[e].h);
        s = std::max(s,(std::fabs(out[e].u)+c)/dx + (ny>1 ? (std::fabs(out[e].v)+c)/dy : 0.0));
    }
    
    if(s<=0.0)
    return tleft;
    
    const double dt = std::min(tleft,cfl/s);
    
    fh.assign(n,0.0);
    fu.assign(n,0.0);
    fv.assign(n,0.0);
    
    // the faces between two deck cells
    for(int d=0; d<(ny>1 ? 2 : 1); ++d)
    {
        const int st = d==0 ? 1 : nx;
        const double len = d==0 ? dx : dy;
        std::vector<double> &fn = d==0 ? fu : fv, &ft = d==0 ? fv : fu;
        
        for(int j=0; j<(d==0 ? ny : ny-1); ++j)
        for(int i=0; i<(d==0 ? nx-1 : nx); ++i)
        {
            const int a = j*nx+i, b = a+st;
            if(!deck[a] || !deck[b] || (h[a]<=hmin && h[b]<=hmin))
            continue;
            
            const double gn = grav(0.5*(g[3*a+2]+g[3*b+2]));
            const double step = zb[b] - zb[a] - 0.5*(g[3*a+d]+g[3*b+d])*len/gn;   // the rise of the level deck
            const double z = std::max(0.0,step);
            const double hl = std::max(0.0,h[a]-z), hr = std::max(0.0,h[b]+step-z);
            double ua,va,ub,vb,f[3];
            vel(a,ua,va);
            vel(b,ub,vb);
            if(d==1)
            {
            std::swap(ua,va);
            std::swap(ub,vb);
            }
            
            hll(hl,ua,va,hr,ub,vb,gn,f);
            
            fh[a] -= f[0]/len;
            fh[b] += f[0]/len;
            fn[a] -= (f[1] + 0.5*gn*(h[a]*h[a]-hl*hl))/len;
            fn[b] += (f[1] + 0.5*gn*(h[b]*h[b]-hr*hr))/len;
            ft[a] -= f[2]/len;
            ft[b] += f[2]/len;
        }
    }
    
    // the rim
    double q_in = 0.0;
    for(size_t e=0; e<edge.size(); ++e)
    {
        const int q = edge[e].q, d = edge[e].d/2;
        const double sg = edge[e].d%2==0 ? -1.0 : 1.0, len = d==0 ? dx : dy;
        if(h[q]<=hmin && (out[e].wall || out[e].h<=0.0))
        continue;
        
        const double gn = grav(g[3*q+2]);
        double u,v,f[3];
        vel(q,u,v);
        if(d==1)
        std::swap(u,v);
        
        // half a cell to the edge
        const double step = -0.5*sg*g[3*q+d]*len/gn, z = std::max(0.0,step);
        const double hl = std::max(0.0,h[q]-z);
        
        if(out[e].wall)
        hll(hl,sg*u,v,hl,-sg*u,v,gn,f);
        
        else
        {
            const double uo = d==0 ? out[e].u : out[e].v, vo = d==0 ? out[e].v : out[e].u;
            hll(hl,sg*u,v,out[e].h,sg*uo,vo,gn,f);
        }
        
        std::vector<double> &fn = d==0 ? fu : fv, &ft = d==0 ? fv : fu;
        fh[q] -= f[0]/len;
        fn[q] -= sg*(f[1] + 0.5*gn*(h[q]*h[q]-hl*hl))/len;
        ft[q] -= f[2]/len;
        q_in -= f[0]*(d==0 ? dy : dx);
        rin[e] -= dt*f[0]*(d==0 ? dy : dx);
    }
    
    double lost = 0.0;
    for(int q=0; q<n; ++q)
    if(deck[q])
    {
        h[q]  += dt*fh[q];
        hu[q] += dt*fu[q];
        hv[q] += dt*fv[q];
        
        if(h[q]<=hmin)
        {
        lost += h[q];
        h[q] = hu[q] = hv[q] = 0.0;
        }
    }
    
    in += dt*q_in - lost*dx*dy;
    
    return dt;
}
