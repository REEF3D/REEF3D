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


#include"car_skin.h"
#include<cmath>
#include<algorithm>

namespace
{
    const double pi = 3.14159265358979;
    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}
    inline double smooth(double x) {x = clamp(x,0.0,1.0); return x*x*(3.0-2.0*x);}
}

car_skin::car_skin(const car_body &c)
{
    shell(c);
    wheels(c);
    inner(c);
    for(auto &t : tri) std::swap(t[1],t[2]);
}

void car_skin::patch(const std::vector<vec> &q, int nu, int nv, int part, int wheel, bool flip)
{
    const int b = int(pt.size());
    for(const vec &x : q) pt.push_back({x,part,wheel,-1});
    for(int i=0; i+1<nu; ++i)
    for(int j=0; j+1<nv; ++j)
    {
        const int a0 = b+i*nv+j, a1 = a0+1, a2 = a0+nv, a3 = a2+1;
        if(flip) {tri.push_back({a0,a1,a2}); tri.push_back({a1,a3,a2});}
        else {tri.push_back({a0,a2,a1}); tri.push_back({a1,a2,a3});}
    }
}

void car_skin::shell(const car_body &c)
{
    const double hl = 0.5*c.L, hw = 0.5*c.B, ra = c.rw*1.17;
    const double xf = c.front, xq = c.front-c.base;

    // stations: evenly, and at the places where the outline or a window changes
    std::vector<double> X;
    for(int i=0; i<=72; ++i) X.push_back(-hl+c.L*i/72.0);
    const double wl = c.waist, xm = 0.5*(c.xs+c.xr)-0.02*c.L, pil = 0.045;
    for(double x : {c.xh,c.xs,c.xr,c.xb,c.door0,c.door1,c.door2,xf-ra,xf+ra,xq-ra,xq+ra,xm-pil,xm+pil}) for(double e : {-0.004,0.004}) X.push_back(clamp(x+e,-hl,hl));
    for(double a=-75.0; a<76.0; a+=15.0) for(double x0 : {xf,xq}) X.push_back(x0+ra*std::sin(a*pi/180.0));
    std::sort(X.begin(),X.end());
    X.erase(std::unique(X.begin(),X.end(),[](double a, double b) {return b-a<0.003;}),X.end());

    // the round corners of the bumpers in plan, the lower line, the top
    auto half = [&](double x) {const double d = (std::fabs(x)-(hl-0.42))/0.42; return hw*(d<=0.0 ? 1.0 : 1.0-0.20*d*d-0.10*d*d*d*d);};
    auto low = [&](double x)
    {
        const double e = c.gc+0.10*smooth((std::fabs(x)-(hl-0.35))/0.35);
        for(double x0 : {xf,xq})
        if(std::fabs(x-x0)<ra) return std::max(e,c.rw+std::sqrt(ra*ra-(x-x0)*(x-x0)));
        return e;
    };
    auto roof = [&](double x) {double z = c.top(x); if(x<c.xr && x>c.xb && c.type!=car_body::VAN) z += 0.03*std::sin(pi*(x-c.xb)/(c.xr-c.xb)); if(x<c.xs+0.5 && x>c.xr) z += 0.015*std::sin(pi*(x-c.xr)/(c.xs-c.xr+0.5)); const double d = clamp((std::fabs(x)-(hl-0.14))/0.14,0.0,1.0); return z-0.10*d*d*(c.type==car_body::VAN && x<0.0 ? 0.6 : 1.0);};

    // the points of a half section, from the sill to the middle of the top
    const int ns = 13, nw = 9, nt = 7, nv = ns+nw+nt;
    const int nu = int(X.size());
    std::vector<vec> S(size_t(nu)*nv);
    for(int i=0; i<nu; ++i)
    {
        const double x = X[i], w = half(x), z0 = low(x), zt = roof(x);
        const double zw = std::min(wl,zt-0.05);             // the shoulder
        const double gh = zt-zw;                            // the greenhouse above it
        const double wt = w-0.02-0.30*std::min(gh,0.75)*(c.type==car_body::VAN ? 0.45 : 1.0);
        for(int k=0; k<ns; ++k)
        {
            const double s = double(k)/(ns-1), z = z0+s*(zw-z0);
            const double q = (z-c.gc)/std::max(zw-c.gc,0.05);
            S[i*nv+k] = vec(x,w*(0.955+0.045*std::sin(pi*clamp(0.15+0.85*q,0.0,1.0)*0.8)),z);
        }
        const double y1 = S[i*nv+ns-1](1), zr = zt-std::min(0.05,0.4*gh);
        for(int k=0; k<nw; ++k)
        {
            const double s = double(k+1)/nw;
            S[i*nv+ns+k] = vec(x,y1+(wt-y1)*(0.12*smooth(s*8.0)+0.88*s),zw+s*(zr-zw));
        }
        for(int k=0; k<nt; ++k)
        {
            const double a = double(k+1)/nt, y = wt*(1.0-a);
            S[i*nv+ns+nw+k] = vec(x,y,zr+(zt-zr)*std::pow(1.0-std::pow(1.0-a,3.0),0.7)+0.02*(a-1.0)*0.0);
        }
    }

    // what a face is: by its middle
    auto part = [&](const vec &x, int k)
    {
        const double zt = roof(x(0)), g = zt-wl;
        const bool screen = (x(0)<c.xh-0.05 && x(0)>c.xs+0.03) || (c.type!=car_body::VAN && x(0)<c.xr-0.05 && x(0)>c.xb+0.05);
        if(k>=ns+nw-1 && screen && zt>wl+0.06) return int(GLASS);
        const double zs = (x(2)-wl)/std::max(g,0.01);
        if(k>=ns && k<ns+nw-1 && zs>0.10 && zs<0.86 && g>0.16)
        {
            // the side windows, with a post in the middle and at the ends
            // (the rows of the faces follow the line of the roof and of the screens)
            const double x0 = c.type==car_body::VAN ? c.xs-0.75 : (c.type==car_body::SEDAN ? c.xb+0.30 : c.xr+0.12);
            if(x(0)<c.xh && x(0)>x0 && std::fabs(x(0)-xm)>pil) return int(GLASS);
        }
        const double z = x(2);
        if(k<ns && x(0)>hl-0.30 && z>0.58*c.hood && z<0.80*c.hood) return int(LAMP);
        if(k<ns && x(0)<-hl+0.16 && z>0.68*wl && z<0.93*wl) return int(TAIL);
        if(z<c.gc+0.12) return int(TRIM);
        return int(PAINT);
    };

    for(int side=0; side<2; ++side)
    {
        const double sg = side==0 ? 1.0 : -1.0;
        for(int i=0; i+1<nu; ++i)
        {
            int k = 0;
            while(k<nv-1)
            {
                auto mid = [&](int q) {return vec(0.25*(S[i*nv+q]+S[i*nv+q+1]+S[(i+1)*nv+q]+S[(i+1)*nv+q+1]));};
                const int a = part(mid(k),k);
                int e = k+1;
                while(e<nv-1 && e!=ns+nw-1 && part(mid(e),e)==a) ++e;
                std::vector<vec> q;
                for(int r=0; r<2; ++r) for(int o=k; o<=e; ++o) {vec x = S[(i+r)*nv+o]; x(1) *= sg; q.push_back(x);}
                const size_t p0 = pt.size();
                patch(q,2,e-k+1,a,-1,side==1);
                // the doors: between their edges, up to the edge of the roof
                const double xm2 = 0.5*(X[i]+X[i+1]);
                const int row = xm2<c.door0 && xm2>c.door1 ? 0 : (xm2<c.door1 && xm2>c.door2 ? 1 : -1);
                if(row>=0 && e<=ns+nw-1) for(size_t n=p0; n<pt.size(); ++n) pt[n].door = 2*row+(side==0 ? 1 : 0);
                k = e;
            }
        }
        // the ends
        for(int end : {0,nu-1})
        {
            const int nr = 9;
            std::vector<vec> E(size_t(nr)*nv);
            for(int r=0; r<nr; ++r)
            for(int k=0; k<nv; ++k)
            {
                vec x = S[end*nv+k];
                const double s = 1.0-double(r)/(nr-1);
                x(1) *= sg*s; x(0) += (end==0 ? -1.0 : 1.0)*0.05*(1.0-s*s);
                E[r*nv+k] = x;
            }
            const double top = end==0 ? wl : c.hood;
            auto what = [&](int r, int k)
            {
                const vec x = 0.25*(E[r*nv+k]+E[r*nv+k+1]+E[(r+1)*nv+k]+E[(r+1)*nv+k+1]);
                const double y = std::fabs(x(1)), z = x(2)/top;
                if(y>0.50*hw && z>(end==0 ? 0.68 : 0.58) && z<(end==0 ? 0.93 : 0.80)) return int(end==0 ? TAIL : LAMP);
                if(z<0.36 || (end!=0 && y<0.44*hw && z<0.72)) return int(TRIM);
                return int(PAINT);
            };
            for(int r=0; r+1<nr; ++r)
            for(int k=0; k<nv-1;)
            {
                const int a = what(r,k);
                int e = k+1;
                while(e<nv-1 && what(r,e)==a) ++e;
                std::vector<vec> q;
                for(int o=0; o<2; ++o) for(int p=k; p<=e; ++p) q.push_back(E[(r+o)*nv+p]);
                patch(q,2,e-k+1,a,-1,(side==0)==(end==0));
                k = e;
            }
        }
    }

    // the floor, and the houses of the wheels
    std::vector<vec> q;
    for(int i=0; i<nu; ++i) for(int s=-1; s<=1; s+=2) q.push_back(vec(X[i],s*S[i*nv](1)*0.99,S[i*nv](2)+0.0));
    patch(q,nu,2,UNDER,-1,true);
}

void car_skin::wheels(const car_body &c)
{
    const int na = 28;
    for(int k=0; k<4; ++k)
    {
        const double sg = k%2==0 ? -1.0 : 1.0, r = c.rw, w = 0.5*c.tw;
        // about the axle: the tyre (from inside to outside), the rim with five spokes
        const double R[7][2] = {{0.62*r,-w},{0.95*r,-w},{r,-0.75*w},{r,0.75*w},{0.95*r,w},{0.68*r,0.98*w},{0.66*r,0.80*w}};
        std::vector<vec> q;
        for(int a=0; a<=na; ++a)
        for(int n=0; n<7; ++n)
        {
            const double f = 2.0*pi*a/na;
            q.push_back(vec(R[n][0]*std::cos(f),sg*R[n][1],R[n][0]*std::sin(f)));
        }
        patch(q,na+1,7,TYRE,k,sg<0.0);
        q.clear();
        const double Q[4][2] = {{0.66*r,0.80*w},{0.56*r,0.88*w},{0.20*r,0.80*w},{0.0,0.84*w}};
        const int ns = 40;
        for(int a=0; a<=ns; ++a)
        for(int n=0; n<4; ++n)
        {
            const double f = 2.0*pi*a/ns, dish = (n==1 || n==2) && (a%8)>=4 ? -0.35*w : 0.0;
            q.push_back(vec(Q[n][0]*std::cos(f),sg*(Q[n][1]+dish),Q[n][0]*std::sin(f)));
        }
        patch(q,ns+1,4,RIM,k,sg<0.0);
    }
}

void car_skin::inner(const car_body &c)
{
    // seats: a cushion and a back each; the board under the windscreen
    auto box = [&](const vec &m, const vec &h, double pitch)
    {
        const double cs = std::cos(pitch), sn = std::sin(pitch);
        for(int d=0; d<3; ++d)
        for(int s=-1; s<=1; s+=2)
        {
            const int a = (d+1)%3, b = (d+2)%3;
            std::vector<vec> q;
            for(int i=-1; i<=1; i+=2) for(int j=-1; j<=1; j+=2)
            {
                vec x = vec::Zero(); x(d) = s*h(d); x(a) = i*h(a); x(b) = j*h(b);
                q.push_back(m+vec(cs*x(0)+sn*x(2),x(1),-sn*x(0)+cs*x(2)));
            }
            patch(q,2,2,SEAT,-1,s>0);
        }
    };
    for(int k=0; k<(c.type==car_body::VAN ? 2 : 4); ++k)
    {
        const vec p = c.sit(k);
        box(vec(p(0)+0.16,p(1),p(2)-0.17),vec(0.26,0.22,0.06),-0.12);
        box(vec(p(0)-0.27,p(1),p(2)+0.20),vec(0.06,0.21,0.34),-0.35);
        box(vec(p(0)-0.44,p(1),p(2)+0.64),vec(0.04,0.11,0.08),-0.25);
    }
    const double xb = 0.6*c.xs+0.4*c.xh;
    box(vec(xb,0.0,c.waist-0.13),vec(0.16,0.44*c.B,0.09),0.0);
}

void car_skin::pose(const car_body &c, float *x, float *u) const
{
    for(size_t n=0; n<pt.size(); ++n)
    {
        vec l = pt[n].x;
        const int k = pt[n].wheel;
        if(k>=0)
        {
            const double a = c.roll[k], s = k<2 ? c.steer : 0.0;
            l = vec(std::cos(a)*l(0)+std::sin(a)*l(2),l(1),-std::sin(a)*l(0)+std::cos(a)*l(2));
            l = vec(std::cos(s)*l(0)-std::sin(s)*l(1),std::sin(s)*l(0)+std::cos(s)*l(1),l(2));
            l += c.wheel(k)+vec(0.0,0.0,c.rw);
        }
        const int d = pt[n].door;
        if(d>=0)
        {
            const double sg = d%2==0 ? -1.0 : 1.0;
            if(pt[n].part==GLASS && c.window[d]>0.0) l(2) += c.window[d]*(std::min(l(2),c.waist+0.01)-l(2));
            if(c.door[d]>0.0)
            {
                const double a = -sg*c.door[d], x0 = d<2 ? c.door0 : c.door1, y0 = sg*0.5*c.B;
                const double dx = l(0)-x0, dy = l(1)-y0;
                l(0) = x0+std::cos(a)*dx-std::sin(a)*dy; l(1) = y0+std::sin(a)*dx+std::cos(a)*dy;
            }
        }
        const vec w = c.world(l), v = c.vel(w);
        for(int d=0; d<3; ++d) {x[3*n+d] = float(w(d)); u[3*n+d] = float(v(d));}
    }
}
