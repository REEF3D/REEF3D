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

#include"surfer_wave.h"
#include<cmath>
#include<algorithm>

void surfer_wave::size(int nxi, int nyi, double x0i, double y0i, double dxi, double dyi)
{
    nx = nxi; ny = nyi; x0 = x0i; y0 = y0i; dx = dxi; dy = dyi;
    const size_t n = size_t(nx)*size_t(ny);
    for(int q=0; q<3; ++q)
    {
        F[q].eta.assign(n,0.0f); F[q].u.assign(n,0.0f); F[q].v.assign(n,0.0f); F[q].w.assign(n,0.0f); F[q].brk.assign(n,0.0f);
        F[q].t = -1.0e20;
        C[q].assign(n,0.0f);
    }
    zb.assign(n,-10.0f);
    age.assign(n,0.0f); agen.assign(n,0.0f);
    nf = 0;
}

surfer_wave::frame& surfer_wave::next()
{
    return F[order[0]];
}

void surfer_wave::push(double t)
{
    const int o = order[0];
    order[0] = order[1]; order[1] = order[2]; order[2] = o;
    F[o].t = t;
    // local coefficients of a cubic B-spline that reproduces cubics: c = f - (1/6) d2 f, in x and then in y
    const std::vector<float> &e = F[o].eta;
    std::vector<float> &c = C[o];
    std::vector<float> h(e.size());
    for(int j=0; j<ny; ++j)
    for(int i=0; i<nx; ++i)
    {
        const int a = std::max(i-1,0), b = std::min(i+1,nx-1);
        h[id(i,j)] = e[id(i,j)] - (e[id(a,j)]-2.0f*e[id(i,j)]+e[id(b,j)])/6.0f;
    }
    if(ny<3) {c = h; ++nf; whitewater(); return;}
    for(int j=0; j<ny; ++j)
    {
        const int a = std::max(j-1,0), b = std::min(j+1,ny-1);
        for(int i=0; i<nx; ++i)
        c[id(i,j)] = h[id(i,j)] - (h[id(i,a)]-2.0f*h[id(i,j)]+h[id(i,b)])/6.0f;
    }
    ++nf;
    whitewater();
}

// The white water: it starts where the rising face is steeper than 45 deg, or than 30 deg where the breaking model of the
// solver works already (that one starts at the crest, before the water falls: for a surfer the face in front of a plunging
// breaker is still open), or where that has worked on this front for 0.7 s, as in a spilling breaker that never gets steep. It goes on with the front, along the way of the wave, as long as the front rises faster
// than 0.15 sqrt(g h) (Kennedy et al. 2000, the end of breaking).
void surfer_wave::whitewater()
{
    frame &B = F[order[2]];
    if(nf<2) {std::fill(B.brk.begin(),B.brk.end(),0.0f); return;}
    const frame &A = F[order[1]];
    const double dt = B.t-A.t;
    if(!(dt>0.0)) return;
    std::vector<float> n(B.brk.size(),0.0f);
    std::fill(agen.begin(),agen.end(),0.0f);
    for(int j=0; j<ny; ++j)
    for(int i=1; i<nx-1; ++i)
    {
        const int k = id(i,j);
        const double h = B.eta[k]-zb[k], et = (B.eta[k]-A.eta[k])/dt;
        if(h<0.05 || et<0.15*std::sqrt(grav*h)) continue;
        const int ja = std::max(j-1,0), jb = std::min(j+1,ny-1);
        const double gx = 0.5*(B.eta[k+1]-B.eta[k-1])/dx, gy = jb>ja ? (B.eta[id(i,jb)]-B.eta[id(i,ja)])/((jb-ja)*dy) : 0.0;
        const double s = std::sqrt(gx*gx+gy*gy);
        // the front that was there a step ago
        const double c = std::min(et/std::max(s,0.05),1.5*std::sqrt(grav*h)), m = std::max(s,1.0e-6);
        const double x = x0+(i+0.5)*dx+c*dt*gx/m, y = y0+(j+0.5)*dy+c*dt*gy/m;
        const bool flag = B.brk[k]>0.5f;
        if(flag) agen[k] = float(bil(age,x,y)+dt);
        if(s>steep || (flag && (s>steepflag || agen[k]>tspill))) {n[k] = 1.0f; continue;}
        if(bil(A.brk,x,y)>0.4) n[k] = 1.0f;
    }
    B.brk.swap(n);
    age.swap(agen);
}

namespace
{
    inline void weights(double r, double *w, double *d, double *dd)
    {
        const double s = 1.0-r;
        w[0] = s*s*s/6.0;
        w[1] = (4.0-6.0*r*r+3.0*r*r*r)/6.0;
        w[2] = (4.0-6.0*s*s+3.0*s*s*s)/6.0;
        w[3] = r*r*r/6.0;
        d[0] = -0.5*s*s;
        d[1] = 0.5*(3.0*r*r-4.0*r);
        d[2] = -0.5*(3.0*s*s-4.0*s);
        d[3] = 0.5*r*r;
        dd[0] = s; dd[1] = 3.0*r-2.0; dd[2] = 3.0*s-2.0; dd[3] = r;
    }
}

surfer_wave::point surfer_wave::still(double x, double y) const
{
    point p;
    const double a = (x-x0)/dx-0.5, b = (y-y0)/dy-0.5;
    if(a<1.0 || a>nx-3.0 || (ny>1 && (b<-0.5 || b>ny-0.5))) return p;
    p.in = true;
    const int i = int(std::floor(a)), j = ny>1 ? int(std::floor(b)) : 0;
    double wx[4],dxw[4],ddx[4],wy[4],dyw[4],ddy[4];
    weights(a-i,wx,dxw,ddx);
    weights(ny>1 ? b-j : 0.0,wy,dyw,ddy);
    const std::vector<float> &c = C[order[2]];
    for(int m=0; m<4; ++m)
    {
        int jj = ny>1 ? j-1+m : 0;
        jj = jj<0 ? -1-jj : (jj>=ny ? 2*ny-1-jj : jj);      // walls and symmetry lines: mirrored
        const float *q = &c[id(i-1,jj)];
        const double s = wx[0]*q[0]+wx[1]*q[1]+wx[2]*q[2]+wx[3]*q[3];
        const double sd = dxw[0]*q[0]+dxw[1]*q[1]+dxw[2]*q[2]+dxw[3]*q[3];
        const double sdd = ddx[0]*q[0]+ddx[1]*q[1]+ddx[2]*q[2]+ddx[3]*q[3];
        p.z += wy[m]*s; p.zx += wy[m]*sd; p.zxx += wy[m]*sdd;
        p.zy += dyw[m]*s; p.zxy += dyw[m]*sd; p.zyy += ddy[m]*s;
    }
    p.zx /= dx; p.zxx /= dx*dx; p.zy /= dy; p.zyy /= dy*dy; p.zxy /= dx*dy;
    p.u = bil(F[order[2]].u,x,y); p.v = bil(F[order[2]].v,x,y);
    p.brk = bil(F[order[2]].brk,x,y);
    return p;
}

surfer_wave::point surfer_wave::at(double x, double y, double t) const
{
    point p;
    const double a = (x-x0)/dx-0.5, b = (y-y0)/dy-0.5;
    if(a<1.0 || a>nx-3.0 || (ny>1 && (b<-0.5 || b>ny-0.5))) return p;
    p.in = true;
    const int i = int(std::floor(a)), j = ny>1 ? int(std::floor(b)) : 0;
    double wx[4],dxw[4],ddx[4],wy[4],dyw[4],ddy[4];
    weights(a-i,wx,dxw,ddx);
    weights(ny>1 ? b-j : 0.0,wy,dyw,ddy);

    // Lagrange in time through the three frames (two at the start)
    const double t0 = F[order[0]].t, t1 = F[order[1]].t, t2 = F[order[2]].t;
    double L[3],D[3],E[3];
    if(nf>=3)
    {
        const double a0 = (t0-t1)*(t0-t2), a1 = (t1-t0)*(t1-t2), a2 = (t2-t0)*(t2-t1);
        L[0] = (t-t1)*(t-t2)/a0; L[1] = (t-t0)*(t-t2)/a1; L[2] = (t-t0)*(t-t1)/a2;
        D[0] = (2.0*t-t1-t2)/a0; D[1] = (2.0*t-t0-t2)/a1; D[2] = (2.0*t-t0-t1)/a2;
        E[0] = 2.0/a0; E[1] = 2.0/a1; E[2] = 2.0/a2;
    }
    else
    {
        const double h = t2-t1;
        L[0] = 0.0; L[1] = (t2-t)/h; L[2] = (t-t1)/h;
        D[0] = 0.0; D[1] = -1.0/h; D[2] = 1.0/h;
        E[0] = E[1] = E[2] = 0.0;
    }

    for(int q=(nf>=3 ? 0 : 1); q<3; ++q)
    {
        const std::vector<float> &c = C[order[q]];
        double z = 0.0, zx = 0.0, zxx = 0.0, zy = 0.0, zxy = 0.0, zyy = 0.0;
        for(int m=0; m<4; ++m)
        {
            int jj = ny>1 ? j-1+m : 0;
            jj = jj<0 ? -1-jj : (jj>=ny ? 2*ny-1-jj : jj);
            const float *r = &c[id(i-1,jj)];
            const double s = wx[0]*r[0]+wx[1]*r[1]+wx[2]*r[2]+wx[3]*r[3];
            const double sd = dxw[0]*r[0]+dxw[1]*r[1]+dxw[2]*r[2]+dxw[3]*r[3];
            const double sdd = ddx[0]*r[0]+ddx[1]*r[1]+ddx[2]*r[2]+ddx[3]*r[3];
            z += wy[m]*s; zx += wy[m]*sd; zxx += wy[m]*sdd;
            zy += dyw[m]*s; zxy += dyw[m]*sd; zyy += ddy[m]*s;
        }
        p.z += L[q]*z; p.zx += L[q]*zx; p.zy += L[q]*zy; p.zxx += L[q]*zxx; p.zxy += L[q]*zxy; p.zyy += L[q]*zyy;
        p.zt += D[q]*z; p.zxt += D[q]*zx; p.zyt += D[q]*zy; p.ztt += E[q]*z;
    }
    p.zx /= dx; p.zxt /= dx; p.zxx /= dx*dx; p.zy /= dy; p.zyt /= dy; p.zyy /= dy*dy; p.zxy /= dx*dy;

    const double f = std::max(0.0,std::min(1.0,(t-t1)/(t2-t1)));
    const frame &A = F[order[1]], &B = F[order[2]];
    p.u = (1.0-f)*bil(A.u,x,y)+f*bil(B.u,x,y);
    p.v = (1.0-f)*bil(A.v,x,y)+f*bil(B.v,x,y);
    p.brk = (1.0-f)*bil(A.brk,x,y)+f*bil(B.brk,x,y);
    return p;
}

double surfer_wave::bil(const std::vector<float> &a, double x, double y) const
{
    const double p = std::max(0.0,std::min(nx-1.001,(x-x0)/dx-0.5));
    const double q = ny>1 ? std::max(0.0,std::min(ny-1.001,(y-y0)/dy-0.5)) : 0.0;
    const int i = int(p), j = int(q);
    const double f = p-i, g = q-j;
    const int j1 = ny>1 ? j+1 : 0;
    return (1.0-g)*((1.0-f)*a[id(i,j)]+f*a[id(i+1,j)]) + g*((1.0-f)*a[id(i,j1)]+f*a[id(i+1,j1)]);
}

double surfer_wave::level(double x, double y) const {return bil(F[order[2]].eta,x,y);}
double surfer_wave::broken(double x, double y) const {return bil(F[order[2]].brk,x,y);}
double surfer_wave::depth(double x, double y) const {return -bil(zb,x,y);}

// the wave around a place: least squares of eta_t + c . grad eta = 0 in the range gives the velocity of the form; along a
// long crest grad eta has one direction, and c is taken along it
surfer_wave::view surfer_wave::look(double x, double y, double range, double ahead) const
{
    view V;
    if(nf<2) return V;
    const frame &A = F[order[1]], &B = F[order[2]];
    const double dt = B.t-A.t;
    if(!(dt>0.0)) return V;
    const int i0 = std::max(1,int((x-range-x0)/dx)), i1 = std::min(nx-2,int((x+range-x0)/dx));
    const int j0 = ny>1 ? std::max(1,int((y-range-y0)/dy)) : 0, j1 = ny>1 ? std::min(ny-2,int((y+range-y0)/dy)) : 0;
    double sxx = 0.0, sxy = 0.0, syy = 0.0, sxt = 0.0, syt = 0.0;
    for(int j=j0; j<=j1; ++j)
    for(int i=i0; i<=i1; ++i)
    {
        const double rx = x0+(i+0.5)*dx-x, ry = ny>1 ? y0+(j+0.5)*dy-y : 0.0;
        const double r2 = (rx*rx+ry*ry)/(range*range);
        if(r2>1.0) continue;
        const int n = id(i,j);
        const double w = (1.0-r2)*(1.0-0.8*B.brk[n]);
        // slope and rate at the middle of the interval
        const double gx = 0.25*((A.eta[n+1]-A.eta[n-1])+(B.eta[n+1]-B.eta[n-1]))/dx;
        const double gy = ny>1 ? 0.25*((A.eta[n+nx]-A.eta[n-nx])+(B.eta[n+nx]-B.eta[n-nx]))/dy : 0.0;
        const double et = (B.eta[n]-A.eta[n])/dt;
        sxx += w*gx*gx; sxy += w*gx*gy; syy += w*gy*gy; sxt += w*gx*et; syt += w*gy*et;
    }
    if(sxx+syy<1.0e-9) return V;
    // the direction of the slope (the eigenvector of the larger eigenvalue)
    const double th = 0.5*std::atan2(2.0*sxy,sxx-syy);
    double ex = std::cos(th), ey = std::sin(th);
    const double l1 = sxx*ex*ex+2.0*sxy*ex*ey+syy*ey*ey;
    double c = -(sxt*ex+syt*ey)/l1;
    if(c<0.0) {c = -c; ex = -ex; ey = -ey;}
    if(!(c>0.2)) return V;
    V.c = c; V.nx = ex; V.ny = ey;

    // the crest and the trough: along n through the place, the steepest falling slope within the range
    const double h = 0.5*std::min(dx,ny>1 ? dy : dx);
    const int m = int(range/h);
    std::vector<double> z(2*m+1);
    double best = 0.0;
    int kb = 0;
    for(int k=-m; k<=m; ++k) z[k+m] = level(x+k*h*ex,y+k*h*ey);
    const int ke = std::min(m-2,int(ahead*m));
    for(int k=-m+2; k<=ke; ++k)
    {
        const double s = -(z[k+m+2]-z[k+m-2])/(4.0*h)*(1.0-0.3*std::fabs(double(k))/m);
        if(s>best) {best = s; kb = k;}
    }
    if(best<=0.0) return V;
    V.slope = best;
    int k = kb;
    while(k>-m && z[k-1+m]>=z[k+m]-1.0e-5) --k;
    V.sc = k*h; V.zc = z[k+m];
    k = kb;
    while(k<m && z[k+1+m]<=z[k+m]+1.0e-5) ++k;
    V.st = k*h; V.zt = z[k+m];
    V.ok = true;
    return V;
}
