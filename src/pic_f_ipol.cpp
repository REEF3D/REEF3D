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

#include"pic_f.h"
#include"lexer.h"
#include"field.h"
#include"cell_index.h"
#include<algorithm>

// Trilinear interpolation for the particles on the non-uniform staggered grid, valid in the
// ghost cells of the subdomain too: the stages of the Runge-Kutta step and the particles
// close to a subdomain boundary sample the neighbour's values there, as a rank holding the
// whole domain would. (lexer::posc_i and the ccipol functions are meant for positions inside
// the subdomain: beyond it they clamp to the outermost cell.)
// Positions of the values: u(i,j,k) at (XN[i+1], YP[j], ZP[k]), v at (XP[i], YN[j+1], ZP[k]),
// w at (XP[i], YP[j], ZN[k+1]), cell values (type 4) at (XP[i], YP[j], ZP[k]); the fields have
// the ghost cells of the grid margin (fmarg = lexer::margin, 3), i from -fmarg to knox+fmarg-1;
// the coordinate arrays are offset by increment::marge (5).

namespace
{
// the last of the n ascending values A that is <= x, within 0 ... n-2: from the place it has with equal
// spacing, a few steps from there, else by bisection
inline int find(const double *A, int n, double x)
{
    const double s = (x-A[0])/(A[n-1]-A[0])*double(n-1);
    int q = s>0.0 ? (s<double(n-2) ? int(s) : n-2) : 0;

    for(int m=0; m<4; ++m)
    {
        if(q<n-2 && A[q+1]<=x)
        ++q;
        else
        if(q>0 && A[q]>x)
        --q;
        else
        return q;
    }

    q = int(std::upper_bound(A,A+n,x) - A) - 1;

    return std::max(0,std::min(q,n-2));
}

// the interval of x among the coordinates c(i) = A[i+base], i = lo ... hi: c(i) <= x < c(i+1),
// clamped to the ends; t the weight of c(i+1), within [0,1] (no extrapolation)
void bracket(const double *A, int base, int lo, int hi, double x, int &i, double &t)
{
    const int q = lo + find(A+lo+base, hi-lo+1, x);

    const double c0 = A[q+base];
    const double c1 = A[q+1+base];

    i = q;
    t = std::max(0.0, std::min(1.0, (x-c0)/(c1-c0)));
}
}

// the cell (with the margin) that holds x along an axis with the nodes N, n cells
int pic_f::cell(const double *N, int n, double x) const
{
    const int q = find(N,n+2*marge+1,x) - marge;

    return std::max(-fmarg, std::min(q, n+fmarg-1));
}

// the first corner of the interpolation and the weights of the ones next to it
void pic_f::corner(lexer *p, int type, double xp, double yp, double zp, int &i0, int &j0, int &k0, double &tx, double &ty, double &tz) const
{
    j0 = 0;
    ty = 0.0;

    // x: faces for u, centres else
    if(type==1)
    bracket(p->XN, 1+marge, -fmarg, p->knox+fmarg-2, xp, i0, tx);
    else
    bracket(p->XP, marge, -fmarg, p->knox+fmarg-1, xp, i0, tx);

    if(p->j_dir==1)
    {
    if(type==2)
    bracket(p->YN, 1+marge, -fmarg, p->knoy+fmarg-2, yp, j0, ty);
    else
    bracket(p->YP, marge, -fmarg, p->knoy+fmarg-1, yp, j0, ty);
    }

    if(type==3)
    bracket(p->ZN, 1+marge, -fmarg, p->knoz+fmarg-2, zp, k0, tz);
    else
    bracket(p->ZP, marge, -fmarg, p->knoz+fmarg-1, zp, k0, tz);
}

// the corner values of the interpolation (pic_f::ipol) and their weights: n of them (8 in 3D, 4 in 2D)
int pic_f::stencil(lexer *p, int type, double xp, double yp, double zp, int *ii, int *jj, int *kk, double *ww) const
{
    int i0,j0,k0;
    double tx,ty,tz;
    corner(p,type,xp,yp,zp,i0,j0,k0,tx,ty,tz);

    const double wx[2] = {1.0-tx, tx};
    const double wy[2] = {1.0-ty, ty};
    const double wz[2] = {1.0-tz, tz};
    const int ny = p->j_dir==1 ? 2 : 1;

    int n=0;
    for(int a=0; a<2; ++a)
    for(int b=0; b<ny; ++b)
    for(int c=0; c<2; ++c)
    {
        ii[n] = i0+a;
        jj[n] = j0+b;
        kk[n] = k0+c;
        ww[n] = wx[a]*wy[b]*wz[c];
        ++n;
    }

    return n;
}

// the values and weights of pic_f::stencil, straight from the array
double pic_f::ipol_at(lexer *p, field &f, int i0, int j0, int k0, double tx, double ty, double tz)
{
    const int sx = p->jmax*p->kmax, sy = p->kmax;
    const double *V = f.V + cell_index(p,i0,j0,k0);
    const double wx[2] = {1.0-tx, tx};
    const double wz[2] = {1.0-tz, tz};

    if(p->j_dir==0)
    return wx[0]*wz[0]*V[0] + wx[0]*wz[1]*V[1] + wx[1]*wz[0]*V[sx] + wx[1]*wz[1]*V[sx+1];

    const double wy[2] = {1.0-ty, ty};
    double val=0.0;

    for(int a=0; a<2; ++a)
    for(int b=0; b<2; ++b)
    {
    const double wh = wx[a]*wy[b];
    const double *q = V + a*sx + b*sy;

    val += wh*wz[0]*q[0];
    val += wh*wz[1]*q[1];
    }

    return val;
}

double pic_f::ipol(lexer *p, field &f, int type, double xp, double yp, double zp) const
{
    int i0,j0,k0;
    double tx,ty,tz;
    corner(p,type,xp,yp,zp,i0,j0,k0,tx,ty,tz);

    return ipol_at(p,f,i0,j0,k0,tx,ty,tz);
}

// ipol of the three components of a velocity: they share the places among the cell centres
void pic_f::ipol3(lexer *p, field &fu, field &fv, field &fw, double xp, double yp, double zp, double &up, double &vp, double &wp) const
{
    value3(p,fu,fv,fw,locate(p,xp,yp,zp),up,vp,wp);
}

// the spacing of the nodes, if it were equal
void pic_f::grid_ini(lexer *p)
{
    const double *N[3] = {p->XN,p->YN,p->ZN};
    const int nc[3] = {p->knox,p->knoy,p->knoz};

    for(int d=0; d<3; ++d)
    {
        const int n = nc[d]+2*marge+1;
        const double L = N[d][n-1]-N[d][0];

        gorg[d] = N[d][0];
        ginv[d] = L>0.0 ? double(n-1)/L : 0.0;
    }
}

// the last of the nodes of axis d that is <= x, as find on all of them, less the margin
int pic_f::cellat(lexer *p, int d, double x) const
{
    const double *A = d==0 ? p->XN : (d==1 ? p->YN : p->ZN);
    const int n = (d==0 ? p->knox : (d==1 ? p->knoy : p->knoz)) + 2*marge + 1;

    const double s = (x-gorg[d])*ginv[d];
    int q = s>0.0 ? (s<double(n-2) ? int(s) : n-2) : 0;

    for(int m=0; m<4; ++m)
    {
        if(q<n-2 && A[q+1]<=x)
        ++q;
        else
        if(q>0 && A[q]>x)
        --q;
        else
        return q-marge;
    }

    return find(A,n,x)-marge;
}

// the intervals of x on axis d, as bracket gives them: ic, sc among the cell centres, in, tn among the faces; the cell (pic_f::cell)
int pic_f::place(lexer *p, int d, double x, int &ic, double &sc, int &in, double &tn) const
{
    const double *N = d==0 ? p->XN : (d==1 ? p->YN : p->ZN);
    const double *C = d==0 ? p->XP : (d==1 ? p->YP : p->ZP);
    const int nc = d==0 ? p->knox : (d==1 ? p->knoy : p->knoz);
    const int c = cellat(p,d,x);

    ic = std::max(-fmarg,std::min(C[c+marge]<=x ? c : c-1,nc+fmarg-2));
    in = std::max(-fmarg,std::min(c-1,nc+fmarg-3));

    sc = std::max(0.0, std::min(1.0, (x-C[ic+marge])/(C[ic+1+marge]-C[ic+marge])));
    tn = std::max(0.0, std::min(1.0, (x-N[in+1+marge])/(N[in+2+marge]-N[in+1+marge])));

    return std::max(-fmarg,std::min(c,nc+fmarg-1));
}

pic_f::places pic_f::locate(lexer *p, double xp, double yp, double zp) const
{
    places q;
    q.j = q.jc = q.jn = 0;
    q.sy = q.ty = 0.0;

    q.i = place(p,0,xp,q.ic,q.sx,q.in,q.tx);
    q.k = place(p,2,zp,q.kc,q.sz,q.kn,q.tz);

    if(p->j_dir==1)
    q.j = place(p,1,yp,q.jc,q.sy,q.jn,q.ty);

    return q;
}

// ipol at a place, type 1, 2, 3 the components of the velocity, 4 the cell values
double pic_f::value(lexer *p, field &f, int type, const places &q) const
{
    return ipol_at(p,f, type==1 ? q.in : q.ic, type==2 ? q.jn : q.jc, type==3 ? q.kn : q.kc,
                        type==1 ? q.tx : q.sx, type==2 ? q.ty : q.sy, type==3 ? q.tz : q.sz);
}

void pic_f::value3(lexer *p, field &fu, field &fv, field &fw, const places &q, double &up, double &vp, double &wp) const
{
    up = ipol_at(p,fu,q.in,q.jc,q.kc,q.tx,q.sy,q.sz);
    vp = p->j_dir==1 ? ipol_at(p,fv,q.ic,q.jn,q.kc,q.sx,q.ty,q.sz) : 0.0;
    wp = ipol_at(p,fw,q.ic,q.jc,q.kn,q.sx,q.sy,q.tz);
}

// the gradient of ipol_grad at a place
void pic_f::gradient(lexer *p, field &f, int type, const places &q, double *g) const
{
    const int i0 = type==1 ? q.in : q.ic, j0 = type==2 ? q.jn : q.jc, k0 = type==3 ? q.kn : q.kc;
    const double tx = type==1 ? q.tx : q.sx, ty = type==2 ? q.ty : q.sy, tz = type==3 ? q.tz : q.sz;
    const bool d3 = p->j_dir==1;

    const double hx = type==1 ? p->XN[i0+2+marge]-p->XN[i0+1+marge] : p->XP[i0+1+marge]-p->XP[i0+marge];
    const double hy = !d3 ? 1.0 : (type==2 ? p->YN[j0+2+marge]-p->YN[j0+1+marge] : p->YP[j0+1+marge]-p->YP[j0+marge]);
    const double hz = type==3 ? p->ZN[k0+2+marge]-p->ZN[k0+1+marge] : p->ZP[k0+1+marge]-p->ZP[k0+marge];

    const double wx[2] = {1.0-tx, tx}, dx[2] = {-1.0/hx, 1.0/hx};
    const double wy[2] = {1.0-ty, ty}, dy[2] = {-1.0/hy, 1.0/hy};
    const double wz[2] = {1.0-tz, tz}, dz[2] = {-1.0/hz, 1.0/hz};
    const int sx = p->jmax*p->kmax, sy = p->kmax, ny = d3 ? 2 : 1;
    const double *V = f.V + cell_index(p,i0,j0,k0);
    double g0=0.0, g1=0.0, g2=0.0;

    for(int a=0; a<2; ++a)
    for(int b=0; b<ny; ++b)
    {
        const double wyb = d3 ? wy[b] : 1.0;
        const double *r = V + a*sx + b*sy;

        for(int c=0; c<2; ++c)
        {
        g0 += dx[a]*wyb*wz[c]*r[c];
        if(d3)
        g1 += wx[a]*dy[b]*wz[c]*r[c];
        g2 += wx[a]*wyb*dz[c]*r[c];
        }
    }

    g[0] = g0;
    g[1] = g1;
    g[2] = g2;
}

// the trilinear weights as pic_f::stencil and their gradient (gw: 3 per node); for the affine
// velocities of APIC (pic_f_flip.cpp)
int pic_f::stencil_grad(lexer *p, int type, double xp, double yp, double zp, int *ii, int *jj, int *kk, double *ww, double *gw) const
{
    const int n = stencil(p,type,xp,yp,zp,ii,jj,kk,ww);

    // the spacings of the bracket (the node coordinates of the stencil)
    double X0[3], X1[3];
    node(p,type,ii[0],jj[0],kk[0],X0);
    node(p,type,ii[n-1],jj[n-1],kk[n-1],X1);

    const double hx = X1[0]-X0[0];
    const double hy = p->j_dir==1 ? X1[1]-X0[1] : 1.0;
    const double hz = X1[2]-X0[2];
    const double tx = std::max(0.0,std::min(1.0,(xp-X0[0])/hx));
    const double ty = p->j_dir==1 ? std::max(0.0,std::min(1.0,(yp-X0[1])/hy)) : 0.0;
    const double tz = std::max(0.0,std::min(1.0,(zp-X0[2])/hz));
    const double wx[2] = {1.0-tx, tx}, dx[2] = {-1.0/hx, 1.0/hx};
    const double wy[2] = {1.0-ty, ty}, dy[2] = {-1.0/hy, 1.0/hy};
    const double wz[2] = {1.0-tz, tz}, dz[2] = {-1.0/hz, 1.0/hz};
    const int ny = p->j_dir==1 ? 2 : 1;

    int m=0;
    for(int a=0; a<2; ++a)
    for(int b=0; b<ny; ++b)
    for(int c=0; c<2; ++c)
    {
        const double wyb = p->j_dir==1 ? wy[b] : 1.0;
        gw[3*m]   = dx[a]*wyb*wz[c];
        gw[3*m+1] = p->j_dir==1 ? wx[a]*dy[b]*wz[c] : 0.0;
        gw[3*m+2] = wx[a]*wyb*dz[c];
        ++m;
    }

    return n;
}

// the position of a node of the stencil: faces for its own component, centres else
void pic_f::node(lexer *p, int type, int i, int j, int k, double *X) const
{
    X[0] = type==1 ? p->XN[i+1+marge] : p->XP[i+marge];
    X[1] = type==2 ? p->YN[j+1+marge] : p->YP[j+marge];
    X[2] = type==3 ? p->ZN[k+1+marge] : p->ZP[k+marge];
}

// the interpolated value and its gradient
void pic_f::ipol_grad(lexer *p, field &f, int type, double xp, double yp, double zp, double &val, double *g) const
{
    int ii[8], jj[8], kk[8];
    double ww[8], gw[24];
    const int n = stencil_grad(p,type,xp,yp,zp,ii,jj,kk,ww,gw);

    val = 0.0;
    g[0] = g[1] = g[2] = 0.0;

    for(int m=0; m<n; ++m)
    {
        const double fv = f(ii[m],jj[m],kk[m]);
        val += ww[m]*fv;
        g[0] += gw[3*m]*fv;
        g[1] += gw[3*m+1]*fv;
        g[2] += gw[3*m+2]*fv;
    }
}
