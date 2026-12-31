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


#include"seastate_mildslope.h"
#include"seastate_dispersion.h"
#include<Eigen/Dense>
#include<algorithm>
#include<chrono>
#include<cmath>

namespace
{
    typedef std::complex<double> cplx;
    typedef Eigen::Matrix<cplx,Eigen::Dynamic,Eigen::Dynamic> mat;
    typedef Eigen::Matrix<cplx,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor> rmat;

    const double pi = 3.14159265358979323846;
    const double grav = 9.81;

    // c cg of a wave
    double ccg(double om, double k, double h)
    {
        const double q = std::min(2.0*k*h,100.0);
        return (om/k)*(om/k)*0.5*(1.0 + q/std::sinh(q));
    }

    // the wave number of a wave of the amplitude A in the depth h, from the linear one: Kirby and Dalrymple (1986), Stokes in
    // deep and intermediate water, over to the speed of a solitary wave in shallow water
    double finite_amplitude(double om, double k, double h, double A)
    {
        for(int it=0; it<30; ++it)
        {
        const double q = std::min(k*h,30.0), t = std::tanh(q), sh = std::sinh(q), e = k*A;
        const double D = q>8.0 ? 1.0 : (std::cosh(4.0*q)+8.0-2.0*t*t)/(8.0*std::pow(sh,4.0));
        const double f1 = std::pow(t,5.0), f2 = std::pow(q/sh,4.0);
        const double kn = om*om/(grav*(1.0+f1*e*e*D)*std::tanh(q+f2*e));
        const double d = kn-k;
        k += 0.5*d;
            if(std::fabs(d)<1.0e-9*k)
            break;
        }
        return k;
    }

    // k^2 with which the five-point operator carries a wave of the wave number k, mean over the directions
    double scheme(double k, double dx)
    {
        double s = 0.0;
        for(int n=0; n<16; ++n)
        {
        const double a = (n+0.5)/32.0*pi, u = std::sin(0.5*k*dx*std::cos(a)), v = std::sin(0.5*k*dx*std::sin(a));
        s += 4.0*(u*u+v*v)/(dx*dx);
        }
        return s/16.0;
    }

    // the energy flux that the central differences see of a wave over its own, mean over the directions: c cg is taken larger
    // by it, so that a wave keeps its flux where its length changes
    double flux(double k, double dx)
    {
        const double q = std::min(k*dx,0.5*pi);
        double s = 0.0;
        for(int n=0; n<16; ++n)
        {
        const double a = (n+0.5)/32.0*pi, c = std::cos(a), d = std::sin(a);
        s += (c*std::sin(q*c)+d*std::sin(q*d))/q;
        }
        return s/16.0;
    }
}

seastate_mildslope::seastate_mildslope(int nx_, int ny_, double dx_, const std::vector<double> &depth, double h0_,
                                       const std::vector<double> &shape, bool low_, bool high_)
    : nx(nx_), ny(ny_), ramp(8), pml(12), low(low_), high(high_), dx(dx_), h0(h0_)
{
    m = ramp+pml;
    Nx = nx+2*m;
    Ny = ny+2*m;
    H.resize(size_t(Nx)*Ny);

    // the depth of the edge goes on outwards and over to h0
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const int a = std::min(std::max(i-m,0),nx-1), b = std::min(std::max(j-m,0),ny-1);
    const double h = depth[size_t(a)*ny+b];
    const double d = outside(i,j);
    double w = std::min(std::max(d/ramp,0.0),1.0);
    w = w*w*(3.0-2.0*w);
    H[size_t(i)*Ny+j] = h>0.0 ? (1.0-w)*h + w*h0 : h;
    }

    wet.resize(H.size());
    vol.resize(H.size());
    for(size_t n=0; n<H.size(); ++n)
    {
    wet[n] = H[n]>0.0;
    vol[n] = wet[n] ? 1.0f : 0.0f;
    }

    cut = !shape.empty();
    if(cut)
    shoreline(shape);

    wx.assign(size_t(Nx+1)*Ny,-1.0f);
    wy.assign(size_t(Nx)*(Ny+1),-1.0f);
}

double seastate_mildslope::outside(int i, int j) const
{
    return double(std::max(std::max(m-i,i-(Nx-1-m)),std::max(low ? 0 : m-j,high ? 0 : j-(Ny-1-m))));
}

// the shoreline through the cells: where the shape, linear between the centres of the cells, is zero. The open part of the faces
// and the water in the cells; the centre of a cell can lie on land then
void seastate_mildslope::shoreline(const std::vector<double> &shape)
{
    auto S = [&](int i, int j) {return shape[size_t(std::min(std::max(i-m,0),nx-1))*ny + std::min(std::max(j-m,0),ny-1)];};
    // the positive part of a line from a to b
    auto part = [](double a, double b) {return a>0.0 ? (b>0.0 ? 1.0 : a/(a-b)) : (b>0.0 ? b/(b-a) : 0.0);};

    ofx.assign(size_t(Nx+1)*Ny,1.0f);
    ofy.assign(size_t(Nx)*(Ny+1),1.0f);
    for(int i=0; i<=Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    auto M = [&](int b) {return 0.5*(S(i-1,b)+S(i,b));};
    const double c = M(j);
    ofx[size_t(i)*Ny+j] = float(0.5*(part(0.5*(M(j-1)+c),c)+part(c,0.5*(c+M(j+1)))));
    }
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<=Ny; ++j)
    {
    auto M = [&](int a) {return 0.5*(S(a,j-1)+S(a,j));};
    const double c = M(i);
    ofy[size_t(i)*(Ny+1)+j] = float(0.5*(part(0.5*(M(i-1)+c),c)+part(c,0.5*(c+M(i+1)))));
    }

    const std::vector<double> H0 = H;
    const int ns = 16;
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const size_t c = size_t(i)*Ny+j;
    double lo = S(i,j), hi = lo;
        for(int a=i-1; a<=i+1; ++a)
        for(int b=j-1; b<=j+1; ++b)
        {
        lo = std::min(lo,S(a,b));
        hi = std::max(hi,S(a,b));
        }
        if(lo>0.0 || hi<=0.0)
        {
        vol[c] = lo>0.0 ? 1.0f : 0.0f;
        wet[c] = lo>0.0;
        continue;
        }
    int w = 0;
        for(int u=0; u<ns; ++u)
        for(int v=0; v<ns; ++v)
        {
        const double x = (u+0.5)/ns-0.5, y = (v+0.5)/ns-0.5, p = std::fabs(x), q = std::fabs(y);
        const int a = x>0.0 ? i+1 : i-1, b = y>0.0 ? j+1 : j-1;
        w += (1.0-p)*((1.0-q)*S(i,j)+q*S(i,b))+p*((1.0-q)*S(a,j)+q*S(a,b))>0.0;
        }
    const float open = ofx[size_t(i)*Ny+j]+ofx[size_t(i+1)*Ny+j]+ofy[size_t(i)*(Ny+1)+j]+ofy[size_t(i)*(Ny+1)+j+1];
    vol[c] = float(w)/float(ns*ns);
    wet[c] = w>0 && open>1.0e-3f;

        // the depth of a cell whose centre is on land: that of the water next to it
        if(wet[c] && !(H0[c]>0.0))
        {
        double q = 0.0, r = 0.0;
            for(int a=std::max(i-1,0); a<=std::min(i+1,Nx-1); ++a)
            for(int b=std::max(j-1,0); b<=std::min(j+1,Ny-1); ++b)
            if(H0[size_t(a)*Ny+b]>0.0)
            {
            const double g = a==i || b==j ? 2.0 : 1.0;
            q += g*H0[size_t(a)*Ny+b];
            r += g;
            }
        wet[c] = r>0.0;
        H[c] = r>0.0 ? q/r : 0.0;
        }
    }

    // a face to a cell without water is closed, and part of the shoreline of the other cell
    auto dry = [&](int i, int j) {return i>=0 && j>=0 && i<Nx && j<Ny && !wet[size_t(i)*Ny+j];};
    for(int i=0; i<=Nx; ++i)
    for(int j=0; j<Ny; ++j)
    if(dry(i-1,j) || dry(i,j))
    ofx[size_t(i)*Ny+j] = 0.0f;
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<=Ny; ++j)
    if(dry(i,j-1) || dry(i,j))
    ofy[size_t(i)*(Ny+1)+j] = 0.0f;
}

void seastate_mildslope::walls(const std::vector<float> &bx, const std::vector<float> &by)
{
    // a line that ends at the edge of the box goes on outwards
    for(int i=0; i<=Nx; ++i)
    for(int j=0; j<Ny; ++j)
    if(i-m>=0 && i-m<=nx)
    wx[size_t(i)*Ny+j] = bx[size_t(i-m)*ny + std::min(std::max(j-m,0),ny-1)];

    for(int i=0; i<Nx; ++i)
    for(int j=0; j<=Ny; ++j)
    if(j-m>=0 && j-m<=ny)
    wy[size_t(i)*(Ny+1)+j] = by[size_t(std::min(std::max(i-m,0),nx-1))*(ny+1) + (j-m)];
}

// Hs of the sea per cell of the box; the amplitude for the speed of the waves, Hs/2, fades to zero outside of it
void seastate_mildslope::shore(const std::vector<float> &Hs)
{
    hshore = 1.0;
    Hsea.resize(H.size());
    Asea.resize(H.size());
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const double d = outside(i,j);
    const size_t c = size_t(i)*Ny+j;
    Hsea[c] = Hs[size_t(std::min(std::max(i-m,0),nx-1))*ny + std::min(std::max(j-m,0),ny-1)];
    Asea[c] = 0.5f*Hsea[c]*float(1.0-std::min(std::max(d/ramp,0.0),1.0));
    }
}

// the loss rate goes on outwards and fades to zero with the depth
void seastate_mildslope::loss(const std::vector<float> &w, double Cb)
{
    cfr = Cb;
    W.clear();
    if(w.empty())
    return;
    W.assign(H.size(),0.0f);
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const int a = std::min(std::max(i-m,0),nx-1), b = std::min(std::max(j-m,0),ny-1);
    const double d = outside(i,j);
    W[size_t(i)*Ny+j] = w[size_t(a)*ny+b]*float(1.0-std::min(std::max(d/ramp,0.0),1.0));
    }
}

// the region i0..i1, j0..j1 of the cells: halves and the line of cells between them
int seastate_mildslope::dissect(int i0, int i1, int j0, int j1)
{
    if(i0>i1 || j0>j1)
    return -1;

    front q;
    const int a = i1-i0+1, b = j1-j0+1;

    if(a*b<=36 || (a<3 && b<3))
    {
        for(int i=i0; i<=i1; ++i)
        for(int j=j0; j<=j1; ++j)
        if(wet[size_t(i)*Ny+j])
        q.S.push_back(i*Ny+j);
    }
    else if(a>=b)
    {
    const int s = (i0+i1)/2;
    q.c0 = dissect(i0,s-1,j0,j1);
    q.c1 = dissect(s+1,i1,j0,j1);
        for(int j=j0; j<=j1; ++j)
        if(wet[size_t(s)*Ny+j])
        q.S.push_back(s*Ny+j);
    }
    else
    {
    const int s = (j0+j1)/2;
    q.c0 = dissect(i0,i1,j0,s-1);
    q.c1 = dissect(i0,i1,s+1,j1);
        for(int i=i0; i<=i1; ++i)
        if(wet[size_t(i)*Ny+s])
        q.S.push_back(i*Ny+s);
    }

    // the wet cells around the region
    for(int s=0; s<2; ++s)
    {
    const int i = s==0 ? i0-1 : i1+1, j = s==0 ? j0-1 : j1+1;
        if(i>=0 && i<Nx)
        for(int c=j0; c<=j1; ++c)
        if(wet[size_t(i)*Ny+c])
        q.B.push_back(i*Ny+c);

        if(j>=0 && j<Ny)
        for(int c=i0; c<=i1; ++c)
        if(wet[size_t(c)*Ny+j])
        q.B.push_back(c*Ny+j);
    }

    if(q.S.empty() && q.c0<0 && q.c1<0)
    return -1;

    tree.push_back(std::move(q));
    return int(tree.size())-1;
}

// the front n: the matrix of S and the Schur complements of the two halves, S eliminated; U: the complement of B
void seastate_mildslope::factor(int n, std::vector<cplx> &U)
{
    std::vector<cplx> U0, U1;
    const int c0 = tree[n].c0, c1 = tree[n].c1;
    if(c0>=0)
    factor(c0,U0);
    if(c1>=0)
    factor(c1,U1);

    front &q = tree[n];
    const int ns = int(q.S.size()), nb = int(q.B.size()), nt = ns+nb;

    // place in the front, by the cell (S and B are few: a sorted list)
    std::vector<std::pair<int,int>> at(nt);
    for(int s=0; s<ns; ++s)
    at[s] = {q.S[s],s};
    for(int s=0; s<nb; ++s)
    at[ns+s] = {q.B[s],ns+s};
    std::sort(at.begin(),at.end());
    auto pos = [&](int c)
    {
        const auto it = std::lower_bound(at.begin(),at.end(),std::make_pair(c,-1));
        return (it!=at.end() && it->first==c) ? it->second : -1;
    };

    mat F = mat::Zero(nt,nt);

    for(int s=0; s<ns; ++s)
    {
    const int c = q.S[s], i = c/Ny, j = c%Ny;
    F(s,s) += D[c];

    auto put = [&](int d, cplx v)
    {
        const int r = v==cplx(0.0,0.0) ? -1 : pos(d);
        // a pair inside S comes twice: once from each cell
        if(r>s)
        F(r,s) += v;
    };
    if(i+1<Nx)
    put(c+Ny,Ax[c]);
    if(i>0)
    put(c-Ny,Ax[c-Ny]);
    if(j+1<Ny)
    put(c+1,Ay[c]);
    if(j>0)
    put(c-1,Ay[c-1]);
    }

    for(int h=0; h<2; ++h)
    {
    const int k = h==0 ? c0 : c1;
        if(k<0)
        continue;
    const std::vector<int> &B = tree[k].B;
    std::vector<cplx> &V = h==0 ? U0 : U1;
    const int nk = int(B.size());
    std::vector<int> r(nk);
        for(int s=0; s<nk; ++s)
        r[s] = pos(B[s]);
        for(int b=0; b<nk; ++b)
        for(int a=b; a<nk; ++a)
        F(std::max(r[a],r[b]),std::min(r[a],r[b])) += V[size_t(b)*nk+a];
    V = std::vector<cplx>();
    }

    // LDL^T of the first ns columns in blocks
    const int bs = 48;
    for(int k=0; k<ns; k+=bs)
    {
    const int kb = std::min(bs,ns-k), rest = nt-k-kb;

        for(int c=k; c<k+kb; ++c)
        {
        const cplx d = 1.0/F(c,c);
            // the rest of the diagonal block
            for(int e=c+1; e<k+kb; ++e)
            {
            const cplx f = F(e,c)*d;
            F.col(e).segment(e,k+kb-e).noalias() -= f*F.col(c).segment(e,k+kb-e);
            }
        F.col(c).segment(c+1,k+kb-c-1) *= d;
        F(c,c) = d;
        }

        if(rest>0)
        {
        auto P = F.block(k+kb,k,rest,kb);
        // P <- P L^-T : W = L D, then L = W D^-1
        F.block(k,k,kb,kb).triangularView<Eigen::UnitLower>().transpose().solveInPlace<Eigen::OnTheRight>(P);
        mat W = P;
        for(int c=0; c<kb; ++c)
        P.col(c) *= F(k+c,k+c);
            // the lower triangle of the rest
            const int tb = 96;
            for(int c=0; c<rest; c+=tb)
            {
            const int cb = std::min(tb,rest-c);
            F.block(k+kb+c,k+kb+c,rest-c,cb).noalias() -= P.block(c,0,rest-c,kb)*W.block(c,0,cb,kb).transpose();
            }
        }
    }

    q.L.resize(size_t(nt)*ns);
    for(int c=0; c<ns; ++c)
    std::copy(F.col(c).data(),F.col(c).data()+nt,&q.L[size_t(c)*nt]);

    U.resize(size_t(nb)*nb);
    for(int c=0; c<nb; ++c)
    std::copy(F.col(ns+c).data()+ns,F.col(ns+c).data()+nt,&U[size_t(c)*nb]);
}

// b[cell][right-hand side]; the fronts lie in the order of the elimination
void seastate_mildslope::substitute(std::vector<cplx> &b, int nr) const
{
    for(const front &q : tree)
    {
    const int ns = int(q.S.size()), nb = int(q.B.size()), nt = ns+nb;
        if(ns==0)
        continue;
    Eigen::Map<const mat> L(q.L.data(),nt,ns);
    mat X(ns,nr);
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        X(s,r) = b[size_t(q.S[s])*nr+r];
    L.topRows(ns).triangularView<Eigen::UnitLower>().solveInPlace(X);
        if(nb>0)
        {
        const mat Y = L.bottomRows(nb)*X;
            for(int s=0; s<nb; ++s)
            for(int r=0; r<nr; ++r)
            b[size_t(q.B[s])*nr+r] -= Y(s,r);
        }
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        b[size_t(q.S[s])*nr+r] = X(s,r)*L(s,s);
    }

    for(size_t n=tree.size(); n-->0;)
    {
    const front &q = tree[n];
    const int ns = int(q.S.size()), nb = int(q.B.size()), nt = ns+nb;
        if(ns==0)
        continue;
    Eigen::Map<const mat> L(q.L.data(),nt,ns);
    mat X(ns,nr);
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        X(s,r) = b[size_t(q.S[s])*nr+r];
        if(nb>0)
        {
        mat Y(nb,nr);
            for(int s=0; s<nb; ++s)
            for(int r=0; r<nr; ++r)
            Y(s,r) = b[size_t(q.B[s])*nr+r];
        X.noalias() -= L.bottomRows(nb).transpose()*Y;
        }
    L.topRows(ns).triangularView<Eigen::UnitLower>().transpose().solveInPlace(X);
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        b[size_t(q.S[s])*nr+r] = X(s,r);
    }
}

void seastate_mildslope::apply(const std::vector<cplx> &x, std::vector<cplx> &y, int nr) const
{
    y.assign(x.size(),cplx(0.0,0.0));
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const size_t c = size_t(i)*Ny+j;
        if(!wet[c])
        continue;
        for(int r=0; r<nr; ++r)
        y[c*nr+r] += D[c]*x[c*nr+r];
        if(i+1<Nx && Ax[c]!=cplx(0.0,0.0))
        for(int r=0; r<nr; ++r)
        {
        y[c*nr+r] += Ax[c]*x[(c+Ny)*nr+r];
        y[(c+Ny)*nr+r] += Ax[c]*x[c*nr+r];
        }
        if(j+1<Ny && Ay[c]!=cplx(0.0,0.0))
        for(int r=0; r<nr; ++r)
        {
        y[c*nr+r] += Ay[c]*x[(c+1)*nr+r];
        y[(c+1)*nr+r] += Ay[c]*x[c*nr+r];
        }
    }
}

// the scattered waves of a coast without an end, the same in every row j but for the phase e of the incident waves from row to
// row: a line of cells, tridiagonal, with pivoting
std::vector<seastate_mildslope::cplx> seastate_mildslope::profile(int j, int nr, const std::vector<cplx> &b, const std::vector<cplx> &e) const
{
    const cplx zero(0.0,0.0);
    std::vector<cplx> u(size_t(Nx)*nr,zero), l(Nx), d(Nx), r(Nx), q(Nx), v(Nx);
    for(int n=0; n<nr; ++n)
    {
        for(int i=0; i<Nx; ++i)
        {
        const size_t c = size_t(i)*Ny+j;
        l[i] = i>0 && wet[c] ? Ax[c-Ny] : zero;
        r[i] = wet[c] ? Ax[c] : zero;
        d[i] = wet[c] ? D[c]+Ay[c]*e[n]+Ay[c-1]/e[n] : cplx(1.0,0.0);
        q[i] = zero;
        v[i] = wet[c] ? b[c*nr+n] : zero;
        }
        for(int i=0; i+1<Nx; ++i)
        {
            if(std::norm(l[i+1])>std::norm(d[i]))
            {
            std::swap(d[i],l[i+1]);
            std::swap(r[i],d[i+1]);
            std::swap(q[i],r[i+1]);
            std::swap(v[i],v[i+1]);
            }
        const cplx f = l[i+1]/d[i];
        d[i+1] -= f*r[i];
        r[i+1] -= f*q[i];
        v[i+1] -= f*v[i];
        }
        for(int i=Nx-1; i>=0; --i)
        {
        cplx a = v[i];
        if(i+1<Nx)
        a -= r[i]*u[size_t(i+1)*nr+n];
        if(i+2<Nx)
        a -= q[i]*u[size_t(i+2)*nr+n];
        u[size_t(i)*nr+n] = a/d[i];
        }
    }
    return u;
}

void seastate_mildslope::solve(double f, const std::vector<double> &th, std::vector<std::vector<float>> &K2,
                               std::vector<std::vector<float>> &jx, std::vector<std::vector<float>> &jy)
{
    const auto t0 = std::chrono::steady_clock::now();
    const double om = 2.0*pi*f, hc = std::pow(om*dx/(0.5*pi),2.0)/grav;
    const int nr = int(th.size());
    const size_t nc = H.size();
    const cplx I(0.0,1.0), zero(0.0,0.0);

    // of the incident waves
    const double k0 = seastate_wavenumber(om,h0), a0 = ccg(om,k0,h0)/flux(k0,dx), s0 = scheme(k0,dx);

    std::vector<double> k(nc,0.0), a(nc,0.0), s2(nc,0.0);
    // the change of k by the height of the waves, by depth and A/h. In a sea of many waves the others change the speed of one
    // twice as much as it does itself (Longuet-Higgins and Phillips 1962): the amplitude of one wave with the same effect is
    // 2 sqrt(m0) = Hs/2
    const int nth = 300, nta = 33;
    const double th0 = hc, dth = std::log(std::max(100.0*h0,10.0*hc)/hc)/(nth-1), dta = 0.4/(nta-1);
    std::vector<double> tab;
        if(!Asea.empty())
        for(int p=0; p<nth; ++p)
        for(int q=0; q<nta; ++q)
        {
        const double h = th0*std::exp(p*dth), kl = seastate_wavenumber(om,h);
        tab.push_back(q==0 ? 1.0 : finite_amplitude(om,kl,h,q*dta*h)/kl);
        }
    for(size_t c=0; c<nc; ++c)
    if(wet[c])
    {
    const double h = std::max(H[c],hc);
    const double A = Asea.empty() ? 0.0 : std::min(double(Asea[c]),0.4*h);
        if(h==h0 && A==0.0)
        {
        k[c] = k0;
        a[c] = a0;
        s2[c] = s0;
        continue;
        }
    const double kl = seastate_wavenumber(om,h);
    k[c] = kl;
        if(A>0.0)
        {
        const double u = std::min(std::max(std::log(h/th0)/dth,0.0),nth-1.001), v = std::min(A/h/dta,nta-1.001);
        const int p = int(u), q = int(v);
        k[c] *= (1.0-u+p)*((1.0-v+q)*tab[p*nta+q]+(v-q)*tab[p*nta+q+1])+(u-p)*((1.0-v+q)*tab[(p+1)*nta+q]+(v-q)*tab[(p+1)*nta+q+1]);
        }
    // the height changes the phase alone, the energy flux stays that of linear waves, as in SEASTATE
    a[c] = ccg(om,kl,h)*(kl/k[c])/flux(k[c],dx);
    s2[c] = scheme(k[c],dx);
    }

    // the stretching of the absorbing layer at the centres (2n+1) and the faces (2n)
    auto layer = [&](int n)
    {
        std::vector<cplx> s(2*size_t(n)+1);
        const double sm = 3.0*std::log(1.0e4)/(2.0*k0*pml*dx);
        for(int q=0; q<=2*n; ++q)
        {
        const double x = 0.5*q, d = std::max(std::max(pml-x,x-(n-pml)),0.0)/pml;
        s[q] = 1.0 + I*sm*d*d;
        }
        return s;
    };
    const std::vector<cplx> sx = layer(Nx), sy = layer(Ny);

    std::vector<double> ct(nr), st(nr);
    for(int r=0; r<nr; ++r)
    {
    ct[r] = std::cos(th[r]);
    st[r] = std::sin(th[r]);
    // the length with which the scheme carries a wave in this direction: only then the scattered waves cancel the incident
    // ones in a shadow many wave lengths behind the structure
    double q = k0;
        for(int it=0; it<20; ++it)
        {
        const double u = 0.5*q*dx*ct[r], v = 0.5*q*dx*st[r];
        const double e = 4.0*(std::pow(std::sin(u),2.0)+std::pow(std::sin(v),2.0))/(dx*dx)-s0;
        const double g = 2.0*(ct[r]*std::sin(2.0*u)+st[r]*std::sin(2.0*v))/dx;
        q -= e/g;
        }
    ct[r] *= q/k0;
    st[r] *= q/k0;
    }

    // the incident waves on the cells: the product of two factors
    std::vector<cplx> ex(size_t(Nx+2)*nr), ey(size_t(Ny+2)*nr);
    for(int i=-1; i<=Nx; ++i)
    for(int r=0; r<nr; ++r)
    ex[size_t(i+1)*nr+r] = std::exp(I*(k0*(i-m+0.5)*dx*ct[r]));
    for(int j=-1; j<=Ny; ++j)
    for(int r=0; r<nr; ++r)
    ey[size_t(j+1)*nr+r] = std::exp(I*(k0*(j-m+0.5)*dx*st[r]));
    auto inc = [&](int i, int j, int r) {return ex[size_t(i+1)*nr+r]*ey[size_t(j+1)*nr+r];};

    // the reflection of a land face of the cell i,j; di,dj: towards the land. The slope from the face to the first cell
    // offshore of it with 1.5 Hs of water, where the waves begin to break: a quay or a cliff has it at once
    auto reflection = [&](double t, double Hs)
    {
        const double x2 = t*t*2.0*pi*grav/(om*om*Hs), v = std::min(std::max(2.0*t-1.0,0.0),1.0), s = v*v*(3.0-2.0*v);
        return (0.6+0.4*s)*x2/(x2+6.6-1.1*s);
    };
    auto land = [&](int i, int j, int di, int dj)
    {
        if(!(hshore>0.0))
        return 1.0;
        double t = 0.0;
        const double Hs = Hsea.empty() ? hshore : double(Hsea[size_t(i)*Ny+j]);
        for(int n=0; ; ++n)
        {
        const int a = i-n*di, b = j-n*dj;
        if(a<0 || b<0 || a>=Nx || b>=Ny || !wet[size_t(a)*Ny+b])
        break;
        const double d = H[size_t(a)*Ny+b];
        t = d/((n+0.5)*dx);
        if(d>=1.5*Hs)
        break;
        }
        return reflection(t,Hs);
    };

    // the same for a shoreline through the cell i,j, wall normal ex,ey towards the land
    auto beach = [&](int i, int j, double ux, double uy)
    {
        if(!(hshore>0.0))
        return 1.0;
        double t = 0.0;
        const double Hs = Hsea.empty() ? hshore : double(Hsea[size_t(i)*Ny+j]);
        const double s0 = (vol[size_t(i)*Ny+j]-0.5)*dx;     // from the centre of the cell to the shoreline
        for(int n=1; ; ++n)
        {
        const double s = 0.5*n*dx, x = i+(s0-s)*ux/dx, y = j+(s0-s)*uy/dx;
        const int a = int(std::lround(x)), b = int(std::lround(y));
        if(a<0 || b<0 || a>=Nx || b>=Ny || !wet[size_t(a)*Ny+b])
        break;
        const double d = H[size_t(a)*Ny+b];
        t = d/s;
        if(d>=1.5*Hs)
        break;
        }
        return reflection(t,Hs);
    };

    D.assign(nc,zero);
    Ax.assign(nc,zero);
    Ay.assign(nc,zero);
    std::vector<cplx> b(nc*nr,zero);

    // the scattered waves: the operator on them = minus the operator on the incident waves, less that of the depth h0
    // without land, which they satisfy
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const size_t c = size_t(i)*Ny+j;
        if(!wet[c])
        continue;

    D[c] += s2[c]*a[c]*vol[c]*dx*dx*sx[2*i+1]*sy[2*j+1];
    const double e = (s2[c]*a[c]*vol[c]-s0*a0)*dx*dx;
        if(e!=0.0)
        for(int r=0; r<nr; ++r)
        b[c*nr+r] -= e*inc(i,j,r);

        // the losses: breaking of the sea and friction at the bed
        double w = W.empty() ? 0.0 : double(W[c]);
        if(cfr>0.0)
        {
        const double q = om/std::sinh(std::min(k[c]*H[c],30.0));
        w += cfr/(grav*grav)*q*q;
        }
        if(w>0.0)
        {
        const cplx q = I*(om*w*double(vol[c])*dx*dx);
        D[c] += q;
            for(int r=0; r<nr; ++r)
            b[c*nr+r] -= q*inc(i,j,r);
        }

        for(int q=0; q<4; ++q)
        {
        const int di = q==0 ? 1 : (q==1 ? -1 : 0), dj = q==2 ? 1 : (q==3 ? -1 : 0);
        const cplx tang = q<2 ? sy[2*j+1] : sx[2*i+1];
        const cplx norm = q<2 ? sx[2*i+1+di] : sy[2*j+1+dj];
            if(i+di<0 || i+di>=Nx || j+dj<0 || j+dj>=Ny)
            {
            D[c] -= 2.0*a[c]*tang/norm;
            continue;
            }
        const size_t n = size_t(i+di)*Ny+(j+dj);
        const float w = q<2 ? wx[size_t(i+std::max(di,0))*Ny+j] : wy[size_t(i)*(Ny+1)+j+std::max(dj,0)];
        const double open = !cut ? 1.0 : (q<2 ? ofx[size_t(i+std::max(di,0))*Ny+j] : ofy[size_t(i)*(Ny+1)+j+std::max(dj,0)]);

            if(wet[n] && w<0.0f)
            {
            const double af = open*2.0*a[c]*a[n]/(a[c]+a[n]);
            const cplx v = af*tang/norm;
            D[c] -= v;
            if(q==0)
            Ax[c] = v;
            if(q==2)
            Ay[c] = v;
            if(af!=a0)
            for(int r=0; r<nr; ++r)
            b[c*nr+r] -= (af-a0)*tang*(inc(i+di,j+dj,r)-inc(i,j,r));
            continue;
            }

        const double R = w>=0.0f ? double(w) : (cut ? 1.0 : land(i,j,di,dj));
        const cplx g = I*k[c]*((1.0-R)/(1.0+R))*open*dx*a[c];
        D[c] += g*tang;
            for(int r=0; r<nr; ++r)
            b[c*nr+r] -= (g*inc(i,j,r) - a0*(inc(i+di,j+dj,r)-inc(i,j,r)))*tang;
        }

        // the shoreline in the cell: its length and normal close the open parts of the faces
        if(cut)
        {
        const double ux = ofx[size_t(i)*Ny+j]-ofx[size_t(i+1)*Ny+j], uy = ofy[size_t(i)*(Ny+1)+j]-ofy[size_t(i)*(Ny+1)+j+1];
        const double l = std::hypot(ux,uy);
            if(l>1.0e-6)
            {
            const double R = beach(i,j,ux/l,uy/l);
            const cplx g = I*k[c]*((1.0-R)/(1.0+R))*l*dx*a[c]*0.5*(sx[2*i+1]+sy[2*j+1]);
            D[c] += g;
                for(int r=0; r<nr; ++r)
                b[c*nr+r] -= g*inc(i,j,r);
            }
        }
    }

    // a coast that goes on beyond a side: the waves of its profile there, over the box from one side to the other. The rest is
    // solved; beyond the side the profile satisfies the equation, without the stretching of the layer, and leaves nothing
    std::vector<cplx> back;
    if(low || high)
    {
    std::vector<cplx> e(nr), ul, uh, y;
        for(int r=0; r<nr; ++r)
        e[r] = std::exp(I*(k0*dx*st[r]));
        if(low)
        ul = profile(pml+ramp/2,nr,b,e);
        if(high)
        uh = profile(Ny-1-pml-ramp/2,nr,b,e);
    back.assign(nc*nr,zero);
        for(int j=0; j<Ny; ++j)
        {
        const double x = std::min(std::max(double(j-m)/std::max(ny-1,1),0.0),1.0), w = x*x*(3.0-2.0*x);
            for(int r=0; r<nr; ++r)
            {
            const cplx p = low && w<1.0 ? (1.0-w)*std::exp(I*(k0*(j-pml-ramp/2)*dx*st[r])) : zero;
            const cplx q = high && w>0.0 ? w*std::exp(I*(k0*(j-(Ny-1-pml-ramp/2))*dx*st[r])) : zero;
                for(int i=0; i<Nx; ++i)
                if(wet[size_t(i)*Ny+j])
                back[(size_t(i)*Ny+j)*nr+r] = (low ? p*ul[size_t(i)*nr+r] : zero)+(high ? q*uh[size_t(i)*nr+r] : zero);
            }
        }
    apply(back,y,nr);
        for(int i=0; i<Nx; ++i)
        for(int j=0; j<Ny; ++j)
        for(int r=0; r<nr; ++r)
        {
        const size_t n = (size_t(i)*Ny+j)*nr+r;
        b[n] = (low && j<m) || (high && j>=Ny-m) ? zero : b[n]-y[n];
        }
    }

    // the tree depends on land and water only
    if(tree.empty())
    root = dissect(0,Nx-1,0,Ny-1);

    unknowns = 0;
    for(char w : wet)
    unknowns += w;

    std::vector<cplx> x = b, y, U;
    if(root>=0)
    {
    factor(root,U);
    substitute(x,nr);

        // one step of iterative refinement
        double r2 = 0.0, b2 = 0.0;
        for(int it=0; it<2; ++it)
        {
        apply(x,y,nr);
        r2 = b2 = 0.0;
            for(size_t n=0; n<b.size(); ++n)
            {
            y[n] = b[n]-y[n];
            r2 += std::norm(y[n]);
            b2 += std::norm(b[n]);
            }
            if(it==1 || r2<=1.0e-16*b2)
            break;
        substitute(y,nr);
            for(size_t n=0; n<x.size(); ++n)
            x[n] += y[n];
        }
    residual = b2>0.0 ? std::sqrt(r2/b2) : 0.0;
    }
    for(front &q : tree)
    q.L = std::vector<cplx>();

    for(size_t n=0; n<back.size(); ++n)
    x[n] += back[n];

    // the whole wave: |phi|^2 and its energy flux
    K2.assign(nr,std::vector<float>(size_t(nx)*ny,0.0f));
    jx = K2;
    jy = K2;
    for(int i=m; i<m+nx; ++i)
    for(int j=m; j<m+ny; ++j)
    {
    const size_t c = size_t(i)*Ny+j, o = size_t(i-m)*ny+(j-m);
        if(!wet[c])
        continue;
    const double kd = k[c]*flux(k[c],dx);
        for(int r=0; r<nr; ++r)
        {
        auto phi = [&](int u, int v) {const size_t n = size_t(u)*Ny+v; return wet[n] ? x[n*nr+r]+inc(u,v,r) : zero;};
        const cplx p = phi(i,j);
        const double e = std::norm(p);
        const double fx = (std::conj(p)*(phi(i+1,j)-phi(i-1,j))).imag()/(2.0*dx*kd);
        const double fy = (std::conj(p)*(phi(i,j+1)-phi(i,j-1))).imag()/(2.0*dx*kd);
        const double g = std::max(std::max(e,std::hypot(fx,fy)),1.0e-12);
        K2[r][o] = float(e);
        jx[r][o] = float(fx/g);
        jy[r][o] = float(fy/g);
        }
    }

    seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
}
