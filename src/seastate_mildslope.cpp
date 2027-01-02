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


#include"seastate_mildslope.h"
#include"seastate_dispersion.h"
#include<Eigen/Dense>
#include<algorithm>
#include<chrono>
#include<cmath>

namespace
{
    typedef std::complex<double> cplx;
    typedef std::complex<float> cplf;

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

    // k^2 with which the five-point operator carries a wave of the wave number k, mean over the directions:
    // 4 (1 - J0(k dx))/dx^2, by the series
    double scheme(double k, double dx)
    {
        const double z = 0.25*k*k*dx*dx;
        double s = 0.0, t = 1.0;
        for(int n=1; n<14; ++n)
        {
        t *= -z/double(n*n);
        s -= t;
        }
        return 4.0*s/(dx*dx);
    }

    // the energy flux that the central differences see of a wave over its own, mean over the directions, 2 J1(k dx)/(k dx):
    // c cg is taken larger by it, so that a wave keeps its flux where its length changes
    double flux(double k, double dx)
    {
        const double q = std::min(k*dx,0.5*pi), z = 0.25*q*q;
        double s = 1.0, t = 1.0;
        for(int n=1; n<14; ++n)
        {
        t *= -z/double(n*(n+1));
        s += t;
        }
        return s;
    }
}

seastate_mildslope::seastate_mildslope(int nx_, int ny_, double dx_, const std::vector<double> &depth, double h0_,
                                       const std::vector<double> &shape, bool low_, bool high_, int ramp_)
    : nx(nx_), ny(ny_), ramp(ramp_), pml(12), low(low_), high(high_), dx(dx_), h0(h0_)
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

// the cells next to a solid, a vertical wall
void seastate_mildslope::solid(const std::vector<char> &v)
{
    sol.assign(H.size(),0);
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    sol[size_t(i)*Ny+j] = v[size_t(std::min(std::max(i-m,0),nx-1))*ny + std::min(std::max(j-m,0),ny-1)];
}

// the current and the direction of the waves per cell of the box; outside of it over to the current of the incident waves
void seastate_mildslope::current(const std::vector<float> &U, const std::vector<float> &V, const std::vector<float> &dir, double U0, double V0, double dir0)
{
    cu0[0] = U0;
    cu0[1] = V0;
    cu0[2] = dir0;
    Uc.assign(H.size(),0.0f);
    Vc = Tc = Uc;
    for(int i=0; i<Nx; ++i)
    for(int j=0; j<Ny; ++j)
    {
    const size_t c = size_t(i)*Ny+j, b = size_t(std::min(std::max(i-m,0),nx-1))*ny + std::min(std::max(j-m,0),ny-1);
    double w = std::min(std::max(outside(i,j)/ramp,0.0),1.0);
    w = w*w*(3.0-2.0*w);
    Uc[c] = float((1.0-w)*U[b]+w*U0);
    Vc[c] = float((1.0-w)*V[b]+w*V0);
    Tc[c] = float(std::atan2((1.0-w)*std::sin(dir[b])+w*std::sin(dir0),(1.0-w)*std::cos(dir[b])+w*std::cos(dir0)));
    }
}

// the region i0..i1, j0..j1 of the cells: halves and the line of cells between them
int seastate_mildslope::dissect(int i0, int i1, int j0, int j1)
{
    if(i0>i1 || j0>j1)
    return -1;

    front q;
    q.r[0] = i0;
    q.r[1] = i1;
    q.r[2] = j0;
    q.r[3] = j1;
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
    q.r[0] = q.r[1] = s;
        for(int j=j0; j<=j1; ++j)
        if(wet[size_t(s)*Ny+j])
        q.S.push_back(s*Ny+j);
    }
    else
    {
    const int s = (j0+j1)/2;
    q.c0 = dissect(i0,i1,j0,s-1);
    q.c1 = dissect(i0,i1,s+1,j1);
    q.r[2] = q.r[3] = s;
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

// the ranks r0..r0+size-1 share the front n and what is below it: the first one eliminates its cells, the halves go to one half
// of the ranks each. own: the fronts of this rank in the order of the elimination, mine: its cells
void seastate_mildslope::share(int n, int r0, int size)
{
    front &q = tree[n];
    q.owner = r0;
    const bool me = team==nullptr || team->rank==r0;

    if(size<2 || (q.c0<0 && q.c1<0))
    {
        // the whole part of one rank
        std::vector<int> todo(1,n), all;
        int a[4] = {Nx,-1,Ny,-1};
        while(!todo.empty())
        {
        const int k = todo.back();
        todo.pop_back();
        front &t = tree[k];
        t.owner = r0;
        all.push_back(k);
        a[0] = std::min(a[0],t.r[0]);
        a[1] = std::max(a[1],t.r[1]);
        a[2] = std::min(a[2],t.r[2]);
        a[3] = std::max(a[3],t.r[3]);
            for(int c : {t.c0,t.c1})
            if(c>=0)
            todo.push_back(c);
        }
        if(me)
        {
        own.insert(own.end(),all.begin(),all.end());
        mine.push_back({a[0],a[1],a[2],a[3]});
        }
    }
    else
    {
    const int half = q.c1<0 ? size : (q.c0<0 ? 0 : size/2);
        if(q.c0>=0)
        share(q.c0,r0,half);
        if(q.c1>=0)
        share(q.c1,r0+half,size-half);
        if(me)
        {
        own.push_back(n);
        mine.push_back({q.r[0],q.r[1],q.r[2],q.r[3]});
        }
    }
}

// the front n: the matrix of S and the Schur complements of the two halves, S eliminated; U: the complement of B
// With a current the matrix is not symmetric: the same with a second one, its transpose, L D R^T
template<class T> void seastate_mildslope::factor(int n, std::vector<T> &U)
{
    const int sy = Uc.empty() ? 1 : 2;
    std::vector<T> U0, U1;
    const int c0 = tree[n].c0, c1 = tree[n].c1;
    for(int h=0; h<2; ++h)
    {
    const int k = h==0 ? c0 : c1;
    std::vector<T> &V = h==0 ? U0 : U1;
        if(k<0)
        continue;
        if(tree[k].owner==tree[n].owner)
        factor(k,V);
        else
        {
        V.resize(tree[k].B.size()*tree[k].B.size()*sy);
        team->recv(V.data(),V.size()*sizeof(T),tree[k].owner);
        }
    }

    front &q = tree[n];
    const int ns = int(q.S.size()), nb = int(q.B.size()), nt = ns+nb;

    for(int s=0; s<ns; ++s)
    place[q.S[s]] = s;
    for(int s=0; s<nb; ++s)
    place[q.B[s]] = ns+s;

    typedef Eigen::Matrix<T,Eigen::Dynamic,Eigen::Dynamic> matT;
    matT FF[2];
    for(int v=0; v<sy; ++v)
    FF[v] = matT::Zero(nt,nt);

    for(int v=0; v<sy; ++v)
    {
    matT &F = FF[v];
    // the entry of the next cell in the column of this one, and of the last one in the column of this one
    const std::vector<cplx> &nx1 = sy==2 && v==0 ? Bx : Ax, &ny1 = sy==2 && v==0 ? By : Ay, &nx0 = v==0 ? Ax : Bx, &ny0 = v==0 ? Ay : By;
        for(int s=0; s<ns; ++s)
        {
        const int c = q.S[s], i = c/Ny, j = c%Ny;
        F(s,s) += T(D[c]);

        auto put = [&](int d, cplx v)
        {
            const int r = v==cplx(0.0,0.0) ? -1 : place[d];
            // a pair inside S comes twice: once from each cell
            if(r>s)
            F(r,s) += T(v);
        };
        if(i+1<Nx)
        put(c+Ny,nx1[c]);
        if(i>0)
        put(c-Ny,nx0[c-Ny]);
        if(j+1<Ny)
        put(c+1,ny1[c]);
        if(j>0)
        put(c-1,ny0[c-1]);
        }
    }

    for(int h=0; h<2; ++h)
    {
    const int k = h==0 ? c0 : c1;
        if(k<0)
        continue;
    const std::vector<int> &B = tree[k].B;
    std::vector<T> &V = h==0 ? U0 : U1;
    const int nk = int(B.size());
    // the cells lie in runs along the lines: pieces of columns, and of rows where the order of the two is the other one
    std::vector<int> r(nk), run;
        for(int s=0; s<nk; ++s)
        {
        r[s] = place[B[s]];
        if(s==0 || r[s]!=r[s-1]+1)
        run.push_back(s);
        }
    run.push_back(nk);
        for(size_t u=0; u+1<run.size(); ++u)
        for(size_t w=u; w+1<run.size(); ++w)
        {
        const int a0 = run[w], na = run[w+1]-a0;
        const bool col = r[a0]>=r[run[u]];
            for(int v=0; v<sy; ++v)
            for(int b=run[u]; b<run[u+1]; ++b)
            {
            const int s = w==u ? b-a0 : 0;
            Eigen::Map<const Eigen::Matrix<T,Eigen::Dynamic,1>> x(&V[(size_t(v)*nk+b)*nk+a0+s],na-s);
                // below the diagonal; turned over it is the entry of the other matrix
                if(col)
                FF[v].col(r[b]).segment(r[a0]+s,na-s) += x;
                else
                FF[sy-1-v].row(r[b]).segment(r[a0]+s,na-s) += x.transpose();
            }
        }
    V = std::vector<T>();
    }

    for(int s=0; s<ns; ++s)
    place[q.S[s]] = -1;
    for(int s=0; s<nb; ++s)
    place[q.B[s]] = -1;

    // LDL^T of the first ns columns in blocks. F, G: the matrix and its transpose, without a current the same
    const int bs = 48;
    matT &F = FF[0], &G = FF[sy-1];
    for(int k=0; k<ns; k+=bs)
    {
    const int kb = std::min(bs,ns-k), rest = nt-k-kb;

        for(int c=k; c<k+kb; ++c)
        {
        const T d = T(1.0)/F(c,c);
            // the rest of the diagonal block
            for(int e=c+1; e<k+kb; ++e)
            {
            const T f = G(e,c)*d, g = F(e,c)*d;
            F.col(e).segment(e,k+kb-e).noalias() -= f*F.col(c).segment(e,k+kb-e);
            if(sy==2)
            G.col(e).segment(e,k+kb-e).noalias() -= g*G.col(c).segment(e,k+kb-e);
            }
            for(int v=0; v<sy; ++v)
            {
            FF[v].col(c).segment(c+1,k+kb-c-1) *= d;
            FF[v](c,c) = d;
            }
        }

        if(rest>0)
        {
        matT W[2];
            for(int v=0; v<sy; ++v)
            {
            auto P = FF[v].block(k+kb,k,rest,kb);
            // P <- P R^-T : W = L D, then L = W D^-1
            FF[sy-1-v].block(k,k,kb,kb).template triangularView<Eigen::UnitLower>().transpose().template solveInPlace<Eigen::OnTheRight>(P);
            W[v] = P;
                for(int c=0; c<kb; ++c)
                P.col(c) *= F(k+c,k+c);
            }
            // the lower triangle of the rest
            const int tb = 96;
            for(int v=0; v<sy; ++v)
            for(int c=0; c<rest; c+=tb)
            {
            const int cb = std::min(tb,rest-c);
            FF[v].block(k+kb+c,k+kb+c,rest-c,cb).noalias() -= FF[v].block(k+kb+c,k,rest-c,kb)*W[sy-1-v].block(c,0,cb,kb).transpose();
            }
        }
    }

    std::vector<T> &L = q.factors(T());
    L.resize(size_t(nt)*ns*sy);
    U.resize(size_t(nb)*nb*sy);
    for(int v=0; v<sy; ++v)
    {
    for(int c=0; c<ns; ++c)
    std::copy(FF[v].col(c).data(),FF[v].col(c).data()+nt,&L[(size_t(v)*ns+c)*nt]);

    for(int c=0; c<nb; ++c)
    std::copy(FF[v].col(ns+c).data()+ns,FF[v].col(ns+c).data()+nt,&U[(size_t(v)*nb+c)*nb]);
    }
}

// b[cell][right-hand side]; the fronts lie in the order of the elimination
template<class T> void seastate_mildslope::substitute(std::vector<T> &b, int nr) const
{
    typedef Eigen::Matrix<T,Eigen::Dynamic,Eigen::Dynamic> matT;

    for(size_t m=0; m<own.size(); ++m)
    {
    const front &q = tree[own[m]];
    const int ns = int(q.S.size()), nb = int(q.B.size()), nt = ns+nb;
        if(team!=nullptr)
        up_recv(b,nr,own[m]);
        if(ns==0)
        continue;
    Eigen::Map<const matT> L(q.factors(T()).data(),nt,ns);
    matT X(ns,nr);
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        X(s,r) = b[size_t(q.S[s])*nr+r];
    L.topRows(ns).template triangularView<Eigen::UnitLower>().solveInPlace(X);
        if(nb>0)
        {
        const matT Y = L.bottomRows(nb)*X;
            for(int s=0; s<nb; ++s)
            for(int r=0; r<nr; ++r)
            b[size_t(q.B[s])*nr+r] -= Y(s,r);
        }
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        b[size_t(q.S[s])*nr+r] = X(s,r)*L(s,s);
    }
    up_send(b,nr);

    // back: a part gets the values around it from the front above
    if(team!=nullptr && entry>=0 && tree[entry].owner!=above)
    {
    const std::vector<int> &B = tree[entry].B;
    std::vector<T> v(B.size()*nr);
    team->recv(v.data(),v.size()*sizeof(T),above);
        for(size_t s=0; s<B.size(); ++s)
        std::copy(&v[s*nr],&v[s*nr]+nr,&b[size_t(B[s])*nr]);
    }
    auto down = [&](const front &q)
    {
        if(team!=nullptr)
        for(int k : {q.c0,q.c1})
        if(k>=0 && tree[k].owner!=q.owner)
        {
        const std::vector<int> &B = tree[k].B;
        std::vector<T> v(B.size()*nr);
            for(size_t s=0; s<B.size(); ++s)
            std::copy(&b[size_t(B[s])*nr],&b[size_t(B[s])*nr]+nr,&v[s*nr]);
        team->send(v.data(),v.size()*sizeof(T),tree[k].owner);
        }
    };

    for(size_t m=own.size(); m-->0;)
    {
    const front &q = tree[own[m]];
    const int ns = int(q.S.size()), nb = int(q.B.size()), nt = ns+nb;
        if(ns==0)
        {
        down(q);
        continue;
        }
    Eigen::Map<const matT> L(q.factors(T()).data()+(Uc.empty() ? 0 : size_t(nt)*ns),nt,ns);
    matT X(ns,nr);
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        X(s,r) = b[size_t(q.S[s])*nr+r];
        if(nb>0)
        {
        matT Y(nb,nr);
            for(int s=0; s<nb; ++s)
            for(int r=0; r<nr; ++r)
            Y(s,r) = b[size_t(q.B[s])*nr+r];
        X.noalias() -= L.bottomRows(nb).transpose()*Y;
        }
    L.topRows(ns).template triangularView<Eigen::UnitLower>().transpose().solveInPlace(X);
        for(int s=0; s<ns; ++s)
        for(int r=0; r<nr; ++r)
        b[size_t(q.S[s])*nr+r] = X(s,r);
    down(q);
    }
}

// what the cells of a part add to those around it (the values of b there: its share) goes to the front above
template<class T> void seastate_mildslope::up_recv(std::vector<T> &b, int nr, int n) const
{
    for(int k : {tree[n].c0,tree[n].c1})
    if(k>=0 && tree[k].owner!=tree[n].owner)
    {
    const std::vector<int> &B = tree[k].B;
    std::vector<T> v(B.size()*nr);
    team->recv(v.data(),v.size()*sizeof(T),tree[k].owner);
        for(size_t s=0; s<B.size(); ++s)
        for(int r=0; r<nr; ++r)
        b[size_t(B[s])*nr+r] += v[s*nr+r];
    }
}

template<class T> void seastate_mildslope::up_send(std::vector<T> &b, int nr) const
{
    if(team==nullptr || entry<0 || above==team->rank)
    return;

    const std::vector<int> &B = tree[entry].B;
    std::vector<T> v(B.size()*nr);
        for(size_t s=0; s<B.size(); ++s)
        for(int r=0; r<nr; ++r)
        {
        v[s*nr+r] = b[size_t(B[s])*nr+r];
        b[size_t(B[s])*nr+r] = T(0.0);
        }
    team->send(v.data(),v.size()*sizeof(T),above);
}

// the shares alone, without elimination
template<class T> void seastate_mildslope::up(std::vector<T> &b, int nr) const
{
    if(team==nullptr)
    return;
    for(int n : own)
    up_recv(b,nr,n);
    up_send(b,nr);
}

// y = A x. The cells of a part: with their neighbours in the same line and above, and what they give to those (up). all: x is
// known everywhere, all neighbours
void seastate_mildslope::apply(const std::vector<cplx> &x, std::vector<cplx> &y, int nr, bool all) const
{
    y.assign(x.size(),cplx(0.0,0.0));
    const std::vector<cplx> &rx = Uc.empty() ? Ax : Bx, &ry = Uc.empty() ? Ay : By;

    if(team!=nullptr)
    {
        for(const auto &q : mine)
        for(int i=q[0]; i<=q[1]; ++i)
        for(int j=q[2]; j<=q[3]; ++j)
        {
        const size_t c = size_t(i)*Ny+j;
            if(!wet[c])
            continue;
            for(int r=0; r<nr; ++r)
            y[c*nr+r] += D[c]*x[c*nr+r];
            for(int u=0; u<4; ++u)
            {
                if((u==0 && i+1>=Nx) || (u==1 && i<1) || (u==2 && j+1>=Ny) || (u==3 && j<1))
                continue;
            const size_t n = u==0 ? c+Ny : (u==1 ? c-Ny : (u==2 ? c+1 : c-1));
            const cplx v = u==0 ? Ax[c] : (u==1 ? rx[n] : (u==2 ? Ay[c] : ry[n]));
                if(v==cplx(0.0,0.0) || (!all && lev[n]<lev[c]))
                continue;
                for(int r=0; r<nr; ++r)
                y[c*nr+r] += v*x[n*nr+r];
            const cplx w = u==0 ? rx[c] : (u==1 ? Ax[n] : (u==2 ? ry[c] : Ay[n]));
                if(!all && lev[n]>lev[c])
                for(int r=0; r<nr; ++r)
                y[n*nr+r] += w*x[c*nr+r];
            }
        }
        return;
    }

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
        y[(c+Ny)*nr+r] += rx[c]*x[c*nr+r];
        }
        if(j+1<Ny && Ay[c]!=cplx(0.0,0.0))
        for(int r=0; r<nr; ++r)
        {
        y[c*nr+r] += Ay[c]*x[(c+1)*nr+r];
        y[(c+1)*nr+r] += ry[c]*x[c*nr+r];
        }
    }
}

// the scattered waves of a coast without an end, the same in every row j but for the phase e of the incident waves from row to
// row: a line of cells, tridiagonal, with pivoting
std::vector<seastate_mildslope::cplx> seastate_mildslope::profile(int j, int nr, const std::vector<cplx> &b, const std::vector<cplx> &e) const
{
    const cplx zero(0.0,0.0);
    const std::vector<cplx> &rx = Uc.empty() ? Ax : Bx, &ry = Uc.empty() ? Ay : By;
    std::vector<cplx> u(size_t(Nx)*nr,zero), l(Nx), d(Nx), r(Nx), q(Nx), v(Nx);
    for(int n=0; n<nr; ++n)
    {
        for(int i=0; i<Nx; ++i)
        {
        const size_t c = size_t(i)*Ny+j;
        l[i] = i>0 && wet[c] ? rx[c-Ny] : zero;
        r[i] = wet[c] ? Ax[c] : zero;
        d[i] = wet[c] ? D[c]+Ay[c]*e[n]+ry[c-1]/e[n] : cplx(1.0,0.0);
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

// A x = b by the factors in T and the refinement; false: they are not good enough
template<class T> bool seastate_mildslope::refine(const std::vector<cplx> &b, std::vector<cplx> &x, int nr)
{
    auto cells = [&](auto &&f)
    {
        for(const auto &q : mine)
        for(int i=q[0]; i<=q[1]; ++i)
        for(size_t n=(size_t(i)*Ny+q[2])*nr; n<(size_t(i)*Ny+q[3]+1)*nr; ++n)
        f(n);
    };
    const std::vector<int> &B = tree[own.back()].B;     // the cells around a part, on other ranks
    const bool dbl = sizeof(T)==sizeof(cplx);
    std::vector<T> z(b.size(),T(0.0)), U;
    std::vector<cplx> y;
    x.assign(b.size(),cplx(0.0,0.0));
    cells([&](size_t n) {z[n] = T(b[n]);});

    factor(own.back(),U);
        if(team!=nullptr && above!=team->rank)
        team->send(U.data(),U.size()*sizeof(T),above);
    U = std::vector<T>();

    double r2 = 0.0, b2 = 0.0, last = 0.0;
    bool ok = false;
        for(int it=0; it<8; ++it)
        {
        substitute(z,nr);
        cells([&](size_t n) {x[n] += cplx(z[n]);});
            for(int c : B)
            for(int r=0; r<nr; ++r)
            x[size_t(c)*nr+r] += cplx(z[size_t(c)*nr+r]);
        apply(x,y,nr);
        r2 = b2 = 0.0;
        cells([&](size_t n)
        {
            z[n] = T(b[n]-y[n]);
            b2 += std::norm(b[n]);
        });
            for(int c : B)
            for(int r=0; r<nr; ++r)
            z[size_t(c)*nr+r] = T(-y[size_t(c)*nr+r]);
        up(z,nr);
        cells([&](size_t n) {r2 += double(std::norm(z[n]));});
            if(team!=nullptr)
            {
            double v[2] = {r2,b2};
            team->sum(v,2);
            r2 = v[0];
            b2 = v[1];
            }
        ok = r2<=4.0e-10*b2;
            // at least a digit per step, else it is not worth it, or does not come to an end
            if(ok || !(it==0 ? r2<0.01*b2 : r2<0.01*last))
            break;
        last = r2;
        }
    residual = b2>0.0 ? std::sqrt(r2/b2) : 0.0;
        for(int n : own)
        tree[n].factors(T()) = std::vector<T>();
    return ok || dbl;
}

void seastate_mildslope::solve(double f, const std::vector<double> &th, std::vector<std::vector<float>> &K2,
                               std::vector<std::vector<float>> &jx, std::vector<std::vector<float>> &jy)
{
    const auto t0 = std::chrono::steady_clock::now();
    const double om = 2.0*pi*f, hc = std::pow(om*dx/(0.5*pi),2.0)/grav;
    const int nr = int(th.size());
    const size_t nc = H.size();
    const cplx I(0.0,1.0), zero(0.0,0.0);

    // the tree depends on land and water only
    if(root==-2)
    {
    root = dissect(0,Nx-1,0,Ny-1);
        if(root>=0)
        share(root,0,team==nullptr ? 1 : team->size);
    std::sort(own.begin(),own.end());
        if(team!=nullptr)
        {
        std::vector<int> par(tree.size(),-1);
        lev.assign(nc,-1);
            for(size_t n=0; n<tree.size(); ++n)
            {
                for(int k : {tree[n].c0,tree[n].c1})
                if(k>=0)
                par[k] = int(n);
                for(int c : tree[n].S)
                lev[c] = int(n);
            }
        entry = own.empty() ? -1 : own.back();
        above = entry<0 || par[entry]<0 ? team->rank : tree[par[entry]].owner;
        }
    place.assign(nc,-1);
    }

    // of the incident waves
    double k0 = seastate_wavenumber(om,h0), a0 = ccg(om,k0,h0)/flux(k0,dx), s0 = scheme(k0,dx);
    const bool cur = !Uc.empty();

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
    // with a current: from the linear wave number k at rest and the ratio am of the wave number of high waves to it, the
    // intrinsic frequency, the phase A = sigma U/(c cg) and k = |kw + A|, the length kw of the waves with the current; the
    // current taken, less where it would stop the waves, or where the cells do not hold them, and there the loss rate w
    struct flow {double sig, ax, ay, kw, u, v, w;};
    auto carried = [&](double h, double am, double u, double v, double t, double &k, double &a)
    {
        const double c = std::cos(t), s = std::sin(t), un = u*c+v*s, kl = k;
        flow o{om,0.0,0.0,0.0,0.0,0.0,0.0};
        auto take = [&](double p)
        {
            double q = kl, cg = 0.0;
            if(!seastate_on_current(om,h,p*un,q,cg))
            return false;
        const double sig = om-q*p*un, cc = sig/q*cg/am;
        const double ax = sig*p*u/cc, ay = sig*p*v/cc, kn = std::hypot(am*q*c+ax,am*q*s+ay);
            if(kn*dx>0.5*pi && p>0.0)
            return false;
        o = {sig,ax,ay,am*q,p*u,p*v,0.5*sig*(1.0-p)};
        k = kn;
        a = cc/flux(kn,dx);
        return true;
        };
        if(!take(1.0))
        {
        double lo = 0.0, hi = 1.0;
        take(0.0);
            for(int it=0; it<8; ++it)
            {
            const double p = 0.5*(lo+hi);
            (take(p) ? lo : hi) = p;
            }
        }
        return o;
    };
    flow in0{om,0.0,0.0,k0,0.0,0.0,0.0};
    std::vector<flow> fl;
    if(cur)
    {
    in0 = carried(h0,1.0,cu0[0],cu0[1],cu0[2],k0,a0);
    s0 = scheme(k0,dx);
    fl.assign(nc,flow{om,0.0,0.0,0.0,0.0,0.0,0.0});
    }
    const cplx px0 = std::exp(I*(in0.ax*dx)), py0 = std::exp(I*(in0.ay*dx));
    // the phase from the cell c to its neighbour n in the direction di,dj
    auto link = [&](size_t c, size_t n, int di, int dj) {return std::exp(I*(0.5*dx*(di*(fl[c].ax+fl[n].ax)+dj*(fl[c].ay+fl[n].ay))));};

    // the cells of this rank, and the lines of the profiles at the sides
    std::vector<std::array<int,4>> part = mine;
        if(team!=nullptr && low)
        part.push_back({0,Nx-1,pml+ramp/2,pml+ramp/2});
        if(team!=nullptr && high)
        part.push_back({0,Nx-1,Ny-1-pml-ramp/2,Ny-1-pml-ramp/2});
    for(const auto &q : part)
    for(int i=std::max(q[0]-1,0); i<=std::min(q[1]+1,Nx-1); ++i)
    for(size_t c=size_t(i)*Ny+std::max(q[2]-1,0); c<=size_t(i)*Ny+std::min(q[3]+1,Ny-1); ++c)
    if(wet[c] && !(k[c]>0.0))
    {
    const double h = std::max(H[c],hc);
    const double A = Asea.empty() ? 0.0 : std::min(double(Asea[c]),0.4*h);
        if(h==h0 && A==0.0 && !cur)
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
        if(cur)
        {
        const double am = k[c]/kl;
        k[c] = kl;
        fl[c] = carried(h,am,Uc[c],Vc[c],Tc[c],k[c],a[c]);
        s2[c] = scheme(k[c],dx);
        continue;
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
    const double an = in0.ax*ct[r]+in0.ay*st[r];
    double q = cur ? std::sqrt(k0*k0-in0.ax*in0.ax-in0.ay*in0.ay+an*an)-an : k0;
        for(int it=0; it<20; ++it)
        {
        const double u = 0.5*dx*(q*ct[r]+in0.ax), v = 0.5*dx*(q*st[r]+in0.ay);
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
        if(!(hshore>0.0) || (!sol.empty() && sol[size_t(i)*Ny+j]))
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
        if(!(hshore>0.0) || (!sol.empty() && sol[size_t(i)*Ny+j]))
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
    Bx.assign(cur ? nc : 0,zero);
    By = Bx;
    std::vector<cplx> b(nc*nr,zero);

    // the scattered waves: the operator on them = minus the operator on the incident waves, less that of the depth h0
    // without land, which they satisfy
    std::vector<char> done(team==nullptr ? 0 : nc,0);
    for(const auto &pa : part)
    for(int i=pa[0]; i<=pa[1]; ++i)
    for(int j=pa[2]; j<=pa[3]; ++j)
    {
    const size_t c = size_t(i)*Ny+j;
        if(!wet[c])
        continue;
        if(team!=nullptr)
        {
        if(done[c])
        continue;
        done[c] = 1;
        }

    D[c] += s2[c]*a[c]*vol[c]*dx*dx*sx[2*i+1]*sy[2*j+1];
    const double e = (s2[c]*a[c]*vol[c]-s0*a0)*dx*dx;
        if(e!=0.0)
        for(int r=0; r<nr; ++r)
        b[c*nr+r] -= e*inc(i,j,r);

        // the losses: breaking of the sea and friction at the bed
        double w = W.empty() ? 0.0 : double(W[c]);
        if(cfr>0.0)
        {
        const double q = cur ? fl[c].sig/std::sinh(std::min(fl[c].kw*H[c],30.0)) : om/std::sinh(std::min(k[c]*H[c],30.0));
        w += cfr/(grav*grav)*q*q;
        }
        // what the current stops breaks there
        if(cur)
        w += fl[c].w;
        if(w>0.0)
        {
        const cplx q = I*((cur ? fl[c].sig : om)*w*double(vol[c])*dx*dx);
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
                if(cur)
                {
                const cplx ph = link(c,n,di,dj), p0 = q==0 ? px0 : (q==1 ? std::conj(px0) : (q==2 ? py0 : std::conj(py0)));
                const size_t t = q==0 || q==2 ? c : n;
                std::vector<cplx> &to = q<2 ? (q==0 ? Ax : Bx) : (q==2 ? Ay : By), &fro = q<2 ? (q==0 ? Bx : Ax) : (q==2 ? By : Ay);
                to[t] = v*ph;
                fro[t] = v*std::conj(ph);
                const cplx f = af*ph-a0*p0;
                    if(af!=a0 || ph!=p0)
                    for(int r=0; r<nr; ++r)
                    b[c*nr+r] -= (f*inc(i+di,j+dj,r)-(af-a0)*inc(i,j,r))*tang;
                continue;
                }
            if(q==0)
            Ax[c] = v;
            if(q==2)
            Ay[c] = v;
            if(team!=nullptr && q==1)
            Ax[n] = v;
            if(team!=nullptr && q==3)
            Ay[n] = v;
            if(af!=a0)
            for(int r=0; r<nr; ++r)
            b[c*nr+r] -= (af-a0)*tang*(inc(i+di,j+dj,r)-inc(i,j,r));
            continue;
            }

        const double R = w>=0.0f ? double(w) : (cut ? 1.0 : land(i,j,di,dj));
        const cplx g = I*k[c]*((1.0-R)/(1.0+R))*open*dx*a[c];
        D[c] += g*tang;
        const cplx p0 = q==0 ? px0 : (q==1 ? std::conj(px0) : (q==2 ? py0 : std::conj(py0)));
            for(int r=0; r<nr; ++r)
            b[c*nr+r] -= (g*inc(i,j,r) - a0*((cur ? p0*inc(i+di,j+dj,r) : inc(i+di,j+dj,r))-inc(i,j,r)))*tang;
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
    apply(back,y,nr,true);
        for(int i=0; i<Nx; ++i)
        for(int j=0; j<Ny; ++j)
        for(int r=0; r<nr; ++r)
        {
        const size_t n = (size_t(i)*Ny+j)*nr+r;
        b[n] = (low && j<m) || (high && j>=Ny-m) ? zero : b[n]-y[n];
        }
    }

    unknowns = 0;
    for(char w : wet)
    unknowns += w;

    // the factors in single precision, half the work and the memory, the residual of the refinement in double precision. Without
    // pivoting a part of the domain close to a resonance of its own can take the digits: then all in double precision
    std::vector<cplx> x;
    if(root>=0 && !own.empty())
    {
    doubles = 0;
        if(!refine<cplf>(b,x,nr))
        {
        doubles = 1;
        refine<cplx>(b,x,nr);
        }
    }
    else
    x.assign(b.size(),zero);

    for(size_t n=0; n<back.size(); ++n)
    x[n] += back[n];

    // the whole wave: |phi|^2 and its energy flux; a part its own cells, the others 0
    K2.assign(nr,std::vector<float>(size_t(nx)*ny,0.0f));
    jx = K2;
    jy = K2;

    // the differences to the neighbours: the cells next to a line of the parts give their value to it
    std::vector<cplf> gx, gy;
        if(team!=nullptr)
        {
        gx.assign(b.size(),cplf(0.0f,0.0f));
        gy = gx;
            for(const auto &q : mine)
            for(int i=q[0]; i<=q[1]; ++i)
            for(int j=q[2]; j<=q[3]; ++j)
            {
            const size_t c = size_t(i)*Ny+j;
                if(!wet[c])
                continue;
                for(int u=0; u<4; ++u)
                {
                    if((u==0 && i+1>=Nx) || (u==1 && i<1) || (u==2 && j+1>=Ny) || (u==3 && j<1))
                    continue;
                const size_t n = u==0 ? c+Ny : (u==1 ? c-Ny : (u==2 ? c+1 : c-1));
                    if(!wet[n] || lev[n]<lev[c])
                    continue;
                std::vector<cplf> &g = u<2 ? gx : gy;
                const float s = u==0 || u==2 ? 1.0f : -1.0f;
                    if(cur)
                    {
                    const cplx ph = link(c,n,u==0 ? 1 : (u==1 ? -1 : 0),u==2 ? 1 : (u==3 ? -1 : 0));
                        for(int r=0; r<nr; ++r)
                        {
                        g[c*nr+r] += s*cplf(ph*x[n*nr+r]);
                        if(lev[n]>lev[c])
                        g[n*nr+r] -= s*cplf(std::conj(ph)*x[c*nr+r]);
                        }
                    continue;
                    }
                    for(int r=0; r<nr; ++r)
                    g[c*nr+r] += s*cplf(x[n*nr+r]);
                    if(lev[n]>lev[c])
                    for(int r=0; r<nr; ++r)
                    g[n*nr+r] -= s*cplf(x[c*nr+r]);
                }
            }
        up(gx,nr);
        up(gy,nr);
        }

    for(const auto &q : mine)
    for(int i=std::max(q[0],m); i<=std::min(q[1],m+nx-1); ++i)
    for(int j=std::max(q[2],m); j<=std::min(q[3],m+ny-1); ++j)
    {
    const size_t c = size_t(i)*Ny+j, o = size_t(i-m)*ny+(j-m);
        if(!wet[c])
        continue;
    const double kd = k[c]*flux(k[c],dx);
        // with a current: the energy of the surface elevation, sigma phi/g, of the waves as they are here, and the direction of
        // their wave number: for one wave of any direction t the length is that of |k t + A| = k[c]
        if(cur)
        {
        const flow &w = fl[c];
        const double f0 = 2.0*dx*flux(k[c],dx), f1 = dx*flux(k0,dx);
        cplx ph[4];
            for(int u=0; u<4; ++u)
            {
            const int di = u==0 ? 1 : (u==1 ? -1 : 0), dj = u==2 ? 1 : (u==3 ? -1 : 0);
            const size_t n = size_t(i+di)*Ny+(j+dj);
            ph[u] = wet[n] ? link(c,n,di,dj) : zero;
            }
            for(int r=0; r<nr; ++r)
            {
            auto at = [&](int u, int v, const cplx &q) {const size_t n = size_t(u)*Ny+v; return q==zero ? zero : q*(team==nullptr ? x[n*nr+r]+inc(u,v,r) : inc(u,v,r));};
            const cplx p = x[c*nr+r]+inc(i,j,r);
            cplx gp = at(i+1,j,ph[0])-at(i-1,j,ph[1]), gq = at(i,j+1,ph[2])-at(i,j-1,ph[3]);
                if(team!=nullptr)
                {
                gp += cplx(gx[c*nr+r]);
                gq += cplx(gy[c*nr+r]);
                }
            gp /= f0;
            gq /= f0;
            const double e = std::norm(p), s0 = om+in0.u*(in0.ax-std::sin((k0*ct[r]+in0.ax)*dx)/f1)+in0.v*(in0.ay-std::sin((k0*st[r]+in0.ay)*dx)/f1);
            const double kx = (std::conj(p)*gp).imag()-w.ax*e, ky = (std::conj(p)*gq).imag()-w.ay*e, kk = std::max(std::hypot(kx,ky),1.0e-30);
            const double an = (w.ax*kx+w.ay*ky)/kk, kn = std::sqrt(std::max(k[c]*k[c]-w.ax*w.ax-w.ay*w.ay+an*an,0.0))-an;
            const double g = std::max(std::max(e*std::max(kn,0.1*w.kw),kk),1.0e-12*w.kw);
            K2[r][o] = float(std::norm((om+w.u*w.ax+w.v*w.ay)*p+I*(w.u*gp+w.v*gq))/(s0*s0));
            jx[r][o] = float(kx/g);
            jy[r][o] = float(ky/g);
            }
        continue;
        }
        for(int r=0; r<nr; ++r)
        {
        auto phi = [&](int u, int v) {const size_t n = size_t(u)*Ny+v; return wet[n] ? x[n*nr+r]+inc(u,v,r) : zero;};
        auto in = [&](int u, int v) {return wet[size_t(u)*Ny+v] ? inc(u,v,r) : zero;};
        const cplx p = phi(i,j);
        const double e = std::norm(p);
        const cplx px = team==nullptr ? phi(i+1,j)-phi(i-1,j) : cplx(gx[c*nr+r])+in(i+1,j)-in(i-1,j);
        const cplx py = team==nullptr ? phi(i,j+1)-phi(i,j-1) : cplx(gy[c*nr+r])+in(i,j+1)-in(i,j-1);
        const double fx = (std::conj(p)*px).imag()/(2.0*dx*kd);
        const double fy = (std::conj(p)*py).imag()/(2.0*dx*kd);
        const double g = std::max(std::max(e,std::hypot(fx,fy)),1.0e-12);
        K2[r][o] = float(e);
        jx[r][o] = float(fx/g);
        jy[r][o] = float(fy/g);
        }
    }

    seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
}
