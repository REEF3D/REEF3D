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

#include"pic_air.h"
#include"pic_f.h"
#include"lexer.h"
#include"ghostcell.h"
#include<mpi.h>
#include<cmath>
#include<cstdint>
#include<algorithm>
#include<iostream>

bool pic_air::use(lexer *p)
{
    return p->F81==1 && p->A570>0;
}

void pic_air::keep(lexer *p)
{
    if(ra_in>0.0)
    return;

    ra_in=p->W3;
    nu_in=p->W4;
}

pic_air::pic_air(lexer *p, ghostcell *pgc, double dx, const double *lo, const double *hi)
{
    two = p->j_dir==0;
    x0=lo[0]; y0=lo[1]; z0=lo[2];

    // cells of the basic grid, larger where that makes more than two million of them
    double d = dx;
    auto num = [&](int c) { return std::max(1,int(std::lround((hi[c]-lo[c])/d))); };
    while(double(num(0))*(two ? 1 : num(1))*num(2)>2.0e6)
    d *= 1.25;

    nx=num(0);
    ny=two ? 1 : num(1);
    nz=num(2);
    h[0]=(hi[0]-lo[0])/nx;
    h[1]=(hi[1]-lo[1])/ny;
    h[2]=(hi[2]-lo[2])/nz;

    for(auto &v : ua)
    v.assign(size_t(nx)*ny*nz,0.0);

    ra=ra_in;
    rw=p->W1;
    nu=nu_in;
    sigma=p->W5>0.0 ? p->W5 : 0.0728;
    moved=false;

    wind_ini(p);

    if(p->mpirank==0)
    std::cout<<"PIC spray in the air: wind "<<p->A571_u<<" m/s at 10 m, u* "<<ustar<<" m/s, air "<<ra<<" kg/m3 on "<<nx<<" x "<<ny<<" x "<<nz<<" cells of "<<d<<" m"<<std::endl;
}

// the log profile over the still water with the drag coefficients of wind_f
void pic_air::wind_ini(lexer *p)
{
    const double U = p->A571_u;
    double Cd = 0.001*(0.75+0.067*std::min(U,41.0));

    if(p->A570==2)
    Cd = U<7.5 ? 1.2875e-3 : 0.001*(0.8+0.065*U);
    if(p->A570==3)
    Cd = 0.001*(0.63+0.066*U);
    if(p->A570==4)
    Cd = 0.001*(0.55+2.97*(U/31.5)-1.49*(U/31.5)*(U/31.5));

    ustar = std::sqrt(Cd)*U;
    rough = 10.0*std::exp(-0.41/std::sqrt(Cd));
    still = p->phimean;
    cw = std::cos(p->A571_dir*(PI/180.0));
    sw = two ? 0.0 : std::sin(p->A571_dir*(PI/180.0));

    wind.resize(nz);
    for(int k=0; k<nz; ++k)
    {
        const double z = z0+(k+0.5)*h[2]-still;
        wind[k] = z>rough ? ustar/0.41*std::log(z/rough) : 0.0;
    }
}

// the cells around a point and their weights
int pic_air::stencil(const double *x, int *c, double *w) const
{
    const int n[3] = {nx,ny,nz};
    const double o[3] = {x0,y0,z0};
    int a[3][2];
    double f[3][2];

    for(int m=0; m<3; ++m)
    {
        const double s = (x[m]-o[m])/h[m]-0.5;
        const int i = int(std::floor(s));
        a[m][0] = std::min(std::max(i,0),n[m]-1);
        a[m][1] = std::min(std::max(i+1,0),n[m]-1);
        f[m][1] = n[m]==1 ? 0.0 : s-i;
        f[m][0] = 1.0-f[m][1];
    }

    int q=0;
    for(int i=0; i<2; ++i)
    for(int j=0; j<(ny>1 ? 2 : 1); ++j)
    for(int k=0; k<2; ++k)
    {
        c[q] = (a[0][i]*ny + a[1][j])*nz + a[2][k];
        w[q++] = f[0][i]*(ny>1 ? f[1][j] : 1.0)*f[2][k];
    }
    return q;
}

// the drag over the relative velocity [1/s]
double pic_air::rate(double d, double ur, double &we) const
{
    const double re = std::max(ur*d/nu,1.0e-6);
    const double cs = re<1000.0 ? std::max(0.44,24.0/re*(1.0+0.15*std::pow(re,0.687))) : 0.44;

    we = ra*ur*ur*d/sigma;
    return 0.75*ra/rw*cs*(1.0+0.08*std::min(we,12.0))*ur/d;
}

// numbers between 0 and 1 from the id of a particle, the same on any decomposition; n: which one
double pic_air::number(double id, int n) const
{
    uint64_t z = uint64_t(int64_t(id))+0x9e3779b97f4a7c15ull*uint64_t(n+1);
    z = (z^(z>>30))*0xbf58476d1ce4e5b9ull;
    z = (z^(z>>27))*0x94d049bb133111ebull;
    z ^= z>>31;

    return (double(z>>11)+0.5)/9007199254740992.0;
}

// the gust a drop flies in, the same for its whole flight: standard deviations of the wind over the sea 2.4, 1.9 and 1.25 u*
// along, across and up (Panofsky and Dutton 1984)
void pic_air::gust(double id, double *g) const
{
    const double a = std::sqrt(-2.0*std::log(number(id,1))), b = 2.0*PI*number(id,2);
    const double u = 2.4*ustar*a*std::cos(b), v = two ? 0.0 : 1.9*ustar*a*std::sin(b);

    g[0] = u*cw - v*sw;
    g[1] = two ? 0.0 : u*sw + v*cw;
    g[2] = 1.25*ustar*std::sqrt(-2.0*std::log(number(id,3)))*std::cos(2.0*PI*number(id,4));
}

// the size of the pieces of a particle over the largest one: number of drops with the radius to the power -2, as in the spray of
// waves that hit a seawall, so the mass below a size goes with its square
double pic_air::share(double id) const
{
    return std::max(0.05,std::sqrt(number(id,0)));
}

// the air at a drop, with its gust g
void pic_air::air(const pic_data &q, const int *c, const double *w, int m, double *v, double *g) const
{
    v[0]=v[1]=v[2]=0.0;
    for(int s=0; s<m; ++s)
    {
        const double u = wind[c[s]%nz];
        v[0] += w[s]*(ua[0][c[s]]+u*cw);
        v[1] += w[s]*(ua[1][c[s]]+u*sw);
        v[2] += w[s]*ua[2][c[s]];
    }

    gust(q.id,g);
    for(int s=0; s<3; ++s)
    v[s] += g[s];
}

bool pic_air::torn(const pic_data &q, double d, double dt, int count) const
{
    const double x[3] = {q.x,q.y,q.z};
    int c[8];
    double w[8],v[3],g[3];
    const int m = stencil(x,c,w);
    air(q,c,w,m,v,g);

    const double ur = std::sqrt((v[0]-q.u)*(v[0]-q.u)+(two ? 0.0 : (v[1]-q.v)*(v[1]-q.v))+(v[2]-q.w)*(v[2]-q.w));

    // held by the surface tension
    if(ra*ur*ur*d<12.0*sigma)
    return false;

    return number(q.id,8+count)<dt*ur/(5.0*d)*std::sqrt(ra/rw);
}

void pic_air::start(lexer *p, ghostcell *pgc, const std::vector<pic_f*> &F, double dt)
{
    const size_t n = ua[0].size();
    std::vector<double> sum(4*n,0.0);
    std::vector<std::pair<pic_data*,double>> drop;
    int c[8];
    double w[8],g[3];
    int ia=nx, ie=-1;       // the slices along x with drops

    for(pic_f *t : F)
    for(pic_data &q : t->P)
    if(q.d>0.0)
    {
        const double x[3] = {q.x,q.y,q.z};
        const int m = stencil(x,c,w);
        double v[3];
        air(q,c,w,m,v,g);

        const double ur = std::sqrt((v[0]-q.u)*(v[0]-q.u)+(v[1]-q.v)*(v[1]-q.v)+(v[2]-q.w)*(v[2]-q.w));

        if(ur>1.0e-6)
        {
        const double goal = share(q.id)*12.0*sigma/(ra*ur*ur);

        if(q.d>goal)
        q.d = goal + (q.d-goal)*std::exp(-dt*ur/(5.0*q.d)*std::sqrt(ra/rw));
        }

        double we;
        const double k = ur>1.0e-6 ? dt*rate(q.d,ur,we) : 0.0;
        const double f1 = rw*q.vol*k/(1.0+k);

        for(int s=0; s<m; ++s)
        {
            double *e = &sum[4*size_t(c[s])];
            e[0] += w[s]*f1;
            e[1] += w[s]*f1*(q.u-g[0]);
            e[2] += w[s]*f1*(q.v-g[1]);
            e[3] += w[s]*f1*(q.w-g[2]);
            ia = std::min(ia,c[s]/(ny*nz));
            ie = std::max(ie,c[s]/(ny*nz));
        }

        drop.push_back(std::make_pair(&q,k));
    }

    ia = pgc->globalimin(ia);
    ie = pgc->globalimax(ie);

    if(ie>=ia)
    {
        const size_t sl = size_t(ny)*nz;
        MPI_Allreduce(MPI_IN_PLACE,&sum[4*sl*ia],int(4*sl*(ie-ia+1)),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

        // the air and the drops to one velocity, implicit: (M + sum g) u = M u0 + sum g v
        const double mass = ra*h[0]*(two ? 1.0 : h[1])*h[2];

        for(size_t s=sl*ia; s<sl*(ie+1); ++s)
        if(sum[4*s]>0.0)
        {
            const double u = wind[s%nz], b = 1.0/(mass+sum[4*s]);
            ua[0][s] = (mass*(ua[0][s]+u*cw)+sum[4*s+1])*b - u*cw;
            ua[1][s] = (mass*(ua[1][s]+u*sw)+sum[4*s+2])*b - u*sw;
            ua[2][s] = (mass*ua[2][s]+sum[4*s+3])*b;
        }

        for(auto &e : drop)
        {
            pic_data &q = *e.first;
            const double x[3] = {q.x,q.y,q.z};
            const int m = stencil(x,c,w);
            double v[3];
            air(q,c,w,m,v,g);

            const double k = e.second, b = 1.0/(1.0+k);
            q.u = (q.u+k*v[0])*b;
            q.v = two ? 0.0 : (q.v+k*v[1])*b;
            q.w = (q.w+k*v[2])*b;
        }

        moved = true;
    }

    if(moved)
    transport(dt);
}

// du/dt + u grad(u) = div(nu grad(u - wind)): upwind, explicit, in as many steps as it needs. At the sides the wind
void pic_air::transport(double dt)
{
    const size_t n = ua[0].size();
    const int sx = ny*nz, sy = nz;
    const double l = 0.17*std::pow(h[0]*(two ? h[0] : h[1])*h[2],1.0/3.0);

    double um=0.0, big=0.0;
    for(size_t s=0; s<n; ++s)
    {
        const double u = wind[s%nz];
        const double q[3] = {std::fabs(ua[0][s]+u*cw),two ? 0.0 : std::fabs(ua[1][s]+u*sw),std::fabs(ua[2][s])};
        um = std::max(um,q[0]/h[0]+q[1]/h[1]+q[2]/h[2]);
        big = std::max(big,std::max(std::fabs(ua[0][s]),std::max(std::fabs(ua[1][s]),std::fabs(ua[2][s]))));
    }

    // died away
    if(big<1.0e-4)
    {
        for(auto &v : ua)
        std::fill(v.begin(),v.end(),0.0);
        moved=false;
        return;
    }

    const double hi = 1.0/(h[0]*h[0])+(two ? 0.0 : 1.0/(h[1]*h[1]))+1.0/(h[2]*h[2]);
    std::vector<double> ev(n);
    double em=0.0;

    for(int i=0; i<nx; ++i)
    for(int j=0; j<ny; ++j)
    for(int k=0; k<nz; ++k)
    {
        const size_t s = (size_t(i)*ny+j)*nz+k;
        double g=0.0;

        for(int c=0; c<3; ++c)
        {
        const double dx = (ua[c][i<nx-1 ? s+sx : s]-ua[c][i>0 ? s-sx : s])/(2.0*h[0]);
        const double dy = ny>1 ? (ua[c][j<ny-1 ? s+sy : s]-ua[c][j>0 ? s-sy : s])/(2.0*h[1]) : 0.0;
        const double dz = (ua[c][k<nz-1 ? s+1 : s]-ua[c][k>0 ? s-1 : s])/(2.0*h[2]);
        g += dx*dx+dy*dy+dz*dz;
        }

        const double z = std::max(0.0,z0+(k+0.5)*h[2]-still);
        ev[s] = l*l*std::sqrt(g)+0.41*ustar*z;
        em = std::max(em,ev[s]);
    }

    const int sub = std::min(200,std::max(1,int(std::ceil(dt*(um/0.5+2.0*em*hi/0.5)))));
    const double d = dt/sub;
    std::vector<double> un[3];

    for(int it=0; it<sub; ++it)
    {
    for(int c=0; c<3; ++c)
    un[c] = ua[c];

    for(int i=0; i<nx; ++i)
    for(int j=0; j<ny; ++j)
    for(int k=0; k<nz; ++k)
    {
        const size_t s = (size_t(i)*ny+j)*nz+k;
        const double u = un[0][s]+wind[k]*cw, v = un[1][s]+wind[k]*sw, w = un[2][s];

        // the change of the wind along z, for the part of it that the air carries up or down
        const double dw = k>0 && k<nz-1 ? (w>0.0 ? wind[k]-wind[k-1] : wind[k+1]-wind[k])/h[2] : 0.0;

        for(int c=0; c<3; ++c)
        {
        const std::vector<double> &f = un[c];
        const double q = f[s];
        // beyond the sides the wind, below the ground or the water and across a closed side the same
        const double W = i>0 ? f[s-sx] : 0.0, E = i<nx-1 ? f[s+sx] : 0.0;
        const double S = j>0 ? f[s-sy] : q, N = j<ny-1 ? f[s+sy] : q;
        const double B = k>0 ? f[s-1] : q, T = k<nz-1 ? f[s+1] : 0.0;

        double r = -(u>0.0 ? u*(q-W) : u*(E-q))/h[0] - (v>0.0 ? v*(q-S) : v*(N-q))/h[1] - (w>0.0 ? w*(q-B) : w*(T-q))/h[2];
        r -= c==0 ? w*dw*cw : (c==1 ? w*dw*sw : 0.0);
        r += ev[s]*((E-2.0*q+W)/(h[0]*h[0])+(N-2.0*q+S)/(h[1]*h[1])+(T-2.0*q+B)/(h[2]*h[2]));

        ua[c][s] = q+d*r;
        }
    }
    }
}
