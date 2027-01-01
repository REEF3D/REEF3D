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

// X 411 3: ship waves of SFLOW (X 10 3) with the STL hull (X 400 10) and the pressure of its weight (X 402 1): the draft that
// gives the pressure of the hull, smoothed with the depth of the hull.
//
// SFLOW takes the hull as the pressure rho g d on the water surface, d the draft. A real hull displaces the water down to its
// keel, and a wave of the wave number k feels the part at the depth z only by about exp(-k z). With the whole draft at the
// surface the ship sends out far too many short waves, and its wave drag is several times too large and does not converge
// (Ship Hydrodynamics validation 80). Here the slice of the hull at the depth z is spread over the surface with the variance
//      min(3 z^2, 2 z h - z^2),   h the depth of the water below the ship.
// The second one is exact for long waves, cosh k(h-z)/cosh kh = 1 - k^2 (2 z h - z^2)/2: squat and drawdown keep what the
// hull does to them. The first one takes over in deep water. In linear theory the wave drag is then 0.66 to 1.10 of that of
// the real hull, 0.93 on average, over fine and wall-sided hulls, depth Froude numbers of 0.4 to 0.9 and drafts of 0.1 to 0.83
// of the depth; with the whole draft at the surface it is 2.6 to 25. The displacement is the same.
//
// The spreading is a diffusion, in implicit steps along the two axes of a grid fixed to the ship (the heading turns with it;
// T/10, T the largest draft): from the lowest of six slices up, each slice joins where its variance is left. It does not go
// through land, quays and the walls of the domain: no flux there, as for the image of the hull in a wall. So it does not depend
// on the grid of the water, and the result stays as long as the hull does not heave, roll or pitch, the depth stays and no land
// comes near. The cells of every grid (level 0 on all ranks, the patches of sflow_amr) take their part of the volume with the
// quadratic B-spline weights of X 411 2 (sixdof_obj::hull_volume): the same pressure on all of them, smooth in time.
// Curvilinear grids (G 50) take the value at the cell centre; multi-block grids do not know the land and the depth (level 0 is
// one block of them): deep water without walls.

#include"6DOF_obj.h"
#include"lexer.h"
#include"slice.h"
#include"ghostcell.h"
#include<algorithm>
#include<cmath>
#include<vector>

namespace
{
    const int NS = 6;       // slices

    // quadratic B-spline: the first of three points around x (in spacings) and the weights
    inline int bspline(double x, double *w)
    {
        const double r = floor(x+0.5);
        const double s = x - r;
        w[0] = 0.5*(0.5-s)*(0.5-s);
        w[1] = 0.75-s*s;
        w[2] = 0.5*(0.5+s)*(0.5+s);
        return int(r) - 1;
    }

    // implicit diffusion of the variance v (in spacings^2) in both directions; no flux between water (m 1) and land
    void spread(std::vector<double> &f, const std::vector<unsigned char> &m, int nx, int ny, double v)
    {
        if(v<=0.0)
        return;

        const double r = 0.5*v;
        std::vector<double> c(size_t(MAX(nx,ny))*size_t(ny));

        // along the second axis
        for(int a=0; a<nx; ++a)
        {
            double *F = &f[size_t(a)*ny];
            const unsigned char *M = &m[size_t(a)*ny];
            double cp=0.0;

            for(int e=0; e<ny; ++e)
            {
            const double lo = e>0 && M[e]==1 && M[e-1]==1 ? r : 0.0;
            const double up = e<ny-1 && M[e]==1 && M[e+1]==1 ? r : 0.0;
            const double b = 1.0/(1.0 + lo + up - lo*cp);
            F[e] = (F[e] + (lo>0.0 ? lo*F[e-1] : 0.0))*b;
            c[e] = cp = up*b;
            }

            for(int e=ny-2; e>=0; --e)
            F[e] += c[e]*F[e+1];
        }

        // along the first axis, row by row
        for(int a=0; a<nx; ++a)
        {
            double *F = &f[size_t(a)*ny];
            const double *P = a>0 ? F-ny : nullptr;
            const unsigned char *M = &m[size_t(a)*ny];
            double *C = &c[size_t(a)*ny];
            const double *D = a>0 ? C-ny : nullptr;

            for(int e=0; e<ny; ++e)
            {
            const double lo = a>0 && M[e]==1 && M[e-ny]==1 ? r : 0.0;
            const double up = a<nx-1 && M[e]==1 && M[e+ny]==1 ? r : 0.0;
            const double b = 1.0/(1.0 + lo + up - (lo>0.0 ? lo*D[e] : 0.0));
            F[e] = (F[e] + (lo>0.0 ? lo*P[e] : 0.0))*b;
            C[e] = up*b;
            }
        }

        for(int a=nx-2; a>=0; --a)
        {
            double *F = &f[size_t(a)*ny];
            const double *C = &c[size_t(a)*ny];
            for(int e=0; e<ny; ++e)
            F[e] += C[e]*F[e+ny];
        }
    }
}

bool sixdof_obj::soft_draft(lexer *p)
{
    // (else X 411 3 is X 411 2; X 402 2 and 3: the draft is the shape of the rigid hull)
    return p->A10==2 && p->X10==3 && p->X400==10 && p->X402==1 && p->X411==3 && p->j_dir==1;
}

bool sixdof_obj::whole_draft(lexer *p)
{
    return volume_draft(p) || soft_draft(p);
}

// the smoothed hull at the place of the ship; every rank (the land near the ship)
void sixdof_obj::soft_build(lexer *p, ghostcell *pgc)
{
    soft_hull &S = soft;
    const double wl = p->wd;

    // the axes of the ship
    const double hx = R_(0,0), hy = R_(1,0);
    const double hn = sqrt(hx*hx + hy*hy);
    S.cs = hn>1.0e-10 ? hx/hn : 1.0;
    S.sn = hn>1.0e-10 ? hy/hn : 0.0;
    S.cx = c_(0);
    S.cy = c_(1);

    const bool hull = soft_slices(wl);

    if(S.nx==0)
    return;

    // the land near the ship: the points in a cell with water at rest, each in one cell of one rank
    const size_t np = size_t(S.nx)*S.ny;
    std::vector<unsigned char> m(np,1);

    double hw = 1.0e20;                     // the depth of the water below the ship
    double count[3] = {0.0,0.0,0.0};        // the points in water, the volume of the hull over them, times the depth

    if(p->geo_mb==0)
    {
        double x0=0.0, x1=0.0, y0=0.0, y1=0.0;
        p->geo_box(x0,x1,y0,y1);

        std::fill(m.begin(),m.end(),0);
        int ia=0, je=0;

        for(int a=0; a<S.nx; ++a)
        for(int e=0; e<S.ny; ++e)
        {
            const double ax = (S.a0+a)*S.h, ay = (S.b0+e)*S.h;
            const double x = S.cx + S.cs*ax - S.sn*ay, y = S.cy + S.sn*ax + S.cs*ay;

            if(x<x0 || x>x1 || y<y0 || y>y1)
            continue;

            if(p->geo_curv==1)
            {
            if(!p->geo_cell(x,y,ia,je))
            continue;
            }

            else
            {
            const double *XN = p->XN + marge, *YN = p->YN + marge;
            if(x<XN[0] || x>=XN[p->knox] || y<YN[0] || y>=YN[p->knoy])
            continue;
            while(x<XN[ia])
            --ia;
            while(x>=XN[ia+1])
            ++ia;
            while(y<YN[je])
            --je;
            while(y>=YN[je+1])
            ++je;
            }

            if(soft_water(p,ia,je))
            {
            const size_t k = size_t(a)*S.ny+e;
            m[k] = 1;
            count[0] += 1.0;
            count[1] += S.C[k];
            count[2] += S.C[k]*(p->wd - p->bed[(ia-p->imin)*p->jmax + (je-p->jmin)]);
            }
        }

        pgc->globalsum(count,3);

        // (in steps of T/1000: the same on any number of ranks)
        if(count[1]>0.0)
        hw = S.T*floor(1000.0*count[2]/count[1]/S.T + 0.5)/1000.0;

        if(count[0]<double(np)-0.5)
        MPI_Allreduce(MPI_IN_PLACE,m.data(),int(np),MPI_UNSIGNED_CHAR,MPI_MAX,pgc->mpi_comm);

        else
        std::fill(m.begin(),m.end(),1);
    }

    // (the same hull, depth and land)
    const bool same = !hull && hw==S.hw && m==S.land;

    if(!same)
    {
    S.land.swap(m);
    S.hw = hw;
    S.fine.clear();

    // from the lowest slice up; <z^2> = dz^2 (3 l^2 + 3 l + 1)/3 over slice l
    const double dz = S.T/double(NS);
    double var[NS+1] = {0.0};
    for(int l=0; l<NS; ++l)
    {
    const double z = (l+0.5)*dz, zz = dz*dz*(3.0*l*l+3.0*l+1.0)/3.0;
    var[l+1] = MAX(var[l],MIN(3.0*zz,2.0*z*MAX(hw,S.T)-zz)/(S.h*S.h));
    }

    S.V.assign(np,0.0);
    for(int l=NS-1; l>=0; --l)
    {
        for(size_t q=0; q<np; ++q)
        S.V[q] += S.F[l][q];

        spread(S.V,S.land,S.nx,S.ny,var[l+1]-var[l]);
    }

    S.vol = 0.0;
    for(size_t q=0; q<np; ++q)
    if(S.land[q]==1)
    S.vol += S.V[q];
    }

    // the displacement on the cells with water: a little gets lost at the edge of the land, and the curvilinear grid has the
    // values at the cell centres
    S.f = 1.0;

    if(p->geo_mb==0 && S.vol>0.0
    && (p->geo_curv==1 || std::find(S.land.begin(),S.land.end(),(unsigned char)(0))!=S.land.end()))
    {
        slice4 d(p);
        double sum=0.0;

        if(p->geo_curv!=1)
        soft_volume(p,0,p->knox,0,p->knoy,d);

        for(int ii=0; ii<p->knox; ++ii)
        for(int jj=0; jj<p->knoy; ++jj)
        if(soft_water(p,ii,jj))
        {
        const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
        sum += (p->geo_curv==1 ? soft_at(p->XC2D[q],p->YC2D[q]) : d(ii,jj))*p->cellarea(ii,jj);
        }

        sum = pgc->globalsum(sum);

        // (a hull that is half on land or has left the grid keeps its own)
        if(sum>0.8*S.vol && sum<1.2*S.vol)
        S.f = S.vol/sum;
    }
}

bool sixdof_obj::soft_water(lexer *p, int ii, int jj) const
{
    const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
    return p->flagslice4[q]>0 && p->wd - p->bed[q] > p->A244;
}

// the slices of the hull below the still water level wl on the grid in the axes of the ship; false: as they were
bool sixdof_obj::soft_slices(double wl)
{
    soft_hull &S = soft;

    if(tricount<=0)
    {
    S.nx = S.ny = 0;
    return false;
    }

    // the hull in these axes, x, y and the depth below the still water level. From the triangles of the body and its tilt
    // and heave alone: the same at every place of the ship and after a restart. Before the body has its position (set-up)
    // from the triangles as they are
    Eigen::Matrix3d Z, B;
    Z << S.cs,S.sn,0.0, -S.sn,S.cs,0.0, 0.0,0.0,1.0;
    B = Z*R_;

    auto cut = [](double a) {return floor(a*1.0e11+0.5)*1.0e-11;};
    for(int a=0; a<3; ++a)
    for(int e=0; e<3; ++e)
    B(a,e) = cut(B(a,e));
    const double z0 = cut(wl - c_(2));

    bool body = true;
    for(int n : {0,tricount/2,tricount-1})
    for(int q=0; q<3; ++q)
    {
    const Eigen::Vector3d x = R_*Eigen::Vector3d(tri_x0[n][q],tri_y0[n][q],tri_z0[n][q]) + c_;
    body = body && fabs(x(0)-tri_x[n][q]) + fabs(x(1)-tri_y[n][q]) + fabs(x(2)-tri_z[n][q]) < 1.0e-8*(1.0+fabs(x(0))+fabs(x(1)));
    }

    if(body && S.body && B==S.B && z0==S.z0 && S.num==tricount)
    return false;

    S.body = body;
    S.B = B;
    S.z0 = z0;
    S.num = tricount;
    S.nx = S.ny = 0;

    struct pt {double x,y,d;};

    auto corner = [&](int n, int q)
    {
        if(body)
        {
        const Eigen::Vector3d x = B*Eigen::Vector3d(tri_x0[n][q],tri_y0[n][q],tri_z0[n][q]);
        return pt{x(0),x(1),z0-x(2)};
        }

        const double rx = tri_x[n][q]-S.cx, ry = tri_y[n][q]-S.cy;
        return pt{S.cs*rx + S.sn*ry, -S.sn*rx + S.cs*ry, wl-tri_z[n][q]};
    };

    // the part of a triangle below the still water level
    auto wet = [&](int n, pt *g)
    {
        const pt q[3] = {corner(n,0),corner(n,1),corner(n,2)};
        int m=0;

        if(q[0].d<=0.0 && q[1].d<=0.0 && q[2].d<=0.0)
        return 0;

        for(int k=0; k<3; ++k)
        {
            const pt &A=q[k], &C=q[(k+1)%3];

            if(A.d>=0.0)
            g[m++] = A;

            if((A.d>0.0 && C.d<0.0) || (A.d<0.0 && C.d>0.0))
            {
            const double f = A.d/(A.d-C.d);
            g[m++] = {A.x+f*(C.x-A.x), A.y+f*(C.y-A.y), 0.0};
            }
        }
        return m;
    };

    pt g[6];
    double T=0.0, x0=1.0e20, x1=-1.0e20, y0=1.0e20, y1=-1.0e20;

    for(int n=0; n<tricount; ++n)
    {
        const int m = wet(n,g);
        for(int k=0; k<m; ++k)
        {
        T = MAX(T,g[k].d);
        x0 = MIN(x0,g[k].x);
        x1 = MAX(x1,g[k].x);
        y0 = MIN(y0,g[k].y);
        y1 = MAX(y1,g[k].y);
        }
    }

    if(T<=0.0 || x1<=x0 || y1<=y0)
    return true;

    // the grid: the spacing T/10 (a very long hull: 4000 points), a point at the origin of the axes; three times the largest
    // standard deviation around the hull
    const double h = MAX3(T/10.0,(x1-x0)/4000.0,(y1-y0)/4000.0);
    const double reach = 3.0*sqrt(3.0)*T;
    const double dz = T/double(NS);

    const int a0 = int(floor((x0-reach)/h)) - 2, a1 = int(ceil((x1+reach)/h)) + 3;
    const int b0 = int(floor((y0-reach)/h)) - 2, b1 = int(ceil((y1+reach)/h)) + 3;
    const int nx = a1-a0, ny = b1-b0;

    std::vector<std::vector<double>> &F = S.F;
    F.assign(NS,std::vector<double>(size_t(nx)*ny,0.0));

    // the volume of the hull in the slices: each element of its surface the column above it, with the sign of its normal
    // (outward normal down positive)
    auto put = [&](double x, double y, double d, double ar)
    {
        double wx[3], wy[3];
        const int ia = bspline(x/h,wx) - a0, ie = bspline(y/h,wy) - b0;

        for(int l=0; l<NS && d>l*dz; ++l)
        {
            const double v = ar*(l==NS-1 ? d-l*dz : MIN(d-l*dz,dz));
            for(int a=0; a<3; ++a)
            for(int e=0; e<3; ++e)
            F[l][size_t(ia+a)*ny + ie+e] += v*wx[a]*wy[e];
        }
    };

    std::vector<std::array<pt,3>> stack;
    for(int n=0; n<tricount; ++n)
    {
        const int m = wet(n,g);
        for(int k=1; k+1<m; ++k)
        stack.push_back({g[0],g[k],g[k+1]});

        while(!stack.empty())
        {
            const std::array<pt,3> t = stack.back();
            stack.pop_back();

            const double ar = -0.5*((t[1].x-t[0].x)*(t[2].y-t[0].y) - (t[2].x-t[0].x)*(t[1].y-t[0].y));
            if(ar==0.0)
            continue;

            double lm=-1.0;
            int e=0;
            for(int k=0; k<3; ++k)
            {
            const pt &A=t[k], &C=t[(k+1)%3];
            const double l = MAX(fabs(C.x-A.x),fabs(C.y-A.y));
            if(l>lm)
            {
            lm = l;
            e = k;
            }
            }

            if(lm>0.5*h)
            {
            const pt &A=t[e], &C=t[(e+1)%3], &D=t[(e+2)%3];
            const pt M = {0.5*(A.x+C.x),0.5*(A.y+C.y),0.5*(A.d+C.d)};
            stack.push_back({A,M,D});
            stack.push_back({M,C,D});
            continue;
            }

            for(int k=0; k<3; ++k)
            {
            const pt &A=t[k], &C=t[(k+1)%3], &D=t[(k+2)%3];
            put((4.0*A.x+C.x+D.x)/6.0,(4.0*A.y+C.y+D.y)/6.0,(4.0*A.d+C.d+D.d)/6.0,ar/3.0);
            }
        }
    }

    double vol=0.0;
    for(int l=0; l<NS; ++l)
    for(double v : F[l])
    vol += v;

    // (a surface with the normals inward)
    S.C.assign(size_t(nx)*ny,0.0);
    for(int l=0; l<NS; ++l)
    for(size_t q=0; q<S.C.size(); ++q)
    {
    if(vol<0.0)
    F[l][q] = -F[l][q];
    S.C[q] += F[l][q];
    }

    S.T = T;
    S.h = h;
    S.a0 = a0;
    S.b0 = b0;
    S.nx = nx;
    S.ny = ny;

    return true;
}

void sixdof_obj::soft_box(double &x0, double &x1, double &y0, double &y1) const
{
    const soft_hull &S = soft;
    if(S.nx==0)
    return;

    for(int q=0; q<4; ++q)
    {
    const double ax = (q%2==0 ? S.a0-1 : S.a0+S.nx)*S.h, ay = (q<2 ? S.b0-1 : S.b0+S.ny)*S.h;
    const double x = S.cx + S.cs*ax - S.sn*ay, y = S.cy + S.sn*ax + S.cs*ay;
    x0 = MIN(x0,x);
    x1 = MAX(x1,x);
    y0 = MIN(y0,y);
    y1 = MAX(y1,y);
    }
}

double sixdof_obj::soft_at(double x, double y) const
{
    const soft_hull &S = soft;
    if(S.nx==0)
    return 0.0;

    const double rx = x-S.cx, ry = y-S.cy;
    double wx[3], wy[3], s=0.0;
    const int ia = bspline((S.cs*rx + S.sn*ry)/S.h,wx) - S.a0, ie = bspline((-S.sn*rx + S.cs*ry)/S.h,wy) - S.b0;

    if(ia<0 || ie<0 || ia+2>=S.nx || ie+2>=S.ny)
    return 0.0;

    for(int a=0; a<3; ++a)
    for(int e=0; e<3; ++e)
    s += wx[a]*wy[e]*S.V[size_t(ia+a)*S.ny + ie+e];

    return S.f*s/(S.h*S.h);
}

void sixdof_obj::soft_volume(lexer *p, int a0, int a1, int b0, int b1, slice &d)
{
    const soft_hull &S = soft;
    if(S.nx==0 || a1<=a0 || b1<=b0)
    return;

    const double *XN = p->XN + marge, *YN = p->YN + marge;

    // the smallest cell: the points at most half of it apart
    double hc = 1.0e20;
    for(int q=a0; q<a1; ++q)
    hc = MIN(hc,XN[q+1]-XN[q]);
    for(int q=b0; q<b1; ++q)
    hc = MIN(hc,YN[q+1]-YN[q]);

    const int m = MAX(int(ceil(2.0*S.h/hc - 1.0e-6)),1);

    // m points per spacing: the field of soft_at, its volume in each of them
    const std::vector<double> *W = &S.V;
    if(m>1)
    {
        std::vector<double> &G = soft.fine[m];
        if(G.empty())
        {
            const int mx = S.nx*m, my = S.ny*m;
            std::vector<double> H(size_t(mx)*S.ny,0.0), w(size_t(3)*m);
            std::vector<int> o(m);

            for(int r=0; r<m; ++r)
            o[r] = bspline((r+0.5)/m-0.5,&w[3*r]);

            // the weights of a point sum to one over the points it goes to
            double s[3] = {0.0,0.0,0.0};
            for(int r=0; r<m; ++r)
            for(int k=0; k<3; ++k)
            s[k] += w[3*r+k];
            const double f = 1.0/(s[0]+s[1]+s[2]);

            for(int a=0; a<S.nx; ++a)
            for(int r=0; r<m; ++r)
            for(int k=0; k<3; ++k)
            {
            const int c = a+o[r]+k;
            if(c>=0 && c<S.nx)
            for(int e=0; e<S.ny; ++e)
            H[size_t(a*m+r)*S.ny+e] += f*w[3*r+k]*S.V[size_t(c)*S.ny+e];
            }

            G.assign(size_t(mx)*my,0.0);
            for(int a=0; a<mx; ++a)
            for(int e=0; e<S.ny; ++e)
            for(int r=0; r<m; ++r)
            for(int k=0; k<3; ++k)
            {
            const int c = e+o[r]+k;
            if(c>=0 && c<S.ny)
            G[size_t(a)*my+e*m+r] += f*w[3*r+k]*H[size_t(a)*S.ny+c];
            }
        }
        W = &G;
    }

    const int mx = S.nx*m, my = S.ny*m;
    const double hf = S.h/double(m);
    const double xo = (S.a0-0.5)*S.h + 0.5*hf, yo = (S.b0-0.5)*S.h + 0.5*hf;

    // the cells, one more on each side for the weights
    const double xs = XN[a0] - (XN[a0+1]-XN[a0]), xe = XN[a1] + (XN[a1]-XN[a1-1]);
    const double ys = YN[b0] - (YN[b0+1]-YN[b0]), ye = YN[b1] + (YN[b1]-YN[b1-1]);

    auto cell = [](const double *N, int q0, int q1, double x, int &q, double &s)
    {
        if(x<N[q0])
        {
        q = q0-1;
        s = (x-N[q0])/(N[q0+1]-N[q0]) + 0.5;
        return;
        }

        if(x>=N[q1])
        {
        q = q1;
        s = (x-N[q1])/(N[q1]-N[q1-1]) - 0.5;
        return;
        }

        q = MAX(MIN(q,q1-1),q0);
        while(x<N[q])
        --q;
        while(x>=N[q+1])
        ++q;
        s = (x-N[q])/(N[q+1]-N[q]) - 0.5;
    };

    int ic=a0, jc=b0;
    double s,t;

    for(int a=0; a<mx; ++a)
    {
        const double ax = xo + a*hf;
        const double lx = S.cx + S.cs*ax, ly = S.cy + S.sn*ax;
        const double *R = &(*W)[size_t(a)*my];

        // the points of this row that can reach the cells
        double e0 = -1.0e20, e1 = 1.0e20;
        auto clip = [&](double c, double k, double lo, double hi)
        {
            // lo <= c + k e <= hi
            if(fabs(k)<1.0e-14)
            {
            if(c<lo || c>hi)
            e1 = -1.0e20;
            return;
            }
            const double u = (lo-c)/k, v = (hi-c)/k;
            e0 = MAX(e0,MIN(u,v));
            e1 = MIN(e1,MAX(u,v));
        };
        clip(lx,-S.sn,xs,xe);
        clip(ly,S.cs,ys,ye);

        if(e1<e0)
        continue;

        const int k0 = int(MAX(floor((e0-yo)/hf)-1.0,0.0)), k1 = int(MIN(ceil((e1-yo)/hf)+2.0,double(my)));

        for(int e=k0; e<k1; ++e)
        if(R[e]!=0.0)
        {
            const double ay = yo + e*hf;
            const double x = lx - S.sn*ay, y = ly + S.cs*ay;

            if(x<xs || x>=xe || y<ys || y>=ye)
            continue;

            cell(XN,a0,a1,x,ic,s);
            cell(YN,b0,b1,y,jc,t);

            const double wx[3] = {0.5*(0.5-s)*(0.5-s), 0.75-s*s, 0.5*(0.5+s)*(0.5+s)};
            const double wy[3] = {0.5*(0.5-t)*(0.5-t), 0.75-t*t, 0.5*(0.5+t)*(0.5+t)};

            for(int q=MAX(0,a0-ic+1); q<MIN(3,a1-ic+1); ++q)
            {
            const int ii = ic+q-1;
            const double v = S.f*R[e]*wx[q]/(XN[ii+1]-XN[ii]);

            for(int r=MAX(0,b0-jc+1); r<MIN(3,b1-jc+1); ++r)
            d(ii,jc+r-1) += v*wy[r]/(YN[jc+r]-YN[jc+r-1]);
            }
        }
    }
}
