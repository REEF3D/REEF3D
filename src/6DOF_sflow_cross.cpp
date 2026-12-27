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
Architect: Hans Bihs
--------------------------------------------------------------------*/

// Ship waves of SFLOW (X 10 3) with X 402 3: the cross flow below the hull. The hull is rigid as with X 402 2.
//
// Water that crosses a hull (the flow round a ship that is overtaken, a drift angle, a current from the side) has to pass
// the gap below the keel and turn round the bilges. In a section of the hull the velocity potential jumps by 2 C U, U the
// speed of the water across the ship relative to the hull, C the blockage of the section; the lateral force on the hull is
// rho h d(2 C U)/dt per length, h 2 C = S + m/rho, S the area of the section and m its added mass in water of the depth h.
// The depth-averaged water below the hull has only
//
//     2 C_a = int d/(h - d) dy,
//
// d the draft: the speed-up in the gap, without the way round the bilges. That is all for a small keel clearance and little
// for a narrow section: 91 % of 2 C for a barge at h/T 1.1, 80 % at 1.5; 58 % and 26 % for sections of the Wigley hull at 75 %
// and 25 % of its beam, nothing for a sharp stem or skeg. The rest is added here.
//
// The stations s of the hull have the relative speed V_s, the mean of (q - v H)/h over the cells below the hull, q the
// discharge across the ship, v the velocity of the hull there (sway and yaw), H the water depth below it, h = H + d. With
//
//     J_s = e_s V_s,   e_s = 2 C - 2 C_a,
//
// the water gets the acceleration -dJ_s/dt spread over the beam (weight b ~ d), at a point that is at rest in the water: the
// stations move with the ship, J enters at the bow as zero and leaves at the stern, where it stays behind in the water, as the
// circulation of a slender wing does. The hull gets the reaction rho H b dJ/dt; the change of the pressure on its bottom
// comes with the water level and is in the loads (6DOF_obj_2D_squat.cpp); together they are rho h dJ/dt.
//
// The term is implicit: J belongs to the discharge after the stage. The stages (A 210 2/3) treat q + H b J as they
// treat q: J_old = a J_n + (1-a) J_s, J_n of the start of the step, J_s of the input of the stage, then
//
//     J_s = e_s V_s(q),   q = q* - H sum_s b_s (J_s - J_old,s)
//
// over the stations, a band matrix. It only adds inertia to the water, so the time step stays the same.
//
// d is the stiffness b->lid of X 402 2, the draft of the cells in the step. Mesh refinement (sflow_amr::stage_end): V from
// level 0, which has the mean of the patches, after the stage of all grids; the impulses go to the cells of every grid.
//
// The sections are those of the STL at the start, C from the potential flow in the plane of the section with a level water
// surface (finite volumes, sflow_cross_blockage), at the depths the ship meets.
//
// The semi-implicit step (A 210 11/12/13, sflow_momentum_SI::hull_cross): once per step, on the discharge at its end, a = 0; the
// faces follow the cells for the explicit part of the next step.
//
// Where X 402 2 is not on (6DOF_sflow_rigid.cpp): as X 402 1. X 400 2: the sections of the STL too.

#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include<cmath>

namespace
{
// quadratic B-splines at the stations: the first of three stations and their weights; the ends take the rest
inline int spline(const sflow_cross &c, double x, double *w)
{
    const double r = MIN(MAX((x - c.x0)/c.dx - 0.5,-0.5),double(c.n) - 0.500001);
    const int m = int(floor(r + 0.5));
    const double t = r - double(m);

    const double a = 0.5*(0.5-t)*(0.5-t), b = 0.75 - t*t, e = 0.5*(0.5+t)*(0.5+t);

    if(m==0)
    {
    w[0] = a+b;
    w[1] = e;
    w[2] = 0.0;
    return 0;
    }

    if(m==c.n-1)
    {
    w[0] = 0.0;
    w[1] = a;
    w[2] = b+e;
    return m-2;
    }

    w[0] = a;
    w[1] = b;
    w[2] = e;
    return m-1;
}

inline double at(const std::vector<double> &v, int s)
{
    return s>=0 && s<int(v.size()) ? v[s] : 0.0;
}
}

// 2 C - 2 C_a of a section in water of the depth h: d the draft of ny strips of the width dy. Unit difference of the
// potential between two verticals 2.5 h beside the hull, impermeable hull, surface and bed. Cells cut by the hull with their
// open faces, the draft linear between the strips. The equations go down the columns: a band as wide as a column.
double sflow_cross_blockage(const double *d, int ny, double dy, double h)
{
    double T = 0.0, Ca = 0.0;
    int j0 = ny, j1 = 0;

    for(int j=0; j<ny; ++j)
    if(d[j]>0.0)
    {
        T = MAX(T,d[j]);
        Ca += dy*d[j]/(h - d[j]);
        j0 = MIN(j0,j);
        j1 = j+1;
    }

    if(j1<=j0 || T>=h)
    return 0.0;

    // columns: the strips of the hull, wider ones beside it
    std::vector<double> w, D;
    std::vector<double> side;
    for(double x=0.0, a=dy; x<2.5*h; a=MIN(1.2*a,0.25*h))
    {
    side.push_back(a);
    x += a;
    }

    for(int j=int(side.size())-1; j>=0; --j)
    {
    w.push_back(side[j]);
    D.push_back(0.0);
    }

    for(int j=j0; j<j1; ++j)
    {
    w.push_back(dy);
    D.push_back(d[j]);
    }

    for(double a : side)
    {
    w.push_back(a);
    D.push_back(0.0);
    }

    // layers: draft and clearance
    const int k1 = 16;
    const int k2 = MIN(MAX(int(ceil((h-T)/(T/double(k1)))),8),32);
    std::vector<double> z(1,0.0);
    for(int k=1; k<=k1; ++k)
    z.push_back(T*double(k)/double(k1));
    for(int k=1; k<=k2; ++k)
    z.push_back(T + (h-T)*double(k)/double(k2));

    const int nx = int(w.size()), nz = k1+k2, n = nx*nz;

    // the draft at the faces between the columns; the sides of the hull: that of its last strip
    std::vector<double> df(nx+1,0.0);
    for(int j=1; j<nx; ++j)
    df[j] = D[j-1]>0.0 && D[j]>0.0 ? 0.5*(D[j-1] + D[j]) : MAX(D[j-1],D[j]);

    // band matrix, lower part: A[c*(nz+1)+m] couples cell c and c+m
    std::vector<double> A(size_t(n)*(nz+1),0.0), r(n,0.0);
    auto add = [&](int a, int c, double g)
    {
        A[size_t(a)*(nz+1)] += g;
        A[size_t(c)*(nz+1)] += g;
        A[size_t(a)*(nz+1) + (c-a)] -= g;
    };

    for(int j=0; j<nx; ++j)
    for(int k=0; k<nz; ++k)
    {
        const int c = j*nz + k;
        const double dz = z[k+1] - z[k];

        if(j<nx-1)
        {
        const double o = MIN(MAX(z[k+1] - df[j+1],0.0),dz);
            if(o>0.0)
            add(c,c+nz,o/(0.5*(w[j]+w[j+1])));
        }

        if(k<nz-1)
        {
        double o = 1.0;
            if(D[j]>0.0)
            {
            // the part of the strip where the hull ends above the face
            const double a = D[j-1]>0.0 ? df[j] : D[j], b = D[j+1]>0.0 ? df[j+1] : D[j];
            const double lo = MIN(a,b), hi = MAX(a,b);
            o = hi-lo>1.0e-12 ? MIN(MAX((z[k+1]-lo)/(hi-lo),0.0),1.0) : (z[k+1]>=hi-1.0e-9*h ? 1.0 : 0.0);
            }
            if(o>0.0)
            add(c,c+1,o*w[j]/(0.5*(z[k+2]-z[k])));
        }

        if(j==0 || j==nx-1)
        {
        const double g = dz/(0.5*w[j]);
        A[size_t(c)*(nz+1)] += g;
        r[c] += j==0 ? 0.0 : g;
        }
    }

    for(int c=0; c<n; ++c)
    if(A[size_t(c)*(nz+1)]<=0.0)
    A[size_t(c)*(nz+1)] = 1.0;

    // LDL^T
    std::vector<double> l(nz+1);
    for(int c=0; c<n; ++c)
    {
        double *ac = &A[size_t(c)*(nz+1)];
        // a cell cut off from the water: closed by its last pivot
        if(ac[0]<1.0e-12)
        ac[0] = 1.0;

        const int mm = MIN(nz,n-1-c);
        for(int m=1; m<=mm; ++m)
        l[m] = ac[m]/ac[0];

        for(int m=1; m<=mm; ++m)
        if(l[m]!=0.0)
        {
            double *am = &A[size_t(c+m)*(nz+1)];
            for(int q=m; q<=mm; ++q)
            am[q-m] -= l[m]*ac[q];

            r[c+m] -= l[m]*r[c];
        }

        for(int m=1; m<=mm; ++m)
        ac[m] = l[m];
    }

    for(int c=0; c<n; ++c)
    r[c] /= A[size_t(c)*(nz+1)];

    for(int c=n-1; c>=0; --c)
    for(int m=1; m<=MIN(nz,n-1-c); ++m)
    r[c] -= A[size_t(c)*(nz+1)+m]*r[c+m];

    // the discharge through the first vertical, the blockage from the length of the channel
    double Q = 0.0, W = 0.0;
    for(int k=0; k<nz; ++k)
    Q += (z[k+1]-z[k])/(0.5*w[0])*r[k];
    for(int j=0; j<nx; ++j)
    W += w[j];

    return MAX(h/Q - W - Ca,0.0);
}

// the largest draft of the triangles over points in the axes of the ship
void sixdof_obj_2D::hull_draft(lexer *p, double xa, double ya, double dx, double dy, int nx, int ny, std::vector<double> &d) const
{
    d.assign(size_t(nx)*ny,0.0);

    const double hx = R_(0,0), hy = R_(1,0);
    const double hn = sqrt(hx*hx + hy*hy);
    const double cs = hn>1.0e-10 ? hx/hn : 1.0;
    const double sn = hn>1.0e-10 ? hy/hn : 0.0;

    for(int n=0; n<tricount; ++n)
    {
        double x[3], y[3], z[3];
        for(int q=0; q<3; ++q)
        {
        const double rx = tri_x[n][q]-c_(0), ry = tri_y[n][q]-c_(1);
        x[q] = (cs*rx + sn*ry - xa)/dx;
        y[q] = (-sn*rx + cs*ry - ya)/dy;
        z[q] = p->wd - tri_z[n][q];
        }

        if(MAX3(z[0],z[1],z[2])<=0.0)
        continue;

        const double D = (x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]);
        if(fabs(D)<1.0e-14)
        continue;

        const int i0 = MAX(int(ceil(MIN3(x[0],x[1],x[2]) - 1.0e-9)),0), i1 = MIN(int(floor(MAX3(x[0],x[1],x[2]) + 1.0e-9)),nx-1);
        const int j0 = MAX(int(ceil(MIN3(y[0],y[1],y[2]) - 1.0e-9)),0), j1 = MIN(int(floor(MAX3(y[0],y[1],y[2]) + 1.0e-9)),ny-1);

        for(int ii=i0; ii<=i1; ++ii)
        for(int jj=j0; jj<=j1; ++jj)
        {
            const double a = ((double(ii)-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(double(jj)-y[0]))/D;
            const double b = ((x[1]-x[0])*(double(jj)-y[0]) - (double(ii)-x[0])*(y[1]-y[0]))/D;

            if(a>=-1.0e-9 && b>=-1.0e-9 && a+b<=1.0+1.0e-9)
            d[size_t(ii)*ny+jj] = MAX(d[size_t(ii)*ny+jj], z[0] + a*(z[1]-z[0]) + b*(z[2]-z[0]));
        }
    }
}

std::vector<double> sflow_cross::state() const
{
    std::vector<double> v = {double(n),x0,dx,T,double(ny),y0,dy,moved ? 1.0 : 0.0,xc[0],xc[1],dtn,first ? 1.0 : 0.0,vn[0],vn[1],vn[2]};
    if(n>0)
    {
    v.insert(v.end(),d.begin(),d.end());
    v.insert(v.end(),J.begin(),J.end());
    }
    return v;
}

bool sflow_cross::restore(const std::vector<double> &v)
{
    if(v.size()<15)
    return false;

    n = int(v[0]);
    x0 = v[1];
    dx = v[2];
    T = v[3];
    ny = int(v[4]);
    y0 = v[5];
    dy = v[6];
    moved = v[7]>0.5;
    xc[0] = v[8];
    xc[1] = v[9];
    dtn = v[10];
    first = v[11]>0.5;
    vn[0] = v[12];
    vn[1] = v[13];
    vn[2] = v[14];

    if(n==0)
    return true;

    const size_t m = size_t(n)*ny;
    if(v.size()!=15+m+n)
    return false;

    d.assign(v.begin()+15,v.begin()+15+m);
    J.assign(v.begin()+15+m,v.end());
    fields();

    return true;
}

void sflow_cross::fields()
{
    N.assign(n,0.0);
    h.assign(n,0.0);
    e.assign(n,0.0);
    I.assign(n,0.0);
    J.resize(n,0.0);
    Jn = J;
    Js = J;
}

void sixdof_sflow::cross_ini(lexer *p, int nb, double ds)
{
    sflow_cross &c = cr[nb];

    // the submerged hull
    const sflow_hull_box b = fb_obj[nb]->hull_box(p);
    const double Lb = b.x1 - b.x0, B = b.y1 - b.y0;

    c.n = 0;
    if(Lb<=0.0 || B<=0.0 || Lb>1.0e19)
    return;

    // the draft over the rectangle: the ends of the submerged part
    const int mx = 400;
    std::vector<double> f;
    c.ny = 48;
    c.dy = B/double(c.ny);
    c.y0 = b.y0 + 0.5*c.dy;
    fb_obj[nb]->hull_draft(p,b.x0 + 0.5*Lb/mx,c.y0,Lb/mx,c.dy,mx,c.ny,f);

    int i0 = mx, i1 = -1;
    c.T = 0.0;
    for(int ii=0; ii<mx; ++ii)
    for(int jj=0; jj<c.ny; ++jj)
    if(f[size_t(ii)*c.ny+jj]>0.0)
    {
        i0 = MIN(i0,ii);
        i1 = MAX(i1,ii);
        c.T = MAX(c.T,f[size_t(ii)*c.ny+jj]);
    }

    if(i1<=i0 || c.T<=0.0)
    return;

    const double xa = b.x0 + double(i0)*Lb/mx, L = double(i1-i0+1)*Lb/mx;

    // stations as long as the cells of level 0, at least 1/80 of the hull
    c.n = MAX(MIN(int(L/ds),80),4);
    c.dx = L/double(c.n);
    c.x0 = xa;
    fb_obj[nb]->hull_draft(p,c.x0 + 0.5*c.dx,c.y0,c.dx,c.dy,c.n,c.ny,c.d);

    c.fields();
}

// the start of a step: the ship is where it was moved at the end of the step before
void sixdof_sflow::cross_step(lexer *p, fdm2D *b, ghostcell *pgc, slice &dr)
{

    if(!cr_ini)
    {
    // the largest cell below a hull
    double ds = 0.0;
    for(int nb=0; nb<(win ? number6DOF : 1); ++nb)
    {
    const sflow_cells w4 = cells_of(p,nb);

    for(i=w4.i0; i<w4.i1; ++i)
    for(j=w4.j0; j<w4.j1; ++j)
    PSLICECHECK4
    if(dr(i,j)>0.0)
    ds = MAX(ds,p->geo_curv==1 ? 1.5*sqrt(p->AREA2D[IJ]) : MAX(p->DXN[IP],p->DYN[JP]));
    }
    ds = MAX(pgc->globalmax(ds),p->DXM);

    cr.resize(number6DOF);
    for(int nb=0; nb<number6DOF; ++nb)
    cross_ini(p,nb,ds);
    cr_ini = true;
    }

    for(int nb=0; nb<number6DOF; ++nb)
    {
        sflow_cross &c = cr[nb];
        const sixdof_obj_2D *o = fb_obj[nb];
        if(c.n==0)
        continue;

        c.box = o->hull_axes();
        c.v[0] = o->amr_u(0);
        c.v[1] = o->amr_u(1);
        c.v[2] = o->amr_u(5);
        const sflow_hull_box &bx = c.box;

        std::vector<double> v(2*c.n+2,0.0);
        const sflow_cells w4 = cells_of(p,nb);

        for(i=w4.i0; i<w4.i1; ++i)
        for(j=w4.j0; j<w4.j1; ++j)
        PSLICECHECK4
        WETDRY
        {
            const double d = dr(i,j);
            if(d<=0.0)
            continue;

            const double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP];
            const double y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];
            if(number6DOF>1 && !o->own_cell(x,y))
            continue;

            const double xs = bx.cs*(x-bx.cx) + bx.sn*(y-bx.cy);
            double w[3];
            const int s0 = spline(c,xs,w);
            const double g = d*p->cellarea(i,j);
            const double h = b->WL(i,j) + d;

            for(int k=0; k<3; ++k)
            if(w[k]>0.0)
            {
            v[s0+k] += w[k]*g;
            v[c.n+s0+k] += w[k]*g*h;
            }

            // the water along the ship
            v[2*c.n] += g*b->WL(i,j)/h*(bx.cs*b->U(i,j) + bx.sn*b->V(i,j));
            v[2*c.n+1] += g;
        }

        pgc->globalsum(v.data(),int(v.size()));

        for(int s=0; s<c.n; ++s)
        {
            c.N[s] = v[s];
            c.h[s] = v[s]>0.0 ? v[c.n+s]/v[s] : 0.0;
            c.e[s] = 0.0;

            if(c.h[s]<=0.0)
            continue;

            // the blockage at the two depths around it
            const double r = MAX(log(c.h[s]/c.T)/log(sflow_cross::q),1.0);
            const int m = int(r);

            if(int(c.tab.size())<m+2)
            c.tab.resize(m+2,std::vector<double>(c.n,-1.0));

            for(int k=m; k<m+2; ++k)
            if(c.tab[k][s]<0.0)
            c.tab[k][s] = sflow_cross_blockage(&c.d[size_t(s)*c.ny],c.ny,c.dy,c.T*pow(sflow_cross::q,double(k)));

            c.e[s] = c.tab[m][s] + (r-double(m))*(c.tab[m+1][s] - c.tab[m][s]);
        }

        // the ship relative to the water in the last step: J at the new places of the stations, cubic between its values and
        // within them
        double u = 0.0;
        if(c.moved)
        u = (bx.cx - c.xc[0])*bx.cs + (bx.cy - c.xc[1])*bx.sn - (v[2*c.n+1]>0.0 ? v[2*c.n]/v[2*c.n+1] : 0.0)*c.dtn;
        const double sh = u/c.dx;

        for(int s=0; s<c.n; ++s)
        {
            const double r = double(s) + sh;
            const int m = int(floor(r));
            const double t = r - double(m);
            const double f0 = at(c.J,m-1), f1 = at(c.J,m), f2 = at(c.J,m+1), f3 = at(c.J,m+2);
            const double f = -t*(t-1.0)*(t-2.0)/6.0*f0 + (t+1.0)*(t-1.0)*(t-2.0)/2.0*f1 - (t+1.0)*t*(t-2.0)/2.0*f2
                             + (t+1.0)*t*(t-1.0)/6.0*f3;
            c.Jn[s] = MIN(MAX(f,MIN(f1,f2)),MAX(f1,f2));
        }

        c.Js = c.Jn;
        c.xc[0] = bx.cx;
        c.xc[1] = bx.cy;
        c.dtn = p->dt;
        c.moved = true;
    }
}

// one stage: the impulses of the stations from the discharge (WL, UH, VH) of level 0 after its update
void sixdof_sflow::cross_stage(lexer *p, fdm2D *b, ghostcell *pgc, slice &dr, slice &WL, slice &UH, slice &VH, double a, int iter, bool last)
{
    if(iter==0)
    cross_step(p,b,pgc,dr);

    for(int nb=0; nb<number6DOF; ++nb)
    {
        sflow_cross &c = cr[nb];
        sixdof_obj_2D *o = fb_obj[nb];
        if(c.n==0)
        continue;

        const sflow_hull_box &bx = c.box;
        const int n = c.n;

        // V of the stations; the band matrix of the change of V by the impulses; the reaction and its moment
        // of the stations; the change of V by the velocity of the ship, sway and yaw
        std::vector<double> v(10*n,0.0);
        const sflow_cells w4 = cells_of(p,nb);

        for(i=w4.i0; i<w4.i1; ++i)
        for(j=w4.j0; j<w4.j1; ++j)
        PSLICECHECK4
        WETDRY
        {
            const double d = dr(i,j);
            if(d<=0.0)
            continue;

            const double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP];
            const double y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];
            if(number6DOF>1 && !o->own_cell(x,y))
            continue;

            const double rx = x-bx.cx, ry = y-bx.cy;
            const double xs = bx.cs*rx + bx.sn*ry;
            double w[3];
            const int s0 = spline(c,xs,w);
            const double g = d*p->cellarea(i,j);
            const double H = WL(i,j), h = H + d;

            const double vn = -bx.sn*(c.v[0] - c.v[2]*ry) + bx.cs*(c.v[1] + c.v[2]*rx);
            const double V = (-bx.sn*UH(i,j) + bx.cs*VH(i,j) - vn*H)/h;

            for(int k=0; k<3; ++k)
            if(w[k]>0.0 && c.N[s0+k]>0.0)
            {
            const int s = s0+k;
            const double f = w[k]*g/c.N[s];

            v[s] += f*V;
            v[6*n+s] += f*H*c.dx;
            v[7*n+s] += f*H*c.dx*xs;
            v[8*n+s] -= f*H/h;
            v[9*n+s] -= f*H/h*xs;

                for(int m=0; m<3; ++m)
                if(w[m]>0.0 && c.N[s0+m]>0.0)
                v[(1+2+m-k)*n+s] += f*H/h*c.dx*w[m]*d/c.N[s0+m];
            }
        }

        pgc->globalsum(v.data(),int(v.size()));

        // (1 + e M) I = e V - J_old; the same for the added mass, the impulses of a unit change of sway and yaw rate
        std::vector<double> A(5*n), J0(n), Ay(n), Ar(n);
        for(int s=0; s<n; ++s)
        {
            const bool on = c.N[s]>0.0;     // (no hull at the station: nothing)
            J0[s] = a*c.Jn[s] + (1.0-a)*c.Js[s];

            for(int m=0; m<5; ++m)
            A[5*s+m] = (on ? c.e[s]*v[(1+m)*n+s] : 0.0) + (m==2 ? 1.0 : 0.0);

            c.I[s] = on ? c.e[s]*v[s] - J0[s] : 0.0;
            Ay[s] = c.e[s]*v[8*n+s];
            Ar[s] = c.e[s]*v[9*n+s];
        }

        for(int s=0; s<n; ++s)
        for(int m=1; m<=2 && s+m<n; ++m)
        {
            const double f = A[5*(s+m)+2-m]/A[5*s+2];
            for(int q=0; q<=2 && s+q<n; ++q)
            A[5*(s+m)+2-m+q] -= f*A[5*s+2+q];
            for(std::vector<double> *x : {&c.I,&Ay,&Ar})
            (*x)[s+m] -= f*(*x)[s];
        }

        for(std::vector<double> *x : {&c.I,&Ay,&Ar})
        for(int s=n-1; s>=0; --s)
        {
            for(int q=1; q<=2 && s+q<n; ++q)
            (*x)[s] -= A[5*s+2+q]*(*x)[s+q];
            (*x)[s] /= A[5*s+2];
        }

        for(int s=0; s<n; ++s)
        c.Js[s] = J0[s] + c.I[s];

        if(last)
        {
            // the force on the hull in the step
            double Fn = 0.0, Mz = 0.0;
            for(int s=0; s<n; ++s)
            {
            const double f = p->W1*(c.Js[s] - c.Jn[s])/p->dt;
            Fn += f*v[6*n+s];
            Mz += f*v[7*n+s];
            }

            o->crossf[0] = -bx.sn*Fn;
            o->crossf[1] = bx.cs*Fn;
            o->crossf[2] = Mz;

            // the added mass of the term in the axes of the grid (surge, sway, yaw), and the acceleration that is in the force
            double M[3] = {0.0,0.0,0.0}, Mr = 0.0;
            for(int s=0; s<n; ++s)
            {
            M[0] -= p->W1*Ay[s]*v[6*n+s];
            M[1] -= p->W1*Ay[s]*v[7*n+s];
            M[2] -= p->W1*Ar[s]*v[6*n+s];
            Mr -= p->W1*Ar[s]*v[7*n+s];
            }

            const double t[2] = {-bx.sn,bx.cs};
            for(int q=0; q<2; ++q)
            {
            for(int m=0; m<2; ++m)
            o->crossm(q,m) = t[q]*t[m]*M[0];
            o->crossm(2,q) = t[q]*M[1];
            o->crossm(q,2) = t[q]*M[2];
            }
            o->crossm(2,2) = Mr;

            for(int q=0; q<3; ++q)
            {
            o->crossa(q) = c.first ? 0.0 : (c.v[q] - c.vn[q])/p->dt;
            c.vn[q] = c.v[q];
            }
            c.first = false;

            c.J = c.Js;
        }
    }
}

// the impulses on the discharge of one grid; vel: and its velocity
void sixdof_sflow::cross_apply(lexer *p, fdm2D *b, slice &dr, slice &WL, slice &UH, slice &VH, bool vel)
{
    // the grid, or the windows around the hulls (SFLOW on a device): a cell in two of them once
    for(int mb=0; mb<(win ? number6DOF : 1); ++mb)
    {
    const sflow_cells w4 = cells_of(p,mb);

    for(i=w4.i0; i<w4.i1; ++i)
    for(j=w4.j0; j<w4.j1; ++j)
    PSLICECHECK4
    WETDRY
    {
        bool seen = false;
        for(int m=0; m<mb; ++m)
        {
        const sflow_cells o = cells_of(p,m);
        seen = seen || (i>=o.i0 && i<o.i1 && j>=o.j0 && j<o.j1);
        }

        if(seen)
        continue;

        const double d = dr(i,j);
        if(d<=0.0)
        continue;

        const double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP];
        const double y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];
        int nb = 0;
        if(number6DOF>1)
        while(nb<number6DOF-1 && !fb_obj[nb]->own_cell(x,y))
        ++nb;

        const sflow_cross &c = cr[nb];
        if(c.n==0)
        continue;

        const sflow_hull_box &bx = c.box;
        double w[3];
        const int s0 = spline(c,bx.cs*(x-bx.cx) + bx.sn*(y-bx.cy),w);

        double f = 0.0;
        for(int k=0; k<3; ++k)
        if(w[k]>0.0 && c.N[s0+k]>0.0)
        f += w[k]*d/c.N[s0+k]*c.I[s0+k]*c.dx;

        UH(i,j) += bx.sn*WL(i,j)*f;
        VH(i,j) -= bx.cs*WL(i,j)*f;

        if(vel)
        {
        b->U(i,j) += bx.sn*f;
        b->V(i,j) -= bx.cs*f;
        }
    }
    }
}

void sixdof_sflow::sflow_hull_cross(lexer *p, fdm2D *b, ghostcell *pgc, slice &WL, slice &UH, slice &VH, double a, int iter, bool last)
{
    if(!cross() || cross_amr)
    return;

    cross_stage(p,b,pgc,*b->lid,WL,UH,VH,a,iter,last);
    cross_apply(p,b,*b->lid,WL,UH,VH,false);
}

bool sixdof_sflow::sflow_hull_cross_SI(lexer *p, fdm2D *b, ghostcell *pgc, slice &dr, slice &WL, slice &UH, slice &VH)
{
    if(!cross())
    return false;

    cross_stage(p,b,pgc,dr,WL,UH,VH,0.0,0,true);
    cross_apply(p,b,dr,WL,UH,VH,false);

    return true;
}
