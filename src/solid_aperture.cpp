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

#include"solid_aperture.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"increment.h"
#include"solid_closed.h"
#include"field.h"
#include"geo_mesh.h"
#include"geo_raycast.h"
#include"geo_grid_solids.h"
#include<vector>
#include<limits>
#include<algorithm>
#include<cmath>
#include<cstring>

namespace
{
const int solid_band = 3;       // cells within which the exact distance to the solids is taken
const int press_layers = 4;     // layers of closed cells that take the pressure of the fluid

inline double clip(double A)
{
    return (A<solid_aperture_min) ? 0.0 : A;
}

// [s,e): the cells of [lo,hi) whose centre lies in [x0,x1]
void cell_range(const double *XP, int lo, int hi, double x0, double x1, int &s, int &e)
{
    const int m = increment::marge;
    int a = lo, b = hi;
    while(a<b)
    {
        const int c = a + (b-a)/2;
        if(XP[c+m]<x0)
        a = c+1;
        else
        b = c;
    }
    s = a;
    b = hi;
    while(a<b)
    {
        const int c = a + (b-a)/2;
        if(XP[c+m]<=x1)
        a = c+1;
        else
        b = c;
    }
    e = a;
}

// squared distance of (px,pz) to the segment (ax,az)-(bx,bz)
double seg_dist2(double px, double pz, double ax, double az, double bx, double bz)
{
    const double ex = bx-ax, ez = bz-az;
    const double l2 = ex*ex + ez*ez;
    double t = (l2>0.0) ? ((px-ax)*ex + (pz-az)*ez)/l2 : 0.0;
    t = std::max(0.0,std::min(1.0,t));
    const double dx = px-(ax+t*ex), dz = pz-(az+t*ez);
    return dx*dx + dz*dz;
}

// a triangle in a plane of the domain boundary is no surface between fluid and solid
bool on_boundary(const lexer *p, const double *tx, const double *ty, const double *tz, double eps)
{
    auto plane = [&](const double *t, double b) { return fabs(t[0]-b)<eps && fabs(t[1]-b)<eps && fabs(t[2]-b)<eps; };

    return plane(tx,p->global_xmin) || plane(tx,p->global_xmax) || (p->j_dir==1 && (plane(ty,p->global_ymin) || plane(ty,p->global_ymax)))
        || plane(tz,p->global_zmin) || plane(tz,p->global_zmax);
}

// The signed distance of the cell centres (ghost cells as well) to the solids of the grid file
// (S, the triangles of the geometry core) within solid_band cells of their surface, +-the band
// beyond it; false: no solids there.
//
// The solid level set of the grid (a->solid, lexer::grid_solids) is the distance along the grid
// lines to the crossings of the surface, inside a solid not below half a cell: next to an edge of
// a solid and inside it the level set is no distance, and the corners of the faces interpolated
// from it are off (a wall at 30 % of a cell: 46 % open).  The sign from the ray parity of the cell
// centre, the distance to the triangles (2D: to their cut with the plane of the grid), as the
// patches of the mesh refinement take it (cfd_amr::patch_geometry)
bool solid_distance(lexer *p, std::vector<double> &sd)
{
    if(p->gridgeo==nullptr)
    return false;

    const geo_mesh &G = *p->gridgeo;
    const int m = increment::marge;
    const int nf = p->imax*p->jmax*p->kmax;
    const bool d2 = (p->j_dir==0);

    geo_cart g = geo_raycast::extended(p,(G.dxm>0.0) ? G.dxm : p->DXM);

    std::vector<int> IO;
    if(!geo_grid_solids_io(p,geo_mesh::role_solid,g,IO))
    return false;

    const int i0 = p->imin, i1 = p->imin+p->imax;
    const int j0 = d2 ? 0 : p->jmin, j1 = d2 ? 1 : p->jmin+p->jmax;
    const int k0 = p->kmin, k1 = p->kmin+p->kmax;

    double h = 0.0;
    for(int i=0; i<p->knox; ++i)
    h = std::max(h,p->DXN[i+m]);
    for(int k=0; k<p->knoz; ++k)
    h = std::max(h,p->DZN[k+m]);
    if(!d2)
    for(int j=0; j<p->knoy; ++j)
    h = std::max(h,p->DYN[j+m]);

    const double band = double(solid_band)*h;
    const double band2 = band*band;

    auto cq = [&](int i, int j, int k) { return (i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin; };

    std::vector<double> dmin(nf,std::numeric_limits<double>::max());

    for(const geo_object &ob : G.obj)
    if(ob.role==geo_mesh::role_solid && ob.te>ob.ts)
    for(int n=ob.ts; n<ob.te; ++n)
    {
        const double *tx = G.tri_x[n], *ty = G.tri_y[n], *tz = G.tri_z[n];

        if(on_boundary(p,tx,ty,tz,1.0e-6*h))
        continue;

        int is,ie,js,je,ks,ke;
        cell_range(p->XP,i0,i1,MIN3(tx[0],tx[1],tx[2])-band,MAX3(tx[0],tx[1],tx[2])+band,is,ie);
        cell_range(p->ZP,k0,k1,MIN3(tz[0],tz[1],tz[2])-band,MAX3(tz[0],tz[1],tz[2])+band,ks,ke);
        if(ie<=is || ke<=ks)
        continue;

        if(d2)
        {
            // the cut of the triangle with the plane y = YP of the grid: a segment in x-z
            const double y = p->YP[0+m];
            double sx[3], sz[3];
            int ns = 0;
            for(int e=0; e<3 && ns<3; ++e)
            {
                const int a = e, b = (e+1)%3;
                const double fa = ty[a]-y, fb = ty[b]-y;
                if(fa==0.0)
                {
                    sx[ns] = tx[a]; sz[ns] = tz[a]; ++ns;
                }
                else if(fa*fb<0.0)
                {
                    const double t = fa/(fa-fb);
                    sx[ns] = tx[a]+t*(tx[b]-tx[a]); sz[ns] = tz[a]+t*(tz[b]-tz[a]); ++ns;
                }
            }
            if(ns<2)
            continue;

            for(int i=is; i<ie; ++i)
            for(int k=ks; k<ke; ++k)
            {
                const double px = p->XP[i+m], pz = p->ZP[k+m];
                double dd = seg_dist2(px,pz,sx[0],sz[0],sx[1],sz[1]);
                if(ns==3)
                {
                    dd = std::min(dd,seg_dist2(px,pz,sx[1],sz[1],sx[2],sz[2]));
                    dd = std::min(dd,seg_dist2(px,pz,sx[0],sz[0],sx[2],sz[2]));
                }
                double &v = dmin[cq(i,0,k)];
                v = std::min(v,dd);
            }
            continue;
        }

        cell_range(p->YP,j0,j1,MIN3(ty[0],ty[1],ty[2])-band,MAX3(ty[0],ty[1],ty[2])+band,js,je);
        if(je<=js)
        continue;

        for(int i=is; i<ie; ++i)
        for(int j=js; j<je; ++j)
        for(int k=ks; k<ke; ++k)
        {
            const double dd = geo_raycast::dist2_tri(p->XP[i+m],p->YP[j+m],p->ZP[k+m],
                                                     tx[0],ty[0],tz[0],tx[1],ty[1],tz[1],tx[2],ty[2],tz[2]);
            double &v = dmin[cq(i,j,k)];
            v = std::min(v,dd);
        }
    }

    sd.assign(nf,band);
    for(int i=i0; i<i1; ++i)
    for(int j=j0; j<j1; ++j)
    for(int k=k0; k<k1; ++k)
    {
        const int q = cq(i,j,k);
        sd[q] = ((IO[q]==-1) ? -1.0 : 1.0)*((dmin[q]<band2) ? sqrt(dmin[q]) : band);
    }

    return true;
}

// does the way (ax,az)-(bx,bz) cross the segment (sx,sz)?  A point of the surface shared by two segments counts once
bool seg_cross(double ax, double az, double bx, double bz, const double *sx, const double *sz)
{
    const double ex = bx-ax, ez = bz-az;
    const double f0 = ex*(sz[0]-az) - ez*(sx[0]-ax);
    const double f1 = ex*(sz[1]-az) - ez*(sx[1]-ax);
    if((f0<0.0)==(f1<0.0))
    return false;

    const double t = f0/(f0-f1);
    const double c = (sx[0]+t*(sx[1]-sx[0])-ax)*ex + (sz[0]+t*(sz[1]-sz[0])-az)*ez;
    return c>0.0 && c<ex*ex+ez*ez;
}

// does the way a-b cross the triangle?
bool tri_cross(const double *a, const double *b, const double *tx, const double *ty, const double *tz)
{
    auto vol = [](const double *q, const double *u, const double *v, const double *w)
    {
        const double x1 = u[0]-q[0], y1 = u[1]-q[1], z1 = u[2]-q[2];
        const double x2 = v[0]-q[0], y2 = v[1]-q[1], z2 = v[2]-q[2];
        const double x3 = w[0]-q[0], y3 = w[1]-q[1], z3 = w[2]-q[2];
        return x1*(y2*z3-z2*y3) - y1*(x2*z3-z2*x3) + z1*(x2*y3-y2*x3);
    };

    const double A[3] = {tx[0],ty[0],tz[0]}, B[3] = {tx[1],ty[1],tz[1]}, C[3] = {tx[2],ty[2],tz[2]};
    if((vol(a,A,B,C)<0.0)==(vol(b,A,B,C)<0.0))
    return false;

    const bool s0 = vol(a,b,A,B)<0.0, s1 = vol(a,b,B,C)<0.0, s2 = vol(a,b,C,A)<0.0;
    return s0==s1 && s1==s2;
}

// a face next to an edge of a solid: c 0, 1, 2 the direction, (i,j,k) the cell below it, A the open part
struct edge_face
{
    int c,i,j,k;
    double A = 1.0;
};

// The open part of the faces next to an edge of the solids of the grid file.  The corners of a face and a cut in between are
// not enough there: the surface may run along the face and end within it (the wall at the end of a flip bucket).  Points on
// the face (2D: 9 on its line, 3D: 7 by 7): the distance to the surface, the sign from that of the cell next to it (sd) and
// the crossings on the way to it.  A point on the surface is closed, as elsewhere.  3D: the part of each of the 36 pieces
// between 4 points from the open parts of their sides (4 lines across the face gave a strip of 0.15 of the face as 0.25)
void edge_open(lexer *p, const std::vector<double> &sd, std::vector<edge_face> &F)
{
    if(F.empty())
    return;

    const geo_mesh &G = *p->gridgeo;
    const int m = increment::marge;
    const bool d2 = (p->j_dir==0);
    const int nl = d2 ? 1 : 7, ns = d2 ? 9 : 7, np = nl*ns;
    const double *N[3] = {p->XN,p->YN,p->ZN}, *X[3] = {p->XP,p->YP,p->ZP}, *D[3] = {p->DXN,p->DYN,p->DZN};

    // the points of the faces, the centre next to them the way starts from, a little off it (not through the edges
    // of the triangles)
    std::vector<double> pt(F.size()*np*3), from(F.size()*3), dmin(F.size()*np);
    std::vector<char> odd(F.size()*np,0), solid(F.size(),0);
    std::vector<double> dist;
    std::vector<int> t2(F.size());

    int lo[3] = {F[0].i,F[0].j,F[0].k}, hi[3] = {F[0].i,F[0].j,F[0].k};
    double h = 0.0;

    for(size_t q=0; q<F.size(); ++q)
    {
        const int c = F[q].c, C[3] = {F[q].i,F[q].j,F[q].k};

        // the lines run along t, side by side along u
        const int t = c==2 ? 0 : 2, u = 3-c-t;
        t2[q] = t;

        for(int e=0; e<3; ++e)
        {
            lo[e] = std::min(lo[e],C[e]);
            hi[e] = std::max(hi[e],C[e]);
            if(e!=1 || !d2)
            h = std::max(h,std::max(D[e][C[e]+m],D[e][C[e]+(e==c ? 1 : 0)+m]));
        }

        for(int l=0; l<nl; ++l)
        for(int s=0; s<ns; ++s)
        {
            double *P = &pt[(q*np + l*ns + s)*3];
            P[c] = N[c][C[c]+1+m];
            P[t] = N[t][C[t]+m] + double(s)/double(ns-1)*D[t][C[t]+m];
            P[u] = d2 ? 0.0 : N[u][C[u]+m] + double(l)/double(nl-1)*D[u][C[u]+m];
        }

        int S[2];
        for(int b=0; b<2; ++b)
        S[b] = (C[0]+(c==0 ? b : 0)-p->imin)*p->jmax*p->kmax + (C[1]+(c==1 ? b : 0)-p->jmin)*p->kmax + C[2]+(c==2 ? b : 0)-p->kmin;
        const int b = fabs(sd[S[1]])>fabs(sd[S[0]]) ? 1 : 0;

        solid[q] = sd[S[b]]<=0.0;
        const double off[3] = {1.31e-5,-2.17e-5,1.73e-5};
        for(int e=0; e<3; ++e)
        from[3*q+e] = X[e][C[e]+(e==c ? b : 0)+m] + off[e]*D[e][C[e]+m];
    }

    // farther than half a cell: this value
    std::fill(dmin.begin(),dmin.end(),0.25*h*h);

    // the faces of a cell
    const int ny = hi[1]-lo[1]+1, nz = hi[2]-lo[2]+1;
    std::vector<int> at(size_t(hi[0]-lo[0]+1)*ny*nz*3,-1);
    for(size_t q=0; q<F.size(); ++q)
    at[((size_t(F[q].i-lo[0])*ny + F[q].j-lo[1])*nz + F[q].k-lo[2])*3 + F[q].c] = int(q);

    for(const geo_object &ob : G.obj)
    if(ob.role==geo_mesh::role_solid && ob.te>ob.ts)
    for(int n=ob.ts; n<ob.te; ++n)
    {
        const double *tx = G.tri_x[n], *ty = G.tri_y[n], *tz = G.tri_z[n];

        if(on_boundary(p,tx,ty,tz,1.0e-6*h))
        continue;

        // the cut with the plane of the grid (2D)
        double sx[2] = {0.0,0.0}, sz[2] = {0.0,0.0};
        if(d2)
        {
            const double y = p->YP[0+m];
            int nc = 0;
            for(int e=0; e<3 && nc<2; ++e)
            {
                const int a = e, b = (e+1)%3;
                const double fa = ty[a]-y, fb = ty[b]-y;
                if((fa<0.0)!=(fb<0.0))
                {
                    const double t = fa/(fa-fb);
                    sx[nc] = tx[a]+t*(tx[b]-tx[a]); sz[nc] = tz[a]+t*(tz[b]-tz[a]); ++nc;
                }
            }
            if(nc<2)
            continue;
        }

        int is,ie,js = 0,je = 1,ks,ke;
        const double b0[3] = {MIN3(tx[0],tx[1],tx[2]),d2 ? 0.0 : MIN3(ty[0],ty[1],ty[2]),MIN3(tz[0],tz[1],tz[2])};
        const double b1[3] = {MAX3(tx[0],tx[1],tx[2]),d2 ? 0.0 : MAX3(ty[0],ty[1],ty[2]),MAX3(tz[0],tz[1],tz[2])};
        cell_range(p->XP,lo[0],hi[0]+1,b0[0]-1.5*h,b1[0]+1.5*h,is,ie);
        cell_range(p->ZP,lo[2],hi[2]+1,b0[2]-1.5*h,b1[2]+1.5*h,ks,ke);
        if(!d2)
        cell_range(p->YP,lo[1],hi[1]+1,b0[1]-1.5*h,b1[1]+1.5*h,js,je);

        for(int i=is; i<ie; ++i)
        for(int j=js; j<je; ++j)
        for(int k=ks; k<ke; ++k)
        for(int c=0; c<3; ++c)
        {
            const int q = at[((size_t(i-lo[0])*ny + j-lo[1])*nz + k-lo[2])*3 + c];
            if(q<0)
            continue;

            const double *C = &from[3*size_t(q)];

            for(int s=0; s<np; ++s)
            {
                const size_t g = size_t(q)*np + s;
                const double *P = &pt[3*g];

                // not where the box around the triangle is farther away than the surface found so far, or beside the way
                double db = 0.0;
                bool beside = false;
                for(int e=0; e<3; ++e)
                {
                    const double o = std::max(0.0,std::max(b0[e]-P[e],P[e]-b1[e]));
                    db += o*o;
                    beside = beside || std::max(C[e],P[e])<b0[e] || std::min(C[e],P[e])>b1[e];
                }

                if(db<dmin[g])
                dmin[g] = std::min(dmin[g], d2 ? seg_dist2(P[0],P[2],sx[0],sz[0],sx[1],sz[1])
                                               : geo_raycast::dist2_tri(P[0],P[1],P[2],tx[0],ty[0],tz[0],tx[1],ty[1],tz[1],tx[2],ty[2],tz[2]));

                if(!beside && (d2 ? seg_cross(C[0],C[2],P[0],P[2],sx,sz) : tri_cross(C,P,tx,ty,tz)))
                odd[g] = !odd[g];
            }
        }
    }

    const double tol = 1.0e-5*h;

    for(size_t q=0; q<F.size(); ++q)
    {
        const int c = F[q].c, t = t2[q], u = 3-c-t;
        const int C[3] = {F[q].i,F[q].j,F[q].k};
        const double Lt = D[t][C[t]+m]/double(ns-1), Lu = d2 ? 1.0 : D[u][C[u]+m]/double(nl-1);

        std::vector<double> &d = dist;
        d.resize(np);
        for(int s=0; s<np; ++s)
        {
            const size_t g = q*np + s;
            d[s] = sqrt(dmin[g]);
            d[s] = d[s]<tol ? 0.0 : (((solid[q]!=0)!=(odd[g]!=0)) ? -d[s] : d[s]);
        }

        // the open part of the way of length L from the point a to a+st; n0, n1: there is a point before and after them
        auto side = [&](int a, int st, double L, bool n0, bool n1)
        {
            const double da = d[a], db = d[a+st];

            if(da>0.0 && db>0.0)
            return L;
            if(da<=0.0 && db<=0.0)
            return 0.0;

            const bool up = db>0.0;
            const double in = up ? da : db, out = up ? db : da;

            // from a point on the surface: the surface goes on along the line to the point at the distance out, where the
            // distance of the next one is larger by the whole way; else it leaves the line at the point
            if(in==0.0)
            {
                const bool far = up ? n1 : n0;
                const double df = far ? d[up ? a+2*st : a-st] : 0.0;
                return (out<L-tol && far && fabs(df-out-L)<0.01*L) ? out : L;
            }
            return L*out/(out-in);
        };

        double open = 0.0;

        if(d2)
        {
            for(int s=0; s<ns-1; ++s)
            open += side(s,1,Lt,s>0,s<ns-2);

            F[q].A = open/(double(ns-1)*Lt);
        }

        else
        {
            for(int l=0; l<nl-1; ++l)
            for(int s=0; s<ns-1; ++s)
            {
                // the corners around the piece, and the open parts of the sides from each to the next
                const int g = l*ns+s;
                const bool o[4] = {d[g]>0.0,d[g+1]>0.0,d[g+ns+1]>0.0,d[g+ns]>0.0};
                const int n = o[0]+o[1]+o[2]+o[3];

                if(n==0)
                continue;
                if(n==4)
                {
                    open += 1.0;
                    continue;
                }

                const double e[4] = {side(g,1,Lt,s>0,s<ns-2)/Lt,side(g+1,ns,Lu,l>0,l<nl-2)/Lu,
                                     side(g+ns,1,Lt,s>0,s<ns-2)/Lt,side(g,ns,Lu,l>0,l<nl-2)/Lu};

                // two neighbours: a strip; else the triangles at the corners, open or closed
                if(n==2 && o[0]!=o[2])
                open += (o[0]==o[1]) ? 0.5*(e[1]+e[3]) : 0.5*(e[0]+e[2]);
                else
                {
                    double part = 0.0;
                    for(int b=0; b<4; ++b)
                    {
                        const double e0 = e[(b+3)%4], e1 = e[b];
                        if(n==3 && !o[b])
                        part += 0.5*(1.0-e0)*(1.0-e1);
                        if(n<3 && o[b])
                        part += 0.5*e0*e1;
                    }
                    open += n==3 ? 1.0-part : part;
                }
            }

            F[q].A = open/double((ns-1)*(nl-1));
        }

        if(F[q].A>1.0-1.0e-9)
        F[q].A = 1.0;
    }
}
}

// The cells of the subdomain at the surface of the solids (a face neighbour on the other side) whose a->solid is not
// the distance to it: index and exact distance.  a->solid is the distance along the grid lines there, on a wall at 45
// degrees 1.41 times that to the wall, while the cells farther away have the distance (reinitopo_RK3).
// The exact distance is taken where it is that of a wall across the grid lines, between 1/sqrt(2) (3D: 1/sqrt(3)) of
// a->solid and a->solid: not next to a joint between two solids, which is no surface of them
void solid_wall_distance(lexer *p, fdm *a, std::vector<std::pair<int,double>> &val)
{
    val.clear();

    std::vector<double> sd;
    if(p->solidread==0 || !solid_distance(p,sd))
    return;

    const int sI = p->jmax*p->kmax, sJ = p->kmax;
    const bool jd = p->j_dir==1;
    const double low = (jd ? 0.5773 : 0.7071)*(1.0-1.0e-3);
    const double *S = a->solid.V;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        const int q = (i-p->imin)*sI + (j-p->jmin)*sJ + k-p->kmin;
        const bool out = S[q]>=0.0;

        if((S[q+sI]>=0.0)==out && (S[q-sI]>=0.0)==out && (S[q+1]>=0.0)==out && (S[q-1]>=0.0)==out
        && (!jd || ((S[q+sJ]>=0.0)==out && (S[q-sJ]>=0.0)==out)))
        continue;

        const double f = fabs(S[q]), g = fabs(sd[q]);

        if((sd[q]>=0.0)==out && g>=low*f && g<f-1.0e-6*p->DXM)
        val.push_back(std::make_pair(q,sd[q]));
    }
}

void solid_aperture_update(lexer *p, fdm *a, ghostcell *pgc)
{
    if(p->D1!=2 || a->apx.V==nullptr)
    return;

    const bool solids = p->solidread>0;
    const bool bed = p->topoforcing>0;

    int i,j,k;
    const int marge = increment::marge;
    const int ncell = p->imax*p->jmax*p->kmax;

    // changed since the last call?  (bitwise: a moving bed changes the sum)
    unsigned long long sum = 0;
    {
        unsigned long long w;
        for(int q=0; q<ncell; ++q)
        {
            if(solids)
            {
            std::memcpy(&w,&a->solid.V[q],sizeof(double));
            sum = sum*1099511628211ULL + w;
            }
            if(bed)
            {
            std::memcpy(&w,&a->topo.V[q],sizeof(double));
            sum = sum*1099511628211ULL + w;
            }
        }
    }

    // (all ranks together: the halo update below is collective.  A patch of the mesh refinement is
    // rank local)
    int changed = (a->ap_done && a->ap_sum==sum) ? 0 : 1;
    if(p->amr_patch==0)
    changed = pgc->globalimax(changed);
    if(changed==0)
    return;
    a->ap_done = true;
    a->ap_sum = sum;

    std::fill(a->apx.V, a->apx.V + ncell, 1.0);
    std::fill(a->apy.V, a->apy.V + ncell, 1.0);
    std::fill(a->apz.V, a->apz.V + ncell, 1.0);

    if(!solids && !bed)
    return;

    const bool jd = p->j_dir==1;

    // the solids: the exact distance to their surface (the level set of the grid without the
    // geometry of the grid file)
    std::vector<double> sd;
    const bool exact = solids && solid_distance(p,sd);

    // a serial periodic direction (periodic = 1): the ghost cells beyond the periodic face take the distance of
    // the cells on the other side.  The distance comes from the geometry of the grid file, which ends at the
    // edge of the domain: a solid across the periodic face was fluid in the ghost cells, and the faces on the
    // periodic face closed or opened wrongly (a plate along x, 0.3 dx off the cell faces, periodic in x on one
    // rank: open fractions 0 and 0.32 at the periodic face, 0.3 and 0.7 inside; U_b+ 17.4 against 23.5)
    if(exact)
    {
        auto q = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin; };
        const int ja0 = jd ? p->jmin : 0, ja1 = jd ? p->jmin+p->jmax : 1;

        if(p->periodic1==1)
        for(int jj=ja0; jj<ja1; ++jj)
        for(int kk=p->kmin; kk<p->kmin+p->kmax; ++kk)
        for(int n=1; n<=3; ++n)
        {
            sd[q(-n,jj,kk)] = sd[q(p->knox-n,jj,kk)];
            sd[q(p->knox-1+n,jj,kk)] = sd[q(n-1,jj,kk)];
        }

        if(p->periodic2==1 && jd)
        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int kk=p->kmin; kk<p->kmin+p->kmax; ++kk)
        for(int n=1; n<=3; ++n)
        {
            sd[q(ii,-n,kk)] = sd[q(ii,p->knoy-n,kk)];
            sd[q(ii,p->knoy-1+n,kk)] = sd[q(ii,n-1,kk)];
        }

        if(p->periodic3==1)
        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=ja0; jj<ja1; ++jj)
        for(int n=1; n<=3; ++n)
        {
            sd[q(ii,jj,-n)] = sd[q(ii,jj,p->knoz-n)];
            sd[q(ii,jj,p->knoz-1+n)] = sd[q(ii,jj,n-1)];
        }
    }

    // the cells of the domain (the ghost cells beyond its edges hold the boundary condition of the
    // level set: the cell next to the edge instead), within the arrays
    const int i0 = p->imin, i1 = p->imin+p->imax-1;
    const int j0 = p->jmin, j1 = p->jmin+p->jmax-1;
    const int k0 = p->kmin, k1 = p->kmin+p->kmax-1;
    const int ilo = (p->periodic1==1) ? i0 : std::max(i0,-p->origin_i), ihi = (p->periodic1==1) ? i1 : std::min(i1,p->gknox-1-p->origin_i);
    const int jlo = (p->periodic2==1) ? j0 : std::max(j0,-p->origin_j), jhi = (p->periodic2==1) ? j1 : std::min(j1,p->gknoy-1-p->origin_j);
    const int klo = (p->periodic3==1) ? k0 : std::max(k0,-p->origin_k), khi = (p->periodic3==1) ? k1 : std::min(k1,p->gknoz-1-p->origin_k);

    // the level set of the solid and the bed, slightly lowered: a surface on a cell face is closed
    const double eps = 1.0e-8*p->DXM;

    // and a corner of the cells on the surface within the rounding of the grid and the geometry (snap): the front
    // of a box at 0.6635 m on the 24th face of a grid of 0.0268333333 m had some faces fully open
    auto snap = [&](double f) { return fabs(f)<1.0e-5*p->DXM ? -eps : f; };

    auto phi = [&](int ii, int jj, int kk)
    {
        ii = std::max(ilo,std::min(ihi,ii));
        kk = std::max(klo,std::min(khi,kk));
        if(jd)
        jj = std::max(jlo,std::min(jhi,jj));
        else
        jj = 0;

        const double fs = !solids ? 0.0 : (exact ? sd[(ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin] : a->solid(ii,jj,kk));

        double f;
        if(solids && bed)
        f = std::min(fs,a->topo(ii,jj,kk));
        else if(solids)
        f = fs;
        else
        f = a->topo(ii,jj,kk);

        return f - eps;
    };

    // the cell widths, within the arrays
    auto dxn = [&](int ii) { return p->DXN[std::max(i0,std::min(i1,ii))+marge]; };
    auto dyn = [&](int jj) { return p->DYN[std::max(j0,std::min(j1,jj))+marge]; };
    auto dzn = [&](int kk) { return p->DZN[std::max(k0,std::min(k1,kk))+marge]; };

    // interpolation weights of the cell and its upper neighbour to the face between them
    auto wx = [&](int ii) { return dxn(ii+1)/(dxn(ii)+dxn(ii+1)); };
    auto wy = [&](int jj) { return jd ? dyn(jj+1)/(dyn(jj)+dyn(jj+1)) : 1.0; };
    auto wz = [&](int kk) { return dzn(kk+1)/(dzn(kk)+dzn(kk+1)); };

    // the level set at the corner (ii+1/2, jj+1/2, kk+1/2); 2D: at (ii+1/2, kk+1/2), interpolated
    // from the cells around it.  At an edge of the solid the level set has a kink and the
    // interpolation is too high (the corner of a box: the cell diagonally outside adds its distance,
    // the corner on the surface is found in the fluid, and the two faces of the box cell at it open
    // completely: a flow around the edge through the solid).  The means of the cells opposite each
    // other across the corner are equal where the level set is smooth (a curved surface of radius R:
    // they differ by h^2/(2R) at most).  Where they differ by more than solid_kink of the cell width,
    // the corner takes the lowest of them, lowered by solid_kink_low times the difference: towards
    // the solid (the corner of a box from DIVEMesh, S 10: lowest mean 0.26 h, difference 0.24 h)
    const double solid_kink = 0.15;
    const double solid_kink_low = 1.5;

    auto corner = [&](int ii, int jj, int kk)
    {
        const double ax = wx(ii), az = wz(kk);

        if(!jd)
        {
        const double f00 = phi(ii,jj,kk), f10 = phi(ii+1,jj,kk), f01 = phi(ii,jj,kk+1), f11 = phi(ii+1,jj,kk+1);
        const double m1 = 0.5*(f00+f11), m2 = 0.5*(f10+f01);
        const double mlo = std::min(m1,m2), mhi = std::max(m1,m2);

        if(mhi-mlo > solid_kink*std::min(dxn(ii),dzn(kk)))
        return mlo - solid_kink_low*(mhi-mlo);

        return snap(az*(ax*f00 + (1.0-ax)*f10) + (1.0-az)*(ax*f01 + (1.0-ax)*f11));
        }

        const double ay = wy(jj);

        const double f000 = phi(ii,jj,kk),     f100 = phi(ii+1,jj,kk),     f010 = phi(ii,jj+1,kk),     f110 = phi(ii+1,jj+1,kk);
        const double f001 = phi(ii,jj,kk+1),   f101 = phi(ii+1,jj,kk+1),   f011 = phi(ii,jj+1,kk+1),   f111 = phi(ii+1,jj+1,kk+1);
        const double m1 = 0.5*(f000+f111), m2 = 0.5*(f100+f011), m3 = 0.5*(f010+f101), m4 = 0.5*(f110+f001);
        const double mlo = std::min(std::min(m1,m2),std::min(m3,m4)), mhi = std::max(std::max(m1,m2),std::max(m3,m4));

        if(mhi-mlo > solid_kink*std::min(dxn(ii),std::min(dyn(jj),dzn(kk))))
        return mlo - solid_kink_low*(mhi-mlo);

        return snap(ay*(az*(ax*f000 + (1.0-ax)*f100) + (1.0-az)*(ax*f001 + (1.0-ax)*f101))
            + (1.0-ay)*(az*(ax*f010 + (1.0-ax)*f110) + (1.0-az)*(ax*f011 + (1.0-ax)*f111)));
    };

    // a solid of one cell across the direction of the face (the face between the cells c and c+e,
    // one of them in the solid, the cells before and after it in the fluid)
    auto thin = [&](int ii, int jj, int kk, int di, int dj, int dk)
    {
        const bool P = phi(ii,jj,kk)<=0.0, N = phi(ii+di,jj+dj,kk+dk)<=0.0;
        if(P && !N && phi(ii-di,jj-dj,kk-dk)>0.0)
        return true;
        if(N && !P && phi(ii+2*di,jj+2*dj,kk+2*dk)>0.0)
        return true;
        return false;
    };

    // all faces between two cells of the arrays (the ghost cells as well: the cells with all faces
    // closed, solid_cell_closed)
    const int ja = jd ? j0 : 0, jb = jd ? j1 : 0;

    for(i=i0; i<i1; ++i)
    for(j=ja; j<=jb; ++j)
    for(k=k0; k<=k1; ++k)
    {
        double A;
        if(jd)
        A = solid_cut_quad(corner(i,j-1,k-1),corner(i,j,k-1),corner(i,j,k),corner(i,j-1,k));
        else
        A = solid_cut_line(corner(i,j,k-1),corner(i,j,k));

        if(thin(i,j,k,1,0,0))
        A = 0.0;

        a->apx(i,j,k) = clip(A);
    }

    if(jd)
    for(i=i0; i<=i1; ++i)
    for(j=j0; j<j1; ++j)
    for(k=k0; k<=k1; ++k)
    {
        double A = solid_cut_quad(corner(i-1,j,k-1),corner(i,j,k-1),corner(i,j,k),corner(i-1,j,k));

        if(thin(i,j,k,0,1,0))
        A = 0.0;

        a->apy(i,j,k) = clip(A);
    }

    for(i=i0; i<=i1; ++i)
    for(j=ja; j<=jb; ++j)
    for(k=k0; k<k1; ++k)
    {
        double A;
        if(jd)
        A = solid_cut_quad(corner(i-1,j-1,k),corner(i,j-1,k),corner(i,j,k),corner(i-1,j,k));
        else
        A = solid_cut_line(corner(i-1,j,k),corner(i,j,k));

        if(thin(i,j,k,0,0,1))
        A = 0.0;

        a->apz(i,j,k) = clip(A);
    }

    // The faces next to an edge of a solid, where the interpolation to the corners fails: from the geometry of the grid file
    // (edge_open).  The corner lowered by hand (solid_kink_low) was right for the level set along the grid lines; with the exact
    // distance of the cells the opening under a gate, its lip on a grid node, was closed to 69 % in its last
    // face: the water was squeezed through it, and the jet lost 3 % of its momentum
    if(exact)
    {
        std::vector<char> kink(ncell,0);
        auto id = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmax + ((jd ? jj : 0)-p->jmin)*p->kmax + kk-p->kmin; };

        // the corners within the domain, with solids nearer than the bed around them
        const int di0 = std::max(i0,-p->origin_i), di1 = std::min(i1,p->gknox-1-p->origin_i);
        const int dj0 = jd ? std::max(j0,-p->origin_j) : 0, dj1 = jd ? std::min(j1,p->gknoy-1-p->origin_j) : 1;
        const int dk0 = std::max(k0,-p->origin_k), dk1 = std::min(k1,p->gknoz-1-p->origin_k);

        // and those on its boundary (phi: the cell next to it), 1 where the boundary lies in the arrays.  Without them the
        // faces of the cells at the boundary kept the rule of corner(): 0.34 to 0.69 open next to the vertical
        // edges of a box in the lowest layer, instead of 1
        const int bi0 = (p->periodic1!=1 && -p->origin_i>i0) ? 1 : 0, bi1 = (p->periodic1!=1 && p->gknox-1-p->origin_i<i1) ? 1 : 0;
        const int bj0 = (jd && p->periodic2!=1 && -p->origin_j>j0) ? 1 : 0, bj1 = (jd && p->periodic2!=1 && p->gknoy-1-p->origin_j<j1) ? 1 : 0;
        const int bk0 = (p->periodic3!=1 && -p->origin_k>k0) ? 1 : 0, bk1 = (p->periodic3!=1 && p->gknoz-1-p->origin_k<k1) ? 1 : 0;

        for(int ii=di0-bi0; ii<di1+bi1; ++ii)
        for(int jj=dj0-bj0; jj<dj1+bj1; ++jj)
        for(int kk=dk0-bk0; kk<dk1+bk1; ++kk)
        {
            double f[8];
            bool soil = false;
            for(int s=0; s<(jd ? 8 : 4); ++s)
            {
                const int i2 = std::max(ilo,std::min(ihi,ii+(s&1))), k2 = std::max(klo,std::min(khi,kk+((s>>1)&1)));
                const int j2 = jd ? std::max(jlo,std::min(jhi,jj+((s>>2)&1))) : 0;
                f[s] = phi(i2,j2,k2);
                soil = soil || (bed && a->topo(i2,jd ? j2 : 0,k2)<sd[id(i2,j2,k2)]);
            }
            if(soil)
            continue;

            double mlo = 1.0e20, mhi = -1.0e20, w = std::min(dxn(ii),dzn(kk));
            for(int s=0; s<(jd ? 4 : 2); ++s)
            {
                const double v = 0.5*(f[s]+f[(jd ? 7 : 3)-s]);
                mlo = std::min(mlo,v);
                mhi = std::max(mhi,v);
            }
            if(jd)
            w = std::min(w,dyn(jj));

            // the difference is of the size of the error of the corner: also where the corner is so close to the surface
            // that its side is in doubt (a wall on the faces of the grid, 1.35 cells from the edge: open instead of closed)
            const double diff = mhi-mlo;

            if(diff > solid_kink*w || (diff > 1.0e-3*w && fabs(corner(ii,jj,kk)) < diff))
            kink[id(ii,jj,kk)] = 1;
        }

        // the faces with such a corner, all of their corners within the domain or on its boundary
        std::vector<edge_face> ef;
        for(int c=0; c<3; ++c)
        if(c!=1 || jd)
        for(int ii=di0+(c==0 ? 0 : 1-bi0); ii<di1+(c==0 ? 0 : bi1); ++ii)
        for(int jj=(jd ? dj0+(c==1 ? 0 : 1-bj0) : 0); jj<dj1+(c==1 ? 0 : bj1); ++jj)
        for(int kk=dk0+(c==2 ? 0 : 1-bk0); kk<dk1+(c==2 ? 0 : bk1); ++kk)
        {
            const int bi = c==0 ? 0 : 1, bj = (c==1 || !jd) ? 0 : 1, bk = c==2 ? 0 : 1;
            bool any = false;
            for(int x=0; x<=bi; ++x)
            for(int y=0; y<=bj; ++y)
            for(int z=0; z<=bk; ++z)
            any = any || kink[id(ii-x,jj-y,kk-z)]!=0;

            if(!any || thin(ii,jj,kk,c==0,c==1,c==2))
            continue;

            edge_face q;
            q.c = c; q.i = ii; q.j = jj; q.k = kk;
            ef.push_back(q);
        }

        edge_open(p,sd,ef);

        for(const edge_face &q : ef)
        (q.c==0 ? static_cast<field&>(a->apx) : (q.c==1 ? static_cast<field&>(a->apy) : static_cast<field&>(a->apz)))(q.i,q.j,q.k) = clip(q.A);

        // A solid of one cell (thin): its faces are closed, as a wall in the middle of the cell leaves them open.  But the cell
        // at the crest of a ramp or at the tip of a wedge is one as well, where its centre lies in the solid: its faces were
        // closed, a step in front of the crest, in 5 of 7 positions of the crest in its cell.  The jet of a ski jump
        // (33 degrees, 10 cells of water) left it up to 7 degrees too steep.  Such a cell stands on the solid: a neighbour beside
        // it, across which the solid goes on, and more than half of the face to it closed.  Its faces are as open as the geometry
        // has them; two faces fully open are those of a wall across the cell
        std::vector<edge_face> tf;
        for(int c=0; c<3; ++c)
        if(c!=1 || jd)
        for(int ii=di0+(c==0 ? 1 : 1-bi0); ii<di1+(c==0 ? 0 : bi1); ++ii)
        for(int jj=(jd ? dj0+(c==1 ? 1 : 1-bj0) : 0); jj<(jd ? dj1+(c==1 ? 0 : bj1) : 1); ++jj)
        for(int kk=dk0+(c==2 ? 1 : 1-bk0); kk<dk1+(c==2 ? 0 : bk1); ++kk)
        {
            const int e[3] = {c==0,c==1,c==2};
            auto cell = [&](int s, int t, int d) { return phi(ii+s*e[0]+(t==0 ? d : 0),jj+s*e[1]+(t==1 ? d : 0),kk+s*e[2]+(t==2 ? d : 0)); };

            if(cell(0,0,0)>0.0 || cell(-1,0,0)<=0.0 || cell(1,0,0)<=0.0)
            continue;

            bool soil = false;
            for(int s=-1; s<2; ++s)
            soil = soil || (bed && a->topo(ii+s*e[0],jj+s*e[1],kk+s*e[2])<sd[id(ii+s*e[0],jj+s*e[1],kk+s*e[2])]);

            bool stands = false;
            for(int t=0; t<3; ++t)
            if(t!=c && (t!=1 || jd))
            for(int d=-1; d<2; d+=2)
            {
                const field &ap = t==0 ? static_cast<field&>(a->apx) : (t==1 ? static_cast<field&>(a->apy) : static_cast<field&>(a->apz));
                const int low = d<0 ? 1 : 0;
                const int at = (t==0 ? ii : (t==1 ? jj : kk)) + d;

                if(at<(t==0 ? di0 : (t==1 ? dj0 : dk0)) || at>(t==0 ? di1 : (t==1 ? dj1 : dk1)))
                continue;

                stands = stands || (cell(0,t,d)<=0.0 && (cell(-1,t,d)<=0.0 || cell(1,t,d)<=0.0)
                                    && ap.V[id(ii-(t==0 ? low : 0),jj-(t==1 ? low : 0),kk-(t==2 ? low : 0))]<0.5);
            }

            if(soil || !stands)
            continue;

            for(int s=1; s>=0; --s)
            {
                edge_face q;
                q.c = c; q.i = ii-s*e[0]; q.j = jj-s*e[1]; q.k = kk-s*e[2];
                tf.push_back(q);
            }
        }

        edge_open(p,sd,tf);

        for(size_t n=0; n<tf.size(); n+=2)
        if(std::min(tf[n].A,tf[n+1].A)<1.0-1.0e-6)
        for(size_t s=n; s<n+2; ++s)
        {
            const edge_face &q = tf[s];
            (q.c==0 ? static_cast<field&>(a->apx) : (q.c==1 ? static_cast<field&>(a->apy) : static_cast<field&>(a->apz)))(q.i,q.j,q.k) = clip(q.A);
        }
    }

    // the faces at the partition edges: both ranks the value of the rank of the lower cell
    pgc->start1(p,a->apx,10);
    pgc->start2(p,a->apy,11);
    pgc->start3(p,a->apz,12);
}

// D 1 2: the pressure of the cells with all faces closed (inside a solid), from the fluid.
//
// A closed cell has no row in the pressure correction; its pressure stayed that of the start.  The
// forces on a solid (P 81, the pressure a quarter of a cell off the surface, interpolated from the
// cells around it), the pressure probes next to a wall and the printed field read it.  Four layers
// of closed cells take the pressure of their neighbours towards the fluid (the mean over them),
// with the hydrostatic difference between the cell centres: constant along the normal of the wall
// for the dynamic part, exact for water at rest.  The cells deeper inside: 0.
void solid_press_extend(lexer *p, fdm *a, ghostcell *pgc, field &press, int gcval)
{
    if(p->D1!=2 || a->apx.V==nullptr || !a->ap_done)
    return;

    int i,j,k;
    const int marge = increment::marge;
    const double unset = 1.0e30;
    const bool jd = p->j_dir==1;

    std::vector<int> closed;
    LOOP
    if(solid_cell_closed(p,a,i,j,k))
    {
    closed.push_back(IJK);
    press(i,j,k) = unset;
    }

    // (level 0: all ranks together, the halo updates below are collective)
    if((p->amr_patch==0 ? pgc->globalisum((int)closed.size()) : (int)closed.size())==0)
    return;

    pgc->start4(p,press,gcval);

    std::vector<double> val;

    for(int layer=0; layer<press_layers; ++layer)
    {
        val.assign(closed.size(),unset);

        int q=0;
        LOOP
        if(solid_cell_closed(p,a,i,j,k))
        {
            if(press(i,j,k)>0.5*unset)
            {
            double sum = 0.0;
            int num = 0;

            auto take = [&](int ii, int jj, int kk, double gx, double gy, double gz)
            {
                if(p->flag4[(ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin]<=0)
                return;
                const double pn = press(ii,jj,kk);
                if(pn>0.5*unset)
                return;
                // a patch of the mesh refinement: the cells around it are filled from the other grids,
                // a closed one of them holds no pressure of the flow
                if(p->amr_patch>0 && (ii<0 || ii>=p->knox || jj<0 || jj>=p->knoy || kk<0 || kk>=p->knoz)
                   && solid_cell_closed(p,a,ii,jj,kk))
                return;
                // hydrostatic from the neighbour to the cell (gx, gy, gz: the way times the gravity)
                sum += pn + a->ro(ii,jj,kk)*(gx+gy+gz);
                ++num;
            };

            take(i-1,j,k, p->W20*p->DXP[IM1],0.0,0.0);
            take(i+1,j,k,-p->W20*p->DXP[IP],0.0,0.0);
            if(jd)
            {
            take(i,j-1,k,0.0, p->W21*p->DYP[JM1],0.0);
            take(i,j+1,k,0.0,-p->W21*p->DYP[JP],0.0);
            }
            take(i,j,k-1,0.0,0.0, p->W22*p->DZP[KM1]);
            take(i,j,k+1,0.0,0.0,-p->W22*p->DZP[KP]);

            if(num>0)
            val[q] = sum/double(num);
            }
        ++q;
        }

        q=0;
        LOOP
        if(solid_cell_closed(p,a,i,j,k))
        {
            if(val[q]<0.5*unset)
            press(i,j,k) = val[q];
        ++q;
        }

        // the last layer: the cells left are deeper inside
        if(layer==press_layers-1)
        LOOP
        if(press(i,j,k)>0.5*unset)
        press(i,j,k) = 0.0;

        pgc->start4(p,press,gcval);
    }
}
