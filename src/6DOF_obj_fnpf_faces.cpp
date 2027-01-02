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

#include"6DOF_obj_fnpf.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"fnpf_laplace_body_bc.h"
#include<algorithm>

// The part of every cell face that the hull closes (FNPF).
//
// With whole nodes inside or outside the body, the hull is a staircase that lies up to half a cell off
// the real one. The error of the wave made by a moving hull is of first order in the cell size and
// changes its sign with the position of the layers at the bottom: a section of 0.8 m x 0.2 m at 0.04 m
// made heave waves 25 % too low, the damping of its motions with them, and the mean force of waves on
// the free section came out more than twice too high. The faces are therefore closed by the part the
// hull covers, and that part carries the normal velocity of the hull (fnpf_body_bc),
//     flux = (1 - a) d(f)/dn + a V.n,
// which is of second order (Ng, Min and Gibou 2009, J. Comput. Phys. 228).
//
// The corners of the cell faces: x and y the cell faces of the grid, z half way between the sigma nodes,
// the mean of the columns that meet in the corner. Inside or outside the body by the parity of the
// vertical ray through the corner; on the edges between a corner inside and one outside the crossing with
// the hull, from the ray (vertical edges) or the triangles (horizontal edges). The closed part of a face
// is the area of the polygon through the corners inside and the crossings.

namespace
{
    // the closed part of the unit square with the corners 0 (0,0), 1 (1,0), 2 (1,1), 3 (0,1); in: inside the
    // body, t: the crossing on the edges 0-1, 1-2, 3-2, 0-3, from the first corner of each
    double closed_quad(const bool *in, const double *t)
    {
        const int n = in[0] + in[1] + in[2] + in[3];
        
        if(n==0 || n==4)
        return n==4 ? 1.0 : 0.0;
        
        static const double cx[4] = {0.0,1.0,1.0,0.0}, cy[4] = {0.0,0.0,1.0,1.0};
        const double ex[4] = {t[0],1.0,t[2],0.0}, ey[4] = {0.0,t[1],1.0,t[3]};
        double px[8],py[8];
        int np=0;
        
        for(int q=0; q<4; ++q)
        {
            if(in[q])
            {
            px[np] = cx[q];
            py[np] = cy[q];
            ++np;
            }
            
            if(in[q]!=in[(q+1)%4])
            {
            px[np] = ex[q];
            py[np] = ey[q];
            ++np;
            }
        }
        
        double a=0.0;
        for(int q=0; q<np; ++q)
        {
            const int r = (q+1)%np;
            a += px[q]*py[r] - px[r]*py[q];
        }
        
        return 0.5*fabs(a);
    }
    
    // the closed part of an edge with the crossing t from its first end
    double closed_edge(bool in0, bool in1, double t)
    {
        if(in0==in1)
        return in0 ? 1.0 : 0.0;
        
        return in0 ? t : 1.0-t;
    }
}

void sixdof_obj_fnpf::face_cuts_fnpf(lexer *p, fdm_fnpf *c, double *FBF, const vector<int> &forced, bool ghosts)
{
    // FBF comes in with the nodes inside the body by their position (ray_cast_fnpf) and goes out with
    //     id   body nodes: every face of the cell closed, or open to less than open_min: through a sliver the flux
    //          of the closed part, which no longer adds up with the rounded faces, would drive a large gradient
    //     -id  nodes next to the hull: a part of the faces closed, an unknown of the Laplace equation also
    //          when the node itself lies inside the hull
    // forced: nodes that stay body nodes (X 27). ghosts: the ghost columns of the rank hold the sigma grid
    const double id = double(n6DOF+1);
    const int sI = p->jmax*p->kmaxF;
    const int sJ = p->kmaxF;
    const bool d3 = (p->j_dir==1);
    const double amin = 0.01;     // faces closed or open to less than this count as open or closed
    
    // curvilinear grid (G 50): whole nodes
    if(p->geo_curv==1 || tricount==0)
    return;
    
    const double ox = 0.1234567891e-6*p->DXM;    // against rays through edges and vertices (geo_raycast)
    const double oy = 0.3141592653e-6*p->DXM;
    
    // the columns of the body
    double xmin=1.0e20, xmax=-1.0e20, ymin=1.0e20, ymax=-1.0e20;
    for(int n=0; n<tricount; ++n)
    for(int q=0; q<3; ++q)
    {
        xmin = MIN(xmin,tri_x[n][q]); xmax = MAX(xmax,tri_x[n][q]);
        ymin = MIN(ymin,tri_y[n][q]); ymax = MAX(ymax,tri_y[n][q]);
    }
    
    const double *XN = &p->XN[marge], *YN = &p->YN[marge];
    
    int i0=0, i1=p->knox-1, j0=0, j1=p->knoy-1;
    while(i0<=i1 && XN[i0+1]<xmin) ++i0;
    while(i1>=i0 && XN[i1]>xmax) --i1;
    if(d3)
    {
    while(j0<=j1 && YN[j0+1]<ymin) ++j0;
    while(j1>=j0 && YN[j1]>ymax) --j1;
    }
    
    if(i0>i1 || j0>j1)
    return;
    
    // and their neighbours: the hull can lie on a cell face
    i0 = MAX(i0-1,0);
    i1 = MIN(i1+1,p->knox-1);
    if(d3)
    {
    j0 = MAX(j0-1,0);
    j1 = MIN(j1+1,p->knoy-1);
    }
    
    // the corners I = i0 .. i1+1, J = j0 .. j1+1 (2D: one line in the mid-plane of the body), K = 0 .. knoz
    const int NI = i1-i0+2;
    const int NJ = d3 ? j1-j0+2 : 1;
    const int NK = p->knoz+1;
    const double ymid = 0.5*(ymin+ymax);
    const size_t N = size_t(NI)*NJ*NK;
    
    auto X = [&](int I) {return XN[i0+I] + ox;};
    auto Y = [&](int J) {return (d3 ? YN[j0+J] : ymid) + oy;};
    auto L = [&](int I, int J, int K) {return (size_t(I)*NJ + J)*NK + K;};
    auto Q = [&](int ii, int jj, int kk) {return (ii-p->imin)*sI + (jj-p->jmin)*sJ + kk-p->kmin;};
    
    vector<double> &zc = cut_z;
    vector<float> *ct = cut_t;
    vector<char> &in = cut_in;
    zc.assign(N,0.0);
    in.assign(N,0);
    for(int m=0; m<3; ++m)
    ct[m].assign(N,0.5f);
    
    for(int I=0; I<NI; ++I)
    for(int J=0; J<NJ; ++J)
    {
        int cq[4], nc=0;
        for(int a=-1; a<=0; ++a)
        for(int b=(d3 ? -1 : 0); b<=0; ++b)
        {
            const int ii = i0+I+a, jj = j0+J+b;
            if(!ghosts && (ii<0 || ii>=p->knox || jj<0 || jj>=p->knoy))
            continue;
            const int q = Q(ii,jj,0);
            if(p->flag7[q]>0)
            cq[nc++] = q;
        }
        
        for(int K=0; K<NK; ++K)
        {
            double z=0.0;
            for(int m=0; m<nc; ++m)
            z += (K==0) ? p->ZSN[cq[m]] : 0.5*(p->ZSN[cq[m]+K-1] + p->ZSN[cq[m]+K]);
            zc[L(I,J,K)] = (nc>0) ? z/double(nc) : 1.0e20;
        }
    }
    
    // the vertical rays through the corners, and the crossings of the horizontal edges
    vector<vector<double>> &hits = cut_hits;
    hits.resize(size_t(NI)*NJ);
    for(auto &h : hits)
    h.clear();
    
    // the edges along x (dir 0, in the planes y = Y(J)) or along y (dir 1, in the planes x = X(I)) that the
    // triangle crosses
    auto edges = [&](int dir, const double *tu, const double *tv, const double *tz, int V0, int V1, int NU)
    {
        // u: along the edges, v: the coordinate of the plane
        for(int Vp=V0; Vp<=V1; ++Vp)
        {
            const double v = dir==0 ? Y(Vp) : X(Vp);
            double u[3], z[3];
            int ns=0;
            
            for(int a=0; a<3 && ns<2; ++a)
            {
                const int b = (a+1)%3;
                if((tv[a]<=v)!=(tv[b]<=v))
                {
                const double s = (v-tv[a])/(tv[b]-tv[a]);
                u[ns] = tu[a] + s*(tu[b]-tu[a]);
                z[ns] = tz[a] + s*(tz[b]-tz[a]);
                ++ns;
                }
            }
            
            if(ns<2)
            continue;
            
            const double ulo = MIN(u[0],u[1]), uhi = MAX(u[0],u[1]);
            const double zlo = MIN(z[0],z[1]), zhi = MAX(z[0],z[1]);
            
            for(int U=0; U<NU-1; ++U)
            {
                const double ua = dir==0 ? X(U) : Y(U), ub = dir==0 ? X(U+1) : Y(U+1);
                if(ub<ulo)
                continue;
                if(ua>uhi)
                break;
                
                const size_t la = dir==0 ? L(U,Vp,0) : L(Vp,U,0), lb = dir==0 ? L(U+1,Vp,0) : L(Vp,U+1,0);
                
                for(int K=0; K<NK; ++K)
                {
                    const double za = zc[la+K], zb = zc[lb+K];
                    if(MAX(za,zb)<zlo || MIN(za,zb)>zhi)
                    continue;
                    
                    // the height of the triangle's line over the edge at its two ends
                    const double f = (zb-za)/(ub-ua);
                    const double d0 = z[0] - za - f*(u[0]-ua);
                    const double d1 = z[1] - za - f*(u[1]-ua);
                    if((d0<=0.0)==(d1<=0.0))
                    continue;
                    
                    const double uc = u[0] + d0/(d0-d1)*(u[1]-u[0]);
                    if(uc>=ua && uc<=ub)
                    ct[dir][la+K] = float((uc-ua)/(ub-ua));
                }
            }
        }
    };
    
    for(int n=0; n<tricount; ++n)
    {
        const double *tx = tri_x[n], *ty = tri_y[n], *tz = tri_z[n];
        const double txl = MIN(tx[0],MIN(tx[1],tx[2])), txh = MAX(tx[0],MAX(tx[1],tx[2]));
        const double tyl = MIN(ty[0],MIN(ty[1],ty[2])), tyh = MAX(ty[0],MAX(ty[1],ty[2]));
        
        // the corner lines within the extent of the triangle
        int I0=int(std::lower_bound(XN+i0,XN+i0+NI,txl-ox)-(XN+i0));
        int I1=int(std::upper_bound(XN+i0,XN+i0+NI,txh-ox)-(XN+i0))-1;
        int J0=0, J1=0;
        if(d3)
        {
        J0 = int(std::lower_bound(YN+j0,YN+j0+NJ,tyl-oy)-(YN+j0));
        J1 = int(std::upper_bound(YN+j0,YN+j0+NJ,tyh-oy)-(YN+j0))-1;
        }
        else
        if(Y(0)<tyl || Y(0)>tyh)
        continue;
        
        const double det = (ty[1]-ty[2])*(tx[0]-tx[2]) + (tx[2]-tx[1])*(ty[0]-ty[2]);
        
        if(fabs(det)>=1.0e-30)
        for(int I=I0; I<=I1; ++I)
        for(int J=J0; J<=J1; ++J)
        {
            const double xr=X(I), yr=Y(J);
            const double l0 = ((ty[1]-ty[2])*(xr-tx[2]) + (tx[2]-tx[1])*(yr-ty[2]))/det;
            const double l1 = ((ty[2]-ty[0])*(xr-tx[2]) + (tx[0]-tx[2])*(yr-ty[2]))/det;
            const double l2 = 1.0 - l0 - l1;
            if(l0>=0.0 && l1>=0.0 && l2>=0.0)
            hits[size_t(I)*NJ+J].push_back(l0*tz[0] + l1*tz[1] + l2*tz[2]);
        }
        
        edges(0,tx,ty,tz,J0,J1,NI);
        
        if(d3)
        edges(1,ty,tx,tz,I0,I1,NJ);
    }
    
    for(int I=0; I<NI; ++I)
    for(int J=0; J<NJ; ++J)
    {
        vector<double> &h = hits[size_t(I)*NJ+J];
        if(h.empty())
        continue;
        
        // coincident crossings (a ray through a shared edge) count once
        sort(h.begin(),h.end());
        size_t nu=1;
        for(size_t m=1; m<h.size(); ++m)
        if(h[m]-h[nu-1]>1.0e-9*p->DXM)
        h[nu++] = h[m];
        h.resize(nu);
        
        for(int K=0; K<NK; ++K)
        {
            const size_t l = L(I,J,K);
            int cnt=0;
            for(double z : h)
            if(z>zc[l])
            ++cnt;
            in[l] = char(cnt%2);
        }
        
        for(int K=0; K<NK-1; ++K)
        {
            const size_t l = L(I,J,K);
            if(in[l]!=in[l+1])
            for(double z : h)
            if(z>zc[l] && z<=zc[l+1])
            {
            ct[2][l] = float((z-zc[l])/MAX(zc[l+1]-zc[l],1.0e-20));
            break;
            }
        }
    }
    
    // the faces: FBx between a node and its neighbour in x (stored at the node with the lower index), FBy, FBz
    auto snap = [&](double a) {return a<amin ? 0.0 : (a>1.0-amin ? 1.0 : a);};
    auto add = [](double &f, double a) {f = MIN(f+a,1.0);};
    
    for(int I=0; I<NI; ++I)
    for(int J=0; J<MAX(NJ-1,1); ++J)
    for(int K=0; K<NK-1; ++K)
    {
        double a;
        if(d3)
        {
        const size_t l=L(I,J,K), m=L(I,J+1,K);
        const bool s[4] = {in[l]!=0,in[m]!=0,in[m+1]!=0,in[l+1]!=0};
        const double t[4] = {ct[1][l],ct[2][m],ct[1][l+1],ct[2][l]};
        a = closed_quad(s,t);
        }
        else
        {
        const size_t l=L(I,0,K);
        a = closed_edge(in[l]!=0,in[l+1]!=0,ct[2][l]);
        }
        
        a = snap(a);
        if(a>0.0)
        add(c->FBx[Q(i0+I-1,j0+J,K)],a);
    }
    
    if(d3)
    for(int I=0; I<NI-1; ++I)
    for(int J=0; J<NJ; ++J)
    for(int K=0; K<NK-1; ++K)
    {
        const size_t l=L(I,J,K), m=L(I+1,J,K);
        const bool s[4] = {in[l]!=0,in[m]!=0,in[m+1]!=0,in[l+1]!=0};
        const double t[4] = {ct[0][l],ct[2][m],ct[0][l+1],ct[2][l]};
        const double a = snap(closed_quad(s,t));
        if(a>0.0)
        add(c->FBy[Q(i0+I,j0+J-1,K)],a);
    }
    
    // FBz: between the node K-1 and the node K
    for(int I=0; I<NI-1; ++I)
    for(int J=0; J<MAX(NJ-1,1); ++J)
    for(int K=1; K<NK; ++K)
    {
        double a;
        if(d3)
        {
        const size_t l=L(I,J,K), m=L(I+1,J,K), r=L(I+1,J+1,K), o=L(I,J+1,K);
        const bool s[4] = {in[l]!=0,in[m]!=0,in[r]!=0,in[o]!=0};
        const double t[4] = {ct[0][l],ct[1][m],ct[0][o],ct[1][l]};
        a = closed_quad(s,t);
        }
        else
        {
        const size_t l=L(I,0,K), m=L(I+1,0,K);
        a = closed_edge(in[l]!=0,in[m]!=0,ct[0][l]);
        }
        
        a = snap(a);
        if(a>0.0)
        add(c->FBz[Q(i0+I,j0+J,K-1)],a);
    }
    
    // the nodes below the free surface by the faces of their cells
    for(int I=0; I<NI-1; ++I)
    for(int J=0; J<MAX(NJ-1,1); ++J)
    {
        const int ii=i0+I, jj=j0+J;
        for(int K=0; K<p->knoz; ++K)
        {
            const int q = Q(ii,jj,K);
            
            if(p->flag7[q]<=0)
            continue;
            
            const double f[6] = {c->FBx[q-sI], c->FBx[q], d3 ? c->FBy[q-sJ] : 1.0, d3 ? c->FBy[q] : 1.0,
                                 K>0 ? c->FBz[q-1] : 1.0, c->FBz[q]};
            
            double open=0.0;
            bool cut=false;
            for(int m=0; m<6; ++m)
            {
            open = MAX(open,1.0-f[m]);
            cut = cut || (f[m]>0.0 && !(m==2 && !d3) && !(m==3 && !d3) && !(m==4 && K==0));
            }
            
            const bool own = fabs(fabs(FBF[q])-id)<0.5;
            
            if(open<fnpf_body_bc::open_min)
            FBF[q] = id;
            
            else
            if(cut && (own || FBF[q]<0.5))
            FBF[q] = -id;
            
            else
            if(own)
            FBF[q] = 0.0;
        }
    }
    
    for(int q : forced)
    FBF[q] = id;
}

int sixdof_obj_fnpf::hull_i(lexer *p, double x)
{
    // position::posf_i: the interval of the cell centres that holds x
    const double *const X = &p->XP[marge];
    const int hi = p->knox-p->ulast;
    
    if(x>=X[0] && x<X[hi])
    return int(std::upper_bound(X,X+hi,x)-X) - 1;
    
    if(!hull_par)
    return p->posf_i(x);
    
    hull_odd = true;
    return 0;
}

int sixdof_obj_fnpf::hull_j(lexer *p, double y)
{
    if(p->j_dir==0)
    return 0;
    
    const double *const Y = &p->YP[marge];
    const int hi = p->knoy-p->vlast;
    
    if(y>=Y[0] && y<Y[hi])
    return int(std::upper_bound(Y,Y+hi,y)-Y) - 1;
    
    if(!hull_par)
    return p->posf_j(y);
    
    hull_odd = true;
    return 0;
}

int sixdof_obj_fnpf::hull_k(lexer *p, int i, int j, double x, double y, double z)
{
    // the layer 0 .. knoz-1 of the sigma grid at x, y (between the columns i, i+1 and j, j+1) that holds z, the first or
    // last one below the bed or above the free surface. position::posc_sig finds none for a point on the free surface
    // within round-off and gives that of its last call then, the layer at another point of the hull
    if(p->geo_curv==1)
    return MAX(0,MIN(p->posc_sig(i,j,x,y,z),p->knoz-1));
    
    if(p->j_dir==0)
    j = 0;
    
    const int k = 0, q0 = FIJK;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    const double *const Zs = p->ZSN;
    
    auto Z = [&](int kk) -> double
    {
        const int q = q0+kk;
        
        if(p->j_dir==0)
        return ((Zs[q+sI] - Zs[q])/p->DXP[IP])*(x - p->XP[IP]) + Zs[q];
        
        return ((Zs[q+sI] - Zs[q])/p->DXP[IP])*(x - p->XP[IP]) + ((Zs[q+sJ] - Zs[q])/p->DYP[JP])*(y - p->YP[JP]) + Zs[q];
    };
    
    int lo = 0, hi = p->knoz;
    
    // (above the top node of the column i, j: the last layer, as posc_sig)
    if(z>Zs[q0+hi])
    return hi-1;
    
    if(z<Zs[q0])
    return 0;
    
    while(hi-lo>1)
    {
        const int m = (lo+hi)/2;
        
        if(z<Z(m))
        hi = m;
        else
        lo = m;
    }
    
    return lo;
}

double sixdof_obj_fnpf::hull_slice(lexer *p, slice &f, double x, double y)
{
    // interpolation::ccslipol4: linear between the cell centres, over the columns of the grid only
    if(p->geo_curv==1)
    return p->ccslipol4(f,x,y);
    
    const int i = hull_i(p,x), j = hull_j(p,y);
    const double wa = (p->XP[IP1]-x)/p->DXP[IP];
    double wb = (p->YP[JP1]-y)/p->DYP[JP];
    
    const bool c1 = p->flagslice4[IJ]>0, c3 = p->flagslice4[Ip1J]>0;
    
    if(p->j_dir==0)
    return c1 && c3 ? wa*f(i,j) + (1.0-wa)*f(i+1,j) : (c1 ? f(i,j) : (c3 ? f(i+1,j) : 0.0));
    
    const bool c2 = p->flagslice4[IJp1]>0, c4 = p->flagslice4[Ip1Jp1]>0;
    
    // no column of the grid at the point (land): 0, ccslipol4 takes the values of its last call
    if(!c1 && !c2 && !c3 && !c4)
    return 0.0;
    
    const double x1 = c1 && c3 ? wa*f(i,j) + (1.0-wa)*f(i+1,j) : (c1 ? f(i,j) : (c3 ? f(i+1,j) : 0.0));
    const double x2 = c2 && c4 ? wa*f(i,j+1) + (1.0-wa)*f(i+1,j+1) : (c2 ? f(i,j+1) : (c4 ? f(i+1,j+1) : 0.0));
    
    if(!c1 && !c3)
    wb = 0.0;
    
    if(!c2 && !c4)
    wb = 1.0;
    
    return wb*x1 + (1.0-wb)*x2;
}

void sixdof_obj_fnpf::hull_point_set(lexer *p, fdm_fnpf *c, const Eigen::Vector3d &x, const Eigen::Vector3d &nrm, hull_point &H)
{
    // Linear in the cell of the nodes around the point. A node that is no unknown (body node), or that lies more than
    // half a cell inside the hull and may hold the water of the other side of a thin part, takes the value of the next
    // node towards the water in the direction the hull faces, continued with the gradient at the hull,
    //     f_q = f_r + V_e*(x_q - x_r),
    // as extrapolate, but from this side only: a plate of one or two cells keeps its pressure difference.
    // At the free surface the value there: the pressure is 0 at the waterline.
    H.n = 0;
    H.c = 0.0;
    
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    const bool d3 = (p->j_dir==1);
    auto Q = [&](int ii, int jj, int kk) {return (ii-p->imin)*sI + (jj-p->jmin)*sJ + kk-p->kmin;};
    
    const int i0 = hull_i(p,x(0));
    const int j0 = d3 ? hull_j(p,x(1)) : 0;
    const bool top = x(2)>=hull_slice(p,c->WL,x(0),x(1)) + hull_slice(p,c->bed,x(0),x(1));
    const int k0 = top ? p->knoz-1 : hull_k(p,i0,j0,x(0),x(1),x(2));
    
    const double *XP = &p->XP[marge], *YP = &p->YP[marge];
    const double wx = MAX(0.0,MIN(1.0,(x(0)-XP[i0])/(XP[i0+1]-XP[i0])));
    const double wy = d3 ? MAX(0.0,MIN(1.0,(x(1)-YP[j0])/(YP[j0+1]-YP[j0]))) : 0.0;
    
    auto Z = [&](int kk)
    {
        double z = (1.0-wx)*p->ZSN[Q(i0,j0,kk)] + wx*p->ZSN[Q(i0+1,j0,kk)];
        if(d3)
        z += wy*((1.0-wx)*(p->ZSN[Q(i0,j0+1,kk)]-p->ZSN[Q(i0,j0,kk)]) + wx*(p->ZSN[Q(i0+1,j0+1,kk)]-p->ZSN[Q(i0+1,j0,kk)]));
        return z;
    };
    const double z0 = Z(k0), z1 = Z(k0+1);
    const double wz = top ? 1.0 : MAX(0.0,MIN(1.0,(x(2)-z0)/MAX(z1-z0,1.0e-20)));
    
    // the direction of the grid that the hull faces, in cells
    const double dx = XP[i0+1]-XP[i0], dy = d3 ? YP[j0+1]-YP[j0] : 0.0, dz = z1-z0;
    const double half = 0.5*(fabs(nrm(0))*dx + fabs(nrm(1))*dy + fabs(nrm(2))*dz);
    const double r[3] = {fabs(nrm(0))*dx, fabs(nrm(1))*dy, fabs(nrm(2))*dz};
    H.axis = (r[0]>=r[1] && r[0]>=r[2]) ? 0 : (r[1]>=r[2] ? 1 : 2);
    const int step = nrm(H.axis)>0.0 ? 1 : -1;
    
    for(int a=0; a<2; ++a)
    for(int b=0; b<(d3 ? 2 : 1); ++b)
    for(int e=0; e<2; ++e)
    {
        const double w = (a ? wx : 1.0-wx)*(b ? wy : 1.0-wy)*(e ? wz : 1.0-wz);
        
        if(w<=0.0)
        continue;
        
        int id[3] = {i0+a,j0+b,k0+e};
        const int q0 = Q(id[0],id[1],id[2]);
        const double s0 = H.axis==0 ? XP[id[0]] : (H.axis==1 ? YP[id[1]] : p->ZSN[q0]);
        int q = q0;
        double s = s0;
        
        for(int m=0; m<4; ++m)
        {
            const int qm = Q(id[0],id[1],id[2]);
            const double off = (XP[id[0]]-x(0))*nrm(0) + (d3 ? (YP[id[1]]-x(1))*nrm(1) : 0.0) + (p->ZSN[qm]-x(2))*nrm(2);
            
            if(p->flag7[qm]>0 && c->FBF[qm]<0.5 && off>=-1.001*half)
            {
            q = qm;
            s = H.axis==0 ? XP[id[0]] : (H.axis==1 ? YP[id[1]] : p->ZSN[qm]);
            break;
            }
            
            id[H.axis] += step;
            
            if(id[0]<-2 || id[0]>p->knox+1 || (d3 && (id[1]<-2 || id[1]>p->knoy+1)) || id[2]<0 || id[2]>p->knoz)
            break;
        }
        
        H.q[H.n] = q;
        H.w[H.n] = w;
        ++H.n;
        H.c += w*(s0-s);
    }
}
