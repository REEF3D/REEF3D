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

#include"breaking_crest3d.h"
#include"lexer.h"
#include"ghostcell.h"
#include"slice.h"
#include<cmath>
#include<cstring>
#include<algorithm>
#include<unordered_map>
#include<sys/stat.h>
#include<mpi.h>
#include"reef3d_mpmd.h"
#include"reefckpt.h"

namespace
{
    // least-squares slope of v over t, the last n of m samples (oldest first)
    double bc3_slope(const double *t, const double *v, int m, int n)
    {
        n = std::min(m,n);

        if(n<2)
        return 0.0;

        const int s = m-n;
        double tm=0.0, vm=0.0;

        for(int q=s; q<m; ++q)
        {
            tm += t[q];
            vm += v[q];
        }
        tm/=double(n);
        vm/=double(n);

        double num=0.0, den=0.0;

        for(int q=s; q<m; ++q)
        {
            num += (t[q]-tm)*(v[q]-vm);
            den += (t[q]-tm)*(t[q]-tm);
        }

        return (den>0.0) ? num/den : 0.0;
    }

    // sin^2 ramp over the first and last 10 % of [0,1]
    double bc3_ramp(double s)
    {
        const double a = 0.1;

        if(s<0.0 || s>1.0)
        return 0.0;

        if(s<a)
        return pow(sin(0.5*M_PI*s/a),2.0);

        if(s>1.0-a)
        return pow(sin(0.5*M_PI*(1.0-s)/a),2.0);

        return 1.0;
    }

    // model 5: the breaker scales, the Gamma window and the mechanism go with the crest point it continues
    void bc3_copy5(bc3_point &P, const bc3_point &Q)
    {
        P.Lb=Q.Lb; P.Hb=Q.Hb; P.cb=Q.cb; P.Tb=Q.Tb; P.Gam=Q.Gam; P.g0=Q.g0;
        for(int q=0; q<5; ++q)
        P.gs[q]=Q.gs[q];
        P.gclosed=Q.gclosed; P.mech=Q.mech; P.wdeep=Q.wdeep;
    }

    // append to a ring of 8 (oldest first)
    void bc3_push(double *a, double *b, double *c, int &n, double va, double vb, double vc)
    {
        if(n==8)
        {
            for(int q=0; q<7; ++q)
            {
                a[q]=a[q+1];
                b[q]=b[q+1];
                if(c!=nullptr)
                c[q]=c[q+1];
            }
            n=7;
        }

        a[n]=va;
        b[n]=vb;
        if(c!=nullptr)
        c[n]=vc;
        ++n;
    }

    // all points of all ranks
    template<class T>
    void bc3_allgather(const std::vector<T> &loc, std::vector<T> &all, int nproc)
    {
        const int sz = (int)sizeof(T);
        int nb = (int)loc.size()*sz;
        std::vector<int> cnt(nproc), dsp(nproc);
        MPI_Allgather(&nb,1,MPI_INT,cnt.data(),1,MPI_INT,reef3d_comm());

        int ntot=0;
        for(int q=0; q<nproc; ++q)
        {
            dsp[q]=ntot;
            ntot+=cnt[q];
        }

        all.resize(ntot/sz);
        MPI_Allgatherv(loc.data(),nb,MPI_BYTE,all.data(),cnt.data(),dsp.data(),MPI_BYTE,reef3d_comm());
    }
}

breaking_crest3d::breaking_crest3d(lexer *p)
{
    MPI_Comm_size(reef3d_comm(),&nproc);
    MPI_Comm_rank(reef3d_comm(),&rank);
}

breaking_crest3d::~breaking_crest3d()
{
}

void breaking_crest3d::save(bc3_state &S) const
{
    S.pts = pts;
    S.halo = halo;
    S.cand = cand;
    S.nextid = nextid;
    S.tprev = tprev;
    S.deepest_onset = deepest_onset;
    S.nbreak = nbreak;
}

void breaking_crest3d::restore(const bc3_state &S)
{
    pts = S.pts;
    halo = S.halo;
    cand = S.cand;
    nextid = S.nextid;
    tprev = S.tprev;
    deepest_onset = S.deepest_onset;
    nbreak = S.nbreak;
}

// a header of 9 numbers, then the points as they are in memory (own, halo, rays), sizeof(bc3_point) in the header
void breaking_crest3d::ckpt_state(std::vector<double> &v) const
{
    static_assert(sizeof(bc3_point)%sizeof(double)==0,"bc3_point: whole doubles");
    const size_t w = sizeof(bc3_point)/sizeof(double);

    v.assign({1.0,(double)sizeof(bc3_point),(double)nextid,tprev,deepest_onset,(double)nbreak,
              (double)pts.size(),(double)halo.size(),(double)cand.size()});

    for(const std::vector<bc3_point> *L : {&pts,&halo,&cand})
    {
        const size_t n0 = v.size();
        v.resize(n0+L->size()*w);

        if(!L->empty())
        memcpy(&v[n0],L->data(),L->size()*sizeof(bc3_point));
    }
}

bool breaking_crest3d::ckpt_restore(lexer *p, const std::vector<std::vector<double>> &blobs, bool same)
{
    const size_t w = sizeof(bc3_point)/sizeof(double);
    bc3_state S;
    bool first = true;

    for(const std::vector<double> &v : blobs)
    {
        // a rank without the state, or of another version of the points: the tracking starts anew
        if(v.size()<9 || v[0]!=1.0 || v[1]!=(double)sizeof(bc3_point))
        return false;

        const size_t n[3] = {(size_t)v[6],(size_t)v[7],(size_t)v[8]};

        if(v.size()!=9+(n[0]+n[1]+n[2])*w)
        return false;

        std::vector<bc3_point> L[3];
        size_t q = 9;

        for(int m=0; m<3; ++m)
        {
            L[m].resize(n[m]);

            if(n[m]>0)
            memcpy(L[m].data(),&v[q],n[m]*sizeof(bc3_point));

            q += n[m]*w;
        }

        S.nextid = MAX(S.nextid,(long long)v[2]);
        S.tprev = v[3];
        S.deepest_onset = MAX(S.deepest_onset,v[4]);

        // the rays: the same on all ranks
        if(first)
        {
            S.cand = L[2];
            S.nbreak = (int)v[5];
        }
        first = false;

        if(same)
        {
            S.pts = L[0];
            S.halo = L[1];
            continue;
        }

        for(bc3_point &P : L[0])
        if(own(p,P.x,P.y))
        {
            P.rank = rank;
            P.ser = (int)S.pts.size();
            S.pts.push_back(P);
        }
        else
        S.halo.push_back(P);
    }

    if(first)
    return false;

    restore(S);

    return true;
}

// cell index containing x (cell centres XP, own cells and ghost cells)
int breaking_crest3d::cell_i(lexer *p, double x)
{
    const int lo = -marge+1, hi = p->knox+marge-2;

    if(x<p->XP[lo+marge] || x>p->XP[hi+marge])
    return -1000000000;

    int a=lo, b=hi;

    while(b-a>1)
    {
        const int m=(a+b)/2;

        if(p->XP[m+marge]<=x)
        a=m;
        else
        b=m;
    }

    return a;
}

int breaking_crest3d::cell_j(lexer *p, double y)
{
    if(p->j_dir==0)
    return 0;

    const int lo = -marge+1, hi = p->knoy+marge-2;

    if(y<p->YP[lo+marge] || y>p->YP[hi+marge])
    return -1000000000;

    int a=lo, b=hi;

    while(b-a>1)
    {
        const int m=(a+b)/2;

        if(p->YP[m+marge]<=y)
        a=m;
        else
        b=m;
    }

    return a;
}

// inside the own subdomain (cell faces)
bool breaking_crest3d::own(lexer *p, double x, double y)
{
    if(x<p->XN[marge] || x>=p->XN[p->knox+marge])
    return false;

    if(p->j_dir==1 && (y<p->YN[marge] || y>=p->YN[p->knoy+marge]))
    return false;

    return true;
}

// bilinear (2D grid: linear) value; nan outside the reach of the ghost cells
double breaking_crest3d::ip(lexer *p, slice &f, double x, double y)
{
    const int ii = cell_i(p,x);
    const int jj = cell_j(p,y);

    if(ii<-marge || jj<-marge)
    return NAN;

    const double a = (x-p->XP[ii+marge])/(p->XP[ii+1+marge]-p->XP[ii+marge]);

    if(p->j_dir==0)
    return (1.0-a)*f(ii,0) + a*f(ii+1,0);

    const double b = (y-p->YP[jj+marge])/(p->YP[jj+1+marge]-p->YP[jj+marge]);

    return (1.0-a)*(1.0-b)*f(ii,jj) + a*(1.0-b)*f(ii+1,jj) + (1.0-a)*b*f(ii,jj+1) + a*b*f(ii+1,jj+1);
}

// walls: the sides without inflow / outflow cells (gcbsl4 side codes: 1 x-, 4 x+, 3 y-, 2 y+)
void breaking_crest3d::walls(lexer *p, ghostcell *pgc)
{
    int open[5] = {0,0,0,0,0};

    for(int q=0; q<p->gcslin_count; ++q)
    {
        const int cs = p->gcslin[q][3];
        open[cs==1 ? 1 : cs==4 ? 2 : cs==3 ? 3 : 4] = 1;
    }

    for(int q=0; q<p->gcslout_count; ++q)
    {
        const int cs = p->gcslout[q][3];
        open[cs==1 ? 1 : cs==4 ? 2 : cs==3 ? 3 : 4] = 1;
    }

    for(int e=1; e<=4; ++e)
    wallside[e] = (pgc->globalimax(open[e])==0 && (e<=2 || p->j_dir==1)) ? 1 : 0;

    wallside[0] = 0;
}

// a ray sample beyond a wall is moved back onto the wall (the ray slides along it); true if moved
bool breaking_crest3d::clampxy(lexer *p, double &x, double &y)
{
    const double ex = 1.0e-9*(p->global_xmax-p->global_xmin);
    const double ey = 1.0e-9*(p->global_ymax-p->global_ymin);
    bool moved = false;

    if(wallside[1]==1 && x<p->global_xmin+ex) {x = p->global_xmin+ex; moved = true;}
    if(wallside[2]==1 && x>p->global_xmax-ex) {x = p->global_xmax-ex; moved = true;}
    if(wallside[3]==1 && y<p->global_ymin+ey) {y = p->global_ymin+ey; moved = true;}
    if(wallside[4]==1 && y>p->global_ymax-ey) {y = p->global_ymax-ey; moved = true;}

    return moved;
}

bool breaking_crest3d::wetcell(lexer *p, int ii, int jj)
{
    return p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]==1;
}

// mesh refinement: an edge between two levels within two coarse cells of the cell (ii,jj) along (nx, ny). Cells beyond the
// outer boundaries are no edge
bool breaking_crest3d::near_edge(lexer *p, const bc3_grid &G, int ii, int jj, double d, double nx, double ny)
{
    if(G.cov==nullptr)
    return false;

    for(int q=-4; q<=4; ++q)
    {
        const double x = p->XP[ii+marge] + double(q)*d*nx;
        const double y = (p->j_dir==1) ? p->YP[jj+marge] + double(q)*d*ny : 0.0;

        if(x<p->global_xmin || x>p->global_xmax || (p->j_dir==1 && (y<p->global_ymin || y>p->global_ymax)))
        continue;

        const int iq = ii + int(floor(double(q)*d*nx/p->DXN[ii+marge] + 0.5));
        const int jq = (p->j_dir==1) ? jj + int(floor(double(q)*d*ny/p->DYN[jj+marge] + 0.5)) : jj;

        if(iq<p->imin || iq>=p->imin+p->imax || (p->j_dir==1 && (jq<p->jmin || jq>=p->jmin+p->jmax)))
        continue;

        const char c = G.cov[(iq-p->imin)*p->jmax + (jq-p->jmin)];

        if(c==2 || (c==1 && abs(q)<=2))
        return true;
    }

    return false;
}

// distance across one cell along (nx, ny)
double breaking_crest3d::celld(lexer *p, int ii, int jj, double nx, double ny)
{
    const double dx = p->DXN[ii+marge];

    if(p->j_dir==0)
    return dx;

    const double dy = p->DYN[jj+marge];

    return 1.0/sqrt(nx*nx/(dx*dx) + ny*ny/(dy*dy));
}

// linear wavelength of the period T at the depth h
static double bc3_linear_length(double T, double h)
{
    const double g = 9.81;
    const double w = 2.0*M_PI/MAX(T,1.0e-6);
    const double hh = MAX(h,1.0e-3);
    double kk = MAX(w*w/g, w/sqrt(g*hh));
    
    for(int q=0; q<50; ++q)
    {
        const double th = tanh(kk*hh);
        const double dk = (g*kk*th - w*w)/(g*th + g*kk*hh*(1.0-th*th));
        kk -= dk;
        
        if(fabs(dk)<1.0e-12*kk)
        break;
    }
    
    return 2.0*M_PI/kk;
}

// level 0 alone: the whole subdomain
bc3_grid breaking_crest3d::grid0(lexer *p)
{
    bc3_grid G;
    G.p = p;
    G.i1 = p->knox;
    G.j1 = p->knoy;
    return G;
}

bool breaking_crest3d::leaf(const bc3_grid &G, double x, double y, bool multi)
{
    lexer *p = G.p;

    if(!multi)
    return own(p,x,y);

    if(x<p->XN[G.i0+marge] || x>=p->XN[G.i1+marge])
    return false;

    if(p->j_dir==1 && (y<p->YN[G.j0+marge] || y>=p->YN[G.j1+marge]))
    return false;

    if(G.cov==nullptr)
    return true;

    int ii = cell_i(p,x), jj = cell_j(p,y);

    if(ii<-marge || jj<-marge)
    return false;

    if(x>=p->XN[ii+1+marge])
    ++ii;

    if(p->j_dir==1 && y>=p->YN[jj+1+marge])
    ++jj;

    return G.cov[(ii-p->imin)*p->jmax + (jj-p->jmin)]!=1;
}

// distance across the cell of the grid at (x, y) along n
double breaking_crest3d::gcell(const bc3_grid &G, double x, double y, double nx, double ny)
{
    const int ii = MIN(MAX(cell_i(G.p,x),0),G.p->knox-1), jj = MIN(MAX(cell_j(G.p,y),0),G.p->knoy-1);

    return celld(G.p,ii,jj,nx,ny);
}

void breaking_crest3d::detect(lexer *p, ghostcell *pgc, slice &eta, slice &us, slice &vs, slice &WL, int *zone, double t, slice *phi)
{
    std::vector<bc3_grid> GL(1,grid0(p));
    GL[0].eta=&eta; GL[0].us=&us; GL[0].vs=&vs; GL[0].WL=&WL; GL[0].phi=phi;
    GL[0].zone = zone;

    detect(p,pgc,GL,t,false,false);
}

void breaking_crest3d::detect(lexer *pg, ghostcell *pgc, const std::vector<bc3_grid> &GL, double t, bool multi, bool gall)
{
    const double g = fabs(pg->W22);

    prev.swap(pts);
    pts.clear();

    // patches on any rank: of the points of the other ranks those within reach of the grids of this step
    if(gall)
    fetch_halo(pg,GL);

    const double dtp = (tprev>-1.0e19) ? t-tprev : 0.0;
    tprev = t;

    // the crest points of the last step (own, then halo) as candidates of the matching: their predicted positions in
    // square bins of side H, H the largest matching radius of any of them, so that the ones within reach of a new
    // point lie in its bin and the 8 around it. The candidates of a point are tested in the order of the lists, so
    // the matching is the same as testing all of them (which made the step O(n^2) in the crest points: 48 % of the
    // step on a 1210 x 840 harbour grid, A 310 5)
    const bool bigstep = (pg->A310==5);
    double rmx = 0.0;

    for(const bc3_grid &G : GL)
    {
        for(int ii=0; ii<G.p->knox; ++ii)
        rmx = MAX(rmx, G.p->DXN[ii+marge]);

        if(G.p->j_dir==1)
        for(int jj=0; jj<G.p->knoy; ++jj)
        rmx = MAX(rmx, G.p->DYN[jj+marge]);
    }

    // mesh refinement: a crest point of a coarser grid within two of its cells
    if(multi)
    {
        for(const bc3_point &Q : prev)
        rmx = MAX(rmx, Q.d);

        for(const bc3_point &Q : halo)
        rmx = MAX(rmx, Q.d);
    }

    rmx *= 2.0*(1.0+1.0e-9);

    const int nq0 = (int)prev.size();
    const int nq = nq0 + (int)halo.size();
    auto cq = [&](int k) -> const bc3_point& { return (k<nq0) ? prev[k] : halo[k-nq0]; };

    std::vector<double> qx(nq), qy(nq);
    std::vector<int> qbrk;
    double H = rmx, bx0 = 1.0e300, by0 = 1.0e300, bx1 = -1.0e300, by1 = -1.0e300;

    for(int k=0; k<nq; ++k)
    {
        const bc3_point &Q = cq(k);
        const double mv = (Q.hasC==1) ? Q.C*dtp : 0.0;
        qx[k] = Q.x+mv*Q.nx;
        qy[k] = Q.y+mv*Q.ny;

        if(bigstep)
        H = MAX(H, rmx + ((Q.hasC==1) ? 0.25*fabs(Q.C)*dtp : sqrt(g*MAX(Q.wl,1.0e-3))*dtp));

        bx0 = MIN(bx0,qx[k]); bx1 = MAX(bx1,qx[k]);
        by0 = MIN(by0,qy[k]); by1 = MAX(by1,qy[k]);

        if(Q.state==1 && Q.sa>0.0)
        qbrk.push_back(k);
    }

    H *= 1.0+1.0e-9;
    int nbx = 1, nby = 1;

    if(nq>0 && std::isfinite(bx1-bx0) && std::isfinite(by1-by0))
    {
        nbx = (int)MIN((bx1-bx0)/H + 1.0, 1.0e6);
        nby = (int)MIN((by1-by0)/H + 1.0, 1.0e6);

        // at most about 4 bins per candidate
        while((double)nbx*nby > 4.0*nq + 16.0)
        {
            H *= 2.0;
            nbx = (int)((bx1-bx0)/H + 1.0);
            nby = (int)((by1-by0)/H + 1.0);
        }
    }

    auto bin_of = [&](double x, double y, int &ix, int &iy)
    {
        const double fx = floor((x-bx0)/H), fy = floor((y-by0)/H);
        ix = (int)MAX(MIN(fx,(double)nbx+1.0),-2.0);
        iy = (int)MAX(MIN(fy,(double)nby+1.0),-2.0);
    };

    // bins as offsets into one index array (counting sort; the indices of a bin ascending)
    std::vector<int> bstart(nbx*nby+1,0), bidx(nq);
    {
        std::vector<int> bk(nq);

        for(int k=0; k<nq; ++k)
        {
            int ix, iy;
            bin_of(qx[k],qy[k],ix,iy);
            ix = MAX(MIN(ix,nbx-1),0);
            iy = MAX(MIN(iy,nby-1),0);
            bk[k] = ix*nby+iy;
            ++bstart[bk[k]+1];
        }

        for(int b=0; b<nbx*nby; ++b)
        bstart[b+1] += bstart[b];

        std::vector<int> fill(bstart.begin(),bstart.end()-1);

        for(int k=0; k<nq; ++k)
        bidx[fill[bk[k]]++] = k;
    }

    std::vector<int> near;
    near.reserve(64);

    // a crest point with what the second pass needs: the normal as found, the cell centre, the crest offset and the point
    // of the last step it continues (-1: none)
    struct found { bc3_point P; double nx, ny, xc, yc, sc, dd; int best; };
    std::vector<found> fnd;

    // ------------------------------------------------------------
    // 1. crest points, the points of the last step they continue
    // ------------------------------------------------------------
    for(size_t ig=0; ig<GL.size(); ++ig)
    {
    const bc3_grid &G = GL[ig];
    lexer *p = G.p;
    slice &eta=*G.eta, &us=*G.us, &vs=*G.vs, &WL=*G.WL, *phi=G.phi;
    const int *zone = G.zone;

    // a patch: also the first cells around it that the coarser grid fills
    const int edge = (ig>0) ? 1 : 0;

    for(i=G.i0-edge; i<G.i1+edge; ++i)
    for(j=G.j0-edge*p->j_dir; j<G.j1+edge*p->j_dir; ++j)
    {
        if(p->flagslice4[IJ]<=0 || p->wet[IJ]==0 || (zone!=nullptr && zone[IJ]==1))
        continue;

        if(G.cov!=nullptr && G.cov[IJ]==1)
        continue;

        // around a patch: not where another patch of its level is (it looks there itself)
        if(edge==1 && (i<G.i0 || i>=G.i1 || j<G.j0 || j>=G.j1) && G.cov[IJ]!=2)
        continue;


        int allwet=1;

        for(int qi=-1; qi<=1; ++qi)
        for(int qj=-p->j_dir; qj<=p->j_dir; ++qj)
        if(!wetcell(p,i+qi,j+qj))
        allwet=0;

        if(allwet==0)
        continue;

        // ridge normal
        double nx=1.0, ny=0.0;

        const double x0=p->XP[IP-1], x1=p->XP[IP], x2=p->XP[IP+1];
        const double hxx = 2.0*((eta(i+1,j)-eta(i,j))/(x2-x1) - (eta(i,j)-eta(i-1,j))/(x1-x0))/(x2-x0);

        if(p->j_dir==1)
        {
            const double y0=p->YP[JP-1], y1=p->YP[JP], y2=p->YP[JP+1];
            const double hyy = 2.0*((eta(i,j+1)-eta(i,j))/(y2-y1) - (eta(i,j)-eta(i,j-1))/(y1-y0))/(y2-y0);
            const double hxy = (eta(i+1,j+1)-eta(i+1,j-1)-eta(i-1,j+1)+eta(i-1,j-1))/((x2-x0)*(y2-y0));

            // most negative eigenvalue of [[hxx,hxy],[hxy,hyy]] and its eigenvector
            const double tr = 0.5*(hxx+hyy);
            const double dt = sqrt(0.25*(hxx-hyy)*(hxx-hyy) + hxy*hxy);
            const double lmin = tr-dt;
            const double lmax = tr+dt;

            // a crest: the most negative curvature dominates (ridge, or a peak with lmin ~ lmax < 0); this
            // rejects saddles and the flat ridges across a trough or a front face (noise in the other direction)
            if(lmin>=0.0 || lmin>-0.5*fabs(lmax))
            continue;

            // eigenvector: the larger of (hxy, lmin-hxx) and (lmin-hyy, hxy) (both vanish for a diagonal Hessian)
            const double ax = hxy, ay = lmin-hxx;
            const double bx = lmin-hyy, by = hxy;

            if(ax*ax+ay*ay >= bx*bx+by*by)
            {
                nx = ax;
                ny = ay;
            }
            else
            {
                nx = bx;
                ny = by;
            }

            if(nx*nx+ny*ny<1.0e-300)
            {
                nx = (hxx<=hyy) ? 1.0 : 0.0;
                ny = (hxx<=hyy) ? 0.0 : 1.0;
            }

            const double nn = sqrt(nx*nx+ny*ny);
            nx/=nn;
            ny/=nn;
        }
        else
        if(hxx>=0.0)
        continue;

        // maximum along n: parabola through -d, 0, +d
        const double d = celld(p,i,j,nx,ny);
        const double xc0 = p->XP[IP];
        const double yc0 = (p->j_dir==1) ? p->YP[JP] : 0.0;
        const double e0 = eta(i,j);
        const double em = ip(p,eta,xc0-d*nx,yc0-d*ny);
        const double ep = ip(p,eta,xc0+d*nx,yc0+d*ny);

        if(std::isnan(em) || std::isnan(ep))
        continue;

        // the points along n within the domain (not beyond the outer boundaries, e.g. into the ghost cells of the
        // wave generation)
        {
            const double gx0 = pg->global_xmin, gx1 = pg->global_xmax;
            const double xm = xc0-d*nx, xp = xc0+d*nx;

            if(xm<gx0 || xp<gx0 || xm>gx1 || xp>gx1)
            continue;

            if(p->j_dir==1)
            {
                const double gy0 = pg->global_ymin, gy1 = pg->global_ymax;
                const double ym = yc0-d*ny, yp = yc0+d*ny;

                if(ym<gy0-1.0e-12 || yp<gy0-1.0e-12 || ym>gy1+1.0e-12 || yp>gy1+1.0e-12)
                continue;
            }
        }

        if(!((e0>em && e0>=ep) || (e0>=em && e0>ep)))
        continue;

        if(G.box!=nullptr)
        {
            const std::vector<double> &b = *G.box;
            bool inbox = false;

            for(size_t q=0; q+3<b.size(); q+=4)
            if(xc0>=b[q] && xc0<=b[q+1] && (p->j_dir==0 || (yc0>=b[q+2] && yc0<=b[q+3])))
            inbox = true;

            if(inbox)
            continue;
        }

        const double cv = em-2.0*e0+ep;
        double sc = 0.0, ec = e0;

        if(cv<-1.0e-14)
        {
            sc = 0.5*d*(em-ep)/cv;
            sc = MAX(sc,-0.5*d);
            sc = MIN(sc, 0.5*d);
            ec = e0 - (em-ep)*(em-ep)/(8.0*cv);
        }

        bc3_point P;
        P.x = xc0 + sc*nx;
        P.y = yc0 + sc*ny;
        P.nx = nx;
        P.ny = ny;
        P.eta = ec;
        P.wl = MAX(WL(i,j),0.0);
        P.d = d;
        P.i = i;
        P.j = j;
        P.rank = rank;
        P.grid = (int)ig;

        // continue the nearest crest point of the last step within two cells (same orientation)
        const double rm = 2.0*MAX(p->DXN[IP], (p->j_dir==1) ? p->DYN[JP] : 0.0);
        int best=-1;
        double bd = rm*rm;

        // large steps (theta-Robin A 310 5, several cells of crest travel per step): a crest point without a
        // speed yet may have moved up to sqrt(g h) dt, one with a speed by the error of the prediction (a quarter
        // of C dt); with two cells only, the crests were never continued and never got a speed (no onset at 4x
        // the RK3 step, Tian TP1)
        if(bigstep || multi)
        bd = 1.0e300;

        // the candidates in the bin of P and the 8 around it, in list order
        near.clear();
        {
            int ix, iy;
            bin_of(P.x,P.y,ix,iy);

            for(int bxi=MAX(ix-1,0); bxi<=MIN(ix+1,nbx-1); ++bxi)
            for(int byi=MAX(iy-1,0); byi<=MIN(iy+1,nby-1); ++byi)
            {
                const int b = bxi*nby+byi;
                near.insert(near.end(), bidx.begin()+bstart[b], bidx.begin()+bstart[b+1]);
            }

            std::sort(near.begin(),near.end());
        }

        for(int k : near)
        {
            const bc3_point &Q = cq(k);

            // predicted position of Q
            const double dx = qx[k]-P.x;
            const double dy = qy[k]-P.y;
            const double dd = dx*dx+dy*dy;

            double lim = bd;
            if(bigstep || multi)
            {
            double ra = multi ? MAX(rm,2.0*Q.d) : rm;

            if(bigstep)
            ra += ((Q.hasC==1) ? 0.25*fabs(Q.C)*dtp : sqrt(g*MAX(Q.wl,1.0e-3))*dtp);

            lim = MIN(bd, ra*ra);
            }

            if(dd<=lim && fabs(Q.nx*nx+Q.ny*ny)>0.7)
            {
                bd = dd;
                best = k;
            }
        }

        // the ridge normal within 45 deg of the surface velocity: at a travelling crest u_s points along the direction
        // of travel; ridges across the direction of travel (on front faces and in troughs, where the curvature along
        // the direction of travel changes sign) are not crests
        if(p->j_dir==1)
        {
            const double ux = ip(p,us,P.x,P.y), uy = ip(p,vs,P.x,P.y);
            const double um = sqrt(ux*ux+uy*uy);

            if(um>1.0e-12 && fabs(ux*nx+uy*ny)<0.7071*um)
            continue;
        }

        fnd.push_back({P,nx,ny,xc0,yc0,sc,bd,best});
    }
    }

    // the breaking of a crest point of the last step goes on in one crest point of this step (on any rank): the one nearest
    // to its predicted position. The others that continue it are its neighbours along the crest, which have to reach the
    // onset themselves; when all of them took the breaking over, it crept along the crest by a cell per step
    struct claim { long long key; double v, x, y, eta; };
    typedef std::unordered_map<long long,claim> claims;
    auto qkey = [](const bc3_point &Q) { return ((long long)Q.rank<<32) | (long long)Q.ser; };

    auto heirs = [&](const std::vector<claim> &loc, claims &M)
    {
        std::vector<claim> all;
        bc3_allgather(loc,all,nproc);

        for(const claim &a : all)
        {
            auto it = M.emplace(a.key,a);
            claim &b = it.first->second;

            if(!it.second && (a.v<b.v || (a.v==b.v && (a.x<b.x || (a.x==b.x && a.y<b.y)))))
            b = a;
        }
    };

    auto heir = [](const claims &M, long long key, const bc3_point &P)
    {
        auto it = M.find(key);
        return it!=M.end() && it->second.x==P.x && it->second.y==P.y;
    };

    claims alive, taken;
    {
        std::vector<claim> loc;

        for(const found &F : fnd)
        if(F.best>=0 && cq(F.best).state==1)
        loc.push_back({qkey(cq(F.best)),F.dd,F.P.x,F.P.y,F.P.eta});

        heirs(loc,alive);
    }

    // a crest point on the front face of a breaking crest point Q of the last step takes over its breaking when Q has
    // vanished and the point is in the upper half of its height (when a breaking crest turns into a bore, the maximum jumps
    // from the collapsing crest to the top of the bore ahead of it), or when it has become the higher maximum ahead of Q.
    // Not next to a breaking crest that goes on and not a ripple below it: before, every crest point on the front face took
    // the breaking over with its onset and scales and handed it on from its own front face. In a short-crested sea
    // (Hs 6 m, Tp 9 s, dx 2.5 m) one breaker ran through 101 crests, 76 % of all breaking crest points
    std::vector<int> ahead(fnd.size(),-1);
    {
        std::vector<claim> loc;

        for(size_t f=0; f<fnd.size(); ++f)
        {
            const found &F = fnd[f];
            const bc3_point &P = F.P;
            lexer *p = GL[P.grid].p;

            if(F.best>=0 && cq(F.best).state==1 && heir(alive,qkey(cq(F.best)),P))
            continue;

            double bs = 1.0e20;
            i = P.i;
            j = P.j;
            const double wl0 = 1.5*MAX(p->DXN[IP], (p->j_dir==1) ? p->DYN[JP] : 0.0);

            // the breaking ones of the candidates (qbrk, in list order)
            for(int k : qbrk)
            if(fabs(cq(k).nx*F.nx+cq(k).ny*F.ny)>0.7)
            {
                const bc3_point &Q = cq(k);
                const double mv = (Q.hasC==1) ? Q.C*dtp : 0.0;
                const double wl = (multi ? MAX(wl0,1.5*Q.d) : wl0) + ((p->A310==5) ? 0.25*fabs(mv) : 0.0);
                const double dx = P.x-(Q.x+mv*Q.nx);
                const double dy = P.y-(Q.y+mv*Q.ny);
                const double s = dx*Q.nx + dy*Q.ny;
                const double q = fabs(-dx*Q.ny + dy*Q.nx);

                if(s>=-Q.d && s<=Q.sa+Q.d && q<=wl && fabs(s)<bs)
                {
                    auto it = alive.find(qkey(Q));

                    if(it!=alive.end() ? (s<Q.d || P.eta<=it->second.eta) : (P.eta<Q.eta-0.5*Q.H))
                    continue;

                    bs = fabs(s);
                    ahead[f] = k;
                }
            }

            if(ahead[f]>=0)
            loc.push_back({qkey(cq(ahead[f])),bs,P.x,P.y,P.eta});
        }

        heirs(loc,taken);
    }

    // ------------------------------------------------------------
    // 2. tracking
    // ------------------------------------------------------------
    for(size_t f=0; f<fnd.size(); ++f)
    {
        found &F = fnd[f];
        bc3_point &P = F.P;
        const bc3_grid &G = GL[P.grid];
        lexer *p = G.p;
        slice &us=*G.us, &vs=*G.vs, *phi=G.phi;
        const double nx=F.nx, ny=F.ny, xc0=F.xc, yc0=F.yc, sc=F.sc, d=P.d;
        const bc3_point *best = (F.best>=0) ? &cq(F.best) : nullptr;
        i = P.i;
        j = P.j;

        if(best!=nullptr)
        {
            const bc3_point &Q = *best;

            // orientation of the crest point it continues
            if(Q.nx*P.nx+Q.ny*P.ny<0.0)
            {
                P.nx=-P.nx;
                P.ny=-P.ny;
            }

            P.id = Q.id;
            P.state = Q.state;
            P.ton = Q.ton;
            P.b = Q.b;
            P.C = Q.C;
            P.hasC = Q.hasC;
            P.nh = Q.nh;
            P.nbh = Q.nbh;
            bc3_copy5(P,Q);

            for(int q=0; q<8; ++q)
            {
                P.th[q]=Q.th[q];
                P.xh[q]=Q.xh[q];
                P.yh[q]=Q.yh[q];
                P.tb[q]=Q.tb[q];
                P.bh[q]=Q.bh[q];
            }

            // a neighbour of the heir: as a crest that has not broken yet
            if(P.state==1 && !heir(alive,qkey(Q),P))
            {
                P.state = 0;
                P.b = 0.0;
                bc3_copy5(P,bc3_point());
            }
        }
        else
        {
            P.id = (long long)rank*1000000000LL + nextid;
            ++nextid;
        }

        // on the front face of a breaking crest point of the last step: continue its breaking
        if(P.state==0)
        {
            const bc3_point *bq=nullptr;

            if(ahead[f]>=0 && heir(taken,qkey(cq(ahead[f])),P))
            bq = &cq(ahead[f]);

            if(bq!=nullptr)
            {
                if(bq->nx*P.nx+bq->ny*P.ny<0.0)
                {
                    P.nx=-P.nx;
                    P.ny=-P.ny;
                }

                P.state = 1;
                P.ton = bq->ton;
                P.b = bq->b;
                bc3_copy5(P,*bq);
                P.gclosed = 1;

                if(P.hasC==0)
                {
                    P.C = bq->C;
                    P.hasC = 1;
                }

                best = bq;
            }
        }

        // surface velocity along n at the crest (n as found, before the orientation): the parabola through -d, 0, +d
        // of phi (derivative) or of (us, vs).n, at the crest offset sc
        double usn = 0.0;

        if(phi!=nullptr)
        {
            const double fm = ip(p,*phi,xc0-d*nx,yc0-d*ny);
            const double f0 = (*phi)(i,j);
            const double fp = ip(p,*phi,xc0+d*nx,yc0+d*ny);

            usn = (fp-fm)/(2.0*d) + (fp-2.0*f0+fm)/(d*d)*sc;
        }
        else
        {
            auto un = [&](double x, double y) { return ip(p,us,x,y)*nx + ((p->j_dir==1) ? ip(p,vs,x,y)*ny : 0.0); };
            const double um = un(xc0-d*nx,yc0-d*ny);
            const double u0 = us(i,j)*nx + ((p->j_dir==1) ? vs(i,j)*ny : 0.0);
            const double up = un(xc0+d*nx,yc0+d*ny);

            usn = u0 + (up-um)/(2.0*d)*sc + 0.5*(up-2.0*u0+um)/(d*d)*sc*sc;
        }

        // the sign of usn refers to the n of the detection; P.n may have been turned by the matching
        if(P.nx*nx+P.ny*ny<0.0)
        usn = -usn;

        if(best==nullptr && usn<0.0)
        {
            P.nx=-P.nx;
            P.ny=-P.ny;
            usn=-usn;
        }

        // crest speed: least-squares slope of the positions projected on n; a sample every quarter cell of travel
        const double cs = (P.hasC==1 && fabs(P.C)>0.05) ? fabs(P.C) : MAX(sqrt(g*MAX(P.wl,1.0e-3)), 0.05);
        const double dts = 0.25*d/cs;

        // at an edge of the mesh refinement the crest keeps its speed: a step of eta of less than a mm between the two meshes
        // moves the maximum by half a cell, the crest seemed to stand still there, and B = u_s/C of a crest at B = 0.55 went
        // to 1.0 (RUNWAVE B14_01: false breaking 0.5 m in front of the pile)
        const bool edge = multi && near_edge(p,G,P.i,P.j,d,nx,ny);
        const bool sample = !edge && (P.nh==0 || t-P.th[P.nh-1]>=dts);

        if(sample)
        bc3_push(P.th,P.xh,P.yh,P.nh,t,P.x,P.y);

        double tt[9], ss[9];
        int m=0;

        for(int q=0; q<P.nh; ++q)
        {
            tt[m] = P.th[q];
            ss[m] = P.xh[q]*P.nx + P.yh[q]*P.ny;
            ++m;
        }

        if(!sample && !edge)
        {
            tt[m] = t;
            ss[m] = P.x*P.nx + P.y*P.ny;
            ++m;
        }

        // C from the own samples; a crest point that took over a breaking crest keeps that C until it has four
        if(m>=4 && !edge)
        {
            P.hasC = 1;
            P.C = bc3_slope(tt,ss,m,9);
        }
        else
        if(P.state!=1 && !edge)
        {
            P.hasC = 0;
            P.C = 0.0;
        }

        if(P.hasC==1 && fabs(P.C)<1.0e-6)
        P.hasC=0;

        // a crest travelling against n (strong opposing current): turn n. Not a breaking crest point: at a steep coast
        // the crest of a breaking wave stalls and is reflected, and the turned n painted its front face (crest to the
        // next trough ahead) seaward over the back of the reflected wave, rays of breaking viscosity a few hundred
        // metres long; it keeps the direction it broke in and its breaking ends when that front face flattens
        if(P.hasC==1 && P.C<0.0 && P.state!=1)
        {
            P.nx=-P.nx;
            P.ny=-P.ny;
            P.C=-P.C;
            usn=-usn;
        }

        P.us = usn;
        P.B = (P.hasC==1) ? P.us/P.C : 0.0;

        // model 5: a crest whose breaking ended breaks again only after its B has fallen back (below the candidates
        // it is not seen by rays())
        if(model==5 && P.state==0 && P.gclosed==2 && P.B<Bcand)
        P.gclosed = 0;

        if(P.hasC==1 && sample)
        bc3_push(P.tb,P.bh,nullptr,P.nbh,t,P.B,0.0);

        P.ser = (int)pts.size();
        pts.push_back(P);
    }

    // a crest at the edge of a patch found on both grids: the point of the finer grid stays
    if(multi)
    {
        std::vector<char> drop(pts.size(),0);
        bool any = false;

        // position, normal and cell width of the points of all ranks next to the edges of the patches, along x
        struct epoint { double x, y, nx, ny, d; };
        std::vector<epoint> loc, all;
        const double re = reach0(pg);

        for(const bc3_point &P : pts)
        {
            const bc3_grid &G = GL[P.grid];
            lexer *q = G.p;

            if(P.grid>0)
            if(P.x-q->XN[G.i0+marge]<re || q->XN[G.i1+marge]-P.x<re
            || (q->j_dir==1 && (P.y-q->YN[G.j0+marge]<re || q->YN[G.j1+marge]-P.y<re)))
            loc.push_back({P.x,P.y,P.nx,P.ny,P.d});
        }

        bc3_allgather(loc,all,nproc);
        std::sort(all.begin(),all.end(),[](const epoint &a, const epoint &b) { return a.x<b.x; });

        for(size_t k=0; k<pts.size(); ++k)
        {
            const bc3_point &P = pts[k];
            const bc3_grid &G = GL[P.grid];
            lexer *p = G.p;

            if(G.cov==nullptr)
            continue;

            bool nb = false;
            for(int qi=-1; qi<=1; ++qi)
            for(int qj=-p->j_dir; qj<=p->j_dir; ++qj)
            if(G.cov[(P.i+qi-p->imin)*p->jmax + (P.j+qj-p->jmin)]==1)
            nb = true;

            if(!nb)
            continue;

            auto it = std::lower_bound(all.begin(),all.end(),P.x-P.d,[](const epoint &a, double x) { return a.x<x; });

            for(; it!=all.end() && it->x<=P.x+P.d; ++it)
            if(it->d<0.75*P.d && (it->x-P.x)*(it->x-P.x)+(it->y-P.y)*(it->y-P.y)<P.d*P.d
               && fabs(it->nx*P.nx+it->ny*P.ny)>0.7)
            {
                drop[k] = 1;
                any = true;
                break;
            }
        }

        if(any)
        {
            std::vector<bc3_point> keep;
            keep.reserve(pts.size());

            for(size_t k=0; k<pts.size(); ++k)
            if(drop[k]==0)
            {
                keep.push_back(pts[k]);
                keep.back().ser = (int)keep.size()-1;
            }

            pts.swap(keep);
        }
    }

    exchange_halo(pg,GL,multi,gall);
}

// mesh refinement: three cells of level 0, the reach of the matching between the grids
double breaking_crest3d::reach0(lexer *p)
{
    double r = 0.0;

    for(int ii=0; ii<p->knox; ++ii)
    r = MAX(r, p->DXN[ii+marge]);

    if(p->j_dir==1)
    for(int jj=0; jj<p->knoy; ++jj)
    r = MAX(r, p->DYN[jj+marge]);

    return 3.0*r;
}

// the point lies within r of the own cells of one of the grids
bool breaking_crest3d::reach(const std::vector<bc3_grid> &GL, const bc3_point &Q, double r)
{
    for(const bc3_grid &G : GL)
    {
        lexer *q = G.p;
        const double xa = q->XN[G.i0+marge], xb = q->XN[G.i1+marge];
        const double ya = (q->j_dir==1) ? q->YN[G.j0+marge] : -1.0e20, yb = (q->j_dir==1) ? q->YN[G.j1+marge] : 1.0e20;

        if(Q.x>xa-r && Q.x<xb+r && Q.y>ya-r && Q.y<yb+r)
        return true;
    }

    return false;
}

// the crest points within reach of a subdomain border, for the matching of the next step on the other ranks
void breaking_crest3d::exchange_halo(lexer *p, const std::vector<bc3_grid> &GL, bool multi, bool gall)
{
    std::vector<bc3_point> loc;

    // patches on any rank: the next step may have other patches, it takes its points then (fetch_halo)
    halo.clear();

    if(gall)
    return;

    // mesh refinement: within reach of the matching on level 0
    const double r0 = multi ? reach0(p) : 0.0;

    for(const bc3_point &P : pts)
    {
        const double r = multi ? r0 : 3.0*MAX(p->DXN[P.i+marge], (p->j_dir==1) ? p->DYN[P.j+marge] : 0.0);

        if(P.x-r<p->XN[marge] || P.x+r>p->XN[p->knox+marge]
        || (p->j_dir==1 && (P.y-r<p->YN[marge] || P.y+r>p->YN[p->knoy+marge])))
        loc.push_back(P);
    }

    std::vector<bc3_point> all;
    bc3_allgather(loc,all,nproc);

    // keep the ones of the other ranks within reach of the own subdomain
    const std::vector<bc3_grid> G0(1,GL[0]);

    for(const bc3_point &Q : all)
    if(Q.rank!=rank && reach(G0,Q,(multi ? r0 : 3.0*Q.d)+1.0e-12))
    halo.push_back(Q);
}

// patches on any rank (G 40 1): the crest points of the last step (prev) of the other ranks within reach of the grids of
// this rank. Every rank tells the boxes of its grids and gets its points from the ranks that have them; not all points
// to all ranks, which grows with the crests of the whole sea
void breaking_crest3d::fetch_halo(lexer *p, const std::vector<bc3_grid> &GL)
{
    halo.clear();

    if(nproc==1)
    return;

    struct bbox { double xa, xb, ya, yb; int rank, pad; };
    const double r = reach0(p);
    std::vector<bbox> loc, all;

    for(const bc3_grid &G : GL)
    {
        lexer *q = G.p;
        loc.push_back({q->XN[G.i0+marge]-r, q->XN[G.i1+marge]+r, (q->j_dir==1) ? q->YN[G.j0+marge]-r : -1.0e20,
                       (q->j_dir==1) ? q->YN[G.j1+marge]+r : 1.0e20, rank, 0});
    }

    bc3_allgather(loc,all,nproc);

    const int sz = (int)sizeof(bc3_point);
    std::vector<bc3_point> snd;
    std::vector<int> sc(nproc,0), sd(nproc,0), rc(nproc,0), rd(nproc,0);

    for(size_t a=0; a<all.size();)
    {
        size_t e = a;
        bbox B = all[a];

        // the boxes of a rank follow each other, B holds them all
        for(; e<all.size() && all[e].rank==all[a].rank; ++e)
        {
            B.xa = MIN(B.xa,all[e].xa);
            B.xb = MAX(B.xb,all[e].xb);
            B.ya = MIN(B.ya,all[e].ya);
            B.yb = MAX(B.yb,all[e].yb);
        }

        auto in = [](const bbox &b, const bc3_point &Q) { return Q.x>b.xa && Q.x<b.xb && Q.y>b.ya && Q.y<b.yb; };
        const size_t n0 = snd.size();

        if(B.rank!=rank)
        for(const bc3_point &Q : prev)
        if(in(B,Q))
        for(size_t k=a; k<e; ++k)
        if(in(all[k],Q))
        {
            snd.push_back(Q);
            break;
        }

        sd[B.rank] = (int)n0*sz;
        sc[B.rank] = (int)(snd.size()-n0)*sz;
        a = e;
    }

    MPI_Alltoall(sc.data(),1,MPI_INT,rc.data(),1,MPI_INT,reef3d_comm());

    int n = 0;

    for(int q=0; q<nproc; ++q)
    {
        rd[q] = n;
        n += rc[q];
    }

    halo.resize(n/sz);
    MPI_Alltoallv(snd.data(),sc.data(),sd.data(),MPI_BYTE,halo.data(),rc.data(),rd.data(),MPI_BYTE,reef3d_comm());
}

void breaking_crest3d::rays(lexer *p, ghostcell *pgc, slice &eta, slice &WL, double t,
                            const std::function<double(const bc3_point&)> &sback,
                            const std::function<double(const bc3_point&, double, double)> &integrand,
                            const std::function<double(const bc3_point&)> &epsf,
                            slice &vb, int *brk, slice *kw,
                            const std::function<double(const bc3_point&, double, double)> *integrand_pa, slice *pa,
                            slice *vbd, slice *kwd)
{
    std::vector<bc3_grid> GL(1,grid0(p));
    bc3_grid &G = GL[0];
    G.eta=&eta; G.WL=&WL;
    G.vb=&vb; G.brk=brk; G.kw=kw; G.pa=pa; G.vbd=vbd; G.kwd=kwd; G.Hout=Hout;

    const bc3_fn fi = [&](const bc3_point &R, int, double x, double y) { return integrand(R,x,y); };
    const bc3_fn fp = [&](const bc3_point &R, int, double x, double y) { return (*integrand_pa)(R,x,y); };

    rays(p,pgc,GL,t,sback,fi,epsf,integrand_pa!=nullptr ? &fp : nullptr,false);
}

void breaking_crest3d::rays(lexer *p, ghostcell *pgc, const std::vector<bc3_grid> &GL, double t,
                            const std::function<double(const bc3_point&)> &sback, const bc3_fn &integrand,
                            const std::function<double(const bc3_point&)> &epsf, const bc3_fn *integrand_pa, bool multi)
{
    const double g = fabs(p->W22);

    if(wallside[0]==-1)
    walls(p,pgc);

    // ------------------------------------------------------------
    // candidates of all ranks
    // ------------------------------------------------------------
    std::vector<bc3_point> loc;

    for(const bc3_point &P : pts)
    if(P.hasC==1 && (P.B>Bcand || P.state==1))
    loc.push_back(P);

    bc3_allgather(loc,cand,nproc);

    const int nc = (int)cand.size();

    // ------------------------------------------------------------
    // pass 1: first minimum ahead (dir +1) and behind (dir -1); a dry sample ends the ray at the sample before
    // ------------------------------------------------------------
    // the trough behind lies at least half as far below the crest as the trough ahead: a dip of a mm behind the crest (an edge
    // of the mesh refinement, a ripple on the back face) is no trough. The short L it gave made the crest a steep wave, and it
    // broke at the limiting steepness (RUNWAVE B14_01: L 1.0 instead of 2.4 m); without such a trough the first minimum
    std::vector<int> ma(MAX(nc,1),1000000000), mb(MAX(nc,1),1000000000), mb1(MAX(nc,1),1000000000);
    std::vector<double> ea(MAX(nc,1),1.0e20);

    for(int side=0; side<2; ++side)
    {
        for(int k=0; k<nc; ++k)
        {
            const bc3_point &R = cand[k];
            const double ds = 0.5*R.d;
            const double edeep = (ea[k]<1.0e19) ? R.eta - 0.5*(R.eta-ea[k]) : 1.0e20;
            const double dir = (side==0) ? 1.0 : -1.0;
            int found = 1000000000, first = 1000000000;
            double efound = 1.0e20;

            for(const bc3_grid &G : GL)
            {
            lexer *q = G.p;
            slice &eta = *G.eta;
            int m0, m1;
            range(p,G,false,R,dir,ds,m0,m1,0.0);
            m0 = MAX(m0,1);

            for(int m=m0; m<=m1 && m<found; ++m)
            {
                double x = R.x + dir*m*ds*R.nx;
                double y = R.y + dir*m*ds*R.ny;
                // a finer grid: its own cells (the point may come from a coarser one, whose step leaves the filled cells)
                const double dn = multi ? MIN(ds, gcell(G,x,y,R.nx,R.ny)) : ds;
                double xm = x-dir*dn*R.nx, ym = y-dir*dn*R.ny;
                double xp = x+dir*dn*R.nx, yp = y+dir*dn*R.ny;
                clampxy(p,x,y);
                clampxy(p,xm,ym);
                clampxy(p,xp,yp);

                if(!leaf(G,x,y,multi))
                continue;

                const int ii = cell_i(q,x), jj = cell_j(q,y);
                const bool dry = (ii<-marge || jj<-marge || !wetcell(q,ii,jj) || !wetcell(q,ii+1,jj)
                               || (q->j_dir==1 && (!wetcell(q,ii,jj+1) || !wetcell(q,ii+1,jj+1))));

                if(dry)
                {
                    found = m-1;
                    break;
                }

                const double e0 = ip(q,eta,x,y);
                const double em = ip(q,eta,xm,ym);
                const double ep = ip(q,eta,xp,yp);

                if(!std::isnan(ep) && e0<=em && e0<ep)
                {
                    if(side==1)
                    {
                        first = MIN(first,m);

                        if(e0>edeep)
                        continue;
                    }

                    found = m;
                    efound = e0;
                    break;
                }
            }
            }

            if(side==0)
            {
                ma[k] = found;
                ea[k] = efound;
            }
            else
            {
                mb[k] = found;
                mb1[k] = first;
            }
        }

        // the first trough over all ranks (ahead with its eta, for the one behind)
        if(side==0 && nc>0)
        {
            const std::vector<int> mloc = ma;
            MPI_Allreduce(MPI_IN_PLACE,ma.data(),nc,MPI_INT,MPI_MIN,reef3d_comm());

            for(int k=0; k<nc; ++k)
            if(mloc[k]!=ma[k])
            ea[k] = 1.0e20;

            MPI_Allreduce(MPI_IN_PLACE,ea.data(),nc,MPI_DOUBLE,MPI_MIN,reef3d_comm());
        }
    }

    if(nc>0)
    {
        MPI_Allreduce(MPI_IN_PLACE,mb.data(),nc,MPI_INT,MPI_MIN,reef3d_comm());
        MPI_Allreduce(MPI_IN_PLACE,mb1.data(),nc,MPI_INT,MPI_MIN,reef3d_comm());

        for(int k=0; k<nc; ++k)
        if(mb[k]==1000000000)
        mb[k] = mb1[k];
    }

    // painted interval [-s_back, s_ahead]
    for(int k=0; k<nc; ++k)
    {
        bc3_point &R = cand[k];
        const double ds = 0.5*R.d;

        R.sa = (ma[k]<1000000000) ? ma[k]*ds : -1.0;
        R.sb = (mb[k]<1000000000) ? mb[k]*ds : -1.0;
        R.L = (R.sa>0.0 && R.sb>0.0) ? R.sa+R.sb : 2.0*MAX(R.sa,0.0);
        
        // regular waves (Treg > 0): the crest wavelength at least the linear one of the period at the still-water depth
        // of the crest. The first minimum behind the crest can be a ripple on the back face (the secondary trough of
        // a Stokes 2nd order wave at Ursell 14: L 4.9 m instead of 12.9 m), and the short L made the crest a steep
        // deep-water wave (k h 2.8, k H/2 0.55 > 1.25 A 404): A 550 5 broke it at the toe of a slope (GangWang)
        if(Treg>0.0 && R.L>0.0)
        R.L = MAX(R.L, bc3_linear_length(Treg, R.wl-R.eta));
        
        R.kw = (R.L>0.0) ? 2.0*M_PI/R.L : 0.0;
        R.sback = (R.sa>0.0) ? MAX(sback(R),0.0) : 0.0;
    }

    // ------------------------------------------------------------
    // pass 2: trough values, largest front-face slope, dissipation per unit viscosity
    // ------------------------------------------------------------
    std::vector<double> et(MAX(nc,1),0.0), ht(MAX(nc,1),0.0), sl(MAX(nc,1),0.0), I(MAX(nc,1),0.0);
    std::vector<double> I2(MAX(nc,1),0.0);
    const bool m5 = (model==5 && integrand_pa!=nullptr && GL[0].pa!=nullptr);

    for(int k=0; k<nc; ++k)
    {
        const bc3_point &R = cand[k];

        if(R.sa<=0.0)
        continue;

        const double ds = 0.5*R.d;
        const int mtr = ma[k];
        const int mback = (int)floor(R.sback/ds + 1.0e-9);

        // ahead (m >= 0) and behind (m < 0)
        for(int ig=0; ig<(int)GL.size(); ++ig)
        for(int side=0; side<2; ++side)
        {
            const bc3_grid &G = GL[ig];
            lexer *q = G.p;
            const double dir = (side==0) ? 1.0 : -1.0;
            int m0, m1;
            range(p,G,false,R,dir,ds,m0,m1,0.0);

            if(side==0)
            {
                m0 = MAX(m0,0);
                m1 = MIN(m1,mtr);
            }
            else
            {
                m0 = MAX(m0,1);
                m1 = MIN(m1,mback);
            }

            for(int m=m0; m<=m1; ++m)
            {
                const double s = dir*m*ds;
                double x = R.x + s*R.nx;
                double y = R.y + s*R.ny;
                // differences over the cells of the grid of the sample
                const double dc = multi ? gcell(G,x,y,R.nx,R.ny) : R.d;
                double xm = x-dc*R.nx, ym = y-dc*R.ny;
                double xp = x+dc*R.nx, yp = y+dc*R.ny;
                clampxy(p,x,y);
                clampxy(p,xm,ym);
                clampxy(p,xp,yp);

                if(!leaf(G,x,y,multi))
                continue;

                if(side==0 && m==mtr)
                {
                    et[k] = ip(q,*G.eta,x,y);
                    ht[k] = ip(q,*G.WL,x,y);
                }

                if(side==0)
                {
                    const double em = ip(q,*G.eta,xm,ym);
                    const double ep = ip(q,*G.eta,xp,yp);

                    if(!std::isnan(em) && !std::isnan(ep))
                    sl[k] = MAX(sl[k], fabs(ep-em)/(2.0*dc));
                }

                const double S = bc3_ramp((s+R.sback)/MAX(R.sa+R.sback,1.0e-12));
                const double w = (m==0 || (side==0 && m==mtr) || (side==1 && m==mback)) ? 0.5 : 1.0;

                if(S>0.0 && !multi)
                {
                I[k] += w*S*integrand(R,ig,x,y)*ds;

                if(m5)
                I2[k] += w*S*(*integrand_pa)(R,ig,x,y)*ds;
                }

                if(S>0.0 && multi)
                {
                bc3_point Rg = R;
                Rg.d = dc;
                I[k] += w*S*integrand(Rg,ig,x,y)*ds;

                if(m5)
                I2[k] += w*S*(*integrand_pa)(Rg,ig,x,y)*ds;
                }
            }
        }
    }

    if(nc>0)
    {
        MPI_Allreduce(MPI_IN_PLACE,et.data(),nc,MPI_DOUBLE,MPI_SUM,reef3d_comm());
        MPI_Allreduce(MPI_IN_PLACE,ht.data(),nc,MPI_DOUBLE,MPI_SUM,reef3d_comm());
        MPI_Allreduce(MPI_IN_PLACE,sl.data(),nc,MPI_DOUBLE,MPI_MAX,reef3d_comm());
        MPI_Allreduce(MPI_IN_PLACE,I.data(),nc,MPI_DOUBLE,MPI_SUM,reef3d_comm());

        if(m5)
        MPI_Allreduce(MPI_IN_PLACE,I2.data(),nc,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    }

    // ------------------------------------------------------------
    // state and strength (the same on all ranks)
    // ------------------------------------------------------------
    nbreak = 0;

    for(int k=0; k<nc; ++k)
    {
        bc3_point &R = cand[k];

        R.H = R.eta - et[k];
        R.ht = MAX(ht[k],1.0e-3);
        R.dpn = I[k];

        if(R.sa<=0.0 || R.H<=Hmin)
        {
            R.state=0;
            R.nu=0.0;
            continue;
        }

        // a crest of a wave travels close to the phase speed: maxima that stall (ripples, a flat crest whose maximum
        // jumps) have a small C and a large B. No onset below Cmin of the linear phase speed sqrt(g tanh(kh)/k),
        // k = 2 pi / L, h the depth at the crest.
        // With the period of the generated waves, c_lin is that of the waves at the crest depth: short waves riding on
        // the waves (NHFLOW: L ~ h) have their own crests with u_s of the long wave and a small C.
        double clin = sqrt(g*MAX(R.wl,1.0e-3));

        if(Tdom>0.0)
        {
            const double w = 2.0*M_PI/Tdom;
            const double hh = MAX(R.wl,1.0e-3);
            double kk = MAX(w*w/g, w/sqrt(g*hh));

            for(int q=0; q<50; ++q)
            {
                const double th = tanh(kk*hh);
                const double f = g*kk*th - w*w;
                const double df = g*th + g*kk*hh*(1.0-th*th);
                const double dk = f/df;
                kk -= dk;

                if(fabs(dk)<1.0e-12*kk)
                break;
            }

            clin = w/kk;
        }
        else
        if(R.L>0.0)
        {
            const double kk = 2.0*M_PI/R.L;
            clin = sqrt(g*tanh(kk*MAX(R.wl,1.0e-3))/kk);
        }

        // ------------------------------------------------------------
        // model 5 (A 350 5): breaker scales, strength, duration and energy of steepness-limited breaking from the
        // literature, the limiting steepness, absorbing pressure (fnpf_breaking_barthelemy.cpp, breaking_crest3d.h)
        // ------------------------------------------------------------
        if(model==5)
        {
            const double hs = MAX(R.wl-R.eta,1.0e-3);
            double w=0.0, N=30.0;

            if(R.L>0.0)
            {
                N = MAX(R.L/MAX(R.d,1.0e-12), 30.0);
                const double mu = R.C*R.C/(g*hs);
                const double kh = 2.0*M_PI*hs/R.L;
                w = MIN(MAX((0.9-mu)/0.3,0.0),1.0)*MIN(MAX((kh-0.8)/0.6,0.0),1.0);
            }

            // the resolution correction of the onset threshold (calibrated on focused packets at N = 30-120 cells per
            // wavelength) fades out between N = 120 and 200: B = 0.85 holds where the crest slow-down is resolved
            const double wN = MIN(MAX((200.0-N)/80.0,0.0),1.0);
            const double Bth = Bon - w*wN*BonN/sqrt(N);

            // the B samples of the window |B - Bth| < win (every step), for Gamma = T_b dB/dt (D18: linear fit of B(t)
            // over |B - 0.85| < 0.03); a crest that falls back below the window before onset starts a new window
            if(R.state==0 && R.B<Bth-win)
            {
                R.g0=0.0;
                for(int q=0; q<5; ++q)
                R.gs[q]=0.0;

                // a crest whose breaking ended (gclosed 2) can break again once its B has fallen below the window
                R.gclosed = 0;
            }

            if(R.gclosed==0 && R.hasC==1 && fabs(R.B-Bth)<win)
            {
                if(R.gs[0]<0.5)
                R.g0 = t;

                const double tt = t-R.g0;
                R.gs[0] += 1.0;
                R.gs[1] += tt;
                R.gs[2] += R.B;
                R.gs[3] += tt*tt;
                R.gs[4] += tt*R.B;
            }

            // onset: the breaker scales of D18, k_b from the crest's trough-to-trough length, c_b and T_b from linear
            // dispersion at the still-water depth (not the tracked crest speed, which is 0.7-0.9 c_b at onset)
            // the limiting steepness (Stokes: k H/2 = 0.44 for H/L = 0.142): a crest steeper than that cannot travel as a
            // wave of permanent form and breaks, whatever its B (Toffoli et al. 2010: front-face slopes up to 0.55 in
            // random seas); on grids that do not resolve the growth of B the B criterion can come too late for it
            const double Sl = M_PI*R.H/MAX(R.L,1.0e-6);
            const bool over = (R.L>0.0 && w>0.5 && Sl>Slim);

            if(R.state==0 && R.C>=Cmin*clin && ((R.gclosed!=2 && R.B>Bth) || (w>0.5 && Sl>1.25*Slim)))
            {
                R.state = 1;
                R.ton = t;
                deepest_onset = MAX(deepest_onset, R.wl-R.eta);

                R.Lb = R.L;
                R.Hb = R.H;
                const double kb = 2.0*M_PI/MAX(R.Lb,1.0e-6);
                R.cb = sqrt(g*tanh(kb*hs)/kb);
                R.Tb = R.Lb/MAX(R.cb,1.0e-6);
                R.wdeep = w;
                R.gclosed = 0;
            }

            if(R.state!=1)
            {
                R.nu=0.0;
                R.nua=0.0;
                continue;
            }

            // the window closes when B has passed it after onset, at the latest 0.25 T_b after onset
            if(R.gclosed==0 && (R.B>Bth+win || t-R.ton>0.25*R.Tb))
            R.gclosed = 1;

            // deep 2: b from the local slope of the breaker, S_b = k H / 2 (H crest to trough ahead), with the laboratory fit
            // b = 0.4 (S - 0.08)^2.5 of Romero, Melville & Kleiss (2012, JPO 42) (Drazen et al. 2008: b ~ S^2.5);
            // geometric, so it does not depend on how well the grid resolves the growth of B
            // The slope is the largest while the window is open (up to 0.25 T_b after onset): the onset on coarse
            // grids (Bth < Bon) comes before the crest has reached its breaking steepness.
            if(deep==2 && (R.ton==t || R.gclosed==0))
            {
                const double Sb = M_PI*R.H/MAX(R.L,1.0e-6);

                if(R.ton==t || Sb>R.Gam)
                {
                    R.Gam = Sb;
                    R.b = (Sb>0.08) ? MIN(0.4*pow(Sb-0.08,2.5), bmax) : 0.0;
                }

                R.Hb = MAX(R.Hb, R.H);
            }

            // deep 1: Gamma and b while the window is open: b = 0.034 (Gamma - 0.30)^2.5 (D18 eq. 3.1), at most bmax;
            // with fewer than 3 samples in the window (B jumped across it) the slope of the last B samples as model 4.
            // On grids that under-resolve the crest (Bth < Bon) u_s and C, and so B and dB/dt, are off by about the
            // factor Bth/Bon (16: RP1 at L/40 u_s 1.25, C 1.60 against 1.32, 1.53 at L/97): Gamma x Bon/Bth
            if(deep!=2 && (R.ton==t || R.gclosed==0))
            {
                double G = 0.0;

                if(R.gs[0]>=2.5)
                {
                    const double n = R.gs[0];
                    const double den = R.gs[3] - R.gs[1]*R.gs[1]/n;
                    G = (den>0.0) ? R.Tb*(R.gs[4] - R.gs[1]*R.gs[2]/n)/den : 0.0;
                }
                else
                G = MIN(R.Tb*bc3_slope(R.tb,R.bh,R.nbh,5), 1.62);

                G *= Bon/MAX(Bth,1.0e-6);
                R.Gam = G;
                R.b = (deep==1 && G>0.30) ? MIN(0.034*pow(G-0.30,2.5), bmax) : 0.0;
            }

            // end: a deep-water breaker after tau T_b (the active breaking of the b fit), a bore when its front face
            // has flattened (as model 4); not in the step of onset
            const bool deepbr = (R.wdeep>0.5);

            if(R.ton<t && ((deepbr && t-R.ton>=tau*R.Tb && !over) || (!deepbr && sl[k]<slope_end)))
            {
                // one event per steepening: no new onset until B has fallen below the window (gclosed 2)
                R.state=0;
                R.gclosed=2;
                R.nu=0.0;
                R.nua=0.0;
                continue;
            }

            // dissipation: a deep-water breaker by the absorbing surface pressure pa = nua S eta_t (Guignard & Grilli
            // 2001, Mohanlal et al. 2023), a bore by the viscosity as model 4
            R.mech = (deepbr && m5) ? 1 : 0;
            R.eps = epsf(R);
            R.dpa = I2[k];

            if(R.mech==1)
            {
                // the share fvisc of eps by the viscosity on the front face (the eddy viscosity of the roller, Tian et al.
                // 2012; it also keeps the front face of the potential-flow crest regular), the rest by the pressure
                R.nu = (R.dpn>1.0e-12) ? fvisc*R.eps/R.dpn : 0.0;
                R.nu = MIN(R.nu, fabs(R.C)*(R.sa+R.sback));
                R.nu = MAX(R.nu, 0.0);

                R.nua = (R.dpa>1.0e-12) ? (1.0-fvisc)*R.eps/R.dpa : 0.0;
                R.nua = MIN(R.nua, R.cb);

                // above the limiting steepness the largest absorption (the wave cannot hold the energy)
                if(over && fvisc<1.0)
                R.nua = R.cb;

                R.nua = MIN(R.nua, nuacap);
                R.nua = MAX(R.nua, 0.0);
            }
            else
            {
                R.nua = 0.0;
                R.nu = (R.dpn>1.0e-12) ? R.eps/R.dpn : 0.0;
                R.nu = MIN(R.nu, fabs(R.C)*(R.sa+R.sback));
                R.nu = MAX(R.nu, 0.0);
            }

            ++nbreak;
            continue;
        }

        // onset threshold: Bon, in deep and intermediate water lowered by BonN/sqrt(N) with N = L/d the cells per
        // wavelength of the crest: on coarse grids the crest slow-down before breaking is not resolved, C stays high and
        // u_s low, and B of a breaking crest stays below Bon. Deep and intermediate water by both
        //   mu = C^2/(g h) (linear waves: tanh(kh)/kh): full correction for mu < 0.6, none for mu > 0.9; crests and
        //   bores in shallow water travel at C^2 >= g h, and the short crests riding on the bores of the inner surf zone
        //   (L ~ 2 h) have kh ~ 2 by their own L;
        //   kh = 2 pi h / L: full correction for kh > 1.4, none for kh < 0.8; the thin crests of the swash travel slower
        //   than sqrt(g h);
        // h the still-water depth at the crest. N at least 30, the coarsest grid of the calibration: short crests
        // (ripples, crests riding on a longer wave) keep the threshold of N = 30.
        double Bth = Bon;

        if(BonN>0.0 && R.L>0.0)
        {
            const double N = MAX(R.L/MAX(R.d,1.0e-12), 30.0);
            const double hs = MAX(R.wl-R.eta,1.0e-3);
            const double mu = R.C*R.C/(g*hs);
            const double kh = 2.0*M_PI*hs/R.L;
            const double w = MIN(MAX((0.9-mu)/0.3,0.0),1.0)*MIN(MAX((kh-0.8)/0.6,0.0),1.0);
            Bth = Bon - w*BonN/sqrt(N);
        }

        // onset
        if(R.state==0 && R.B>Bth && R.C>=Cmin*clin)
        {
            R.state = 1;
            R.ton = t;
            deepest_onset = MAX(deepest_onset, R.wl-R.eta);

            // deep-water strength from dB/dt at onset (Derakhti, Banner & Kirby 2018)
            R.b = 0.0;

            if(deep==1)
            {
                const double Tb = R.L/MAX(fabs(R.C),1.0e-6);

                // Gamma at most 1.62, the largest of the data of the fit (Derakhti et al. 2018, Table 1; b = 0.068): on
                // coarse grids B of the tracked crest jumps between samples, and dB/dt over the last samples gave
                // Gamma up to 6 (b up to 2) in the Tian et al. packets at 40-80 cells per wavelength
                const double Gm = MIN(Tb*bc3_slope(R.tb,R.bh,R.nbh,5), 1.62);

                if(Gm>0.30)
                R.b = 0.034*pow(Gm-0.30,2.5);
            }
        }

        if(R.state!=1)
        {
            R.nu=0.0;
            continue;
        }

        // end (not in the step of onset)
        if(R.ton<t && sl[k]<slope_end)
        {
            R.state=0;
            R.nu=0.0;
            continue;
        }

        R.eps = epsf(R);
        R.nu = (R.dpn>1.0e-12) ? R.eps/R.dpn : 0.0;
        R.nu = MIN(R.nu, fabs(R.C)*(R.sa+R.sback));
        R.nu = MAX(R.nu, 0.0);

        ++nbreak;
    }

    // the candidate of each crest point (rank, its number there)
    std::unordered_map<long long,int> ck;
    ck.reserve(2*cand.size()+1);

    auto ckey = [](const bc3_point &P) { return ((long long)P.rank<<32) | (long long)P.ser; };

    for(int k=0; k<nc; ++k)
    ck.emplace(ckey(cand[k]),k);

    // the state goes back to the own crest points
    for(bc3_point &P : pts)
    {
    auto it = ck.find(ckey(P));
    if(it!=ck.end())
    {
        const bc3_point &R = cand[it->second];
        P.state = R.state;
        P.ton = R.ton;
        P.b = R.b;
        P.nu = R.nu;
        P.sa = R.sa;
        P.H = R.H;
        bc3_copy5(P,R);
        P.nua = R.nua;
    }
    }

    // the halo copies of the points of the other ranks carry the new state as well
    for(bc3_point &Q : halo)
    {
    auto it = ck.find(ckey(Q));
    if(it!=ck.end())
    {
        const bc3_point &R = cand[it->second];
        Q.state = R.state;
        Q.ton = R.ton;
        Q.b = R.b;
        Q.sa = R.sa;
        Q.H = R.H;
        bc3_copy5(Q,R);
    }
    }

    // ------------------------------------------------------------
    // painting
    // ------------------------------------------------------------
    for(const bc3_grid &G : GL)
    if(G.paint)
    paint(p,G,0.0,multi);
}

// parameter interval of a ray in the own cells of a grid (all: with the cells filled around it), widened by mg
void breaking_crest3d::range(lexer *pg, const bc3_grid &G, bool all, const bc3_point &R, double dir, double ds, int &m0, int &m1, double mg)
{
    lexer *p = G.p;

    // an axis with a wall side: the ray is not cut there (clampxy), the own cells are tested per sample
    const bool xwall = wallside[1]==1 || wallside[2]==1;
    const bool ywall = wallside[3]==1 || wallside[4]==1;

    // longest ray: the diagonal of the domain
    const double Lx = pg->global_xmax-pg->global_xmin;
    const double Ly = (p->j_dir==1) ? pg->global_ymax-pg->global_ymin : 0.0;
    const double smax_all = sqrt(Lx*Lx+Ly*Ly);

    const int i0 = all ? 0 : G.i0, i1 = all ? p->knox : G.i1;
    const int j0 = all ? 0 : G.j0, j1 = all ? p->knoy : G.j1;
    const double xa0 = p->XN[i0+marge], xb0 = p->XN[i1+marge];
    const double ya0 = (p->j_dir==1) ? p->YN[j0+marge] : -1.0e20, yb0 = (p->j_dir==1) ? p->YN[j1+marge] : 1.0e20;

    // s in [0, smax_all] with x_c + dir s n inside [xa,xb) x [ya,yb), widened by mg
    const double xa = xa0-mg, xb = xb0+mg, ya = ya0-mg, yb = yb0+mg;
    double s0=0.0, s1=smax_all;
    const double vx = dir*R.nx, vy = dir*R.ny;

    if(!xwall)
    {
    if(fabs(vx)>1.0e-14)
    {
        const double a = (xa-R.x)/vx, b = (xb-R.x)/vx;
        s0 = MAX(s0,MIN(a,b));
        s1 = MIN(s1,MAX(a,b));
    }
    else
    if(R.x<xa || R.x>=xb)
    s1=-1.0;
    }

    if(p->j_dir==1 && !ywall)
    {
        if(fabs(vy)>1.0e-14)
        {
            const double a = (ya-R.y)/vy, b = (yb-R.y)/vy;
            s0 = MAX(s0,MIN(a,b));
            s1 = MIN(s1,MAX(a,b));
        }
        else
        if(R.y<ya || R.y>=yb)
        s1=-1.0;
    }

    m0 = (int)ceil(s0/ds - 1.0e-9);
    m1 = (int)floor(s1/ds + 1.0e-9);
}

void breaking_crest3d::paint(lexer *pg, const bc3_grid &G, double shift, bool multi)
{
    lexer *p = G.p;
    slice *vb = G.vb;       // nullptr (with brk): only the absorbing pressure
    slice *kw=G.kw, *pa=G.pa, *vbd=G.vbd, *kwd=G.kwd, *Hout=G.Hout;
    int *brk = G.brk;

    // mesh refinement: the largest and the smallest cell of the grid
    double dm = 0.0, dmin = 1.0e20;

    if(multi)
    {
        for(int ii=0; ii<p->knox; ++ii)
        {
            dm = MAX(dm, p->DXN[ii+marge]);
            dmin = MIN(dmin, p->DXN[ii+marge]);
        }

        if(p->j_dir==1)
        for(int jj=0; jj<p->knoy; ++jj)
        {
            dm = MAX(dm, p->DYN[jj+marge]);
            dmin = MIN(dmin, p->DYN[jj+marge]);
        }
    }

    for(size_t k=0; k<cand.size(); ++k)
    {
        if(cand[k].state!=1 || cand[k].sa<=0.0)
        continue;

        bc3_point R = cand[k];

        // the front has moved on since the rays were cast (a step of a finer level within the step of level 0)
        if(shift!=0.0)
        {
            R.x += MAX(R.C,0.0)*shift*R.nx;
            R.y += MAX(R.C,0.0)*shift*R.ny;
        }

        // the cells around a sample within the strip of a crest point of a coarser grid
        const int nr = multi ? MAX(1,(int)floor(1.5*R.d/dmin+1.0e-9)) : 1;

        const double ds = 0.5*R.d;
        const double sf0 = -R.sback-2.0*R.d, sf1 = R.sa+2.0*R.d;
        const double mg = 2.0*R.d + 2.0*MAX(multi ? dm : p->DXM, 1.0e-12);

        for(int side=0; side<2; ++side)
        {
        const double dir = (side==0) ? 1.0 : -1.0;
        int m0, m1;
        range(pg,G,true,R,dir,ds,m0,m1,mg);
        m0 = MAX(m0, side);
        m1 = MIN(m1, (side==0) ? (int)ceil(sf1/ds) : (int)ceil(-sf0/ds));

        for(int m=m0; m<=m1; ++m)
        {
            const double s = dir*m*ds;
            double x = R.x + s*R.nx;
            double y = R.y + s*R.ny;
            const bool slid = clampxy(pg,x,y);

            const int ic = cell_i(p,x), jc = cell_j(p,y);

            if(ic<-marge || jc<-marge)
            continue;

            for(int qi=-nr; qi<=nr+1; ++qi)
            for(int qj=-nr*p->j_dir; qj<=(nr+1)*p->j_dir; ++qj)
            {
                const int ii=ic+qi, jj=jc+qj;

                if(ii<0 || ii>=p->knox || jj<0 || jj>=p->knoy)
                continue;

                // position along the ray and distance from it; for a sample slid along a wall, from the sample
                const double cx = p->XP[ii+marge] - (slid ? x : R.x);
                const double cy = (p->j_dir==1) ? p->YP[jj+marge] - (slid ? y : R.y) : 0.0;
                const double sc = (slid ? s : 0.0) + cx*R.nx + cy*R.ny;
                const double pd = fabs(-cx*R.ny + cy*R.nx);
                // half width of the painted strip: 1.5 cells, so that the strips of neighbouring crest points overlap
                // and reach the cells next to the side walls
                double rr = 1.5*MAX(p->DXN[ii+marge], (p->j_dir==1) ? p->DYN[jj+marge] : 0.0);

                if(multi)
                rr = MAX(rr, 1.5*R.d);

                if(pd>rr || sc<sf0 || sc>sf1)
                continue;

                const int n = (ii-p->imin)*p->jmax + (jj-p->jmin);

                if(p->wet[n]==0)
                continue;

                // vbd (NHFLOW A 550 5): the viscosity of the deep-water breakers in its own field (and wavenumber kwd),
                // without the flags, which seed the bore viscosity of the caller
                if(vbd!=nullptr && R.mech==1)
                {
                    if(sc>=-R.sback && sc<=R.sa && R.nu>0.0)
                    {
                        const double v = R.nu*bc3_ramp((sc+R.sback)/MAX(R.sa+R.sback,1.0e-12));

                        if(v>(*vbd)(ii,jj))
                        {
                            (*vbd)(ii,jj) = v;

                            if(kwd!=nullptr)
                            (*kwd)(ii,jj) = R.kw;
                        }
                    }

                    continue;
                }

                if(brk!=nullptr)
                brk[n] = 1;
                
                if(Hout!=nullptr)
                (*Hout)(ii,jj) = MAX((*Hout)(ii,jj), R.H);

                if(sc>=-R.sback && sc<=R.sa && R.mech==1 && R.nua>0.0)
                {
                    const double v = MIN(R.nua,G.pacap)*bc3_ramp((sc+R.sback)/MAX(R.sa+R.sback,1.0e-12));

                    if(v>(*pa)(ii,jj))
                    (*pa)(ii,jj) = v;
                }

                if(vb!=nullptr && sc>=-R.sback && sc<=R.sa && (R.mech==0 || R.nu>0.0))
                {
                    const double v = R.nu*bc3_ramp((sc+R.sback)/MAX(R.sa+R.sback,1.0e-12));

                    if(v>(*vb)(ii,jj))
                    {
                        (*vb)(ii,jj) = v;

                        if(kw!=nullptr)
                        (*kw)(ii,jj) = R.kw;
                    }
                }
            }
        }
        }
    }
}

void breaking_crest3d::log(lexer *p, double t, const char *file)
{
    if(rank!=0)
    return;

    if(!logf.is_open())
    {
        // a restart (I 45 1) goes on with the log of the checkpoint
        if(reefckpt_open(logf,file,p->I45))
        logf<<"# t id x y nx ny eta C us B state H h_c h_t b eps nu L dpn"
            <<((model==5) ? " Gamma nwin c_b T_b L_b H_b mech nua dpa" : "")<<endl;
    }

    for(const bc3_point &R : cand)
    {
    logf<<t<<" "<<R.id<<" "<<R.x<<" "<<R.y<<" "<<R.nx<<" "<<R.ny<<" "<<R.eta<<" "<<R.C<<" "<<R.us<<" "<<R.B<<" "<<R.state
        <<" "<<R.H<<" "<<R.wl<<" "<<R.ht<<" "<<R.b<<" "<<R.eps<<" "<<R.nu<<" "<<R.L<<" "<<R.dpn;

    if(model==5)
    logf<<" "<<R.Gam<<" "<<R.gs[0]<<" "<<R.cb<<" "<<R.Tb<<" "<<R.Lb<<" "<<R.Hb<<" "<<R.mech<<" "<<R.nua<<" "<<R.dpa;

    logf<<"\n";
    }

    // (on disk at a checkpoint)
    logf.flush();
}
