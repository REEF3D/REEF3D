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

#include"sound_field.h"
#include<cmath>
#include<cstdio>
#include<cstdlib>
#include<fstream>
#include<sstream>
#include<algorithm>
#include<cstring>

namespace
{
    const double PIs = 3.14159265358979323846;
    double kern(double d) {return d<2.0 ? 0.25*(1.0 + std::cos(0.5*PIs*d)) : 0.0;}     // the Peskin kernel (sum 1 at unit spacing)
}

sound_field::sound_field(MPI_Comm c, const setup &S, const std::vector<source> &src) : com_(c), S_(S), src_(src)
{
    MPI_Comm_rank(com_,&rank_);
    MPI_Comm_size(com_,&np_);

    const double h = S_.dx;
    const int nx = std::max(1, int(std::lround((S_.x1 - S_.x0)/h))), ny = S_.twoD ? 1 : std::max(1, int(std::lround((S_.y1 - S_.y0)/h)));
    const int nz = std::max(1, int(std::lround((S_.z1 - S_.z0)/h)));

    spx_ = S_.nsp;
    spy_ = S_.twoD ? 0 : S_.nsp;
    spb_ = S_.nsp;
    spt_ = S_.surf ? 1 : S_.nsp;                             // (one cell of air above the box: the surface at its top)
    NX_ = nx + 2*spx_;
    NY_ = ny + 2*spy_;
    NZ_ = nz + spb_ + spt_;

    // slabs in x (at least one cell; more ranks than cells: the last ones have none)
    const int q = NX_/np_, r = NX_%np_;
    ni_ = q + (rank_<r ? 1 : 0);
    i0_ = rank_*q + std::min(rank_,r);
    nj_ = NY_;
    nk_ = NZ_;

    const size_t n = size_t(ni_+2)*size_t(nj_+2)*size_t(nk_+2);
    for(std::vector<double> *a : {&p_,&py_,&pz_,&vx_,&vy_,&vz_,&K_,&bx_,&by_,&bz_,&pk_,&E_,&ap_})
    a->assign(n,0.0);
    m_.assign(n,WATER);

    // the damping of the layers [1/s] at the cells and at the faces after them: quadratic, for 1e-5 of a wave in and out
    // at normal incidence
    const double cm = std::max(S_.c, S_.bed ? S_.cb : 0.0);
    auto damp = [&](std::vector<double> &d, std::vector<double> &df, int N, int lo, int hi)
    {
        auto at = [&](double x)
        {
            const double a = (lo>1) ? (lo - x)/lo : 0.0, b = (hi>1) ? (x - (N - hi))/hi : 0.0, e = std::max(0.0, std::max(a,b));
            return 3.0*cm*std::log(1.0e5)/(2.0*std::max(1, (a>b) ? lo : hi)*S_.dx)*e*e;
        };
        d.assign(N,0.0);
        df.assign(N,0.0);
        for(int i=0; i<N; ++i)
        {
            d[i] = at(i + 0.5);
            df[i] = at(i + 1.0);
        }
    };
    damp(dx_,fx_,NX_,spx_,spx_);
    damp(dy_,fy_,NY_,spy_,spy_);
    damp(dz_,fz_,NZ_,spb_,spt_);

    for(int k=-1; k<=nk_; ++k)
    for(int j=-1; j<=nj_; ++j)
    for(int i=-1; i<=ni_; ++i)
    {
        unsigned char m = WATER;
        if(S_.bed && Z(k)<S_.zb) m = BED;
        if(S_.surf && Z(k)>S_.zs) m = AIR;
        // the pile itself: rigid where it is wider than the grid
        for(const source &s : src_)
        if(s.type==2 && s.R>=1.5*h && !S_.twoD && Z(k)>=s.z0 && m!=AIR && std::hypot(X(i) - s.x, Y(j) - s.y)<s.R - 0.5*h)
        m = RIGID;
        m_[id(i,j,k)] = m;
    }
    m0_ = m_;

    material();

    for(source &s : src_)
    prepare(s);
}

void sound_field::material()
{
    // K at the cells, 1/rho at the faces between i and i+1 (the mean density of the two); closed next to a rigid cell
    auto rho = [&](unsigned char m) {return m==BED ? S_.rhob : S_.rho;};
    double cm = S_.c;

    for(size_t q=0; q<m_.size(); ++q)
    {
        K_[q] = (m_[q]==WATER) ? S_.rho*S_.c*S_.c : (m_[q]==BED ? S_.rhob*S_.cb*S_.cb : 0.0);
        if(m_[q]==BED) cm = std::max(cm, S_.cb);
    }

    const size_t sx = 1, sy = size_t(ni_+2), sz = sy*size_t(nj_+2);
    auto face = [&](size_t a, size_t b)
    {
        if(m_[a]==RIGID || m_[b]==RIGID || (m_[a]==AIR && m_[b]==AIR)) return 0.0;
        // to the surface (p = 0 in the air cell at half the distance from the face): the gradient over half a cell
        // and half the mass, 1/rho over dx as inside but p = 0 at the face: twice
        double r = (m_[a]==AIR || m_[b]==AIR) ? 2.0/rho(m_[a]==AIR ? m_[b] : m_[a]) : 2.0/(rho(m_[a]) + rho(m_[b]));
        if(!sh_.empty() && kind_!=BODY_SOFT) r *= 1.0 - 0.5*(double(sh_[a]) + double(sh_[b]));      // the part a floating body leaves open
        return r;
    };
    for(int k=-1; k<nk_; ++k)
    for(int j=-1; j<nj_; ++j)
    for(int i=-1; i<ni_; ++i)
    {
        const size_t q = id(i,j,k);
        bx_[q] = face(q,q+sx);
        by_[q] = S_.twoD ? 0.0 : face(q,q+sy);
        bz_[q] = face(q,q+sz);
    }

    // a cell that a floating body takes a part of has less water: stiffer by its open volume, but not by less than the mean
    // of its open faces (the time step stays that of the water)
    if(!sh_.empty() && kind_!=BODY_SOFT)
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    for(int i=0; i<ni_; ++i)
    {
        const size_t q = id(i,j,k);
        if(sh_[q]<=0.0f) continue;
        double g = 2.0*sh_[q] + 0.5*(double(sh_[q+sx]) + double(sh_[q-sx]) + double(sh_[q+sz]) + double(sh_[q-sz]));
        g = S_.twoD ? g/4.0 : (g + sh_[q] + 0.5*(double(sh_[q+sy]) + double(sh_[q-sy])))/6.0;
        K_[q] /= std::max(1.0e-3, std::max(1.0 - double(sh_[q]), 1.0 - g));
    }

    MPI_Allreduce(MPI_IN_PLACE,&cm,1,MPI_DOUBLE,MPI_MAX,com_);
    // (the surface faces with twice 1/rho: the limit of the leapfrog a little lower, 1/sqrt(2 d + 1) for one such face)
    dtm_ = 0.95*S_.dx/(cm*std::sqrt((S_.twoD ? 2.0 : 3.0) + (S_.surf ? 0.5 : 0.0)));

    // a soft body: a cell may have such a face on several sides
    if(kind_==BODY_SOFT && !sh_.empty())
    {
        double g = 0.0;
        for(int k=0; k<nk_; ++k)
        for(int j=0; j<nj_; ++j)
        for(int i=0; i<ni_; ++i)
        {
            const size_t q = id(i,j,k);
            g = std::max(g, K_[q]*(bx_[q] + bx_[q-sx] + by_[q] + by_[q-sy] + bz_[q] + bz_[q-sz]));
        }
        MPI_Allreduce(MPI_IN_PLACE,&g,1,MPI_DOUBLE,MPI_MAX,com_);
        if(g>0.0) dtm_ = std::min(dtm_, 0.95*S_.dx*std::sqrt(2.0/g));
    }
}

// ---------------------------------------------------------------------------------------------
// the floating bodies
// ---------------------------------------------------------------------------------------------

void sound_field::compose()
{
    m_ = m0_;
    if(kind_==BODY_SOFT && !sh_.empty())
    for(size_t q=0; q<m_.size(); ++q)
    if(sh_[q]>0.5f && m_[q]!=RIGID)
    {
        m_[q] = AIR;
        p_[q] = py_[q] = pz_[q] = 0.0;
    }
}

void sound_field::cast(const std::vector<body> &B)
{
    // rays along z, ns x ns per column of cells: a body is between the crossings of its triangles; the share of a cell is the
    // length of the rays in it. Several closed parts may overlap: the crossings are counted with their direction (and by
    // turns where the triangles of a ray are not all turned outwards)
    const int ns = 4, nr = S_.twoD ? 1 : ns;
    const double h = S_.dx;
    sh_.assign(m_.size(), 0.0f);
    wf_.clear();

    const size_t sy = size_t(ni_+2), sz = sy*size_t(nj_+2), st[3] = {1, sy, sz};
    std::vector<float> one(B.size()>1 ? m_.size() : 0);
    std::vector<std::vector<std::pair<double,int> > > hit;

    for(size_t b=0; b<B.size(); ++b)
    {
        const std::vector<double> &T = B[b].tri;
        double lo[2] = {1.0e30,1.0e30}, hi[2] = {-1.0e30,-1.0e30};
        for(size_t t=0; t<T.size(); t+=3)
        for(int d=0; d<2; ++d)
        {
            lo[d] = std::min(lo[d],T[t+d]);
            hi[d] = std::max(hi[d],T[t+d]);
        }
        // the columns of this rank (with the halo) under the body; the rays a hair off the lattice, so that they meet no edge
        const double ox = 1.3e-6*h, oy = 0.7e-6*h;
        const int ia = std::max(-1, int(std::floor((lo[0] - X(0))/h - 0.5))), ib = std::min(ni_, int(std::ceil((hi[0] - X(0))/h + 0.5)));
        const int ja = S_.twoD ? 0 : std::max(-1, int(std::floor((lo[1] - Y(0))/h - 0.5))), jb = S_.twoD ? 0 : std::min(nj_, int(std::ceil((hi[1] - Y(0))/h + 0.5)));
        std::vector<float> &f = (B.size()>1) ? one : sh_;
        if(B.size()>1) std::fill(one.begin(), one.end(), 0.0f);

        if(ib>=ia && jb>=ja && !T.empty())
        {
            const int mx = (ib - ia + 1)*ns, my = (jb - ja + 1)*nr;
            const double x0 = X(ia) - 0.5*h + 0.5*h/ns + ox, y0 = S_.twoD ? Y(0) + oy : Y(ja) - 0.5*h + 0.5*h/nr + oy, hs = h/ns;
            hit.assign(size_t(mx)*my, {});
            for(size_t t=0; t<T.size(); t+=9)
            {
                const double *P = &T[t], *Q = P + 3, *R = P + 6;
                const double D = (Q[0] - P[0])*(R[1] - P[1]) - (R[0] - P[0])*(Q[1] - P[1]);
                if(D==0.0) continue;
                const double xa = std::min(P[0],std::min(Q[0],R[0])), xb = std::max(P[0],std::max(Q[0],R[0]));
                const double ya = std::min(P[1],std::min(Q[1],R[1])), yb = std::max(P[1],std::max(Q[1],R[1]));
                const int i0 = std::max(0, int(std::ceil((xa - x0)/hs))), i1 = std::min(mx-1, int(std::floor((xb - x0)/hs)));
                const int j0 = S_.twoD ? ((y0>=ya && y0<=yb) ? 0 : 1) : std::max(0, int(std::ceil((ya - y0)/hs)));
                const int j1 = S_.twoD ? 0 : std::min(my-1, int(std::floor((yb - y0)/hs)));
                for(int j=j0; j<=j1; ++j)
                for(int i=i0; i<=i1; ++i)
                {
                    const double x = x0 + i*hs, y = y0 + j*hs;
                    const double u = ((x - P[0])*(R[1] - P[1]) - (R[0] - P[0])*(y - P[1]))/D, v = ((Q[0] - P[0])*(y - P[1]) - (x - P[0])*(Q[1] - P[1]))/D;
                    if(u<0.0 || v<0.0 || u + v>1.0) continue;
                    hit[size_t(i) + size_t(mx)*j].push_back({P[2] + u*(Q[2] - P[2]) + v*(R[2] - P[2]), D>0.0 ? 1 : -1});
                }
            }
            const double w = 1.0/(ns*nr), zb = Z(-1) - 0.5*h;
            for(int j=0; j<my; ++j)
            for(int i=0; i<mx; ++i)
            {
                std::vector<std::pair<double,int> > &H = hit[size_t(i) + size_t(mx)*j];
                if(H.size()<2) continue;
                std::sort(H.begin(), H.end());
                int sum = 0, in = 0;
                for(const auto &q : H) sum += q.second;
                for(size_t n=0; n+1<H.size(); ++n)
                {
                    in += (sum==0) ? H[n].second : (n%2==0 ? 1 : -1);
                    if(in==0) continue;
                    const double a = (H[n].first - zb)/h, c = (H[n+1].first - zb)/h;
                    for(int k=std::max(0,int(std::floor(a))); k<=std::min(nk_+1,int(std::floor(c))); ++k)
                    f[id(ia + i/ns, ja + j/nr, k-1)] += float(w*std::max(0.0, std::min(c,k+1.0) - std::max(a,double(k))));
                }
            }
        }

        // the faces of this body, with its share of them
        const int jc = S_.twoD ? 1 : std::max(ja-1,-1);
        if(kind_==BODY_MOVING)
        for(int k=-1; k<nk_; ++k)
        for(int j=(S_.twoD ? 0 : jc); j<=(S_.twoD ? 0 : std::min(jb,nj_-1)); ++j)
        for(int i=std::max(ia-1,-1); i<=std::min(ib,ni_-1); ++i)
        for(int d=0; d<3; ++d)
        {
            if(S_.twoD && d==1) continue;
            const size_t q = id(i,j,k), q2 = q + st[d];
            const double s = 0.5*(double(f[q]) + double(f[q2]));
            if(s<=0.0 || m0_[q]==RIGID || m0_[q2]==RIGID || (m0_[q]==AIR && m0_[q2]==AIR)) continue;
            wall_face F;
            F.q = q; F.d = d; F.b = int(b); F.s = std::min(s,1.0);
            F.r[0] = X(i) + (d==0 ? 0.5*h : 0.0) - B[b].c[0];
            F.r[1] = Y(j) + (d==1 ? 0.5*h : 0.0) - B[b].c[1];
            F.r[2] = Z(k) + (d==2 ? 0.5*h : 0.0) - B[b].c[2];
            if(S_.twoD) F.r[1] = 0.0;
            wf_.push_back(F);
        }
        if(B.size()>1)
        for(size_t q=0; q<sh_.size(); ++q)
        sh_[q] += one[q];
    }
    for(float &x : sh_)
    x = std::min(x,1.0f);
}

double sound_field::body_volume() const
{
    double V = 0.0;
    if(!sh_.empty())
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    for(int i=0; i<ni_; ++i)
    V += sh_[id(i,j,k)];
    MPI_Allreduce(MPI_IN_PLACE,&V,1,MPI_DOUBLE,MPI_SUM,com_);
    return V*S_.dx*S_.dx*(S_.twoD ? 1.0 : S_.dx);
}

void sound_field::set_bodies(const std::vector<body> &B, int kind)
{
    if(kind==BODY_NONE || B.empty())
    return;

    // moved by a fiftieth of a cell since the last cast?
    bool now = (kind!=kind_ || B.size()!=bo0_.size() || sh_.empty());
    for(size_t b=0; !now && b<B.size(); ++b)
    {
        now = B[b].tri.size()!=bo0_[b].tri.size();
        for(size_t t=0; !now && t<B[b].tri.size(); ++t)
        now = std::fabs(B[b].tri[t] - bo0_[b].tri[t])>0.02*S_.dx;
    }

    auto vel = [](const body &o, const wall_face &F)
    {
        const double *w = o.w, *r = F.r;
        const double c[3] = {w[1]*r[2] - w[2]*r[1], w[2]*r[0] - w[0]*r[2], w[0]*r[1] - w[1]*r[0]};
        return o.v[F.d] + c[F.d];
    };
    std::vector<double> *V[3] = {&vx_,&vy_,&vz_};
    dv_.clear();

    if(now)
    {
        // the velocity at a face is that of the water in its open part and of the body in the rest: taken apart with the
        // old shares and put together with the new ones (over the next step: all at once would be a click)
        const bool first = bo_.size()!=B.size();
        std::vector<double> so[3], uo[3];
        if(kind==BODY_MOVING)
        {
            auto gather = [&](const std::vector<body> &O, std::vector<double> *s, std::vector<double> *u)
            {
                for(int d=0; d<3; ++d)
                {
                    s[d].assign(m_.size(),0.0);
                    u[d].assign(m_.size(),0.0);
                }
                for(const wall_face &F : wf_)
                {
                    s[F.d][F.q] += F.s;
                    u[F.d][F.q] += F.s*vel(O[F.b],F);
                }
            };
            if(!first) gather(bo_,so,uo);
            kind_ = kind;
            cast(B);
            std::vector<double> sn[3], un[3];
            const std::vector<body> &O = first ? B : bo_;    // (the step begins with the velocity the last one ended with)
            gather(O,sn,un);
            for(int d=0; d<3; ++d)
            for(size_t q=0; q<m_.size(); ++q)
            if(sn[d][q]>0.0 || (!first && so[d][q]>0.0))
            {
                const double a = first ? 0.0 : std::min(1.0,so[d][q]), u0 = first ? 0.0 : uo[d][q];
                const double c = std::min(1.0,sn[d][q]);
                // (the water where the body filled the face: with the body)
                const double vw = (a<0.98) ? ((*V[d])[q] - u0)/(1.0 - a) : u0/a;
                dv_.push_back({q, d, (1.0 - c)*vw + un[d][q] - (*V[d])[q]});
            }
        }
        else
        {
            kind_ = kind;
            cast(B);
        }
        bo0_ = B;
        compose();
        material();
    }

    // from the velocities of the last step to these, over the next one
    const bool first = bo_.size()!=B.size();
    U0_.clear();
    for(size_t b=0; b<B.size(); ++b)
    {
        const body &o = first ? B[b] : bo_[b];
        for(int q=0; q<3; ++q) U0_.push_back(o.v[q]);
        for(int q=0; q<3; ++q) U0_.push_back(o.w[q]);
    }
    bo_ = B;
    for(body &o : bo_) {o.tri.clear(); o.tri.shrink_to_fit();}
}

// ---------------------------------------------------------------------------------------------

void sound_field::set_cells(const std::function<int(double,double,double,int)> &fn)
{
    int ch = 0;
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    for(int i=0; i<ni_; ++i)
    {
        const size_t q = id(i,j,k);
        const int m = fn(X(i),Y(j),Z(k),m0_[q]);
        if(m!=m0_[q])
        {
            m0_[q] = (unsigned char)(m);
            if(m==AIR || m==RIGID)
            p_[q] = py_[q] = pz_[q] = 0.0;
            ch = 1;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&ch,1,MPI_INT,MPI_MAX,com_);
    if(ch==0)
    return;

    // the halo of the cells in x
    std::vector<double> a(m0_.begin(), m0_.end());
    halo(a,true);
    halo(a,false);
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    {
        if(rank_>0) m0_[id(-1,j,k)] = (unsigned char)(a[id(-1,j,k)]);
        if(rank_<np_-1) m0_[id(ni_,j,k)] = (unsigned char)(a[id(ni_,j,k)]);
    }
    compose();
    material();
}

void sound_field::halo(std::vector<double> &a, bool up)
{
    if(np_==1)
    return;
    const int n = nj_*nk_, L = rank_>0 ? rank_-1 : MPI_PROC_NULL, R = rank_<np_-1 ? rank_+1 : MPI_PROC_NULL;
    std::vector<double> s(n), r(n);
    const int is = up ? ni_-1 : 0, ir = up ? -1 : ni_;
    int q = 0;
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    s[q++] = a[id(is,j,k)];
    MPI_Sendrecv(s.data(),n,MPI_DOUBLE,up ? R : L,71,r.data(),n,MPI_DOUBLE,up ? L : R,71,com_,MPI_STATUS_IGNORE);
    if((up ? L : R)==MPI_PROC_NULL)
    return;
    q = 0;
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    a[id(ir,j,k)] = r[q++];
}

// ---------------------------------------------------------------------------------------------
// the sources
// ---------------------------------------------------------------------------------------------

void sound_field::prepare(source &s)
{
    inj_.emplace_back();
    std::vector<inj> &I = inj_.back();
    const double h = S_.dx, dy = S_.twoD ? 1.0 : h;

    if(s.type==2)
    {
        // the wall of the pile: a ring of the radius R (narrower than the grid: a line), per cell layer the weights
        // sum to 1/(dx dy)
        const bool ring = s.R>=1.5*h && !S_.twoD;
        for(int k=0; k<nk_; ++k)
        {
            const double z = Z(k);
            if(z<s.z0 || z>s.z1)
            continue;
            double sum = 0.0;
            std::vector<inj> L;
            for(int j=0; j<nj_; ++j)
            for(int i=0; i<ni_; ++i)
            {
                const double w = ring ? kern(std::fabs(std::hypot(X(i) - s.x, Y(j) - s.y) - s.R)/h)
                                      : kern(std::fabs(X(i) - s.x)/h)*(S_.twoD ? 1.0 : kern(std::fabs(Y(j) - s.y)/h));
                if(w<=0.0 || m_[id(i,j,k)]==RIGID || m_[id(i,j,k)]==AIR)
                continue;
                L.push_back({id(i,j,k), w, z, -1});
                sum += w;
            }
            MPI_Allreduce(MPI_IN_PLACE,&sum,1,MPI_DOUBLE,MPI_SUM,com_);
            for(inj &q : L)
            {
                q.w /= sum*h*h*dy/h;                         // the rate Q is per length of the pile: per area of the layer
                I.push_back(q);
            }
        }
        return;
    }

    // a point, spread with the kernel: a monopole on the cells, a dipole on the faces of each direction
    for(int f=(s.type==3 ? 0 : -1); f<(s.type==3 ? 3 : 0); ++f)
    {
        if(S_.twoD && f==1)
        continue;
        for(int k=0; k<nk_; ++k)
        for(int j=0; j<nj_; ++j)
        for(int i=0; i<ni_; ++i)
        {
            const double w = kern(std::fabs(X(i) + (f==0 ? 0.5*h : 0.0) - s.x)/h)*(S_.twoD ? 1.0 : kern(std::fabs(Y(j) + (f==1 ? 0.5*h : 0.0) - s.y)/h))
                           * kern(std::fabs(Z(k) + (f==2 ? 0.5*h : 0.0) - s.z)/h);
            if(w>0.0)
            I.push_back({id(i,j,k), w/(h*h*dy), Z(k), f});
        }
    }
}

double sound_field::wall(const source &s, double t) const
{
    // w0 exp(-t/tau) for t > 0, its jump smoothed over half the shortest period the grid carries (a raised cosine: 0.79
    // of the sound at f_max is left, nothing at 3 f_max)
    const double Ts = 0.5/f_max();
    if(t<=0.0)
    return 0.0;
    const double r = t<Ts ? 0.5*(1.0 - std::cos(PIs*t/Ts)) : 1.0;
    return s.w0*r*std::exp(-t/s.tau);
}

bool sound_field::quiet(double t0, double t1) const
{
    if(on_ || kind_==BODY_MOVING)
    return false;
    for(const source &s : src_)
    {
        double a = s.t0, b = s.t1;
        if(s.type==1) b = s.t0 + 2.0/s.f;
        if(s.type==3) {if(s.F.empty()) continue; a = s.F.front()[0]; b = s.F.back()[0];}
        if(s.type==2)
        {
            const double T = 10.0*s.tau + (s.zh - s.z0)/s.cp*(s.r!=0.0 ? 12.0 : 1.0);
            // a blow within [t0, t1]
            const int k = s.n>1 ? int(std::floor((t1 - s.t0)/s.dt)) : (t1>=s.t0 ? 0 : -1);
            if(k<0) continue;
            a = s.t0 + std::min(k,s.n-1)*s.dt;
            b = a + T;
        }
        if(t1>=a && t0<b)
        return false;
    }
    return true;
}

void sound_field::add_sources(double t, double dt)
{
    for(size_t n=0; n<src_.size(); ++n)
    {
        const source &s = src_[n];
        const std::vector<inj> &I = inj_[n];

        if(s.type<2)
        {
            // the volume rate Q(t) of the monopole from its pressure at 1 m: 3D p = rho Q'/(4 pi r); 2D (a line along y,
            // per m) the far field |p| = rho w |Q|/4 sqrt(2/(pi k r))
            double Q = 0.0;
            const double w = 2.0*PIs*s.f;
            const double A3 = 4.0*PIs*s.p1/(S_.rho*w), A2 = 4.0*s.p1/(S_.rho*w)*std::sqrt(0.5*PIs*w/S_.c);
            const double A = S_.twoD ? A2 : A3;
            if(s.type==0 && t>s.t0 && t<s.t1)
            {
                // the tone, ramped over two periods at both ends
                const double r = std::min(1.0, 0.5*s.f*std::min(t - s.t0, s.t1 - t));
                Q = A*r*r*(3.0 - 2.0*r)*std::sin(w*(t - s.t0));
            }
            if(s.type==1 && t>s.t0 && t<s.t0 + 2.0/s.f)
            {
                // the pressure a Ricker pulse (1 - 2 a^2) exp(-a^2), a = pi f (t - t0 - 1/f): Q its integral
                const double a = PIs*s.f*(t - s.t0 - 1.0/s.f);
                Q = A*w*(t - s.t0 - 1.0/s.f)*std::exp(-a*a);
            }
            if(Q!=0.0)
            for(const inj &q : I)
            p_[q.c] += dt*K_[q.c]*Q*q.w;
        }

        if(s.type==2)
        {
            const double T = 10.0*s.tau + (s.zh - s.z0)/s.cp*(s.r!=0.0 ? 12.0 : 1.0);
            for(int b=0; b<s.n; ++b)
            {
                const double tb = t - s.t0 - b*s.dt;
                if(tb<=0.0 || tb>T)
                continue;
                for(const inj &q : I)
                {
                    // the bulge down from the head; reflected at the toe and at the head, r of it each time
                    double w1 = 0.0, w0 = 0.0, am = 1.0;
                    for(int m=0; m<(s.r!=0.0 ? 12 : 1); ++m)
                    {
                        const double L = s.zh - s.z0, d = (m%2==0) ? m*L + (s.zh - q.z) : m*L + (q.z - s.z0);
                        const double ta = tb - d/s.cp;
                        if(ta<-dt) break;
                        w1 += am*wall(s, ta + 0.5*dt);
                        w0 += am*wall(s, ta - 0.5*dt);
                        am *= s.r;
                    }
                    const double Q = 2.0*PIs*s.R*(w1 - w0)/dt;            // the volume per time and length of the pile
                    p_[q.c] += dt*K_[q.c]*Q*q.w;
                }
            }
        }

        if(s.type==3 && s.F.size()>1 && t>=s.F.front()[0] && t<=s.F.back()[0])
        {
            size_t a = std::upper_bound(s.F.begin(), s.F.end(), t, [](double u, const std::array<double,4> &f){return u<f[0];}) - s.F.begin();
            a = std::min(std::max(a,size_t(1)), s.F.size()-1);
            const double w = (t - s.F[a-1][0])/std::max(1.0e-30, s.F[a][0] - s.F[a-1][0]);
            double F[3];
            for(int q=0; q<3; ++q)
            F[q] = (1.0 - w)*s.F[a-1][q+1] + w*s.F[a][q+1];
            // the start and the mean of the force are no sound: ramped in over a tenth of the record
            const double g = std::min(1.0, 10.0*(t - s.F.front()[0])/(s.F.back()[0] - s.F.front()[0]));
            const double gs = g*g*(3.0 - 2.0*g);
            for(const inj &q : I)
            {
                std::vector<double> &v = (q.face==0) ? vx_ : (q.face==1 ? vy_ : vz_);
                const std::vector<double> &b = (q.face==0) ? bx_ : (q.face==1 ? by_ : bz_);
                v[q.c] += dt*b[q.c]*gs*F[q.face]*q.w;
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// one step: v at n+1/2, p at n+1
// ---------------------------------------------------------------------------------------------

void sound_field::step(double t, double dt)
{
    // the layers at the ends are perfectly matched (Berenger): the pressure in three parts, each driven and damped by one
    // direction only (p_ the sum, py_ and pz_ two of them); the last faces closed
    const double cf = dt/S_.dx;
    const size_t sy = size_t(ni_+2), sz = sy*size_t(nj_+2);
    const bool d3 = !S_.twoD;

    halo(p_,false);

    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    {
        const size_t o = id(0,j,k);
        const double *p = &p_[o], *px = p + 1, *py = p + sy, *pz = p + sz, *bx = &bx_[o], *by = &by_[o], *bz = &bz_[o], *d = &fx_[i0_];
        double *vx = &vx_[o], *vy = &vy_[o], *vz = &vz_[o], *ap = &ap_[o];
        const int nx = (rank_==np_-1) ? ni_-1 : ni_;
        const double hy = 0.5*dt*fy_[j], hz = 0.5*dt*fz_[k], ay = (1.0 - hy)/(1.0 + hy), az = (1.0 - hz)/(1.0 + hz);
        const double cy = (d3 && j<nj_-1) ? cf/(1.0 + hy) : 0.0, cz = (k<nk_-1) ? cf/(1.0 + hz) : 0.0;

        for(int i=0; i<nx; ++i)
        {
            const double h = 0.5*dt*d[i];
            vx[i] = ((1.0 - h)*vx[i] - cf*bx[i]*(px[i] - p[i]))/(1.0 + h);
        }
        for(int i=0; i<ni_; ++i)
        {
            const double ex = bx[i]*(px[i] - p[i]), ey = by[i]*(py[i] - p[i]), ez = bz[i]*(pz[i] - p[i]);
            vy[i] = ay*vy[i] - cy*ey;
            vz[i] = az*vz[i] - cz*ez;
            const double a2 = ex*ex + ey*ey + ez*ez;         // the particle acceleration (times dx)
            ap[i] = a2>ap[i] ? a2 : ap[i];
        }
    }

    // the hull of a moving body: its acceleration, by its share of the face
    if(!acc_.empty())
    for(const wall_face &F : wf_)
    {
        const double *A = &acc_[6*F.b], *r = F.r;
        const double c[3] = {A[4]*r[2] - A[5]*r[1], A[5]*r[0] - A[3]*r[2], A[3]*r[1] - A[4]*r[0]};
        (F.d==0 ? vx_ : (F.d==1 ? vy_ : vz_))[F.q] += dt*F.s*(A[F.d] + c[F.d]);
    }

    for(const kick &F : dv_)
    (F.d==0 ? vx_ : (F.d==1 ? vy_ : vz_))[F.q] += dt/Tst_*F.v;

    halo(vx_,true);

    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    {
        const size_t o = id(0,j,k);
        const double *K = &K_[o], *vx = &vx_[o], *vy = &vy_[o], *vz = &vz_[o], *vxb = vx - 1, *vyb = vy - sy, *vzb = vz - sz, *d = &dx_[i0_];
        double *p = &p_[o], *qy = &py_[o], *qz = &pz_[o], *pk = &pk_[o], *E = &E_[o];
        const double hy = 0.5*dt*dy_[j], hz = 0.5*dt*dz_[k], ay = (1.0 - hy)/(1.0 + hy), az = (1.0 - hz)/(1.0 + hz);
        const double cy = cf/(1.0 + hy), cz = cf/(1.0 + hz);

        for(int i=0; i<ni_; ++i)
        {
            const double h = 0.5*dt*d[i];
            double qx = p[i] - qy[i] - qz[i];
            qx = ((1.0 - h)*qx - cf*K[i]*(vx[i] - vxb[i]))/(1.0 + h);
            qy[i] = ay*qy[i] - cy*K[i]*(vy[i] - vyb[i]);
            qz[i] = az*qz[i] - cz*K[i]*(vz[i] - vzb[i]);
            p[i] = qx + qy[i] + qz[i];
            const double a = std::fabs(p[i]);
            pk[i] = a>pk[i] ? a : pk[i];
            E[i] += dt*p[i]*p[i];
        }
    }

    add_sources(t + 0.5*dt, dt);
}

double sound_field::energy() const
{
    double e = 0.0;
    const double V = S_.dx*S_.dx*(S_.twoD ? 1.0 : S_.dx);
    for(int k=0; k<nk_; ++k)
    for(int j=0; j<nj_; ++j)
    for(int i=0; i<ni_; ++i)
    {
        const size_t q = id(i,j,k);
        if(K_[q]>0.0)
        e += 0.5*p_[q]*p_[q]/K_[q]*V;
        if(bx_[q]>0.0) e += 0.5*vx_[q]*vx_[q]/bx_[q]*V;
        if(by_[q]>0.0) e += 0.5*vy_[q]*vy_[q]/by_[q]*V;
        if(bz_[q]>0.0) e += 0.5*vz_[q]*vz_[q]/bz_[q]*V;
    }
    MPI_Allreduce(MPI_IN_PLACE,&e,1,MPI_DOUBLE,MPI_SUM,com_);
    return e;
}

int sound_field::advance(double t0, double t1)
{
    for(auto &t : tr_)
    t.clear();

    if(t1<=t0 || quiet(t0,t1))
    return 0;

    on_ = true;
    const int n = std::max(1, int(std::ceil((t1 - t0)/dtm_ - 1.0e-9)));
    const double dt = (t1 - t0)/n, h = S_.dx;
    const size_t np = pb_.size();
    std::vector<double> b(4*np*size_t(n), 0.0);

    Tst_ = t1 - t0;
    acc_.clear();
    if(kind_==BODY_MOVING)
    for(size_t o=0; o<bo_.size(); ++o)
    for(int q=0; q<6; ++q)
    acc_.push_back(((q<3 ? bo_[o].v[q] : bo_[o].w[q-3]) - U0_[6*o+q])/(t1 - t0));

    // (a sample is at the middle of the step, where v is: p the mean of its two ends)
    for(int m=0; m<n; ++m)
    {
        for(size_t q=0; q<np; ++q)
        b[4*(q*size_t(n) + m)] = 0.5*interp(p_, pb_[q][0], pb_[q][1], pb_[q][2], 0.0, 0.0, 0.0);

        step(t0 + m*dt, dt);

        for(size_t q=0; q<np; ++q)
        {
            const std::array<double,3> &x = pb_[q];
            double *o = &b[4*(q*size_t(n) + m)];
            o[0] += 0.5*interp(p_, x[0], x[1], x[2], 0.0, 0.0, 0.0);
            o[1] = interp(vx_, x[0], x[1], x[2], 0.5*h, 0.0, 0.0);
            o[2] = S_.twoD ? 0.0 : interp(vy_, x[0], x[1], x[2], 0.0, 0.5*h, 0.0);
            o[3] = interp(vz_, x[0], x[1], x[2], 0.0, 0.0, 0.5*h);
        }
    }
    Tact_ += t1 - t0;

    if(np>0)
    {
        MPI_Allreduce(MPI_IN_PLACE,b.data(),int(b.size()),MPI_DOUBLE,MPI_SUM,com_);
        for(size_t q=0; q<np; ++q)
        for(int m=0; m<n; ++m)
        {
            const double *o = &b[4*(q*size_t(n) + m)];
            tr_[q].push_back({t0 + (m + 0.5)*dt, o[0], {o[1], o[2], o[3]}});
        }
    }

    dv_.clear();

    // quiet again: no source and the energy a millionth of its largest value; the water is still then
    const double e = energy();
    Emax_ = std::max(Emax_, e);
    on_ = false;
    if(quiet(t1, t1 + 1.0e-9) && e<1.0e-6*Emax_)
    {
        for(std::vector<double> *a : {&p_,&py_,&pz_,&vx_,&vy_,&vz_})
        std::fill(a->begin(), a->end(), 0.0);
        Emax_ = 0.0;
    }
    else
    on_ = true;

    return n;
}

int sound_field::add_probe(double x, double y, double z)
{
    pb_.push_back({x,y,z});
    tr_.emplace_back();
    return int(pb_.size()) - 1;
}

void sound_field::move_probe(int n, double x, double y, double z)
{
    pb_[n] = {x,y,z};
}

double sound_field::interp(const std::vector<double> &a, double x, double y, double z, double ox, double oy, double oz) const
{
    // trilinear; the part of the own cells (the ranks add up)
    const double h = S_.dx;
    const double gx = (x - ox - S_.x0)/h + spx_ - 0.5, gz = (z - oz - S_.z0)/h + spb_ - 0.5;
    const double gy = S_.twoD ? 0.0 : (y - oy - S_.y0)/h + spy_ - 0.5;
    const int i = int(std::floor(gx)), j = int(std::floor(gy)), k = int(std::floor(gz));
    const double wx = gx - i, wy = gy - j, wz = gz - k;
    double r = 0.0;
    for(int c=0; c<8; ++c)
    {
        const int a0 = c&1, a1 = (c>>1)&1, a2 = (c>>2)&1;
        const int ii = i + a0 - i0_, jj = j + a1, kk = k + a2;
        if(ii<0 || ii>=ni_ || jj<0 || jj>=nj_ || kk<0 || kk>=nk_)
        continue;
        const double w = (a0 ? wx : 1.0 - wx)*(a1 ? wy : 1.0 - wy)*(a2 ? wz : 1.0 - wz);
        if(w>0.0)
        r += w*a[id(ii,jj,kk)];
    }
    return r;
}

void sound_field::write_map(const std::string &file, int skip) const
{
    std::ofstream f(file);
    f<<"# the sound since the start (W 60): x y z, the peak pressure [Pa], the exposure int p^2 dt [Pa^2 s], the peak particle acceleration [m/s^2]"<<std::endl;
    char b[200];
    skip = std::max(1,skip);
    for(int k=spb_; k<nk_-spt_; k+=skip)
    for(int j=spy_; j<nj_-spy_; j+=skip)
    for(int i=0; i<ni_; ++i)
    {
        const int ig = i + i0_ - spx_;
        const size_t q = id(i,j,k);
        if(ig<0 || ig>=NX_-2*spx_ || ig%skip!=0 || m_[q]==AIR)
        continue;
        std::snprintf(b,sizeof(b),"%.4f %.4f %.4f %.6g %.6g %.6g\n",X(i),Y(j),Z(k),pk_[q],E_[q],std::sqrt(ap_[q])/S_.dx);
        f<<b;
    }
}

void sound_field::state(std::vector<double> &v) const
{
    for(double x : {double(p_.size()), on_ ? 1.0 : 0.0, Emax_, Tact_})
    v.push_back(x);
    for(const std::vector<double> *a : {&p_,&py_,&pz_,&vx_,&vy_,&vz_,&pk_,&E_,&ap_})
    v.insert(v.end(), a->begin(), a->end());

    // the cells as the flow left them, the bodies at their last cast and their velocities
    v.insert(v.end(), m0_.begin(), m0_.end());
    v.push_back(double(kind_));
    v.push_back(double(bo_.size()));
    for(size_t b=0; b<bo_.size(); ++b)
    {
        v.push_back(double(bo0_[b].tri.size()));
        v.insert(v.end(), bo0_[b].tri.begin(), bo0_[b].tri.end());
        for(const body *o : {&bo0_[b], &bo_[b]})
        for(const double *x : {o->c, o->v, o->w})
        v.insert(v.end(), x, x+3);
    }
}

bool sound_field::restore(const std::vector<double> &v)
{
    const size_t n = p_.size();
    if(v.size()<6 + 10*n || size_t(v[0])!=n)
    return false;
    on_ = v[1]!=0.0;
    Emax_ = v[2];
    Tact_ = v[3];
    size_t o = 4;
    for(std::vector<double> *a : {&p_,&py_,&pz_,&vx_,&vy_,&vz_,&pk_,&E_,&ap_})
    {
        std::copy(v.begin()+o, v.begin()+o+n, a->begin());
        o += n;
    }
    for(size_t q=0; q<n; ++q)
    m0_[q] = (unsigned char)(v[o++]);
    kind_ = int(v[o++]);
    const size_t nb = size_t(v[o++]);
    bo_.assign(nb,body());
    bo0_.assign(nb,body());
    for(size_t b=0; b<nb; ++b)
    {
        const size_t m = size_t(v[o++]);
        bo0_[b].tri.assign(v.begin()+o, v.begin()+o+m);
        o += m;
        for(body *w : {&bo0_[b], &bo_[b]})
        for(double *x : {w->c, w->v, w->w})
        for(int q=0; q<3; ++q)
        x[q] = v[o++];
    }
    if(nb>0) cast(bo0_);
    // (the restored water, not that of compose)
    const std::vector<double> p0 = p_, p1 = py_, p2 = pz_;
    compose();
    p_ = p0; py_ = p1; pz_ = p2;
    material();
    return true;
}

bool sound_field::read(const std::string &name, file &F, std::string &msg)
{
    std::ifstream in(name);
    if(!in.good())
    {
        msg = name + " not found";
        return false;
    }
    std::string line;
    int ln = 0;
    while(std::getline(in,line))
    {
        ++ln;
        std::istringstream s(line);
        std::string k;
        if(!(s>>k) || k[0]=='#')
        continue;
        source q;
        bool ok = true;

        if(k=="water") ok = bool(s>>F.S.c>>F.S.rho);
        else if(k=="grid") {ok = bool(s>>F.S.x0>>F.S.x1>>F.S.y0>>F.S.y1>>F.S.z0>>F.S.z1>>F.S.dx) && F.S.dx>0.0; F.grid = true;}
        else if(k=="surface")
        {
            std::string z;
            ok = bool(s>>z);
            F.surf_given = true;
            F.S.surf = (z!="none");
            if(F.S.surf) F.S.zs = std::atof(z.c_str());
        }
        else if(k=="bed") {ok = bool(s>>F.S.zb>>F.S.rhob>>F.S.cb); F.S.bed = true;}
        else if(k=="tone") {q.type = 0; ok = bool(s>>q.x>>q.y>>q.z>>q.f>>q.p1>>q.t0>>q.t1) && q.f>0.0; F.src.push_back(q);}
        else if(k=="pulse") {q.type = 1; ok = bool(s>>q.x>>q.y>>q.z>>q.f>>q.p1>>q.t0) && q.f>0.0; F.src.push_back(q);}
        else if(k=="pile")
        {
            q.type = 2;
            ok = bool(s>>q.x>>q.y>>q.z0>>q.z1>>q.zh>>q.R>>q.w0>>q.tau>>q.cp>>q.t0>>q.dt>>q.n) && q.tau>0.0 && q.cp>0.0 && q.n>0 && q.zh>=q.z1 && q.z1>q.z0;
            if(ok && !(s>>q.r)) q.r = 0.0;
            F.src.push_back(q);
        }
        else if(k=="force")
        {
            std::string fn;
            q.type = 3;
            ok = bool(s>>q.x>>q.y>>q.z>>fn);
            std::ifstream ff(fn);
            if(!ff.good()) {msg = name + " line " + std::to_string(ln) + ": " + fn + " not found"; return false;}
            std::string l2;
            while(std::getline(ff,l2))
            {
                std::istringstream s2(l2);
                std::array<double,4> v;
                if(s2>>v[0]>>v[1]>>v[2]>>v[3]) q.F.push_back(v);
            }
            F.src.push_back(q);
        }
        else if(k=="probe") {std::array<double,3> v; ok = bool(s>>v[0]>>v[1]>>v[2]); F.probes.push_back(v);}
        else if(k=="bodies")
        {
            std::string w;
            ok = bool(s>>w) && (w=="none" || w=="rigid" || w=="soft" || w=="moving");
            F.bodies = (w=="none") ? BODY_NONE : (w=="soft" ? BODY_SOFT : (w=="moving" ? BODY_MOVING : BODY_RIGID));
        }
        else if(k=="ear") {ok = bool(s>>F.ear_lo>>F.ear_hi); F.ear = true;}
        else ok = false;

        if(!ok)
        {
            msg = name + " line " + std::to_string(ln) + " not understood: " + line;
            return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------------------------
// the ear
// ---------------------------------------------------------------------------------------------

void sound_ear::reset()
{
    *this = sound_ear();
}

void sound_ear::hear(const std::vector<sound_field::sample> &T)
{
    // the particle acceleration, second-order Butterworth filters (state variable form, trapezoidal: stable whatever the step):
    // fourth-order low-pass 20 Hz (lo: steep, the noise of a pile at 100 Hz
    // is far stronger than its infrasound); low-pass 380 Hz (l3) and high-pass 20 Hz (l2): the audible band
    auto filt = [](double *s, double x, double fc, double dt, bool high, double k = 1.41421356237309505)
    {
        const double g = std::tan(PIs*std::min(fc*dt, 0.45));
        const double a1 = 1.0/(1.0 + g*(g + k)), v3 = x - s[1], v1 = a1*s[0] + g*a1*v3, v2 = s[1] + g*v1;
        s[0] = 2.0*v1 - s[0];
        s[1] = 2.0*v2 - s[1];
        return high ? x - k*v1 - v2 : v2;
    };

    if(T.empty())
    {
        // the water is quiet: the filters rest
        std::memset(lo_,0,sizeof(lo_));
        std::memset(l2_,0,sizeof(l2_));
        std::memset(l3_,0,sizeof(l3_));
        first_ = true;
        return;
    }

    for(const sound_field::sample &s : T)
    {
        const double dt = first_ ? 0.0 : s.t - t_;
        double L2 = 0.0, H2 = 0.0;
        for(int q=0; q<3; ++q)
        {
            const double a = (dt>0.0) ? (s.v[q] - vp_[q])/dt : 0.0;
            if(dt>0.0)
            {
                const double l = filt(lo_[q]+2,filt(lo_[q],a,20.0,dt,false,1.847759065),20.0,dt,false,0.765366865);
                const double u = filt(l2_[q],filt(l3_[q],a,380.0,dt,false),20.0,dt,true);
                L2 += l*l;
                H2 += u*u;
                I_[q] += dt*s.p*s.v[q];
            }
            vp_[q] = s.v[q];
        }
        mlo_ = std::max(mlo_, std::sqrt(L2));
        mhi_ = std::max(mhi_, std::sqrt(H2));
        if(dt>0.0) exposure += dt*s.p*s.p;
        peak = std::max(peak, std::fabs(s.p));
        t_ = s.t;
        first_ = false;
    }
}

sound_ear::heard sound_ear::take()
{
    heard h;
    h.lo = mlo_;
    h.hi = mhi_;
    const double n = std::sqrt(I_[0]*I_[0] + I_[1]*I_[1] + I_[2]*I_[2]);
    for(int q=0; q<3; ++q)
    {
        h.dir[q] = n>0.0 ? I_[q]/n : 0.0;
        I_[q] = 0.0;
    }
    mlo_ = mhi_ = 0.0;
    return h;
}

void sound_ear::state(std::vector<double> &v) const
{
    for(int q=0; q<3; ++q)
    for(int m=0; m<2; ++m)
    for(double x : {lo_[q][m], lo_[q][m+2], l2_[q][m], l3_[q][m]})
    v.push_back(x);
    for(int q=0; q<3; ++q)
    {
        v.push_back(vp_[q]);
        v.push_back(I_[q]);
    }
    for(double x : {mlo_, mhi_, t_, first_ ? 1.0 : 0.0, peak, exposure})
    v.push_back(x);
}

void sound_ear::restore(const std::vector<double> &v, size_t &k)
{
    if(v.size()<k + 36)
    return;
    for(int q=0; q<3; ++q)
    for(int m=0; m<2; ++m)
    for(double *x : {&lo_[q][m], &lo_[q][m+2], &l2_[q][m], &l3_[q][m]})
    *x = v[k++];
    for(int q=0; q<3; ++q)
    {
        vp_[q] = v[k++];
        I_[q] = v[k++];
    }
    mlo_ = v[k++]; mhi_ = v[k++]; t_ = v[k++];
    first_ = (v[k++]!=0.0);
    peak = v[k++]; exposure = v[k++];
}
