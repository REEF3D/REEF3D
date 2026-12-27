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

#include"soil_stress_mg.h"
#include<algorithm>
#include<cmath>
#include<Eigen/Sparse>

using namespace std;

// the coarsest level: at most this many unknowns (all ranks) for the Cholesky factorisation on rank 0
static constexpr long mg_direct = 6000;

struct soil_mg::direct
{
    Eigen::SimplicialLLT<Eigen::SparseMatrix<double> > llt;
    Eigen::VectorXd rhs, sol;
    std::vector<int> cnt, dsp;
    std::vector<double> loc;
};

soil_mg::soil_mg(const grid &gg, int ncomp) : g(gg), nc(ncomp), dir(new direct)
{
}

soil_mg::~soil_mg()
{
    delete dir;
}

void soil_mg::size(level &L) const
{
    L.NY = L.n[1]+2;
    L.NZ = L.n[2]+2;
    L.N = (L.n[0]+2)*L.NY*L.NZ;
}

// row numbers, the diagonal of the smoother (with the couplings to other ranks), the vectors
void soil_mg::finish(level &L) const
{
    const int nr = int(L.A.row.size());
    L.num.assign(size_t(nc)*L.N,-1);
    for(int r=0;r<nr;++r)
    L.num[L.A.row[r]] = r;

    L.dinv.assign(nr,1.0);
    for(int r=0;r<nr;++r)
    {
        double d = L.A.val[L.A.ptr[r]];
        for(int m=L.A.ptr[r]+1;m<L.A.ptr[r+1];++m)
        if(L.num[L.A.col[m]]<0)
        d += fabs(L.A.val[m]);
        L.dinv[r] = d>0.0 ? 1.0/d : 0.0;
    }
    L.x.assign(size_t(nc)*L.N,0.0);
    L.b.assign(size_t(nc)*L.N,0.0);
}

bool soil_mg::setup(matrix &&A)
{
    lev.clear();
    lev.emplace_back();
    level &F = lev.back();
    for(int d=0;d<3;++d)
    {
        F.n[d] = g.n[d];
        F.h[d] = g.h[d];
    }
    size(F);
    F.A = std::move(A);
    finish(F);

    for(int l=0;l<30;++l)
    {
        level &L = lev.back();
        long nu = long(L.A.row.size());
        int nm[3] = {L.n[0],L.n[1],L.n[2]};
        MPI_Allreduce(MPI_IN_PLACE,&nu,1,MPI_LONG,MPI_SUM,g.comm);
        MPI_Allreduce(MPI_IN_PLACE,nm,3,MPI_INT,MPI_MAX,g.comm);
        if(nu<=mg_direct)
        break;

        // coarsened: the directions of the small spacings, with more than one cell
        double hmin = 1.0e300;
        for(int d=0;d<3;++d)
        if(nm[d]>1 && (d!=1 || g.dim3))
        hmin = min(hmin,L.h[d]);
        if(hmin>1.0e299)
        break;
        for(int d=0;d<3;++d)
        {
            L.co[d] = nm[d]>1 && (d!=1 || g.dim3) && L.h[d]<1.5*hmin;
            L.f[d] = L.co[d] ? 0.5 : 1.0;
        }

        level C;
        coarsen(L,C);
        lev.push_back(std::move(C));
    }

    return coarse_factor(lev.back());
}

// the next level: blocks of two cells of the rank in the coarsened directions, the matrix from the rows of L
void soil_mg::coarsen(const level &L0, level &C) const
{
    level &L = const_cast<level&>(L0);
    for(int d=0;d<3;++d)
    {
        C.n[d] = L.co[d] ? (L.n[d]+1)/2 : L.n[d];
        C.h[d] = L.co[d] ? 2.0*L.h[d] : L.h[d];
    }
    size(C);

    auto cidx = [&](int d, int i) -> int
    {
        if(!L.co[d] || i<0)
        return i;
        return i>=L.n[d] ? C.n[d] : i/2;
    };
    auto cmap = [&](int u) -> int
    {
        const int c = u/L.N, q = u%L.N;
        const int i = q/(L.NY*L.NZ)-1, j = (q/L.NZ)%L.NY-1, k = q%L.NZ-1;
        return c*C.N + C.id(cidx(0,i),cidx(1,j),cidx(2,k));
    };

    const int nr = int(L.A.row.size());
    L.agg.resize(nr);
    for(int r=0;r<nr;++r)
    L.agg[r] = cmap(L.A.row[r]);

    // the coarse rows in the order of the grid
    std::vector<int> cr(L.agg);
    std::sort(cr.begin(),cr.end());
    cr.erase(std::unique(cr.begin(),cr.end()),cr.end());
    std::vector<int> cn(size_t(nc)*C.N,-1);
    for(size_t r=0;r<cr.size();++r)
    cn[cr[r]] = int(r);

    std::vector<std::vector<pair<int,double> > > rows(cr.size());
    std::vector<double> cm(cr.size(),0.0);
    for(size_t r=0;r<cr.size();++r)
    rows[r].emplace_back(cr[r],0.0);

    // (the boundaries with the largest f: with less than the f of their direction the matrix can become indefinite)
    double fmax = 0.0;
    for(int d=0;d<3;++d)
    if(d!=1 || g.dim3)
    fmax = std::max(fmax,L.f[d]);
    for(int r=0;r<nr;++r)
    {
        const int u = L.A.row[r], cu = u/L.N, q = u%L.N;
        auto &R = rows[cn[L.agg[r]]];
        auto add = [&](int c, double v)
        {
            for(auto &e : R)
            if(e.first==c)
            {
                e.second += v;
                return;
            }
            R.emplace_back(c,v);
        };

        // the same component: gradients of one direction, f of the direction; what is left of the diagonal: the mass and
        // the boundaries. Other components: the product of the gradients of the two directions
        double rest = L.A.val[L.A.ptr[r]] - L.A.mass[r];
        double diag = 0.0;
        for(int m=L.A.ptr[r]+1;m<L.A.ptr[r+1];++m)
        {
            const int s = L.A.col[m], cs = s/L.N, qs = s%L.N;
            double v = L.A.val[m];
            if(cs==cu)
            {
                rest += v;
                const int dq = abs(qs-q);
                v *= dq>=L.NY*L.NZ-1 ? L.f[0] : (dq>=L.NZ-1 && L.NZ>2 ? L.f[1] : L.f[2]);
                diag -= v;
            }
            else
            v *= sqrt(L.f[cu]*L.f[cs]);
            add(cmap(s),v);
        }
        R[0].second += diag + fmax*rest + L.A.mass[r];
        cm[cn[L.agg[r]]] += L.A.mass[r];
    }

    C.A.row = cr;
    C.A.mass = cm;
    C.A.ptr.assign(1,0);
    for(auto &R : rows)
    {
        for(auto &e : R)
        {
            C.A.col.push_back(e.first);
            C.A.val.push_back(e.second);
        }
        C.A.ptr.push_back(int(C.A.col.size()));
    }
    finish(C);
}

// one layer with edges and corners: x, then y, then z (as soil_stress::halo)
void soil_mg::halo(const level &L, double *f) const
{
    for(int d=0;d<3;++d)
    {
        if(d==1 && !g.dim3)
        continue;
        const int a = d==0 ? 1 : 0, b = d==2 ? 1 : 2;
        const int st[3] = {L.NY*L.NZ,L.NZ,1};
        const int n1 = L.n[a]+2, n2 = L.n[b]+2, nm = L.n[d];
        const int rm = g.nb[2*d]==-2 ? MPI_PROC_NULL : g.nb[2*d];
        const int rp = g.nb[2*d+1]==-2 ? MPI_PROC_NULL : g.nb[2*d+1];

        if(g.per[d] && rm==MPI_PROC_NULL && rp==MPI_PROC_NULL)
        {
            for(int c=0;c<nc;++c)
            for(int m1=0;m1<n1;++m1)
            for(int m2=0;m2<n2;++m2)
            {
                double *e = f + size_t(c)*L.N + m1*st[a] + m2*st[b];
                e[(nm+1)*st[d]] = e[st[d]];
                e[0] = e[nm*st[d]];
            }
            continue;
        }
        if(rm==MPI_PROC_NULL && rp==MPI_PROC_NULL)
        continue;

        const int ns = nc*n1*n2;
        sbuf.resize(ns);
        rbuf.resize(ns);
        for(int side=0;side<2;++side)
        {
            const int from = side==0 ? 1 : nm, to = side==0 ? nm+1 : 0;
            const int dst = side==0 ? rm : rp, src = side==0 ? rp : rm;
            int m = 0;
            for(int c=0;c<nc;++c)
            for(int m1=0;m1<n1;++m1)
            for(int m2=0;m2<n2;++m2)
            sbuf[m++] = f[size_t(c)*L.N + m1*st[a] + m2*st[b] + from*st[d]];
            MPI_Sendrecv(sbuf.data(),ns,MPI_DOUBLE,dst,740+side,rbuf.data(),ns,MPI_DOUBLE,src,740+side,g.comm,MPI_STATUS_IGNORE);
            if(src==MPI_PROC_NULL)
            continue;
            m = 0;
            for(int c=0;c<nc;++c)
            for(int m1=0;m1<n1;++m1)
            for(int m2=0;m2<n2;++m2)
            f[size_t(c)*L.N + m1*st[a] + m2*st[b] + to*st[d]] = rbuf[m++];
        }
    }
}

bool soil_mg::coarse_factor(level &L)
{
    direct &D = *dir;
    int rank, np;
    MPI_Comm_rank(g.comm,&rank);
    MPI_Comm_size(g.comm,&np);

    // global numbers, with the halo
    const int nr = int(L.A.row.size());
    int first = 0;
    MPI_Exscan(&nr,&first,1,MPI_INT,MPI_SUM,g.comm);
    if(rank==0)
    first = 0;
    std::vector<double> num(size_t(nc)*L.N,-1.0);
    for(int r=0;r<nr;++r)
    num[L.A.row[r]] = double(first+r);
    halo(L,num.data());

    std::vector<int> ri, ci;
    std::vector<double> v;
    for(int r=0;r<nr;++r)
    for(int m=L.A.ptr[r];m<L.A.ptr[r+1];++m)
    {
        const int c = int(num[L.A.col[m]]);
        if(c>=first+r)
        {
            ri.push_back(c);
            ci.push_back(first+r);
            v.push_back(L.A.val[m]);
        }
    }

    D.cnt.assign(np,0);
    D.dsp.assign(np,0);
    MPI_Gather(&nr,1,MPI_INT,D.cnt.data(),1,MPI_INT,0,g.comm);
    const int nz = int(v.size());
    std::vector<int> cz(np,0), dz(np,0);
    MPI_Gather(&nz,1,MPI_INT,cz.data(),1,MPI_INT,0,g.comm);
    int nt=0, zt=0;
    for(int r=0;r<np;++r)
    {
        D.dsp[r] = nt;
        dz[r] = zt;
        nt += D.cnt[r];
        zt += cz[r];
    }
    std::vector<int> RI(rank==0?zt:0), CI(rank==0?zt:0);
    std::vector<double> V(rank==0?zt:0);
    MPI_Gatherv(ri.data(),nz,MPI_INT,RI.data(),cz.data(),dz.data(),MPI_INT,0,g.comm);
    MPI_Gatherv(ci.data(),nz,MPI_INT,CI.data(),cz.data(),dz.data(),MPI_INT,0,g.comm);
    MPI_Gatherv(v.data(),nz,MPI_DOUBLE,V.data(),cz.data(),dz.data(),MPI_DOUBLE,0,g.comm);

    int ok = 1;
    if(rank==0)
    {
        std::vector<Eigen::Triplet<double> > t;
        t.reserve(zt);
        for(int m=0;m<zt;++m)
        t.emplace_back(RI[m],CI[m],V[m]);
        Eigen::SparseMatrix<double> M(nt,nt);
        M.setFromTriplets(t.begin(),t.end());
        D.llt.compute(M);
        ok = D.llt.info()==Eigen::Success ? 1 : 0;
        D.rhs.resize(nt);
    }
    D.loc.resize(nr);
    MPI_Bcast(&ok,1,MPI_INT,0,g.comm);
    return ok==1;
}

void soil_mg::coarse_solve(level &L)
{
    direct &D = *dir;
    int rank;
    MPI_Comm_rank(g.comm,&rank);
    const int nr = int(L.A.row.size());
    for(int r=0;r<nr;++r)
    D.loc[r] = L.b[L.A.row[r]];
    MPI_Gatherv(D.loc.data(),nr,MPI_DOUBLE,rank==0?D.rhs.data():nullptr,D.cnt.data(),D.dsp.data(),MPI_DOUBLE,0,g.comm);
    if(rank==0)
    D.sol = D.llt.solve(D.rhs);
    MPI_Scatterv(rank==0?D.sol.data():nullptr,D.cnt.data(),D.dsp.data(),MPI_DOUBLE,D.loc.data(),nr,MPI_DOUBLE,0,g.comm);
    for(int r=0;r<nr;++r)
    L.x[L.A.row[r]] = D.loc[r];
}

void soil_mg::vcycle(size_t l)
{
    level &L = lev[l];
    if(l+1==lev.size())
    {
        coarse_solve(L);
        return;
    }
    level &C = lev[l+1];
    const matrix &A = L.A;
    const int nr = int(A.row.size());
    double *x = L.x.data();
    const double *b = L.b.data();

    // forward Gauss-Seidel from zero (the halo zero)
    std::fill(L.x.begin(),L.x.end(),0.0);
    for(int r=0;r<nr;++r)
    {
        double s = b[A.row[r]];
        for(int m=A.ptr[r]+1;m<A.ptr[r+1];++m)
        s -= A.val[m]*x[A.col[m]];
        x[A.row[r]] = s*L.dinv[r];
    }

    // the residual to the coarse level
    halo(L,x);
    std::fill(C.b.begin(),C.b.end(),0.0);
    for(int r=0;r<nr;++r)
    {
        double s = b[A.row[r]];
        for(int m=A.ptr[r];m<A.ptr[r+1];++m)
        s -= A.val[m]*x[A.col[m]];
        C.b[L.agg[r]] += s;
    }
    vcycle(l+1);
    for(int r=0;r<nr;++r)
    x[A.row[r]] += C.x[L.agg[r]];

    // backward Gauss-Seidel, the values of the other ranks those before the sweep
    halo(L,x);
    for(int r=nr-1;r>=0;--r)
    {
        double s = b[A.row[r]];
        for(int m=A.ptr[r];m<A.ptr[r+1];++m)
        s -= A.val[m]*x[A.col[m]];
        x[A.row[r]] += s*L.dinv[r];
    }
}

void soil_mg::cycle(const double *r, double *z)
{
    level &F = lev[0];
    for(int u : F.A.row)
    F.b[u] = r[u];
    vcycle(0);
    for(int u : F.A.row)
    z[u] = F.x[u];
}
