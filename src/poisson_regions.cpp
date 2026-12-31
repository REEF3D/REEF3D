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

#include"poisson_regions.h"
#include"lexer.h"
#include"fdm.h"
#include"reef3d_mpmd.h"
#include<mpi.h>
#include<cmath>
#include<vector>
#include<algorithm>
#include<utility>

namespace
{
// union-find; the smaller label is the root
struct sets
{
    std::vector<int> up;

    int make()
    {
        up.push_back(int(up.size()));
        return up.back();
    }

    int find(int a)
    {
        while(up[a]!=a)
        a = up[a] = up[up[a]];

        return a;
    }

    void join(int a, int b)
    {
        a = find(a);
        b = find(b);

        if(a<b)
        up[b] = a;
        else
        up[a] = b;
    }
};

// a row sum above this share of the diagonal is a fixed pressure (round-off is about 1e-15)
const double FIXED = 1.0e-9;

// which cell holds the level: the largest diagonal in steps of 2 (the light fluid, open faces), then
// the highest, then the lowest i and j of the whole grid - independent of the decomposition
inline long long pin_key(double diag, int k, long gi, long gj)
{
    const long long e = std::max(-500,std::min(500,std::ilogb(diag))) + 512;
    const long long m = (1LL<<19)-1;

    return (e<<52) | ((long long)(k & 0x3FFF)<<38) | (((m-gi) & m)<<19) | ((m-gj) & m);
}
}

int poisson_regions_pin(lexer *p, fdm *a)
{
    const int nx=p->knox, ny=p->knoy, nz=p->knoz;
    const MPI_Comm comm = reef3d_comm();
    const matrix_diag &M = a->M;

    static std::vector<int> lab;        // label of every cell, -1: no row, or a row without couplings
    lab.assign(size_t(nx)*ny*nz,-1);

    sets S;
    std::vector<char> fixed;

    // couplings across the sides of the block are joined after this pass
    int n=0;
    size_t q=0;
    for(int i=0; i<nx; ++i)
    for(int j=0; j<ny; ++j)
    {
        const int *flag = &p->flag4[(i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax - p->kmin];

        for(int k=0; k<nz; ++k, ++q)
        {
            if(flag[k]<=0)
            continue;

            const double cn=M.n[n], cs=M.s[n], cw=M.w[n], ce=M.e[n], ct=M.t[n], cb=M.b[n], cp=M.p[n];
            ++n;

            if(cn==0.0 && cs==0.0 && cw==0.0 && ce==0.0 && ct==0.0 && cb==0.0)
            continue;

            int l=-1;
            bool fix = cp+cn+cs+cw+ce+ct+cb > FIXED*fabs(cp);

            auto link = [&](double c, bool inside, size_t dq)
            {
                if(c==0.0 || !inside)
                return;

                const int m = lab[q-dq];

                // coupled to a row 1 x = 0
                if(m<0)
                fix = true;

                else if(l<0)
                l = m;

                else if(l!=m)
                S.join(l,m);
            };

            link(cb,k>0,1);
            link(ce,j>0,nz);
            link(cs,i>0,size_t(ny)*nz);

            if(l<0)
            {
                l = S.make();
                fixed.push_back(0);
            }

            lab[q] = l;

            if(fix)
            fixed[l] = 1;
        }
    }

    // the regions of this rank, numbered 0 .. nloc-1
    const int nlab = int(S.up.size());
    std::vector<int> id(nlab,-1);
    int nloc=0;
    for(int l=0; l<nlab; ++l)
    if(S.find(l)==l)
    id[l] = nloc++;

    std::vector<int> fix(nloc,0);
    for(int l=0; l<nlab; ++l)
    {
        id[l] = id[S.find(l)];
        if(fixed[l])
        fix[id[l]] = 1;
    }

    int nrank=1, rank=0;
    MPI_Comm_size(comm,&nrank);
    MPI_Comm_rank(comm,&rank);

    // one rank without a region that lacks a level: done
    if(nrank==1 && std::find(fix.begin(),fix.end(),0)==fix.end())
    return 0;

    std::vector<int> cnt(nrank,nloc), off(nrank+1,0);
    if(nrank>1)
    MPI_Allgather(&nloc,1,MPI_INT,cnt.data(),1,MPI_INT,comm);
    for(int r=0; r<nrank; ++r)
    off[r+1] = off[r]+cnt[r];

    // the sides of the block: the label behind each cell of the lower side comes from the neighbour's
    // upper side, or from the own one where a periodic direction is on one rank
    std::vector<int> pairs;
    {
        const int nd[3] = {nx,ny,nz};
        const int gn[3] = {p->gknox,p->gknoy,p->gknoz};
        const int lo[3] = {p->nb1,p->nb3,p->nb5};
        const int hi[3] = {p->nb4,p->nb2,p->nb6};
        const size_t st[3] = {size_t(ny)*nz,size_t(nz),1};

        // the rows of the cells of the sides
        std::vector<int> row(size_t(nx)*ny*nz,-1);
        int m=0;
        size_t c=0;
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        for(int k=0; k<nz; ++k, ++c)
        if(p->flag4[(i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin]>0)
        row[c] = m++;

        for(int d=0; d<3; ++d)
        {
            const int d1 = d==0 ? 1 : 0, d2 = d==2 ? 1 : 2;
            const int np = nd[d1]*nd[d2];
            std::vector<int> snd(np), rcv;

            for(int u=0; u<nd[d1]; ++u)
            for(int v=0; v<nd[d2]; ++v)
            {
                const int l = lab[u*st[d1]+v*st[d2]+(nd[d]-1)*st[d]];
                snd[u*nd[d2]+v] = l<0 ? -1 : off[rank]+id[l];
            }

            const int to = (nrank>1 && hi[d]>=0) ? hi[d] : MPI_PROC_NULL;
            const int from = (nrank>1 && lo[d]>=0) ? lo[d] : MPI_PROC_NULL;
            bool have=false;

            if(nrank>1)
            {
                int ns=np, nr=0;
                MPI_Sendrecv(&ns,1,MPI_INT,to,4711+d,&nr,1,MPI_INT,from,4711+d,comm,MPI_STATUS_IGNORE);
                rcv.assign(std::max(nr,1),-1);
                MPI_Sendrecv(snd.data(),ns,MPI_INT,to,4721+d,rcv.data(),nr,MPI_INT,from,4721+d,comm,MPI_STATUS_IGNORE);
                have = from!=MPI_PROC_NULL && nr==np;
            }

            if(!have && nd[d]==gn[d])
            {
                rcv = snd;
                have = true;
            }

            int last0=-1, last1=-1;
            for(int s=0; s<2; ++s)
            for(int u=0; u<nd[d1]; ++u)
            for(int v=0; v<nd[d2]; ++v)
            {
                const size_t c0 = u*st[d1]+v*st[d2]+(s==0 ? 0 : (nd[d]-1)*st[d]);
                const int l = lab[c0];
                if(l<0)
                continue;

                const int r = row[c0];
                const double cf = s==0 ? (d==0 ? M.s[r] : (d==1 ? M.e[r] : M.b[r])) : (d==0 ? M.n[r] : (d==1 ? M.w[r] : M.t[r]));
                if(cf==0.0)
                continue;

                // upper side: the neighbour makes the pair; without one (and not periodic on one rank)
                // the level of the region is left to the matrix as it is
                if(s==1)
                {
                    if(to==MPI_PROC_NULL && nd[d]!=gn[d])
                    fix[id[l]] = 1;
                    continue;
                }

                const int o = have ? rcv[u*nd[d2]+v] : -1;
                if(o<0)
                {
                    fix[id[l]] = 1;
                    continue;
                }

                const int me = off[rank]+id[l];
                if(me!=last0 || o!=last1)
                {
                    pairs.push_back(me);
                    pairs.push_back(o);
                    last0 = me;
                    last1 = o;
                }
            }
        }
    }

    // the regions of the whole domain
    const int ntot = off[nrank];
    std::vector<int> gfix(fix), gpairs(pairs);
    if(nrank>1)
    {
        gfix.assign(std::max(ntot,1),0);
        MPI_Allgatherv(fix.data(),nloc,MPI_INT,gfix.data(),cnt.data(),off.data(),MPI_INT,comm);

        int np=int(pairs.size());
        std::vector<int> pc(nrank), po(nrank+1,0);
        MPI_Allgather(&np,1,MPI_INT,pc.data(),1,MPI_INT,comm);
        for(int r=0; r<nrank; ++r)
        po[r+1] = po[r]+pc[r];
        gpairs.assign(std::max(po[nrank],1),0);
        MPI_Allgatherv(pairs.data(),np,MPI_INT,gpairs.data(),pc.data(),po.data(),MPI_INT,comm);
        gpairs.resize(po[nrank]);
    }

    sets G;
    for(int l=0; l<ntot; ++l)
    G.make();
    for(size_t m=0; m+1<gpairs.size(); m+=2)
    G.join(gpairs[m],gpairs[m+1]);

    std::vector<char> rfix(ntot,0);
    for(int l=0; l<ntot; ++l)
    if(gfix[l])
    rfix[G.find(l)] = 1;

    std::vector<int> num(ntot,-1);
    int nopen=0;
    for(int l=0; l<ntot; ++l)
    if(G.find(l)==l && !rfix[l])
    num[l] = nopen++;

    if(nopen==0)
    return 0;

    // one cell of each
    std::vector<long long> key(nopen,-1), gkey(nopen,-1);
    std::vector<int> rown(nopen,-1);
    n=0;
    q=0;
    for(int i=0; i<nx; ++i)
    for(int j=0; j<ny; ++j)
    for(int k=0; k<nz; ++k, ++q)
    {
        if(p->flag4[(i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin]<=0)
        continue;

        const int r = n++;
        if(lab[q]<0)
        continue;

        const int o = num[G.find(off[rank]+id[lab[q]])];
        if(o<0)
        continue;

        const long long w = pin_key(M.p[r],k+p->origin_k,i+p->origin_i,j+p->origin_j);
        if(w>key[o])
        {
            key[o] = w;
            rown[o] = r;
        }
    }

    if(nrank>1)
    MPI_Allreduce(key.data(),gkey.data(),nopen,MPI_LONG_LONG,MPI_MAX,comm);
    else
    gkey = key;

    for(int o=0; o<nopen; ++o)
    if(rown[o]>=0 && key[o]==gkey[o])
    {
        const int r = rown[o];
        a->M.p[r] += std::max({fabs(M.n[r]),fabs(M.s[r]),fabs(M.w[r]),fabs(M.e[r]),fabs(M.t[r]),fabs(M.b[r])});
    }

    return nopen;
}
