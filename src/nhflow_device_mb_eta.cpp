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

#include"nhflow_device_mb.h"
#include"nhflow_amr_fill.h"
#include"nhflow_device.h"
#include"nhflow_amr.h"
#include"lexer.h"
#include"reefmg_device.h"
#include"matrix2D.h"
#include"slice.h"
#include<chrono>
#include<algorithm>
#include<cmath>
#include<cstdlib>
#include<cstdio>
#include<string>

// the eta system of the semi-implicit step of all level-0 grids on one REEFMG device (stage 6d of the NHFLOW device):
// reefamr::rsi_solve hands the residual of the system (in double, from the host) to ksolve, which solves A d = r in
// single precision on the device (BiCGStab with the scalars on the device, krylov_gpu, preconditioned by one V-cycle
// of all grids) and gives d back; the host adds it and checks the residual in double (reefamr::rsi_ksolve)

namespace
{
    inline int kup(int a, int u) { return (a+u-1)/u*u; }
    inline double kclock() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
}

// the hierarchy: level 0 holds every level-0 grid (the native grid, the blocks) in a box of its own along x, the
// grids in one row from y0 = 1 on.  The levels coarsen all grids alike, by the rule of nhf_rmg_levels for the largest
// extent of the grids (a smaller grid ends with fewer cells); a grid starts at a multiple of the coarsening along x,
// Rx, and the next one a gap of at least 2 cells and Rx after the end of the previous one rounded up to Rx: on every
// level a coarse cell holds cells of one grid only and has no coarse neighbour of another grid.  Only the own rows of
// a grid are active (rsi_own; the cells of a block that overlap another grid and the ring are not): its coefficients
// towards the other cells stay in its rows, the V-cycle reads 0 there, and the operator of the Krylov solve reads the
// cell of the other grid that such a cell stands for (the fills of the blocks, nhk_mbfill, kind 0)
bool nhflow_device_mb::kbuild(lexer *p, std::string &err)
{
    kg.clear();
    for(size_t n=0; n<dev.size(); ++n)
    if(glev[n]==0)
    {
        kgrid k;
        k.n = int(n);
        k.nx = lx[n]->knox;
        k.ny = lx[n]->knoy;
        kg.push_back(k);
    }

    if(kg.empty())
    {
    err = "no level-0 grid";
    return false;
    }

    // the coarsening, as nhf_rmg_levels with the extents of all grids and their mean aspect ratio of the cells
    double lr = 0.0, wr = 0.0;
    for(const kgrid &k : kg)
    {
        lexer *q = lx[k.n];
        double hx=0.0, hy=0.0;
        for(int ii=0; ii<q->knox; ++ii) hx += q->DXN[q->marge+ii];
        for(int jj=0; jj<q->knoy; ++jj) hy += q->DYN[q->marge+jj];
        hx /= std::max(q->knox,1);
        hy /= std::max(q->knoy,1);
        if(hx>0.0 && hy>0.0)
        {
        const double w = double(q->knox)*double(q->knoy);
        lr += w*std::log(hx/hy);
        wr += w;
        }
    }
    double Hx = (wr>0.0) ? std::exp(lr/wr) : 1.0, Hy = 1.0;

    std::vector<int> ax, ay;
    for(const kgrid &k : kg)
    {
    ax.push_back(k.nx);
    ay.push_back(k.ny);
    }

    std::vector<std::pair<int,int>> rat;
    int Rx = 1, Ry = 1;

    while(true)
    {
        bool cx = false, cy = false;
        for(size_t m=0; m<kg.size(); ++m)
        {
        cx = cx || ax[m]>=8 || (ax[m]>=2 && ay[m]>=8);
        cy = cy || ay[m]>=8 || (ay[m]>=2 && ax[m]>=8);
        }

        int rx = cx ? 2 : 1, ry = cy ? 2 : 1;
        if(cx && cy)
        {
        const double r = Hx/Hy;
        if(r> 1.41421356) rx=1;
        if(r< 0.70710678) ry=1;
        }

        if(rx==1 && ry==1)
        break;

        for(size_t m=0; m<kg.size(); ++m)
        {
        if(rx==2) ax[m] = (ax[m]+1)/2;
        if(ry==2) ay[m] = (ay[m]+1)/2;
        }
        if(rx==2) Hx *= 2.0;
        if(ry==2) Hy *= 2.0;
        Rx *= rx;
        Ry *= ry;
        rat.push_back(std::make_pair(rx,ry));
    }

    // the boxes
    int x = kup(1,Rx);
    int ny = 0;
    for(kgrid &k : kg)
    {
        k.x0 = x;
        x = kup(x+k.nx,Rx) + kup(2,Rx);
        ny = std::max(ny,k.ny);
    }
    ky0 = 1;
    kNX = x - kup(2,Rx) + kup(1,Rx);
    kNY = kup(ky0+ny+1,Ry);

    std::vector<rmg_level_desc> desc;
    rmg_level_desc d0 = {kNX,kNY,1,1,1,1};
    d0.ring = 1;
    desc.push_back(d0);
    for(auto &r : rat)
    {
        const rmg_level_desc &f = desc.back();
        rmg_level_desc c = {f.nx/r.first,f.ny/r.second,1,r.first,r.second,0};
        desc.push_back(c);
    }

    kmg = reefmg_device_create(p->N60==1 ? 1 : 2,err);
    if(kmg==nullptr)
    return false;

    if(!kmg->build(desc,0,0,true,nullptr,err))
    {
    delete kmg;
    kmg = nullptr;
    return false;
    }

    // the tail of the V-cycle from the first level of at most 2048 columns of one colour (the Tagus: level 3 of 7;
    // with 1/1 sweeps 0.0310 s per step against 0.0325 for 2/2 and the tail from 150, validation 32)
    if(getenv("REEFMG_DEVICE_TAIL")==nullptr)
    kmg->set_tail_columns(2048);

    if(const char *e = getenv("REEF3D_NHFLOW_DEVICE_KSWEEPS"))
    {
    int a=1, b=1;
    if(sscanf(e,"%d,%d",&a,&b)==2 && a>=0 && b>=0 && a+b>0)
    {
    kpre = a;
    kpost = b;
    }
    }

    klev = int(desc.size());
    const rmg_layout L(kNX,kNY,1,true,true,false,false,true);
    ksi = L.si;
    khh = L.hh;

    // the cell widths: 1 on level 0 (the rows hold the geometry; on a grid of equal cells the coarse rows do not depend
    // on the widths), the coarsening above
    {
        int fx = 1, fy = 1;
        for(int l=0; l<klev; ++l)
        {
            if(l>0)
            {
            fx *= desc[l].rx;
            fy *= desc[l].ry;
            }
            float *hx = (float*)kmg->arr(l,RMG_HX), *hy = (float*)kmg->arr(l,RMG_HY);
            for(int ii=0; ii<desc[l].nx+2; ++ii) hx[ii] = float(fx);
            for(int jj=0; jj<desc[l].ny+2; ++jj) hy[jj] = float(fy);
        }
    }

    // level 0: every place inactive with the identity row, no ring source
    {
        float *G[7];
        for(int a=0; a<7; ++a)
        G[a] = (float*)kmg->arr(0,RMG_P+a);
        unsigned char *A = (unsigned char*)kmg->arr(0,RMG_ACT);
        float *F = (float*)kmg->arr(0,RMG_F);
        float *U = (float*)kmg->arr(0,RMG_U);
        int *RS = (int*)kmg->arr(0,RMG_RS);

        for(long q=0; q<L.sk; ++q)
        {
            for(int a=0; a<7; ++a)
            G[a][q] = 0.0f;
            G[0][q] = 1.0f;
            A[q] = 0;
            F[q] = 0.0f;
            U[q] = 0.0f;
            RS[q] = -1;
        }
    }

    // the ring sources: the cells next to a grid filled from a cell of another level-0 grid
    std::vector<int> kof(dev.size(),-1);
    for(size_t m=0; m<kg.size(); ++m)
    kof[kg[m].n] = int(m);

    std::vector<int> didx(amr->P.size()+1,-1);
    for(size_t n=0; n<dev.size(); ++n)
    didx[gid[n]+1] = int(n);

    int *RS = (int*)kmg->arr(0,RMG_RS);
    kring = 0;

    for(const kgrid &k : kg)
    {
        const std::vector<reefamr_fill> &fl = (gid[k.n]<0) ? amr->nfill : amr->P[gid[k.n]]->fill;

        for(const reefamr_fill &f : fl)
        {
            if(f.kind!=0)
            continue;

            // the cells of the grid and the first ring around it (the cells of the grid that another grid owns, and
            // the ring; deeper rings have no own neighbour)
            if(f.di<-1 || f.di>k.nx || f.dj<-1 || f.dj>k.ny)
            continue;

            const int sn = (f.g+1>=0 && f.g+1<int(didx.size())) ? didx[f.g+1] : -1;
            if(sn<0 || kof[sn]<0)
            continue;

            const kgrid &s = kg[kof[sn]];
            if(f.si<0 || f.si>=s.nx || f.sj<0 || f.sj>=s.ny)
            continue;

            RS[kq(k.x0+f.di,ky0+f.dj)] = int(kq(s.x0+f.si,ky0+f.sj));
            ++kring;
        }
    }

    kmsg = "the eta system of the "+std::to_string(kg.size())+" level-0 grids on "+kmg->name()+" ("+std::to_string(kNX)+" x "
           +std::to_string(kNY)+" cells in "+std::to_string(klev)+" levels, "+std::to_string(kring)+" cells around the grids from other grids)";
    return true;
}

// the batch of krylov_gpu for a first (kind 0) or a later correction (kind 1)
int nhflow_device_mb::kbatch_of(int kind) const
{
    static const int pol = [](){ const char *e = getenv("REEF3D_NHFLOW_DEVICE_KBATCH");
                                 if(e==nullptr || std::string(e)=="min") return 0;
                                 if(std::string(e)=="last") return -1;
                                 return std::max(atoi(e),1); }();
    if(pol>0)
    return pol;
    if(khn[kind]==0)
    return kind==0 ? 4 : 1;
    if(pol<0)
    return khist[kind][(khn[kind]-1)%8];
    int b = 1<<30;
    for(int k=0; k<std::min(khn[kind],8); ++k)
    b = std::min(b,khist[kind][k]);
    return std::max(b,1);
}

// A d = r on the device: the rows of every grid into level 0 (rebuild: they changed), the residual of its own rows,
// krylov_gpu from 0 to the reduction tol, d of its own rows
int nhflow_device_mb::ksolve(std::vector<reefamr::rsi_kgrid> &G, bool rebuild, double tol, int maxit, double &rel)
{
    if(kmg==nullptr)
    return -1;

    const double t0 = kclock();
    std::string err;
    be->sync(err);

    std::vector<int> kof(dev.size(),-1);
    for(size_t m=0; m<kg.size(); ++m)
    kof[kg[m].n] = int(m);

    std::vector<int> gk(G.size(),-1);
    for(size_t m=0; m<G.size(); ++m)
    {
        for(size_t n=0; n<gid.size(); ++n)
        if(gid[n]==G[m].g && kof[n]>=0)
        gk[m] = kof[n];

        if(gk[m]<0)
        return -1;
    }

    float *Ff = (float*)kmg->arr(0,RMG_F);
    double tcz = 0.0;

    if(rebuild)
    {
        float *C[5];
        for(int a=0; a<5; ++a)
        C[a] = (float*)kmg->arr(0,RMG_P+a);
        unsigned char *A = (unsigned char*)kmg->arr(0,RMG_ACT);
        const int *RS = (const int*)kmg->arr(0,RMG_RS);
        long open = 0;

        for(size_t m=0; m<G.size(); ++m)
        {
            const kgrid &k = kg[gk[m]];
            const matrix2D &M = *G[m].M;
            const std::vector<int> &w = *G[m].own;

            for(size_t q=0; q<w.size(); q+=3)
            {
                const int ii=w[q], jj=w[q+1], n=w[q+2];
                const long r = kq(k.x0+ii,ky0+jj);
                C[0][r] = float(M.p[n]);
                C[1][r] = float(M.n[n]);
                C[2][r] = float(M.s[n]);
                C[3][r] = float(M.w[n]);
                C[4][r] = float(M.e[n]);
                A[r] = 1;
            }
        }

        // a coupling to a cell that is neither an own row nor stands for one of another grid (the host's operator
        // reads what the fills and the halo of the native grid leave there; the device 0)
        for(size_t m=0; m<G.size(); ++m)
        {
            const kgrid &k = kg[gk[m]];
            const matrix2D &M = *G[m].M;
            const std::vector<int> &w = *G[m].own;

            auto lone = [&](double c, int X, int Y) { const long r = kq(X,Y); return c!=0.0 && A[r]==0 && RS[r]<0; };

            for(size_t q=0; q<w.size(); q+=3)
            {
                const int X = k.x0+w[q], Y = ky0+w[q+1], n = w[q+2];
                if(lone(M.n[n],X+1,Y) || lone(M.s[n],X-1,Y) || lone(M.w[n],X,Y+1) || lone(M.e[n],X,Y-1))
                ++open;
            }
        }

        kopen = std::max(kopen,open);
        const double tc = kclock();
        kmg->coarsen(klev);
        tcz = kclock()-tc;
        ktp[1] += tcz;
    }

    double rn = 0.0;
    for(size_t m=0; m<G.size(); ++m)
    {
        const kgrid &k = kg[gk[m]];
        slice &R = *G[m].r;
        const std::vector<int> &w = *G[m].own;

        for(size_t q=0; q<w.size(); q+=3)
        {
            const double v = R(w[q],w[q+1]);
            Ff[kq(k.x0+w[q],ky0+w[q+1])] = float(v);
            rn = std::max(rn,std::fabs(v));
        }
    }

    if(rn==0.0)
    {
        for(size_t m=0; m<G.size(); ++m)
        {
            const std::vector<int> &w = *G[m].own;
            for(size_t q=0; q<w.size(); q+=3)
            (*G[m].d)(w[q],w[q+1]) = 0.0;
        }
        rel = 0.0;
        return 0;
    }

    // a first correction takes about 6 iterations, a later one about 1: one batch for each, so that neither makes the
    // other wait for the device after every iteration
    const int kb = rebuild ? 0 : 1;
    kmg->set_batch(kbatch_of(kb));
    rel = 1.0;
    const double t1 = kclock();
    ktp[0] += t1-t0-tcz;
    const int it = kmg->krylov_gpu(klev,kpre,kpost,0,16,1,tol,std::max(maxit,1),rel);
    khist[kb][khn[kb]%8] = std::max(it,1);
    ++khn[kb];
    const double t2 = kclock();
    ktp[2] += t2-t1;

    if(!kmg->sync(err) || !(rel==rel) || std::isinf(rel))
    {
    ++kfail;
    return -1;
    }

    const float *U = (const float*)kmg->arr(0,RMG_U);
    for(size_t m=0; m<G.size(); ++m)
    {
        const kgrid &k = kg[gk[m]];
        slice &D = *G[m].d;
        const std::vector<int> &w = *G[m].own;

        for(size_t q=0; q<w.size(); q+=3)
        {
            const float v = U[kq(k.x0+w[q],ky0+w[q+1])];
            if(!(v==v) || std::isinf(v))
            {
            ++kfail;
            return -1;
            }
            D(w[q],w[q+1]) = double(v);
        }
    }

    ktp[3] += kclock()-t2;
    ++ksolves;
    kits += it;
    if(!rebuild)
    {
    ++kn1;
    kits1 += it;
    }
    kworst = std::max(kworst,rel/std::max(tol,1.0e-30));
    kt += kclock()-t0;
    return it;
}
