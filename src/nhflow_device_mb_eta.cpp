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

#include"nhflow_device_mb.h"
#include"nhflow_amr_fill.h"
#include"nhflow_device.h"
#include"nhflow_amr.h"
#include"lexer.h"
#include"reefmg_device.h"
#include"matrix2D.h"
#include"slice.h"
#include"nhflow_device_kernels.h"
#include"nhflow_momentum_SI.h"
#include"si_eta2D.h"
#include"fdm_nhf.h"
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
// the layout of the hierarchy before the memory of the grids is given out (level 0 in B, stage 6e): the grids, their boxes,
// the coarsening; the bytes of level 0 (0: no level-0 grid)
long nhflow_device_mb::klayout(lexer *p)
{
    kg.clear();
    krat.clear();
    for(size_t n=0; n<lx.size(); ++n)
    if(glev[n]==0)
    {
        kgrid k;
        k.n = int(n);
        k.nx = lx[n]->knox;
        k.ny = lx[n]->knoy;
        kg.push_back(k);
    }

    if(kg.empty())
    return 0;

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
        krat.push_back(std::make_pair(rx,ry));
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

    const rmg_layout L(kNX,kNY,1,true,true,false,false,true);
    return L.bytes;
}

bool nhflow_device_mb::kbuild(lexer *p, void *ext0, std::string &err)
{
    if(kg.empty() && klayout(p)==0)
    {
    err = "no level-0 grid";
    return false;
    }

    std::vector<rmg_level_desc> desc;
    rmg_level_desc d0 = {kNX,kNY,1,1,1,1};
    d0.ring = 1;
    desc.push_back(d0);
    for(auto &r : krat)
    {
        const rmg_level_desc &f = desc.back();
        rmg_level_desc c = {f.nx/r.first,f.ny/r.second,1,r.first,r.second,0};
        desc.push_back(c);
    }

    kmg = reefmg_device_create(p->N60==1 ? 1 : 2,err);
    if(kmg==nullptr)
    return false;

    // level 0 in B (the rows of nhk_krows), or in memory of its own (the solve on the host's rows only)
    kinb = false;
    if(ext0!=nullptr)
    {
        std::string e;
        kmg->use_buffer(be->bytes_buffer(),long((char*)ext0-(char*)ar->B));
        kinb = kmg->build(desc,0,0,true,ext0,e);
        kshare = kinb && kmg->one_buffer() && nhflow_device::one_queue() && be->share_queue();
        if(!kinb)
        kbmsg = e;
    }

    if(!kinb && !kmg->build(desc,0,0,true,nullptr,err))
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
    ksk = L.sk;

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
    std::vector<int> kof(lx.size(),-1);
    for(size_t m=0; m<kg.size(); ++m)
    kof[kg[m].n] = int(m);

    std::vector<int> didx(amr->P.size()+1,-1);
    for(size_t n=0; n<lx.size(); ++n)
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

// the batch of krylov_gpu for a kind of solve (khist): a first (0) or a later correction (1) ..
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

    // the lists of the solve on the GPU alone from the own cells of this one (the next solves: gsolve)
    if(gstate==0 && rebuild)
    {
    if(kinb)
    glists(G);
    else
    {
    gstate = -1;
    gmsg = "level 0 of the hierarchy not in the memory of the grids ("+kbmsg+")";
    }
    }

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

// ---------------------------------------------------------------------------------------------------------------------
// the eta system of all level-0 grids on the GPU alone (stage 6e of the NHFLOW device, as the semi-implicit SFLOW on the
// device): reefamr::rsi_solve without the host's rows, residuals and corrections
// ---------------------------------------------------------------------------------------------------------------------

// the lists of nhk_krows, nhk_kupd and nhk_kbcl from the own cells of the first solve (the host's), the face factors of
// si_eta2D::assemble, the faces towards cells outside the domain (flagslice4 < 0)
void nhflow_device_mb::glists(std::vector<reefamr::rsi_kgrid> &G)
{
    gstate = -1;

    for(nhflow_momentum_SI *m : sm)
    if(m!=nullptr && m->psi!=nullptr && m->psi->stor!=nullptr)
    {
    gmsg = "the storage coefficient of VRANS";
    return;
    }

    std::vector<int> kof(dev.size(),-1);
    for(size_t m=0; m<kg.size(); ++m)
    kof[kg[m].n] = int(m);

    int *I = ar->I;
    float *F = (float*)ar->F;
    gown.assign(dev.size(),{});
    gbc.clear();
    gn = 0;
    gnb = 0;

    for(size_t m=0; m<G.size(); ++m)
    {
        int n = -1;
        for(size_t d=0; d<gid.size(); ++d)
        if(gid[d]==G[m].g && kof[d]>=0)
        n = int(d);

        if(n<0)
        {
        gmsg = "a grid of the solve without its place in the hierarchy";
        return;
        }

        const kgrid &k = kg[kof[n]];
        lexer *p = lx[n];
        const std::vector<int> &w = *G[m].own;
        auto lij = [&](int i, int j){ return (i-p->imin)*p->jmax + (j-p->jmin); };

        for(size_t q=0; q<w.size(); q+=3)
        {
            if(gn>=gcap)
            {
            gmsg = "more own cells than the room of the lists";
            return;
            }

            const int i = w[q], j = w[q+1];
            const int c = lij(i,j);
            int mask = 0;
            if(p->flagslice4[lij(i+1,j)]<0) mask |= 1;
            if(p->flagslice4[lij(i-1,j)]<0) mask |= 2;
            if(p->flagslice4[lij(i,j+1)]<0) mask |= 4;
            if(p->flagslice4[lij(i,j-1)]<0) mask |= 8;

            I[gI+4*gn]   = n;
            I[gI+4*gn+1] = c;
            I[gI+4*gn+2] = int(kq(k.x0+i,ky0+j));
            I[gI+4*gn+3] = mask;

            double fn, fs, fw=0.0, fe=0.0;
            fn = fs = 1.0/p->DXN[i+p->marge];
            if(p->j_dir==1)
            fw = fe = 1.0/p->DYN[j+p->marge];

            if(p->geo_curv==1)
            {
            const double A = p->AREA2D[c];
            fn = p->LEN1[c]/A;
            fs = p->LEN1[lij(i-1,j)]/A;
            fw = p->LEN2[c]/A;
            fe = p->LEN2[lij(i,j-1)]/A;
            }

            F[gF+4*gn]   = float(fn);
            F[gF+4*gn+1] = float(fs);
            F[gF+4*gn+2] = float(fw);
            F[gF+4*gn+3] = float(fe);
            F[gW+gn] = 1.0f;

            gown[n].push_back(i);
            gown[n].push_back(j);
            gown[n].push_back(int(gn));
            ++gn;
        }
    }

    // the neighbours of every entry (the dry islands on the device): the own cells of the same grid, else -1
    for(size_t n=0; n<dev.size(); ++n)
    {
        const std::vector<int> &w = gown[n];
        if(w.empty())
        continue;
        const int nx = lx[n]->knox, ny = lx[n]->knoy;
        std::vector<int> map(size_t(nx)*ny,-1);
        for(size_t k=0; k<w.size(); k+=3)
        if(w[k]>=0 && w[k]<nx && w[k+1]>=0 && w[k+1]<ny)
        map[size_t(w[k])*ny + w[k+1]] = w[k+2];
        auto at = [&](int i, int j){ return (i>=0 && i<nx && j>=0 && j<ny) ? map[size_t(i)*ny + j] : -1; };
        for(size_t k=0; k<w.size(); k+=3)
        {
            int *nb = I + gN + 4L*w[k+2];
            nb[0] = at(w[k]+1,w[k+1]);
            nb[1] = at(w[k]-1,w[k+1]);
            nb[2] = at(w[k],w[k+1]+1);
            nb[3] = at(w[k],w[k+1]-1);
        }
    }

    // the table of the grids
    for(size_t n=0; n<dev.size(); ++n)
    {
        nhflow_device *x = dev[n];
        int *t = I + gT + 8*n;
        t[0] = int(x->offF[NA_SETI]);
        t[1] = int(x->offF[NA_SAX]);
        t[2] = int(x->offF[NA_SAY]);
        t[3] = int(x->offF[NA_SBD]);
        t[4] = int(x->offF[NA_SRW]);
        t[5] = int(x->offF[NA_DEP]);
        t[6] = lx[n]->jmax;
        t[7] = 0;
    }

    // the ghost cells of the faces of the open water level of the grids (nhflow_amr::rsi_bound)
    for(size_t n=0; n<dev.size(); ++n)
    if(kof[n]>=0 && sm[n]!=nullptr)
    for(const auto &f : sm[n]->bcf)
    if(f.type==nhflow_momentum_SI::bc_level)
    {
        if(gnb>=gbcap)
        {
        gmsg = "more ghost cells of the open water level than the room of the lists";
        return;
        }

        lexer *p = lx[n];
        I[gBI+2*gnb]   = int(dev[n]->offF[NA_SETI]) + (f.gi-p->imin)*p->jmax + (f.gj-p->jmin);
        I[gBI+2*gnb+1] = int(gBV+gnb);
        gbc.push_back(gbcell{int(n),f.gi,f.gj});
        ++gnb;
    }

    // every own row of level 0 active (krows writes their coefficients; ksolve the same rows)
    gstate = 1;
}

// the new wet pattern of the own cells after a pass (si_eta2D::wd_update with the dry islands, as reefamr::rsi_solve) from the
// device's arrays; the changes per grid in chg
void nhflow_device_mb::gwet(lexer *p, int pass, std::vector<int> &chg)
{
    // pass: the arrays of the solve already on the host (0: get them)
    float *F = (float*)ar->F;
    chg.assign(dev.size(),0);

    for(size_t n=0; n<dev.size(); ++n)
    {
        if(gown[n].empty())
        continue;

        nhflow_device *x = dev[n];
        nhflow_momentum_SI *m = sm[n];
        si_eta2D *e = m->psi;
        lexer *q = lx[n];
        const long ns = x->NS;
        const std::vector<int> &w = gown[n];

        // the coefficients and the right-hand side of this solve (the water of the dry islands: si_eta2D::wd_rows)
        if(pass==0)
        {
        x->get<float>(NA_SAX,m->ax.V,ns);
        x->get<float>(NA_SAY,m->ay.V,ns);
        x->get<float>(NA_SBD,m->bdiag.V,ns);
        x->get_rhsw(m->rhsW.V,fd[n]->depth.V);
        e->wd_rows(q,m->rhsW,fd[n]->depth,m->bdiag);
        }

        x->get<float>(NA_SETI,m->etaI.V,ns);
        e->wd_update(q,m->ax,m->ay,m->bdiag,m->etaI,fd[n]->depth,true);

        // the changes against the pattern of the pass before (the device's, nhk_kwd kept it)
        int ch = 0;
        for(size_t k=0; k<w.size(); k+=3)
        {
            const double pw = e->wd_pattern(w[k],w[k+1]);
            if((F[gW0+w[k+2]]>0.5f) != (pw>0.5))
            ++ch;
            F[gW+w[k+2]] = float(pw);
        }
        chg[n] = ch;
    }
}

// the lists before the first solve, so that it runs on the GPU as all others (a restart goes on as the uninterrupted run):
// the own cells of the level-0 grids in the order of reefamr::rsi_solve, their places in level 0 active
void nhflow_device_mb::gfirst()
{
    std::vector<std::vector<int>> own(dev.size());
    std::vector<reefamr::rsi_kgrid> G;
    unsigned char *A = (unsigned char*)kmg->arr(0,RMG_ACT);

    for(const kgrid &k : kg)
    {
        lexer *q = lx[k.n];
        int n = 0;

        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        {
            if(q->flagslice4[(i-q->imin)*q->jmax + (j-q->jmin)]<=0)
            continue;

            if(amr->rsi_own(gid[k.n],i,j))
            {
            own[k.n].push_back(i);
            own[k.n].push_back(j);
            own[k.n].push_back(n);
            A[kq(k.x0+i,ky0+j)] = 1;
            }

            ++n;
        }

        G.push_back(reefamr::rsi_kgrid{gid[k.n],q,nullptr,&own[k.n],nullptr,nullptr});
    }

    glists(G);
}

// the wet pattern from which the next solve starts, into the CPU objects for a checkpoint, and back after a restart
// (true: a pattern was there)
bool nhflow_device_mb::gwpat(bool back)
{
    if(gstate!=1 || (!back && !haspat))
    return false;

    bool any = false;

    float *w = (float*)ar->F + gW;
    const int *e = ar->I + gI;

    for(long k=0; k<gn; ++k)
    {
    double &v = sm[e[4*k]]->psi->wd_state()[e[4*k+1]];
    if(back)
    w[k] = float(v);
    else
    v = double(w[k]);
    any = any || w[k]>0.0f;
    }

    return any;
}

// the solve
bool nhflow_device_mb::gsolve(lexer *p)
{
    static const double ktol = [](){ const char *e = getenv("REEF3D_SI_KTOL"); return (e && atof(e)>0.0) ? atof(e) : 1.0e-6; }();

    const double t0 = kclock();
    const int itmax = p->A537==1 ? 20 : 1;
    std::string err;
    float *Fa = (float*)ar->F;
    nhflow_device *x0 = dev[0];
    const long b0 = (char*)kmg->arr(0,RMG_P) - (char*)ar->B;
    const long bU = (char*)kmg->arr(0,RMG_U) - (char*)ar->B;
    const long bF = (char*)kmg->arr(0,RMG_F) - (char*)ar->B;
    const long bT = (char*)kmg->arr(0,RMG_KT) - (char*)ar->B;


    // the first pass from the final pattern of the solve before (si_eta2D::wd_warm), else all wet
    // (the first solve after a restart: the pattern of the checkpoint)
    bool back = !haspat && p->A537==1;
    for(size_t n=0; n<dev.size(); ++n)
    if(!gown[n].empty())
    {
    back = back && sm[n]->psi->wd_back;
    sm[n]->psi->wd_back = false;
    }

    if(back)
    back = gwpat(true);

    bool gwarm = haspat || back;
    for(size_t n=0; n<dev.size(); ++n)
    if(!gown[n].empty() && !sm[n]->psi->wd_warm)
    gwarm = false;

    // go 1: queued behind the solve, it runs only if the solve has stopped (nhf_kgo)
    auto gate = [&](nhf_host_par &K, int go)
    {
        K.ti[1] = go;
        K.a[19] = go==1 ? int((const char*)kmg->krylov_done() - (const char*)ar->B) : 0;
        K.a[20] = go==1 ? int((const char*)kmg->krylov_norm() - (const char*)ar->B) : 0;
    };

    auto launch = [&](int kernel, long items, int pass, int go=0)
    {
        nhf_host_par K = *x0->H0;
        K.n = int(items);
        int *a = K.a;
        a[0] = int(kernel==NHK_kbcl ? gBI : gI);
        a[1] = int(gF);
        a[2] = int(gW);
        a[3] = int(gT);
        if(kernel==NHK_krows)
        {
        for(int c=0; c<5; ++c)
        a[4+c] = int((char*)kmg->arr(0,RMG_P+c) - (char*)ar->B);
        a[9] = int(bF);
        a[10] = int(bT);
        }
        else
        if(kernel==NHK_kbz)
        {
        a[5] = int((char*)kmg->arr(0,RMG_ACT) - (char*)ar->B);
        a[10] = int(bT);
        }
        else
        a[4] = int(bU);
        gate(K,kernel==NHK_kupd ? go : 0);
        K.ti[0] = (pass==0 && !gwarm) ? 1 : 0;
        x0->run(kernel,K);
    };
    (void)b0;

    // eta += the correction, the cells around the grids, the ghost cells of the open water level
    auto update = [&](int pass, int go)
    {
        launch(NHK_kupd,gn,pass,go);
        fill({S_ETI});
        if(gnb>0)
        launch(NHK_kbcl,gnb,pass);
    };

    // the new wet pattern on the device (nhk_kwd), the dry islands reached from their exits (nhk_kseed, nhk_kreach), the counts
    auto pattern = [&](int go)
    {
        const int nps = int((gn+255)/256);
        nhf_host_par K = *x0->H0;
        K.n = int(gn);
        int *a = K.a;
        a[0] = int(gI); a[2] = int(gW); a[3] = int(gT); a[11] = int(gW0); a[12] = int(gN); a[13] = int(gR);
        a[14] = int(gP); a[15] = 256; a[16] = int(gn); a[17] = int(gS); a[18] = nps;
        gate(K,go);
        x0->run(NHK_kwd,K);
        x0->run(NHK_kseed,K);
        for(int sw=0; sw<8; ++sw)
        x0->run(NHK_kreach,K);
        K.n = nps;
        x0->run(NHK_kcnt,K);
        K.n = 1;
        x0->run(NHK_ksum,K);
    };

    int done = 0, iters = 0;
    std::vector<int> chg;
    bool whost = false;                     // the host has the arrays of this solve (gwet)

    for(int pass=0; pass<itmax; ++pass)
    {
        // the rows and the residual (the cells around the grids hold the level of the cells they stand for)
        double ta = kclock();
        if(pass==0)
        fill({S_ETI});
        launch(NHK_kbz,ksk,pass);
        launch(NHK_krows,gn,pass);

        // one queue: the solve follows the rows without a wait (with one pass per solve the last use of the levels below may
        // still run: wait)
        if(kshare && itmax>1)
        be->flush();
        else
        be->sync(err);
        double tb = kclock();
        gtp[0] += tb-ta;

        if(pass==0)
        for(long b=0; b<gnb; ++b)
        Fa[gBV+b] = float(sm[gbc[b].n]->etaB(gbc[b].i,gbc[b].j));
        ta = tb;
        tb = kclock();
        gtp[1] += tb-ta;

        // the correction from 0 to the reduction of the host's first correction, max(ktol, N 44 |b| / |r|): one correction, the
        // device keeps eta in single precision
        kmg->coarsen(klev);
        const int kb = pass>0 ? 3 : ((dev[0]->sipass>0 && sm[0]->eta_warm) ? 2 : 0);
        kmg->set_batch(kbatch_of(kb));
        double rel = 1.0;
        kmg->set_floor(float(p->N44),RMG_KT);
        // the second pass of the step and the later passes of the wetting and drying start closer to their solution: they stop
        // at the residual of the first solve of the step
        const bool ewarm = sm[0]->eta_warm;
        const bool first = pass==0 && (dev[0]->sipass==0 || !ewarm);
        kmg->set_target(first || !ewarm ? 0.0f : float(ktol*gr0));
        // one queue: the update and the wet pattern on their way behind the iterations, one wait for all
        const bool behind = kshare && itmax>1;
        if(behind)
        kmg->set_after([&](){ update(pass,1); pattern(1); be->flush(); });
        const int it = kmg->krylov_gpu(klev,kpre,kpost,0,16,1,ktol,std::max(std::min(p->N46,1000),1),rel);
        kmg->set_after(nullptr);
        const bool sent = behind && *kmg->krylov_done()!=0.0f;
        kmg->set_floor(0.0f);
        kmg->set_target(0.0f);
        khist[kb][khn[kb]%8] = std::max(it,1);
        ++khn[kb];
        const bool good = kmg->sync(err) && rel==rel && !std::isinf(rel);
        ta = tb;
        tb = kclock();
        gtp[2] += tb-ta;

        if(!good)
        {
        ++gfail;
        gmsg = "the Krylov solve failed ("+(err.empty() ? std::string("not finite") : err)+")";
        return false;
        }

        iters += it;
        {
        const double r0 = kmg->krylov_start();
        if(first)
        gr0 = r0;
        kworst = std::max(kworst,((gr0>0.0 && r0<gr0) ? rel*r0/gr0 : rel)/ktol);
        }

        if(!sent)
        update(pass,0);
        ++done;

        ta = tb;
        tb = kclock();
        gtp[3] += tb-ta;

        if(itmax==1)
        break;

        // the counts of the new wet pattern; the host waits for them and settles the dry islands itself where a dry row was not
        // reached
        if(!sent)
        pattern(0);
        be->sync(err);

        int change = int(Fa[gS]+0.5f);
        static const bool wdhost = getenv("REEF3D_NHFLOW_DEVICE_WDHOST")!=nullptr;   // the pattern of every pass by the host (a check)
        if(Fa[gS+1]>0.5f || wdhost)
        {
            if(!whost)
            for(size_t n=0; n<dev.size(); ++n)
            if(!gown[n].empty())
            sm[n]->psi->wd_start(lx[n]);
            gwet(p,whost ? 1 : 0,chg);
            whost = true;
            ++gwdhost;
            change = 0;
            for(int c : chg)
            change += c;
        }
        gtp[4] += kclock()-tb;

        if(change==0)
        break;
    }

    int dry = 0;
    if(itmax>1)
    for(long k=0; k<gn; ++k)
    if(Fa[gW+k]<0.5f)
    ++dry;

    const double t = kclock()-t0;
    for(size_t n=0; n<dev.size(); ++n)
    if(!gown[n].empty())
    {
        nhflow_momentum_SI *m = sm[n];
        m->psi_iter = iters;
        m->psi_time = t;
        m->wd_iter = done;
        m->wd_cells = dry;
    }

    ++gsolves;
    haspat = true;
    gits += iters;
    gpasses += done;
    gt += t;
    return true;
}
