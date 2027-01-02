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
#include"nhflow_device_kernels.h"
#include"nhflow_amr.h"
#include"ioflow_amr_block.h"
#include"nhflow_momentum_SI.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"reefmg_device.h"
#include"matrix2D.h"
#include"vec2D.h"
#include"slice.h"
#include"nhflow_tracer_SI.h"
#include"si_eta2D.h"
#include<chrono>
#include<algorithm>
#include<sstream>
#include<iomanip>
#include<iostream>
#include<cmath>
#include<cstdlib>
#include<unistd.h>
#include<cstring>

namespace
{
    double mb_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }
}

std::string nhflow_device_mb::unsupported(lexer *p, nhflow_amr *amr)
{
    std::vector<std::string> w;
    auto no = [&](bool c, const char *what){ if(c) w.push_back(what); };

    no(amr==nullptr,"the multi-block grid without its REEFAMR object");
    no(p->A534!=1,"the explicit step on blocks or patches (the device has the semi-implicit step A 510 12/13 there)");
    no(p->mpi_size>1,"several ranks on blocks or patches");

    // the refined patches: static boxes (G 10) or the adaptive refinement (G 2 > 0) as nhflow_amr::si_step runs them on
    // one rank
    if(amr!=nullptr && p->G1>0)
    {
    no(amr->vr==2,"the vertical refinement of the patches");
    no(amr->shore,"patches over dry and shallow cells (G 30 1)");
    no(amr->hb || !amr->zones.empty(),"the refinement zones of bodies");
    no(p->A600>0,"tracers (A 600) with refined patches");
    no(p->A505==1 && (p->B98==2 || p->B99==1 || p->B99==2),"the relaxation zones in the step (A 505 1) with refined patches");
    no(amr->sy==0,"refined patches on a grid with one cell in y");
    }
    no(p->G7==1,"subcycling (G 7 1)");
    no(p->A560>0,"a turbulence model");
    no(p->X10>0,"bodies (X 10)");
    no(p->S10>0,"sediment (S 10)");
    no(p->A550>0,"wave breaking (A 550)");

    // the open faces of the blocks: the in- and outflow (G 54) and the edges (B 522 methods 3-6) from the host
    bool waves = false;
    std::string zones;
    if(amr!=nullptr)
    for(int id : amr->lev[0])
    if(ioflow_amr_block *io = amr->NP(id)->pio)
    {
        const std::string z1 = io->nhflow_device_zones(amr->NP(id)->pp,nullptr);
        if(zones.empty())
        zones = z1;
        waves = waves || (io->pwave!=nullptr && !io->has_zones());
        for(const bc_zone &z : io->ezone)
        waves = waves || !z.sources.empty();
    }
    if(!zones.empty())
    w.push_back(zones);
    no(waves,"waves at the open faces of blocks (B 524, B 90)");


    std::string s;
    for(size_t n=0; n<w.size(); ++n)
    s += (n>0 ? ", " : "") + w[n];
    return s;
}

// the counters of the devices before a regrid (the summary at the end of the run, the iterations queued ahead)
void nhflow_device_mb::counters(const nhflow_device_mb &o, long launches)
{
    rec.batches = o.rec.batches;
    ssolves = o.ssolves;
    ssolve_t = o.ssolve_t;
    nvc = o.nvc;
    nvcrows = o.nvcrows;
    tvc = o.tvc;
    nhbc = o.nhbc;
    thbc = o.thbc;
    std::memcpy(khist,o.khist,sizeof(khist));
    std::memcpy(khn,o.khn,sizeof(khn));
    ksolves = o.ksolves;
    kits = o.kits;
    kfail = o.kfail;
    kt = o.kt;
    kworst = o.kworst;
    std::memcpy(ktp,o.ktp,sizeof(ktp));
    kits1 = o.kits1;
    kn1 = o.kn1;
    gwdhost = o.gwdhost;
    gsolves = o.gsolves;
    gits = o.gits;
    gpasses = o.gpasses;
    gfail = o.gfail;
    gt = o.gt;
    std::memcpy(gtp,o.gtp,sizeof(gtp));
    esolves = o.esolves;
    eits = o.eits;
    epasses = o.epasses;
    efail = o.efail;
    et = o.et;
    eworst = o.eworst;

    nhflow_device *a = dev[0];
    const nhflow_device *b = o.dev[0];
    if(b!=nullptr)
    {
    a->nlaunch = b->nlaunch;
    a->nsync = b->nsync;
    a->twait = b->twait;
    a->ctime = b->ctime;
    a->cworst = b->cworst;
    a->csolves = b->csolves;
    a->cpasses = b->cpasses;
    a->siters_nh = b->siters_nh;
    a->creb = b->creb;
    a->cnconv = b->cnconv;
    a->ev.creb = b->ev.creb;
    std::memcpy(a->clast,b->clast,sizeof(a->clast));
    std::memcpy(a->ev.clast,b->ev.clast,sizeof(a->ev.clast));
    }

    // (the launches of the grids that are gone)
    nl0 = 0;
    nl0 = launches - nlaunch_all();
}

nhflow_device_mb* nhflow_device_mb::create(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow, nhflow_amr *amr, std::string &err,
                                           nhflow_device_mb *old)
{
    // the waves of the zones of the blocks (a restart has not built them yet)
    for(int id : amr->lev[0])
    if(ioflow_amr_block *io = amr->NP(id)->pio)
    io->zones_ready(amr->NP(id)->pp,pgc);

    err = unsupported(p,amr);
    if(!err.empty())
    return nullptr;

    nhflow_device_mb *m = new nhflow_device_mb;
    m->amr = amr;
    m->pgc = pgc;

    // the grids: the native grid, the blocks of lev[0]
    m->gid.push_back(-1);
    m->lx.push_back(p);
    m->fd.push_back(d);
    m->sm.push_back(amr->gsi(-1));

    m->glev.push_back(0);
    m->uid.push_back(0);

    for(int id : amr->lev[0])
    {
    nhflow_amr_patch *c = amr->NP(id);
    m->gid.push_back(id);
    m->lx.push_back(c->pp);
    m->fd.push_back(c->d);
    m->sm.push_back(amr->gsi(id));
    m->glev.push_back(0);
    m->uid.push_back(c->uid);
    }

    // the refined patches, coarse to fine (nhflow_amr::si_step runs them with si_lv: G 1 and patches)
    if(p->G1>0 && amr->maxlev>=1 && amr->patches_total>0)
    {
    m->maxlev = amr->maxlev;

    for(int l=1; l<=amr->maxlev; ++l)
    for(int id : amr->lev[l])
    {
    nhflow_amr_patch *c = amr->NP(id);
    m->gid.push_back(id);
    m->lx.push_back(c->pp);
    m->fd.push_back(c->d);
    m->sm.push_back(amr->gsi(id));
    m->glev.push_back(l);
    m->uid.push_back(c->uid);
    }
    }

    const int ng = int(m->gid.size());

    // the device of a grid (a block in its scope of the ghostcell object)
    auto make = [&](int n, std::string &e) -> nhflow_device*
    {
        const int g = m->gid[n];
        ioflow *pf = (g<0) ? pflow : amr->NP(g)->pflow;

        if(n<int(m->cbox.size()))
        for(int q=0; q<4; ++q)
        m->ar->cbox[q] = m->cbox[n][q];
        m->ar->cnlev = m->glev[n]>0 ? -1 : m->cnlev;
        m->ar->clv = m->maxlev>0;
        m->ar->ceta = m->lve;
        m->ar->key = m->uid[n];

        if(g<0)
        return new nhflow_device(m->lx[n],m->fd[n],pgc,pflow,e,nullptr,m->ar);

        nhflow_amr::pscope ps(pgc,m->fd[n],amr->d0);
        return new nhflow_device(m->lx[n],m->fd[n],pgc,pf,e,nullptr,m->ar);
    };

    // (after a regrid the backend with its kernels as it is; the devices before give their memory back with the new one)
    if(old!=nullptr)
    {
        m->be = old->be;
        m->be->pre = nullptr;
        old->rec.on = false;
        old->be = nullptr;

        // (the REEFMG devices, whose level 0 lies in the memory of the backend, before that goes)
        std::string e;
        m->be->sync(e);
        delete old->kmg;
        old->kmg = nullptr;
        for(nhflow_device *x : old->dev)
        {
        delete x->srmg;
        x->srmg = nullptr;
        }
    }
    else
    m->be = nhflow_device::make_backend(p,err);

    if(m->be==nullptr)
    {
    delete m;
    return nullptr;
    }

    if(old!=nullptr)
    {
    m->ar = old->ar;
    old->ar = nullptr;
    }
    else
    m->ar = new nhf_arena;
    m->ar->be = m->be;

    // the eta system of the refined grids alone on the device (ev_solve); the host's where it cannot be made
    if(m->lv_on())
    {
    const char *g = getenv("REEF3D_NHFLOW_DEVICE_GSOLVE");
    if((g!=nullptr && atoi(g)==0) || getenv("REEF3D_NHFLOW_DEVICE_HOSTSOLVE")!=nullptr)
    m->emsg = "switched off";
    else
    m->lve = m->be->scalar_kernels(m->emsg);
    }

    if(p->A520>0 || m->lve)
    if(!m->c_boxes(p,err))
    {
        if(p->A520>0)
        {
        delete m;
        return nullptr;
        }
        m->lve = false;
        m->emsg = err;
        m->cbox.clear();
        err.clear();
    }

    // after a regrid: the devices of the grids that stay, with their place in the memory, if the solvers are as before
    const bool adapt = p->G1>0 && amr->regrid_int>0;
    const long old_launches = old!=nullptr ? old->nlaunch_all() : 0;
    std::vector<int> from(ng,-1);
    bool keep = old!=nullptr && old->slots.size()==old->dev.size() && old->cnlev==m->cnlev && old->lve==m->lve && old->lv_on()==m->lv_on()
                && m->cbox.size()==(old->cbox.empty() ? 0 : size_t(ng));
    for(int n=0; n<ng && old!=nullptr; ++n)
    for(size_t k=0; k<old->uid.size(); ++k)
    if(old->uid[k]==m->uid[n] && (old->cbox.empty() || m->cbox.empty() || old->cbox[k]==m->cbox[n]))
    from[n] = int(k);

    // pass 1: the sizes of the grids
    std::vector<std::array<long,3>> size(ng);
    m->ar->sizing = true;
    m->ar->nF = m->ar->nB = m->ar->nI = 0;
    for(int n=0; n<ng; ++n)
    {
        if(keep && from[n]>=0)
        {
        const slot &o = old->slots[from[n]];
        for(int t=0; t<3; ++t)
        size[n][t] = o.e[t]-o.a[t];
        m->ar->nF += size[n][0];
        m->ar->nB += size[n][1];
        m->ar->nI += size[n][2];
        continue;
        }

        const long o[3] = {m->ar->nF,m->ar->nB,m->ar->nI};
        std::string e;
        nhflow_device *x = make(n,e);
        const bool sized = (e=="the sizes of the arena");
        delete x;

        if(!sized)
        {
        err = "grid "+std::to_string(n)+" ("+(n==0 ? std::string("the native grid") : (m->glev[n]==0 ? "block " : "patch of level "+std::to_string(m->glev[n])+", grid ")+std::to_string(n))+"): "+e;
        delete m;
        return nullptr;
        }

        // (with the room of the alignment)
        size[n] = {((m->ar->nF-o[0]+3)/4)*4,((m->ar->nB-o[1]+15)/16)*16,((m->ar->nI-o[2]+3)/4)*4};
        m->ar->nF = o[0] + size[n][0];
        m->ar->nB = o[1] + size[n][1];
        m->ar->nI = o[2] + size[n][2];
    }

    // the fills: the cells around the blocks, the ring of the native grid
    std::vector<int> didx(amr->P.size()+1,-1);
    for(int n=0; n<ng; ++n)
    didx[m->gid[n]+1] = n;

    std::vector<int> L;

    auto add = [&](int dn, const reefamr_fill &f)
    {
        lexer *dq = m->lx[dn];
        const int sn = (f.kind==0) ? didx[f.g+1] : -1;
        lexer *sq = sn>=0 ? m->lx[sn] : nullptr;

        auto lij = [](lexer *q, int i, int j){ return (i-q->imin)*q->jmax + (j-q->jmin); };
        auto cij = [](lexer *q, int i, int j){ return (i-q->imin)*q->jmax*q->kmax + (j-q->jmin)*q->kmax - q->kmin; };
        auto fij = [](lexer *q, int i, int j){ return (i-q->imin)*q->jmax*q->kmaxF + (j-q->jmin)*q->kmaxF - q->kmin; };

        L.push_back(sn);
        L.push_back(sq ? lij(sq,f.si,f.sj) : 0);
        L.push_back(sq ? cij(sq,f.si,f.sj) : 0);
        L.push_back(sq ? fij(sq,f.si,f.sj) : 0);
        L.push_back(dn);
        L.push_back(lij(dq,f.di,f.dj));
        L.push_back(cij(dq,f.di,f.dj));
        L.push_back(fij(dq,f.di,f.dj));
    };

    for(int n=1; n<ng; ++n)
    if(m->glev[n]==0)
    for(auto &f : amr->P[m->gid[n]]->fill)
    add(n,f);

    for(auto &f : amr->nfill)
    add(0,f);

    m->nfill = long(L.size()/8);

    // one pass: no fill reads a column that another fill writes (nhflow_amr::fill_run0 reads all, then writes)
    {
        std::vector<std::vector<char>> dst(ng);
        for(int n=0; n<ng; ++n)
        dst[n].assign(size_t(m->lx[n]->imax)*m->lx[n]->jmax,0);
        for(long e=0; e<m->nfill; ++e)
        dst[L[8*e+4]][L[8*e+5]] = 1;
        long bad = 0;
        for(long e=0; e<m->nfill; ++e)
        if(L[8*e]>=0 && dst[L[8*e]][L[8*e+1]])
        ++bad;
        if(bad>0)
        {
        err = std::to_string(bad)+" cells around the grids stand for cells around other grids";
        delete m;
        return nullptr;
        }
    }
    const long ntab = long(ng+1)*S_N;

    // the refined patches: the lists of the levels
    std::vector<int> LV, LO, LM, LR;
    std::vector<double> LW;
    if(m->maxlev>0)
    {
    std::string e;
    if(!m->lv_lists(didx,LV,LO,LM,LR,LW,e))
    {
    err = e;
    delete m;
    return nullptr;
    }
    }

    // the eta system of all level-0 grids on the GPU alone (single precision without patches, gsolve): level 0 of its
    // hierarchy in B (page aligned), the lists of nhk_krows in F and I (their upper bounds: every cell of the level-0 grids
    // own, every cell around them a ghost of the open water level)
    const long page = sysconf(_SC_PAGESIZE)>0 ? sysconf(_SC_PAGESIZE) : 16384;
    long kxF = 0, kxB = 0, kxI = 0;
    if(p->N60!=3 && p->A534==1 && !m->lv_on() && getenv("REEF3D_NHFLOW_DEVICE_HOSTSOLVE")==nullptr)
    {
        m->klay0 = m->klayout(p);
        if(m->klay0>0)
        {
            long no = 0, nb = 0;
            for(int n=0; n<ng; ++n)
            if(m->glev[n]==0)
            {
            no += long(m->lx[n]->knox)*m->lx[n]->knoy;
            nb += 2L*(m->lx[n]->knox + m->lx[n]->knoy) + 8;
            }
            m->gcap = no;
            m->gbcap = nb;
            kxB = m->klay0 + 2*page;
            kxF = 6*no + nb + 2*(no/256+2) + 32;
            kxI = 9*no + 8L*ng + 2*nb + 16;
        }
    }

    // the coupled system of eta and the pressure: the columns around the grids
    long kxC = 0;
    if(p->A520>0 || m->lve)
    {
        std::vector<std::vector<long>> src(ng);
        for(int n=0; n<ng; ++n)
        src[n].assign(size_t(m->lx[n]->imax)*m->lx[n]->jmax,-1);
        for(long e=0; e<m->nfill; ++e)
        if(L[8*e]>=0)
        src[L[8*e+4]][L[8*e+5]] = e;

        for(int n=0; n<ng; ++n)
        {
            lexer *q = m->lx[n];
            if(m->glev[n]==0)
            for(int i=0; i<q->knox; ++i)
            for(int j=0; j<q->knoy; ++j)
            {
                const long s = long(i-q->imin)*q->jmax + (j-q->jmin);
                if(q->flagslice4[s]<=0 || amr->rsi_own(m->gid[n],i,j))
                continue;
                const long e = src[n][s];
                cring c;
                c.sn = e>=0 ? L[8*e] : -1;
                c.sq = e>=0 ? L[8*e+1] : 0;
                c.sc = e>=0 ? L[8*e+2] : 0;
                c.dn = n;
                c.dq = s;
                c.dc = (i-q->imin)*long(q->jmax)*q->kmax + long(j-q->jmin)*q->kmax - q->kmin;
                m->cr.push_back(c);
            }
        }

        // (per level at most the columns next to the edges of the grids)
        long ne = 0;
        for(const auto &b : m->cbox)
        ne += 2L*(b[2]+b[3]);
        kxC = 4*ne*m->cnlev + (2L*nhflow_device::cm+8+m->cnlev)*ng + 16;

        // the lists of the patches
        std::string e;
        if(m->lv_on() && !m->cl_lists(didx,LR,LW,e))
        {
            if(p->A520>0)
            {
            err = e;
            delete m;
            return nullptr;
            }
            m->lve = false;
            m->emsg = e;
        }
        kxC += long(m->clI.size()) + 24L*ng + 16;
        kxF += long(m->clF.size()) + 16L*long(p->knoz)*m->clnf + 64;

        // once more for the eta system alone, the kinds of its columns
        if(m->lve)
        {
            kxC *= 2;
            kxF += long(m->clF.size()) + m->clnf + 64;
            for(int n=0; n<ng; ++n)
            m->ecap += long(m->cbox[n][2])*m->cbox[n][3];
            kxC += m->ecap + 16;
        }
    }

    // pass 2: the memory of all grids, behind it that of the lists; the devices.  With the adaptive refinement room for more
    // patches and longer lists, so that a regrid finds its place in the memory: the grids that stay keep theirs
    {
    const long lists[3] = {16+long(LW.size())+kxF, 64+kxB, long(L.size()) + ntab + long(LV.size()+LO.size()+LM.size()+LR.size()) + 16 + kxI + kxC};
    nhf_arena &A = *m->ar;
    m->slots.assign(ng,slot());

    if(keep)
    {
        const long g[3] = {A.gF,A.gB,A.gI}, c[3] = {A.cF,A.cB,A.cI};

        for(int t=0; t<3 && keep; ++t)
        {
            // the places taken, then the first gap for every new grid
            std::vector<std::array<long,2>> used;
            for(int n=0; n<ng; ++n)
            if(from[n]>=0)
            {
            m->slots[n].a[t] = old->slots[from[n]].a[t];
            m->slots[n].e[t] = old->slots[from[n]].e[t];
            used.push_back({m->slots[n].a[t],m->slots[n].e[t]});
            }
            std::sort(used.begin(),used.end());

            for(int n=0; n<ng && keep; ++n)
            if(from[n]<0)
            {
                long at = 0;
                size_t q = 0;
                while(q<used.size() && used[q][0]-at<size[n][t])
                at = used[q++][1];
                keep = at+size[n][t]<=g[t];
                m->slots[n].a[t] = at;
                m->slots[n].e[t] = at+size[n][t];
                used.insert(used.begin()+q,{at,at+size[n][t]});
            }

            keep = keep && lists[t]<=c[t]-g[t];
        }
    }

    std::string e;
    m->be->sync(e);

    if(!keep)
    {
        long o[3] = {0,0,0}, pa[3] = {0,0,0};
        for(int n=0; n<ng; ++n)
        for(int t=0; t<3; ++t)
        {
        m->slots[n].a[t] = o[t];
        m->slots[n].e[t] = o[t] += size[n][t];
        if(m->glev[n]>0)
        pa[t] += size[n][t];
        }

        // (the patches once more, at least a tenth of the level-0 grids; a byte part in pages for the solve of the host)
        for(int t=0; t<3 && adapt; ++t)
        o[t] += ((std::max(pa[t],(o[t]-pa[t])/10)+4095)/4096)*4096;

        A.gF = o[0];
        A.gB = o[1];
        A.gI = o[2];
        A.cF = A.gF + (adapt ? 2 : 1)*lists[0];
        A.cB = A.gB + lists[1];
        A.cI = A.gI + (adapt ? 2 : 1)*lists[2];

        if(!m->be->alloc(A.cF,A.cB,A.cI,A.F,A.B,A.I,e))
        {
        err = "the memory of the grids: "+e;
        delete m;
        return nullptr;
        }
    }

    else
    {
        // the memory of the new grids and of the lists as new
        const int nb = m->be->bits()/8;
        for(int n=0; n<ng; ++n)
        if(from[n]<0)
        {
        const slot &q = m->slots[n];
        std::memset((char*)A.F + nb*q.a[0],0,size_t(nb*(q.e[0]-q.a[0])));
        std::memset(A.B + q.a[1],0,size_t(q.e[1]-q.a[1]));
        std::memset(A.I + q.a[2],0,sizeof(int)*size_t(q.e[2]-q.a[2]));
        }
        std::memset((char*)A.F + nb*A.gF,0,size_t(nb*lists[0]));
        std::memset(A.B + A.gB,0,size_t(lists[1]));
        std::memset(A.I + A.gI,0,sizeof(int)*size_t(lists[2]));
    }
    }

    m->ar->sizing = false;

    for(int n=0; n<ng; ++n)
    {
        std::string e;
        nhflow_device *x;
        const bool kept = keep && from[n]>=0;

        if(kept)
        {
        x = old->dev[from[n]];
        old->dev[from[n]] = nullptr;
        }
        else
        {
        m->ar->nF = m->slots[n].a[0];
        m->ar->nB = m->slots[n].a[1];
        m->ar->nI = m->slots[n].a[2];
        x = make(n,e);
        }

        if(x==nullptr || !x->ok() || (!kept && (m->ar->nF>m->slots[n].e[0] || m->ar->nB>m->slots[n].e[1] || m->ar->nI>m->slots[n].e[2])))
        {
        err = "grid "+std::to_string(n)+": "+(e.empty() ? std::string("more memory than the sizing pass found") : e);
        delete x;
        delete m;
        return nullptr;
        }

        m->dev.push_back(x);

        // a block with open faces: its boundary values from the host
        if(m->gid[n]>=0 && amr->NP(m->gid[n])->pio!=nullptr)
        {
            lexer *q = m->lx[n];
            hostbc h;
            h.n = n;
            std::vector<char> in(size_t(q->imax)*q->jmax,0), gh(size_t(q->imax)*q->jmax,0);
            auto S = [&](int i, int j){ return (i-q->imin)*q->jmax + (j-q->jmin); };

            for(int list=0; list<2; ++list)
            {
                const int cnt = list==0 ? q->gcslin_count : q->gcslout_count;
                int **gs = list==0 ? q->gcslin : q->gcslout;

                for(int e=0; e<cnt; ++e)
                {
                    const int i = gs[e][0], j = gs[e][1], cs = gs[e][3];
                    const int di = cs==1 ? -1 : (cs==4 ? 1 : 0), dj = cs==3 ? -1 : (cs==2 ? 1 : 0);
                    if(di==0 && dj==0)
                    continue;
                    in[S(i,j)] = 1;
                    for(int r=1; r<=3; ++r)
                    if(i+r*di>=q->imin && i+r*di<q->imin+q->imax && j+r*dj>=q->jmin && j+r*dj<q->jmin+q->jmax)
                    in[S(i+r*di,j+r*dj)] = gh[S(i+r*di,j+r*dj)] = 1;
                }
            }

            for(int s=0; s<int(in.size()); ++s)
            {
            if(in[s])
            h.cols.push_back(s);
            if(gh[s])
            h.ghost.push_back(s);
            }

            h.te.assign(in.size(),0.0);
            x->hbc_faces = true;
            const int hi = int(m->hb.size());
            m->hb.push_back(h);
            x->hbc = [m,hi](int stage){ m->host_bc(m->hb[hi],stage); };
        }

        // the step of the grid: its CPU object
        bool ok = true;
        if(kept)
        ;
        else
        if(m->gid[n]<0)
        ok = x->si_attach(m->lx[n],m->fd[n],pgc,m->sm[n],e);
        else
        {
        nhflow_amr::pscope ps(pgc,m->fd[n],amr->d0);
        ok = x->si_attach(m->lx[n],m->fd[n],pgc,m->sm[n],e);
        }

        if(!ok)
        {
        err = "grid "+std::to_string(n)+": "+e;
        delete m;
        return nullptr;
        }

        // the time step of a block: its own cells
        if(m->gid[n]>=0)
        {
        reefamr_patch *c = amr->P[m->gid[n]];
        x->sred_win[0] = amr->EXT;
        x->sred_win[1] = amr->EXT+c->nx;
        x->sred_win[2] = amr->EY;
        x->sred_win[3] = amr->EY+c->ny;
        }
    }

    // (the lists behind the grids; the lists of the boundary routines only of the grids that always stay)
    m->ar->nF = m->ar->gF;
    m->ar->nB = m->ar->gB;
    m->ar->nI = m->ar->gI;
    for(int n=0; n<ng; ++n)
    if(m->glev[n]>0 || !adapt)
    m->ar->probes.erase(m->uid[n]);

    // the lists of the fills and the table of the offsets per grid and slot, then the kind of the slots
    {
        m->offL = ((m->ar->nI+3)/4)*4;
        m->offT = m->offL + long(L.size());
        int *I = m->ar->I;

        for(size_t q=0; q<L.size(); ++q)
        I[m->offL+q] = L[q];

        const int sa[S_N] = {NA_E0,NA_WL,NA_U,NA_V,NA_W,NA_UH0,NA_VH0,NA_WH0,NA_P,NA_OMF,NA_SUD,NA_SVD,NB_WET,NB_DEEP,
                             NB_FS4,NA_DEP,NA_DET,NA_FXU,NA_FXV,NA_FXW,NA_FYU,NA_FYV,NA_FYW,
                             NA_SQXE,NA_SQYE,NA_SQXNS,NA_SQYNS,NA_SGX0,NA_SGY0,NA_SQX,NA_SQY,NA_STX,NA_STY,NA_SQXS,NA_SQYS,NA_SETI,NA_SAX,NA_SAY,NA_CDE,NA_CPH,NA_CPG,NA_TLHC,NA_TLHE,
                             NA_TRC0,NA_TRC1,NA_TRCX0,NA_TRCX1};
        const int sk[S_N] = {0,0,1,1,1,1,1,1,2,2,1,1,3,3,
                             3,0,0,1,1,1,1,1,1,
                             0,0,0,0,0,0,1,1,1,1,0,0,0,0,0,0,1,1,0,0,
                             1,1,1,1};

        for(int n=0; n<ng; ++n)
        for(int s=0; s<S_N; ++s)
        I[m->offT + long(n)*S_N + s] = int(sk[s]==3 ? m->dev[n]->offB[sa[s]] : m->dev[n]->offF[sa[s]]);

        // every slot an array of every grid (P only with the projection)
        m->hasP = true;
        for(int n=0; n<ng; ++n)
        for(int s=0; s<S_N; ++s)
        {
            nhflow_device *x = m->dev[n];
            const long len = sk[s]==3 ? x->offB[sa[s]+1]-x->offB[sa[s]] : x->offF[sa[s]+1]-x->offF[sa[s]];
            if(len>0)
            continue;
            if(s==S_P)
            {
            m->hasP = false;
            continue;
            }
            // the coupled system: only with A 520 > 0; the tracers: only with A 600, the second with two of them
            if(s>=S_CDE)
            continue;
            err = "slot "+std::to_string(s)+" of grid "+std::to_string(n)+" without memory";
            delete m;
            return nullptr;
        }

        for(int s=0; s<S_N; ++s)
        I[m->offT + long(ng)*S_N + s] = sk[s];

        // the lists of the levels after the table, the weights of the covered cells after the grids in F
        long o = m->offT + ntab;
        auto put = [&](const std::vector<int> &v) -> long { const long at = o; for(size_t q=0; q<v.size(); ++q) I[o+q] = v[q]; o += long(v.size()); return at; };
        const long oV = put(LV), oO = put(LO), oM = put(LM), oR = put(LR);

        for(int l=1; l<=m->maxlev; ++l)
        {
        m->lvf[l].off += oV;
        m->lvo[l].off += oO;
        m->lvr[l].off += oR;
        }
        m->lvm.off += oM;

        m->offW = ((m->ar->nF+3)/4)*4;
        if(m->dev[0]->bits==64)
        for(size_t q=0; q<LW.size(); ++q) ((double*)m->ar->F)[m->offW+q] = LW[q];
        else
        for(size_t q=0; q<LW.size(); ++q) ((float*)m->ar->F)[m->offW+q] = float(LW[q]);

        // the lists of gsolve: in I after the lists of the levels, in F after the weights, level 0 of kmg in B after the grids
        if(m->klay0>0)
        {
            m->gI = ((o+3)/4)*4;
            m->gT = m->gI + 4*m->gcap;
            m->gBI = m->gT + 8L*ng;
            m->gF = ((m->offW+long(LW.size())+3)/4)*4;
            m->gW = m->gF + 4*m->gcap;
            m->gBV = m->gW + m->gcap;
            m->gW0 = m->gBV + m->gbcap;
            m->gP = m->gW0 + m->gcap;
            m->gS = m->gP + 2*(m->gcap/256+2);
            m->gN = m->gBI + 2*m->gbcap;
            m->gR = m->gN + 4*m->gcap;
            const uintptr_t at = (uintptr_t)(m->ar->B + m->ar->nB + 64);
            m->kB0 = m->ar->nB + 64 + long((page - long(at%uintptr_t(page)))%page);
            std::memset(m->ar->B + m->kB0,0,size_t(m->klay0));
        }

        // the coupled system, the eta system of the refined grids: in I behind all lists, in F behind the weights of the children
        // of the covered cells
        {
            long at = ((o+3)/4)*4 + kxI, atF = m->offW + long(LW.size());

            if(m->dev[0]->cnh)
            {
            m->cs[0].KB = p->knoz+1;
            m->c_attach(m->cs[0],at,atF);
            at = m->cs[0].endI;
            atF = std::max(atF,m->cs[0].endF);
            }

            if(m->lve)
            {
            m->lve = m->ev_attach(((at+3)/4)*4,atF,m->emsg);
            }
        }
    }

    // single precision, REEF3D_NHFLOW_DEVICE_MB_VCYCLES=1: the V-cycles of the preconditioner of the eta system on the
    // REEFMG devices of the grids. Not the default: on the Tagus (6 grids, free time step) a V-cycle of all grids took
    // 3.8 ms on the M3 Max and the eta solve 92 ms, against 35 ms with the V-cycles on the CPU (validation 18 and 19)
    m->vdev = true;
    for(nhflow_device *x : m->dev)
    m->vdev = m->vdev && x->srmg!=nullptr;

    // the launches of the grids in batches (nhf_rec)
    m->batch = getenv("REEF3D_NHFLOW_DEVICE_NOBATCH")==nullptr;
    m->rec.be = m->be;
    m->rec.qk.assign(m->dev.size(),{});
    m->rec.qp.assign(m->dev.size(),{});
    for(size_t n=0; n<m->dev.size(); ++n)
    {
    m->dev[n]->rec = &m->rec;
    m->dev[n]->lane = int(n);
    }
    m->be->pre = [m](){ m->rec.flush(); };

    // REEF3D_NHFLOW_DEVICE_GSOLVE=0: the eta solve of the host with kmg (the corrections of reefamr::rsi_ksolve)
    if(const char *g = getenv("REEF3D_NHFLOW_DEVICE_GSOLVE"))
    if(atoi(g)==0)
    m->gstate = -1;

    // single precision without patches: the whole eta system on one REEFMG device (kbuild); with REEF3D_NHFLOW_DEVICE_HOSTSOLVE
    // or where it cannot be made the host's
    if(m->dev[0]->bits==32 && p->A534==1 && !m->lv_on() && getenv("REEF3D_NHFLOW_DEVICE_HOSTSOLVE")==nullptr)
    {
        std::string e;
        if(!m->kbuild(p,m->klay0>0 ? (void*)(m->ar->B + m->kB0) : nullptr,e))
        m->kmsg = "the eta system on the host (the REEFMG device of all grids: "+e+")";
    }

    // the tracers of all grids
    m->tr_setup();

    // the fourth-order operators
    m->ho_setup();

    if(old!=nullptr)
    {
        m->counters(*old,old_launches);

        // (the first solve starts from the wet pattern of the one before, which the regrid had from the device: as after a
        // restart)
        for(nhflow_momentum_SI *q : m->sm)
        if(q!=nullptr && q->psi!=nullptr)
        q->psi->wd_back = true;
    }

    // the smallest cell of all grids (the cap of the time step without A 536)
    {
    double dxb=1.0e20, dzb=1.0e20;
    amr->dt_cell_size(0,dxb,dzb);
    m->dxm = std::min(p->DXM,dxb);
    }

    return m;
}

nhflow_device_mb::~nhflow_device_mb()
{
    if(be!=nullptr)
    be->pre = nullptr;

    for(nhflow_device *x : dev)
    delete x;

    delete kmg;
    delete be;
    delete ar;
}

// the cells around the blocks and the ring of the native grid: the fields of the slots from the cells they stand for
void nhflow_device_mb::fill(std::initializer_list<int> slots)
{
    if(nfill==0)
    return;

    nhf_host_par K = *dev[0]->H0;
    K.n = int(nfill);
    int *a = K.a;
    a[0] = int(offL);
    a[1] = int(offT);
    a[2] = S_N;
    a[3] = int(dev.size());
    a[4] = int(slots.size());
    int m = 0;
    for(int s : slots)
    a[5+m++] = s;

    dev[0]->run(NHK_mbfill,K);
}

// The fourth-order horizontal operators on the grids (nhflow_amr::si_ho_begin): the directions with one spacing, the cells the
// stencils may take. After every regrid (the covered cells of the grids that stay change)
void nhflow_device_mb::ho_setup()
{
    hoon = false;

    if(!dev[0]->stl)
    return;

    const int u = amr->si_ho_uniform(pgc);
    hoon = u>0;

    for(size_t n=0; n<dev.size(); ++n)
    {
        nhflow_device *x = dev[n];
        lexer *q = lx[n];

        if(hoon && q->geo_curv==1 && sm[n]->hoT<0)
        {
        reefamr_comms_off guard(pgc);
        sm[n]->ho_turned(q,pgc);
        }

        const bool ok = hoon && (q->geo_curv!=1 || sm[n]->hoT==1);
        x->houx = ok && (u&1)!=0;
        x->houy = ok && (u&2)!=0;

        unsigned char *m = x->B + x->offB[NB_HOM];
        for(long s=0; s<x->NS; ++s)
        m[s] = 0;

        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        if(amr->rsi_own(gid[n],i,j) && (maxlev==0 || amr->rsi_leaf(gid[n],i,j)))
        m[long(i-q->imin)*q->jmax + (j-q->jmin)] = 1;
    }
}

void nhflow_device_mb::ho_fill(int slot)
{
    fill({slot});

    for(int l=1; l<=maxlev; ++l)
    mbrun(lvo[l].off,lvo[l].n,{slot});
}

// the cells around the blocks and the ring (nhk_mbfill): the entries off .. off+n of the list at offL, the fields of the slots
void nhflow_device_mb::mbrun(long off, long n, std::initializer_list<int> slots)
{
    if(n==0)
    return;

    nhf_host_par K = *dev[0]->H0;
    K.n = int(n);
    int *a = K.a;
    a[0] = int(off);
    a[1] = int(offT);
    a[2] = S_N;
    a[3] = int(dev.size());
    a[4] = int(slots.size());
    int m = 0;
    for(int s : slots)
    a[5+m++] = s;

    dev[0]->run(NHK_mbfill,K);
}

// ------------------------------------------------------------------------------------------------- the refined patches
namespace
{
    int mb_lij(const lexer *q, int i, int j){ return (i-q->imin)*q->jmax + (j-q->jmin); }
    int mb_cij(const lexer *q, int i, int j){ return (i-q->imin)*q->jmax*q->kmax + (j-q->jmin)*q->kmax - q->kmin; }
    int mb_fij(const lexer *q, int i, int j){ return (i-q->imin)*q->jmax*q->kmaxF + (j-q->jmin)*q->kmaxF - q->kmin; }
}

// the lists of the levels: the cells around the patches (16 numbers), the copies of fill_out (8), the coarse faces next to the
// patches (12), the covered cells (12, and 4 weights each); the offsets in the entries of their vectors (create adds the
// position in I)
bool nhflow_device_mb::lv_lists(const std::vector<int> &didx, std::vector<int> &LV, std::vector<int> &LO, std::vector<int> &LM,
                                std::vector<int> &LR, std::vector<double> &LW, std::string &err)
{
    const int ng = int(gid.size());
    const int EXT = amr->EXT, EY = amr->EY;

    lvf.assign(maxlev+1,lvlist());
    lvo.assign(maxlev+1,lvlist());
    lvr.assign(maxlev+1,lvlist());

    // the cells around the patches of a level: copies from a sibling (kind 0), interpolated from the coarser grid (1), zero (3)
    for(int l=1; l<=maxlev; ++l)
    {
        lvf[l].off = long(LV.size());
        lvo[l].off = long(LO.size());

        std::vector<std::vector<char>> dst(ng);
        for(int n=0; n<ng; ++n)
        if(glev[n]==l)
        dst[n].assign(size_t(lx[n]->imax)*lx[n]->jmax,0);

        for(int id : amr->lev[l])
        {
            const int dn = didx[id+1];
            lexer *dq = lx[dn];

            for(const reefamr_fill &f : amr->P[id]->fill)
            {
                if(f.kind==2)
                {
                err = "a cell around a patch from another rank";
                return false;
                }

                const int sn = (f.kind==0 || f.kind==1) ? didx[f.g+1] : -1;
                if((f.kind==0 || f.kind==1) && sn<0)
                {
                err = "a cell around a patch from a grid the device does not have";
                return false;
                }
                lexer *sq = sn>=0 ? lx[sn] : nullptr;

                LV.push_back(sn);
                LV.push_back(sn>=0 ? f.kind : 3);
                LV.push_back(sq ? mb_lij(sq,f.si,f.sj) : 0);
                LV.push_back(sq ? mb_cij(sq,f.si,f.sj) : 0);
                LV.push_back(sq ? mb_fij(sq,f.si,f.sj) : 0);
                LV.push_back(f.ox);
                LV.push_back(f.oy);
                LV.push_back(sq ? sq->jmax : 0);
                LV.push_back(sq ? sq->jmax*sq->kmax : 0);
                LV.push_back(sq ? sq->kmax : 0);
                LV.push_back(sq ? sq->jmax*sq->kmaxF : 0);
                LV.push_back(sq ? sq->kmaxF : 0);
                LV.push_back(dn);
                LV.push_back(mb_lij(dq,f.di,f.dj));
                LV.push_back(mb_cij(dq,f.di,f.dj));
                LV.push_back(mb_fij(dq,f.di,f.dj));

                dst[dn][mb_lij(dq,f.di,f.dj)] = 1;

                // fill_out (without blocks): the cells of a sibling
                // (also for the slices of the fourth-order operators)
                if(f.kind==0)
                {
                LO.push_back(sn);
                LO.push_back(mb_lij(sq,f.si,f.sj));
                LO.push_back(mb_cij(sq,f.si,f.sj));
                LO.push_back(mb_fij(sq,f.si,f.sj));
                LO.push_back(dn);
                LO.push_back(mb_lij(dq,f.di,f.dj));
                LO.push_back(mb_cij(dq,f.di,f.dj));
                LO.push_back(mb_fij(dq,f.di,f.dj));
                }
            }
        }

        lvf[l].n = (long(LV.size())-lvf[l].off)/16;
        lvo[l].n = (long(LO.size())-lvo[l].off)/8;

        // one pass: no copy reads a cell that another fill of the level writes (nhflow_amr::fill_run fills in turn)
        long bad = 0;
        for(long e=lvf[l].off/16; e<lvf[l].off/16+lvf[l].n; ++e)
        if(LV[16*e+1]==0 && dst[LV[16*e]].size()>0 && dst[LV[16*e]][LV[16*e+2]])
        ++bad;
        if(bad>0)
        {
        err = std::to_string(bad)+" cells around the patches of level "+std::to_string(l)+" stand for cells around other patches";
        return false;
        }
    }

    // the coarse faces next to the patches: the mean of the two fine faces of the patch box (reefamr::rsm_take)
    for(int n=0; n<ng; ++n)
    {
        const int t = gid[n]+1;

        if(t<int(amr->rmatch.size()) && !amr->rmatch[t].empty())
        {
        err = "the faces of a patch on another rank";
        return false;
        }

        if(t>=int(amr->match.size()))
        continue;

        lexer *dq = lx[n];

        for(const reefamr_match &e : amr->match[t])
        {
            const int cn = didx[e.child+1];
            if(cn<0)
            {
            err = "the faces of a patch the device does not have";
            return false;
            }
            lexer *cq = lx[cn];
            int sdir,fi,fj, sdir2,fi2,fj2;
            amr->rsm_face(e.child,e.side,e.r,sdir,fi,fj);
            amr->rsm_face(e.child,e.side,e.r+amr->fr1(e.side),sdir2,fi2,fj2);

            LM.push_back(n);
            LM.push_back(e.dir+1);
            LM.push_back(mb_lij(dq,e.fi,e.fj));
            LM.push_back(mb_cij(dq,e.fi,e.fj));
            LM.push_back(cn);
            LM.push_back(sdir);
            LM.push_back(mb_lij(cq,fi,fj));
            LM.push_back(mb_cij(cq,fi,fj));
            LM.push_back(mb_lij(cq,fi2,fj2));
            LM.push_back(mb_cij(cq,fi2,fj2));
            LM.push_back(e.sgn);
            LM.push_back(0);
        }
    }
    lvm.off = 0;
    lvm.n = long(LM.size())/12;

    // the covered cells, the finest level first (restrict_surface, restrict_momentum: levels wtop .. wlo+1)
    for(int l=amr->wtop(); l>=amr->wlo+1; --l)
    {
        lvr[l].off = long(LR.size());
        lvr[l].w = long(LW.size());

        for(int id : amr->lev[l])
        {
            reefamr_patch *c = amr->P[id];
            const int sn = didx[id+1];
            lexer *pp = lx[sn];
            const int nby = c->ny>>amr->sy;

            for(size_t k=0; k<c->rgrid.size(); ++k)
            {
                if(c->rgrid[k]<-1)
                continue;

                const int dn = didx[c->rgrid[k]+1];
                if(dn<0)
                {
                err = "a covered cell on a grid the device does not have";
                return false;
                }
                lexer *q = lx[dn];
                const int i0 = EXT+2*(int(k)/nby), j0 = EY+amr->ychild(int(k)%nby);

                LR.push_back(dn);
                LR.push_back(mb_lij(q,c->ric[k],c->rjc[k]));
                LR.push_back(mb_cij(q,c->ric[k],c->rjc[k]));
                LR.push_back(sn);
                LR.push_back(mb_lij(pp,i0,j0));
                LR.push_back(mb_cij(pp,i0,j0));
                LR.push_back(mb_lij(pp,i0+1,j0));
                LR.push_back(mb_cij(pp,i0+1,j0));
                LR.push_back(mb_lij(pp,i0,j0+1));
                LR.push_back(mb_cij(pp,i0,j0+1));
                LR.push_back(mb_lij(pp,i0+1,j0+1));
                LR.push_back(mb_cij(pp,i0+1,j0+1));

                double w[4] = {0.25,0.25,0.25,0.25};
                if(pp->geo_curv==1)
                nhflow_amr_detail::cw4(pp,i0,j0,w);
                for(int q4=0; q4<4; ++q4)
                LW.push_back(w[q4]);
            }
        }

        lvr[l].n = (long(LR.size())-lvr[l].off)/12;
    }

    return true;
}

// the cells around the patches of level l (nhk_lvfill): mode 0 the layer fields of the slots (si_fill3), 1 omega (si_fillF),
// 2 the state (fill_stage)
void nhflow_device_mb::lv_fill(int l, int mode, std::initializer_list<int> slots)
{
    if(lvf[l].n==0)
    return;

    nhf_host_par K = *dev[0]->H0;
    K.n = int(lvf[l].n);
    K.a544 = lx[0]->A544;
    K.ti[1] = amr->pord;
    int *a = K.a;
    a[0] = int(lvf[l].off);
    a[1] = int(offT);
    a[2] = S_N;
    a[3] = int(dev.size());
    a[4] = mode;
    a[5] = int(slots.size());
    int m = 0;
    for(int s : slots)
    a[6+m++] = s;
    a[20] = S_FS4; a[21] = S_DEP; a[22] = S_E0; a[23] = S_WL; a[24] = S_WET; a[25] = S_DEEP;
    a[26] = S_U; a[27] = S_V; a[28] = S_W; a[29] = S_UH; a[30] = S_VH; a[31] = S_WH;

    dev[0]->run(NHK_lvfill,K);
}

// nhflow_amr::fill_stage of all levels at the start of the step: the state around the patches, then their wall ghost cells
// (bc_patch); omega around the patches (si_fillF)
void nhflow_device_mb::lv_stage()
{
    for(int l=1; l<=maxlev; ++l)
    {
        lv_fill(l,2,{});

        for(size_t n=0; n<dev.size(); ++n)
        if(glev[n]==l)
        {
            nhflow_device *x = dev[n];
            x->ghost(NG_ETA,NA_E0);
            x->ghost(NG_ETA,NA_WL);
            x->ghostb(NB_WET);
            x->ghostb(NB_DEEP);
            x->ghost(NG_U,NA_U);
            x->ghost(NG_V,NA_V);
            x->pair(NA_U,NA_V);
            x->ghost(NG_W,NA_W);
            x->ghost(NG_UH,NA_UH0);
            x->ghost(NG_VH,NA_VH0);
            x->pair(NA_UH0,NA_VH0);
            x->ghost(NG_WH,NA_WH0);
        }
    }
}

// the coarse faces next to the patches take the fine values (nhk_lvmatch): 0 the fluxes of a stage (si_hooks), 1 q^E, q^n
// and the gradient of eta^n (si_match_faces), 2 Q, T and q after the face update (si_match_layers)
void nhflow_device_mb::lv_match(int what)
{
    if(lvm.n==0)
    return;

    nhf_host_par K = *dev[0]->H0;
    K.n = int(lvm.n);
    int *a = K.a;
    a[0] = int(lvm.off);
    a[1] = int(offT);
    a[2] = S_N;
    a[3] = int(dev.size());

    if(what==0)
    {
    a[4] = 3;
    a[5] = S_FXU; a[6] = S_FYU; a[7] = S_FXV; a[8] = S_FYV; a[9] = S_FXW; a[10] = S_FYW;
    }
    else
    if(what==1)
    {
    a[4] = 3;
    a[5] = S_SQXE; a[6] = S_SQYE; a[7] = S_SQXNS; a[8] = S_SQYNS; a[9] = S_SGX0; a[10] = S_SGY0;
    }
    else
    if(what==3)
    {
    K.form = 1;
    a[4] = 1;
    a[5] = S_SAX; a[6] = S_SAY;
    }
    else
    {
    a[4] = 3;
    a[5] = S_SQX; a[6] = S_SQY; a[7] = S_STX; a[8] = S_STY; a[9] = S_SQXS; a[10] = S_SQYS;
    }

    dev[0]->run(NHK_lvmatch,K);
}

// the covered cells, finest level first (restrict_surface, restrict_momentum), then the ghost cells of the native grid (halo0)
void nhflow_device_mb::lv_restrict()
{
    for(int l=maxlev; l>=1; --l)
    {
        if(lvr[l].n==0)
        continue;

        nhf_host_par K = *dev[0]->H0;
        K.n = int(lvr[l].n);
        K.a544 = lx[0]->A544;
        K.ti[2] = lx[0]->geo_curv==1 ? 0 : 1;
        K.ti[3] = dev[0]->bits==32 ? 1 : 0;
        int *a = K.a;
        a[0] = int(lvr[l].off);
        a[1] = int(offT);
        a[2] = S_N;
        a[3] = int(dev.size());
        a[11] = int(offW + lvr[l].w);
        a[20] = S_WL; a[21] = S_E0; a[22] = S_DEP; a[23] = S_DET;
        a[24] = S_UH; a[25] = S_VH; a[26] = S_WH; a[27] = S_U; a[28] = S_V; a[29] = S_W;

        dev[0]->run(NHK_lvrest,K);
    }

    nhflow_device *x = dev[0];
    x->ghost(NG_ETA,NA_WL);
    x->ghost(NG_ETA,NA_E0);
    x->ghost(NG_UH,NA_UH0);
    x->ghost(NG_VH,NA_VH0);
    x->pair(NA_UH0,NA_VH0);
    x->ghost(NG_WH,NA_WH0);
    x->ghost(NG_U,NA_U);
    x->ghost(NG_V,NA_V);
    x->pair(NA_U,NA_V);
    x->ghost(NG_W,NA_W);
}

// fill_out (without blocks): the cells around the patches filled from a sibling take its eta, U, V, W of the end of the step
void nhflow_device_mb::lv_out()
{
    if(amr->nblk>0)
    return;

    for(int l=1; l<=maxlev; ++l)
    mbrun(lvo[l].off,lvo[l].n,{S_E0,S_U,S_V,S_W});
}

// nhflow_amr::fill_level0 (the state of t^n or t^{n+1} around the blocks and in the ring, the boundary conditions of the
// blocks: bc_patch), si_fillF (omega)
void nhflow_device_mb::fill_state()
{
    // P: only with the projection (the hydrostatic step has no pressure array)
    if(hasP)
    fill({S_E0,S_WL,S_WET,S_DEEP,S_U,S_V,S_W,S_UH,S_VH,S_WH,S_P});
    else
    fill({S_E0,S_WL,S_WET,S_DEEP,S_U,S_V,S_W,S_UH,S_VH,S_WH});

    for(size_t n=1; n<dev.size(); ++n)
    {
        if(glev[n]>0)
        continue;

        nhflow_device *x = dev[n];
        x->ghost(NG_ETA,NA_E0);
        x->ghost(NG_ETA,NA_WL);
        x->ghostb(NB_WET);
        x->ghostb(NB_DEEP);
        x->ghost(NG_U,NA_U);
        x->ghost(NG_V,NA_V);
        x->pair(NA_U,NA_V);
        x->ghost(NG_W,NA_W);
        x->ghost(NG_UH,NA_UH0);
        x->ghost(NG_VH,NA_VH0);
        x->pair(NA_UH0,NA_VH0);
        x->ghost(NG_WH,NA_WH0);
        if(hasP)
        x->ghost(NG_P,NA_P);
    }

    fill({S_OMF});
}

// the eta system of all grids on the host: the rows of the devices into the CPU objects, nhflow_amr::si_solve (one system,
// BiCGStab with a REEFMG V-cycle per grid, the wetting and drying iteration over all grids), eta back
void nhflow_device_mb::solve(lexer *p, ghostcell *pgc)
{
    std::string err;

    // the whole solve on the GPU (gsolve); the host's solve if it fails
    if(gstate==0 && kmg!=nullptr && kinb)
    {
    be->sync(err);
    gfirst();
    }

    if(gstate==1)
    {
        const double tg = mb_now();
        if(gsolve(p))
        {
        ++ssolves;
        ssolve_t += mb_now()-tg;
        return;
        }

        gstate = -1;
        if(p->mpirank==0)
        std::cout<<"NHFLOW device: the eta solve on the GPU alone stopped, the host's from now on: "<<gmsg<<std::endl;
    }

    // refined patches: all levels on the device (ev_solve)
    if(lve)
    {
        const double tg = mb_now();
        if(ev_solve(p))
        {
        ++ssolves;
        ssolve_t += mb_now()-tg;
        return;
        }

        lve = false;
        if(p->mpirank==0)
        std::cout<<"NHFLOW device: the eta solve of the refined grids on the device stopped, the host's from now on: "<<emsg<<std::endl;
    }

    be->sync(err);

    const double t0 = mb_now();

    for(size_t n=0; n<dev.size(); ++n)
    {
        nhflow_device *x = dev[n];
        nhflow_momentum_SI *m = sm[n];
        const long ns = x->NS;

        auto get2 = [&](int a, double *v){ if(x->bits==64) x->get<double>(a,v,ns); else x->get<float>(a,v,ns); };
        get2(NA_SAX,m->ax.V);
        get2(NA_SAY,m->ay.V);
        x->get_rhsw(m->rhsW.V,fd[n]->depth.V);
        get2(NA_SBD,m->bdiag.V);
        get2(NA_SETI,m->etaI.V);
    }

    amr->sipgc = pgc;
    amr->rsipgc = pgc;

    // with patches the solve sets the cells behind the domain edges from the cells next to them (reefamr::rsi_fill, native_gc4)
    // and then the faces of an open water level from the CPU's list of them (nhflow_amr::rsi_bound), which a device run does not
    // make: these cells keep the levels of the device (nhk_sbcw)
    std::vector<std::vector<std::pair<long,double>>> edge(lv_on() ? dev.size() : 0);
    for(size_t n=0; n<edge.size(); ++n)
    {
        lexer *q = lx[n];
        auto s = [&](int i, int j){ return long(i-q->imin)*q->jmax + (j-q->jmin); };
        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        if(q->flagslice4[s(i,j)]>0)
        for(long e : {s(i+1,j),s(i-1,j),s(i,j+1),s(i,j-1)})
        if(q->flagslice4[e]<0)
        edge[n].push_back({e,sm[n]->etaI.V[e]});
    }
    if(lv_on())
    amr->si_edge = [&]()
    {
        for(size_t n=0; n<edge.size(); ++n)
        for(const auto &e : edge[n])
        sm[n]->etaI.V[e.first] = e.second;
    };

    // the V-cycles of the preconditioner on the devices of the grids (single precision), only for this solve (the CPU
    // step of the check mode keeps its own)
    if(vdev)
    amr->rsi_vdev = [this](std::vector<reefamr::rsi_vjob> &jobs){ return vcycles(jobs); };

    // or the whole system on one device
    if(kmg!=nullptr)
    amr->rsi_kdev = [this](std::vector<reefamr::rsi_kgrid> &G, bool rebuild, double tol, int maxit, double &rel)
                    { return ksolve(G,rebuild,tol,maxit,rel); };

    amr->si_solve(p,pgc);
    amr->si_edge = nullptr;
    amr->rsi_vdev = nullptr;
    amr->rsi_kdev = nullptr;

    for(size_t n=0; n<dev.size(); ++n)
    {
        nhflow_device *x = dev[n];
        const long ns = x->NS;
        if(x->bits==64) x->put<double>(NA_SETI,sm[n]->etaI.V,ns); else x->put<float>(NA_SETI,sm[n]->etaI.V,ns);

        // with patches the solve gives the coarse faces next to them the coefficients of the fine faces (reefamr::rsi_solve):
        // ax, ay as the CPU's
        if(lv_on())
        {
        if(x->bits==64) x->put<double>(NA_SAX,sm[n]->ax.V,ns); else x->put<float>(NA_SAX,sm[n]->ax.V,ns);
        if(x->bits==64) x->put<double>(NA_SAY,sm[n]->ay.V,ns); else x->put<float>(NA_SAY,sm[n]->ay.V,ns);
        }
    }

    ++ssolves;
    ssolve_t += mb_now()-t0;
}

// ---- the coupled system of eta and the pressure of all level-0 grids

// the own columns of every grid (reefamr::rsi_own): the box of the solver, the levels of the multigrid
bool nhflow_device_mb::c_boxes(lexer *p, std::string &err)
{
    for(size_t n=0; n<lx.size(); ++n)
    {
        lexer *q = lx[n];
        int i0=q->knox, i1=-1, j0=q->knoy, j1=-1;

        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        if(amr->rsi_own(gid[n],i,j))
        {
        i0 = std::min(i0,i); i1 = std::max(i1,i);
        j0 = std::min(j0,j); j1 = std::max(j1,j);
        }

        bool ok = i1>=i0 && j1>=j0;

        // every fluid column of the box is an own one
        for(int i=i0; i<=i1 && ok; ++i)
        for(int j=j0; j<=j1 && ok; ++j)
        ok = amr->rsi_own(gid[n],i,j) || q->flagslice4[(i-q->imin)*q->jmax + (j-q->jmin)]<=0;

        if(!ok)
        {
        err = "the own columns of grid "+std::to_string(n)+" are not one box (A 520 > 0)";
        return false;
        }

        cbox.push_back({i0,j0,i1-i0+1,j1-j0+1});
        if(glev[n]==0)
        cnlev = std::max(cnlev,nhflow_device::nh_nlevels(q,cbox.back().data()));
    }

    return true;
}

// the lists: per level the columns around the grids and the columns they stand for, the starts of the vectors and of the
// scalars of every grid.  A coarse column around a grid stands for the coarse column with the first of its fine ones
void nhflow_device_mb::c_attach(cset &C, long at0, long atF)
{
    int *I = ar->I;
    const long cL = C.cL = at0;
    std::vector<std::array<long,2>> &cl = C.cl;
    const int nall = int(dev.size());
    const int ng = nall - int(std::count_if(glev.begin(),glev.end(),[](int l){ return l>0; }));
    const int KB = C.KB;
    long e = 0;
    cl.clear();

    for(int l=0; l<cnlev; ++l)
    {
        const long e0 = e;
        std::vector<std::vector<char>> done(ng);
        std::vector<std::array<int,2>> f(ng,std::array<int,2>{1,1});

        for(int n=0; n<ng; ++n)
        {
            done[n].assign(size_t(dev[n]->cl[l].nx+2)*(dev[n]->cl[l].ny+2),0);
            for(int m=0; m<l; ++m)
            {
            f[n][0] *= dev[n]->cl[m].rx;
            f[n][1] *= dev[n]->cl[m].ry;
            }
        }

        // the place of an own column, or of one next to the box, on level l
        auto at = [&](int n, long s) -> int
        {
            lexer *q = lx[n];
            const int i = int(s/q->jmax) + q->imin - cbox[n][0], j = int(s%q->jmax) + q->jmin - cbox[n][1];
            const int nx = dev[n]->cl[l].nx, ny = dev[n]->cl[l].ny;
            const int a = i<0 ? i : (i>=cbox[n][2] ? nx + i-cbox[n][2] : i/f[n][0]);
            const int b = j<0 ? j : (j>=cbox[n][3] ? ny + j-cbox[n][3] : j/f[n][1]);
            const bool ax = a>=0 && a<nx, by = b>=0 && b<ny;
            if((!ax && !by) || a<-1 || b<-1 || a>nx || b>ny)
            return -1;
            return (a+1)*(ny+2) + b+1;
        };

        for(const cring &c : cr)
        {
            if(c.sn<0)
            continue;
            const int d = at(c.dn,c.dq), s = at(c.sn,c.sq);
            if(d<0 || s<0 || done[c.dn][d])
            continue;
            done[c.dn][d] = 1;
            int *q = I + cL + 4*e;
            q[0] = c.sn;
            q[1] = s*KB;
            q[2] = c.dn;
            q[3] = d*KB;
            ++e;
        }

        cl.push_back({e0,e-e0});

        // the colours of the half sweeps: a column around a grid has that of the column it stands for, grid by grid from the
        // faces of those done (a face that disagrees stays: the half sweep there takes the value before)
        std::vector<int> par(ng,-1);
        for(int s0=0; s0<ng; ++s0)
        {
            if(par[s0]<0)
            par[s0] = 0;

            for(bool more=true; more;)
            {
                more = false;
                for(long m=e0; m<e; ++m)
                {
                    const int *q = I + cL + 4*m;
                    auto col = [&](int n, int s){ const int w = dev[n]->cl[l].ny+2; return ((s/KB)/w + (s/KB)%w)&1; };
                    const int c = col(q[0],q[1])^col(q[2],q[3]);

                    if(par[q[0]]>=0 && par[q[2]]<0)
                    { par[q[2]] = par[q[0]]^c; more = true; }
                    else if(par[q[2]]>=0 && par[q[0]]<0)
                    { par[q[0]] = par[q[2]]^c; more = true; }
                }
            }
        }

        for(int n=0; n<ng; ++n)
        dev[n]->cl[l].par = par[n];
    }

    // the starts: b, x, V, Z (cvec -2 ..), the scalars, x of the coarse levels
    const long cT = C.cT = cL + 4*e;
    const int nv = nhflow_device::cnv;

    for(int v=0; v<=nv+cnlev; ++v)
    for(int n=0; n<nall; ++n)
    I[cT + long(v)*nall + n] = int(dev[n]->offF[NA_CMG] + (v<nv ? dev[n]->cvec(v-2) : (v==nv ? dev[n]->csc :
                                  (glev[n]>0 ? dev[n]->czero : dev[n]->cl[v-nv-1].x))));

    for(int n=0; n<nall; ++n)
    {
    lexer *q = lx[n];
    dev[n]->cown.assign(dev[n]->NS,0);
    for(int i=0; i<q->knox; ++i)
    for(int j=0; j<q->knoy; ++j)
    if(amr->rsi_own(gid[n],i,j) && (maxlev==0 || amr->rsi_leaf(gid[n],i,j)))
    dev[n]->cown[long(i-q->imin)*q->jmax + (j-q->jmin)] = 1;
    }

    C.endI = cT + long(nv+cnlev+1)*nall;

    if(lv_on())
    cl_attach(C,C.endI,atF);
}

// the grids, the fills and the sums of a solve: s 0 the coupled system, 1 the eta system alone
void nhflow_device_mb::c_team(nhf_team &T, int s)
{
    const int ng = int(dev.size());
    const cset *C = &cs[s];
    T.g = dev;
    T.p = lx;
    T.each = [this](const std::function<void(nhflow_device&,lexer*)> &f){ grids([&](int n){ f(*dev[n],lx[n]); }); };

    T.fill = [this,C,ng](int l, int v)
    {
        nhf_host_par K = *dev[0]->H0;
        K.n = int(C->cl[l][1]);
        K.a[0] = int(C->cL + 4*C->cl[l][0]);
        K.a[1] = int(C->cT + long(l==0 ? v+2 : nhflow_device::cnv+1+l)*ng);
        K.ti[6] = C->KB;
        dev[0]->run(NHK_cfill,K);
    };

    T.gsum = [this,C,ng](int slot, int n, int form)
    {
        if(ng<2)
        return;
        nhf_host_par K = *dev[0]->H0;
        K.n = n;
        K.form = form;
        K.a[1] = int(C->cT + long(nhflow_device::cnv)*ng);
        K.a[2] = ng;
        K.ti[8] = slot;
        dev[0]->run(NHK_cgs,K);
    };

    if(s==1)
    {
    if(lv_on())
    cl_team(T,1);
    return;
    }

    T.state = [this](){ fill({S_CDE,S_ETI,S_CPH}); };

    if(hoon)
    T.ext = [this]()
    {
        fill({S_CPG});
        for(int l=1; l<=maxlev; ++l)
        lv_fill(l,0,{S_CPG});
    };

    const bool dp = dev[0]->bits==64;
    T.islands = [this,dp](){ if(dp) c_islands<double>(); else c_islands<float>(); };
    T.around = [this,dp](int what){ if(dp) c_around<double>(what); else c_around<float>(what); };

    if(lv_on())
    cl_team(T,0);
}

void nhflow_device_mb::nh_solve()
{
    nhf_team T;
    c_team(T,0);
    nhflow_device::nh_team_solve(T,0);
}

// the host, between the passes of the wetting and drying: what 0 the wet pattern (and the columns that changed) of the
// columns around the grids from the columns they stand for, 1 the hydrostatic columns (their phi 0)
template<class R> void nhflow_device_mb::c_around(int what)
{
    R *F = (R*)ar->F;

    if(lv_on())
    {
    cl_around(what);
    return;
    }

    for(const cring &c : cr)
    {
        if(c.sn<0)
        continue;

        nhflow_device *s = dev[c.sn], *d = dev[c.dn];

        if(what==0)
        {
        F[d->offF[NA_CPW]+c.dq] = F[s->offF[NA_CPW]+c.sq];
        if(d->csw.size()==size_t(d->NS) && s->csw.size()==size_t(s->NS))
        d->csw[c.dq] = s->csw[c.sq];
        continue;
        }

        R &a = F[d->offF[NA_CAC]+c.dq];
        const R b = F[s->offF[NA_CAC]+c.sq];

        if(a>R(0.5) && !(b>R(0.5)))
        for(int m=0; m<lx[c.dn]->knoz; ++m)
        F[d->offF[NA_CPH]+c.dc+m] = R(0);

        a = b;
    }
}

// the groups of dry columns whose open faces lead only to each other, over all grids (nhflow_amr::si_islands)
template<class R> void nhflow_device_mb::c_islands()
{
    R *F = (R*)ar->F;
    const int ng = int(dev.size());
    std::vector<std::vector<char>> pw(ng);
    long ndry = 0;

    for(int n=0; n<ng; ++n)
    {
        nhflow_device *x = dev[n];
        const R *w = F + x->offF[NA_CPW];
        const unsigned char *fs = ar->B + x->offB[NB_FS4];
        pw[n].assign(x->NS,1);
        for(long q=0; q<x->NS; ++q)
        if(fs[q]>0 && x->cown[q] && w[q]<R(0.5))
        {
        pw[n][q] = 0;
        ++ndry;
        }
    }

    if(ndry==0)
    return;

    amr->si_islands(pw,[&](int n, int dir, long q)
    { return F[dev[n]->offF[dir==1 ? NA_SHX : NA_SHY]+q]>R(0); });

    for(int n=0; n<ng; ++n)
    {
        nhflow_device *x = dev[n];
        R *w = F + x->offF[NA_CPW];
        for(long q=0; q<x->NS; ++q)
        if(pw[n][q]!=1)
        w[q] = pw[n][q]==2 ? R(1.0e-6) : R(0);
    }

    c_around<R>(0);
}

// nhflow_amr::si_step on one rank without patches (si_lv false): the parts of the step on every grid, the fills
// between them
// the V-cycles of reefamr::rsi_ras on the REEFMG devices of the grids: the rows of a grid into its level 0 when they
// changed (as nhflow_device::si_rmgsolve: active everywhere, the hierarchy coarsened again), the residual of its own rows,
// one V-cycle from 0; all grids queued, then the waits
bool nhflow_device_mb::vcycles(std::vector<reefamr::rsi_vjob> &jobs)
{
    const double t0 = mb_now();
    std::vector<int> dn(jobs.size(),-1);

    for(size_t m=0; m<jobs.size(); ++m)
    {
        for(size_t n=0; n<gid.size(); ++n)
        if(gid[n]==jobs[m].g)
        dn[m] = int(n);

        if(dn[m]<0 || dev[dn[m]]->srmg==nullptr)
        return false;
    }

    for(size_t m=0; m<jobs.size(); ++m)
    {
        nhflow_device *x = dev[dn[m]];
        reefmg_device *rg = x->srmg;
        lexer *p = jobs[m].q;
        const matrix2D &M = *jobs[m].M;
        const vec2D &rv = *jobs[m].rv;
        float *Ff = (float*)rg->arr(0,RMG_F);
        int i,j;
        int n = 0;

        if(jobs[m].rebuild)
        {
            float *G[5];
            for(int a=0; a<5; ++a)
            G[a] = (float*)rg->arr(0,RMG_P+a);
            unsigned char *A = (unsigned char*)rg->arr(0,RMG_ACT);

            SLICELOOP4
            {
                const long rr = (i+1)*x->srmgsi + ((i+j)&1)*x->srmghh + ((j+1)>>1);
                G[0][rr] = float(M.p[n]);
                G[1][rr] = float(M.n[n]);
                G[2][rr] = float(M.s[n]);
                G[3][rr] = float(M.w[n]);
                G[4][rr] = float(M.e[n]);
                A[rr] = 1;
                ++n;
            }
            n = 0;
            ++nvcrows;
        }

        SLICELOOP4
        {
            const long rr = (i+1)*x->srmgsi + ((i+j)&1)*x->srmghh + ((j+1)>>1);
            Ff[rr] = float(rv.V[n]);
            ++n;
        }

        if(jobs[m].rebuild)
        rg->coarsen(x->srmglev);

        rg->vcycle(x->srmglev,2,2,0,16,1);
    }

    bool ok = true;
    for(size_t m=0; m<jobs.size(); ++m)
    {
        nhflow_device *x = dev[dn[m]];
        reefmg_device *rg = x->srmg;
        std::string err;

        if(!rg->sync(err))
        {
        ok = false;
        continue;
        }

        lexer *p = jobs[m].q;
        slice &z = *jobs[m].z;
        const float *U = (const float*)rg->arr(0,RMG_U);
        int i,j;

        SLICELOOP4
        z(i,j) = double(U[(i+1)*x->srmgsi + ((i+j)&1)*x->srmghh + ((j+1)>>1)]);
    }

    ++nvc;
    tvc += mb_now()-t0;
    return ok;
}

long nhflow_device_mb::nlaunch_all() const
{
    long n = nl0;
    for(const nhflow_device *x : dev)
    n += x->launches();
    return n;
}

// f(n) for every grid n, their launches held back and sent as one dispatch per kernel (nhf_rec::flush)
void nhflow_device_mb::grids(const std::function<void(int)> &f)
{
    const int ng = int(dev.size());

    if(!batch || ng<2)
    {
    for(int n=0; n<ng; ++n)
    f(n);
    return;
    }

    rec.on = true;
    for(int n=0; n<ng; ++n)
    f(n);
    rec.on = false;
    rec.flush();
}

void nhflow_device_mb::step(lexer *p, ghostcell *pgc_)
{
    pgc = pgc_;
    const int ng = int(dev.size());
    const bool lv = lv_on();

    // the time of the blocks and the patches
    for(int n=1; n<ng; ++n)
    {
    lexer *pp = lx[n];
    pp->dt = p->dt;
    pp->dt_old = p->dt_old;
    pp->simtime = p->simtime;
    pp->count = p->count;
    pp->amr_follow(*p);
    dev[n]->riv_dt = pp->dt;
    }

    // the beaches of the blocks: the explicit step of the native grid (nhflow_amr::si_step)
    nhflow_momentum_SI::beach_step_explicit(p,dev[0]->sd,pgc);

    // the state of t^n around the grids: the blocks and the ring, the patches coarse to fine (fill_stage), omega. Without
    // patches the end of the previous step has done it: the device is idle here and the host reads and writes the shared
    // memory without a wait (the check mode pushes the CPU's state: filled false)
    if(filled && !lv)
    host_bc_ahead();
    else
    fill_state();

    filled = false;

    if(lv)
    {
    lv_stage();
    for(int l=1; l<=maxlev; ++l)
    lv_fill(l,1,{S_OMF});
    }

    grids([&](int n){ dev[n]->si_begin(lx[n]); });

    if(hoon)
    ho_fill(S_HOC);

    for(int pass=0; pass<2; ++pass)
    {
        grids([&](int n){ dev[n]->sipass = pass; });

        if(pass>0)
        grids([&](int n){ dev[n]->si_corrector(lx[n]); });

        // the second-order time levels: omega of the transport of the estimate around the grids
        if(pass>0 && dev[0]->stl)
        {
        fill({S_OMF});

            if(lv)
            for(int l=1; l<=maxlev; ++l)
            lv_fill(l,1,{S_OMF});
        }

        // eta^{n+1} of the estimate for the fourth-order part of its gradient
        if(pass>0 && hoon)
        ho_fill(S_HOE);

        const int ns = dev[0]->si_stages();

        // the predictor: the velocities of a stage around the grids before its fluxes; with patches the coarse faces next to
        // them take the fine fluxes (si_hooks) before the divergence
        for(int s=0; s<ns; ++s)
        {
            grids([&](int n){ dev[n]->si_stage_vel(lx[n],pass,s); });

            fill({S_U,S_V,S_W});

            if(lv)
            {
                for(int l=1; l<=maxlev; ++l)
                lv_fill(l,0,{S_U,S_V,S_W});

                grids([&](int n){ dev[n]->si_stage_flux(lx[n],s); });

                lv_match(0);

                grids([&](int n){ dev[n]->si_stage_div(lx[n],s); });
            }
            else
            grids([&](int n){ dev[n]->si_stage_rhs(lx[n],s); });

            // the launches so far start while the host queues the next ones
            if(nhflow_device::early())
            be->flush();
        }

        // the cell predictor around the grids, then the face coefficients and the eta system of every grid
        grids([&](int n){ dev[n]->si_pend(lx[n],pass); });

        fill({S_SUD,S_SVD});

        if(lv)
        for(int l=1; l<=maxlev; ++l)
        lv_fill(l,0,{S_SUD,S_SVD});

        // A 620 (the last pass): the density from the predictor of the tracers of all grids, as nhflow_amr::si_step
        if(pass>0 && tnt>0 && p->A620>0)
        {
            grids([&](int n){ dev[n]->tr_dens_a(lx[n],dev[n]->tr_host(lx[n],1)); });

            tr_run(p,1);

            grids([&](int n){ dev[n]->tr_dens_b(lx[n],dev[n]->tr_host(lx[n],1)); });
        }

        if(lv)
        {
            grids([&](int n){ dev[n]->si_asm_faces(lx[n]); });

            lv_match(1);

            grids([&](int n){ dev[n]->si_asm_rhs(lx[n]); });
        }
        else
        grids([&](int n){ dev[n]->si_assemble(lx[n]); });

        // the last pass with the non-hydrostatic pressure: eta^{n+1} and phi of all grids from the coupled system
        if(pass>0 && dev[0]->cnh)
        {
        nh_solve();

            if(hoon)
            ho_fill(S_ETI);

        continue;
        }

        solve(p,pgc);

        if(hoon)
        ho_fill(S_ETI);

        // the face discharges (the estimate: the transport of the step; the last pass: si_end_faces), the coarse faces next
        // to the patches from the fine ones (si_match_layers)
        grids([&](int n){ dev[n]->si_faces(lx[n]); });

        if(lv)
        lv_match(2);
    }

    grids([&](int n){ dev[n]->si_end(lx[n]); });

    // the covered cells: the mean of their children
    if(lv)
    lv_restrict();

    // the state of t^{n+1} around the blocks and in the ring (the outputs, the time step, the next step), omega around the
    // patches, the cells of the patches filled from a sibling (fill_out)
    fill_state();
    filled = true;

    if(lv)
    {
    for(int l=1; l<=maxlev; ++l)
    lv_fill(l,1,{S_OMF});
    lv_out();
    }

    // the tracers (A 600) with the transport of the step
    if(tnt>0)
    tr_run(p,0);

    grids([&](int n){ dev[n]->si_reduce(lx[n]); });

    if(tnt>0)
    tr_log(p);
}

// the tracers of all grids: the devices take their tracer parts from here (tr_mb), the fluid mask (nhflow_tracer_SI::mask_own,
// then filled around the blocks as nhflow_amr::si_tracer fills it), the own cells of the log (reefamr::rsi_leaf), the gauges
// in the grid of their nearest own cell (as si_tracer)
void nhflow_device_mb::tr_setup()
{
    tnt = dev[0]->tnt;

    if(tnt==0)
    return;

    const int ng = int(dev.size());

    std::vector<std::vector<unsigned char>> mk(ng);

    for(int n=0; n<ng; ++n)
    {
        lexer *q = lx[n];
        mk[n].assign(size_t(q->imax)*q->jmax,0);

        for(int ii=0; ii<q->knox; ++ii)
        for(int jj=0; jj<q->knoy; ++jj)
        {
        const int s = (ii-q->imin)*q->jmax + (jj-q->jmin);
        if(q->flagslice4[s]>0)
        mk[n][s] = 1;
        }
    }

    // the fills (one pass: the sources first, as nhflow_amr::fill_run0)
    {
        const int *L = ar->I + offL;
        std::vector<unsigned char> v(nfill);

        for(long e=0; e<nfill; ++e)
        v[e] = L[8*e]>=0 ? mk[L[8*e]][L[8*e+1]] : 0;

        for(long e=0; e<nfill; ++e)
        mk[L[8*e+4]][L[8*e+5]] = v[e];
    }

    for(int n=0; n<ng; ++n)
    {
        nhflow_device *x = dev[n];
        lexer *q = lx[n];

        x->tr_mb = true;
        x->tr_mask = x->offB[NB_TRMK];
        x->tr_own = x->offB[NB_TROWN];

        for(size_t s=0; s<mk[n].size(); ++s)
        {
        x->B[x->tr_mask+s] = mk[n][s];
        x->B[x->tr_own+s] = 0;
        }

        for(int ii=0; ii<q->knox; ++ii)
        for(int jj=0; jj<q->knoy; ++jj)
        if(amr->rsi_leaf(gid[n],ii,jj))
        x->B[x->tr_own + (ii-q->imin)*q->jmax + (jj-q->jmin)] = 1;
    }

    // the gauges P 51: the nearest own cell of all grids
    const int ngg = lx[0]->P51;
    tgown.assign(ngg>0 ? ngg : 0,-1);
    tgdist.assign(ngg>0 ? ngg : 0,1.0e30);

    if(ngg>0)
    {
        std::vector<int> cel(ngg,-1);

        for(int n=0; n<ng; ++n)
        {
            std::vector<double> dist;
            std::vector<int> cell;
            const int g = gid[n];
            dev[n]->si->ptrc->gauge_find(lx[n],[&](int ii, int jj){ return amr->rsi_leaf(g,ii,jj); },dist,cell);

            for(int k=0; k<ngg; ++k)
            if(cell[k]>=0 && dist[k]<tgdist[k])
            {
            tgdist[k] = dist[k];
            cel[k] = cell[k];
            tgown[k] = n;
            }
        }

        for(int n=0; n<ng; ++n)
        {
            nhflow_device *x = dev[n];
            x->tgcell.assign(ngg,-1);
            x->tgdist.assign(ngg,1.0e30);

            for(int k=0; k<ngg; ++k)
            if(tgown[k]==n)
            {
            x->tgcell[k] = cel[k];
            x->tgdist[k] = tgdist[k];
            }

            for(int k=0; k<ngg; ++k)
            x->I[x->offI[NI_TRG]+k] = x->tgcell[k];
        }
    }
}

// the tracers around the blocks and in the ring (si_fill3 7670, 7672; flushed: the flushed layers, 7676)
void nhflow_device_mb::tr_fill(bool flushed)
{
    if(flushed)
    {
    if(tnt>1) fill({S_TX0,S_TX1}); else fill({S_TX0});
    }
    else
    {
    if(tnt>1) fill({S_TC0,S_TC1}); else fill({S_TC0});
    }
}

// nhflow_amr::si_tracer on the devices: every grid prepares (the ratio of its substeps), the substeps of the largest ratio of
// all grids in lockstep with the fills, the ghost values; phase 0 with the transport of the step (the log, the gauges),
// phase 1 the predictor of the density
void nhflow_device_mb::tr_run(lexer *p, int phase)
{
    const int ng = int(dev.size());
    std::vector<nhf_host_par> K(ng);

    grids([&](int n)
    {
    K[n] = dev[n]->tr_par(lx[n],dev[n]->tr_host(lx[n],phase),phase);
    dev[n]->tr_prep(lx[n],K[n],phase);
    });

    double r = 0.0;
    for(int n=0; n<ng; ++n)
    r = std::max(r,dev[n]->tr_ratio(lx[n]));

    const int ns = nhflow_tracer_SI::substeps(p,r);

    if(phase==0)
    {
    trmax = r;
    tnsub = ns;
    }

    for(int s=0; s<ns; ++s)
    {
        tr_fill(false);

        grids([&](int n){ dev[n]->tr_flush(lx[n],K[n],s,ns); });

        tr_fill(true);

        grids([&](int n){ dev[n]->tr_sub(lx[n],K[n],s,ns); });
    }

    tr_fill(false);

    for(int n=0; n<ng; ++n)
    dev[n]->tr_fin(lx[n],K[n],phase);
}

// the log and the gauges of the tracers over all grids (nhflow_amr::si_tracer: the own cells, the nearest own cell)
void nhflow_device_mb::tr_log(lexer *p)
{
    if(dev[0]->chk_rows)
    return;

    std::string err;
    be->sync(err);

    nhflow_tracer_SI::stats st;
    nhflow_tracer_SI::stats_zero(st);

    for(size_t n=0; n<dev.size(); ++n)
    {
        nhflow_device *x = dev[n];
        const long nr = long(lx[n]->knox)*NHF_RED;
        std::vector<double> r(12*nr);
        if(x->bits==64) x->get<double>(NA_TRST,r.data(),12*nr); else x->get<float>(NA_TRST,r.data(),12*nr);

        for(long q=0; q<nr; ++q)
        {
        const double *v = r.data() + 12*q;
        st.mass[0] += v[0]; st.mass[1] += v[1];
        st.bin[0] += v[2]; st.bin[1] += v[3];
        st.clip[0] += v[4]; st.clip[1] += v[5];
        st.nviol += v[6];
        st.cmin[0] = std::min(st.cmin[0],v[7]); st.cmin[1] = std::min(st.cmin[1],v[8]);
        st.cmax[0] = std::max(st.cmax[0],v[9]); st.cmax[1] = std::max(st.cmax[1],v[10]);
        }
    }

    nhflow_tracer_SI::reduce(p,st);
    dev[0]->si->ptrc->write_log(p,st,tnsub,trmax);

    const int ngg = int(tgown.size());

    if(ngg>0)
    {
        const size_t nv = 3*size_t(tnt);
        std::vector<double> val(ngg*nv,0.0), dist = tgdist, v(ngg*nv);

        for(size_t n=0; n<dev.size(); ++n)
        {
            nhflow_device *x = dev[n];
            if(x->bits==64) x->get<double>(NA_TRGV,v.data(),long(v.size())); else x->get<float>(NA_TRGV,v.data(),long(v.size()));

            for(int k=0; k<ngg; ++k)
            if(tgown[k]==int(n))
            for(size_t m=0; m<nv; ++m)
            val[k*nv+m] = v[k*nv+m];
        }

        nhflow_tracer_SI::gauge_combine(p,dist,val);
        nhflow_tracer_SI::gauge_write(p,val);
    }
}

// the boundary values of the blocks with open faces before the first launch of the step: from the state of t^n in the shared
// memory. SWLB and SETB, the copies of WL and eta that take the ghost level, are made here too (si_begin leaves them)
void nhflow_device_mb::host_bc_ahead()
{
    for(hostbc &h : hb)
    {
        nhflow_device *x = dev[h.n];

        if(x->ne>0 || x->sbw<=0 || x->hbc_done)
        continue;

        host_bc(h,0);

        const size_t nb = size_t(x->NS)*(x->bits==64 ? 8 : 4);
        char *F = (char*)x->F;
        const long w = x->bits==64 ? 8 : 4;
        std::memcpy(F+w*x->offF[NA_SWLB],F+w*x->offF[NA_WL],nb);
        std::memcpy(F+w*x->offF[NA_SETB],F+w*x->offF[NA_E0],nb);

        host_bc(h,1);
        x->hbc_done = true;
    }
}

// the boundary values of a block with open faces (nhflow_device::hbc), as nhflow_momentum_SI::si_begin forms them with
// ioflow_amr_block: stage 0 the ghost cells of the state (discharge_nhflow, inflow_nhflow) and of the stage arrays
// (rkinflow_nhflow), stage 1 the ghost level (fsfinflow_nhflow on a copy of WL, eta kept).  The columns of the faces from the
// device into the CPU object of the block, the routines, the columns back
void nhflow_device_mb::host_bc(hostbc &h, int stage)
{
    std::string err;
    be->sync(err);
    const double t0 = mb_now();

    nhflow_device *x = dev[h.n];
    lexer *q = lx[h.n];
    fdm_nhf *d = fd[h.n];
    nhflow_amr_patch *c = amr->NP(gid[h.n]);
    const int K = q->knoz;
    const bool b64 = x->bits==64;

    auto rd = [&](int a, long i) -> double { return b64 ? ((const double*)x->F)[x->offF[a]+i] : double(((const float*)x->F)[x->offF[a]+i]); };
    auto wr = [&](int a, long i, double v) { if(b64) ((double*)x->F)[x->offF[a]+i] = v; else ((float*)x->F)[x->offF[a]+i] = float(v); };
    auto cell = [&](int s, int k) -> long { return long(s)*q->kmax + k - q->kmin; };

    nhflow_amr::pscope ps(pgc,d,amr->d0);

    if(stage==0)
    {
        // the columns from the device: the state, the wet flags, the sigma coordinates of the cells (sigma_update)
        for(int s : h.cols)
        {
            d->WL.V[s] = rd(NA_WL,s);
            d->eta.V[s] = rd(NA_E0,s);
            q->wet[s] = x->B[x->offB[NB_WET]+s];

            for(int k=0; k<K; ++k)
            {
                const long n = cell(s,k);
                d->U[n] = rd(NA_U,n);
                d->V[n] = rd(NA_V,n);
                d->W[n] = rd(NA_W,n);
                d->UH[n] = rd(NA_UH0,n);
                d->VH[n] = rd(NA_VH0,n);
                d->WH[n] = rd(NA_WH0,n);
                q->ZSP[n] = q->ZP[k+q->marge]*d->WL.V[s] + d->bed.V[s];
            }
        }

        c->pio->discharge_nhflow(q,d,pgc);
        x->riv_uo = q->Uo;
        c->pio->inflow_nhflow(q,d,pgc,d->U,d->V,d->W,d->UH,d->VH,d->WH,d->WL);

        for(int s : h.cols)
        for(int k=0; k<K; ++k)
        {
            const long n = cell(s,k);
            wr(NA_U,n,d->U[n]);
            wr(NA_V,n,d->V[n]);
            wr(NA_W,n,d->W[n]);
            wr(NA_UH0,n,d->UH[n]);
            wr(NA_VH0,n,d->VH[n]);
            wr(NA_WH0,n,d->WH[n]);
        }

        // rkinflow_nhflow: the ghost cells of the stage inputs those of the state
        const int ns = x->si_stages();
        for(int s : h.ghost)
        for(int k=0; k<K; ++k)
        {
            const long n = cell(s,k);
            wr(NA_UH1,n,d->UH[n]);
            wr(NA_VH1,n,d->VH[n]);
            wr(NA_WH1,n,d->WH[n]);

            if(ns>=3)
            {
            wr(NA_UH2,n,d->UH[n]);
            wr(NA_VH2,n,d->VH[n]);
            wr(NA_WH2,n,d->WH[n]);
            }
        }
    }

    else
    {
        // fsfinflow_nhflow on a copy of WL (WLb), eta kept: the ghost level SWLB, SETB of the faces
        slice4 &wl = x->si->WLb;
        for(int s : h.cols)
        {
        wl.V[s] = d->WL.V[s];
        h.te[s] = d->eta.V[s];
        }

        c->pio->fsfinflow_nhflow(q,d,pgc,wl);

        for(int s : h.cols)
        {
        wr(NA_SWLB,s,wl.V[s]);
        wr(NA_SETB,s,d->eta.V[s]);
        d->eta.V[s] = h.te[s];
        }
    }

    ++nhbc;
    thbc += mb_now()-t0;
}

void nhflow_device_mb::push(lexer *p)
{
    filled = false;

    for(size_t n=0; n<dev.size(); ++n)
    {
    dev[n]->push(lx[n],fd[n]);
    dev[n]->si_push(lx[n]);
    dev[n]->riv_uo = lx[n]->Uo;
    }
}

void nhflow_device_mb::pull(lexer *p, bool all)
{
    for(size_t n=0; n<dev.size(); ++n)
    dev[n]->pull(lx[n],fd[n],all);

    // the derived fields of the outputs of the blocks (the native grid: the runner)
    if(all)
    for(size_t n=1; n<dev.size(); ++n)
    {
    nhflow_amr_patch *c = amr->NP(gid[n]);
    nhflow_amr::pscope ps(pgc,fd[n],amr->d0);
    c->pmom->sigma_update(lx[n],fd[n],pgc,fd[n]->WL);
    }
}

// (without the pressure and the derived fields of the outputs)
void nhflow_device_mb::pull_regrid(lexer *p)
{
    for(size_t n=0; n<dev.size(); ++n)
    {
    dev[n]->nopress = true;
    dev[n]->pull(lx[n],fd[n],true);
    dev[n]->nopress = false;
    }

    si_pull(p);
}

// the state of the semi-implicit step of all grids to their CPU objects (the checkpoints)
void nhflow_device_mb::si_pull(lexer *p)
{
    for(size_t n=0; n<dev.size(); ++n)
    dev[n]->si_pull(lx[n]);

    if(lve)
    ev_wpat(false);
    else
    gwpat(false);
}

bool nhflow_device_mb::reduce(double *mx, bool &dry, double &wlmin)
{
    bool fin = true;
    dry = false;
    wlmin = 1.0e20;

    for(int q=0; q<5; ++q)
    mx[q] = 0.0;

    for(size_t n=0; n<dev.size(); ++n)
    {
        double m[5];
        bool dr;
        double wm;
        fin = dev[n]->reduce(m,dr,wm) && fin;
        for(int q=0; q<5; ++q)
        mx[q] = std::max(mx[q],m[q]);
        dry = dry || dr;
        wlmin = std::min(wlmin,wm);
    }

    return fin;
}

void nhflow_device_mb::reduce_queue(lexer *p)
{
    grids([&](int n){ dev[n]->si_reduce(lx[n]); });
}

void nhflow_device_mb::maxima(double &um, double &vm, double &wm, double &hm, double &cadv, double &cvis)
{
    um = vm = wm = hm = 0.0;
    cadv = cvis = 1.0e20;

    for(size_t n=0; n<dev.size(); ++n)
    {
        double a,b,c,h,ca,cv;
        dev[n]->si_maxima(a,b,c,h,ca,cv);
        um = std::max(um,a);
        vm = std::max(vm,b);
        wm = std::max(wm,c);
        hm = std::max(hm,h);
        cadv = std::min(cadv,ca);
        cvis = std::min(cvis,cv);
    }
}

void nhflow_device_mb::cpu_step(lexer *p, fdm_nhf *d, ghostcell *pgc_, nhflow_stage_obj &S)
{
    amr->si_step(p,d,pgc_,amr->mom0,S);
}

// the check mode: every grid against its CPU object, the largest difference of every quantity
void nhflow_device_mb::check(lexer *p, std::vector<std::pair<std::string,double>> &res)
{
    res.clear();

    const bool per = getenv("REEF3D_NHFLOW_DEVICE_CHECK_GRIDS")!=nullptr;

    for(size_t n=0; n<dev.size(); ++n)
    {
        std::vector<std::pair<std::string,double>> r;
        dev[n]->si_check(lx[n],fd[n],r);

        // REEF3D_NHFLOW_DEVICE_CHECK_GRIDS: the largest differences of every grid on its own
        if(per)
        {
        std::ostringstream o;
        o<<"NHFLOW device check, grid "<<n<<" (level "<<glev[n]<<"):";
        for(auto &x : r)
        o<<"  "<<x.first<<" "<<std::setprecision(3)<<x.second;
        std::cout<<o.str()<<std::endl;
        }

        for(auto &x : r)
        {
            bool found = false;
            for(auto &y : res)
            if(y.first==x.first)
            {
            y.second = std::max(y.second,x.second);
            found = true;
            }

            if(!found)
            res.push_back(x);
        }
    }
}

long nhflow_device_mb::cells() const
{
    long c = 0;
    for(size_t n=0; n<lx.size(); ++n)
    c += long(lx[n]->knox)*long(lx[n]->knoy)*long(lx[n]->knoz);
    return c;
}

long nhflow_device_mb::memory_bytes() const
{
    long b = 0;
    for(nhflow_device *x : dev)
    b += x->memory_bytes();
    return b;
}

std::string nhflow_device_mb::name() const
{
    return be!=nullptr ? be->name() : "none";
}

std::string nhflow_device_mb::failure() const
{
    for(nhflow_device *x : dev)
    if(!x->failure().empty())
    return x->failure();
    return "";
}

std::string nhflow_device_mb::info() const
{
    if(ssolves==0)
    return "";

    std::ostringstream s;
    long npt = 0, nlf = 0;
    for(size_t n=0; n<glev.size(); ++n)
    if(glev[n]>0)
    ++npt;
    for(size_t l=1; l<lvf.size(); ++l)
    nlf += lvf[l].n;
    if(batch)
    s<<"launches of the grids in batches: "<<rec.batches<<" dispatches for "<<nlaunch_all()<<" launches; ";
    s<<"multi-block semi-implicit step: "<<dev.size()<<" grids, "<<nfill<<" filled columns, "<<ssolves<<" eta solves of all grids"
     <<(kmg!=nullptr || lve ? "" : " on the host")<<", "<<1000.0*ssolve_t/double(ssolves)<<" ms each";
    if(!kmsg.empty())
    s<<"; "<<kmsg;
    if(kmg!=nullptr)
    {
    s<<": "<<ksolves<<" corrections, "<<(ksolves>0 ? double(kits)/double(ksolves) : 0.0)<<" iterations and "
     <<(ksolves>0 ? 1000.0*kt/double(ksolves) : 0.0)<<" ms each, "<<amr->rsi_kfall<<" solves finished by the host";
    if(kfail>0)
    s<<", "<<kfail<<" failed on the device";
    if(kopen>0)
    s<<", "<<kopen<<" rows coupled to cells around a grid that stand for no grid cell";
    if(ksolves>0)
    {
    const double c = 1000.0/double(ksolves);
    const double nk = double(ksolves+gpasses);
    s<<"; per correction: "<<c*ktp[0]<<" ms rows and residual in, "<<c*ktp[1]<<" ms coarsen, "<<c*ktp[2]<<" ms krylov_gpu ("
     <<double(kmg->krylov_polls())/nk<<" waits, "<<double(kmg->krylov_queued())/nk<<" iterations queued, both kinds of solve), "<<c*ktp[3]<<" ms d out";
    if(kmg->gpu_time()>0.0)
    s<<", "<<1000.0*kmg->gpu_time()/nk<<" ms GPU busy (both)";
    s<<"; first corrections "<<double(kits-kits1)/double(std::max(ksolves-kn1,1L))<<" iterations, later ones "
     <<double(kits1)/double(std::max(kn1,1L))<<"; V-cycles "<<kpre<<"/"<<kpost<<" sweeps, the tail from level "
     <<kmg->tail_level(klev)<<" of "<<klev;
    }
    if(gsolves>0)
    {
    const double c = 1000.0/double(gsolves);
    s<<"; the solves on the GPU alone (from the second on): "<<gsolves<<", "<<double(gpasses)/double(gsolves)<<" passes and "
     <<double(gits)/double(std::max(gpasses,1L))<<" iterations per pass, "<<c*gt<<" ms each: "<<c*gtp[0]<<" ms the rows and the wait, "
     <<c*gtp[1]<<" ms the open water levels, "<<c*gtp[2]<<" ms krylov_gpu, "<<c*gtp[3]<<" ms the update queued, "<<c*gtp[4]
     <<" ms the wait and the wet pattern (on the device; "<<gwdhost<<" passes whose dry islands the host settled); "<<gn<<" own cells, "<<gnb<<" ghost cells of the open water level";
    }
    if(gstate<0 && !gmsg.empty())
    s<<"; the solve on the GPU alone off: "<<gmsg;
    const std::string kp = kmg->profile_report();
    if(!kp.empty())
    s<<"\n  the eta system on the device by kernel (REEFMG_DEVICE_PROFILE):\n"<<kp;
    }
    if(esolves>0)
    {
    const double c = 1.0/double(esolves);
    s<<": all levels on the device, "<<double(epasses)*c<<" passes and "<<double(eits)/double(std::max(epasses,1L))
     <<" iterations per pass (FGMRES, a V-cycle with the patches as its finer levels), "<<1000.0*et*c<<" ms each, the residual at most "
     <<eworst<<" of the stop";
    }
    if(lv_on() && !lve)
    s<<"; the eta solve of the refined grids on the host: "<<emsg;
    if(nvc>0)
    s<<", "<<nvc<<" preconditioner steps on the REEFMG devices of the grids (the V-cycles of all grids, "<<1000.0*tvc/double(nvc)<<" ms each, the rows "<<nvcrows<<" times)";
    if(nhbc>0)
    s<<", "<<nhbc<<" boundary updates of the open faces of blocks on the host, "<<1000.0*thbc/double(nhbc)<<" ms each";
    if(dev[0]->cnh)
    s<<"\nNHFLOW device: "<<dev[0]->nh_info()<<", "<<cr.size()<<" columns around the grids";
    if(npt>0)
    s<<"; refined patches: "<<npt<<" on "<<maxlev<<" level"<<(maxlev>1 ? "s" : "")<<", "<<nlf<<" cells around them, "<<lvm.n<<" coarse faces next to them";
    return s.str();
}
