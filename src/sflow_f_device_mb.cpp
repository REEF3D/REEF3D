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

#include"sflow_f.h"
#include"sflow_device.h"
#include"seastate_sflow.h"
#include"sflow_amr.h"
#include"slice1.h"
#include"slice2.h"
#include"lexer.h"
#include"fdm2D.h"
#include"met_forcing.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"sflow_momentum_SI.h"
#include<iostream>
#include<map>
#include<cmath>
#include<chrono>
#include<cstdlib>

// SFLOW on a device (N 60) on a multi-block grid (G 50 1, DIVEMesh R 20 1): the native grid (block 0, with the ring of
// cells around its faces with an interface) on pdev, every block 1.. on a device of its own (its lexer and fields of
// sflow_amr). As sflow_amr does it on the CPU (stage_begin_run, step_end), the cells around the blocks and the ring of
// the native grid take the state of the cells they stand for before every stage of the explicit step and after the
// step: the interfaces match point to point and the velocities are Cartesian, so this is a copy (fill_level0), on the
// host while the devices wait, of the whole state of the explicit step of the cell. Outside cells are dry and still.

struct sflow_f::device_mb
{
    std::vector<sflow_amr::dev_block> blk;
    std::vector<sflow_device*> dev;             // the device of blk[k]
    struct grp { int d, s; std::vector<long> dq, sq; long at = 0; };   // at: the position of the copies in the list of the target
    std::vector<grp> cp;                        // the copies: target grid, source grid (-1 the native grid, else k)
    struct out { int d; std::vector<long> dq; std::vector<double> eta; };
    std::vector<out> outside;
    long cells = 0;
    // the ring of the native grid: its cells and their neighbours, their velocities and wet flags after the last stage
    // (before the cells are filled: the CPU step takes the face velocities of the ring from them, sflow_momentum_func::
    // face_velocities in the last stage, before sflow_amr::step_end fills the ring)
    std::vector<long> rq;
    std::vector<char> isring;
    std::vector<double> ru, rv;
    std::vector<int> rw;
    // the semi-implicit step: the rows of the eta system of every grid (its own cells: not around it, not the ring)
    std::vector<long> rows0;
    std::vector<std::vector<long>> rows;
    int iter = 0, passes = 0;
    // REEF3D_SFLOW_DEVICE_MBSERIAL=1: the devices waited for one after the other (each starts its work when the host
    // waits for it); REEF3D_SFLOW_DEVICE_MBCG=3: three waits per iteration of the eta solve (the directions of the cells
    // around the grids copied after the update of p)
    bool serial = false;
    int cgw = 2;
    // the semi-implicit step with the GPU alone between the waits (REEF3D_SFLOW_DEVICE_MBGPU, default 1): all grids in one
    // command stream, the copies and the scalars of the eta solve on the device, the iterations of a solve queued at once
    // (as many as the last solve of the pass needed, then two by two); the iterations a solve needed per pass
    bool gres = false;
    std::vector<int> pred;
    bool kept = false;                          // the ring cells of the step kept on the device (mb_cells_keep)
    // the host time of the parts of the step (s), the rounds of waits
    double tfill = 0.0, tedge = 0.0, tlaunch = 0.0, tsolve = 0.0, twd = 0.0, tpull = 0.0, tts = 0.0;
    long rounds = 0, steps = 0, itot = 0;
    long qtot = 0, ptot = 0, wsolve = 0;      // the GPU alone: iterations queued, passes of the solve, waits in the solve
    long wwd = 0;                               // ... waits of the native grid for the wet patterns
    // the outputs of sflow_amr::print without the fields on the host: the cells and areas of its mass per device (0 the
    // native grid, 1.. the blocks, device indices), the gauges (device, cell); gfull: a gauge within two cells of the
    // edge of its grid, the fields every step as before
    std::vector<std::vector<long>> mq;
    std::vector<std::vector<double>> ma;
    std::vector<int> gd, gi, gj;
    bool gfull = false, gedge = false;
    double tout = 0.0;
    long nout = 0;
};

namespace
{
inline long dq_of(const lexer *q, int i, int j) { return long(i-q->imin)*q->jmax + (j-q->jmin); }

double mb_now()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// all devices waited for: all start their work first, then the host waits for each (serial: one after the other)
bool mb_wait(const std::vector<sflow_device*> &D, bool serial)
{
    if(!serial)
    for(auto d : D)
    d->flush();

    bool good = true;
    for(auto d : D)
    good = d->wait() && good;
    return good;
}
}

// the still water depth of the wall faces of a block (as device_walls)
void sflow_f::device_mb_walls(lexer *pp, fdm2D *pb, ghostcell *pgc, sflow_device *d)
{
    slice1 fx(pp);
    slice2 fy(pp);
    for(int ii=pp->imin; ii<pp->imin+pp->imax-1; ++ii)
    for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
    fx(ii,jj) = 0.5*(pb->depth(ii+1,jj)+pb->depth(ii,jj));
    for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
    for(int jj=pp->jmin; jj<pp->jmin+pp->jmax-1; ++jj)
    fy(ii,jj) = 0.5*(pb->depth(ii,jj+1)+pb->depth(ii,jj));
    pgc->gcsl_start1(pp,fx,1);
    pgc->gcsl_start2(pp,fy,1);
    std::vector<double> dx(size_t(pp->imax*pp->jmax),0.0), dy(size_t(pp->imax*pp->jmax),0.0);
    for(long q=0; q<long(pp->imax*pp->jmax); ++q)
    {
    dx[q] = fx.V[q];
    dy[q] = fy.V[q];
    }
    d->set_walls(pp,dx,dy);
}

// sediment transport (S 10, sflow_f_device_sed.cpp): the fields of the blocks to the host at the bed update ...
void sflow_f::device_mb_sed_pull(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(pdmb->kept)
    pdev->mb_cells_kept(pdmb->rq,pdmb->ru,pdmb->rv,pdmb->rw);

    device_mb_pull(p,b,pgc);
}

// ... their new beds to the devices, the wetting and drying of the blocks with them
void sflow_f::device_mb_sed_set(ghostcell *pgc)
{
    reefamr_comms_off guard(pgc);

    for(size_t k=0; k<pdmb->dev.size(); ++k)
    {
        sflow_device *d = pdmb->dev[k];
        d->bed_set(pdmb->blk[k].pp,pdmb->blk[k].b);
        device_mb_walls(pdmb->blk[k].pp,pdmb->blk[k].b,pgc,d);
        d->bed_sweep();
    }
}

void sflow_f::device_mb_ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    std::string why;

    if(pamr==nullptr)
    why = "the multi-block set-up of sflow_amr";

    else
    if(p->X10>0)
    why = "moving bodies (X 10)";

    else
    if(p->P48>0 || p->I45>0)
    why = "checkpoints and restarts (P 48, I 45)";

    if(!why.empty())
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): a multi-block grid (G 50 1) not with "<<why<<" !!!"<<endl;
        pgc->final(true);
    }

    pdmb = new device_mb;
    device_mb &M = *pdmb;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_MBSERIAL"))
    M.serial = atoi(e)!=0;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_MBCG"))
    M.cgw = atoi(e)==3 ? 3 : 2;
    pamr->device_blocks(M.blk);

    // the open faces of the blocks: the edge zones of the i faces (B 522, B 520 methods 3-6) with the semi-implicit step
    for(auto &d : M.blk)
    if(d.open && (!d.why.empty() || !pdev->semi_implicit()))
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): a multi-block grid (G 50 1) with "
            <<(d.why.empty() ? std::string("open faces of the blocks (B 522) and the explicit step (the semi-implicit step A 210 11/12/13 has them)") : d.why)
            <<" is not in yet !!!"<<endl;
        pgc->final(true);
    }

    std::map<int,int> kof;

    {
        reefamr_comms_off guard(pgc);

        for(size_t k=0; k<M.blk.size(); ++k)
        {
            lexer *pp = M.blk[k].pp;
            fdm2D *pb = M.blk[k].b;
            kof[M.blk[k].id] = int(k);

            std::string err;
            sflow_device *d = new sflow_device(pp,pb,err,0,M.blk[k].tlo,M.blk[k].thi);

            if(!d->ok() || !err.empty())
            {
                if(p->mpirank==0)
                cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): block "<<k+1<<": "<<err<<" !!!"<<endl;
                pgc->final(true);
            }

            device_mb_walls(pp,pb,pgc,d);
            d->push(pp,pb);
            M.dev.push_back(d);
            M.cells += long(d->grid_nx())*pp->knoy;
        }
    }

    // the copies, grouped by target and source grid
    std::vector<double> m;
    pamr->device_fillmap(m);
    std::map<std::pair<int,int>,int> gi;
    std::map<int,int> oi;

    auto lex = [&](int g) { return g<0 ? p : M.blk[kof[g]].pp; };
    auto key = [&](int g) { return g<0 ? -1 : kof[g]; };
    auto dvg = [&](int g) { return g<0 ? pdev : M.dev[kof[g]]; };
    // the device's cell of the lexer's cell (i, j) of grid g; -1 in the part of the lexer's grid the device left out
    auto dqd = [&](int g, int i, int j) -> long
    {
        sflow_device *d = dvg(g);
        const int di = d->dev_i(i);
        if(di<-3 || di>d->grid_nx()+2)
        return -1;
        return dq_of(lex(g),i,j) - d->hq(0);
    };
    long lost = 0, ndep = 0;
    double dmax = 0.0;

    for(size_t n=0; n+5<m.size(); n+=6)
    {
        const int g = int(m[n]), di = int(m[n+1]), dj = int(m[n+2]);
        const long dq = dqd(g,di,dj);
        if(dq<0)
        {
            ++lost;
            continue;
        }

        if(m[n+3]<-8.5)
        {
            const int d = key(g);
            if(oi.count(d)==0)
            {
                oi[d] = int(M.outside.size());
                M.outside.push_back(device_mb::out());
                M.outside.back().d = d;
            }
            device_mb::out &o = M.outside[oi[d]];
            o.dq.push_back(dq);
            o.eta.push_back(m[n+4]);
            continue;
        }

        const int gs = int(m[n+3]), si = int(m[n+4]), sj = int(m[n+5]);
        const std::pair<int,int> kk(key(g),key(gs));
        if(gi.count(kk)==0)
        {
            gi[kk] = int(M.cp.size());
            M.cp.push_back(device_mb::grp());
            M.cp.back().d = kk.first;
            M.cp.back().s = kk.second;
        }
        device_mb::grp &c = M.cp[gi[kk]];
        const long sq = dqd(gs,si,sj);
        if(sq<0)
        {
            ++lost;
            continue;
        }
        // the still water depth of the cell around the grid and of the cell it copies (the beds of their nodes)
        {
            fdm2D *bt = g<0 ? b : M.blk[kof[g]].b, *bs = gs<0 ? b : M.blk[kof[gs]].b;
            const double dd = fabs(bt->depth.V[dq_of(lex(g),di,dj)] - bs->depth.V[dq_of(lex(gs),si,sj)]);
            if(dd>1.0e-6)
            {
                ++ndep;
                dmax = std::max(dmax,dd);
            }
        }
        c.dq.push_back(dq);
        c.sq.push_back(sq);
    }

    // the ring of the native grid and the cells next to it
    {
        M.isring.assign(size_t(p->imax*p->jmax),0);
        for(auto &c : M.cp)
        if(c.d<0)
        for(long q : c.dq)
        M.isring[q] = 1;
        for(auto &o : M.outside)
        if(o.d<0)
        for(long q : o.dq)
        M.isring[q] = 1;

        std::vector<char> take(M.isring.size(),0);
        for(long q=0; q<long(M.isring.size()); ++q)
        if(M.isring[q])
        for(long r : {q, q-p->jmax, q+p->jmax, q-1, q+1})
        if(r>=0 && r<long(take.size()))
        take[r] = 1;
        for(long q=0; q<long(take.size()); ++q)
        if(take[q])
        M.rq.push_back(q);
    }

    // the semi-implicit step: the rows of the eta system over all blocks
    if(pdev->semi_implicit())
    {
        auto rows_of = [&](int k, lexer *q, sflow_device *d, std::vector<long> &rl)
        {
            std::vector<char> r(size_t(d->cells()),0);
            for(int ii=0; ii<d->grid_nx(); ++ii)
            for(int jj=0; jj<q->knoy; ++jj)
            {
            const long qd = long(ii+3)*(q->knoy+6) + (jj+3);
            if(q->flagslice4[d->hq(qd)]>0)
            r[qd] = 1;
            }
            for(auto &c : M.cp)
            if(c.d==k)
            for(long qq : c.dq)
            r[qq] = 0;
            for(auto &o : M.outside)
            if(o.d==k)
            for(long qq : o.dq)
            r[qq] = 0;
            d->mb_mask(r);
            rl.clear();
            for(long qq=0; qq<long(r.size()); ++qq)
            if(r[qq])
            rl.push_back(qq);
        };
        rows_of(-1,p,pdev,M.rows0);
        M.rows.resize(M.dev.size());
        for(size_t k=0; k<M.dev.size(); ++k)
        rows_of(int(k),M.blk[k].pp,M.dev[k],M.rows[k]);
    }

    // the semi-implicit step with the GPU alone: the copy lists of every grid, all grids in the command stream of pdev
    if(pdev->semi_implicit())
    {
        M.gres = M.cgw==2 && !M.serial && 1+M.dev.size()<=16;
        if(const char *e=getenv("REEF3D_SFLOW_DEVICE_MBGPU"))
        M.gres = M.gres && atoi(e)!=0;

        if(M.gres)
        {
            std::vector<long> used(1+M.dev.size(),0);
            for(auto &c : M.cp)
            {
                const int k = c.d<0 ? 0 : c.d+1;
                c.at = used[k];
                used[k] += long(c.dq.size());
            }
            for(size_t k=0; k<used.size(); ++k)
            if(used[k]>(k==0 ? pdev : M.dev[k-1])->cells() || (k==0 ? pdev : M.dev[k-1])->cells()>(1L<<24))
            M.gres = false;
        }

        if(M.gres)
        {
            // the copies run side by side on Metal: no copy may read a cell that another one writes
            {
                std::map<int,std::vector<char>> tgt;
                for(auto &c : M.cp)
                {
                    auto &t = tgt[c.d];
                    t.resize(size_t((c.d<0 ? pdev : M.dev[c.d])->cells()),0);
                    for(long q : c.dq)
                    t[q] = 1;
                }
                long both = 0;
                for(auto &c : M.cp)
                if(tgt.count(c.s))
                for(long q : c.sq)
                both += tgt[c.s][q];
                if(both>0)
                {
                    M.gres = false;
                    if(p->mpirank==0)
                    cout<<"SFLOW device: "<<both<<" cells of the copies between the grids are copied from cells that are copied themselves: the step with the host"<<endl;
                }
            }
        }

        if(M.gres)
        {
            for(auto &c : M.cp)
            (c.d<0 ? pdev : M.dev[c.d])->mb_xlist(c.dq,c.sq,c.at);
            for(auto d : M.dev)
            d->mb_share(*pdev);
            // fewer launches in the eta solve (REEF3D_SFLOW_DEVICE_MBFUSE=0: as 0062)
            bool fuse = true;
            if(const char *e=getenv("REEF3D_SFLOW_DEVICE_MBFUSE"))
            fuse = atoi(e)!=0;
            pdev->mb_fuse(fuse);
            for(auto d : M.dev)
            d->mb_fuse(fuse);
            M.pred.assign(std::max(pdev->si_wdmax(),1),6);
        }
    }

    // the outputs of sflow_amr::print without the fields on the host
    {
        std::vector<long> q0;
        std::vector<double> a0;
        std::vector<int> bid;
        std::vector<std::vector<long>> qb;
        std::vector<std::vector<double>> ab;
        pamr->device_mass_cells(p,q0,a0,bid,qb,ab);
        M.mq.assign(1+M.dev.size(),std::vector<long>());
        M.ma.assign(1+M.dev.size(),std::vector<double>());
        M.mq[0] = q0;
        M.ma[0] = a0;
        for(size_t n=0; n<bid.size(); ++n)
        {
            const int k = kof[bid[n]];
            for(size_t m=0; m<qb[n].size(); ++m)
            {
                const long qd = qb[n][m] - M.dev[k]->hq(0);
                if(qd>=0 && qd<M.dev[k]->cells())
                {
                    M.mq[k+1].push_back(qd);
                    M.ma[k+1].push_back(ab[n][m]);
                }
            }
        }
        // REEF3D_SFLOW_DEVICE_MBFULL=1: the fields of all grids on the host in every step, as before (the comparison)
        if(const char *e=getenv("REEF3D_SFLOW_DEVICE_MBFULL"))
        M.gfull = atoi(e)!=0;
        // the block order of the sum of sflow_amr::mass: lev[0], as M.blk (device_blocks)
        std::vector<int> g, gi, gj;
        pamr->device_gauges(p,g,gi,gj);
        for(size_t n=0; n<g.size(); ++n)
        {
            if(g[n]<-1)
            continue;
            sflow_device *d = g[n]<0 ? pdev : M.dev[kof[g[n]]];
            const int i = d->dev_i(gi[n]), j = gj[n];
            const int ny = int(d->cells()/(d->grid_nx()+6)) - 6;
            if(i<2 || i>d->grid_nx()-3 || j<2 || j>ny-3)
            M.gedge = true;
            M.gd.push_back(g[n]<0 ? 0 : 1+kof[g[n]]);
            M.gi.push_back(i);
            M.gj.push_back(j);
        }
    }

    if(p->mpirank==0)
    {
        long nc=0;
        for(auto &c : M.cp) nc += long(c.dq.size());
        long no=0;
        for(auto &o : M.outside) no += long(o.dq.size());
        int ne = 0;
        for(auto &d : M.blk)
        ne += (d.tlo>0) + (d.thi>0);
        cout<<"SFLOW device: multi-block grid, "<<M.blk.size()<<" blocks 1.. on devices of their own ("<<M.cells<<" cells), "
            <<nc<<" cells copied before every stage, "<<no<<" outside";
        if(ne>0)
        cout<<", "<<ne<<" open faces (B 522)";
        cout<<endl;
        if(pdev->semi_implicit())
        cout<<"SFLOW device: the step of all grids "<<(M.gres ? "in one command stream, the copies and the eta solve on the device between the waits (REEF3D_SFLOW_DEVICE_MBGPU=0: with the host)"
                                                       : "with the host between the iterations of the eta solve and for the copies")<<endl;
        if(lost>0)
        cout<<"!!! SFLOW device: "<<lost<<" cells of the fills beyond the open faces of the blocks left out !!!"<<endl;
        // the CPU carries the water column of such a cell from the cell it copies and the still water depth of its own
        // grid; the device the level and its own depth: they differ there (the beds of the interface nodes in the
        // blocks of the grid file should be the same)
        if(ndep>0)
        cout<<"!!! SFLOW device: "<<ndep<<" cells around the blocks have another still water depth than the cells they copy (up to "
            <<dmax<<" m): the nodes of the interfaces have different beds in the blocks of the grid; the device and the CPU differ there !!!"<<endl;
    }
}

// the copies with all devices waited for; false if one failed.  last: after the last stage, the ring as the native
// grid computed it first
bool sflow_f::device_mb_fill(bool last)
{
    device_mb &M = *pdmb;
    std::vector<sflow_device*> D(1,pdev);
    D.insert(D.end(),M.dev.begin(),M.dev.end());
    bool good = mb_wait(D,M.serial);
    ++M.rounds;

    if(last)
    pdev->mb_cells(M.rq,M.ru,M.rv,M.rw);

    auto dv = [&](int k) { return k<0 ? pdev : M.dev[k]; };

    for(auto &c : M.cp)
    dv(c.d)->mb_copy(*dv(c.s),c.dq,c.sq);

    for(auto &o : M.outside)
    dv(o.d)->mb_outside(o.dq,o.eta);

    return good;
}

// the explicit step on all grids (sflow_momentum_RK3::start with sflow_amr::stage_begin_run, step_end): the stages of
// all grids from the filled stage input; the blocks end their step, the cells around the grids are filled with it, the
// native grid ends its step (its wetting and drying sweep after the blocks', as sflow_f::start after step_end)
void sflow_f::device_mb_step(lexer *p)
{
    device_mb &M = *pdmb;
    pamr->device_follow(p);

    pdev->step_begin(p);
    for(size_t k=0; k<M.dev.size(); ++k)
    M.dev[k]->step_begin(M.blk[k].pp);

    for(int s=0; s<pdev->rk_stages(); ++s)
    {
        device_mb_fill();

        pdev->step_stage(s);
        for(auto d : M.dev)
        d->step_stage(s);
    }

    for(auto d : M.dev)
    d->step_finish();

    device_mb_fill(true);

    pdev->step_finish();
}

// the time step over all grids (sflow_amr::timestep: the wet cells of the blocks, the CFL number of the native grid)
bool sflow_f::device_mb_timestep(lexer *p, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    bool good = true;
    double sg = 0.0;

    {
        reefamr_comms_off guard(pgc);
        for(size_t k=0; k<M.dev.size(); ++k)
        {
            lexer *pp = M.blk[k].pp;
            const double dt = pp->dt;
            good = M.dev[k]->timestep(pp,pgc) && good;
            pp->dt = dt;
            sg = std::max(sg,M.dev[k]->cfl_sigma());
        }
    }

    if(sg>0.0 && p->N48>=1)
    p->dt = std::min(p->dt,p->N47*2.0/sg);

    return good;
}

// the fields of the blocks for the outputs of sflow_amr::print (gauges, mass, grids), with the ghost cells of the level;
// the face velocities of the ring of the native grid as the CPU step leaves them (from the cells before they were filled)
void sflow_f::device_mb_pull(lexer *p, fdm2D *b, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    const double t0 = mb_now();
    struct add_on_exit { double &t; double t0; ~add_on_exit() { t += mb_now()-t0; } } ae{M.tpull,t0};

    if(M.ru.size()==M.rq.size())
    {
        std::vector<double> U(M.isring.size(),0.0), V(M.isring.size(),0.0);
        std::vector<int> W(M.isring.size(),0);
        for(size_t m=0; m<M.rq.size(); ++m)
        {
            U[M.rq[m]] = M.ru[m];
            V[M.rq[m]] = M.rv[m];
            W[M.rq[m]] = M.rw[m];
        }
        const int nj = p->jmax;
        const int ie = p->knox - p->ulast;
        const int je = p->knoy - p->vlast;
        for(int ii=0; ii<p->knox; ++ii)
        for(int jj=0; jj<p->knoy; ++jj)
        {
            const long q = dq_of(p,ii,jj);
            if(ii<ie && p->flagslice1[q]>0 && (M.isring[q] || M.isring[q+nj]))
            b->P.V[q] = (W[q]==1 && W[q+nj]==1) ? 0.5*(U[q] + U[q+nj]) : 0.0;
            if(jj<je && p->flagslice2[q]>0 && (M.isring[q] || M.isring[q+1]))
            b->Q.V[q] = (W[q]==1 && W[q+1]==1) ? 0.5*(V[q] + V[q+1]) : 0.0;
        }
    }

    reefamr_comms_off guard(pgc);

    for(size_t k=0; k<M.dev.size(); ++k)
    {
        lexer *pp = M.blk[k].pp;
        fdm2D *pb = M.blk[k].b;
        M.dev[k]->pull(pp,pb);

        const int gcval_eta = 50 + p->F50;
        pgc->gcsl_start4Vint(pp,pp->wet,50);
        pgc->gcsl_start4(pp,pb->eta,gcval_eta);
        pgc->gcsl_start4(pp,pb->WL,gcval_eta);
        pgc->gcsl_start4(pp,pb->hp,gcval_eta);
    }
}

// the mass of the log of sflow_amr::print from the devices
void sflow_f::device_mb_mass()
{
    device_mb &M = *pdmb;
    std::vector<sflow_device*> D(1,pdev);
    D.insert(D.end(),M.dev.begin(),M.dev.end());
    mb_wait(D,M.serial);

    double m = 0.0;
    for(size_t d=0; d<D.size(); ++d)
    m += D[d]->mb_mass(M.mq[d],M.ma[d]);
    pamr->device_mass(m);
}

// a step without the fields on the host: the mass of the log of sflow_amr::print from the devices, the cells around the
// gauges (the outputs read only those); false if a gauge needs the fields of the whole grid
bool sflow_f::device_mb_outputs(lexer *p, fdm2D *b, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    if(M.gfull || M.gedge)
    return false;

    const double t0 = mb_now();
    device_mb_mass();

    for(size_t n=0; n<M.gd.size(); ++n)
    {
        const int d = M.gd[n];
        if(d==0)
        pdev->pull_box(p,b,M.gi[n]-2,M.gi[n]+2,M.gj[n]-2,M.gj[n]+2);
        else
        M.dev[d-1]->pull_box(M.blk[d-1].pp,M.blk[d-1].b,M.gi[n]-2,M.gi[n]+2,M.gj[n]-2,M.gj[n]+2);
    }

    M.tout += mb_now()-t0;
    ++M.nout;
    return true;
}

bool sflow_f::device_mb_gauges_full() const
{
    return pdmb->gfull || pdmb->gedge;
}

// W 200: the wind stress and the air pressure gradient of the blocks at the start of the step (their met_forcing, at the
// time of their lexer, which follows the native one: device_follow)
// REEF3D::SEASTATE (A 750 2): the wave fields of the blocks (seastate_sflow::attach) to their devices
void sflow_f::device_mb_waves_set(lexer *p, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    for(size_t k=0; k<M.dev.size(); ++k)
    M.dev[k]->waves_set(M.blk[k].pp,M.blk[k].b);
}

void sflow_f::device_mb_waves_step(lexer *p, double r)
{
    device_mb &M = *pdmb;
    for(size_t k=0; k<M.dev.size(); ++k)
    M.dev[k]->waves_step(r);
}

void sflow_f::device_mb_met(lexer *p, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    pamr->device_follow(p);
    reefamr_comms_off guard(pgc);
    for(size_t k=0; k<M.dev.size(); ++k)
    {
        lexer *pp = M.blk[k].pp;
        fdm2D *pb = M.blk[k].b;
        if(pb->met==nullptr || !M.dev[k]->met_forcing_on())
        continue;
        if(M.dev[k]->met_on_device())
        M.dev[k]->met_step(pp);
        else
        {
        pb->met->update(pp,pgc);
        M.dev[k]->met_set(pp,pb);
        }
    }
}

// the maxima of the run (P 112, P 115) on the devices of the blocks: after a step, and to sflow_amr when the host writes them
bool sflow_f::device_mb_max_active() const
{
    for(auto *d : pdmb->dev)
    if(!d->max_active())
    return false;
    return true;
}

void sflow_f::device_mb_max_step(lexer *p, bool start)
{
    for(auto *d : pdmb->dev)
    d->max_step(p->simtime,MIN(p->dt_old,p->simtime-p->P113),start,p->P114,p->y_dir);
}

void sflow_f::device_mb_max_pull()
{
    device_mb &M = *pdmb;
    for(size_t k=0; k<M.dev.size(); ++k)
    {
        const int id = M.blk[k].id;
        M.dev[k]->max_pull([this,id](long q, const double *v) { pamr->max_set(id,q,v); });
    }
}

// the reductions of the time step of the blocks start with the native grid's (sflow_f: before pdev->si_timestep)
void sflow_f::device_mb_ts_launch()
{
    device_mb &M = *pdmb;
    for(auto d : M.dev)
    d->si_timestep_launch();
    pdev->si_timestep_launch();
    if(!M.serial)
    {
        for(auto d : M.dev)
        d->flush();
        pdev->flush();
    }
}

void sflow_f::device_mb_end(lexer *p)
{
    device_mb &M = *pdmb;
    long nl=0, nw=0;
    for(auto d : M.dev)
    {
        nl += d->launches();
        nw += d->syncs();
    }

    if(p->mpirank==0)
    {
    cout<<"SFLOW device: the blocks 1.. "<<nl<<" launches, "<<nw<<" waits"<<endl;

    // the time the device of every grid was busy (the command buffers from start to end), per step: the work of the
    // grids without the waits of the host
    if(M.steps>0)
    {
    const double st = double(M.steps);
    cout<<"SFLOW device: busy ms per step, native grid "<<1000.0*pdev->busy_time()/st;
    for(size_t k=0; k<M.dev.size(); ++k)
    cout<<", block "<<k+1<<" "<<1000.0*M.dev[k]->busy_time()/st;
    cout<<endl;
    }

    // the kernel profile of every block (REEF3D_SFLOW_DEVICE_PROFILE; the native grid's is printed with its device)
    for(size_t k=0; k<M.dev.size(); ++k)
    {
    const std::string s = M.dev[k]->profile(int(M.steps));
    if(!s.empty())
    cout<<"block "<<k+1<<": "<<s;
    }
    if(M.steps>0)
    {
    const double st = double(M.steps);
    cout<<"SFLOW device: multi-block step, host ms per step ("<<(M.serial ? "serial waits" : "all devices start, then the waits")
        <<", "<<M.cgw<<" waits per iteration of the eta solve): fills "<<1000.0*M.tfill/st<<", open faces "<<1000.0*M.tedge/st
        <<", launches "<<1000.0*M.tlaunch/st<<", eta solve "<<1000.0*M.tsolve/st<<" (wet/dry patterns "<<1000.0*M.twd/st
        <<"), fields to the host "<<1000.0*M.tpull/st<<" (mass and gauges from the devices in "<<M.nout<<" steps, "
        <<(M.nout>0 ? 1000.0*M.tout/double(M.nout) : 0.0)<<" ms each), time step "<<1000.0*M.tts/st<<"; "<<double(M.rounds)/st<<" rounds of waits, "
        <<double(M.itot)/st<<" iterations per step"<<endl;
    if(M.gres)
    cout<<"SFLOW device: the eta solve on the GPU alone, per step: "<<double(M.ptot)/st<<" passes (wetting and drying), "
        <<double(M.qtot)/st<<" iterations queued for "<<double(M.itot)/st<<" needed, "<<double(M.wsolve)/st<<" waits in the solve, "
        <<double(M.wwd)/st<<" waits for the wet patterns"<<endl;
    }
    }
}

// the arrays a (numbers) and ab (bytes) of the cells around the grids and the ring from the cells they stand for, with all
// devices waited for; false if one failed
bool sflow_f::device_mb_fill_arrays(const std::vector<int> &a, const std::vector<int> &ab)
{
    device_mb &M = *pdmb;

    // the GPU alone: the copies queued in the stream of all grids, no wait
    if(M.gres)
    {
        const double t0 = mb_now();
        for(auto &c : M.cp)
        (c.d<0 ? pdev : M.dev[c.d])->mb_xcopy(*(c.s<0 ? pdev : M.dev[c.s]),a,ab,c.at,long(c.dq.size()));
        M.tfill += mb_now()-t0;
        return true;
    }

    std::vector<sflow_device*> D(1,pdev);
    D.insert(D.end(),M.dev.begin(),M.dev.end());
    const double t0 = mb_now();
    bool good = mb_wait(D,M.serial);
    ++M.rounds;

    auto dv = [&](int k) { return k<0 ? pdev : M.dev[k]; };

    for(auto &c : M.cp)
    dv(c.d)->mb_copy_arrays(*dv(c.s),a,ab,c.dq,c.sq);

    M.tfill += mb_now()-t0;
    return good;
}

// The semi-implicit step on all grids (sflow_amr::si_step): the parts of the step on every grid, between them the cells
// around the grids take the values of the cells they stand for (the state of t^n, the stage velocities and momenta of the
// predictor, the predictor), one eta system over all grids (device_mb_si_solve), the faces and the cells of t^n+1; the
// blocks end their step (the sweep), the cells around the grids are filled with it, the native grid ends its step
void sflow_f::device_mb_si_step(lexer *p, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    const double ts0 = mb_now(), tf0 = M.tfill, tv0 = M.tsolve, te0 = M.tedge;
    ++M.steps;
    pamr->device_follow(p);

    static const std::vector<int> st = {SFA_ETA0,SFA_ETA1,SFA_ETA2,SFA_EL0,SFA_EL1,SFA_EL2,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SIA_WLO};
    static const std::vector<int> wb = {SFA_WET0,SFA_WET1};
    static const std::vector<int> none;

    // the GPU alone: the open faces first, without a wait (below); the copies only change the cells around the grids,
    // the host reads and sets the cells along the open faces, which no launch since the wait of the last time step touches
    if(!M.gres)
    device_mb_fill_arrays(st,wb);

    // the open faces of the blocks (B 522): the boundary faces of the step from the cells along them, as the native
    // grid's (sflow_momentum_SI::device_edges; sflow_amr::si_step: bc_setup of every grid in si_begin)
    {
        const double t0 = mb_now();
        reefamr_comms_off guard(pgc);
        for(size_t k=0; k<M.dev.size(); ++k)
        if(M.blk[k].open && M.blk[k].psim!=nullptr)
        M.blk[k].psim->device_edges(M.blk[k].pp,M.blk[k].b,pgc,M.dev[k]);
        M.tedge += mb_now()-t0;
    }

    if(M.gres)
    device_mb_fill_arrays(st,wb);

    pdev->si_begin(p);
    for(size_t k=0; k<M.dev.size(); ++k)
    M.dev[k]->si_begin(M.blk[k].pp);

    const int srk = pdev->si_stages();
    const int us[3] = {SFA_UH0,SIA_UHA,SIA_UHB}, vs[3] = {SFA_VH0,SIA_VHA,SIA_VHB};

    // the stage velocities and momenta around the grids after the grids set their ghost cells (the walls), before the
    // fluxes (sflow_amr::si_step: si_stage_vel, the fill, si_stage_rhs)
    for(int s=0; s<srk; ++s)
    {
        if(srk>1)
        {
            pdev->si_stage_a(s);
            pdev->si_stage_g(s);
            for(auto d : M.dev)
            {
            d->si_stage_a(s);
            d->si_stage_g(s);
            }
        }

        device_mb_fill_arrays({SFA_U,SFA_V,us[s],vs[s]},none);

        if(srk>1)
        {
            pdev->si_stage_f(s);
            for(auto d : M.dev)
            d->si_stage_f(s);
        }
        else
        {
            pdev->si_stage_b(s);
            for(auto d : M.dev)
            d->si_stage_b(s);
        }
    }

    device_mb_fill_arrays({SFA_UH1,SFA_VH1},none);

    pdev->si_assemble();
    for(auto d : M.dev)
    d->si_assemble();

    device_mb_si_solve();

    pdev->si_end();
    for(auto d : M.dev)
    d->si_end();

    for(auto d : M.dev)
    d->si_sweep();

    // the face velocities of the ring as the CPU step leaves them (sflow_momentum_SI::cell_update before the fill); the GPU
    // alone: kept on the device, read after the wait of the time step (device_mb_si_timestep)
    if(M.gres)
    {
        pdev->mb_cells_keep();
        M.kept = true;
    }
    else
    {
        if(!M.serial)
        for(auto d : M.dev)
        d->flush();
        pdev->wait();
        pdev->mb_cells(M.rq,M.ru,M.rv,M.rw);
    }

    device_mb_fill_arrays(st,wb);

    // the sweep of the native grid takes the cells of its ring as the sweep of their block has left them, as
    // sflow_eta::depth_update in the main loop after the fill of the ring (sflow_amr::si_step): a cell the front has just
    // reached holds no water yet, it dries again there and shows the film of A 244 in the fields (the sediment reads them)
    for(auto &c : M.cp)
    if(c.d<0 && c.s>=0)
    {
        if(M.gres)
        pdev->mb_xcopy_swept(*M.dev[c.s],c.at,long(c.dq.size()));
        else
        pdev->mb_copy_swept(*M.dev[c.s],c.dq,c.sq);
    }

    pdev->bed_here();
    pdev->si_sweep();

    // the host time of the step without the fills, the open faces and the solve: the launches
    M.tlaunch += (mb_now()-ts0) - (M.tfill-tf0) - (M.tsolve-tv0) - (M.tedge-te0);
}

// A 233 1: the eta solve over all grids from the level extrapolated from the last two steps, when every grid has its
// start value (si_begin); the cells around the grids and the ring from the cells they stand for. Otherwise all from zero
bool sflow_f::device_mb_si_guess(const std::vector<sflow_device*> &D)
{
    bool guess = true;
    for(auto d : D)
    guess = guess && d->si_guess();

    if(!guess)
    {
        for(auto d : D)
        d->si_guess_off();
        return false;
    }

    device_mb_fill_arrays({SIA_D},{});
    return true;
}

// one eta system over all grids (reefamr::rsi_solve): CG on the increment of the level of the rows of all grids, the
// scalars summed over the devices, the directions of the cells around a grid from the grids that hold them before every
// matrix-vector product, the V-cycle of every grid with the cells around it out of the vectors (additive Schwarz); the
// wetting and drying iteration (A 229) over all grids, until the pattern of no row changes
void sflow_f::device_mb_si_solve()
{
    device_mb &M = *pdmb;
    if(M.gres)
    {
        device_mb_si_solve_gpu();
        return;
    }
    const double t00 = mb_now(), tf00 = M.tfill;
    std::vector<sflow_device*> D(1,pdev);
    for(auto d : M.dev)
    D.push_back(d);

    auto wait_all = [&]() { ++M.rounds; return mb_wait(D,M.serial); };
    auto sum = [&](int k) { double s=0.0; for(auto d : D) s += d->mb_sc(k); return s; };
    auto set = [&](int k, double v) { for(auto d : D) d->mb_sc_set(k,v); };
    auto dv = [&](int k) { return k<0 ? pdev : M.dev[k]; };

    // the direction of the cells around the grids, p = z + beta p of the cells they stand for, from the host before
    // the devices update p on their rows (M.cgw 2: two waits per iteration)
    auto fill_pp = [&](int col, int slot)
    {
        for(auto &c : M.cp)
        dv(c.d)->mb_fill_pp(*dv(c.s),c.dq,c.sq,col,slot);
    };

    const int wdmax = pdev->si_wdmax();
    const double tol = pdev->si_tol();
    const int maxit = 200;
    double r00 = -1.0;
    M.iter = 0;
    M.passes = 0;

    const bool guess = device_mb_si_guess(D);

    for(int pass=0; pass<wdmax; ++pass)
    {
        int cur = 2;

        for(auto d : D)
        {
        d->mb_si_rows(pass>0 ? 1 : 0);
        d->mb_prec_dot(cur);
        }

        wait_all();
        double rz = sum(cur), rr = sum(1);

        // A 233 1: the tolerance relative to the residual of the zero start (sc 19 of the grids)
        if(r00<0.0)
        r00 = (guess && sum(19)>0.0) ? sum(19) : rr;

        set(cur,rz);

        if(M.cgw==2)
        {
            fill_pp(1,cur);
            for(auto d : D)
            d->mb_pupd_rows(1,cur);
        }
        else
        for(auto d : D)
        d->mb_pupd(1,cur);

        int it = 0;
        while(it<maxit && r00>0.0 && rr>tol*tol*r00 && std::isfinite(rr))
        {
            if(M.cgw==3)
            device_mb_fill_arrays({SIA_PP},{});

            for(auto d : D)
            d->mb_ap_dot();

            wait_all();
            set(0,sum(0));

            for(auto d : D)
            {
            d->mb_xr(cur);
            d->mb_prec_dot(5-cur);
            }

            wait_all();
            set(5-cur,sum(5-cur));
            rr = sum(1);

            if(M.cgw==2)
            {
                fill_pp(0,cur);
                for(auto d : D)
                d->mb_pupd_rows(0,cur);
            }
            else
            for(auto d : D)
            d->mb_pupd(0,cur);

            cur = 5-cur;
            ++it;
        }

        M.iter += it;
        ++M.passes;

        // the increments of the cells around the grids and the ring from the cells they stand for
        device_mb_fill_arrays({SIA_D},{});

        if(wdmax==1)
        break;

        // the new wet pattern on all grids: all start, then the host waits for each
        const double tw = mb_now();
        long change = 0;
        for(auto d : D)
        d->mb_wd_begin();
        if(!M.serial)
        for(auto d : D)
        d->flush();
        pdev->mb_wd_end();
        change += pdev->mb_changed(M.rows0);
        for(size_t k=0; k<M.dev.size(); ++k)
        {
        M.dev[k]->mb_wd_end();
        change += M.dev[k]->mb_changed(M.rows[k]);
        }
        M.twd += mb_now()-tw;

        if(change==0)
        break;
    }

    pdev->mb_set_counts(M.iter,M.passes);
    M.itot += M.iter;
    M.tsolve += (mb_now()-t00) - (M.tfill-tf00);
}

// the eta system over all grids with the GPU alone between the waits (M.gres): the same conjugate gradients as
// device_mb_si_solve, the scalars summed over the grids on the device (mb_xsum), the directions of the cells around the
// grids copied on the device (mb_xfill_pp); the iterations of a solve queued at once, as many as the last solve of this pass
// of the wetting and drying iteration needed, the device stops changing x and r once converged (sil_xr with ctol); then
// one wait, and two more iterations at a time until converged; the wet pattern as before (a wait per pass)
void sflow_f::device_mb_si_solve_gpu()
{
    device_mb &M = *pdmb;
    const double t00 = mb_now(), tf00 = M.tfill;
    std::vector<sflow_device*> D(1,pdev);
    for(auto d : M.dev)
    D.push_back(d);

    auto wait_all = [&]() { ++M.rounds; return pdev->wait(); };
    auto dv = [&](int k) { return k<0 ? pdev : M.dev[k]; };

    const int wdmax = pdev->si_wdmax();
    const double tol = pdev->si_tol();
    const double ctol = tol*tol;
    const int maxit = 200;
    double r00 = -1.0;
    M.iter = 0;
    M.passes = 0;

    const bool guess = device_mb_si_guess(D);

    for(int pass=0; pass<wdmax; ++pass)
    {
        int cur = 2;

        for(auto d : D)
        {
        d->mb_si_rows(pass>0 ? 1 : 0);
        d->mb_prec_dot(cur);
        }

        sflow_device::mb_xsum(D,cur,1);
        // A 233 1: the residual of the zero start over all grids (sc 19, for mb_cgini)
        if(pass==0 && guess)
        sflow_device::mb_xsum(D,19,-1);

        for(auto d : D)
        d->mb_cgini(r00);

        for(auto &c : M.cp)
        dv(c.d)->mb_xfill_pp(*dv(c.s),c.at,long(c.dq.size()),1,cur);
        for(auto d : D)
        d->mb_pupd_rows(1,cur);

        auto iter = [&]()
        {
            for(auto d : D)
            d->mb_ap_dot();
            sflow_device::mb_xsum(D,0,-1);

            for(auto d : D)
            {
            d->mb_xr_tol(cur,ctol);
            d->mb_prec_dot(5-cur);
            }
            sflow_device::mb_xsum(D,5-cur,1);

            for(auto &c : M.cp)
            dv(c.d)->mb_xfill_pp(*dv(c.s),c.at,long(c.dq.size()),0,cur);
            for(auto d : D)
            d->mb_pupd_rows(0,cur);

            cur = 5-cur;
        };

        const int pk = std::min(pass,int(M.pred.size())-1);
        int queued = 0;
        for(int k=0; k<M.pred[pk]; ++k, ++queued)
        iter();

        int used = 0;
        for(;;)
        {
            ++M.wsolve;
            const bool good = wait_all();
            const double rr = pdev->mb_sc(1), r0 = pdev->mb_sc(6);
            used = int(pdev->mb_sc(8)+0.5);

            if(!good || !(rr>ctol*r0) || queued>=maxit || !std::isfinite(rr))
            {
                if(r00<0.0)
                r00 = r0;
                break;
            }

            iter();
            iter();
            queued += 2;
        }

        M.pred[pk] = std::max(used,1);
        M.iter += used;
        M.qtot += queued;
        ++M.ptot;
        ++M.passes;

        // the increments of the cells around the grids and the ring from the cells they stand for
        device_mb_fill_arrays({SIA_D},{});

        if(wdmax==1)
        break;

        // the new wet pattern on all grids (the host waits)
        const double tw = mb_now();
        const long s0 = pdev->syncs();
        long change = 0;
        for(auto d : D)
        d->mb_wd_begin();
        pdev->mb_wd_end();
        change += pdev->mb_changed(M.rows0);
        for(size_t k=0; k<M.dev.size(); ++k)
        {
        M.dev[k]->mb_wd_end();
        change += M.dev[k]->mb_changed(M.rows[k]);
        }
        M.wwd += pdev->syncs() - s0;
        M.twd += mb_now()-tw;

        if(change==0)
        break;
    }

    pdev->mb_set_counts(M.iter,M.passes);
    M.itot += M.iter;
    M.tsolve += (mb_now()-t00) - (M.tfill-tf00);
}

// the time step of the semi-implicit step over all grids (sflow_amr::si_timestep)
bool sflow_f::device_mb_si_timestep(lexer *p, ghostcell *pgc)
{
    device_mb &M = *pdmb;
    struct add_on_exit { double &t; double t0; ~add_on_exit() { t += mb_now()-t0; } } ae{M.tts,mb_now()};
    bool good = true;
    reefamr_comms_off guard(pgc);

    // the ring cells kept in the step (the wait of the native grid's time step has passed)
    if(M.kept)
    {
        pdev->mb_cells_kept(M.rq,M.ru,M.rv,M.rw);
        M.kept = false;
    }

    for(size_t k=0; k<M.dev.size(); ++k)
    {
        lexer *pp = M.blk[k].pp;
        const double dt = pp->dt, dto = pp->dt_old;
        good = M.dev[k]->si_timestep(pp,pgc) && good;
        if(p->N48>=1)
        p->dt = std::min(p->dt,pp->dt);
        pp->dt = dt;
        pp->dt_old = dto;
    }

    return good;
}
