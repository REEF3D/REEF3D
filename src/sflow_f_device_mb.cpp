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

#include"sflow_f.h"
#include"sflow_device.h"
#include"sflow_amr.h"
#include"slice1.h"
#include"slice2.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<iostream>
#include<map>

// SFLOW on a device (A 270) on a multi-block grid (G 50 1, DIVEMesh R 20 1): the native grid (block 0, with the ring of
// cells around its faces with an interface) on pdev, every block 1.. on a device of its own (its lexer and fields of
// sflow_amr). As sflow_amr does it on the CPU (stage_begin_run, step_end), the cells around the blocks and the ring of
// the native grid take the state of the cells they stand for before every stage of the explicit step and after the
// step: the interfaces match point to point and the velocities are Cartesian, so this is a copy (fill_level0), on the
// host while the devices wait, of the whole state of the explicit step of the cell. Outside cells are dry and still.

struct sflow_f::device_mb
{
    std::vector<sflow_amr::dev_block> blk;
    std::vector<sflow_device*> dev;             // the device of blk[k]
    struct grp { int d, s; std::vector<long> dq, sq; };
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
};

namespace
{
inline long dq_of(const lexer *q, int i, int j) { return long(i-q->imin)*q->jmax + (j-q->jmin); }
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
        cout<<"!!! SFLOW on a device (A 270 "<<p->A270<<"): a multi-block grid (G 50 1) not with "<<why<<" !!!"<<endl;
        pgc->final(true);
    }

    pdmb = new device_mb;
    device_mb &M = *pdmb;
    pamr->device_blocks(M.blk);

    for(auto &d : M.blk)
    if(d.open)
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW on a device (A 270 "<<p->A270<<"): a multi-block grid (G 50 1) with open faces or zones of the blocks (G 54, B 522) is not in yet !!!"<<endl;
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
            sflow_device *d = new sflow_device(pp,pb,err,0);

            if(!d->ok() || !err.empty())
            {
                if(p->mpirank==0)
                cout<<"!!! SFLOW on a device (A 270 "<<p->A270<<"): block "<<k+1<<": "<<err<<" !!!"<<endl;
                pgc->final(true);
            }

            // the still water depth of the wall faces (as device_ini)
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

            d->push(pp,pb);
            M.dev.push_back(d);
            M.cells += long(pp->knox)*pp->knoy;
        }
    }

    // the copies, grouped by target and source grid
    std::vector<double> m;
    pamr->device_fillmap(m);
    std::map<std::pair<int,int>,int> gi;
    std::map<int,int> oi;

    auto lex = [&](int g) { return g<0 ? p : M.blk[kof[g]].pp; };
    auto key = [&](int g) { return g<0 ? -1 : kof[g]; };

    for(size_t n=0; n+5<m.size(); n+=6)
    {
        const int g = int(m[n]), di = int(m[n+1]), dj = int(m[n+2]);
        const long dq = dq_of(lex(g),di,dj);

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
        c.dq.push_back(dq);
        c.sq.push_back(dq_of(lex(gs),si,sj));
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

    if(p->mpirank==0)
    {
        long nc=0;
        for(auto &c : M.cp) nc += long(c.dq.size());
        long no=0;
        for(auto &o : M.outside) no += long(o.dq.size());
        cout<<"SFLOW device: multi-block grid, "<<M.blk.size()<<" blocks 1.. on devices of their own ("<<M.cells<<" cells), "
            <<nc<<" cells copied before every stage, "<<no<<" outside"<<endl;
    }
}

// the copies with all devices waited for; false if one failed.  last: after the last stage, the ring as the native
// grid computed it first
bool sflow_f::device_mb_fill(bool last)
{
    device_mb &M = *pdmb;
    bool good = pdev->wait();

    for(auto d : M.dev)
    good = d->wait() && good;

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
    cout<<"SFLOW device: the blocks 1.. "<<nl<<" launches, "<<nw<<" waits"<<endl;
}
