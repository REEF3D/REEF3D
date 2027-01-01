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

#include"pic_f.h"
#include"pic_f_amr.h"
#include"cfd_amr.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"ckpt_pack.h"
#include<algorithm>
#include<cstring>

// The particles in the checkpoints (P 48, I 45; driver_ckpt.cpp).  The fields of PIC (the velocity of the water
// extended into the air, the marks, the pockets) are with those of the grid in the registry.  Here: the counters,
// the time levels of the one-step scheme (N 40 5), the water balance of the flume (the same on all ranks), and the
// particles of the rank: on the same decomposition in their order, so the run goes on bitwise; else every rank
// takes those that lie in its subdomain.
//
// The particles of a rank: per grid its key (level, lowest cell; level 0: 0 0 0 0), their number, the particles.

namespace
{
const int NPD = int(sizeof(pic_data)/sizeof(double));

void put_grid(std::vector<double> &r, const double *key, const std::vector<pic_data> &P)
{
    r.insert(r.end(),key,key+4);
    r.push_back(double(P.size()));
    const double *v = reinterpret_cast<const double*>(P.data());
    r.insert(r.end(),v,v+P.size()*size_t(NPD));
}

// f(key, particles, their number) for every grid in r; false: incomplete
template<class T>
bool get_grids(const std::vector<double> &r, T &&f)
{
    size_t k = 0;
    while(k+5<=r.size())
    {
        const size_t n = size_t(r[k+4]);
        if(k+5+n*size_t(NPD)>r.size())
        return false;
        f(&r[k],&r[k+5],n);
        k += 5 + n*size_t(NPD);
    }
    return k==r.size();
}

pic_data particle(const double *v)
{
    pic_data q;
    std::memcpy(&q,v,sizeof(pic_data));
    return q;
}

const double KEY0[4] = {0.0,0.0,0.0,0.0};
}

void pic_f::ckpt_counters(lexer *p, std::vector<double> &g) const
{
    ckpt_put c{g};
    c.i(2);                     // version (2: the crest of the water balance)
    c.i(NPD);
    c.i(npd);
    c.i(p->F81);
    c.d(redist_clock);
    c.d(printtime);
    c.i(printcount);
    c.d(double(seeded));
    c.d(double(lost_total));
    c.d(double(sent_total));
    c.d(double(added_total));
    c.d(double(removed_total));
    c.d(phitime);
    c.d(water_start);
    c.d(area_start);
    c.d(dtposition);
    c.d(dtvelocity);

    std::vector<double> w;
    if(pflow!=nullptr)
    pflow->water_balance_state(w,false);
    c.vd(w);
    c.i(crest_i);
    c.d(crest_x);
}

bool pic_f::ckpt_counters_restore(lexer *p, const std::vector<double> &g, size_t &k)
{
    ckpt_get c{g};
    int version=0, nf=0, np=0, mode=0;
    double n[5];

    c.i(version);
    c.i(nf);
    c.i(np);
    c.i(mode);

    if(!c.ok || version<1 || version>2 || nf!=NPD || np!=npd || mode!=p->F81)
    return false;

    c.d(redist_clock);
    c.d(printtime);
    c.i(printcount);
    for(double &x : n)
    c.d(x);
    c.d(phitime);
    c.d(water_start);
    c.d(area_start);
    c.d(dtposition);
    c.d(dtvelocity);

    std::vector<double> w;
    c.vd(w);

    if(version>1)
    {
    c.i(crest_i);
    c.d(crest_x);
    }

    if(!c.ok)
    return false;

    seeded = (long long)n[0];
    lost_total = (long long)n[1];
    sent_total = (long long)n[2];
    added_total = (long long)n[3];
    removed_total = (long long)n[4];

    if(pflow!=nullptr)
    pflow->water_balance_state(w,true);

    k = c.k;
    return true;
}

// the particles of the checkpoint that lie in this subdomain (at the boundary of the domain and beyond)
void pic_f::ckpt_mine(const std::vector<std::vector<double> > &r, std::vector<pic_data> &Q) const
{
    auto in = [](double x, double s, double e, double gs, double ge)
    {
        return (x>=s || s<=gs) && (x<e || e>=ge);
    };

    for(const auto &b : r)
    get_grids(b,[&](const double*, const double *v, size_t n)
    {
        for(size_t m=0; m<n; ++m, v+=NPD)
        if(in(v[0],xloc_s,xloc_e,xglo_s,xglo_e) && in(v[1],yloc_s,yloc_e,yglo_s,yglo_e) && in(v[2],zloc_s,zloc_e,zglo_s,zglo_e))
        Q.push_back(particle(v));
    });
}

void pic_f::ckpt_state(lexer *p, std::vector<double> &g, std::vector<double> &r)
{
    dev_pull();
    ckpt_counters(p,g);
    put_grid(r,KEY0,P);
}

bool pic_f::ckpt_restore(lexer *p, fdm *a, ghostcell *pgc, const std::vector<double> &g, const std::vector<std::vector<double> > &r, bool same)
{
    dev_host();

    size_t k = 0;
    int bad = ckpt_counters_restore(p,g,k) ? 0 : 1;

    std::vector<pic_data> Q;
    if(bad==0 && same)
    bad = (r.size()==1 && get_grids(r[0],[&](const double*, const double *v, size_t n)
    {
        for(size_t m=0; m<n; ++m, v+=NPD)
        Q.push_back(particle(v));
    })) ? 0 : 1;
    else if(bad==0)
    ckpt_mine(r,Q);

    if(pgc->globalimax(bad)>0)
    return false;

    P = Q;

    // the cells of the water at the solids of the checkpoint
    solids(p,a);
    if(surface)
    support(p,a);

    return true;
}

// ---------------------------------------------------------------------------------------------
// with the mesh refinement
// ---------------------------------------------------------------------------------------------

// the patches of the checkpoint are made: their PIC fields, for its arrays; the particles come after the fields
void pic_f_amr::ckpt_grids()
{
    sync_grids();
}

void pic_f_amr::ckpt_state(lexer *p, std::vector<double> &g, std::vector<double> &r)
{
    g0->ckpt_counters(p,g);

    put_grid(r,KEY0,g0->P);
    for(int id=0; id<pamr->npat; ++id)
    {
        const r3patch *c = pamr->P[id];
        const double key[4] = {double(c->lev),double(c->lo[0]),double(c->lo[1]),double(c->lo[2])};
        put_grid(r,key,F(id).P);
    }

    // splits and merges of the rank, the next id of a new particle
    double n[3] = {double(nsplit),double(nmerge),idnext};
    MPI_Allreduce(MPI_IN_PLACE,n,2,MPI_DOUBLE,MPI_SUM,pgc0->mpi_comm);
    MPI_Allreduce(MPI_IN_PLACE,&n[2],1,MPI_DOUBLE,MPI_MAX,pgc0->mpi_comm);
    g.insert(g.end(),n,n+3);

    const double mine[3] = {double(nsplit),double(nmerge),idnext};
    r.insert(r.begin(),mine,mine+3);
}

bool pic_f_amr::ckpt_restore(lexer *p, fdm*, ghostcell *pgc, const std::vector<double> &g, const std::vector<std::vector<double> > &r, bool same)
{
    size_t k = 0;
    int bad = (g0->ckpt_counters_restore(p,g,k) && k+3<=g.size()) ? 0 : 1;

    if(pgc->globalimax(bad)>0)
    return false;

    pool.clear();
    sync_grids();
    for(int id=-1; id<pamr->npat; ++id)
    F(id).P.clear();

    // the same decomposition: the grids as they were, in their order
    bool all = !same;

    for(size_t b=0; b<r.size(); ++b)
    {
        if(r[b].size()<3)
        {
        bad = 1;
        continue;
        }

        // another decomposition: this rank takes the particles of some of the ranks, rehome sends them to their grids
        if(!same && int(b%size_t(p->mpi_size))!=p->mpirank)
        continue;

        const std::vector<double> v(r[b].begin()+3,r[b].end());
        if(!get_grids(v,[&](const double *key, const double *w, size_t n)
        {
            std::vector<pic_data> *Q = nullptr;
            if(same && key[0]<0.5)
            Q = &g0->P;
            if(same && key[0]>0.5)
            for(int id=0; id<pamr->npat; ++id)
            {
                const r3patch *c = pamr->P[id];
                if(double(c->lev)==key[0] && double(c->lo[0])==key[1] && double(c->lo[1])==key[2] && double(c->lo[2])==key[3])
                Q = &F(id).P;
            }
            if(Q==nullptr)
            {
            Q = &pool;
            all = true;
            }

            for(size_t m=0; m<n; ++m, w+=NPD)
            Q->push_back(particle(w));
        }))
        bad = 1;
    }

    if(pgc->globalimax(bad)>0)
    return false;

    if(same)
    {
        nsplit = (long long)r[0][0];
        nmerge = (long long)r[0][1];
        idnext = r[0][2];
    }
    else
    {
        nsplit = p->mpirank==0 ? (long long)g[k] : 0;
        nmerge = p->mpirank==0 ? (long long)g[k+1] : 0;
        idnext = g[k+2] + double(p->mpirank) + 1.0;
    }

    // the cells of the water at the solids of the checkpoint
    for(int id=-1; id<pamr->npat; ++id)
    {
        if(id<0)
        {
        g0->solids(p0,a0);
        g0->support(p0,a0);
        continue;
        }

        cfd_amr_patch *c = pamr->CP(id);
        cfd_amr_scope ps(pgc0,c->a,a0);
        F(id).solids(c->pp,c->a);
        F(id).support(c->pp,c->a);
    }

    if(pgc->globalimax(all ? 1 : 0)>0)
    rehome(true);

    return true;
}
