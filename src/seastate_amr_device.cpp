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

#include"seastate_amr.h"
#include"seastate_grid.h"
#include"seastate_store.h"
#include"seastate_param.h"
#include"seastate_source.h"
#include"seastate_device.h"
#include"fdm_seastate.h"
#include"slice4.h"
#include"sliceint4.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>
#include<atomic>
#include<cmath>
#include<iostream>

/*--------------------------------------------------------------------
0127: the refined grid on the device (N 60 with G 1)

The composite sweep (A 797 1) solves every cell after its upwind
neighbours on all levels. For the device the cells the hierarchy solves
(level 0 without the covered cells, the interiors of the patches without
theirs, wet) are one list, in the order of the convergence test. The
list is a grid of its own for a second solver (a lexer, field data and
spectra of about square extent), which has the device and works as on a
uniform grid; what a cell has next to it comes from seastate_topology:

  same grid         the cell
  ring of a patch   the cell the ring cell is filled from (the same or
                    the next coarser level), c_g and the currents of the
                    ring cell itself
  covered cell      the mean of the two fine cells next to the face,
                    c_g and the currents of the covered cell

as the solvers of the grids see them (fill_local, ring_faces_plan,
covered). The order of a quadrant: step 0 the cells without an upwind
cell, then every cell one step after the last of its upwind cells. So
the sweep gives what the composite sweep gives, also with A 797 0.

Start of a time step (device_step): the spectra of the cells, the wind,
k, c_g, depths, gradients and the state of A 768 into the list. The
iterations of the step on the list. Its end (device_out): the spectra
back into the grids, the restriction, the halo and the ring cells, so
that output, checkpoints and the next step (also on the CPU) see the
hierarchy as after a sweep on the CPU.

Second-order fluxes (A 796 2, 0165): every cell has the cells next to it
and two away that the solver of its grid takes (seastate_implicit::
usable: wet, not covered by a finer grid, for a patch its two ring
layers), here as cells of the list: a ring cell is the cell it is filled
from. So the faces at a refinement boundary have the order they have on
the CPU.

One rank. Not with obstacles (A 722), diffraction (A 718), vegetation
(A 754), FAS (A 758) or the measured work of the cells (G 45, G 46):
those stay on the CPU with a message.
--------------------------------------------------------------------*/

struct seastate_amr_flat
{
    struct cell {int g, i, j;};

    lexer *p = nullptr;
    fdm_seastate *e = nullptr;
    seastate_store *N0 = nullptr;
    seastate_implicit *solv = nullptr;
    slice4 *wU = nullptr, *wD = nullptr;
    seastate_topology T;
    std::vector<cell> L, X;             // the cells; the cells of the rows after them (c_g, currents)
    std::vector<double> wt;             // the area relative to a level-0 cell
    int W = 0, nt = 1;
    bool active = false;                // the spectra of the step are here
    std::vector<double> hw;

    ~seastate_amr_flat()
    {
        delete solv;
        if(e!=nullptr)
        {
        delete e->N;
        delete e->kw;
        delete e->cg;
        }
        delete e;
        delete N0;
        delete wU;
        delete wD;
        if(p!=nullptr)
        {
        const int nsl = p->imax*p->jmax;
        p->del_Iarray(p->flagslice4,nsl);
        }
        delete p;
    }

    // f(s) for all cells, by threads
    void cells(const std::function<void(int)> &f)
    {
        const int n = int(L.size());
        const int m = std::max(1,std::min(nt,n/256));
        std::atomic<int> next(0);
        seastate_implicit::run_threads(m,[&](int)
        {
            for(;;)
            {
            const int a = next.fetch_add(128,std::memory_order_relaxed);
            if(a>=n)
            break;
            for(int s=a; s<std::min(a+128,n); ++s)
            f(s);
            }
        });
    }
};

void seastate_amr::device_free()
{
    delete flat;
    flat = nullptr;
}

seastate_implicit *seastate_amr::device_solver()
{
    return flat!=nullptr ? flat->solv : nullptr;
}

// the list of the cells, its grid and solver; false: why
bool seastate_amr::device(seastate_device *dev, int from, std::string &why)
{
    device_free();

    lexer *p = p0;
    if(!active())
    {
    why = "no refined patches";
    return false;
    }
    if(p->mpi_size>1 || remote_blocks)
    {
    why = "mesh refinement (G 1) on more than one rank";
    return false;
    }
    if(p->A718>0 || L0.pobs!=nullptr || L0.veg!=nullptr || p->A754>0)
    {
    why = "diffraction (A 718), obstacles (A 722) or vegetation (A 754) with mesh refinement (G 1)";
    return false;
    }

    flat = new seastate_amr_flat;
    seastate_amr_flat &F = *flat;
    F.nt = L0.solv->thread_count();

    // the cells, in the order of the convergence test (transport_amr: level 0, then parameters)
    std::vector<std::vector<int>> slot(P.size()+1);
    auto gp = [&](int g) {return g<0 ? p0 : P[g]->pp;};
    auto at = [&](int g, int ci, int cj) {lexer *q = gp(g); return size_t(ci-q->imin)*q->jmax + (cj-q->jmin);};
    auto slot_at = [&](int g, int ci, int cj) {return slot[size_t(g+1)][at(g,ci,cj)];};

    slot[0].assign(size_t(p->imax)*p->jmax,-1);
    SLICELOOP4
    if(L0.e->wet(i,j)==1 && (*cov0)(i,j)==0 && L0.e->N->spec(i,j)!=nullptr)
    {
    slot[0][at(-1,i,j)] = int(F.L.size());
    F.L.push_back({-1,i,j});
    F.wt.push_back(1.0);
    }

    for(int id=0; id<(int)P.size(); ++id)
    {
    seastate_amr_patch *c = SP(id);
    slot[id+1].assign(size_t(c->pp->imax)*c->pp->jmax,-1);
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EXT; jj<EXT+c->ny; ++jj)
        if(c->e->wet(ii,jj)==1 && (*c->cov)(ii,jj)==0 && c->e->N->spec(ii,jj)!=nullptr)
        {
        slot[id+1][at(id,ii,jj)] = int(F.L.size());
        F.L.push_back({id,ii,jj});
        F.wt.push_back(1.0/double(1<<(2*c->lev)));
        }
    }

    const int n = int(F.L.size());
    if(n<std::max(1,from))
    {
    why = std::to_string(n)+" cells of the refined grid, below N 62 "+std::to_string(from);
    device_free();
    return false;
    }

    // ---------------------------------------------------------------- what is next to the cells
    seastate_topology &T = F.T;
    T.n = n;
    T.nb.assign(12*size_t(n),-1);
    T.rdx.resize(n);
    T.rdy.resize(n);
    const bool so = (p->A796==2);
    if(so)
    T.so.assign(8*size_t(n),-1);

    // the two fine cells of covered cell (I,J) of grid g on its side s (0 -x, 1 +x, 2 -y, 3 +y) as slots
    auto fine = [&](int id, int i0, int j0, int i1, int j1, int *a, int *b)
    {
        const int u = slot_at(id,i0,j0), v = slot_at(id,i1,j1);
        *a = u>=0 ? u : v;
        *b = (u>=0 && v>=0) ? v : ((u>=0 || v>=0) ? -2 : -1);
    };

    // the cells under a cell (A 782)
    std::function<void(int,int,int,std::vector<int>&)> under = [&](int g, int I, int J, std::vector<int> &o)
    {
        auto it = childof.find(ckey(g,I,J));
        if(it==childof.end())
        {
        const int s = slot_at(g,I,J);
        if(s>=0)
        o.push_back(s);
        return;
        }
        const int id = it->second.first, nby = P[id]->ny/2;
        const int fi = EXT+2*(it->second.second/nby), fj = EXT+2*(it->second.second%nby);
        for(int a=0; a<2; ++a)
        for(int d=0; d<2; ++d)
        under(id,fi+a,fj+d,o);
    };

    static const int di[4] = {-1,1,0,0}, dj[4] = {0,0,-1,1};
    static const int toward[4] = {1,0,3,2};             // the side of the neighbour towards the cell
    std::string bad;
    T.adj0.assign(1,0);
    std::vector<int> o;

    for(int s=0; s<n; ++s)
    {
    const int g = F.L[size_t(s)].g, ci = F.L[size_t(s)].i, cj = F.L[size_t(s)].j;
    lexer *q = gp(g);
    fdm_seastate *e = gfd(g);
    T.rdx[s] = float(1.0/q->DXN[ci+marge]);
    T.rdy[s] = float(1.0/q->DYN[cj+marge]);
    o.clear();

        for(int f=0; f<4; ++f)
        {
        const int ni = ci+di[f], nj = cj+dj[f];
        int a = -1, b = -1, r = -1;

            // not wet on the grid of the cell: the edge of the domain (level 0), or nothing
            if(e->wet(ni,nj)!=1)
            {
                if(g<0)
                {
                const int gi = ni+p->origin_i, gj = nj+p->origin_j;
                const int sd = gi<0 ? 0 : (gi>=p->gknox ? 1 : (gj<0 ? 2 : (gj>=p->gknoy ? 3 : -1)));
                    if(sd>=0)
                    {
                    a = -10-int(T.side.size());
                    T.side.push_back(std::make_pair(sd,sd<2 ? nj : ni));
                    }
                }
            }
            else
            {
            r = slot_at(g,ni,nj);
            auto ch = childof.find(ckey(g,ni,nj));

                if(r>=0)
                {
                a = r;
                o.push_back(r);
                }
                // covered: the fine cells next to the face
                else if(ch!=childof.end())
                {
                const int id = ch->second.first, k = ch->second.second, nby = P[id]->ny/2;
                const int fi = EXT+2*(k/nby), fj = EXT+2*(k%nby), t = toward[f];
                fine(id,fi+(t==1 ? 1 : 0),fj+(t==3 ? 1 : 0),fi+(t==0 ? 0 : 1),fj+(t==2 ? 0 : 1),&a,&b);
                under(g,ni,nj,o);
                }
                // a ring cell of the patch: its source
                else if(g>=0)
                {
                auto gh = ghostof[g].find(ckey(-1,ni,nj));
                    if(gh!=ghostof[g].end())
                    {
                    const reefamr_fill &x = P[g]->fill[size_t(gh->second)];
                    const int rl = rlink_of[g][size_t(gh->second)];
                        if(rl>=0)
                        {
                        const seastate_amr_flink &l = rlinks[g][size_t(rl)];
                        fine(l.id,l.i0,l.j0,l.i1,l.j1,&a,&b);
                        }
                        else if(gfd(x.g)->wet(x.si,x.sj)==1)
                        {
                        a = slot_at(x.g,x.si,x.sj);
                        if(a<0)
                        bad = "a ring cell with a covered source";
                        }
                    under(x.g,x.si,x.sj,o);
                    }
                }

                // c_g and the currents of a neighbour that is not a cell of the list on this grid
                if(r<0)
                {
                r = n + int(F.X.size());
                F.X.push_back({g,ni,nj});
                }
            }
        // the fine cells next to a face can be covered themselves (levels are nested by 3 cells: not expected)
        T.nb[12*size_t(s)+f] = a;
        T.nb[12*size_t(s)+4+f] = b;
        T.nb[12*size_t(s)+8+f] = r;
        }

        // 0165: the cells next to it and two away of the second-order fluxes, as seastate_implicit::usable on the grid of the cell
        if(so)
        for(int k=0; k<8; ++k)
        {
        const int f = k%4, d = k<4 ? 1 : 2;
        const int ni = ci+d*di[f], nj = cj+d*dj[f];
        int a = -1;
            // two away only behind a cell that is taken: a face takes both or the first alone
            if((k<4 || T.so[8*size_t(s)+f]!=-1) && e->wet(ni,nj)==1 && (*gcov(g))(ni,nj)==0 && e->N->spec(ni,nj)!=nullptr)
            {
            a = slot_at(g,ni,nj);
                // a ring cell: the cell it is filled from, zero where that is dry
                if(a<0)
                {
                a = -2;
                    if(g>=0)
                    {
                    auto gh = ghostof[g].find(ckey(-1,ni,nj));
                        if(gh!=ghostof[g].end())
                        {
                        const reefamr_fill &x = P[g]->fill[size_t(gh->second)];
                            if(gfd(x.g)->wet(x.si,x.sj)==1)
                            {
                            a = slot_at(x.g,x.si,x.sj);
                            if(a<0)
                            bad = "a ring cell of the second-order fluxes with a covered source";
                            }
                        }
                    }
                }
            }
        T.so[8*size_t(s)+k] = a;
        }
    std::sort(o.begin(),o.end());
    o.erase(std::unique(o.begin(),o.end()),o.end());
    T.adj.insert(T.adj.end(),o.begin(),o.end());
    T.adj0.push_back(int(T.adj.size()));
    }
    T.nx = int(F.X.size());

    // ---------------------------------------------------------------- the order of the sweeps
    int smax = 0;
    for(int q=0; q<4 && bad.empty(); ++q)
    {
    const bool idown = (q==1 || q==2), jdown = (q==2 || q==3);
    const bool upw[4] = {!idown,idown,!jdown,jdown};
    std::vector<std::pair<int,int>> E;
        for(int s=0; s<n; ++s)
        for(int f=0; f<4; ++f)
        for(int k : {0,4})
        {
        const int x = T.nb[12*size_t(s)+f+k];
            if(x>=0)
            E.push_back(upw[f] ? std::make_pair(x,s) : std::make_pair(s,x));
        }
        // 0165: the cells two away whose spectra a face takes (after the cell between them, so mostly in order already)
        if(so)
        for(int s=0; s<n; ++s)
        for(int f=0; f<4; ++f)
        {
        const int x = T.so[8*size_t(s)+4+f];
            if(x>=0)
            E.push_back(upw[f] ? std::make_pair(x,s) : std::make_pair(s,x));
        }
    std::vector<int> pre(size_t(n)+1,0), npre(n,0), lev_(n,0);
    for(const auto &x : E)
    {
    ++pre[size_t(x.first)+1];
    ++npre[size_t(x.second)];
    }
    for(int s=0; s<n; ++s)
    pre[size_t(s)+1] += pre[size_t(s)];
    std::vector<int> to(E.size()), fill_(pre.begin(),pre.end()-1);
    for(const auto &x : E)
    to[size_t(fill_[size_t(x.first)]++)] = x.second;

    std::vector<int> now, nxt;
    for(int s=0; s<n; ++s)
    if(npre[size_t(s)]==0)
    now.push_back(s);
    T.diag[q].clear();
    T.start[q].assign(1,0);
        while(!now.empty())
        {
        std::sort(now.begin(),now.end());
        T.diag[q].insert(T.diag[q].end(),now.begin(),now.end());
        T.start[q].push_back(int(T.diag[q].size()));
        nxt.clear();
            for(int s : now)
            for(int k=pre[size_t(s)]; k<pre[size_t(s)+1]; ++k)
            if(--npre[size_t(to[size_t(k)])]==0)
            nxt.push_back(to[size_t(k)]);
        now.swap(nxt);
        }
    smax = std::max(smax,int(T.start[q].size())-1);
    if(int(T.diag[q].size())!=n)
    bad = "no order of the cells of the refined grid";
    }

    if(!bad.empty())
    {
    why = bad;
    device_free();
    return false;
    }

    // ---------------------------------------------------------------- the grid of the list and its solver
    const int tile = std::max(1,p->A704);
    F.W = std::max(tile,int(std::ceil(std::sqrt(double(n))/tile))*tile);
    lexer *fp = F.p = new lexer(*p,1);
    fp->knox = (n+F.W-1)/F.W;
    fp->knoy = F.W;
    fp->knoz = p->knoz;
    fp->imin = -p->margin;
    fp->jmin = -p->margin;
    fp->imax = fp->knox+2*p->margin;
    fp->jmax = fp->knoy+2*p->margin;
    fp->kmin = p->kmin;
    fp->kmax = p->kmax;
    fp->kmaxF = p->kmaxF;
    fp->Iarray(fp->flagslice4,fp->imax*fp->jmax);
    for(int s=0; s<n; ++s)
    fp->flagslice4[size_t(s/F.W-fp->imin)*fp->jmax + (s%F.W-fp->jmin)] = 10;

    fdm_seastate *fe = F.e = new fdm_seastate(fp);
    const size_t nsl = size_t(fp->imax)*fp->jmax;
    std::fill(fe->wet.V,fe->wet.V+nsl,0);
    for(int s=0; s<n; ++s)
    fe->wet(s/F.W,s%F.W) = 1;
    fe->grid = L0.e->grid;
    fe->N = new seastate_store(fp->imin,fp->jmin,fp->imax,fp->jmax,nbin,tile);
    fe->N->build(fe->wet.V);
    fe->kw = new seastate_store(fp->imin,fp->jmin,fp->imax,fp->jmax,nsig,tile);
    fe->kw->build(fe->wet.V);
    fe->cg = new seastate_store(fp->imin,fp->jmin,fp->imax,fp->jmax,nsig,tile);
    fe->cg->build(fe->wet.V);
    if(p->A700==1)
    {
    F.N0 = new seastate_store(fp->imin,fp->jmin,fp->imax,fp->jmax,nbin,tile);
    F.N0->build(fe->wet.V);
    }

    F.solv = new seastate_implicit(fp,fe);
    F.solv->sources(L0.src);
    F.solv->topology(&T);
    F.solv->geographic_order(p->A796);
    F.solv->threads(p->A798);
    F.solv->source_once(p->A767==1);
    F.solv->lagging(seastate_implicit::lag_wanted(p->A700,p->A730,p->A732,p->A768,p->A770),fp);
    if(act)
    F.solv->active_set(p->A782,fp);
    if(L0.wmet!=nullptr)
    {
    F.wU = new slice4(fp);
    F.wD = new slice4(fp);
    F.solv->wind_field(F.wU,F.wD);
    }
    F.solv->device(dev);
    F.solv->device_sweep_from(from);

    if(p->mpirank==0)
    cout<<"SEASTATE AMR: the refined grid on the "<<dev->name()<<" (N 60 "<<p->N60<<"): "<<n<<" cells of all levels as one list, "
        <<smax<<" steps per sweep, every cell after its upwind cells on all levels (as A 797 1)"<<endl;
    return true;
}

// the start of a time step (stationary: of the iterations): the device takes them (true) or the CPU (once, with the reason)
bool seastate_amr::device_step(lexer *p, bool stationary, const vector<float> &Nb, const int side[4], bool fshift)
{
    if(flat==nullptr)
    return false;

    seastate_amr_flat &F = *flat;
    fdm_seastate *fe = F.e;
    lexer *fp = F.p;
    fp->simtime = p->simtime;
    fp->count = p->count;
    fp->dt = p->dt;
    const int nl = F.solv->lag_size(), W = F.W;
    const size_t nb = size_t(nbin), ns = size_t(nsig);

    F.cells([&](int s)
    {
    const seastate_amr_flat::cell &c = F.L[size_t(s)];
    const int a = s/W, b = s%W;
    fdm_seastate *e = gfd(c.g);
    const float *N = e->N->spec(c.i,c.j);
    std::copy(N,N+nb,fe->N->spec(a,b));
    if(F.N0!=nullptr)
    std::copy(N,N+nb,F.N0->spec(a,b));
    const float *k = e->kw->spec(c.i,c.j), *cg = e->cg->spec(c.i,c.j);
    std::copy(k,k+ns,fe->kw->spec(a,b));
    std::copy(cg,cg+ns,fe->cg->spec(a,b));
    fe->depth(a,b) = e->depth(c.i,c.j);
    fe->refr(a,b) = e->refr(c.i,c.j);
    fe->U(a,b) = e->U(c.i,c.j);
    fe->V(a,b) = e->V(c.i,c.j);
    fe->ddx(a,b) = e->ddx(c.i,c.j);
    fe->ddy(a,b) = e->ddy(c.i,c.j);
    fe->dUdx(a,b) = e->dUdx(c.i,c.j);
    fe->dUdy(a,b) = e->dUdy(c.i,c.j);
    fe->dVdx(a,b) = e->dVdx(c.i,c.j);
    fe->dVdy(a,b) = e->dVdy(c.i,c.j);
    fe->dddt(a,b) = e->dddt(c.i,c.j);
        if(F.wU!=nullptr)
        {
        (*F.wU)(a,b) = c.g<0 ? (*L0.solv->wind_speed())(c.i,c.j) : (*SP(c.g)->wU)(c.i,c.j);
        (*F.wD)(a,b) = c.g<0 ? (*L0.solv->wind_direction())(c.i,c.j) : (*SP(c.g)->wD)(c.i,c.j);
        }
        if(nl>0)
        {
        double v[3];
        gsolv(c.g)->lag_get(c.g<0 ? p0 : P[c.g]->pp,c.i,c.j,v);
        F.solv->lag_put(fp,a,b,v);
        }
    });

    F.T.xcg.resize(F.X.size()*ns);
    F.T.xuv.resize(F.X.size()*2);
    for(size_t k=0; k<F.X.size(); ++k)
    {
    const seastate_amr_flat::cell &c = F.X[k];
    fdm_seastate *e = gfd(c.g);
    const float *cg = e->cg->spec(c.i,c.j);
    std::copy(cg,cg+ns,F.T.xcg.data()+k*ns);
    F.T.xuv[2*k] = float(e->U(c.i,c.j));
    F.T.xuv[2*k+1] = float(e->V(c.i,c.j));
    }

    F.solv->boundary_from(*L0.solv);
    if(act)
    F.solv->active_reset();

    std::string why;
    if(!F.solv->topology_ready(fp,fe,stationary ? nullptr : F.N0,Nb,side,fshift,why))
    {
    if(p->mpirank==0)
    cout<<"SEASTATE AMR: the refined grid on the CPU, not on the device (N 60 "<<p->N60<<"): "<<why<<endl;
    device_free();
    return false;
    }
    F.active = true;
    return true;
}

bool seastate_amr::device_iterate(ghostcell *pgc, bool stationary, double rdt, const vector<float> &Nb, const int side[4],
                                  bool refraction, bool fshift)
{
    if(flat==nullptr || !flat->active)
    return false;
    const double t0 = pgc->timer();
    flat->solv->iterate(flat->p,pgc,flat->e,nullptr,stationary ? nullptr : flat->N0,rdt,Nb,side,refraction,fshift);
    sweeps += 4;
    tm[0] += pgc->timer()-t0;
    return true;
}

// Hs of the cells of the hierarchy in the order of the convergence test, their weights
bool seastate_amr::device_hs(vector<double> &hs, vector<double> &w, double &hmax)
{
    if(flat==nullptr || !flat->active)
    return false;

    seastate_amr_flat &F = *flat;
    const int n = int(F.L.size());
    hs.assign(size_t(F.p->knox)*F.p->knoy,0.0);
    hmax = 0.0;
        if(!F.solv->device_hs(F.p,F.e,hs,F.nt,hmax))
        {
        const seastate_grid &g = *L0.e->grid;
        F.cells([&](int s) {hs[size_t(s)] = seastate_param::hs(g,F.e->N->spec(s/F.W,s%F.W));});
        hmax = *std::max_element(hs.begin(),hs.end());
        }
    hs.resize(size_t(n));
    w = F.wt;
    return true;
}

// the spectra of the list into the grids; the covered cells, the halo and the ring cells from them
void seastate_amr::device_sync(lexer *p, ghostcell *pgc)
{
    if(flat==nullptr || !flat->active)
    return;

    seastate_amr_flat &F = *flat;
    F.solv->device_spectra_out();
    const int nl = F.solv->lag_size(), W = F.W;
    const size_t nb = size_t(nbin);

    F.cells([&](int s)
    {
    const seastate_amr_flat::cell &c = F.L[size_t(s)];
    const float *N = F.e->N->spec(s/W,s%W);
    std::copy(N,N+nb,gfd(c.g)->N->spec(c.i,c.j));
        if(nl>0)
        {
        double v[3];
        F.solv->lag_get(F.p,s/W,s%W,v);
        gsolv(c.g)->lag_put(c.g<0 ? p0 : P[c.g]->pp,c.i,c.j,v);
        }
    });

    restrict_all();
    halo0(p,pgc);
    for(int l=1; l<=maxlev; ++l)
    fill_level(l);
}

void seastate_amr::device_out(lexer *p, ghostcell *pgc)
{
    if(flat==nullptr || !flat->active)
    return;
    const double t0 = pgc->timer();
    device_sync(p,pgc);
    flat->active = false;
    tm[3] += pgc->timer()-t0;
}
