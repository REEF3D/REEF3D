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

#include"seastate_implicit.h"
#include"seastate_grid.h"
#include"seastate_store.h"
#include"seastate_dispersion.h"
#include"seastate_source.h"
#include"seastate_device.h"
#include"seastate_param.h"
#include"reef3d_mpmd.h"
#include"fdm_seastate.h"
#include"sliceint.h"
#include"slice.h"
#include"lexer.h"
#include<algorithm>
#include<atomic>
#include<chrono>
#include<cmath>
#include<cstdlib>
#include<map>
#include<array>
#include<thread>
#include<mpi.h>

/*--------------------------------------------------------------------
N 60, stage 3 (Dropbox Metal GPU/HANDOFF_11_SEASTATE_device.md): the
sweeps of SEASTATE on the device.

The device keeps the source terms of all cells for all quadrants
(stage 2, device_fill); with them the solve of a cell in a quadrant is
the implicit upwind step of cell() on its first-order path: the inflow
from the upwind neighbours, the tridiagonal system in theta, the
limiter and the FLMAX bound. The cells of a diagonal of the quadrant
(i + j constant in its sweep order) have no neighbour on the same
diagonal: the device solves them at the same time, one diagonal after
the other, which gives the result of the serial sweep (in single
precision). The spectra stay where the solver keeps them: the pool of
the store, page-aligned, is used by the GPU in place (unified memory),
so nothing is copied between the iterations.

Covered: one rank, the uniform grid (no mesh refinement), first-order
geographic fluxes, A 767 1 with the source terms on the device, no
currents (U, V and their gradients zero; the frequency shift then
vanishes, the depth does not change in time), no obstacles, no
diffraction, no spectral sparsity, no source iterations, at most 40
directions per quadrant, from N 62 wet cells on. Elsewhere the CPU
sweeps, as before. The maximum energy (A 737 1): a cell is scaled at
the start of its solve, which then takes new source terms (on the CPU);
whether a cell needs it depends only on its own spectrum, so it is
known before a sweep (E_tot of the fill plus the changes of the sweeps
of this iteration so far, which the device sums). Such a cell, and a
cell the device did not fill, is solved by the CPU (cellw, as in its
own sweep) in its place: the device solves the diagonals up to it,
then the CPU the cell, then the device goes on. With too many
diagonals holding such cells the CPU sweeps the rest of the iteration.
--------------------------------------------------------------------*/

namespace
{
    using dsw_clk = std::chrono::steady_clock;
}

// per time step: whether the device sweeps, and the arrays of the cells that do not change within the step
bool seastate_implicit::device_sweep_step(lexer *p, fdm_seastate *e, const seastate_store *N0, const vector<float> &Nb,
                                          const int side[4], bool fshift, std::string &why)
{
    source_cache &c = *scache;
    const seastate_grid &g = *e->grid;
    seastate_device &dv = *sdev;
    const int ns = int(c.ci.size());

    if(!device_terms())
    {
    why = "the source terms are not all on the device";
    return false;
    }
    if(p->M10>1)
    {
    why = "more than one rank";
    return false;
    }
    if(pob!=nullptr)
    {
    why = "obstacles (A 722)";
    return false;
    }
    if(dca!=nullptr)
    {
    why = "diffraction (A 718)";
    return false;
    }
    if(wfld!=nullptr || rout!=nullptr || ftau!=nullptr || second)
    {
    why = "a sweep the device does not do (timing field, residual, FAS or surfbeat)";
    return false;
    }
    for(int q=0; q<4; ++q)
    if(m1[q]-m0[q]+1>40)
    {
    why = "more than 40 directions in a quadrant";
    return false;
    }
    // 0093: the quadrant blocks of the spectra of the sweeps hold every direction once
    {
    int nqs = 0;
    for(int q=0; q<4; ++q)
    if(m1[q]>=m0[q])
    nqs += m1[q]-m0[q]+1;
        if(nqs!=ndir || c.width!=ndir)
        {
        why = "directions outside the quadrants";
        return false;
        }
    }
    if(top!=nullptr && (ns!=top->n || (order2 && top->so.size()!=8*size_t(top->n))))
    {
    why = ns!=top->n ? "cells of the refined grid without kept source terms" : "second-order fluxes (A 796 2) without the cells of the refined grid";
    return false;
    }
    if(c.width<=0 || ns==0)
    {
    why = "no kept source terms";
    return false;
    }

    // the wet cells: all with a slot of the kept terms (0099: currents and a depth changing in time on the device)
    int nwet = 0;
    for(int ci=0; ci<p->knox; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    if(e->wet(ci,cj)==1)
    {
        if(c.slot_of(ci,cj)<0)
        {
        why = "a wet cell without kept source terms (wetted after the start)";
        return false;
        }
    ++nwet;
    }

    if(nwet<dsw.from)
    {
    why = std::to_string(nwet)+" wet cells, below N 62 "+std::to_string(dsw.from);
    return false;
    }

    std::string err;
    const int nsg = nsig, nd = ndir;

    // once: the tables, the FLMAX bound, the cells of every quadrant in the order of its diagonals
    if(!dv.has_sweep())
    {
    std::vector<float> tab(size_t(11)*nd + 3*size_t(nsg));
        for(int m=0; m<nd; ++m)
        {
        tab[m] = float(g.costh[m]);
        tab[nd+m] = float(g.sinth[m]);
        tab[2*nd+m] = float(g.costhf[m]);
        tab[3*nd+m] = float(g.sinthf[m]);
        tab[4*nd+m] = float(g.costhl[m]);
        tab[5*nd+m] = float(g.sinthl[m]);
        tab[6*nd+m] = float((1.0/g.dtheta)/g.wth[m]);
        tab[7*nd+m] = float(g.wth[m]);
        }
        // the weight of a row sum in E_tot, with the sig^-4 tail above the last frequency (seastate_source::cap)
        const double smax = g.sig[nsg-1], se = smax*std::sqrt(g.ratio), tp = 4.0;
        const double tail = (nsg>1) ? std::pow(smax,tp)*std::pow(se,1.0-tp)/(tp-1.0) : 0.0;
        for(int l=0; l<nsg; ++l)
        {
        tab[8*nd+l] = float(g.sig[l]);
        tab[8*nd+nsg+l] = float(g.dsig[l]);
        tab[8*nd+2*nsg+l] = float(g.sig[l]*g.dtheta*(g.dsig[l] + (l==nsg-1 ? tail : 0.0)));
        }
        // 0093: the quadrant blocks of the spectra of the sweeps: per direction the offset of its first frequency in
        // a slot and the directions of its block (as the kept terms, without the factor 2); the same on the host
        dsw.qm.assign(nd,0);
        dsw.qw.assign(nd,1);
        for(int q=0; q<4; ++q)
        if(m0[q]<=m1[q])
        for(int m=m0[q]; m<=m1[q]; ++m)
        {
        dsw.qm[m] = c.qoff[q]*nsg + m - m0[q];
        dsw.qw[m] = m1[q]-m0[q]+1;
        }
        for(int m=0; m<nd; ++m)
        {
        tab[8*nd+3*nsg+m] = float(dsw.qm[m]);
        tab[9*nd+3*nsg+m] = float(dsw.qw[m]);
        tab[10*nd+3*nsg+m] = -1.0f;
        }
        // 0106: the quadrant of every direction (the sums of the rows per quadrant, sdw_rsum)
        for(int q=0; q<4; ++q)
        if(m0[q]<=m1[q])
        for(int m=m0[q]; m<=m1[q]; ++m)
        tab[10*nd+3*nsg+m] = float(q);

    std::vector<float> nup;
    const double *up = src->upper();
    if(up!=nullptr)
    for(int l=0; l<nsg; ++l)
    nup.push_back(float(up[l]));

    std::vector<int> diag[4], start[4];
    const int ib = p->knox-1, jb = p->knoy-1;
        for(int q=0; q<4; ++q)
        {
            // 0127: the cells of a refined grid
            if(top!=nullptr)
            {
            diag[q] = top->diag[q];
            start[q] = top->start[q];
            continue;
            }
        const bool idown = (q==1 || q==2), jdown = (q==2 || q==3);
        std::vector<std::vector<int>> d(size_t(ib+jb+1));
            for(int s=0; s<ns; ++s)
            {
            const int ii = idown ? ib-c.ci[s] : c.ci[s];
            const int jj = jdown ? jb-c.cj[s] : c.cj[s];
            d[size_t(ii+jj)].push_back(s);
            }
            for(auto &x : d)
            if(!x.empty())
            {
            start[q].push_back(int(diag[q].size()));
            diag[q].insert(diag[q].end(),x.begin(),x.end());
            }
        start[q].push_back(int(diag[q].size()));
        }

        for(int q=0; q<4; ++q)
        {
        dsw.dpos[q].assign(ns,0);
        dsw.ndiag[q] = int(start[q].size())-1;
        for(int d=0; d+1<int(start[q].size()); ++d)
        for(int x=start[q][d]; x<start[q][d+1]; ++x)
        dsw.dpos[q][diag[q][x]] = d;
        }
    dsw.we.resize(nsg);
    for(int l=0; l<nsg; ++l)
    dsw.we[l] = g.sig[l]*g.dtheta*(g.dsig[l] + (l==nsg-1 ? tail : 0.0));

    dv.sweep_rows(top!=nullptr ? top->nx : 0,top!=nullptr && order2);
    if(!dv.sweep_init(ns,c.width,tab,nup,diag,start,err))
    {
    why = "the device: "+err;
    return false;
    }
    }

    // the spectra where the solver keeps them; the offsets of the cells in the pools
    float *pN = e->N->pool_data();
    const float *pN0 = (N0!=nullptr) ? N0->pool_data() : pN;
    const size_t nN = e->N->pool_floats(), nN0 = (N0!=nullptr) ? N0->pool_floats() : nN;
    if(nN>size_t(2147483647) || nN0>size_t(2147483647))
    {
    why = "more than 2^31 floats of spectra";
    return false;
    }
    if(!dv.sweep_pools(pN,nN,pN0,nN0,err))
    {
    why = "the device: "+err;
    return false;
    }

    int *off = dv.sw_off(), *off0 = dv.sw_off0(), *nb = dv.sw_nb();
    bool so_miss = false;
    float *cg = dv.sw_cg(), *kk = dv.sw_k(), *ar = dv.sw_ar(), *dd = dv.sw_dd();

    // the boundary spectra (A 711): the single spectrum (-1) or the rows of a side, numbered as they are met
    std::map<std::pair<int,int>,int> bnum;
    dsw.bsrc.clear();
    auto bcode = [&](int s, int k) -> int
    {
        const auto key = std::make_pair(s,k);
        auto it = bnum.find(key);
        if(it!=bnum.end())
        return -3-it->second;
        const int n = int(dsw.bsrc.size());
        bnum[key] = n;
        dsw.bsrc.push_back(key);
        return -3-n;
    };

    // the neighbour of a cell, as set_neighbour of cell(): a wet cell, a boundary spectrum, the cell itself (-2: a
    // zero-gradient side, A 711 2), none
    auto code = [&](int ni, int nj) -> int
    {
        if(e->wet(ni,nj)==1)
        return c.slot_of(ni,nj);

        const int gi = ni + p->origin_i, gj = nj + p->origin_j;
        int s = -1;
        if(gi<0)
        s = 0;
        else if(gi>=p->gknox)
        s = 1;
        else if(gj<0)
        s = 2;
        else if(gj>=p->gknoy)
        s = 3;

        if(s>=0 && side[s]==2)
        return -2;

        if(s<0 || side[s]!=1)
        return -1;

            if(Nbs[s]!=nullptr)
            {
            const int k = (s<2) ? nj : ni;
            if(k>=0 && k<((s<2) ? p->knoy : p->knox))
            return bcode(s,k);
            }

        return !Nb.empty() ? bcode(-1,0) : -1;
    };

    for(int s=0; s<ns; ++s)
    {
    const int ci = c.ci[s], cj = c.cj[s];
    const float *Ns = e->N->spec(ci,cj);
    off[s] = Ns!=nullptr ? int(Ns-pN) : 0;
    const float *N0s = (N0!=nullptr) ? N0->spec(ci,cj) : Ns;
    off0[s] = N0s!=nullptr ? int(N0s-pN0) : off[s];

    if(e->wet(ci,cj)!=1)
    continue;

        // 0127: the cells of a refined grid
        if(top!=nullptr)
        {
        const int *tn = top->nb.data() + 12*size_t(s);
            for(int f=0; f<4; ++f)
            {
            int cd = tn[f];
                if(cd<=-10)
                {
                const std::pair<int,int> &x = top->side[size_t(-10-cd)];
                cd = side[x.first]==2 ? -2 : (side[x.first]!=1 ? -1 : (Nbs[x.first]!=nullptr ? bcode(x.first,x.second)
                                                                                          : (!Nb.empty() ? bcode(-1,0) : -1)));
                }
            nb[4*s+f] = cd;
            }
        for(int f=0; f<8; ++f)
        nb[4*size_t(ns) + 8*size_t(s) + f] = tn[4+f];
            // 0165: the cells of the second-order fluxes
            if(order2)
            for(int f=0; f<8; ++f)
            nb[12*size_t(ns) + 8*size_t(s) + f] = top->so[8*size_t(s)+f];
        continue;
        }

    nb[4*s] = code(ci-1,cj);
    nb[4*s+1] = code(ci+1,cj);
    nb[4*s+2] = code(ci,cj-1);
    nb[4*s+3] = code(ci,cj+1);

        // A 796 2: the cells next to it and two away whose spectra the second-order fluxes take (usable: wet, in
        // the solved area), as slots; such a cell without a slot keeps the sweeps on the CPU
        if(order2)
        {
        static const int di_[8] = {-1,1,0,0,-2,2,0,0}, dj_[8] = {0,0,-1,1,0,0,-2,2};
            for(int k=0; k<8; ++k)
            {
            const int ni = ci + di_[k], nj = cj + dj_[k];
            const int sl = usable(p,e,ni,nj)!=nullptr ? c.slot_of(ni,nj) : -1;
            if(usable(p,e,ni,nj)!=nullptr && sl<0)
            so_miss = true;
            nb[4*size_t(ns) + 8*size_t(s) + k] = sl;
            }
        }
    }
    if(so_miss)
    {
    why = "second-order fluxes (A 796 2) with cells outside the sweep";
    return false;
    }

    // k, c_g, the refraction factor sig/sinh(2kd), the depth gradients, the mesh widths; 0099: the currents, their
    // gradients, dd/dt + U dd/dx + V dd/dy and whether the cell refracts and shifts the frequency (threads)
    float *cu = dv.sw_cu();
    std::atomic<int> next(0), ncur(0), nfs(0);
    run_threads(std::max(1,std::min(nthreads,ns/1024)),[&](int)
    {
    for(;;)
    {
    const int a = next.fetch_add(256,std::memory_order_relaxed);
    if(a>=ns)
    break;
    for(int s=a; s<std::min(a+256,ns); ++s)
    {
    const int ci = c.ci[s], cj = c.cj[s];
    if(e->wet(ci,cj)!=1)
    continue;

    const float *kc = e->kw->spec(ci,cj), *cgc = e->cg->spec(ci,cj);
    const double d = e->depth(ci,cj);
    const bool kin = (e->refr(ci,cj)==1);
        for(int l=0; l<nsg; ++l)
        {
        cg[size_t(s)*nsg+l] = cgc[l];
        kk[size_t(s)*nsg+l] = kc[l];
        ar[size_t(s)*nsg+l] = kin ? float(seastate_refraction(g.sig[l],kc[l],d)) : 0.0f;
        }

    int i = ci, j = cj;
    dd[4*s] = float(e->ddx(ci,cj));
    dd[4*s+1] = float(e->ddy(ci,cj));
    dd[4*s+2] = top!=nullptr ? top->rdx[size_t(s)] : float(1.0/p->DXN[IP]);
    dd[4*s+3] = top!=nullptr ? top->rdy[size_t(s)] : float(1.0/p->DYN[JP]);

    // 0099: as seastate_implicit::cell
    const double U = e->U(ci,cj), V = e->V(ci,cj);
    const double dUdx = e->dUdx(ci,cj), dUdy = e->dUdy(ci,cj), dVdx = e->dVdx(ci,cj), dVdy = e->dVdy(ci,cj);
    const double dep = e->dddt(ci,cj) + U*e->ddx(ci,cj) + V*e->ddy(ci,cj);
    const bool fsc = fshift && kin && (dep!=0.0 || dUdx!=0.0 || dUdy!=0.0 || dVdx!=0.0 || dVdy!=0.0);
    float *u = cu + 8*size_t(s);
    u[0] = float(U); u[1] = float(V); u[2] = float(dUdx); u[3] = float(dUdy); u[4] = float(dVdx); u[5] = float(dVdy);
    u[6] = float(dep);
    u[7] = float((kin ? 1 : 0) | (fsc ? 2 : 0));
    if(U!=0.0 || V!=0.0 || dUdx!=0.0 || dUdy!=0.0 || dVdx!=0.0 || dVdy!=0.0)
    ncur.fetch_add(1,std::memory_order_relaxed);
    if(fsc)
    nfs.fetch_add(1,std::memory_order_relaxed);
    }
    }
    });

    // 0127: the rows of c_g and the currents of the neighbours across a refinement boundary
    if(top!=nullptr)
    {
    std::copy(top->xcg.begin(),top->xcg.end(),cg + size_t(ns)*nsg);
        for(int k=0; k<top->nx; ++k)
        {
        cu[8*size_t(ns+k)] = top->xuv[2*size_t(k)];
        cu[8*size_t(ns+k)+1] = top->xuv[2*size_t(k)+1];
        if(cu[8*size_t(ns+k)]!=0.0f || cu[8*size_t(ns+k)+1]!=0.0f)
        ncur.fetch_add(1,std::memory_order_relaxed);
        }
    }

    dsw.cur = ncur.load()>0;
    dsw.fs = nfs.load()>0;
    // 0099, 0101: k_sweepf holds the frequencies of a cell in one threadgroup (with the frequency shift, the tail of ST4)
    if((dsw.fs || (src->param().st4 && src->param().st4p.tail)) && nsig>256)
    {
    why = "the frequency shift or the tail of ST4 with more than 256 frequencies";
    return false;
    }
    // 0099: k_sweepf keeps the rows of the quadrant of a cell in the threadgroup memory
    if(dsw.fs)
    for(int m=0; m<nd; ++m)
    if(dsw.qw[m]>24)    // the threadgroup memory of k_sweepf
    {
    why = "the frequency shift with more than 24 directions in a quadrant";
    return false;
    }

    // the boundary spectra
    float *B = dv.sw_bnd(int(dsw.bsrc.size()));
    const size_t nbin = size_t(g.nbin);
    for(size_t n=0; n<dsw.bsrc.size(); ++n)
    {
    const int s = dsw.bsrc[n].first, k = dsw.bsrc[n].second;
    const float *src_ = (s<0) ? Nb.data() : Nbs[s]->data() + size_t(k)*nbin;
    std::copy(src_,src_+nbin,B+n*nbin);
    }

    // A 737 1 (Battjes-Janssen): the maximum energy of every cell
    const seastate_source_param &sp = src->param();
    dsw.cap = (sp.emax && sp.breaking && sp.breaking_model==1);
    dsw.emx.assign(dsw.cap ? ns : 0,0.0);
    if(dsw.cap)
    for(int s=0; s<ns; ++s)
    {
    const double hm = sp.gamma*e->depth(c.ci[s],c.cj[s]);
    dsw.emx[s] = 0.25*hm*hm;
    }
    dsw.et.assign(dsw.cap ? ns : 0,0.0);

    // per slot of the settled-cell arrays (A 782)
    if(sact->on)
    {
    const shared_active &A = *sact;
    dsw.aidx.resize(ns);
    for(int s=0; s<ns; ++s)
    dsw.aidx[s] = int(size_t(c.ci[s]-A.imin)*A.nj + (c.cj[s]-A.jmin));
    }

    return true;
}

// before the fill of every iteration: in a new time step whether the device sweeps and the arrays of the cells
void seastate_implicit::device_sweep_prepare(lexer *p, fdm_seastate *e, const seastate_store *N0, const vector<float> &Nb,
                                             const int side[4], bool fshift)
{
    if(sdev==nullptr || !scache->all)
    return;

    device_setup(e);
    seastate_device &dv = *sdev;
    const double key = p->simtime + 1.0e-9*double(p->count);
    if(!dsw.init || key!=dsw.key)
    {
    device_sweep_out();         // 0096: the blocks of the last step (the transport has brought them back already)
    std::string why;
    const bool was = dsw.on;
    dsw.on = device_sweep_step(p,e,N0,Nb,side,fshift,why);
    // 0096: the quadrant blocks kept from iteration to iteration where the fill can read them (all source terms on the
    // device)
    {
    const seastate_source_param &sk = src->param();
    // 0104, 0126: with the DIA where the device evaluates it per cell (k_mpcell, k_dcell)
    dsw.keep = dsw.on && device_terms() && (!sk.dia || dv.mp_cells());
    dv.sweep_sums(dsw.keep);        // 0106: the sums of the rows with the blocks, where they are kept
    // 0107: no kept terms where the terms are local (no DIA, no triads, no ST4): the sweeps of the device evaluate P
    // and D of their rows. Every cell is then solved by the device: with the maximum energy (A 737 1) not with the
    // limiter of Hersbach and Janssen (its scaled cells are solved by the CPU) nor with the quadrants at the same time
    const bool lim2 = sk.komen && sk.limiter>0.0 && sk.limiter_type==1;
    // (REEF3D_SEASTATE_KEPT in the environment: the kept terms as before, for a comparison)
    static const bool keptenv = (std::getenv("REEF3D_SEASTATE_KEPT")!=nullptr);

    // All quadrants of an iteration at the same time: more cells per step of the device (a key until 0139, N 69). One after
    // the other: with cells to scale (A 737 1), where the terms are local (without kept terms it is faster) or the CPU solves
    // those cells; with the frequency shift (0099) and the tail of ST4 (0101), which take the values of the sweep before.
    // (REEF3D_SEASTATE_QUADRANTS in the environment: 0 one after the other, 1 at the same time, for a comparison)
    {
    static const char *qenv = std::getenv("REEF3D_SEASTATE_QUADRANTS");
    dsw.qc = qenv!=nullptr ? std::atoi(qenv)!=0 : !(dsw.cap && (lim2 || dv.terms_local()));
    if(dsw.fs || (sk.st4 && sk.st4p.tail && sk.wind))
    dsw.qc = false;
    }
    dsw.jit = !keptenv && dsw.on && device_terms() && dv.terms_local() && (!dsw.cap || (!lim2 && !dsw.qc));
    dv.sweep_jit(dsw.jit);
    dsw.jit = dv.sweep_jit();
    }
    dsw.key = key;
    dsw.n0load = true;
    dsw.gen = -1;
        if(p->mpirank==0 && (top==nullptr || dsw.on) && (!dsw.init || was!=dsw.on || (!dsw.on && why!=dsw.why)))
        {
        if(dsw.on)
        cout<<"SEASTATE solver (N 60): the sweeps on the "<<dv.name()<<(top!=nullptr ? " (the cells of the refined grid as one list" : " (cell diagonals")<<(dsw.qc ? ", all quadrants at the same time" : ", one quadrant after the other")<<(dsw.jit ? ", no kept source terms" : "")<<")"<<endl;
        else
        cout<<"SEASTATE solver (N 60): the sweeps on the CPU: "<<why<<endl;
        }
    dsw.why = dsw.on ? std::string() : why;
    dsw.init = true;
    }
}

// 0127: at the start of a time step: whether the device takes all sweeps of the refined grid
bool seastate_implicit::topology_ready(lexer *p, fdm_seastate *e, const seastate_store *N0, const vector<float> &Nb,
                                       const int side[4], bool fshift, std::string &why)
{
    suse = source_kept();
    if(!suse)
    {
    why = "no wind input or DIA with the source terms once per iteration (A 767 1)";
    return false;
    }
    scache_alloc(p,e);
    if(!device_on() || !scache->all)
    {
    why = "the device does not cover the source terms";
    return false;
    }
    const seastate_source_param &sp = src->param();
    if(sp.emax && sp.breaking && sp.breaking_model==1 && sp.komen && sp.limiter>0.0 && sp.limiter_type==1)
    {
    why = "the limiter of A 769 1 together with the maximum energy (A 737 1)";
    return false;
    }
    device_sweep_prepare(p,e,N0,Nb,side,fshift);
        if(dsw.on && sp.dia && !sdev->mp_cells())
        {
        why = "the DIA of a cell does not fit into the threadgroup memory";
        return false;
        }
    why = dsw.why;
    return dsw.on;
}

// the sweep of quadrant q on the device; false: the CPU sweeps (the case or this iteration is not covered)
bool seastate_implicit::device_sweep(lexer *p, fdm_seastate *e, int q, const seastate_store *N0, double rdt,
                                     const vector<float> &Nb, const int side[4], bool refraction, bool fshift)
{
    if(sdev==nullptr || !suse || !device_on() || !scache->all || !dsw.init)
    return false;

    source_cache &c = *scache;
    seastate_device &dv = *sdev;
    const int ns = int(c.ci.size());

    if(!dsw.on)
    {
    ++dsw.cpu;
    return false;
    }

    const auto t0 = dsw_clk::now();

    // a new iteration (the fill of qfill came before): the cells to solve; the cells the device did not fill (the
    // maximum energy scales them at their solve) are solved by the CPU, in their place in the sweep
    if(dsw.gen!=sgen)
    {
    dsw.gen = sgen;
    dsw.rest = false;
    int *need = dv.sw_need();
    float *hj = dv.sw_hj();
    const shared_active *A = sact->on ? sact.get() : nullptr;
    int *jx = dv.sw_jx();
    float *jsc = dv.sw_sc();
    dsw.cpuc.assign(ns,0);
    // 0096: by threads (the slots are independent)
    auto slots = [&](int s0, int s1)
    {
        for(int s=s0; s<s1; ++s)
        {
        const int ci = c.ci[s], cj = c.cj[s];
        int nd = (e->wet(ci,cj)==1) ? 1 : 0;
        if(nd && A!=nullptr && A->use && !A->need[size_t(dsw.aidx[s])])
        nd = 0;
        if(nd && !(c.dev[s]!=0 && c.gen[s]==sgen))
        dsw.cpuc[s] = 1;
        need[s] = nd;
        hj[s] = c.hj[s];
        if(dsw.cap)
        dsw.et[s] = c.etot[s];
            // 0107: no cell of the fill yet, not scaled in this iteration
            if(jx!=nullptr)
            {
            jx[5*size_t(s)] = -1;
            jx[5*size_t(s)+1] = 0; jx[5*size_t(s)+2] = 0; jx[5*size_t(s)+3] = 0; jx[5*size_t(s)+4] = 0;
            jsc[s] = 1.0f;
            }
        }
    };
    const int nts = std::max(1,std::min(nthreads,ns/4096));
    if(nts<=1)
    slots(0,ns);
    else
    run_threads(nts,[&](int t) {slots(int(long(ns)*t/nts),int(long(ns)*(t+1)/nts));});

    // 0093: the spectra of this iteration into the quadrant blocks of the sweeps (N_old as well in the first iteration
    // of a step); the pool holds them again after the last sweep of the iteration (device_sweep_out)
    std::string el;
        if(!dsw.qin)
        {
            if(!dv.sweep_load(N0!=nullptr && dsw.n0load,el))
            {
            cout<<endl<<"SEASTATE device (N 60): "<<el<<endl<<endl;
            MPI_Abort(reef3d_comm(),1);
            }
        ++dsw.loads;
        }
    dsw.n0load = false;
    dsw.qin = true;

    // 0094: per slot its cell of the fill of this iteration (-1: none)
    dsw.fidx.assign(ns,-1);
    {
    const int na = int(c.act.size());
    auto fx = [&](int n0, int n1)
    {
        for(int n=n0; n<n1; ++n)
        {
        dsw.fidx[size_t(c.act[size_t(n)])] = n;
        if(jx!=nullptr)
        jx[5*size_t(c.act[size_t(n)])] = n;
        }
    };
    const int ntf = std::max(1,std::min(nthreads,na/4096));
    if(ntf<=1)
    fx(0,na);
    else
    run_threads(ntf,[&](int t) {fx(int(long(na)*t/ntf),int(long(na)*(t+1)/ntf));});
    }
    }

    if(dsw.rest)
    {
    ++dsw.cpu;
    dsw.wall += std::chrono::duration<double>(dsw_clk::now()-t0).count();
    return false;
    }

    // the cells the CPU solves in this sweep: not filled by the device, or (A 737 1) above the maximum energy by their
    // E_tot after the sweeps of this iteration so far (a little below the maximum to be safe: cell() decides). Their
    // solve depends only on their own spectrum and the upwind neighbours, so the device solves the diagonals up to
    // theirs (without them), the CPU solves them (cellw, as its sweep would; the cells of a diagonal by threads), the
    // device goes on. A diagonal with such cells costs a wait of the device (Widar 250 m, a quarter of the diagonals:
    // about 0.1 s for a sweep; the CPU sweep of the quadrant 0.8 s, the device 0.16 s), so the diagonals are not
    // limited; more than half of the cells to solve for the CPU: the CPU sweeps the rest of the iteration
    int *need = dv.sw_need();
    dsw.kq.clear();
    int nneed = 0;
    for(int s=0; s<ns; ++s)
    if(need[s]!=0)
    {
    ++nneed;
    if(dsw.cpuc[s]!=0 || (dsw.cap && dsw.et[s]>(1.0-1.0e-4)*dsw.emx[s]))
    dsw.kq.push_back(s);
    }

    const std::vector<int> &dpos = dsw.dpos[q];
    std::sort(dsw.kq.begin(),dsw.kq.end(),[&](int a, int b) {return dpos[a]<dpos[b] || (dpos[a]==dpos[b] && a<b);});


    const seastate_grid &g = *e->grid;
    const seastate_source_param &sp = src->param();
    auto makeP = [&](int qq)
    {
    seastate_sweep_par R;
    R.q = qq;
    R.ma = m0[qq];
    R.nq = m1[qq]-m0[qq]+1;
    R.mlo = g.prev(R.ma);
    R.mhi = g.next(R.ma+R.nq-1);
    R.col0 = c.qoff[qq];
    R.refr = refraction ? 1 : 0;
    R.lim = (sp.komen && sp.limiter>0.0) ? (sp.limiter_type==1 ? 2 : 1) : 0;
    R.hasnup = (src->upper()!=nullptr) ? 1 : 0;
    R.act = (sact->on || dsw.cap) ? 1 : 0;
    R.rdt = float(rdt);
    R.limiter = float(sp.limiter);
    R.limdt = float(sp.limiter_dt);
    R.so = order2 ? 1 : 0;
    R.cur = dsw.cur ? 1 : 0;
    R.comp = top!=nullptr ? 1 : 0;
    R.fs = dsw.fs ? 1 : 0;
    R.tail = (sp.st4 && sp.st4p.tail && sp.wind) ? 1 : 0;      // 0101: the diagnostic tail of ST4 (sdw_tail)
    return R;
    };
    const seastate_sweep_par P = makeP(q);

    // 0094: the cells the maximum energy scales on the device, in the sweep (all source terms on the device, the
    // DIA per cell (0104, 0126), not the limiter of Hersbach and Janssen); else on the CPU within it, or the CPU sweeps the rest of the iteration
    bool gcap = dsw.cap && device_terms() && (!sp.dia || dv.mp_cells()) && P.lim!=2;
    for(int s : dsw.kq)
    if(dsw.fidx[size_t(s)]<0)
    gcap = false;

    // 0107: without kept terms the CPU cannot solve a cell of the sweep (its solve takes and keeps them); 0127: nor a cell
    // of a refined grid
    if((dsw.jit || top!=nullptr) && !gcap && !dsw.kq.empty())
    {
    cout<<endl<<"SEASTATE device (N 60): "<<dsw.kq.size()<<" cells to solve without source terms of the fill of this iteration"<<endl<<endl;
    MPI_Abort(reef3d_comm(),1);
    }

    if(!gcap && 2*dsw.kq.size()>size_t(nneed))
    {
    device_sweep_out();
    dsw.rest = true;
    ++dsw.rests;
    ++dsw.cpu;
    dsw.wall += std::chrono::duration<double>(dsw_clk::now()-t0).count();
    return false;
    }

    // A 782: the change of every solved cell added up, its energy in the quadrant; A 737 1: its E_tot. 0106: summed
    // over the frequencies by the device after the last diagonal (sw_asum: 3 floats per slot)
    auto actsum = [&](int qq, const float *as)
    {
    shared_active &A = *sact;
    const bool am = sact->on;
    const int *needc = dv.sw_need();
    const int nt = std::max(1,std::min(nthreads,ns/16384));
    auto part = [&](int s0, int s1)
    {
        for(int s=s0; s<s1; ++s)
        if(needc[s]!=0)
        {
            if(am)
            {
            const size_t cc = size_t(dsw.aidx[s]);
            A.dE[cc] += as[3*size_t(s)];
            A.Ea[cc*4+qq] = as[3*size_t(s)+1];
            }
        if(dsw.cap)
        dsw.et[s] += double(as[3*size_t(s)+2]);
        }
    };
    if(nt<=1)
    part(0,ns);
    else
    run_threads(nt,[&](int t) {part(int(long(ns)*t/nt),int(long(ns)*(t+1)/nt));});
    };

    // 0094: E_tot of a slot from the quadrant blocks (as from the pool for the cells of the CPU)
    auto etq = [&](int sl) -> double
    {
    const seastate_grid &g3 = *e->grid;
    const float *Nq = dv.sw_q() + size_t(sl)*size_t(nsig)*ndir;
    double et = 0.0;
        for(int l=0; l<nsig; ++l)
        {
        double r = 0.0;
        for(int m=0; m<ndir; ++m)
        r += double(Nq[dsw.qm[m] + l*dsw.qw[m]])*g3.wth[m];
        et += r*dsw.we[l];
        }
    return et;
    };
    // 0094: after a sweep with cells the device scaled: what the sweep of qfill keeps of a cell it evaluates (as
    // cell does), E_tot of the cells
    auto capdone = [&](const std::vector<seastate_cap> &cv)
    {
    const float *cp = dv.cell_par();
    const int *cs = dv.cap_s();
        for(size_t i=0; i<cv.size(); ++i)
        {
        const seastate_cap &x = cv[i];
            // 0109: ST4, the root of the evaluation of a scaled cell (as lag_end)
            if(sp.st4 && (x.mode==3 || cs[i]!=0))
            {
            const long wc = warm_cell(c.ci[size_t(x.slot)],c.cj[size_t(x.slot)]);
            const float *q4 = dv.st4() + 16*size_t(x.cell);
                if(wc>=0)
                {
                const bool w = q4[0]>0.0f && q4[6]<0.5f;
                swarm->tw[wc] = w ? q4[10] : 0.0f;
                swarm->twd[wc] = w ? q4[11] : 0.0f;
                swarm->key[wc] = lag_key;
                }
            }
            if(x.mode==3 || (x.mode==2 && cs[i]!=0))
            {
            const int n = x.cell;
            c.etot[x.slot] = double(cp[16*n]);
            c.tri[x.slot] = (int(cp[16*n+1])&2)!=0 ? 1 : 0;
            c.tail[x.slot] = int16_t(sp.st4 ? int(dv.st4()[16*n+14]) : nsig);       // 0101: the tail of ST4
            c.hj[x.slot] = cp[16*n+2];
            c.gen[x.slot] = sgen;
            c.dev[x.slot] = 1;
            }
        }
        for(const seastate_cap &x : cv)
        dsw.et[x.slot] = etq(x.slot);
    dsw.gcells += long(cv.size());
    };

    // All quadrants of the iteration at the same time (dsw.qc), in the call of its first quadrant (the later calls find it
    // done). The cells for the CPU (dsw.kq) are solved by cellw in their place in every quadrant: the device solves
    // the steps up to theirs without them
    if(dsw.qc)
    {
        if(dsw.qgen==sgen)
        {
        ++dsw.sweeps;
        return true;
        }
    std::vector<seastate_sweep_par> PP(4);
    std::vector<int> qs;
        for(int qq=0; qq<4; ++qq)
        if(m1[qq]>=m0[qq])
        {
        PP[qq] = makeP(qq);
        qs.push_back(qq);
        }
    std::vector<std::array<int,3>> brk;      // (step, quadrant, slot)
    for(int s : dsw.kq)
    for(int qq : qs)
    brk.push_back({dsw.dpos[qq][s],qq,s});
    std::sort(brk.begin(),brk.end());

        // 0094: the cells the maximum energy scales by the device, at their step
        if(gcap)
        {
        std::string err2;
        std::vector<seastate_cap> cv;
            for(const auto &x : brk)
            {
            seastate_cap y;
            y.slot = x[2]; y.cell = dsw.fidx[size_t(x[2])]; y.step = x[0]; y.q = x[1];
            y.mode = (x[1]==c.qfill) ? (dsw.cpuc[size_t(x[2])]!=0 ? 3 : 2) : 1;
            cv.push_back(y);
            }
            if(!dv.cap_set(cv,err2) || !dv.sweep_qc(PP.data(),qs.data(),int(qs.size()),0,-1,err2))
            {
            cout<<endl<<"SEASTATE device (N 60): "<<err2<<endl<<endl;
            MPI_Abort(reef3d_comm(),1);
            }
            if(P.act!=0)
            for(int qq : qs)
            actsum(qq,dv.sw_asum()+size_t(qq)*3*ns);
        capdone(cv);
        dsw.qgen = sgen;
        device_sweep_end();
        ++dsw.sweeps;
        dsw.wall += std::chrono::duration<double>(dsw_clk::now()-t0).count();
        return true;
        }

        {
        std::string err2;
        auto gpu = [&](int k0, int k1)
        {
            if(!dv.sweep_qc(PP.data(),qs.data(),int(qs.size()),k0,k1,err2))
            {
            cout<<endl<<"SEASTATE device (N 60): "<<err2<<endl<<endl;
            MPI_Abort(reef3d_comm(),1);
            }
        };
        for(int s : dsw.kq)
        need[s] = 0;
        int k0 = 0;
        std::vector<std::pair<int,int>> L;
            for(size_t k=0; k<brk.size(); )
            {
            const int st = brk[k][0];
            gpu(k0,st+1);
            L.clear();
            for(; k<brk.size() && brk[k][0]==st; ++k)
            L.push_back({brk[k][1],brk[k][2]});
            device_sweep_cpu(p,e,L,N0,rdt,Nb,side,refraction,fshift);
            ++dsw.breaks;
            k0 = st+1;
            }
        gpu(k0,-1);
        dsw.cpucells += long(brk.size());

            if(P.act!=0)
            for(int qq : qs)
            actsum(qq,dv.sw_asum()+size_t(qq)*3*ns);

        const seastate_grid &g2 = *e->grid;
            for(int s : dsw.kq)
            {
            need[s] = 1;
                if(dsw.cap)
                {
                const float *Nc = e->N->spec(c.ci[s],c.cj[s]);
                double et = 0.0;
                    for(int l=0; l<nsig; ++l)
                    {
                    double r = 0.0;
                    for(int m=0; m<ndir; ++m)
                    r += double(Nc[g2.bin(l,m)])*g2.wth[m];
                    et += r*dsw.we[l];
                    }
                dsw.et[s] = et;
                }
            }

        dsw.qgen = sgen;
        device_sweep_end();
        ++dsw.sweeps;
        dsw.wall += std::chrono::duration<double>(dsw_clk::now()-t0).count();
        return true;
        }
    }

    std::string err;
    auto gpu = [&](int d0, int d1)
    {
        if(!dv.sweep(P,d0,d1,err))
        {
        cout<<endl<<"SEASTATE device (N 60): "<<err<<endl<<endl;
        MPI_Abort(reef3d_comm(),1);
        }
    };

    // 0094: the cells the maximum energy scales by the device, at their diagonal, in one command buffer
    if(gcap)
    {
    std::vector<seastate_cap> cv;
        for(int s : dsw.kq)
        {
        seastate_cap y;
        y.slot = s; y.cell = dsw.fidx[size_t(s)]; y.step = dpos[s]; y.q = q;
        y.mode = (q==c.qfill) ? (dsw.cpuc[size_t(s)]!=0 ? 3 : 2) : 1;
        cv.push_back(y);
        }
    std::stable_sort(cv.begin(),cv.end(),[](const seastate_cap &x, const seastate_cap &y){return x.step<y.step;});
        if(!dv.cap_set(cv,err))
        {
        cout<<endl<<"SEASTATE device (N 60): "<<err<<endl<<endl;
        MPI_Abort(reef3d_comm(),1);
        }
    gpu(0,-1);
    if(P.act!=0)
    actsum(q,dv.sw_asum());
    capdone(cv);

    int qlast = -1;
    for(int qq=0; qq<4; ++qq)
    if(m1[qq]>=m0[qq])
    qlast = qq;
    if(q==qlast)
    device_sweep_end();

    ++dsw.sweeps;
    dsw.wall += std::chrono::duration<double>(dsw_clk::now()-t0).count();
    return true;
    }

    for(int s : dsw.kq)
    need[s] = 0;

    int d0 = 0;
    std::vector<std::pair<int,int>> L;
    for(size_t k=0; k<dsw.kq.size(); )
    {
    const int d = dpos[dsw.kq[k]];
    gpu(d0,d+1);
    L.clear();
    for(; k<dsw.kq.size() && dpos[dsw.kq[k]]==d; ++k)
    L.push_back({q,dsw.kq[k]});
    device_sweep_cpu(p,e,L,N0,rdt,Nb,side,refraction,fshift);
    ++dsw.breaks;
    d0 = d+1;
    }
    gpu(d0,-1);
    dsw.cpucells += long(dsw.kq.size());

    if(P.act!=0)
    actsum(q,dv.sw_asum());

    // the cells the CPU solved: back into the set, their E_tot as the CPU left it
    const seastate_grid &gg = *e->grid;
    for(int s : dsw.kq)
    {
    need[s] = 1;
        if(dsw.cap)
        {
        const float *Nc = e->N->spec(c.ci[s],c.cj[s]);
        double et = 0.0;
            for(int l=0; l<nsig; ++l)
            {
            double r = 0.0;
            for(int m=0; m<ndir; ++m)
            r += double(Nc[gg.bin(l,m)])*gg.wth[m];
            et += r*dsw.we[l];
            }
        dsw.et[s] = et;
        }
    }

    // the last quadrant of the iteration: the spectra back into the pool
    int qlast = -1;
    for(int qq=0; qq<4; ++qq)
    if(m1[qq]>=m0[qq])
    qlast = qq;
    if(q==qlast)
    device_sweep_end();

    ++dsw.sweeps;
    dsw.wall += std::chrono::duration<double>(dsw_clk::now()-t0).count();
    return true;
}

// 0093: the spectra of the sweeps back into the pool of the solver (after the last sweep of an iteration on the
// device, or before the CPU sweeps the rest of it)
void seastate_implicit::device_sweep_out()
{
    if(!dsw.qin)
    return;
    std::string err;
        if(!sdev->sweep_store(err))
        {
        cout<<endl<<"SEASTATE device (N 60): "<<err<<endl<<endl;
        MPI_Abort(reef3d_comm(),1);
        }
    dsw.qin = false;
    ++dsw.stores;
}

// 0096: after the last sweep of an iteration on the device: the spectra stay in the quadrant blocks where the fill of
// the next iteration reads them (dsw.keep), else back into the pool
void seastate_implicit::device_sweep_end()
{
    if(!dsw.keep)
    device_sweep_out();
}

// 0096: Hs of every wet cell of the rank from the quadrant blocks (hs_cells of the transport from the pool). 0097: the
// check that every wet cell has a slot once per step. 0098: Hs of the slots on the device (sweep_hs, single precision)
bool seastate_implicit::device_hs(lexer *p, fdm_seastate *e, std::vector<double> &hs, int nt, double &hmax)
{
    if(!dsw.qin || sdev==nullptr || !scache)
    return false;

    const source_cache &c = *scache;
    const seastate_grid &g = *e->grid;
    const int ns = int(c.ci.size());
    auto counted = [&](int i, int j) -> bool
    {
        return p->flagslice4[(i-p->imin)*p->jmax + (j-p->jmin)]>0 && e->wet(i,j)==1;
    };

    // every wet cell has a slot (device_sweep_step); else from the pool. Once per step (dsw.key)
    if(dsw.hskey!=dsw.key)
    {
    long nw = 0, nsw = 0;
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    if(counted(i,j))
    ++nw;
    for(int s=0; s<ns; ++s)
    if(counted(c.ci[s],c.cj[s]))
    ++nsw;
    dsw.hsok = (nsw==nw);
    dsw.hskey = dsw.key;
    }
    if(!dsw.hsok)
    {
    device_sweep_out();
    return false;
    }

    // 0098: Hs of every slot on the device (seastate_param::hs in single precision: the host read 4.6 GB a pass at
    // Widar 250 m, 65 ms an iteration), the wet cells of the rank taken from it
    {
    std::vector<float> hw(size_t(2*nsig+ndir+1));
    for(int l=0; l<nsig; ++l)
    {
    hw[size_t(l)] = float(g.sig[l]);
    hw[size_t(nsig+l)] = float(g.dsig[l]);
    }
    for(int m=0; m<ndir; ++m)
    hw[size_t(2*nsig+m)] = float(g.wth[m]);
    hw[size_t(2*nsig+ndir)] = float(g.dtheta);
    std::string err;
        if(!sdev->sweep_hs(hw,err))
        {
        cout<<endl<<"SEASTATE device (N 60): "<<err<<endl<<endl;
        MPI_Abort(reef3d_comm(),1);
        }
    }
    const float *hd = sdev->sw_hs();
    nt = std::max(1,std::min(nt,ns/4096));
    std::vector<double> hm(size_t(nt),0.0);
    run_threads(nt,[&](int t)
    {
        double mx = 0.0;
        const int s0 = int(long(ns)*t/nt), s1 = int(long(ns)*(t+1)/nt);
        for(int s=s0; s<s1; ++s)
        {
        const int i = c.ci[s], j = c.cj[s];
        if(!counted(i,j))
        continue;
        const double h = double(hd[s]);
        hs[size_t(i)*p->knoy+j] = h;
        mx = std::max(mx,h);
        }
    hm[size_t(t)] = mx;
    });
    hmax = *std::max_element(hm.begin(),hm.end());
    return true;
}

// 0093: slots between the pool and the quadrant blocks of the sweeps (to: into the pool), by threads
void seastate_implicit::device_sweep_sync(fdm_seastate *e, const std::vector<int> &slots, bool to)
{
    seastate_device &dv = *sdev;
    float *pool = e->N->pool_data();
    float *Q = dv.sw_q();
    float *rs = dv.sw_rs();
    const int *off = dv.sw_off();
    const int nd = ndir, nbin = nsig*ndir;
    const int *qm = dsw.qm.data(), *qw = dsw.qw.data();
    auto one = [&](int s)
    {
    float *Np = pool + off[s];
    float *Nq = Q + size_t(s)*nbin;
        for(int l=0; l<nsig; ++l)
        for(int m=0; m<nd; ++m)
        {
        float &a = Np[l*nd + m];
        float &b = Nq[qm[m] + l*qw[m]];
        if(to)
        a = b;
        else
        b = a;
        }
        // 0106: the sums of the rows of a slot the host wrote into the blocks (as sdw_rsum)
        if(!to && rs!=nullptr)
        for(int l=0; l<nsig; ++l)
        {
        float *r = rs + (size_t(s)*nsig + l)*4;
            for(int q=0; q<4; ++q)
            {
            float a = 0.0f;
            if(m0[q]<=m1[q])
            for(int m=m0[q]; m<=m1[q]; ++m)
            a += Nq[qm[m] + l*qw[m]];
            r[q] = a;
            }
        }
    };
    const int n = int(slots.size());
    const int nt = std::max(1,std::min(nthreads,n/4));
    if(nt<=1)
    {
    for(int s : slots)
    one(s);
    return;
    }
    std::atomic<int> next(0);
    run_threads(nt,[&](int)
    {
        for(;;)
        {
        const int k = next.fetch_add(1,std::memory_order_relaxed);
        if(k>=n)
        break;
        one(slots[size_t(k)]);
        }
    });
}

// the cells the CPU solves at one diagonal (step) of a sweep of the device: quadrant after quadrant (in order, as
// before), the cells of a quadrant by threads with the copies of the solver (as sweep_threads); no cell of a diagonal
// is a neighbour of another (A 796 2: nor two away), so the result is that of one cell after the other
void seastate_implicit::device_sweep_cpu(lexer *p, fdm_seastate *e, const std::vector<std::pair<int,int>> &L,
                                         const seastate_store *N0, double rdt, const vector<float> &Nb, const int side[4],
                                         bool refraction, bool fshift)
{
    const source_cache &c = *scache;
    auto one = [&](seastate_implicit *sv, int qq, int s)
    {
    const int ci = c.ci[s], cj = c.cj[s];
    sv->cellw(p,e,qq,ci,cj,N0!=nullptr ? N0->spec(ci,cj) : nullptr,rdt,Nb,side,refraction,fshift);
    };

    for(size_t a=0; a<L.size(); )
    {
    size_t b = a;
    while(b<L.size() && L[b].first==L[a].first)
    ++b;
    const int qq = L[a].first, n = int(b-a);

    // 0093: the cells and the neighbours their solves read (next to them and two away) from the quadrant blocks of
    // the sweeps into the pool, the cells back after their solves
    {
    const int nsl = int(scache->ci.size());
    const int *nbv = sdev->sw_nb();
    dsw.syn.clear();
        for(size_t k=a; k<b; ++k)
        {
        const int sc = L[k].second;
        dsw.syn.push_back(sc);
        for(int f=0; f<4; ++f)
        if(nbv[4*sc+f]>=0)
        dsw.syn.push_back(nbv[4*sc+f]);
        if(order2)
        for(int f=0; f<8; ++f)
        if(nbv[4*nsl + 8*sc + f]>=0)
        dsw.syn.push_back(nbv[4*nsl + 8*sc + f]);
        }
    std::sort(dsw.syn.begin(),dsw.syn.end());
    dsw.syn.erase(std::unique(dsw.syn.begin(),dsw.syn.end()),dsw.syn.end());
    device_sweep_sync(e,dsw.syn,true);
    }

    const int nt = std::min(nthreads,n);

        if(nt<=1)
        for(size_t k=a; k<b; ++k)
        one(this,qq,L[k].second);
        else
        {
        // the copies of the solver and of the source terms for the threads 1..nt-1 (made once, Phase 12)
        worker_cache &W = workers;
        if(W.from!=src)
        {
        W.wk.clear();
        W.ws.clear();
        W.from = src;
        }
        while(int(W.wk.size())<nt)
        {
        W.wk.push_back(std::make_shared<seastate_implicit>(*this));
        W.ws.push_back(src!=nullptr ? std::make_shared<seastate_source>(*src) : nullptr);
        }
        std::vector<seastate_implicit*> sol(nt,this);
            for(int t=1; t<nt; ++t)
            {
            seastate_implicit *w = W.wk[t].get();
            w->copy_config(*this);
                if(src!=nullptr)
                {
                W.ws[t]->sync_param(*src);
                w->src = W.ws[t].get();
                }
            sol[t] = w;
            }

        std::atomic<size_t> next(a);
            run_threads(nt,[&](int t)
            {
                for(;;)
                {
                const size_t k = next.fetch_add(1,std::memory_order_relaxed);
                if(k>=b)
                break;
                one(sol[t],qq,L[k].second);
                }
            });
        }
    dsw.syn.clear();
    for(size_t k=a; k<b; ++k)
    dsw.syn.push_back(L[k].second);
    device_sweep_sync(e,dsw.syn,false);
    a = b;
    }
}
