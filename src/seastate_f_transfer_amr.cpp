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

#include"seastate_f.h"
#include"seastate_transfer.h"
#include"seastate_amr.h"
#include"fdm_seastate.h"
#include"seastate_grid.h"
#include"seastate_store.h"
#include"seastate_param.h"
#include"seastate_source.h"
#include"seastate_implicit.h"
#include"seastate_exchange.h"
#include"sliceint4.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>
#include<cmath>

/*--------------------------------------------------------------------
Phase 50: diffraction from an FNPF transfer function (A 718 3) with mesh
refinement (G 1)

Every patch has its own map of the transfer function on its cells, so
that K is seen at the resolution of the patch, and its own spectra of the
two further solutions of seastate_f_transfer.cpp, the companion and the
waves around the box. Both are solved with the sweeps of the refinement
(seastate_amr::iterate) in place of the spectra of the run: second_begin
exchanges the spectra of all grids, the solver of level 0, the source
terms and the held cells of the patch solvers, second_end takes them back
and sets the ring cells and the faces of the refined grids again. One
thread per rank.

The loss of the surroundings (squares over the box) is summed over the
leaf cells of all grids.
--------------------------------------------------------------------*/

struct seastate_f::tpatch
{
    seastate_amr::gview v;
    int id = 0;
    seastate_transfer *t = nullptr;                 // of the water level of the run
    std::vector<seastate_transfer*> tl;             // of the files (more than one level), else empty
    seastate_store *G = nullptr, *W = nullptr;      // the companion solution, the waves around the box
    seastate_store *W0 = nullptr;                   // ... at the start of the step (Phase 52, nonstationary)
    seastate_store *N = nullptr, *N0 = nullptr;     // the spectra of the run while one of them is solved
    sliceint4 *hG = nullptr, *hW = nullptr;         // the cells they do not solve
    std::vector<float> s;
    std::vector<double> uv;                         // the current while the companion is solved without it

    int a(int ii) const {return ii-v.pp->imin;}     // the cell in the map
    int b(int jj) const {return jj-v.pp->jmin;}
    double x(int ii) const {return v.pp->XP[ii+increment::marge];}
    double y(int jj) const {return v.pp->YP[jj+increment::marge];}
    // interior and not covered by a finer grid
    bool leaf(int ii, int jj) const
    {
    return ii>=v.ox && ii<v.ox+v.nx && jj>=v.oy && jj<v.oy+v.ny && (*v.cov)(ii,jj)==0 && v.e->wet(ii,jj)==1;
    }
    template<class F> void all(F f) const
    {
        for(int ii=v.pp->imin; ii<v.pp->imin+v.pp->imax; ++ii)
        for(int jj=v.pp->jmin; jj<v.pp->jmin+v.pp->jmax; ++jj)
        if(v.e->wet(ii,jj)==1 && v.e->N->spec(ii,jj)!=nullptr)
        f(ii,jj);
    }
    template<class F> void leaves(F f) const
    {
        for(int ii=v.ox; ii<v.ox+v.nx; ++ii)
        for(int jj=v.oy; jj<v.oy+v.ny; ++jj)
        if(leaf(ii,jj))
        f(ii,jj);
    }
};

// the maps of all files on the patches of this rank
bool seastate_f::patches_ini(lexer *p, std::string &err)
{
    const int m = increment::marge;

    for(int id=0; id<pamr->npatch(); ++id)
    {
    tpatch *c = new tpatch{pamr->patch_view(id)};
    c->id = id;
    tpat.push_back(c);
    lexer *pp = c->v.pp;
    std::vector<double> xf(pp->imax+1), yf(pp->jmax+1);
    for(int n=0; n<=pp->imax; ++n)
    xf[n] = pp->XN[n+pp->imin+m];
    for(int n=0; n<=pp->jmax; ++n)
    yf[n] = pp->YN[n+pp->jmin+m];

    // the cells next to the box as far out as the two cells of level 0
    const seastate_transfer *t0 = tlev.empty() ? ptrans : tlev[0];
    const double d = 2.01*p->DXM;
    auto use = [&](int a, int b) {return c->v.e->wet(a+pp->imin,b+pp->jmin)==1 && c->v.e->N->spec(a+pp->imin,b+pp->jmin)!=nullptr;};
    auto ring = [&](int a, int b) {return t0->near(c->x(a+pp->imin),c->y(b+pp->jmin),d);};

        for(size_t n=0; n<std::max(tlev.size(),size_t(1)); ++n)
        {
        seastate_transfer *t = new seastate_transfer;
            if(tlev.empty())
            c->t = t;
            else
            c->tl.push_back(t);
        if(!t->open((tlev.empty() ? ptrans : tlev[n])->name(),err) || !t->map(xf,yf,use,ring,err))
        return false;
        }
        if(c->t==nullptr)
        c->t = new seastate_transfer(*c->tl[0]);

    c->hG = new sliceint4(pp);
    c->hW = new sliceint4(pp);
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        {
        (*c->hG)(ii,jj) = t0->inside(c->x(ii),c->y(jj)) ? 0 : 1;
        (*c->hW)(ii,jj) = 0;
        }
    }

    return true;
}

void seastate_f::patches_stores(bool carry, bool old)
{
    for(tpatch *c : tpat)
    {
    lexer *pp = c->v.pp;
    std::vector<int> mask(size_t(pp->imax)*pp->jmax,0);
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        if(c->v.e->N->active(ii,jj))
        mask[size_t(ii-pp->imin)*pp->jmax + (jj-pp->jmin)] = 1;

        for(int k=0; k<(carry ? (old ? 3 : 2) : 1); ++k)
        {
        seastate_store *s = new seastate_store(pp->imin,pp->jmin,pp->imax,pp->jmax,e->grid->nbin,c->v.e->N->tile_size());
        s->build(mask.data());
        (k==0 ? c->G : (k==1 ? c->W : c->W0)) = s;
        }
    }
}

void seastate_f::patches_delete()
{
    for(tpatch *c : tpat)
    {
    delete c->t;
    for(seastate_transfer *t : c->tl)
    delete t;
    delete c->G;
    delete c->W;
    delete c->W0;
    delete c->hG;
    delete c->hW;
    delete c;
    }
    tpat.clear();
}

// the water level between the files b-1 and b
void seastate_f::patches_level(lexer*, size_t b, double a)
{
    for(tpatch *c : tpat)
    c->t->blend(*c->tl[b-1],*c->tl[b],a);
}

void seastate_f::patches_hold()
{
    for(tpatch *c : tpat)
        for(int ii=c->v.pp->imin; ii<c->v.pp->imin+c->v.pp->imax; ++ii)
        for(int jj=c->v.pp->jmin; jj<c->v.pp->jmin+c->v.pp->jmax; ++jj)
        (*c->hW)(ii,jj) = c->t->whole(c->a(ii),c->b(jj)) ? 1 : 0;
}

void seastate_f::patches_count(double &held, double &out)
{
    for(tpatch *c : tpat)
    c->leaves([&](int ii, int jj) {((*c->hW)(ii,jj)==1 ? held : out) += 1.0;});
}

// the companion solution next to the box
void seastate_f::patches_edges(const std::vector<float> &Nin, const std::vector<double> &c0)
{
    for(tpatch *c : tpat)
    {
    c->t->incident(*ptrans);
    c->all([&](int ii, int jj)
        {
            if((*c->hG)(ii,jj)==1 && c->t->near(c->x(ii),c->y(jj),2.01*c->v.pp->DXM*double(1<<c->v.lev)))
            edge_waves(*c->t,Nin,c0,c->a(ii),c->b(jj),c->t->offshore(c->x(ii),c->y(jj)),c->v.e->cg->spec(ii,jj),c->v.e->N->spec(ii,jj),c->G->spec(ii,jj));
        });
    }
}

void seastate_f::patches_loss_add(std::vector<double> &sum, const double box[4])
{
    for(tpatch *c : tpat)
    {
    const int m = increment::marge;
    c->t->loss_start(*e->grid,box[0],box[1],box[2],box[3]);
    c->leaves([&](int ii, int jj)
        {
            if(c->t->covers(c->a(ii),c->b(jj)))
            c->t->loss_add(*e->grid,c->a(ii),c->b(jj),(c->v.pp->XN[ii+1+m]-c->v.pp->XN[ii+m])*(c->v.pp->YN[jj+1+m]-c->v.pp->YN[jj+m]),
                           c->v.e->N->spec(ii,jj),c->G->spec(ii,jj));
        });
    for(size_t n=0; n<sum.size(); ++n)
    sum[n] += c->t->loss_sum[n];
    std::vector<double>().swap(c->t->loss_sum);
    }
}

void seastate_f::patches_loss_finish(const std::vector<double> &sum, const double box[4])
{
    for(tpatch *c : tpat)
    if(c->t->cells()>0)
    {
    c->t->loss_start(*e->grid,box[0],box[1],box[2],box[3]);
    c->t->loss_sum = sum;
    c->t->loss_finish(*e->grid);
    std::vector<double>().swap(c->t->loss_sum);
    }
}

// the corrected spectrum of a cell; carried: over to the waves around the box, and those outside
const float *seastate_f::patches_merge(tpatch &c, int ii, int jj, bool carried)
{
    const float *N = c.v.e->N->spec(ii,jj);

    if(N==nullptr || c.v.e->wet(ii,jj)!=1)
    return N;

    const float *W = (carried && c.W!=nullptr) ? c.W->spec(ii,jj) : N;

    if(!c.t->covers(c.a(ii),c.b(jj)))
    return W;

    c.t->merge(*e->grid,c.a(ii),c.b(jj),N,c.G->spec(ii,jj),W,p0A740 ? p0A741*c.v.e->depth(ii,jj) : 0.0,c.s);
    return c.s.data();
}

const float *seastate_f::patches_spectrum(fdm_seastate *ee, int ii, int jj)
{
    for(tpatch *c : tpat)
    if(c->v.e==ee)
    return patches_merge(*c,ii,jj,true);

    return ee->N->spec(ii,jj);
}

void seastate_f::patches_old()
{
    for(tpatch *c : tpat)
    if(c->W0!=nullptr)
    c->W0->copy_from(*c->W);
}

void seastate_f::patches_held(bool start)
{
    for(tpatch *c : tpat)
    if(c->W!=nullptr)
    {
        if(start)
        c->W->copy_from(*c->v.e->N);
    c->all([&](int ii, int jj)
        {
            if((*c->hW)(ii,jj)==1)
            {
            const float *N = patches_merge(*c,ii,jj,false);
            std::copy(N,N+e->grid->nbin,c->W->spec(ii,jj));
            }
        });
    }
}

void seastate_f::patches_parameters(double &hmax)
{
    seastate_param sp;

    for(tpatch *c : tpat)
    {
    fdm_seastate *q = c->v.e;
    c->all([&](int ii, int jj)
        {
        sp.compute(*e->grid,patches_merge(*c,ii,jj,true));
        q->Hs(ii,jj)     = sp.Hs;
        q->Tm01(ii,jj)   = sp.Tm01;
        q->Tm10(ii,jj)   = sp.Tm10;
        q->Tp(ii,jj)     = sp.Tp;
        q->dir(ii,jj)    = sp.dir;
        q->spread(ii,jj) = sp.spread;
        if(c->leaf(ii,jj))
        hmax = std::max(hmax,sp.Hs);
        });
    }
}

// Hs of the leaf cells that the solution solves (while it is solved)
void seastate_f::patches_hs(int which, std::vector<double> &h)
{
    for(tpatch *c : tpat)
    c->leaves([&](int ii, int jj)
        {
        if((which==0 ? *c->hG : *c->hW)(ii,jj)==0)
        h.push_back(seastate_param::hs(*e->grid,c->v.e->N->spec(ii,jj)));
        });
}

// the current of a grid out for the companion solution, true, and back, false
void seastate_f::current_still(lexer *pp, fdm_seastate *f, std::vector<double> &c, bool out)
{
    double *a[6] = {f->U.V,f->V.V,f->dUdx.V,f->dUdy.V,f->dVdx.V,f->dVdy.V};
    const size_t n = size_t(pp->imax)*pp->jmax;

    if(out)
    c.resize(6*n);

    for(int q=0; q<6; ++q)
        if(out)
        {
        std::copy(a[q],a[q]+n,c.data()+q*n);
        std::fill(a[q],a[q]+n,0.0);
        }
        else
        std::copy(c.data()+q*n,c.data()+(q+1)*n,a[q]);
}

void seastate_f::second_begin(lexer *p, ghostcell *pgc, int which)
{
    seastate_implicit *s = which==0 ? ptsolv : pwsolv;
    seastate_source *q = which==0 ? nullptr : pwsrc;

    // the companion without the current: the waves K stands for do not know it, but those of A 718 4
    if(which==0 && !ptrans->flows())
    {
    current_still(p,e,still_c,true);
        for(tpatch *c : tpat)
        current_still(c->v.pp,c->v.e,c->uv,true);
    }

    if(which==1)
    {
    if(pwsrc!=nullptr)
    pwsrc->sync_param(*psrc);
    pwsolv->second_config(*psolv,pwsrc);
    pwsolv->active_reset();
    }

    second_N = e->N;
    e->N = which==0 ? tG : tW;

    if(tpat.empty())
    {
    pex->start(p,pgc,*e->N);
    return;
    }

    if(which==0)
    ptsolv->second_config(*psolv,nullptr);
    s->threads(1);

    for(tpatch *c : tpat)
    {
    c->N = c->v.e->N;
    c->N0 = pamr->old_level(c->id,which==0 ? nullptr : c->W0);
    c->v.e->N = which==0 ? c->G : c->W;
    c->v.solv->sources(q);
    c->v.solv->hold(which==0 ? c->hG : c->hW);
    }
    second_l0 = pamr->level0_solver(s);
    pamr->active_reset();
    second_act = pamr->active_switch(which==0 ? false : pwsolv->active_on());

    // the covered cells, the halo, the ring cells and the faces from these spectra
    pamr->restored(p,pgc,[]{});
}

void seastate_f::second_end(lexer *p, ghostcell *pgc, int which)
{
    e->N = second_N;

    if(which==0 && !ptrans->flows())
    {
    current_still(p,e,still_c,false);
        for(tpatch *c : tpat)
        current_still(c->v.pp,c->v.e,c->uv,false);
    }

    if(tpat.empty())
    return;

    for(tpatch *c : tpat)
    {
    c->v.e->N = c->N;
    pamr->old_level(c->id,c->N0);
    c->v.solv->sources(psrc);
    c->v.solv->hold(nullptr);
    }
    pamr->level0_solver(second_l0);
    pamr->active_switch(second_act);
    pamr->active_reset();
    pamr->restored(p,pgc,[]{});
}

void seastate_f::second_iterate(lexer *p, ghostcell *pgc, int which, const seastate_store *N0w, double rdt, const std::vector<float> &Nbw)
{
    const bool refraction = (p->A713==1), fshift = (p->A714==1);

    if(tpat.empty())
    (which==0 ? ptsolv : pwsolv)->iterate(p,pgc,e,pex,N0w,rdt,Nbw,side,refraction,fshift);
    else
    pamr->iterate(p,pgc,N0w,rdt,Nbw,side,refraction,fshift);
}
