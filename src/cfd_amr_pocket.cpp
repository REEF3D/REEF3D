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

#include"cfd_amr.h"
#include"cfd_pocket.h"
#include"cfd_singlephase.h"
#include"momentum_rk.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"cell_index.h"
#include<map>
#include<utility>

// F 41 2: the grids of the labelling of the air pockets: the leaf cells of level 0 and of the patches
// (lq), the faces at the patch edges (cf: the fine cell and the coarse leaf cell), the ghost cells
// of level 0 from the other ranks (gcparax) and those of the patches from their siblings (fill
// with siblings_only: not across the patch edges)
void cfd_amr::pocket_update(lexer *p, ghostcell *pgc)
{
    for(int g=-1; g<npat; ++g)
    if(gmom(g)->single()==nullptr)
    return;

    pocket_grids(p,pgc,[this](int g, int k) -> field&
    {
        cfd_singlephase *sp = gmom(g)->single();
        return k==0 ? sp->lab : (k==1 ? sp->pid : sp->pa);
    });
}

void cfd_amr::pocket_fill(ghostcell *pgc, const std::function<field&(int)> &f)
{
    pgc->gcparax(p0,f(-1),4);

    vector<fspec> fs(1);
    fs[0].type = CELL;
    fs[0].mode = 2;
    fs[0].f = f;
    for(int l=1; l<=maxlev; ++l)
    fill(l,fs,true);
}

void cfd_amr::pocket_grids(lexer *p, ghostcell *pgc, const std::function<field&(int,int)> &pf)
{
    std::vector<cfd_pocket_grid> G;
    for(int g=-1; g<npat; ++g)
    {
        cfd_pocket_grid x;
        x.p = glex(g);
        x.a = gfd(g);
        x.lab = &pf(g,0);
        x.pid = &pf(g,1);
        x.pa = &pf(g,2);
        const int jk = x.p->jmax*x.p->kmax;
        x.cells.reserve(lq[g+1].size());
        for(int qq : lq[g+1])
        {
            const int i = qq/jk + x.p->imin;
            const int r = qq%jk;
            x.cells.push_back({i, r/x.p->kmax + x.p->jmin, r%x.p->kmax + x.p->kmin});
        }
        G.push_back(std::move(x));
    }

    std::vector<cfd_pocket_edge> E;
    E.reserve(cf.size());
    for(const cfd_amr_cf &F : cf)
    {
        cfd_pocket_edge e;
        e.g1 = F.pid+1;
        e.g2 = F.gc+1;
        for(int d=0; d<3; ++d)
        {
            e.c1[d] = F.fi[d];
            e.c2[d] = F.ci[d];
        }
        e.d = F.d;
        e.dir = F.dir;
        cfd_amr_patch *c = CP(F.pid);
        fdm *a = c->a;
        lexer *pp = c->pp;
        field &uf = (F.d==0) ? (field&)a->u : (F.d==1 ? (field&)a->v : (field&)a->w);
        e.uf = uf(F.ff[0],F.ff[1],F.ff[2]);
        const int m = marge;
        const double w[3] = {pp->DXN[F.fi[0]+m],pp->DYN[F.fi[1]+m],pp->DZN[F.fi[2]+m]};
        e.af = 1.0;
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        e.af *= w[t];
        E.push_back(e);
    }

    const std::function<void(int)> ex = [&](int kind)
    {
        for(int k=(kind==0 ? 0 : 1); k<=(kind==0 ? 0 : 2); ++k)
        pocket_fill(pgc,[&pf,k](int g) -> field& { return pf(g,k); });
    };

    cfd_pocket_core(p0,G,E,ex);
    pocket_covered(pf);
}

// The cells under a patch take the pocket of a cell in the air of the finer grid: where a patch goes, the labelling of
// the next step finds the mass of the pocket there.  (With the value from before the patch came, or that of the
// atmosphere, the pocket took in air at p_ref.)  PIC: its pressure as well
void cfd_amr::pocket_covered(const std::function<field&(int,int)> &pf)
{
    for(int l=maxlev; l>=1; --l)
    for(int w=0; w<2; ++w)
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        field &cp = pf(id,1);
        field &ca = pf(id,2);

        for(const r3patch::pblock &B : c->par)
        {
            int og[3];
            goff(B.g,og);
            field &pp = pf(B.g,1);
            field &pa = pf(B.g,2);

            int I[3];
            for(I[0]=c->lo[0]; I[0]<=c->hi[0]; ++I[0])
            for(I[1]=c->lo[1]; I[1]<=c->hi[1]; ++I[1])
            for(I[2]=c->lo[2]; I[2]<=c->hi[2]; ++I[2])
            {
                int s[3];
                bool in = true;
                for(int d=0; d<3; ++d)
                {
                    const int P = floor_div(I[d],rr[d]);
                    in = in && P>=B.lo[d] && P<=B.hi[d];
                    s[d] = P-og[d];
                }
                if(!in)
                continue;

                if(w==0)
                {
                    pp(s[0],s[1],s[2]) = -2.0;
                    if(p0->F81==1)
                    pa(s[0],s[1],s[2]) = 0.0;
                    continue;
                }

                const int i = I[0]-c->lo[0], j = I[1]-c->lo[1], k = I[2]-c->lo[2];
                if(cp(i,j,k)>pp(s[0],s[1],s[2]))
                {
                    pp(s[0],s[1],s[2]) = cp(i,j,k);
                    if(p0->F81==1)
                    pa(s[0],s[1],s[2]) = ca(i,j,k);
                }
            }
        }
    }
}

void cfd_amr::pocket_layer(const std::function<field&(int,int)> &pf, const std::function<void()> &layer)
{
    // a cell at a patch edge without a pressure (mark 0): sum and number of its neighbours across that have one
    std::map<std::pair<int,int>,std::pair<double,double>> W;

    for(const cfd_amr_cf &F : cf)
    {
        const int nf = cell_index(glex(F.pid),F.fi[0],F.fi[1],F.fi[2]), nc = cell_index(glex(F.gc),F.ci[0],F.ci[1],F.ci[2]);
        const bool wf = pf(F.pid,0).V[nf]>0.5, wc = pf(F.gc,0).V[nc]>0.5;
        if(wf==wc)
        continue;
        auto &x = wf ? W[std::make_pair(F.gc,nc)] : W[std::make_pair(F.pid,nf)];
        x.first += wf ? pf(F.pid,2).V[nf] : pf(F.gc,2).V[nc];
        x.second += 1.0;
    }

    layer();

    for(const auto &x : W)
    {
        double &mk = pf(x.first.first,0).V[x.first.second];
        if(mk>0.5)
        continue;
        mk = 1.0;
        pf(x.first.first,2).V[x.first.second] = x.second.first/x.second.second;
    }
}
