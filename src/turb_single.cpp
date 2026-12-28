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

#include"turb_single.h"
#include"pic_gfm.h"
#include"air_skip.h"
#include"cell_index.h"
#include"lexer.h"
#include"fdm.h"
#include"field4.h"
#include"ghostcell.h"
#include<vector>

bool turb_single(lexer *p)
{
    return ((p->F41==1 || p->F41==2) && p->F30>0) || p->F81==1;
}

// the cells of the air, left out of the convection, the diffusion and the sources of the model (air_skip.h):
// turb_single_rows takes their rows, turb_single_extend their eddy viscosity. inside false: not those in the
// solids of the direct forcing, whose eddy viscosity the extension leaves alone
const unsigned char* turb_single_air(lexer *p, fdm *a, std::vector<unsigned char> &m, bool inside)
{
    if(!turb_single(p))
    return nullptr;

    const double wl = pic_gfm_wet_level(p);
    const size_t size = (size_t)p->imax*p->jmax*p->kmax;
    m.resize(size);
    for(size_t q=0; q<size; ++q)
    m[q] = (a->phi.V[q]<wl && (inside || p->flagsf4[q]>0)) ? 1 : 0;

    return m.data();
}

const unsigned char *air_skip = nullptr;

void turb_single_rows(lexer *p, fdm *a, field &f)
{
    if(!turb_single(p))
    return;

    const double wl = pic_gfm_wet_level(p);
    int n = 0;

    // (the cells of LOOP, the order of the rows)
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        if(p->flag4[cell_index(p,i,j,k)]<=0)
        continue;

        if(a->phi(i,j,k)<wl)
        {
            a->M.n[n] = a->M.s[n] = a->M.e[n] = a->M.w[n] = a->M.t[n] = a->M.b[n] = 0.0;
            a->M.p[n] = 1.0;
            a->rhsvec.V[n] = f(i,j,k);
        }
        ++n;
    }
}

void turb_single_extend(lexer *p, fdm *a, ghostcell *pgc, std::initializer_list<field*> fs, int gcv)
{
    if(!turb_single(p))
    return;

    const double wl = pic_gfm_wet_level(p);
    const bool y = p->j_dir==1;
    const int sj = p->kmax, si = p->jmax*p->kmax;
    const int nb[6] = {si,-si,1,-1,sj,-sj};
    const int nn = y ? 6 : 4;

    // the marks: 1 known. The water, not the cells inside the solids of the direct forcing; around the grid
    // from the neighbouring ranks, around a patch of the mesh refinement the water of its fill
    field4 mk(p);
    std::vector<int> air;
    for(int n=0; n<p->imax*p->jmax*p->kmax; ++n)
    mk.V[n] = 0.0;

    const int e = p->amr_patch!=0 ? 1 : 0;
    for(int i=-e; i<p->knox+e; ++i)
    for(int j=(y ? -e : 0); j<p->knoy+(y ? e : 0); ++j)
    for(int k=-e; k<p->knoz+e; ++k)
    {
        const int q = cell_index(p,i,j,k);
        const bool inner = i>=0 && i<p->knox && j>=0 && j<p->knoy && k>=0 && k<p->knoz;
        if(p->flag4[q]<=0 || (inner && p->flagsf4[q]<=0))
        continue;

        if(a->phi(i,j,k)>=wl)
        mk.V[q] = 1.0;
        else if(inner)
        air.push_back(q);
    }

    for(int L=0; L<3; ++L)
    {
        if(p->amr_patch==0)
        pic_gfm_exchange(p,pgc,mk,4);

        std::vector<int> set;
        for(int q : air)
        {
            if(mk.V[q]>0.5)
            continue;

            int cnt = 0;
            for(int n=0; n<nn; ++n)
            if(mk.V[q+nb[n]]>0.5)
            ++cnt;

            if(cnt==0)
            continue;

            for(field *f : fs)
            {
                double sum = 0.0;
                for(int n=0; n<nn; ++n)
                if(mk.V[q+nb[n]]>0.5)
                sum += f->V[q+nb[n]];
                f->V[q] = sum/double(cnt);
            }
            set.push_back(q);
        }

        for(int q : set)
        mk.V[q] = 1.0;

        // from the neighbouring ranks and across periodic sides (a patch: the known cells around it are filled)
        if(p->amr_patch==0)
        for(field *f : fs)
        pic_gfm_exchange(p,pgc,*f,4);
    }

    for(int q : air)
    if(mk.V[q]<=0.5)
    for(field *f : fs)
    f->V[q] = 0.0;

    for(field *f : fs)
    pgc->start4(p,*f,gcv);
}
