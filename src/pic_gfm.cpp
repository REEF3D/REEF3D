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

#include"pic_gfm.h"
#include"cell_index.h"
#include"lexer.h"
#include"fdm.h"
#include"field.h"
#include"ghostcell.h"
#include<algorithm>
#include<map>

namespace
{
inline double theta(double fin, double fout)
{
    return std::max(PIC_GFM_THETA, fin/(fin-fout));
}

// F 81 1: fin >= PIC_GFM_WET h > fout, theta about in [PIC_GFM_WET, 1 + PIC_GFM_WET]
inline double theta(lexer *p, double fin, double fout)
{
    return p->F81==1 ? std::max(1.0e-3, fin/(fin-fout)) : theta(fin,fout);
}

const std::function<bool(lexer*,int,int,int,int)> *gfm_keep = nullptr;

// F 66: F 41 1, a cell counts as water from phi >= wet41 h
double wet41 = 0.0;

std::map<lexer*,field*> gfm_air;
}

void pic_gfm_air_field(lexer *p, field *f)
{
    if(p!=nullptr)
    {
        gfm_air[p] = f;
        return;
    }
    for(auto it=gfm_air.begin(); it!=gfm_air.end();)
    if(it->second==f)
    it = gfm_air.erase(it);
    else
    ++it;
}

double pic_gfm_air(lexer *p, int i, int j, int k)
{
    if(gfm_air.empty())
    return 0.0;
    const auto it = gfm_air.find(p);
    if(it==gfm_air.end())
    return 0.0;
    return (*it->second)(i,j,k);
}

double pic_gfm_theta(double fin, double fout)
{
    return theta(fin,fout);
}

double pic_gfm_theta(lexer *p, double fin, double fout)
{
    return theta(p,fin,fout);
}

void pic_gfm_keep(const std::function<bool(lexer*,int,int,int,int)> *keep)
{
    gfm_keep = keep;
}

double pic_gfm_wet_level(lexer *p)
{
    return (p->F81==1 ? PIC_GFM_WET : wet41)*p->DXM;
}

void pic_gfm_wet41(double w)
{
    wet41 = w;
}

double pic_gfm_wet41_level(lexer *p)
{
    return p->F81==1 ? 0.0 : wet41*p->DXM;
}

// F 41 1 with F 66 > 0 as F 81 1: a cell with the surface just above its centre (0 <= phi < F 66 h)
// counts as air, and its neighbour below places the surface beyond it (theta 1 to 1 + F 66). Without
// it (F 66 0), such a cell is water with theta below 0.05, clipped to 0.05: the surface is moved up
// to 0.05 cells away from the water, each time it passes a cell centre and always the same way. The
// water volume drifted and waves were damped, the more the finer the grid (validation CFD AMR
// speed/24); F 66 keeps theta at about F 66 and above without moving the surface
bool pic_gfm_water(lexer *p, fdm *a, int i, int j, int k)
{
    return a->phi(i,j,k) >= pic_gfm_wet_level(p);
}

bool pic_gfm_fluid(lexer *p, int i, int j, int k)
{
    if(p->flag4[cell_index(p,i,j,k)]>0)
    return true;

    if(p->periodic1==0 && p->periodic2==0 && p->periodic3==0)
    return false;

    // outside of the domain, and only across periodic sides
    const int I[3] = {i+p->origin_i, j+p->origin_j, k+p->origin_k};
    const int n[3] = {p->gknox, p->gknoy, p->gknoz};
    const int per[3] = {p->periodic1, p->periodic2, p->periodic3};
    bool out = false;
    for(int d=0; d<3; ++d)
    if(I[d]<0 || I[d]>=n[d])
    {
        if(per[d]==0)
        return false;
        out = true;
    }
    return out;
}

void pic_gfm_exchange(lexer *p, ghostcell *pgc, field &f, int gcv)
{
    pgc->gcparax(p,f,gcv);

    if(p->periodic1==0 && p->periodic2==0 && p->periodic3==0)
    return;

    pgc->gcperiodicx(p,f,gcv);
    if(p->periodic1==1)
    pgc->gc_periodic(p,f,gcv,1);
    if(p->periodic2==1)
    pgc->gc_periodic(p,f,gcv,2);
    if(p->periodic3==1)
    pgc->gc_periodic(p,f,gcv,3);
}

bool gfm_single(lexer *p)
{
    return p->F81==1 || ((p->F41==1 || p->F41==2) && p->F30>0 && p->F81==0);
}

void pic_gfm_matrix(lexer *p, fdm *a)
{
    int n=0;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        if(p->flag4[cell_index(p,i,j,k)]<=0)    // the cells of LOOP (PCHECK)
        continue;

        const double f0 = a->phi(i,j,k);

        // a cell in the air: p = 0
        if(!pic_gfm_water(p,a,i,j,k))
        {
        a->M.p[n] = 1.0;
        a->M.n[n] = a->M.s[n] = a->M.e[n] = a->M.w[n] = a->M.t[n] = a->M.b[n] = 0.0;
        a->rhsvec.V[n] = 0.0;
        ++n;
        continue;
        }

        // the faces of the water to the air: p = 0 at the surface between
        double *coef[6] = {&a->M.n[n],&a->M.s[n],&a->M.w[n],&a->M.e[n],&a->M.t[n],&a->M.b[n]};
        const int di[6] = {1,-1,0,0,0,0};
        const int dj[6] = {0,0,1,-1,0,0};
        const int dk[6] = {0,0,0,0,1,-1};

        for(int s=0; s<6; ++s)
        {
            if((s==2 || s==3) && p->j_dir==0)
            continue;

            const int ni = i+di[s], nj = j+dj[s], nk = k+dk[s];

            // (across a periodic side as between two cells: with the row left as it is there the pressure had
            // no surface, but the correction of the velocities had, and the first step blew up)
            if((p->flag4[cell_index(p,ni,nj,nk)]<0 && !pic_gfm_fluid(p,ni,nj,nk)) || *coef[s]==0.0)
            continue;

            const double f1 = a->phi(ni,nj,nk);

            if(pic_gfm_water(p,a,ni,nj,nk))
            continue;

            // a face at a patch edge: the composite operator (cfd_amr::pr_matrix, pr_apply)
            if(gfm_keep!=nullptr && (*gfm_keep)(p,i,j,k,s))
            continue;

            const double c = -(*coef[s]);
            a->M.p[n] += c*(1.0/theta(p,f0,f1) - 1.0);
            *coef[s] = 0.0;
        }

        ++n;
    }
}

double pic_gfm_grad(lexer *p, fdm *a, field &pr, int i, int j, int k, int di, int dj, int dk, double dx)
{
    const double f0 = a->phi(i,j,k);
    const double f1 = a->phi(i+di,j+dj,k+dk);
    const bool w0 = pic_gfm_water(p,a,i,j,k);
    const bool w1 = pic_gfm_water(p,a,i+di,j+dj,k+dk);

    if(w0 && w1)
    return (pr(i+di,j+dj,k+dk) - pr(i,j,k))/dx;

    // the pressure of the surface: 0, or that of the air pocket (F 41 2) for the pressure itself
    const bool air = &pr==&a->press;

    if(w0)
    return ((air ? pic_gfm_air(p,i+di,j+dj,k+dk) : 0.0) - pr(i,j,k))/(theta(p,f0,f1)*dx);

    if(w1)
    return (pr(i+di,j+dj,k+dk) - (air ? pic_gfm_air(p,i,j,k) : 0.0))/(theta(p,f1,f0)*dx);

    return 0.0;
}

double pic_gfm_density(lexer *p, fdm *a, double x, double y, double z)
{
    const double ro = p->ccipol4a(a->ro,x,y,z);

    if(!gfm_single(p))
    return ro;

    return ro*std::max(0.0,std::min(1.0,0.5 + p->ccipol4a(a->phi,x,y,z)/p->DXM));
}
