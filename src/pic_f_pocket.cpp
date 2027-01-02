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

#include"pic_f.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"field4.h"
#include"pic_gfm.h"
#include"cfd_pocket.h"
#include"cell_index.h"
#include<utility>
#include<vector>

// PIC single phase (F 81 1) with F 41 2: the closed air pockets. The air has no pressure in F 81 1, so the
// air under a plunging jet or in a corner gave way like a vacuum: the cavity closed, and the wall
// had no pressure where the cavity was. The pockets are those of the single-phase level set (cfd_pocket.h:
// labelling, mass, adiabatic pressure), on the surface of the particles.
//
// Once per step before the velocities of the particles go to the faces (pic_f::step_begin): the volume of
// a pocket follows the flux of the water, and that is the one of the projection, with which the particles
// moved.
//
// In the stages of the step (F 76 1) the surface moves, and cells of the water become air with the
// labelling of the start of the step. The pressure goes on into the water for them, 2 layers, the mean of
// the neighbours that have one (a cell between a pocket and the atmosphere: between their pressures);
// with 0 there the surface of the pocket had holes for the time of a stage. It is read in the air only.

void pic_f::pocket_ini(lexer *p)
{
    plab = new field4(p);
    ppid = new field4(p);
    ppa = new field4(p);

    const int size = p->imax*p->jmax*p->kmax;

    for(int n=0; n<size; ++n)
    {
    ppid->V[n] = -2.0;
    ppa->V[n] = 0.0;
    }

    pic_gfm_air_field(p,ppa);
}

// the mesh refinement: the pocket of the cells in a field of cfd_amr, which the regrid carries onto new patches
void pic_f::pocket_share(field4 *f)
{
    if(f==nullptr || ppa==nullptr)
    return;

    if(!pid_shared)
    delete ppid;
    ppid = f;
    pid_shared = true;
}

void pic_f::pockets(lexer *p, fdm *a, ghostcell *pgc)
{
    if(ppa==nullptr)
    return;

    cfd_pocket_single(p,a,pgc,*plab,*ppid,*ppa);
    pocket_marks(p);

    for(int L=0; L<2; ++L)
    {
    pocket_layer(p);
    pgc->gcparax(p,*ppa,4);
    pgc->gcparax(p,*plab,4);
    }
}

// the cells with a pressure: 1 those in the air (0 Pa in the atmosphere)
void pic_f::pocket_marks(lexer *p)
{
    const int size = p->imax*p->jmax*p->kmax;

    for(int n=0; n<size; ++n)
    plab->V[n] = ppid->V[n]>=-1.0 ? 1.0 : 0.0;
}

// the pressure one layer further into the water
void pic_f::pocket_layer(lexer *p)
{
    const int sx = p->jmax*p->kmax, sy = p->kmax;
    const int st[6] = {-sx, sx, -1, 1, -sy, sy};
    const int nd = p->j_dir==1 ? 6 : 4;
    double *V = ppa->V;
    field4 &mk = *plab;

    std::vector<std::pair<int,double>> val;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int f=cell_index(p,i,j,0), e=f+p->knoz; f<e; ++f)
    {
        if(mk.V[f]>0.5 || p->flag4[f]<=0)
        continue;

        double sum=0.0;
        int cnt=0;

        for(int q=0; q<nd; ++q)
        if(mk.V[f+st[q]]>0.5)
        {
        sum += V[f+st[q]];
        ++cnt;
        }

        if(cnt>0)
        val.push_back(std::make_pair(f,sum/double(cnt)));
    }

    for(const auto &q : val)
    {
    V[q.first] = q.second;
    mk.V[q.first] = 1.0;
    }
}
