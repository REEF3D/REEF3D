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

#include"momentum_rk.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"interface_width.h"
#include"solid_closed.h"
#include"levelset_solid_extend.h"
#include"pic_f.h"
#include<mpi.h>

// N 70 1 (N 40 5 with N 59 1, 2, 3, the level set of two phases): the horizontal momentum the front of a wave loses.
//
// The momentum goes with the mass flux: u* = (rho u - dt div(m u))/rho*, rho* the density after this flux. The
// projection, and the next step, take the density of the level set instead, which its transport and the
// reinitialisation have moved a little differently. Where the level set takes water away from a control volume, or
// adds it, (rho* - rho) u* is lost or made. At a flat surface the two cancel. At the front of a breaking wave or a
// bore they do not: the fast water there is the one taken away. A dam break onto shallow water (0.3 m into 0.1 m,
// 25 mm cells, no friction) lost 2.5 % of its momentum, all of it here, and its bore ran 5 % too slowly; the
// spilling breaker of Ting & Kirby (1994) had 1 mm of set-up in place of 18 (validation PICFSF/58).
//
// The sum of (rho* - rho) u* over a column of faces goes back to the column, smoothed along the component over some
// columns (pic_f::column_share), the force at most the weight of the column; what a column cannot take goes to the next
// ones. In the column it goes
//  - to the surface, 0 from 4 cells below it (pic_f::column_weight): evenly over the depth the spilling breaker kept its
//    height for too long and had hardly any undertow near the bed,
//  - evenly over the depth where the water hangs over, and OVER cells around it. Pushed at the surface only, a bore into
//    shallow water (1 to 4 cells) sent a tongue of water ahead, up to 3 m over a layer of air of 2 to 4 cells. In it the
//    density is smeared, it carries the tongue (validation PICFSF/66).
// Not in the relaxation zones of the waves and around floating bodies; of the faces of the direct forcing the open part.
// With the mesh refinement every grid has its own columns; those under a finer patch are overwritten by it.
//
// c: the component (0, 1), f: its velocity after the predictor, lost: (rho* - rho) u* of every face (godunov)
void momentum_rk::column_return(lexer *p, fdm *a, ghostcell *pgc, int c, field &f, const std::vector<double> &lost)
{
    if((c==1 && p->j_dir==0) || lost.empty())
    return;

    const int di = c==0, dj = c==1;
    const int marge = p->margin;
    const bool patch = p->amr_patch!=0;
    const int nx = patch ? p->knox : p->gknox, ny = patch ? p->knoy : p->gknoy;
    const int oi = patch ? 0 : p->origin_i, oj = patch ? 0 : p->origin_j;
    const bool perx = !patch && p->periodic1>0, pery = !patch && p->j_dir==1 && p->periodic2>0;
    const int *flag = c==0 ? p->flag1 : p->flag2;
    field &fbh = c==0 ? static_cast<field&>(a->fbh1) : static_cast<field&>(a->fbh2);
    const bool bodies = p->X10>0 || pic_dem_bodies(p);
    const bool waves = p->B90>0;

    const int N = pic_f::NCOL;
    const int OVER = 8;
    std::vector<double> loc(size_t(N)*nx*ny,0.0), d;

    auto at = [&](int ii, int jj) { return size_t(ii)*ny + jj; };
    auto lsf = [&]() { return 0.5*(a->phi(i,j,k) + a->phi(i+di,j+dj,k)); };

    // the open part of the face: the rest belongs to the direct forcing (X 41; with D 1 2 the cut faces below)
    auto open = [&]() { return p->D1!=2 ? 1.0-std::min(std::max(fbh(i,j,k),0.0),1.0) : 1.0; };

    // the columns with air below water, and those OVER cells around them
    std::vector<int> over(size_t(nx)*ny,0);

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        bool air = false;

        for(k=0; k<p->knoz; ++k)
        if(flag[IJK]>0)
        {
            if(lsf()<=0.0)
            air = true;
            else if(air)
            over[at(i+oi,j+oj)] = 1;
        }
    }

    if(!patch)
    MPI_Allreduce(MPI_IN_PLACE,over.data(),int(over.size()),MPI_INT,MPI_MAX,pgc->mpi_comm);

    for(int dir=0; dir<2; ++dir)
    {
        if(dir==1 && p->j_dir==0)
        continue;

        const std::vector<int> o(over);
        const int n = dir==0 ? nx : ny;
        const bool per = dir==0 ? perx : pery;

        for(int ii=0; ii<nx; ++ii)
        for(int jj=0; jj<ny; ++jj)
        if(o[at(ii,jj)]!=0)
        for(int m=-OVER; m<=OVER; ++m)
        {
            int q = (dir==0 ? ii : jj) + m;

            if(per)
            q = ((q%n)+n)%n;

            if(q>=0 && q<n)
            over[dir==0 ? at(q,jj) : at(ii,q)] = 1;
        }
    }

    auto weight = [&]() { return over[at(i+oi,j+oj)]!=0 ? 1.0 : pic_f::column_weight(p,a,i,j,k,di,dj); };

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        double *q = &loc[N*at(i+oi,j+oj)];

        if((!perx && i+oi+di>=nx) || (!pery && j+oj+dj>=ny)
           || (waves && pflow->relax_zone(p->XP[IP],p->YP[JP])))
        q[2] = 1.0;

        q[4] = p->DXN[IP]*p->DZN[marge]*(p->j_dir==1 ? p->DYN[JP] : 1.0);

        for(k=0; k<p->knoz; ++k)
        if(flag[IJK]>0)
        {
            const double V = (c==0 ? p->DXP[IP] : p->DXN[IP])*p->DZN[KP]*(p->j_dir==1 ? (c==1 ? p->DYP[JP] : p->DYN[JP]) : 1.0)
                            *solid_face_aperture(p,a,i,j,k,di,dj,0)*open();
            // the density of the face as godunov::rho_cv and density_f
            const double H = heaviside_face(p,a->phi,lsf(),i,j,k,di,dj,0);
            const double m = (p->W1*H + p->W3*(1.0-H))*V;

            if(bodies && std::min(a->fb(i,j,k),a->fb(i+di,j+dj,k))<p->DXM)
            q[2] = 1.0;

            q[0] += lost[IJK]*V;
            q[1] += m*weight();
            q[3] += m;
        }
    }

    // m/w of column_share is the water of the column against the cell: in densities of the water
    for(size_t n=0; n<loc.size(); n+=N)
    {
    loc[n]   /= p->W1;
    loc[n+1] /= p->W1;
    loc[n+3] /= p->W1;
    }

    if(!patch)
    {
    std::vector<double> col(loc.size(),0.0);
    MPI_Allreduce(loc.data(),col.data(),int(loc.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    loc.swap(col);
    }

    pic_f::column_share(loc,d,nx,ny,c,fabs(p->W22)*p->dt,perx,pery);

    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        const double v = d[at(i+oi,j+oj)];

        if(v!=0.0)
        for(k=0; k<p->knoz; ++k)
        if(flag[IJK]>0)
        f(i,j,k) += v*weight();
    }

    if(c==0)
    pgc->start1(p,f,gcval_u);

    if(c==1)
    pgc->start2(p,f,gcval_v);
}
