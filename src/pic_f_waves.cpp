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
#include"cell_index.h"
#include<algorithm>
#include<cmath>

// The waves at the boundary (F 81 1, 2): the wave generation B 98 3, 4 at x-min and the active absorption B 99 3, 4, 5
// at x-max set the velocity of the boundary faces, and the water goes in and out there with it. Behind the
// boundary, in the three layers of the ghost cells, the particles stand in rows at the heights (and y) of the
// sub-cells of the seeding, with its spacing. A row moves with the velocity of the boundary at its height, along x only
// (pic_f::move, stage_move): when it goes in, its first particles get into the domain and are water like the others,
// when it goes out it comes up to the boundary behind the water that leaves. That water is taken out as it
// passes the boundary. So the particles come in with the density of the seeding, whatever has gone out before.
// (With the water that has left kept there and new particles behind the last one of each row, as for the
// steady inflow B 60, the ghost cells were a third too full after some waves and the first three cells of the
// domain a third too empty; the waves lost 13 % of their height.)
// An open end at x-max with a fixed water level (F 62 with B 77 1, 3, 4) and no discharge (B 60) is a reservoir: the same
// rows, up to that level. Without them the water went out there and none came in: the upper water of a ship lock fell by
// 18 mm in 8 s although nothing was drawn from it (validation PICFSF/67).
// A row has particles where phi is water. Its particles have ids below ROWID, those that came in one of their own.

namespace
{
const double ROWID = -4.0e15;
}

// the cells of the boundary with active absorption (C 14 7, 8), which have the flags of a wall
void pic_f::waves_ini(lexer *p)
{
    if(!outflowsrc)
    return;

    awaend.assign(size_t(p->knoy)*p->knoz,0);

    if(xloc_e==xglo_e)
    for(int n=0; n<p->gcb4_count; ++n)
    if(p->gcb4[n][3]==4 && (p->gcb4[n][4]==7 || p->gcb4[n][4]==8) && p->gcb4[n][0]==p->knox-1)
    awaend[p->gcb4[n][1]*p->knoz + p->gcb4[n][2]] = 1;
}

// no water of a row there: in the bed or, at the reservoir, in a solid
bool pic_f::dry_row(lexer *p, fdm *a, double x, double y, double z)
{
    return ipol(p,a->topo,4,x,y,z)<0.0 || (levelend && insolid && ipol(p,a->solid,4,std::min(x,xglo_e-0.5*p->DXM),y,z)<0.0);
}

// the water of the reservoir at rest comes in no faster than its head allows, |u| = sqrt(2 (p_r - p)/rho) with the
// pressures of the reservoir and of the cell at the boundary at that height (F 81 1; with F 81 2 the pressure at the surface
// is that of two fluids, and the limit made it unstable). The velocity of the boundary face is copied from inside: without the limit
// the water came in with what the water before it had and gained more
double pic_f::reservoir_speed(lexer *p, fdm *a, double y, double z, double u) const
{
    if(u>=0.0 || !single)
    return u;

    const int ci = p->knox-1;
    const int cj = p->j_dir==1 ? std::min(std::max(cell(p->YN,p->knoy,y),0),p->knoy-1) : 0;
    const int ck = std::min(std::max(cell(p->ZN,p->knoz,z),0),p->knoz-1);
    const double head = fabs(p->W22)*(p->fsfout - p->ZP[ck+marge]) - a->press.V[cell_index(p,ci,cj,ck)]/p->W1;

    return std::max(u,-std::sqrt(2.0*std::max(head,0.0)));
}

// the open end at x-max: an outflow, or the active absorption
bool pic_f::openend(lexer *p, int cj, int ck) const
{
    if(p->flag1[(p->knox-p->imin)*p->jmax*p->kmax + (cj-p->jmin)*p->kmax + ck-p->kmin]==OUTFLOW_FLAG)
    return true;

    return outflowsrc && !awaend.empty() && awaend[cj*p->knoz+ck]!=0;
}

// after the particles have moved and the free surface is built
void pic_f::wave_rows(lexer *p, fdm *a, ghostcell *pgc)
{
    long long mine = 0;

    if(wavein && xloc_s==xglo_s)
    mine += wave_rows_side(p,a,0);

    // the reservoir: the water behind the boundary up to its level
    if(levelend && xloc_e==xglo_e)
    for(int n=0; n<p->gcout_count; ++n)
    for(int q=1; q<=3; ++q)
    a->phi.V[cell_index(p,p->gcout[n][0]+q,p->gcout[n][1],p->gcout[n][2])] = p->fsfout - p->ZP[p->gcout[n][2]+marge];

    if(outflowsrc && xloc_e==xglo_e)
    mine += wave_rows_side(p,a,1);

    const long long all = (long long)pgc->globalsum(double(mine));
    added += all;
    added_total += all;
}

// side 0: x-min, 1: x-max; the particles that have come in
long long pic_f::wave_rows_side(lexer *p, fdm *a, int side)
{
    const int nl = 3;
    const int ny = p->j_dir==1 ? npd : 1;
    const int nj = p->knoy, nk = p->knoz;
    const double sg = side==0 ? -1.0 : 1.0;                       // out of the domain
    const double xb = side==0 ? xglo_s : xglo_e;
    const double span = sg*((side==0 ? p->XN[marge-nl] : p->XN[p->knox+marge+nl]) - xb);
    const int ig = side==0 ? -1 : p->knox;                        // the first ghost cell
    const double sx = p->DXN[ig+marge]/double(npd);
    const double nrow = double(p->gknoy)*double(p->gknoz)*double(ny*npd);
    std::vector<pic_data> &P = dev_rows(p);
    long long in = 0;

    // the distance of the first particle of each row to the boundary: (j, k, sub j, sub k)
    std::vector<double> first(size_t(nj)*nk*ny*npd, 1.0e30);

    auto row = [&](int cj, int ck, int qj, int qk) { return ((size_t(cj)*nk + ck)*ny + qj)*npd + qk; };
    auto number = [&](int cj, int ck, int qj, int qk)
    {
        return ((double(cj+p->origin_j)*double(p->gknoz) + double(ck+p->origin_k))*double(ny) + double(qj))*double(npd) + double(qk);
    };

    // the id of a particle of a row that has come into the domain, d from its boundary
    auto name = [&](const pic_data &q)
    {
        const int cj = p->j_dir==1 ? std::min(std::max(cell(p->YN,p->knoy,q.y),0),nj-1) : 0;
        const int ck = std::min(std::max(cell(p->ZN,p->knoz,q.z),0),nk-1);
        const int qj = p->j_dir==1 ? std::min(npd-1, std::max(0, int(double(npd)*(q.y - p->YN[cj+marge])/p->DYN[cj+marge]))) : 0;
        const int qk = std::min(npd-1, std::max(0, int(double(npd)*(q.z - p->ZN[ck+marge])/p->DZN[ck+marge])));
        return -1.0 - ((double(p->count)*nrow + number(cj,ck,qj,qk))*2.0*double(4*nl*npd) + double(side*4*nl*npd) + std::floor(-sg*(q.x-xb)/sx));
    };

    // on the device (N 60) those that have come in are with the others, in the first cells
    if(&P!=&this->P)
    for(int m=0; m<3; ++m)
    {
        long n0, n1;
        dev_column(p,side==0 ? m : p->knox-1-m,n0,n1);

        for(long n=n0; n<n1; ++n)
        if(dev_id(n)<=ROWID)
        {
        dev_rename(p,n,name);
        ++in;
        }
    }

    size_t n=0;
    while(n<P.size())
    {
        pic_data &q = P[n];
        const double d = sg*(q.x-xb);
        const bool mine_row = q.id<=ROWID;

        if(d<0.0 && !(mine_row && (side==0 ? q.x<0.5*(xglo_s+xglo_e) : q.x>=0.5*(xglo_s+xglo_e))))
        {
        ++n;
        continue;
        }

        const int cj = p->j_dir==1 ? std::min(std::max(cell(p->YN,p->knoy,q.y),0),nj-1) : 0;
        const int ck = std::min(std::max(cell(p->ZN,p->knoz,q.z),0),nk-1);
        const int qj = p->j_dir==1 ? std::min(npd-1, std::max(0, int(double(npd)*(q.y - p->YN[cj+marge])/p->DYN[cj+marge]))) : 0;
        const int qk = std::min(npd-1, std::max(0, int(double(npd)*(q.z - p->ZN[ck+marge])/p->DZN[ck+marge])));

        // a particle of a row that has come into the domain: water from now on
        if(d<0.0)
        {
        q.id = name(q);
        ++in;
        ++n;
        continue;
        }

        if(mine_row)
        {
        double &f = first[row(cj,ck,qj,qk)];
        f = std::min(f,d);
        }

        // the water that has left, and the rows, which are made again below
        P[n] = P.back();
        P.pop_back();
    }

    std::vector<std::vector<pic_data> > made(nj);

    host_par_if(nj,long(nj)*nk*npc*16,[&](int j0, int j1)
    {
    for(int cj=j0; cj<j1; ++cj)
    for(int ck=0; ck<nk; ++ck)
    {
        if(side==0 ? p->flag1[(-1-p->imin)*p->jmax*p->kmax + (cj-p->jmin)*p->kmax + ck-p->kmin]!=INFLOW_FLAG : !openend(p,cj,ck))
        continue;

        for(int qj=0; qj<ny; ++qj)
        for(int qk=0; qk<npd; ++qk)
        {
            double d = first[row(cj,ck,qj,qk)];

            if(d>1.0e29)
            d = 0.5*sx;

            d -= std::floor(d/sx)*sx;

            const double y = p->j_dir==1 ? p->YN[cj+marge] + (double(qj)+0.5)/double(npd)*p->DYN[cj+marge] : p->YP[cj+marge];
            const double z = p->ZN[ck+marge] + (double(qk)+0.5)/double(npd)*p->DZN[ck+marge];

            for(int m=0; d<=span; d+=sx, ++m)
            {
                const double x = xb + sg*d;

                if(ipol(p,a->phi,4,x,y,z)<=0.0 || dry_row(p,a,x,y,z))
                continue;

                pic_data q;
                q.x = x;
                q.y = y;
                q.z = z;
                q.vol = cellvolume(p,ig,cj,ck)/double(npc);
                q.id = ROWID - (number(cj,ck,qj,qk)*2.0 + double(side))*double(4*nl*npd) - double(m);
                velocity(p,a,q.x,q.y,q.z,q.u,q.v,q.w);
                if(apic)
                affine(p,q,locate(p,q.x,q.y,q.z));
                if(levelend)
                q.u = reservoir_speed(p,a,y,z,q.u);
                made[cj].push_back(q);
            }
        }
    }
    });

    for(const auto &m : made)
    P.insert(P.end(),m.begin(),m.end());

    return in;
}
