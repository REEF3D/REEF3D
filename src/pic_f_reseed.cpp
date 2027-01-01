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
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<algorithm>
#include<atomic>
#include<mutex>
#include<utility>
#include<cmath>
#include<mpi.h>

// Particles kept in the water (every F 86 steps; Edwards & Bridson 2012): the particles drift
// apart in places and gather in others, and with the free surface from the particles an empty
// cell in the water is a bubble. Cells inside the water (phi > h, so the surface is not touched)
// with fewer than a quarter of F 83^dim particles (empty ones in 2D with F 83 2; a rotating
// lattice leaves cells with one) get new ones in their empty sub-cells, up to F 83^dim; cells
// with more than twice as many lose those with the largest ids. The choice
// depends only on the particles in the cell, so it is the same for any decomposition; the new
// particles sit at the centres of their sub-cells and take the velocity of the water and ids
// after those of the seeding.
// In the relaxation zones of the waves the columns of the particles follow the relaxed surface
// (pic_f::zone_stretch); no particles are removed there: removing those above the relaxed surface
// (patch 0005) and only stretching the columns where it is higher drained the zone of the wave
// generation once the waves reflected from the beach of the spilling breaker came back into it.
// interior: the particles in the water (F 86).
// Only in the relaxation zones: elsewhere the density of the particles is kept at 1 by moving them
// (pic_f::volume_correct), and a cell without particles inside the water is a gap between them;
// new ones there would be more water (2D dam break: 15 % in 1.5 s). In a closed tank the number of
// particles, and with it the water, does not change.
// The reservoir of the wave generation (pic_f::reservoir): in the 3 cells next to the boundary of its
// zone the particles are kept at the number of the seeding below the surface of the waves.

// in a relaxation zone: the cell column of the position (in the subdomain)
bool pic_f::inzone(lexer *p, double x, double y)
{
    if(!relaxzones)
    return false;

    if(zcol.empty())
    {
        zcol.assign(size_t(p->knox)*p->knoy,0);

        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        zcol[size_t(i)*p->knoy + j] = pflow->relax_zone(p->XP[i+marge],p->YP[j+marge]) ? 1 : 0;
    }

    const int ci = std::min(std::max(cell(p->XN,p->knox,x),0),p->knox-1);
    const int cj = p->j_dir==1 ? std::min(std::max(cell(p->YN,p->knoy,y),0),p->knoy-1) : 0;

    return zcol[size_t(ci)*p->knoy + cj]!=0;
}

// B 98 2: per cell of the zone of the wave generation within 3 cells of its boundary the number of
// seeding positions in the water, -1 in the others. The water moves to and fro there, and beyond
// the boundary there is none to follow: the first column lost half of its particles in the first wave,
// pic_f::zone_stretch pulled the rest up to the surface of the waves again and again, and they
// went up to the lid and fell back at 3 m/s (linear waves of 5 cm height)
void pic_f::reservoir(lexer *p, fdm *a, std::vector<int> &want)
{
    filled(want,size_t(p->knox)*p->knoy*p->knoz,-1);

    if(!relaxzones || p->B98!=2)
    return;

    const int ny = p->j_dir==1 ? npd : 1;

    for(int ci=0; ci<p->knox && ci+p->origin_i<3; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    if(inzone(p,p->XP[ci+marge],p->YP[cj+marge]))
    for(int ck=0; ck<p->knoz; ++ck)
    {
        int num=0;

        for(int qi=0; qi<npd; ++qi)
        for(int qj=0; qj<ny; ++qj)
        for(int qk=0; qk<npd; ++qk)
        {
            const double x = p->XN[ci+marge] + (double(qi)+0.5)/double(npd)*p->DXN[ci+marge];
            const double y = p->j_dir==1 ? p->YN[cj+marge] + (double(qj)+0.5)/double(npd)*p->DYN[cj+marge] : p->YP[cj+marge];
            const double z = p->ZN[ck+marge] + (double(qk)+0.5)/double(npd)*p->DZN[ck+marge];

            if(ipol(p,a->phi,4,x,y,z)>0.0 && !blocked(p,a,x,y,z))
            ++num;
        }

        want[lid(p,ci,cj,ck)] = num;
    }
}

void pic_f::reseed(lexer *p, fdm *a, ghostcell *pgc, bool interior)
{
    const int n = p->knox*p->knoy*p->knoz;
    const int ny = p->j_dir==1 ? npd : 1;

    std::vector<int> &count = tmp_count;
    std::vector<char> &used = tmp_used;
    filled(count,size_t(n),0);
    filled(used,size_t(n)*npc,char(0));

    auto deep = [&](int ci, int cj, int ck)
    {
        if(!inzone(p,p->XP[ci+marge],p->YP[cj+marge]))
        return false;

        if(p->flag4[(ci-p->imin)*p->jmax*p->kmax + (cj-p->jmin)*p->kmax + ck-p->kmin]<0)
        return false;

        const double h = p->j_dir==1 ? std::cbrt(p->DXN[ci+marge]*p->DYN[cj+marge]*p->DZN[ck+marge])
                                     : std::sqrt(p->DXN[ci+marge]*p->DZN[ck+marge]);
        return a->phi(ci,cj,ck) > h;
    };

    // the cell of a particle, -1 outside of the zones (those are left as they are)
    inzone(p,p->XP[marge],p->YP[marge]);

    auto where = [&](const pic_data &q, int &ci, int &cj, int &ck)
    {
        ci = cell(p->XN,p->knox,q.x);
        cj = p->j_dir==1 ? cell(p->YN,p->knoy,q.y) : 0;

        if(ci<0 || ci>=p->knox || cj<0 || cj>=p->knoy || zcol.empty() || !zcol[size_t(ci)*p->knoy + cj])
        return -1;

        ck = cell(p->ZN,p->knoz,q.z);

        return ck<0 || ck>=p->knoz ? -1 : lid(p,ci,cj,ck);
    };

    std::vector<int> &want = tmp_want;
    reservoir(p,a,want);

    // on the device (N 60) they are sorted by cells
    const bool ondev = dev_use(p) && dev_build(p);

    if(ondev)
    planes(p,[&](int i0, int i1)
    {
        for(int ci=i0; ci<i1; ++ci)
        for(int cj=0; cj<p->knoy; ++cj)
        if(!zcol.empty() && zcol[size_t(ci)*p->knoy + cj])
        for(int ck=0; ck<p->knoz; ++ck)
        {
            const int l = lid(p,ci,cj,ck);
            long n0, n1;
            dev_cell(p,l,n0,n1);
            count[l] = int(n1-n0);

            // (the sub-cells only where particles may be missing)
            if(want[l]>=0 || 4*count[l]<npc)
            for(long m=n0; m<n1; ++m)
            {
            double x[3];
            dev_in(m,x);
            used[size_t(l)*npc + (std::min(npd-1,int(double(npd)*x[0]))*ny + std::min(ny-1,int(double(ny)*x[1])))*npd + std::min(npd-1,int(double(npd)*x[2]))] = 1;
            }
        }
    });
    else
    {
    dev_host();

    // the particles of each cell and the sub-cells they are in: numbers and marks, in any order
    each([&](size_t s, size_t e)
    {
    for(size_t q=s; q<e; ++q)
    {
        int ci,cj,ck;
        const int l = where(P[q],ci,cj,ck);

        if(l<0)
        continue;

        const int qi = std::min(npd-1, int(double(npd)*(P[q].x - p->XN[ci+marge])/p->DXN[ci+marge]));
        const int qj = p->j_dir==1 ? std::min(npd-1, int(double(npd)*(P[q].y - p->YN[cj+marge])/p->DYN[cj+marge])) : 0;
        const int qk = std::min(npd-1, int(double(npd)*(P[q].z - p->ZN[ck+marge])/p->DZN[ck+marge]));

        __atomic_fetch_add(&count[l],1,__ATOMIC_RELAXED);
        __atomic_store_n(&used[size_t(l)*npc + (std::max(qi,0)*ny + std::max(qj,0))*npd + std::max(qk,0)],char(1),__ATOMIC_RELAXED);
    }
    });
    }

    // more particles than allowed: twice those of the seeding, in the reservoir half more than wanted
    auto crowded = [&](int l) { return want[l]>=0 ? 2*count[l]>3*want[l]+1 : count[l]>2*npc; };

    // crowded cells in the water: the particles with the largest ids go
    std::vector<size_t> drop;

    if(interior)
    {
        // how many a crowded cell keeps
        std::vector<int> &keep = tmp_keep;
        filled(keep,size_t(n),-1);
        std::atomic<bool> any{false};

        planes(p,[&](int i0, int i1)
        {
        for(int ci=i0; ci<i1; ++ci)
        for(int cj=0; cj<p->knoy; ++cj)
        if(!zcol.empty() && zcol[size_t(ci)*p->knoy + cj])
        for(int ck=0; ck<p->knoz; ++ck)
        {
            const int l = lid(p,ci,cj,ck);

            if(!crowded(l) || (want[l]<0 && !deep(ci,cj,ck)))
            continue;

            keep[l] = want[l]>=0 ? want[l] : 2*npc;
            any = true;
        }
        });

        // their particles, by cells
        std::vector<std::pair<int,size_t> > members;

        if(any && ondev)
        {
            for(int l=0; l<n; ++l)
            if(keep[l]>=0)
            {
            long n0, n1;
            dev_cell(p,l,n0,n1);
            for(long m=n0; m<n1; ++m)
            members.push_back(std::make_pair(l,size_t(m)));
            }
        }
        else
        if(any)
        {
            std::mutex lock;

            each([&](size_t s, size_t e)
            {
                std::vector<std::pair<int,size_t> > mine;

                for(size_t q=s; q<e; ++q)
                {
                int ci,cj,ck;
                const int l = where(P[q],ci,cj,ck);

                if(l>=0 && keep[l]>=0)
                mine.push_back(std::make_pair(l,q));
                }

                std::lock_guard<std::mutex> g(lock);
                members.insert(members.end(),mine.begin(),mine.end());
            });

            std::sort(members.begin(),members.end());
        }

        for(size_t a=0, b=0; a<members.size(); a=b)
        {
            const int l = members[a].first;

            for(b=a; b<members.size() && members[b].first==l; ++b);

            if(b-a<=size_t(keep[l]))
            continue;

            std::vector<size_t> m;
            for(size_t r=a; r<b; ++r)
            m.push_back(members[r].second);

            std::sort(m.begin(), m.end(), [&](size_t s, size_t t){ return ondev ? dev_id(long(s))>dev_id(long(t)) : P[s].id>P[t].id; });
            drop.insert(drop.end(), m.begin(), m.end()-keep[l]);
        }

        std::sort(drop.begin(),drop.end());
    }

    const long long mine_removed = (long long)drop.size();

    // sparse cells in the water: new particles in the empty sub-cells
    const double idbase = double(p->gknox)*double(p->gknoy)*double(p->gknoz)*double(npc);
    const double gcells = double(p->gknox)*double(p->gknoy)*double(p->gknoz);
    std::vector<std::vector<pic_data> > made(p->knox);

    planes(p,[&](int i0, int i1)
    {
    for(int ci=i0; ci<i1; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    if(!zcol.empty() && zcol[size_t(ci)*p->knoy + cj])
    for(int ck=0; ck<p->knoz; ++ck)
    {
        const int l = lid(p,ci,cj,ck);
        const bool res = interior && want[l]>=0;
        const int full = res ? want[l] : npc;

        if(res ? 4*count[l]>=3*full : (!interior || 4*count[l]>=npc || !deep(ci,cj,ck)))
        continue;

        const long long gcell = ((long long)(ck+p->origin_k)*(long long)p->gknoy + (long long)(cj+p->origin_j))*(long long)p->gknox
                              + (long long)(ci+p->origin_i);
        int have = count[l];

        for(int qi=0; qi<npd && have<full; ++qi)
        for(int qj=0; qj<ny && have<full; ++qj)
        for(int qk=0; qk<npd && have<full; ++qk)
        {
            const int s = (qi*ny + qj)*npd + qk;

            if(used[size_t(l)*npc + s])
            continue;

            pic_data q;
            q.vol = cellvolume(p,ci,cj,ck)/double(npc);
            q.id = idbase + (double(p->count)*gcells + double(gcell))*double(npc) + double(s);

            q.x = p->XN[ci+marge] + (double(qi)+0.5)/double(npd)*p->DXN[ci+marge];
            q.y = p->j_dir==1 ? p->YN[cj+marge] + (double(qj)+0.5)/double(npd)*p->DYN[cj+marge] : p->YP[cj+marge];
            q.z = p->ZN[ck+marge] + (double(qk)+0.5)/double(npd)*p->DZN[ck+marge];

            if(blocked(p,a,q.x,q.y,q.z))
            continue;

            if(res && ipol(p,a->phi,4,q.x,q.y,q.z)<=0.0)
            continue;

            velocity(p,a,q.x,q.y,q.z,q.u,q.v,q.w);
            if(apic)
            affine(p,q,locate(p,q.x,q.y,q.z));
            made[ci].push_back(q);
            ++have;
        }
    }
    });

    if(ondev)
    dev_change(p,drop,made);
    else
    // out of the list: with N 60 the last ones to their places (as in pic_f::move_all), else the others stay in their order
    if(p->N60>0 && p->M10==1)
    {
        for(size_t r=drop.size(); r-->0;)
        {
        P[drop[r]] = P.back();
        P.pop_back();
        }
    }
    else
    if(mine_removed>0)
    {
        size_t w=drop[0], r=0;
        for(size_t q=w; q<P.size(); ++q)
        {
        if(r<drop.size() && drop[r]==q)
        {
        ++r;
        continue;
        }
        P[w++] = P[q];
        }
        P.resize(w);
    }

    long long mine_added = 0;
    for(const auto &f : made)
    {
    if(!ondev)
    P.insert(P.end(), f.begin(), f.end());
    mine_added += (long long)f.size();
    }

    long long loc[2] = {mine_added, mine_removed}, glob[2] = {0,0};
    MPI_Allreduce(loc,glob,2,MPI_LONG_LONG,MPI_SUM,pgc->mpi_comm);
    added = glob[0];
    removed = glob[1];
    added_total += added;
    removed_total += removed;
}
