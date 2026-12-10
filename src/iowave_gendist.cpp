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

#include"iowave.h"
#include"lexer.h"
#include"ghostcell.h"
#include"wave_lib.h"
#include<cstdlib>
#include<numeric>
#include<algorithm>
#include<iomanip>

// The relaxation-zone wave theory spread over the ranks. The generation zone lies in a few subdomains of
// the decomposition (the first ranks in x for a wave tank): those ranks evaluated the wave theory while the
// others waited at the next exchange. Here the generation-zone columns of all ranks (gen_i, gen_j: the
// points genzone4_build registered with the wave library) get an evaluator rank each, about equal shares
// of the weight (the caller's cost per column), and the evaluators register the columns they evaluate in
// place of their own (wave_cache_points; the users of the cached index are fnpf_precalc_relax and
// nhflow_precalc_relax, which then go through the spread).
//
// Bit for bit the results of the evaluation by the column's rank: the same positions (xgen, ygen sent as
// they are), the same functions, the same zone sources (B 524 at the column's position). Where the wave
// library shares state between points (wave_lib_zgroup: points with the same phases, the u, v, w tables in
// z), the points of such a group of a rank are one unit and stay whole on one evaluator, and the evaluator
// registers them with their rank (wave_lib::cache_tag), so that its groups are those of the ranks; it
// evaluates them in the ranks' order. Collective (every rank calls the precalc of its model).
void iowave::gdist_build(lexer *p, ghostcell *pgc, const std::vector<double> &weight)
{
    gdist = -1;

    const char *env = std::getenv("REEF3D_WAVEGEN_LOCAL");
    if(p->mpi_size<2 || (env!=nullptr && env[0]=='1'))
    return;

    // wave data of the rank: HDC (B 92 61, the files of the rank), the coupled FNPF (B 92 62), the waves on
    // the background (B 530: the wave numbers on the rank's depth and current)
    if(p->B92==61 || p->B92==62 || p->B530>0)
    return;

    const int n = int(gen_i.size());

    // units: the points of a group of any source together (union-find over the groups of the sources)
    std::vector<int> par(n);
    std::iota(par.begin(),par.end(),0);
    auto find = [&](int a) { while(par[a]!=a) { par[a] = par[par[a]]; a = par[a]; } return a; };

    const int ns = wave_nsources();
    std::vector<int> g;
    for(int s=0; s<ns; ++s)
    {
        int id, type;
        double rot;
        wave_lib *lib = wave_source_lib(s,id,type,rot);
        if(lib==nullptr)
        continue;

        lib->wave_cache_groups(g);
        if(int(g.size())!=n)
        continue;

        std::vector<int> first(n>0 ? size_t(*std::max_element(g.begin(),g.end()))+1 : 0,-1);
        for(int q=0; q<n; ++q)
        {
            if(first[g[q]]<0)
            first[g[q]] = q;
            else
            {
            const int a = find(q), b = find(first[g[q]]);
            if(a!=b)
            par[std::max(a,b)] = std::min(a,b);
            }
        }
    }

    std::vector<int> unit(n);
    for(int q=0; q<n; ++q)
    unit[q] = find(q);

    if(!gsp.build(pgc->mpi_comm,unit,weight))
    return;

    // the positions to the evaluators: generation coordinates (the cache) and the position (the zone's sources)
    const int P = p->mpi_size;
    gd_sbuf.clear();
    gd_scnt.assign(P,0);
    size_t m=0;
    for(int e=0; e<P; ++e)
    for(int c=0; c<gsp.send_cnt[e]; ++c, ++m)
    {
        i = gen_i[gsp.send[m]];
        j = gen_j[gsp.send[m]];
        gd_sbuf.push_back(xgen(p));
        gd_sbuf.push_back(ygen(p));
        gd_sbuf.push_back(p->pos_x());
        gd_sbuf.push_back(p->pos_y());
        gd_scnt[e] += 4;
    }

    gsp.exchange(gd_sbuf,gd_scnt,gd_rbuf,gd_rcnt);

    const int nev = int(gsp.ev_owner.size());
    std::vector<double> xg(nev), yg(nev);
    gd_src.assign(nev,nullptr);
    for(int k=0; k<nev; ++k)
    {
        xg[k] = gd_rbuf[4*k];
        yg[k] = gd_rbuf[4*k+1];
        const bc_zone *z = zones.relax_zone_at(gd_rbuf[4*k+2],gd_rbuf[4*k+3]);
        gd_src[k] = (z!=nullptr && !z->sources.empty()) ? &z->sources : nullptr;
    }

    // the evaluator's points in place of its own, with their ranks (the groups of the ranks)
    gd_tag = gsp.ev_owner;
    for(int s=0; s<ns; ++s)
    {
        int id, type;
        double rot;
        wave_lib *lib = wave_source_lib(s,id,type,rot);
        if(lib!=nullptr)
        lib->cache_tag = &gd_tag;
    }

    wave_cache_points(p,pgc,xg,yg);

    for(int s=0; s<ns; ++s)
    {
        int id, type;
        double rot;
        wave_lib *lib = wave_source_lib(s,id,type,rot);
        if(lib!=nullptr)
        lib->cache_tag = nullptr;
    }

    gd_off.assign(n,0);
    gdist = 1;

    if(p->mpirank==0)
    cout<<"wave generation (B 98 2): the wave theory at the "<<gsp.npoints<<" generation-zone columns spread over the "<<P
        <<" ranks ("<<gsp.nunits<<" units, largest share "<<setprecision(3)<<(gsp.wmean>0.0 ? gsp.wmax/gsp.wmean : 0.0)
        <<" x the mean; REEF3D_WAVEGEN_LOCAL=1: each rank its own columns)"<<endl;
}
