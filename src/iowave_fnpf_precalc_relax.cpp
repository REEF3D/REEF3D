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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"iowave.h"
#include"lexer.h"
#include"ghostcell.h"
#include<cstdlib>
#include<mpi.h>

void iowave::fnpf_precalc_relax(lexer *p, ghostcell *pgc)
{
    p->wavetime = p->simtime + p->RK_alpha*p->dt;
    
    if(!gen_built)
    {
    genzone4_build(p,pgc);
    gdist = 0;
    }
    
    if(gdist==0)
    gdist_build(p,pgc);
    
    // the evaluation spread over the ranks
    if(gdist==1)
    {
    fnpf_precalc_relax_dist(p,pgc);
    return;
    }
    
    const bool zsel = zones.has_sources();
    
    // eta and Fifsf of a cell together, so the cell's cached phases are read
    // once (they do not fit in cache for many components). Fifsf is evaluated
    // at the surface eta(i,j) just computed, which the halo exchange below
    // does not change at interior cells; the Fifsfval count sequence is that
    // of the relaxation functions (SLICELOOP4 order).
    count=0;
    
    if(relax_gen)
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];
        
        if(zsel)
        select_sources(gen_src[q]);
        
        PSLICECHECK4
        {
        eta(i,j) = wave_eta_c(p,pgc,int(q));
        
        if(f_switch==1)
        {
        Fifsfval[count] = wave_fi_c(p,pgc,int(q),eta(i,j));
        ++count;
        }
        }
    }
    
    if(zsel)
    select_sources(nullptr);
    
    pgc->gcsl_start4(p,eta,50);
}
    

// The generation zone lies in a few subdomains of the decomposition (the first ranks in x for a wave tank):
// those ranks evaluated the wave theory (B 92 31: 128 components per column) while the others waited at
// the next exchange. The active zone columns of all ranks are numbered rank by rank, and rank e evaluates
// the global numbers [N e / P, N (e+1) / P): every rank about the same share. Once: each rank sends the
// positions of its columns to their evaluators, which register them with the wave library (cached points
// in place of the rank's own zone columns, fnpf_precalc_relax is their only user); every step the values
// go back to the column's rank. Results bit for bit those of the evaluation by the column's rank: the same
// positions, the same functions. Collective (all ranks call fnpf_precalc_relax when relax_gen).
void iowave::gdist_build(lexer *p, ghostcell *pgc)
{
    gdist = -1;
    
    const char *env = std::getenv("REEF3D_WAVEGEN_LOCAL");
    if(p->mpi_size<2 || p->B92==62 || (env!=nullptr && env[0]=='1'))
    return;
    
    const int P = p->mpi_size;
    const MPI_Comm comm = pgc->mpi_comm;
    
    // my active zone columns: generation coordinates (the cache) and the position (the zone's sources)
    gd_own.clear();
    std::vector<double> mine;
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];
        
        PSLICECHECK4
        {
        gd_own.push_back(int(q));
        mine.push_back(xgen(p));
        mine.push_back(ygen(p));
        mine.push_back(p->pos_x());
        mine.push_back(p->pos_y());
        }
    }
    
    int n = int(gd_own.size());
    std::vector<int> cnt(P,0);
    MPI_Allgather(&n,1,MPI_INT,cnt.data(),1,MPI_INT,comm);
    
    std::vector<long> off(P+1,0);
    for(int r=0; r<P; ++r)
    off[r+1] = off[r] + cnt[r];
    const long N = off[P];
    
    if(N==0)
    return;
    
    auto first = [&](int e) {return (N*long(e))/long(P);};
    auto overlap = [](long a0, long a1, long b0, long b1) {return int(std::max(0L,std::min(a1,b1)-std::max(a0,b0)));};
    
    const int me = p->mpirank;
    gd_cnt_own.assign(P,0); gd_dsp_own.assign(P,0);
    gd_cnt_ev.assign(P,0);  gd_dsp_ev.assign(P,0);
    
    for(int e=0; e<P; ++e)
    gd_cnt_own[e] = overlap(off[me],off[me+1],first(e),first(e+1));
    
    for(int r=0; r<P; ++r)
    gd_cnt_ev[r] = overlap(off[r],off[r+1],first(me),first(me+1));
    
    for(int r=1; r<P; ++r)
    {
    gd_dsp_own[r] = gd_dsp_own[r-1] + gd_cnt_own[r-1];
    gd_dsp_ev[r]  = gd_dsp_ev[r-1]  + gd_cnt_ev[r-1];
    }
    const int nev = gd_dsp_ev[P-1] + gd_cnt_ev[P-1];
    
    // the positions to the evaluators, 4 values per column
    std::vector<int> c4o(P), d4o(P), c4e(P), d4e(P);
    for(int r=0; r<P; ++r)
    {
    c4o[r] = 4*gd_cnt_own[r]; d4o[r] = 4*gd_dsp_own[r];
    c4e[r] = 4*gd_cnt_ev[r];  d4e[r] = 4*gd_dsp_ev[r];
    }
    std::vector<double> pts(4*size_t(nev));
    MPI_Alltoallv(mine.data(),c4o.data(),d4o.data(),MPI_DOUBLE,pts.data(),c4e.data(),d4e.data(),MPI_DOUBLE,comm);
    
    std::vector<double> xg(nev), yg(nev);
    gd_src.assign(nev,nullptr);
    for(int k=0; k<nev; ++k)
    {
        xg[k] = pts[4*k];
        yg[k] = pts[4*k+1];
        const bc_zone *z = zones.relax_zone_at(pts[4*k+2],pts[4*k+3]);
        gd_src[k] = (z!=nullptr && !z->sources.empty()) ? &z->sources : nullptr;
    }
    
    wave_cache_points(p,pgc,xg,yg);
    
    gd_val.assign(2*size_t(nev),0.0);
    gd_back.assign(2*size_t(n),0.0);
    gdist = 1;
    
    if(p->mpirank==0)
    cout<<"wave generation (B 98 2): the wave theory at the "<<N<<" generation-zone columns spread over the "<<P
        <<" ranks, about "<<N/P<<" each (REEF3D_WAVEGEN_LOCAL=1: each rank its own columns)"<<endl;
}

void iowave::fnpf_precalc_relax_dist(lexer *p, ghostcell *pgc)
{
    const int P = p->mpi_size;
    const bool zsel = zones.has_sources();
    const int nev = int(gd_src.size());
    
    // my share: eta, then Fifsf at that eta (as fnpf_precalc_relax)
    for(int k=0; k<nev; ++k)
    {
        if(zsel)
        select_sources(gd_src[k]);
        
        const double e = wave_eta_c(p,pgc,k);
        gd_val[2*k] = e;
        gd_val[2*k+1] = (f_switch==1) ? wave_fi_c(p,pgc,k,e) : 0.0;
    }
    
    if(zsel)
    select_sources(nullptr);
    
    // back to the columns' ranks
    std::vector<int> c2o(P), d2o(P), c2e(P), d2e(P);
    for(int r=0; r<P; ++r)
    {
    c2o[r] = 2*gd_cnt_own[r]; d2o[r] = 2*gd_dsp_own[r];
    c2e[r] = 2*gd_cnt_ev[r];  d2e[r] = 2*gd_dsp_ev[r];
    }
    MPI_Alltoallv(gd_val.data(),c2e.data(),d2e.data(),MPI_DOUBLE,gd_back.data(),c2o.data(),d2o.data(),MPI_DOUBLE,
                  pgc->mpi_comm);
    
    // in the order of fnpf_precalc_relax (the active zone columns, Fifsfval counted along)
    count=0;
    for(size_t m=0; m<gd_own.size(); ++m)
    {
        i = gen_i[gd_own[m]];
        j = gen_j[gd_own[m]];
        
        eta(i,j) = gd_back[2*m];
        
        if(f_switch==1)
        {
        Fifsfval[count] = gd_back[2*m+1];
        ++count;
        }
    }
    
    pgc->gcsl_start4(p,eta,50);
}
