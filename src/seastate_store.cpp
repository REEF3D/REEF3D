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

#include"seastate_store.h"
#include"seastate_implicit.h"
#include<functional>
#include<algorithm>
#include<thread>

seastate_store::seastate_store(int imin_, int jmin_, int ni_, int nj_, int nbin_, int tile_)
    : imin(imin_), jmin(jmin_), ni(ni_), nj(nj_), nbin(nbin_), tile(std::max(tile_,1)),
      ntile_alloc(0), ncell_active(0), ncell_alloc(0)
{
    ntx = (ni + tile - 1)/tile;
    nty = (nj + tile - 1)/tile;

    toff.assign(size_t(ntx)*nty,-1);
    tbase.assign(size_t(ntx)*nty,-1);
    act.assign(size_t(ni)*nj,0);
}

void seastate_store::build(const int *mask)
{
    std::fill(toff.begin(),toff.end(),-1);
    std::fill(tbase.begin(),tbase.end(),-1);
    ntile_alloc  = 0;
    ncell_active = 0;
    ncell_alloc  = 0;

    for(int ii=0; ii<ni; ++ii)
    for(int jj=0; jj<nj; ++jj)
    {
    const size_t n = size_t(ii)*nj + jj;
    act[n] = mask[n]>0 ? 1 : 0;

        if(act[n])
        {
        ++ncell_active;
        int &t = toff[size_t(ii/tile)*nty + jj/tile];

        if(t<0)
        t = ntile_alloc++;
        }
    }

    // first cell of every allocated tile; tiles are clipped at the end of the range
    for(int ti=0; ti<ntx; ++ti)
    for(int tj=0; tj<nty; ++tj)
    {
    const size_t t = size_t(ti)*nty + tj;

        if(toff[t]>=0)
        {
        tbase[t] = ncell_alloc;
        ncell_alloc += long(std::min(tile,ni-ti*tile))*std::min(tile,nj-tj*tile);
        }
    }

    // release the old pool before allocating the new one (no peak of two pools)
    decltype(pool)().swap(pool);
    pool.resize(size_t(ncell_alloc)*nbin);
}

void seastate_store::fill(float val, int nt)
{
    nt = std::max(1,std::min(nt,ni));

    const std::function<void(int)> job = [&](int t)
    {
        for(int ii=t; ii<ni; ii+=nt)
        for(int jj=0; jj<nj; ++jj)
        {
        float *s = spec(ii+imin,jj+jmin);

        if(s!=nullptr)
        std::fill(s,s+nbin,act[size_t(ii)*nj+jj] ? val : 0.0f);
        }
    };
    seastate_implicit::run_threads(nt,job);
}

bool seastate_store::copy_from(const seastate_store &s, int nth)
{
    if(s.ni!=ni || s.nj!=nj || s.nbin!=nbin || s.tile!=tile || s.tbase!=tbase || s.pool.size()!=pool.size())
    return false;

    const size_t n = pool.size();
    const int nt = (n*sizeof(float)>(size_t(64)<<20)) ? std::max(1,std::min(nth,16)) : 1;

    if(nt==1)
    std::copy(s.pool.begin(),s.pool.end(),pool.begin());
    else
    {
    // N_old of every step of a large grid (t50n: 0.4 GB, 12 ms on one thread)
    std::vector<std::thread> th;
    const size_t part = (n + size_t(nt) - 1)/size_t(nt);
        for(int t=0; t<nt; ++t)
        {
        const size_t a = std::min(n,size_t(t)*part), b = std::min(n,a + part);
        if(a<b)
        th.emplace_back([&,a,b]() {std::copy(s.pool.begin()+a,s.pool.begin()+b,pool.begin()+a);});
        }
    for(auto &x : th)
    x.join();
    }
    return true;
}
