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

#ifndef SEASTATE_STORE_H_
#define SEASTATE_STORE_H_

#include<algorithm>
#include<cstddef>
#include<cstdlib>
#include<new>
#include<utility>
#include<vector>
#ifndef _WIN32
#include<sys/mman.h>
#endif

// Phase 13: the pool of the spectra comes zeroed from calloc and is not written on allocation, so that its pages
// are first touched by the threads that fill or solve the cells (the serial zero fill took about 1 s per 2 GB).
// N 60, stage 3: from 64 kB on from mmap (zeroed and touched lazily as well), page-aligned, so that the Metal GPU can
// take the pool of the spectra as it is (newBufferWithBytesNoCopy) and sweep it in place
template<class T>
struct seastate_calloc_allocator
{
    typedef T value_type;
    seastate_calloc_allocator() = default;
    template<class U> seastate_calloc_allocator(const seastate_calloc_allocator<U>&) {}

    static constexpr size_t mapped = size_t(1)<<16;

    T *allocate(size_t n)
    {
        const size_t b = (n ? n : 1)*sizeof(T);
#ifndef _WIN32
        if(b>=mapped)
        {
            void *m = mmap(nullptr,b,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
            if(m==MAP_FAILED)
            throw std::bad_alloc();
            return static_cast<T*>(m);
        }
#endif
        void *m = std::calloc(n ? n : 1,sizeof(T));
        if(m==nullptr)
        throw std::bad_alloc();
        return static_cast<T*>(m);
    }
    void deallocate(T *m, size_t n)
    {
#ifndef _WIN32
        if((n ? n : 1)*sizeof(T)>=mapped)
        {
            munmap(static_cast<void*>(m),(n ? n : 1)*sizeof(T));
            return;
        }
#endif
        std::free(m);
    }

    // value initialisation (resize) leaves the zeros of calloc; with a value: placement new
    template<class U> void construct(U*) {}
    template<class U, class A, class... B> void construct(U *m, A &&a, B &&...b) {::new(static_cast<void*>(m)) U(std::forward<A>(a),std::forward<B>(b)...);}

    template<class U> bool operator==(const seastate_calloc_allocator<U>&) const {return true;}
    template<class U> bool operator!=(const seastate_calloc_allocator<U>&) const {return false;}
};

/*--------------------------------------------------------------------
REEF3D::SEASTATE - block-sparse storage of the wave action density
N(x,y,sigma,theta), single precision.

The 2D index range of a rank, ghost cells included (imin..imin+ni-1,
jmin..jmin+nj-1, the same range and cell order as the IJ macro), is cut
into square tiles of tile x tile cells (clipped at the end of the range,
so narrow domains are not padded). Storage is allocated only for
tiles that contain at least one active (sea) cell, so land and dry
areas cost no spectral memory. Inside a tile each cell holds one
contiguous spectrum of nbin floats (layout: see seastate_grid::bin).

  build(mask)   mask[(i-imin)*nj + (j-jmin)] > 0 marks an active cell
  spec(i,j)     pointer to the spectrum of cell (i,j), nullptr if the
                tile is not allocated
  active(i,j)   cell is active (allocated tiles also hold inactive
                cells, which are kept at zero)
  copy_from(s)  copy all spectra of a store with the same layout

No lexer or MPI dependency, so the class is unit-testable stand-alone.
--------------------------------------------------------------------*/

class seastate_store
{
public:
    seastate_store(int imin, int jmin, int ni, int nj, int nbin, int tile);

    void build(const int *mask);
    void fill(float val, int nt=1);   // nt threads (rows shared out), Phase 13
    bool copy_from(const seastate_store&, int nth=1);   // same layout only (same index range, tiles and mask);
                                                        // nth threads for a pool of more than 64 MB

    float *spec(int i, int j)
    {
        const long o = offset(i,j);
        return o<0 ? nullptr : &pool[size_t(o)];
    }

    const float *spec(int i, int j) const
    {
        const long o = offset(i,j);
        return o<0 ? nullptr : &pool[size_t(o)];
    }

    bool active(int i, int j) const
    {
        if(i<imin || j<jmin || i>=imin+ni || j>=jmin+nj)
        return false;
        return act[size_t(i-imin)*nj + (j-jmin)]!=0;
    }

    int nbins() const {return nbin;}
    int tile_size() const {return tile;}
    int tiles_total() const {return ntx*nty;}
    int tiles_allocated() const {return ntile_alloc;}
    long cells_allocated() const {return ncell_alloc;}
    long cells_active() const {return ncell_active;}
    size_t bytes() const {return pool.size()*sizeof(float) + toff.size()*(sizeof(int)+sizeof(long)) + act.size();}
    size_t bytes_dense() const {return size_t(ni)*nj*nbin*sizeof(float);}

    // N 60, stage 3: the pool of all spectra (spec(i,j) points into it), for a device that sweeps them in place
    float *pool_data() {return pool.data();}
    const float *pool_data() const {return pool.data();}
    size_t pool_floats() const {return pool.size();}

private:
    long offset(int i, int j) const
    {
        if(i<imin || j<jmin || i>=imin+ni || j>=jmin+nj)
        return -1;

        const int ii = i-imin;
        const int jj = j-jmin;
        const int tj = jj/tile;
        const size_t t = size_t(ii/tile)*nty + tj;

        if(toff[t]<0)
        return -1;

        const int wj = std::min(tile,nj-tj*tile);

        return (tbase[t] + long(ii%tile)*wj + (jj%tile))*nbin;
    }

    int imin, jmin, ni, nj, nbin, tile;
    int ntx, nty, ntile_alloc;
    long ncell_active, ncell_alloc;

    std::vector<int> toff;      // tile -> allocated tile number, -1: not allocated
    std::vector<long> tbase;    // tile -> first cell of the tile in the pool
    std::vector<char> act;      // active flag per cell
    std::vector<float,seastate_calloc_allocator<float>> pool;    // allocated tiles x tile^2 cells x nbin
};

#endif
