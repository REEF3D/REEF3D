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
Author: Alexander Hanke
--------------------------------------------------------------------*/

#ifndef SLICE_BASE_H_
#define SLICE_BASE_H_

#include "lexer.h"
#include "ckpt_registry.h"
#ifdef NHF_KCHECK
#include "nhf_kcheck.h"
#endif

#include <cstddef>
#include <new>
#include <type_traits>

template<typename T>
class slice_base
{
public:
    // the zeros of a new slice from calloc: its pages take memory only when written (a slice an option never uses
    // costs nothing)
    explicit slice_base(lexer *p, bool allocate=true) : imin(p->imin), jmin(p->jmin), jmax(p->jmax),
        m_size(allocate ? static_cast<std::size_t>(p->imax)*jmax : 0)
    {
        V = allocate ? zeros() : nullptr;
        if(allocate)
        ckid = ckpt_registry::add(p,'S',std::is_same<T,int>::value,V);
    }

    slice_base(const slice_base&) = delete;
    slice_base &operator=(const slice_base&) = delete;
    slice_base(slice_base&&) = delete;
    slice_base &operator=(slice_base&&) = delete;

    virtual ~slice_base()
    {
        ckpt_registry::remove(ckid);

        free(V);
        V = nullptr;
    }

#ifdef NHF_KCHECK
    // check build (nhf_kcheck.h): a row outside the slice is reported with the address of the caller
    __attribute__((noinline)) T& operator()(int ii, int jj) noexcept
    {
        if(jmin>-3 && (jj<jmin || jj>=jmin+jmax))
        nhf_jslice(__builtin_return_address(0),jj,jmin,jmax);
        return V[(ii-imin)*jmax + (jj-jmin)];
    }
#else
    inline T& operator()(int ii, int jj) noexcept {return V[(ii-imin)*jmax + (jj-jmin)];};
#endif
    inline T& operator[](int n) noexcept {return V[n];};

    T *data() noexcept {return V;}
    const T *data() const noexcept {return V;}

    // whole array including ghost cells
    std::size_t size() const noexcept {return m_size;}
    T *begin() noexcept {return V;}
    const T *begin() const noexcept {return V;}
    T *end() noexcept {return V+m_size;}
    const T *end() const noexcept {return V+m_size;}

protected:
    T *V;

private:
    T *zeros() const
    {
        T *v = static_cast<T*>(calloc(m_size,sizeof(T)));
        if(v==nullptr)
        throw std::bad_alloc();
        return v;
    }

    const int imin,jmin,jmax;
    const std::size_t m_size;

    unsigned long long ckid = 0;    // checkpoints (ckpt_registry.h)
};

#endif
