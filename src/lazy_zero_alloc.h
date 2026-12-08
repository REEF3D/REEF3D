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

#ifndef LAZY_ZERO_ALLOC_H_
#define LAZY_ZERO_ALLOC_H_

#include <cstddef>
#include <cstdlib>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>

// Allocator for std::vector: the storage comes from calloc, and vector(n) does not write the elements, so the
// pages take memory only when first written. Use vector(n), never vector(n,T{}), resize(n,v) or assign: they write.
// Never resize or reseat a vector with this allocator (cached pointers, checkpoints).
template<class T>
struct lazy_zero_alloc
{
    static_assert(std::is_trivially_default_constructible<T>::value, "lazy_zero_alloc needs a trivial T");
    using value_type = T;

    lazy_zero_alloc() = default;
    template<class U> lazy_zero_alloc(const lazy_zero_alloc<U>&) noexcept {}

    T *allocate(std::size_t n)
    {
        void *q = calloc(n,sizeof(T));
        if(q==nullptr)
        throw std::bad_alloc();
        return static_cast<T*>(q);
    }
    void deallocate(T *q, std::size_t) noexcept {free(q);}

    // default-initialisation: no write, the calloc pages are already zero
    template<class U> void construct(U*) noexcept {}
    template<class U, class... A> void construct(U *q, A&&... a) {::new(static_cast<void*>(q)) U(std::forward<A>(a)...);}

    template<class U> bool operator==(const lazy_zero_alloc<U>&) const noexcept {return true;}
    template<class U> bool operator!=(const lazy_zero_alloc<U>&) const noexcept {return false;}
};

#endif
