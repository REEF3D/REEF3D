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

#ifndef FIELD_BASE_H_
#define FIELD_BASE_H_

#include "lexer.h"
#include "ckpt_registry.h"
#include "lazy_zero_alloc.h"

#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>

template<typename T>
class field_base
{
public:
    explicit field_base(lexer *p, bool allocate=true) : field_base(p, p->kmax, 0, allocate) {}

    field_base(const field_base&) = delete;
    field_base &operator=(const field_base&) = delete;
    field_base(field_base&&) = delete;
    field_base &operator=(field_base&&) = delete;

    virtual ~field_base()
    {
        ckpt_registry::remove(ckid);
    }

    /*!
     * @brief Width of the cached strides. Long for every payload, deliberately.
     *
     * Two reasons, both measured:
     *
     *  1. An int store through the reference operator() returns may alias an
     *     int stride member under TBAA, forcing the strides to be reloaded on
     *     every iteration of a writing loop. Long removes that alias and lets
     *     the address strength-reduce to an induction variable (~1.7-2.8x on
     *     int payloads).
     *
     *  2. More importantly, the width must be the SAME across every container a
     *     loop body touches. A REEF3D loop is typically "test an int flag,
     *     update a double field"; if the two disagree on stride width their
     *     index computations cannot be shared and the body builds two of them.
     *     Uniform long measured 1.35-1.50x on that shape versus 0.99-1.10x for
     *     uniform int and 1.15-1.27x for a mixed int/long split.
     *
     * The one shape narrow strides win (a pure double constant-store, ~1.2x) is
     * essentially just setVal, which takes the std::fill path anyway.
     * Do not make this payload-dependent — that was tried and measured worse.
     */
    using stride_t = long;

    // Origin and both strides are folded into m_base by cache_addressing(), so
    // these reach the element with two multiplies and no member subtractions.
    // Equivalent to V[(ii-imin)*jkmax + (jj-jmin)*kmax + kk-kmin].
    inline T &operator()(int ii, int jj, int kk) noexcept {return m_base[ii*m_js + jj*m_ks + kk];}
    inline const T &operator()(int ii, int jj, int kk) const noexcept {return m_base[ii*m_js + jj*m_ks + kk];}

    /*!
     * @brief Lightweight, capture-by-value view: the folded base pointer and
     * strides copied out once, so a loop body indexes local values instead of
     * reloading this->m_base/m_js/m_ks through operator(). Mirrors the amrex::Array4 captured by FIELDLOOP under USE_AMREX
     * (materialized once per tile, then indexed by value) so the same LOOP
     * macros can be hoisted out of the loop body and stay vectorizable.
     *
     * Canonical description of the aliasing rules; slice_base::View refers here.
     *
     * base is __restrict: while a View is alive, nothing else may reach the same
     * elements through another pointer. Do not hold a view() and a const_view()
     * (or two views) of the same field in one loop, e.g. out(i,j,k) = in(i+1,j,k)
     * on a single field, and do not mix a view with operator()/data() on that
     * field for writes; that is undefined behaviour. Drop __restrict if that
     * pattern is needed.
     */
    struct View
    {
        T *__restrict base;        ///< already origin-folded, see cache_addressing()
        stride_t js, ks;
        inline T &operator()(int ii, int jj, int kk) const noexcept
        { return base[ii*js + jj*ks + kk]; }
    };

    struct ConstView
    {
        const T *__restrict base;
        stride_t js, ks;
        inline const T &operator()(int ii, int jj, int kk) const noexcept
        { return base[ii*js + jj*ks + kk]; }
    };

    inline View view() noexcept { return View{m_base, m_js, m_ks}; }
    inline ConstView const_view() const noexcept { return ConstView{m_base, m_js, m_ks}; }

    /*!
     * @brief Exchanges storage with another field of identical extents in O(1).
     *
     * Re-derives both folded bases. Pointers taken from data()/view() before the
     * call follow the storage, not the field. Swap twice to restore; the
     * checkpoint registry is not updated, so do not checkpoint in between.
     */
    void swap_storage(field_base &o) noexcept
    {
        assert(V.size()==o.V.size() && jkmax==o.jkmax && kmax==o.kmax);
        V.swap(o.V);
        cache_addressing();
        o.cache_addressing();
    }

    T *data() noexcept {return V.data();}
    const T *data() const noexcept {return V.data();}

    // whole array including ghost cells and slack; 0 for allocate=false
    std::size_t size() const noexcept {return V.size();}
    T *begin() noexcept {return V.data();}
    const T *begin() const noexcept {return V.data();}
    T *end() noexcept {return V.data()+V.size();}
    const T *end() const noexcept {return V.data()+V.size();}

protected:
    /*!
     * @brief Vertical-extent-parameterised constructor.
     *
     * The whole class is agnostic about the vertical stride — cache_addressing()
     * folds whatever @p kz is into m_ks/m_js — so a field with a different number
     * of z-planes needs nothing but a different kz. @p slack is extra trailing
     * elements. The only user of both is field7 (sigma-grid layout); its class
     * documentation is the canonical description of that layout and the slack plane.
     *
     * allocate=false: the field is not used in this run (V stays empty)
     * checkpoint=false: scratch storage rebuilt before every use (e.g. a solver's
     * row numbering); not entered in the checkpoint registry
     */
    field_base(lexer *pp, int kz, std::size_t slack, bool allocate=true, bool checkpoint=true) :
        V(allocate ? static_cast<std::size_t>(pp->imax)*static_cast<std::size_t>(pp->jmax)*static_cast<std::size_t>(kz) + slack : 0),
        imin(pp->imin), jmin(pp->jmin),
        kmin(pp->kmin), kmax(kz),
        jkmax(static_cast<stride_t>(pp->jmax)*kz)
    {
        if(checkpoint && V.size() > 0)
        {
            if(kmax==pp->kmax && slack==0)
            {
                ckid = ckpt_registry::add(pp,'C',std::is_same<T,int>::value,V.data());
            }
            else if(kmax==pp->kmaxF)
            {
                // field7/fieldint7: the slack plane is headroom, not state - consumers take imax*jmax*kmaxF
                ckid = ckpt_registry::add(pp,'F',std::is_same<T,int>::value,V.data());
            }
        }

        cache_addressing();
    }

    /*!
     * @brief Precomputes the folded addressing used by operator() and view().
     *
     * The origin and both strides are folded into m_base so that
     *
     *   V[(ii-imin)*jkmax + (jj-jmin)*kmax + kk-kmin] == m_base[ii*m_js + jj*m_ks + kk]
     *
     * imin/jmin/kmin are all -margin, so m_base lands inside the allocation
     * rather than before it.
     *
     * The strides are long for every payload — see stride_t.
     *
     * Must be called after anything that can reseat V's storage.
     */
    void cache_addressing() noexcept
    {
        // m_base is formed below as V.data() minus the origin offset; that stays
        // inside the allocation only if no origin is positive
        assert(imin<=0 && jmin<=0 && kmin<=0);

        if(V.empty())
        {
            // allocate=false: no folded base into an empty buffer (and none left
            // dangling if V was emptied after being allocated)
            m_base = nullptr;
            m_js   = 0;
            m_ks   = 0;
            return;
        }

        m_js   = jkmax;
        m_ks   = kmax;
        m_base = V.data() - static_cast<long>(imin)*jkmax
                          - static_cast<long>(jmin)*kmax - kmin;
    }

    std::vector<T,lazy_zero_alloc<T>> V;

private:
    T       *m_base = nullptr;
    stride_t m_js   = 0;
    stride_t m_ks   = 0;

    const int imin,jmin,kmin,kmax;
    const stride_t jkmax; ///< i-stride; stride_t like m_js, which it seeds

    unsigned long long ckid = 0;    // checkpoints (ckpt_registry.h)
};

#endif
