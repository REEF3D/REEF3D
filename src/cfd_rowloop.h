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

#ifndef CFD_ROWLOOP_H_
#define CFD_ROWLOOP_H_

#include"lexer.h"

// The loops ULOOP, VLOOP, WLOOP (c 0, 1, 2) and LOOP (c 3) by columns: the cells of a column lie one
// after the other in k, so that the compiler can work on several cells at once. For the plain loops
// that set, copy, add or take a maximum; the values are those of the loops of looping.h, to the bit.
// The indices i, j, k of increment are not touched.
struct cfd_rows
{
    int ni, nj, nk;         // the columns and the cells of a column
    long si, sj, q0;        // the strides in i and j, the cell (0,0,0)
    const int *flag;        // > 0: a cell of the loop

    cfd_rows(lexer *p, int c)
    {
        ni = p->knox - (c==0 ? p->ulast : 0);
        nj = p->knoy - (c==1 ? p->vlast : 0);
        nk = p->knoz - (c==2 ? p->wlast : 0);
        sj = p->kmax;
        si = long(p->jmax)*p->kmax;
        q0 = -long(p->imin)*si - long(p->jmin)*sj - p->kmin;
        flag = (c==0) ? p->flag1 : ((c==1) ? p->flag2 : ((c==2) ? p->flag3 : p->flag4));
    }

    // body(i,j,q): the column i, j, whose first cell is the cell q of the arrays
    template<class B> inline void columns(B &&body) const
    {
        for(int i=0; i<ni; ++i)
        for(int j=0; j<nj; ++j)
        body(i,j,q0 + i*si + j*sj);
    }

    // f = v
    inline void set(double *f, double v) const
    {
        columns([&](int, int, long q)
        {
            double *__restrict x = f + q;
            const int *__restrict m = flag + q;

            for(int k=0; k<nk; ++k)
            x[k] = m[k]>0 ? v : x[k];
        });
    }

    // f = g
    inline void copy(double *f, const double *g) const
    {
        columns([&](int, int, long q)
        {
            double *__restrict x = f + q;
            const double *__restrict y = g + q;
            const int *__restrict m = flag + q;

            for(int k=0; k<nk; ++k)
            x[k] = m[k]>0 ? y[k] : x[k];
        });
    }

    // f += s*g
    inline void add(double *f, double s, const double *g) const
    {
        columns([&](int, int, long q)
        {
            double *__restrict x = f + q;
            const double *__restrict y = g + q;
            const int *__restrict m = flag + q;

            for(int k=0; k<nk; ++k)
            {
            const double z = x[k] + s*y[k];
            x[k] = m[k]>0 ? z : x[k];
            }
        });
    }

    // a cell of the loop holds NaN
    inline bool has_nan(const double *f) const
    {
        long n = 0;

        columns([&](int, int, long q)
        {
            const double *__restrict x = f + q;
            const int *__restrict m = flag + q;
            int c = 0;

            for(int k=0; k<nk; ++k)
            c += (m[k]>0) & (x[k]!=x[k]);

            n += c;
        });

        return n>0;
    }

    // the largest value of val(q,k) over the cells of the loop and v0
    template<class V> inline double largest(double v0, V &&val) const
    {
        constexpr int L = 8;
        double r[L];

        for(int l=0; l<L; ++l)
        r[l] = v0;

        columns([&](int, int, long q)
        {
            const int *__restrict m = flag + q;
            int k = 0;

            for(; k+L<=nk; k+=L)
            for(int l=0; l<L; ++l)
            {
            const double x = m[k+l]>0 ? val(q,k+l) : v0;
            r[l] = r[l]>x ? r[l] : x;
            }

            for(; k<nk; ++k)
            {
            const double x = m[k]>0 ? val(q,k) : v0;
            r[0] = r[0]>x ? r[0] : x;
            }
        });

        double v = r[0];

        for(int l=1; l<L; ++l)
        v = v>r[l] ? v : r[l];

        return v;
    }
};

#endif
