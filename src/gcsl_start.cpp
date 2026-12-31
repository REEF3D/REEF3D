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

#include "gcsl_yskip.h"
#include "ghostcell.h"
#include "lexer.h"
#include "slice.h"
#include "sliceint.h"

// The distro routines write margin cells deep behind a boundary cell. Per entry the depth is
// limited to the solid depth of column [2] of the gcbsl lists (gcb_seed; 0: not set, full
// margin): a solid one or two cells thick inside the domain is filled from both sides, but
// the fluid cells behind it are not overwritten.
static inline int gcsl_depth(int d, int m0)
{
    return (d > 0 && d < m0) ? d : m0;
}

// the y sides (cs 2, 3) at most jmargin deep (grid.h: one ghost row for the semi-implicit NHFLOW with one cell in y)
static inline int gcsl_depth(const lexer *p, int d, int m0, int cs)
{
    const int m = gcsl_depth(d, m0);
    return (cs == 2 || cs == 3) && p->jmargin < m ? p->jmargin : m;
}

namespace {
// the label of an entry (gcsleval*) depends on gcv, its bc and side cs and the settings of the run,
// not on the cell: evaluated once per (bc, cs) of a call
struct gcsl_labels
{
    int n = 0;
    int bc[8], cs[8], lab[8];
    template<class EV>
    int get(int b, int c, EV ev)
    {
        for(int k = 0; k < n; ++k)
            if(bc[k] == b && cs[k] == c)
                return lab[k];
        const int l = ev();
        if(n < 8)
        {
            bc[n] = b;
            cs[n] = c;
            lab[n] = l;
            ++n;
        }
        return l;
    }
};

// gcsl_neumann / gcsl_noslip (also for integer slices) at the cell c (sx: the stride in i), mg cells deep,
// inline (the same writes in the same order)
template<class T>
inline void gcsl_neumann_at(T *c, int sx, int cs, int mg)
{
    if(cs == 1)
        for(int q = 0; q < mg; ++q)
            c[-(q + 1) * sx] = c[0];

    if(cs == 2)
        for(int q = 0; q < mg; ++q)
            c[q + 1] = c[0];

    if(cs == 3)
        for(int q = 0; q < mg; ++q)
            c[-(q + 1)] = c[0];

    if(cs == 4)
        for(int q = 0; q < mg; ++q)
            c[(q + 1) * sx] = c[0];
}

inline void gcsl_zero_at(double *c, int sx, int cs, int mg)
{
    if(cs == 1)
        for(int q = 0; q < mg; ++q)
            c[-(q + 1) * sx] = 0.0;

    if(cs == 2)
        for(int q = 0; q < mg; ++q)
            c[q + 1] = 0.0;

    if(cs == 3)
        for(int q = 0; q < mg; ++q)
            c[-(q + 1)] = 0.0;

    if(cs == 4)
        for(int q = 0; q < mg; ++q)
            c[(q + 1) * sx] = 0.0;
}
}  // namespace

void ghostcell::gcsl_start1(lexer *p, slice &f, int gcv)
{
    const int m0 = margin;
    starttime = timer();

    // (labels 4 and 5 inline, the others through gcsldistro1)
    gcsl_labels L;
    const bool ysk = gcsl_yskip(p);  // (one cell in y: the y sides skipped, gcsl_yskip.h)
    QQGCSL1LOOP
    {
        const int ii = p->gcbsl1[qq][0], jj = p->gcbsl1[qq][1], bc = p->gcbsl1[qq][4], cs = p->gcbsl1[qq][3];
        if(ysk && (cs == 2 || cs == 3))
            continue;
        const int mg = gcsl_depth(p, p->gcbsl1[qq][2], m0, cs);
        const int lab = L.get(bc, cs, [&]
                              { return gcsleval1(p, gcv, bc, cs); });
        if(lab == 4)
            gcsl_neumann_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab == 5)
            gcsl_zero_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab != -1)
        {
            margin = mg;
            gcsldistro1(p, f, ii, jj, p->gcbsl1[qq][5], gcv, bc, cs);
            margin = m0;
        }
    }

    endtime = timer();
    p->gctime += endtime - starttime;

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparax(p, f, 1);
        gcslparacox(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }

    if(p->Y40 == 1 || p->Y40 == 3)
        dgcslpol1(p, f);
}

void ghostcell::gcsl_start2(lexer *p, slice &f, int gcv)
{
    const int m0 = margin;
    starttime = timer();

    // (labels 4 and 5 inline, the others through gcsldistro2)
    gcsl_labels L;
    QQGCSL2LOOP
    {
        const int ii = p->gcbsl2[qq][0], jj = p->gcbsl2[qq][1], bc = p->gcbsl2[qq][4], cs = p->gcbsl2[qq][3];
        const int mg = gcsl_depth(p, p->gcbsl2[qq][2], m0, cs);
        const int lab = L.get(bc, cs, [&]
                              { return gcsleval2(p, gcv, bc, cs); });
        if(lab == 4)
            gcsl_neumann_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab == 5)
            gcsl_zero_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab != -1)
        {
            margin = mg;
            gcsldistro2(p, f, ii, jj, p->gcbsl2[qq][5], gcv, bc, cs);
            margin = m0;
        }
    }

    endtime = timer();
    p->gctime += endtime - starttime;

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparax(p, f, 2);
        gcslparacox(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }

    if(p->Y40 == 1 || p->Y40 == 3)
        dgcslpol2(p, f);
}

void ghostcell::gcsl_start4(lexer *p, slice &f, int gcv)
{
    const int m0 = margin;
    starttime = timer();
    // (labels 4, 14 and 5 inline, the others through gcsldistro4)
    gcsl_labels L;
    // (one cell in y: the y sides skipped, gcsl_yskip.h; NHFLOW: in the time loop, the initialisation fills them)
    const bool ysk = gcsl_yskip(p) && (p->A10 != 5 || p->count > 0);
    QQGCSL4LOOP
    {
        const int ii = p->gcbsl4[qq][0], jj = p->gcbsl4[qq][1], bc = p->gcbsl4[qq][4], cs = p->gcbsl4[qq][3];
        if(ysk && (cs == 2 || cs == 3))
            continue;
        const int mg = gcsl_depth(p, p->gcbsl4[qq][2], m0, cs);
        const int lab = L.get(bc, cs, [&]
                              { return gcsleval4(p, gcv, bc, cs); });
        if(lab == 4 || (lab == 14 && (cs == 1 || cs == 4)))
            gcsl_neumann_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab == 5)
            gcsl_zero_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab == 7 || lab == 8)
        {
            margin = mg;
            gcsldistro4(p, f, ii, jj, p->gcbsl4[qq][5], gcv, bc, cs);
            margin = m0;
        }
    }
    endtime = timer();
    p->gctime += endtime - starttime;

    solid_forcing_bed(p, f);

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparax(p, f, 4);
        gcslparacox(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }

    if(p->Y40 == 1 || p->Y40 == 3)
        dgcslpol4(p, f);
}

void ghostcell::gcsl_start4_box(lexer *p, slice &f, int gcv, int i0, int i1, int j0, int j1)
{
    const int m0 = margin;
    starttime = timer();
    gcsl_labels L;
    const bool ysk = gcsl_yskip(p) && (p->A10 != 5 || p->count > 0);
    // (the boundary cells outside the box: their values and the ones next to them unchanged since their last set)
    QQGCSL4LOOP
    {
        const int ii = p->gcbsl4[qq][0], jj = p->gcbsl4[qq][1], bc = p->gcbsl4[qq][4], cs = p->gcbsl4[qq][3];
        if(ii < i0 || ii >= i1 || jj < j0 || jj >= j1)
            continue;
        if(ysk && (cs == 2 || cs == 3))
            continue;
        const int mg = gcsl_depth(p, p->gcbsl4[qq][2], m0, cs);
        const int lab = L.get(bc, cs, [&]
                              { return gcsleval4(p, gcv, bc, cs); });
        if(lab == 4 || (lab == 14 && (cs == 1 || cs == 4)))
            gcsl_neumann_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab == 5)
            gcsl_zero_at(&f(ii, jj), p->jmax, cs, mg);
        else if(lab == 7 || lab == 8)
        {
            margin = mg;
            gcsldistro4(p, f, ii, jj, p->gcbsl4[qq][5], gcv, bc, cs);
            margin = m0;
        }
    }
    endtime = timer();
    p->gctime += endtime - starttime;

    solid_forcing_bed(p, f);

    if(do_comms)
    {
        starttime = timer();
        gcslparax(p, f, 4);
        gcslparacox(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }

    if(p->Y40 == 1 || p->Y40 == 3)
        dgcslpol4(p, f);
}

void ghostcell::gcsl_start1int(lexer *p, sliceint &f, int gcv)
{
    const int m0 = margin;
    starttime = timer();
    QQGCSL1LOOP
    gcsl_neumann_at(&f(p->gcbsl1[qq][0], p->gcbsl1[qq][1]), p->jmax, p->gcbsl1[qq][3], gcsl_depth(p, p->gcbsl1[qq][2], m0, p->gcbsl1[qq][3]));
    endtime = timer();
    p->gctime += endtime - starttime;

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparax_int(p, f, 1);
        gcslparacox_int(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }
}

void ghostcell::gcsl_start2int(lexer *p, sliceint &f, int gcv)
{
    const int m0 = margin;
    starttime = timer();
    QQGCSL2LOOP
    gcsl_neumann_at(&f(p->gcbsl2[qq][0], p->gcbsl2[qq][1]), p->jmax, p->gcbsl2[qq][3], gcsl_depth(p, p->gcbsl2[qq][2], m0, p->gcbsl2[qq][3]));
    endtime = timer();
    p->gctime += endtime - starttime;

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparax_int(p, f, 1);
        gcslparacox_int(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }
}

void ghostcell::gcsl_start4int(lexer *p, sliceint &f, int gcv)
{
    const int m0 = margin;
    starttime = timer();
    QQGCSL4LOOP
    gcsl_neumann_at(&f(p->gcbsl4[qq][0], p->gcbsl4[qq][1]), p->jmax, p->gcbsl4[qq][3], gcsl_depth(p, p->gcbsl4[qq][2], m0, p->gcbsl4[qq][3]));
    endtime = timer();
    p->gctime += endtime - starttime;

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparax_int(p, f, 4);
        gcslparacox_int(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }
}

void ghostcell::gcsl_start4Vint(lexer *p, int *f, int gcv)
{
    const int m0 = margin;
    starttime = timer();
    // (one cell in y, the semi-implicit NHFLOW in the time loop: the y sides and the corners, all in the y ghost rows,
    // skipped as in gcsl_start4, gcsl_yskip.h)
    const bool ysk = p->A10 == 5 && gcsl_yskip(p) && p->count > 0;
    QQGCSL4LOOP
    if(!ysk || (p->gcbsl4[qq][3] != 2 && p->gcbsl4[qq][3] != 3))
        gcsl_neumann_at(f + (p->gcbsl4[qq][0] - p->imin) * p->jmax + (p->gcbsl4[qq][1] - p->jmin), p->jmax, p->gcbsl4[qq][3], gcsl_depth(p, p->gcbsl4[qq][2], m0, p->gcbsl4[qq][3]));
    endtime = timer();
    p->gctime += endtime - starttime;

    // corner ghost cells: only next to a cell with an inactive neighbour in x and one in y
    if(!ysk)
    {
        const int nj = p->jmax;
        const int *const flag = p->flagslice4;

        for(int ii = 0; ii < p->knox; ++ii)
        {
            const int q0 = (ii - p->imin) * nj - p->jmin;

            for(int q = q0; q < q0 + p->knoy; ++q)
                if(flag[q] > 0)
                {
                    const bool xm = flag[q - nj] < 0, xp = flag[q + nj] < 0;

                    if(!xm && !xp)
                        continue;

                    const bool ym = flag[q - 1] < 0, yp = flag[q + 1] < 0;

                    if(xm && ym && flag[q - nj - 1] < 0)
                        f[q - nj - 1] = f[q];

                    if(xm && yp && flag[q - nj + 1] < 0)
                        f[q - nj + 1] = f[q];

                    if(xp && ym && flag[q + nj - 1] < 0)
                        f[q + nj - 1] = f[q];

                    if(xp && yp && flag[q + nj + 1] < 0)
                        f[q + nj + 1] = f[q];
                }
        }
    }

    //  MPI Boundary Swap
    if(do_comms)
    {
        starttime = timer();
        gcslparaxV_int(p, f, 4);
        gcslparacoxV_int(p, f, gcv);
        endtime = timer();
        p->xtime += endtime - starttime;
    }
}
