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

#include "wsfline_core.h"
#include "ghostcell.h"
#include "lexer.h"
#include <charconv>
#include <cstdio>
#include <iomanip>
#include <string>

wsfline_core::wsfline_core(lexer *p, ghostcell *pgc, int nl, int nloc) : nline(nl)
{
    maxn = pgc->globalimax(nloc);
    sumn = pgc->globalisum(maxn);

    p->Darray(loc, nline + 1, maxn);
    p->Darray(wsf, nline + 1, maxn);
    p->Iarray(flag, nline + 1, maxn);
    p->Iarray(wsfpoints, nline + 1);

    p->Darray(loc_all, nline + 1, sumn);
    p->Darray(wsf_all, nline + 1, sumn);
    p->Iarray(flag_all, nline + 1, sumn);
    p->Iarray(rowflag, sumn);
}

wsfline_core::~wsfline_core()
{
}

void wsfline_core::reset()
{
    for(int q = 0; q < nline; ++q)
        for(int n = 0; n < maxn; ++n)
        {
            loc[q][n] = 1.0e20;
            wsf[q][n] = -1.0e20;
        }
}

void wsfline_core::write_rows(lexer *p, ghostcell *pgc, ofstream &wsfout, int prec, const function<double(double)> &coord,
                              const function<double(double)> &theory, const char *fill)
{
    int check;

    for(int q = 0; q < nline; ++q)
        wsfpoints[q] = sumn;

    // gather
    for(int q = 0; q < nline; ++q)
    {
        pgc->gather_double(loc[q], maxn, loc_all[q], maxn);
        pgc->gather_double(wsf[q], maxn, wsf_all[q], maxn);
        pgc->gather_int(flag[q], maxn, flag_all[q], maxn);

        if(p->mpirank == 0)
        {
            sort(loc_all[q], wsf_all[q], flag_all[q], 0, wsfpoints[q] - 1);
            remove_multientry(p, loc_all[q], wsf_all[q], flag_all[q], wsfpoints[q]);
        }
    }

    // write to file
    if(p->mpirank == 0)
    {
        for(int n = 0; n < sumn; ++n)
            rowflag[n] = 0;

        for(int n = 0; n < sumn; ++n)
        {
            check = 0;
            for(int q = 0; q < nline; ++q)
                if(flag_all[q][n] > 0 && loc_all[q][n] < 1.0e20)
                    check = 1;

            if(check == 1)
                rowflag[n] = 1;
        }

        // the rows into one buffer, written once: the numbers as snprintf %.*g (the format the stream uses for a
        // double of precision prec, so the files are byte-identical), one newline per row. Before, std::endl flushed
        // every row, one write call per point of the line: with the formatting 16 % of a breaking NHFLOW run with 2
        // layers, which writes a line of 1580 points every 0.025 s
        std::string out;
        out.reserve((size_t)sumn * nline * (theory ? 3 : 2) * (prec + 12));
        char buf[64];
        int last = -1;  // the precision the stream would be left with

        auto num = [&](double v, const char *sep)
        {
#if defined(__cpp_lib_to_chars) && !defined(_LIBCPP_VERSION)
            // libstdc++: std::to_chars, the same characters as printf (the standard says so), faster
            const std::to_chars_result r = std::to_chars(buf, buf + sizeof(buf), v, std::chars_format::general, prec);
            out.append(buf, r.ptr);
#else
            const int len = snprintf(buf, sizeof(buf), "%.*g", prec, v);
            out.append(buf, (size_t)MAX(0, MIN(len, (int)sizeof(buf) - 1)));
#endif
            out.append(sep);
            last = prec;
        };

        for(int n = 0; n < sumn; ++n)
        {
            check = 0;
            for(int q = 0; q < nline; ++q)
            {
                if(flag_all[q][n] > 0 && loc_all[q][n] < 1.0e20)
                {
                    num(coord(loc_all[q][n]), " \t ");
                    num(wsf_all[q][n], " \t  ");

                    if(theory)
                        num(theory(loc_all[q][n]), " \t  ");

                    check = 1;
                }

                if((flag_all[q][n] < 0 || loc_all[q][n] >= 1.0e20) && rowflag[n] == 1)
                {
                    out.append(fill);
                    out.append(fill);
                    last = 5;
                }
            }

            if(check == 1)
                out.push_back('\n');
        }

        wsfout.write(out.data(), (std::streamsize)out.size());

        if(last > 0)
            wsfout << setprecision(last);
    }
}

void wsfline_core::sort(double *a, double *b, int *c, int left, int right)
{
    // the points arrive along the line already in order on one rank (the cells of a row): the quicksort with the last
    // point as pivot took n^2/2 comparisons there (a 1D line of 1580 points written every 0.025 s: 6.5 % of a 2-layer
    // NHFLOW run). A strictly increasing range is left as it is, which is what the quicksort does with it
    bool sorted = true;
    for(int n = left; n < right; ++n)
        if(!(a[n] < a[n + 1]))
        {
            sorted = false;
            break;
        }

    if(!sorted)
        sort_qs(a, b, c, left, right);
}

void wsfline_core::sort_qs(double *a, double *b, int *c, int left, int right)
{
    if(left < right)
    {
        double pivot = a[right];
        int l = left;
        int r = right;

        do
        {
            while(a[l] < pivot)
                l++;

            while(a[r] > pivot)
                r--;

            if(l <= r)
            {
                double swap = a[l];
                double swapd = b[l];
                int swapc = c[l];

                a[l] = a[r];
                a[r] = swap;

                b[l] = b[r];
                b[r] = swapd;

                c[l] = c[r];
                c[r] = swapc;

                l++;
                r--;
            }
        }
        while(l <= r);

        sort_qs(a, b, c, left, r);
        sort_qs(a, b, c, l, right);
    }
}

void wsfline_core::remove_multientry(lexer *p, double *b, double *c, int *d, int &num)
{
    int oldnum = num;
    double xval = -1.12e23;

    int count = 0;

    double *f, *g;
    int *h;

    p->Darray(f, num);
    p->Darray(g, num);
    p->Iarray(h, num);

    for(int n = 0; n < num; ++n)
        g[n] = -1.12e22;

    for(int n = 0; n < oldnum; ++n)
    {
        if(xval <= b[n] + 0.001 * p->DXM && xval >= b[n] - 0.001 * p->DXM && count > 0)
            g[count - 1] = MAX(g[count - 1], c[n]);

        if(xval > b[n] + 0.001 * p->DXM || xval < b[n] - 0.001 * p->DXM)
        {
            f[count] = b[n];
            g[count] = c[n];
            h[count] = d[n];
            ++count;
        }

        xval = b[n];
    }

    for(int n = 0; n < count; ++n)
    {
        b[n] = f[n];
        c[n] = g[n];
        d[n] = h[n];
    }

    p->del_Darray(f, num);
    p->del_Darray(g, num);
    p->del_Iarray(h, num);

    num = count;
}
