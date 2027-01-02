/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef SEDIMENT_ROWS_H_
#define SEDIMENT_ROWS_H_

#include"host_threads.h"
#include"lexer.h"
#include"increment.h"
#include<algorithm>
#include<mutex>

// The cell loops of a bed update in the threads of the host, where SFLOW runs on a device (N 60: one rank, the other cores
// are free; sflow_f::device_sediment turns them on with host_par_use). Else one call f(0,knox), the loop as it is.
//
//     sed_rows(p,[&](int i0, int i1)
//     {
//         SEDROWS                          // SEDSLICELOOP with a local i, j (SLICEROWS1, 2, 4: SLICELOOP1, 2, 4)
//         s->dh(i,j) = p->dtsed*s->vz(i,j);
//     });
//
// The body writes its own cell only and calls nothing that reads the static i, j of increment (pos_x: sed_x): the result
// is that of the loop, for any number of threads.

#define BASEROWS for(int i=i0; i<i1; ++i) for(int j=0; j<p->knoy; ++j)
#define SLICEROWS4 BASEROWS PSLICECHECK4
#define SLICEROWS1 for(int i=i0; i<std::min(i1,p->knox-p->ulast); ++i) for(int j=0; j<p->knoy; ++j) PSLICECHECK1
#define SLICEROWS2 for(int i=i0; i<i1; ++i) for(int j=0; j<p->knoy-p->vlast; ++j) PSLICECHECK2
#define SEDROWS BASEROWS PSLICECHECK4 SEDSLICECHECK

template<class F> inline void sed_rows(lexer *p, F &&f)
{
    host_par_if(p->knox,16L*p->knox*p->knoy,f);
}

// the largest value of the rows: f(i0,i1) that of a part, start for a part without a cell
template<class F> inline double sed_rows_max(lexer *p, double start, F &&f)
{
    double m = start;
    std::mutex mt;

    sed_rows(p,[&](int i0, int i1)
    {
        const double v = f(i0,i1);
        std::lock_guard<std::mutex> l(mt);
        m = std::max(m,v);
    });

    return m;
}

// pos_x of the cell (position::pos_x)
inline double sed_x(lexer *p, int ii, int jj)
{
    return (p->geo_curv==1) ? p->XC2D[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->XP[ii+increment::marge];
}

#endif
