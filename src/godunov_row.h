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
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef GODUNOV_ROW_H_
#define GODUNOV_ROW_H_

#include<cmath>

// (godunov.cpp, godunov_rows.cpp)
namespace
{
// one of two values, both worked out: no branch in the loops over a row
inline __attribute__((always_inline)) double sel(const bool c, const double x, const double y) { return c ? x : y; }

// A row of n control volumes along z in one direction: the limited slope s (godunov::mc) and the transverse term t, the
// upwind slope times the velocity c; c the mean of the velocities on the two faces (godunov::vx, vy, vz: the values w + o[0..3],
// mean: the faces are means of two values).  dl(k), dr(k): the distances to the centres on the two sides.  The operations are
// those of a control volume alone
template<class DL, class DR>
inline __attribute__((always_inline)) void godunov_row(const int n, const double *__restrict const f, const long st, const DL &dl, const DR &dr,
                        const double *__restrict const w, const long *const o, const bool mean,
                        double *__restrict const c, double *__restrict const s, double *__restrict const t)
{
    const double *__restrict const w0 = w+o[0], *__restrict const w1 = w+o[1], *__restrict const w2 = w+o[2], *__restrict const w3 = w+o[3];

    if(mean)
    #pragma omp simd
    for(int k=0; k<n; ++k)
    c[k] = 0.5*(0.5*(w0[k]+w1[k]) + 0.5*(w2[k]+w3[k]));

    else
    #pragma omp simd
    for(int k=0; k<n; ++k)
    c[k] = 0.5*(w0[k]+w2[k]);

    #pragma omp simd
    for(int k=0; k<n; ++k)
    {
        const double l = (f[k]-f[k-st])/dl(k);
        const double r = (f[k+st]-f[k])/dr(k);
        const double al = 2.0*fabs(l), ar = 2.0*fabs(r), am = 0.5*fabs(l+r);
        const double m1 = sel(ar<al,ar,al);
        const double m2 = sel(am<m1,am,m1);
        s[k] = sel(l*r<=0.0, 0.0, sel(l>0.0,1.0,-1.0)*m2);
        t[k] = c[k]*sel(c[k]>0.0,l,r);
    }
}

// the offsets of the velocity component d on the two faces of a control volume of the variable ipol; S: the strides
inline void godunov_offsets(const int ipol, const int d, const long *const S, long *const o)
{
    const int s = ipol-1;

    if(ipol==4)
    {
    o[0] = o[1] = -S[d];
    o[2] = o[3] = 0;
    }
    else if(d==s)
    {
    o[0] = 0; o[1] = -S[d];
    o[2] = 0; o[3] = S[d];
    }
    else
    {
    o[0] = -S[d]; o[1] = -S[d]+S[s];
    o[2] = 0;     o[3] = S[s];
    }
}
}

#endif
