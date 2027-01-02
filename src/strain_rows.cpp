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

#include"strain.h"
#include"lexer.h"
#include"fdm.h"
#include"field.h"

// The strain and the rotation of a column of cells at once, the values of the functions of one cell to the last bit

namespace
{
// The derivative across the component: f on the two faces of the cell (0 and -sc), in the direction sd; gradient::pudy and the
// like.  walls: where the face and its two neighbours lie in no cell of the component, the other face alone (the functions
// with a field); without, the mean (those with fdm)
template<bool walls, class DD>
inline __attribute__((always_inline)) double across(const double *__restrict const f, const int *__restrict const fl, const long q, const long sc, const long sd, const DD &D)
{
    double f1 = 0.5, f2 = 0.5;

    if(walls)
    {
        const bool a = fl[q]<0 && fl[q-sd]<0 && fl[q+sd]<0;
        const bool b = fl[q-sc]<0 && fl[q-sc-sd]<0 && fl[q-sc+sd]<0;
        f2 = a ? 0.0 : f2;
        f1 = a ? 1.0 : f1;
        f2 = b ? 1.0 : f2;
        f1 = b ? 0.0 : f1;
    }

    return ((f2*f[q+sd]+f1*f[q-sc+sd]) - (f2*f[q-sd]+f1*f[q-sc-sd]))/D;
}

template<bool walls>
void tensor_row(lexer *p, fdm *a, const int i, const int j, const int n, double *__restrict const S, double *__restrict const R)
{
    const int marge = increment::marge;
    const long si = (long)p->jmax*p->kmax, sj = p->kmax;
    const long c = (i-p->imin)*si + (j-p->jmin)*sj - p->kmin;
    const double *__restrict const u = a->u.V+c, *__restrict const v = a->v.V+c, *__restrict const w = a->w.V+c;
    const int *__restrict const f1 = p->flag1+c, *__restrict const f2 = p->flag2+c, *__restrict const f3 = p->flag3+c;
    const double *__restrict const ZN = p->DZN+marge, *__restrict const ZP = p->DZP+marge;
    const double dxn = p->DXN[IP], dyn = p->DYN[JP], dx2 = p->DXP[IP]+p->DXP[IM1], dy2 = p->DYP[JP]+p->DYP[JM1];
    const bool y = (p->j_dir==1);

    #pragma omp simd
    for(int k=0; k<n; ++k)
    {
        const double dz2 = ZP[k]+ZP[k-1];

        const double s11 = (u[k] - u[k-si])/dxn;
        const double s33 = (w[k] - w[k-1])/ZN[k];
        const double uz = across<walls>(u,f1,k,si,1,dz2);
        const double wx = across<walls>(w,f3,k,1,si,dx2);
        const double s13 = uz + wx;

        const double s22y = (v[k] - v[k-sj])/dyn;
        const double uy = across<walls>(u,f1,k,si,sj,dy2);
        const double vx = across<walls>(v,f2,k,sj,si,dx2);
        const double vz = across<walls>(v,f2,k,sj,1,dz2);
        const double wy = across<walls>(w,f3,k,1,sj,dy2);

        const double s22 = y ? s22y : 0.0;
        const double s12 = y ? uy + vx : 0.0;
        const double s23 = y ? vz + wy : 0.0;

        S[k] = 2.0*s11*s11 + 2.0*s22*s22 + 2.0*s33*s33 + s12*s12 + s13*s13 + s23*s23;

        const double r12 = y ? uy - vx : 0.0;
        const double r13 = uz - wx;
        const double r23 = y ? vz - wy : 0.0;

        R[k] = r12*r12 + r13*r13 + r23*r23;
    }
}
}

// the squares of strainterm and rotationterm (before the root) of the cells k = 0 .. n-1 of the column i, j
void strain::strain_row(lexer *p, fdm *a, int ii, int jj, int n, double *S, double *R)
{
    tensor_row<true>(p,a,ii,jj,n,S,R);
}

// the factor of the eddy viscosity in pk
void strain::pk_row(lexer *p, fdm *a, int ii, int jj, int n, double *S, double *R)
{
    tensor_row<false>(p,a,ii,jj,n,S,R);
}
