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

#ifndef WENO_ROW_H_
#define WENO_ROW_H_

#include<cmath>
#include<vector>
#include<Eigen/Dense>
#include"lexer.h"
#include"increment.h"

// WENO5 (weno5_nug of weno_nug_func.h, the weights F 37 0 / D 12 0) for a row of cells in the lanes of the vector unit, the
// same operations as for one cell: reinidisc_f, weno_hj_df_nug, iweno_hj_df_nug
namespace weno_row
{
// The roots of a row, four at a time.  Eigen's root of eight values (AVX-512) is an approximation, off in the
// last digit, and the cells before the first aligned address get the exact one: the result would depend on where
// the row lies in the memory, and two runs of one program would differ.  The root of four is exact everywhere.
inline void row_sqrt(double *const x, const int n)
{
    typedef Eigen::Map<Eigen::Array4d> four;
    int q = 0;

    for(; q+4<=n; q+=4)
    four(x+q) = four(x+q).sqrt();

    for(; q<n; ++q)
    x[q] = sqrt(x[q]);
}

enum rowcoef {RC_C1,RC_C2,RC_C3,RC_S10,RC_S11,RC_S12,RC_S20,RC_S21,RC_S22,RC_S30,RC_S31,RC_S32,
              RC_Q10,RC_Q11,RC_Q20,RC_Q21,RC_Q30,RC_Q31,RC_N};

// one of two values, both worked out: no branch in the loops over a row
inline __attribute__((always_inline)) double sel(const bool c, const double a, const double b) { return c ? a : b; }

// the coefficients of weno5_nug for the side up (0, 3), the reconstruction as sums
inline void row_coef(double *const *const qf, const double *const cf, double *const *const isf, const int up, double *const c, const int st)
{
    for(int m=0; m<3; ++m)
    {
        c[(RC_C1+m)*st] = cf[up+m];

        for(int n=0; n<3; ++n)
        c[(RC_S10+3*m+n)*st] = isf[up+m][n];

        c[(RC_Q10+2*m)*st] = qf[up+m][0];
    }

    c[RC_Q11*st] = (up==0) ? -qf[0][1] : qf[3][1];
    c[RC_Q21*st] = -qf[up+1][1];
    c[RC_Q31*st] = (up==0) ? qf[2][1] : -qf[5][1];
}

// the nonlinear weights from the five divided differences q1 .. q5, R(m): the coefficient m of the side
template<class RR>
inline __attribute__((always_inline)) void weights(const double q1, const double q2, const double q3, const double q4, const double q5,
                       const RR &R, const double psi, const double epsilon, double &w1, double &w2, double &w3)
{
    const double dq12 = q1 - q2;
    const double dq23 = q2 - q3;
    const double dq32 = q3 - q2;
    const double dq34 = q3 - q4;
    const double dq43 = q4 - q3;
    const double dq54 = q5 - q4;

    const double is1 = R(RC_S10)*dq54*dq54 + R(RC_S11)*(dq54)*(dq34) + R(RC_S12)*dq34*dq34;
    const double is2 = R(RC_S20)*dq23*dq23 + R(RC_S21)*(dq43)*(dq23) + R(RC_S22)*dq43*dq43;
    const double is3 = R(RC_S30)*dq12*dq12 + R(RC_S31)*(dq32)*(dq12) + R(RC_S32)*dq32*dq32;

    const double c1 = R(RC_C1), c2 = R(RC_C2), c3 = R(RC_C3);

    const double is1_psi = is1 + psi;
    const double is2_psi = is2 + psi;
    const double is3_psi = is3 + psi;
    const double a1 = is1_psi*is1_psi;
    const double a2 = is2_psi*is2_psi;
    const double a3 = is3_psi*is3_psi;
    const double sum = c1/a1 + c2/a2 + c3/a3;
    w1 = c1/(epsilon + a1*sum);
    w2 = c2/(epsilon + a2*sum);
    w3 = c3/(epsilon + a3*sum);
}

// the value; u: the stencils of the other side (rows 3 .. 5 of the tables)
template<class RR>
inline __attribute__((always_inline)) double value(const bool u, const double q1, const double q2, const double q3, const double q4, const double q5,
                       const RR &R, const double psi, const double epsilon)
{
    double w1,w2,w3;
    weights(q1,q2,q3,q4,q5,R,psi,epsilon,w1,w2,w3);

    const double dq12 = q1 - q2;
    const double dq23 = q2 - q3;
    const double dq32 = q3 - q2;
    const double dq34 = q3 - q4;
    const double dq43 = q4 - q3;
    const double dq54 = q5 - q4;

    // (the differences of the two sides: q4-q3 for the minus side is q2-q3 for the plus side in the second
    // stencil, q1-q2 and q3-q2 change places in the third)
    const double r2a = sel(u,dq23,dq43);
    const double r2b = sel(u,dq43,dq23);
    const double r3a = sel(u,dq32,dq12);
    const double r3b = sel(u,dq12,dq32);

    return w1*(q4 + R(RC_Q10)*(dq34) + R(RC_Q11)*(dq54))
         + w2*(q3 + R(RC_Q20)*r2a + R(RC_Q21)*r2b)
         + w3*(q2 + R(RC_Q30)*r3a + R(RC_Q31)*r3b);
}

// the derivative of a row, the side of each cell from S (-1: all cells the stencils of the minus side, 1: all of the plus side,
// 0: by the sign of sd, < 0 the plus side).  r[0..5]: the divided differences between the cells -3 and -2, .. 2 and 3
template<int S, class CC, class EE>
inline __attribute__((always_inline)) void value_row(const int n, const double *const *const r, const double *__restrict const sd, const CC &C, const EE &E,
                       const double psi, const double epsilon, double *__restrict const g)
{
    const double *__restrict const r0 = r[0], *__restrict const r1 = r[1], *__restrict const r2 = r[2];
    const double *__restrict const r3 = r[3], *__restrict const r4 = r[4], *__restrict const r5 = r[5];

    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        if(S<0)
        g[q] = value(false,r0[q],r1[q],r2[q],r3[q],r4[q],[&](const int m){ return C(m,q); },psi,epsilon);

        else if(S>0)
        g[q] = value(true,r1[q],r2[q],r3[q],r4[q],r5[q],[&](const int m){ return E(m,q); },psi,epsilon);

        else
        {
        const bool u = sd[q]<0.0;
        g[q] = value(u,sel(u,r1[q],r0[q]),sel(u,r2[q],r1[q]),sel(u,r3[q],r2[q]),sel(u,r4[q],r3[q]),sel(u,r5[q],r4[q]),
                     [&](const int m){ return sel(u,E(m,q),C(m,q)); },psi,epsilon);
        }
    }
}

// minus, plus: how many cells of the row take the one and the other side
template<class CC, class EE>
inline void value_rows(const int n, const int minus, const int plus, const double *const *const r, const double *const sd, const CC &C, const EE &E,
                       const double psi, const double epsilon, double *const g)
{
    if(plus==0)
    value_row<-1>(n,r,sd,C,E,psi,epsilon,g);
    else if(minus==0)
    value_row<1>(n,r,sd,C,E,psi,epsilon,g);
    else
    value_row<0>(n,r,sd,C,E,psi,epsilon,g);
}

// The divided differences (f(m+1)-f(m))/D(m) between neighbouring cells of a field for the rows k0 .. k1-1 of its columns, each
// made once: a cell takes five of them in every direction, and made them all itself.  For x and y the last six rows are
// kept, made when a row is asked for the first time.  The field must not change between begin and the last row
class differences
{
public:
    void begin(lexer *p, const double *V, int kl, int kh)
    {
        f = V;
        k0 = kl;
        n = kh-kl;
        nj = p->knoy;
        si = (long)p->jmax*p->kmax;
        sj = p->kmax;
        q0 = -p->imin*si - p->jmin*sj - p->kmin + k0;
        DX = p->DXP+increment::marge;
        DY = p->DYP+increment::marge;
        DZ = p->DZP+increment::marge+k0;
        bx.resize(size_t(6)*nj*n);
        by.resize(size_t(6)*n);
        bz.resize(n+6);
        sx.assign(size_t(6)*nj,-1000000000L);
        sy.assign(6,-1000000000L);
    }

    // r[0..5] at the first cell k of the column i, j
    void x(int i, int j, int k, const double **r)
    {
        for(int m=0; m<6; ++m)
        {
            const int ii = i+m-3, s = (ii+6)%6;
            double *const b = &bx[(size_t(s)*nj+j)*n];
            if(sx[size_t(s)*nj+j]!=ii)
            {
            make(f+q0+ii*si+j*sj,si,DX[ii],b);
            sx[size_t(s)*nj+j] = ii;
            }
            r[m] = b+k-k0;
        }
    }

    void y(int i, int j, int k, const double **r)
    {
        for(int m=0; m<6; ++m)
        {
            const int jj = j+m-3, s = (jj+6)%6;
            const long key = long(i)*1000000L+jj;
            double *const b = &by[size_t(s)*n];
            if(sy[s]!=key)
            {
            make(f+q0+i*si+jj*sj,sj,DY[jj],b);
            sy[s] = key;
            }
            r[m] = b+k-k0;
        }
    }

    void z(int i, int j, int k, int len, const double **r)
    {
        const double *__restrict const F = f+q0+i*si+j*sj+k-k0, *__restrict const D = DZ+k-k0;
        double *__restrict const b = bz.data()+3;

        #pragma omp simd
        for(int q=-3; q<len+2; ++q)
        b[q] = (F[q+1]-F[q])/D[q];

        for(int m=0; m<6; ++m)
        r[m] = b+m-3;
    }

private:
    void make(const double *__restrict const F, const long st, const double D, double *__restrict const b) const
    {
        #pragma omp simd
        for(int q=0; q<n; ++q)
        b[q] = (F[q+st]-F[q])/D;
    }

    const double *f = nullptr, *DX = nullptr, *DY = nullptr, *DZ = nullptr;
    int k0 = 0, n = 0, nj = 0;
    long si = 0, sj = 0, q0 = 0;
    std::vector<double> bx, by, bz;
    std::vector<long> sx, sy;
};

// the coefficients of the k-direction for both sides, rows of n values; true: they are the same in every cell (a grid that is
// uniform in z), the values of the first cell stand for all
inline bool column_coef(double *const *const *const *const qfz, const double *const *const *const cfz, double *const *const *const *const isfz, const int n, std::vector<double> &rcz)
{
    rcz.resize(size_t(2*RC_N)*n);
    bool same = true;

    for(int kk=0; kk<n; ++kk)
    {
        row_coef(qfz[kk+increment::marge][0],cfz[kk+increment::marge][0],isfz[kk+increment::marge][0],0,&rcz[kk],n);
        row_coef(qfz[kk+increment::marge][0],cfz[kk+increment::marge][0],isfz[kk+increment::marge][0],3,&rcz[size_t(RC_N)*n+kk],n);
    }

    for(int m=0; m<2*RC_N && same; ++m)
    for(int kk=1; kk<n; ++kk)
    same = same && rcz[size_t(m)*n+kk]==rcz[size_t(m)*n];

    return same;
}
}

#endif
