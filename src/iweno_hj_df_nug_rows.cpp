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

#include"air_skip.h"
#include"iweno_hj_df_nug.h"
#include"weno_row.h"
#include"lexer.h"
#include"fdm.h"
#include<algorithm>

using namespace weno_row;

// The implicit WENO5-HJ convection of a scalar (ipol 4: turbulence, concentration) by rows along z: the nonlinear weights from
// the values of the last step, the inner part of the stencil in the matrix, the rest in a->L.  The velocities at the cells are
// the means of those on the faces (flux_HJ_CDS2).  The values are those of wenoloop4 (aij_south .. aij_top), to the last bit.

namespace
{
// one direction. side -1: all velocities >= 0, 1: all < 0, 0: both are in the row. D(h,q): the spacing h cells further of the
// cell q. C, E: the coefficients of the two sides (row_coef). g: flagsf4 at the cells; the differences across a solid are 0:
// of which two cells for the last difference of a positive velocity (o41, o42) and the first of a negative one (o11, o12)
// goes by the loops over the cells, where they are not the same in the three directions.
// Lo: taken from a->L; P: added to the diagonal; Mm, Mp: the neighbours on the lower and the upper side
template<int side, class DD, class CC, class EE>
inline __attribute__((always_inline)) void iw_dir(const int n, const double *__restrict const F, const int *__restrict const g, const long st,
                    const long o42, const long o12, const DD &D, const CC &C, const EE &E, const double *__restrict const A,
                    const double psi, const double epsilon,
                    double *__restrict const Lo, double *__restrict const P, double *__restrict const Mm, double *__restrict const Mp)
{
    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        const double a = A[q];
        const double f2m = F[q-2*st], f1m = F[q-st], f0 = F[q], f1 = F[q+st], f2 = F[q+2*st];

        double lo0=0.0, p0=0.0, m0=0.0, n0=0.0, lo1=0.0, p1=0.0, m1=0.0, n1=0.0;

        // the velocity >= 0: aij_south, _east, _bottom
        if(side<=0)
        {
            const double f3m = F[q-3*st];
            const double q1 = (g[q-2*st]>0 && g[q-3*st]>0) ? (f2m-f3m)/D(-3,q) : 0.0;
            const double q2 = (g[q-st]>0 && g[q-2*st]>0) ? (f1m-f2m)/D(-2,q) : 0.0;
            const double q3 = (g[q]>0 && g[q-st]>0) ? (f0-f1m)/D(-1,q) : 0.0;
            const double q4 = (g[q+st]>0 && g[q+o42]>0) ? (f1-f0)/D(0,q) : 0.0;
            const double q5 = (g[q+2*st]>0 && g[q+st]>0) ? (f2-f1)/D(1,q) : 0.0;

            double w1,w2,w3;
            weights(q1,q2,q3,q4,q5,[&](const int m){ return C(m,q); },psi,epsilon,w1,w2,w3);

            const double q00 = C(RC_Q10,q), q01 = -C(RC_Q11,q), q10 = C(RC_Q20,q), q11 = -C(RC_Q21,q), q20 = C(RC_Q30,q), q21 = C(RC_Q31,q);

            const double t20 = w3*q20/D(-3,q);
            const double t11 = w2*q11/D(-2,q);
            const double t2s = w3*(1.0 - q20 - q21)/D(-2,q);
            const double t01 = w1*q01/D(1,q);
            const double t0s = w1*(1.0 - q00 + q01)/D(0,q);
            const double t10 = w2*q10/D(0,q);
            const double t00 = w1*q00/D(-1,q);
            const double t1s = w2*(1.0 - q10 + q11)/D(-1,q);
            const double t21 = w3*q21/D(-1,q);

            lo0 = f3m*(-t20)*a + f2m*(t11 - t2s + t20)*a + f2*(-t01)*a;
            p0 = (-t0s - t10 + t00 + t1s + t21)*a;
            m0 = (-t00 - t1s - t21 - t11 + t2s)*a;
            n0 = (t01 + t0s + t10)*a;
        }

        // < 0: aij_north, _west, _top
        if(side>=0)
        {
            const double f3 = F[q+3*st];
            const double q1 = (g[q-st]>0 && g[q+o12]>0) ? (f1m-f2m)/D(-2,q) : 0.0;
            const double q2 = (g[q]>0 && g[q-st]>0) ? (f0-f1m)/D(-1,q) : 0.0;
            const double q3 = (g[q+st]>0 && g[q]>0) ? (f1-f0)/D(0,q) : 0.0;
            const double q4 = (g[q+2*st]>0 && g[q+st]>0) ? (f2-f1)/D(1,q) : 0.0;
            const double q5 = (g[q+3*st]>0 && g[q+2*st]>0) ? (f3-f2)/D(2,q) : 0.0;

            double w1,w2,w3;
            weights(q1,q2,q3,q4,q5,[&](const int m){ return E(m,q); },psi,epsilon,w1,w2,w3);

            const double q30 = E(RC_Q10,q), q31 = E(RC_Q11,q), q40 = E(RC_Q20,q), q41 = -E(RC_Q21,q), q50 = E(RC_Q30,q), q51 = -E(RC_Q31,q);

            const double t51 = w3*q51/D(-2,q);
            const double t31 = w1*q31/D(2,q);
            const double t3s = w1*(1.0 - q30 - q31)/D(1,q);
            const double t41 = w2*q41/D(1,q);
            const double t30 = w1*q30/D(0,q);
            const double t4s = w2*(1.0 - q40 + q41)/D(0,q);
            const double t50 = w3*q50/D(0,q);
            const double t40 = w2*q40/D(-1,q);
            const double t5s = w3*(1.0 - q50 + q51)/D(-1,q);

            lo1 = f2m*(t51)*a + f2*(-t31 + t3s - t41)*a + f3*(t31)*a;
            p1 = (-t30 - t4s - t50 + t40 + t5s)*a;
            m1 = (-t40 - t5s - t51)*a;
            n1 = (-t3s + t41 + t30 + t4s + t50)*a;
        }

        const bool u = side>0 || (side==0 && a<0.0);

        Lo[q] = sel(u,lo1,lo0);
        P[q] = sel(u,p1,p0);
        Mm[q] = sel(u,m1,m0);
        Mp[q] = sel(u,n1,n0);
    }
}

template<class DD, class CC, class EE>
inline void iw_row(const int n, const double *F, const int *g, const long st, const long o42, const long o12, const DD &D, const CC &C, const EE &E,
                   const double *__restrict const A, const double psi, const double epsilon, double *Lo, double *P, double *Mm, double *Mp)
{
    int neg = 0;

    #pragma omp simd reduction(+:neg)
    for(int q=0; q<n; ++q)
    neg += A[q]<0.0 ? 1 : 0;

    if(neg==0)
    iw_dir<-1>(n,F,g,st,o42,o12,D,C,E,A,psi,epsilon,Lo,P,Mm,Mp);
    else if(neg==n)
    iw_dir<1>(n,F,g,st,o42,o12,D,C,E,A,psi,epsilon,Lo,P,Mm,Mp);
    else
    iw_dir<0>(n,F,g,st,o42,o12,D,C,E,A,psi,epsilon,Lo,P,Mm,Mp);
}
}

void iweno_hj_df_nug::rows4(lexer *p, fdm *a, field &b, field &uvel, field &vvel, field &wvel)
{
    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;
    const int nk = p->knoz;
    const double eps = weno_nug_func::epsilon;
    const bool y = (p->j_dir==1);
    const unsigned char *const skip = air_skip;

    work.resize(size_t(13+2*RC_N)*nk);
    double *w = work.data();
    auto row = [&]() { double *r = w; w += nk; return r; };
    double *__restrict const v = row();
    double *const L[3] = {row(),row(),row()}, *const P[3] = {row(),row(),row()};
    double *const Ms = row(), *const Mn = row(), *const Me = row(), *const Mw = row(), *const Mb = row(), *const Mt = row();
    double *const cz = w, *const ez = cz+size_t(RC_N)*nk;

    for(int kk=0; kk<nk; ++kk)
    {
    row_coef(qfz[kk+marge][0],cfz[kk+marge][0],isfz[kk+marge][0],0,cz+kk,nk);
    row_coef(qfz[kk+marge][0],cfz[kk+marge][0],isfz[kk+marge][0],3,ez+kk,nk);
    }

    int n = 0;

    for(int ii=0; ii<p->knox; ++ii)
    {
    double cx[RC_N], ex[RC_N], cy[RC_N], ey[RC_N];
    row_coef(qfx[ii+marge][0],cfx[ii+marge][0],isfx[ii+marge][0],0,cx,1);
    row_coef(qfx[ii+marge][0],cfx[ii+marge][0],isfx[ii+marge][0],3,ex,1);

    for(int jj=0; jj<p->knoy; ++jj)
    {
        const long c = (ii-p->imin)*sI + (jj-p->jmin)*sJ - p->kmin;
        const int *__restrict const fl = p->flag4+c;
        int m = 0, out = 0;

        #pragma omp simd reduction(+:m)
        for(int q=0; q<nk; ++q)
        m += fl[q]>0 ? 1 : 0;

        // the cells left out (air_skip.h) keep what the matrix holds
        if(skip!=nullptr)
        for(int q=0; q<nk; ++q)
        out += (fl[q]>0 && skip[c+q]!=0) ? 1 : 0;

        if(m==out)
        {
        n += m;
        continue;
        }

        const double *const F = b.V+c;
        const int *const g = p->flagsf4+c;

        auto vel = [&](const double *const U, const long st)
        {
            const double *__restrict const x = U+c, *__restrict const x1 = x-st;
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            v[q] = 0.5*(x[q] + x1[q]);
        };

        // (o42, o12 of iw_dir: iqmin, iqmax, ..)
        {
        vel(uvel.V,sI);
        const double *const X = p->DXP+ii+marge;
        const double d[6] = {X[-3],X[-2],X[-1],X[0],X[1],X[2]};
        iw_row(nk,F,g,sI,0,-sI,[&](int h, int){ return d[h+3]; },[&](int h, int){ return cx[h]; },[&](int h, int){ return ex[h]; },v,psi,eps,L[0],P[0],Ms,Mn);
        }

        if(y)
        {
        vel(vvel.V,sJ);
        row_coef(qfy[jj+marge][0],cfy[jj+marge][0],isfy[jj+marge][0],0,cy,1);
        row_coef(qfy[jj+marge][0],cfy[jj+marge][0],isfy[jj+marge][0],3,ey,1);
        const double *const Y = p->DYP+jj+marge;
        const double d[6] = {Y[-3],Y[-2],Y[-1],Y[0],Y[1],Y[2]};
        iw_row(nk,F,g,sJ,0,-2*sJ,[&](int h, int){ return d[h+3]; },[&](int h, int){ return cy[h]; },[&](int h, int){ return ey[h]; },v,psi,eps,L[1],P[1],Me,Mw);
        }

        {
        vel(wvel.V,1);
        const double *__restrict const Z = p->DZP+marge;
        iw_row(nk,F,g,1,2,-2,[=](int h, int q){ return Z[q+h]; },[=](int h, int q){ return cz[h*nk+q]; },[=](int h, int q){ return ez[h*nk+q]; },v,psi,eps,L[2],P[2],Mb,Mt);
        }

        double *__restrict const A = a->L.V+c;
        const double *__restrict const L0 = L[0], *__restrict const L1 = L[1], *__restrict const L2 = L[2];
        const double *__restrict const P0 = P[0], *__restrict const P1 = P[1], *__restrict const P2 = P[2];

        if(m==nk && out==0)
        {
            double *__restrict const Mp = &a->M.p[n];

            if(y)
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            {
            A[q] = A[q]-L0[q]-L1[q]-L2[q];
            Mp[q] = P0[q]+P1[q]+P2[q];
            }

            else
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            {
            A[q] = A[q]-L0[q]-L2[q];
            Mp[q] = P0[q]+P2[q];
            }

            std::copy(Ms,Ms+nk,&a->M.s[n]);
            std::copy(Mn,Mn+nk,&a->M.n[n]);
            if(y)
            {
            std::copy(Me,Me+nk,&a->M.e[n]);
            std::copy(Mw,Mw+nk,&a->M.w[n]);
            }
            std::copy(Mb,Mb+nk,&a->M.b[n]);
            std::copy(Mt,Mt+nk,&a->M.t[n]);
        }
        else
        {
            int r = n;
            for(int q=0; q<nk; ++q)
            if(fl[q]>0)
            {
                if(skip==nullptr || skip[c+q]==0)
                {
                A[q] = y ? A[q]-L0[q]-L1[q]-L2[q] : A[q]-L0[q]-L2[q];
                a->M.p[r] = y ? P0[q]+P1[q]+P2[q] : P0[q]+P2[q];
                a->M.s[r] = Ms[q];
                a->M.n[r] = Mn[q];
                if(y)
                {
                a->M.e[r] = Me[q];
                a->M.w[r] = Mw[q];
                }
                a->M.b[r] = Mb[q];
                a->M.t[r] = Mt[q];
                }
                ++r;
            }
        }

        n += m;
    }
    }

    count = n;
}
