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

#include"weno_hj_df_nug.h"
#include"weno_row.h"
#include"levelset_band.h"
#include"lexer.h"
#include"fdm.h"
#include<vector>

using namespace weno_row;

namespace
{
// -v times the WENO5-HJ derivative of one direction, added to L; v: the velocity of the cells, r: the differences (weno_row.h)
template<class CC, class EE>
inline void hj_row(const int n, const double *const *const r, const CC &C, const EE &E,
                   const double *__restrict const v, const bool first, const double psi, const double epsilon, double *__restrict const g, double *__restrict const L)
{
    int minus = 0, plus = 0;

    #pragma omp simd reduction(+:minus,plus)
    for(int q=0; q<n; ++q)
    {
    minus += v[q]>0.0 ? 1 : 0;
    plus += v[q]<0.0 ? 1 : 0;
    }

    value_rows(n,minus,plus,r,v,C,E,psi,epsilon,g);

    #pragma omp simd
    for(int q=0; q<n; ++q)
    {
        const double t = v[q]*sel(v[q]==0.0,0.0,g[q]);
        const double l = L[q]-t;
        L[q] = first ? -t : l;
    }
}
}

// The transport of the level set (ipol 4) by rows along z, the velocities at the cells the means of those on the faces
// (flux_HJ_CDS2): the values of aij, to the last bit.  m: the mask of F 48 or nullptr
void weno_hj_df_nug::rows4(lexer *p, fdm *a, field &b, field &uvel, field &vvel, field &wvel, const unsigned char *m)
{
    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;
    const int nk = p->knoz;
    const double eps = weno_nug_func::epsilon;
    const bool y = (p->j_dir==1);

    work.resize(size_t(3)*nk);
    double *__restrict const L = work.data();
    double *__restrict const v = L+nk;
    double *const g = v+nk;
    const bool same = column_coef(qfz,cfz,isfz,nk,rcz);
    const double *const cz = rcz.data(), *const ez = cz+size_t(RC_N)*nk;
    diff.begin(p,b.V,0,nk);

    for(int ii=0; ii<p->knox; ++ii)
    {
    double cx[RC_N], ex[RC_N], cy[RC_N], ey[RC_N];
    row_coef(qfx[ii+marge][0],cfx[ii+marge][0],isfx[ii+marge][0],0,cx,1);
    row_coef(qfx[ii+marge][0],cfx[ii+marge][0],isfx[ii+marge][0],3,ex,1);

    for(int jj=0; jj<p->knoy; ++jj)
    {
        const long q0 = (ii-p->imin)*sI + (jj-p->jmin)*sJ - p->kmin;
        const int *__restrict const fl = p->flag4+q0;
        int k0 = 0, k1 = nk;

        // the cells of the column from the first to the last one
        while(k0<k1 && !(fl[k0]>0 && (m==nullptr || m[q0+k0])))
        ++k0;
        while(k1>k0 && !(fl[k1-1]>0 && (m==nullptr || m[q0+k1-1])))
        --k1;

        const int n = k1-k0;
        if(n<=0)
        continue;

        const long c = q0+k0;
        const double *r[6];

        auto vel = [&](const double *const U, const long st)
        {
            const double *__restrict const x = U+c, *__restrict const x1 = x-st;
            #pragma omp simd
            for(int q=0; q<n; ++q)
            v[q] = 0.5*(x[q] + x1[q]);
        };

        {
        vel(uvel.V,sI);
        diff.x(ii,jj,k0,r);
        hj_row(n,r,[&](int h, int){ return cx[h]; },[&](int h, int){ return ex[h]; },v,true,psi,eps,g,L);
        }

        if(y)
        {
        vel(vvel.V,sJ);
        row_coef(qfy[jj+marge][0],cfy[jj+marge][0],isfy[jj+marge][0],0,cy,1);
        row_coef(qfy[jj+marge][0],cfy[jj+marge][0],isfy[jj+marge][0],3,ey,1);
        diff.y(ii,jj,k0,r);
        hj_row(n,r,[&](int h, int){ return cy[h]; },[&](int h, int){ return ey[h]; },v,false,psi,eps,g,L);
        }

        {
        vel(wvel.V,1);
        diff.z(ii,jj,k0,n,r);
        const double *__restrict const cc = cz+k0, *__restrict const ee = ez+k0;
        if(same)
        hj_row(n,r,[=](int h, int){ return cz[h*nk]; },[=](int h, int){ return ez[h*nk]; },v,false,psi,eps,g,L);
        else
        hj_row(n,r,[=](int h, int q){ return cc[h*nk+q]; },[=](int h, int q){ return ee[h*nk+q]; },v,false,psi,eps,g,L);
        }

        double *__restrict const A = a->L.V+c;
        const int *__restrict const f4 = p->flag4+c;

        if(m==nullptr)
        #pragma omp simd
        for(int q=0; q<n; ++q)
        {
        const double r = A[q]+L[q];
        A[q] = f4[q]>0 ? r : A[q];
        }

        else
        for(int q=0; q<n; ++q)
        if(f4[q]>0 && m[c+q])
        A[q] += L[q];
    }
    }
}
