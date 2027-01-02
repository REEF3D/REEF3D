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
#include"weno_flux_nug.h"
#include"weno_row.h"
#include"godunov_row.h"
#include"lexer.h"
#include"fdm.h"
#include<algorithm>

// The conservative WENO5 convection of weno_flux_nug::start by rows along z: the values on the upper faces of a row at once,
// every face once (the plane before and the row before are kept), the values of aij to the last bit.  Columns in which a solid
// or the bed cuts the vertical flux (flux_face_CDS2::w_flux) are left to aij

bool weno_flux_nug::start_rows(lexer *p, fdm *a, field &b, int ipol, field &uvel, field &vvel, field &wvel)
{
    using weno_row::row_coef;
    using weno_row::value_rows;
    const int NC = weno_row::RC_N;

    if(ipol<1 || ipol>4 || wtype!=0 || p->B200!=0 || p->S10==2 || p->D11!=2 || (ipol==2 && p->j_dir==0))
    return false;

    const bool y = (p->j_dir==1);
    const int s = ipol-1;
    const long S[3] = {(long)p->jmax*p->kmax, p->kmax, 1};
    const long q0 = -p->imin*S[0] - p->jmin*S[1] - p->kmin;
    const int nil = p->knox - (s==0 ? p->ulast : 0), njl = p->knoy - (s==1 ? p->vlast : 0), nk = p->knoz - (s==2 ? p->wlast : 0);
    const int *const flag = s==0 ? p->flag1 : (s==1 ? p->flag2 : (s==2 ? p->flag3 : p->flag4));
    double *const out = s==0 ? a->F.V : (s==1 ? a->G.V : (s==2 ? a->H.V : a->L.V));
    double *const DX = s==0 ? p->DXP : p->DXN, *const DY = s==1 ? p->DYP : p->DYN, *const DZ = s==2 ? p->DZP : p->DZN;
    const unsigned char *const skip = ipol<=3 ? air_skip : nullptr;
    const double eps = weno_nug_func::epsilon;
    const int us = s==0, vs = s==1, ws = s==2;
    const bool mean = (ipol<=3);

    if(nk<=0)
    return true;

    long o[3][4];
    for(int d=0; d<3; ++d)
    godunov_offsets(ipol,d,S,o[d]);

    // the faces k = -1 .. nk-1 of a column, the planes and rows before and after, the coefficients of the k-direction
    const int nf = nk+1;
    rwork.resize(size_t(2)*njl*nk + size_t(7)*nf + size_t(2*NC)*nf);
    double *px[2] = {rwork.data(), rwork.data()+size_t(njl)*nk};
    double *r0 = rwork.data()+size_t(2)*njl*nk;
    double *py[2] = {r0, r0+nf};
    double *const fz = r0+2*nf, *const v1 = r0+3*nf, *const v2 = r0+4*nf, *const val = r0+5*nf;
    double *const cz = r0+7*nf, *const ez = cz+size_t(NC)*nf;

    for(int kk=0; kk<nf; ++kk)
    {
    row_coef(qfz[kk+marge-1][ws],cfz[kk+marge-1][ws],isfz[kk+marge-1][ws],0,cz+kk,nf);
    row_coef(qfz[kk+marge-1][ws],cfz[kk+marge-1][ws],isfz[kk+marge-1][ws],3,ez+kk,nf);
    }

    // the velocities on the lower (e 0) and upper (e 1) faces in direction d, from the cell c on
    auto vface = [&](const field &U, int d, int e, long c, int n, double *__restrict v)
    {
        const double *__restrict const x = U.V+c+o[d][2*e], *__restrict const x1 = U.V+c+o[d][2*e+1];

        if(mean)
        #pragma omp simd
        for(int q=0; q<n; ++q)
        v[q] = 0.5*(x[q]+x1[q]);

        else
        std::copy(x,x+n,v);
    };

    // the values on the upper faces in the direction of stride st
    auto faces = [&](long c, long st, int n, const double *const v, const auto &C, const auto &E, double *f)
    {
        const double *const F = b.V+c;
        const double *const r[6] = {F-2*st,F-st,F,F+st,F+2*st,F+3*st};
        int minus = 0, plus = 0;

        #pragma omp simd reduction(+:minus,plus)
        for(int q=0; q<n; ++q)
        {
        minus += v[q]>0.0 ? 1 : 0;
        plus += v[q]<0.0 ? 1 : 0;
        }

        value_rows(n,minus,plus,r,v,C,E,psi,eps,f);
    };

    auto xplane = [&](int ii, double *f)
    {
        double c[NC], e[NC];
        row_coef(qfx[ii+marge][us],cfx[ii+marge][us],isfx[ii+marge][us],0,c,1);
        row_coef(qfx[ii+marge][us],cfx[ii+marge][us],isfx[ii+marge][us],3,e,1);

        for(int jj=0; jj<njl; ++jj)
        {
            const long q = q0 + ii*S[0] + jj*S[1];
            vface(uvel,0,1,q,nk,v2);
            faces(q,S[0],nk,v2,[&](int m, int){ return c[m]; },[&](int m, int){ return e[m]; },f+size_t(jj)*nk);
        }
    };

    auto yrow = [&](int ii, int jj, double *f)
    {
        double c[NC], e[NC];
        row_coef(qfy[jj+marge][vs],cfy[jj+marge][vs],isfy[jj+marge][vs],0,c,1);
        row_coef(qfy[jj+marge][vs],cfy[jj+marge][vs],isfy[jj+marge][vs],3,e,1);
        const long q = q0 + ii*S[0] + jj*S[1];
        vface(vvel,1,1,q,nk,v2);
        faces(q,S[1],nk,v2,[&](int m, int){ return c[m]; },[&](int m, int){ return e[m]; },f);
    };

    xplane(-1,px[0]);

    for(int ii=0; ii<nil; ++ii)
    {
        xplane(ii,px[1]);

        if(y)
        yrow(ii,-1,py[0]);

        for(int jj=0; jj<njl; ++jj)
        {
            const long c = q0 + ii*S[0] + jj*S[1];
            const int *__restrict const fl = flag+c;
            double *__restrict const L = out+c;

            if(y)
            yrow(ii,jj,py[1]);

            // a solid next to one of the cells above and below, in this column or in the one the velocity is the mean with
            const int *__restrict const g = p->flagsf4+c, *__restrict const g1 = g+(s<2 ? S[s] : 0);
            int cut = 0;

            #pragma omp simd reduction(+:cut)
            for(int q=-1; q<=nk; ++q)
            cut += (g[q]<0 || g1[q]<0) ? 1 : 0;

            if(cut>0)
            {
                i = ii;
                j = jj;
                uf = us;
                vf = vs;
                wf = ws;
                for(k=0; k<nk; ++k)
                if(fl[k]>0 && (skip==nullptr || skip[c+k]==0))
                L[k] += aij(p,a,b,ipol,uvel,vvel,wvel,DX,DY,DZ);
            }
            else
            {
                // the faces of the column: fz[q] the lower one of the cell q
                vface(wvel,2,1,c-1,nf,v2);
                faces(c-1,1,nf,v2,[=](int m, int q){ return cz[m*nf+q]; },[=](int m, int q){ return ez[m*nf+q]; },fz);

                const double *__restrict const fx1 = px[0]+size_t(jj)*nk, *__restrict const fx2 = px[1]+size_t(jj)*nk;
                const double *__restrict const fy1 = py[0], *__restrict const fy2 = py[1], *__restrict const f = fz;
                const double *__restrict const Z = DZ+marge;
                const double dx = DX[ii+marge], dy = DY[jj+marge];
                double *__restrict const w1 = v1, *__restrict const w2 = v2, *__restrict const t = val;

                vface(uvel,0,0,c,nk,w1);
                vface(uvel,0,1,c,nk,w2);
                #pragma omp simd
                for(int q=0; q<nk; ++q)
                t[q] = -((w2[q]*fx2[q] - w1[q]*fx1[q])/dx);

                if(y)
                {
                vface(vvel,1,0,c,nk,w1);
                vface(vvel,1,1,c,nk,w2);
                #pragma omp simd
                for(int q=0; q<nk; ++q)
                t[q] = t[q] - ((w2[q]*fy2[q] - w1[q]*fy1[q])/dy);
                }

                vface(wvel,2,0,c,nk,w1);
                vface(wvel,2,1,c,nk,w2);
                #pragma omp simd
                for(int q=0; q<nk; ++q)
                t[q] = t[q] - ((w2[q]*f[q+1] - w1[q]*f[q])/Z[q]);

                if(skip==nullptr)
                #pragma omp simd
                for(int q=0; q<nk; ++q)
                {
                const double r = L[q]+t[q];
                L[q] = fl[q]>0 ? r : L[q];
                }

                else
                for(int q=0; q<nk; ++q)
                if(fl[q]>0 && skip[c+q]==0)
                L[q] += t[q];
            }

            std::swap(py[0],py[1]);
        }

        std::swap(px[0],px[1]);
    }

    return true;
}
