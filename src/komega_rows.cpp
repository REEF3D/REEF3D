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

#include"air_skip.h"
#include"komega_func.h"
#include"weno_row.h"
#include"lexer.h"
#include"fdm.h"

using namespace weno_row;

// The eddy viscosity and the sources of k and omega by columns (komega_func::eddyvisc, kinsource, epssource), the values of
// the cells one by one to the last bit

void komega_func::eddyvisc_rows(lexer *p, fdm *a)
{
    const long si = (long)p->jmax*p->kmax, sj = p->kmax;
    const int nk = p->knoz;
    const double t31 = p->T31, t42 = p->T42, coeff = p->cmu*kw_alpha/kw_beta;
    const bool lim = (p->T34==1), stab = (p->T41>0);

    rwork.resize(size_t(3)*nk);
    double *__restrict const S = rwork.data(), *__restrict const R = S+nk, *__restrict const t = R+nk;

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    {
        const long c = (ii-p->imin)*si + (jj-p->jmin)*sj - p->kmin;
        const int *__restrict const fl = p->flag4+c;
        const unsigned char *const skip = air_skip!=nullptr ? air_skip+c : nullptr;
        int m = 0;

        if(skip!=nullptr)
        for(int q=0; q<nk; ++q)
        m += (fl[q]>0 && skip[q]==0) ? 1 : 0;

        if(skip!=nullptr && m==0)
        {
        // (without T 41 the eddy viscosity of these cells too is the one of eddyv0)
        if(!stab)
        for(int q=0; q<nk; ++q)
        if(fl[q]>0)
        a->eddyv.V[c+q] = eddyv0.V[c+q];
        continue;
        }

        const double *__restrict const K = kin.V+c, *__restrict const E = eps.V+c, *__restrict const vi = a->visc.V+c;
        double *__restrict const e0 = eddyv0.V+c, *__restrict const ev = a->eddyv.V+c;

        if(lim || stab)
        {
            strain_row(p,a,ii,jj,nk,S,R);
            row_sqrt(S,nk);
            if(stab)
            row_sqrt(R,nk);
        }

        #pragma omp simd
        for(int q=0; q<nk; ++q)
        t[q] = MAX(K[q]/(E[q]>1.0e-20 ? E[q] : 1.0e20),0.0);

        auto in = [&](int q) { return fl[q]>0 && (skip==nullptr || skip[q]==0); };

        // (one loop over the cells of the column each, with and without cells left out)
        auto viscosity = [&](const auto &cell)
        {
            if(lim)
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            {
            const double l = fabs(t31*K[q])/(S[q]+1.0e-20);
            const double r = MAX(MIN(t[q],l),0.0001*vi[q]);
            e0[q] = cell(q) ? r : e0[q];
            }

            else
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            {
            const double r = MAX(t[q],0.0001*vi[q]);
            e0[q] = cell(q) ? r : e0[q];
            }

            if(stab)
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            {
            const double s2 = S[q]*S[q], r2 = R[q]*R[q];
            const double x = coeff*r2/(t42*s2);
            const double ratio = s2<=1.0e-20 ? 1.0e20 : x;
            const double l = t[q]*ratio;
            const double r = MAX(MIN(e0[q],l),0.0001*vi[q]);
            ev[q] = cell(q) ? r : ev[q];
            }
        };

        if(skip==nullptr)
        viscosity([&](int q){ return fl[q]>0; });
        else
        viscosity(in);

        if(!stab)
        #pragma omp simd
        for(int q=0; q<nk; ++q)
        ev[q] = fl[q]>0 ? e0[q] : ev[q];
    }
}

// kin true: the destruction of k into the diagonal and its production (not in the cells of the wall law); false: those of omega
void komega_func::source_rows(lexer *p, fdm *a, bool kin_)
{
    const long si = (long)p->jmax*p->kmax, sj = p->kmax;
    const int nk = p->knoz;
    const double cd = kin_ ? p->cmu : kw_beta, alpha = kw_alpha;

    rwork.resize(size_t(3)*nk);
    double *__restrict const S = rwork.data(), *__restrict const R = S+nk;

    int n = 0;

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    {
        const long c = (ii-p->imin)*si + (jj-p->jmin)*sj - p->kmin;
        const int *__restrict const fl = p->flag4+c, *__restrict const wl = wallf.V+c;
        const unsigned char *const skip = air_skip!=nullptr ? air_skip+c : nullptr;
        const double *__restrict const E = eps.V+c, *__restrict const e0 = eddyv0.V+c, *__restrict const ev = a->eddyv.V+c;
        int m = 0, use = 0;

        for(int q=0; q<nk; ++q)
        if(fl[q]>0)
        {
        ++m;
        use += (skip==nullptr || skip[q]==0) ? 1 : 0;
        }

        if(use==0)
        {
        n += m;
        continue;
        }

        pk_row(p,a,ii,jj,nk,S,R);

        // the source into R
        if(kin_)
        #pragma omp simd
        for(int q=0; q<nk; ++q)
        R[q] = ev[q]*S[q];

        else
        #pragma omp simd
        for(int q=0; q<nk; ++q)
        {
        const double pk0 = e0[q]*S[q];
        R[q] = alpha*pk0/e0[q];
        }

        double *__restrict const Mp = &a->M.p[n], *__restrict const rh = &a->rhsvec.V[n];

        if(m==nk && use==nk && kin_)
        #pragma omp simd
        for(int q=0; q<nk; ++q)
        {
        const double d = Mp[q] + cd*MAX(E[q],0.0), r = rh[q] + R[q];
        Mp[q] = wl[q]==0 ? d : Mp[q];
        rh[q] = wl[q]==0 ? r : rh[q];
        }

        else
        {
            int r = 0;
            for(int q=0; q<nk; ++q)
            if(fl[q]>0)
            {
                if((skip==nullptr || skip[q]==0) && !(kin_ && wl[q]!=0))
                {
                    Mp[r] += cd*MAX(E[q],0.0);

                    if(kin_ || e0[q]>0.0)
                    rh[r] += R[q];
                    else
                    {
                    i = ii;
                    j = jj;
                    k = q;
                    rh[r] += alpha*Sij2(p,a);
                    }
                }
                ++r;
            }
        }

        n += m;
    }

    count = n;
}
