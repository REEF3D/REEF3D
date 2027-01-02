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

#include"air_skip.h"
#include"idiff2.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"

idiff2::idiff2(lexer* p):gradient(p)
{
}

idiff2::~idiff2()
{
}


void idiff2::idiff_scalar(lexer* p, fdm* a, ghostcell *pgc, solver *psolv, field &b, field &eddyv, double sig, double alpha)
{
    // the diffusion of a column of cells at once; all faces with the eddy viscosity passed in (k-omega: the unlimited k/omega)
    const long si = (long)p->jmax*p->kmax, sj = p->kmax;
    const int nk = p->knoz;
    const double yd = p->y_dir;

    work.resize(size_t(8)*nk);
    double *__restrict const g0 = work.data();
    double *__restrict const R = g0+nk;     // the six faces s, n, e, w, b, t

    int n0 = 0;

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    {
        const long c = (ii-p->imin)*si + (jj-p->jmin)*sj - p->kmin;
        const int *__restrict const fl = p->flag4+c;
        const unsigned char *const skip = air_skip!=nullptr ? air_skip+c : nullptr;
        int m = 0, use = 0;

        for(int q=0; q<nk; ++q)
        if(fl[q]>0)
        {
        ++m;
        use += (skip==nullptr || skip[q]==0) ? 1 : 0;
        }

        if(use==0)
        {
        n0 += m;
        continue;
        }

        const double *__restrict const vi = a->visc.V+c, *__restrict const ed = eddyv.V+c;
        const double *const XN = p->DXN+ii+marge, *const XP = p->DXP+ii+marge, *const YN = p->DYN+jj+marge, *const YP = p->DYP+jj+marge;
        const double *__restrict const ZN = p->DZN+marge, *__restrict const ZP = p->DZP+marge;
        const double ds = XN[0]*XP[-1], dn = XN[0]*XP[0], de = YN[0]*YP[-1], dw = YN[0]*YP[0];

        #pragma omp simd
        for(int q=0; q<nk; ++q)
        {
            const double v0 = vi[q], e0 = ed[q]/sig;
            R[q]      = 0.5*(v0+e0 + vi[q-si]+ed[q-si]/sig)/ds;
            R[q+nk]   = 0.5*(vi[q+si]+ed[q+si]/sig + v0+e0)/dn;
            R[q+2*nk] = 0.5*(v0+e0 + vi[q-sj]+ed[q-sj]/sig)/de*yd;
            R[q+3*nk] = 0.5*(vi[q+sj]+ed[q+sj]/sig + v0+e0)/dw*yd;
            R[q+4*nk] = 0.5*(v0+e0 + vi[q-1]+ed[q-1]/sig)/(ZN[q]*ZP[q-1]);
            R[q+5*nk] = 0.5*(vi[q+1]+ed[q+1]/sig + v0+e0)/(ZN[q]*ZP[q]);
            g0[q] = R[q+nk] + R[q] + R[q+3*nk] + R[q+2*nk] + R[q+5*nk] + R[q+4*nk];
        }

        double *const M[6] = {&a->M.s[n0],&a->M.n[n0],&a->M.e[n0],&a->M.w[n0],&a->M.b[n0],&a->M.t[n0]};
        double *__restrict const P = &a->M.p[n0];

        if(m==nk && use==nk)
        {
            #pragma omp simd
            for(int q=0; q<nk; ++q)
            P[q] += g0[q];

            for(int b=0; b<6; ++b)
            {
                double *__restrict const x = M[b];
                const double *__restrict const r = R+b*nk;
                #pragma omp simd
                for(int q=0; q<nk; ++q)
                x[q] -= r[q];
            }
        }
        else
        {
            int r = 0;
            for(int q=0; q<nk; ++q)
            if(fl[q]>0)
            {
                if(skip==nullptr || skip[q]==0)
                {
                P[r] += g0[q];
                for(int b=0; b<6; ++b)
                M[b][r] -= R[b*nk+q];
                }
                ++r;
            }
        }

        n0 += m;
    }

    count = n0;
}

void idiff2::diff_scalar(lexer* p, fdm* a, ghostcell *pgc, solver *psolv, field &b, field &visc, field &eddyv, double sig, double alpha)
{
}

