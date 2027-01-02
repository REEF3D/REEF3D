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

#include"poisson_pcorr.h"
#include"lexer.h"
#include"fdm.h"
#include"face_density.h"
#include"cfd_rowloop.h"
#include"porosity_row.h"
#include<algorithm>

// The rows of the pressure correction by columns, the face densities from fd: the values of the loop over the cells in
// poisson_pcorr::start to the last bit
void poisson_pcorr::matrix_rows(lexer *p, fdm *a, const face_density &fd)
{
    const cfd_rows R(p,3);
    const long si = R.si, sj = R.sj;
    const int nk = R.nk;
    const bool y = (p->y_dir!=0.0);
    const double yd = p->y_dir;
    const porosity_row cpor(p);
    const double *const ry = y ? fd.ry.data() : fd.rx.data();

    mrow.resize(size_t(7)*nk);

    int n0 = 0;

    R.columns([&](int ii, int jj, long q)
    {
        const int *__restrict const fl = R.flag+q;
        int m = 0;

        #pragma omp simd reduction(+:m)
        for(int kk=0; kk<nk; ++kk)
        m += fl[kk]>0 ? 1 : 0;

        if(m==0)
        return;

        const bool full = (m==nk);
        std::vector<double> *const M[7] = {&a->M.p,&a->M.n,&a->M.s,&a->M.w,&a->M.e,&a->M.t,&a->M.b};
        double *d[7];
        for(int b=0; b<7; ++b)
        d[b] = full ? &(*M[b])[n0] : &mrow[size_t(b)*nk];

        double *__restrict const Mp = d[0], *__restrict const Mn = d[1], *__restrict const Ms = d[2], *__restrict const Mw = d[3];
        double *__restrict const Me = d[4], *__restrict const Mt = d[5], *__restrict const Mb = d[6];

        const double *__restrict const X = fd.rx.data()+q, *__restrict const Y = ry+q, *__restrict const Z = fd.rz.data()+q;
        const double *__restrict const por = a->porosity.V+q;
        const double *__restrict const DZN = p->DZN+marge, *__restrict const DZP = p->DZP+marge;
        const double xn = p->DXN[ii+marge], xp = p->DXP[ii+marge], xm = p->DXP[ii+marge-1];
        const double yn = p->DYN[jj+marge], yp = p->DYP[jj+marge], ym = p->DYP[jj+marge-1];

        #pragma omp simd
        for(int kk=0; kk<nk; ++kk)
        {
            const double p1 = 0.5*(por[kk+si]+por[kk]), p1m = 0.5*(por[kk]+por[kk-si]);
            const double p3 = 0.5*(por[kk+1]+por[kk]), p3m = 0.5*(por[kk]+por[kk-1]);
            const double p2 = 0.5*(por[kk+sj]+por[kk]), p2m = 0.5*(por[kk]+por[kk-sj]);

            const double cn = (cpor(p1)*p1)/(X[kk]*xp*xn);
            const double cs = (cpor(p1m)*p1m)/(X[kk-si]*xm*xn);
            const double ct = (cpor(p3)*p3)/(Z[kk]*DZP[kk]*DZN[kk]);
            const double cb = (cpor(p3m)*p3m)/(Z[kk-1]*DZP[kk-1]*DZN[kk]);
            const double cw = y ? (cpor(p2)*p2)/(Y[kk]*yp*yn)*yd : 0.0;
            const double ce = y ? (cpor(p2m)*p2m)/(Y[kk-sj]*ym*yn)*yd : 0.0;

            Mp[kk] = cn + cs + cw + ce + ct + cb;
            Mn[kk] = -cn;
            Ms[kk] = -cs;
            Mw[kk] = -cw;
            Me[kk] = -ce;
            Mt[kk] = -ct;
            Mb[kk] = -cb;
        }

        if(!full)
        for(int b=0; b<7; ++b)
        {
            double *const x = &(*M[b])[n0];
            int r = 0;
            for(int kk=0; kk<nk; ++kk)
            if(fl[kk]>0)
            x[r++] = d[b][kk];
        }

        n0 += m;
    });

    n = n0;
}

// The cells of the loop next to a cell outside (flag4 < 0) or with a face in the masks noflux, outlet, and their rows
void poisson_pcorr::edge_cells(lexer *p)
{
    const cfd_rows R(p,3);
    const long si = R.si, sj = R.sj;
    const int nk = R.nk;

    edge.clear();
    mark.resize(nk);

    int n0 = 0;

    R.columns([&](int ii, int jj, long q)
    {
        const int *__restrict const fl = R.flag+q, *__restrict const nf = noflux.data()+q, *__restrict const of = outlet.data()+q;
        int *__restrict const mk = mark.data();
        int m = 0, any = 0;

        #pragma omp simd reduction(+:m,any)
        for(int kk=0; kk<nk; ++kk)
        {
        mk[kk] = (fl[kk]>0 && (fl[kk-si]<0 || fl[kk+si]<0 || fl[kk-sj]<0 || fl[kk+sj]<0 || fl[kk-1]<0 || fl[kk+1]<0 || (nf[kk]|of[kk])!=0)) ? 1 : 0;
        any += mk[kk];
        m += fl[kk]>0 ? 1 : 0;
        }

        if(any>0)
        {
            int r = n0;
            for(int kk=0; kk<nk; ++kk)
            if(fl[kk]>0)
            {
            if(mk[kk]!=0)
            edge.push_back({ii,jj,kk,r});
            ++r;
            }
        }

        n0 += m;
    });
}
