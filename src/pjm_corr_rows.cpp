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

#include"pjm_corr.h"
#include"lexer.h"
#include"fdm.h"
#include"field.h"
#include"face_density.h"
#include"solid_closed.h"
#include"pic_gfm.h"
#include"cfd_rowloop.h"
#include"porosity_row.h"
#include<algorithm>

// The loops of pjm_corr by columns of cells, with the face densities of the arrays (face_density.h): the values of the loops
// over the cells to the last bit.  Not with the single phase, the shares of X 49 and the closed or cut faces of D 32, D 1 2

static const double* faces_of(const face_density &f, int c)
{
    return c==0 ? f.rx.data() : (c==1 ? f.ry.data() : f.rz.data());
}

// F -= por (p(+1)-p)/(dx rho): upgrad, vpgrad, wpgrad
bool pjm_corr::gradient_rows(lexer *p, fdm *a, int c, field &F)
{
    if(gfm_single(p) || !facedens.ensure(p,a,pd) || (c==1 && !facedens.ymade))
    return false;

    const cfd_rows R(p,c);
    const long st = c==0 ? R.si : (c==1 ? R.sj : 1);
    const double *const ro = faces_of(facedens,c);

    R.columns([&](int ii, int jj, long q)
    {
        const double *__restrict const x = a->press.V+q, *__restrict const r = ro+q, *__restrict const por = a->porosity.V+q;
        const double *__restrict const Z = p->DZP+marge;
        const double h = c==0 ? p->DXP[ii+marge] : p->DYP[jj+marge];
        const int *__restrict const fl = R.flag+q;
        double *__restrict const f = F.V+q;
        const bool z = (c==2);

        #pragma omp simd
        for(int k=0; k<R.nk; ++k)
        {
        const double d = z ? Z[k] : h;
        const double v = f[k] - (0.5*(por[k+st]+por[k]))*(x[k+st]-x[k])/(d*r[k]);
        f[k] = fl[k]>0 ? v : f[k];
        }
    });

    return true;
}

// u -= alpha dt (pcorr(+1)-pcorr)/(dx rho): ucorr, vcorr, wcorr
bool pjm_corr::correct_rows(lexer *p, fdm *a, int c, field &vel, double alpha)
{
    if(gfm_single(p) || p->X49>0 || solid_walls(p) || !facedens.ok(a) || (c==1 && !facedens.ymade))
    return false;

    const cfd_rows R(p,c);
    const long st = c==0 ? R.si : (c==1 ? R.sj : 1);
    const double *const ro = faces_of(facedens,c);
    const porosity_row cpor(p);
    const double adt = alpha*p->dt;

    R.columns([&](int ii, int jj, long q)
    {
        const double *__restrict const x = pcorr.V+q, *__restrict const r = ro+q, *__restrict const por = a->porosity.V+q;
        const double *__restrict const Z = p->DZP+marge;
        const double h = c==0 ? p->DXP[ii+marge] : p->DYP[jj+marge];
        const int *__restrict const fl = R.flag+q;
        double *__restrict const f = vel.V+q;
        const bool z = (c==2);

        #pragma omp simd
        for(int k=0; k<R.nk; ++k)
        {
        const double d = z ? Z[k] : h;
        const double pv = 0.5*(por[k+st]+por[k]);
        const double v = f[k] - adt*cpor(pv)*pv*((x[k+st]-x[k])/(d*r[k]));
        f[k] = fl[k]>0 ? v : f[k];
        }
    });

    return true;
}

// the divergence of the velocities into rhsvec (the loop without the closed faces)
void pjm_corr::divergence_rows(lexer *p, fdm *a, field &u, field &v, field &w, double alpha)
{
    const cfd_rows R(p,3);
    const double adt = alpha*p->dt, yd = p->y_dir;
    int n = 0;

    drow.resize(R.nk);

    R.columns([&](int ii, int jj, long q)
    {
        const double *__restrict const U = u.V+q, *__restrict const V = v.V+q, *__restrict const W = w.V+q;
        const double *__restrict const Z = p->DZN+marge;
        const double dx = adt*p->DXN[ii+marge], dy = adt*p->DYN[jj+marge];
        const int *__restrict const fl = R.flag+q;
        int m = 0;

        #pragma omp simd reduction(+:m)
        for(int k=0; k<R.nk; ++k)
        m += fl[k]>0 ? 1 : 0;

        double *__restrict const d = m==R.nk ? &a->rhsvec.V[n] : drow.data();

        #pragma omp simd
        for(int k=0; k<R.nk; ++k)
        d[k] = -(U[k] - U[k-R.si])/dx - (V[k] - V[k-R.sj])/dy*yd - (W[k] - W[k-1])/(adt*Z[k]);

        if(m<R.nk)
        {
            int r = n;
            for(int k=0; k<R.nk; ++k)
            if(fl[k]>0)
            a->rhsvec.V[r++] = d[k];
        }

        n += m;
    });
}
