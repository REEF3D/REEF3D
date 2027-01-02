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

#include"diff_forced.h"
#include"lexer.h"
#include"fdm.h"
#include"matrix_diag.h"
#include"air_skip.h"
#include<cmath>

diff_tolerance::diff_tolerance(lexer *pp) : p(pp), tol(pp->N43)
{
    if(p->D22!=1 && p->T10==0 && p->B10==0 && fabs(tol-1.0e-5)<1.0e-12)
    p->N43 = 1.0e-10;
}

diff_tolerance::~diff_tolerance()
{
    p->N43 = tol;
}

bool diff_forced::active(lexer *p)
{
    return p->D22!=1 && p->G505==0 && (p->solidread>0 || p->topoforcing>0) && !(p->S10==1 && p->Q10>0);
}

void diff_forced::rows(lexer *p, fdm *a, matrix_diag &M, int c)
{
    if(!active(p))
    return;

    if(p->D1!=2)
    {
    columns(p,a,M,c);
    return;
    }

    int n=0;

    if(c==0)
    ULOOP
    {
    row(p,a,M,n,0);
    ++n;
    }

    if(c==1)
    VLOOP
    {
    row(p,a,M,n,1);
    ++n;
    }

    if(c==2)
    WLOOP
    {
    row(p,a,M,n,2);
    ++n;
    }
}

// The rows by columns: the level set at the velocity nodes of three slices at a time, each node once; row() only for the
// cells with a node in the solid among their own and the six around it, or a cell with its centre in it (DF).  The others keep
// their row
void diff_forced::columns(lexer *p, fdm *a, matrix_diag &M, int c)
{
    const int *const flag = c==0 ? p->flag1 : (c==1 ? p->flag2 : p->flag3);
    const int *const DF = c==0 ? p->DF1 : (c==1 ? p->DF2 : p->DF3);
    const long si = (long)p->jmax*p->kmax, sj = p->kmax, ss = c==0 ? si : (c==1 ? sj : 1);
    const long q0 = -p->imin*si - p->jmin*sj - p->kmin;
    const int nil = p->knox - (c==0 ? p->ulast : 0), njl = p->knoy - (c==1 ? p->vlast : 0), nk = p->knoz - (c==2 ? p->wlast : 0);
    const int dj = p->j_dir==1 ? 1 : 0;
    const bool sol = p->solidread>0, top = p->topoforcing>0;
    const size_t L = nk+2, PL = L*(njl+2*dj);

    win.resize(3*PL);
    near.resize(nk);

    auto slice = [&](int ii)
    {
        for(int jj=-dj; jj<njl+dj; ++jj)
        {
            const long q = q0 + ii*si + jj*sj - 1;
            const double *__restrict const s = a->solid.V+q, *__restrict const t = a->topo.V+q;
            double *__restrict const ph = &win[size_t((ii+3)%3)*PL + size_t(jj+dj)*L];

            #pragma omp simd
            for(size_t m=0; m<L; ++m)
            {
            const double phs = sol ? 0.5*(s[m]+s[m+ss]) : 1.0e20;
            const double pht = top ? 0.5*(t[m]+t[m+ss]) : 1.0e20;
            ph[m] = MIN(phs,pht);
            }
        }
    };

    slice(-1);
    slice(0);

    int n = 0;

    for(int ii=0; ii<nil; ++ii)
    {
        slice(ii+1);

        for(int jj=0; jj<njl; ++jj)
        {
            const long q = q0 + ii*si + jj*sj;
            const int *__restrict const fl = flag+q, *__restrict const df = DF+q;
            const size_t o = size_t(jj+dj)*L+1;
            const double *__restrict const x0 = &win[size_t(ii%3)*PL+o], *__restrict const xm = &win[size_t((ii+2)%3)*PL+o], *__restrict const xp = &win[size_t((ii+1)%3)*PL+o];
            const double *__restrict const ym = x0-dj*long(L), *__restrict const yp = x0+dj*long(L);
            int *__restrict const nr = near.data();
            int m = 0, any = 0;

            #pragma omp simd reduction(+:m,any)
            for(int kk=0; kk<nk; ++kk)
            {
            nr[kk] = (fl[kk]>0 && (df[kk]<0 || !(x0[kk]>=0.0 && x0[kk-1]>=0.0 && x0[kk+1]>=0.0 && xm[kk]>=0.0 && xp[kk]>=0.0 && ym[kk]>=0.0 && yp[kk]>=0.0))) ? 1 : 0;
            any += nr[kk];
            m += fl[kk]>0 ? 1 : 0;
            }

            if(any>0)
            {
                int r = n;
                i = ii;
                j = jj;

                for(int kk=0; kk<nk; ++kk)
                if(fl[kk]>0)
                {
                    if(nr[kk])
                    {
                    k = kk;
                    row(p,a,M,r,c);
                    }
                    ++r;
                }
            }

            n += m;
        }
    }
}

// the level set at the velocity node of cell (i+di,j+dj,k+dk), as the forcing takes it (ghostcell::Hsolidface)
double diff_forced::phi(lexer *p, fdm *a, int c, int di, int dj, int dk) const
{
    const int i0 = i+di, j0 = j+dj, k0 = k+dk;
    const int i1 = i0+(c==0), j1 = j0+(c==1), k1 = k0+(c==2);

    const double phs = p->solidread>0 ? 0.5*(a->solid(i0,j0,k0) + a->solid(i1,j1,k1)) : 1.0e20;
    const double pht = p->topoforcing>0 ? 0.5*(a->topo(i0,j0,k0) + a->topo(i1,j1,k1)) : 1.0e20;

    return MIN(phs,pht);
}

void diff_forced::nodes(lexer *p, fdm *a, int c, double *ph)
{
    const int dj = p->j_dir;

    for(i=-1; i<=p->knox; ++i)
    for(j=-dj; j<p->knoy+dj; ++j)
    for(k=-1; k<=p->knoz; ++k)
    ph[IJK] = phi(p,a,c,0,0,0);
}

// phi < 0, and with the direct forcing the faces of the cells with their centre in the solid (the flags DF,
// ghostcell::solid_forcing_flag_update), as D 22 1: the pressure of such a cell is not that of the fluid, with D 32 the
// projection does not correct the face, and still water beside a block on the bed started to move (9e-3 m/s after 1 s).
// D 1 2: a face is closed where it has no open part
bool diff_forced::closed(lexer *p, fdm *a, int c, int ii, int jj, int kk)
{
    if(p->D1==2)
    return (c==0 ? a->apx(ii,jj,kk) : (c==1 ? a->apy(ii,jj,kk) : a->apz(ii,jj,kk)))==0.0;

    i = ii;
    j = jj;
    k = kk;

    return (c==0 ? p->DF1[IJK] : (c==1 ? p->DF2[IJK] : p->DF3[IJK]))<0 || phi(p,a,c,0,0,0)<0.0;
}

void diff_forced::link(double &m, double &diag, double phi0, double phin) const
{
    if(phin>=0.0 || m==0.0)
    return;

    // m (u_nb - u_0) of the row becomes m (0 - u_0)/theta
    diag -= m*(1.0/MAX(phi0/(phi0-phin),0.1) - 1.0);
    m = 0.0;
}

void diff_forced::row(lexer *p, fdm *a, matrix_diag &M, int n, int c)
{
    if(AIRSKIP)
    return;

    if(closed(p,a,c,i,j,k))
    {
        M.p[n] = 1.0;
        M.s[n] = M.n[n] = M.e[n] = M.w[n] = M.b[n] = M.t[n] = 0.0;
        a->rhsvec.V[n] = 0.0;
        return;
    }

    // D 1 2: an open face with its centre in the solid lies at the wall
    const double phi0 = MAX(phi(p,a,c,0,0,0),0.0);

    link(M.s[n],M.p[n],phi0,phi(p,a,c,-1,0,0));
    link(M.n[n],M.p[n],phi0,phi(p,a,c,1,0,0));

    if(p->j_dir==1)
    {
    link(M.e[n],M.p[n],phi0,phi(p,a,c,0,-1,0));
    link(M.w[n],M.p[n],phi0,phi(p,a,c,0,1,0));
    }

    link(M.b[n],M.p[n],phi0,phi(p,a,c,0,0,-1));
    link(M.t[n],M.p[n],phi0,phi(p,a,c,0,0,1));
}
