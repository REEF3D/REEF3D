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
#include"idiff2_FS.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"diff_wallghost.h"
#include"diff_walllaw.h"
#include"diff_dynamic.h"
#include"porosity_row.h"
#include<algorithm>

// The implicit diffusion of the three velocity components by columns: the rows of the matrix and the right-hand side
// (idiff2_FS::assemble_u, _v, _w), the walls in them and the explicit evaluation (apply_u, _v, _w).  The direction of the
// component s and the two across it t1, t2 (in the order x, y, z) take the places of x, y, z: one code for the three.
// The same operations in the same order, the values are those of the cells one by one, to the last bit.

// false: the form of D 24 (dynamic) or the cut faces of D 1 2, which stay with the loops over the cells
bool idiff2_FS::assemble_rows(lexer *p, fdm *a, int c, field &in, field &u, field &v, field &w, double alpha)
{
    if(pdyn->mode!=0 || diff_walllaw::cut(p))
    return false;

    const int t1 = c==0 ? 1 : 0, t2 = c==2 ? 1 : 2;
    const long S[3] = {(long)p->jmax*p->kmax, p->kmax, 1};
    const long q0 = -p->imin*S[0] - p->jmin*S[1] - p->kmin;
    const long ss = S[c], s1 = S[t1], s2 = S[t2];
    const int nil = p->knox - (c==0 ? p->ulast : 0), njl = p->knoy - (c==1 ? p->vlast : 0), nk = p->knoz - (c==2 ? p->wlast : 0);
    const int *const flag = c==0 ? p->flag1 : (c==1 ? p->flag2 : p->flag3);
    const int *const DF = c==0 ? p->DF1 : (c==1 ? p->DF2 : p->DF3);
    const double *const DN[3] = {p->DXN, p->DYN, p->DZN}, *const DP[3] = {p->DXP, p->DYP, p->DZP};
    field *const vel[3] = {&u,&v,&w};
    const double *const T1 = vel[t1]->V, *const T2 = vel[t2]->V;
    const double adt = alpha*p->dt;
    const porosity_row cpor(p);

    if(nk<=0)
    return true;

    // the denominators of a column, the right-hand side and the rows of a column with cells that are none of the component
    drow.resize(size_t(16)*nk);
    double *const D = drow.data();
    double *const dsp = D, *const dsm = D+nk, *const d1p = D+2*nk, *const d1m = D+3*nk, *const d2p = D+4*nk, *const d2m = D+5*nk, *const e1 = D+6*nk, *const e2 = D+7*nk;
    double *const buf = D+8*nk;

    int n = 0;

    for(int ii=0; ii<nil; ++ii)
    for(int jj=0; jj<njl; ++jj)
    {
        const long q = q0 + ii*S[0] + jj*S[1];
        const int *__restrict const fl = flag+q;
        int m = 0;

        #pragma omp simd reduction(+:m)
        for(int kk=0; kk<nk; ++kk)
        m += fl[kk]>0 ? 1 : 0;

        if(m==0)
        continue;

        {
            const int x0[3] = {ii+marge, jj+marge, marge};
            const int kz[3] = {0,0,1};
            auto at = [&](const double *const *A, int d, int o, int kk) { return A[d][x0[d]+o+kz[d]*kk]; };

            for(int kk=0; kk<nk; ++kk)
            {
            dsp[kk] = at(DN,c,1,kk)*at(DP,c,0,kk);
            dsm[kk] = at(DN,c,0,kk)*at(DP,c,0,kk);
            d1p[kk] = at(DP,t1,0,kk)*at(DN,t1,0,kk);
            d1m[kk] = at(DP,t1,-1,kk)*at(DN,t1,0,kk);
            d2p[kk] = at(DP,t2,0,kk)*at(DN,t2,0,kk);
            d2m[kk] = at(DP,t2,-1,kk)*at(DN,t2,0,kk);
            e1[kk] = at(DP,c,0,kk)*at(DN,t1,0,kk);
            e2[kk] = at(DP,c,0,kk)*at(DN,t2,0,kk);
            }
        }

        const bool full = (m==nk);

        double *__restrict const Mp = full ? &a->M.p[n] : buf;
        double *__restrict const Msp = full ? (c==0 ? &a->M.n[n] : (c==1 ? &a->M.w[n] : &a->M.t[n])) : buf+nk;
        double *__restrict const Msm = full ? (c==0 ? &a->M.s[n] : (c==1 ? &a->M.e[n] : &a->M.b[n])) : buf+2*nk;
        double *__restrict const M1p = full ? (t1==0 ? &a->M.n[n] : &a->M.w[n]) : buf+3*nk;
        double *__restrict const M1m = full ? (t1==0 ? &a->M.s[n] : &a->M.e[n]) : buf+4*nk;
        double *__restrict const M2p = full ? (t2==1 ? &a->M.w[n] : &a->M.t[n]) : buf+5*nk;
        double *__restrict const M2m = full ? (t2==1 ? &a->M.e[n] : &a->M.b[n]) : buf+6*nk;
        double *__restrict const R = full ? &a->rhsvec.V[n] : buf+7*nk;

        const double *__restrict const vi = a->visc.V+q, *__restrict const ed = a->eddyv.V+q;
        const double *__restrict const por = a->porosity.V+q;
        const double *__restrict const x = in.V+q, *__restrict const a1 = T1+q, *__restrict const a2 = T2+q;

        if(!full)
        for(int kk=0; kk<nk; ++kk)
        R[kk] = 0.0;

        #pragma omp simd
        for(int kk=0; kk<nk; ++kk)
        {
            const double v0 = vi[kk], g0 = ed[kk], vs = vi[kk+ss], gs = ed[kk+ss];

            const double m1p = 0.25*(v0+g0 + vs+gs + vi[kk+s1]+ed[kk+s1] + vi[kk+ss+s1]+ed[kk+ss+s1]);
            const double m1m = 0.25*(vi[kk-s1]+ed[kk-s1] + vi[kk+ss-s1]+ed[kk+ss-s1] + v0+g0 + vs+gs);
            const double m2p = 0.25*(v0+g0 + vs+gs + vi[kk+s2]+ed[kk+s2] + vi[kk+ss+s2]+ed[kk+ss+s2]);
            const double m2m = 0.25*(vi[kk-s2]+ed[kk-s2] + vi[kk+ss-s2]+ed[kk+ss-s2] + v0+g0 + vs+gs);

            const double csp = 2.0*(vs+gs)/dsp[kk];
            const double csm = 2.0*(v0+g0)/dsm[kk];
            const double c1p = m1p/d1p[kk];
            const double c1m = m1m/d1m[kk];
            const double c2p = m2p/d2p[kk];
            const double c2m = m2m/d2m[kk];
            const double cp = cpor(0.5*(por[kk+ss]+por[kk]));

            Mp[kk] = (csp + csm + c1p + c1m + c2p + c2m) + cp/adt;

            R[kk] += ((((a1[kk+ss]-a1[kk])*m1p - (a1[kk+ss-s1]-a1[kk-s1])*m1m)/e1[kk]
                     + ((a2[kk+ss]-a2[kk])*m2p - (a2[kk+ss-s2]-a2[kk-s2])*m2m)/e2[kk]))

                     + (cp*x[kk])/adt;

            Msm[kk] = -csm;
            Msp[kk] = -csp;
            M1m[kk] = -c1m;
            M1p[kk] = -c1p;
            M2m[kk] = -c2m;
            M2p[kk] = -c2p;
        }

        if(!full)
        {
            double *const A[8] = {&a->M.p[n], c==0 ? &a->M.n[n] : (c==1 ? &a->M.w[n] : &a->M.t[n]), c==0 ? &a->M.s[n] : (c==1 ? &a->M.e[n] : &a->M.b[n]),
                                  t1==0 ? &a->M.n[n] : &a->M.w[n], t1==0 ? &a->M.s[n] : &a->M.e[n], t2==1 ? &a->M.w[n] : &a->M.t[n], t2==1 ? &a->M.e[n] : &a->M.b[n],
                                  &a->rhsvec.V[n]};

            int r = 0;
            for(int kk=0; kk<nk; ++kk)
            if(fl[kk]>0)
            {
            for(int b=0; b<7; ++b)
            A[b][r] = buf[b*nk+kk];
            A[7][r] += buf[7*nk+kk];
            ++r;
            }
        }

        // the air of the single phase: the face keeps the velocity it has (air_skip.h); D 22 1: the faces in the solid
        if(air_skip!=nullptr || p->D22==1)
        {
            int r = n;
            for(int kk=0; kk<nk; ++kk)
            if(fl[kk]>0)
            {
                if(air_skip!=nullptr && air_skip[q+kk]!=0)
                air_skip_row(a->M,&a->rhsvec.V[0],r,x[kk]);

                else if(p->D22==1 && DF[q+kk]<0)
                air_skip_row(a->M,&a->rhsvec.V[0],r,0.0);

                ++r;
            }
        }

        n += m;
    }

    return true;
}

// D 22 2: the walls in the rows of component c, whose velocity of the last stage is f.  In a column whose cells and those
// of the four columns around it are all cells of the component only the first and the last one can lie at a wall
void idiff2_FS::wall_rows(lexer *p, fdm *a, int c, field &f)
{
    const int *const flag = c==0 ? p->flag1 : (c==1 ? p->flag2 : p->flag3);
    const long S[3] = {(long)p->jmax*p->kmax, p->kmax, 1};
    const long q0 = -p->imin*S[0] - p->jmin*S[1] - p->kmin;
    const int nil = p->knox - (c==0 ? p->ulast : 0), njl = p->knoy - (c==1 ? p->vlast : 0), nk = p->knoz - (c==2 ? p->wlast : 0);

    // in the order of the cells; cs: the side for diff_wallghost::coef
    const long off[6] = {-S[0],S[0],-S[1],S[1],-S[2],S[2]};
    const int cs[6] = {1,4,3,2,5,6};
    std::vector<double> *const M[6] = {&a->M.s,&a->M.n,&a->M.e,&a->M.w,&a->M.b,&a->M.t};

    int n = 0;

    for(int ii=0; ii<nil; ++ii)
    for(int jj=0; jj<njl; ++jj)
    {
        const long q = q0 + ii*S[0] + jj*S[1];
        const int *__restrict const fl = flag+q;
        const long si = S[0], sj = S[1];
        int m = 0, in = 0;

        #pragma omp simd reduction(+:m,in)
        for(int kk=0; kk<nk; ++kk)
        {
        m += fl[kk]>0 ? 1 : 0;
        in += (fl[kk]>0 && fl[kk-si]>=0 && fl[kk+si]>=0 && fl[kk-sj]>=0 && fl[kk+sj]>=0) ? 1 : 0;
        }

        const bool open[6] = {ii+p->origin_i>0 || p->periodic1==0, ii+p->origin_i<p->gknox-1 || p->periodic1==0,
                              jj+p->origin_j>0 || p->periodic2==0, jj+p->origin_j<p->gknoy-1 || p->periodic2==0, true, true};

        int r = n;
        for(int kk=0; kk<nk; ++kk)
        {
            if(in==nk && kk==1 && nk>2)
            {
            r += nk-2;
            kk = nk-1;
            }

            if(fl[kk]<=0)
            continue;

            for(int b=0; b<6; ++b)
            {
                if(!(fl[kk+off[b]]<0 && (b<4 ? open[b] : (b==4 ? (kk+p->origin_k>0 || p->periodic3==0) : (kk+p->origin_k<p->gknoz-1 || p->periodic3==0)))))
                continue;

                double c1,c2;
                double &mb = (*M[b])[r];

                if(pwall->coef(p,ii,jj,kk,cs[b],c1,c2) && (c2==0.0 || fl[kk-off[b]]>0))
                {
                a->M.p[r] += mb*c1;
                (*M[b^1])[r] += mb*c2;
                }
                else
                a->rhsvec.V[r] -= mb*f.V[q+kk+off[b]];

                mb = 0.0;
            }

            ++r;
        }

        n += m;
    }
}

// D = (rhsvec - M f)/CPOR of component c, rhsvec 0 again
void idiff2_FS::apply_rows(lexer *p, fdm *a, int c, field &D, field &f)
{
    const int *const flag = c==0 ? p->flag1 : (c==1 ? p->flag2 : p->flag3);
    const long si = (long)p->jmax*p->kmax, sj = p->kmax, ss = c==0 ? si : (c==1 ? sj : 1);
    const long q0 = -p->imin*si - p->jmin*sj - p->kmin;
    const int nil = p->knox - (c==0 ? p->ulast : 0), njl = p->knoy - (c==1 ? p->vlast : 0), nk = p->knoz - (c==2 ? p->wlast : 0);
    const porosity_row cpor(p);

    int n = 0;

    for(int ii=0; ii<nil; ++ii)
    for(int jj=0; jj<njl; ++jj)
    {
        const long q = q0 + ii*si + jj*sj;

        for(int k0=0; k0<nk; )
        {
            // the runs of cells of the component
            if(flag[q+k0]<=0)
            {
            ++k0;
            continue;
            }

            int k1 = k0+1;
            while(k1<nk && flag[q+k1]>0)
            ++k1;

            const int len = k1-k0;
            const double *__restrict const x = f.V+q+k0, *__restrict const por = a->porosity.V+q+k0;
            const double *__restrict const Mp = &a->M.p[n], *__restrict const Mn = &a->M.n[n], *__restrict const Ms = &a->M.s[n], *__restrict const Mw = &a->M.w[n],
                         *__restrict const Me = &a->M.e[n], *__restrict const Mt = &a->M.t[n], *__restrict const Mb = &a->M.b[n];
            double *__restrict const R = &a->rhsvec.V[n];
            double *__restrict const d = D.V+q+k0;

            #pragma omp simd
            for(int m=0; m<len; ++m)
            {
                d[m] = (R[m] - (Mp[m]*x[m]
                       + Ms[m]*x[m-si]
                       + Mn[m]*x[m+si]
                       + Me[m]*x[m-sj]
                       + Mw[m]*x[m+sj]
                       + Mb[m]*x[m-1]
                       + Mt[m]*x[m+1]))/cpor(0.5*(por[m+ss]+por[m]));
                R[m] = 0.0;
            }

            n += len;
            k0 = k1;
        }
    }
}
