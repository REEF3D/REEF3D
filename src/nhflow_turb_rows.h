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

#ifndef NHFLOW_TURB_ROWS_H_
#define NHFLOW_TURB_ROWS_H_

#include"lexer.h"
#include"fdm_nhf.h"
#include"increment.h"

// The rows of the k, epsilon and omega systems by columns (nhflow_kepsilon_*, nhflow_komega_*, nhflow_idiff::diff_scalar,
// nhflow_scalar_ifou). The rows run over the cells of LOOP (flag4 > 0), so those of a column are consecutive.

// a cell with a wall function (nhflow_turb_wall; nhflow_strain::wallf_update): its row n, the distance, roughness and
// tangential velocity of the wall; dk: the distance, at least ks/30, up = u+ at dk. Once per step for the k and the
// epsilon / omega equation
struct nhflow_wallcell
{
    int n,i,j,k;
    double dist,ks,ut,dk,up;
};

// the number of cells of the column with flag4 > 0 (q the index of its cell k = 0)
inline int nhflow_col_cells(const lexer *p, int q)
{
    int n=0;
    const int *f = p->flag4 + q;
    for(int k=0; k<p->knoz; ++k)
    n += f[k]>0 ? 1 : 0;
    return n;
}

// the rows of the cells of the wet columns (cnt: the row, counted up in the loop body): the rows of a dry column are the
// identity (nhflow_turb_matrix_bc), whatever stood in them, so nothing is computed there. In a lake, a river or an estuary
// most columns of the grid are dry land
inline bool nhflow_row_wet(const lexer *p, int i, int j, int &cnt)
{
    const int c = (i-p->imin)*p->jmax + (j-p->jmin);

    if(p->wet[c]!=0)
    return true;

    cnt += nhflow_col_cells(p,c*p->kmax - p->kmin);
    return false;
}
#define NHFLOW_WETROWS(cnt) ILOOP JLOOP if(nhflow_row_wet(p,i,j,cnt)) KLOOP PCHECK

// the boundary rows of the scalar F: zero gradient at walls and solids (the coefficient to the diagonal), the inflow
// profile of a discharge inflow with B 60 (the ghost value), zero gradient at a dry neighbour column, F = 0 in solid
// cells and dry columns (identity)
inline void nhflow_turb_matrix_bc(lexer *p, fdm_nhf *d, double *F)
{
    const int K = p->knoz;
    const int si = p->jmax*p->kmax, sj = p->kmax;
    const bool yd = p->j_dir==1;
    const int *fl = p->flag4, *wet = p->wet;
    const auto *DF = p->DF;
    double *Mp=d->M.p.data(), *Mn=d->M.n.data(), *Ms=d->M.s.data(), *Mw=d->M.w.data(), *Me=d->M.e.data();
    double *Mt=d->M.t.data(), *Mb=d->M.b.data(), *rhs=d->rhsvec.V.data();
    int n=0;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        const int c = (i-p->imin)*p->jmax + (j-p->jmin);
        const int q0 = c*p->kmax - p->kmin;

        // a wet column inside the water: only the faces at the bed and the surface
        if(nhflow_col_cells(p,q0)==K)
        {
            bool in = wet[c]==1 && wet[c-p->jmax]!=0 && wet[c+p->jmax]!=0 && (!yd || (wet[c-1]!=0 && wet[c+1]!=0));

            if(in)
            {
                int ns=0;
                for(int k=0; k<K; ++k)
                {
                const int q=q0+k;
                ns |= (DF[q]>0 ? 0 : 1) | (fl[q-si]<0) | (fl[q+si]<0) | (DF[q-si]<0) | (DF[q+si]<0);
                }

                if(yd)
                for(int k=0; k<K; ++k)
                {
                const int q=q0+k;
                ns |= (fl[q-sj]<0) | (fl[q+sj]<0) | (DF[q-sj]<0) | (DF[q+sj]<0);
                }

                in = ns==0;
            }

            if(in)
            {
                if(fl[q0-1]<0 || DF[q0-1]<0)
                {
                Mp[n] += Mb[n];
                Mb[n] = 0.0;
                }

                if(fl[q0+K]<0 || DF[q0+K]<0)
                {
                Mp[n+K-1] += Mt[n+K-1];
                Mt[n+K-1] = 0.0;
                }

            n += K;
            continue;
            }
        }

        for(int k=0; k<K; ++k)
        {
            const int q=q0+k;

            if(fl[q]<=0)
            continue;

            if(DF[q]<0 || wet[c]==0)
            {
            F[q] = 0.0;
            Mp[n] = 1.0;
            Mn[n] = Ms[n] = Mw[n] = Me[n] = Mt[n] = Mb[n] = 0.0;
            rhs[n] = 0.0;
            ++n;
            continue;
            }

            if(DF[q]>0)
            {
                auto closed = [&](int o) { return fl[o]<0 || DF[o]<0; };
                auto dry = [&](int o, int co) { return wet[c]==1 && fl[o]>0 && DF[o]>0 && wet[co]==0; };

                if(closed(q-si))
                {
                // discharge inflow profile (Dirichlet; B 60 >= 1, nhflow_rans_io::inflow writes the i-1 ghosts)
                if(p->B60>=1 && p->IO[q-si]==1 && DF[q-si]>0)
                rhs[n] -= Ms[n]*F[q-si];

                else
                Mp[n] += Ms[n];

                Ms[n] = 0.0;
                }

                if(closed(q+si)) { Mp[n] += Mn[n]; Mn[n] = 0.0; }

                if(yd)
                {
                if(closed(q-sj)) { Mp[n] += Me[n]; Me[n] = 0.0; }
                if(closed(q+sj)) { Mp[n] += Mw[n]; Mw[n] = 0.0; }
                }

                if(closed(q-1)) { Mp[n] += Mb[n]; Mb[n] = 0.0; }
                if(closed(q+1)) { Mp[n] += Mt[n]; Mt[n] = 0.0; }

                // wet/dry front: a dry neighbour column is not a wall, zero gradient (implicit) instead of k = eps = 0
                if(dry(q-si,c-p->jmax)) { Mp[n] += Ms[n]; Ms[n] = 0.0; }
                if(dry(q+si,c+p->jmax)) { Mp[n] += Mn[n]; Mn[n] = 0.0; }

                if(yd)
                {
                if(dry(q-sj,c-1)) { Mp[n] += Me[n]; Me[n] = 0.0; }
                if(dry(q+sj,c+1)) { Mp[n] += Mw[n]; Mw[n] = 0.0; }
                }
            }

        ++n;
        }
    }
}

// M = 1 on the diagonal, 0 elsewhere, rhs = 0, L = 0 (clearrhs)
inline void nhflow_turb_clear(lexer *p, fdm_nhf *d)
{
    size_t n=0;
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
    const int q = ((i-p->imin)*p->jmax + (j-p->jmin))*p->kmax - p->kmin;
    n += nhflow_col_cells(p,q);

        for(int k=0; k<p->knoz; ++k)
        d->L[q+k] = 0.0;
    }

    std::fill_n(d->M.p.begin(),n,1.0);
    for(std::vector<double> *m : {&d->M.n,&d->M.s,&d->M.w,&d->M.e,&d->M.t,&d->M.b,&d->rhsvec.V})
    std::fill_n(m->begin(),n,0.0);
}

// M.p += 1/dt, rhs += L + FN/dt (timesource)
inline void nhflow_turb_time(lexer *p, fdm_nhf *d, const double *FN)
{
    const double dt = p->dt, rdt = 1.0/dt;
    double *__restrict Mp=d->M.p.data(), *__restrict rhs=d->rhsvec.V.data();
    int n=0;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        if(!nhflow_row_wet(p,i,j,n))
        continue;

    const int q = ((i-p->imin)*p->jmax + (j-p->jmin))*p->kmax - p->kmin;
    const double *__restrict L = d->L+q, *__restrict F = FN+q;
    const int *__restrict f = p->flag4+q;

        for(int k=0; k<p->knoz; ++k)
        if(f[k]>0)
        {
        Mp[n] += rdt;
        rhs[n] += L[k] + F[k]/dt;
        ++n;
        }
    }
}

#endif
