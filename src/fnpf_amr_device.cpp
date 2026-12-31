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


#include"fnpf_amr.h"
#include"fnpf_amr_fill.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"reefmg_core.h"
#include"reefmg_composite.h"
#include"reefamr_krylov.h"
#include"fnpf_prof.h"
#include<cmath>
#include<iostream>

//  Mesh refinement (G 1): the composite Laplace solve on a device (N 16 2 or 5: Metal, 3 or 4: the reference device).
//
//  The solve is a defect correction: the residual of all leaf rows is formed here in double with the exact rows
//  (lap_apply: the sigma cross-derivatives of A 328 1 and the couplings of the Robin rows of A 310 5 included), the device
//  solves for the correction in single precision (reefmg_composite), until |r| <= N 44 |b|.  So the solution is the same
//  as that of the CPU within N 44.  The ranks write their rows and residuals into the memory of the device and read the
//  correction there.  On the CPU as before: 2D grids, refined sigma layers (G 6 1), periodic sides, the solves of the
//  levels one by one with subcycling (G 7 1) and the window solves of X 36.

namespace
{
enum { NVV=REEFAMR_NVV, NS=REEFAMR_NS };

// the reduction of a solve on the device: about what the residual in single precision can follow, so that most solves take
// two of them (basin of 4 m and 8 m cells, buoy: 4 and 3 FAC sweeps per solve, 8 and 4 with 1e-5)
const double DTOL = 2.0e-4;
}

int fnpf_amr::comp_kind() const
{
    const int n = p0->N16;

    if(sy==0 || vref==2 || p0->periodic1>0 || p0->periodic2>0 || p0->N10!=1)
    return 0;

    return (n==2 || n==5) ? 2 : ((n==3 || n==4) ? 4 : 0);
}

bool fnpf_amr::comp_now() const
{
    return compon && wlo==0 && wtop()==maxlev && skip==nullptr && !lap_nol0 && !lap_edge && patches_total>0;
}

// the hierarchies of the refined levels for a new layout (collective)
void fnpf_amr::comp_setup()
{
    compon = false;
    comprows = false;
    lmr.clear();

    if(comp_kind()==0 || patches_total==0)
    return;

    vector<rmc_patch> R;
    comp_id.assign(P.size(),-1);

    for(const reefamr_gpatch &G : GP)
    {
        if(G.rank==p0->mpirank)
        comp_id[G.lid] = (int)R.size();
        R.push_back(rmc_patch{G.lev,G.I0,G.I1,G.J0,G.J1});
    }

    if(comp==nullptr)
    comp = new reefmg_composite;

    string err;
    compon = comp->setup(mg0,p0->knoz,R,err);

    if(p0->mpirank==0 && comp_layout<0)
    {
        if(compon)
        cout<<"FNPF AMR: the Laplace solves of all grids on the device (N 16 "<<p0->N16<<"): "<<comp->info()
            <<"; the residual in double on the CPU ranks"<<endl;
        else
        cout<<"FNPF AMR: the Laplace solves stay on the CPU ("<<err<<")"<<endl;
    }
    comp_layout = layout_id;
}

// the rows of the patches, the unknowns (activity) and the leaf unknowns of all grids; level 0: lap_prepare
void fnpf_amr::comp_rows(ghostcell *pgc)
{
    const int K = p0->knoz;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = glex(g);
        const int l = (g<0) ? 0 : P[g]->lev;
        const int n = (g<0) ? -1 : comp_id[g];
        const int nx = (g<0) ? p0->knox : P[g]->nx, ny = (g<0) ? p0->knoy : P[g]->ny;
        const int i0 = (g<0) ? 0 : EXT, j0 = (g<0) ? 0 : EY;
        const int sk = comp->stride(l);
        unsigned char *lf = comp->leaf(l);
        float *C[7];
        for(int m=0; m<7; ++m)
        C[m] = comp->array(l,RMG_P+m);
        unsigned char *act = comp->activity(l);

        const matrix_diag &M = gfd(g)->M;
        const vector<int> &row = (g<0) ? rowmap0 : FP(g)->row;
        const bool hasbody = (body!=nullptr);

        for(int ii=0; ii<nx; ++ii)
        for(int jj=0; jj<ny; ++jj)
        {
            const int o = comp->place(n,ii,jj);
            const int qq = fidx(q,i0+ii,j0+jj,0);

            for(int kk=0; kk<K; ++kk)
            lf[o+kk*sk] = 0;

            if(g>=0)
            for(int kk=0; kk<K; ++kk)
            {
                const int d = o+kk*sk;
                const int r = row[qq+kk];
                // (fixed rows of a resolved body: lap_prepare)
                const bool on = r>=0 && !(hasbody && M.p[r]==1.0 && M.n[r]==0.0 && M.s[r]==0.0 && M.w[r]==0.0 && M.e[r]==0.0
                                          && M.t[r]==0.0 && M.b[r]==0.0);
                act[d] = on ? 1 : 0;
                C[0][d] = on ? float(M.p[r]) : 1.0f;
                C[1][d] = on ? float(M.n[r]) : 0.0f;
                C[2][d] = on ? float(M.s[r]) : 0.0f;
                C[3][d] = on ? float(M.w[r]) : 0.0f;
                C[4][d] = on ? float(M.e[r]) : 0.0f;
                C[5][d] = on ? float(M.t[r]) : 0.0f;
                C[6][d] = on ? float(M.b[r]) : 0.0f;
            }
        }

        // A 310 5: the in-column couplings added to that of k-1, as in lap_prepare
        if(g>=0)
        for(const matrix_diag::colcoupling &X : M.xcol)
        {
            const int ii = X.i-i0, jj = X.j-j0;
            if(ii<0 || ii>=nx || jj<0 || jj>=ny)
            continue;
            const int d = comp->place(n,ii,jj) + X.k*sk;
            if(act[d])
            C[6][d] += float(X.v);
        }

        // the leaf unknowns
        comp_map.resize(P.size()+1);
        vector<int> &mp = comp_map[g+1];
        const vector<int> &lq = lg[g+1].lq;
        mp.resize(lq.size());
        for(size_t m=0; m<lq.size(); ++m)
        {
            const int c = lq[m] - fidx(q,q->imin,q->jmin,0);
            const int ii = c/(q->jmax*q->kmaxF) + q->imin - i0;
            const int jj = (c/q->kmaxF)%q->jmax + q->jmin - j0;
            const int kk = c%q->kmaxF;
            mp[m] = comp->place(n,ii,jj) + kk*sk;
            lf[mp[m]] = 1;
        }
    }

    comp->coarsen();
}

// b in NS, A x in NVV, x in ltgt; the iterations of the device, |b|, |r|, |r0|^2.  false: not to the tolerance
bool fnpf_amr::comp_solve(double tol, int maxit, int &it, double &bn, double &rn, double &r0)
{
    const int ng = (int)P.size();
    it = 0;

    auto norm = [&](bool rhs)
    {
        double s[2] = {0.0,0.0};
        for(int g=-1; g<ng; ++g)
        {
            const double *b = lvec(g,NS), *ax = lvec(g,NVV);
            double sr=0.0, sb=0.0;
            if(rhs)
            for(int qq : lg[g+1].lq)
            sb += b[qq]*b[qq];
            for(int qq : lg[g+1].lq)
            sr += (b[qq]-ax[qq])*(b[qq]-ax[qq]);
            s[0] += sr;
            s[1] += sb;
        }
        pgc0->globalsum(s,2);
        if(rhs)
        bn = sqrt(s[1]);
        return sqrt(s[0]);
    };

    rn = norm(true);
    r0 = rn*rn;

    if(!(bn>0.0))
    return true;

    int slow = 0;

    while(rn>tol*bn)
    {
        if(it>=maxit || slow>1 || !std::isfinite(rn))
        return false;

        double ts = MPI_Wtime();
        const double sc = 1.0/rn;
        for(int g=-1; g<ng; ++g)
        {
            const double *b = lvec(g,NS), *ax = lvec(g,NVV);
            const vector<int> &lq = lg[g+1].lq, &mp = comp_map[g+1];
            float *f = comp->array(g<0 ? 0 : P[g]->lev,RMG_F);
            for(size_t m=0; m<lq.size(); ++m)
            f[mp[m]] = float(sc*(b[lq[m]]-ax[lq[m]]));
        }

        double rel;
        it += MAX(comp->solve(MAX(0.3*tol*bn/rn,DTOL),maxit-it,rel),1);

        for(int g=-1; g<ng; ++g)
        {
            double *x = ltgt[g+1];
            const vector<int> &lq = lg[g+1].lq, &mp = comp_map[g+1];
            const float *u = comp->array(g<0 ? 0 : P[g]->lev,RMG_U);
            for(size_t m=0; m<lq.size(); ++m)
            x[lq[m]] += rn*u[mp[m]];
        }
        tm[2] += MPI_Wtime()-ts;

        ts = MPI_Wtime();
        lap_apply(-1,NVV);
        tm[3] += MPI_Wtime()-ts;

        const double r1 = norm(false);
        if(!(r1<0.5*rn))
        ++slow;
        rn = r1;
    }

    fnpf_prof::amr_device[0] = double(comp->solves());
    fnpf_prof::amr_device[1] = double(comp->sweeps());
    fnpf_prof::amr_device[2] = comp->device_time();
    return true;
}
