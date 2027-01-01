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
#include<cstdlib>
#include<iostream>

//  Mesh refinement (G 1): the composite Laplace solve on a device (N 16 2 or 5: Metal, 1, the default: Metal from 0.7 M cells on, 3 or 4: the
//  reference device).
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

int fnpf_amr::comp_kind()
{
    int n = p0->N16;

    if(sy==0 || vref==2 || p0->periodic1>0 || p0->periodic2>0 || p0->N10!=1)
    return 0;

    // N 16 1, the default: a Mac with Metal and enough cells on all levels; not with subcycling and the window solves,
    // which would share the GPU with the multigrid of level 0 one V-cycle at a time
    if(n==1)
    {
        if(comp_auto<0)
        {
            long cells = long(p0->gknox)*long(p0->gknoy)*long(p0->knoz);
            for(const reefamr_gpatch &G : GP)
            cells += long(G.I1-G.I0+1)*long(G.J1-G.J0+1)*long(p0->knoz);

            comp_auto = (sub>0 || p0->X36>0) ? 0 : reefmg_core::device_key(1,cells,reefmg_core::device_auto_cells_amr);
        }
        n = (comp_auto>0) ? 2 : 0;
    }

    return (n==2 || n==5) ? 2 : ((n==3 || n==4) ? 4 : 0);
}

bool fnpf_amr::comp_now() const
{
    return compon && wlo==0 && wtop()==maxlev && skip==nullptr && !lap_nol0 && !lap_edge;
}

// the hierarchies of the refined levels for a new layout (collective)
void fnpf_amr::comp_setup()
{
    compon = false;
    comprows = false;
    compnew = true;
    lmr.clear();

    if(comp_kind()==0)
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

// the rows, the unknowns (activity) and the leaf unknowns of all grids
void fnpf_amr::comp_rows(ghostcell *pgc)
{
    const int K = p0->knoz;
    const bool hasbody = (body!=nullptr);
    bool changed = compnew;

    comp_map.resize(P.size()+1);
    comp_lq.resize(P.size()+1);

    vector<int> o;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = glex(g);
        const int l = (g<0) ? 0 : P[g]->lev;
        const int n = (g<0) ? -1 : comp_id[g];
        const int nx = (g<0) ? p0->knox : P[g]->nx, ny = (g<0) ? p0->knoy : P[g]->ny;
        const int i0 = (g<0) ? 0 : EXT, j0 = (g<0) ? 0 : EY;
        const int sk = comp->stride(l);
        const int sJ = q->kmaxF;
        unsigned char *lf = comp->leaf(l);
        unsigned char *act = comp->activity(l);
        float *C[7];
        for(int m=0; m<7; ++m)
        C[m] = comp->array(l,RMG_P+m);

        const matrix_diag &M = gfd(g)->M;
        const double *D[7] = {M.p.data(),M.n.data(),M.s.data(),M.w.data(),M.e.data(),M.t.data(),M.b.data()};
        const vector<int> &row = (g<0) ? rowmap0 : FP(g)->row;

        // (fixed rows of a resolved body: lap_prepare)
        auto fixed = [&](int r)
        {
            return M.p[r]==1.0 && M.n[r]==0.0 && M.s[r]==0.0 && M.w[r]==0.0 && M.e[r]==0.0 && M.t[r]==0.0 && M.b[r]==0.0;
        };

        o.resize(ny);

        for(int ii=0; ii<nx; ++ii)
        {
            for(int jj=0; jj<ny; ++jj)
            o[jj] = comp->place(n,ii,jj);

            const int *rw = row.data() + fidx(q,i0+ii,j0,0);

            for(int kk=0; kk<K; ++kk)
            for(int jj=0; jj<ny; ++jj)
            {
                const int d = o[jj] + kk*sk;
                const int r = rw[jj*sJ+kk];
                const bool on = r>=0 && !(hasbody && fixed(r));

                if(act[d]!=(on ? 1 : 0))
                {
                    act[d] = on ? 1 : 0;
                    changed = true;
                }

                if(on)
                for(int m=0; m<7; ++m)
                C[m][d] = float(D[m][r]);
                else
                {
                    C[0][d] = 1.0f;
                    for(int m=1; m<7; ++m)
                    C[m][d] = 0.0f;
                }
            }
        }

        // A 310 5: the in-column couplings added to that of k-1, as in lap_prepare
        for(const matrix_diag::colcoupling &X : M.xcol)
        {
            const int ii = X.i-i0, jj = X.j-j0;
            if(ii<0 || ii>=nx || jj<0 || jj>=ny)
            continue;
            const int d = comp->place(n,ii,jj) + X.k*sk;
            if(act[d])
            C[6][d] += float(X.v);
        }

        // the leaf unknowns and their places
        const vector<int> &lq = lg[g+1].lq;
        if(compnew || comp_lq[g+1]!=lq)
        {
            changed = true;
            comp_lq[g+1] = lq;
            vector<int> &mp = comp_map[g+1];
            mp.resize(lq.size());

            for(int ii=0; ii<nx; ++ii)
            for(int jj=0; jj<ny; ++jj)
            {
                const int d = comp->place(n,ii,jj);
                for(int kk=0; kk<K; ++kk)
                lf[d+kk*sk] = 0;
            }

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
    }

    comp->coarsen(changed);
    compnew = false;
}

// b in NS, A x in NVV, x in ltgt; the iterations of the device, |b|, |r|, |r0|^2.  false: not to the tolerance
bool fnpf_amr::comp_solve(double tol, int maxit, int &it, double &bn, double &rn, double &r0)
{
    const int ng = (int)P.size();
    const int kind = (lap_kind==1) ? 1 : 0;
    it = 0;

    // the residual into the memory of the device, times sc, and its norm (first: that of b too)
    const double sc = comp_scale[kind];
    auto residual = [&](bool first)
    {
        double s[2] = {0.0,0.0};
        for(int g=-1; g<ng; ++g)
        {
            const double *b = lvec(g,NS), *ax = lvec(g,NVV);
            const vector<int> &lq = lg[g+1].lq, &mp = comp_map[g+1];
            float *f = comp->array(g<0 ? 0 : P[g]->lev,RMG_F);
            double sr=0.0, sb=0.0;
            for(size_t m=0; m<lq.size(); ++m)
            {
                const double bq = b[lq[m]], rq = bq-ax[lq[m]];
                f[mp[m]] = float(sc*rq);
                sr += rq*rq;
                sb += bq*bq;
            }
            s[0] += sr;
            s[1] += sb;
        }
        pgc0->globalsum(s,2);
        if(first)
        bn = sqrt(s[1]);
        return sqrt(s[0]);
    };

    rn = residual(true);
    r0 = rn*rn;

    if(!(bn>0.0))
    return true;

    if(std::isfinite(bn))
    comp_scale[kind] = 1.0/bn;

    // (the scale of the last solve far off: the residual again with that of this one)
    if(!(sc*bn>1.0e-4 && sc*bn<1.0e4))
    {
        if(!std::isfinite(bn) || comp_again)
        return false;
        comp_again = true;
        const bool ok = comp_solve(tol,maxit,it,bn,rn,r0);
        comp_again = false;
        return ok;
    }

    int slow = 0;

    while(rn>tol*bn)
    {
        if(it>=maxit || slow>1 || !std::isfinite(rn))
        return false;

        double ts = MPI_Wtime();
        double rel;
        const int n = comp->solve(MAX(0.3*tol*bn/rn,DTOL),maxit-it,rel,(rn>1.0e-2*DTOL*bn) ? 0 : 1);
        it += MAX(n,1);

        // (the vectors of the device are single precision: a solve that broke down leaves x as it is)
        if(!std::isfinite(rel))
        {
            compnew = true;
            return false;
        }

        const double si = 1.0/sc;
        for(int g=-1; g<ng; ++g)
        {
            double *x = ltgt[g+1];
            const vector<int> &lq = lg[g+1].lq, &mp = comp_map[g+1];
            const float *u = comp->array(g<0 ? 0 : P[g]->lev,RMG_U);
            for(size_t m=0; m<lq.size(); ++m)
            x[lq[m]] += si*u[mp[m]];
        }
        tm[2] += MPI_Wtime()-ts;

        ts = MPI_Wtime();
        lap_apply(-1,NVV);
        tm[3] += MPI_Wtime()-ts;

        const double r1 = residual(false);
        if(!(r1<0.5*rn))
        ++slow;
        rn = r1;
    }

    fnpf_prof::amr_device[0] = double(comp->solves());
    fnpf_prof::amr_device[1] = double(comp->sweeps());
    fnpf_prof::amr_device[2] = comp->device_time();
    fnpf_prof::amr_device[3] = comp->busy_time();

    static const bool prof = (getenv("REEFMG_DEVICE_PROFILE")!=nullptr && getenv("REEFMG_DEVICE_PROFILE")[0]=='1');
    if(prof)
    fnpf_prof::amr_text = comp->profile();
    return true;
}
