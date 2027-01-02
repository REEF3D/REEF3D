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


#include"fnpf_amr.h"
#include"fnpf_amr_fill.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"reefmg_core.h"
#include"reefmg_composite.h"
#include"reefamr_krylov.h"
#include"fnpf_prof.h"
#include"fnpf_laplace_cds2.h"
#include<cmath>
#include<cstdlib>
#include<iostream>

//  Mesh refinement (G 1): the composite Laplace solve on a device (N 16 2 or 5: Metal, 1, the default: Metal from 0.7 M cells on, 3 or 4: the
//  reference device).
//
//  The solve is a defect correction: the residual of all leaf rows is formed here in double with the exact rows
//  (comp_residual: the sigma cross-derivatives of A 328 1 and the couplings of the Robin rows of A 310 5 included), the device
//  solves for the correction in single precision (reefmg_composite), until |r| <= N 44 |b|.  So the solution is the same
//  as that of the CPU within N 44.  The ranks write their rows and residuals into the memory of the device and read the
//  correction there.  On the CPU as before: 2D grids, refined sigma layers (G 6 1), periodic sides, the solves of the
//  levels one by one with subcycling (G 7 1) and the window solves of X 36.
//
//  The regular columns (wet with wet neighbours, no wall, inflow or hull next to them: nearly all) have no stored rows here:
//  the assembly leaves some twenty numbers per column (matrix_diag::fnpf_columns, fnpf_laplace_cds2_col.cpp), from which the
//  residual and the coefficients of the device are formed; a solve that has to go on on the CPU stores the rows after all.

namespace
{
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
    // (the residual on the device too, unless REEF3D_FNPF_AMR_OUTER=0)
    const char *eo = getenv("REEF3D_FNPF_AMR_OUTER");
    // (not with the coastline in the patches: the interpolation around them follows the wet cells)
    compon = comp->setup(mg0,p0->knoz,R,err,!wd && !(eo!=nullptr && eo[0]=='0'));
    compout = compon && comp->outer();
    compchk = 0;

    if(p0->mpirank==0 && comp_layout<0)
    {
        if(compon)
        cout<<"FNPF AMR: the Laplace solves of all grids on the device (N 16 "<<p0->N16<<"): "<<comp->info()
            <<(compout ? "; the residual in double-float there too" : "; the residual in double on the CPU ranks")<<endl;
        else
        cout<<"FNPF AMR: the Laplace solves stay on the CPU ("<<err<<")"<<endl;
    }
    comp_layout = layout_id;
}

// The rows of the regular columns (matrix_diag::fnpf_columns) are not stored for a solve on the device: the assembly
// leaves their numbers and the right-hand side, comp_rows and comp_residual take them from there
void fnpf_amr::col_mode(ghostcell *pgc, bool on)
{
    if(on)
    {
        // (a new layout: its unknowns and the device before the assembly)
        if(comp_kind()==0 || wlo!=0 || wtop()!=maxlev || skip!=nullptr || lap_nol0 || lap_edge)
        on = false;
        else
        {
            lap_setup(pgc);
            on = comp_now();
        }
    }

    for(int g=-1; g<(int)P.size(); ++g)
    {
        matrix_diag::fnpf_columns &mf = gfd(g)->M.mf;
        mf.amr = on;

        // the numbers of the last rows are kept for lap_same, without a copy: this assembly writes into the other memory
        if(on && g+1<(int)lmr.size() && lmr[g+1].now)
        {
            lmrows &R = lmr[g+1];
            R.cc.resize(mf.col.size(),0.0);
            R.cc.swap(mf.col);
            R.now = false;
        }
    }
}

void fnpf_amr::comp_store()
{
    for(int g=-1; g<(int)P.size(); ++g)
    fnpf_laplace_cds2::col_store(glex(g),gfd(g));
}

// the rows, the unknowns (activity) and the leaf unknowns of all grids
void fnpf_amr::comp_rows(ghostcell *pgc)
{
    typedef matrix_diag::fnpf_columns F;
    const int K = p0->knoz;
    const bool hasbody = (body!=nullptr);
    bool changed = compnew, full = compnew;

    cg.resize(P.size()+1);

    // the outer iteration on the device: the operator of 7 points, with couplings of the Robin rows down to k-3
    bool out = compout && !lap_mix && K>=4;
    for(int g=-1; g<(int)P.size() && out; ++g)
    {
        const matrix_diag &M = gfd(g)->M;
        out = M.mf.on;
        for(const matrix_diag::colcoupling &X : M.xcol)
        out = out && X.k==K-1 && X.kc>=K-4;
    }
    out = (pgc->globalimin(out ? 1 : 0)==1);

    if(out!=comp_cols)
    {
        for(compgrid &G : cg)
        {
            G.hz.clear();
            G.nb.clear();
        }
        comp_cols = out;
        full = true;
    }

    // the regular columns without rows on the device either: its kernels form the couplings from the numbers (as N 27).
    // REEF3D_FNPF_AMR_MF=0: the rows made there once per preparation (k_dx_coef)
    static const bool mfoff = (getenv("REEF3D_FNPF_AMR_MF")!=nullptr && getenv("REEF3D_FNPF_AMR_MF")[0]=='0');
    const bool colon = out && K<=64 && !mfoff;
    const unsigned char areg = colon ? 2 : 1;

    if(out && p0->mpirank==0)
    for(int l=0; l<=maxlev; ++l)
    {
        // (the layers are those of all grids)
        float *ml = comp->dx_ml(l), *mll = comp->dx_mll(l);
        for(int m=0; m<4*K; ++m)
        {
            const double v = c0->M.mf.lay[m];
            ml[m] = float(v);
            mll[m] = float(v-double(ml[m]));
        }
    }

    vector<int> o, rj, ij;
    vector<double> line;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = glex(g);
        compgrid &G = cg[g+1];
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
        const F &mf = M.mf;
        const double *D[7] = {M.p.data(),M.n.data(),M.s.data(),M.w.data(),M.e.data(),M.t.data(),M.b.data()};
        const vector<int> &row = (g<0) ? rowmap0 : FP(g)->row;
        const size_t ncol = size_t(q->knox)*size_t(q->knoy);

        if(compnew || G.hz.size()!=ncol)
        {
            G.hz.assign(ncol,0);
            G.nb.assign(ncol,0);
        }
        float *const mc = out ? comp->dx_mc(l) : nullptr, *const mcl = out ? comp->dx_mcl(l) : nullptr;
        unsigned char *const cls = out ? comp->dx_cls(l) : nullptr;

        // (fixed rows of a resolved body: lap_leaves)
        auto fixed = [&](int r)
        {
            return M.p[r]==1.0 && M.n[r]==0.0 && M.s[r]==0.0 && M.w[r]==0.0 && M.e[r]==0.0 && M.t[r]==0.0 && M.b[r]==0.0;
        };

        o.resize(ny);
        line.resize(size_t(10)*ny);

        for(int ii=0; ii<nx; ++ii)
        {
            const size_t ic0 = size_t(i0+ii)*size_t(q->knoy) + size_t(j0);
            rj.clear();
            ij.clear();

            for(int jj=0; jj<ny; ++jj)
            {
                o[jj] = comp->place(n,ii,jj);
                (mf.on && mf.reg[ic0+jj] ? rj : ij).push_back(jj);
            }

            // the regular columns of this line: diagonal and vertical couplings from the numbers of the column, the
            // horizontal ones above the bed row once (they are those of the grid)
            if(!rj.empty() && out)
            {
                // the device makes them from the numbers of the column (k_dx_coef)
                const int nr = (int)rj.size();
                const int *const __restrict jr = rj.data(), *const __restrict oj = o.data();

                for(int c=int(F::g); c<=int(F::r2); ++c)
                {
                    const double *const __restrict v0 = &mf.col[ic0*F::NC+c];
                    float *const __restrict hi = mc+size_t(c)*sk, *const __restrict lo = mcl+size_t(c)*sk;
                    for(int m=0; m<nr; ++m)
                    {
                        const double v = v0[size_t(jr[m])*F::NC];
                        const float h = float(v);
                        hi[oj[jr[m]]] = h;
                        lo[oj[jr[m]]] = float(v-double(h));
                    }
                }

                for(int m=0; m<nr; ++m)
                {
                    const size_t ic = ic0+rj[m];
                    const int d0 = o[rj[m]];
                    cls[d0] = 1;

                    if(G.rb || G.nb[ic]==0)
                    for(int c=int(F::r3); c<=int(F::r4); ++c)
                    mc[size_t(c)*sk+d0] = mcl[size_t(c)*sk+d0] = 0.0f;

                    if(G.nb[ic]==0)
                    {
                        const double *cc = &mf.col[ic*F::NC];
                        for(int c=int(F::mn); c<=int(F::hxy); ++c)
                        {
                            const float h = float(cc[c]);
                            mc[size_t(c)*sk+d0] = h;
                            mcl[size_t(c)*sk+d0] = float(cc[c]-double(h));
                        }
                        G.nb[ic] = 1;
                    }

                    if(G.hz[ic]==0)
                    {
                        full = true;
                        for(int kk=0; kk<K; ++kk)
                        if(act[d0+kk*sk]!=areg)
                        {
                            if(act[d0+kk*sk]==0)
                            changed = true;
                            act[d0+kk*sk] = areg;
                        }
                        G.hz[ic] = 1;
                    }
                }
            }
            else
            if(!rj.empty())
            {
                const int nr = (int)rj.size();
                double *const __restrict cg_ = line.data(), *const __restrict cd = cg_+nr, *const __restrict ce = cd+nr;
                double *const __restrict ca = ce+nr, *const __restrict cb = ca+nr, *const __restrict ch = cb+nr;
                float *const __restrict vp = (float*)(ch+nr), *const __restrict vt = vp+nr, *const __restrict vb = vt+nr;

                for(int m=0; m<nr; ++m)
                {
                    const double *cc = &mf.col[(ic0+rj[m])*F::NC];
                    cg_[m] = cc[F::g]; cd[m] = cc[F::d]; ce[m] = cc[F::e];
                    ca[m] = cc[F::a]; cb[m] = cc[F::b]; ch[m] = cc[F::hxy];
                }

                for(int m=0; m<nr; ++m)
                {
                    const double *cc = &mf.col[(ic0+rj[m])*F::NC];
                    const int d = o[rj[m]];
                    C[0][d] = float(cc[F::p0]); C[1][d] = float(cc[F::n0]); C[2][d] = float(cc[F::s0]); C[3][d] = float(cc[F::w0]);
                    C[4][d] = float(cc[F::e0]); C[5][d] = float(cc[F::t0]); C[6][d] = 0.0f;
                }

                for(int kk=1; kk<K; ++kk)
                {
                    const double s = mf.lay[kk], lA = mf.lay[K+kk], lB = mf.lay[2*K+kk], lC = mf.lay[3*K+kk];

                    for(int m=0; m<nr; ++m)
                    {
                        const double s2 = cg_[m] + s*(cd[m] + s*ce[m]);
                        const double X = (ca[m] + s*cb[m])*lC;
                        vp[m] = float(ch[m] + s2*lA + s2*lB);
                        vt[m] = float(-(s2*lA + X));
                        vb[m] = float(-(s2*lB - X));
                    }

                    if(kk==K-1)
                    for(int m=0; m<nr; ++m)
                    {
                        const double *cc = &mf.col[(ic0+rj[m])*F::NC];
                        const double s2 = cg_[m] + s*(cd[m] + s*ce[m]);
                        const double X = (ca[m] + s*cb[m])*lC;
                        vp[m] = float(ch[m] + s2*lA + s2*lB + cc[F::r1]);
                        vt[m] = 0.0f;
                        vb[m] = float(-(s2*lB - X) + cc[F::r2]);
                    }

                    const int k0 = kk*sk;
                    float *const __restrict P0 = C[0]+k0, *const __restrict T0 = C[5]+k0, *const __restrict B0 = C[6]+k0;
                    const int *const __restrict jr = rj.data(), *const __restrict oj = o.data();
                    for(int m=0; m<nr; ++m)
                    P0[oj[jr[m]]] = vp[m];
                    for(int m=0; m<nr; ++m)
                    T0[oj[jr[m]]] = vt[m];
                    for(int m=0; m<nr; ++m)
                    B0[oj[jr[m]]] = vb[m];
                }

                for(int m=0; m<nr; ++m)
                if(G.hz[ic0+rj[m]]==0)
                {
                    const double *cc = &mf.col[(ic0+rj[m])*F::NC];
                    const int d0 = o[rj[m]];

                    for(int kk=0; kk<K; ++kk)
                    {
                        const int d = d0 + kk*sk;
                        if(kk>0)
                        {
                            C[1][d] = float(cc[F::mn]); C[2][d] = float(cc[F::ms]);
                            C[3][d] = float(cc[F::mw]); C[4][d] = float(cc[F::me]);
                        }
                        if(act[d]!=1)
                        {
                            act[d] = 1;
                            changed = true;
                        }
                    }
                    G.hz[ic0+rj[m]] = 1;
                }
            }

            // the other columns: their rows
            if(ij.empty())
            continue;

            const int *rw = row.data() + fidx(q,i0+ii,j0,0);

            for(int jj : ij)
            {
                G.hz[ic0+jj] = 0;
                if(out)
                {
                    cls[o[jj]] = 0;
                    mc[size_t(F::hxy)*sk+o[jj]] = 0.0f;
                    G.nb[ic0+jj] = 0;
                }
            }

            for(int kk=0; kk<K; ++kk)
            for(int jj : ij)
            {
                const int d = o[jj] + kk*sk;
                const int r = rw[jj*sJ+kk];
                const bool on = r>=0 && !(hasbody && fixed(r));

                if(act[d]!=(on ? 1 : 0))
                {
                    if((act[d]!=0)!=on)
                    changed = true;
                    act[d] = on ? 1 : 0;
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

        G.rb = !M.xcol.empty();

        // A 310 5: the in-column couplings added to that of k-1, as in lap_prepare
        for(const matrix_diag::colcoupling &X : M.xcol)
        {
            const int ii = X.i-i0, jj = X.j-j0;
            if(ii<0 || ii>=nx || jj<0 || jj>=ny)
            continue;
            const int d = comp->place(n,ii,jj) + X.k*sk;
            if(out && mf.reg[size_t(X.i)*size_t(q->knoy)+size_t(X.j)])
            {
                // (the couplings to k-2 and k-3: planes 18 and 19, k_dx_coef adds them)
                const size_t c = size_t((X.kc==K-3) ? int(F::r3) : int(F::r4))*sk + d-X.k*sk;
                mc[c] = float(X.v);
                mcl[c] = float(X.v-double(mc[c]));
                continue;
            }
            if(act[d])
            C[6][d] += float(X.v);
        }

        // the leaf unknowns and their places: the columns with an unknown in every layer, the others node by node
        const lgrid &L = lg[g+1];
        if(compnew || G.stamp!=L.stamp)
        {
            changed = true;
            G.stamp = L.stamp;
            G.col.clear();
            G.m.clear();
            G.d.clear();

            for(int ii=0; ii<nx; ++ii)
            for(int jj=0; jj<ny; ++jj)
            {
                const int d = comp->place(n,ii,jj);
                for(int kk=0; kk<K; ++kk)
                lf[d+kk*sk] = 0;
            }

            size_t m = 0;
            for(const lgrid::column &c : L.col)
            {
                const size_t m0 = m;
                while(m<L.lq.size() && L.lq[m]>=c.q && L.lq[m]<c.q+K)
                ++m;

                const int d = comp->place(n,c.ic/q->knoy-i0,c.ic%q->knoy-j0);
                const bool full = (m-m0==size_t(K) && L.lr[m-1]-L.lr[m0]==K-1);

                if(full)
                G.col.push_back({c.ic,c.q,L.lr[m0],d});

                for(size_t a=m0; a<m; ++a)
                {
                    const int e = d + (L.lq[a]-c.q)*sk;
                    lf[e] = 1;
                    if(!full)
                    {
                        G.m.push_back((int)a);
                        G.d.push_back(e);
                    }
                }
            }
        }

        if(out)
        for(const compgrid::column &c : G.col)
        if(mf.reg[c.ic])
        cls[c.d] |= 2;
    }

    if(out)
    comp_list();

    comp->coarsen(changed,colon ? 3 : (out ? (full ? 2 : 1) : 0));
    compnew = false;
}

// the couplings xcol of a grid by columns
void fnpf_amr::comp_xcol(int g)
{
    const lexer *q = glex(g);
    const matrix_diag &M = gfd(g)->M;
    compgrid &G = cg[g+1];

    G.x0.assign(size_t(q->knox)*size_t(q->knoy),-1);
    for(size_t a=M.xcol.size(); a-->0; )
    G.x0[size_t(M.xcol[a].i)*size_t(q->knoy)+size_t(M.xcol[a].j)] = (int)a;
}

// the rows of the leaf unknowns that are not in a regular column, for the residual on the device
void fnpf_amr::comp_list()
{
    const int K = p0->knoz;
    vector<int> cnt(comp->levels(),0);
    int w = 7;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const compgrid &G = cg[g+1];
        const matrix_diag &M = gfd(g)->M;
        int &n = cnt[(g<0) ? 0 : P[g]->lev];
        for(const compgrid::column &c : G.col)
        if(!M.mf.reg[c.ic])
        n += K;
        n += (int)G.m.size();
        if(!M.xcol.empty())
        {
            comp_xcol(g);
            w = 9;
        }
    }
    w = (int)pgc0->globalimax(w);
    comp->rows(cnt,w);
    if(!comp->outer())
    {
        // (no memory for the list: from the next solve on without)
        compout = false;
        return;
    }

    vector<int> at(comp->levels(),0);

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const compgrid &G = cg[g+1];
        const lgrid &L = lg[g+1];
        const matrix_diag &M = gfd(g)->M;
        lexer *q = glex(g);
        const int l = (g<0) ? 0 : P[g]->lev;
        const int n = (g<0) ? -1 : comp_id[g];
        const int i0 = (g<0) ? 0 : EXT, j0 = (g<0) ? 0 : EY;
        const int sk = comp->stride(l);
        const reefmg_composite::rowmem R = comp->row(l);

        // node k of the column with the number ic and the place d of its k = 0, its row r
        auto put = [&](int ic, int k, int r, int d)
        {
            const int t = R.at + at[l]++;
            const int ii = ic/q->knoy-i0, jj = ic%q->knoy-j0;
            const int dk = d + k*sk;
            int e = 0;

            auto one = [&](int place, double v)
            {
                R.li[size_t(e+1)*R.cap+t] = place;
                const float h = float(v);
                float *c = R.cf + 2*(size_t(e)*R.cap+t);
                c[0] = h;
                c[1] = float(v-double(h));
                ++e;
            };
            auto nb = [&](int a, int b, double v) { one(v!=0.0 ? comp->place(n,ii+a,jj+b)+k*sk : -1,v); };

            R.li[t] = dk;
            one(dk,M.p[r]);
            nb(1,0,M.n[r]);
            nb(-1,0,M.s[r]);
            nb(0,1,M.w[r]);
            nb(0,-1,M.e[r]);
            one((k<K-1 && M.t[r]!=0.0) ? dk+sk : -1,M.t[r]);
            one((k>0 && M.b[r]!=0.0) ? dk-sk : -1,M.b[r]);

            if(!M.xcol.empty() && G.x0[ic]>=0)
            for(size_t a=G.x0[ic]; a<M.xcol.size() && e<R.w; ++a)
            {
                const matrix_diag::colcoupling &X = M.xcol[a], &X0 = M.xcol[G.x0[ic]];
                if(X.i!=X0.i || X.j!=X0.j)
                break;
                if(X.k==k)
                one(d+X.kc*sk,X.v);
            }
            while(e<R.w)
            one(-1,0.0);
        };

        for(const compgrid::column &c : G.col)
        if(!M.mf.reg[c.ic])
        for(int k=0; k<K; ++k)
        put(c.ic,k,c.r+k,c.d);

        const int f0 = fidx(q,q->imin,q->jmin,0);
        for(size_t m=0; m<G.m.size(); ++m)
        {
            const int c = L.lq[G.m[m]] - f0;
            const int k = c%q->kmaxF;
            const int ic = (c/(q->jmax*q->kmaxF)+q->imin)*q->knoy + (c/q->kmaxF)%q->jmax + q->jmin;
            put(ic,k,L.lr[G.m[m]],G.d[m]-k*sk);
        }
    }
}

// x (the start value, startplan) and b of the leaf unknowns into the memory of the device (double-float); |b|^2 over all ranks
double fnpf_amr::comp_write()
{
    const int K = p0->knoz;
    double sb = 0.0;

    auto two = [](float *p, double v)
    {
        const float h = float(v);
        p[0] = h;
        p[1] = float(v-double(h));
    };

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const compgrid &G = cg[g+1];
        const lgrid &L = lg[g+1];
        const int l = (g<0) ? 0 : P[g]->lev;
        const double *const rhs = gfd(g)->rhsvec.V.data(), *const x = ltgt[g+1];
        float *const dx = comp->dx_x(l), *const db = comp->dx_b(l);
        const int sk = comp->stride(l);
        const int NB = 32, nc = (int)G.col.size();
        double s = 0.0;

        // the start value at node q
        const startplan S = (svp.size()==P.size()+1) ? svp[g+1] : startplan();
        auto start = [&](int q) -> double
        {
            if(S.m==0)
            return x[q];
            if(S.m==4)
            return S.xb*x[q] + S.cs + S.v[0]*S.h[0][q] + S.v[1]*S.h[1][q] + S.v[2]*S.h[2][q] + S.v[3]*S.h[3][q];
            double y = S.xb*x[q] + S.cs;
            for(int a=0; a<S.m; ++a)
            y += S.v[a]*S.h[a][q];
            return y;
        };
        double X[NB*64];
        const bool blk = (K<=64);

        for(int c0=0; c0<nc; c0+=NB)
        {
            const int m1 = MIN(NB,nc-c0);
            const compgrid::column *const C = &G.col[c0];

            // (the start values column by column, over the layers in one go)
            if(blk)
            for(int m=0; m<m1; ++m)
            {
                const int q = C[m].q;
                double *const __restrict y = X+m*K;
                if(S.m==4)
                {
                    const double *const __restrict x0 = x+q;
                    const float *const __restrict h0 = S.h[0]+q, *const __restrict h1 = S.h[1]+q;
                    const float *const __restrict h2 = S.h[2]+q, *const __restrict h3 = S.h[3]+q;
                    const double xb = S.xb, cs = S.cs, v0 = S.v[0], v1 = S.v[1], v2 = S.v[2], v3 = S.v[3];
                    for(int k=0; k<K; ++k)
                    y[k] = xb*x0[k] + cs + v0*h0[k] + v1*h1[k] + v2*h2[k] + v3*h3[k];
                }
                else
                for(int k=0; k<K; ++k)
                y[k] = start(q+k);
            }

            for(int k=0; k<K; ++k)
            {
                float *const xk = dx+2*size_t(k)*sk, *const bk = db+2*size_t(k)*sk;
                for(int m=0; m<m1; ++m)
                {
                    const double v = rhs[C[m].r+k];
                    s += v*v;
                    two(bk+2*C[m].d,v);
                    two(xk+2*C[m].d,blk ? X[m*K+k] : start(C[m].q+k));
                }
            }
        }

        for(size_t m=0; m<G.m.size(); ++m)
        {
            const double v = rhs[L.lr[G.m[m]]];
            s += v*v;
            two(db+2*size_t(G.d[m]),v);
            two(dx+2*size_t(G.d[m]),start(L.lq[G.m[m]]));
        }
        sb += s;
    }

    return pgc0->globalsum(sb);
}

// x of the leaf unknowns back; keep: also as the solution kept for the start values (start_slot)
void fnpf_amr::comp_read(bool keep)
{
    const int K = p0->knoz;
    keep = keep && sv_slot>=0;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const compgrid &G = cg[g+1];
        const lgrid &L = lg[g+1];
        const int l = (g<0) ? 0 : P[g]->lev;
        double *const x = ltgt[g+1];
        const float *const dx = comp->dx_x(l);
        const int sk = comp->stride(l);
        const int NB = 32, nc = (int)G.col.size();

        for(size_t m=0; m<G.m.size(); ++m)
        x[L.lq[G.m[m]]] = double(dx[2*size_t(G.d[m])])+double(dx[2*size_t(G.d[m])+1]);

        // the constant of the kept solution: x at the unknown in the middle (start_store)
        float *h = nullptr;
        double cm = 0.0;
        if(keep)
        {
            h = ((g<0) ? sv0 : FP(g)->sv).h[sv_kind].f[sv_slot].data();
            if(!L.lq.empty())
            {
                const int q = L.lq[L.lq.size()/2];
                auto c = std::upper_bound(G.col.begin(),G.col.end(),q,[](int a, const compgrid::column &b) {return a<b.q;});
                if(c!=G.col.begin() && q<(c-1)->q+K)
                {
                    const float *const e = dx+2*(size_t(q-(c-1)->q)*sk+(c-1)->d);
                    cm = double(e[0])+double(e[1]);
                }
                else
                cm = x[q];
            }

            for(int a : G.m)
            h[L.lq[a]] = float(x[L.lq[a]]-cm);
        }

        for(int c0=0; c0<nc; c0+=NB)
        {
            const int m1 = MIN(NB,nc-c0);
            const compgrid::column *const C = &G.col[c0];

            for(int k=0; k<K; ++k)
            {
                const float *const xk = dx+2*size_t(k)*sk;
                for(int m=0; m<m1; ++m)
                x[C[m].q+k] = double(xk[2*C[m].d])+double(xk[2*C[m].d+1]);
            }

            if(h!=nullptr)
            for(int m=0; m<m1; ++m)
            {
                const double *const __restrict xq = x+C[m].q;
                float *const __restrict hq = h+C[m].q;
                for(int k=0; k<K; ++k)
                hq[k] = float(xq[k]-cm);
            }
        }
    }
}

// the residual b - A x of all leaf unknowns with the exact rows in double, times sc into the memory of
// the device: the sum of its squares over all ranks, b2: that of b.  The halos and the columns around the patches of x
// are filled first
double fnpf_amr::comp_residual(double sc, double *b2)
{
    typedef matrix_diag::fnpf_columns F;
    const int K = p0->knoz;
    const int NB = 32;
    double s[2] = {0.0,0.0};
    vector<double> R(size_t(NB)*K);

    lap_sync(-1);

    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = glex(g);
        compgrid &G = cg[g+1];
        const lgrid &L = lg[g+1];
        const matrix_diag &M = gfd(g)->M;
        const F &mf = M.mf;
        const double *const rhs = gfd(g)->rhsvec.V.data();
        const double *const x = ltgt[g+1];
        const int l = (g<0) ? 0 : P[g]->lev;
        float *const f = comp->array(l,RMG_F);
        const int sk = comp->stride(l);
        const int sI = q->jmax*q->kmaxF;
        const int sJ = q->kmaxF;
        const double *const Mp=M.p.data(), *const Mn=M.n.data(), *const Ms=M.s.data(), *const Mw=M.w.data(), *const Me=M.e.data(), *const Mt=M.t.data(), *const Mb=M.b.data();
        const bool cross = (lap_mix && M.nt.size()==M.p.size());

        // A 310 5: the in-column couplings of the Robin rows, by columns
        const bool xc = !M.xcol.empty();
        if(xc)
        comp_xcol(g);

        // the couplings of the row k of column ic (x at k = 0: xk)
        auto robin = [&](int ic, int k, const double *xk)
        {
            double v = 0.0;
            const int a0 = G.x0[ic];
            if(a0>=0)
            for(size_t a=a0; a<M.xcol.size() && M.xcol[a].i==M.xcol[a0].i && M.xcol[a].j==M.xcol[a0].j; ++a)
            if(M.xcol[a].k==k)
            v += M.xcol[a].v*xk[M.xcol[a].kc];
            return v;
        };

        // the row r of node qq
        auto product = [&](int qq, int r)
        {
            double y = Mp[r]*x[qq] + Mn[r]*x[qq+sI] + Ms[r]*x[qq-sI] + Mw[r]*x[qq+sJ] + Me[r]*x[qq-sJ] + Mt[r]*x[qq+1] + Mb[r]*x[qq-1];
            if(cross)
            y += M.nt[r]*x[qq+sI+1] + M.nb[r]*x[qq+sI-1] + M.st[r]*x[qq-sI+1] + M.sb[r]*x[qq-sI-1]
               + M.wt[r]*x[qq+sJ+1] + M.wb[r]*x[qq+sJ-1] + M.et[r]*x[qq-sJ+1] + M.eb[r]*x[qq-sJ-1];
            return y;
        };

        double sr=0.0, sb=0.0;
        const int nc = (int)G.col.size();
        const double *const __restrict ls = mf.lay.data();

        for(int c0=0; c0<nc; c0+=NB)
        {
            const int m1 = MIN(NB,nc-c0);

            for(int m=0; m<m1; ++m)
            {
                const compgrid::column &c = G.col[c0+m];
                const double *const __restrict xp = x+c.q;
                const double *const __restrict xn = xp+sI, *const __restrict xs = xp-sI, *const __restrict xw = xp+sJ, *const __restrict xe = xp-sJ;
                const double *const __restrict b = rhs+c.r;
                double *const __restrict r = &R[size_t(m)*K];

                if(mf.on && mf.reg[c.ic])
                {
                    const double *const cc = &mf.col[size_t(c.ic)*F::NC];
                    const double mn=cc[F::mn], ms=cc[F::ms], mw=cc[F::mw], me=cc[F::me], hxy=cc[F::hxy];
                    const double vg=cc[F::g], vd=cc[F::d], ve=cc[F::e], va=cc[F::a], vb=cc[F::b];

                    for(int k=1; k<K-1; ++k)
                    {
                        const double s2 = vg + ls[k]*(vd + ls[k]*ve);
                        const double X = (va + ls[k]*vb)*ls[3*K+k];
                        const double hz = (mn*xn[k] + ms*xs[k]) + (mw*xw[k] + me*xe[k]);
                        const double vz = s2*(ls[K+k]*(xp[k]-xp[k+1]) + ls[2*K+k]*(xp[k]-xp[k-1])) - X*(xp[k+1]-xp[k-1]);
                        r[k] = b[k] - ((hxy*xp[k] + hz) + vz);
                    }

                    r[0] = b[0] - (cc[F::p0]*xp[0] + cc[F::n0]*xn[0] + cc[F::s0]*xs[0] + cc[F::w0]*xw[0] + cc[F::e0]*xe[0] + cc[F::t0]*xp[1]);

                    const int k = K-1;
                    const double s2 = vg + ls[k]*(vd + ls[k]*ve);
                    const double X = (va + ls[k]*vb)*ls[3*K+k];
                    const double hz = (mn*xn[k] + ms*xs[k]) + (mw*xw[k] + me*xe[k]);
                    const double vz = s2*(ls[K+k]*xp[k] + ls[2*K+k]*(xp[k]-xp[k-1])) + X*xp[k-1];
                    r[k] = b[k] - ((hxy*xp[k] + hz) + vz + (cc[F::r1]*xp[k] + cc[F::r2]*xp[k-1]));
                }
                else
                for(int k=0; k<K; ++k)
                r[k] = b[k] - product(c.q+k,c.r+k);

                if(xc)
                r[K-1] -= robin(c.ic,K-1,xp);

                double tr=0.0, tb=0.0;
                for(int k=0; k<K; ++k)
                {
                    tr += r[k]*r[k];
                    tb += b[k]*b[k];
                }
                sr += tr;
                sb += tb;
            }

            for(int k=0; k<K; ++k)
            {
                float *const fk = f+k*sk;
                for(int m=0; m<m1; ++m)
                fk[G.col[c0+m].d] = float(sc*R[size_t(m)*K+k]);
            }
        }

        for(size_t m=0; m<G.m.size(); ++m)
        {
            const int qq = L.lq[G.m[m]], rr = L.lr[G.m[m]];
            double y = product(qq,rr);
            if(xc)
            {
                const int c = qq - fidx(q,q->imin,q->jmin,0);
                const int k = c%q->kmaxF;
                const int ic = (c/(q->jmax*q->kmaxF)+q->imin)*q->knoy + (c/q->kmaxF)%q->jmax + q->jmin;
                y += robin(ic,k,x+qq-k);
            }
            const double r = rhs[rr] - y;
            f[G.d[m]] = float(sc*r);
            sr += r*r;
            sb += rhs[rr]*rhs[rr];
        }

        s[0] += sr;
        s[1] += sb;
    }

    pgc0->globalsum(s,2);
    *b2 = s[1];
    return s[0];
}

// x += s times the correction of the device
void fnpf_amr::comp_correct(double s)
{
    const int K = p0->knoz;
    const int NB = 32;
    vector<double> U(size_t(NB)*K);

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const compgrid &G = cg[g+1];
        const int l = (g<0) ? 0 : P[g]->lev;
        const float *const u = comp->array(l,RMG_U);
        const int sk = comp->stride(l);
        double *const x = ltgt[g+1];
        const int nc = (int)G.col.size();

        for(int c0=0; c0<nc; c0+=NB)
        {
            const int m1 = MIN(NB,nc-c0);

            for(int k=0; k<K; ++k)
            {
                const float *const uk = u+k*sk;
                for(int m=0; m<m1; ++m)
                U[size_t(m)*K+k] = uk[G.col[c0+m].d];
            }

            for(int m=0; m<m1; ++m)
            {
                double *const __restrict xp = x+G.col[c0+m].q;
                const double *const __restrict up = &U[size_t(m)*K];
                for(int k=0; k<K; ++k)
                xp[k] += s*up[k];
            }
        }

        for(size_t m=0; m<G.m.size(); ++m)
        x[lg[g+1].lq[G.m[m]]] += s*u[G.d[m]];
    }
}

// x in ltgt (the start value), the rows and right-hand sides of the assembly; the iterations of the device, |b|, |r|, |r0|^2.
// tol < 0: -tol times the residual of the start value (the tolerance then in tol).  false: not to the tolerance
bool fnpf_amr::comp_solve(double &tol, int maxit, int &it, double &bn, double &rn, double &r0)
{
    const int kind = (lap_kind==1) ? 1 : 0;
    it = 0;
    double ts = MPI_Wtime(), b2;

    // the outer iteration on the device
    if(comp_cols && compout)
    {
        b2 = comp_write();
        tm[3] += MPI_Wtime()-ts;
        bn = sqrt(b2);
        rn = r0 = 0.0;
        if(!(bn>0.0) || !std::isfinite(bn))
        {
            start_apply();
            return !(bn>0.0);
        }
        comp_scale[kind] = 1.0/bn;

        ts = MPI_Wtime();
        double e, e0;
        const int n = comp->solve_outer(tol,maxit,1.0/bn,kind,e,e0);
        tm[2] += MPI_Wtime()-ts;
        if(!std::isfinite(e) || !std::isfinite(e0))
        {
            compnew = true;
            start_apply();
            return false;
        }
        if(tol<0.0)
        tol = -tol*e0;
        r0 = e0*e0*b2;

        if(n>=0)
        {
            ts = MPI_Wtime();
            // (kept at once: the first pass of a solve alone, the Picard passes of A 324 have another one behind it)
            if(p0->A324<1)
            start_slot(p0,sv_kind,sv_time);
            comp_read(p0->A324<1);
            svp.clear();
            it = n;
            rn = e*bn;

            // the first solve of a layout and every 100th: the residual of the ranks, whose interpolation around the patches
            // knows the solids (REEF3D_FNPF_AMR_OUTER=2: every solve)
            static const bool every = (getenv("REEF3D_FNPF_AMR_OUTER")!=nullptr && getenv("REEF3D_FNPF_AMR_OUTER")[0]=='2');
            if(every || compchk%100==0)
            {
                rn = sqrt(comp_residual(1.0/bn,&b2));
                compout = (rn<=MAX(3.0*tol,1.0e-9)*bn);
                if(!compout && p0->mpirank==0 && !comp_told)
                {
                    cout<<"FNPF AMR: the residual on the CPU ranks with this layout ("<<rn/bn<<" instead of "<<e<<")"<<endl;
                    comp_told = true;
                }
            }
            else
            lap_sync(-1);
            ++compchk;
            tm[3] += MPI_Wtime()-ts;
        }

        if(compout && n>=0)
        {
            sv_read = (sv_slot>=0);
            comp_count();
            return true;
        }
        if(compout)
        {
            start_apply();
            return false;
        }
        // (with the residual of the ranks from here on: the coefficients of this solve are on the device)
    }

    const double sc = comp_scale[kind];
    ts = MPI_Wtime();
    r0 = comp_residual(sc,&b2);
    tm[3] += MPI_Wtime()-ts;
    bn = sqrt(b2);
    rn = sqrt(r0);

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

    if(tol<0.0)
    tol = -tol*rn/bn;

    int slow = 0;

    while(rn>tol*bn)
    {
        if(it>=maxit || slow>1 || !std::isfinite(rn))
        return false;

        ts = MPI_Wtime();
        double rel;
        const int n = comp->solve(MAX(0.3*tol*bn/rn,DTOL),maxit-it,rel,(rn>1.0e-2*DTOL*bn) ? 0 : 1);
        it += MAX(n,1);

        // (the vectors of the device are single precision: a solve that broke down leaves x as it is)
        if(!std::isfinite(rel))
        {
            compnew = true;
            return false;
        }

        comp_correct(1.0/sc);
        tm[2] += MPI_Wtime()-ts;

        ts = MPI_Wtime();
        const double r1 = sqrt(comp_residual(sc,&b2));
        tm[3] += MPI_Wtime()-ts;
        if(!(r1<0.5*rn))
        ++slow;
        rn = r1;
    }

    comp_count();
    return true;
}

void fnpf_amr::comp_count()
{
    fnpf_prof::amr_device[0] = double(comp->solves());
    fnpf_prof::amr_device[1] = double(comp->sweeps());
    fnpf_prof::amr_device[2] = comp->device_time();
    fnpf_prof::amr_device[3] = comp->busy_time();

    static const bool prof = (getenv("REEFMG_DEVICE_PROFILE")!=nullptr && getenv("REEFMG_DEVICE_PROFILE")[0]=='1');
    if(prof)
    fnpf_prof::amr_text = comp->profile();
}
