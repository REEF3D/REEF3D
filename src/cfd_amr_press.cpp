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

#include"cfd_amr.h"
#include"cell_index.h"
#include"reef3d_mpmd.h"
#include<map>
#include<unordered_map>
#include<tuple>
#include"lexer.h"
#include"fdm.h"
#include"solid_closed.h"
#include"solid_aperture.h"
#include"ghostcell.h"
#include"heaviside.h"
#include"interface_width.h"
#include"momentum_rk.h"
#include"pjm_corr.h"
#include"pic_gfm.h"
#include"pic_f_amr.h"
#include"ckpt_registry.h"
#include"cfd_singlephase.h"
#include<set>
#include<array>
#include"ioflow.h"
#include"reefmg_core.h"
#include"reefamr_krylov.h"
#include<cmath>
#include<iostream>
#include<iomanip>
#include<algorithm>
#include<limits>
#include"definitions.h"
#include"forcing_share.h"
#include"cfd_amr_column.h"
#include"cfd_amr_carried.h"
#include"6DOF_cfd.h"
#include"6DOF_obj_cfd.h"

using PRS = amr_phase<cfd_amr::PR_NPART>;

// D 32: the face of a patch edge closed in a solid (solid_closed.h), on the grid of the fine cell: the
// fine cell and the cell around the patch across the face
static bool cf_closed(lexer *pp, fdm *a, const cfd_amr_cf &F)
{
    if(pp->D32<=0 && pp->D1!=2)
    return false;
    int e[3] = {0,0,0};
    e[F.d] = F.dir;
    return solid_face_closed(pp,a,F.fi[0],F.fi[1],F.fi[2],e[0],e[1],e[2]);
}

// D 32: the face of a patch edge closed on the grid of the fine cell (cf_closed) or on the coarser
// grid (the coarse cell and the covered parent of the fine cell, as poisson_pcorr closes the coarse
// face).  On the coarser grid pjm_corr::rhs sets a closed coarse face to 0, while its fine faces kept
// their predictor where the fine grid saw them open: the fine rows took the flux of those faces and
// the coarse row did not, a mass source at the patch edge in every stage.  Two ways: a solid surface
// through the coarse centres (the wall top at z = 0.46 m on 40 mm cells, or y = 0.15 m on 20 mm
// cells: the coarse centre inside by rounding, -5.6e-17, the upper fine cells outside), and the
// cells around a patch inside a solid, whose solid level set is not the distance there (positive
// deep in the solid) so that cf_closed left the face open.  The pressure moved away from the cells
// with all faces closed (1 x = 0, their pressure kept), the gradients across the closed faces came
// back through pr_predict: velocities and pressure grew exponentially (still water over a block:
// 1e-3 -> 1.4 m/s in 150 steps; the lock of validation 27 on 40 mm cells: x 2.3 per step, 100 m/s
// after 12 steps).
// Closed on either grid, the fine faces take no flux and the coarse face, their mean, is 0 as well.
// (The switches of level 0: the lexers of the shadows, G 40, do not carry solidread.)  D 1 2 alone:
// cf_closed as before, the coarse face of the edge takes its open fraction from the fine faces
// (pr_apertures).
bool cfd_amr::cf_shut(const cfd_amr_cf &F)
{
    if(cf_closed(CP(F.pid)->pp,CP(F.pid)->a,F))
    return true;
    if(p0->D32<=0 || (p0->solidread<=0 && p0->topoforcing<=0))
    return false;

    const bool A = solid_closed_inside(p0,gfd(F.gc),F.ci[0],F.ci[1],F.ci[2]);
    const bool B = solid_closed_inside(p0,gfd(F.gp),F.pi[0],F.pi[1],F.pi[2]);
    return (p0->D32==1) ? (A && B) : (A || B);
}

//  The composite pressure projection of REEF3D::CFD with mesh refinement.
//
//  Every grid assembles its Poisson rows with its own objects (pjm_corr::amr_prepare: boundary
//  velocities, right-hand side -div u / (alpha dt), poisson_pcorr).  The unknowns are the leaf
//  cells: the level-0 cells and patch cells not under a finer patch.  A face between a patch cell f
//  and a cell C of the coarser level (the patch edge) is one face of the composite grid:
//
//    - before the solve, its velocity is the coarse face velocity of the stage, prolonged linearly
//      in the transverse directions (the mean of the fine faces is the coarse value), so the
//      right-hand sides of both sides see the same flux
//    - the flux of the pressure correction through the fine face is (x_C - x_f) / (rho d) with d
//      the distance of the cell centres: the fine row takes it with its own cell width, the coarse
//      row C the sum over the fine faces of its face (area weighted) instead of its coupling to the
//      covered cell; volume weighted the matrix is symmetric
//    - after the solve the fine faces are corrected with that flux, the coarse face is the mean of
//      the fine faces (restriction): the velocities of all leaf cells are divergence free together
//
//  BiCGStab (reefamr_bicgstab), right preconditioned by one multiplicative FAC cycle (pr_prec): a
//  REEFMG V-cycle on level 0 (the whole rank grid with its own Poisson matrix), then patch-local
//  REEFMG V-cycles level by level up (zero correction around the patch).  G 48 0 (the default):
//  the composite residual of the level and all finer ones before every level solve, every
//  correction passed on into the finer levels at once; G 48 1 (G 40): as 0 with a down sweep
//  before level 0; G 48 2: every level takes the residual of its own rows only, the solution of
//  the coarser level prolonged into it first (every row once per cycle).  The patches of a rank
//  next to each other take one V-cycle together (the joint multigrids); at the sides to the
//  patches of the level in another multigrid (another rank, or no joint multigrid) the V-cycles
//  reach three cells into them (their rows and right-hand side, the correction kept inside:
//  pr_ras, the overlap).

namespace
{
struct pr_fineop : public sc_operator
{
    void fine_apply(const sc_level&, const double*, double*) override
    {
        cout<<"CFD AMR: fine operator of the preconditioner called"<<endl;
        MPI_Abort(MPI_COMM_WORLD,-3121);
    }
};
pr_fineop pr_fineop_none;

inline void pr_coef(reefmg_core *mg, sc_level &L, long lq, double p, double n, double s, double w, double e, double t, double b)
{
    if(mg->precision()==32)
    {
        L.pf[lq]=(float)p; L.nf[lq]=(float)n; L.sf[lq]=(float)s; L.wf[lq]=(float)w; L.ef[lq]=(float)e; L.tf[lq]=(float)t; L.bf[lq]=(float)b;
    }
    else
    {
        L.p[lq]=p; L.n[lq]=n; L.s[lq]=s; L.w[lq]=w; L.e[lq]=e; L.t[lq]=t; L.b[lq]=b;
    }
}

void pr_clear(sc_level &L)
{
    std::fill(L.p.begin(),L.p.end(),0.0);
    std::fill(L.n.begin(),L.n.end(),0.0); std::fill(L.s.begin(),L.s.end(),0.0);
    std::fill(L.w.begin(),L.w.end(),0.0); std::fill(L.e.begin(),L.e.end(),0.0);
    std::fill(L.t.begin(),L.t.end(),0.0); std::fill(L.b.begin(),L.b.end(),0.0);
    std::fill(L.pf.begin(),L.pf.end(),0.0f);
    std::fill(L.nf.begin(),L.nf.end(),0.0f); std::fill(L.sf.begin(),L.sf.end(),0.0f);
    std::fill(L.wf.begin(),L.wf.end(),0.0f); std::fill(L.ef.begin(),L.ef.end(),0.0f);
    std::fill(L.tf.begin(),L.tf.end(),0.0f); std::fill(L.bf.begin(),L.bf.end(),0.0f);
    std::fill(L.u.begin(),L.u.end(),0.0); std::fill(L.f.begin(),L.f.end(),0.0);
    std::fill(L.act.begin(),L.act.end(),0);
}

// the coefficient of row n towards the neighbour at side dir (+1, -1) of direction d
inline double& mcoef(matrix_diag &M, int n, int d, int dir)
{
    if(d==0) return dir>0 ? M.n[n] : M.s[n];
    if(d==1) return dir>0 ? M.w[n] : M.e[n];
    return dir>0 ? M.t[n] : M.b[n];
}

// the coefficient of multigrid row q towards its neighbour in direction d (dir > 0: up)
template<class T>
inline T& mcoef_mg(std::vector<T> &n, std::vector<T> &s, std::vector<T> &w, std::vector<T> &e, std::vector<T> &t, std::vector<T> &b, long q, int d, int dir)
{
    if(d==0) return dir>0 ? n[q] : s[q];
    if(d==1) return dir>0 ? w[q] : e[q];
    return dir>0 ? t[q] : b[q];
}

static bool mg_closed_scaled = false;     // D 32 2: a closed row keeps the size of its diagonal (poisson_pcorr)

// D 32: a multigrid row that lost its last coupling (the fine faces of its patch-edge face all closed
// in a solid, K = 0, and its other faces closed in poisson_pcorr): the row 1 x = 0, as a cell with
// all faces closed.  Its diagonal is otherwise the rounding rest of the couplings taken out of it
// (0 or 1e-16 of a coupling): the smoother divides by it, NaN in the first projection
template<class T>
inline void mg_row_closed(std::vector<T> &p, std::vector<T> &n, std::vector<T> &s, std::vector<T> &w, std::vector<T> &e, std::vector<T> &t, std::vector<T> &b, long q, double sc)
{
    if(n[q]==T(0) && s[q]==T(0) && w[q]==T(0) && e[q]==T(0) && t[q]==T(0) && b[q]==T(0))
    p[q] = (mg_closed_scaled && sc>0.0) ? T(sc) : T(1);
}

// (sc: the coupling the row lost, the size of its diagonal, as poisson_pcorr keeps it for a closed row)
inline void mg_row_closed(reefmg_core *mg, sc_level &L, long q, double sc)
{
    if(mg->precision()==32)
    mg_row_closed(L.pf,L.nf,L.sf,L.wf,L.ef,L.tf,L.bf,q,sc);
    else
    mg_row_closed(L.p,L.n,L.s,L.w,L.e,L.t,L.b,q,sc);
}

// G 40: one row of ks_apply on its rank (the other cell on another rank): h 1 the coarse cell c (its
// coupling towards -dir), h 2 the covered cell c (towards dir)
void ks_half(reefmg_core *mg, const int *c, int d, int dir, int h, const int *n, double K)
{
    for(int e=0; e<3; ++e)
    if(c[e]<0 || c[e]>=n[e])
    return;
    sc_level &L = mg->fine();
    const long lq = L.idx(c[0],c[1],c[2]);
    if(!L.act[lq])
    return;
    const int s = (h==1) ? -dir : dir;
    double sc = 0.0;
    if(mg->precision()==32)
    {
        float &a = mcoef_mg(L.nf,L.sf,L.wf,L.ef,L.tf,L.bf,lq,d,s);
        if(a==0.0f)
        return;
        sc = fabs(double(a));
        L.pf[lq] += a + (float)K;
        a = -(float)K;
    }
    else
    {
        double &a = mcoef_mg(L.n,L.s,L.w,L.e,L.t,L.b,lq,d,s);
        if(a==0.0)
        return;
        sc = fabs(a);
        L.p[lq] += a + K;
        a = -K;
    }
    if(K==0.0)
    mg_row_closed(mg,L,lq,sc);
}

// the couplings of a coarse cell ci of multigrid mg next to a patch to the covered cell across the
// face (side dir of direction d) from the fine faces: the sum K of their kc (n: the cells of the grid)
void ks_apply(reefmg_core *mg, const int *ci, int d, int dir, const int *n, double K)
{
    int pi[3] = {ci[0],ci[1],ci[2]};
    pi[d] -= dir;
    if(pi[d]<0 || pi[d]>=n[d] || ci[d]<0 || ci[d]>=n[d])
    return;

    sc_level &L = mg->fine();
    const long lc = L.idx(ci[0],ci[1],ci[2]), lp = L.idx(pi[0],pi[1],pi[2]);
    if(!L.act[lc] || !L.act[lp])
    return;
    double scc = 0.0, scb = 0.0;
    if(mg->precision()==32)
    {
        float &c = mcoef_mg(L.nf,L.sf,L.wf,L.ef,L.tf,L.bf,lc,d,-dir);
        float &b = mcoef_mg(L.nf,L.sf,L.wf,L.ef,L.tf,L.bf,lp,d,dir);
        if(c==0.0f || b==0.0f)
        return;
        scc = fabs(double(c));
        scb = fabs(double(b));
        L.pf[lc] += c + (float)K;
        L.pf[lp] += b + (float)K;
        c = -(float)K;
        b = -(float)K;
    }
    else
    {
        double &c = mcoef_mg(L.n,L.s,L.w,L.e,L.t,L.b,lc,d,-dir);
        double &b = mcoef_mg(L.n,L.s,L.w,L.e,L.t,L.b,lp,d,dir);
        if(c==0.0 || b==0.0)
        return;
        scc = fabs(c);
        scb = fabs(b);
        L.p[lc] += c + K;
        L.p[lp] += b + K;
        c = -K;
        b = -K;
    }
    if(K==0.0)
    {
    mg_row_closed(mg,L,lc,scc);
    mg_row_closed(mg,L,lp,scb);
    }
}

enum { NR=REEFAMR_NR, NRH=REEFAMR_NRH, NPV=REEFAMR_NPV, NVV=REEFAMR_NVV, NS=REEFAMR_NS, NT=REEFAMR_NT,
       NPH=REEFAMR_NPH, NSH=REEFAMR_NSH, NVEC=REEFAMR_NVEC };
}

// D 32: the centre of cell q of grid g (a patch, level 0 or a shadow) in a solid or the bed
// (solid_closed_inside with the keys of level 0)
bool cfd_amr::d32_inside(int g, const int *q)
{
    fdm *a = gfd(g);
    return (p0->solidread>0 && a->solid(q[0],q[1],q[2])<-1.0e-9) || (p0->topoforcing>0 && a->topo(q[0],q[1],q[2])<-1.0e-9);
}

field& cfd_amr::pfield(int g, int k)
{
    if(k<0)
    return (g<0) ? press0->pcorr : CP(g)->ppress->pcorr;

    return (g<0) ? *kv0[k] : *CP(g)->kv[k];
}

double* cfd_amr::pvec(int g, int k)
{
    return pfield(g,k).V;
}

// rows, leaf cells, the faces at the patch edges, vectors and multigrids
void cfd_amr::pr_setup()
{
    auto number = [&](lexer *q, vector<int> &row)
    {
        row.assign(q->imax*q->jmax*q->kmax,-1);
        int n=0;
        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        if(q->flag4[cell_index(q,i,j,k)]>0)
        row[cell_index(q,i,j,k)] = n++;
    };

    number(p0,row0);
    for(int id=0; id<(int)P.size(); ++id)
    number(CP(id)->pp,CP(id)->row);

    lq.assign(P.size()+1,vector<int>());
    lr.assign(P.size()+1,vector<int>());
    cq.assign(P.size()+1,vector<int>());
    aq.assign(P.size()+1,vector<int>());
    ar.assign(P.size()+1,vector<int>());
    prl = -1;
    prg.clear();
    for(int g=-1; g<npat; ++g)
    prg.push_back(g);

    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        const vector<int> &row = (g<0) ? row0 : CP(g)->row;
        const int l = glevel(g);
        int og[3];
        goff(g,og);

        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        {
            const int qq = cell_index(q,i,j,k);
            if(row[qq]<0)
            continue;
            const int I[3] = {i+og[0],j+og[1],k+og[2]};
            aq[g+1].push_back(qq);
            ar[g+1].push_back(row[qq]);
            if(covered(l,I))
            cq[g+1].push_back(qq);
            else
            {
                lq[g+1].push_back(qq);
                lr[g+1].push_back(row[qq]);
            }
        }
    }

    auto runs = [](const vector<vector<int>> &Q, const vector<vector<int>> &R, vector<vector<cellrun>> &out)
    {
        out.assign(Q.size(),vector<cellrun>());
        for(size_t g=0; g<Q.size(); ++g)
        for(size_t n=0; n<Q[g].size(); ++n)
        {
            if(!out[g].empty() && out[g].back().q+out[g].back().n==Q[g][n] && out[g].back().r+out[g].back().n==R[g][n])
            ++out[g].back().n;
            else
            out[g].push_back({Q[g][n],R[g][n],1});
        }
    };
    runs(lq,lr,lrun);
    runs(aq,ar,arun);

    // the local grid of level lv whose interior holds the global cell I (-1: level 0; G 40: the
    // shadow sh of the level-1 patch)
    int sh = -1;
    auto grid_of = [&](int lv, const int *I, int *loc) -> int
    {
        if(lv==0 && place)
        {
            const r3patch *c = P[sh];
            for(int d=0; d<3; ++d)
            {
                loc[d] = I[d]-c->lo[d];
                if(loc[d]<0 || loc[d]>=c->n[d])
                return -2;
            }
            return sh;
        }
        if(lv==0)
        {
            for(int d=0; d<3; ++d)
            loc[d] = I[d]-org[d];
            return -1;
        }
        for(int g : lev[lv])
        {
            r3patch *c = P[g];
            if(I[0]>=c->lo[0] && I[0]<=c->hi[0] && I[1]>=c->lo[1] && I[1]<=c->hi[1] && I[2]>=c->lo[2] && I[2]<=c->hi[2])
            {
                for(int d=0; d<3; ++d)
                loc[d] = I[d]-c->lo[d];
                return g;
            }
        }
        return -2;
    };

    const double *cc[3], *dn[3];
    cf.clear();
    int bad = 0;

    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        const int l = c->lev;
        sh = c->sh;

        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        for(int k=0; k<pp->knoz; ++k)
        {
            const int qf = cell_index(pp,i,j,k);
            if(c->row[qf]<0)
            continue;

            const int fi[3] = {i,j,k};
            for(int d=0; d<3; ++d)
            {
                if(rr[d]!=2)
                continue;
                for(int dir=-1; dir<=1; dir+=2)
                {
                    int mi[3] = {i,j,k};
                    mi[d] += dir;
                    const int qm = cell_index(pp,mi[0],mi[1],mi[2]);
                    if(c->mkind[qm]!=1 || pp->flag4[qm]<=0)
                    continue;

                    cfd_amr_cf F;
                    F.pid = id;
                    F.d = d;
                    F.dir = dir;
                    F.qf = qf;
                    F.nf = c->row[qf];
                    F.qm = qm;

                    int I[3], Pg[3], Cg[3];
                    for(int e=0; e<3; ++e)
                    {
                        I[e] = c->lo[e]+fi[e];
                        Pg[e] = floor_div(I[e],rr[e]);
                        F.o[e] = I[e]-Pg[e]*rr[e];
                        Cg[e] = Pg[e];
                        F.ff[e] = fi[e];
                    }
                    Cg[d] += dir;
                    if(dir<0)
                    F.ff[d] -= 1;

                    int pl[3], cl[3];
                    F.gp = grid_of(l-1,Pg,pl);
                    F.gc = grid_of(l-1,Cg,cl);
                    if(F.gp<-1 || F.gc<-1)
                    {
                        if(bad<4)
                        {
                            const int gq = gpatch_at(l-1,Cg), gpp = gpatch_at(l-1,Pg);
                            cout<<"CFD AMR: rank "<<myrank<<": the face "<<d<<" "<<dir<<" of cell ("<<I[0]<<","<<I[1]<<","<<I[2]<<") of the level-"<<l
                                <<" patch "<<c->gid<<" (unit "<<GP[c->gid].unit<<"): its coarse cell ("<<Cg[0]<<","<<Cg[1]<<","<<Cg[2]<<") in patch "<<gq
                                <<(gq>=0 ? " of unit " : "")<<(gq>=0 ? GP[gq].unit : -1)<<" on rank "<<(gq>=0 ? GP[gq].rank : -1)<<", its parent in "<<gpp<<endl;
                        }
                        ++bad;
                        continue;
                    }
                    lexer *qp = glex(F.gp);
                    lexer *qc = glex(F.gc);
                    F.qp = cell_index(qp,pl[0],pl[1],pl[2]);
                    F.qc = cell_index(qc,cl[0],cl[1],cl[2]);
                    const vector<int> &rowc = (F.gc<0) ? row0 : CP(F.gc)->row;     // (a shadow: the cells with fluid)
                    F.nc = rowc[F.qc];
                    if(F.nc<0)
                    {
                        ++bad;
                        continue;
                    }

                    for(int e=0; e<3; ++e)
                    {
                        F.fi[e] = fi[e];
                        F.ci[e] = cl[e];
                        F.pi[e] = pl[e];
                    }

                    F.gface = (dir>0) ? F.gp : F.gc;
                    for(int e=0; e<3; ++e)
                    F.cf[e] = (dir>0) ? pl[e] : cl[e];

                    cc[0]=pp->XP; cc[1]=pp->YP; cc[2]=pp->ZP;
                    dn[0]=pp->DXN; dn[1]=pp->DYN; dn[2]=pp->DZN;
                    const double xf = cc[d][fi[d]+marge];
                    F.dxnf = dn[d][fi[d]+marge];
                    cc[0]=qc->XP; cc[1]=qc->YP; cc[2]=qc->ZP;
                    dn[0]=qc->DXN; dn[1]=qc->DYN; dn[2]=qc->DZN;
                    const double xc = cc[d][cl[d]+marge];
                    F.dxnc = dn[d][cl[d]+marge];
                    F.dist = fabs(xc-xf);

                    F.area = 1.0;
                    for(int e=0; e<3; ++e)
                    if(e!=d)
                    F.area /= double(rr[e]);

                    F.ustar = F.kf = F.kc = 0.0;
                    F.ap = 1.0;
                    F.gs = F.gf = 1.0;
                    F.fw = F.cw = true;
                    cf.push_back(F);
                }
            }
        }
    }

    pr_stencils();
    pr_components();

    bad = pgc0->globalimax(bad);
    if(bad>0)
    {
        if(myrank==0 && !place)
        cout<<"CFD AMR: a patch edge lies on a partition edge of level 0 (the coarse cell across it is on another rank); "
              "move the refinement box (G 15) or change the partition"<<endl;
        if(myrank==0 && place)
        cout<<"CFD AMR (G 40): the coarse cell across a patch edge is not on the rank of the patch (the units)"<<endl;
        MPI_Abort(MPI_COMM_WORLD,-3120);
    }

    // vectors (a regrid keeps those of the kept patches)
    if(kv0.empty())
    for(int k=0; k<NVEC+1; ++k)
    kv0.push_back(new field4(p0));
    for(int id=0; id<(int)P.size(); ++id)
    if(CP(id)->kv.empty())
    for(int k=0; k<NVEC+1; ++k)
    CP(id)->kv.push_back(new field4(CP(id)->pp));

    // multigrids
    if(mg0==nullptr)
    {
    mg0 = new reefmg_core;
    mg0->set_precision(p0->N14==32 ? 32 : 64);
    mg0->set_fine_operator(&pr_fineop_none);
    mg0->set_part_cells(true);      // coarse cells part fluid, part solid, as the uniform solver
    // N 15 1: the coarsest level of the level-0 multigrid gathered onto every rank and solved by a
    // serial hierarchy, as the uniform solver (reefmg.cpp).  The level-0 problem of a closed domain
    // is the Neumann problem with one pinned face (poisson_pcorr): its smooth modes are left to the
    // coarsest level, which stops at 4-7 columns per rank and grows with the ranks (2D wave tank,
    // level 0 1600 x 80 cells with a refined band at the free surface: 11.3 and 17.0 iterations per
    // projection on 8 and 16 ranks, with N 15 1 9.3 and 10.7).  Not with periodic boundaries
    // (reefmg_core::setup)
    mg0->set_agglomeration(p0->N15==1 ? 1 : 0);
    // N 16: the level-0 V-cycle on a device (the Apple GPU), as the uniform solver (reefmg.cpp);
    // the patch and level multigrids stay on the CPU
    mg0->set_device(reefmg_core::vcycle_device(reefmg_core::device_key(p0->N16,-1)));   // N 16 2, 4: the V-cycle device
    mg0->set_device_cycle(p0->N17,p0->N19);
    mg0->set_device_precision(p0->N21);
    if(!mg0->setup(pgc0->cart(),p0->knox,p0->knoy,p0->knoz,p0->gknox,p0->gknoy,p0->N13,p0->DXN+marge-1,p0->DYN+marge-1,
                   p0->periodic1>0,p0->periodic2>0 && p0->j_dir==1))
    {
        if(p0->mpirank==0)
        cout<<"CFD AMR: level-0 multigrid "<<mg0->err()<<endl;
        MPI_Abort(MPI_COMM_WORLD,-3122);
    }
    if(p0->mpirank==0 && reefmg_core::device_key(p0->N16,-1)>0)
    cout<<"CFD AMR: level-0 multigrid: "<<mg0->device_status()<<endl;
    if(p0->mpirank==0 && p0->N15==1 && p0->M10>1 && !mg0->on_device())
    {
        if(mg0->agglomerated())
        cout<<"CFD AMR: level-0 multigrid: coarse-grid agglomeration, coarsest grid "<<mg0->agglomerated_cells()
            <<" cells, "<<mg0->agglomeration_info()<<endl;
        else
        cout<<"CFD AMR: level-0 multigrid: coarse-grid agglomeration (N 15) not used"
            <<((p0->periodic1>0 || p0->periodic2>0) ? " with periodic boundaries" : ": it could not be set up")<<endl;
    }
    }

    // the joint multigrids of the levels (the patches of a rank next to each other), then the overlap
    // of the patch multigrids (several ranks, periodic, G 40: the patches not in a joint multigrid;
    // G 40 has no joint multigrids)
    pr_level_mg_setup();
    pr_overlap();
    {
        int any = 0;
        for(int id=0; id<npat; ++id)
        for(int d=0; d<3; ++d)
        if(CP(id)->olo[d]>0 || CP(id)->ohi[d]>0)
        any = 1;
        for(const cfd_amr_lmg &M : lmg)
        if(!M.ovm.empty())
        any = 1;
        MPI_Allreduce(MPI_IN_PLACE,&any,1,MPI_INT,MPI_MAX,reef3d_comm());
        pr_ovl = (any>0);
    }

    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        bool same = true;
        for(int d=0; d<3; ++d)
        if(c->mlo[d]!=c->olo[d] || c->mhi[d]!=c->ohi[d])
        same = false;
        if(c->mg!=nullptr && same)
        continue;
        delete c->mg;
        for(int d=0; d<3; ++d)
        {
            c->mlo[d] = c->olo[d];
            c->mhi[d] = c->ohi[d];
        }
        const int nx = pp->knox+c->olo[0]+c->ohi[0], ny = pp->knoy+c->olo[1]+c->ohi[1], nz = pp->knoz+c->olo[2]+c->ohi[2];
        // the cell widths of the box with one cell beyond it (the array of the patch: its margin,
        // the last width repeated beyond)
        auto widths = [&](const double *DN, int n, int lo, int nb) -> vector<double>
        {
            vector<double> w(nb+2);
            for(int b=0; b<nb+2; ++b)
            {
                const int i = MIN(MAX(b-1-lo,-marge),n+marge-1);
                w[b] = DN[i+marge];
            }
            return w;
        };
        const vector<double> wx = widths(pp->DXN,pp->knox,c->olo[0],nx), wy = widths(pp->DYN,pp->knoy,c->olo[1],ny);
        c->mg = new reefmg_core;
        c->mg->set_precision(pp->N14==32 ? 32 : 64);
        c->mg->set_fine_operator(&pr_fineop_none);
        c->mg->set_part_cells(true);
        // (a patch over the whole length of a periodic direction: periodic there)
        if(!c->mg->setup(MPI_COMM_SELF,nx,ny,nz,nx,ny,0,wx.data(),wy.data(),pr_wrap(id,0),pr_wrap(id,1)))
        cout<<"CFD AMR: patch multigrid "<<c->mg->err()<<endl;
    }
    if(pr_ovl)
    for(int id=0; id<npat; ++id)
    if(CP(id)->kc7.empty())
    for(int m=0; m<7; ++m)
    {
        CP(id)->kc7.push_back(new field4(CP(id)->pp));
        ckpt_registry::set_local(CP(id)->kc7.back()->V);
    }

    l0a.clear();
    l0f.clear();
    {
        const sc_level &L = mg0->fine();
        for(int i=0; i<p0->knox; ++i)
        for(int j=0; j<p0->knoy; ++j)
        for(int k=0; k<p0->knoz; ++k)
        if(row0[cell_index(p0,i,j,k)]>=0)
        {
            l0a.push_back(L.idx(i,j,k));
            l0f.push_back(cell_index(p0,i,j,k));
        }
    }
}

// The joint multigrids of the levels: the patches of a level on this rank that touch each other
// (a component) get one multigrid over the bounding box of the component (the cells of the level
// index space; the cells outside the patches identity rows), so the couplings between the patches
// stay in the preconditioner.  With a patch-local V-cycle on each patch the preconditioner was a
// block Jacobi over the patches: many small patches of an adaptive level took 30+ iterations in the
// level projections of G 7 1 and 50-90 in the synchronisation.  A component whose box is more than
// four times its cells keeps the patch-local V-cycles.  The cell widths of the box from the patches
// (those of level 0 refined where no patch has the column).
void cfd_amr::pr_level_mg_setup()
{
    for(cfd_amr_lmg &M : lmg)
    delete M.mg;
    lmg.clear();
    lmg_of.assign(P.size(),-1);

    // G 40: the patch multigrids with their overlap instead
    if(place)
    return;

    for(int l=1; l<=maxlev; ++l)
    {
        // the patches of the level on this rank next to each other (sharing a face): together
        vector<int> up(P.size());
        for(int id : lev[l])
        up[id] = id;
        std::function<int(int)> root = [&](int g) { while(up[g]!=g) { up[g] = up[up[g]]; g = up[g]; } return g; };
        // (and across a periodic edge: the shift of b against a, +-1 length of the level)
        struct jn { int a, b, d, s; };
        vector<jn> join;
        for(int a : lev[l])
        for(int b : lev[l])
        {
            if(b<=a)
            continue;
            const r3patch *A = P[a], *B = P[b];
            for(int d=0; d<3; ++d)
            {
                int sft = 0;
                if(A->hi[d]+1==B->lo[d] || B->hi[d]+1==A->lo[d])
                sft = 0;
                else if(d<2 && per[d] && A->hi[d]==gn(l,d)-1 && B->lo[d]==0)
                sft = 1;
                else if(d<2 && per[d] && B->hi[d]==gn(l,d)-1 && A->lo[d]==0)
                sft = -1;
                else
                continue;
                bool ov = true;
                for(int e=0; e<3; ++e)
                if(e!=d && (A->lo[e]>B->hi[e] || B->lo[e]>A->hi[e]))
                ov = false;
                if(ov)
                {
                    up[root(a)] = root(b);
                    join.push_back({a,b,d,sft});
                }
            }
        }
        std::map<int,vector<int>> groups;
        for(int id : lev[l])
        groups[root(id)].push_back(id);

        for(auto &G : groups)
        {
            if(G.second.size()<2)
            continue;

            cfd_amr_lmg M;
            M.ids = G.second;

            // the positions: the patches joined across a periodic edge shifted by the length of
            // the level, so the box is contiguous; a group around the whole length (the shifts do not
            // agree) or with a patch over it: the box over the whole length, periodic
            std::map<int,vector<int>> shift;
            for(int id : M.ids)
            for(int d=0; d<2; ++d)
            if(per[d] && P[id]->lo[d]==0 && P[id]->hi[d]==gn(l,d)-1)
            M.wrap[d] = true;
            for(int pass=0; pass<2; ++pass)
            {
                shift.clear();
                shift[M.ids[0]] = vector<int>(3,0);
                bool grown = true, clash = false;
                while(grown)
                {
                    grown = false;
                    for(const jn &J : join)
                    {
                        const bool ha = shift.count(J.a)>0, hb = shift.count(J.b)>0;
                        if(ha==hb && !ha)
                        continue;
                        const int L = M.wrap[J.d] ? 0 : J.s*gn(l,J.d);
                        if(ha && hb)
                        {
                            if(shift[J.b][J.d]!=shift[J.a][J.d]+L)
                            {
                                clash = true;
                                M.wrap[J.d] = true;
                            }
                            continue;
                        }
                        if(ha)
                        {
                            shift[J.b] = shift[J.a];
                            shift[J.b][J.d] += L;
                        }
                        else
                        {
                            shift[J.a] = shift[J.b];
                            shift[J.a][J.d] -= L;
                        }
                        grown = true;
                    }
                }
                if(!clash)
                break;
            }

            int hi[3];
            size_t ncell = 0;
            for(int d=0; d<3; ++d)
            {
                M.lo[d] = std::numeric_limits<int>::max();
                hi[d] = std::numeric_limits<int>::min();
            }
            for(int id : M.ids)
            {
                ncell += (size_t)P[id]->n[0]*P[id]->n[1]*P[id]->n[2];
                for(int d=0; d<3; ++d)
                {
                    M.lo[d] = MIN(M.lo[d],P[id]->lo[d]+shift[id][d]);
                    hi[d] = MAX(hi[d],P[id]->hi[d]+shift[id][d]);
                }
            }
            for(int d=0; d<3; ++d)
            {
                if(M.wrap[d])
                {
                    M.lo[d] = 0;
                    hi[d] = gn(l,d)-1;
                }
                M.n[d] = hi[d]-M.lo[d]+1;
            }
            for(int id : M.ids)
            {
                M.off[id] = vector<int>(3);
                for(int d=0; d<3; ++d)
                M.off[id][d] = P[id]->lo[d]+shift[id][d]-M.lo[d];
            }

            // a box mostly outside the patches (a long thin component): the patch-local V-cycles
            if((size_t)M.n[0]*M.n[1]*M.n[2] > 4*ncell)
            continue;

            // the overlap (pr_ras): the overlap cells (the margin of a member next to a patch of
            // another rank, OV cells deep across a side); the box grows to hold them
            struct ovc { int id, qq, b[3]; };
            vector<ovc> ovl;
            if(pr_ras())
            {
                const int OV = 3;
                for(int id : M.ids)
                {
                    cfd_amr_patch *c = CP(id);
                    lexer *pp = c->pp;
                    const int nn[3] = {pp->knox,pp->knoy,pp->knoz};
                    for(int i=-OV; i<nn[0]+OV; ++i)
                    for(int j=-OV; j<nn[1]+OV; ++j)
                    for(int k=-OV; k<nn[2]+OV; ++k)
                    {
                        const int q[3] = {i,j,k};
                        int out = 0;
                        for(int d=0; d<3; ++d)
                        if(q[d]<0 || q[d]>=nn[d])
                        ++out;
                        if(out!=1)
                        continue;
                        bool skip = false;
                        for(int d=0; d<3; ++d)
                        if((q[d]<0 || q[d]>=nn[d]) && (rr[d]!=2 || pr_wrap(id,d) || M.wrap[d]))
                        skip = true;
                        const int qq = cell_index(pp,i,j,k);
                        if(skip || c->mkind[qq]!=2 || pp->flag4[qq]<=0)
                        continue;
                        ovc v;
                        v.id = id;
                        v.qq = qq;
                        for(int d=0; d<3; ++d)
                        v.b[d] = M.o(id,d)+q[d];
                        ovl.push_back(v);
                    }
                }
                int glo[3] = {0,0,0}, ghi[3];
                for(int d=0; d<3; ++d)
                ghi[d] = M.n[d]-1;
                for(const ovc &v : ovl)
                for(int d=0; d<3; ++d)
                {
                    glo[d] = MIN(glo[d],v.b[d]);
                    ghi[d] = MAX(ghi[d],v.b[d]);
                }
                for(int d=0; d<3; ++d)
                {
                    M.lo[d] += glo[d];
                    M.n[d] = ghi[d]-glo[d]+1;
                    for(int id : M.ids)
                    M.off[id][d] -= glo[d];
                    for(ovc &v : ovl)
                    v.b[d] -= glo[d];
                }
            }

            // the multigrid is 2D in x, y with full columns in z: the box layout of sc_level
            M.own.assign((size_t)M.n[0]*M.n[1]*M.n[2],-1);
            auto bix = [&](int i, int j, int k) { return ((size_t)i*M.n[1] + j)*M.n[2] + k; };
            vector<double> wx(M.n[0]+2,-1.0), wy(M.n[1]+2,-1.0);
            for(int id : M.ids)
            {
                r3patch *c = P[id];
                lexer *pp = c->pp;
                for(int i=0; i<c->n[0]; ++i)
                for(int j=0; j<c->n[1]; ++j)
                for(int k=0; k<c->n[2]; ++k)
                M.own[bix(M.o(id,0)+i,M.o(id,1)+j,M.o(id,2)+k)] = id;
                for(int i=-1; i<=c->n[0]; ++i)
                {
                    const int b = M.o(id,0)+i;
                    if(b>=-1 && b<=M.n[0] && (wx[b+1]<0.0 || (i>=0 && i<c->n[0])))
                    wx[b+1] = pp->DXN[i+marge];
                }
                for(int j=-1; j<=c->n[1]; ++j)
                {
                    const int b = M.o(id,1)+j;
                    if(b>=-1 && b<=M.n[1] && (wy[b+1]<0.0 || (j>=0 && j<c->n[1])))
                    wy[b+1] = pp->DYN[j+marge];
                }
            }
            if(!ovl.empty())
            {
                M.ovm.assign(M.own.size(),-1);
                M.ovq.assign(M.own.size(),-1);
                for(const ovc &v : ovl)
                {
                    const size_t b = bix(v.b[0],v.b[1],v.b[2]);
                    if(M.own[b]!=-1)
                    continue;
                    M.own[b] = -2;
                    M.ovm[b] = v.id;
                    M.ovq[b] = v.qq;
                }
            }

            // the columns of no patch: the width of level 0 refined
            double f = 1.0, fy = 1.0;
            for(int m=0; m<l; ++m)
            {
                f /= rr[0];
                fy /= rr[1];
            }
            for(int b=-1; b<=M.n[0]; ++b)
            if(wx[b+1]<0.0)
            {
                const int I = (int)std::floor(double(M.lo[0]+b)*f) - org[0];
                wx[b+1] = p0->DXN[MIN(MAX(I,-1),p0->knox)+marge]*f;
            }
            for(int b=-1; b<=M.n[1]; ++b)
            if(wy[b+1]<0.0)
            {
                const int J = (int)std::floor(double(M.lo[1]+b)*fy) - org[1];
                wy[b+1] = p0->DYN[MIN(MAX(J,-1),p0->knoy)+marge]*fy;
            }

            M.mg = new reefmg_core;
            M.mg->set_precision(p0->N14==32 ? 32 : 64);
            M.mg->set_fine_operator(&pr_fineop_none);
            M.mg->set_part_cells(true);
            if(!M.mg->setup(MPI_COMM_SELF,M.n[0],M.n[1],M.n[2],M.n[0],M.n[1],0,wx.data(),wy.data(),M.wrap[0],M.wrap[1]))
            {
                cout<<"CFD AMR: level multigrid "<<M.mg->err()<<" (level "<<l<<"), the patch-local ones"<<endl;
                delete M.mg;
                continue;
            }
            for(int id : M.ids)
            lmg_of[id] = (int)lmg.size();
            lmg.push_back(std::move(M));
        }
    }
}

// the coefficients of the level multigrid from the rows of the patches (pr_level: the couplings
// across the patch edges to the coarser level on the diagonal): a coupling to a cell of another
// patch of the level on this rank stays, the others (another rank, the boundary) are dropped as in
// the patch-local multigrids
void cfd_amr::pr_level_mg_fill(int m)
{
    cfd_amr_lmg &M = lmg[m];
    sc_level &L = M.mg->fine();
    pr_clear(L);
    auto bix = [&](int i, int j, int k) { return ((size_t)i*M.n[1] + j)*M.n[2] + k; };

    for(int i=0; i<M.n[0]; ++i)
    for(int j=0; j<M.n[1]; ++j)
    for(int k=0; k<M.n[2]; ++k)
    pr_coef(M.mg,L,L.idx(i,j,k),1.0,0.0,0.0,0.0,0.0,0.0,0.0);

    for(int id : M.ids)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        const matrix_diag &A = c->a->M;
        const int o[3] = {M.o(id,0), M.o(id,1), M.o(id,2)};
        // the neighbour at side dir of direction d of patch cell (i,j,k): in the patch, or a cell
        // of another patch of the level with a row
        auto nb = [&](int i, int j, int k, int d, int dir) -> bool
        {
            int q[3] = {i,j,k};
            q[d] += dir;
            if(q[d]>=0 && q[d]<pp->knox*(d==0) + pp->knoy*(d==1) + pp->knoz*(d==2))
            return true;
            int b[3] = {q[0]+o[0],q[1]+o[1],q[2]+o[2]};
            if(M.wrap[d])
            b[d] = (b[d]+M.n[d])%M.n[d];
            if(b[d]<0 || b[d]>=M.n[d])
            return false;
            const int g = M.own[bix(b[0],b[1],b[2])];
            if(g==-2)
            return true;
            if(g<0 || g==id)
            return false;
            cfd_amr_patch *e = CP(g);
            const int qi = b[0]-M.o(g,0), qj = b[1]-M.o(g,1), qk = b[2]-M.o(g,2);
            return e->row[cell_index(e->pp,qi,qj,qk)]>=0;
        };

        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        for(int k=0; k<pp->knoz; ++k)
        {
            const long q = L.idx(i+o[0],j+o[1],k+o[2]);
            const int r = c->row[cell_index(pp,i,j,k)];
            if(r<0)
            continue;
            pr_coef(M.mg,L,q,A.p[r]*(1.0+1.0e-6),
                    nb(i,j,k,0,1) ? A.n[r] : 0.0, nb(i,j,k,0,-1) ? A.s[r] : 0.0,
                    nb(i,j,k,1,1) ? A.w[r] : 0.0, nb(i,j,k,1,-1) ? A.e[r] : 0.0,
                    nb(i,j,k,2,1) ? A.t[r] : 0.0, nb(i,j,k,2,-1) ? A.b[r] : 0.0);
            L.act[q] = 1;
        }
    }
    pr_level_mg_ovrows(m,1.0+1.0e-6);
    M.mg->coarsen();
}

// the overlap (pr_ras): the rows of the overlap cells of a joint multigrid (the rows of the
// patches of the other rank there, from the kc7 fields of the members), the couplings to cells of
// the box with a row
void cfd_amr::pr_level_mg_ovrows(int m, double dshift)
{
    cfd_amr_lmg &M = lmg[m];
    if(M.ovm.empty())
    return;
    sc_level &L = M.mg->fine();
    auto bix = [&](int i, int j, int k) { return ((size_t)i*M.n[1] + j)*M.n[2] + k; };
    auto has_row = [&](int i, int j, int k) -> bool
    {
        int b[3] = {i,j,k};
        for(int d=0; d<3; ++d)
        {
            if(M.wrap[d])
            b[d] = (b[d]+M.n[d])%M.n[d];
            if(b[d]<0 || b[d]>=M.n[d])
            return false;
        }
        const int g = M.own[bix(b[0],b[1],b[2])];
        if(g==-2)
        return true;
        if(g<0)
        return false;
        cfd_amr_patch *e = CP(g);
        return e->row[cell_index(e->pp,b[0]-M.o(g,0),b[1]-M.o(g,1),b[2]-M.o(g,2))]>=0;
    };
    for(int i=0; i<M.n[0]; ++i)
    for(int j=0; j<M.n[1]; ++j)
    for(int k=0; k<M.n[2]; ++k)
    {
        const size_t b = bix(i,j,k);
        if(M.own[b]!=-2)
        continue;
        cfd_amr_patch *c = CP(M.ovm[b]);
        const int qq = M.ovq[b];
        double cc[7];
        for(int n=0; n<7; ++n)
        cc[n] = c->kc7[n]->V[qq];
        if(cc[0]==0.0)
        continue;
        const long q = L.idx(i,j,k);
        pr_coef(M.mg,L,q,cc[0]*dshift,
                has_row(i+1,j,k) ? cc[1] : 0.0, has_row(i-1,j,k) ? cc[2] : 0.0,
                has_row(i,j+1,k) ? cc[3] : 0.0, has_row(i,j-1,k) ? cc[4] : 0.0,
                has_row(i,j,k+1) ? cc[5] : 0.0, has_row(i,j,k-1) ? cc[6] : 0.0);
        L.act[q] = 1;
    }
}

// the level multigrid of the composite projection (pr_matrix): the rows of the patch multigrids
// (the couplings across the patch edges on the diagonal, those of a coarse cell next to a finer
// patch as there), the couplings between the patches of the level on this rank added
void cfd_amr::pr_level_mg_fill_comp(int m)
{
    cfd_amr_lmg &M = lmg[m];
    reefmg_core *U = M.mg;
    sc_level &L = U->fine();
    pr_clear(L);
    const bool f32 = U->precision()==32;
    auto bix = [&](int i, int j, int k) { return ((size_t)i*M.n[1] + j)*M.n[2] + k; };

    for(int i=0; i<M.n[0]; ++i)
    for(int j=0; j<M.n[1]; ++j)
    for(int k=0; k<M.n[2]; ++k)
    pr_coef(U,L,L.idx(i,j,k),1.0,0.0,0.0,0.0,0.0,0.0,0.0);

    for(int id : M.ids)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        const matrix_diag &A = c->a->M;
        const sc_level &S = c->mg->fine();
        const int o[3] = {M.o(id,0), M.o(id,1), M.o(id,2)};
        const int nn[3] = {pp->knox,pp->knoy,pp->knoz};
        auto sib = [&](int i, int j, int k, int d, int dir) -> bool
        {
            int q[3] = {i,j,k};
            q[d] += dir;
            if(q[d]>=0 && q[d]<nn[d])
            return false;
            int b[3] = {q[0]+o[0],q[1]+o[1],q[2]+o[2]};
            if(M.wrap[d])
            b[d] = (b[d]+M.n[d])%M.n[d];
            if(b[d]<0 || b[d]>=M.n[d])
            return false;
            const int g = M.own[bix(b[0],b[1],b[2])];
            if(g==-2)
            return true;
            if(g<0 || g==id)
            return false;
            cfd_amr_patch *e = CP(g);
            return e->row[cell_index(e->pp,b[0]-M.o(g,0),b[1]-M.o(g,1),b[2]-M.o(g,2))]>=0;
        };

        for(int i=0; i<nn[0]; ++i)
        for(int j=0; j<nn[1]; ++j)
        for(int k=0; k<nn[2]; ++k)
        {
            const long q = L.idx(i+o[0],j+o[1],k+o[2]), s = S.idx(i,j,k);
            double cc[7];
            if(f32)
            {
                cc[0]=S.pf[s]; cc[1]=S.nf[s]; cc[2]=S.sf[s]; cc[3]=S.wf[s]; cc[4]=S.ef[s]; cc[5]=S.tf[s]; cc[6]=S.bf[s];
            }
            else
            {
                cc[0]=S.p[s]; cc[1]=S.n[s]; cc[2]=S.s[s]; cc[3]=S.w[s]; cc[4]=S.e[s]; cc[5]=S.t[s]; cc[6]=S.b[s];
            }
            const int r = c->row[cell_index(pp,i,j,k)];
            if(r>=0)
            {
                if(sib(i,j,k,0,1))  cc[1] = A.n[r];
                if(sib(i,j,k,0,-1)) cc[2] = A.s[r];
                if(sib(i,j,k,1,1))  cc[3] = A.w[r];
                if(sib(i,j,k,1,-1)) cc[4] = A.e[r];
                if(sib(i,j,k,2,1))  cc[5] = A.t[r];
                if(sib(i,j,k,2,-1)) cc[6] = A.b[r];
            }
            pr_coef(U,L,q,cc[0],cc[1],cc[2],cc[3],cc[4],cc[5],cc[6]);
            L.act[q] = S.act[s];
        }
    }
    pr_level_mg_ovrows(m,1.0);
    U->coarsen();
}

// one V-cycle of the level multigrid of level l on the right-hand side kr of its patches, added
// to z
void cfd_amr::pr_level_vcycle(int m, int kr, int kz, int kc)
{
    const double t0 = MPI_Wtime();
    cfd_amr_lmg &M = lmg[m];
    sc_level &L = M.mg->fine();
    std::fill(L.u.begin(),L.u.end(),0.0);
    std::fill(L.f.begin(),L.f.end(),0.0);
    for(int g : M.ids)
    {
        cfd_amr_patch *c = CP(g);
        lexer *pp = c->pp;
        const double *t = pvec(g,kr);
        const int o[3] = {M.o(g,0), M.o(g,1), M.o(g,2)};
        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        for(int k=0; k<pp->knoz; ++k)
        {
            const int qq = cell_index(pp,i,j,k);
            if(c->row[qq]>=0)
            L.f[L.idx(i+o[0],j+o[1],k+o[2])] = t[qq];
        }
    }
    // (periodic: the right-hand side in the overlap, filled into the margins of the members)
    if(!M.ovm.empty())
    for(size_t b=0; b<M.own.size(); ++b)
    if(M.own[b]==-2)
    {
        const int i = (int)(b/((size_t)M.n[1]*M.n[2])), j = (int)((b/M.n[2])%M.n[1]), k = (int)(b%M.n[2]);
        L.f[L.idx(i,j,k)] = pvec(M.ovm[b],kr)[M.ovq[b]];
    }
    M.mg->vcycle(0,2,2);
    for(int g : M.ids)
    {
        cfd_amr_patch *c = CP(g);
        lexer *pp = c->pp;
        double *z = pvec(g,kz);
        double *cc = (kc>=0) ? pvec(g,kc) : nullptr;
        const int o[3] = {M.o(g,0), M.o(g,1), M.o(g,2)};
        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        for(int k=0; k<pp->knoz; ++k)
        {
            const int qq = cell_index(pp,i,j,k);
            if(c->row[qq]<0)
            continue;
            const double u = L.u[L.idx(i+o[0],j+o[1],k+o[2])];
            z[qq] += u;
            if(cc)
            cc[qq] += u;
        }
    }
    tp[0] += MPI_Wtime()-t0;
}

void cfd_amr::pr_level_solve(int l, int kr, int kz, int kc)
{
    PRS ps_(prc,PR_LCYCLE);
    // the overlap (pr_ras): the right-hand side in the overlap of the patch multigrids (the patches next
    // to them)
    if(pr_ovl)
    {
        PRS po_(prc,PR_OVFILL);
        fill_cells(l,1,[this,kr](int,int g) -> double* { return pvec(g,kr); },true);
    }
    for(int m=0; m<(int)lmg.size(); ++m)
    if(P[lmg[m].ids[0]]->lev==l)
    pr_level_vcycle(m,kr,kz,kc);
    for(int id : lev[l])
    if(lmg_of[id]<0)
    pr_patch_solve(id,kr,kz,kc);
}

// the coarse value at the position of the fine cell of a face at a patch edge: from the coarse cell
// and its leaf neighbours in the transverse directions (pr_weights)
void cfd_amr::pr_stencils()
{
    // D 1 2: the open fractions of the faces (the cells of the solids below)
    pr_apertures();
    const bool walls = p0->D1==2 && (p0->solidread>0 || p0->topoforcing>0);

    for(cfd_amr_cf &F : cf)
    {
        const int lc = CP(F.pid)->lev-1;
        lexer *qc = glex(F.gc);
        int og[3];
        goff(F.gc,og);

        // (past a periodic edge: the cell at the other end; on level 0 of one rank its own index)
        auto leaf = [&](int *cl) -> bool
        {
            const int G[3] = {cl[0]+og[0],cl[1]+og[1],cl[2]+og[2]};
            int Gw[3];
            if(!wrap(lc,G,Gw))
            return false;
            if(lc>0 && !refined(lc,Gw))
            return false;
            if(covered(lc,Gw))
            return false;
            if(Gw[0]!=G[0] || Gw[1]!=G[1] || Gw[2]!=G[2])
            {
                int Lw[3];
                if(lc>0 || F.gc!=-1)
                return false;
                if(wrap_local0(G,Lw))
                for(int d=0; d<3; ++d)
                cl[d] = Lw[d];
            }
            if(cl[0]<-1 || cl[0]>qc->knox || cl[1]<-1 || cl[1]>qc->knoy || cl[2]<-1 || cl[2]>qc->knoz)
            return false;
            return qc->flag4[cell_index(qc,cl[0],cl[1],cl[2])]>0;
        };

        for(int t=0; t<3; ++t)
        {
            F.tq[t][0] = F.tq[t][1] = -1;
            F.tdel[t] = 0.0;
            if(t==F.d || rr[t]!=2)
            continue;
            F.tdel[t] = (F.o[t]==0) ? -0.25 : 0.25;
            int cm[3] = {F.ci[0],F.ci[1],F.ci[2]}, cp[3] = {F.ci[0],F.ci[1],F.ci[2]};
            cm[t] -= 1;
            cp[t] += 1;
            // D 1 2: not a cell of a solid (all faces closed: its pressure is not one of the flow,
            // and the coarse value at the height of a fine cell next to the surface of a solid took
            // it: an air flow of 4e-3 m/s over a block under a patch edge in still water), and not
            // a cell behind a closed face
            auto fluid = [&](int *cl, int dir) -> bool
            {
                if(!walls)
                return true;
                int e[3] = {0,0,0};
                e[t] = dir;
                fdm *fc = gfd(F.gc);
                return !solid_cell_closed(qc,fc,cl[0],cl[1],cl[2]) && !solid_face_closed(qc,fc,F.ci[0],F.ci[1],F.ci[2],e[0],e[1],e[2]);
            };
            if(leaf(cm) && fluid(cm,-1))
            F.tq[t][0] = cell_index(qc,cm[0],cm[1],cm[2]);
            if(leaf(cp) && fluid(cp,1))
            F.tq[t][1] = cell_index(qc,cp[0],cp[1],cp[2]);
        }
    }
}

namespace
{
// the porosity factor CPOR n of the pressure gradient (and of every momentum source) at a face of
// porosity n (B 200 1; looping.h, pjm_corr): 1 in open flow
inline double porfac(const lexer *p, double n)
{
    return (n<1.0 ? 1.0/(1.0 + p->B260*(p->B266==1 ? (1.0-n)/n : 1.0)) : 1.0)*n;
}

// R(phi) = int_0^phi rho ds with the density of the smoothed level set (half width e)
inline double rint(double phi, double e, double row, double roa)
{
    auto I = [&](double x) -> double
    {
        if(x>=e) return x;
        if(x<=-e) return 0.0;
        return 0.5*((x+e) + (x*x-e*e)/(2.0*e) - (e/(PI*PI))*(cos(PI*x/e)+1.0));
    };
    return roa*phi + (row-roa)*(I(phi)-I(0.0));
}

// int rho ds between two points at the distance ds with the level set phi1, phi2 (linear between)
inline double rmass(double phi1, double phi2, double ds, double e, double row, double roa)
{
    if(fabs(phi2-phi1)>1.0e-6*fabs(ds))
    return ds*(rint(phi2,e,row,roa)-rint(phi1,e,row,roa))/(phi2-phi1);
    const double H = heaviside(0.5*(phi1+phi2),e);
    return ds*(row*H + roa*(1.0-H));
}
}

// the weights of the coarse value at the position of the fine cell, for the stage: linear in the
// transverse directions in the density-weighted distance (the acceleration (dp/ds)/rho is taken
// constant between the cells, not dp/ds): at a free surface across a patch edge, the hydrostatic
// pressure and the pressure correction keep their kink, the faces in the air no spurious gradient.
// G 8 1: the mass from the coarse centre to the height of the fine cell with the level set of the
// coarse column there (linear between the coarse cells), the column of the mass between the coarse
// cells it is divided by, so the weights are those of the coarse column. G 8 0: the level set of
// the fine cell at the end of that line. Where the fine cell lies closer to the free surface than
// the coarse column (in the air next to a free surface along the patch edge), its density in the
// interface width of the coarse grid made the weights grow to 3 and more against 0.125 for linear
// interpolation: the coarse pressure and its correction were extrapolated onto the fine faces, the
// faces of the patch edge oscillated in the air, and the oscillation moved the fine level set
// further towards the free surface (2D weir, validation CFD AMR speed/06)
void cfd_amr::pr_weights()
{
    // face density of the fine face (the level set of the fine cell and of the cell across)
    for(cfd_amr_cf &F : cf)
    {
        cfd_amr_patch *c = CP(F.pid);
        int o[3] = {0,0,0};
        o[F.d] = F.dir;
        double w = interface_width_face(c->pp,c->a->phi,F.fi[0],F.fi[1],F.fi[2],o[0],o[1],o[2]);

        // G 9: the face lies between a fine and a coarse cell, and the pressure across it is that
        // of the coarse cell, which belongs to the density in the interface width of the coarse
        // grid. With the width of the fine grid alone (G 9 0) the face is air where the coarse
        // cell is still inside its band: a pressure difference of a mixture on a face of air,
        // 10 m/s in a step at the edge of a patch (2D weir, validation CFD AMR speed/17).
        // 1: the mean of the fine and the coarse width, 2: the coarse width
        if(p0->G9>0)
        {
            const double wc = interface_width(glex(F.gc),gfd(F.gc)->phi,F.ci[0],F.ci[1],F.ci[2]);
            // Not next to a solid or the bed (the coarse cell within two of its cells of the
            // surface): there the faces of the patch edge lie in gaps and corners, and a face in
            // the air that carries the density of a mixture holds the air back that has to come
            // in for the water to leave.  A level-2 box ending 15 mm behind a cap beam under a
            // closed deck (D 32 1), water hanging in the bay behind it: the water stayed in the
            // corner of the beam and the deck, the air came in under the beam at 25 m/s with
            // -10 kPa (11 m/s and -0.8 kPa with G 9 0), the water under the beam rose into the
            // jet, and with the compressible air (W 32 2) 500 m/s after 0.5 s
            // (Regression: cfd_2d_deck_hanging_water_amr)
            fdm *ac = gfd(F.gc);
            lexer *qc = glex(F.gc);
            double hc = MAX(qc->DXN[F.ci[0]+marge],qc->DZN[F.ci[2]+marge]);
            if(qc->j_dir==1)
            hc = MAX(hc,qc->DYN[F.ci[1]+marge]);
            const bool wall = (p0->solidread>0 && ac->solid(F.ci[0],F.ci[1],F.ci[2])<2.0*hc)
                           || (p0->topoforcing>0 && ac->topo(F.ci[0],F.ci[1],F.ci[2])<2.0*hc);
            if(!wall)
            w = p0->G9==1 ? 0.5*(w+wc) : wc;
        }
        const double H = heaviside(0.5*(c->a->phi.V[F.qf] + c->a->phi.V[F.qm]),w);
        F.rof = rmix(c->pp,H,0.5*(sval(F.pid,F.qf) + sval(F.pid,F.qm)));
        F.rog = F.rof;      // the density of the face without the porosity factor (G 17)

        // porous structures: the face density divided by the porosity factor of the face (all
        // the fluxes of the face, kf, kc and the corrections, carry it as pjm_corr / poisson_pcorr)
        F.rof /= porfac(c->pp,0.5*(c->a->porosity.V[F.qm] + c->a->porosity.V[F.qf]));
    }

    for(cfd_amr_cf &F : cf)
    {
        lexer *qc = glex(F.gc);
        fdm *ac = gfd(F.gc);
        const double e = interface_band(qc), row = qc->W1, roa = qc->W3;
        const double *dn[3] = {qc->DXN,qc->DYN,qc->DZN};
        const double phC = ac->phi.V[F.qc];
        const double phf = CP(F.pid)->a->phi.V[F.qf];

        F.ns = 1;
        F.sg[0] = F.gc;
        F.sq[0] = F.qc;
        F.sw[0] = 1.0;
        for(int e=0; e<3; ++e)
        F.sc[0][e] = F.ci[e];

        auto put = [&](int q, double w, int t, int off)
        {
            F.sg[F.ns] = F.gc; F.sq[F.ns] = q; F.sw[F.ns] = w;
            for(int e=0; e<3; ++e)
            F.sc[F.ns][e] = F.ci[e];
            F.sc[F.ns][t] += off;
            ++F.ns;
        };

        // (the direct forcing of the solids and the bed)
        const bool on_wall = p0->D1!=2 && p0->G505==0 && ((p0->solidread>0 && ac->solid(F.ci[0],F.ci[1],F.ci[2])<1.0e-9)
                                                       || (p0->topoforcing>0 && ac->topo(F.ci[0],F.ci[1],F.ci[2])<1.0e-9));

        for(int t=0; t<3; ++t)
        {
            if(F.tdel[t]==0.0)
            continue;
            const double h = dn[t][F.ci[t]+marge];
            int qm = F.tq[t][0], qp = F.tq[t][1];

            // D 32: not across a face of the coarse cell closed in a solid (the pressure behind it
            // is that of another side of the solid, or that of a closed cell, which the projection
            // never corrects): one-sided, or the value of the coarse cell alone.  With it the fine
            // faces of a patch edge next to a solid took coarse values that differed by a few Pa
            // from face to face, in the air a flow in and out of the patch (a level-2 box ending
            // across a pile, D 32 2: 2.7 m/s after two steps of still water)
            if(p0->D32>0)
            {
                const bool A = d32_inside(F.gc,F.ci);
                for(int sd=-1; sd<=1; sd+=2)
                {
                    if((sd<0 ? qm : qp)<0)
                    continue;
                    int cn[3] = {F.ci[0],F.ci[1],F.ci[2]};
                    cn[t] += sd;
                    const bool B = d32_inside(F.gc,cn);
                    if((p0->D32==1) ? (A && B) : (A || B))
                    (sd<0 ? qm : qp) = -1;
                }
            }
            // The direct forcing (D 32 0, 1): not a cell in a solid or the bed for a coarse cell in
            // the fluid (D 32 1 above keeps it: its face is open).  The pressure in a solid is not that
            // of the fluid column (the forcing holds its faces, the hydrostatic balance is not kept
            // there), and the coarse value at the height of a fine cell next to the surface took it:
            // in still water 1-2 mm/s in and out of the fine faces of a patch edge at the surface of
            // a body (in the air over a pile 0.007 Pa are 3 mm/s).
            if(p0->D32!=2 && p0->D1!=2 && p0->G505==0 && (p0->solidread>0 || p0->topoforcing>0))
            {
                if(!d32_inside(F.gc,F.ci))
                for(int sd=-1; sd<=1; sd+=2)
                {
                    if((sd<0 ? qm : qp)<0)
                    continue;
                    int cn[3] = {F.ci[0],F.ci[1],F.ci[2]};
                    cn[t] += sd;
                    if(d32_inside(F.gc,cn))
                    (sd<0 ? qm : qp) = -1;
                }
            }
            // A coarse cell with its centre in a wall or on it: its own pressure, without slopes.  Where the surface of a wall
            // runs through the centres of the coarse cells, the fine cells on one side of it are water.  The forcing takes the
            // velocity out of the coarse cell in every step and the projection puts it back, its pressure is not that of the
            // water next to it (8900 Pa between cells with 600 Pa): with the slopes the difference came into the velocities of
            // the fine faces.  In the culverts of a lock the velocity at the edge of the patches grew from 0.3 to 1.0 m/s
            // within 1.7 s, in a smaller lock an air jet at the wall (validation CFD Direct Forcing/18)
            if(on_wall)
            qm = qp = -1;
            double phs = phf;
            if(p0->G8==1)
            {
                if(qm>=0 && qp>=0)
                phs = phC + F.tdel[t]*0.5*(ac->phi.V[qp]-ac->phi.V[qm]);
                else if(qp>=0)
                phs = phC + F.tdel[t]*(ac->phi.V[qp]-phC);
                else if(qm>=0)
                phs = phC + F.tdel[t]*(phC-ac->phi.V[qm]);
            }
            const double mf = rmass(phC,phs,F.tdel[t]*h,e,row,roa);

            if(qm>=0 && qp>=0)
            {
                const double mm = rmass(ac->phi.V[qm],ac->phi.V[qp],2.0*h,e,row,roa);
                put(qp,mf/mm,t,1);
                put(qm,-mf/mm,t,-1);
            }
            else if(qp>=0)
            {
                const double mp = rmass(phC,ac->phi.V[qp],h,e,row,roa);
                put(qp,mf/mp,t,1);
                F.sw[0] -= mf/mp;
            }
            else if(qm>=0)
            {
                const double mm = rmass(phC,ac->phi.V[qm],-h,e,row,roa);
                put(qm,mf/mm,t,-1);
                F.sw[0] -= mf/mm;
            }
        }

        for(int m=0; m<F.ns; ++m)
        F.sh[m] = F.sw[m];
    }

    // F 41 1: p = 0 at the free surface by the ghost fluid method across the faces at the patch
    // edges, as pic_gfm_matrix / pic_gfm_grad within a grid.  The line from the fine cell to the
    // coarse value at its position (dist): the level set of the fine cell and the coarse level set
    // there (the weights of the coarse value, linear with the one density of the single phase).
    // A cell in the air has the row p = 0 (pic_gfm_matrix): its side of the face is left out
    const bool gfm = gfm_single(p0);
    for(cfd_amr_cf &F : cf)
    {
        F.gs = F.gf = 1.0;
        F.fw = F.cw = true;
        if(!gfm)
        continue;

        const double phf = CP(F.pid)->a->phi.V[F.qf];
        double phs = 0.0;
        for(int m=0; m<F.ns; ++m)
        phs += F.sw[m]*gfd(F.sg[m])->phi.V[F.sq[m]];

        // (F 66: a cell counts as water from the level of its grid, pic_gfm_water)
        const double wf = pic_gfm_wet_level(CP(F.pid)->pp), wc = pic_gfm_wet_level(glex(F.gc));
        F.fw = phf>=wf;
        F.cw = gfd(F.gc)->phi.V[F.qc]>=wc;

        // G 18: the coarse value at the position of the fine cell from the water only (where that
        // position lies in the water).  A neighbour in the air has the row p = 0; linear with it, the
        // value of a fine cell next to the surface was not hydrostatic, and still water moved in and
        // out of the patch there (0.06 m/s).  A neighbour in the air takes the ghost value of the
        // ghost fluid method of its grid, p of the coarse cell extrapolated to p = 0 at the surface;
        // a coarse cell in the air the value on the line from its neighbour in the water to the
        // surface.  Linear pressures are then exact
        if(p0->G18==1 && phs>=wc)
        {
            field &fc = gfd(F.gc)->phi;
            const double phC = fc.V[F.qc];
            if(phC>=wc)
            {
                for(int m=1; m<F.ns; ++m)
                {
                    const double phm = fc.V[F.sq[m]];
                    if(phm>=wc)
                    continue;
                    // x_m = x_C (1 - 1/theta)
                    F.sw[0] += F.sw[m]*(1.0 - 1.0/pic_gfm_theta(p0,phC,phm));
                    F.sw[m] = 0.0;
                }
            }
            else
            {
                // the coarse cell in the air: from the neighbour in the water with the largest level
                // set, along its direction (the other directions without slope)
                int mb = -1, tb = -1, sb = 0;
                for(int m=1; m<F.ns; ++m)
                {
                    const double phm = fc.V[F.sq[m]];
                    if(phm<wc || (mb>=0 && phm<=fc.V[F.sq[mb]]))
                    continue;
                    for(int t=0; t<3; ++t)
                    if(F.sc[m][t]!=F.ci[t])
                    {
                        tb = t;
                        sb = F.sc[m][t]-F.ci[t];
                    }
                    mb = m;
                }
                if(mb>=0 && tb>=0)
                {
                    // the line from the neighbour (at sb) to the surface (theta from it towards the
                    // coarse cell), at the offset tdel of the fine cell
                    const double a = F.tdel[tb]/double(sb);
                    const double wv = MAX(0.0,1.0 - (1.0-a)/pic_gfm_theta(p0,fc.V[F.sq[mb]],phC));
                    for(int m=0; m<F.ns; ++m)
                    F.sw[m] = 0.0;
                    F.sw[mb] = wv;
                }
            }
        }

        if(phf>=wf && phs>=wc)
        continue;
        if(phf>=wf)
        {
            F.gs = 0.0;
            F.gf = 1.0/pic_gfm_theta(p0,phf,phs);
        }
        else if(phs>=wc)
        {
            F.gs = 1.0/pic_gfm_theta(p0,phs,phf);
            F.gf = 0.0;
        }
        else
        F.gs = F.gf = 0.0;
    }
}

// The weight of the fluid above the coarse cell ci of grid gc on top of a patch, as the coarse grid has
// it (the face densities of its w equation, the interface width of its level) less the weight of the
// same column with the interface width wfine of the patch (the level set linear between the coarse
// centres, 8 points per face).  Up from the cell as long as the faces lie in the interface band of the
// coarse grid: zero with one phase at the top of the patch.
//
// The coarse cell above a patch holds the weight of the mixture of its level above it.  Where the free
// surface lies just below the top of a patch that is air for the patch (half the interface width), and
// the fine row below the top took the pressure of that mixture: under a surface that is not level a
// pressure gradient along the row, in the air (a sloshing surface through the top of a static band:
// 1.28 m/s against 0.30 m/s on one grid).  pr_hydro starts the coarse column of the patch with it, so
// both columns count from the air above the interface band
double cfd_amr::pr_above(int gc, const int *ci, double wfine, field &phi)
{
    lexer *q = glex(gc);
    const int m = q->margin;
    const int i = ci[0], j = ci[1];
    const double g = fabs(p0->W22);
    auto rho = [&](double ph, double e) { const double H = heaviside(ph,e); return q->W1*H + q->W3*(1.0-H); };

    double d = 0.0;
    for(int k=ci[2]; k<ci[2]+8 && k+1<=q->knoz+m-1; ++k)
    {
        const double a = phi(i,j,k), b = phi(i,j,k+1);
        const double w = interface_width_face(q,phi,i,j,k,0,0,1);
        if((a<-w && b<-w) || (a>w && b>w))
        break;
        if(q->flag4[cell_index(q,i,j,k)]<=0 || q->flag4[cell_index(q,i,j,k+1)]<=0)
        break;
        const double dz = q->DZP[k+marge];
        double wf = 0.0;
        for(int n=0; n<8; ++n)
        {
            const double s = (double(n)+0.5)/8.0;
            wf += rho(a + s*(b-a),wfine);
        }
        d += g*(rho(0.5*(a+b),w) - wf/8.0)*dz;
    }
    return d;
}

// The weight between the centre of the top cell (i,j,kt) of a patch and the centre of the coarse cell
// above it (dist apart), as the patch has it: its interface width, the level set of its column continued
// upwards with its slope, 8 points.
//
// pr_hydro took the density of the face of the patch edge for it, at the face one value with the mean of
// the interface widths of the two levels.  With the free surface just below the top of the patch that is
// a mixture where the patch has air (14.7 kg/m3 against 1.3, the surface 1 cm below the top), and the
// top row of the patch, in the air, stood under 1 Pa of it, changing along the row under a surface that
// is not level: 6 m/s2 on the air there
double cfd_amr::pr_between(lexer *pp, field &pf, int i, int j, int kt, double dist)
{
    const double g = fabs(p0->W22);
    const double w = interface_width(pp,pf,i,j,kt);
    const double slope = (pf(i,j,kt)-pf(i,j,kt-1))/pp->DZP[kt-1+marge];
    double r = 0.0;
    for(int n=0; n<8; ++n)
    {
        const double H = heaviside(pf(i,j,kt) + (double(n)+0.5)/8.0*dist*slope,w);
        r += pp->W1*H + pp->W3*(1.0-H);
    }
    return g*r/8.0*dist;
}

// the share of the weight of the fluid that the pressure carries, on the coarse cells under and around a patch
// (cfd_amr_carried.h).  Every window lies on one grid, on one side of the plane of a patch edge: across it the
// two levels weigh the smeared surface differently at rest as well (30 Pa with 239 Pa of mixture in the
// window).  Under the patch and in its layer of cells from another patch of its level: from the fine pressure,
// the mean of the children; in the coarse cells across the patch edges: from that of the coarser grid, at the
// time of the stage
void cfd_amr::pr_carried(int id, int lsub, cfd_amr_carried_field &S)
{
    cfd_amr_patch *c = CP(id);
    lexer *pp = c->pp;
    const double g = fabs(p0->W22);
    const bool d3 = (pp->j_dir==1);
    field &pf = (lsub>=0 && c->lev<lsub) ? tsf(id,tl_phi) : gfd(id)->phi;
    field &press = (lsub>=0 && c->lev<lsub) ? tsf(id,tl_press) : c->a->press;

    int Plo[3], Phi[3], l[3], h[3];
    for(int d=0; d<3; ++d)
    {
        Plo[d] = floor_div(c->lo[d],rr[d]);
        Phi[d] = floor_div(c->hi[d],rr[d]);
        const int e = (d==1 && !d3) ? 0 : 1;
        l[d] = Plo[d]-e;
        h[d] = Phi[d]+e;
    }
    // (the band of the coarser grid: twice that of the patch)
    const double band = 2.0*interface_band(pp);
    const double dzc = 2.0*pp->DZN[marge];
    const int reach = int(ceil(band/dzc));
    S.set(l,h,reach,d3);
    if(p0->count<=1)
    return;
    const double far = double(reach+1)*dzc;

    // a window of a column, a to b from the top down
    auto share = [&](double dp, double dh, double dz, double &s) -> bool
    {
        if(!(dh>cfd_amr_carried_water*g*p0->W1*dz))
        return false;
        s = cfd_amr_carried_share(dp,dh);
        return true;
    };

    // the patch
    const int nz = 2*(Phi[2]-Plo[2]+3), nch = rr[0]*rr[1];
    const int mw = MAX(2,int(ceil(cfd_amr_carried_band*band/pp->DZN[marge])));
    const int ktop = 2*(Phi[2]+1)+1 - c->lo[2];         // the fine row of entry 0
    vector<double> P(nz), H(nz);
    vector<int> seg(nz);
    for(int I=l[0]; I<=h[0]; ++I)
    for(int J=l[1]; J<=h[1]; ++J)
    {
        const int fi = I*rr[0]-c->lo[0], fj = J*rr[1]-c->lo[1];
        const bool inside = (I>=Plo[0] && I<=Phi[0] && J>=Plo[1] && J<=Phi[1]);
        bool near = false;
        for(int k=MAX(0,ktop-nz+1); k<pp->knoz && !near; ++k)
        near = fabs(pf(fi,fj,k))<far;
        if(!near)
        continue;

        // from the top down; seg: the number of the run of cells that tell, 0: a cell that does not
        int run = 0;
        for(int t=0; t<nz; ++t)
        {
            const int k = ktop-t;
            bool ok = true;
            if(!inside || k<0 || k>=pp->knoz)
            ok = (k>=-2 && k<=pp->knoz+1 && leaf_level(pp->XP[fi+marge],pp->YP[fj+marge],pp->ZP[k+marge])==c->lev);
            for(int a=0; a<rr[0] && ok; ++a)
            for(int b=0; b<rr[1] && ok; ++b)
            ok = pp->flag4[cell_index(pp,fi+a,fj+b,k)]>0 && !cfd_amr_carried_out(pp,c->a,fi+a,fj+b,k);
            if(!ok)
            {
                seg[t] = 0;
                continue;
            }
            const bool join = (t>0 && seg[t-1]>0);
            if(!join)
            ++run;
            seg[t] = run;
            P[t] = 0.0;
            H[t] = join ? H[t-1] : 0.0;
            for(int a=0; a<rr[0]; ++a)
            for(int b=0; b<rr[1]; ++b)
            {
                const int i = fi+a, j = fj+b;
                P[t] += press(i,j,k)/double(nch);
                if(join)
                {
                    const double He = heaviside_face(pp,pf,0.5*(pf(i,j,k)+pf(i,j,k+1)),i,j,k,0,0,1);
                    H[t] += g*(pp->W1*He + pp->W3*(1.0-He))*pp->DZP[k+marge]/double(nch);
                }
            }
        }

        for(int K=h[2]; K>=l[2]; --K)
        {
            const int t = 2*(h[2]-K);
            if(fabs(pf(fi,fj,ktop-t))>far)
            continue;
            if(cfd_amr_carried_wall(pp,c->a,fi,fj,ktop-t,2.0*MAX(pp->DXN[MAX(0,fi)+marge],pp->DZN[marge])))
            {
                S.put(I,J,K,1.0);
                continue;
            }
            if(seg[t]==0 || seg[t]!=seg[t+1])
            continue;
            int a = t, b = t+1;
            while(a>0 && a>t-mw && seg[a-1]==seg[t])
            --a;
            while(b<nz-1 && b<t+1+mw && seg[b+1]==seg[t])
            ++b;
            double s;
            if(share(P[b]-P[a],H[b]-H[a],pp->ZP[ktop-a+marge]-pp->ZP[ktop-b+marge],s))
            S.put(I,J,K,s);
        }
    }

    // the coarse cells across its edges
    std::unordered_map<unsigned long long,bool> done;
    for(const cfd_amr_cf &F : cf)
    {
        if(F.pid!=id)
        continue;
        const int i = F.ci[0], j = F.ci[1], k = F.ci[2];
        int og[3];
        goff(F.gc,og);
        const unsigned long long key = ((unsigned long long)(i+og[0]-l[0]+1)<<42) | ((unsigned long long)(j+og[1]-l[1]+1)<<21) | (unsigned long long)(k+og[2]-l[2]+1);
        if(!done.emplace(key,true).second)
        continue;

        lexer *q = glex(F.gc);
        fdm *a = gfd(F.gc);
        const bool past = (lsub>=0 && glevel(F.gc)<lsub);
        field &ph = past ? tsf(F.gc,tl_phi) : a->phi;
        field &pr = past ? tsf(F.gc,tl_press) : a->press;
        const int m = q->margin;
        // (the widths read one cell around)
        if(fabs(ph(i,j,k))>far || i<-m+1 || i>q->knox+m-2 || (d3 && (j<-m+1 || j>q->knoy+m-2)))
        continue;
        if(cfd_amr_carried_wall(q,a,i,j,k,MAX(q->DXN[i+marge],q->DZN[k+marge])))
        {
            S.put(i+og[0],j+og[1],k+og[2],1.0);
            continue;
        }
        if(cfd_amr_carried_out(q,a,i,j,k))
        continue;

        const int mc = MAX(2,int(ceil(cfd_amr_carried_band*band/q->DZN[k+marge])));
        double dh = 0.0;
        int e[2] = {k,k};       // the ends downwards and upwards; not across the plane of the edge
        for(int side=0; side<2; ++side)
        {
            const int dir = side==0 ? -1 : 1;
            if(F.d==2 && F.dir!=dir)
            continue;
            int &b = e[side];
            while(abs(b-k)<mc && b+dir>=-m+1 && b+dir<=q->knoz+m-2 && q->flag4[cell_index(q,i,j,b+dir)]>0 && !cfd_amr_carried_out(q,a,i,j,b+dir))
            {
                const int n = MIN(b,b+dir);
                const double He = heaviside_face(q,ph,0.5*(ph(i,j,n)+ph(i,j,n+1)),i,j,n,0,0,1);
                dh += g*(q->W1*He + q->W3*(1.0-He))*q->DZP[n+marge];
                b += dir;
            }
        }
        double s;
        if(e[1]>e[0] && share(pr(i,j,e[0])-pr(i,j,e[1]),dh,q->ZP[e[1]+marge]-q->ZP[e[0]+marge],s))
        S.put(i+og[0],j+og[1],k+og[2],s);
    }
}

// The hydrostatic pressure of the fine cell and at its position on the coarse side, for the faces
// at a patch edge (gravity along z): the discrete hydrostatic pressure of each grid (the face
// densities of its own w equation), integrated down from the plane of the top of the patch.  The
// predictor takes the gradient across such a face without it (and a face normal to z without the
// gravity it balances): the hydrostatic pressures of the coarse and the fine grid differ inside the
// interface band (where the free surface crosses a patch edge), at rest the patch edge then has no
// gradient of the rest.
void cfd_amr::pr_hydro(int lsub)
{
    // the level set of grid gg: with subcycling the coarser grids at the time of the stage (as
    // their pressure, tsf), the grids of the level their own
    auto lsf = [&](int gg) -> field& { return (lsub>=0 && glevel(gg)<lsub) ? tsf(gg,tl_phi) : gfd(gg)->phi; };

    const bool zgrav = (p0->W20==0.0 && p0->W21==0.0 && p0->W22!=0.0);
    const double g = fabs(p0->W22);


    // grid gg, column (i,j): p_h of cell kc, from the plane on top of cell ktop-1 (kc <= ktop).
    // The sum down a column is kept (cols): the faces of a patch edge share their columns (every
    // face under a patch, and the columns of the coarse values of its neighbours, took the sum
    // from the top of the patch again: with a patch n cells high n smoothed steps and interface
    // widths per face).  The same terms in the same order: the same values
    struct hcol
    {
        int kdone;              // the sum holds the faces down to cell kdone
        bool bad;               // a cell without flag below kdone: no value further down
        double h;               // the sum at kdone
        vector<double> hk;      // the sums of the cells ktop-1, ktop-2, ..
    };
    std::unordered_map<unsigned long long,hcol> cols;

    // G 17: where the two columns start.  Both start at the plane on top of the patch, each with half
    // of its first cell and the density at the centre of that cell.  With the free surface near that
    // plane the two half cells do not weigh the same: the coarse one reaches twice as far down and has
    // the interface width of the coarse grid, and the value of the coarse cell above the plane, one
    // coarse face up from there, came out several Pa off (3.6 Pa on a face in the air, with the
    // surface 1.5 cm below the plane).  At rest that is the same along the edge and the pressure of
    // the patch takes it up; under a surface that is not level it changes along the edge, and the fine
    // row below the edge took a pressure gradient in the air (2.7 m/s against 0.3 m/s on one grid, a
    // sloshing surface through the top of a band).
    // G 17 1: the coarse column of a patch starts at the coarse cell above the plane, whose value is
    // that of the fine cell below it less the weight between the two centres as the patch has it
    // (pr_between; first with the density of the face between them, which has the mean of the interface
    // widths of the two levels); the mean over the fine columns under the coarse one.  Down from there the
    // columns are as before.  With one phase at the plane both are the same (kept to the last digit).
    // The value of the coarse cell above holds the weight of the mixture of the coarse grid above it,
    // the patch has none of it: pr_above, both columns from the air above the interface band.
    // Water that falls through a patch or its edges (cfd_amr_carried.h): what the two grids differ by only as
    // far as the pressure carries the fluid; on both sides of the plane on top of a patch
    std::unordered_map<int,cfd_amr_carried_field> shares;
    auto carried = [&](int id) -> const cfd_amr_carried_field&
    {
        auto it = shares.find(id);
        if(it==shares.end())
        {
            it = shares.emplace(id,cfd_amr_carried_field()).first;
            pr_carried(id,lsub,it->second);
        }
        return it->second;
    };
    auto held = [&](int id, int i, int j) -> double
    {
        const cfd_amr_carried_field &S = carried(id);
        if(!S.any)
        return 1.0;
        cfd_amr_patch *c = CP(id);
        const int I = floor_div(i+c->lo[0],rr[0]), J = floor_div(j+c->lo[1],rr[1]), K = floor_div(c->hi[2]+1,rr[2]);
        return MIN(S.at(I,J,K-1),S.at(I,J,K));
    };
    std::unordered_map<unsigned long long,std::pair<double,int>> anch;
    auto akey = [&](int gg, int i, int j, int k) -> unsigned long long
    {
        int og[3];
        goff(gg,og);
        return ((unsigned long long)(glevel(gg)+1)<<56) | ((unsigned long long)(i+og[0]+64)<<38) | ((unsigned long long)(j+og[1]+64)<<20) | (unsigned long long)(k+og[2]+64);
    };
    if(p0->G17==1 && zgrav && rr[2]==2)
    for(cfd_amr_cf &F : cf)
    if(F.d==2 && F.dir>0)
    {
        lexer *pp = CP(F.pid)->pp;
        field &pf = lsf(F.pid);
        const int i = F.fi[0], j = F.fi[1], kt = F.fi[2];
        if(kt!=pp->knoz-1)
        continue;
        const double Hf = heaviside(pf(i,j,kt),interface_width(pp,pf,i,j,kt));
        auto &a = anch[akey(F.gc,F.ci[0],F.ci[1],F.ci[2])];
        double above = pr_above(F.gc,F.ci,interface_width(pp,pf,i,j,kt),lsf(F.gc));
        if(above!=0.0)
        above *= held(F.pid,i,j);
        a.first += g*(pp->W1*Hf + pp->W3*(1.0-Hf))*0.5*pp->DZN[kt+marge] - pr_between(pp,pf,i,j,kt,F.dist) + above;
        a.second += 1;
    }

    // The plane on top of a patch inside the interface band of the coarser grid: that anchor ties the
    // two columns with the weight of one face, and what the two grids differ by above the plane (the
    // band of the coarser grid, at twice the width) went into the pressure of the patch.  A patch alone
    // takes that as a constant.  A patch with another patch of its level on a part of its top (two
    // boxes with their tops at different heights, the patches around a rising body) has no such faces
    // under the other patch, and the two patches do not share one constant: still water 2.1 m/s with
    // the surface two coarse cells under the lower top, 0.3 to 1.0 m/s with it closer or through it.
    // There the two columns hang on one height at which both grids have the same fluid
    // (cfd_amr_column.h): the fine cells under the plane of every patch (anchf), also under another
    // patch, less the weight T between them and the coarse cell above, on both grids.  With one fluid
    // from the fine cell to the coarse cell the anchor above is that weight and is kept.
    struct canch { double first = 0.0; int second = 0; double held = 1.0; };     // (held: the share carried at the plane)
    std::unordered_map<unsigned long long,canch> anchf;
    const bool colabs = (p0->G17==1 && p0->G9==1 && zgrav && rr[2]==2 && rr[0]==2);
    if(colabs)
    for(int l=1; l<=maxlev; ++l)
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        field &pf = lsf(id);
        const int kt = pp->knoz-1;
        const long long K = floor_div(c->hi[2]+1,rr[2]);
        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        {
            if(pp->flag4[cell_index(pp,i,j,kt)]<=0)
            continue;
            const long long I = floor_div(c->lo[0]+i,rr[0]), J = floor_div(c->lo[1]+j,rr[1]);
            const double Hf = heaviside(pf(i,j,kt),interface_width(pp,pf,i,j,kt));
            auto &a = anchf[((unsigned long long)l<<56) | ((unsigned long long)(I+64)<<38) | ((unsigned long long)(J+64)<<20) | (unsigned long long)(K+64)];
            a.first += g*(pp->W1*Hf + pp->W3*(1.0-Hf))*0.5*pp->DZN[kt+marge];
            a.second += 1;
            a.held = MIN(a.held,held(id,i,j));
        }
    }

    auto column = [&](int gg, int i, int j, int ktop, int kc, double &val) -> bool
    {
        lexer *q = glex(gg);
        field &phi = lsf(gg);
        const int m = q->margin;
        const int k0 = MIN(kc,ktop-1);
        if(k0<-m || ktop>q->knoz+m-1 || i<-m || i>q->knox+m-1 || j<-m || j>q->knoy+m-1)
        return false;
        // densities as the grid has them: the local interface width (interface_width.h)
        auto rho = [&](double ph, double e) { const double H = heaviside(ph,e); return q->W1*H + q->W3*(1.0-H); };
        for(int k=k0; k<=MIN(kc+1,ktop); ++k)
        if(q->flag4[cell_index(q,i,j,k)]<=0 && k<ktop)
        return false;

        const unsigned long long key = ((unsigned long long)(gg+1)<<50) | ((unsigned long long)(i+m)<<32) | ((unsigned long long)(j+m)<<14) | (unsigned long long)(ktop+m);   // (18 bits for i and j, 14 for k)
        auto it = cols.find(key);
        if(it==cols.end())
        {
            hcol c;
            c.kdone = ktop-1;
            c.bad = false;
            c.h = g*rho(phi(i,j,ktop-1),interface_width(q,phi,i,j,ktop-1))*0.5*q->DZN[ktop-1+marge];   // cell ktop-1
            if(p0->G17==1)
            {
                // G 17: from the coarse cell above the plane (its value: the anchor), one face down
                const double hold = c.h;
                auto start = [&](int ii, int jj, double &h0, double &h1) -> bool
                {
                    auto ia = anch.find(akey(gg,ii,jj,ktop));
                    h0 = g*rho(phi(ii,jj,ktop-1),interface_width(q,phi,ii,jj,ktop-1))*0.5*q->DZN[ktop-1+marge];
                    const double fc = g*rho(0.5*(phi(ii,jj,ktop-1)+phi(ii,jj,ktop)),interface_width_face(q,phi,ii,jj,ktop-1,0,0,1))*q->DZP[ktop-1+marge];
                    double base = 0.0;
                    bool have = false;
                    // one reference for both grids (anchf); its share wgt against the anchor of the
                    // face (where there is none: the start at the plane)
                    if(colabs)
                    {
                        auto ib = anchf.find(akey(gg,ii,jj,ktop));
                        double T, wgt;
                        bool same;
                        if(ib!=anchf.end() && cfd_amr_column_shift(q,phi,ii,jj,ktop,g,T,same,wgt) && !(same && ia!=anch.end()))
                        {
                            const double other = (ia!=anch.end()) ? ia->second.first/double(ia->second.second) : h0-fc;
                            base = other + ib->second.held*wgt*(ib->second.first/double(ib->second.second) - T - other);
                            have = true;
                        }
                    }
                    if(!have)
                    {
                        if(ia==anch.end())
                        return false;
                        base = ia->second.first/double(ia->second.second);
                    }
                    h1 = base + fc;
                    return true;
                };
                double h0,h1;
                if(start(i,j,h0,h1))
                c.h = h1;
                else
                {
                    // a column beside the patch (the neighbour of a face at a corner of the patch):
                    // the shift of the column next to it under the patch
                    bool found = false;
                    for(int di=-1; di<=1 && !found; ++di)
                    for(int dj=-1; dj<=1 && !found; ++dj)
                    if((di!=0 || dj!=0) && i+di>=-m && i+di<=q->knox+m-1 && j+dj>=-m && j+dj<=q->knoy+m-1 && start(i+di,j+dj,h0,h1))
                    {
                        c.h = hold + (h1-h0);
                        found = true;
                    }
                }
                // one phase at the plane: the same value, kept as it was
                if(fabs(c.h-hold)<=1.0e-12*(fabs(hold)+1.0e-30))
                c.h = hold;
            }
            c.hk.push_back(c.h);
            it = cols.emplace(key,std::move(c)).first;
        }
        hcol &c = it->second;

        if(kc==ktop)
        {
            if(q->flag4[cell_index(q,i,j,ktop)]<=0)
            return false;
            val = c.hk[0] - g*rho(0.5*(phi(i,j,ktop-1)+phi(i,j,ktop)),interface_width_face(q,phi,i,j,ktop-1,0,0,1))*q->DZP[ktop-1+marge];
            return true;
        }
        while(c.kdone>kc && !c.bad)
        {
            const int k = c.kdone-1;
            if(q->flag4[cell_index(q,i,j,k)]<=0)
            {
                c.bad = true;
                break;
            }
            c.h += g*rho(0.5*(phi(i,j,k)+phi(i,j,k+1)),interface_width_face(q,phi,i,j,k,0,0,1))*q->DZP[k+marge];
            c.hk.push_back(c.h);
            c.kdone = k;
        }
        if(c.kdone>kc)
        return false;
        val = c.hk[ktop-1-kc];
        return true;
    };

    for(cfd_amr_cf &F : cf)
    {
        F.hf = F.hs = 0.0;
        F.hok = false;
        if(!zgrav || rr[2]!=2)
        continue;

        cfd_amr_patch *c = CP(F.pid);
        lexer *pp = c->pp;

        // fine column
        double hfine;
        if(!column(F.pid,F.fi[0],F.fi[1],pp->knoz,F.fi[2],hfine))
        continue;

        // the coarse hydrostatic pressure at the position of the fine cell, up to the same plane:
        // for a face normal to x or y in the column of the covered parent (its level set restricted
        // from the fine cells: the same profile, only the discretisation differs; the difference
        // of the hydrostatic pressure between the coarse and the fine column, the slope of the
        // free surface, stays in the gradient), for a face normal to z in the column of the
        // coarse cell (the same column)
        const int gh = (F.d==2) ? F.gc : F.gp;
        const int *ch = (F.d==2) ? F.ci : F.pi;
        int og[3];
        goff(gh,og);
        const int ktop = floor_div(c->hi[2]+1,rr[2]) - og[2];
        double hs = 0.0;
        bool ok = true;
        for(int m=0; m<F.ns && ok; ++m)
        {
            int sc[3];
            for(int e=0; e<3; ++e)
            sc[e] = ch[e] + F.sc[m][e] - F.ci[e];
            if(sc[2]>ktop)
            {
                ok = false;
                break;
            }
            double hc;
            if(!column(gh,sc[0],sc[1],ktop,sc[2],hc))
            ok = false;
            else
            hs += F.sh[m]*hc;
        }
        if(!ok)
        continue;

        // Water in free fall (cfd_amr_carried.h): the difference of the two columns, row by row from the top
        // down to the face, only as far as the pressure carries the fluid there
        const cfd_amr_carried_field &S = carried(F.pid);
        if(S.any)
        {
            const int I = floor_div(F.fi[0]+c->lo[0],rr[0]), J = floor_div(F.fi[1]+c->lo[1],rr[1]), Kf = floor_div(F.fi[2]+c->lo[2],rr[2]);
            const int Ktop = ktop+og[2];
            // the coarse column at the face and the fine column, less one another, in row K
            auto diff = [&](int K, double &v, double &hc, double &hf) -> bool
            {
                hc = 0.0;
                for(int m=0; m<F.ns; ++m)
                {
                    double h;
                    if(!column(gh,ch[0]+F.sc[m][0]-F.ci[0],ch[1]+F.sc[m][1]-F.ci[1],ktop,K-og[2],h))
                    return false;
                    hc += F.sh[m]*h;
                }
                const int k = K*rr[2]-c->lo[2];
                double h0, h1;
                if(!column(F.pid,F.fi[0],F.fi[1],pp->knoz,k,h0) || !column(F.pid,F.fi[0],F.fi[1],pp->knoz,k+1,h1))
                return false;
                hf = 0.5*(h0+h1);
                v = hc-hf;
                return true;
            };
            // a face normal to z: the two columns across the face against the weight of the face itself
            const double wface = g*F.rog*F.dist;
            const double hs0 = hs;
            double v0, v1, hc, hf;
            if(!(F.d==2 && F.dir>0))
            for(int K=Ktop-1; K>=Kf; --K)
            {
                const double s = (K==Ktop-1) ? MIN(S.at(I,J,K),S.at(I,J,K+1)) : S.at(I,J,K);
                if(s>=1.0)
                continue;
                v0 = 0.0;
                if((K<Ktop-1 && !diff(K+1,v0,hc,hf)) || !diff(K,v1,hc,hf))
                continue;
                hs -= (1.0-s)*(v1-v0);
            }
            if(F.d==2 && F.dir>0)
            hs += (1.0-MIN(S.at(I,J,Kf),S.at(I,J,Kf+1)))*(hfine-hs0-wface);
            if(F.d==2 && F.dir<0)
            {
                const double s = MIN(S.at(I,J,Kf),S.at(I,J,Kf-1));
                if(s<1.0 && diff(Kf,v1,hc,hf))
                hs -= (1.0-s)*((hs0-hc)-(hfine-hf)-wface);
            }
        }

        // Subcycling, a face under a body that the free surface cuts: no difference of the two columns.  The free surface
        // of such a column lies inside the hull, where every level and every patch continues it from its own side
        // (levelset_solid_extend.cpp; pr_columns takes that of the patches for both grids, which still differs where two
        // patches meet under the hull).  It is no pressure under the hull, where the water of both grids takes it from the
        // sides (there the columns differ by less than 0.1 Pa at rest).  Counted, it pressed on the lower edge of the
        // patch and grew over the steps: a box in heave 38 mm down on one rank and 42 mm on two, on a uniform grid 39 mm
        if(lsub>=0 && bodies && F.d==2 && F.dir<0)
        {
            field &pf = gfd(F.pid)->phi;
            bool cut = false;
            for(int k=F.fi[2]; k<pp->knoz-1 && !cut; ++k)
            cut = c->a->fb(F.fi[0],F.fi[1],k)<0.0 && pf(F.fi[0],F.fi[1],k)>=0.0 && pf(F.fi[0],F.fi[1],k+1)<0.0;

            if(cut)
            hs = hfine + g*F.rog*F.dist;
        }

        F.hf = hfine;
        F.hs = hs;
        F.hok = true;
    }
}

double cfd_amr::pr_xs(const cfd_amr_cf &F, int k)
{
    double v = 0.0;
    for(int m=0; m<F.ns; ++m)
    v += F.sw[m]*pvec(F.sg[m],k)[F.sq[m]];
    return v;
}

double cfd_amr::pr_ps(const cfd_amr_cf &F)
{
    double v = 0.0;
    for(int m=0; m<F.ns; ++m)
    v += F.sw[m]*gfd(F.sg[m])->press.V[F.sq[m]];
    return v;
}

// the share of the direct forcing at a face (field d, cell index c of grid g; the face between c and
// c + e_d), as the forcing took it: the solids and the bed (ghostcell::solid_forcing) and the 6DOF
// bodies (sixdof_obj_cfd::update_forcing; fbh1-3 hold the Heaviside of the bodies alone after their
// forcing, the solids are kept apart, cfd_amr_6dof::reset_fbh).  Inside a solid or a body (its level
// set at the face < 0) the share is H; outside, in the tangential mode (B 21 1, X 14 > 0) the forcing
// takes |n_d| H, the component along the normal only
double cfd_amr::forced_share(int g, const int *c, int d)
{
    lexer *q = glex(g);
    fdm *f = gfd(g);
    const int e[3] = {d==0 ? 1 : 0, d==1 ? 1 : 0, d==2 ? 1 : 0};
    const int i0 = c[0], j0 = c[1], k0 = c[2];

    // X 46 1: the share continuous across the surface, one definition for all grids (forcing_share.h)
    if(q->X46>=1)
    return forcing_share_face(q,f,i0,j0,k0,d);
    const int i1 = i0+e[0], j1 = j0+e[1], k1 = k0+e[2];

    // |n_d| of the level set ls at cell c (central differences, as the forcing of the bodies, X 14 1; the
    // solids and the bed: the mean of the two cells of the face, forcing_absn)
    auto normal_d = [&](field &ls) -> double
    {
        const double nx = (ls(i0+1,j0,k0) - ls(i0-1,j0,k0))/(2.0*q->DXN[i0+marge]);
        const double ny = (ls(i0,j0+1,k0) - ls(i0,j0-1,k0))/(2.0*q->DYN[j0+marge]);
        const double nz = (ls(i0,j0,k0+1) - ls(i0,j0,k0-1))/(2.0*q->DZN[k0+marge]);
        const double norm = sqrt(nx*nx + ny*ny + nz*nz);
        if(norm<=1.0e-20)
        return 0.0;
        return fabs(d==0 ? nx : (d==1 ? ny : nz))/norm;
    };

    double H = 0.0;
    // (D 1 2: no forcing at the solids and the bed, they are walls of the projection)
    if(q->G505==0 && q->D1!=2 && (q->solidread>0 || q->topoforcing>0))
    {
        const double phs = 0.5*(f->solid(i0,j0,k0)+f->solid(i1,j1,k1));
        const double pht = 0.5*(f->topo(i0,j0,k0)+f->topo(i1,j1,k1));
        double ph;
        if(q->topoforcing>0 && q->solidread>0)
        ph = MIN(phs,pht);
        else if(q->topoforcing>0)
        ph = pht;
        else
        ph = phs;

        const double psi = (q->j_dir==1) ? q->X41*(1.0/3.0)*(q->DXN[i0+marge]+q->DYN[j0+marge]+q->DZN[k0+marge])
                                         : q->X41*0.5*(q->DXN[i0+marge]+q->DZN[k0+marge]);
        double Hs = heaviside(-ph,psi);
        if(q->B21==1 && ph>=0.0)
        {
            const bool topo_normal = q->topoforcing>0 && (q->solidread==0 || phs>=pht);
            Hs *= forcing_absn(q,topo_normal ? (field&)f->topo : (field&)f->solid,i0,j0,k0,d,true);
        }
        H += Hs;
    }
    if(bodies)
    {
        field &fbh = (d==0) ? (field&)f->fbh1 : (d==1 ? (field&)f->fbh2 : (field&)f->fbh3);
        double Hb = fbh(i0,j0,k0);
        if(q->X14!=0 && 0.5*(f->fb(i0,j0,k0)+f->fb(i1,j1,k1))>0.0)
        Hb *= normal_d(f->fb);
        H += Hb;
    }
    return MAX(0.0,MIN(1.0,H));
}

// D 1 2: the open fractions of the faces at the patch edges (solid_aperture.h).
//
// Every grid has the open fractions of its own faces, from the distance to the solids at its own
// resolution.  A face of a patch edge is one face of the composite grid, on the grid of the fine
// cell: the fine row and the coarse row take its flux A_f u_f and its coupling A_f/(rho d) (kf, kc
// of pr_matrix).  The coarse face of the edge is the sum of its fine faces: its open fraction is
// their area-weighted mean (set on the coarse grid here, instead of the one the coarse grid cuts
// itself: the right-hand side of the coarse cell reads it), its velocity the flux of the fine
// faces over that (cf_weight), so that both sides of the edge see the same flux and the composite
// operator is conservative across it.  A coarse face whose fine faces are all closed is closed.
void cfd_amr::pr_apertures()
{
    if(p0->D1!=2 || (p0->solidread<=0 && p0->topoforcing<=0))
    return;

    solid_aperture_update(p0,a0,pgc0);
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc0,c->a,a0);
        solid_aperture_update(c->pp,c->a,pgc0);
    }

    auto apf = [](fdm *f, int d) -> field& { return (d==0) ? (field&)f->apx : (d==1 ? (field&)f->apy : (field&)f->apz); };

    for(cfd_amr_cf &F : cf)
    {
        cfd_amr_patch *c = CP(F.pid);
        F.ap = apf(c->a,F.d)(F.ff[0],F.ff[1],F.ff[2]);

        apf(gfd(F.gface),F.d)(F.cf[0],F.cf[1],F.cf[2]) = 0.0;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int cc[3] = {F.ci[0],F.ci[1],F.ci[2]};
            cc[F.d] -= 1;
            apf(gfd(F.gc),F.d)(cc[0],cc[1],cc[2]) = 0.0;
        }
    }
    for(cfd_amr_cf &F : cf)
    {
        apf(gfd(F.gface),F.d)(F.cf[0],F.cf[1],F.cf[2]) += F.area*F.ap;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int cc[3] = {F.ci[0],F.ci[1],F.ci[2]};
            cc[F.d] -= 1;
            apf(gfd(F.gc),F.d)(cc[0],cc[1],cc[2]) += F.area*F.ap;
        }
    }
}

// the share of the fine face F in the velocity of its coarse face: its area; D 1 2: its open area
// over the open area of the coarse face (pr_apertures)
double cfd_amr::cf_weight(const cfd_amr_cf &F)
{
    if(p0->D1!=2 || (p0->solidread<=0 && p0->topoforcing<=0))
    return F.area;

    fdm *f = gfd(F.gface);
    const double Ac = (F.d==0) ? f->apx(F.cf[0],F.cf[1],F.cf[2]) : (F.d==1 ? f->apy(F.cf[0],F.cf[1],F.cf[2]) : f->apz(F.cf[0],F.cf[1],F.cf[2]));

    return (Ac>0.0) ? F.area*F.ap/Ac : 0.0;
}

// D 1 2: the coarse faces at the patch edges from the velocities of their fine faces (after the
// restriction, which takes their mean: the flux through the open fractions instead)
void cfd_amr::cf_coarse_faces(int s)
{
    if(p0->D1!=2 || (p0->solidread<=0 && p0->topoforcing<=0))
    return;

    for(cfd_amr_cf &F : cf)
    {
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]) = 0.0;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
            c[F.d] -= 1;
            gmom(F.gc)->amr_velout(gfd(F.gc),F.d,s)(c[0],c[1],c[2]) = 0.0;
        }
    }
    for(cfd_amr_cf &F : cf)
    {
        const double v = cf_weight(F)*CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s)(F.ff[0],F.ff[1],F.ff[2]);
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]) += v;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
            c[F.d] -= 1;
            gmom(F.gc)->amr_velout(gfd(F.gc),F.d,s)(c[0],c[1],c[2]) += v;
        }
    }
}

// the stage predictor at the faces of the patch edges: the coarse face velocity, linear in the
// transverse directions
void cfd_amr::pr_predict(int s)
{
    // G 40: the coarse data of the faces at the edges of the level-1 patches in the shadows
    if(place)
    {
        vector<std::function<field&(int)>> f;
        f.push_back([this](int g) -> field& { return gfd(g)->phi; });
        f.push_back([this](int g) -> field& { return gfd(g)->press; });
        for(int c=0; c<3; ++c)
        f.push_back([this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); });
        if(scal)
        f.push_back([this](int g) -> field& { return sfield(g); });
        sh_down_f(f);
    }

    pr_apertures();
    pr_weights();
    pr_hydro();

    for(cfd_amr_cf &F : cf)
    {
        field &fc = gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s);
        double v = fc(F.cf[0],F.cf[1],F.cf[2]);
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        v += cell_slope(fc,F.gface,F.cf,t,1)*(F.o[t]==0 ? -0.25 : 0.25);

        // the pressure gradient of the coarse face (in the coarse stage velocity) replaced by the
        // one across the fine face: the fine cell and the coarse cell, the coarse pressure taken
        // to the height (position) of the fine cell; the face density of the fine face.  At rest
        // the hydrostatic pressure has no gradient across the patch edge then.
        {
            cfd_amr_patch *c = CP(F.pid);
            lexer *pp = c->pp;
            fdm *af = c->a;
            fdm *ac = gfd(F.gc);
            fdm *ap = gfd(F.gp);
            lexer *qc = glex(F.gc);
            const double bs = mom0->amr_alpha(s);

            const double pC = ac->press(F.ci[0],F.ci[1],F.ci[2]);
            const double pP = ap->press(F.pi[0],F.pi[1],F.pi[2]);
            const double pCs = pr_ps(F) - F.hs;
            const double pf = af->press(F.fi[0],F.fi[1],F.fi[2]) - F.hf;

            const double phC = ac->phi(F.ci[0],F.ci[1],F.ci[2]);
            const double phP = ap->phi(F.pi[0],F.pi[1],F.pi[2]);
            lexer *qp = glex(F.gp);
            const double wc = 0.5*(interface_width(qc,ac->phi,F.ci[0],F.ci[1],F.ci[2]) + interface_width(qp,ap->phi,F.pi[0],F.pi[1],F.pi[2]));
            const double Hc = heaviside(0.5*(phC+phP),wc);
            // the coarse face with its porosity factor (the coarse stage velocity has it on its
            // pressure gradient and its gravity)
            const double fpc = porfac(qc,0.5*(ac->porosity(F.ci[0],F.ci[1],F.ci[2]) + ap->porosity(F.pi[0],F.pi[1],F.pi[2])));
            const double roc = rmix(qc,Hc,0.5*(sval(F.gc,F.qc) + sval(F.gp,F.qp)))/fpc;
            const double rof = F.rof;

            // the spacing of the centres across the coarse face, on the grid that holds it (the
            // parent and the coarse cell may lie on different patches of the coarser level)
            lexer *ql = (F.dir>0) ? qp : qc;
            const double *dp[3] = {ql->DXP,ql->DYP,ql->DZP};
            const int Lc = (F.dir>0) ? F.pi[F.d] : F.ci[F.d];
            double Gc = double(F.dir)*(pC-pP)/(dp[F.d][Lc+marge]*roc);
            double Gf = double(F.dir)*(pCs-pf)/(F.dist*rof);

            // F 41 1: the gradients of the ghost fluid method.  The coarse face as the coarse
            // momentum took it (pjm_corr::upgrad, pic_gfm_grad); the fine face with the factors of
            // the composite operator (pr_weights).  The surface between the fine cell and the coarse
            // value: the whole pressures (p = 0 in the air) and the gravity kept
            bool hyd = F.hok;
            if(gfm_single(p0))
            {
                // (F 41 2: the pressure of the surface is that of the air pocket of the cell in the
                // air, pic_gfm_air)
                const double pm = (F.dir>0) ? pP : pC, fm = (F.dir>0) ? phP : phC;
                const double pl = (F.dir>0) ? pC : pP, fl = (F.dir>0) ? phC : phP;
                const double am = (F.dir>0) ? pic_gfm_air(qp,F.pi[0],F.pi[1],F.pi[2]) : pic_gfm_air(qc,F.ci[0],F.ci[1],F.ci[2]);
                const double al = (F.dir>0) ? pic_gfm_air(qc,F.ci[0],F.ci[1],F.ci[2]) : pic_gfm_air(qp,F.pi[0],F.pi[1],F.pi[2]);
                const double dx = dp[F.d][Lc+marge];
                const double wm = pic_gfm_wet_level((F.dir>0) ? qp : qc), wl = pic_gfm_wet_level((F.dir>0) ? qc : qp);
                double g = 0.0;
                if(fm>=wm && fl>=wl)
                g = (pl-pm)/dx;
                else if(fm>=wm)
                g = (al-pm)/(pic_gfm_theta(p0,fm,fl)*dx);
                else if(fl>=wl)
                g = (pl-am)/(pic_gfm_theta(p0,fl,fm)*dx);
                Gc = g/roc;

                if(F.gs!=1.0 || F.gf!=1.0)
                {
                    hyd = false;
                    double I = 0.0;
                    if(F.gs==0.0 && F.gf>0.0)
                    {
                        // the fine cell in the water: the pocket of a cell in the air of the coarse value
                        for(int m=0; m<F.ns; ++m)
                        if(gfd(F.sg[m])->phi.V[F.sq[m]]<pic_gfm_wet_level(glex(F.sg[m])))
                        {
                            I = F.gf*pic_gfm_air(glex(F.sg[m]),F.sc[m][0],F.sc[m][1],F.sc[m][2]);
                            break;
                        }
                    }
                    else if(F.gf==0.0 && F.gs>0.0)
                    I = -F.gs*pic_gfm_air(pp,F.fi[0],F.fi[1],F.fi[2]);
                    Gf = double(F.dir)*(F.gs*pr_ps(F) - F.gf*af->press(F.fi[0],F.fi[1],F.fi[2]) + I)/(F.dist*rof);
                }
            }

            // the direct forcing (solids G 505 0, 6DOF bodies X 10) took the share H of the coarse
            // face to its target velocity, the pressure gradient and the gravity with it: they are
            // replaced on the share 1-H only.  Replaced on the whole face, a face deep in a solid
            // took dt (Gc-Gf) with the densities of the level set extended into the solid (X 48 2,
            // 3), in the air above the free surface there 1000 times the velocity of water
            const double Hcs = forced_share(F.gface,F.cf,F.d);
            const double Hf = MAX(Hcs,forced_share(F.pid,F.ff,F.d));

            // The fine face lies deeper in a solid than the coarse face (its share is larger): the
            // coarse stage velocity holds the share 1-Hcs of its own terms, the fine face takes 1-Hf
            // of them.  Without this the share Hf-Hcs of the coarse pressure gradient stayed in
            // the fine face: under a patch the pressure of a coarse cell at the surface of a solid
            // is the mean of fine cells in the solid and in the fluid, in the air its gradient is
            // some m/s per stage.  (The solids and the bed, target velocity 0; not with bodies.)
            if(!bodies && Hf>Hcs)
            v *= (1.0-Hf)/(1.0-Hcs);

            v += (1.0-Hf)*bs*p0->dt*(Gc-Gf);

            // a face normal to gravity: the hydrostatic part of the pressure gradient balances the
            // gravity of the coarse stage velocity, both out
            if(hyd && F.d==2)
            v -= (1.0-Hf)*bs*p0->dt*p0->W22*fpc;
        }

        // D 32: a face closed in a solid (on the fine or the coarse grid, cf_shut) takes no flux
        if(cf_shut(F))
        v = 0.0;

        F.ustar = v;
        field &ff = CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s);
        ff(F.ff[0],F.ff[1],F.ff[2]) = v;
    }

    // the coarse faces: the mean of their fine faces (the right-hand sides of both sides see the
    // same flux).  At a high patch edge the face belongs to the grid of the parent; when the coarse
    // cell lies on another patch of the coarser level, its right-hand side takes the face from its
    // own copy (in the cells around that patch): set as well
    for(cfd_amr_cf &F : cf)
    {
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]) = 0.0;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
            c[F.d] -= 1;
            gmom(F.gc)->amr_velout(gfd(F.gc),F.d,s)(c[0],c[1],c[2]) = 0.0;
        }
    }
    for(cfd_amr_cf &F : cf)
    {
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]) += cf_weight(F)*F.ustar;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
            c[F.d] -= 1;
            gmom(F.gc)->amr_velout(gfd(F.gc),F.d,s)(c[0],c[1],c[2]) += cf_weight(F)*F.ustar;
        }
    }

    // G 40: the coarse faces of the shadows onto level 0
    if(place)
    for(int d=0; d<3; ++d)
    {
        vector<std::function<field&(int)>> f(1,[this,s,d](int g) -> field& { return gmom(g)->amr_velout(gfd(g),d,s); });
        sh_run(pu_cf[d],f,false);
    }
}

// multigrid coefficients from the assembled rows, then the couplings across the patch edges
void cfd_amr::pr_matrix(int s)
{
    // level 0: its own matrix, covered cells included
    {
        sc_level &L = mg0->fine();
        pr_clear(L);
        const matrix_diag &M = a0->M;
        for(int i=0; i<p0->knox; ++i)
        for(int j=0; j<p0->knoy; ++j)
        for(int k=0; k<p0->knoz; ++k)
        {
            const long q = L.idx(i,j,k);
            const int r = row0[cell_index(p0,i,j,k)];
            if(r<0)
            {
                pr_coef(mg0,L,q,1.0,0.0,0.0,0.0,0.0,0.0,0.0);
                continue;
            }
            pr_coef(mg0,L,q,M.p[r],M.n[r],M.s[r],M.w[r],M.e[r],M.t[r],M.b[r]);
            L.act[q] = 1;
        }
    }

    // patches: their own matrix (before the couplings across the patch edges below), the couplings
    // to the cells around the patch dropped (G 40: those into the overlap kept, the rows of the
    // patches next to it there)
    if(pr_ovl)
    pr_coef_fill(-1);
    for(int id=0; id<npat; ++id)
    pr_patch_mg(id,1.0);

    // the faces at the patch edges
    // (D 32: the sum of kc of the fine faces of every coarse row at a patch edge, pr_rows_closed)
    mg_closed_scaled = p0->D32==2;
    kc_row.clear();
    pr_cmask.clear();       // (D 32: the cells the prolongation of pr_prec leaves out, made anew for every projection)
    for(cfd_amr_cf &F : cf)
    {
        cfd_amr_patch *c = CP(F.pid);
        lexer *pp = c->pp;
        fdm *a = c->a;

        const double rof = F.rof;
        F.kf = 1.0/(rof*F.dist*F.dxnf);
        F.kc = F.area/(rof*F.dist*F.dxnc);

        // D 32: a face closed in a solid: no coupling (Neumann on both sides, the fine row lost its
        // coupling to the cell around the patch in poisson_pcorr already)
        if(cf_shut(F))
        F.kf = F.kc = 0.0;

        // X 49: the share of the face taken by the direct forcing is not corrected (forcing_share.h):
        // the couplings times the open share, the larger share of the coarse face and the fine face
        // as in the predictor of the face (pr_predict).  The correction of the face follows from kf
        // (pr_correct)
        if(p0->X49>0)
        {
            // (X 49 1: the share of the bodies alone, 2 with the solids)
            double o = 1.0 - MAX(forcing_share_face(glex(F.gface),gfd(F.gface),F.cf[0],F.cf[1],F.cf[2],F.d,p0->X49==2),
                                 forcing_share_face(glex(F.pid),gfd(F.pid),F.ff[0],F.ff[1],F.ff[2],F.d,p0->X49==2));
            if(o<forcing_open_limit)
            o = 0.0;
            F.kf *= o;
            F.kc *= o;
        }

        // D 1 2: the open fraction of the face (1 otherwise)
        F.kf *= F.ap;
        F.kc *= F.ap;

        // the couplings across the face are in pr_apply (the fine row to the coarse value at its
        // position, the coarse row to the fluxes of its fine faces); the diagonal of the fine row
        // keeps its part
        // (F 41 1: a fine cell in the air keeps its row p = 0; the ghost fluid method across the
        // face: gf on the diagonal, gs on the coupling in pr_apply)
        matrix_diag &Mf = a->M;
        double &cfn = mcoef(Mf,F.nf,F.d,F.dir);
        if(F.fw)
        Mf.p[F.nf] += cfn + F.kf*F.gf;
        cfn = 0.0;

        // (G 40: the coarse cell in a shadow; its rank folds the row, sh_folds)
        if(is_shadow(F.gc))
        continue;
        matrix_diag &Mc = gfd(F.gc)->M;
        double &ccn = mcoef(Mc,F.nc,F.d,-F.dir);
        if(p0->D32>0 || p0->X49>0 || p0->D1==2)
        {
        std::pair<double,double> &kr = kc_row[std::make_pair(F.gc,F.nc)];
        kr.first += F.kc;
        kr.second += fabs(ccn);
        }
        Mc.p[F.nc] += ccn;
        ccn = 0.0;
    }
    if(place)
    sh_folds();

    // the multigrid of a coarser grid (level 0 or a patch with finer patches): a coarse cell next
    // to a patch couples to the covered cell across the face with the couplings of the fine faces
    // (sum of kc, their densities and distances; the coarse face may lie on the other side of the
    // free surface, its density off by the density ratio), the covered cell back the same way.
    // The preconditioner then sees the operator of the composite rows (2 levels with the free
    // surface across the patches: 27 -> 11 BiCGStab iterations)
    {
        std::map<std::tuple<int,int,int,int,int,int>,double> ks;
        for(const cfd_amr_cf &F : cf)
        if(F.gc==F.gp && F.cw)
        ks[std::make_tuple(F.gc,F.ci[0],F.ci[1],F.ci[2],F.d,F.dir)] += F.kc;

        // G 40: the keys of the shadows to the ranks of their coarse cells (sh_ks)
        if(place)
        {
            for(vector<double> &v : kval)
            std::fill(v.begin(),v.end(),0.0);
            for(const auto &kv : ks)
            {
                const int g = std::get<0>(kv.first);
                if(!is_shadow(g))
                continue;
                const int *og = P[g]->lo;
                const auto key = std::make_tuple(g,std::get<1>(kv.first)+og[0],std::get<2>(kv.first)+og[1],std::get<3>(kv.first)+og[2],
                                                 std::get<4>(kv.first),std::get<5>(kv.first));
                kval[g-npat][kidx[key]] = kv.second;
            }
            sh_ks();
        }

        for(const auto &kv : ks)
        {
            const int g = std::get<0>(kv.first);
            if(is_shadow(g))
            continue;
            int ci[3] = {std::get<1>(kv.first),std::get<2>(kv.first),std::get<3>(kv.first)};
            const int d = std::get<4>(kv.first), dir = std::get<5>(kv.first);
            lexer *q = glex(g);
            int n[3] = {q->knox,q->knoy,q->knoz};
            if(g>=0)        // (G 40: the overlap of the patch multigrid)
            for(int e=0; e<3; ++e)
            {
                ci[e] += CP(g)->olo[e];
                n[e] += CP(g)->olo[e]+CP(g)->ohi[e];
            }
            ks_apply((g<0) ? mg0 : CP(g)->mg,ci,d,dir,n,kv.second);
        }
    }

    pr_rows_closed();
    pr_covered_coef();

    mg0->coarsen();
    for(int id=0; id<npat; ++id)
    if(lmg_of[id]<0)
    CP(id)->mg->coarsen();
    for(int m=0; m<(int)lmg.size(); ++m)
    pr_level_mg_fill_comp(m);
}

// D 32: a coarse cell at a patch edge whose fine faces are all closed in a solid (cf_closed, on the
// grid of the fine cells: kc = 0) and whose other faces poisson_pcorr closed on its own grid.  Its
// row folded the coupling to the covered cell into the diagonal and takes no flux of the fine
// faces: no coupling is left, and the diagonal is the rounding rest of the couplings taken out of
// it.  poisson_pcorr could not see this (on the coarse grid the face to the covered cell was open:
// the centre of the covered cell lies in the fluid, the centres of its fine cells at the face in the
// solid; a bed or a solid surface between the two).  The row 1 x = 0, as for a cell with all its
// faces closed (the diagonal the size of the coupling it lost, as there); its right-hand side has no
// open face either
void cfd_amr::pr_rows_closed()
{
    if(p0->D32<=0 && p0->X49<=0 && p0->D1!=2)
    return;

    for(const auto &kv : kc_row)
    {
        if(kv.second.first!=0.0)
        continue;
        fdm *a = gfd(kv.first.first);
        matrix_diag &M = a->M;
        const int n = kv.first.second;
        if(M.n[n]!=0.0 || M.s[n]!=0.0 || M.w[n]!=0.0 || M.e[n]!=0.0 || M.t[n]!=0.0 || M.b[n]!=0.0)
        continue;
        M.p[n] = (p0->D32==2 && kv.second.second>0.0) ? kv.second.second : 1.0;
        a->rhsvec.V[n] = 0.0;
    }
}

// the multigrid of a coarser grid under the finer patches: the coupling between two covered cells
// from the densities of the fine faces at the position of the coarse face (1/rho their mean, area
// weighted) instead of the density of the coarse face (its level set smeared over the interface
// band of the coarser level).  The coarse correction of the FAC sweep then sees the free surface as
// sharp as the finer level does.  The covered rows are not in the composite operator: the
// preconditioner alone changes
void cfd_amr::pr_covered_coef()
{
    if(p0->F30<=0 || place)
    return;

    // the face density of grid g at the + face of its local cell I along d
    auto face_rho = [&](int g, const int *I, int d) -> double
    {
        lexer *q = glex(g);
        field &phi = gfd(g)->phi;
        int o[3] = {0,0,0};
        o[d] = 1;
        const int qa = cell_index(q,I[0],I[1],I[2]), qb = cell_index(q,I[0]+o[0],I[1]+o[1],I[2]+o[2]);
        const double H = heaviside_face(q,phi,0.5*(phi.V[qa]+phi.V[qb]),I[0],I[1],I[2],o[0],o[1],o[2]);
        return rmix(q,H,0.5*(sval(g,qa)+sval(g,qb)));
    };
    auto getc = [](reefmg_core *U, sc_level &L, long lq, int m) -> double
    {
        if(U->precision()==32)
        {
            float *a[7] = {L.pf.data(),L.nf.data(),L.sf.data(),L.wf.data(),L.ef.data(),L.tf.data(),L.bf.data()};
            return a[m][lq];
        }
        double *a[7] = {L.p.data(),L.n.data(),L.s.data(),L.w.data(),L.e.data(),L.t.data(),L.b.data()};
        return a[m][lq];
    };
    auto setc = [](reefmg_core *U, sc_level &L, long lq, int m, double v)
    {
        if(U->precision()==32)
        {
            float *a[7] = {L.pf.data(),L.nf.data(),L.sf.data(),L.wf.data(),L.ef.data(),L.tf.data(),L.bf.data()};
            a[m][lq] = (float)v;
            return;
        }
        double *a[7] = {L.p.data(),L.n.data(),L.s.data(),L.w.data(),L.e.data(),L.t.data(),L.b.data()};
        a[m][lq] = v;
    };
    const int mplus[3] = {1,3,5}, mminus[3] = {2,4,6};      // n s, w e, t b

    for(int g=-1; g<npat; ++g)
    {
        const int lc = glevel(g);
        if(lc>=maxlev)
        continue;
        lexer *q = glex(g);
        reefmg_core *U = (g<0) ? mg0 : CP(g)->mg;
        sc_level &L = U->fine();
        const int *ol = (g<0) ? nullptr : CP(g)->olo;
        const vector<int> &row = (g<0) ? row0 : CP(g)->row;
        int og[3];
        goff(g,og);
        const int nn[3] = {q->knox,q->knoy,q->knoz};
        int last = -1;      // the fine patch of the last face (the next face mostly in the same one)

        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        {
            const int I[3] = {i,j,k};
            const int G[3] = {i+og[0],j+og[1],k+og[2]};
            if(row[cell_index(q,i,j,k)]<0 || !covered(lc,G))
            continue;
            for(int d=0; d<3; ++d)
            {
                if(rr[d]!=2 || I[d]+1>=nn[d])
                continue;
                int J[3] = {i,j,k}, GJ[3] = {G[0],G[1],G[2]};
                J[d] += 1;
                GJ[d] += 1;
                if(row[cell_index(q,J[0],J[1],J[2])]<0 || !covered(lc,GJ))
                continue;

                // the fine faces at the coarse face: the + faces of the fine cells of the last layer of I
                double inv = 0.0;
                int nf = 0;
                bool ok = true;
                int a[3], b[3];
                for(int e=0; e<3; ++e)
                {
                    a[e] = G[e]*rr[e];
                    b[e] = a[e]+rr[e]-1;
                }
                a[d] = b[d];
                int F[3];
                for(F[0]=a[0]; F[0]<=b[0] && ok; ++F[0])
                for(F[1]=a[1]; F[1]<=b[1] && ok; ++F[1])
                for(F[2]=a[2]; F[2]<=b[2] && ok; ++F[2])
                {
                    auto holds = [&](int c)
                    {
                        const r3patch *P2 = P[c];
                        return F[0]>=P2->lo[0] && F[0]<=P2->hi[0] && F[1]>=P2->lo[1] && F[1]<=P2->hi[1] && F[2]>=P2->lo[2] && F[2]<=P2->hi[2];
                    };
                    int id = (last>=0 && holds(last)) ? last : -1;
                    if(id<0)
                    for(int c : lev[lc+1])
                    if(holds(c))
                    {
                        id = c;
                        break;
                    }
                    last = id;
                    if(id<0)
                    {
                        ok = false;
                        break;
                    }
                    const int Fl[3] = {F[0]-P[id]->lo[0],F[1]-P[id]->lo[1],F[2]-P[id]->lo[2]};
                    inv += 1.0/face_rho(id,Fl,d);
                    ++nf;
                }
                if(!ok || nf==0)
                continue;
                inv /= double(nf);
                const double f = face_rho(g,I,d)*inv;      // the coupling scales with 1/rho

                const long qi = (g<0) ? L.idx(i,j,k) : L.idx(i+ol[0],j+ol[1],k+ol[2]);
                const long qj = (g<0) ? L.idx(J[0],J[1],J[2]) : L.idx(J[0]+ol[0],J[1]+ol[1],J[2]+ol[2]);
                const double ci = getc(U,L,qi,mplus[d]), cj = getc(U,L,qj,mminus[d]);

                setc(U,L,qi,mplus[d],ci*f);
                setc(U,L,qi,0,getc(U,L,qi,0)+ci-ci*f);
                setc(U,L,qj,mminus[d],cj*f);
                setc(U,L,qj,0,getc(U,L,qj,0)+cj-cj*f);
            }
        }
    }
}

// G 40: the level-0 rows of the coarse cells at the edges of the level-1 patches in the shadows:
// their coupling to the covered cell across the face folded into the diagonal (as pr_matrix for a
// local coarse cell; the composite operator adds the fluxes of the fine faces, pr_apply)
void cfd_amr::sh_folds()
{
    matrix_diag &M = a0->M;
    for(size_t r=0; r<pu_key.rq.size(); ++r)
    for(size_t q=0; q<pu_key.rq[r].size(); ++q)
    {
        const int n = row0[pu_key.rq[r][q]];
        if(n<0)
        continue;
        const int t = pu_key.rt[r][q];
        if(t%3==2)
        continue;
        const int d = t/6, dir = ((t/3)%2) ? 1 : -1;
        double &ccn = mcoef(M,n,d,-dir);
        if(p0->D32>0 || p0->X49>0)
        kc_row[std::make_pair(-1,n)].second += fabs(ccn);
        M.p[n] += ccn;
        ccn = 0.0;
    }
}

// G 40: the couplings of the level-0 multigrid at the edges of the level-1 patches, from the sums of
// kc of the shadows (collective)
void cfd_amr::sh_ks()
{
    cplan_xfer(pu_key,1,[this](int, int g) -> double* { return kval[g-npat].data(); });
    const int n[3] = {p0->knox,p0->knoy,p0->knoz};
    const int jk = p0->jmax*p0->kmax;
    for(size_t r=0; r<pu_key.rq.size(); ++r)
    for(size_t q=0; q<pu_key.rq[r].size(); ++q)
    {
        const int qq = pu_key.rq[r][q];
        const int ci[3] = {qq/jk + p0->imin, (qq%jk)/p0->kmax + p0->jmin, qq%p0->kmax + p0->kmin};
        const int t = pu_key.rt[r][q];
        const int d = t/6, dir = ((t/3)%2) ? 1 : -1, h = t%3;
        if(h==0)
        ks_apply(mg0,ci,d,dir,n,pu_key.rb[r][q]);
        else
        ks_half(mg0,ci,d,dir,h,n,pu_key.rb[r][q]);

        // D 32: the coarse rows folded by sh_folds (pr_rows_closed)
        if((p0->D32>0 || p0->X49>0) && h!=2 && row0[qq]>=0)
        kc_row[std::make_pair(-1,row0[qq])].first += pu_key.rb[r][q];
    }
}

// the cells around the patches: the vector of the patch of the same level, or the value of the
// coarser cell (the patch rows couple to the coarse cell across a patch edge); the level-0 halo
// the halos of vector k for the operator: the level-0 halo and the fills of the patches.  For the
// rows of the levels >= lmin only (pr_residual): the fills of the levels >= lmin - 1 (the coarse
// values the edges of level lmin read, with their transverse neighbours), the level-0 halo while
// level 1 is filled
void cfd_amr::pr_sync(int k, int lmin, bool sh1)
{
    pr_wait();
    PRS ps_(prc,PR_HALO);
    const std::function<double*(int,int)> fs = [this,k](int,int g) -> double* { return pvec(g,k); };

    // level projection (G 7 1): the patches of the level next to each other
    if(prl>0)
    {
        fill_cells(prl,1,fs);
        return;
    }

    // (the fills of level lmin - 1 as well: without them the coarse values across the edges of level
    // lmin are not those of the full apply, the results change)
    const int lf = MAX(lmin-1,1);
    if(lf<=1)
    pr_halo0(pfield(-1,k));

    // (the operator reaches one cell around a patch: the cells next to it)
    for(int l=lf; l<=maxlev; ++l)
    fill_cells(l,1,fs,false,1,sh1);
}

// the halo of a level-0 vector: the neighbour ranks, the periodic edges
void cfd_amr::pr_halo0(field &f)
{
    if(p0->mpi_size>1)
    pgc0->gcparax(p0,f,4);

    if(p0->periodic1>0 || p0->periodic2>0)
    {
        if(p0->mpi_size>1)
        pgc0->gcperiodicx(p0,f,4);
        if(p0->periodic1==1)
        pgc0->gc_periodic(p0,f,4,1);
        if(p0->periodic2==1 && p0->j_dir==1)
        pgc0->gc_periodic(p0,f,4,2);
    }
}

// y = A x on the leaf cells
// y = A x on the leaf cells; lmin > 0: the rows of the grids of the levels >= lmin only (the fine
// side of the edges of level lmin, both sides of the finer edges), the other rows of y left as they
// are (pr_residual: the residual of the levels a level solve reads)
void cfd_amr::pr_apply(int kx, int ky, int lmin)
{
    PRS ps_(prc,PR_OPERATOR);
    pr_sync(kx,lmin,true);

    for(int g : prg)
    {
        if(glevel(g)<lmin)
        continue;
        lexer *q = glex(g);
        const matrix_diag &M = gfd(g)->M;
        const double *x = pvec(g,kx);
        double *y = pvec(g,ky);
        const int sI = q->jmax*q->kmax;
        const int sJ = q->kmax;

        for(const cellrun &c : URUN(g))
        {
            const double *__restrict Mp=M.p.data()+c.r, *__restrict Mn=M.n.data()+c.r, *__restrict Ms=M.s.data()+c.r, *__restrict Mw=M.w.data()+c.r,
                         *__restrict Me=M.e.data()+c.r, *__restrict Mt=M.t.data()+c.r, *__restrict Mb=M.b.data()+c.r;
            const double *__restrict v = x+c.q;
            double *__restrict w = y+c.q;

            #pragma omp simd
            for(int n=0; n<c.n; ++n)
            w[n] = Mp[n]*v[n] + Mn[n]*v[n+sI] + Ms[n]*v[n-sI] + Mw[n]*v[n+sJ] + Me[n]*v[n-sJ] + Mt[n]*v[n+1] + Mb[n]*v[n-1];
        }

        if(prl<0)
        for(int qq : cq[g+1])
        y[qq] = 0.0;
    }

    // the level projection has no couplings across the patch edges (prescribed flux)
    if(prl>0)
    return;

    // G 40: the fluxes into the coarse cells of the shadows go to the ranks of those cells
    // (the shadows are level 0: their rows only with lmin 0)
    const std::function<field&(int)> fy = [this,ky](int g) -> field& { return pfield(g,ky); };
    if(place && lmin==0)
    {
        PRS sh_(prc,PR_SHADOW);
        sh_zero(pu_cc,fy);
    }

    for(const cfd_amr_cf &F : cf)
    {
        const int lf = glevel(F.pid);
        if(lf<lmin)
        continue;
        const double xs = pr_xs(F,kx);
        const double xf = pvec(F.pid,kx)[F.qf];
        // (F 41 1: the rows of the cells in the air p = 0; the ghost fluid method, gs and gf)
        if(F.fw)
        pvec(F.pid,ky)[F.qf] -= F.kf*F.gs*xs;
        if(lf-1>=lmin && F.cw)
        pvec(F.gc,ky)[F.qc] += F.kc*(F.gs*xs-F.gf*xf);
    }

    if(place && lmin==0)
    {
        PRS sh_(prc,PR_SHADOW);
        vector<std::function<field&(int)>> f(1,fy);
        sh_run(pu_cc,f,true);
    }
}

double cfd_amr::pr_dot(int ka, int kb)
{
    double s=0.0;
    for(int g : prg)
    {
        const double *a = pvec(g,ka), *b = pvec(g,kb);
        for(int qq : UQ(g))
        s += a[qq]*b[qq];
    }
    pr_wait();
    MPI_Allreduce(MPI_IN_PLACE,&s,1,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    return s;
}

void cfd_amr::pr_start()
{
    for(int g : prg)
    {
        const double *vb = pvec(g,NS);
        double *vr = pvec(g,NR), *vrh = pvec(g,NRH), *vp = pvec(g,NPV), *vv = pvec(g,NVV);
        for(int qq : UQ(g))
        {
            double r = vb[qq] - vv[qq];
            vr[qq] = r; vrh[qq] = r; vp[qq] = 0.0; vv[qq] = 0.0;
        }
    }
}

// a new start of the Krylov iteration from the residual it has (reefamr_krylov.h): at a breakdown of the
// recurrence and when the residual stands still
void cfd_amr::pr_restart()
{
    for(int g : prg)
    {
        const double *vr = pvec(g,NR);
        double *vrh = pvec(g,NRH), *vp = pvec(g,NPV), *vv = pvec(g,NVV);
        for(int qq : UQ(g))
        {
            vrh[qq] = vr[qq];
            vp[qq] = 0.0;
            vv[qq] = 0.0;
        }
    }
}

// after a composite solve: a residual that is not a number, or larger than that of no correction at
// all (a solve that diverged): the correction is taken back to zero.  The velocities of the stage stay
// as they are, the next projection takes their divergence; before, a correction of any size went into
// the pressure and the velocities.  A right-hand side that is not a number stops the run
bool cfd_amr::pr_reject(lexer *p, const char *what, int it, double bn, double &rn)
{
    if(!std::isfinite(bn))
    p->solver_error = 1;

    if(std::isfinite(rn) && rn<=bn)
    return false;

    for(int g : prg)
    {
        double *x = pvec(g,-1);
        for(int qq : UQ(g))
        x[qq] = 0.0;
    }

    if(p->mpirank==0)
    cout<<"CFD AMR WARNING - "<<what<<": the solve diverged (res "<<(bn>0.0 ? rn/bn : rn)<<" after "<<it
        <<" iterations), no pressure correction in this stage (step "<<p->count<<")"<<endl;

    rn = bn;
    return true;
}

void cfd_amr::pr_p(double beta, double om)
{
    for(int g : prg)
    {
        const double *vr = pvec(g,NR), *vv = pvec(g,NVV);
        double *vp = pvec(g,NPV);
        for(const cellrun &c : URUN(g))
        #pragma omp simd
        for(int qq=c.q; qq<c.q+c.n; ++qq)
        vp[qq] = vr[qq] + beta*(vp[qq] - om*vv[qq]);
    }
}

void cfd_amr::pr_s(double alp)
{
    for(int g : prg)
    {
        const double *vr = pvec(g,NR), *vv = pvec(g,NVV);
        double *vs = pvec(g,NS);
        for(const cellrun &c : URUN(g))
        #pragma omp simd
        for(int qq=c.q; qq<c.q+c.n; ++qq)
        vs[qq] = vr[qq] - alp*vv[qq];
    }
}

void cfd_amr::pr_x(double alp, double om)
{
    for(int g : prg)
    {
        const double *vph = pvec(g,NPH), *vsh = pvec(g,NSH), *vs = pvec(g,NS), *vt = pvec(g,NT);
        double *x = pvec(g,-1), *vr = pvec(g,NR);
        for(const cellrun &c : URUN(g))
        #pragma omp simd
        for(int qq=c.q; qq<c.q+c.n; ++qq)
        {
            x[qq] += alp*vph[qq] + om*vsh[qq];
            vr[qq] = vs[qq] - om*vt[qq];
        }
    }
}

// the composite residual r - A z into kt: leaf cells, then the cells under the patches of the levels
// above lmin from their children (finest first).  Only the rows of the levels >= lmin: the level
// solves that follow read no other (pr_apply with lmin; the same values as the full apply)
void cfd_amr::pr_residual(int kr, int kz, int kt, int lmin)
{
    PRS ps_(prc,PR_OPERATOR);
    pr_apply(kz,kt,lmin);
    for(int g=-1; g<(int)P.size(); ++g)
    {
        if(glevel(g)<lmin)
        continue;
        const double *r = pvec(g,kr);
        double *t = pvec(g,kt);
        for(const cellrun &c : lrun[g+1])
        #pragma omp simd
        for(int qq=c.q; qq<c.q+c.n; ++qq)
        t[qq] = r[qq] - t[qq];
    }
    vector<std::function<field&(int)>> cells, none;
    cells.push_back([this,kt](int g) -> field& { return pfield(g,kt); });
    PRS rs_(prc,PR_RESTRICT);
    for(int l=maxlev; l>lmin; --l)
    restrict_level(l,cells,none);
    pr_air_zero(kt,lmin);
}

// the ghost fluid method (F 41 1, 2, F 81 1): the row of a cell in the air is p = 0 with 1 on the
// diagonal.  A covered cell in the air can lie over fine cells in the water (their centres are
// nearer to the edge of the patch); the residual restricted into it from their rows (1/(rho h^2) on
// the diagonal) became the correction of that cell itself, and the V-cycle of the level carried it
// into the water next to the patch.  The preconditioner had eigenvalues with a negative real part
// then, and BiCGStab diverged (sloshing tank with three levels, the edge of the finest patch along
// the surface: 250 iterations, 1e3 m/s).  The correction of a cell in the air is 0
void cfd_amr::pr_air_zero(int k, int lmin)
{
    if(!gfm_single(p0))
    return;

    for(int g=-1; g<npat; ++g)
    {
        if(glevel(g)<lmin || cq[g+1].empty())
        continue;
        const double wet = pic_gfm_wet_level(glex(g));
        const field &phi = gfd(g)->phi;
        double *v = pvec(g,k);
        for(int qq : cq[g+1])
        if(phi.V[qq]<wet)
        v[qq] = 0.0;
    }
}

// the half width of the interface band of grid g (psi of its level; with G 28 the one width of the
// density on all levels)
double cfd_amr::psi_band(int g)
{
    return interface_band((g<0) ? p0 : glex(g));
}

// z = M^-1 r: one multiplicative FAC V-cycle over the levels.  Down (G 40 only): on every level,
// finest first, a V-cycle of the level (patch-local or joint) on the composite residual (the cells
// under a finer patch take the residual of the finer level); level 0: a V-cycle on the residual
// left; up: on every level, coarsest first, a V-cycle of the level on the residual left.  Every
// correction of a level goes at once into the finer levels under it (prolonged level by level, not
// in the interface band of the coarser level), so that the next residual is that of all
// corrections so far.  (With the correction of the down sweep kept on its level until the up
// sweep, the residual of the coarser levels did not see it under the finer patches and their
// corrections took it again: a static nested box without a density contrast took 4.7, 6.1, 12.3
// and 35 BiCGStab iterations with 1, 2, 3 and 4 refined levels, four adaptive levels with a free
// surface 67; with the corrections passed on 4.6-4.8, and 11.)
void cfd_amr::pr_prec(int kr, int kz)
{
    PRS ps_(prc,PR_PREC);
    const int KT = REEFAMR_NTMP;        // residual
    const int KC = REEFAMR_NVEC;        // the correction of a level, passed on to the finer levels

    // level projection (G 7 1): one patch-local V-cycle on every patch of the level
    if(prl>0)
    {
        for(int g : prg)
        {
            lexer *q = glex(g);
            std::fill(pvec(g,kz),pvec(g,kz)+(size_t)q->imax*q->jmax*q->kmax,0.0);
        }
        pr_level_solve(prl,kr,kz);
        return;
    }

    // (a patch: its cells and the layer around it, the cells the sweep reads and writes)
    auto zero_patch = [&](int id, double *v)
    {
        lexer *q = CP(id)->pp;
        for(int i=-1; i<=q->knox; ++i)
        for(int j=-1; j<=q->knoy; ++j)
        {
            const size_t a = cell_index(q,i,j,-1);
            std::fill(v+a,v+a+q->knoz+2,0.0);
        }
    };
    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = glex(g);
        double *z = pvec(g,kz), *c = pvec(g,KC);
        if(g<0 || g>=npat)
        {
            const size_t n = (size_t)q->imax*q->jmax*q->kmax;
            std::fill(z,z+n,0.0);
            std::fill(c,c+n,0.0);
            continue;
        }
        zero_patch(g,z);
        zero_patch(g,c);
    }

    // KC of a level: its cells around the patches (the slopes of the prolongation reach one cell)
    const std::function<double*(int,int)> fc = [this](int,int g) -> double* { return pvec(g,REEFAMR_NVEC); };

    // the correction of level l-1 (KC) prolonged into the patches of level l: added to z, and into
    // KC of level l (linear: the central differences of the parent, as prolong mode 0)
    auto into = [&](int l)
    {
        PRS pi_(prc,PR_PROLONG);
        for(int id : lev[l])
        {
            cfd_amr_patch *c = CP(id);
            lexer *pp = c->pp;
            double *z = pvec(id,kz);
            double *t = pvec(id,KC);
            zero_patch(id,t);
            // D 32: not into the cells with a face closed in a solid.  The coarser level casts the
            // solid at its own resolution (a slab or a pile thinner than one of its cells is not
            // closed there at all), so its correction runs through the solid and does not fit the
            // rows next to it; the level solve takes these cells from the residual alone, as the
            // cells in the interface band below (D 32 2, two levels over a pier: 60-70 BiCGStab
            // iterations per projection with it, 19-22 without; D 32 0: 10)
            vector<char> &cm = pr_cmask[id];
            if(p0->D32>0 && cm.empty())
            {
                cm.assign((size_t)pp->imax*pp->jmax*pp->kmax,0);
                fdm *af = c->a;
                for(int i=0; i<pp->knox; ++i)
                for(int j=0; j<pp->knoy; ++j)
                for(int k=0; k<pp->knoz; ++k)
                {
                    bool cl = solid_face_closed(pp,af,i,j,k,1,0,0) || solid_face_closed(pp,af,i,j,k,-1,0,0)
                           || solid_face_closed(pp,af,i,j,k,0,0,1) || solid_face_closed(pp,af,i,j,k,0,0,-1);
                    if(pp->j_dir==1)
                    cl = cl || solid_face_closed(pp,af,i,j,k,0,1,0) || solid_face_closed(pp,af,i,j,k,0,-1,0);
                    if(cl)
                    cm[cell_index(pp,i,j,k)] = 1;
                }
            }
            for(const r3patch::pblock &B : c->par)
            {
                lexer *q = glex(B.g);
                const double *f = pvec(B.g,KC);
                const double bw = psi_band(B.g);
                const long st[3] = {(long)q->jmax*q->kmax, (long)q->kmax, 1};
                int og[3];
                goff(B.g,og);
                int Pg[3];
                for(Pg[0]=B.lo[0]; Pg[0]<=B.hi[0]; ++Pg[0])
                for(Pg[1]=B.lo[1]; Pg[1]<=B.hi[1]; ++Pg[1])
                for(Pg[2]=B.lo[2]; Pg[2]<=B.hi[2]; ++Pg[2])
                {
                    const long qs = cell_index(q,Pg[0]-og[0],Pg[1]-og[1],Pg[2]-og[2]);
                    const double c0 = f[qs];
                    double sl[3];
                    for(int d=0; d<3; ++d)
                    sl[d] = (rr[d]==1) ? 0.0 : 0.5*((c0-f[qs-st[d]]) + (f[qs+st[d]]-c0));
                    for(int a=0; a<rr[0]; ++a)
                    for(int b=0; b<rr[1]; ++b)
                    for(int e=0; e<rr[2]; ++e)
                    {
                        const int i = Pg[0]*rr[0]+a-c->lo[0], j = Pg[1]*rr[1]+b-c->lo[1], k = Pg[2]*rr[2]+e-c->lo[2];
                        const int qq = cell_index(pp,i,j,k);
                        if(c->row[qq]<0)
                        continue;
                        // not inside the interface band of the coarser level: there its density is
                        // smeared over its own band (psi of each level), the fine cell is water or air,
                        // and the coarse correction does not fit the fine rows (with 4 levels and a
                        // free surface in the patches the composite BiCGStab diverged, 250 iterations);
                        // the level solve takes these cells from the residual alone.
                        // Not with G 28: one width of the density on all levels, a coarse and a fine
                        // cell at the same distance from the free surface have the same density, and
                        // the coarse correction fits the fine rows in the band as well.  The band is
                        // then psi_rho on every level, up to 8 fine cells to each side of the free
                        // surface (G 28 3, three levels) that got no coarse correction (wave tank
                        // with three levels, G 28 3: 5.0 -> 4.4 iterations; without G 28 the same
                        // change costs iterations, 5.8 -> 6.6)
                        if(p0->F30>0 && p0->psi_rho<=0.0 && fabs(c->a->phi(i,j,k))<bw)
                        continue;
                        if(!cm.empty() && cm[qq])
                        continue;
                        double v = c0;
                        v += sl[0]*(a==0 ? -0.25 : 0.25);
                        v += sl[1]*(b==0 ? -0.25 : 0.25);
                        v += sl[2]*(e==0 ? -0.25 : 0.25);
                        t[qq] = v;
                        z[qq] += v;
                    }
                }
            }
        }
    };

    // the correction of level l (KC) into all finer levels
    auto pass_on = [&](int l)
    {
        for(int lv=l+1; lv<=maxlev; ++lv)
        {
            into(lv);
            if(lv<maxlev)
            {
                PRS pf_(prc,PR_CFILL);
                fill_cells(lv,1,fc,false,1,true);
            }
        }
    };

    // a V-cycle of level l on the residual kt, its correction passed on to the finer levels
    auto level_solve = [&](int l, int kt)
    {
        if(l==maxlev)
        {
            pr_level_solve(l,kt,kz);
            return;
        }
        for(int id : lev[l])
        zero_patch(id,pvec(id,KC));
        pr_level_solve(l,kt,kz,KC);
        {
            PRS pf_(prc,PR_CFILL);
            fill_cells(l,1,fc,false,1,true);
        }
        pass_on(l);
    };

    // G 48 2: the residual of every level on its own rows only.  The cycle below (G 48 0) takes
    // the composite residual three times with two refined levels: before level 0 (z is zero there:
    // the residual is r), before level 1 on the rows of the levels 1 and 2, before level 2 on its
    // rows; with the finest level holding most of the cells that is three passes over it for one
    // V-cycle on it.  Here:
    //   - the right-hand side of a level is r on its leaf cells and r restricted from the finer
    //     levels under their patches (into kr itself: the cells under the patches are not part of
    //     the Krylov vectors), once per cycle
    //   - level 0: a V-cycle on that right-hand side, from zero
    //   - level l = 1, 2, ..: the solution of level l-1 (KC, on all its rows) prolonged into the
    //     patches, then the residual of the rows of level l with it: the leaf rows as in the
    //     composite operator, but the flux through a face of a finer patch from the covered cell
    //     behind it instead of the fine cells (the couplings of the multigrid of the level there,
    //     pr_matrix); the rows under the finer patches those of the level, with that flux.  Then
    //     the V-cycles of the level on it (pr_level_solve, as before)
    // Every row of every grid is taken once per cycle.  The residual under the finer patches is
    // that of the operator of the coarser level, not the restricted residual of the finer one:
    // the same V-cycles per iteration, the same or up to 15 % fewer iterations (four adaptive
    // levels 7.3 instead of 7.8, 3D waves with two levels 6.2 instead of 7.0; validation
    // CFD AMR speed/02)
    if(p0->G48==2)
    {
        const std::function<double*(int,int)> fz = [this,kz](int,int g) -> double* { return pvec(g,kz); };

        {
            vector<std::function<field&(int)>> cells, none;
            cells.push_back([this,kr](int g) -> field& { return pfield(g,kr); });
            PRS rs_(prc,PR_RESTRICT);
            for(int g=-1; g<(int)P.size(); ++g)
            {
                double *r = pvec(g,kr);
                for(int qq : cq[g+1])
                r[qq] = 0.0;
            }
            for(int l=maxlev; l>0; --l)
            restrict_level(l,cells,none);
            pr_air_zero(kr,0);
        }

        // level 0
        {
            PRS p0_(prc,PR_L0CYCLE);
            sc_level &L = mg0->fine();
            const double *r = pvec(-1,kr);
            double *z = pvec(-1,kz);
            double *c = pvec(-1,KC);
            std::fill(L.u.begin(),L.u.end(),0.0);
            std::fill(L.f.begin(),L.f.end(),0.0);
            for(size_t n=0; n<l0a.size(); ++n)
            L.f[l0a[n]] = r[l0f[n]];

            {
                PRS pw_(prc,PR_WAIT);
                lbar();
            }
            pr_wait();
            const double t0 = MPI_Wtime();
            mg0->vcycle(0,1,1);
            tp[1] += MPI_Wtime()-t0;

            for(size_t n=0; n<l0a.size(); ++n)
            {
                z[l0f[n]] += L.u[l0a[n]];
                c[l0f[n]] = L.u[l0a[n]];
            }

            pr_halo0(pfield(-1,KC));
            pr_halo0(pfield(-1,kz));
        }

        // G 40: the solution of level 0 in the shadows
        if(place)
        {
            PRS sh_(prc,PR_SHADOW);
            vector<std::function<field&(int)>> f(1,[this](int g) -> field& { return pfield(g,REEFAMR_NVEC); });
            sh_down_f(f);
        }

        // (the fine faces of a coarse face)
        const double nfi[3] = {1.0/double(rr[1]*rr[2]), 1.0/double(rr[0]*rr[2]), 1.0/double(rr[0]*rr[1])};

        for(int l=1; l<=maxlev; ++l)
        {
            // z and KC of level l: the solution of level l-1
            into(l);
            {
                PRS pf_(prc,PR_CFILL);
                fill_cells(l,1,fz,false,1,true);
            }

            {
                PRS po_(prc,PR_OPERATOR);
                for(int id : lev[l])
                {
                    lexer *q = glex(id);
                    const matrix_diag &M = gfd(id)->M;
                    const double *x = pvec(id,kz), *r = pvec(id,kr);
                    double *t = pvec(id,KT);
                    const int sI = q->jmax*q->kmax;
                    const int sJ = q->kmax;
                    const vector<int> &LQ = aq[id+1], &LR = ar[id+1];
                    const double *Mp=M.p.data(), *Mn=M.n.data(), *Ms=M.s.data(), *Mw=M.w.data(), *Me=M.e.data(), *Mt=M.t.data(), *Mb=M.b.data();

                    for(size_t n=0; n<LQ.size(); ++n)
                    {
                        const int qq = LQ[n], m = LR[n];
                        t[qq] = r[qq] - (Mp[m]*x[qq] + Mn[m]*x[qq+sI] + Ms[m]*x[qq-sI] + Mw[m]*x[qq+sJ] + Me[m]*x[qq-sJ] + Mt[m]*x[qq+1] + Mb[m]*x[qq-1]);
                    }
                }

                for(const cfd_amr_cf &F : cf)
                {
                    const int lf = glevel(F.pid);

                    // a fine row of the level at its edge: the coarse value at its position
                    // (F 41 1: the ghost fluid method across the face as in pr_apply)
                    if(lf==l && F.fw)
                    pvec(F.pid,KT)[F.qf] += F.kf*F.gs*pr_xs(F,kz);

                    // a face of a finer patch: the coarse row (its coupling across the face is folded
                    // into its diagonal, pr_matrix) and the row of the covered cell (the coupling of
                    // the level, cp) take the flux kc of the fine face between the two of them
                    if(lf==l+1 && F.cw)
                    {
                        const double zc = pvec(F.gc,kz)[F.qc], zp = pvec(F.gp,kz)[F.qp];
                        pvec(F.gc,KT)[F.qc] -= F.kc*(zc-zp);

                        const int rp = (F.gp<0) ? row0[F.qp] : CP(F.gp)->row[F.qp];
                        if(rp>=0)
                        {
                            const double cp = mcoef(gfd(F.gp)->M,rp,F.d,F.dir);
                            pvec(F.gp,KT)[F.qp] -= (F.kc + cp*nfi[F.d])*(zp-zc);
                        }
                    }
                }
            }

            pr_level_solve(l,KT,kz,KC);

            if(l<maxlev)
            {
                PRS pf_(prc,PR_CFILL);
                fill_cells(l,1,fc,false,1,true);
            }
        }
        return;
    }

    // down (the finest level: z = 0, the residual is r), only with G 40.  Without the down sweep
    // (a V(0,2) cycle over the levels) each solve needs 0.5-1 iterations more with one or two levels
    // but every iteration half the patch V-cycles and composite residuals: the 67 CFD AMR cases 4.5 %
    // faster, four adaptive levels 8.7 iterations instead of 10.4 (20 -> 12 s).  With G 40 the down
    // sweep was kept (the dam break on 2 and 3 ranks: 7.6 and 8.2 iterations with it, 12 and 14
    // without); G 48 1 keeps it, G 48 0 leaves it out.  Measured with the parts of the
    // projection (validation 60): without it the scaled pier on 2 ranks takes 11 instead of 13
    // iterations and 34 % less time in the projection, the adaptive dam break on 2 ranks 17 instead
    // of 13 iterations and 29 % less time; on 3 ranks (on 2 cores) 13-16 instead of 8 iterations and
    // 55 % more time.  With a core per rank every run of validation 65 was faster without it (the
    // pier 1.04-1.08 times the time of G 40 0 instead of 1.40, the off-centre pier and the dam break
    // faster than G 40 0): G 48 0 is the default
    if(place && p0->G48==1)
    for(int l=maxlev; l>=1; --l)
    {
        if(l<maxlev)
        pr_residual(kr,kz,KT,l);
        level_solve(l,(l==maxlev) ? kr : KT);
    }

    // level 0.  Without the down sweep z is still zero here: the composite residual is r itself,
    // restricted under the patches (pr_residual without the operator and the halo fills of z = 0:
    // r - 0, the same values bit by bit).  One composite operator less per cycle, of 2 + G 1 with
    // the one of BiCGStab (wave tank, level 0 800 x 40 with a refined band, one rank: 3 % of the
    // time of the projections)
    if(place)
    pr_residual(kr,kz,KT,0);
    else
    {
        for(int g=-1; g<(int)P.size(); ++g)
        {
            const double *r = pvec(g,kr);
            double *t = pvec(g,KT);
            for(int qq : lq[g+1])
            t[qq] = r[qq];
        }
        vector<std::function<field&(int)>> cells, none;
        cells.push_back([this,KT](int g) -> field& { return pfield(g,KT); });
        PRS rs_(prc,PR_RESTRICT);
        for(int l=maxlev; l>0; --l)
        restrict_level(l,cells,none);
        pr_air_zero(KT,0);
    }
    {
        PRS p0_(prc,PR_L0CYCLE);
        sc_level &L = mg0->fine();
        double *t = pvec(-1,KT);
        double *z = pvec(-1,kz);
        double *c = pvec(-1,KC);
        std::fill(L.u.begin(),L.u.end(),0.0);
        std::fill(L.f.begin(),L.f.end(),0.0);
        for(size_t n=0; n<l0a.size(); ++n)
        L.f[l0a[n]] = t[l0f[n]];

        {
            PRS pw_(prc,PR_WAIT);
            lbar();
        }
        pr_wait();
        const double t0 = MPI_Wtime();
        mg0->vcycle(0,1,1);
        tp[1] += MPI_Wtime()-t0;

        for(size_t n=0; n<l0a.size(); ++n)
        {
            z[l0f[n]] += L.u[l0a[n]];
            c[l0f[n]] = L.u[l0a[n]];
        }

        pr_halo0(pfield(-1,KC));
    }

    // G 40: the correction of level 0 in the shadows
    if(place)
    {
        PRS sh_(prc,PR_SHADOW);
        vector<std::function<field&(int)>> f(1,[this](int g) -> field& { return pfield(g,REEFAMR_NVEC); });
        sh_down_f(f);
    }
    pass_on(0);

    // up
    for(int l=1; l<=maxlev; ++l)
    {
        pr_residual(kr,kz,KT,l);
        level_solve(l,KT);
    }
}

// G 40: the overlap of every patch multigrid: OV cells (the cells around the patch) across a side of
// the patch where it meets a patch of its level (copied from that patch, kind 0 or 2).  The
// preconditioner is then a restricted additive Schwarz across the cuts between the patches (the
// right-hand side and the rows in the overlap from the patch there, the correction kept inside
// the patch): the patch-local V-cycles with zero correction at the cut (block Jacobi) took 60
// BiCGStab iterations with four units side by side in the dam break, 11 with an overlap of 2
// cells, 9 with 3 (G 40 0 on four ranks: 10)
void cfd_amr::pr_overlap()
{
    const int OV = 3;
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        for(int d=0; d<3; ++d)
        c->olo[d] = c->ohi[d] = 0;
        if(!place && !(pr_ras() && lmg_of[id]<0))
        continue;
        const int n[3] = {pp->knox,pp->knoy,pp->knoz};
        for(int d=0; d<3; ++d)
        {
            if(rr[d]!=2 || pr_wrap(id,d))
            continue;
            for(int side=0; side<2; ++side)
            {
                bool sib = false;
                int a[3] = {0,0,0}, b[3] = {n[0]-1,n[1]-1,n[2]-1};
                a[d] = b[d] = (side==0) ? -1 : n[d];
                int I[3];
                for(I[0]=a[0]; I[0]<=b[0] && !sib; ++I[0])
                for(I[1]=a[1]; I[1]<=b[1] && !sib; ++I[1])
                for(I[2]=a[2]; I[2]<=b[2] && !sib; ++I[2])
                {
                    const int k = c->mkind[cell_index(pp,I[0],I[1],I[2])];
                    if(k==0 || k==2)
                    sib = true;
                }
                if(sib)
                (side==0 ? c->olo[d] : c->ohi[d]) = OV;
            }
        }
    }
}

// G 40: the matrix rows of the patches (level l, all for l < 0) in their kc7 fields, filled into the
// cells around the patches next to them (collective)
void cfd_amr::pr_coef_fill(int l)
{
    for(int lv=1; lv<=maxlev; ++lv)
    {
        if(l>=0 && lv!=l)
        continue;
        for(int id : lev[lv])
        {
            cfd_amr_patch *c = CP(id);
            lexer *pp = c->pp;
            const matrix_diag &M = c->a->M;
            for(field4 *f : c->kc7)
            std::fill(f->V,f->V+(size_t)pp->imax*pp->jmax*pp->kmax,0.0);
            for(int i=0; i<pp->knox; ++i)
            for(int j=0; j<pp->knoy; ++j)
            for(int k=0; k<pp->knoz; ++k)
            {
                const int qq = cell_index(pp,i,j,k);
                const int r = c->row[qq];
                if(r<0)
                continue;
                c->kc7[0]->V[qq] = M.p[r]; c->kc7[1]->V[qq] = M.n[r]; c->kc7[2]->V[qq] = M.s[r];
                c->kc7[3]->V[qq] = M.w[r]; c->kc7[4]->V[qq] = M.e[r]; c->kc7[5]->V[qq] = M.t[r]; c->kc7[6]->V[qq] = M.b[r];
            }
        }
        fill_cells(lv,7,[this](int m, int g) -> double* { return CP(g)->kc7[m]->V; },true);
    }
}

// a patch over the whole length of a periodic direction d (x, y): its multigrid is periodic there
// (no overlap there), its margin across the edge is the patch itself
bool cfd_amr::pr_wrap(int id, int d) const
{
    const r3patch *c = P[id];
    if(d>1 || !per[d])
    return false;
    return c->lo[d]==0 && c->hi[d]==gn(c->lev,d)-1;
}

void cfd_amr::pr_patch_mg(int id, double dshift)
{
    cfd_amr_patch *c = CP(id);
    lexer *pp = c->pp;
    sc_level &L = c->mg->fine();
    pr_clear(L);
    const matrix_diag &M = c->a->M;
    const int nx=pp->knox, ny=pp->knoy, nz=pp->knoz;
    const int *ol = c->olo, *oh = c->ohi;

    if(ol[0]+ol[1]+ol[2]+oh[0]+oh[1]+oh[2]==0)
    {
        const bool wx = pr_wrap(id,0), wy = pr_wrap(id,1);   // (periodic over the whole patch)
        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        for(int k=0; k<nz; ++k)
        {
            const long q = L.idx(i,j,k);
            const int r = c->row[cell_index(pp,i,j,k)];
            if(r<0)
            {
                pr_coef(c->mg,L,q,1.0,0.0,0.0,0.0,0.0,0.0,0.0);
                continue;
            }
            pr_coef(c->mg,L,q,(dshift==1.0) ? M.p[r] : M.p[r]*dshift,
                    (i+1<nx || wx) ? M.n[r] : 0.0, (i>0 || wx) ? M.s[r] : 0.0,
                    (j+1<ny || wy) ? M.w[r] : 0.0, (j>0 || wy) ? M.e[r] : 0.0,
                    (k+1<nz) ? M.t[r] : 0.0, (k>0) ? M.b[r] : 0.0);
            L.act[q] = 1;
        }
        return;
    }

    // with the overlap: the cells of the patch and those of the patches next to it in the box
    auto in = [&](int i, int j, int k) { return i>=0 && i<nx && j>=0 && j<ny && k>=0 && k<nz; };
    auto row_o = [&](int i, int j, int k) -> bool     // an overlap cell with a row of the patch there
    {
        if(i<-ol[0] || i>=nx+oh[0] || j<-ol[1] || j>=ny+oh[1] || k<-ol[2] || k>=nz+oh[2] || in(i,j,k))
        return false;
        const int qq = cell_index(pp,i,j,k);
        return (c->mkind[qq]==0 || c->mkind[qq]==2) && pp->flag4[qq]>0;
    };
    // (a direction over which the patch is periodic over itself: no overlap there, the couplings
    // across the edge kept)
    const bool wx = pr_wrap(id,0), wy = pr_wrap(id,1);
    auto keep = [&](int i, int j, int k)
    {
        if(wx) i = (i+nx)%nx;
        if(wy) j = (j+ny)%ny;
        return in(i,j,k) || row_o(i,j,k);
    };

    for(int i=-ol[0]; i<nx+oh[0]; ++i)
    for(int j=-ol[1]; j<ny+oh[1]; ++j)
    for(int k=-ol[2]; k<nz+oh[2]; ++k)
    {
        const long q = L.idx(i+ol[0],j+ol[1],k+ol[2]);
        const int qq = cell_index(pp,i,j,k);
        double cc[7];
        if(in(i,j,k))
        {
            const int r = c->row[qq];
            if(r<0)
            {
                pr_coef(c->mg,L,q,1.0,0.0,0.0,0.0,0.0,0.0,0.0);
                continue;
            }
            cc[0]=M.p[r]; cc[1]=M.n[r]; cc[2]=M.s[r]; cc[3]=M.w[r]; cc[4]=M.e[r]; cc[5]=M.t[r]; cc[6]=M.b[r];
        }
        else if(row_o(i,j,k))
        {
            for(int m=0; m<7; ++m)
            cc[m] = c->kc7[m]->V[qq];
        }
        else
        {
            pr_coef(c->mg,L,q,1.0,0.0,0.0,0.0,0.0,0.0,0.0);
            continue;
        }
        pr_coef(c->mg,L,q,cc[0]*dshift,
                keep(i+1,j,k) ? cc[1] : 0.0, keep(i-1,j,k) ? cc[2] : 0.0,
                keep(i,j+1,k) ? cc[3] : 0.0, keep(i,j-1,k) ? cc[4] : 0.0,
                keep(i,j,k+1) ? cc[5] : 0.0, keep(i,j,k-1) ? cc[6] : 0.0);
        L.act[q] = 1;
    }
}

// patch-local V-cycle with the right-hand side kt on the patch rows, added to z (and to kc)
void cfd_amr::pr_patch_solve(int id, int kt, int kz, int kc)
{
    const double t0 = MPI_Wtime();
    cfd_amr_patch *c = CP(id);
    lexer *pp = c->pp;
    const double *t = pvec(id,kt);
    double *z = pvec(id,kz);
    double *cc = (kc>=0) ? pvec(id,kc) : nullptr;
    sc_level &L = c->mg->fine();
    const int *ol = c->olo, *oh = c->ohi;

    std::fill(L.u.begin(),L.u.end(),0.0);
    std::fill(L.f.begin(),L.f.end(),0.0);
    for(int i=0; i<pp->knox; ++i)
    for(int j=0; j<pp->knoy; ++j)
    for(int k=0; k<pp->knoz; ++k)
    {
        const int qq = cell_index(pp,i,j,k);
        if(c->row[qq]>=0)
        L.f[L.idx(i+ol[0],j+ol[1],k+ol[2])] = t[qq];
    }
    // G 40: the overlap (the cells of the patches next to it, their right-hand side filled)
    if(ol[0]+ol[1]+ol[2]+oh[0]+oh[1]+oh[2]>0)
    for(int i=-ol[0]; i<pp->knox+oh[0]; ++i)
    for(int j=-ol[1]; j<pp->knoy+oh[1]; ++j)
    for(int k=-ol[2]; k<pp->knoz+oh[2]; ++k)
    {
        if(i>=0 && i<pp->knox && j>=0 && j<pp->knoy && k>=0 && k<pp->knoz)
        continue;
        const int qq = cell_index(pp,i,j,k);
        if((c->mkind[qq]==0 || c->mkind[qq]==2) && pp->flag4[qq]>0)
        L.f[L.idx(i+ol[0],j+ol[1],k+ol[2])] = t[qq];
    }

    c->mg->vcycle(0,2,2);

    for(int i=0; i<pp->knox; ++i)
    for(int j=0; j<pp->knoy; ++j)
    for(int k=0; k<pp->knoz; ++k)
    {
        const int qq = cell_index(pp,i,j,k);
        if(c->row[qq]<0)
        continue;
        const double u = L.u[L.idx(i+ol[0],j+ol[1],k+ol[2])];
        z[qq] += u;
        if(cc)
        cc[qq] += u;
    }
    tp[0] += MPI_Wtime()-t0;
}

namespace
{
struct pr_space
{
    static const int B=NS, R=NR, RH=NRH, PV=NPV, VV=NVV, S=NS, T=NT, PH=NPH, SH=NSH;
    cfd_amr *a;
    void apply(int x, int y) { a->pr_apply(x,y); }
    void prec(int r, int z) { a->pr_prec(r,z); }
    double dot(int x, int y) { return a->pr_dot(x,y); }
    void op_start() { a->pr_start(); }
    void op_p(double beta, double om) { a->pr_p(beta,om); }
    void op_s(double alp) { a->pr_s(alp); }
    void op_x(double alp, double om) { a->pr_x(alp,om); }
    void op_restart() { a->pr_restart(); }
};

// a composite solve that did not converge: the iteration limit N 46 reached above the tolerance,
// or a residual that is not a number (reefamr_bicgstab leaves its loop on NaN as on convergence: a
// breakdown of the recurrence or a NaN in the matrix or the right-hand side went on without a
// word, the first sign the velocities some steps later).  As the uniform solver (reefmg.cpp) and
// the refinement of NHFLOW and FNPF do
void pr_warn(lexer *p, const char *what, int it, double tol, double bn, double rn)
{
    if(p->mpirank!=0)
    return;
    if(!std::isfinite(rn) || !std::isfinite(bn))
    cout<<"CFD AMR WARNING - "<<what<<": the residual is not a number after "<<it<<" iterations (step "<<p->count<<")"<<endl;
    else if(it>=p->N46 && bn>0.0 && rn/bn>tol)
    cout<<"CFD AMR WARNING - "<<what<<": iteration limit N 46 = "<<p->N46<<" reached, res "<<rn/bn<<" (step "<<p->count<<")"<<endl;
}

}

// the faces at the patch edges after the solve: corrected with the flux of the composite rows
void cfd_amr::pr_correct(int s)
{
    const double alpha = mom0->amr_alpha(s);

    for(const cfd_amr_cf &F : cf)
    {
        const double xf = pvec(F.pid,-1)[F.qf];
        const double xc = pr_xs(F,-1);
        field &ff = CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s);
        // (D 32: kf 0 on a face closed in a solid, its velocity stays F.ustar = 0)
        if(F.kf==0.0)
        {
        ff(F.ff[0],F.ff[1],F.ff[2]) = F.ustar;
        continue;
        }
        const double rof = F.ap/(F.kf*F.dist*F.dxnf);
        // (F 41: the ghost fluid method across the face, gs and gf of pr_weights)
        ff(F.ff[0],F.ff[1],F.ff[2]) = F.ustar - double(F.dir)*alpha*p0->dt*(F.gs*xc-F.gf*xf)/(F.dist*rof);
    }
}

// The composite solve starts from the solution of the same stage of the last step: the right-hand side of a
// stage changes little from step to step, and from zero the solver needed 5.1 BiCGStab iterations where it
// needs 3.6 from there (deep wave tank, one level; adaptive dam break 5.8 -> 5.0).  The values are kept by
// the place of the cells (level and index), so they outlast a regrid: a leaf cell takes the value the cell
// at its place had, zero where there was none on this rank (a new patch, a patch that came from another
// rank).  Any start is a valid one: the solve ends at the same tolerance N 44, relative to the right-hand
// side.  Not for the level projections of G 7 1
void cfd_amr::ws_save(int s, bool ok)
{
    if(s<0 || s>=4)
    return;
    std::vector<ws_box> &W = ws_old[s];
    W.clear();
    if(!ok)
    return;
    W.resize(npat+1);
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        ws_box &B = W[g+1];
        int og[3];
        goff(g,og);
        B.lev = glevel(g);
        B.n[0] = q->knox; B.n[1] = q->knoy; B.n[2] = q->knoz;
        for(int d=0; d<3; ++d)
        B.lo[d] = og[d];
        B.v.assign((size_t)B.n[0]*B.n[1]*B.n[2],0.0);

        // the leaf cells of the grid (lq: their indices as cell_index)
        const double *x = pvec(g,-1);
        const int sI = q->jmax*q->kmax, sJ = q->kmax;
        for(int qq : lq[g+1])
        {
            const int i = qq/sI + q->imin, j = (qq%sI)/sJ + q->jmin, k = qq%sJ + q->kmin;
            if(i<0 || i>=B.n[0] || j<0 || j>=B.n[1] || k<0 || k>=B.n[2])
            continue;
            B.v[((size_t)i*B.n[1]+j)*B.n[2]+k] = x[qq];
        }
    }
}

bool cfd_amr::ws_restore(int s)
{
    if(s<0 || s>=4 || ws_old[s].empty())
    return false;
    const std::vector<ws_box> &W = ws_old[s];
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        int og[3];
        goff(g,og);
        const int lv = glevel(g);
        double *x = pvec(g,-1);
        const int sI = q->jmax*q->kmax, sJ = q->kmax;
        int last = -1;
        for(int qq : lq[g+1])
        {
            const int G[3] = {qq/sI + q->imin + og[0], (qq%sI)/sJ + q->jmin + og[1], qq%sJ + q->kmin + og[2]};
            auto holds = [&](int b)
            {
                const ws_box &B = W[b];
                return B.lev==lv && G[0]>=B.lo[0] && G[0]<B.lo[0]+B.n[0] && G[1]>=B.lo[1] && G[1]<B.lo[1]+B.n[1]
                                 && G[2]>=B.lo[2] && G[2]<B.lo[2]+B.n[2];
            };
            int b = (last>=0 && holds(last)) ? last : -1;
            if(b<0)
            for(int c=0; c<(int)W.size(); ++c)
            if(holds(c))
            {
                b = c;
                break;
            }
            if(b<0)
            continue;
            last = b;
            const ws_box &B = W[b];
            x[qq] = B.v[((size_t)(G[0]-B.lo[0])*B.n[1]+(G[1]-B.lo[1]))*B.n[2]+(G[2]-B.lo[2])];
        }
    }
    return true;
}

// the projection of stage s on all grids
void cfd_amr::pr_project(lexer *p, ghostcell *pgc, int s, const std::function<void()> *src)
{
    PRS ps_(prc,PR_ASSEMBLY,true);
    const double alpha = mom0->amr_alpha(s);
    const double t0 = MPI_Wtime();

    // the stage velocities of the patches of the same level next to each other, then the faces at
    // the patch edges
    if(src==nullptr)
    {
    fill_vel_after(s);
    pr_predict(s);
    }

    // a right-hand side of its own: from rest, the weights of the faces at the patch edges alone
    else
    {
    pr_apertures();
    pr_weights();
    for(cfd_amr_cf &F : cf)
    F.ustar = 0.0;
    }

    field &u0 = mom0->amr_velout(a0,0,s), &v0 = mom0->amr_velout(a0,1,s), &w0 = mom0->amr_velout(a0,2,s);

    // F 41 1: the faces at the patch edges are assembled by the composite operator (pr_matrix,
    // pr_apply), with the ghost fluid method across them; the rows of each grid (pic_gfm_matrix)
    // leave them: the fine cell to the cell around the patch, the coarse cell to the covered one
    std::set<std::array<int,5>> gfm_edge;
    std::map<lexer*,int> gfm_grid;
    const std::function<bool(lexer*,int,int,int,int)> gfm_keep = [&](lexer *q, int i, int j, int k, int sd) -> bool
    {
        const auto it = gfm_grid.find(q);
        return it!=gfm_grid.end() && gfm_edge.count({it->second,i,j,k,sd})>0;
    };
    if(gfm_single(p0))
    {
        for(int g=-1; g<npat; ++g)
        gfm_grid[glex(g)] = g;
        for(const cfd_amr_cf &F : cf)
        {
            gfm_edge.insert({F.pid,F.fi[0],F.fi[1],F.fi[2],2*F.d+(F.dir>0 ? 0 : 1)});
            gfm_edge.insert({F.gc,F.ci[0],F.ci[1],F.ci[2],2*F.d+(F.dir>0 ? 1 : 0)});
        }

        // G 40: the coarse cells of the edges of the level-1 patches are in the shadows; the level-0
        // cells of this rank at the edges of patches on other ranks, from the keys (the cells whose
        // rows fold the face, sh_folds)
        if(place)
        {
            const int jk = p0->jmax*p0->kmax;
            for(size_t r=0; r<pu_key.rq.size(); ++r)
            for(size_t q=0; q<pu_key.rq[r].size(); ++q)
            {
                const int t = pu_key.rt[r][q];
                if(t%3==2)
                continue;
                const int qq = pu_key.rq[r][q];
                const int d = t/6, dir = ((t/3)%2) ? 1 : -1;
                gfm_edge.insert({-1,qq/jk + p0->imin,(qq%jk)/p0->kmax + p0->jmin,qq%p0->kmax + p0->kmin,2*d+(dir>0 ? 1 : 0)});
            }
        }
        pic_gfm_keep(&gfm_keep);
    }

    pr_shares();

    pflow0->pressure_io(p,a0,pgc);
    press0->amr_prepare(p,a0,pois0,pgc,u0,v0,w0,alpha);

    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        c->pflow->pressure_io(c->pp,c->a,pgc);
        c->ppress->amr_prepare(c->pp,c->a,c->ppois,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s),alpha);
    }
    pic_gfm_keep(nullptr);

    if(src!=nullptr)
    (*src)();

    pr_matrix(s);

    // right-hand side into NS, A x0 into NVV (x0 = 0: pcorr cleared by pjm_corr::rhs)
    for(int g=-1; g<npat; ++g)
    {
        const double *R = gfd(g)->rhsvec.V.data();
        double *b = pvec(g,NS);
        for(size_t n=0; n<lq[g+1].size(); ++n)
        b[lq[g+1][n]] = R[lr[g+1][n]];
        for(int qq : cq[g+1])
        b[qq] = 0.0;
    }

    pr_compatible();

    // x0: the solution of this stage in the last step (ws_restore)
    const bool ws_x0 = src==nullptr && ws_restore(s);

    pr_apply(-1,NVV);

    // (a start that leaves a larger residual than zero does: from zero)
    if(ws_x0)
    {
        double sb=0.0, sr=0.0;
        for(int g=-1; g<npat; ++g)
        {
            const double *vb = pvec(g,NS), *vv = pvec(g,NVV);
            for(int qq : lq[g+1])
            {
                sb += vb[qq]*vb[qq];
                sr += (vb[qq]-vv[qq])*(vb[qq]-vv[qq]);
            }
        }
        sb = pgc->globalsum(sb);
        sr = pgc->globalsum(sr);
        if(!(sr<sb))
        for(int g=-1; g<npat; ++g)
        {
            double *x = pvec(g,-1), *vv = pvec(g,NVV);
            for(int qq : lq[g+1])
            {
                x[qq] = 0.0;
                vv[qq] = 0.0;
            }
        }
    }

    double bn, rn;
    pr_space sp{this};
    int it;
    {
        PRS pk_(prc,PR_KRYLOV);
        it = reefamr_bicgstab(sp,p->N44,p->N46,bn,rn,&tm[5],&tm[6],nullptr,0.0,nullptr,p->G48==2);
    }
    const bool rejected = pr_reject(p,"composite projection",it,bn,rn);
    if(src==nullptr)
    ws_save(s,!rejected);

    pr_warn(p,"composite projection",it,p->N44,bn,rn);
    pr_it_last = it;
    pr_it_total += it;
    ++pr_solves;
    pr_res_last = bn>0.0 ? rn/bn : 0.0;
    p->solveriter = it;
    p->poissoniter = it;
    p->final_res = pr_res_last;

    PRS pf_(prc,PR_FINISH);
    pr_sync(-1);

    // pressure and velocities of every grid
    press0->amr_finish(p,a0,pgc,u0,v0,w0,alpha);

    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        c->ppress->amr_finish(c->pp,c->a,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s),alpha);
    }

    fill_vel_after(s);
    pr_correct(s);

    if(src!=nullptr)
    {
    restrict_vel(s);
    cf_coarse_faces(s);
    p->poissontime += MPI_Wtime()-t0;
    return;
    }

    mom0->amr_project_after(p,a0,pgc,u0,v0,w0);
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        patch_relax_vel(id,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s));
        m->amr_project_after(c->pp,c->a,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s));
    }

    // F 41 1, 2: the velocity of the water extended into the air on the patches, level by level
    single_extend(pgc,s);

    // F 81 1: on all grids, with the velocities of the particles
    if(pic!=nullptr)
    pic->air(s);

    restrict_vel(s);
    cf_coarse_faces(s);

    // all projections of the step (the driver prints the sum and resets it)
    p->poissontime += MPI_Wtime()-t0;
}

// X 49: the shares of the faces that the forcing of the bodies took (fbw1-3) in the cells around the patches from the
// patches of the same level next to them.  Each patch had them from its own faces only (update_forcing extends its last value
// outwards), so with a hull across two patches one took their common face for closed and the other for open: the
// matrix was not symmetric there, and a box across two patches on two ranks was thrown out within a second
void cfd_amr::pr_shares(int l)
{
    if(p0->X49<=0 || p0->X10<=0)
    return;

    const std::function<double*(int,int)> f = [this](int m, int g) -> double*
    {
        fdm *a = gfd(g);
        return m==0 ? a->fbw1.V : (m==1 ? a->fbw2.V : a->fbw3.V);
    };
    for(int q=1; q<=maxlev; ++q)
    if(l<0 || l==q)
    fill_cells(q,3,f,true,1);
}

// The components of the pressure system (l<0: all grids together, one component; l>0: those of the patches of level l,
// G 7 1) whose pressure is free up to a constant: every row that is coupled to another cell gives 0 for x = 1.  A pressure
// given at a boundary or at the free surface of the single phase (F 41 1) leaves a rest.  con: the rows with a coupling
// (0: the row 1 x = 0 of a cell with all its faces closed, X 49, or in the air, F 41 1).  x is 0 before and after
bool cfd_amr::pr_singular(int l, std::vector<char> &closed, std::vector<std::vector<char>> &con)
{
    const int nc = l<0 ? 1 : ncomp;
    closed.assign(nc,0);
    con.assign(npat+1,std::vector<char>());

    for(int g : prg)
    {
        const matrix_diag &M = gfd(g)->M;
        const vector<int> &LQ = UQ(g), &LR = UR(g);
        std::vector<char> &C = con[g+1];
        C.assign(LQ.size(),0);
        for(size_t n=0; n<LQ.size(); ++n)
        {
            const int r = LR[n];
            C[n] = (M.n[r]!=0.0 || M.s[r]!=0.0 || M.w[r]!=0.0 || M.e[r]!=0.0 || M.t[r]!=0.0 || M.b[r]!=0.0) ? 1 : 0;
        }
    }

    // the couplings across the patch edges are not in the rows (pr_apply)
    if(l<0)
    {
        std::vector<std::vector<int>> at(npat+1);   // row -> position in UQ
        for(int g : prg)
        {
            const vector<int> &LR = UR(g);
            int m=-1;
            for(int r : LR)
            m = MAX(m,r);
            at[g+1].assign(m+1,-1);
            for(size_t n=0; n<LR.size(); ++n)
            at[g+1][LR[n]] = (int)n;
        }
        auto mark = [&](int g, int r)
        {
            if(r>=0 && r<(int)at[g+1].size() && at[g+1][r]>=0)
            con[g+1][at[g+1][r]] = 1;
        };
        for(const cfd_amr_cf &F : cf)
        if(F.fw && F.kf!=0.0)
        mark(F.pid,F.nf);
        for(const auto &kv : kc_row)
        if(kv.second.first!=0.0 && kv.first.first<npat)
        mark(kv.first.first,kv.first.second);
    }

    for(int g : prg)
    {
        double *x = pvec(g,-1);
        const vector<int> &LQ = UQ(g);
        for(size_t n=0; n<LQ.size(); ++n)
        x[LQ[n]] = con[g+1][n];
    }
    pr_apply(-1,NVV);

    vector<double> rest(2*nc,0.0);      // the largest rest, any coupled row
    for(int g : prg)
    {
        const int m = l<0 ? 0 : CP(g)->comp;
        const matrix_diag &M = gfd(g)->M;
        const vector<int> &LQ = UQ(g), &LR = UR(g);
        const double *y = pvec(g,NVV);
        double *x = pvec(g,-1);
        for(size_t n=0; n<LQ.size(); ++n)
        {
            if(con[g+1][n])
            {
                rest[2*m] = MAX(rest[2*m],fabs(y[LQ[n]])/MAX(fabs(M.p[LR[n]]),1.0e-300));
                rest[2*m+1] = 1.0;
            }
            x[LQ[n]] = 0.0;
        }
    }
    if(nc>0)
    MPI_Allreduce(MPI_IN_PLACE,rest.data(),2*nc,MPI_DOUBLE,MPI_MAX,reef3d_comm());

    bool any=false;
    for(int m=0; m<nc; ++m)
    if(rest[2*m+1]>0.0 && rest[2*m]<1.0e-9)
    {
        closed[m] = 1;
        any = true;
    }
    return any;
}

// the vector k of the components of pr_singular without its mean over the coupled cells
void cfd_amr::pr_mean(int kv, int l, const std::vector<char> &closed, const std::vector<std::vector<char>> &con)
{
    const int nc = (int)closed.size();
    vector<double> s(2*nc,0.0);
    auto each = [&](const std::function<void(int,double*,int,double)> &f)
    {
        for(int g : prg)
        {
            const int m = l<0 ? 0 : CP(g)->comp;
            if(!closed[m])
            continue;
            lexer *q = glex(g);
            const int jk = q->jmax*q->kmax;
            const vector<int> &LQ = UQ(g);
            double *b = pvec(g,kv);
            for(size_t n=0; n<LQ.size(); ++n)
            if(con[g+1][n])
            {
                const int qq = LQ[n], r = qq%jk;
                f(m,b,qq,q->DXN[qq/jk + q->imin + marge]*q->DYN[r/q->kmax + q->jmin + marge]*q->DZN[r%q->kmax + q->kmin + marge]);
            }
        }
    };
    each([&](int m, double *b, int qq, double V) { s[2*m] += b[qq]*V; s[2*m+1] += V; });
    MPI_Allreduce(MPI_IN_PLACE,s.data(),2*nc,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    each([&](int m, double *b, int qq, double) { if(s[2*m+1]>0.0) b[qq] -= s[2*m]/s[2*m+1]; });
}

// X 49 in a closed tank: the cells inside a body are out of the system (the row 1 x = 0), and what the forced
// velocities bring into them is missing in the sum of the right-hand side over the others.  The system for a pressure
// that is free up to a constant has no solution then: the solver ended now and then with 4e8 Pa around the body and 0
// in it, 3e4 m/s in the next step (a box in a tank under one patch).  The mean source of the coupled cells is taken out
void cfd_amr::pr_compatible()
{
    if(p0->X49<=0)
    return;

    std::vector<char> closed;
    std::vector<std::vector<char>> con;
    if(pr_singular(-1,closed,con))
    pr_mean(NS,-1,closed,con);
}

// --------------------------------------------------------------------- level projection (G 7 1)
// the connected components of the patches of every level (patches of a level that share a face)
void cfd_amr::pr_components()
{
    const int ng = (int)GP.size();
    vector<int> up(ng);
    for(int g=0; g<ng; ++g)
    up[g] = g;
    std::function<int(int)> root = [&](int g) { while(up[g]!=g) { up[g] = up[up[g]]; g = up[g]; } return g; };

    for(int a=0; a<ng; ++a)
    for(int b=a+1; b<ng; ++b)
    {
        const r3gpatch &A = GP[a], &B = GP[b];
        if(A.lev!=B.lev)
        continue;
        for(int d=0; d<3; ++d)
        {
            if(!(A.hi[d]+1==B.lo[d] || B.hi[d]+1==A.lo[d]))
            continue;
            bool ov = true;
            for(int e=0; e<3; ++e)
            if(e!=d && (A.lo[e]>B.hi[e] || B.lo[e]>A.hi[e]))
            ov = false;
            if(ov)
            up[root(a)] = root(b);
        }
    }

    vector<int> num(ng,-1);
    ncomp = 0;
    for(int g=0; g<ng; ++g)
    {
        const int r = root(g);
        if(num[r]<0)
        num[r] = ncomp++;
    }
    for(int id=0; id<npat; ++id)
    CP(id)->comp = num[root(P[id]->gid)];
}

// the level set of the coarser level inside the bodies under the patches of level l at the time of the stage
// (tsf): the mean of the fine cells (on), its own again (off)
void cfd_amr::pr_columns(int l, vector<double> &own, bool on)
{
    if(!bodies)
    return;

    const double wc = 1.0/double(rr[0]*rr[1]*rr[2]);
    size_t m = 0;

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        const lexer *qf = c->pp;
        const double *src = c->a->phi.V, *fb = c->a->fb.V;
        const long s0 = (long)qf->jmax*qf->kmax, s1 = qf->kmax;

        for(const r3patch::pblock &B : c->par)
        {
            int og[3];
            goff(B.g,og);
            const lexer *qc = glex(B.g);
            double *dst = tsf(B.g,tl_phi).V;

            for(int I=B.lo[0]; I<=B.hi[0]; ++I)
            for(int J=B.lo[1]; J<=B.hi[1]; ++J)
            for(int K=B.lo[2]; K<=B.hi[2]; ++K)
            {
                const long qp = cell_index(qc,I-og[0],J-og[1],K-og[2]);

                if(!on)
                {
                    dst[qp] = own[m++];
                    continue;
                }

                own.push_back(dst[qp]);
                const long q0 = cell_index(qf,I*rr[0]-c->lo[0],J*rr[1]-c->lo[1],K*rr[2]-c->lo[2]);
                double v = 0.0;
                bool in = false;
                for(int a=0; a<rr[0]; ++a)
                for(int b=0; b<rr[1]; ++b)
                for(int e=0; e<rr[2]; ++e)
                {
                    const long q = q0 + a*s0 + b*s1 + e;
                    v += src[q];
                    in = in || fb[q]<0.0;
                }
                if(in)
                dst[qp] = wc*v;
            }
        }
    }
}

// the projection of stage s on the patches of level l alone: the faces at the patch edges keep the
// face velocity of the coarser level at the time of the stage output (in tsf, the transverse
// distribution linear as the prolongation), so the patches of a level take the flux of the coarser
// level and the composite field stays divergence free.  Neumann at the patch edges: a component of
// the patches without a boundary of fixed pressure has a singular problem, the right-hand side is
// made compatible (the round-off of the coarser solve) and the correction gets the mean 0.
void cfd_amr::pr_level(lexer *p, ghostcell *pgc, int l, int s, double thv, double thp, double thl)
{
    PRS ps_(prc,PR_ASSEMBLY,true);
    const double alpha = mom0->amr_alpha(s);
    const double t0 = MPI_Wtime();

    auto vel_after = [&]()
    {
        vector<fspec> fs;
        for(int c=0; c<3; ++c)
        fs.push_back({c,1,[this,s,c,l](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_velout(gfd(g),c,s) : tsf(g,c); },
                          [this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); }});
        fill(l,fs);
    };

    vel_after();

    // the faces at the patch edges: the coarse face velocity at the output time of the stage
    // (tsf), its pressure gradient replaced by the one across the fine face as in pr_predict: the
    // fine cell and the coarse pressure at its position, each without the discrete hydrostatic
    // pressure of its grid (the free surface across a patch edge; the coarse one with its level set
    // at the time of the stage), the face density of the stage.
    // The pressure and the surface of the coarser level at the time of the input of the stage (thp, thl; one-step
    // scheme: the pressure in the middle of the step, the surface at its start), as the stage has its own.  Over the
    // two steps of the patch that is in the mean the pressure with which the coarser level made its velocity.  At the
    // time of the output (thv, that of the coarse velocity) it was 0.2 of the coarse step ahead.  W 32: the pressure
    // is the state of the compressible air at the end of the step, at the time of the velocity
    // The correction of the coarser level is final (Dirichlet 0): the fine pressure answers the
    // coarse one across the edge, the patch takes its own flux there (the coarser level takes it
    // in the synchronisation at the end of the level-0 step)
    // G 40: the coarse data of the level-1 edges in the shadows (level 0 at the time of the stage)
    if(p0->W32>0)
    thp = thl = thv;
    interp(l-1,thp,tl_press);
    interp(l-1,thl,tl_phi);

    if(place && l==1)
    {
        vector<std::function<field&(int)>> f;
        f.push_back([this](int g) -> field& { return gfd(g)->phi; });
        vector<int> ms = {0,1,2,tl_press,tl_phi};
        if(scal)
        ms.push_back(tl_s);
        for(int m : ms)
        f.push_back([this,m](int g) -> field& { return tsf(g,m); });
        sh_down_f(f);
    }

    pr_apertures();
    pr_weights();
    // the hydrostatic columns of the two grids go up through the bodies, where the surface is what every grid makes
    // of the fluid around (levelset_solid_extend.cpp): 3 mm between the two in a heaving box, which the edge below
    // it took for a pressure.  The surface of the patches there on both
    vector<double> own;
    pr_columns(l,own,true);
    pr_hydro(l);
    pr_columns(l,own,false);
    for(cfd_amr_cf &F : cf)
    {
        cfd_amr_patch *c = CP(F.pid);
        if(c->lev!=l)
        continue;
        field &fc = tsf(F.gface,F.d);
        double v = fc(F.cf[0],F.cf[1],F.cf[2]);
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        v += cell_slope(fc,F.gface,F.cf,t,1)*(F.o[t]==0 ? -0.25 : 0.25);

        lexer *pp = c->pp;
        lexer *qc = glex(F.gc), *qp = glex(F.gp);
        const double pC = tsf(F.gc,tl_press).V[F.qc];
        const double pP = tsf(F.gp,tl_press).V[F.qp];
        double pCs = -F.hs;
        for(int m=0; m<F.ns; ++m)
        pCs += F.sw[m]*tsf(F.sg[m],tl_press).V[F.sq[m]];
        const double pf = c->a->press.V[F.qf] - F.hf;

        field &lc = tsf(F.gc,tl_phi), &lp = tsf(F.gp,tl_phi);
        const double phC = lc(F.ci[0],F.ci[1],F.ci[2]);
        const double phP = lp(F.pi[0],F.pi[1],F.pi[2]);
        const double wc = 0.5*(interface_width(qc,lc,F.ci[0],F.ci[1],F.ci[2]) + interface_width(qp,lp,F.pi[0],F.pi[1],F.pi[2]));
        const double Hc = heaviside(0.5*(phC+phP),wc);
        const double fpc = porfac(qc,0.5*(gfd(F.gc)->porosity.V[F.qc] + gfd(F.gp)->porosity.V[F.qp]));
        const double roc = rmix(qc,Hc,scal ? 0.5*(tsf(F.gc,tl_s).V[F.qc] + tsf(F.gp,tl_s).V[F.qp]) : 0.0)/fpc;

        lexer *ql = (F.dir>0) ? qp : qc;
        const double *dp[3] = {ql->DXP,ql->DYP,ql->DZP};
        const int Lc = (F.dir>0) ? F.pi[F.d] : F.ci[F.d];
        double Gc = double(F.dir)*(pC-pP)/(dp[F.d][Lc+marge]*roc);
        double Gf = double(F.dir)*(pCs-pf)/(F.dist*F.rof);

        // F 41 1: the gradients of the ghost fluid method, as pr_predict (the coarse face as the
        // coarse momentum took it, the fine face with gs and gf of pr_weights; the whole pressures,
        // p = 0 in the air, and the gravity kept where the surface lies between)
        bool hyd = F.hok;
        if(gfm_single(p0))
        {
            const double pm = (F.dir>0) ? pP : pC, fm = (F.dir>0) ? phP : phC;
            const double pl = (F.dir>0) ? pC : pP, fl = (F.dir>0) ? phC : phP;
            const double dx = dp[F.d][Lc+marge];
            const double wm = pic_gfm_wet_level((F.dir>0) ? qp : qc), wl = pic_gfm_wet_level((F.dir>0) ? qc : qp);
            double g = 0.0;
            if(fm>=wm && fl>=wl)
            g = (pl-pm)/dx;
            else if(fm>=wm)
            g = -pm/(pic_gfm_theta(p0,fm,fl)*dx);
            else if(fl>=wl)
            g = pl/(pic_gfm_theta(p0,fl,fm)*dx);
            Gc = g/roc;

            if(F.gs!=1.0 || F.gf!=1.0)
            {
                hyd = false;
                double ps = 0.0;
                for(int m=0; m<F.ns; ++m)
                ps += F.sw[m]*tsf(F.sg[m],tl_press).V[F.sq[m]];
                Gf = double(F.dir)*(F.gs*ps - F.gf*c->a->press.V[F.qf])/(F.dist*F.rof);
            }
        }

        // the share of the direct forcing alone (pr_predict)
        const double Hcs = forced_share(F.gface,F.cf,F.d);
        const double Hf = MAX(Hcs,forced_share(F.pid,F.ff,F.d));
        // the fine face deeper in a solid than the coarse face: the share 1-Hf of the coarse stage
        // velocity (pr_predict)
        if(!bodies && Hf>Hcs)
        v *= (1.0-Hf)/(1.0-Hcs);
        F.ucs = v;
        // the coarser level made its step without the patch: what the pressure of the patch did to the
        // face in the stages before is not in the coarse velocity
        v += (1.0-Hf)*((1.0-alpha)*F.un + alpha*F.us);
        v += (1.0-Hf)*alpha*pp->dt*(Gc-Gf);
        if(hyd && F.d==2)
        v -= (1.0-Hf)*alpha*pp->dt*p0->W22*fpc;

        // D 1 2: a closed face takes no flux
        if(p0->D1==2 && F.ap==0.0)
        v = 0.0;

        F.ustar = v;
        c->pmom->amr_velout(c->a,F.d,s)(F.ff[0],F.ff[1],F.ff[2]) = v;
    }

    pr_shares(l);

    interp(l-1,thv,tl_press);
    interp(l-1,thv,tl_phi);

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        c->pflow->pressure_io(c->pp,c->a,pgc);
        c->ppress->amr_prepare(c->pp,c->a,c->ppois,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s),alpha);
    }

    // the faces at the patch edges Dirichlet: the coupling of the fine cell to the coarse value at
    // its position stays on the diagonal, the coarse correction is 0; multigrids from the patch rows
    // (a small shift of the diagonal keeps a closed patch, one without such faces and without a
    // boundary of fixed pressure, regular)
    for(cfd_amr_cf &F : cf)
    {
        if(CP(F.pid)->lev!=l)
        continue;
        // (D 1 2: the open fraction of the face)
        F.kf = cf_shut(F) ? 0.0 : F.ap/(F.rof*F.dist*F.dxnf);
        // X 49: the open share of the face (pr_matrix)
        if(p0->X49>0)
        {
            // (X 49 1: the share of the bodies alone, 2 with the solids)
            double o = 1.0 - MAX(forcing_share_face(glex(F.gface),gfd(F.gface),F.cf[0],F.cf[1],F.cf[2],F.d,p0->X49==2),
                                 forcing_share_face(glex(F.pid),gfd(F.pid),F.ff[0],F.ff[1],F.ff[2],F.d,p0->X49==2));
            if(o<forcing_open_limit)
            o = 0.0;
            F.kf *= o;
        }
        matrix_diag &Mf = CP(F.pid)->a->M;
        double &cfn = mcoef(Mf,F.nf,F.d,F.dir);
        // (F 41 1: a fine cell in the air keeps its row p = 0; gf on the diagonal, the coarse
        // correction 0 at the coarse value or at the surface)
        if(F.fw)
        Mf.p[F.nf] += cfn + F.kf*F.gf;
        cfn = 0.0;
    }
    if(pr_ovl)
    pr_coef_fill(l);
    for(int id : lev[l])
    {
        if(lmg_of[id]>=0)
        continue;
        pr_patch_mg(id,1.0+1.0e-6);
        CP(id)->mg->coarsen();
    }
    for(int m=0; m<(int)lmg.size(); ++m)
    if(P[lmg[m].ids[0]]->lev==l)
    pr_level_mg_fill(m);

    prl = l;
    prg = lev[l];

    // components with a boundary of fixed pressure (a coupling to a cell outside the domain)
    vector<double> cs(3*ncomp,0.0);     // sum b V, sum V, fixed-pressure faces
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        lexer *q = c->pp;
        const matrix_diag &M = c->a->M;
        const int sI = q->jmax*q->kmax, sJ = q->kmax;
        for(size_t n=0; n<aq[id+1].size(); ++n)
        {
            const int qq = aq[id+1][n], r = ar[id+1][n];
            const double cc[6] = {M.n[r],M.s[r],M.w[r],M.e[r],M.t[r],M.b[r]};
            const int nb[6] = {qq+sI,qq-sI,qq+sJ,qq-sJ,qq+1,qq-1};
            for(int m=0; m<6; ++m)
            if(cc[m]!=0.0 && q->flag4[nb[m]]<0)
            cs[3*c->comp+2] += 1.0;
        }
    }
    for(const cfd_amr_cf &F : cf)
    if(CP(F.pid)->lev==l)
    cs[3*CP(F.pid)->comp+2] += 1.0;

    // right-hand side, compatible on the closed components
    auto cvol = [&](lexer *q, int qq) -> double
    {
        const int jk = q->jmax*q->kmax;
        const int i = qq/jk + q->imin, r = qq%jk;
        const int j = r/q->kmax + q->jmin, k = r%q->kmax + q->kmin;
        return q->DXN[i+marge]*q->DYN[j+marge]*q->DZN[k+marge];
    };

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        const double *R = c->a->rhsvec.V.data();
        double *b = pvec(id,NS);
        for(size_t n=0; n<aq[id+1].size(); ++n)
        {
            const int qq = aq[id+1][n];
            b[qq] = R[ar[id+1][n]];
            const double V = cvol(c->pp,qq);
            cs[3*c->comp] += b[qq]*V;
            cs[3*c->comp+1] += V;
        }
    }
    if(ncomp>0)
    MPI_Allreduce(MPI_IN_PLACE,cs.data(),3*ncomp,MPI_DOUBLE,MPI_SUM,reef3d_comm());

    vector<char> closed(ncomp,0);
    for(int m=0; m<ncomp; ++m)
    closed[m] = (cs[3*m+2]==0.0 && cs[3*m+1]>0.0) ? 1 : 0;

    // F 41 1: the pressure is 0 at the free surface, a patch without edges that holds air is not closed (its mean taken out
    // gave a source to the rows of the air and 6e4 m/s in the first step); X 49: the cells inside a body are out of the
    // system.  The coupled cells alone then, and closed only where no pressure is given (pr_singular)
    const bool sing = p0->X49>0 || gfm_single(p0);
    std::vector<char> sclosed;
    std::vector<std::vector<char>> scon;
    bool sany = false;
    if(sing)
    {
        std::fill(closed.begin(),closed.end(),0);
        sany = pr_singular(l,sclosed,scon);
        if(sany)
        pr_mean(NS,l,sclosed,scon);
    }

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        const int m = c->comp;
        if(!closed[m])
        continue;
        const double mean = cs[3*m]/cs[3*m+1];
        double *b = pvec(id,NS);
        for(int qq : aq[id+1])
        b[qq] -= mean;
    }

    pr_apply(-1,NVV);

    double bn, rn;
    pr_space sp{this};
    int it;
    {
        PRS pk_(prc,PR_KRYLOV);
        it = reefamr_bicgstab(sp,p->N44,p->N46,bn,rn,&tm[5],&tm[6],nullptr,0.0,nullptr,p->G48==2);
    }
    PRS pf_(prc,PR_FINISH);
    pr_reject(p,"level projection",it,bn,rn);
    pr_warn(p,"level projection",it,p->N44,bn,rn);
    pr_it_last = it;
    pr_it_total += it;
    ++pr_solves;
    pr_res_last = bn>0.0 ? rn/bn : 0.0;
    sync_bref = MAX(sync_bref,bn);

    // the correction of a closed component: mean 0
    if(sany)
    pr_mean(-1,l,sclosed,scon);

    std::fill(cs.begin(),cs.end(),0.0);
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        const double *x = pvec(id,-1);
        for(int qq : aq[id+1])
        {
            const double V = cvol(c->pp,qq);
            cs[3*c->comp] += x[qq]*V;
            cs[3*c->comp+1] += V;
        }
    }
    if(ncomp>0)
    MPI_Allreduce(MPI_IN_PLACE,cs.data(),3*ncomp,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        const int m = c->comp;
        if(!closed[m])
        continue;
        const double mean = cs[3*m]/cs[3*m+1];
        double *x = pvec(id,-1);
        for(int qq : aq[id+1])
        x[qq] -= mean;
    }

    pr_sync(-1);

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        c->ppress->amr_finish(c->pp,c->a,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s),alpha);
    }

    // the faces at the patch edges: the predictor corrected with the fine correction against the
    // coarse one (0), as the rows of the solve
    for(cfd_amr_cf &F : cf)
    {
        cfd_amr_patch *c = CP(F.pid);
        if(c->lev!=l)
        continue;
        const double xf = pvec(F.pid,-1)[F.qf];
        F.ufin = F.ustar + double(F.dir)*alpha*c->pp->dt*F.gf*xf/(F.dist*F.rof);
        // D 1 2: a closed face is not corrected
        if(p0->D1==2 && F.ap==0.0)
        F.ufin = F.ustar;
        F.us = (p0->D1==2 && F.ap==0.0) ? 0.0 : F.ufin - F.ucs;
        // the share of the water at the face: in the air a few Pa between the two grids are a velocity (the
        // free surface across the edge), which is not carried on
        if(edge_zone(F))
        F.us = 0.0;
        if(p0->F30>0 && p0->W1>p0->W3)
        F.us *= MAX(0.0,MIN(1.0,(F.rog-p0->W3)/(p0->W1-p0->W3)));
    }
    vel_after();
    for(const cfd_amr_cf &F : cf)
    if(CP(F.pid)->lev==l)
    CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s)(F.ff[0],F.ff[1],F.ff[2]) = F.ufin;

    // the flux of the fine face less that of its coarse face, in cells per step of the patch (sub_check; F 41 1:
    // faces in the water, the velocity of the others is not one of the flow)
    if(s==mom0->amr_stages()-1)
    for(const cfd_amr_cf &F : cf)
    if(CP(F.pid)->lev==l && (!gfm_single(p0) || (F.fw && F.cw)))
    {
        const double uc = tsf(F.gface,F.d)(F.cf[0],F.cf[1],F.cf[2]);
        sub_dis = MAX(sub_dis,fabs(F.ufin-uc)*CP(F.pid)->pp->dt/F.dxnf);
    }

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        patch_relax_vel(id,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s));
        m->amr_project_after(c->pp,c->a,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s));
    }

    // F 41 1, 2: the velocity of the water extended into the air on the patches of the level
    single_extend_level(pgc,l,s);

    // back to the composite projection
    prl = -1;
    prg.clear();
    for(int g=-1; g<npat; ++g)
    prg.push_back(g);

    p->poissontime += MPI_Wtime()-t0;
    tm[2] += MPI_Wtime()-t0;
}

// G 7 1: the synchronisation projection at the end of the level-0 step.  The patches took their
// own flux at their edges (Dirichlet from the coarser level in the level projections), the
// coarser levels kept theirs; after the restriction the coarse faces at the patch edges are the
// mean of the fine ones and the coarse cells next to the patches have the divergence of the
// mismatch.  One composite correction solve over all levels (as G 7 0, the faces at the patch edges
// with their fine values as the predictor), the velocities of all grids corrected, the
// correction added to the pressure.  The step of level 0, alpha 1.
void cfd_amr::pr_sync_project(lexer *p, ghostcell *pgc)
{
    PRS ps_(prc,PR_ASSEMBLY,true);
    const int s = mom0->amr_stages()-1;     // the end state of the step: velout of the last stage
    const double alpha = 1.0;
    const double t0 = MPI_Wtime();

    vector<double> dts(npat);
    for(int id=0; id<npat; ++id)
    {
        dts[id] = CP(id)->pp->dt;
        CP(id)->pp->dt = p->dt;
    }

    fill_vel_after(s);
    if(place)
    {
        vector<std::function<field&(int)>> f(1,[this](int g) -> field& { return gfd(g)->phi; });
        sh_down_f(f);
    }
    pr_apertures();
    pr_weights();

    // the predictor at the faces of the patch edges: their own value; the coarse faces their mean.
    // The faces at the low sides of a patch lie in the cells around it, where the fills have put the
    // coarse velocity: the value of the last level projection (not in a relaxation zone, edge_zone)
    for(cfd_amr_cf &F : cf)
    {
        F.hok = false;
        if(F.dir<0 && !edge_zone(F))
        F.ustar = F.ufin;
        else
        F.ustar = CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s)(F.ff[0],F.ff[1],F.ff[2]);
    }
    for(cfd_amr_cf &F : cf)
    {
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]) = 0.0;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
            c[F.d] -= 1;
            gmom(F.gc)->amr_velout(gfd(F.gc),F.d,s)(c[0],c[1],c[2]) = 0.0;
        }
    }
    for(cfd_amr_cf &F : cf)
    {
        gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s)(F.cf[0],F.cf[1],F.cf[2]) += cf_weight(F)*F.ustar;
        if(F.dir>0 && F.gc!=F.gface)
        {
            int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
            c[F.d] -= 1;
            gmom(F.gc)->amr_velout(gfd(F.gc),F.d,s)(c[0],c[1],c[2]) += cf_weight(F)*F.ustar;
        }
    }
    if(place)
    for(int d=0; d<3; ++d)
    {
        vector<std::function<field&(int)>> f(1,[this,s,d](int g) -> field& { return gmom(g)->amr_velout(gfd(g),d,s); });
        sh_run(pu_cf[d],f,false);
    }

    field &u0 = mom0->amr_velout(a0,0,s), &v0 = mom0->amr_velout(a0,1,s), &w0 = mom0->amr_velout(a0,2,s);

    pr_shares();

    pflow0->pressure_io(p,a0,pgc);
    press0->amr_prepare(p,a0,pois0,pgc,u0,v0,w0,alpha);

    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        c->pflow->pressure_io(c->pp,c->a,pgc);
        c->ppress->amr_prepare(c->pp,c->a,c->ppois,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s),alpha);
    }

    pr_matrix(s);

    for(int g=-1; g<npat; ++g)
    {
        const double *R = gfd(g)->rhsvec.V.data();
        double *b = pvec(g,NS);
        for(size_t n=0; n<lq[g+1].size(); ++n)
        b[lq[g+1][n]] = R[lr[g+1][n]];
        for(int qq : cq[g+1])
        b[qq] = 0.0;
    }

    // W 32: the compressible rows take the volume the levels disagree on at the patch edges
    // (cfd_amr_sub.cpp), not the compression the level projections made
    vr_sync_rhs();

    pr_compatible();

    // the start: the correction of the last synchronisation (the mismatch at the patch edges
    // changes slowly from step to step), as long as the patches are the same
    if(sync_x_ok && sync_x.size()==npat+1)
    {
        for(int g=-1; g<npat; ++g)
        if(sync_x[g+1].size()==lq[g+1].size())
        {
            double *x = pvec(g,-1);
            for(size_t n=0; n<lq[g+1].size(); ++n)
            x[lq[g+1][n]] = sync_x[g+1][n];
        }
        pr_sync(-1);
    }

    pr_apply(-1,NVV);

    // the tolerance: N 44 relative to the right-hand side of the level projections of the step
    // (the divergence they leave), when that is larger than the one of the synchronisation
    double tol = p->N44;
    {
        const double b0 = sqrt(pr_dot(NS,NS));
        if(b0>0.0 && sync_bref>b0)
        tol *= sync_bref/b0;
    }
    sync_bref = 0.0;

    double bn, rn;
    pr_space sp{this};
    int it;
    {
        PRS pk_(prc,PR_KRYLOV);
        it = reefamr_bicgstab(sp,tol,p->N46,bn,rn,&tm[5],&tm[6]);
    }
    PRS pf_(prc,PR_FINISH);
    pr_reject(p,"synchronisation projection",it,bn,rn);
    pr_warn(p,"synchronisation projection",it,tol,bn,rn);
    pr_it_sync = it;

    sync_x.assign(npat+1,vector<double>());
    for(int g=-1; g<npat; ++g)
    {
        const double *x = pvec(g,-1);
        sync_x[g+1].reserve(lq[g+1].size());
        for(int qq : lq[g+1])
        sync_x[g+1].push_back(x[qq]);
    }
    sync_x_ok = true;

    // W 32: the pressure is the state of the compressible air.  The correction of the leaf cells
    // restricted onto the cells under the patches (finest first), so the coarser levels step on
    // with the pressure of the patches above them (without: the covered cells kept the pressure
    // before the synchronisation, the sealed box +2.5 %, rms 107 Pa; with: +0.6 %, 23 Pa)
    if(p0->W32>0)
    {
        vector<std::function<field&(int)>> cells, none;
        cells.push_back([this](int g) -> field& { return pfield(g,-1); });
        for(int l=maxlev; l>=1; --l)
        restrict_level(l,cells,none);
    }

    pr_sync(-1);

    press0->amr_finish(p,a0,pgc,u0,v0,w0,alpha);
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        c->ppress->amr_finish(c->pp,c->a,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s),alpha);
    }

    fill_vel_after(s);

    // the faces at the patch edges (as pr_correct with alpha 1)
    for(const cfd_amr_cf &F : cf)
    {
        const double xf = pvec(F.pid,-1)[F.qf];
        const double xc = pr_xs(F,-1);
        field &ff = CP(F.pid)->pmom->amr_velout(CP(F.pid)->a,F.d,s);
        // (D 32: kf 0 on a face closed in a solid, its velocity stays F.ustar = 0)
        if(F.kf==0.0)
        {
        ff(F.ff[0],F.ff[1],F.ff[2]) = F.ustar;
        continue;
        }
        const double rof = F.ap/(F.kf*F.dist*F.dxnf);
        // (F 41: the ghost fluid method across the face, gs and gf of pr_weights; 1 otherwise)
        ff(F.ff[0],F.ff[1],F.ff[2]) = F.ustar - double(F.dir)*alpha*p->dt*(F.gs*xc-F.gf*xf)/(F.dist*rof);
    }

    mom0->amr_project_after(p,a0,pgc,u0,v0,w0);
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        momentum_rk *m = c->pmom;
        patch_relax_vel(id,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s));
        m->amr_project_after(c->pp,c->a,pgc,m->amr_velout(c->a,0,s),m->amr_velout(c->a,1,s),m->amr_velout(c->a,2,s));
    }

    // F 41 1, 2: the velocity of the water extended into the air on the patches, level by level
    single_extend(pgc,s);

    restrict_vel(s);
    cf_coarse_faces(s);

    for(int id=0; id<npat; ++id)
    CP(id)->pp->dt = dts[id];

    t_sync += MPI_Wtime()-t0;
    p->poissontime += MPI_Wtime()-t0;
    tm[2] += MPI_Wtime()-t0;
}

// --------------------------------------------------------------------- the added mass of a body
// X 14 11 (6DOF_obj_cfd_addedmass.cpp): the added mass of the hull on the grids of the refinement.  Per free degree of
// freedom one solve over the leaf cells of all grids with the matrix of the composite projection just made (G 7 1: of
// the synchronisation): its right-hand side the divergence of the unit motion on the shares of the faces the forcing
// took, at a patch edge with the share of pr_matrix.  The loads of that pressure on the finest grid at every triangle, as
// the loads of the body.  Every solve starts from zero: a start from the last one would have to go through every
// regrid and checkpoint.  The added mass stands on both sides of the equation of motion, 1e-6 is enough for it
void cfd_amr::body_added_mass(lexer *p, ghostcell *pgc)
{
    if(!bodies || p->X14!=11)
    return;

    PRS ps_(prc,PR_ASSEMBLY,true);
    const double t0 = MPI_Wtime();
    const bool apt = (p0->D1==2 && solid_walls(p0));

    sixdof_obj_cfd *body = nullptr;
    bool several = false;

    const auto solve = [&](int, const sixdof_obj_cfd::am_unit &unit) -> int
    {
        // the velocities of the faces (the work vectors of the solver, not in use yet)
        const int K[3] = {NR,NPV,NRH};

        // several bodies: the shares of this one, in the cells around the patches from their siblings (as pr_shares);
        // at the patch edges the larger one of the two grids
        std::vector<double> cfw;
        if(several)
        {
            for(int g=-1; g<(int)P.size(); ++g)
            for(int d=0; d<3; ++d)
            body->am_share_get(glex(g),gfd(g),d,pfield(g,K[d]));

            for(int d=0; d<3; ++d)
            pr_halo0(pfield(-1,K[d]));

            const std::function<double*(int,int)> fs = [this,&K](int m, int g) -> double* { return pvec(g,K[m]); };
            for(int l=1; l<=maxlev; ++l)
            fill_cells(l,3,fs,true,1);

            cfw.reserve(cf.size());
            for(const cfd_amr_cf &F : cf)
            cfw.push_back(MAX(pfield(F.gface,K[F.d])(F.cf[0],F.cf[1],F.cf[2]),pfield(F.pid,K[F.d])(F.ff[0],F.ff[1],F.ff[2])));
        }

        std::vector<double> sharev;

        for(int g=-1; g<npat; ++g)
        {
            lexer *q = glex(g);
            fdm *a = gfd(g);
            const double *XC[3] = {q->XP,q->YP,q->ZP}, *XF[3] = {q->XN,q->YN,q->ZN};
            const int n[3] = {q->knox,q->knoy,q->knoz};

            for(int d=0; d<3; ++d)
            {
                field &f = pfield(g,K[d]);
                
                if(several)
                sharev.assign(f.V,f.V+size_t(q->imax*q->jmax*q->kmax));

                std::fill(f.V,f.V+size_t(q->imax*q->jmax*q->kmax),0.0);

                if(d==1 && q->j_dir==0)
                continue;

                // (the faces at the low sides of a patch: in the cells around it.  Level 0: from the neighbour ranks)
                const int e[3] = {d==0 ? 1 : 0, d==1 ? 1 : 0, d==2 ? 1 : 0};
                const int lo = (g<0) ? 0 : 1;

                for(int i=-lo*e[0]; i<n[0]; ++i)
                for(int j=-lo*e[1]; j<n[1]; ++j)
                for(int k=-lo*e[2]; k<n[2]; ++k)
                {
                    if(q->flag4[cell_index(q,i,j,k)]<=0 || q->flag4[cell_index(q,i+e[0],j+e[1],k+e[2])]<=0)
                    continue;

                    const double w = several ? sharev[cell_index(q,i,j,k)] : forcing_share_face(q,a,i,j,k,d,false);

                    if(w>0.0)
                    f(i,j,k) = w*unit(d==0 ? XF[0][i+1+marge] : XC[0][i+marge],
                                      d==1 ? XF[1][j+1+marge] : XC[1][j+marge],
                                      d==2 ? XF[2][k+1+marge] : XC[2][k+marge],d);
                }

                if(g<0)
                pr_halo0(f);
            }
        }

        // the faces at the patch edges: the fine face with the larger share of the two grids, the coarse face the mean
        // (as pr_sync_project)
        const auto coarse = [&](const std::function<void(double&,const cfd_amr_cf&)> &op)
        {
            for(cfd_amr_cf &F : cf)
            {
                op(pfield(F.gface,K[F.d])(F.cf[0],F.cf[1],F.cf[2]),F);

                if(F.dir>0 && F.gc!=F.gface)
                {
                    int c[3] = {F.ci[0],F.ci[1],F.ci[2]};
                    c[F.d] -= 1;
                    op(pfield(F.gc,K[F.d])(c[0],c[1],c[2]),F);
                }
            }
        };

        size_t ncf=0;
        for(const cfd_amr_cf &F : cf)
        {
            lexer *q = glex(F.pid);
            const double w = several ? cfw[ncf] : MAX(forcing_share_face(glex(F.gface),gfd(F.gface),F.cf[0],F.cf[1],F.cf[2],F.d,false),
                                                      forcing_share_face(q,gfd(F.pid),F.ff[0],F.ff[1],F.ff[2],F.d,false));
            ++ncf;

            pfield(F.pid,K[F.d])(F.ff[0],F.ff[1],F.ff[2]) = (w>0.0)
                ? w*unit(F.d==0 ? q->XN[F.ff[0]+1+marge] : q->XP[F.ff[0]+marge],
                         F.d==1 ? q->YN[F.ff[1]+1+marge] : q->YP[F.ff[1]+marge],
                         F.d==2 ? q->ZN[F.ff[2]+1+marge] : q->ZP[F.ff[2]+marge],F.d) : 0.0;
        }

        coarse([](double &v, const cfd_amr_cf&) { v = 0.0; });
        coarse([&](double &v, const cfd_amr_cf &F) { v += cf_weight(F)*pfield(F.pid,K[F.d])(F.ff[0],F.ff[1],F.ff[2]); });

        if(place)
        for(int d=0; d<3; ++d)
        {
            vector<std::function<field&(int)>> f(1,[this,&K,d](int g) -> field& { return pfield(g,K[d]); });
            sh_run(pu_cf[d],f,false);
        }

        // the right-hand side (pjm_corr::rhs with alpha dt = 1), x = 0
        for(int g=-1; g<npat; ++g)
        {
            lexer *q = glex(g);
            fdm *a = gfd(g);
            const matrix_diag &M = a->M;
            const double *u = pvec(g,K[0]), *v = pvec(g,K[1]), *w = pvec(g,K[2]);
            double *b = pvec(g,NS), *x = pvec(g,-1);
            const int sI = q->jmax*q->kmax, sJ = q->kmax;

            std::fill(x,x+size_t(q->imax*q->jmax*q->kmax),0.0);

            for(int qq : cq[g+1])
            b[qq] = 0.0;

            for(size_t n=0; n<lq[g+1].size(); ++n)
            {
                const int qq = lq[g+1][n], r = lr[g+1][n];
                const int i = qq/sI + q->imin, j = (qq%sI)/sJ + q->jmin, k = qq%sJ + q->kmin;

                const double Ae = (apt && q->flag4[qq+sI]>0) ? a->apx.V[qq] : 1.0;
                const double Aw = (apt && q->flag4[qq-sI]>0) ? a->apx.V[qq-sI] : 1.0;
                const double An = (apt && q->j_dir==1 && q->flag4[qq+sJ]>0) ? a->apy.V[qq] : 1.0;
                const double As = (apt && q->j_dir==1 && q->flag4[qq-sJ]>0) ? a->apy.V[qq-sJ] : 1.0;
                const double At = (apt && q->flag4[qq+1]>0) ? a->apz.V[qq] : 1.0;
                const double Ab = (apt && q->flag4[qq-1]>0) ? a->apz.V[qq-1] : 1.0;

                b[qq] = -(Ae*u[qq] - Aw*u[qq-sI])/q->DXN[i+marge]
                        -(An*v[qq] - As*v[qq-sJ])/q->DYN[j+marge]*q->y_dir
                        -(At*w[qq] - Ab*w[qq-1])/q->DZN[k+marge];

                // a cell without an open face: the row 1 x = 0 (a cell at a patch edge: its coupling is not in M)
                if(M.n[r]==0.0 && M.s[r]==0.0 && M.e[r]==0.0 && M.w[r]==0.0 && M.t[r]==0.0 && M.b[r]==0.0)
                b[qq] = 0.0;
            }
        }

        pr_compatible();
        pr_apply(-1,NVV);

        double bn, rn;
        pr_space sp{this};
        int it;
        {
            PRS pk_(prc,PR_KRYLOV);
            it = reefamr_bicgstab(sp,MAX(p->N44,1.0e-6),p->N46,bn,rn,&tm[5],&tm[6]);
        }

        if(pr_reject(p,"added mass of the body",it,bn,rn))
        return -1;

        // for the loads: the cells under the patches, the ghost cells and the cells around the patches
        vector<std::function<field&(int)>> cells(1,[this](int g) -> field& { return pfield(g,-1); }), none;
        for(int l=maxlev; l>=1; --l)
        restrict_level(l,cells,none);

        pgc->start4(p,press0->pcorr,40);

        for(int l=1; l<=maxlev; ++l)
        {
            vector<fspec> fs;
            fs.push_back({CELL,0,[this](int g) -> field& { return pfield(g,-1); }});
            fill(l,fs);
        }

        return it;
    };

    const auto pres = [&](int, fdm *a) -> field&
    {
        for(int id=0; id<npat; ++id)
        if(CP(id)->a==a)
        return pfield(id,-1);

        return press0->pcorr;
    };

    for(int nb=0; nb<b6->objects(); ++nb)
    {
        body = b6->object(nb);
        several = body->am_several(p);

        if(b6->objects()>1 && !several)
        continue;

        // (the patches of the last regrid are gone)
        if(several)
        {
            std::vector<const fdm*> grids(1,a0);
            for(int id=0; id<npat; ++id)
            grids.push_back(CP(id)->a);
            body->am_share_clean(grids);
        }

        body->added_mass_run(p,a0,pgc,solve,pres);
    }

    p->poissontime += MPI_Wtime()-t0;
}

// --------------------------------------------------------------------- the parts of the projections
const char* cfd_amr::pr_part_name(int k)
{
    static const char *nm[PR_NPART] = {"assembly", "operator", "halo fills", "shadows", "restriction", "prolongation",
                                       "correction fills", "overlap fills", "level cycles", "level-0 cycle",
                                       "preconditioner, other", "Krylov vectors", "waits", "finish"};
    return (k>=0 && k<PR_NPART) ? nm[k] : "?";
}

// G 43: a timed barrier (PR_WAIT) before an exchange, so that the ranks that arrive early wait here
// and the MPI time of the parts is that of the exchanges themselves.  Inside a projection only: all
// ranks are in the same projection and call the same exchanges in the same order
void cfd_amr::pr_wait()
{
    if(p0->G43<=0 || nranks<2 || !prc.active())
    return;
    PRS pw_(prc,PR_WAIT);
    MPI_Barrier(reef3d_comm());
}

// F 41 1, 2: the velocity of the water extended into the air on the patches after a projection
// (cfd_singlephase::air_velocity on level 0): per level, per component, layer by layer over all
// patches of the level, the faces and their marks of the cells around each patch from its
// siblings between the layers (on this rank and the others). The faces around a patch at the
// edges to the coarser grid are known: those of the coarser grid, extended there before. Without
// the fills the extension of a patch would end at its own edges, and the run would depend on how
// the refined region is cut into patches (G 40 places them differently on several ranks)
// one level of single_extend (G 7 1: after the projection of the level, pr_level); bc: the boundary
// values of its patches after it
void cfd_amr::single_extend_level(ghostcell *pgc, int l, int s, bool bc)
{
    if(npat==0 || mom0->single()==nullptr)
    return;

    {
        vector<int> ids;
        for(int id=0; id<npat; ++id)
        if(CP(id)->lev==l)
        ids.push_back(id);

        for(int c=0; c<3; ++c)
        {
            auto vel = [this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); };
            auto mk = [this,c](int g) -> field& { return gmom(g)->single()->marks(c); };

            // G 19: the faces around the patches in the air with the velocity of the coarser level
            // after its extension (and of the siblings), not with that of the projection (fill_vel_after
            // filled them before the extension: in the air the predictor, free fall, taken as known)
            if(p0->G19==1)
            {
                vector<fspec> fx(1);
                fx[0].type = c; fx[0].mode = 1; fx[0].f = vel; fx[0].fd = mk;
                fill(l,fx);
                for(int id : ids)
                CP(id)->pmom->single()->ext_margin(CP(id)->pp,CP(id)->a,vel(id),c);
            }

            for(int id : ids)
            CP(id)->pmom->single()->ext_begin(CP(id)->pp,CP(id)->a,c);

            vector<fspec> fm(1), fb(2);
            fm[0].type = c; fm[0].mode = 2; fm[0].f = mk;
            fb[0].type = c; fb[0].mode = 2; fb[0].f = vel;
            fb[1] = fm[0];
            fill(l,fm,true);

            for(int L=0; L<3; ++L)
            {
                for(int id : ids)
                CP(id)->pmom->single()->ext_layer(CP(id)->pp,vel(id),c);
                fill(l,fb,true);
            }

            for(int id : ids)
            CP(id)->pmom->single()->ext_end(CP(id)->pp,vel(id),c);
            vector<fspec> fv(1,fb[0]);
            fill(l,fv,true);
        }

        // F 67: the band of the extended velocities free of divergence, each patch alone (closed at its
        // edges), then the faces around the patches from the siblings again
        if(p0->F67>0)
        {
            for(int id : ids)
            {
                cfd_amr_patch *cp = CP(id);
                momentum_rk *m = cp->pmom;
                m->single()->band(cp->pp,cp->a,pgc,m->amr_velout(cp->a,0,s),m->amr_velout(cp->a,1,s),m->amr_velout(cp->a,2,s));
            }

            vector<fspec> fv(3);
            for(int c=0; c<3; ++c)
            {
                fv[c].type = c; fv[c].mode = 2;
                fv[c].f = [this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); };
            }
            fill(l,fv,true);
        }
    }

    if(!bc)
    return;
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        pgc->start1(c->pp,c->pmom->amr_velout(c->a,0,s),10);
        pgc->start2(c->pp,c->pmom->amr_velout(c->a,1,s),11);
        pgc->start3(c->pp,c->pmom->amr_velout(c->a,2,s),12);
    }
}

void cfd_amr::single_extend(ghostcell *pgc, int s)
{
    if(npat==0 || mom0->single()==nullptr)
    return;

    for(int l=1; l<=maxlev; ++l)
    single_extend_level(pgc,l,s,false);

    // the boundary values of the patches
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc,c->a,a0);
        pgc->start1(c->pp,c->pmom->amr_velout(c->a,0,s),10);
        pgc->start2(c->pp,c->pmom->amr_velout(c->a,1,s),11);
        pgc->start3(c->pp,c->pmom->amr_velout(c->a,2,s),12);
    }
}
