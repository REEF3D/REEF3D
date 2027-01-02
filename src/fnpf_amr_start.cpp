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
#include<cmath>

//  Mesh refinement (G 1): the start values of the composite Laplace solves from the solutions of the steps before
//  (A 321 1 or 2, the default; A 321 0: the last solution, as before).
//
//  A solve belongs to a kind: phi of the RK3 stage 1, 2 or 3, psi_0 of a stage, a unit mode of the added mass (the
//  slots of fnpf_6DOF::psi_slot).  The last SVM solutions of every kind are kept on every grid in single precision,
//  relative to a constant.  Two forms of the start value:
//    0  the polynomial through the solutions of this kind, at the time of this solve (Lagrange weights, the time
//       step may change);
//    1  phi: the start value of the uniform grid (fnpf_laplace_cds2::start_value: stage 1 extrapolated from the last
//       two time levels, stage 2 the mean of the time level and Fi, stage 3 2 Fi - the time level); psi: the linear
//       extrapolation of the last two solutions.
//  Form 0 is the better one where the time step resolves the waves, form 1 with few steps per period or breaking
//  waves.  Every kind uses the form whose solves needed fewer iterations, within 0.1 the one with the smaller start
//  residual: every 32nd solve is done with the other form, running means decide (as fnpf_device::start_history).
//
//  The start value is set after the rows are assembled: the explicit sigma cross-derivatives take the last solution
//  as before, and the results change within the tolerance N 44 only.  A new patch has no solutions of its own yet:
//  it starts from its Fi, then with the order that its solutions allow.  Not the solves of the
//  finer levels with subcycling (G 7 1), the window solves of X 36 and theta-Robin (A 310 5: every pass starts from the
//  last one).

// the kind of a psi solve: only the first SVPSI slots (many bodies: the memory)
int fnpf_amr::start_kind(int slot) const
{
    return (slot>=0 && slot<SVPSI) ? 3+slot : -1;
}

// the start value of the solve of this kind in ltgt, t: the time that the solution stands for
void fnpf_amr::start_values(lexer *p, int kind, double t)
{
    sv_form = -1;
    svp.assign(P.size()+1,startplan());

    if(p->A321<1 || kind<0)
    return;

    if(sv.empty())
    sv.resize(3+SVPSI);

    // (the first solve of a new layout: the unknowns in lg are still those of the last one)
    if(lap_layout!=layout_id || lg.size()!=P.size()+1)
    return;

    startkind &K = sv[kind];

    // the form of this solve
    ++K.k;
    const int form = (K.k%32==8) ? 1-K.form : K.form;

    // form 1 of phi takes the solutions of stage 3
    const bool lev = (form==1 && kind<3);
    const int from = lev ? 2 : kind;
    const startkind &H = sv[from];

    // (two solutions of one time: no polynomial)
    for(int a=0; a<H.n; ++a)
    for(int b=0; b<a; ++b)
    if(!(fabs(H.t[a]-H.t[b])>1.0e-12*fabs(H.t[a]-t)))
    return;

    // the weights by the number m of solutions that a grid has: x = xb x + sum w[m][a] h_a
    double w[SVM+1][SVM] = {{0.0}};
    double xb = 0.0;
    int need = 2, most = (form==0) ? SVM : 2;

    if(lev)
    {
        if(kind==0)
        {
            if(H.n<2)
            return;
            const double r = p->dt/(H.t[0]-H.t[1]);
            w[2][0] = 1.0 + r;
            w[2][1] = -r;
        }
        else
        {
            need = most = 1;
            xb = (kind==1) ? 0.5 : 2.0;
            w[1][0] = (kind==1) ? 0.5 : -1.0;
        }
    }
    else
    for(int m=2; m<=MIN(most,H.n); ++m)
    for(int a=0; a<m; ++a)
    {
        double l = 1.0;
        for(int b=0; b<m; ++b)
        if(b!=a)
        l *= (t-H.t[b])/(H.t[a]-H.t[b]);
        w[m][a] = l;
    }

    if(H.n<need)
    return;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        const startgrid &G = (g<0) ? sv0 : FP(g)->sv;
        if(from>=(int)G.h.size())
        continue;

        const int m = MIN(MIN(G.h[from].n,most),H.n);
        if(m<need)
        continue;

        startplan &S = svp[g+1];
        S.m = m;
        S.xb = xb;
        for(int a=0; a<m; ++a)
        {
            const int s = H.slot[a];
            S.h[a] = G.h[from].f[s].data();
            S.v[a] = w[m][a];
            S.cs += w[m][a]*G.h[from].c[s];
        }
    }

    // the forms are compared once both have all their solutions
    if(sv[kind].n==SVM && (kind>2 || sv[2].n==SVM))
    sv_form = form;
}

void fnpf_amr::start_apply()
{
    if(svp.size()!=P.size()+1)
    return;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        startplan &S = svp[g+1];
        const int m = S.m;
        if(m==0)
        continue;

        const double xb = S.xb, cs = S.cs;
        const float *const *h = S.h;
        const double *v = S.v;
        double *x = ltgt[g+1];
        S.m = 0;

        // (the nodes of a column one after the other)
        for(const std::pair<int,int> &r : lg[g+1].run)
        {
            const int q1 = r.first+r.second;

            if(m==4)
            {
                double *const __restrict y = x;
                const float *const __restrict h0 = h[0], *const __restrict h1 = h[1], *const __restrict h2 = h[2], *const __restrict h3 = h[3];
                const double v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3];
                for(int q=r.first; q<q1; ++q)
                y[q] = xb*y[q] + cs + v0*h0[q] + v1*h1[q] + v2*h2[q] + v3*h3[q];
            }
            else
            for(int q=r.first; q<q1; ++q)
            {
                double s = xb*x[q] + cs;
                for(int a=0; a<m; ++a)
                s += v[a]*h[a][q];
                x[q] = s;
            }
        }
    }
}

// after the solve: the iterations it needed and what the start value left of the right-hand side
void fnpf_amr::start_result(int kind, int it, double r0)
{
    if(sv_form<0 || kind<0)
    return;

    startkind &K = sv[kind];
    const int f = sv_form;
    const double lr = log10(MAX(r0,1.0e-300));
    const double a = (K.m[f]==0) ? 1.0 : 0.25;

    K.it[f] += a*(double(it)-K.it[f]);
    K.lr[f] += a*(lr-K.lr[f]);
    ++K.m[f];

    if(K.m[0]>0 && K.m[1]>0)
    {
        const double d = K.it[1]-K.it[0];
        K.form = (fabs(d)>0.1) ? (d<0.0 ? 1 : 0) : (K.lr[1]<K.lr[0] ? 1 : 0);
    }
}

// the place for the solution, that of the oldest one; a second solve for the time of the last one (the passes of the
// body loads) in the place of that one
void fnpf_amr::start_slot(lexer *p, int kind, double t)
{
    sv_slot = -1;
    if(p->A321<1 || kind<0 || sv.empty())
    return;

    startkind &K = sv[kind];
    const bool again = (K.n>0 && fabs(t-K.t[0])<=1.0e-6*p->dt);

    if(!again)
    {
        const int s = K.slot[SVM-1];

        for(int a=SVM-1; a>0; --a)
        {
            K.slot[a] = K.slot[a-1];
            K.t[a] = K.t[a-1];
        }
        K.slot[0] = s;
        K.n = MIN(K.n+1,SVM);
    }
    K.t[0] = t;
    sv_slot = K.slot[0];
    sv_again = again;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        startgrid &G = (g<0) ? sv0 : FP(g)->sv;
        if(kind>=(int)G.h.size())
        G.h.resize(kind+1);

        const lexer *q = glex(g);
        G.h[kind].f[sv_slot].resize(size_t(q->imax)*size_t(q->jmax)*size_t(q->kmax+2));
    }
}

// the solution kept
void fnpf_amr::start_store(lexer *p, int kind, double t)
{
    // (read from the device: its unknowns are there already)
    const bool part = sv_read;
    sv_read = false;

    if(sv_slot<0)
    start_slot(p,kind,t);
    if(sv_slot<0)
    return;

    const int s = sv_slot;
    const bool again = sv_again;
    sv_slot = -1;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        startgrid &G = (g<0) ? sv0 : FP(g)->sv;
        startgrid::field &F = G.h[kind];
        const lexer *q = glex(g);
        const double *x = ltgt[g+1];
        const size_t n = size_t(q->imax)*size_t(q->jmax)*size_t(q->kmax+2);
        const vector<int> &lq = lg[g+1].lq;

        const double c = lq.empty() ? 0.0 : x[lq[lq.size()/2]];
        vector<float> &h = F.f[s];

        if(!part)
        for(size_t m=0; m<n; ++m)
        h[m] = float(x[m]-c);

        // the nodes between two runs of unknowns; not those between two full columns, above the water of one and below the
        // bed of the next, which no start value reads
        else
        {
            const size_t gap = size_t(q->kmaxF-q->knoz), q0 = size_t(fidx(glex(g),q->imin,q->jmin,0));
            size_t a = 0;
            for(size_t r=0; r<=lg[g+1].run.size(); ++r)
            {
                const bool end = (r==lg[g+1].run.size());
                const size_t b = end ? n : size_t(lg[g+1].run[r].first);
                if(r==0 || end || b-a!=gap || (a-q0)%size_t(q->kmaxF)!=size_t(q->knoz))
                for(size_t m=a; m<b; ++m)
                h[m] = float(x[m]-c);
                if(!end)
                a = b + size_t(lg[g+1].run[r].second);
            }
        }
        F.c[s] = c;
        F.n = again ? MAX(F.n,1) : MIN(F.n+1,SVM);
    }
}
