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
Author: Hans Bihs
--------------------------------------------------------------------*/

// ---------------------------------------------------------------------------
// NHFLOW semi-implicit step (A 510 11/12/13): implicit horizontal diffusion of the predictor (A 512 2, one grid).
//
// The explicit horizontal diffusion of the predictor (hdiffusion: WL div_h(nu_h grad_h u) per layer, compact Laplacian,
// no flux through walls, to dry cells and through open boundary faces) limits the time step to
// dt <= 0.25/(nu_h (1/dx^2 + 1/dy^2)); with k-omega at dx = 1 cm (abutment flume, nu_t up to 7e-3 m2/s) that was
// 0.002 s, a third of the advective limit. With A 512 2 the same operator acts implicitly (backward Euler) after the
// predictor, per layer k and velocity component u = U, V, W on the sigma grid of t^n:
//
//   u** - dt L_h(u**) = u*,   L_h u = sum_f c_f nu_f (u_nb - u),   UH** = UH* + WL^n (u** - u*)
//
// with u* the velocity of the predictor UH* (desingularised below A 546, as the stage velocities), nu_f the mean of the
// two cells (VISC + EV, EVH with A 561) of t^n; face coefficients a_f = dt nu_f/dn_f between two wet fluid cells,
// 0 at walls, dry cells and open boundary faces (curvilinear: the face lengths over the cell area, as
// nhflow_curv::lapcoef). First order in time as the vertical diffusion of the column operator; the steady state is the
// same. Without diffusion (nu = 0) the predictor is unchanged.
//
// The systems (one per layer and component, 3 K in 3D) are solved together: Jacobi-preconditioned conjugate gradients
// on the symmetric form (rows times the cell area: W u + sum_f a_f l_f (u - u_nb) = W u*, l_f the face length), all
// systems in the same sweeps over the layer arrays, one halo exchange per component and two reductions (of all
// systems) per iteration, starting from u*. The systems are well conditioned (reaction 1: kappa <= 1 + 8 a_f/dx); a
// system stops when |r|_2 <= N 44 |b|_2. Before: 3 K separate REEFMG2D solves per step (30 in the abutment flume with
// 10 layers, each with its own multigrid set-up and messages, and a terminal line each).
//
// Not with wave breaking (A 550: hdiffusion_brk keeps its sub-steps), multi-block grids or mesh refinement (the 2D
// systems would need the composite grid of nhflow_amr_si): there the horizontal diffusion stays explicit.
// ---------------------------------------------------------------------------

#include"nhflow_momentum_SI.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include<cmath>
#include<vector>

bool nhflow_momentum_SI::hdiff_implicit(lexer *p)
{
    return p->A512==2 && p->geo_mb==0 && p->G1==0 && !(p->A550==1 || p->A550>=3);
}

void nhflow_momentum_SI::hdiffusion_implicit(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double starttime = pgc->timer();
    const double dt = p->dt;
    const int K = p->knoz;
    const double ht = thin_depth(p);
    const double hv4 = ht*ht*ht*ht;
    double *EVh = (p->A561>0) ? d->EVH : d->EV;
    const bool curv = p->geo_curv==1;
    const size_t N = fN;

    // the components: U, V (with j_dir 1), W
    double *comp[3] = {UHp, VHp, WHp};
    int cl[3], nc=0;
    for(int c=0; c<3; ++c)
    if(c!=1 || p->j_dir==1)
    cl[nc++] = c;

    const int ns = nc*K;    // systems: component a (of cl), layer k: a*K + k

    // the arrays are kept from step to step (zero where they are not written: the ghost cells of walls, faces outside
    // SLICELOOP1/2)
    std::vector<double> &fx = hiF[0], &fy = hiF[1], &D = hiF[2];

    if(hiF[0].size()!=N)
    {
    for(int q=0; q<3; ++q)
    hiF[q].assign(N,0.0);

        for(int a=0; a<3; ++a)
        {
        hdX[a].assign(N,0.0);
        hdR[a].assign(N,0.0);
        hdP[a].assign(N,0.0);
        hdA[a].assign(N,0.0);
        }
    }

    // a wet fluid cell (also of a neighbouring rank): the faces between two of them are open
    auto fl = [&](int a, int b)
    {
        const int q = (a-p->imin)*p->jmax + (b-p->jmin);
        return p->flagslice4[q]>0 && p->wet[q]==1;
    };

    // a cell of the diffusion: wet, above the wetting criterion
    auto act = [&]() { return p->wet[IJ]==1 && WL0(i,j)>p->A544; };

    // the velocity of a layer momentum (desingularised below A 546, as si_stage_vel)
    auto vel = [&](double uh)
    {
        const double h = WL0(i,j);

        if(h>=ht)
        return uh/h;

        return sqrt(2.0)*h/sqrt(h*h*h*h + hv4)*uh;
    };

    // the rows of the systems by columns: fn(q), q the index (IJK) of the cell k = 0; the wet columns only (a dry one has
    // no open face: its row is W x = 0)
    const int si = p->jmax*p->kmax, sj = p->j_dir==1 ? p->kmax : 0;
    auto columns = [&](auto &&fn)
    {
        SLICELOOP4
        if(p->wet[IJ]==1)
        {
        k=0;
        fn((size_t)(IJK));
        }
    };

    // the cell area (the weight of a row) and the face lengths
    auto area = [&]() { return curv ? p->AREA2D[IJ] : p->DXN[IP]*(p->j_dir==1 ? p->DYN[JP] : 1.0); };

    // face coefficients times the face length: x-faces (i,j)-(i+1,j), y-faces (i,j)-(i,j+1), every layer
    SLICELOOP1
    {
    const bool open = fl(i,j) && fl(i+1,j);
    const double r = open ? dt*(curv ? p->LEN1[IJ] : (p->j_dir==1 ? p->DYN[JP] : 1.0))/fdn(p,1,i,j) : 0.0;

    k=0;
    const int q = IJK;
    const double *__restrict v = d->VISC+q, *__restrict e = EVh+q;
    double *__restrict f = fx.data()+q;

        for(int c=0;c<K;++c)
        f[c] = open ? r*0.5*(v[c] + e[c] + v[c+si] + e[c+si]) : 0.0;
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    const bool open = fl(i,j) && fl(i,j+1);
    const double r = open ? dt*(curv ? p->LEN2[IJ] : p->DXN[IP])/fdn(p,2,i,j) : 0.0;

    k=0;
    const int q = IJK;
    const double *__restrict v = d->VISC+q, *__restrict e = EVh+q;
    double *__restrict f = fy.data()+q;

        for(int c=0;c<K;++c)
        f[c] = open ? r*0.5*(v[c] + e[c] + v[c+sj] + e[c+sj]) : 0.0;
    }

    exchangeF(p,pgc,fx.data());
    exchangeF(p,pgc,fy.data());

    // diagonal, right-hand side b = W u*, x0 = u*, r0 = b - A x0 (for the convergence the norm of b)
    std::vector<double> bb(ns,0.0), rz(ns,0.0), red(2*ns,0.0);
    std::vector<char> on(ns,1);

    SLICELOOP4
    if(p->wet[IJ]==1)
    {
    const double W = area();
    const bool ac = act();

    k=0;
    const size_t q = IJK;
    const double h = WL0(i,j);
    // (the factor of vel in a film)
    const double sf = h>=ht ? 1.0 : sqrt(2.0)*h/sqrt(h*h*h*h + hv4);
    {
    const double *__restrict fe = fx.data()+q, *__restrict fw = fx.data()+q-si, *__restrict fn = fy.data()+q, *__restrict fs = fy.data()+q-sj;
    double *__restrict Dq = D.data()+q;
    const bool yd = p->j_dir==1;
    for(int c=0;c<K;++c)
    Dq[c] = W + fe[c] + fw[c] + (yd ? fn[c] + fs[c] : 0.0);
    }

        for(int a=0; a<nc; ++a)
        {
        const double *__restrict A = comp[cl[a]] + PIJK;
        double *__restrict X = hdX[a].data()+q;

            if(!ac)
            for(int c=0;c<K;++c)
            X[c] = 0.0;

            else if(h>=ht)
            for(int c=0;c<K;++c)
            X[c] = A[c]/h;

            else
            for(int c=0;c<K;++c)
            X[c] = sf*A[c];
        }
    }

    // A x: W x + sum_f c_f (x - x_nb); x with its halo
    auto apply = [&](const std::vector<double> &xv, std::vector<double> &yv)
    {
        const bool yd = p->j_dir==1;

        columns([&](size_t q)
        {
        const double *__restrict x = xv.data()+q, *__restrict Dq = D.data()+q;
        const double *__restrict fe = fx.data()+q, *__restrict fw = fx.data()+q-si, *__restrict fn = fy.data()+q, *__restrict fs = fy.data()+q-sj;
        double *__restrict y = yv.data()+q;

            if(yd)
            for(int c=0;c<K;++c)
            y[c] = Dq[c]*x[c] - fe[c]*x[c+si] - fw[c]*x[c-si] - (fn[c]*x[c+sj] + fs[c]*x[c-sj]);

            else
            for(int c=0;c<K;++c)
            y[c] = Dq[c]*x[c] - fe[c]*x[c+si] - fw[c]*x[c-si];
        });
    };

    for(int a=0; a<nc; ++a)
    {
    std::vector<double> &Ap = hdA[a];
    exchangeC(p,pgc,hdX[a].data());
    apply(hdX[a],Ap);

    double *__restrict sb = &bb[a*K], *__restrict sz = &rz[a*K], *__restrict sr = &red[a*K];

        columns([&](size_t q)
        {
        const double W = area();
        const double *__restrict x = hdX[a].data()+q, *__restrict y = Ap.data()+q, *__restrict Dq = D.data()+q;
        double *__restrict R = hdR[a].data()+q, *__restrict P = hdP[a].data()+q;

            for(int c=0;c<K;++c)
            {
            const double b = W*x[c];
            const double r = b - y[c];
            R[c] = r;
            P[c] = r/Dq[c];
            sb[c] += b*b;
            sz[c] += r*r/Dq[c];
            sr[c] += r*r;
            }
        });
    }

    // (b.b, r.r, r.z): one reduction
    {
    std::vector<double> v(3*ns);
    for(int s=0; s<ns; ++s)
    {
    v[s] = bb[s];
    v[ns+s] = red[s];
    v[2*ns+s] = rz[s];
    }
    MPI_Allreduce(MPI_IN_PLACE,v.data(),3*ns,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    for(int s=0; s<ns; ++s)
    {
    bb[s] = v[s];
    rz[s] = v[2*ns+s];
    on[s] = (bb[s]>0.0 && v[ns+s]>p->N44*p->N44*bb[s]) ? 1 : 0;
    }
    }

    std::vector<double> pap(ns), alpha(ns), rr(ns), rzn(ns);
    int it=0;

    auto any = [&]() { for(int s=0; s<ns; ++s) if(on[s]) return true; return false; };

    while(any() && it<p->N46)
    {
        ++it;
        std::fill(pap.begin(),pap.end(),0.0);

        // p.Ap of every system
        for(int a=0; a<nc; ++a)
        {
        exchangeC(p,pgc,hdP[a].data());
        apply(hdP[a],hdA[a]);

        double *__restrict sp = &pap[a*K];

            columns([&](size_t q)
            {
            const double *__restrict P = hdP[a].data()+q, *__restrict A = hdA[a].data()+q;
            for(int c=0;c<K;++c)
            sp[c] += P[c]*A[c];
            });
        }

        MPI_Allreduce(MPI_IN_PLACE,pap.data(),ns,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

        for(int s=0; s<ns; ++s)
        alpha[s] = (on[s] && pap[s]>0.0) ? rz[s]/pap[s] : 0.0;

        std::fill(rr.begin(),rr.end(),0.0);
        std::fill(rzn.begin(),rzn.end(),0.0);

        for(int a=0; a<nc; ++a)
        {
        const std::vector<double> &Ap = hdA[a];

        const double *__restrict al = &alpha[a*K];
        double *__restrict sr = &rr[a*K], *__restrict sz = &rzn[a*K];

            columns([&](size_t q)
            {
            const double *__restrict P = hdP[a].data()+q, *__restrict A = Ap.data()+q, *__restrict Dq = D.data()+q;
            double *__restrict X = hdX[a].data()+q, *__restrict R = hdR[a].data()+q;

                for(int c=0;c<K;++c)
                {
                X[c] += al[c]*P[c];
                const double r = R[c] - al[c]*A[c];
                R[c] = r;
                sr[c] += r*r;
                sz[c] += r*r/Dq[c];
                }
            });
        }

        {
        std::vector<double> v(2*ns);
        for(int s=0; s<ns; ++s)
        {
        v[s] = rr[s];
        v[ns+s] = rzn[s];
        }
        MPI_Allreduce(MPI_IN_PLACE,v.data(),2*ns,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
        for(int s=0; s<ns; ++s)
        {
        rr[s] = v[s];
        rzn[s] = v[ns+s];
        }
        }

        // p = z + beta p; a converged system stops (its x stays)
        for(int s=0; s<ns; ++s)
        if(on[s] && rr[s]<=p->N44*p->N44*bb[s])
        on[s] = 0;

        for(int s=0; s<ns; ++s)
        pap[s] = rz[s]>0.0 ? rzn[s]/rz[s] : 0.0;        // beta

        for(int a=0; a<nc; ++a)
        {
        const double *__restrict beta = &pap[a*K];
        const char *__restrict onk = &on[a*K];

            columns([&](size_t q)
            {
            const double *__restrict R = hdR[a].data()+q, *__restrict Dq = D.data()+q;
            double *__restrict P = hdP[a].data()+q;
            for(int c=0;c<K;++c)
            P[c] = onk[c] ? R[c]/Dq[c] + beta[c]*P[c] : 0.0;
            });
        }

        for(int s=0; s<ns; ++s)
        rz[s] = rzn[s];
    }

    // UH** = UH* + WL^n (u** - u*)
    for(int a=0; a<nc; ++a)
    {
    double *A = comp[cl[a]];

        SLICELOOP4
        if(act())
        {
        k=0;
        const double h = WL0(i,j);
        const double *__restrict X = hdX[a].data() + IJK;
        double *__restrict Aq = A + PIJK;

            if(h>=ht)
            for(int c=0;c<K;++c)
            Aq[c] += h*(X[c] - Aq[c]/h);

            else
            for(int c=0;c<K;++c)
            Aq[c] += h*(X[c] - vel(Aq[c]));
        }
    }

    // the iterations and time of the step (both passes of tl2; si_begin resets them)
    hd_iter += it;
    hd_sys = ns;
    hd_time += pgc->timer() - starttime;
}
