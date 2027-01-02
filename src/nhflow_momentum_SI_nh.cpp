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

// ---------------------------------------------------------------------------
// NHFLOW semi-implicit step (A 510 11/12/13) with the non-hydrostatic pressure (A 520 > 0), after the multilayer solver
// of Popinet 2020 (non-hydrostatic, with the implicit free surface): the non-hydrostatic
// pressure phi = p/rho and the free surface eta^{n+1} come out of one coupled linear system per step.
//
// Layers k = 0 .. K-1 of the sigma grid, thickness h_k = WL dsig_k. phi lives on the layer interfaces: phi_k on the
// lower interface of layer k (phi_0 on the bed), phi_K = 0 at the surface (the K unknowns of a column, as the explicit
// NHFLOW, d->P). Per layer (layer-integrated, kinematic):
//
//   d_t (h u)_k = ... - g h_k grad(eta) - grad(h phi)_k + [phi grad(z)]_k      (the last two: pg_k, on the faces)
//   d_t (h w)_k = ...                                    - [phi]_k
//   div(h u)_k - [u . grad(z)]_k + [w]_k = 0                                    (incompressibility of layer k)
//
// with the Keller box scheme in the vertical: phi_k of a layer = (phi_{k-1/2} + phi_{k+1/2})/2, the interface
// velocities from w_{k+1/2} = 2 w_k - w_{k-1/2}, w_{-1/2} = u_0 . grad(z_b) (Popinet 2020 takes 0 there: it holds
// on a flat bed only). The face term pg_k: the conservative form of -grad(h phi) + [phi grad z] with the
// face differences of the interface heights (slopes limited to tan 30 deg, max_slope), times H_f/(mean h) of the face.
// [u . grad(z)]_k with the interface slopes of the cell (centred) and u_k on the upper, u_{k-1} on the lower interface;
// with tl2 u^{n+1} estimated from the predictor and the acceleration of the step before (nh_prepare).
//
// Time levels: phi fully implicit, it acts on the velocities over dt; the constraint holds for the velocities of
// t^{n+1}, the layer discharges Q_k^{n+1} and w^{n+1} = w* - dt [phi]_k/h_k (Popinet 2020: those of t^{n+theta}; with them
// the vertical velocity of the Beji & Battjes bar developed an odd-even mode in the vertical at dt 0.01, theta 0.5,
// w^{n+1} = 2 w^{n+theta} - w*). The mass row moves WL with the transport of the step, T_k = theta Q_k^{n+1} +
// (1-theta) Q_k^n (eta_update). The hydrostatic part is the semi-implicit step of nhflow_momentum_SI
// (face_update: Q_k^{n+1} = Q~_k - dt g H_f (theta G^{n+1} + (1-theta) G^n) r_k), so eta^{n+1} and phi^{n+1} are
// coupled through the face discharges: the mass row of a column (eta_update) and the K constraint rows.
// Layer thicknesses of the face terms of the pressure: WL extrapolated to t^{n+1/2} (nh_levels); the geometry of the
// constraint (interface slopes, the depth that turns WH into w and the Keller box layer thickness) at t^{n+1}, WL
// extrapolated (nh_wl1), as the constraint holds for the velocities of t^{n+1}.
//
// After the solve: Q_k += dt pg_k/dsig_k on the faces (face_update), UH_k += the mean of that of the open faces of a
// cell (as the gravity term), WH_k -= dt [phi]_k/dsig_k (cell_update).
//
// Non-hydrostatic cells: wet, deeper than 10 A 544, p->deep, wet neighbours; phi = 0 elsewhere. Open boundary faces
// carry no pressure term.
//
// [u . grad z]_k with the interface slopes of the geometry of t^{n+1} from the solve itself: z_m = z_b + sig_m (WL^n +
// eta^{n+1} - eta^n), centred (nh_prepare: the part of t^n, NSX/NSY, and the cells whose eta enters; nh_residual,
// nh_assemble: the change of eta, implicit). Before, the geometry was extrapolated to t^{n+1} (2 WLh - WL^n): in a
// current the waves of 5 - 6 cells grew by 6 - 8 % per step from a gravity Courant number of about 1 (2D flume, h 0.109
// m, U 0.42 m/s, dx 1 cm, dt 0.012 s; one layer or ten). A linear (von Neumann) analysis of the one-layer step (Keller
// box, the two passes of tl2, the multilayer flux, theta) gives the same growth and locates it in this term: the
// extrapolation of an oscillation of omega_abs dt ~ 1 over a step. With eta^{n+1} the step is stable there up to the
// advective limit of the predictor (Courant 0.6 with SSP-RK2 and WENO5, 0.84 with SSP-RK3 tested), for theta 0.55
// and 0.5. A slope that already exceeds the limit at t^n (tan 30 deg, nh_lim) stays at the limit, without eta^{n+1}, so
// that the rows stay linear. The limit holds for the magnitude of the slope, not for x and y each: a bank diagonal to the
// grid kept up to 39 deg otherwise, and the step was unstable there (rockslide into a fjord with 45 deg banks, 50 m cells:
// velocities on the banks above 1000 m/s after 15 to 80 s at four time steps).
//
// Solution (nh_solve): the operator is the residual F(x) of the full step with x = (eta, phi_0 .. phi_{K-1}) per
// column; A x = F(x) - F(0), A assembled directly from the derivatives of the face discharges (nh_dfaces, nh_assemble;
// checked against probing F with three or five colours with the environment variable NHCHECK). One cell in y on one rank: band LU of the interleaved unknowns (bandwidth
// 2 (K+1)). Otherwise (2D, MPI): FGMRES(30) preconditioned with the multigrid of nhflow_si_nhmg, whose relaxation
// solves the K+1 unknowns of a column at once, as in Popinet 2020; the coarse levels by aggregation,
// V(1,1) cycle, the initial guess extrapolated in time: 4 - 5 iterations per step at A 506 1e-4.
// ---------------------------------------------------------------------------

#include"nhflow_momentum_SI.h"
#include"gcsl_yskip.h"
#include"sflow_curv.h"
#include"si_eta2D.h"
#include"nhflow_drywall.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"slide2D.h"
#include"ghostcell.h"
#include"sflow_momentum_SI_nh.h"
#include"nhflow_si_nhmg.h"
#include<vector>
#include<memory>
#include<algorithm>
#include<cmath>

namespace
{
// the limit of the interface slopes (tan 30 deg, as Popinet 2020)
const double nh_max_slope = 0.577350269189626;

inline double nh_lim(double dz, double dx)
{
    const double s = dz/dx;
    return dx*(fabs(s)<nh_max_slope ? s : (s>0.0 ? nh_max_slope : -nh_max_slope));
}
}

// the vector operations of FGMRES (nh_solve_mg); the sums in eight parts, so that they are vector loops on any compiler
namespace
{
inline double fg_dot(const double *__restrict u, const double *__restrict v, size_t n)
{
    double s[8] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    size_t q=0;
    for(; q+8<=n; q+=8)
    for(int l=0; l<8; ++l)
    s[l] += u[q+l]*v[q+l];

    double r = ((s[0]+s[4]) + (s[1]+s[5])) + ((s[2]+s[6]) + (s[3]+s[7]));
    for(; q<n; ++q)
    r += u[q]*v[q];
    return r;
}

inline double fg_max(const double *u, size_t n)
{
    double s[8] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    size_t q=0;
    for(; q+8<=n; q+=8)
    for(int l=0; l<8; ++l)
    {
    const double a = fabs(u[q+l]);
    s[l] = a>s[l] ? a : s[l];
    }

    double r = 0.0;
    for(int l=0; l<8; ++l)
    r = MAX(r,s[l]);
    for(; q<n; ++q)
    r = MAX(r,fabs(u[q]));
    return r;
}

template<class X> inline void fg_axpy(double *__restrict y, double a, const X *__restrict x, size_t n)
{
    for(size_t q=0; q<n; ++q)
    y[q] += a*(double)x[q];
}
}

void nhflow_momentum_SI::nh_ini(lexer *p)
{
    nh = (p->A520>0);

    if(!nh)
    return;

    p->Darray_lazy(NSFx,lN);
    p->Darray_lazy(NSFy,lN);

    nh_brk = p->A558;   // A 558: the breaking limiter |w| <= A 558 sqrt(g H) of Popinet 2020 (nh_cell)

    const int N = lN;
    double **arr[] = {&NQx,&NQy,&WHS,&PHI,&PHIo,&NSX,&NSY};
    for(double **a : arr)
    p->Darray_lazy(*a,N);

    nhreg = (p->A630>0);

    nh_NC = (size_t)p->imax*p->jmax*(p->kmax+2);
    nWLh.assign((size_t)p->imax*p->jmax,0.0);
    nWLo.assign((size_t)p->imax*p->jmax,-1.0);
    nWLm.assign((size_t)p->imax*p->jmax,-1.0);
    nAct.assign((size_t)p->imax*p->jmax,0);
    nPw.assign((size_t)p->imax*p->jmax,1.0);

    // one curvilinear grid (nhflow_momentum_SI_nhcurv.cpp)
    nhcv = (p->geo_curv==1);
    nhco = nhcv && cvN;

    if(nhcv)
    {
    nCL1.assign((size_t)p->imax*p->jmax,0.0);
    nCL2.assign((size_t)p->imax*p->jmax,0.0);
    nCT.assign((size_t)4*p->imax*p->jmax,0.0);
    }
}

double* nhflow_momentum_SI::wd_ckpt()
{
    return psi!=nullptr ? psi->wd_state() : nullptr;
}

// after a restart: the face discharges are there; without the levels of the pressure (a checkpoint of an earlier version, or
// written before the first step) the initial guess has no step before
void nhflow_momentum_SI::ckpt_restored()
{
    qini = true;

    if(psi!=nullptr)
    psi->wd_back = true;

    if(!nh)
    return;

    bool have = false;
    for(double v : nEtaP)
    if(v<1.0e29 && v!=0.0)
    have = true;

    if(!have)
    {
    nEtaP.clear();
    nPhiP.clear();
    }

    ho_phi = have;
}

void nhflow_momentum_SI::nh_free()
{
    double **arr[] = {&NQx,&NQy,&WHS,&PHI,&PHIo,&NSX,&NSY,&NSFx,&NSFy};
    for(double **a : arr)
    if(*a!=nullptr)
    {
    free(*a);
    *a = nullptr;
    }
}

void nhflow_momentum_SI::nh_begin(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // time levels of the nonlinear terms of the step (as the semi-implicit SFLOW, nh_levels there), with the
    // non-hydrostatic pressure (A 520 > 0) and with the one-step predictor (A 510 11): with t^n the waves on the Beji &
    // Battjes bar steepened too much behind the bar, the more the larger dt
    //  - the face depths of the gravity term (H_f, face_depth) at t^{n+1/2}, extrapolated from t^n and t^{n-1}
    //    (the estimate pass; the second pass of tl2 takes them from eta^{n+1} of the estimate, mid_depths)
    //  - omega (the vertical advection of the column operator) at t^{n+1/2}
    // The advecting transport of the predictor is that of the estimate pass of step_single (tl2)
    const double r = p->dt/MAX(p->dt_old,1.0e-20);

    // the face depth of the mass flux (hMx, hMy; si_assemble) between two wet non-shoreline cells, second order in
    // space: WL of the upwind cell of t^n extrapolated to the face, WL_f = WL_up + a g dx/2, g the slope of WL of the
    // upwind cell, limited: van Leer, Superbee or van Albada (A 514 1, 2, 3), minmod otherwise. The face depth of the
    // gravity term (Hx, Hy) stays the mean of the two cells (mlflux_faces).
    // The depth of t^n, not that of t^{n+1/2}: the face discharge of the predictor is hMx times the cell velocities
    // UHD/WL^n, and UHD (the conservative advection with the transport of the step) and the vertical advection of the
    // face column already carry the change of the layer thickness over the step, so the discharge is that of WL^{n+1}.
    // Before, the face depth was moved along u to t^{n+1/2} as well (BCG, WL_up + a (1 - a c) g dx/2, c = u dt/dx):
    // half a step counted twice for the advective part of the change of the depth, and in a steady flow a face depth
    // that depended on dt. The steep periodic wave (Stokes-5, kh 3, H/L 0.066, 4 layers, C 2) lost 0.4 % less of
    // its height over 22 L without it; with the depth moved by the whole half step (from the estimate pass) it lost
    // 3.5 % more. A 549 1 (the velocity form, nhflow_momentum_SI_elm.cpp) keeps it: there the predictor carries no change
    // of the depth
    const double cm = elm_mode(p)==1 ? 1.0 : 0.0;
    {
    auto glim = [&](double sl, double sr)
    {
        if(sl*sr<=0.0)
        return 0.0;

        const double a = fabs(sl), b = fabs(sr), sg = sl>0.0 ? 1.0 : -1.0;

        if(p->A514==1)
        return 2.0*sl*sr/(sl + sr);

        if(p->A514==2)
        return sg*MAX(MIN(2.0*a,b),MIN(a,2.0*b));

        if(p->A514==3)
        return sl*sr*(sl + sr)/(sl*sl + sr*sr);

        return sg*MIN(a,b);
    };

    // wet deep cells; MPI: from the neighbouring ranks (flagslice4 marks only the first ghost column of a rank boundary)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    {
    const int q=(ii-p->imin)*p->jmax + (jj-p->jmin);
    tS(ii,jj) = (p->flagslice4[q]>0 && p->wet[q]==1 && p->deep[q]==1) ? 1.0 : 0.0;
    }

    exchange4(p,pgc,tS);

    auto fsw = [&](int a, int c) { return tS(a,c)>0.5; };

        SLICELOOP1
        if(Hx(i,j)>0.0 && fsw(i,j) && fsw(i+1,j) && fsw(i-1,j) && fsw(i+2,j))
        {
        const double u = qx(i,j)/Hx(i,j);
        const double dx = p->geo_curv==1 ? MAX(sflow_curv::dnorm(p,1,i,j),1.0e-12) : p->DXP[IP];   // curvilinear: along the normal
        const double c = cm*u*p->dt/dx;
        const double a = u>=0.0 ? 1.0 : -1.0;
        const int iu = u>=0.0 ? i : i+1;
        const double g = glim(d->WL(iu,j) - d->WL(iu-1,j),d->WL(iu+1,j) - d->WL(iu,j));
        hMx[IJ] = MIN(MAX(d->WL(iu,j) + a*(1.0 - a*c)*0.5*g, p->A544), step_depth(p,d,1,i,j));
        }

        if(p->j_dir==1)
        SLICELOOP2
        if(Hy(i,j)>0.0 && fsw(i,j) && fsw(i,j+1) && fsw(i,j-1) && fsw(i,j+2))
        {
        const double u = qy(i,j)/Hy(i,j);
        const double dy = p->geo_curv==1 ? MAX(sflow_curv::dnorm(p,2,i,j),1.0e-12) : p->DYP[JP];
        const double c = cm*u*p->dt/dy;
        const double a = u>=0.0 ? 1.0 : -1.0;
        const int ju = u>=0.0 ? j : j+1;
        const double g = glim(d->WL(i,ju) - d->WL(i,ju-1),d->WL(i,ju+1) - d->WL(i,ju));
        hMy[IJ] = MIN(MAX(d->WL(i,ju) + a*(1.0 - a*c)*0.5*g, p->A544), step_depth(p,d,2,i,j));
        }
    }

    // omega of the step before (from its transport, t^{n-1+theta}) to t^{n+1/2}, for the Crank-Nicolson vertical
    // advection of the column operator (finish() computes it new at the end of the step): (1 - theta) dt_old + dt/2
    // ahead, e = (1 - theta) + r/2 (written so that theta 1/2 gives 0.5 (1 + r) exactly)
    const double e = 0.5*(1.0+r) + (0.5-theta);

    if(onestep || nh || tl2)
    {
        const int NF = p->imax*p->jmax*p->kmaxF;

        if(std::isnan(nOmP[0]))
        nOmP.assign(d->omegaF,d->omegaF+NF);

        for(int q=0; q<NF; ++q)
        {
        const double o = d->omegaF[q];
        d->omegaF[q] = o + e*(o - nOmP[q]);
        nOmP[q] = o;
        }
    }

    SLICELOOP1
    {
    const double h = Hx(i,j);
        if(h>0.0 && nHxo[IJ]>0.0)
        Hx(i,j) = MAX(h + 0.5*r*(h - nHxo[IJ]), p->A544);
    nHxo[IJ] = h;
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    const double h = Hy(i,j);
        if(h>0.0 && nHyo[IJ]>0.0)
        Hy(i,j) = MAX(h + 0.5*r*(h - nHyo[IJ]), p->A544);
    nHyo[IJ] = h;
    }

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

void nhflow_momentum_SI::nh_levels(lexer *p, fdm_nhf *d)
{
    // the layer thicknesses of the non-hydrostatic terms at t^{n+1/2}, extrapolated from t^n and t^{n-1}. A further solve of
    // the step (a grid that is not orthogonal, nhco_it) keeps them: the level of the step before (nWLo) is gone by then
    if(nhco_it>0)
    return;

    const double r = p->dt/MAX(p->dt_old,1.0e-20);

    SLICELOOP4
    {
    const double wo = nWLo[IJ];
    const bool ok = wo>0.0 && WL0(i,j)>p->A544;
    nWLh[IJ] = ok ? MAX(WL0(i,j) + 0.5*r*(WL0(i,j) - wo), p->A544) : WL0(i,j);
    nWLo[IJ] = WL0(i,j);

        // the second pass of tl2: with eta^{n+1} of the estimate (mid_depths)
        if(tl2 && nWLm[IJ]>0.0)
        nWLh[IJ] = nWLm[IJ];
    }
}

double nhflow_momentum_SI::nh_wl1(lexer *p, int a, int c)
{
    // the depth of t^{n+1} for the constraint: WL^n + r (WL^n - WL^{n-1}) = 2 WLh - WL^n (ghost columns: as WLh)
    const int q = (a-p->imin)*p->jmax + (c-p->jmin);
    return MAX(2.0*nWLh[q] - WL0(a,c),p->A544);
}

void nhflow_momentum_SI::nh_prepare(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // A 630: the weights of the columns and faces (once, the grid does not move)
    if(nhreg && nhAc.empty())
    nh_region(p,pgc);

    // non-hydrostatic cells, w* (the predictor with the implicit vertical advection, as cell_update), the slopes of
    // the interfaces of the cells (centred, limited) for [u . grad z] and the bed condition
    const int K = p->knoz;
    auto in = [&](int a, int c) { return p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]>0; };
    auto wt = [&](int a, int c) { const int q = (a-p->imin)*p->jmax + (c-p->jmin); return p->flagslice4[q]>0 && p->wet[q]==1; };
    auto dry = [&](int a, int c) { return in(a,c) && !wt(a,c); };

    nh_levels(p,d);

    // the layer thickness of the nh terms of the ghost cells: their WL (walls: mirrored)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    if(!in(ii,jj))
    nWLh[(ii-p->imin)*p->jmax + (jj-p->jmin)] = MAX(d->WL(ii,gcsl_yrow(p,jj)),0.0);

    // MPI: nWLh of the columns of the neighbouring ranks (nh_faces, the slopes)
    if(p->mpi_size>1)
    {
        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
        tS(ii,jj) = nWLh[(ii-p->imin)*p->jmax + (jj-p->jmin)];

        exchange4(p,pgc,tS);

        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
        nWLh[(ii-p->imin)*p->jmax + (jj-p->jmin)] = tS(ii,jj);
    }

    SLICELOOP4
    {
    // dry land next to deep water (A 541, nhflow_drywall.h): the column stays non-hydrostatic, its dry faces carry
    // no discharge
    const bool a = p->wet[IJ]==1 && WL0(i,j)>10.0*p->A544 && p->deep[IJ]==1
                && (nhflow_drywall::cliff(p,d,i,j,WL0(i,j))
                    || (!dry(i-1,j) && !dry(i+1,j) && (p->j_dir==0 || (!dry(i,j-1) && !dry(i,j+1)))));
    nAct[IJ] = (a && !df_col(p,i,j) && (!nhreg || nhAc[IJ]>0.0)) ? 1 : 0;

    // A 505 1: the inner part of a relaxation zone (sigma dt > rz_nhcut, the zone takes more than 95 % per step) is
    // hydrostatic, the targets carry the non-hydrostatic pressure of the wave there. With phi there too, its terms damped
    // by 1/(1 + sigma dt), the solve made phi (1 + sigma dt) times larger (up to some 700 next to the wall at the end of
    // a generation zone, where the zone weight goes to 0), and the small difference between the damping of the faces and
    // of the cells drove the velocity of single cells there to 1.5 m/s (case 2 tank, dt 0.04 s; 0.4 m/s in the waves)
    if(rzimp && nAct[IJ])
    {
    k=0;
    if(MAX(rzSL[IJ],rzSU[PIJK])>rz_nhcut)
    nAct[IJ] = 0;
    }
    }

    // w*: the vertical advection of the step (column operator without viscosity), as cell_update
    whsC.assign((size_t)p->imax*p->jmax,0);

    SLICELOOP4
    {
        if(p->wet[IJ]==1)
        {
        for(k=0;k<K;++k)
        {
        wnu[k] = 0.0;
        wb[k] = WHp[PIJK];
        }

        if(ld)
        ld_cell(p,2);
        col_coef(p,d,col_depth(p,d,i,j),i,j,i,j,wnu.data(),wcu.data(),wcl.data(),wcd.data());

        // A 505 1: the damping of the relaxation zones, as cell_update
        if(rzimp)
        for(k=0;k<K;++k)
        {
        wcd[k] += rzSW[PIJK];
        wb[k] += rzSW[PIJK]*rzWH[PIJK];
        }

        if(thv<1.0)
        {
        for(k=0;k<K;++k)
        wx[k] = WH0[PIJK];
        col_adv_rhs(p,wx.data(),wb.data());
        }

        col_solve(p,wcu.data(),wcl.data(),wcd.data(),0.0,wb.data(),wx.data());

        for(k=0;k<K;++k)
        WHS[PIJK] = wx[k];

        whsC[IJ] = 1;
        }

        else
        for(k=0;k<K;++k)
        WHS[PIJK] = 0.0;
    }

    // tl2: the velocities of [u . grad z] and of the bed condition at t^{n+1}, as the constraint holds for them: the cell
    // predictor plus the acceleration of the implicit part of the step before, UH* + dt WL^{n+1} acc (O(dt^2)); with the
    // predictor alone (u*, without the gravity and pressure of the step) the nonlinear non-hydrostatic step was first
    // order (standing wave a/h 0.1, A 510 11: order 1.35 at T/1280, the error of the first quarter period halved with dt)
    if(tl2)
    {
    nUZx.assign(lN,0.0);
    nUZy.assign(lN,0.0);

        SLICELOOP4
        if(p->wet[IJ]==1)
        {
        const double H1 = nh_wl1(p,i,j);
            for(k=0;k<K;++k)
            {
            nUZx[PIJK] = UHD[PIJK] + p->dt*H1*accU[PIJK];
            nUZy[PIJK] = VHD[PIJK] + p->dt*H1*accV[PIJK];
            }
        }
    }

    // interface heights z_m = z_b + sig_m WL, m = 0 .. K; centred slopes of the cells (one-sided next to solids). The
    // constraint holds at t^{n+1}, so its geometry is that of t^{n+1}: WL^n + (eta^{n+1} - eta^n), the change of eta
    // from the solve (nh_residual, nh_assemble; see the top of the file). Here the part of t^n (NSX, NSY) and the
    // cells whose eta enters (nSx, nSy: the east and west, north and south cell, -9 none: an open boundary ghost or the
    // column itself one-sided on both sides; NSFx, NSFy 0 where the slope stays at its limit)
    auto zif = [&](int a, int c, int m) { return d->bed(a,c) + p->ZN[m+marge]*WL0(a,c); };

    nSx.assign((size_t)2*p->imax*p->jmax,-9);
    nSy.assign((size_t)2*p->imax*p->jmax,-9);
    nSdx.assign((size_t)p->imax*p->jmax,0.0);
    nSdy.assign((size_t)p->imax*p->jmax,0.0);

    // a side with an open boundary face (inflow, outflow, open edge): centred as in the interior, the ghost column
    // with the boundary state of the step (WLb of bc_faces: the inflow level, the outflow level, the open edge) on the
    // bed of the boundary cell. One-sided, the slope of the boundary column was twice that of its faces (the face
    // towards the ghost has the level of the boundary, as the face discharge): [u . grad z] of the constraint drove a
    // downward w in the column behind a fixed-discharge inflow, which the phi of the step held up as a steady jump of
    // the level at the inflow (abutment flume, 16 l/s, dx 1 cm: +21 mm in the first column, a lee wave behind it)
    wall_sides(p);

    auto zob = [&](int a, int c, int m) { return d->bed(i,j) + p->ZN[m+marge]*MAX(WLb(a,c),0.0); };

    SLICELOOP4
    for(int m=0; m<=K; ++m)
    {
    k = m;
    // (a column in front of dry land, A 541: one-sided next to the dry cells too, their level is that of the land)
    const bool cl = nhflow_drywall::cliff(p,d,i,j,WL0(i,j));
    auto ok = [&](int a, int c) { return cl ? wt(a,c) : in(a,c); };
    const unsigned char ws = wSide[(i-p->imin)*p->jmax + (j-p->jmin)];

    const bool oe = !ok(i+1,j) && (ws&2), ow = !ok(i-1,j) && (ws&1);
    const int ie = (ok(i+1,j) || oe) ? i+1 : i, iw = (ok(i-1,j) || ow) ? i-1 : i;
    // curvilinear grid: the centre distances along the index directions, the velocity transform (once per cell)
    if(nhcv && m==0)
    {
    const bool on_ = !ok(i,j+1) && (ws&8), os_ = !ok(i,j-1) && (ws&4);
    nh_curv_metric(p,ie,iw,oe,ow,(ok(i,j+1) || on_) ? j+1 : j,(ok(i,j-1) || os_) ? j-1 : j,on_,os_);
    }

    const double dx = nhcv ? nCL1[(i-p->imin)*p->jmax + (j-p->jmin)] : p->XP[ie+marge] - p->XP[iw+marge];
    const double ze = oe ? zob(ie,j,m) : zif(ie,j,m), zw = ow ? zob(iw,j,m) : zif(iw,j,m);
    NSX[PIJK] = dx>0.0 ? nh_lim(ze - zw,dx)/dx : 0.0;
    const double sx = dx>0.0 ? (ze - zw)/dx : 0.0;
    double sy = 0.0;
    NSFx[PIJK] = (dx>0.0 && fabs(ze - zw)<nh_max_slope*dx) ? 1.0 : 0.0;
    NSY[PIJK] = 0.0;
    NSFy[PIJK] = 0.0;

        if(m==0)
        {
        const size_t q = (size_t)((i-p->imin)*p->jmax + (j-p->jmin));
        nSx[2*q]   = oe ? -9 : ie-i;
        nSx[2*q+1] = ow ? -9 : iw-i;
        nSdx[q] = dx;
        }

        if(p->j_dir==1)
        {
        const bool on = !ok(i,j+1) && (ws&8), os = !ok(i,j-1) && (ws&4);
        const int jn = (ok(i,j+1) || on) ? j+1 : j, js = (ok(i,j-1) || os) ? j-1 : j;
        const double dy = nhcv ? nCL2[(i-p->imin)*p->jmax + (j-p->jmin)] : p->YP[jn+marge] - p->YP[js+marge];
        const double zn = on ? zob(i,jn,m) : zif(i,jn,m), zs = os ? zob(i,js,m) : zif(i,js,m);
        NSY[PIJK] = dy>0.0 ? nh_lim(zn - zs,dy)/dy : 0.0;
        sy = dy>0.0 ? (zn - zs)/dy : 0.0;
        NSFy[PIJK] = (dy>0.0 && fabs(zn - zs)<nh_max_slope*dy) ? 1.0 : 0.0;

            if(m==0)
            {
            const size_t q = (size_t)((i-p->imin)*p->jmax + (j-p->jmin));
            nSy[2*q]   = on ? -9 : jn-j;
            nSy[2*q+1] = os ? -9 : js-j;
            nSdy[q] = dy;
            }
        }

        // the limit for the magnitude of the slope
        const double sm = sqrt(sx*sx + sy*sy);

        if(p->j_dir==1 && sm>nh_max_slope)
        {
        NSX[PIJK] = sx*(nh_max_slope/sm);
        NSY[PIJK] = sy*(nh_max_slope/sm);
        NSFx[PIJK] = NSFy[PIJK] = 0.0;
        }
    }

    // curvilinear grid: the velocities of [u . grad z] along the index directions
    if(nhcv)
    nh_curv_vel(p);
}

void nhflow_momentum_SI::nh_faces(lexer *p, fdm_nhf *d)
{
    // the layer discharges of phi on the faces, NQ_k = dt pg_k/dsig_k (per unit sigma, as Qx), pg_k the face term of the header
    const double dt = p->dt;
    const int K = p->knoz;
    auto in = [&](int a, int c) { return p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]>0; };
    auto hh = [&](int a, int c) { return nWLh[(a-p->imin)*p->jmax + (c-p->jmin)]; };
    auto zif = [&](int a, int c, int m) { return d->bed(a,c) + p->ZN[m+marge]*hh(a,c); };

    // face of cells (iL,jL) - (iR,jR), distance dx, face depth Hf; NQ of its layers
    auto face = [&](int iL, int jL, int iR, int jR, double dx, double Hf, double *NQ)
    {
        const int il=i, jl=j;

        if(!(in(iL,jL) && in(iR,jR)) || Hf<=0.0)
        {
        for(k=0;k<K;++k)
        NQ[PIJK] = 0.0;
        return;
        }

        const double hL = hh(iL,jL), hR = hh(iR,jR);
        const double c = (hL+hR)>1.0e-20 ? Hf/(dx*(hL + hR)) : 0.0;

        for(k=0;k<K;++k)
        {
        const double s  = p->DZN[KP];
        const double sl = nh_lim(zif(iR,jR,k) - zif(iL,jL,k),dx);
        const double su = nh_lim(zif(iR,jR,k+1) - zif(iL,jL,k+1),dx);

        i=iL; j=jL;
        const double fL = PHI[PIJK], uL = (k<K-1) ? PHI[PIJKp1] : 0.0;
        i=iR; j=jR;
        const double fR = PHI[PIJK], uR = (k<K-1) ? PHI[PIJKp1] : 0.0;
        i=il; j=jl;

        // (h_L - s_l) phi_L - (h_R + s_l) phi_R + (h_L + s_u) phi_L^up - (h_R - s_u) phi_R^up, the layer h = WL dsig
        const double br = (s*hL - sl)*fL - (s*hR + sl)*fR + (s*hL + su)*uL - (s*hR - su)*uR;

        NQ[PIJK] = dt*br*c/s;

        // VRANS: the inertia factor and the drag of the face layer
        if(vr)
        NQ[PIJK] *= (NQ==NQx ? vrSx : vrSy)[PIJK];

        }
    };

    SLICELOOP1
    face(i,j,i+1,j,nhcv ? fdn(p,1,i,j) : p->DXP[IP],Hx(i,j),NQx);

    if(p->j_dir==1)
    SLICELOOP2
    face(i,j,i,j+1,nhcv ? fdn(p,2,i,j) : p->DYP[JP],Hy(i,j),NQy);

    // open boundary faces: no pressure term
    for(const bc_face &f : bcf)
    {
    i=f.fi;
    j=f.fj;
    double *NQ = (f.cs==1 || f.cs==4) ? NQx : NQy;
        for(k=0;k<K;++k)
        NQ[PIJK] = 0.0;
    }
}

void nhflow_momentum_SI::nh_residual(lexer *p, fdm_nhf *d, ghostcell *pgc, const std::vector<double> &x, std::vector<double> &y, bool zero, bool rows)
{
    // F(x): the mass rows (eta_update) and the constraint rows of the step with x = (eta, phi_0 .. phi_{K-1}) per column;
    // rows false: only the state of x (etaI, PHI, the face terms and discharges), for the solution
    nh_load(p,pgc,x);
    nh_eval(p,d,pgc,x,y,zero,rows);
}

void nhflow_momentum_SI::nh_load(lexer *p, ghostcell *pgc, const std::vector<double> &x)
{
    // x into etaI and PHI of the columns of the grid (SLICELOOP4 order), their ghost cells; on a multi-block grid the
    // cells around the block are filled from the cells they stand for after this (nhflow_amr::si_nh_solve)
    const int K = p->knoz, B = K+1;

    int n=0;
    SLICELOOP4
    {
    etaI(i,j) = x[(size_t)B*n];

        for(k=0;k<K;++k)
        PHI[PIJK] = nAct[IJ] ? x[(size_t)B*n+1+k] : 0.0;
    ++n;
    }

    exchange4(p,pgc,etaI);
    pexchC(p,pgc,PHI);
}

void nhflow_momentum_SI::nh_eval(lexer *p, fdm_nhf *d, ghostcell *pgc, const std::vector<double> &x, std::vector<double> &y, bool zero, bool rows)
{
    // F(x) with etaI and PHI of nh_load
    // x = 0: phi = 0, the phi faces zero (nh_faces gives 0 on every face, and so the exchange)
    if(zero)
    {
    std::fill(NQx,NQx+lN,0.0);
    std::fill(NQy,NQy+lN,0.0);
    }

    else
    {
    nh_faces(p,d);
    pexchF(p,pgc,NQx);
    pexchF(p,pgc,NQy);
    }

    if(ho || nhco)
    ho_phi_add(p);

    face_update(p,d,pgc);

    if(rows)
    nh_rows(p,d,pgc,x,y);
}

// the rows of F(x) from the discharges of the faces (nh_eval)
void nhflow_momentum_SI::nh_rows(lexer *p, fdm_nhf *d, ghostcell *pgc, const std::vector<double> &x, std::vector<double> &y)
{
    const double dt = p->dt;
    const int K = p->knoz, B = K+1;
    const bool yd = (p->j_dir==1);

    int n=0;
    SLICELOOP4
    {
    // mass row: as eta_update, without the clipping at WL = 0
    double s=0.0;

    for(k=0;k<K;++k)
    s += p->DZN[KP]*layer_div_p(p,Tx,Ty);

    double w = WL0(i,j) - dt*s;

    if(mass_source)
    w += dt*wsrc(i,j);

    y[(size_t)B*n] = nPw[IJ]*(etaI(i,j) + d->depth(i,j)) - w;

    // A 505 1: the damping of the water level in the relaxation zones (as si_rhs, eta_update)
    if(rzimp)
    y[(size_t)B*n] += rzSL[IJ]*(etaI(i,j) - rzEL[IJ]);

    // VRANS: the storage n_s
    if(vr)
    y[(size_t)B*n] += (d->PORS(i,j) - 1.0)*(nPw[IJ]*(etaI(i,j) + d->depth(i,j)) - WL0(i,j));

    // cut columns at fixed solids: the storage of the open part
    const double cb = cutb(i,j);
    if(dfcut)
    y[(size_t)B*n] += (cb - 1.0)*(nPw[IJ]*(etaI(i,j) + d->depth(i,j)) - WL0(i,j));

        if(!nAct[IJ])
        {
        for(k=0;k<K;++k)
        y[(size_t)B*n+1+k] = x[(size_t)B*n+1+k];
        }

        else
        {
        // the depth of t^{n+1} (extrapolated): w^{n+1} = (WH* - dt [phi]/dsig)/WL^{n+1} as nh_cell and velcalc form it
        const double H0 = nh_wl1(p,i,j), Hh = H0;
        const double iH0 = 1.0/H0;

        // the interface slopes of the geometry of t^{n+1}: NSX + sig_m (de_e - de_w)/dx, de = eta^{n+1} - eta^n
        const size_t qc = (size_t)((i-p->imin)*p->jmax + (j-p->jmin));
        auto de = [&](int di, int dj) { return etaI(i+di,j+dj) - eta0(i+di,j+dj); };
        const double gx = nSdx[qc]>0.0 ? ((nSx[2*qc]>-9 ? de(nSx[2*qc],0) : 0.0) - (nSx[2*qc+1]>-9 ? de(nSx[2*qc+1],0) : 0.0))/nSdx[qc] : 0.0;
        const double gy = (yd && nSdy[qc]>0.0) ? ((nSy[2*qc]>-9 ? de(0,nSy[2*qc]) : 0.0) - (nSy[2*qc+1]>-9 ? de(0,nSy[2*qc+1]) : 0.0))/nSdy[qc] : 0.0;
        auto SX = [&](int m) { k=m; return NSX[PIJK] + NSFx[PIJK]*p->ZN[m+marge]*gx; };
        auto SY = [&](int m) { k=m; return NSY[PIJK] + NSFy[PIJK]*p->ZN[m+marge]*gy; };

        // the bed: w_b = u_0 . grad(z_b)
        k=0;
        const double *UU = (tl2 || nhcv) ? nUZx.data() : UHD, *VV = (tl2 || nhcv) ? nUZy.data() : VHD;
        double wlo = UU[PIJK]*iH0*SX(0) + (yd ? VV[PIJK]*iH0*SY(0) : 0.0);

        // the slide layer (W 150): the bed moves, w_b = dz_b/dt + u_0 . grad(z_b)
        if(d->slide!=nullptr)
        wlo += d->slide->wb(i,j);
        k=0;

        for(k=0;k<K;++k)
        {
        const double ds = p->DZN[KP];
        const double h = Hh*ds;
        const double ph_up = (k<K-1) ? PHI[PIJKp1] : 0.0;

        // divergence of the layer discharges of t^{n+1}
        double D = ds*layer_div_p(p,Qx,Qy);

        // [u . grad z]_k: u_k on the upper interface (k+1), u_{k-1} on the lower one, u_0 on the bed
        const int kc = k;
        const double uk = UU[PIJK]*iH0, vk = yd ? VV[PIJK]*iH0 : 0.0;
        const double um = kc>0 ? UU[PIJKm1]*iH0 : uk, vm = kc>0 ? (yd ? VV[PIJKm1]*iH0 : 0.0) : vk;
        double uz = uk*SX(kc+1) + (yd ? vk*SY(kc+1) : 0.0);
        uz -= um*SX(kc) + (yd ? vm*SY(kc) : 0.0);
        k=kc;

        D -= cb*uz;

        // [w]_k, Keller box, with w^{n+1}; 6DOF: in a cell of a body the body velocity (fb_wcell)
        const int fbc = fbon ? fb_wcell(p) : 0;
        // the water on top of a body starts from the velocity of the hull (fb_wtop)
        if(fbon && fb_wtop(p))
        wlo = fbW[IJKm1];
        // A 505 1: the phi term of w damped in a relaxation zone; A 630: divided by the weight of the column (nh_region)
        const double fw = (rzimp ? 1.0/(1.0 + rzSW[PIJK]) : 1.0)*nhvw(IJ);
        const double dtw = vr ? dt*vr_sw(p) : dt;    // VRANS: the inertia factor and the drag of w
        const double wk = fbc>0 ? fbW[IJK] : WHS[PIJK]*iH0 - fw*dtw*(ph_up - PHI[PIJK])/h;
        const double wup = 2.0*wk - wlo;
        D += cb*(wup - wlo);
        wlo = wup;

        // the scaling of the row (2 h/(theta dt) with theta 1, as Popinet 2020); 6DOF: a cell of a body above another
        // one, phi_k = phi_{k-1}
        y[(size_t)B*n+1+k] = fbc==2 ? PHI[PIJK] - PHI[PIJKm1] : D*2.0*h/dt;
        }
        }
    ++n;
    }
}

void nhflow_momentum_SI::nh_dfaces(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the derivatives of the layer discharges of the faces of the step (face_update with nh_faces) with respect to the
    // unknowns: Q_k = QA_k - dt g H_f (theta G^{n+1} + (1-theta) G^n) R_k - K_f G^{n+1} + NQ_k, G^{n+1} = (eta_R - eta_L)/dn
    // + c, NQ_k = dt c_f/dsig_k ((h_L dsig_k - s_l) phi_L,k - (h_R dsig_k + s_l) phi_R,k + (h_L dsig_k + s_u) phi_L,k+1
    // - (h_R dsig_k - s_u) phi_R,k+1); open boundary faces as face_update (riemann/flather: inflow or outflow as at
    // eta = 0, as F(0))
    const double dt = p->dt;
    const int K = p->knoz;

    // the layers of the columns only (index dqi: no vertical ghost cells, a third of a 3D array with 4 layers)
    const int NC = p->imax*p->jmax*K;

    // one cell in y (j_dir 0): only the row j = 0 is written and read (x faces), the others stay 0 from the first
    // step; zeroing whole arrays was 5 % of a 1D non-hydrostatic step
    const bool row0 = p->j_dir==0 && dQxL.size()==(size_t)NC;

    // one cell in y: the y-face arrays are written only by open y faces (none in 1D: then they stay 0 from the first
    // step and are not zeroed again)
    bool yopen = false;
    for(const bc_face &f : bcf)
    if(!(f.cs==1 || f.cs==4))
    yopen = true;

    for(std::vector<double> *v : {&dQxL,&dQxR,&dQyL,&dQyR,&pQxL0,&pQxR0,&pQxL1,&pQxR1,&pQyL0,&pQyR0,&pQyL1,&pQyR1})
    {
        if(!row0)
        v->assign(NC,0.0);

        else
        {
        const bool yarr = (v==&dQyL || v==&dQyR || v==&pQyL0 || v==&pQyR0 || v==&pQyL1 || v==&pQyR1);

        if(yarr && !yopen)
        continue;

        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        std::fill(v->begin()+dqi(p,ii,0,0),v->begin()+dqi(p,ii,0,0)+K,0.0);
        }
    }

    auto ci = [&]() { return dqi(p,i,j,k); };

    auto in = [&](int a, int c) { return p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]>0; };
    auto hh = [&](int a, int c) { return nWLh[(a-p->imin)*p->jmax + (c-p->jmin)]; };

    // nAct with the columns of the neighbouring ranks
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    tS(ii,jj) = 0.0;

    SLICELOOP4
    tS(i,j) = nAct[IJ] ? 1.0 : 0.0;

    exchange4(p,pgc,tS);

    nActG.assign((size_t)p->imax*p->jmax,0.0);
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    nActG[(ii-p->imin)*p->jmax + (jj-p->jmin)] = tS(ii,jj);

    auto act = [&](int a, int c) { return nActG[(a-p->imin)*p->jmax + (c-p->jmin)]>0.5; };

    std::vector<double> szb(K+1);
    double *__restrict sz = szb.data();

    // face of the cells (iL,jL) - (iR,jR) with the face index (iL,jL)
    auto face = [&](int iL, int jL, int iR, int jR, double dn, double dxp, double Hf, double Kf, const double *R,
                    double *dL, double *dR, double *pL0, double *pR0, double *pL1, double *pR1)
    {
        const int il=i, jl=j;
        i=iL; j=jL;

        k=0;
        const int q = PIJK;
        const size_t c0 = ci();
        const double *__restrict r = R+q;
        double *__restrict dl = dL+c0, *__restrict dr = dR+c0;

        for(int m=0;m<K;++m)
        {
        const double a = (dt*g*Hf*theta*r[m] + Kf)/dn;
        dl[m] = a;
        dr[m] = -a;
        }

        if(nh && in(iL,jL) && in(iR,jR))
        {
        const double hL = hh(iL,jL), hR = hh(iR,jR);
        const double c = (hL+hR)>1.0e-20 ? Hf/(dxp*(hL + hR)) : 0.0;
        const double aL = act(iL,jL) ? dt*c : 0.0, aR = act(iR,jR) ? dt*c : 0.0;
        const double zL = d->bed(iL,jL), zR = d->bed(iR,jR);
        const double *__restrict Z = p->ZN+marge, *__restrict D = p->DZN+marge;
        double *__restrict l0 = pL0+c0, *__restrict r0 = pR0+c0, *__restrict l1 = pL1+c0, *__restrict r1 = pR1+c0;

        // the slope of the interfaces
        for(int m=0;m<=K;++m)
        sz[m] = nh_lim((zR + Z[m]*hR) - (zL + Z[m]*hL),dxp);

            for(int m=0;m<K;++m)
            {
            l0[m] = aL/D[m]*(D[m]*hL - sz[m]);
            r0[m] = -aR/D[m]*(D[m]*hR + sz[m]);
            l1[m] = aL/D[m]*(D[m]*hL + sz[m+1]);
            r1[m] = -aR/D[m]*(D[m]*hR - sz[m+1]);
            }

        l1[K-1] = 0.0;
        r1[K-1] = 0.0;

            // VRANS (vrSx, vrSy), A 505 1: the phi terms of a face in a relaxation zone damped (face_update)
            for(const double *F : {vr ? &(iR!=iL ? vrSx : vrSy)[q] : nullptr, rzimp ? &(iR!=iL ? rzFx : rzFy)[q] : nullptr})
            if(F!=nullptr)
            for(int m=0;m<K;++m)
            {
            l0[m] *= F[m];
            r0[m] *= F[m];
            l1[m] *= F[m];
            r1[m] *= F[m];
            }
        }

        // 6DOF: a layer blocked by a body carries the discharge of the body motion (face_update), independent of the
        // unknowns
        if(fbon)
        for(k=0;k<K;++k)
        if(fb_blocked(p,iR!=iL ? 1 : 2))
        {
        dL[ci()] = dR[ci()] = 0.0;
        pL0[ci()] = pR0[ci()] = pL1[ci()] = pR1[ci()] = 0.0;
        }

        i=il; j=jl;
    };

    SLICELOOP1
    if(Hx(i,j)>0.0)
    face(i,j,i+1,j,fdn(p,1,i,j),nhcv ? fdn(p,1,i,j) : p->DXP[IP],Hx(i,j),kx(i,j),Rx,dQxL.data(),dQxR.data(),pQxL0.data(),pQxR0.data(),pQxL1.data(),pQxR1.data());

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0)
    face(i,j,i,j+1,fdn(p,2,i,j),nhcv ? fdn(p,2,i,j) : p->DYP[JP],Hy(i,j),ky(i,j),Ry,dQyL.data(),dQyR.data(),pQyL0.data(),pQyR0.data(),pQyL1.data(),pQyR1.data());

    // open boundary faces: no pressure term, the discharge as face_update
    for(const bc_face &f : bcf)
    {
        const bool xf = (f.cs==1 || f.cs==4);
        // the interior cell is the right one of the face for x- and y- (cs 1, 3), the left one for x+ and y+ (cs 4, 2)
        const bool intR = (f.cs==1 || f.cs==3);
        double *dL = xf ? dQxL.data() : dQyL.data();
        double *dR = xf ? dQxR.data() : dQyR.data();
        double *P4[4] = {xf ? pQxL0.data() : pQyL0.data(), xf ? pQxR0.data() : pQyR0.data(),
                         xf ? pQxL1.data() : pQyL1.data(), xf ? pQxR1.data() : pQyR1.data()};
        const double *R = xf ? Rx : Ry;
        const double Hf = xf ? Hx(f.fi,f.fj) : Hy(f.fi,f.fj);

        i=f.fi;
        j=f.fj;

        for(k=0;k<K;++k)
        {
        double a = 0.0;

            if(f.type==bc_level && Hf>0.0)
            a = -dt*g*Hf*theta*f.s/f.dxp*R[PIJK];

            if(f.type==bc_riemann || f.type==bc_flather)
            {
            const bool inflow = f.A - f.B*eta0(f.i,f.j)>0.0;
            a = -f.s*f.B*(inflow ? f.Qg[k] : f.wo[k]);
            }

        dL[ci()] = intR ? 0.0 : a;
        dR[ci()] = intR ? a : 0.0;

            for(int q=0;q<4;++q)
            P4[q][ci()] = 0.0;
        }
    }

    // MPI: the faces of the neighbouring ranks through a 3D array (exchangeF)
    if(p->mpi_size>1)
    {
    const int N = p->imax*p->jmax*(p->kmax+2);
    std::vector<double> scr(N,0.0);

        for(std::vector<double> *v : {&dQxL,&dQxR,&dQyL,&dQyR,&pQxL0,&pQxR0,&pQxL1,&pQxR1,&pQyL0,&pQyR0,&pQyL1,&pQyR1})
        {
        for(i=p->imin; i<p->imin+p->imax; ++i)
        for(j=p->jmin; j<p->jmin+p->jmax; ++j)
        for(k=0; k<K; ++k)
        scr[IJK] = (*v)[ci()];

        exchangeF(p,pgc,scr.data());

        for(i=p->imin; i<p->imin+p->imax; ++i)
        for(j=p->jmin; j<p->jmin+p->jmax; ++j)
        for(k=0; k<K; ++k)
        (*v)[ci()] = scr[IJK];
        }
    }
}

void nhflow_momentum_SI::nh_assemble(lexer *p, const std::function<void(int,int,int,int,int,double)> &sink)
{
    // entry by entry: the nonzero entries of the blocks of every column (nh_assemble_col)
    const int B = p->knoz+1;
    const int nd = (p->j_dir==1) ? 5 : 3;

    nh_assemble_col(p,[&](int ii, int jj, const double *A)
    {
        for(int dd=0;dd<nd;++dd)
        for(int tr=0;tr<B;++tr)
        for(int t=0;t<B;++t)
        {
        const double v = A[((size_t)dd*B + tr)*B + t];
        if(v!=0.0)
        sink(ii,jj,dd,tr,t,v);
        }
    });
}

void nhflow_momentum_SI::nh_assemble_col(lexer *p, const std::function<void(int,int,const double*)> &sink)
{
    // the rows of the coupled system of every column (as nh_residual, linear in x = (eta, phi_0 .. phi_{K-1})), as
    // blocks of the five columns: 0 the column, 1 +x, 2 -x, 3 +y, 4 -y; sink(i, j, block, row, unknown, value)
    const double dt = p->dt;
    const int K = p->knoz, B = K+1;
    const bool yd = (p->j_dir==1);
    std::vector<double> A((size_t)5*B*B);
    std::vector<double> wc(K), wl(K), dc(K);

    auto at = [&](int dd, int tr, int t) -> double& { return A[((size_t)dd*B + tr)*B + t]; };

    SLICELOOP4
    {
    std::fill(A.begin(),A.end(),0.0);

    // the derivatives of the layer discharge k of a face (face index fi,fj) into row tr with factor w: the left cell
    // of the face is block bL, the right one block bR
    auto addf = [&](int tr, double w, int fi, int fj, int bL, int bR, int kk, const std::vector<double> &dL,
                    const std::vector<double> &dR, const std::vector<double> &pL0, const std::vector<double> &pR0,
                    const std::vector<double> &pL1, const std::vector<double> &pR1)
    {
        const size_t q = dqi(p,fi,fj,kk);
        at(bL,tr,0) += w*dL[q];
        at(bR,tr,0) += w*dR[q];
        at(bL,tr,1+kk) += w*pL0[q];
        at(bR,tr,1+kk) += w*pR0[q];
            if(kk<K-1)
            {
            at(bL,tr,2+kk) += w*pL1[q];
            at(bR,tr,2+kk) += w*pR1[q];
            }
    };

    // a row with the divergence of the layer discharges k: east and west, north and south faces
    auto adddiv = [&](int tr, double w, int kk)
    {
        // (curvilinear grid: the face lengths over the cell area, as div)
        const double ax = nhcv ? w*flen(p,1,i,j)/carea(p,i,j) : w/p->DXN[IP];
        const double axw = nhcv ? w*flen(p,1,i-1,j)/carea(p,i,j) : ax;
        addf(tr, ax,i,  j,0,1,kk,dQxL,dQxR,pQxL0,pQxR0,pQxL1,pQxR1);
        addf(tr,-axw,i-1,j,2,0,kk,dQxL,dQxR,pQxL0,pQxR0,pQxL1,pQxR1);

            if(yd)
            {
            const double ay = nhcv ? w*flen(p,2,i,j)/carea(p,i,j) : w/p->DYN[JP];
            const double ays = nhcv ? w*flen(p,2,i,j-1)/carea(p,i,j) : ay;
            addf(tr, ay,i,j,  0,3,kk,dQyL,dQyR,pQyL0,pQyR0,pQyL1,pQyR1);
            addf(tr,-ays,i,j-1,4,0,kk,dQyL,dQyR,pQyL0,pQyR0,pQyL1,pQyR1);
            }
    };

    // mass row: eta + d - WL^n + dt sum_k dsig_k div(theta Q_k)
    at(0,0,0) += nPw[IJ];

    // A 505 1: the damping of the water level in the relaxation zones
    if(rzimp)
    at(0,0,0) += rzSL[IJ];

    if(vr)
    at(0,0,0) += ((*psi->stor)(i,j) - 1.0)*nPw[IJ];    // VRANS: the storage n_s (d->PORS)

    const double cb = cutb(i,j);
    if(dfcut)
    at(0,0,0) += (cb - 1.0)*nPw[IJ];

    for(int kk=0;kk<K;++kk)
    adddiv(0,dt*theta*p->DZN[kk+marge],kk);

        if(!nAct[IJ])
        {
        for(int kk=0;kk<K;++kk)
        at(0,1+kk,1+kk) = 1.0;
        }

        else
        {
        const double H1 = nh_wl1(p,i,j);
        std::fill(wl.begin(),wl.end(),0.0);

        // w-coefficients of the Keller box: w_k = WH*/H - dt (phi_{k+1} - phi_k)/h_k, D_k += 2 w_k - 2 w_lo,
        // w_lo' = 2 w_k - w_lo
            for(int kk=0;kk<K;++kk)
            {
            const double ds = p->DZN[kk+marge];
            const double h = H1*ds;
            const double sc = 2.0*h/dt;

            adddiv(1+kk,sc*ds,kk);

                // -[u . grad z]_k: the change of eta of the cells of the interface slopes (implicit geometry of t^{n+1})
                {
                const double *UU = (tl2 || nhcv) ? nUZx.data() : UHD, *VV = (tl2 || nhcv) ? nUZy.data() : VHD;
                const double iH = 1.0/H1;
                const size_t qc = (size_t)((i-p->imin)*p->jmax + (j-p->jmin));
                k=kk;
                const double uk = UU[PIJK]*iH, vk = yd ? VV[PIJK]*iH : 0.0;
                const double um = kk>0 ? UU[PIJKm1]*iH : uk, vm = kk>0 ? (yd ? VV[PIJKm1]*iH : 0.0) : vk;
                const double su = p->ZN[kk+1+marge], sl = p->ZN[kk+marge];
                auto blk = [&](int dir, int off) { return off==0 ? 0 : (dir==1 ? (off>0 ? 1 : 2) : (off>0 ? 3 : 4)); };

                    if(nSdx[qc]>0.0)
                    {
                    k=kk+1; const double fu = NSFx[PIJK];
                    k=kk;   const double fl = NSFx[PIJK];
                    const double cx = cb*(uk*su*fu - um*sl*fl)/nSdx[qc];
                    if(nSx[2*qc]>-9)   at(blk(1,nSx[2*qc]),1+kk,0)   -= sc*cx;
                    if(nSx[2*qc+1]>-9) at(blk(1,nSx[2*qc+1]),1+kk,0) += sc*cx;
                    }

                    if(yd && nSdy[qc]>0.0)
                    {
                    k=kk+1; const double fu = NSFy[PIJK];
                    k=kk;   const double fl = NSFy[PIJK];
                    const double cy = cb*(vk*su*fu - vm*sl*fl)/nSdy[qc];
                    if(nSy[2*qc]>-9)   at(blk(2,nSy[2*qc]),1+kk,0)   -= sc*cy;
                    if(nSy[2*qc+1]>-9) at(blk(2,nSy[2*qc+1]),1+kk,0) += sc*cy;
                    }
                k=kk;
                }

            // 6DOF: w of a cell of a body is the body velocity, independent of phi (fb_wcell)
            k=kk;
            const int fbc = fbon ? fb_wcell(p) : 0;

            std::fill(wc.begin(),wc.end(),0.0);

            // water on top of a body: w of its lower interface is that of the hull (fb_wtop)
            if(fbon && fb_wtop(p))
            std::fill(wl.begin(),wl.end(),0.0);

            if(fbc==0)
            {
            // A 505 1: the phi term of w damped in a relaxation zone (nh_residual, nh_cell); VRANS (k = kk)
            const double fw = (rzimp ? 1.0/(1.0 + rzSW[PIJK]) : 1.0)*nhvw(IJ);
            const double dtw = vr ? dt*vr_sw(p) : dt;
            wc[kk] += fw*dtw/h;
            if(kk<K-1)
            wc[kk+1] -= fw*dtw/h;
            }

                for(int m=0;m<K;++m)
                {
                at(0,1+kk,1+m) += sc*cb*(2.0*wc[m] - 2.0*wl[m]);
                wl[m] = 2.0*wc[m] - wl[m];
                }

                // a cell of a body above another one: phi_k - phi_{k-1}
                if(fbc==2)
                {
                for(int dd=0;dd<5;++dd)
                for(int t=0;t<B;++t)
                at(dd,1+kk,t) = 0.0;

                at(0,1+kk,1+kk) = 1.0;
                at(0,1+kk,kk) = -1.0;
                }
            }
        }

    sink(i,j,A.data());
    }
}

void nhflow_momentum_SI::nh_assemble_arrow(lexer *p, nhflow_si_nhmg &M, double rs)
{
    // nh_assemble_col on a Cartesian grid without a 6DOF body, written into the arrow layout of the multigrid
    // (nhflow_si_nhmg::arrow_column), the constraint rows of an active column times rs
    const double dt = p->dt;
    const int K = p->knoz, B = K+1;
    const bool yd = (p->j_dir==1);
    const double *ZN = p->ZN+marge, *DZN = p->DZN+marge;
    const double *UU = tl2 ? nUZx.data() : UHD, *VV = tl2 ? nUZy.data() : VHD;
    std::vector<double> buf((size_t)4*K+4);
    double *__restrict sc = buf.data(), *__restrict wr = sc+K, *__restrict wa = wr+K, *__restrict cs = wa+K;

    // the discharges of one side of a face into the block b (the mass row mr, the eta column ec, the diagonal dg, phi_k+1 up;
    // dg and up with the stride st): weights wm of the mass row, wr of the constraint rows
    auto side = [&](double *__restrict mr, double *__restrict ec, double *__restrict dg, double *__restrict up, int st, double sg,
                    const double *__restrict dQ, const double *__restrict p0, const double *__restrict p1, double ma, double ax, bool ac)
    {
        double e = 0.0;
        for(int c=0;c<K;++c)
        e += DZN[c]*dQ[c];
        mr[0] += sg*ma*e;

        for(int c=0;c<K;++c)
        mr[1+c] += sg*ma*DZN[c]*p0[c];

        for(int c=0;c<K-1;++c)
        mr[2+c] += sg*ma*DZN[c]*p1[c];

        if(!ac)
        return;

        for(int c=0;c<K;++c)
        ec[1+c] += sg*ax*wr[c]*dQ[c];

        for(int c=0;c<K;++c)
        dg[(1+c)*st] += sg*ax*wr[c]*p0[c];

        for(int c=0;c<K-1;++c)
        up[(1+c)*st] += sg*ax*wr[c]*p1[c];
    };

    SLICELOOP4
    {
    double *A = M.arrow_column(i,j);
    std::fill(A,A+M.CS,0.0);

    const bool ac = nAct[IJ]!=0;
    const double cb = cutb(i,j);
    const double H1 = ac ? nh_wl1(p,i,j) : 0.0;

        if(ac)
        for(int c=0;c<K;++c)
        {
        sc[c] = 2.0*(H1*DZN[c])/dt*rs;
        wr[c] = sc[c]*DZN[c];
        }

    // the blocks: the cell (by columns: the mass row with the stride B, gathered in cs), east, west, north, south
    auto faces = [&](int fi, int fj, int bL, int bR, double sg, double dx, const std::vector<double> &dL, const std::vector<double> &dR,
                     const std::vector<double> &pL0, const std::vector<double> &pR0, const std::vector<double> &pL1, const std::vector<double> &pR1)
    {
        const size_t q = dqi(p,fi,fj,0);
        const double ma = dt*theta/dx, ax = 1.0/dx;

        for(int s=0; s<2; ++s)
        {
        const int b = s==0 ? bL : bR;
        double *a = A + M.offs[b];
        const double *dQ = (s==0 ? dL : dR).data()+q, *p0 = (s==0 ? pL0 : pR0).data()+q, *p1 = (s==0 ? pL1 : pR1).data()+q;

            if(b>0)
            side(a,a+B,a+2*B,a+3*B,1,sg,dQ,p0,p1,ma,ax,ac);

            else
            side(cs,a,a,a+B,B+1,sg,dQ,p0,p1,ma,ax,ac);
        }
    };

    for(int c=0;c<B;++c)
    cs[c] = 0.0;

    faces(i,j,0,1,1.0,p->DXN[IP],dQxL,dQxR,pQxL0,pQxR0,pQxL1,pQxR1);
    faces(i-1,j,2,0,-1.0,p->DXN[IP],dQxL,dQxR,pQxL0,pQxR0,pQxL1,pQxR1);

        if(yd)
        {
        faces(i,j,0,3,1.0,p->DYN[JP],dQyL,dQyR,pQyL0,pQyR0,pQyL1,pQyR1);
        faces(i,j-1,4,0,-1.0,p->DYN[JP],dQyL,dQyR,pQyL0,pQyR0,pQyL1,pQyR1);
        }

    // mass row: the wet area (with the damping of A 505 1, the storage of VRANS, the open share of a cut cell)
    cs[0] += nPw[IJ] + (rzimp ? rzSL[IJ] : 0.0) + (vr ? ((*psi->stor)(i,j) - 1.0)*nPw[IJ] : 0.0) + (dfcut ? (cb - 1.0)*nPw[IJ] : 0.0);

    for(int c=0;c<B;++c)
    A[c*B] = cs[c];

        if(!ac)
        {
        for(int c=1;c<B;++c)
        A[c*B+c] = 1.0;
        continue;
        }

    k=0;
    const int q = PIJK;
    const size_t qc = (size_t)((i-p->imin)*p->jmax + (j-p->jmin));
    const double iH = 1.0/H1;

    // -[u . grad z]_k: the change of eta of the cells of the interface slopes
    auto slope = [&](int dir, double ds, const auto *nS, const double *U, const double *F)
    {
        for(int c=0;c<K;++c)
        cs[c] = sc[c]*cb*(U[q+c]*iH*ZN[c+1]*F[q+c+1] - U[q+c-(c>0 ? 1 : 0)]*iH*ZN[c]*F[q+c])/ds;

        for(int s=0; s<2; ++s)
        if(nS[s]>-9)
        {
        const int b = nS[s]==0 ? 0 : (dir==1 ? (nS[s]>0 ? 1 : 2) : (nS[s]>0 ? 3 : 4));
        double *__restrict e = A + M.offs[b] + (b>0 ? B : 0) + 1;
        const double sg = s==0 ? -1.0 : 1.0;

            for(int c=0;c<K;++c)
            e[c] += sg*cs[c];
        }
    };

        if(nSdx[qc]>0.0)
        slope(1,nSdx[qc],&nSx[2*qc],UU,NSFx);

        if(yd && nSdy[qc]>0.0)
        slope(2,nSdy[qc],&nSy[2*qc],VV,NSFy);

    // w-coefficients of the Keller box: w_k = WH*/H - a_k (phi_{k+1} - phi_k), D_k += 2 w_k - 2 w_lo, w_lo' = 2 w_k - w_lo:
    // phi_m enters w_m-1 (-a_m-1) and w_m (a_m), and from there the layers above with alternating sign
    for(int c=0;c<K;++c)
    {
    k=c;
    wa[c] = (rzimp ? 1.0/(1.0 + rzSW[PIJK]) : 1.0)*nhvw(IJ)*(vr ? dt*vr_sw(p) : dt)/(H1*DZN[c]);
    }

        for(int m=0;m<K;++m)
        {
        double *__restrict a = A + (1+m)*B + 1;
        const double a0 = m>0 ? wa[m-1] : 0.0;

        if(m>0)
        a[m-1] -= 2.0*sc[m-1]*cb*a0;

        a[m] += sc[m]*cb*(2.0*wa[m] + 4.0*a0);

        double s = -4.0*cb*(wa[m] + a0);
            for(int c=m+1;c<K;++c)
            {
            a[c] += sc[c]*s;
            s = -s;
            }
        }
    }
}

// A dry column has no wet area in its mass row (nPw 0, A 537 1), the row holds only its open faces. A group of dry columns
// whose open faces lead only to each other is then a pure Neumann block (any constant level solves it): the coupled
// system is singular, the band LU found no pivot and the run stopped (swash of irregular waves, Roelvink & Stive 1989 with
// B 92 32, dt 0.04 s; the pattern came from si_eta2D::solve_wetdry, which leaves an empty group dry). The rows of such a
// group get the wet area 1e-6 of si_eta2D::solve_wetdry (pdry): the block is regular, an empty group keeps its level at
// the bed (eta + d -> 0), one that holds water comes out wet and the next pass finds its level. All other rows, and with
// that every step without such a group, are as before. The search is local to the rank, a face towards a cell outside
// counts as an exit (as si_eta2D::wd_islands). Returns the number of groups
int nhflow_momentum_SI::nh_islands(lexer *p)
{
    const int nx = p->knox, ny = p->knoy;
    auto id = [&](int a, int b) { return (size_t)(a-p->imin)*p->jmax + (size_t)(b-p->jmin); };

    int ndry=0;
    SLICELOOP4
    {
        // a group of the pass before
        if(nPw[IJ]<0.5)
        {
        nPw[IJ] = 0.0;
        ++ndry;
        }
    }

    if(ndry==0)
    return 0;

    std::vector<char> mark((size_t)nx*ny,0);
    std::vector<int> comp;
    int nisl=0;

    SLICELOOP4
    {
        if(nPw[IJ]>0.5 || mark[(size_t)i*ny+j]!=0)
        continue;

        comp.clear();
        comp.push_back(i*ny+j);
        mark[(size_t)i*ny+j] = 1;
        bool out = false;

        for(size_t q=0; q<comp.size(); ++q)
        {
            const int a = comp[q]/ny, b = comp[q]%ny;
            const bool open[4] = {Hx(a,b)>0.0, Hx(a-1,b)>0.0, p->j_dir==1 && Hy(a,b)>0.0, p->j_dir==1 && Hy(a,b-1)>0.0};
            const int na[4] = {a+1,a-1,a,a}, nb[4] = {b,b,b+1,b-1};

            for(int f=0; f<4; ++f)
            {
                if(!open[f])
                continue;

                if(na[f]<0 || nb[f]<0 || na[f]>=nx || nb[f]>=ny || p->flagslice4[id(na[f],nb[f])]<0 || nPw[id(na[f],nb[f])]>0.5)
                {
                out = true;
                continue;
                }

                const size_t m = (size_t)na[f]*ny + nb[f];

                if(mark[m]==0)
                {
                mark[m] = 1;
                comp.push_back((int)m);
                }
            }
        }

        if(!out)
        {
        for(int q : comp)
        nPw[id(q/ny,q%ny)] = 1.0e-6;

        ++nisl;
        }
    }

    return nisl;
}

// A column that falls dry in the step (nPw 0 in the pattern of the pass) is hydrostatic for the rest of the step, and so are
// its neighbours, as nh_prepare has the columns next to land dry at t^n. The eta of a dry column only balances its faces
// (Casulli 2009), up to many metres below the bed. The hydrostatic faces take from it no more than the water of the column, but
// the constraint rows of a non-hydrostatic column next to it took it into their interface slopes ([u . grad z], implicit in
// eta), and a dry column with its own constraint rows is no longer a row of a monotone system: phi and the levels around it
// came out by orders wrong, the pattern switched from pass to pass, and after 20 passes the step went on with the last,
// inconsistent solution (dam model with a 3 cm sheet between piers and banks, dx 5 cm: a column of 2.8 cm fell dry, eta of
// its neighbour + 15 m in the second pass, 3900 m after 20 passes, the run lost five steps later). sw: columns that still switch
// after three passes, the same. The non-hydrostatic columns only become fewer from pass to pass. Returns the number of
// columns that changed on this rank
int nhflow_momentum_SI::nh_wdhyd(lexer *p, ghostcell *pgc, const std::vector<char> &sw)
{
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    tS(ii,jj) = 0.0;

    SLICELOOP4
    tS(i,j) = ((p->wet[IJ]==1 && nPw[IJ]<0.5) || (!sw.empty() && sw[IJ])) ? 1.0 : 0.0;

    exchange4(p,pgc,tS);

    int n=0;
    SLICELOOP4
    if(nAct[IJ] && (tS(i,j)>0.5 || tS(i-1,j)>0.5 || tS(i+1,j)>0.5 || (p->j_dir==1 && (tS(i,j-1)>0.5 || tS(i,j+1)>0.5))))
    {
    nAct[IJ] = 0;
    ++n;
    }

    return n;
}

void nhflow_momentum_SI::nh_solve(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double starttime_nh = pgc->timer();
    const int K = p->knoz, B = K+1;

    nh_prepare(p,d,pgc);
    nh_fixed = true;

    // fourth order: the explicit part of the phi face terms of this step
    if(ho)
    {
    ho_phi_ext(p);
    ho_phi_corr(p,d,pgc);
    }

    // curvilinear grid with A 539 1: the non-orthogonal part of the phi face terms
    if(nhco && hoT!=1)
    nh_curv_phi_corr(p,d,pgc);

    int N=0;
    SLICELOOP4
    ++N;

    const int n2 = B*N;
    std::vector<double> &x = nsx, &F0 = nsF0, &y = nsy;
    x.assign(n2,0.0);
    F0.resize(n2);
    y.resize(n2);

    if(!nhlu)
    nhlu = std::make_shared<sflow_si_nh_lu>();

    auto &S = *nhlu;

    // wetting and drying (A 537 1): the mass row of a column is pw (eta + d) - WL^{n+1}(fluxes), pw = 1 where the column
    // is wet at the iterate (eta + d > 0) or has no open face, 0 otherwise (a dry column: its eta from the balance of
    // its faces, its water level 0), as the hydrostatic eta solve (si_eta2D::solve_wetdry, Casulli 2009); the coupled
    // system solved again with the new pattern until it no longer changes (at most 20 times). A 537 0: pw = 1, once.
    // With the second-order time levels (tl2) the first pass starts from the wet pattern of the hydrostatic estimate of
    // this step (its eta solve iterates the pattern as well, si_eta2D::solve_wetdry): from all wet, a step with a dry
    // column next to a wet one took a second pass (conical island: 1.6 passes per step, 0.04 from the estimate; 4 layers
    // 531 s -> 406 s, A 537 0: 419 s, the same solution). A further pass then starts FGMRES from the solution of the pass
    // before (the preconditioner rebuilt for the changed mass rows, nh_solve_mg); where the pattern still changes after
    // 4 passes, the passes start again from all wet, the start of Casulli's iteration. Without tl2: from all wet, every pass from the
    // guess of the step, the preconditioner rebuilt for a new pattern
    const int itwd = p->A537==1 ? 20 : 1;
    const bool est = itwd>1 && tl2;
    nPw.assign((size_t)p->imax*p->jmax,1.0);

    if(est)
    SLICELOOP4
    nPw[IJ] = psi->wd_pattern(i,j)>0.5 ? 1.0 : 0.0;

    // phi of the step before for the initial guess (nh_solve_mg): the residuals below load their own state into PHI
    if(p->j_dir==1 || p->mpi_size>1)
    nPhiG.assign(PHI,PHI+lN);

    nh_wdpass = false;
    nh_warm = false;
    bool restarted = !est;
    bool dryreg = false;
    int wdit = 0;
    std::vector<char> sw;       // the columns that still switch after three passes (nh_wdhyd)

    // the last resort of the pattern: the step hydrostatic, from all wet (its iteration settles, si_eta2D::solve_wetdry)
    bool allhyd = false;
    auto allhydro = [&]()
    {
        allhyd = restarted = true;
        dryreg = false;
        std::fill(nAct.begin(),nAct.end(),0);
        std::fill(nPw.begin(),nPw.end(),1.0);

        if(p->mpirank==0)
        cout<<"NHFLOW semi-implicit non-hydrostatic: wetting and drying not settled in "<<wdit<<" passes, hydrostatic step"<<endl;
    };

    for(int itw=0; itw<itwd; ++itw)
    {
    ++wdit;

    // groups of dry columns without an exit; dryreg: all dry columns after a singular solve (below)
    if(itwd>1 && !dryreg)
    nh_islands(p);

    if(dryreg)
    SLICELOOP4
    if(nPw[IJ]<0.5)
    nPw[IJ] = 1.0e-6;

    // hydrostatic next to the columns that are dry in the pattern of this pass
    if(itwd>1)
    nh_wdhyd(p,pgc,sw);

    bool ok = true;

    // F(0): the affine part; b = -F(0)
    std::fill(x.begin(),x.end(),0.0);
    nh_residual(p,d,pgc,x,F0,true);

    // ---- multigrid with the column relaxation (nhflow_si_nhmg) inside FGMRES; one row of columns
    // on one rank: the band LU (direct, the cheapest there)
    if(p->j_dir==1 || p->mpi_size>1)
    {
    nh_solve_mg(p,d,pgc,F0,x);

    for(int q=0; q<n2; ++q)
    if(!std::isfinite(x[q]))
    ok = false;
    }

    else
    {
    std::vector<int> ci(N);
    {
    int n=0;
    SLICELOOP4
    ci[n++] = i;
    }

    std::vector<int> cell(p->imax,-1);
    for(int n=0; n<N; ++n)
    cell[ci[n]-p->imin] = n;

    S.kl = S.ku = 2*B-1;
    S.resize(n2);
    const bool probe = getenv("NHCHECK")!=nullptr;

    // direct assembly (nh_dfaces, nh_assemble); environment NHCHECK: also by probing nh_residual (3 B evaluations)
    // and the largest difference
    auto direct = [&](const std::function<void(int,int,double)> &put)
    {
        nh_dfaces(p,d,pgc);
        nh_assemble(p,[&](int ii, int jj, int dd, int tr, int t, double v)
        {
            const int n = cell[ii-p->imin];
            const int ij = ii + (dd==1 ? 1 : (dd==2 ? -1 : 0));
            if(n<0 || ij<p->imin || ij>=p->imin+p->imax)
            return;
            const int m = cell[ij-p->imin];
            if(m<0)
            return;
            const int rr = B*n+tr, cc = B*m+t;
            if(cc-rr>=-S.kl && cc-rr<=S.ku)
            put(rr,cc,v);
        });
    };

    // the band from the column blocks (nhflow_momentum_SI_nhband.cpp: the entries of direct, without its two
    // std::function calls per entry)
    if(!probe)
    {
    nh_dfaces(p,d,pgc);
    nh_band_assemble(p,S,cell,B);
    }

    std::vector<double> e(probe ? n2 : 0);

    if(probe)
    for(int col=0; col<3; ++col)
    for(int t=0; t<B; ++t)
    {
        std::fill(e.begin(),e.end(),0.0);

        for(int n=0; n<N; ++n)
        if(((ci[n]%3)+3)%3==col)
        e[(size_t)B*n+t] = 1.0;

        nh_residual(p,d,pgc,e,y);

        for(int n=0; n<N; ++n)
        for(int tr=0; tr<B; ++tr)
        {
            const double v = y[(size_t)B*n+tr] - F0[(size_t)B*n+tr];

            if(v==0.0)
            continue;

            // the column of this colour within one cell
            for(int dd=-1; dd<=1; ++dd)
            {
            const int ii = ci[n]+dd;

            if(((ii%3)+3)%3!=col || ii<p->imin || ii>=p->imin+p->imax)
            continue;

            const int m = cell[ii-p->imin];

            if(m<0)
            continue;

            const int rr = B*n+tr, cc = B*m+t;

            if(cc-rr>=-S.kl && cc-rr<=S.ku)
            S.at(rr,cc) = v;
            }
        }
    }

    if(getenv("NHCHECK"))
    {
    double mx=0.0, dm=0.0;
    sflow_si_nh_lu D;
    D.kl = D.ku = S.kl;
    D.resize(n2);
    direct([&](int rr, int cc, double v){ D.at(rr,cc) = v; });
        for(int rr=0; rr<n2; ++rr)
        for(int cc=MAX(0,rr-S.kl); cc<=MIN(n2-1,rr+S.ku); ++cc)
        {
        mx = MAX(mx,fabs(S.at(rr,cc)));
        dm = MAX(dm,fabs(S.at(rr,cc) - D.at(rr,cc)));
        }
        if(p->mpirank==0)
        cout<<"NHCHECK band LU: max |probe - direct| "<<dm<<" of max |entry| "<<mx<<endl;
    }

    ok = S.factor();

        if(ok)
        {
        for(int q=0; q<n2; ++q)
        x[q] = -F0[q];

        S.solve(x);
        nh_iter = 1;
        }
    }

    // singular all the same (a group of dry columns over several ranks): once more with the wet area in all dry rows
    if(pgc->globalimin(ok ? 1 : 0)==0)
    {
        if(itwd==1 || allhyd)
        {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW A 510 11/12/13 with A 520 "<<p->A520<<": the coupled eta-phi system is singular !!!"<<endl;
        exit(1);
        }

    // the same pass again; singular with the wet area as well: the step hydrostatic (below)
    nh_wdpass = true;
    nh_warm = false;

        if(dryreg)
        {
        allhydro();
        itw = -1;
        }

        else
        {
        dryreg = true;
        --itw;
        }

    continue;
    }

        if(itwd==1)
        break;

    // the new wet pattern from eta of x
    int change = 0;
    sw.assign(itw>=3 ? (size_t)p->imax*p->jmax : 0,0);
    {
    int n=0;
    SLICELOOP4
    {
    const bool coupled = Hx(i,j)>0.0 || Hx(i-1,j)>0.0 || (p->j_dir==1 && (Hy(i,j)>0.0 || Hy(i,j-1)>0.0));
    const double pn = (x[(size_t)B*n] + d->depth(i,j)>0.0 || !coupled) ? 1.0 : 0.0;

        if((pn>0.5)!=(nPw[IJ]>0.5))
        {
        nPw[IJ] = pn;
        ++change;
            if(itw>=3)
            sw[IJ] = 1;
        }
    ++n;
    }
    }

    change = pgc->globalisum(change);

        if(change==0)
        break;

        // the pattern of the step before did not settle: from all wet
        const bool again = itw==3 && !restarted;

        if(again)
        {
        std::fill(nPw.begin(),nPw.end(),1.0);
        restarted = true;
        }

    nh_wdpass = true;

    // the restart from the guess of the step, not from the pass before: its levels can be off by many orders (1e12 m), and
    // the round-off of their residual was then metres, the pattern from it arbitrary
    nh_warm = est && !again;

        // not settled after all passes
        if(itw==itwd-1 && !allhyd)
        {
        allhydro();
        nh_warm = false;
        itw = -1;
        }
    }

    nh_wdpass = false;
    nh_warm = false;

    // the iterations of the wet pattern and the dry columns for the log (as the hydrostatic solve)
    nh_wdit = wdit;
    nh_dry = 0;
    SLICELOOP4
    if(nPw[IJ]<0.5)
    ++nh_dry;
    nh_dry = pgc->globalisum(nh_dry);

    // the solution: etaI, PHI, the face terms and discharges (face_update: si_end_faces skips its own call where the
    // open boundaries do not depend on nh_fixed, no riemann/flather faces); the pressure for the output
    nh_residual(p,d,pgc,x,y,false,false);

    faces_set = true;
    for(const bc_face &f : bcf)
    if(f.type==bc_riemann || f.type==bc_flather)
    faces_set = false;

    // the same on all ranks: face_update exchanges the face discharges (with an absorbing edge B 99 3-5 on one rank
    // only, the ranks went different ways and waited for each other)
    faces_set = pgc->globalimin(faces_set ? 1 : 0)==1;

    FLOOP
    d->P[FIJK] = 0.0;

    SLICELOOP4
    for(k=0;k<K;++k)
    d->P[FIJK] = p->W1*PHI[PIJK];

    // the ghost cells of the pressure for the output and the forces (as the explicit step, nhflow_pjm): those of the
    // neighbouring rank and of the walls. Without them a pressure probe (P 64) next to a rank boundary read the zero
    // of the ghost column (2 ranks: 2005.7 Pa instead of the 1989.0 Pa of 1 rank)
    pgc->start7P(p,d->P,540);

    nh_fixed = false;
    nh_time = pgc->timer() - starttime_nh;
}

void nhflow_momentum_SI::nh_cell_faces(lexer *p, fdm_nhf *d, double *cx, double *cy)
{
    // the phi face terms of the cell (i,j), for UH and VH: the mean of those of its open faces, as the gravity term of
    // cell_update; fourth order: (-1, 9, 9, -1)/16 of four faces
    const int K = p->knoz;
    auto wn = [&](int a, int b) { return etaI(a,b) + d->depth(a,b) > p->A544; };

    // curvilinear grid: the Cartesian vector from the face terms along the normals
    if(nhcv)
    {
    nh_cell_faces_curv(p,d,cx,cy);
    return;
    }

    const bool h4x = ho && ho_cell(p,d,1,i,j);
    const bool h4y = ho && ho_cell(p,d,2,i,j);
    const double we = (Hx(i,j)>0.0 && wn(i+1,j)) ? 1.0 : 0.0;
    const double ww = (Hx(i-1,j)>0.0 && wn(i-1,j)) ? 1.0 : 0.0;
    const bool wz = tl2;
    const double wsx = MAX(we + ww + (wz ? wall(p,i,j,1) + wall(p,i,j,2) : 0.0),1.0);

    double ve=0.0, vw=0.0, wsy=1.0;

    if(p->j_dir==1)
    {
    ve = (Hy(i,j)>0.0 && wn(i,j+1)) ? 1.0 : 0.0;
    vw = (Hy(i,j-1)>0.0 && wn(i,j-1)) ? 1.0 : 0.0;
    wsy = MAX(ve + vw + (wz ? wall(p,i,j,3) + wall(p,i,j,4) : 0.0),1.0);
    }

    for(k=0;k<K;++k)
    {
    cx[k] = h4x ? (9.0*(NQx[PIm1JK] + NQx[PIJK]) - NQx[PIm2JK] - NQx[PIp1JK])/16.0 : (ww*NQx[PIm1JK]/cutx(i-1,j) + we*NQx[PIJK]/cutx(i,j))/wsx;

    cy[k] = 0.0;

    if(h4y)
    cy[k] = (9.0*(NQy[PIJm1K] + NQy[PIJK]) - NQy[PIJm2K] - NQy[PIJp1K])/16.0;

    else
    if(p->j_dir==1)
    cy[k] = (vw*NQy[PIJm1K]/cuty(i,j-1) + ve*NQy[PIJK]/cuty(i,j))/wsy;
    }
}

void nhflow_momentum_SI::nh_cell(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // WH: -dt [phi]_k/dsig_k (UH, VH: the face terms of phi are in the column solve of cell_update, nh_cell_faces)
    const double dt = p->dt;
    const int K = p->knoz;
    auto wn = [&](int a, int b) { return etaI(a,b) + d->depth(a,b) > p->A544; };

    SLICELOOP4
    if(p->wet[IJ]==1 && wn(i,j))
    {
        for(k=0;k<K;++k)
        {
            if(nAct[IJ])
            {
            const double ph_up = (k<K-1) ? PHI[PIJKp1] : 0.0;
            const double fw = (rzimp ? 1.0/(1.0 + rzSW[PIJK]) : 1.0)*nhvw(IJ);
            d->WH[IJK] -= fw*(vr ? dt*vr_sw(p) : dt)*(ph_up - PHI[PIJK])/p->DZN[KP];
            }

            // the breaking parameter of Popinet 2020: |w| <= b sqrt(g H)
            if(nh_brk>0.0)
            {
            const double H = MAX(etaI(i,j) + d->depth(i,j),0.0);
            const double wm = nh_brk*sqrt(g*H)*H;
            d->WH[IJK] = MAX(MIN(d->WH[IJK],wm),-wm);
            }
        }
    }
}

void nhflow_momentum_SI::nh_spacing(lexer *p, MPI_Comm comm, double &hx, double &hy)
{
    // the mean distances of the columns in x and y, for the direction of the coarsening (nhflow_si_nhmg::setup)
    double s[3] = {0.0, 0.0, 0.0};

    SLICELOOP4
    {
    s[0] += p->geo_curv==1 ? sflow_curv::dnorm(p,1,i,j) : p->DXN[IP];
    s[1] += p->j_dir==0 ? 1.0 : (p->geo_curv==1 ? sflow_curv::dnorm(p,2,i,j) : p->DYN[JP]);
    s[2] += 1.0;
    }

    MPI_Allreduce(MPI_IN_PLACE,s,3,MPI_DOUBLE,MPI_SUM,comm);
    const bool ok = std::isfinite(s[0]) && std::isfinite(s[1]) && s[0]>0.0 && s[1]>0.0;
    hx = ok ? s[0]/s[2] : 1.0;
    hy = ok ? s[1]/s[2] : 1.0;
}

std::vector<char> nhflow_momentum_SI::nh_mask(int B, bool yd)
{
    // the entries of the blocks of the coupled system that nh_assemble can set (the multigrid stores only these): the
    // column in full; a neighbour: the mass row every unknown (the discharges of all layers of the face), the constraint
    // row of layer k eta, phi_k and phi_k+1 (addf); no y neighbours with one cell in y
    std::vector<char> mk((size_t)5*B*B,0);

    for(int dd=0; dd<5; ++dd)
    {
        if(!yd && dd>2)
        continue;

        for(int r=0; r<B; ++r)
        for(int c=0; c<B; ++c)
        if(dd==0 || r==0 || c==0 || c==r || c==r+1)
        mk[(size_t)dd*B*B + r*B + c] = 1;
    }

    return mk;
}

void nhflow_momentum_SI::nh_solve_mg(lexer *p, fdm_nhf *d, ghostcell *pgc, const std::vector<double> &F0, std::vector<double> &xr)
{
    // the coupled system A x = -F(0): A assembled from the face derivatives (block 5-point over the columns),
    // FGMRES(30) right-preconditioned with one V-cycle of nhflow_si_nhmg (single precision), stopping test below (A 506);
    // A 507 1: eta, then phi (two smaller systems, the same solver)
    const int K = p->knoz, B = K+1;
    const int nx = p->knox, ny = p->knoy;
    const bool yd = (p->j_dir==1);
    const int nc = yd ? 5 : 3;
    const size_t nm = (size_t)nx*ny*B;
    const int nbr[4] = {p->nb1, p->nb4, yd ? p->nb3 : -2, yd ? p->nb2 : -2};

    // the preconditioner is rebuilt at most every lagmax steps (below); 256^2 x 4: rebuilt every step 51.8 s, every 4th
    // 49.6 s, the iterations the same (5.1)
    const int lagmax = 4;

    if(!nhmg)
    {
    nhmg = std::make_shared<nhflow_si_nhmg>();
    const std::vector<char> mk = nh_mask(B,yd);
    double hx, hy;
    nh_spacing(p,pgc->mpi_comm,hx,hy);
    nhmg->setup(pgc->mpi_comm,B,nx,ny,nbr,&mk,hx,hy);

        if(p->mpirank==0)
        cout<<"NHFLOW semi-implicit non-hydrostatic: multigrid of the coupled system with "<<nhmg->levels()<<" levels, "<<B<<" unknowns per column"<<endl;
    }

    nhflow_si_nhmg &M = *nhmg;

    // the cells of the residual (SLICELOOP4 order) in the box of the multigrid
    std::vector<int> cix, ciy;
    std::vector<int> cell((size_t)nx*ny,-1);
    int nact = 0;
    {
    int n=0;
    SLICELOOP4
    {
    cix.push_back(i);
    ciy.push_back(j);
    cell[(size_t)i*ny + j] = n;
    nact += nAct[IJ] ? 1 : 0;
    ++n;
    }
    }

    const int N = (int)cix.size();
    auto colour = [&](int ii, int jj) { const int I = ii + p->origin_i, J = yd ? jj + p->origin_j : 0; return (((I + 2*J)%nc) + nc)%nc; };
    const int dix[5] = {0, 1,-1, 0, 0};
    const int diy[5] = {0, 0, 0, 1,-1};

    // ---- assembly: directly from the face derivatives (nh_dfaces, nh_assemble); before: by probing nh_residual (B nc
    // evaluations of the full residual per step). Environment NHCHECK: both, and the largest difference of the entries
    // (round-off: 1e-13 of the largest entry)
    M.zero();
    const bool probe = getenv("NHCHECK")!=nullptr;
    std::vector<double> e(probe ? (size_t)N*B : 0), y(probe ? (size_t)N*B : 0);

    // rows in metres (below): the constraint rows of an active column times rs, here with the assembly of the column
    const double rs = 0.5*p->dt*p->dt;

    if(!probe)
    {
    nh_dfaces(p,d,pgc);

    // (no 6DOF body, no curvilinear grid: straight into the storage of the multigrid)
    if(M.arrow && !nhcv && !fbon)
    nh_assemble_arrow(p,M,rs);

    else
    nh_assemble_col(p,[&](int ii, int jj, const double *A)
    {
        const int qq = (ii-p->imin)*p->jmax + (jj-p->jmin);
        M.set_column(ii,jj,nc==5 ? 5 : 3,A,1,nAct[qq] ? rs : 1.0);
    });
    }

    if(probe)
    {
    M.mark_all();

    for(int col=0; col<nc; ++col)
    for(int t=0; t<B; ++t)
    {
        std::fill(e.begin(),e.end(),0.0);

        for(int n=0; n<N; ++n)
        if(colour(cix[n],ciy[n])==col)
        e[(size_t)B*n+t] = 1.0;

        nh_residual(p,d,pgc,e,y);

        for(int n=0; n<N; ++n)
        for(int dd=0; dd<5; ++dd)
        {
            if(!yd && dd>2)
            continue;

            if(colour(cix[n]+dix[dd],ciy[n]+diy[dd])!=col)
            continue;

            double *a = M.block(cix[n],ciy[n],dd);
            for(int tr=0; tr<B; ++tr)
            a[tr*B+t] = y[(size_t)B*n+tr] - F0[(size_t)B*n+tr];
        }
    }
    }

    if(getenv("NHCHECK"))
    {
    nh_dfaces(p,d,pgc);
    double mx=0.0, dm=0.0;
    std::vector<double> Dg((size_t)nx*ny*5*B*B,0.0);
    nh_assemble(p,[&](int ii, int jj, int dd, int tr, int t, double v){ Dg[(((size_t)ii*ny + jj)*5 + dd)*B*B + tr*B + t] = v; });
        for(int ii=0; ii<nx; ++ii)
        for(int jj=0; jj<ny; ++jj)
        if(cell[(size_t)ii*ny+jj]>=0)
        for(int dd=0; dd<5; ++dd)
        for(int q=0; q<B*B; ++q)
        {
        const double a = M.get(ii,jj,dd,q), b = Dg[(((size_t)ii*ny + jj)*5 + dd)*B*B + q];
        mx = MAX(mx,fabs(a));
        dm = MAX(dm,fabs(a-b));
        }
    mx = pgc->globalmax(mx);
    dm = pgc->globalmax(dm);
        if(p->mpirank==0)
        cout<<"NHCHECK multigrid blocks: max |probe - direct| "<<dm<<" of max |entry| "<<mx<<endl;
    }

    // solid columns of the box: identity
    for(int ii=0; ii<nx; ++ii)
    for(int jj=0; jj<ny; ++jj)
    if(cell[(size_t)ii*ny+jj]<0)
    for(int r=0; r<B; ++r)
    M.set(ii,jj,0,r,r,1.0);

    // rows in metres: the mass row is the error of eta; a constraint row k (D_k 2 h_k/dt) times dt^2/2 is D_k h_k dt, the
    // change of the layer thickness in the step that the error of the divergence makes. Block Gauss-Seidel and the
    // coarse levels do not change with the same scaling of every column; FGMRES and the stopping test measure metres
    if(probe)
    for(int n=0; n<N; ++n)
    {
    i = cix[n]; j = ciy[n];

        if(nAct[IJ])
        for(int dd=0; dd<5; ++dd)
        {
        if(!yd && dd>2)
        continue;

        M.scale_rows(i,j,dd,1,rs);
        }
    }

    // ---- the right-hand side and the initial guess on the box vectors
    std::vector<double> &b = nmb, &x = nmx, &w = nmw;
    b.assign(nm,0.0);
    w.resize(nm);
    const bool warm = nh_warm && x.size()==nm;
    if(!warm)
    x.assign(nm,0.0);
    const bool guess = true;
    const bool hist = nEtaP.size()==(size_t)p->imax*p->jmax;

    for(int n=0; n<N; ++n)
    {
    const size_t q = ((size_t)cix[n]*ny + ciy[n])*B;
    i = cix[n]; j = ciy[n];
        for(int t=0; t<B; ++t)
        b[q+t] = -F0[(size_t)B*n+t]*(t>0 && nAct[IJ] ? rs : 1.0);

    // a further pass of the wet pattern: the solution of the pass before (x as it is)
    if(warm)
    continue;

    // initial guess: eta^n and phi of the step before, both extrapolated in time (r = dt/dt_old). Before, PHI was read
    // here, which the residual F(0) had set to zero: every solve started from phi = 0 (standing wave 4.0 iterations per
    // step, 2.8 with phi; waves on a beach 200 x 64 x 8 4.3 / 3.4, the same error). A further solve of the step (the
    // non-orthogonal terms, nhco_it): phi of the solve before as it is
    x[q] = eta0(i,j);
        for(k=0;k<K;++k)
        x[q+1+k] = nAct[IJ] ? nPhiG[PIJK] : 0.0;

        if(guess && hist)
        {
        const double r = p->dt/MAX(p->dt_old,1.0e-20);
        x[q] += r*(eta0(i,j) - nEtaP[IJ]);
            for(k=0;k<K;++k)
            if(nAct[IJ])
            x[q+1+k] += nhco_it>0 ? 0.0 : r*(nPhiG[PIJK] - nPhiP[IJK]);
        }
    }

    // the levels of this step for the guess of the next one (once per step: a further pass of the wet pattern found
    // them set, and with them the extrapolation of its own guess gone)
    if(!warm)
    {
    const int NC = p->imax*p->jmax*(p->kmax+2);
    nEtaP.resize((size_t)p->imax*p->jmax);
    nPhiP.resize(NC);
    SLICELOOP4
    {
    nEtaP[IJ] = eta0(i,j);
        if(nhco_it==0)
        for(k=0;k<K;++k)
        nPhiP[IJK] = nPhiG[PIJK];
    }
    }

    // ---- FGMRES(30) of a system of the multigrid MM (n unknowns, Krylov vectors V, Z kept between the steps)
    // stopping test (A 506, default 1e-4): max |r| <= max(A 506 max |r0|, 1e-12 max(|b|, |A x0|)), r0 = b - A x0 the
    // residual of the guess, rows in metres (above). Relative to the step's own starting residual, not to |b|: b holds
    // eta^n, so the |b| test of v7b loosened with a tide or a still water level away from the initial one (0.4 m in
    // 0.45 m water: 8.0 -> 5.5 iterations, the error of the solve 7.8e-11 -> 9.8e-9 m). The floor is the round-off of
    // b - A x (state at rest: no iterations). FGMRES minimises the 2-norm: the inner target of a cycle is the 2-norm of
    // its starting residual times the reduction the max-norm still needs; the max-norm is checked on the true residual
    // of every restart. 2D standing wave 64 x 64 x 4, T/40 .. T/1280, error against T/5120: 1e-4 within 1.5 % of the
    // converged solve, 6.0 iterations (|b| test 1e-5: 8.0); 1e-3 up to 27 % at T/1280, 5.0 iterations
    // reb, itreb: the preconditioner rebuilt inside the solve (stall, below) and the iterations before that
    struct fg_result { int it=0, cyc=0, reb=0, itreb=0; double r0max=0.0, rmax=0.0, tolmax=0.0; };

    // tabs > 0: at most this stopping residual (the first pass: A 506 of the residual of the guess with phi = 0; a further pass
    // of the wet pattern: that of the first pass), or A 506 of its own starting residual where that is smaller
    auto fgmres = [&](nhflow_si_nhmg &MM, const std::vector<double> &bb, std::vector<double> &xx,
                      std::vector<std::vector<double>> &V, std::vector<std::vector<float>> &Z, std::vector<double> &wv,
                      double tabs=0.0) -> fg_result
    {
        const size_t n = bb.size();
        const int m = 30, maxit = 300;
        const double tol = p->A506;
        fg_result R;

        // the Krylov vectors in pieces of nb entries, every piece through all vectors while it is in the cache
        const size_t nb = 1024;

        // the Krylov vectors, kept from step to step and allocated when an iteration first needs them (allocating all
        // 61 of them every step cost about as much as two iterations)
        if(V.empty() || V[0].size()!=n)
        {
        V.assign(m+1,std::vector<double>());
        Z.assign(m,std::vector<float>());
        }

        auto need = [&](auto &v) { if(v.size()!=n) v.assign(n,0.0); };
        need(V[0]);
        std::vector<double> H((m+1)*m,0.0), cs(m,0.0), sn(m,0.0), g(m+1,0.0), hv(m+2);
        std::vector<std::pair<int,double>> hst;     // iterations and max |r| at every restart (stall test)
        wv.resize(n);

        while(true)
        {
            MM.matvec(xx.data(),wv.data());

            double *v0 = V[0].data();
            {
            const double *bp = bb.data(), *wp = wv.data();
            for(size_t q=0; q<n; ++q)
            v0[q] = bp[q] - wp[q];
            }

            double mx[3] = {fg_max(v0,n), fg_max(bb.data(),n), fg_max(wv.data(),n)};

            pgc->globalmax(mx,3);
            R.rmax = mx[0];
            const double beta = sqrt(pgc->globalsum(fg_dot(v0,v0,n)));

            if(R.cyc==0)
            {
            R.r0max = R.rmax;
            R.tolmax = MAX(tabs>0.0 ? MIN(tabs,tol*R.r0max) : tol*R.r0max,1.0e-12*MAX(mx[1],mx[2]));
            }

            if(R.rmax<=R.tolmax || R.it>=maxit || beta<=0.0)
            break;

            // stall: the max-norm residual not reduced tenfold over the last 2 m iterations (two restart cycles; a
            // solve takes about 5): the preconditioner of an earlier step no longer fits this operator, rebuilt from
            // it, once per solve. Measured against the residual 2 m iterations back, not r0: the stalls of the stale
            // preconditioner reduce r0 1e4 times in a few iterations and then stay at 2-7 mm (harbour smoke test)
            hst.push_back({R.it,R.rmax});

            if(!R.reb && R.it>=2*m)
            {
            double rb = -1.0;
            for(const auto &h : hst)
            if(h.first<=R.it-2*m)
            rb = h.second;

                if(rb>0.0 && R.rmax>0.1*rb)
                {
                MM.finalize(true);
                R.reb = 1;
                R.itreb = R.it;
                }
            }

            ++R.cyc;
            const double target = 0.9*beta*R.tolmax/R.rmax;

            for(size_t q=0; q<n; ++q)
            v0[q] /= beta;

            std::fill(g.begin(),g.end(),0.0);
            g[0] = beta;

            int jj=0;
            for(; jj<m && R.it<maxit; ++jj, ++R.it)
            {
                need(Z[jj]);
                need(V[jj+1]);
                MM.vcycle(V[jj].data(),Z[jj].data());
                MM.matvec(Z[jj].data(),V[jj+1].data());

                // classical Gram-Schmidt: all products in one pass and one reduction, the update in a second pass with
                // the new norm (before: modified Gram-Schmidt, a pass and a reduction per vector); again when the
                // norm drops below 1/sqrt(2) of the one before (DGKS)
                double *wj = V[jj+1].data();
                double h1 = 0.0;

                for(int pass=0; pass<2; ++pass)
                {
                    std::fill(hv.begin(),hv.begin()+jj+2,0.0);

                    for(size_t q0=0; q0<n; q0+=nb)
                    {
                    const size_t nq = MIN(nb,n-q0);
                    for(int l=0; l<=jj+1; ++l)
                    hv[l] += fg_dot(wj+q0,V[l].data()+q0,nq);
                    }

                    MPI_Allreduce(MPI_IN_PLACE,hv.data(),jj+2,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

                    double nn = 0.0;
                    for(size_t q0=0; q0<n; q0+=nb)
                    {
                    const size_t nq = MIN(nb,n-q0);
                    for(int l=0; l<=jj; ++l)
                    fg_axpy(wj+q0,-hv[l],V[l].data()+q0,nq);
                    nn += fg_dot(wj+q0,wj+q0,nq);
                    }

                    nn = pgc->globalsum(nn);

                    for(int l=0; l<=jj; ++l)
                    H[l*m+jj] = (pass==0 ? 0.0 : H[l*m+jj]) + hv[l];

                    h1 = sqrt(MAX(nn,0.0));

                    if(h1*h1 > 0.5*hv[jj+1])
                    break;
                }

                H[(jj+1)*m+jj] = h1;

                if(h1>0.0)
                for(size_t q=0; q<n; ++q)
                wj[q] /= h1;

                for(int l=0; l<jj; ++l)
                {
                const double t0 = cs[l]*H[l*m+jj] + sn[l]*H[(l+1)*m+jj];
                H[(l+1)*m+jj] = -sn[l]*H[l*m+jj] + cs[l]*H[(l+1)*m+jj];
                H[l*m+jj] = t0;
                }

                const double a0 = H[jj*m+jj], a1 = H[(jj+1)*m+jj];
                const double rr = sqrt(a0*a0 + a1*a1);
                cs[jj] = rr>0.0 ? a0/rr : 1.0;
                sn[jj] = rr>0.0 ? a1/rr : 0.0;
                H[jj*m+jj] = rr;
                H[(jj+1)*m+jj] = 0.0;
                g[jj+1] = -sn[jj]*g[jj];
                g[jj]   =  cs[jj]*g[jj];

                if(fabs(g[jj+1])<=target)
                {
                ++jj; ++R.it;
                break;
                }
            }

            std::vector<double> yk(jj,0.0);
            for(int l=jj-1; l>=0; --l)
            {
            double s = g[l];
            for(int q=l+1; q<jj; ++q)
            s -= H[l*m+q]*yk[q];
            yk[l] = s/H[l*m+l];
            }

            for(size_t q0=0; q0<n; q0+=nb)
            {
            const size_t nq = MIN(nb,n-q0);
            double sp[nb];
            std::fill(sp,sp+nq,0.0);
            for(int l=0; l<jj; ++l)
            fg_axpy(sp,yk[l],Z[l].data()+q0,nq);
            double *xp = xx.data()+q0;
            for(size_t q=0; q<nq; ++q)
            xp[q] += sp[q];
            }
        }

        return R;
    };

    // ---- the preconditioner of an earlier step: rebuilt after lagmax steps, when dt changed by more than
    // 10 %, when the active columns changed, or when the iterations of the first pass grew by more than one over those of
    // the rebuild. The iterations of a further pass of the wet pattern from the solution of the pass before (nh_warm)
    // set no rebuild; a further pass from the guess of the step rebuilds it.
    // Also rebuilt when a column changed its wet pattern (pw of the mass row, A 537 1) or became active or inactive since
    // the rebuild, a further pass of the pattern included: a dry mass row (pw = 0) has only the face terms, about
    // dt^2 g A 544/dx^2 of a wet one (2e-5 at dt 0.31 s, dx 10 m, A 544 0.01), so a preconditioner of the other pattern
    // inverts that row 1e5 times too large or too small (harbour 10 m, 7 columns re-wetted under a preconditioner two
    // steps old: 300 iterations instead of 4)
    const size_t ncol = (size_t)p->imax*p->jmax;
    auto colpat = [&](int q) { return (char)((nPw[q]>0.5 ? 1 : (nPw[q]>0.0 ? 4 : 0)) + (nAct[q] ? 2 : 0)); };
    int pchg = nh_lagpat.size()!=ncol ? 1 : 0;

    if(pchg==0)
    SLICELOOP4
    if(nh_lagpat[IJ]!=colpat(IJ))
    ++pchg;

    pchg = pgc->globalisum(pchg);

    const bool refresh = lagmax<=1 || nh_lagc+1>=lagmax || fabs(p->dt/MAX(nh_lagdt,1.0e-20) - 1.0)>0.1
                         || pgc->globalisum(nact)!=nh_lagnact || nh_iter1>nh_lagit+1 || (nh_wdpass && !nh_warm)
                         || pchg>0;

    const int nsplit = p->A507;
    fg_result R, R2;

    if(nsplit==0)
    {
    M.finalize(refresh);

    // the stop relative to the residual of the start with phi, or with phi = 0 where that is smaller (a pressure that
    // changes much from step to step: a dam break, a wave front at dry land): never looser than with phi = 0
    double tstop = nh_tolabs;

    if(!warm)
    {
    std::vector<double> &x0 = nmv;
    x0.assign(x.begin(),x.end());

    for(size_t q=0; q<nm; q+=B)
    for(int t=1; t<B; ++t)
    x0[q+t] = 0.0;

    M.matvec(x0.data(),w.data());

    for(size_t q=0; q<nm; ++q)
    x0[q] = b[q] - w[q];

    tstop = fg_max(x0.data(),nm);

    tstop = p->A506*pgc->globalmax(tstop);
    }

    R = fgmres(M,b,x,fgV,fgZ,nmv,tstop);

        if(!warm)
        nh_tolabs = R.tolmax;
    }

    // ---- A 507 1: eta with phi of the guess (the eta system: the mass rows and eta), then phi with the new eta (the
    // constraint rows and phi): one block Gauss-Seidel pass over the coupled system, each part solved to A 506
    else
    {
    if(!nhme)
    {
    nhme = std::make_shared<nhflow_si_nhmg>();
    double hx, hy;
    nh_spacing(p,pgc->mpi_comm,hx,hy);
    nhme->setup(pgc->mpi_comm,1,nx,ny,nbr,nullptr,hx,hy);
    nhmp = std::make_shared<nhflow_si_nhmg>();
    // the phi system: the constraint rows and phi of the mask of the coupled one
    const std::vector<char> mk = nh_mask(B,yd);
    std::vector<char> mkp((size_t)5*K*K,0);
    for(int dd=0; dd<5; ++dd)
    for(int r=1; r<B; ++r)
    for(int c=1; c<B; ++c)
    mkp[(size_t)dd*K*K + (r-1)*K + c-1] = mk[(size_t)dd*B*B + r*B + c];
    nhmp->setup(pgc->mpi_comm,K,nx,ny,nbr,&mkp,hx,hy);
    }

    nhflow_si_nhmg &Me = *nhme, &Mp = *nhmp;
    Me.zero();
    Mp.zero();

    for(int ii=0; ii<nx; ++ii)
    for(int jj=0; jj<ny; ++jj)
    for(int dd=0; dd<5; ++dd)
    {
        if(M.get(ii,jj,dd,0)!=0.0)
        Me.set(ii,jj,dd,0,0,M.get(ii,jj,dd,0));

        for(int r=1; r<B; ++r)
        for(int c=1; c<B; ++c)
        if(M.get(ii,jj,dd,r*B+c)!=0.0)
        Mp.set(ii,jj,dd,r-1,c-1,M.get(ii,jj,dd,r*B+c));
    }

    M.pattern();
    Me.finalize(refresh);
    Mp.finalize(refresh);

    const size_t nc1 = (size_t)nx*ny;
    std::vector<double> xs(nm,0.0), be(nc1), xe(nc1), bp(nc1*K), xp(nc1*K);

    // eta: b_eta - A_eta,phi phi
    for(size_t c=0; c<nc1; ++c)
    for(int t=1; t<B; ++t)
    xs[c*B+t] = x[c*B+t];

    M.matvec(xs.data(),w.data());

    for(size_t c=0; c<nc1; ++c)
    {
    be[c] = b[c*B] - w[c*B];
    xe[c] = x[c*B];
    }

    std::vector<double> wve, wvp;
    R = fgmres(Me,be,xe,fgVe,fgZe,wve);

    // phi: b_phi - A_phi,eta eta
    std::fill(xs.begin(),xs.end(),0.0);
    for(size_t c=0; c<nc1; ++c)
    xs[c*B] = xe[c];

    M.matvec(xs.data(),w.data());

    for(size_t c=0; c<nc1; ++c)
    for(int t=1; t<B; ++t)
    {
    bp[c*K+t-1] = b[c*B+t] - w[c*B+t];
    xp[c*K+t-1] = x[c*B+t];
    }

    R2 = fgmres(Mp,bp,xp,fgVp,fgZp,wvp);

    for(size_t c=0; c<nc1; ++c)
    {
    x[c*B] = xe[c];
        for(int t=1; t<B; ++t)
        x[c*B+t] = xp[c*K+t-1];
    }
    }

    // the preconditioner now in use: rebuilt at the start (refresh) or inside FGMRES (stall); the iterations of the
    // rebuild those after it
    nh_reb = R.reb + R2.reb;
    const bool rebuilt = refresh || nh_reb>0;

    if(rebuilt)
    {
    nh_lagpat.resize(ncol);
    for(size_t q=0; q<ncol; ++q)
    nh_lagpat[q] = colpat((int)q);
    }

    if(rebuilt && !warm)
    {
    nh_lagc = 0;
    nh_lagdt = p->dt;
    nh_lagnact = pgc->globalisum(nact);
    nh_lagit = R.it - R.itreb + R2.it - R2.itreb;
    }

    else if(!warm)
    ++nh_lagc;

    nh_iter = R.it + R2.it;

    if(!warm)
    nh_iter1 = nh_iter;

    if(getenv("NHLOG"))
    {
    // the residual of the coupled system (A 507 1: what the pass leaves)
    M.matvec(x.data(),w.data());
    double rc = 0.0;
    for(size_t q=0; q<nm; ++q)
    rc = MAX(rc,fabs(b[q]-w[q]));
    rc = pgc->globalmax(rc);

        if(p->mpirank==0)
        cout<<"NHLOG "<<p->count<<" it "<<R.it<<" + "<<R2.it<<" cycles "<<R.cyc<<" r0 "<<R.r0max<<" r "<<R.rmax<<" target "<<R.tolmax
            <<" coupled r "<<rc<<(refresh ? " refresh" : "")<<(pchg>0 ? " pattern "+std::to_string(pchg) : "")
            <<(nh_reb>0 ? " stall-rebuild at "+std::to_string(R.itreb+R2.itreb) : "")<<endl;
    }

    if((R.rmax>R.tolmax || R2.rmax>R2.tolmax) && p->mpirank==0)
    cout<<"!!! NHFLOW semi-implicit non-hydrostatic: FGMRES not converged in 300 iterations, max |r| "<<MAX(R.rmax,R2.rmax)<<" m, target "<<R.tolmax<<" m !!!"<<endl;

    for(int n=0; n<N; ++n)
    {
    const size_t q = ((size_t)cix[n]*ny + ciy[n])*B;
        for(int t=0; t<B; ++t)
        xr[(size_t)B*n+t] = x[q+t];
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// A 630 x1 x2 y1 y2 l: the regions of the non-hydrostatic pressure. A column outside every box is hydrostatic (nAct 0:
// phi 0, w from continuity; in the coupled solve identity rows for phi, and on a multi-block grid a block without a
// non-hydrostatic column has eta alone, nh_mb_assemble_h); inside a box its weight a rises from 0 at the edge
// to 1 at the distance l inside (l 0: 1 in the whole box; several boxes: the largest weight).
// The weight scales the vertical acceleration of the column, a dw/dt = -dphi/dz + ...: the phi term of w is divided by a
// (nhvw: nh_eval, nh_assemble_col, nh_cell), the horizontal phi terms stay. Then the kinetic energy (u^2 + a w^2)/2
// changes only by the work of the pressure on the divergence, which is zero: the blend conserves the energy of the waves,
// and their dispersion goes over from non-hydrostatic (a 1) to hydrostatic (a -> 0: phi_z -> 0, phi -> 0 from the
// surface down) over the ramp. Regular waves from a non-hydrostatic into a hydrostatic region (2D channel, depth 1 m, 30
// cells per wavelength, 10 layers): reflection kh 0.5 / 1 / 2 at a sharp edge (l 0) 1.9 / 6.6 / 16.5 %, with l one
// wavelength 0.11 / 0.47 / 2.8 % (two wavelengths: 1.4 % at kh 2); the transmitted height within 0.2 % of the
// conservation of the energy flux. The first version scaled the horizontal phi face terms instead (the weight of a face
// the smaller of its two columns): the same reflection, but 8 / 31 / 107 % more energy flux into the hydrostatic region
// than came in.
// The positions are those of the cell centres (physical on curvilinear grids), the same on every grid of a multi-block
// grid.
// ---------------------------------------------------------------------------------------------------------------------
void nhflow_momentum_SI::nh_region(lexer *p, ghostcell *pgc)
{
    const int mg = marge;
    const bool yd = (p->j_dir==1);

    nhAc.assign((size_t)p->imax*p->jmax,0.0);

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    {
        const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
        const double x = p->geo_curv==1 ? p->XC2D[q] : p->XP[ii+mg];
        const double y = p->geo_curv==1 ? p->YC2D[q] : p->YP[jj+mg];

        double a = 0.0;
        for(int n=0; n<p->A630; ++n)
        {
            if(x<p->A630_x1[n] || x>p->A630_x2[n] || (yd && (y<p->A630_y1[n] || y>p->A630_y2[n])))
            continue;

            double dd = MIN(x-p->A630_x1[n],p->A630_x2[n]-x);
            if(yd)
            dd = MIN(dd,MIN(y-p->A630_y1[n],p->A630_y2[n]-y));

            a = MAX(a,p->A630_l[n]>0.0 ? MIN(1.0,dd/p->A630_l[n]) : 1.0);
        }
        nhAc[q] = a;
    }

    // the count of the columns
    int nh1=0, nhr=0, nall=0;
    SLICELOOP4
    {
    ++nall;
    const double a = nhAc[IJ];
    if(a>=1.0) ++nh1;
    else if(a>0.0) ++nhr;
    }

    if(!nhreg_noted && !patch)
    {
    nh1 = pgc->globalisum(nh1);
    nhr = pgc->globalisum(nhr);
    nall = pgc->globalisum(nall);
    if(p->mpirank==0)
    cout<<"NHFLOW A 630: "<<nh1<<" columns non-hydrostatic, "<<nhr<<" in the ramps, "<<nall-nh1-nhr<<" hydrostatic"
        <<(p->geo_mb>0 ? " (the native grid; the blocks are not counted)" : "")<<endl;
    nhreg_noted = true;
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// the coupled system on the level-0 grids of a multi-block grid (nhflow_amr::si_nh_solve): the parts of nh_solve and
// nh_solve_mg that act on one grid
// ---------------------------------------------------------------------------------------------------------------------

// the start of the solve of the step (as nh_solve): the column data, the explicit corrections, all columns wet
void nhflow_momentum_SI::nh_mb_begin(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    nh_prepare(p,d,pgc);
    nh_fixed = true;

    // (the face terms follow in si_nh_solve, after phi around the grids is filled)
    if(ho)
    ho_phi_ext(p);

    if(nhco && hoT!=1)
    nh_curv_phi_corr(p,d,pgc);

    // phi of the step before for the initial guess (nh_mb_guess): the residuals load their own state into PHI, and the
    // solve started from phi = 0
    nPhiG.assign(PHI,PHI+lN);

    nPw.assign((size_t)p->imax*p->jmax,1.0);
    nh_wdpass = false;
    nh_warm = false;
}

// the multigrid of the grid (nhmg) from the face derivatives, rows in metres as nh_solve_mg. rows (per box column):
// 1 an own column, 2 a column of the overlap (around a block, in the ring of the native grid: the rows the grid
// assembles there from the filled cells, for the preconditioner), 0 an identity row (solid columns, the rest). The
// product of nhflow_amr::si_nh_solve takes the own rows of nhmg; the values of the other columns enter them through the
// coupling blocks (filled before the product). sub (a block): the preconditioner on the rectangle (i0, j0, nx, ny) of
// its own and overlap columns (nhmgs), the columns outside it zero in the cycle
void nhflow_momentum_SI::nh_mb_assemble(lexer *p, fdm_nhf *d, ghostcell *pgc, MPI_Comm comm, const int nbr[4], const std::vector<char> &own,
                                        const int *sub)
{
    const int K = p->knoz, B = K+1;
    const int nx = p->knox, ny = p->knoy;
    const bool yd = (p->j_dir==1);
    const int nd = yd ? 5 : 3;
    const std::vector<char> mk = nh_mask(B,yd);

    if(!nhmg)
    {
    nhmg = std::make_shared<nhflow_si_nhmg>();
    double hx, hy;
    nh_spacing(p,comm,hx,hy);
    nhmg->setup(comm,B,nx,ny,nbr,&mk,hx,hy);
    }

    // the preconditioner of a block on the rectangle of its own and overlap columns, not on its box: the cells around
    // it beyond the overlap as identity rows in the box would enter the 2 x 2 aggregates of the coarse levels with the
    // own rows (rows in metres, about 1e-6 of the identity)
    if(sub!=nullptr && (!nhmgs || nhmgs_box[0]!=sub[0] || nhmgs_box[1]!=sub[1] || nhmgs_box[2]!=sub[2] || nhmgs_box[3]!=sub[3]))
    {
    const int nb0[4] = {-2,-2,-2,-2};
    nhmgs = std::make_shared<nhflow_si_nhmg>();
    double hx, hy;
    nh_spacing(p,MPI_COMM_SELF,hx,hy);
    nhmgs->setup(MPI_COMM_SELF,B,sub[2],sub[3],nb0,&mk,hx,hy);
    for(int q=0; q<4; ++q)
    nhmgs_box[q] = sub[q];
    }

    if(sub==nullptr)
    nhmgs.reset();

    nhflow_si_nhmg &M = *nhmg;
    M.zero();

    if(nhmgs)
    nhmgs->zero();

    const double rs = 0.5*p->dt*p->dt;

    nh_dfaces(p,d,pgc);
    nh_assemble_col(p,[&](int ii, int jj, const double *A)
    {
        if(!own[(size_t)ii*ny + jj])
        return;

        const int qq = (ii-p->imin)*p->jmax + (jj-p->jmin);
        M.set_column(ii,jj,nd,A,1,nAct[qq] ? rs : 1.0);

        if(nhmgs && ii>=sub[0] && ii<sub[0]+sub[2] && jj>=sub[1] && jj<sub[1]+sub[3])
        nhmgs->set_column(ii-sub[0],jj-sub[1],nd,A,1,nAct[qq] ? rs : 1.0);
    });

    for(int ii=0; ii<nx; ++ii)
    for(int jj=0; jj<ny; ++jj)
    if(!own[(size_t)ii*ny + jj])
    {
        for(int r=0; r<B; ++r)
        M.set(ii,jj,0,r,r,1.0);

        if(nhmgs && ii>=sub[0] && ii<sub[0]+sub[2] && jj>=sub[1] && jj<sub[1]+sub[3])
        for(int r=0; r<B; ++r)
        nhmgs->set(ii-sub[0],jj-sub[1],0,r,r,1.0);
    }

    if(nhmgs)
    {
    M.pattern();
    nhmgs->finalize(true);
    }

    else
    M.finalize(true);
}

// a grid without a non-hydrostatic own column (nhflow_amr::si_nh_solve: A 630 outside the regions): eta alone. Its own
// columns have identity rows for phi with phi = 0 (F(0) = 0 there), and the faces carry no phi term next to a hydrostatic
// column (nh_dfaces), so the mass rows are those of the coupled system with phi = 0 in the grid, apart from the faces to
// non-hydrostatic columns around the grid, whose phi enter the product from the filled cells (nh_mb_matvec_h). nhmh: the
// eta block of the rows (own, overlap as nh_mb_assemble, the rest identity); nhmhs: the preconditioner on the rectangle
// of a block (overlap columns that are non-hydrostatic enter with the eta block of their mass rows)
void nhflow_momentum_SI::nh_mb_assemble_h(lexer *p, fdm_nhf *d, ghostcell *pgc, MPI_Comm comm, const int nbr[4], const std::vector<char> &own,
                                          const int *sub)
{
    const int K = p->knoz, B = K+1;
    const int nx = p->knox, ny = p->knoy;
    const bool yd = (p->j_dir==1);
    const int nd = yd ? 5 : 3;

    if(!nhmh)
    {
    nhmh = std::make_shared<nhflow_si_nhmg>();
    double hx, hy;
    nh_spacing(p,comm,hx,hy);
    nhmh->setup(comm,1,nx,ny,nbr,nullptr,hx,hy);
    }

    if(sub!=nullptr && (!nhmhs || nhmhs_box[0]!=sub[0] || nhmhs_box[1]!=sub[1] || nhmhs_box[2]!=sub[2] || nhmhs_box[3]!=sub[3]))
    {
    const int nb0[4] = {-2,-2,-2,-2};
    nhmhs = std::make_shared<nhflow_si_nhmg>();
    double hx, hy;
    nh_spacing(p,MPI_COMM_SELF,hx,hy);
    nhmhs->setup(MPI_COMM_SELF,1,sub[2],sub[3],nb0,nullptr,hx,hy);
    for(int q=0; q<4; ++q)
    nhmhs_box[q] = sub[q];
    }

    if(sub==nullptr)
    nhmhs.reset();

    nhflow_si_nhmg &M = *nhmh;
    M.zero();

    if(nhmhs)
    nhmhs->zero();

    nhhC.clear();
    nhhA.clear();

    auto insub = [&](int ii, int jj) { return nhmhs && ii>=sub[0] && ii<sub[0]+sub[2] && jj>=sub[1] && jj<sub[1]+sub[3]; };

    nh_dfaces(p,d,pgc);
    nh_assemble_col(p,[&](int ii, int jj, const double *A)
    {
        const char r = own[(size_t)ii*ny + jj];
        if(!r)
        return;

        for(int dd=0; dd<nd; ++dd)
        {
            const double v = A[(size_t)dd*B*B];
            M.set(ii,jj,dd,0,0,v);
            if(insub(ii,jj))
            nhmhs->set(ii-sub[0],jj-sub[1],dd,0,0,v);
        }

        // the coupling of an own mass row to phi of the neighbouring columns (non-zero only next to a non-hydrostatic
        // column, which lies around the grid)
        if(r==1)
        for(int dd=1; dd<nd; ++dd)
        {
            const double *a = A + (size_t)dd*B*B + 1;
            bool nz = false;
            for(int kk=0; kk<K; ++kk)
            if(a[kk]!=0.0)
            nz = true;

            if(nz)
            {
            nhhC.push_back(ii*ny + jj);
            nhhC.push_back(dd);
            nhhA.insert(nhhA.end(),a,a+K);
            }
        }
    });

    for(int ii=0; ii<nx; ++ii)
    for(int jj=0; jj<ny; ++jj)
    if(!own[(size_t)ii*ny + jj])
    {
        M.set(ii,jj,0,0,0,1.0);
        if(insub(ii,jj))
        nhmhs->set(ii-sub[0],jj-sub[1],0,0,0,1.0);
    }

    if(nhmhs)
    {
    M.pattern();
    nhmhs->finalize(true);
    }

    else
    M.finalize(true);
}

// y = A x on the rows of a grid of nh_mb_assemble_h (one unknown per box column): the eta block, and the phi of the
// non-hydrostatic columns around the grid from PHI (filled before the product, nhflow_amr::si_nh_solve)
void nhflow_momentum_SI::nh_mb_matvec_h(lexer *p, const double *x, double *y)
{
    const int K = p->knoz, ny = p->knoy;
    static const int di[5] = {0,1,-1,0,0}, dj[5] = {0,0,0,1,-1};

    nhmh->matvec(x,y);

    const size_t ne = nhhC.size()/2;
    for(size_t e=0; e<ne; ++e)
    {
        const int q = nhhC[2*e], dd = nhhC[2*e+1];
        const int ii = q/ny + di[dd], jj = q%ny + dj[dd];
        const double *a = nhhA.data() + e*K;
        const double *ph = PHI + lso + ii*lsi + jj*lsj;
        double s = 0.0;
        for(int kk=0; kk<K; ++kk)
        s += a[kk]*ph[kk];
        y[q] += s;
    }
}

void nhflow_momentum_SI::nh_flux_lin(lexer *p, int dir, int fi, int fj, double *f)
{
    const int K = p->knoz;
    const bool xf = dir==1;
    const double *dL = (xf ? dQxL : dQyL).data(), *dR = (xf ? dQxR : dQyR).data();
    const double *a0 = (xf ? pQxL0 : pQyL0).data(), *b0 = (xf ? pQxR0 : pQyR0).data();
    const double *a1 = (xf ? pQxL1 : pQyL1).data(), *b1 = (xf ? pQxR1 : pQyR1).data();
    const int ri = fi + (xf ? 1 : 0), rj = fj + (xf ? 0 : 1);
    const double *PL = PHI + lso + fi*lsi + fj*lsj, *PR = PHI + lso + ri*lsi + rj*lsj;
    const double eL = etaI(fi,fj), eR = etaI(ri,rj);

    for(int m=0; m<K; ++m)
    {
    const int q = dqi(p,fi,fj,m);
    f[m] = dL[q]*eL + dR[q]*eR + a0[q]*PL[m] + b0[q]*PR[m];
        if(m<K-1)
        f[m] += a1[q]*PL[m+1] + b1[q]*PR[m+1];
    }
}

void nhflow_momentum_SI::nh_flux_row(lexer *p, int ii, int jj, double *r)
{
    i=ii;
    j=jj;
    const int K = p->knoz;
    const double dt = p->dt, rs = 0.5*dt*dt;
    const double H0 = nAct[IJ] ? nh_wl1(p,i,j) : 0.0;
    double s = 0.0;

    for(k=0;k<K;++k)
    {
    const double ds = p->DZN[KP];
    const double D = ds*layer_div_p(p,mCx.data(),mCy.data());
    s += theta*D;

    // (the rows of nh_mb_assemble: in metres)
    if(nAct[IJ])
    r[1+k] += rs*D*2.0*H0*ds/dt;
    }

    r[0] += dt*s;
}

// the initial guess on the own columns of the box vector xb (as nh_solve_mg): eta^n and phi of the step before, both
// extrapolated in time; the levels of this step for the guess of the next one
void nhflow_momentum_SI::nh_mb_guess(lexer *p, std::vector<double> &xb, const std::vector<char> &own)
{
    const int K = p->knoz, B = K+1;
    const int ny = p->knoy;
    const bool hist = nEtaP.size()==(size_t)p->imax*p->jmax;
    const double r = p->dt/MAX(p->dt_old,1.0e-20);

    SLICELOOP4
    if(own[(size_t)i*ny + j])
    {
    const size_t q = ((size_t)i*ny + j)*B;
    xb[q] = eta0(i,j);
        for(k=0;k<K;++k)
        xb[q+1+k] = nAct[IJ] ? nPhiG[PIJK] : 0.0;

        if(hist)
        {
        xb[q] += r*(eta0(i,j) - nEtaP[IJ]);
            for(k=0;k<K;++k)
            if(nAct[IJ])
            xb[q+1+k] += r*(nPhiG[PIJK] - nPhiP[IJK]);
        }
    }

    const int NC = p->imax*p->jmax*(p->kmax+2);
    nEtaP.resize((size_t)p->imax*p->jmax);
    nPhiP.resize(NC);
    SLICELOOP4
    {
    nEtaP[IJ] = eta0(i,j);
        for(k=0;k<K;++k)
        nPhiP[IJK] = nPhiG[PIJK];
    }
}

// the end of the solve (as nh_solve, after the state of the solution, nh_eval with rows false): the face discharges
// set, the pressure for the output
void nhflow_momentum_SI::nh_mb_end(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const int K = p->knoz;

    faces_set = true;
    for(const bc_face &f : bcf)
    if(f.type==bc_riemann || f.type==bc_flather)
    faces_set = false;

    faces_set = pgc->globalimin(faces_set ? 1 : 0)==1;

    FLOOP
    d->P[FIJK] = 0.0;

    SLICELOOP4
    for(k=0;k<K;++k)
    d->P[FIJK] = p->W1*PHI[PIJK];

    pgc->start7P(p,d->P,540);

    nh_fixed = false;
}

// ---------------------------------------------------------------------------------------------------------------------
// fourth-order horizontal operators (nhflow_momentum_SI_ho.cpp): the non-hydrostatic pressure
// ---------------------------------------------------------------------------------------------------------------------

// the explicit part of the phi face terms (NQcx, NQcy): the face term of nh_faces with -delta^2 phi/12 along the face
// normal in place of phi, phi extrapolated to this step from the two steps before (PHI, PHIo; ho_phi_ext)
void nhflow_momentum_SI::ho_phi_ext(lexer *p)
{
    const int N = lN;

    if(NQcx==nullptr)
    {
    p->Darray_lazy(NQcx,N);
    p->Darray_lazy(NQcy,N);
    }

    hoPS.resize(N);

    const double r = ho_phi ? p->dt/MAX(p->dt_old,1.0e-20) : 0.0;

    for(int q=0; q<N; ++q)
    {
    hoPS[q] = PHI[q] + r*(PHI[q] - PHIo[q]);
    PHIo[q] = PHI[q];
    NQcx[q] = 0.0;
    NQcy[q] = 0.0;
    }

    ho_phi = true;
}

void nhflow_momentum_SI::ho_phi_corr(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double dt = p->dt;
    const int K = p->knoz;

    auto hh = [&](int a, int c) { return nWLh[(a-p->imin)*p->jmax + (c-p->jmin)]; };
    auto zif = [&](int a, int c, int m) { return d->bed(a,c) + p->ZN[m+marge]*hh(a,c); };
    auto ps = [&](int a, int c, int kk)
    {
        return kk<K ? hoPS[PIX(a,c,kk)] : 0.0;
    };

    // face of the cells (iL,jL) - (iR,jR) along (di,dj)
    auto face = [&](int iL, int jL, int iR, int jR, int di, int dj, double dx, double Hf, double *NQ)
    {
        const double hL = hh(iL,jL), hR = hh(iR,jR);
        const double c = (hL+hR)>1.0e-20 ? Hf/(dx*(hL + hR)) : 0.0;
        auto cc = [&](int a, int b, int kk) { return -(ps(a+di,b+dj,kk) - 2.0*ps(a,b,kk) + ps(a-di,b-dj,kk))/12.0; };

        for(k=0;k<K;++k)
        {
        const double s  = p->DZN[KP];
        const double sl = nh_lim(zif(iR,jR,k) - zif(iL,jL,k),dx);
        const double su = nh_lim(zif(iR,jR,k+1) - zif(iL,jL,k+1),dx);

        const double fL = cc(iL,jL,k), uL = cc(iL,jL,k+1);
        const double fR = cc(iR,jR,k), uR = cc(iR,jR,k+1);

        const double br = (s*hL - sl)*fL - (s*hR + sl)*fR + (s*hL + su)*uL - (s*hR - su)*uR;

        NQ[PIJK] = dt*br*c/s;
        }
    };

    SLICELOOP1
    if(Hx(i,j)>0.0 && ho_face(p,1,i,j))
    face(i,j,i+1,j,1,0,hoT==1 ? hod1 : p->DXP[IP],Hx(i,j),NQcx);

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0 && ho_face(p,2,i,j))
    face(i,j,i,j+1,0,1,hoT==1 ? hod2 : p->DYP[JP],Hy(i,j),NQcy);

    // open boundary faces: no pressure term
    for(const bc_face &f : bcf)
    {
    i=f.fi;
    j=f.fj;
    double *NQ = (f.cs==1 || f.cs==4) ? NQcx : NQcy;
        for(k=0;k<K;++k)
        NQ[PIJK] = 0.0;
    }

    pexchF(p,pgc,NQcx);
    pexchF(p,pgc,NQcy);
}

// the phi face terms of the step with their explicit part (nh_residual, after nh_faces and its exchange)
void nhflow_momentum_SI::ho_phi_add(lexer *p)
{
    const int N = lN;

    for(int q=0; q<N; ++q)
    {
    NQx[q] += NQcx[q];
    NQy[q] += NQcy[q];
    }
}
