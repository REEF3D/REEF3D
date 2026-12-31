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

#include"fnpf_device.h"
#include"fnpf_device_kernels.h"
#include"fnpf_timestep.h"
#include"reefmg_device.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include<cstdlib>
#include<cmath>
#include<utility>

// A 310 5 (theta-Robin) on a device: the parts of fnpf_theta::step that the device does (fnpf_theta::device_step is
// the step). The sums of the slices are fnk_th; the tendencies, fsfdisc, the zones, the ghost cells, the breaking and
// the damping are the kernels of the RK3 stages. With N 60 3 the Robin problem of every pass is built and solved on
// the host from the slices of the device.
//
// The slices: FA_E0, FA_F0 eta and Fifsf of the time level; FA_EN en; FA_E1, FA_F1 the predicted state erk1, frk1;
// FA_E2 erk2, FA_F2 fnew; FA_FZ w^n at the start of the step, wnew after a solve; FA_KE, FA_KF the tendencies.

// the damping of eta and Fifsf with the viscosity of the last breaking call, over the step, then their ghost cells
// and fsfdisc (the start of fnpf_theta::step)
void fnpf_device::th_damp(lexer *p)
{
    if(!brk || !(vbmax>0.0))
    return;

    if(p->A357==1 || p->A357==3)
    damping(p,FA_E0,1.0,p->A366);

    if(p->A357==1 || p->A357==2)
    damping(p,FA_F0,1.0,1.0);

    ghost(FA_E0,FI_GE);
    ghost(FA_F0,FI_GF);

    th_disc(FA_E0,FA_F0);
}

// kfsfbc and dfsfbc with eta of the slice E, Fx, Ex, Exu of the last fsfdisc and Fz
void fnpf_device::th_tend(int E)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[FA_FX]); a[1] = int(offF[FA_FY]); a[2] = int(offF[FA_EX]); a[3] = int(offF[FA_EY]);
    a[4] = int(offF[FA_FZ]); a[5] = int(offF[E]); a[6] = int(offF[FA_KE]); a[7] = int(offF[FA_KF]);
    a[8] = -1; a[9] = int(offF[FA_EXU]); a[10] = int(offF[FA_EYU]);
    run(FNK_tend,H);
}

// after the tendencies at t^n: en, wn, Ne, Nf, N at t^n+1/2 by Adams-Bashforth 2, R0, Rs and the predicted state
void fnpf_device::th_predict(lexer *p, double ab0, double ab1, double TL, double BL)
{
    const double g = fabs(p->W22);
    const double dt = p->dt;

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 1;
    H.g = g;
    H.svw[0] = ab0;
    H.svw[1] = ab1;
    H.ca = -g*dt;
    H.svw[2] = -(g*(TL-BL)*dt*dt);
    H.svw[3] = -(g*TL*dt*dt);
    H.cdt = dt;
    a[0] = int(offF[FA_KE]); a[1] = int(offF[FA_KF]); a[2] = int(offF[FA_FZ]); a[3] = int(offF[FA_E0]); a[4] = int(offF[FA_F0]);
    a[5] = int(offF[FA_TWN]); a[6] = int(offF[FA_TNE]); a[7] = int(offF[FA_TNF]); a[8] = int(offF[FA_TNEO]); a[9] = int(offF[FA_TNFO]);
    a[10] = int(offF[FA_TNEM]); a[11] = int(offF[FA_TNFM]); a[12] = int(offF[FA_TR0]); a[13] = int(offF[FA_TRS]);
    a[14] = int(offF[FA_E1]); a[15] = int(offF[FA_F1]); a[16] = int(offF[FA_TEKO]); a[17] = int(offF[FA_TFKO]);
    a[18] = int(offF[FA_EN]);
    run(FNK_th,H);
}

// eta of the solution, en + dt (TL wnew + (1 - TL) wn + nEm), through the zones (f -> R f + T), its ghost cells
void fnpf_device::th_eta(lexer *p, int out, double TL)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 2;
    H.svw[2] = TL;
    H.cdt = p->dt;
    a[0] = int(offF[FA_EN]); a[1] = int(offF[FA_FZ]); a[2] = int(offF[FA_TWN]); a[3] = int(offF[FA_TNEM]); a[4] = int(offF[out]);
    run(FNK_th,H);

    H.sv = 3;
    a[0] = int(offF[out]); a[1] = int(offF[FA_TRE]); a[2] = int(offF[FA_TTE]);
    run(FNK_th,H);

    ghost(out,FI_GE);
}

// fsfdisc of the slices E, F
void fnpf_device::th_disc(int E, int F)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[E]); a[1] = int(offF[F]); a[2] = int(offF[FA_WL]); a[3] = int(offF[FA_DEP]);
    a[4] = int(offF[FA_FX]); a[5] = int(offF[FA_EX]); a[6] = int(offF[FA_EXX]);
    a[7] = int(offF[FA_FY]); a[8] = int(offF[FA_EY]); a[9] = int(offF[FA_EYY]);
    a[10] = int(offF[FA_TX]); a[11] = int(offF[FA_TY]); a[12] = 0;
    a[13] = int(offF[FA_EXU]); a[14] = int(offF[FA_EYU]);
    a[30] = 1; a[31] = dvar;
    run(FNK_disc,H);
}

// corrector_state after fsfdisc of erk2, fnew: the tendencies with eta = erk2 and Fz = wnew, N at t^n+1/2 trapezoidal
// (the values of the pass before kept for precond_adv)
void fnpf_device::th_corr(lexer *p, int E)
{
    th_tend(E);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 4;
    H.g = fabs(p->W22);
    a[0] = int(offF[FA_KE]); a[1] = int(offF[FA_KF]); a[2] = int(offF[FA_FZ]); a[3] = int(offF[E]);
    a[4] = int(offF[FA_TNE]); a[5] = int(offF[FA_TNF]); a[6] = int(offF[FA_TNEM]); a[7] = int(offF[FA_TNFM]);
    a[8] = int(offF[FA_TNEP]); a[9] = int(offF[FA_TNFP]);
    run(FNK_th,H);
}

// Rs = R0 - g TL dt^2 nEm + dt nFm, its ghost cells
void fnpf_device::th_rs(lexer *p, double TL)
{
    const double g = fabs(p->W22);
    const double dt = p->dt;

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 6;
    H.svw[3] = -(g*TL*dt*dt);
    H.cdt = dt;
    a[0] = int(offF[FA_TR0]); a[1] = int(offF[FA_TNEM]); a[2] = int(offF[FA_TNFM]); a[3] = int(offF[FA_TRS]);
    run(FNK_th,H);

    ghost(FA_TRS,FI_GF);
}

// the end of the passes: Fifsf = fnew, Neo = Ne, Nfo = Nf (eta: th_eta)
void fnpf_device::th_end(lexer *p)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[FA_F2]); a[1] = int(offF[FA_F0]);
    run(FNK_copyd,H);

    H.sv = 7;
    a[0] = int(offF[FA_TNE]); a[1] = int(offF[FA_TNEO]); a[2] = int(offF[FA_TNF]); a[3] = int(offF[FA_TNFO]);
    run(FNK_th,H);

    ghost(FA_F0,FI_GF);
}

// the breaking of the step (fnpf_breaking::breaking_baquet_wd with eta, en and alpha 1), with the criterion
// eta > gamma h of A 310 5; fsfdisc of the state before is that of th_grid
void fnpf_device::th_break(lexer *p)
{
    if(!brk)
    return;

    th_gamma = fnpf_timestep::theta_gamma(p);
    breaking(p,0,FA_E0);
    th_gamma = 0.0;
}

// A 406: the state at t^n before the damping of the step: eta and Fifsf with their ghost cells, N and the tendencies of the
// step before, the breaking viscosity. w^n is FA_TWN and the potential of the pass before FA_TXO, which a failed solve
// does not touch
void fnpf_device::th_save()
{
    fnk_host_par G = *H0;
    G.n = int(NS);
    G.a[0] = int(offF[FA_E0]); G.a[1] = int(offF[FA_TSE]);
    run(FNK_copya,G);
    G.a[0] = int(offF[FA_F0]); G.a[1] = int(offF[FA_TSF]);
    run(FNK_copya,G);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 7;
    a[0] = int(offF[FA_TNEO]); a[1] = int(offF[FA_TSN]); a[2] = int(offF[FA_TNFO]); a[3] = int(offF[FA_TSM]);
    run(FNK_th,H);
    a[0] = int(offF[FA_TEKO]); a[1] = int(offF[FA_TSJ]); a[2] = int(offF[FA_TFKO]); a[3] = int(offF[FA_TSK]);
    run(FNK_th,H);

    if(brk)
    {
    a[0] = a[2] = int(offF[FA_VB]); a[1] = a[3] = int(offF[FA_TSV]);
    run(FNK_th,H);
    }

    sv_vbmax = vbmax;
}

void fnpf_device::th_restore()
{
    fnk_host_par G = *H0;
    G.n = int(NS);
    G.a[0] = int(offF[FA_TSE]); G.a[1] = int(offF[FA_E0]);
    run(FNK_copya,G);
    G.a[0] = int(offF[FA_TSF]); G.a[1] = int(offF[FA_F0]);
    run(FNK_copya,G);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 7;
    a[0] = int(offF[FA_TSN]); a[1] = int(offF[FA_TNEO]); a[2] = int(offF[FA_TSM]); a[3] = int(offF[FA_TNFO]);
    run(FNK_th,H);
    a[0] = int(offF[FA_TSJ]); a[1] = int(offF[FA_TEKO]); a[2] = int(offF[FA_TSK]); a[3] = int(offF[FA_TFKO]);
    run(FNK_th,H);
    a[0] = a[2] = int(offF[FA_TWN]); a[1] = a[3] = int(offF[FA_FZ]);
    run(FNK_th,H);

    if(brk)
    {
    a[0] = a[2] = int(offF[FA_TSV]); a[1] = a[3] = int(offF[FA_VB]);
    run(FNK_th,H);

    if(ng1>0)
    {
    G.n = int(ng1);
    G.a[0] = int(offF[FA_VB]); G.a[1] = int(offI[FI_G1]);
    run(FNK_ghosts,G);
    }
    }

    // the potential: that of the pass before
    H.sv = 2;
    a[0] = l0(RMG_DX,FA_X); a[8] = int(offF[FA_TXO]);
    run(FNK_unp,H);

    th_disc(FA_E0,FA_F0);

    vbmax = sv_vbmax;
    th_adv_on = false;
    th_tol = 0.0;
    fail.clear();
}

bool fnpf_device::finite() const
{
    for(long n=0; n<3L*H0->knox; ++n)
    if(!std::isfinite(val(FA_VM,n)))
    return false;

    return true;
}

// fsfdisc of E, F and the sigma metrics with the column data (for fnk_fz and the velocities)
void fnpf_device::th_grid(lexer *p, int E, int F)
{
    th_disc(E,F);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[FA_WL]); a[1] = int(offF[FA_EX]); a[2] = int(offF[FA_EY]); a[3] = int(offF[FA_EXX]); a[4] = int(offF[FA_EYY]);
    a[5] = int(offF[FA_BX]); a[6] = int(offF[FA_BY]); a[7] = int(offF[FA_BXX]); a[8] = int(offF[FA_BYY]);
    a[9] = int(offF[FA_SGZ]); a[10] = int(offF[FA_CS]);
    a[11] = l0(RMG_MC,FA_MC); a[12] = l0(RMG_MCL,FA_MC);
    a[13] = int(offF[FA_TX]); a[14] = int(offF[FA_TY]); a[15] = int(offB[FB_WALL]); a[16] = int(offF[FA_ZB]);
    a[17] = -1;
    run(FNK_col,H);
}

// The Robin problem of a pass on the device (fnpf_theta::robin_solve_mg; N 60 1, 2). fsfdisc of the slices E, F is
// done: the sigma metrics and the column data of the grid of E (fnk_col), the ghost nodes below the bed, the Robin
// rows (fnk_rob: the planes 16 .. 19 of the column data, A/D, B/D), the right-hand side with Fifsf = F in the cross
// terms and B/D at the surface, the solve from the Fi there is (pass 0 with the coarse levels made anew, the
// corrector passes with those of pass 0), then Fs -> FA_F2 and w -> FA_FZ (fnk_unp).
// Returns the change of Fi and Fs of the pass relative to their size; < 0: the solve failed.
double fnpf_device::th_robin(lexer *p, int pass, int E, int F, double beta, double tol)
{
    if(rmg==nullptr)
    return -1.0;

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[FA_WL]); a[1] = int(offF[FA_EX]); a[2] = int(offF[FA_EY]); a[3] = int(offF[FA_EXX]); a[4] = int(offF[FA_EYY]);
    a[5] = int(offF[FA_BX]); a[6] = int(offF[FA_BY]); a[7] = int(offF[FA_BXX]); a[8] = int(offF[FA_BYY]);
    a[9] = int(offF[FA_SGZ]); a[10] = int(offF[FA_CS]);
    a[11] = l0(RMG_MC,FA_MC); a[12] = l0(RMG_MCL,FA_MC);
    a[13] = int(offF[FA_TX]); a[14] = int(offF[FA_TY]); a[15] = int(offB[FB_WALL]); a[16] = int(offF[FA_ZB]);
    a[17] = -1;
    run(FNK_col,H);

    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[FA_BX]); a[2] = int(offF[FA_BY]); a[3] = int(offF[FA_SGZ]);
    a[4] = int(offF[FA_CS]); a[5] = int(offF[FA_BG]); a[6] = int(offF[FA_TX]); a[7] = int(offF[FA_TY]);
    a[8] = int(offB[FB_WALL]); a[9] = int(offF[FA_ZB]); a[10] = -1;
    run(FNK_bedg,H);

    // Fi before the passes of the step, for the change of pass 0
    if(pass==0)
    {
    H.sv = 1;
    a[0] = l0(RMG_DX,FA_X); a[8] = int(offF[FA_TXO]);
    run(FNK_unp,H);
    H.sv = 0;
    }

    {
    const double g = fabs(p->W22);

    H.cdt = g*beta*p->dt*p->dt;
    a[0] = int(offF[FA_TRF]); a[1] = int(offF[FA_TTF]); a[2] = int(offF[FA_TRS]); a[3] = int(offF[FA_SGZ]); a[4] = int(offF[FA_SZW]);
    a[5] = l0(RMG_MC,FA_MC); a[6] = l0(RMG_MCL,FA_MC); a[7] = l0(RMG_ML,FA_ML); a[8] = l0(RMG_MLL,FA_ML);
    a[9] = int(offF[FA_TGA]); a[10] = int(offF[FA_TBD]);
    run(FNK_rob,H);
    }

    a[0] = l0(RMG_DX,FA_X); a[1] = l0(RMG_DB,FA_R); a[2] = int(offF[F]); a[3] = int(offF[FA_BG]); a[4] = int(offF[FA_CS]);
    a[5] = l0(RMG_MC,FA_MC); a[6] = l0(RMG_MCL,FA_MC); a[7] = l0(RMG_ML,FA_ML); a[8] = l0(RMG_MLL,FA_ML);
    a[9] = int(offF[FA_TX]); a[10] = int(offF[FA_TY]); a[11] = int(offB[FB_WALL]); a[12] = int(offF[FA_ZK]);
    a[13] = -1; a[14] = -1; a[15] = -1;
    a[16] = int(offF[FA_TBD]);
    H.svc = bs_ref;
    run(FNK_rhs,H);

    th_tol = tol;
    st_cur = -1;
    const bool good = solve_x(p,pass==0);
    th_tol = 0.0;

    if(!good)
    return -1.0;

    {
    fnk_host_par U = *H0;
    columns(U);
    int *b = U.a;

    b[0] = l0(RMG_DX,FA_X); b[1] = int(offF[FA_TGA]); b[2] = int(offF[FA_TBD]); b[3] = int(offF[FA_SGZ]); b[4] = int(offF[FA_SZW]);
    b[5] = int(offF[FA_F2]); b[6] = int(offF[FA_FZ]); b[7] = int(offF[FA_TCH]); b[8] = int(offF[FA_TXO]); b[9] = int(offF[F]);
    run(FNK_unp,U);

    // the largest values per row
    U.sv = 3;
    U.n = U.knox;
    b[0] = int(offF[FA_TCH]); b[4] = int(offF[FA_TCR]) + U.knox;
    run(FNK_adr,U);
    }

    ghost(FA_F2,FI_GF);

    if(!sync())
    return -1.0;

    double dm=0.0, xm=0.0;
    const long nx = H0->knox;

    for(long i=0; i<nx; ++i)
    {
    dm = MAX(dm,val(FA_TCR,nx+2*i));
    xm = MAX(xm,val(FA_TCR,nx+2*i+1));
    }

    if(th_adv_on)
    th_cs = val(FA_TCR,3*nx);

    th_adv_on = false;

    return dm/MAX(xm,1.0e-20);
}

// The consistency solve after an edit of the surface (breaking, filters): Dirichlet with Fifsf of FA_F0 on the grid
// of th_grid (its column data: no Robin rows), to N 44
bool fnpf_device::th_dirichlet(lexer *p)
{
    if(rmg==nullptr)
    return false;

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[FA_BX]); a[2] = int(offF[FA_BY]); a[3] = int(offF[FA_SGZ]);
    a[4] = int(offF[FA_CS]); a[5] = int(offF[FA_BG]); a[6] = int(offF[FA_TX]); a[7] = int(offF[FA_TY]);
    a[8] = int(offB[FB_WALL]); a[9] = int(offF[FA_ZB]); a[10] = -1;
    run(FNK_bedg,H);

    a[0] = l0(RMG_DX,FA_X); a[1] = l0(RMG_DB,FA_R); a[2] = int(offF[FA_F0]); a[3] = int(offF[FA_BG]); a[4] = int(offF[FA_CS]);
    a[5] = l0(RMG_MC,FA_MC); a[6] = l0(RMG_MCL,FA_MC); a[7] = l0(RMG_ML,FA_ML); a[8] = l0(RMG_MLL,FA_ML);
    a[9] = int(offF[FA_TX]); a[10] = int(offF[FA_TY]); a[11] = int(offB[FB_WALL]); a[12] = int(offF[FA_ZK]);
    a[13] = -1; a[14] = -1; a[15] = -1; a[16] = -1;
    H.svc = bs_ref;
    run(FNK_rhs,H);

    st_cur = -1;
    return solve_x(p,true);
}

void fnpf_device::th_zones(double s, bool rk3)
{
    fnk_host_par H = *H0;
    int *a = H.a;

    H.cdt = s;

    H.n = int(nze);
    H.sv = rk3 ? 2 : (s!=1.0 ? 1 : 0);
    a[0] = int(offF[FA_ZTE]); a[1] = int(offF[FA_ZWE]); a[2] = int(offI[FI_ZE]); a[3] = int(offF[FA_TRE]); a[4] = int(offF[FA_TTE]);
    if(nze>0)
    run(FNK_zmap,H);

    H.n = int(nzf);
    a[0] = int(offF[FA_ZTF]); a[1] = int(offF[FA_ZWF]); a[2] = int(offI[FI_ZF]); a[3] = int(offF[FA_TRF]); a[4] = int(offF[FA_TTF]);
    if(nzf>0)
    run(FNK_zmap,H);

    H.sv = 0;
    a[3] = int(offF[FA_TRG]); a[4] = int(offF[FA_TTG]);
    if(nzf>0)
    run(FNK_zmap,H);
}

void fnpf_device::th_pred_zones()
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.sv = 3;
    a[0] = int(offF[FA_E1]); a[1] = int(offF[FA_TRE]); a[2] = int(offF[FA_TTE]);
    run(FNK_th,H);

    a[0] = int(offF[FA_F1]); a[1] = int(offF[FA_TRG]); a[2] = int(offF[FA_TTG]);
    run(FNK_th,H);

    ghost(FA_E1,FI_GE);
    ghost(FA_F1,FI_GF);
    ghost(FA_TRS,FI_GF);
}

// The Courant number of the pass is known to the host only after the wait of the pass: the kernels decide by it
// (fnk_adv). The sweeps are chosen from that of the pass before with a quarter more, for 1e-4 of the change; no sweeps
// where that is still not above 0.5
void fnpf_device::th_adv(lexer *p)
{
    const int nx = H0->knox;
    const int cm = int(offF[FA_TCR]) + 3*nx;

    {
    fnk_host_par H = *H0;
    int *a = H.a;

    H.sv = 1;
    H.n = nx;
    H.cdt = p->dt;
    a[0] = int(offF[FA_FX]); a[1] = int(offF[FA_FY]); a[2] = int(offF[FA_TX]); a[3] = int(offF[FA_TY]);
    a[4] = int(offF[FA_TCR]);
    run(FNK_adr,H);

    H.sv = 2;
    H.n = 1;
    a[5] = cm;
    run(FNK_adr,H);
    }

    th_adv_on = true;

    const double cs = th_cs<0.0 ? 2.0 : 1.25*th_cs;

    if(!(cs>0.5))
    return;

    const double rho = 0.5*cs/(1.0+0.5*cs);
    int n = int(ceil(log(1.0e-4)/log(rho)));
    n = MIN(MAX(n,4),40);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    H.ca = 0.5;
    H.cdt = 0.5*p->dt;
    a[0] = int(offF[FA_TNEM]); a[1] = int(offF[FA_TNFM]); a[2] = int(offF[FA_TNEP]); a[3] = int(offF[FA_TNFP]);
    a[6] = int(offF[FA_FX]); a[7] = int(offF[FA_FY]); a[8] = cm;
    a[9] = int(offF[FA_TX]); a[10] = int(offF[FA_TY]); a[11] = int(offB[FB_WALL]);

    int y0 = FA_TA0, y1 = FA_TA1;

    H.sv = 1;
    a[4] = int(offF[y1]); a[5] = int(offF[y0]);
    run(FNK_adv,H);

    H.sv = 2;

    for(int m=0; m<n; ++m)
    {
    a[4] = int(offF[y0]); a[5] = int(offF[y1]);
    run(FNK_adv,H);
    std::swap(y0,y1);
    }

    H.sv = 3;
    a[4] = int(offF[y0]); a[5] = int(offF[y1]);
    run(FNK_adv,H);
}
