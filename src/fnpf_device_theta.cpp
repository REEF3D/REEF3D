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
#include"reefmg_device.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include<cstdlib>
#include<cmath>

// A 310 5 (theta-Robin) on a device: the parts of fnpf_theta::step that the device does (fnpf_theta::device_step is
// the step). The sums of the slices are fnk_th; the tendencies, fsfdisc, the zones, the ghost cells, the breaking and
// the damping are the kernels of the RK3 stages. With N 60 3 the Robin problem of every pass is built and solved on
// the host from the slices of the device.
//
// The slices: FA_E0, FA_F0 eta and Fifsf of the time level; FA_EN en; FA_E1, FA_F1 the predicted state erk1, frk1;
// FA_E2 erk2, FA_F2 fnew; FA_FZ w^n at the start of the step, wnew after a solve; FA_KE, FA_KF the tendencies.

// gamma of the breaking by eta > gamma h (fnfp_breaking_baquet_wd)
static double fnpf_theta_gamma()
{
    static const double g = getenv("REEF3D_FNPF_THETA_GAMMA") ? atof(getenv("REEF3D_FNPF_THETA_GAMMA")) : 0.36;

    return g;
}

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

// kfsfbc and dfsfbc with eta of the slice E, Fx, Ex of the last fsfdisc and Fz
void fnpf_device::th_tend(int E)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[FA_FX]); a[1] = int(offF[FA_FY]); a[2] = int(offF[FA_EX]); a[3] = int(offF[FA_EY]);
    a[4] = int(offF[FA_FZ]); a[5] = int(offF[E]); a[6] = int(offF[FA_KE]); a[7] = int(offF[FA_KF]);
    a[8] = -1;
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

    th_gamma = fnpf_theta_gamma();
    breaking(p,0,FA_E0);
    th_gamma = 0.0;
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
