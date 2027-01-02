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

#include"iowave.h"
#include"lexer.h"
#include"fdm2D.h"
#include"fdm_nhf.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"nhflow_rankprof.h"
#include<cmath>

//  B 95: step-size consistent relaxation zones (SFLOW and NHFLOW, B 98 2).
//
//  The relaxation zones act in every RK stage: U = (1-r) U_target + r U.  Without B 95 the
//  targets are taken once per step at its start and r does not depend on dt, so the generated
//  wave depends on the number of steps per wave period (and lags the stage outputs by up to dt).
//  With B 95 the momentum stage calls wavegen_*_stage before the stage: the targets at the time
//  of the stage output (RK3: t+dt, t+dt/2, t+dt; RK2: t+dt, t+dt) and the relaxation factors
//  r^(dt/dt_ref) of the generation and beach zones, dt_ref = B 95 (> 0) or, with B 95 -1, the
//  step of the finest level (dt/2^G1 with mesh refinement subcycling G 7 1, else dt).  Over a
//  fixed time the zones then relax by the same amount whatever the step.
//
//  FNPF (RK3 A 310 3 and RK4 A 310 4; theta-Robin A 310 5 has its own zones, A 303): wavegen_stage_fnpf, the
//  targets at t+dt, t+dt/2, t+dt (RK3) and t+dt/2, t+dt/2, t+dt, t+dt (RK4).  The weight w is the share of
//  the relaxation of a step that the stage carries: 1 in RK3.  In RK4 only the relaxation of the new state
//  enters the state (the three before act on the stage values), where the three stages of RK3 relax it by
//  r/3 + r^2/2 + r^3/6 = 1 - (11/6)(1-r) + ..: RK4 relaxes with r^(11 c/6), c the node of the stage output
//  (1/2, 1/2, 1, 1), so its zones are as strong per time as those of RK3, with and without B 95.

void iowave::relax_stage_factor(lexer *p, double w)
{
    double f = w;

    if(p->B95!=0.0)
    {
    double dtref = p->B95;
    if(p->B95<0.0)
    dtref = (p->G7==1 && p->G1>0) ? p->dt/double(1<<p->G1) : p->dt;

    f *= p->dt/(dtref>1.0e-20 ? dtref : 1.0e-20);
    }

    if(relax4_wg0==nullptr)
    {
        relax4_wg0 = new slice4(p);
        relax4_nb0 = new slice4(p);
        SLICEBASELOOP
        {
        (*relax4_wg0)(i,j) = relax4_wg(i,j);
        (*relax4_nb0)(i,j) = relax4_nb(i,j);
        }
        relax_fac = 1.0;
    }

    if(f==relax_fac)
    return;

    relax_fac = f;
    SLICEBASELOOP
    {
    const double rw = (*relax4_wg0)(i,j), rb = (*relax4_nb0)(i,j);
    relax4_wg(i,j) = (rw>0.0 && rw<1.0) ? pow(rw,f) : rw;
    relax4_nb(i,j) = (rb>0.0 && rb<1.0) ? pow(rb,f) : rb;
    }
}

//  The weight of the zones on the velocities of a column (U_relax, V_relax), 1 outside
bool iowave::relax_weight(lexer *p, slice &r)
{
    if(relax_lowpass())
    return false;

    SLICEBASELOOP
    r(i,j) = 1.0;

    SLICELOOP4
    {
        if(p->B98==2 && u_switch==1 && p->wet[IJ]==1 && p->deep[IJ]==1 && distgen(p)<1.0e20)
        r(i,j) = relax4_wg(i,j);

        if((p->B99==1 || p->B99==2 || beach_relax==1) && distbeach(p)<1.0e20)
        r(i,j) *= relax4_nb(i,j);
    }

    return true;
}

//  The semi-implicit SFLOW step (A 210 11/12/13) relaxes once per step, over many steps of the explicit one: without B 95
//  the beach takes its weights to the power f (sflow_momentum_SI::beach_factor), the generation zone keeps them
void iowave::beach_step(lexer *p, double f)
{
    if((p->B95!=0.0 && p->B98==2) || f==beach_fac)
    return;

    if(relax4_wg0==nullptr)
    {
        relax4_wg0 = new slice4(p);
        relax4_nb0 = new slice4(p);
        SLICEBASELOOP
        {
        (*relax4_wg0)(i,j) = relax4_wg(i,j);
        (*relax4_nb0)(i,j) = relax4_nb(i,j);
        }
    }

    beach_fac = f;
    SLICEBASELOOP
    {
    const double rb = (*relax4_nb0)(i,j);
    relax4_nb(i,j) = (rb>0.0 && rb<1.0) ? pow(rb,f) : rb;
    }
}

void iowave::wavegen_stage_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double t)
{
    if(p->B95==0.0 || p->B98!=2)
    return;

    relax_stage_factor(p);

    // the relaxation precalc of wavegen_precalc_nhflow at time t (it takes the time from simtime)
    const double ts = p->simtime;
    p->simtime = t;

    starttime=pgc->timer();

    if(p->B89==0)
    nhflow_precalc_relax(p,d,pgc);

    if(p->B89==1)
    {
    nhflow_wavegen_precalc_decomp_time(p,pgc);
    nhflow_wavegen_precalc_decomp_relax(p,d,pgc);
    }

    const double tw = pgc->timer()-starttime;
    p->wavecalctime+=tw;
    nhflow_rankprof::t[nhflow_rankprof::stage] += tw;

    p->wavetime = t;
    p->simtime = ts;

    nhf_stage_done = true;
}

void iowave::wavegen_2D_stage(lexer *p, fdm2D *b, ghostcell *pgc, double t)
{
    if(p->B95==0.0 || p->B98!=2)
    return;

    relax_stage_factor(p);

    const double ts = p->simtime;
    p->simtime = t;
    const double ts0 = pgc->timer();
    wavegen_2D_precalc(p,b,pgc);
    nhflow_rankprof::t[nhflow_rankprof::stage] += pgc->timer()-ts0;
    p->wavetime = t;
    p->simtime = ts;
}

void iowave::wavegen_stage_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, double t, double w)
{
    // the zones of the stage: RK3 without B 95 keeps its factors (w = 1, nothing is touched)
    if(p->B95!=0.0 || w!=1.0 || relax4_wg0!=nullptr)
    relax_stage_factor(p,w);

    if(p->B95==0.0 || p->B98!=2)
    return;

    // the targets are those of this time already (RK4: two stages at t+dt/2, two at t+dt)
    if(stage_count==p->count && stage_time==t)
    {
    p->wavetime = t;
    return;
    }
    stage_count = p->count;
    stage_time = t;

    // the relaxation precalc of wavegen_precalc_fnpf at time t (it takes the time from simtime)
    const double ts = p->simtime;
    p->simtime = t;

    starttime=pgc->timer();

    if(p->B89==0 && relax_gen)
    fnpf_precalc_relax(p,pgc);

    if(p->B89==1)
    {
    wavegen_precalc_decomp_time_fnpf(p,pgc);
    wavegen_precalc_decomp_relax_fnpf(p,pgc);
    }

    p->wavecalctime+=pgc->timer()-starttime;

    p->wavetime = t;
    p->simtime = ts;
}
