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
Authors: Tobias Martin, Hans Bihs
--------------------------------------------------------------------*/

#include"6DOF_obj.h"
#include"6DOF_obj_nhflow.h"
#include"6DOF_obj_cfd.h"
#include"6DOF_obj_2D.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"6DOF_motionext.h"
#include"6DOF_prof.h"
#include"pic.h"

void sixdof_obj_cfd::solve_eqmotion_cfd(lexer *p, fdm *a, ghostcell *pgc, int iter, bool finalize)
{
    sixdof_prof::scope ps_(sixdof_prof::motion);
    externalForces_cfd(p, a, pgc, alpha[iter], finalize);
    
    // X 198: the fluid loads of the stage from the fitted velocity of the hull region
    if(p->X198>0)
    momentum_loads(p,iter);
    
    // the time of the loads of this stage, the state it starts from (p->simtime is the start of the
    // step), for the stabilised coupling X 197 (cfd_added_mass).  SSP-RK2: t, t+dt; SSP-RK3: t, t+dt,
    // t+dt/2; low-storage RK3: t, t+8/15 dt, t+2/3 dt; N 40 6: t, t+dt/2; N 40 5: t
    {
        double c = 0.0;
        
        if(p->N40==2 || p->N40==12 || p->N40==22)
        c = (iter==0) ? 0.0 : 1.0;
        
        if(p->N40==3 || p->N40==13 || p->N40==23 || p->N40==33)
        c = (iter==0) ? 0.0 : (iter==1 ? 1.0 : 0.5);
        
        if(p->N40==4 || p->N40==14 || p->N40==24 || p->N40==44)
        c = (iter==0) ? 0.0 : (iter==1 ? 8.0/15.0 : 2.0/3.0);
        
        if(p->N40==6)
        c = (iter==0) ? 0.0 : 0.5;
        
        am_tnow_ = p->simtime + c*p->dt;
        am_iter_ = iter;
    }
    
    // load models (ship module) sample the CFD velocity
    sixdof_fluid_cfd fluid(p,a,pgc);
    pfluid = &fluid;
    
    update_forces(p);
    
    pfluid = nullptr;
    
    if(p->N40==2 || p->N40==12 || p->N40==22)
    rk2(p,pgc,iter);
    
    if(p->N40==3 || p->N40==13 || p->N40==23 || p->N40==33)
    rk3(p,pgc,iter);
   
    // low-storage RK3: FCLS3 (4, 24), RKLS3_df (14, also N40=13 with X10>0), RKLS3 (44)
    if(p->N40==4 || p->N40==14 || p->N40==24 || p->N40==44)
    rkls3(p,pgc,iter);
    
    // the one-step scheme with two projections: position Verlet, stage 0 the half step (the loads
    // of time n), stage 1 the full step (the loads of the half step)
    if(p->N40==6)
    rkmid(p,pgc,iter);
    
    // the one-step scheme: one semi-implicit Euler step (the momenta with the loads of time n, the
    // pose with the new momenta)
    if(p->N40==5)
    {
    // (PIC with a time step that changes: the momenta over p->dt, the pose over the time step of the positions)
    const double dtv = p->dt;
    const double dtx = pic::dtposition>0.0 ? pic::dtposition : dtv;
    
    p->dt = dtx;
    motion_stage_begin(p,1.0);
    p->dt = dtv;
    
    get_trans(p,pgc);    
    get_rot(p);
    
    // the first step of a run from rest: there is no pressure yet (the loads are the weight alone),
    // the free DOFs would fall for a step and the fluid answer with a pressure pulse; they keep
    // their momenta, the prescribed DOFs (X 11 2) move
    if(p->count<=1 && p->I40==0)
    {
    rb.dp.setZero();
    rb.dh.setZero();
    }
    
    if(p->X51>0.0)
    bed_friction(p,rb.p,p->dt);
    
    rb.step_symplectic(p->dt,dtx);
    
    motion_stage_end(p);
    }
}

void sixdof_obj_nhflow::solve_eqmotion_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, bool finalize)
{
    sixdof_prof::scope ps_(sixdof_prof::motion);
    externalForces_nhflow(p, d, pgc, alpha[iter], finalize);
    
    // power take-off (X 500): load of the stage, as in FNPF
    if(pto_on_)
    pto_forces(p,pgc,iter);

    // load models (ship module) sample the NHFLOW velocity
    sixdof_fluid_nhflow fluid(p,d,pgc);
    pfluid = &fluid;
    
    update_forces(p);
    
    pfluid = nullptr;
    
    // membranes (X 330) attached to the body: added-mass stabilisation of the partitioned coupling
    if(p->X330>0)
    membrane_stabilisation(p,iter);
    
    // the hull as a sharp thin body (X 15 8) or a solid with cut faces (X 15 10): added-mass stabilisation of the
    // partitioned coupling
    if((p->X15==8 || p->X15==10) && d->hullbody!=nullptr)
    hull_stabilisation(p,iter);
    
    // direct forcing with the body in the projection (X 15 11): the added mass of the hull on the grid on both sides
    if(p->X15==11 && p->X16==0)
    fraction_stabilisation(p);
    
    // porous floating body: linearly implicit drag
    if(p->X16==1)
    porous_damping_nhflow(p,iter);
    
    // the semi-implicit NHFLOW (A 510 11/12/13, nhflow_momentum_SI::fb_step): one step per time step at its start, the
    // semi-implicit Euler step of the CFD one-step scheme (N 40 5): the momenta with the loads of t^n, the pose with
    // the new momenta, which the fluid sees over the step
    if(p->A534==1)
    {
    motion_stage_begin(p,1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.step_symplectic(p->dt,p->dt);
    
    motion_stage_end(p);
    return;
    }
    
    if(p->A510==2)
    rk2(p,pgc,iter);
    
    if(p->A510==3)
    rk3(p,pgc,iter);
}

void sixdof_obj_2D::solve_eqmotion_sflow(lexer *p, ghostcell *pgc, int iter, bool finalize)
{
    update_forces(p);
    
    if(p->A210==2)
    rk2(p,pgc,iter);
    
    if(p->A210==3)
    rk3(p,pgc,iter);
}

void sixdof_obj_nhflow::solve_eqmotion_oneway_nhflow(lexer *p, ghostcell *pgc, int iter, bool finalize)
{
    sixdof_prof::scope ps_(sixdof_prof::motion);
    // the semi-implicit NHFLOW (A 510 11/12/13): one step to t^{n+1} per time step
    if(p->A534==1)
    {
    solve_eqmotion_oneway_onestep(p,pgc,finalize);
    return;
    }
    
    if(p->A510==2)
    rk2(p,pgc,iter);
    
    if(p->A510==3)
    rk3(p,pgc,iter);       
}

void sixdof_obj_2D::solve_eqmotion_oneway_sflow(lexer *p, ghostcell *pgc, int iter, bool finalize)
{
    if(p->A210==2)
    rk2(p,pgc,iter);
    
    if(p->A210==3)
    rk3(p,pgc,iter);       
}
    
void sixdof_obj::rk2(lexer *p, ghostcell *pgc, int iter)
{   
    // SSP-RK2: both stages end at t+dt
    motion_stage_begin(p,1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.stage_rk2(iter,p->dt);
    
    motion_stage_end(p);
}

// X 51: a body that slides on its foundation (a caisson on a rubble mound; heave, roll and pitch fixed, X 11):
// Coulomb friction with the coefficient X 51.  The normal force is the weight less the vertical loads of the
// fluid (and of the moorings) of the stage, so that the uplift below the body takes part in it where the
// foundation is porous (B 270 ff., pressure below the body); a body that is lifted has no friction.
// Implicit over the stage: the body stays at rest as long as the friction can hold it.  With an added mass
// on both sides of the equation of motion (X 197, X 14 11) the friction moves the added mass as well: a share
// bed_share_ of it reaches the momentum of the body.
void sixdof_obj::bed_friction(lexer *p, const Eigen::Vector3d &pb, double dtau)
{
    const Eigen::Vector3d dp0 = rb.dp;
    
    rb.friction_impulse(pb,dtau,p->X51*bed_normal_*bed_share_);
    
    // the acceleration of the lagged added mass
    if(Mass_fb>0.0)
    am_prev_.head<3>() += (rb.dp - dp0)/Mass_fb;
}

void sixdof_obj::rk3(lexer *p, ghostcell *pgc, int iter)
{   
    // SSP-RK3 (Shu-Osher): the stages end at t+dt, t+dt/2, t+dt
    motion_stage_begin(p, iter==1 ? 0.5 : 1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    if(p->X51>0.0)
    {
        const double b[3] = {1.0,0.25,2.0/3.0};
        const Eigen::Vector3d pb = (iter==0) ? rb.p : Eigen::Vector3d((1.0-b[iter])*rb.pk + b[iter]*rb.p);
        bed_friction(p,pb,b[iter]*p->dt);
    }
    
    rb.stage_rk3(iter,p->dt);
    
    motion_stage_end(p);
}

// The body with the one-step scheme with two projections (CFD N 40 6): position Verlet
// (Stoermer-Verlet, second order, symplectic: a floating body in heave keeps its energy).
//   iter 0, the half step: the pose from n to n+1/2 with the momenta of n, the momenta to n+1/2
//           with the loads of p(n) (the velocity the half step forces)
//   iter 1, the full step: the momenta from n to n+1 with the loads of p(n+1/2), the pose from
//           n+1/2 to n+1 with the momenta of n+1
// Prescribed motions (sixdof_motionext) act on the derivatives as in the stages: get_trans and
// get_rot again after the momenta, so the pose takes the prescribed velocity.
void sixdof_obj::rkmid(lexer *p, ghostcell *pgc, int iter)
{
    const double dt = p->dt;
    
    // the half step ends at t+dt/2, the full step at t+dt
    motion_stage_begin(p, iter==0 ? 0.5 : 1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    if(iter==0)
    {
        rb.pk = rb.p;
        rb.ck = rb.c;
        rb.hk = rb.h;
        rb.ek = rb.e;
        
        rb.c = rb.ck + 0.5*dt*rb.dc;
        rb.e = (rb.ek + 0.5*dt*rb.de).normalized();
        
        rb.p = rb.pk + 0.5*dt*rb.dp;
        rb.h = rb.hk + 0.5*dt*rb.dh;
        
        motion_stage_end(p);
        return;
    }
    
    rb.p = rb.pk + dt*rb.dp;
    rb.h = rb.hk + dt*rb.dh;
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.c = rb.c + 0.5*dt*rb.dc;
    rb.e = (rb.e + 0.5*dt*rb.de).normalized();
    
    motion_stage_end(p);
}

void sixdof_obj::rkls3(lexer *p, ghostcell *pgc, int iter)
{
    // low-storage RK3 (Williamson): the stages end at t+8/15 dt, t+2/3 dt, t+dt
    motion_stage_begin(p, iter==0 ? 8.0/15.0 : (iter==1 ? 2.0/3.0 : 1.0));
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.stage_rkls3(iter,gamma[iter],zeta[iter],p->dt);
    
    motion_stage_end(p);
}

void sixdof_obj::solve_eqmotion_oneway_onestep(lexer *p, ghostcell *pgc, bool finalize)
{
    // one step to t+dt (the SFLOW semi-implicit step sflow_momentum_SI, the ship waves X 10 3)
    motion_stage_begin(p,1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.step_onestep(p->dt);
    
    motion_stage_end(p);
}

void sixdof_obj::rk4(lexer *p, ghostcell *pgc, int iter)
{
    // classical RK4, stage-synchronous with fnpf_RK4: the stages end at t+dt/2, t+dt/2, t+dt, t+dt
    motion_stage_begin(p, iter<2 ? 0.5 : 1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.stage_rk4(iter,p->dt);
    
    motion_stage_end(p);
}

// Prescribed motion from a file (X 240 1, X 240 11): the velocity and the pose of the body at the time the stage
// of its integrator ends, the time of the fluid state that sees the body next.  The body moves before the fluid
// stage (CFD, NHFLOW, SFLOW: the forcing of the stage; FNPF: the body boundary of the next Laplace solve).
// The velocity of the file interval at p->simtime, the start of the step, in every stage was a step function
// in time and the same target for stages that end at different times.  Other motions ignore the time.
// The translations, and the orientation of a body without free rotation, are taken from the file after the
// stage (6DOF_motionext_table.cpp).
void sixdof_obj::motion_stage_begin(lexer *p, double cend)
{
    if(pmotion!=nullptr)
    pmotion->stage_begin(p, p->simtime + cend*p->dt, rb.c, rb.e, rb.twoD);
}

void sixdof_obj::motion_stage_end(lexer *p)
{
    if(pmotion!=nullptr)
    pmotion->stage_position(p,rb.c,rb.e);
}

