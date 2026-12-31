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
#include<sstream>
#include"6DOF_prof.h"
#include"pic.h"
#include"net_interface.h"
#include<stdexcept>
#include<vector>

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
    
    // nor is there an acceleration for the added mass of the next step (X 14 11, X 197).  The one of the weight alone
    // was kept: a box released 10 mm above its rest had 3.4 times the velocity after its first step
    am_prev_.setZero();
    acc_.setZero();
    am_h_ = am_history();
    }
    
    if(p->X51>0.0)
    bed_friction(p,rb.p,p->dt);
    
    rb.step_symplectic(p->dt,dtx);
    
    motion_stage_end(p);
    }
}

// the resultant of the loads of the stage on the body, with the added masses
void sixdof_obj_nhflow::stage_loads(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter)
{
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
    
    // source hull with the loads from outside its band (NHF_LOAD_D, force_calc_stl): the mass of the water layer between
    // hull and sample points on both sides, (M + G) a = F + G a_prev (F holds -G a_prev). Used by the free Wigley runs in head waves, 3-4 Dec 2026
    //
    // NHF_AM (5 Dec 2026): a given added mass Av beside the layer, (M + G + Av) a = F + (G + Av) a_prev. Why: the loads
    // hold the reaction of the water to the acceleration of the last stage, F = F_rest - A a_prev (A the added mass of the
    // hull), so the deviation from a = F_rest/(M + A) changes by -(A - G - Av)/(M + G + Av) from stage to stage and grows
    // for A > M + 2 (G + Av): the alternating mode of the explicit coupling (as X 15 11, 6DOF_obj_nhflow_addedmass.cpp).
    // With the slip wall inside the projection (NHF_SRC_WALL=5) the water answers with its whole added mass within the
    // stage: DTMB 5512 in heave, A = 1.27 M, loads at the hull surface: load and acceleration swing from stage to stage,
    // growth 1.61 a step (jobs 1850092, 1850101; NHF_SRC_WALL=4 answers with about half of it and stays stable). Av is
    // on both sides: no change where the acceleration is smooth, a lag (A - G - Av)/(M + G + Av) (a - a_prev) otherwise.
    //      NHF_AM = c                  Av = c (mass, inertia) of the body
    //      NHF_AM = "a1,a2,..,a6"      the diagonal of Av [kg, kg m2], axes of the tank, moments about the centre of gravity
    static double amv[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    static int amn = -1;

    if(amn<0)
    {
        amn = 0;

        if(getenv("NHF_AM")!=nullptr)
        {
            std::stringstream ss(getenv("NHF_AM"));
            std::string tok;

            while(std::getline(ss,tok,',') && amn<6)
            amv[amn++] = atof(tok.c_str());

            if(amn!=1 && amn!=6)
            amn = 0;

            if(p->mpirank==0 && amn==1)
            cout<<"NHF_AM: added mass of "<<amv[0]<<" times the mass and the inertia of the body on both sides of the equation of motion"<<endl;

            if(p->mpirank==0 && amn==6)
            cout<<"NHF_AM: added mass "<<amv[0]<<" "<<amv[1]<<" "<<amv[2]<<" kg, "<<amv[3]<<" "<<amv[4]<<" "<<amv[5]<<" kg m2 on both sides of the equation of motion"<<endl;
        }
    }

    if(p->X15!=11 && amn>0)
    {
        Eigen::Matrix<double,6,6> Av = Eigen::Matrix<double,6,6>::Zero();

        if(amn==1)
        {
            Av.block<3,3>(0,0) = amv[0]*Mass_fb*Eigen::Matrix3d::Identity();
            Av.block<3,3>(3,3) = amv[0]*(R_*I_*R_.transpose());
        }

        else
        for(int q=0; q<6; ++q)
        Av(q,q) = amv[q];

        if(layer_load_)
        Av += Gdf_;

        lagged_added_mass(p,Av);
    }

    else if(p->X15!=11 && layer_load_)
    lagged_added_mass(p,Gdf_);
    
    // porous floating body: linearly implicit drag
    if(p->X16==1)
    porous_damping_nhflow(p,iter);
}

// the semi-implicit NHFLOW (A 510 11/12/13, nhflow_momentum_SI::fb_step): one step per time step at its start, the
// semi-implicit Euler step of the CFD one-step scheme (N 40 5): the momenta with the loads of t^n, the pose with
// the new momenta, which the fluid sees over the step
void sixdof_obj_nhflow::onestep(lexer *p, ghostcell *pgc)
{
    motion_stage_begin(p,1.0);
    
    get_trans(p,pgc);    
    get_rot(p);
    
    rb.step_symplectic(p->dt,p->dt);
    
    motion_stage_end(p);
}

// The one-step scheme with nets (X 320): the loads of the nets are those of the end of the step, with the body where the
// step takes it, F = F_net(x(F)). With the loads of the step before, the net follows the body and the body the net, each a
// step late: a spring k with a lag dt has the damping -k dt.
// Iteration with the secants of the step (interface quasi-Newton, IQN-ILS): the step of the body with the load G, the
// net with the supports there, the residual R = F - G. The water of the net (t^n) and all other loads stay.
void sixdof_obj_nhflow::net_onestep(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter)
{
    typedef Eigen::Matrix<double,6,1> Vec6;
    
    const sixdof_rigidbody rb0 = rb;
    const Vec6 am0 = am_prev_, acc0 = acc_;
    const am_history amh0 = am_h_;
    
    Vec6 G = Vec6::Zero(), X;
    X << Xext,Yext,Zext,Kext,Mext,Next;
    
    NETLOOP
    G += (Vec6()<<Xne[n],Yne[n],Zne[n],Kne[n],Mne[n],Nne[n]).finished();
    
    // all loads without the nets
    X -= G;
    
    // moments over the radius of gyration, forces and moments in one norm
    Vec6 w = Vec6::Ones();
    const double rg = Mass_fb>0.0 ? sqrt(I_.trace()/(3.0*Mass_fb)) : 0.0;
    
    if(rg>1.0e-10)
    w.tail<3>().setConstant(1.0/rg);
    
    const int maxiter = 40, depth = 8;
    std::vector<Vec6> dR, dF;
    Vec6 F, R, Rl, Fl, Ggood = G;
    double res = 0.0, tol = 0.0;
    bool ok = false, any = false;
    
    pnetinter->joint_begin(p,pgc,c_,quatRotMat);
    
    for(int q=0; q<maxiter && !ok; ++q)
    {
        rb = rb0;
        am_prev_ = am0;
        acc_ = acc0;
        am_h_ = amh0;
        
        const Vec6 E = X + G;
        Xext = E(0);
        Yext = E(1);
        Zext = E(2);
        Kext = E(3);
        Mext = E(4);
        Next = E(5);
        
        stage_loads(p,d,pgc,iter);
        onestep(p,pgc);
        rb.quat_matrices();
        
        // a load far off can throw the supports so far that the net has no solution: back towards the last one that had
        try
        {
        F = pnetinter->joint_trial(p,rb.c,rb.R);
        }
        
        catch(const std::runtime_error&)
        {
        if(!any || q==maxiter-1)
        throw;
        
        G = 0.5*(G + Ggood);
        continue;
        }
        
        any = true;
        Ggood = G;
        R = w.cwiseProduct(F - G);
        res = R.norm();
        tol = 1.0e-4*MAX(w.cwiseProduct(F).norm(), 0.0981*Mass_fb);
        ok = res<=tol;
        
        if(ok || q==maxiter-1)
        break;
        
        if(q>0)
        {
            dR.insert(dR.begin(),R - Rl);
            dF.insert(dF.begin(),F - Fl);
            
            if(int(dR.size())>depth)
            {
            dR.pop_back();
            dF.pop_back();
            }
        }
        
        Rl = R;
        Fl = F;
        G = F;
        
        if(!dR.empty())
        {
            // the newest secants first, without those that add nothing
            Eigen::MatrixXd V(6,dR.size()), W(6,dR.size());
            int m = 0;
            
            for(size_t k=0; k<dR.size() && m<6; ++k)
            {
            Vec6 v = dR[k];
            
                for(int l=0; l<m; ++l)
                v -= V.col(l).dot(v)*V.col(l);
            
                if(v.norm()<=1.0e-6*dR[k].norm() || v.norm()<=0.0)
                continue;
            
            // W: the secant of F that belongs to the orthogonal direction
            Vec6 f = dF[k];
            
                for(int l=0; l<m; ++l)
                f -= V.col(l).dot(dR[k])*W.col(l);
            
            const double nv = v.norm();
            V.col(m) = v/nv;
            W.col(m) = f/nv;
            ++m;
            }
            
            for(int l=0; l<m; ++l)
            G -= V.col(l).dot(R)*W.col(l);
        }
    }
    
    pnetinter->joint_finish(p,Xne,Yne,Zne,Kne,Mne,Nne);
    
    if(!ok && p->mpirank==0)
    cout<<"6DOF body "<<n6DOF<<": net and body not converged within the step, residual "<<res<<" N, limit "<<tol<<" N"<<endl;
}

void sixdof_obj_nhflow::solve_eqmotion_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, bool finalize)
{
    sixdof_prof::scope ps_(sixdof_prof::motion);
    // the one-step scheme (A 534 1) with nets (X 320): net and body together (net_onestep), here the loads of the last step
    const bool joint = finalize && p->A534==1 && p->X320>0 && pload.empty();
    
    // Test hooks (3 Dec 2026, Cases/WIGLEY/mk_free.py), no effect unless set:
    // NHF_HOLD = t [s]: the free degrees of freedom (X 11 1) are held until the time t (the hull at rest while its flow is
    // built up) and free from then on.
    // NHF_TEST_LOAD = "t0,Fz,My[,t1]": from the time t0 (to t1, if given) a constant vertical force Fz [N] and a moment
    // My [N m] about the y axis through the centre of gravity (axes of the tank) act on the body beside the loads of the
    // water: the step response of the free hull (decay test with a known load).
    static const double thold = getenv("NHF_HOLD")!=nullptr ? atof(getenv("NHF_HOLD")) : 0.0;
    static double tload[4] = {-1.0,0.0,0.0,1.0e20};
    static bool tload_read = false;

    if(!tload_read)
    {
        tload_read = true;

        if(getenv("NHF_TEST_LOAD")!=nullptr)
        {
            std::stringstream ss(getenv("NHF_TEST_LOAD"));
            std::string tok;
            int nt = 0;

            while(std::getline(ss,tok,',') && nt<4)
            tload[nt++] = atof(tok.c_str());

            if(nt<3)
            tload[0] = -1.0;
        }

        if(p->mpirank==0 && thold>0.0)
        cout<<"NHF_HOLD: the free degrees of freedom are held until "<<thold<<" s"<<endl;

        if(p->mpirank==0 && tload[0]>=0.0)
        cout<<"NHF_TEST_LOAD: from "<<tload[0]<<" s to "<<tload[3]<<" s the force F_z = "<<tload[1]<<" N and the moment M_y = "<<tload[2]<<" N m act on the body"<<endl;
    }

    if(thold>0.0 && n6DOF==0)
    {
        const int x11[6] = {p->X11_u,p->X11_v,p->X11_w,p->X11_p,p->X11_q,p->X11_r};

        for(int n=0; n<6; ++n)
        if(x11[n]==1)
        rb.dof[n] = (p->simtime<thold) ? 0 : 1;
    }

    externalForces_nhflow(p, d, pgc, alpha[iter], finalize && !joint);
    
    if(tload[0]>=0.0 && n6DOF==0 && p->simtime>=tload[0] && p->simtime<tload[3])
    {
        Ze += tload[1];
        Me += tload[2];
    }

    // power take-off (X 500): load of the stage, as in FNPF
    if(pto_on_)
    pto_forces(p,pgc,iter);
    
    if(joint)
    {
    net_onestep(p,d,pgc,iter);
    return;
    }

    stage_loads(p,d,pgc,iter);
    
    if(p->A534==1)
    {
    onestep(p,pgc);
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

