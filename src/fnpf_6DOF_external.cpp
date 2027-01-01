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

// FNPF bodies driven by an external solver (6DOF_external.h; REEF3D::CORAL with fluid_body in
// coral.txt). The loads (psi_0, Bernoulli) and the added mass (unit-mode solves) are computed as for the
// 6DOF kernel; instead of the body RK stage they go to the external solver, which returns the pose and
// velocity at the time of the next stage:
//
//   RK3 (A 310 3, TVD): stage nodes 0, 1, 1/2, the stages produce the bodies at 1, 1/2, 1
//   RK4 (A 310 4):      stage nodes 0, 1/2, 1/2, 1, the stages produce the bodies at 1/2, 1/2, 1, 1
//
// First stage: the loads of the state at t^n (and the added mass) go to the external solver. Without
// its predictor it steps to t^n + dt at once. With the predictor (default) the next stage gets a
// predicted pose; its loads go over as provisional and the external solver steps then, interpolating
// the loads over the step. All later stages take the external solver's motion within the step.
// Mesh refinement (G 1): the loads and the added mass of all grids (forces_amr), as above. With
// subcycling (G 7 1) every finest step is an external step: its first stage commits the loads of its
// start (the first finest step those of level 0) with the added mass of the level-0 step, with the
// predictor its second stage hands over the provisional loads of its patches and the external solver
// steps; level 0 and the levels in between move their copies of the bodies on poses the external
// solver predicts (ext_predict_copy).
// One-way bodies (fluid_body ... one_way) keep the 6DOF kernel's motion (fixed with X 11 0, or prescribed),
// only their loads of the first stage go to the external solver, which then steps after the fluid step.
// The PTO (X 500) and the mooring (X 310) of the two-way bodies are not used: they belong to the
// external model. X 11 selects the unit-mode solves of the added mass: the free DOFs there must contain every
// DOF the external joints let the body move in.

#include"fnpf_6DOF.h"
#include"6DOF_obj_fnpf.h"
#include"6DOF_external.h"
#include"fnpf_amr.h"
#include"fnpf_prof.h"
#include"lexer.h"
#include"ghostcell.h"

void fnpf_6DOF::ext_connect(lexer *p, ghostcell *pgc)
{
    ext_checked = true;
    
    sixdof_external *e = sixdof_external::instance();
    
    if(e==nullptr)
    return;
    
    int ndriven = 0;
    
    for(int nb=0; nb<nbody; ++nb)
    if(e->drives(nb))
    ++ndriven;
    
    if(ndriven==0)
    return;
    
    if(p->A310==5)
    {
        if(p->mpirank==0)
        cout<<"6DOF FNPF: externally driven bodies (fluid_body) not with theta-Robin (A 310 5)"<<endl;
        
        pgc->final(true);
        exit(1);
    }
    
    if(ndriven<nbody)
    {
        if(p->mpirank==0)
        cout<<"6DOF FNPF: "<<ndriven<<" of "<<nbody<<" bodies are driven externally (fluid_body), all or none must be"<<endl;
        
        pgc->final(true);
        exit(1);
    }
    
    pext = e;
    
    ext_twoway = false;
    
    for(int nb=0; nb<nbody; ++nb)
    if(!pext->one_way(nb))
    ext_twoway = true;
    
    bool anyfixed = false;
    
    for(int nb=0; nb<nbody; ++nb)
    {
        double m;
        Eigen::Vector3d cg;
        Eigen::Matrix3d R, I;
        
        fb_obj[nb]->external_properties(m,cg,R,I);
        pext->connect(nb,m,cg,R,I);
        
        // distributed loads along a member of the external model
        Eigen::Vector3d a, e;
        double L;
        int ns;
        
        if(pext->strips(nb,a,e,L,ns))
        fb_obj[nb]->external_strips_set(a,e,L,ns);
        
        for(int n=0; n<6; ++n)
        if(!pext->one_way(nb) && fb_obj[nb]->dof_fixed_fnpf(p,n) && !(p->j_dir==0 && (n==1 || n==3 || n==5)))
        anyfixed = true;
    }
    
    if(p->mpirank==0)
    {
        int n1 = 0;
        
        for(int nb=0; nb<nbody; ++nb)
        if(pext->one_way(nb))
        ++n1;
        
        if(nbody-n1>0)
        cout<<"6DOF FNPF: "<<nbody-n1<<(nbody-n1>1?" bodies follow":" body follows")<<" the external dynamics ("
        <<(pext->predictor() ? "predictor" : "no predictor")<<")"<<endl;
        
        if(n1>0)
        cout<<"6DOF FNPF: the loads of "<<n1<<(n1>1?" bodies go":" body goes")<<" one-way to the external solver"<<endl;
        
        if(p->X500>0 && n1<nbody)
        cout<<"6DOF FNPF: the PTO X 500 is not used with external dynamics (PTO in the external model)"<<endl;
        
        if(p->X310>0 && n1<nbody)
        cout<<"6DOF FNPF: the mooring X 310 is not used with external dynamics (mooring in the external model)"<<endl;
        
        for(int nb=0; nb<nbody; ++nb)
        if(!pext->one_way(nb))
        fb_obj[nb]->external_unused(p,"FNPF");
        
        if(anyfixed)
        cout<<"6DOF FNPF: X 11 fixes DOFs: their added mass is not computed, the external joints must hold them"<<endl;
    }
}

void fnpf_6DOF::ext_stage_nodes(lexer *p, int iter, double &cs, double &cn) const
{
    // node of stage iter and time of the body state it produces (fractions of dt)
    static const double c3[3] = {0.0, 1.0, 0.5}, n3[3] = {1.0, 0.5, 1.0};
    static const double c4[4] = {0.0, 0.5, 0.5, 1.0}, n4[4] = {0.5, 0.5, 1.0, 1.0};
    
    cs = cn = 1.0;
    
    if(p->A310==3 && iter>=0 && iter<3)
    {cs = c3[iter]; cn = n3[iter];}
    
    if(p->A310!=3 && iter>=0 && iter<4)
    {cs = c4[iter]; cn = n4[iter];}
}

void fnpf_6DOF::ext_loads(lexer *p, fdm_fnpf *c, ghostcell *pgc, double t, bool provisional, bool withA)
{
    std::vector<sixdof_external::vec6> F(nbody);
    std::vector<sixdof_external::mat6> A;
    
    for(int nb=0; nb<nbody; ++nb)
    {
    fb_obj[nb]->external_fluid_load(p,F[nb]);
    
    // the part from the accelerations of the one-way bodies with their own dynamics (those of the two-way bodies
    // come with A)
    F[nb] += acceleration_load(p,nb,true);
    }
    
    fnpf_prof::part pt_(fnpf_prof::bd_external);
    
    // the strips of the distributed loads (committed loads only)
    if(!provisional)
    for(int nb=0; nb<nbody; ++nb)
    if(fb_obj[nb]->external_strips_on())
    pext->fluid_strips(nb,t,fb_obj[nb]->external_strips());
    
    if(withA)
    {
        A.assign(nbody*nbody,sixdof_external::mat6::Zero());
        
        for(int nb=0; nb<nbody; ++nb)
        if(fb_obj[nb]->external_added_mass_on())
        A[nb*nbody+nb] = fb_obj[nb]->external_added_mass();
        
        // cross added mass, symmetrised as in motion_coupled
        if(nbody>1 && (int)Across.size()==nbody*nbody)
        for(int i=0; i<nbody; ++i)
        for(int j=0; j<nbody; ++j)
        if(i!=j)
        A[i*nbody+j] = 0.5*(Across[i*nbody+j] + Across[j*nbody+i].transpose());
        
        // DOFs without unit-mode solve (X 11): no added mass in their rows and columns
        for(int i=0; i<nbody; ++i)
        for(int n=0; n<6; ++n)
        if(fb_obj[i]->dof_fixed_fnpf(p,n))
        for(int j=0; j<nbody; ++j)
        {
        A[i*nbody+j].row(n).setZero();
        A[j*nbody+i].col(n).setZero();
        }
    }
    
    // the load models (ship module) with the velocity of FNPF; their added mass goes over with that of the hull, with the
    // committed loads
    sixdof_fluid_fnpf fluid(p,c,pgc);
    
    for(int nb=0; nb<nbody; ++nb)
    if(!pext->one_way(nb))
    fb_obj[nb]->external_load_models(p,t,&fluid,F[nb],A,nbody,!withA);
    
    pext->fluid_loads(t,F,A,provisional);
}

void fnpf_6DOF::motion_external(lexer *p, fdm_fnpf *c, ghostcell *pgc, int iter, bool output)
{
    // p->simtime, p->dt: the step of the stage (with subcycling the finest step); output: the last
    // stage writes the body (with subcycling only that of the last finest step of the level-0 step)
    const int last = (p->A310==3) ? 2 : 3;
    const bool finalize = (iter==last) && output;
    const double t0 = p->simtime;
    const double t1 = p->simtime + p->dt;
    const bool pc = pext->predictor();
    
    double cs, cn;
    ext_stage_nodes(p,iter,cs,cn);
    
    // only one-way bodies: the external solver steps after the fluid step, with these loads.  One-way bodies with
    // their own dynamics: their stage first, the loads need the acceleration
    if(iter==0)
    {
        for(int nb=0; nb<nbody; ++nb)
        if(pext->one_way(nb))
        {
        fb_obj[nb]->solve_eqmotion_fnpf(p,c,pgc,iter,finalize);
        fb_obj[nb]->external_strips_acceleration();
        }
        
        // the force log of the two-way bodies: the velocities at the start of the first step
        else if(!fb_obj[nb]->fnpf_acceleration_started())
        {
        Eigen::Vector3d xc, v, w;
        Eigen::Matrix3d R;
        Eigen::Matrix<double,6,1> vn;
        
        pext->predict(nb,t0,xc,R,v,w);
        vn << v, w;
        fb_obj[nb]->fnpf_acceleration_start(vn);
        }
        
        force_acc.resize(nbody);
        
        for(int nb=0; nb<nbody; ++nb)
        force_acc[nb] = fb_obj[nb]->fnpf_acceleration();
        
        ext_loads(p,c,pgc,t0,false,true);
        
        if(!pc && ext_twoway)
        {fnpf_prof::part pt_(fnpf_prof::bd_external); pext->advance(t0,t1);}
    }
    
    if(iter==1 && pc && ext_twoway)
    {
        ext_loads(p,c,pgc,t0 + cs*p->dt,true,false);
        {fnpf_prof::part pt_(fnpf_prof::bd_external); pext->advance(t0,t1);}
    }
    
    const double ts = (cn==1.0) ? t1 : t0 + cn*p->dt;
    
    for(int nb=0; nb<nbody; ++nb)
    {
        // one-way: the 6DOF kernel moves the body (its first stage above)
        if(pext->one_way(nb))
        {
        if(iter>0)
        fb_obj[nb]->solve_eqmotion_fnpf(p,c,pgc,iter,finalize);
        }
        
        else
        {
            Eigen::Vector3d xc, v, w;
            Eigen::Matrix3d R;
            
            {
            fnpf_prof::part pt_(fnpf_prof::bd_external);
            
            if(iter==0 && pc)
            pext->predict(nb,ts,xc,R,v,w);
            
            else
            pext->state(nb,ts,xc,R,v,w);
            }
            
            // the force log: the acceleration at t0 from the velocities of the external solver at t0 and at the ends
            // of the steps before and after it
            if(iter==last)
            {
            Eigen::Matrix<double,6,1> vn;
            vn << v, w;
            fb_obj[nb]->fnpf_acceleration_step(vn,p->dt);
            }
            
            fb_obj[nb]->external_set_state(xc,R,v,w);
        }
        
        fb_obj[nb]->update_position_fnpf(p,pgc,finalize);
        
        if(finalize)
        fb_obj[nb]->print_fnpf(p,pgc,iter);
    }
    
    if(iter==last)
    {
        for(int nb=0; nb<nbody; ++nb)
        if(pext->one_way(nb))
        fb_obj[nb]->fnpf_acceleration_set(force_acc[nb]);
        
        print_forces(p);
    }
}

// the predicted copy of the coarser levels with subcycling (G 7 1): stage iter of a step of dt from t,
// the two-way bodies at the pose the external solver predicts for the time of the stage output (the
// solver has not stepped past t yet), the one-way bodies as the 6DOF kernel's copy
void fnpf_6DOF::ext_predict_copy(lexer *p, ghostcell *pgc, int iter, double t, double dt)
{
    double cs, cn;
    ext_stage_nodes(p,iter,cs,cn);
    
    const double dts = p->dt;
    p->dt = dt;
    
    for(int nb=0; nb<nbody; ++nb)
    {
        if(pext->one_way(nb))
        {
        fb_obj[nb]->amr_predict_fnpf(p,pgc,iter);
        continue;
        }
        
        Eigen::Vector3d xc, v, w;
        Eigen::Matrix3d R;
        
        pext->predict(nb,t + cn*dt,xc,R,v,w);
        fb_obj[nb]->external_set_state(xc,R,v,w);
        fb_obj[nb]->update_position_fnpf(p,pgc,false);
    }
    
    p->dt = dts;
}
