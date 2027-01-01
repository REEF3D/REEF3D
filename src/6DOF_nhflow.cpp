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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"6DOF_nhflow.h"
#include"coral/reef3d/coral_membranes.h"
#include"6DOF_obj.h"
#include"6DOF_external.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"6DOF_prof.h"
   
sixdof_nhflow::sixdof_nhflow(lexer *p, ghostcell *pgc) : press(p), press_n(p), press_l(p)
{
    if(p->mpirank==0)
    cout<<"6DOF startup ..."<<endl;
    
    // one body: d->FB, FHB and the pierced-column level (X 13) hold a single hull; every body's
    // ray cast would overwrite the previous one.
    // Ship waves (X 10 3): several ships (X 20), the hulls from floating.stl, floating-1.stl, ..., or one box X 110 each
    // (X 400 2); prescribed motions from 6DOF_motion.dat, 6DOF_motion-1.dat, ... (X 240), the DOF of single ships with X 111
    number6DOF = p->X10==3 ? MAX(p->X20,1) : 1;
    
    string why;

    if(p->X20>1 && (p->X10!=3 || p->X400==3))
    why = "several bodies only as ship waves (X 10 3) with a hull (X 400 2 or 10)";

    else if(number6DOF>1 && p->X400==2 && p->X110!=number6DOF)
    why = "X 400 2 needs one box X 110 for each ship";

    if(!why.empty())
    {
        if(p->mpirank==0)
        cout<<"6DOF NHFLOW: X 20 "<<p->X20<<" - "<<why<<endl;
        
        pgc->final(true);
        exit(1);
    }
    
    for (int nb = 0; nb < number6DOF; nb++)
    fb_obj.push_back(new sixdof_obj_nhflow(p,pgc,nb));
}

sixdof_nhflow::~sixdof_nhflow()
{
}

void sixdof_nhflow::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, 
                                 double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    starttime = pgc->timer();
    
    sixdof_prof::scope ps_(sixdof_prof::other);
    
    // external dynamics (REEF3D::CORAL): the bodies are connected before their first stage
    if(!ext_checked && p->X10==3)
    ext_ship_connect(p,d,pgc);

    if(!ext_checked)
    ext_connect(p,d,pgc);
    
    if(amr_predict && (p->X10==1 || p->X10==2))
    {
    if(ext_twoway && !advanced(p,iter))
    ext_predict_copy(p,iter);
    
    start_oneway(p,d,pgc,iter,FX,FY,FZ,WL,fe,false);
    p->fbtime+=pgc->timer()-starttime;
    return;
    }
    
    if(p->X10==1)
    start_twoway(p,d,pgc,iter,FX,FY,FZ,WL,fe,finalize);
    
    if(p->X10==2)
    start_oneway(p,d,pgc,iter,FX,FY,FZ,WL,fe,finalize);
    
    if(p->X10==3)
    start_shipwave(p,d,pgc,iter,finalize);
    
    if(p->X10==4)
    start_wavemaker(p,d,pgc,iter,FX,FY,FZ,WL,fe,finalize);
    
    p->fbtime+=pgc->timer()-starttime;
}

void sixdof_nhflow::start_twoway(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, 
                                double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    // two-way external dynamics: the poses of the stage come from the external solver
    if(ext_twoway && !advanced(p,iter))
    ext_stage(p,iter);
    
    for (int nb=0; nb<number6DOF;++nb)
    {
        // Calculate forces
        
        // Advance body in time (X 13: already done at the start of the stage)
        if(!advanced(p,iter))
        {
        if(!ext_drives(nb))
        fb_obj[nb]->solve_eqmotion_nhflow(p,d,pgc,iter,finalize);
        
        // Update transformation matrices
        fb_obj[nb]->quat_matrices(p);
        }
        
        // ship boundary layer from the mean flow of the run (NHF_BL=2, 3)
        if(finalize==true)
        fb_obj[nb]->shipbl_step(p,d,pgc);
        
        // Update position and trimesh
        fb_obj[nb]->update_position_nhflow(p,d,pgc,d->fs,finalize);  
        
        // Save
        fb_obj[nb]->update_fbvel(p,pgc);
        
        // pose and velocity of the hull at the end of the time step for the samples of the ship boundary layer
        if(finalize==true)
        fb_obj[nb]->shipbl_step(p,nullptr,pgc);
        
        // Update forcing terms
        fb_obj[nb]->update_forcing_nhflow(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
        
        // Print
        if(finalize==true)
        {
            fb_obj[nb]->saveTimeStep(p,iter);
            
            if(p->X50==1)
            fb_obj[nb]->print_vtp(p,pgc);
            
            if(p->X50==2)
            fb_obj[nb]->print_stl(p,pgc);
            
            fb_obj[nb]->print_parameter(p,pgc,p->simtime+p->dt);
        }
    }
}

void sixdof_nhflow::start_oneway(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    for (int nb=0; nb<number6DOF;++nb)
    {
        // Advance body in time (X 13: already done at the start of the stage)
        if(!advanced(p,iter))
        {
        if(!ext_drives(nb))
        fb_obj[nb]->solve_eqmotion_oneway_nhflow(p,pgc,iter,finalize);
        
        // Update transformation matrices
        fb_obj[nb]->quat_matrices(p);
        }
        
        // ship boundary layer from the mean flow of the run (NHF_BL=2, 3)
        if(finalize==true)
        fb_obj[nb]->shipbl_step(p,d,pgc);
        
        // Update position and trimesh
        fb_obj[nb]->update_position_nhflow(p,d,pgc,d->fs,finalize);  
        
        // Save
        fb_obj[nb]->update_fbvel(p,pgc);
        
        // pose and velocity of the hull at the end of the time step for the samples of the ship boundary layer
        if(finalize==true)
        fb_obj[nb]->shipbl_step(p,nullptr,pgc);
        
        // Update forcing terms
        fb_obj[nb]->update_forcing_nhflow(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
        
        // Print
        if(finalize==true)
        {
            fb_obj[nb]->saveTimeStep(p,iter);
            
            // Print
            if(p->X50==1)
            fb_obj[nb]->print_vtp(p,pgc);
            
            if(p->X50==2)
            fb_obj[nb]->print_stl(p,pgc);
            
            fb_obj[nb]->print_parameter(p,pgc,p->simtime+p->dt);
        }
    }
}

void sixdof_nhflow::start_wavemaker(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    for (int nb=0; nb<number6DOF;++nb)
    {

        // Update position and trimesh
        fb_obj[nb]->update_wavemaker_nhflow(p,d,pgc,d->fs,iter,finalize);  
        
        // Update forcing terms
        fb_obj[nb]->update_forcing_nhflow_wavemaker(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
        
        // Print
        if(finalize==true)
        {
            fb_obj[nb]->saveTimeStep(p,iter);
            
            // Print
            if(p->X50==1)
            fb_obj[nb]->print_vtp(p,pgc);
            
            if(p->X50==2)
            fb_obj[nb]->print_stl(p,pgc);
            
            fb_obj[nb]->print_parameter(p,pgc,p->simtime+p->dt);
        }
    }
}

void sixdof_nhflow::start_shipwave(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, bool finalize)
{
    if(finalize!=1)
    return;

    // the pressure that acted in this step, for the loads (nhflow_step_end)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    press_n(ii,jj) = press(ii,jj);
    
    for (int nb=0; nb<number6DOF;++nb)
    {
        // several ships: each its own pressure, their sum on the water below (hull_sum)
        slice &f = number6DOF>1 ? fb_obj[nb]->own_press() : press;

        // Advance body in time: REEF3D::CORAL, or the prescribed motion
        if(ext_drives(nb))
        ext_ship_stage(p,nb);

        else
        fb_obj[nb]->solve_eqmotion_oneway_onestep(p,pgc,finalize);
        
        // Update transformation matrices
        fb_obj[nb]->quat_matrices(p);
        
        // Update position and trimesh
        fb_obj[nb]->update_position_2D(p,pgc,d->fs);  
        
        // Save
        fb_obj[nb]->update_fbvel(p,pgc);
        
        // Update forcing terms
        if (p->X400==2)
        fb_obj[nb]->updateForcing_box(p,pgc,f);
        
        else if (p->X400==3)
        fb_obj[nb]->updateForcing_oned(p,pgc,f);
        
        else if (p->X400==10)
        fb_obj[nb]->updateForcing_stl(p,pgc,f,d->eta);
        
            // Print
            if(p->X50==1)
            fb_obj[nb]->print_vtp(p,pgc);
            
            if(p->X50==2)
            fb_obj[nb]->print_stl(p,pgc);
            
            fb_obj[nb]->print_parameter(p,pgc,p->simtime+p->dt);
    }

    if(number6DOF>1)
    hull_sum(p,d,pgc);
}

void sixdof_nhflow::hull_sum(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the pressure of all hulls, the level set of the nearest one
    SLICELOOP4
    {
    double ps = 0.0, v = 1.0e20;

        for(int nb=0; nb<number6DOF; ++nb)
        {
        ps += fb_obj[nb]->own_press()(i,j);
        v = MIN(v,fb_obj[nb]->amr_fs()(i,j));
        }

    press(i,j) = ps;
    d->fs(i,j) = v;
    }

    pgc->gcsl_start4(p,press,50);
    pgc->gcsl_start4(p,d->fs,50);

    // the time step: the largest speed of the ships
    double um=0.0, vm=0.0;

    for(int nb=0; nb<number6DOF; ++nb)
    {
    um = MAX(um,fabs(fb_obj[nb]->amr_u(0)));
    vm = MAX(vm,fabs(fb_obj[nb]->amr_u(1)));
    }

    p->ufbi = p->ufbmax = um;
    p->vfbi = p->vfbmax = vm;
}

// the rectangles around the hulls: a cell counts for the nearest ship (sixdof_obj_2D::own_cell)
void sixdof_nhflow::hull_boxes(lexer *p)
{
    if(number6DOF==1)
    return;

    std::vector<sflow_hull_box> b;

    for(int nb=0; nb<number6DOF; ++nb)
    b.push_back(fb_obj[nb]->hull_box(p));

    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->set_boxes(b);
}

std::vector<sflow_hull_part> sixdof_nhflow::hull_parts(lexer *p, fdm_nhf *d, slice &f)
{
    sflow_hull_part g;
    g.p = p;
    g.b = nullptr;
    g.press = &f;
    g.i0 = 0;
    g.i1 = p->knox;
    g.j0 = 0;
    g.j1 = p->knoy;
    g.eta = &d->eta;
    g.depth = &d->depth;
    g.WL = &d->WL;

    return std::vector<sflow_hull_part>(1,g);
}

// ship waves: the loads on the hulls and their squat at the end of the step (6DOF_obj_2D_squat.cpp); the explicit step
// holds the pressure of its start, so the level belongs to the mean of the pressures of the start and the end; the
// semi-implicit step takes the pressure of the time of its level
void sixdof_nhflow::nhflow_step_end(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->X10!=3 || (p->X400!=2 && p->X400!=10))
    return;

    const double w = (p->A510==2 || p->A510==3) ? 0.5 : 0.0;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    press_l(ii,jj) = w*press_n(ii,jj) + (1.0-w)*press(ii,jj);

    pgc->gcsl_start4(p,d->eta,50);

    hull_boxes(p);

    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->squat_sflow(p,pgc,hull_parts(p,d,press_l),nullptr);

    if(pext!=nullptr)
    ext_ship_loads(p);
}

void sixdof_nhflow::reforce_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, 
                                 double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    // shipwave (X 10 3): moving pressure field only, there is no body in the grid to re-impose
    // (d->FB is never cast, so the rigid-body forcing would act on the whole domain)
    if(p->X10==3)
    return;
    
    // subcycling (G 7 1): the predicted body of level 0 takes no loads
    if(amr_predict)
    {
    for (int nb=0; nb<number6DOF;++nb)
    {
        if(p->X10==4)
        fb_obj[nb]->update_forcing_nhflow_wavemaker(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
        
        else
        fb_obj[nb]->update_forcing_nhflow(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
    }
    return;
    }
    
    for (int nb=0; nb<number6DOF;++nb)
    {
        // 1. re-impose the body velocity at the position the fluid was solved with:
        //    wavemaker (X 10 4): the paddle kinematics, not the rigid-body velocity u_fb
        //    porous body (X 16): the resistance is a momentum source and was applied once before
        //    the pressure projection - applying it again would double the drag. Only restore
        //    the porosity / FHB fields that reset() cleared.
        if(p->X10==4)
        fb_obj[nb]->update_forcing_nhflow_wavemaker(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
        
        else if(p->X16==0)
        {
        // X 15 11: the projected velocity is kept, only the fractions of the body are set again
        fb_obj[nb]->fraction_reforce = (p->X15==11);
        fb_obj[nb]->update_forcing_nhflow(p,d,pgc,d->U,d->V,d->W,FX,FY,FZ,WL,fe,iter);
        fb_obj[nb]->fraction_reforce = false;
        }
        
        else if(p->X16==1)
        fb_obj[nb]->porosity_nhflow(p,d,pgc);

        // 2. load from the pressure that was just solved
        fb_obj[nb]->hydrodynamic_forces_nhflow(p,d,pgc,WL,finalize);
    }
    
    // external solver (CORAL): with the predictor the loads of the first stage at the predicted pose
    // (provisional), then the external step; the loads of the end of the step (committed)
    if(pext!=nullptr)
    {
        if(ext_twoway && iter==0 && pext->predictor())
        {
            ext_loads(p,d,pgc,p->simtime + ext_node(p,0)*p->dt,true);
            pext->advance(p->simtime,p->simtime + p->dt);
        }
        
        if(finalize)
        ext_loads(p,d,pgc,p->simtime + p->dt,false);
    }
}


void sixdof_nhflow::added_mass_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, solver *psolv, slice &WL, int iter)
{
    // two-way coupled bodies with the direct forcing X 15 11, at the first stage of every X 28 th time step
    if(p->X15!=11 || p->X10!=1 || p->X16!=0 || iter!=0 || amr_predict)
    return;
    
    if(p->count%MAX(p->X28,1)!=0 && p->count>1)
    return;
    
    starttime = pgc->timer();
    
    // (also of the bodies an external solver moves: it gets the added mass with the loads, ext_loads)
    for (int nb=0; nb<number6DOF;++nb)
    fb_obj[nb]->added_mass_nhflow(p,d,pgc,psolv,WL);
    
    p->fbtime+=pgc->timer()-starttime;
}

void sixdof_nhflow::membrane_forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, 
                                            double *UH, double *VH, double *WH, slice &WL)
{
    for (int nb=0; nb<number6DOF;++nb)
    fb_obj[nb]->membrane_forcing_nhflow(p,d,pgc,alpha,UH,VH,WH,WL);
}

void sixdof_nhflow::membrane_reaction_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, slice &WL, bool finalize)
{
    for (int nb=0; nb<number6DOF;++nb)
    fb_obj[nb]->membrane_reaction_nhflow(p,d,pgc,alpha,WL,finalize);
}

bool sixdof_nhflow::membrane_iterated()
{
    bool it=false;
    
    for (int nb=0; nb<number6DOF;++nb)
    it = fb_obj[nb]->membrane_iterated() || it;
    
    return it;
}

void sixdof_nhflow::membrane_reforce_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    for (int nb=0; nb<number6DOF;++nb)
    fb_obj[nb]->membrane_reforce_nhflow(p,d,pgc,alpha,UH,VH,WH,WL);
}

bool sixdof_nhflow::membrane_couple_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double alpha, slice &WL, int it)
{
    // every body iterates its membranes; converged when all are
    bool conv=true;
    
    for (int nb=0; nb<number6DOF;++nb)
    conv = fb_obj[nb]->membrane_couple_nhflow(p,d,pgc,iter,alpha,WL,it) && conv;
    
    return conv;
}

// ------------------------------------------------------------------ X 13: advance before the level
bool sixdof_nhflow::advance_early_ok(lexer *p) const
{
    // the body ODE of a stage only needs the loads of the last stage. Nets (X 320), membranes
    // (X 330) and the ship load models (X 350) also sample the fluid of the stage in
    // solve_eqmotion_nhflow, so they keep the advance in phase_P1 (and the footprint of d->FB)
    return (p->X10==1 || p->X10==2) && p->X320==0 && p->X330==0 && p->X350==0 && p->X16==0;
}

// the semi-implicit NHFLOW (nhflow_momentum_SI::fb_step): the bodies were advanced once for the step
void sixdof_nhflow::nhflow_mark_advanced(lexer *p, int iter)
{
    adv_count = p->count;
    adv_iter = iter;
    adv_time = p->simtime;
}

// the semi-implicit NHFLOW (nhflow_momentum_SI::df_predictor): the resistance of the porous floating body (X 16) on the
// predictor, implicit over the step (sixdof_obj_nhflow::update_forcing_nhflow_porous, the stage weight alpha[0] 1 with
// A 534 1); the drag reaction on the body (Xd .. Nd) and the linearised drag coefficients from these velocities
void sixdof_nhflow::porous_forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W,
                                          double *FX, double *FY, double *FZ, slice &WL)
{
    if(p->X16!=1 || (p->X10!=1 && p->X10!=2))
    return;

    for (int nb=0; nb<number6DOF;++nb)
    fb_obj[nb]->update_forcing_nhflow_porous(p,d,pgc,U,V,W,FX,FY,FZ,WL,0);
}

bool sixdof_nhflow::advanced(lexer *p, int iter) const
{
    return adv_count==p->count && adv_iter==iter && adv_time==p->simtime;
}

void sixdof_nhflow::advance_stage(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter)
{
    if(advanced(p,iter))
    return;
    
    if(!ext_checked)
    ext_connect(p,d,pgc);
    
    const int last = (p->A510==2) ? 1 : 2;
    
    if(ext_twoway && p->X10==1)
    {
        if(amr_predict)
        ext_predict_copy(p,iter);
        
        else
        ext_stage(p,iter);
    }
    
    for (int nb=0; nb<number6DOF;++nb)
    {
        if(ext_drives(nb))
        {}
        
        else if(amr_predict || p->X10==2)
        fb_obj[nb]->solve_eqmotion_oneway_nhflow(p,pgc,iter,false);
        
        else if(!ext_drives(nb))
        fb_obj[nb]->solve_eqmotion_nhflow(p,d,pgc,iter,iter==last);
        
        fb_obj[nb]->quat_matrices(p);
        fb_obj[nb]->pose_update(p,pgc);
    }
    
    adv_count = p->count;
    adv_iter = iter;
    adv_time = p->simtime;
}

bool sixdof_nhflow::top_phi_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, slice &WL, slice &phi)
{
    if(!advance_early_ok(p))
    {
        if(!adv_told && p->mpirank==0)
        cout<<"NHFLOW 6DOF X 13: footprint from the last ray cast (nets, membranes or ship loads sample the fluid in the body update)"<<endl;
        
        adv_told = true;
        return false;
    }
    
    advance_stage(p,d,pgc,iter);
    
    fb_obj[0]->top_phi_nhflow(p,d,WL,fb_obj[0]->nhflow_nb()*fb_obj[0]->nhflow_dsm(),phi);
    
    return true;
}

bool sixdof_nhflow::keel_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, slice &WL, slice &S, slice &cover,
                                slice &us, slice &vs, slice &ws)
{
    if(!advance_early_ok(p))
    {
        if(p->mpirank==0)
        cout<<"NHFLOW 6DOF X 13 2: not available with nets, membranes, ship loads or porous bodies"<<endl;
        
        return false;
    }
    
    advance_stage(p,d,pgc,iter);
    
    fb_obj[0]->keel_nhflow(p,d,WL,S,cover,us,vs,ws);
    
    return true;
}

// checkpoints (P 48, I 45): the bodies one after the other, each with its length, and the stage the
// bodies were advanced for (X 13)
void sixdof_nhflow::ckpt_state(lexer *p, std::vector<double> &v)
{
    v.push_back(double(number6DOF));
    for(int nb=0; nb<number6DOF; ++nb)
    {
        std::vector<double> s;
        fb_obj[nb]->ckpt_state(p,s);
        v.push_back(double(s.size()));
        v.insert(v.end(),s.begin(),s.end());
    }
    v.push_back(double(adv_count)); v.push_back(double(adv_iter)); v.push_back(adv_time);
}

bool sixdof_nhflow::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    size_t k=0;
    if(v.empty() || int(v[k++])!=number6DOF)
    return false;

    for(int nb=0; nb<number6DOF; ++nb)
    {
        const size_t n = (k<v.size()) ? size_t(v[k++]) : 0;
        if(n==0 || k+n>v.size())
        return false;
        if(!fb_obj[nb]->ckpt_restore(p,pgc,std::vector<double>(v.begin()+k,v.begin()+k+n)))
        return false;
        k += n;
    }
    if(k+3<=v.size())
    {
        adv_count = int(v[k++]); adv_iter = int(v[k++]); adv_time = v[k++];
    }
    return true;
}

// the membranes X 330, those of every body with their length and the number of the body in the names of their fields
void sixdof_nhflow::membrane_ckpt_state(std::vector<double> &v)
{
    for(int nb=0; nb<number6DOF; ++nb)
    {
        std::vector<double> s;
        fb_obj[nb]->membranes()->ckpt_state(s);
        v.push_back(double(s.size()));
        v.insert(v.end(),s.begin(),s.end());
        fb_obj[nb]->membrane_ckpt_memory(v,nullptr);
    }
}

bool sixdof_nhflow::membrane_ckpt_restore(lexer *p, const std::vector<double> &v)
{
    size_t k=0;
    
    for(int nb=0; nb<number6DOF; ++nb)
    {
        const size_t n = (k<v.size()) ? size_t(v[k++]) : 0;
        
        if(n==0 || k+n>v.size() || !fb_obj[nb]->membranes()->ckpt_restore(p,std::vector<double>(v.begin()+k,v.begin()+k+n)))
        return false;
        
        k += n;
        
        std::vector<double> none;
        if(!fb_obj[nb]->membrane_ckpt_memory(none,&v[0]+k,v.size()-k))
        return false;
        
        k += 13;
    }
    
    return k==v.size();
}

void sixdof_nhflow::membrane_ckpt_fields(lexer *p, const std::function<void(const char*,char,double*)> &field, bool restore)
{
    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->membranes()->ckpt_fields(p,[&](const char *n, char kind, double *f)
    {
        field((number6DOF>1 ? "body"+std::to_string(nb)+"_"+n : std::string(n)).c_str(),kind,f);
    },restore);
}

// runtime coupling (reefcouple, I 243): CoG, velocity, angular velocity (inertial), rotation of body n
void sixdof_nhflow::body_state(int n, double *s) const
{
    const sixdof_rigidbody &b = fb_obj[n]->rb;
    Eigen::Matrix<double,6,1> u;
    b.velocity(u);
    
    for(int q=0; q<3; ++q)
    {
    s[q]   = b.c(q);
    s[3+q] = u(q);
    s[6+q] = u(3+q);
    }
    
    for(int r=0; r<3; ++r)
    for(int q=0; q<3; ++q)
    s[9+3*r+q] = b.R(r,q);
}

bool sixdof_nhflow::contact_body(int n, contact_hull &H) const
{
    return fb_obj[n]->contact_body(H);
}

void sixdof_nhflow::contact_load(int n, const double *F, const double *shift)
{
    // (a body of an external solver takes the load, its place belongs to that solver)
    fb_obj[n]->contact_load(F,ext_drives(n) ? nullptr : shift);
}
