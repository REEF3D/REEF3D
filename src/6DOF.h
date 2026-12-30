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

#ifndef SIXDOF_H_
#define SIXDOF_H_

#include<vector>
#include<functional>

class lexer;
class fdm;
class fdm_nhf;
class fdm2D;
class ghostcell;
class field;
class slice;
class solver;

using namespace std;

class sixdof
{
public:
    virtual ~sixdof() {}

    virtual void start_cfd(lexer*,fdm*,ghostcell*,int,field&,field&,field&,field&,field&,field&,bool)=0;
    // X 198 2: the bodies fitted again to the projected velocity of the stage and the fluid of their hulls forced
    // again (u += alpha dt f); the caller projects once more
    virtual void refit_cfd(lexer*,fdm*,ghostcell*,int,field&,field&,field&,field&,field&,field&,double) {}
    // CFD X 14 11: the added mass of the hull on the grid, after the projection of the step with its matrix
    // (6DOF_obj_cfd_addedmass.cpp)
    virtual void added_mass_cfd(lexer*,fdm*,ghostcell*,solver*) {}
    virtual void start_nhflow(lexer*,fdm_nhf*,ghostcell*,int,double*,double*,double*,double*,double*,double*,slice&,slice&,bool)=0;
    virtual void start_sflow(lexer*,fdm2D*,ghostcell*,int,slice&,slice&,slice&,slice&,slice&,slice&,slice&,bool)=0;
    
    virtual void reforce_nhflow(lexer*,fdm_nhf*,ghostcell*,int,double*,double*,double*,double*,double*,double*,slice&,slice&,bool)=0;
    // NHFLOW direct forcing with the body in the projection (X 15 11): the added mass of the hulls on the grid, after
    // the projection of stage s with its matrix (6DOF_obj_nhflow_addedmass.cpp)
    virtual void added_mass_nhflow(lexer*,fdm_nhf*,ghostcell*,solver*,slice&,int) {};
    
    // impermeable membranes (X 330): implicit forcing before the projection, loads after it
    virtual void membrane_forcing_nhflow(lexer*,fdm_nhf*,ghostcell*,double,double*,double*,double*,slice&) {};
    virtual void membrane_reaction_nhflow(lexer*,fdm_nhf*,ghostcell*,double,slice&,bool) {};
    // strong coupling (membrane.dat 'coupling iterated'): repeated projection, see nhflow_forcing::projection
    virtual bool membrane_iterated() {return false;};
    virtual void membrane_reforce_nhflow(lexer*,fdm_nhf*,ghostcell*,double,double*,double*,double*,slice&) {};
    virtual bool membrane_couple_nhflow(lexer*,fdm_nhf*,ghostcell*,int,double,slice&,int) {return true;};
    
    // pierced-column water level (X 13, nhflow_fsf_body): signed distance of the top cell centre of
    // every column to the hull at the pose of stage iter (negative inside); false: not available,
    // the caller falls back to d->FB of the last ray cast
    virtual bool top_phi_nhflow(lexer*,fdm_nhf*,ghostcell*,int,slice&,slice&) {return false;};
    
    // hull as the top of the water columns (X 13 2, nhflow_fsf_hull): keel height S, cover and the
    // body velocity (us, vs, ws) at the keel point of every column at the pose of stage iter;
    // false: not available
    virtual bool keel_nhflow(lexer*,fdm_nhf*,ghostcell*,int,slice&,slice&,slice&,slice&,slice&,slice&) {return false;};
    
    
    virtual void ini(lexer*,ghostcell*)=0;
    // runtime coupling (reefcouple, I 243): number of bodies and the state of body n: CoG (3), velocity
    // (3), angular velocity (3, inertial frame), rotation body -> inertial (9, row-major)
    virtual int body_count() const {return 0;}
    virtual void body_state(int, double*) const {}

    // contacts with the particles of REEF3D::DEM (E 10 1): mass, inertia (body frame), DOF modes and hull of body
    // n (false: a hull that changes its shape). contact_load: force and moment about the CoG (inertial frame) over
    // the next time step, and the shift (3 displacements, 3 rotations) that takes out the penetration of the step
    struct contact_hull {double mass, I[9]; int dof[6], tricount, entities; bool twoD; double **x,**y,**z; const int *tstart,*tend;};
    virtual bool contact_body(int, contact_hull&) const {return false;}
    virtual void contact_load(int, const double*, const double*) {}

    // checkpoints (P 48, I 45): the state of the bodies (the same on all ranks); restore false: the
    // checkpoint does not fit the bodies of this run
    virtual void ckpt_state(lexer*, std::vector<double>&) {}
    virtual bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&) {return true;}
    // the membranes X 330 (NHFLOW): their state, the same on all ranks, and their fields on the grid (written or, with true, read)
    virtual void membrane_ckpt_state(std::vector<double>&) {}
    virtual bool membrane_ckpt_restore(lexer*, const std::vector<double>&) {return true;}
    virtual void membrane_ckpt_fields(lexer*, const std::function<void(const char*,char,double*)>&, bool) {}
    virtual double* ckpt_slice() {return nullptr;}     // a slice of the grid kept over the steps (NHFLOW ship-wave pressure patch)
    // the slices of the bodies on a horizontal grid (SFLOW): name, kind S, pointer
    virtual void ckpt_fields(const std::function<void(const char*,char,double*)>&, const std::function<void(const char*,char,int*)>&) {}
    virtual void initialize(lexer*, fdm*, ghostcell*)=0;
    virtual void initialize(lexer*, fdm2D*, ghostcell*)=0;
    virtual void initialize(lexer*, fdm_nhf*, ghostcell*)=0;
	
    virtual void isource(lexer*,fdm*,ghostcell*)=0;
    virtual void jsource(lexer*,fdm*,ghostcell*)=0;
    virtual void ksource(lexer*,fdm*,ghostcell*)=0;
    
    virtual void isource(lexer*,fdm_nhf*,ghostcell*,slice&)=0;
    virtual void jsource(lexer*,fdm_nhf*,ghostcell*,slice&)=0;
    virtual void ksource(lexer*,fdm_nhf*,ghostcell*,slice&)=0;
    
    virtual void isource2D(lexer*,fdm2D*,ghostcell*)=0;
    virtual void jsource2D(lexer*,fdm2D*,ghostcell*)=0;

    // SFLOW ship waves (X 10 3) with the semi-implicit step (A 210 12/13): the pressure of the step is the mean of the
    // pressure of its start and of its end (the step moves the body first)
    virtual void sflow_midpoint(bool) {}
    // the pressure of the step (the stored sign: minus the pressure on the water) into ps, all cells of the array;
    // false: none
    virtual bool sflow_press_step(lexer*, slice&) { return false; }
    // ... the pressure of the start of the step, that of the water level at t^n
    virtual bool sflow_press_start(lexer*, slice&) { return false; }
    // SFLOW on a device (N 60) with the ship pressure (X 10 3): the bodies compute their level set, draft and pressure
    // only in windows of cells around the hulls (false: not available); the number of windows (ships), 0: the whole grid
    virtual bool sflow_window(lexer*, bool) { return false; }
    virtual int sflow_windows() const { return 0; }
    // ... the pressure of the step (as sflow_press_step) around ship nb, the cells i0 <= i < i1, j0 <= j < j1 into v, row by
    // row: the window and the one of the step before; vn: the pressure of the start of the step; false: none
    virtual bool sflow_press_window(lexer*, int, int&, int&, int&, int&, std::vector<double> &v, std::vector<double> &vn) { return false; }
    // ... explicit step with X 402 2/3: the ships may move while the device runs the first stage (sflow_ahead). The stages of
    // the step still take them where they were: on: the place, the velocity and the pressure of before, off: the new ones
    virtual bool sflow_ahead(lexer*) const { return false; }
    virtual void sflow_hold(bool) {}
    // ... the cells the pressure of ship nb can reach
    virtual void sflow_window_cells(int, int&, int&, int&, int&) const {}
    // SFLOW ship waves (X 10 3): the loads on the hull and its squat from the water surface at the end of the step
    virtual void sflow_step_end(lexer*, fdm2D*, ghostcell*) {}
    // ... with friction (A 218 1): the shear stress of the hull on the water below it into b->F (comp 0), b->G (1)
    // ... X 402 2: the hull rigid on the water, before the fluxes of a stage
    virtual bool sflow_hull_on() const {return false;}
    virtual void sflow_hull_rigid(lexer*, fdm2D*, ghostcell*) {}
    // ... X 402 3: the cross flow below the hull, after the update of the discharge of a stage (its water depth and discharge,
    // the weight of the start of the step, the stage, the last one)
    virtual void sflow_hull_cross(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, double, int, bool) {}
    // ... both with the semi-implicit step: the position of the hull before the ship moves, that from the
    // new water level; the stiffness of the hull, the draft
    // less its position the draft at the end of the step and the pressure head e at its start (false: X 402 1); the cross flow after the step (draft, water depth, discharge; false: none)
    virtual void sflow_hull_plane(lexer*, fdm2D*, ghostcell*) {}
    virtual void sflow_hull_plane_new(lexer*, fdm2D*, ghostcell*, slice&) {}
    virtual bool sflow_hull_SI(lexer*, fdm2D*, slice&, slice&, slice&, slice&) {return false;}
    virtual bool sflow_hull_cross_SI(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&) {return false;}
    // ... the largest time step of a ship on external dynamics, semi-implicit step
    virtual double sflow_dt_cap() const {return 1.0e20;}
    virtual void sflow_hull_friction(lexer*, fdm2D*, int) {}
    // ... SFLOW on a device: the stress over the density in the windows around the hulls
    virtual void sflow_hull_shear(lexer*, fdm2D*, slice&, slice&) {}
    // NHFLOW ship waves (X 10 3) with the semi-implicit step (A 510 11/12/13): the pressure of the ship at the pose of
    // the body (the stored sign: minus the pressure on the water) into ps, all cells of the array; false: none
    virtual bool nhflow_press(lexer*, slice&) { return false; }
    // the semi-implicit NHFLOW (A 510 11/12/13): the bodies were advanced for this step (fb_step), so that the level of
    // the pierced columns (X 13 1, top_phi_nhflow) takes the pose without advancing them again
    virtual void nhflow_mark_advanced(lexer*, int) {}
    // NHFLOW ship waves (X 10 3): the loads on the hulls and their squat at the end of the step, at the new time
    virtual void nhflow_step_end(lexer*, fdm_nhf*, ghostcell*) {}
    // the semi-implicit NHFLOW: the Darcy-Forchheimer resistance of the porous floating body (X 16) on the velocities
    // U, V, W (the predictor), into FX, FY, FZ (as nhflow_forcing: added as dt CPORNH F WL to the momentum), with the
    // reaction on the body for its loads
    virtual void porous_forcing_nhflow(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, double*, double*, double*,
                                       slice&) {}
};

#endif
