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
Authors: Hans Bihs, Tobias Martin
--------------------------------------------------------------------*/

#ifndef SIXDOF_SFLOW_H_
#define SIXDOF_SFLOW_H_

#include"6DOF.h"
#include<vector>
#include"increment.h"
#include"6DOF_obj_2D.h"
#include"6DOF_sflow_cross.h"

class lexer;
class fdm2D;
class fdm_nhf;
class ghostcell;
class slice;
class fdm;
class sixdof_external;

using namespace std;

class sixdof_sflow final : public sixdof, public increment
{
public:
	
    sixdof_sflow(lexer*, ghostcell*);
    virtual ~sixdof_sflow();
    
    void start_cfd(lexer*,fdm*,ghostcell*,int,field&,field&,field&,field&,field&,field&,bool) override final;
    void start_nhflow(lexer*,fdm_nhf*,ghostcell*,int,double*,double*,double*,double*,double*,double*,slice&,slice&,bool) override final;
    void start_sflow(lexer*,fdm2D*,ghostcell*,int,slice&,slice&,slice&,slice&,slice&,slice&,slice&,bool) override final;
    
    void reforce_nhflow(lexer*,fdm_nhf*,ghostcell*,int,double*,double*,double*,double*,double*,double*,slice&,slice&,bool) override final {};
    
    void start_oneway(lexer*,ghostcell*,int,slice&,slice&,slice&,slice&,slice&,slice&,slice&,bool);
    void start_shipwave(lexer*,ghostcell*,int,slice&,slice&,slice&,slice&,slice&,slice&,bool);
    void update_press(lexer*,ghostcell*,slice&);
    void pressure_head(lexer*,fdm2D*,ghostcell*);

    
	void ini(lexer*,ghostcell*) override final;
    void initialize(lexer*, fdm*, ghostcell*) override final;
    void initialize(lexer*, fdm2D*, ghostcell*) override final;
    void initialize(lexer*, fdm_nhf*, ghostcell*) override final;
	
    
    void isource(lexer*,fdm*,ghostcell*) override final;
    void jsource(lexer*,fdm*,ghostcell*) override final;
    void ksource(lexer*,fdm*,ghostcell*) override final;
    
    void isource(lexer*,fdm_nhf*,ghostcell*,slice&) override final;
    void jsource(lexer*,fdm_nhf*,ghostcell*,slice&) override final;
    void ksource(lexer*,fdm_nhf*,ghostcell*,slice&) override final;
    
    void isource2D(lexer*,fdm2D*,ghostcell*) override final;
    void jsource2D(lexer*,fdm2D*,ghostcell*) override final;
    void sflow_midpoint(bool on) override final {mid = on;}
    bool sflow_press_step(lexer*, slice&) override final;
    bool sflow_press_start(lexer*, slice&) override final;
    bool sflow_window(lexer*, bool) override final;
    int sflow_windows() const override final {return win ? number6DOF : 0;}
    bool sflow_press_window(lexer*, int, int&, int&, int&, int&, std::vector<double>&, std::vector<double>&) override final;
    void sflow_window_cells(int nb, int &i0, int &i1, int &j0, int &j1) const override final {fb_obj[nb]->window_hull(i0,i1,j0,j1);}
    bool sflow_ahead(lexer*) const override final;
    void sflow_hold(bool) override final;
    void sflow_step_end(lexer*, fdm2D*, ghostcell*) override final;
    double sflow_dt_cap() const override final {return dt_cap;}
    double dt_cap = 1.0e20;

    // checkpoints (P 48, I 45): the bodies one after the other, each with its length; the pressure
    // patch of the ship waves as a slice
    void ckpt_state(lexer*, std::vector<double>&) override final;
    bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&) override final;
    double* ckpt_slice() override final {return press.V;}
    void ckpt_fields(const std::function<void(const char*,char,double*)>&, const std::function<void(const char*,char,int*)>&) override final;

    // bodies, for the SFLOW mesh refinement
    int objects() const {return number6DOF;}
    sixdof_obj_2D* object(int n) {return fb_obj[n];}
    slice& press_level0() {return press;}
    // ... with the shape of the hulls, for the friction
    slice& shape_level0(lexer *p) {return !sixdof_obj_2D::shape_on(p) ? (slice&)press : number6DOF>1 ? *shape : fb_obj[0]->hull_shape();}
    // ... the pressure for the loads at the end of the step (6DOF_obj_2D_squat.cpp)
    slice& press_loads(lexer*);
    bool midpoint() const {return mid;}
    // ... the ship pressure for the loads (sflow_amr::ship_loads); nullptr: that of level 0
    void loads_press(slice *f) {pload = f;}
    // ... multi-block grids: the grids with the cells of the hull (sflow_amr::ship_parts); empty: level 0
    std::vector<sflow_hull_part>& loads_parts() {return hparts;}

private:
    slice *pload = nullptr;
    std::vector<sflow_hull_part> hparts;
    std::vector<sflow_hull_part> hull_parts(lexer*, fdm2D*, slice&, int);
    // the cells of hull nb: the grid; SFLOW on a device: the ones its pressure can reach, all: the whole window
    struct sflow_cells {int i0, i1, j0, j1;};
    sflow_cells cells_of(lexer*, int, bool all=false) const;
    void window_edge(lexer*, sflow_cells&) const;       // ... with the boundary cells of the grid next to it
    std::vector<sflow_cells> cells_all(lexer*) const;   // ... of all hulls, with them: the whole array, or the windows
	
    // hires gradient
    double starttime;
    
    double val,r;
    double dfdx,dfdy;


    int number6DOF;
    vector<sixdof_obj_2D*> fb_obj;

    slice4 press;
    slice4 press_n;     // A 210 12/13 (sflow_midpoint): the pressure of the start of the step
    slice4 press_l;     // the pressure for the loads (press_loads)
    std::unique_ptr<slice4> shape;      // several ships with friction: shape_level0
    bool mid = false;
    bool win = false;           // SFLOW on a device: the windows around the hulls (sflow_window)
    bool started = false;       // ... the ships have made a step
    bool held = false;          // ... sflow_hold: the pressure of before is in press_n
    bool fsall = false;         // ... just switched on: the level set of all cells once
    std::vector<sflow_cells> pw;        // ... the windows of the pressure of the step before

    // external dynamics of the ship (REEF3D::CORAL, Z 40, fluid_body): 6DOF_sflow_external.cpp
public:
    // friction between hull and water (A 218 1): 6DOF_sflow_friction.cpp
    void sflow_hull_friction(lexer*, fdm2D*, int) override final;
    void sflow_hull_shear(lexer*, fdm2D*, slice&, slice&) override final;
    // the hull rigid on the water (X 402 2): 6DOF_sflow_rigid.cpp
    void sflow_hull_rigid(lexer*, fdm2D*, ghostcell*) override final;
    bool rigid() const {return rigid_on;}
    bool sflow_hull_on() const override final {return rigid_on;}
    bool rigid_on = false;
    static double rigid_k(double, double);                                      // the stiffness, draft and depth below it
    void rigid_plane(lexer*, fdm2D*, ghostcell*, slice&, int, double*);         // the position of one hull
    void rigid_head(lexer*, fdm2D*, slice&);
    // ... the semi-implicit step: the position from the water at the start of the step, before the ship moves; then on one grid,
    // its ship pressures of the start and the end of the step, the stiffness k, the draft less the position of the hull, the
    // draft, the pressure head e at the start
    void sflow_hull_plane(lexer*, fdm2D*, ghostcell*) override final;
    void sflow_hull_plane_new(lexer*, fdm2D*, ghostcell*, slice&) override final;
    void rigid_sum(lexer*, fdm2D*, slice&, slice&, int, double*, const std::function<bool(int,int)>&);
    void rigid_fit(lexer*, ghostcell*, double*, double*);
    double* rigid_pos(int nb) {return &rigid_c[3*nb];}
    bool sflow_hull_SI(lexer*, fdm2D*, slice&, slice&, slice&, slice&) override final;
    void rigid_SI(lexer*, fdm2D*, slice&, slice&, slice&, slice&, slice&, slice&);
    std::function<slice&()> rigid_press;    // mesh refinement: the pressure of level 0 with the mean of the patches
    int hull_of(lexer*, double, double);    // the hull of a point
    // the cross flow below the hull (X 402 3): 6DOF_sflow_cross.cpp
    void sflow_hull_cross(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, double, int, bool) override final;
    bool cross() const {return cross_on && rigid();}
    bool cross_on = false;
    bool cross_amr = false;     // mesh refinement: the stage of all grids (sflow_amr::stage_end)
    // ... the impulses of the stations from the discharge of level 0, and their part on the discharge of one grid
    // (the slices: draft, water depth, discharge)
    void cross_stage(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&, double, int, bool);
    void cross_apply(lexer*, fdm2D*, slice&, slice&, slice&, slice&, bool);
    // ... the semi-implicit step, one grid: false: no term
    bool sflow_hull_cross_SI(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&) override final;
    // ... the stress over the density on the water of a cell of one grid (this one or a refined patch), pr the ship
    // pressure of the grid; false: no hull on the cell
    bool hull_stress(lexer*, fdm2D*, slice &pr, int, int, double&, double&);

private:
    // several ships (X 20, X 10 3)
    void hull_forcing(int, lexer*, ghostcell*, slice&);     // the pressure of one hull, in press or (several) its own slice
    void hull_sum(lexer*, ghostcell*);                      // ... press as their sum, the level set, the largest speed
    void hull_boxes(lexer*);
    std::vector<sflow_hull_box> hbox;
    std::vector<double> rigid_c;    // X 402 2: the planes of the hulls, 3 per ship
    std::vector<double> rigid_c0;   // ... the semi-implicit step: at its start, 5 per ship with the place of the ship

    void cross_ini(lexer*, int, double);
    void cross_step(lexer*, fdm2D*, ghostcell*, slice&);
    bool cr_ini = false;
    std::vector<sflow_cross> cr;    // X 402 3: the stations of the hulls

    void ext_connect(lexer*, ghostcell*);
    double ext_dt(lexer*, fdm2D*, ghostcell*);
    bool ext_drives(int) const;
    void ext_stage(lexer*, int);
    void ext_loads(lexer*);
    sixdof_external *pext = nullptr;
    bool ext_checked = false;
    double ext_time = 0.0;      // the time CORAL has reached (one-way)
    std::vector<double> ext_mass;
    std::vector<double> ext_light;      // mass over that of the displaced water, at most 1


};

#endif
