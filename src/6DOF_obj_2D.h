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

#ifndef SIXDOF_OBJ_2D_H_
#define SIXDOF_OBJ_2D_H_

#include"6DOF_obj.h"
#include"lexer.h"
#include<functional>
#include<memory>
#include<fstream>
#include<vector>
#include<cmath>
#include<algorithm>

//  The cells of one grid for the loads on the hull (ship waves, X 10 3; 6DOF_obj_2D_squat.cpp): a cell belongs to one part
//  only. A single grid: its cells. Multi-block (sflow_amr::ship_parts): the native grid without its ring (hide), which
//  repeats cells of the blocks, and the own cells of the blocks 1.. of the rank, each block with its own grid.

class sixdof_sflow;

struct sflow_hull_part
{
    lexer *p;
    fdm2D *b;
    slice *press;
    int i0, i1, j0, j1;                 // i0 <= i < i1, j0 <= j < j1
    slice *shape = nullptr;             // the pressure with the shape of the hull, for the friction; none: press
    const char *hide = nullptr;          // 1: the cell of another part
    // the water of NHFLOW (level, still water depth, water depth); none: that of b
    slice *eta = nullptr, *depth = nullptr, *WL = nullptr;
    const double *H = nullptr;          // the solid heaviside of the hull; none: from the level set of the body
    const double *zeta = nullptr;       // eta + draft with the cells around the part, znone: dry or no cell; none: from eta
    static constexpr double znone = 1.0e20;
};

//  The rectangle around the submerged part of a hull in the axes of the body. Several ships (X 20): a cell belongs to the
//  hull with the nearest rectangle, so the loads go to that ship only (6DOF_obj_2D_squat.cpp).

struct sflow_hull_box
{
    double cx, cy, cs, sn;              // centre of gravity, heading
    double x0, x1, y0, y1;

    double distance(double x, double y) const
    {
        const double rx = x-cx, ry = y-cy;
        const double a = cs*rx + sn*ry, b = -sn*rx + cs*ry;
        const double da = std::max(x0-a,a-x1), db = std::max(y0-b,b-y1);
        return da>0.0 && db>0.0 ? std::sqrt(da*da + db*db) : std::max(da,db);
    }
};

//  6DOF body on a horizontal (2D) grid: level set of the waterline section and the pressure
//  patch of the hull (ship waves, X 400) for SFLOW and the NHFLOW ship-wave mode (X 10 3).

class sixdof_obj_2D : public sixdof_obj
{
public:
    
    sixdof_obj_2D(lexer*, ghostcell*, int);
	virtual ~sixdof_obj_2D();
    
    void initialize_shipwave(lexer*,ghostcell*,slice&,slice&);
    void update_position_2D(lexer*, ghostcell*,slice&);
    double Hsolidface_2D(lexer*, int,int);
    void updateForcing_box(lexer*, ghostcell*, slice&);
    void updateForcing_stl(lexer*, ghostcell*, slice&, slice&);
    void updateForcing_oned(lexer*, ghostcell*, slice&);
    void update_forcing_sflow(lexer*, ghostcell*, slice&, slice&, slice&, slice&, slice&, slice&, int);
    void solve_eqmotion_sflow(lexer*,ghostcell*,int,bool);
    void solve_eqmotion_oneway_sflow(lexer*,ghostcell*,int,bool);
    slice& amr_fs() {return fs;}
    // several ships (X 20): the pressure of this hull alone; the rectangles of all hulls, this one is number n6DOF
    slice& own_press() {return press;}
    sflow_hull_box hull_box(lexer*);
    sflow_hull_box hull_axes() const;       // ... centre of gravity and heading alone
    void set_boxes(const std::vector<sflow_hull_box> &b) {boxes = b;}
    // ... with the smoothed pressure (soft_draft) they overlap: the part of the pressure at a place that is this hull's
    void set_ships(const std::vector<sixdof_obj_2D*> &s) {ships = s;}
    double own_part(double x, double y) const;
    // ... with friction (A 218 1): the pressure before the smoothing, of the shape of the hull (6DOF_sflow_friction.cpp)
    static bool shape_on(lexer *p) {return p->A218==1 && soft_draft(p);}
    slice& hull_shape() {return *shape;}
    // ship waves on a device: the place and the velocity from before the last motion (on), then the new ones (off)
    void hold(bool);
    bool own_cell(double, double) const;    // several ships: the cell belongs to this hull
    // X 402 2: the plane of the rigid hull (sixdof_sflow::rigid_plane)
    bool rig = false;
    double rigc[3] = {0.0,0.0,0.0};
    // X 402 3: the force of the cross flow on the hull and its yaw moment (6DOF_sflow_cross.cpp); the draft of the hull at rest
    // over a rectangle in the axes of the ship, from x0, y0 with nx, ny points at the distance dx, dy
    double crossf[3] = {0.0,0.0,0.0};
    // ... its added mass (x, y, yaw) and the acceleration in crossf, for the external dynamics
    Eigen::Matrix3d crossm = Eigen::Matrix3d::Zero();
    Eigen::Vector3d crossa = Eigen::Vector3d::Zero();
    void hull_draft(lexer*, double, double, double, double, int, int, std::vector<double>&) const;
    // ship waves of SFLOW (X 10 3): the loads on the hull and its squat (6DOF_obj_2D_squat.cpp)
    void squat_sflow(lexer*, ghostcell*, const std::vector<sflow_hull_part>&, sixdof_sflow*);
    void squat_sum(const sflow_hull_part&, double*, double&, sixdof_sflow*);
    // ... mass and inertia of the displaced water, uniform over the draft, and the horizontal loads (6DOF_sflow_external.cpp)
    void external_displacement(lexer*, ghostcell*, const std::vector<sflow_hull_part>&, double&, Eigen::Matrix3d&);
    void external_horizontal_load(double, lexer*, Eigen::Matrix<double,6,1>&) const;
    // ... the pressure of the whole weight of the STL hull (X 400 10), without the ramp of the draft (X 207)
    void weight_press(lexer*, ghostcell*, slice&);
    // checkpoints (P 48, I 45): the slices of the body on the grid (level set of the waterline
    // section, draft, pressure patch, their stage values), name with the prefix
    void ckpt_2D_fields(const char*, const std::function<void(const char*,char,double*)>&, const std::function<void(const char*,char,int*)>&);

protected:
    
    void geometry_parameters_2D(lexer*, ghostcell*);
    void update_trimesh_2D(lexer*, ghostcell*);
    void ray_cast_2D(lexer*, ghostcell*);
    void draft_extension(lexer*, ghostcell*);   // X 411 1
    void draft_volume(lexer*, ghostcell*);      // X 411 2
    void ray_cast_2D_io_x(lexer*, ghostcell*,int,int);
    void ray_cast_2D_io_ycorr(lexer*, ghostcell*,int,int);
    void ray_cast_2D_x(lexer*, ghostcell*,int,int);
    void ray_cast_2D_y(lexer*, ghostcell*,int,int);
    void ray_cast_2D_z(lexer*, ghostcell*,int,int);
    void reini_2D(lexer*,ghostcell*,slice&);
    void ray_cast_2D_curv(lexer*, ghostcell*);   // curvilinear grid (G 50): waterline segments, exact distance
    double curv_dsm = 0.0;
    void reini_stage(lexer*,slice &f,slice &g,slice &r,double a,double b,double c);
    void time_preproc_2D(lexer*);
    
    slice4 press,lrk1,lrk2,K,dts,fs,Ls,Bs,Rxmin,Rxmax,Rymin,Rymax,draft;
    sliceint5 cl,cr,fsio;

public:
    // SFLOW on a device (N 60) with the ship pressure (X 10 3, X 400 10): the level set, the draft and the pressure
    // only in a window of cells around the hull (ship_window); off (the default): the whole grid, as before
    void window_on(bool on) {wfirst = wfirst || (on && !wwin); wwin = on;}
    //  ... at the place the body has now, before the first step (a restart: the windows of the set-up are at its start)
    void window_here(lexer *p) {rbb = false; still = false; ship_window(p);}
    //  ... with the device idle meanwhile (the threads of the ship, ship_threads)
    void window_si(bool si) {wsi = si;}
    void window(int &i0, int &i1, int &j0, int &j1) const {i0 = wi0; i1 = wi1; j0 = wj0; j1 = wj1;}
    //  ... the cells the pressure of the hull can reach, at its place and the one of the step before: the window without the
    //  margin of the level set
    void window_hull(int &i0, int &i1, int &j0, int &j1) const
    {
        i0 = MIN(wh[0],wh[4]); i1 = MAX(wh[1],wh[5]); j0 = MIN(wh[2],wh[6]); j1 = MAX(wh[3],wh[7]);
    }
    //  ... the boundary values of a slice that changes only in the window: the boundary cells near the windows of this
    //  step and the last (ghostcell::gcsl_start4_box), the others keep theirs; without the window, or in the step it
    //  is switched on (the whole grid set), all of them (ghostcell::gcsl_start4)
    void wgcsl(lexer*,ghostcell*,slice&);
protected:
    void ship_window(lexer*);
    //  ... with the window: the triangles the rays can hit, from the transformation of the triangles with the extent of
    //  the hull (sixdof_geometry::transform_window): the ones across the still water level (io_x, io_ycorr, x, y), the
    //  ones not above it (z, on threads)
    void ray_pass(const std::function<void(int,int)>&);
    void ray_cast_2D_z_window(lexer*);      // ray_cast_2D_z over the triangles not above the still water level, on threads
    bool ray_z_tri(lexer*,int,double*,bool);
    std::vector<double> zbuf;
    int ship_threads() const;
    std::vector<int> rlw, rlz;
    const std::vector<int> *rl = nullptr;   // the list of the pass, or all triangles
    bool rbb = false;
    double rbx0, rbx1, rby0, rby1;
    bool wwin = false;
    bool wsi = false;
    bool wfirst = false;        // the window has just been switched on: the cells outside it far from the hull
    bool wcopy = false;         // ... and the level set of the whole grid to the copy of the SFLOW grid (fsglobal)
    int wi0 = 0, wi1 = 0, wj0 = 0, wj1 = 0;
    int wh[8] = {0,0,0,0,0,0,0,0};      // window_hull: now, the step before
    // hold: what the stages of a step read of the ship, kept before each motion
    struct place
    {
    Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    Eigen::Vector3d c = Eigen::Vector3d::Zero();
    Eigen::Matrix<double,6,1> u = Eigen::Matrix<double,6,1>::Zero();
    int wh[8] = {0,0,0,0,0,0,0,0};
    };
    place other;
public:
    void keep_place() {std::copy(wh,wh+8,other.wh); other.R = R_; other.c = c_; other.u = u_fb;}
protected:
    bool still = false;                 // the pose of the last update_trimesh_2D
    Eigen::Matrix3d Rs;
    Eigen::Vector3d cs;
    double wds = 0.0;
    std::vector<sflow_hull_box> boxes;
    std::vector<sixdof_obj_2D*> ships;
    std::unique_ptr<slice4> shape, draft0;
    sflow_hull_box box;         // hull_box of the position box_R, box_c; pose_n: the transformations of the triangles
    int box_n = 0, pose_n = 0;
    Eigen::Matrix3d box_R;
    Eigen::Vector3d box_c;
    double box_wd = 0.0;
    std::ofstream printsquat;
    bool squat_ini = false;
    bool wgfull = true;         // wgcsl: all boundary cells
    int wg0 = 0, wg1 = 0, wg2 = 0, wg3 = 0;     // ... else the ones in these cells
    std::vector<int> wgl;                       // ... their numbers, wgn: of so many (-1: not set)
    int wgn = -1;
};

// the cells of the window in the order of SLICELOOP4 (the whole grid without the window)
#define WSLICELOOP4 for(i=wi0; i<wi1; ++i) for(j=wj0; j<wj1; ++j) PSLICECHECK4

#endif
