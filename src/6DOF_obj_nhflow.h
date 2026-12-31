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

#ifndef SIXDOF_OBJ_NHFLOW_H_
#define SIXDOF_OBJ_NHFLOW_H_

#include"6DOF_obj_2D.h"
#include<array>


//  Fluid access of the load models (ship module) in NHFLOW: velocity at points, MPI-summed
class sixdof_fluid_nhflow : public sixdof_fluid
{
public:
    sixdof_fluid_nhflow(lexer *pp, fdm_nhf *dd, ghostcell *gc) : p(pp), d(dd), pgc(gc) {}
    void velocity(int, const double*, double*) override;
    bool depth(int, const double*, double*, int*) override;
private:
    lexer *p;
    fdm_nhf *d;
    ghostcell *pgc;
};

//  6DOF body coupled to REEF3D::NHFLOW: level set of the body on the sigma grid, direct
//  forcing, hull pressure and viscous loads, membranes (X 330), porous bodies (X 16) and
//  the wavemaker objects (X 10 4). The ship-wave mode (X 10 3) uses the 2D pressure patch.

class solver;

class sixdof_obj_nhflow : public sixdof_obj_2D
{
public:
    
    sixdof_obj_nhflow(lexer*, ghostcell*, int);
	virtual ~sixdof_obj_nhflow();
    
    void initialize_nhflow(lexer*,fdm_nhf*,ghostcell*);
    void initialize_wavemaker(lexer*,fdm_nhf*,ghostcell*,slice&,slice&);
    void hydrodynamic_forces_nhflow(lexer*, fdm_nhf*, ghostcell*,slice&,bool);
    void update_position_nhflow(lexer*, fdm_nhf*, ghostcell*,slice&, bool);
    void shipbl_step(lexer*, fdm_nhf*, ghostcell*);       // NHF_BL=2, 3 (nhflow_shipbl_apply.cpp)
    void update_wavemaker_nhflow(lexer*, fdm_nhf*, ghostcell*,slice&, int, bool);
    void ini_band(lexer*, ghostcell*);
    void solve_eqmotion_nhflow(lexer*,fdm_nhf*,ghostcell*,int,bool);
    // the loads of the stage on the body; the step of the semi-implicit scheme (A 534 1); the same with the nets (X 320) of
    // the body, solved together by iteration
    void stage_loads(lexer*,fdm_nhf*,ghostcell*,int);
    void onestep(lexer*,ghostcell*);
    void net_onestep(lexer*,fdm_nhf*,ghostcell*,int);
    void solve_eqmotion_oneway_nhflow(lexer*,ghostcell*,int,bool);
    void update_forcing_nhflow(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, double*, double*, double*, slice&, slice&, int);
    void update_forcing_nhflow_wavemaker(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, double*, double*, double*, slice&, slice&, int);
    double Hsolidface_nhflow(lexer*, fdm_nhf*, int,int,int);
    double Hpsi_nhflow(lexer*, fdm_nhf*);
    double hull_width(lexer*, fdm_nhf*);     // horizontal cell width across the hull
    void fbnormal_curv(lexer*, fdm_nhf*, double&, double&);   // curvilinear grid: horizontal part of -grad(FB)
    void forcing_kernel_nhflow(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, double*, double*, double*, slice&, int, bool);
    void target_velocity(lexer*, bool, double&, double&, double&);
    // X 15 11: direct forcing with cell and face fractions, the body in the projection (6DOF_obj_forcing_nhflow.cpp)
    void forcing_kernel_fraction(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, double*, double*, double*, slice&, int, bool);
    double cellfraction_nhflow(lexer*, fdm_nhf*, slice&, double&, double&, double&);
    void slip_velocity(lexer*, double*, double*, double*, double, double, double, double&, double&, double&);
    double linkfraction_nhflow(double, double, double, double, double, double);
    double *FNX=nullptr,*FNY=nullptr,*FNZ=nullptr;     // unit normal of the hull at the cells (X 15 11)
    void fraction_ini(lexer*, fdm_nhf*);
    void srcwall_links(lexer*, fdm_nhf*, ghostcell*, slice&, double*, double*, double*, double*, double*, double*, double);   // NHF_SRC_WALL=5: the held cells of the source hull closed in the projection
    bool fraction_reforce = false;      // after the projection: fractions only, no forcing
    // X 15 11, loads: sample distance of the pressure, the water layer between hull and sample points (G), the
    // pressure field of the loads if not d->P
    double sample_dist_nhflow(lexer*, slice&, double, double, double, double, double, double);
    double cell_depth_nhflow(lexer*, fdm_nhf*, slice&, double, double, double, double, double, double, double);
    Eigen::Matrix<double,6,6> Gdf_ = Eigen::Matrix<double,6,6>::Zero();
    bool layer_load_ = false;            // NHF_LOAD_D: loads of the source hull from outside its band, layer in Gdf_
    double dtri_[3] = {-1.0,0.0,0.0};    // 1/cell size, the lengths of the triangles in the load integration (force_calc_stl)
    double *load_P = nullptr;
    // X 15 11, coupling: the added mass of the hull on the grid from unit accelerations of the free degrees of
    // freedom (6DOF_obj_nhflow_addedmass.cpp), (M + A) a = F + A a_prev
    void added_mass_nhflow(lexer*, fdm_nhf*, ghostcell*, solver*, slice&);
    void fraction_stabilisation(lexer*);
    // the body follows an external solver (REEF3D::CORAL, 6DOF_nhflow_external.cpp): the acceleration of the body in the
    // projection of an RK stage from the velocities of its stages (stage -1: the start of the step); the load of the
    // last projection without the reaction to it, F + A a, and the added mass A
    void external_stage_velocity(lexer*, int, const Eigen::Vector3d&, const Eigen::Vector3d&);
    void external_load_implicit(Eigen::Matrix<double,6,1>&, Eigen::Matrix<double,6,6>&) const;
    bool external_implicit() const {return adf_on_;}
    Eigen::Matrix<double,6,1> ext_us_[3];
    Eigen::Matrix<double,6,6> Adf_ = Eigen::Matrix<double,6,6>::Zero();
    bool adf_on_ = false;
    double *UA=nullptr,*VA=nullptr,*WA=nullptr,*PA=nullptr,*UBA=nullptr,*VBA=nullptr,*WBA=nullptr;
    ofstream amout;
    // acceleration of the body from its velocities at the start of the last two time steps (prescribed motions)
    Eigen::Matrix<double,6,1> afd_ = Eigen::Matrix<double,6,1>::Zero(), ufd_ = Eigen::Matrix<double,6,1>::Zero();
    double tfd_ = -1.0;
    void membrane_forcing_nhflow(lexer*,fdm_nhf*,ghostcell*,double,double*,double*,double*,slice&);
    void membrane_reaction_nhflow(lexer*,fdm_nhf*,ghostcell*,double,slice&,bool);
    bool membrane_iterated();
    coral_membranes* membranes() {return pmembranes;}
    // checkpoints: the velocity and acceleration of the last step in the stabilised coupling (13 numbers), given or, from in, taken
    bool membrane_ckpt_memory(std::vector<double> &out, const double *in, size_t n=0);
    // in the state of the body (sixdof_obj::ckpt_state): the same for a sharp hull (X 15 8, 10), the added mass on the grid and
    // the accelerations of X 15 11
    void ckpt_coupling(std::vector<double>&) const override;
    void ckpt_coupling_restore(const std::vector<double>&) override;
    void membrane_reforce_nhflow(lexer*,fdm_nhf*,ghostcell*,double,double*,double*,double*,slice&);
    bool membrane_couple_nhflow(lexer*,fdm_nhf*,ghostcell*,int,double,slice&,int);
    void membrane_stabilisation(lexer*,int);
    void hull_stabilisation(lexer*,int);
    void coupling_stabilisation(lexer*,int,double,Eigen::Matrix3d,const Eigen::Matrix3d&);
    Eigen::Vector3d umem_n_=Eigen::Vector3d::Zero(), amem_n_=Eigen::Vector3d::Zero();
    double tmem_n_=-1.0;
    Eigen::Vector3d wmem_n_=Eigen::Vector3d::Zero(), almem_n_=Eigen::Vector3d::Zero();
    void update_forcing_nhflow_porous(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, double*, double*, double*, slice&, int);
    void porosity_nhflow(lexer*, fdm_nhf*, ghostcell*);
    void porous_damping_nhflow(lexer*, int);
    void ray_cast_nhflow_grid(lexer*, fdm_nhf*, ghostcell*, int*, int*, int*, double);
    
    // actuator disks of the load models (body-force propellers): momentum source of the
    // component comp (0 x, 1 y, 2 z) added to the right-hand side F (NHFLOW form, times WL)
    // patch: the source on an NHFLOW AMR patch (nhflow_amr_6dof). A disk that lies completely in
    // the computed cells of the patch is distributed with the sums of the patch (exactly T and Q on
    // the fine grid); a disk across the patch boundary uses the sums of the last level-0 call
    void actuator_source(lexer*, fdm_nhf*, ghostcell*, slice&, int, double*, bool patch=false);
    bool actuator_warned = false;
    bool actuator_warned_patch = false;
    vector<std::array<sixdof_actuator_disk::sums,3>> actuator_S0;   // level-0 sums per disk
    double nhflow_dsm() const {return DSM;}
    double nhflow_nb() const {return NB;}
    
    // X 13: signed distance of the top cell centre of every column to the hull (negative inside,
    // |phi| <= band), from the current trimesh on the grid of p (level 0 or a patch)
    void top_phi_nhflow(lexer*, fdm_nhf*, slice&, double, slice&);
    // X 13 2 (nhflow_fsf_hull): keel height (lowest crossing of the vertical ray through the column
    // centre with the trimesh), cover (1: keel below the water level WL of the column) and the body
    // velocity at the keel point; the loads of the footprint columns into the body (gravity added,
    // force file written)
    void keel_nhflow(lexer*, fdm_nhf*, slice&, slice&, slice&, slice&, slice&, slice&);
    void hull_loads_nhflow(lexer*, ghostcell*, bool, double, double, double, double, double, double, const double* =nullptr);
    // hr: the spacing of the grid relative to level 0 for the band of the loads (0: DXM of the grid / DXM of level 0;
    // the blocks of a multi-block grid have their own logical DXM)
    struct nhflow_grid { lexer *p; fdm_nhf *d; slice *WL; double hr = 0.0; };
    std::function<nhflow_grid(double,double)> amr_grid_nhflow;
    // mesh refinement with the hull as a sharp thin body (X 15 8): every grid of this rank (level 0 and the
    // patches) with the water level of the loads, for the sum of the hull loads over the leaf grids
    std::function<void(const std::function<void(const nhflow_grid&)>&)> amr_grids_nhflow;
    // multi-block grid: every quadrature point of a triangle on the grid of this rank that holds it (a hull triangle
    // reaches across the faces of the blocks), the grid of the centroid where none does
    static inline bool amr_point_grid = false;
    void amr_point_nhflow(lexer*, double, double, lexer*, fdm_nhf*, slice*, lexer*&, fdm_nhf*&, slice*&);
    // mesh refinement with placed patches (G 40 1): this rank takes the triangle with the centroid
    // (x,y) (it holds the finest grid there), instead of the level-0 subdomain test
    std::function<bool(double,double)> amr_owner_nhflow;
    
    // mesh refinement with subcycling (nhflow_amr, G 7 1, 6DOF_obj_nhflow_amr.cpp): the finest
    // level advances the body; the coarser levels step before it with a predicted copy
    // (sixdof_obj::amr_save, amr_restore)
    // external: the pose was set by the external solver (external_set_state), no RK stage
    void amr_stage(lexer*, fdm_nhf*, ghostcell*, int, bool, bool external=false);

private:
    
    void externalForces_nhflow(lexer*, fdm_nhf*, ghostcell*, double, bool);
    void netForces_nhflow(lexer*, fdm_nhf*, ghostcell*, double, bool);
    void geometry_parameters_nhflow(lexer*, fdm_nhf*, ghostcell*);
    void geometry_ls_nhflow(lexer*, fdm_nhf*, ghostcell*);
    void update_trimesh_nhflow(lexer*, fdm_nhf*, ghostcell*, bool);
    void ray_cast(lexer*, fdm_nhf*, ghostcell*);
    void allocate(lexer*,fdm_nhf*,ghostcell*);
    void deallocate(lexer*,fdm_nhf*,ghostcell*);
    void print_force(lexer*,fdm_nhf*,ghostcell*);
    void forces_nhflow(lexer*, fdm_nhf*, ghostcell*);
    void force_calc_stl(lexer*, fdm_nhf*, ghostcell*, slice&,bool);
    void loads_halo(lexer*, fdm_nhf*, ghostcell*, slice&);
    int loads_halo_ = -1;   // halo of loads_halo: -1 not tested, 0 off, 1 on
    void hydrodynamic_viscous_forces_nhflow(lexer*, fdm_nhf*, ghostcell*,slice&, double&,double&,double&,double,double,double,double,double,double,double);
    void force_calc_lsm(lexer*, fdm_nhf*, ghostcell*,slice&);
    void triangulation(lexer*, fdm_nhf*, ghostcell*);
    void reconstruct(lexer*, fdm_nhf*);
    void addpoint(lexer*,fdm_nhf*,int,int);
    void finalize(lexer*,fdm_nhf*);
    double triangle_area(lexer*,double,double,double,double,double,double,double,double,double);
    
    int *IO,*CR,*CL;
    int *vert, *nflag;
    double *fsf;
};

#endif
