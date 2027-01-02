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
Author: Tobias Martin
--------------------------------------------------------------------*/

#ifndef SIXDOF_OBJ_H_
#define SIXDOF_OBJ_H_

#include"ddweno_f_nug.h"
#include<map>
#include<array>
#include<functional>
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4.h"
#include"field4a.h"
#include"field5.h"
#include"fieldint5.h"
#include"slice4.h"
#include"sliceint5.h"
#include"vtp3D.h"
#include"geo_raycast.h"
#include"coral/pto/coral_pto_element.h"
#include"coral/pto/coral_pto_joint.h"
#include"coral/pto/coral_pto_controller.h"
#include"6DOF_rigidbody.h"
#include"6DOF_geometry.h"
#include"6DOF_load.h"
#include"6DOF_deform.h"
#include"6DOF.h"
#include<fstream>
#include<iostream>
#include<vector>
#include <Eigen/Dense>

class lexer;
class fdm;
class fdm2D;
class fdm_nhf;
class fdm_fnpf;
class ghostcell;
class reinidisc;
class coral_sixdof_mooring;
class coral_fluid_sampler;
class net_interface;
class coral_membranes;
class sixdof_motionext;
class sixdof_deform;
class sixdof_brain;
class sixdof_brain_link;
 
using namespace std;

class sixdof_obj : public ddweno_f_nug, protected vtp3D
{
public:
    
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW;
	
    sixdof_obj(lexer*, ghostcell*, int);
	virtual ~sixdof_obj();
    
    // rigid-body core: state, kinematics and time integration (solver independent)
    sixdof_rigidbody rb;
    
    // mesh refinement with subcycling (G 7 1, 6DOF_obj_amr.cpp): the coarser levels step with a
    // predicted copy of the body; the state is saved before and put back after
    void amr_save();
    // CFD: the artificial added mass of the stabilised coupling, times the displaced fluid (cfd_added_mass)
    void set_cfd_added_mass(double c) {am_cfd_ = c;}
    void amr_restore(lexer*, ghostcell*);
    void pose_update(lexer*, ghostcell*);   // Euler angles, trimesh, omega, u_fb from the rigid-body state

    // checkpoints (P 48, I 45; 6DOF_obj_ckpt.cpp): the state of the body at the end of a step (the rigid
    // body with its history, the loads of the last stage, the print times, the time index of the motion
    // files, the moorings and the load models); restore sets the pose (trimesh, body velocities) again
    void ckpt_state(lexer*, std::vector<double>&);
    bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&);
    sixdof_rigidbody rb_amr;
    bool ext_on_amr_ = false;
    Eigen::Vector3d ext_v_amr_ = Eigen::Vector3d::Zero(), ext_w_amr_ = Eigen::Vector3d::Zero();
    Eigen::Matrix<double,6,1> am_prev_amr_ = Eigen::Matrix<double,6,1>::Zero();     // am_prev_ of the predicted copy (G 7 1)
    std::vector<double> lt_amr_;    // the last step of loads_in_time of the predicted copy
    void lt_state(std::vector<double>&) const;
    void lt_state_restore(const std::vector<double>&, size_t);
    
    // surface geometry: hull triangles and pose transformation (solver independent)
    sixdof_geometry geom;
    
    // external load models (e.g. the ship module, X 350), owned by the body, and the fluid access
    // of the solver coupling during update_forces (nullptr: none)
    vector<sixdof_load*> pload;
    sixdof_fluid *pfluid = nullptr;
    
    // false: the body does not act on the water (ship module, hull_in_flow 0)
    bool hull_in_flow() const;
	
    
    
	
    void quat_matrices(lexer*);
    
    void solve_eqmotion_oneway_onestep(lexer*,ghostcell*,bool);
    
    
    
                         
                         
    double Sfx_n,Sfy_n,Sfz_n,SKx_n,SKy_n,SKz_n;
    int fictmass_ini;
    
    // print
    void saveTimeStep(lexer*,int);
    void print_parameter(lexer*,ghostcell*);
    void print_parameter(lexer*,ghostcell*,double);   // with the time of the printed state
    void print_ini_vtp(lexer*,ghostcell*);
	void print_vtp(lexer*,ghostcell*);
    void write_vtp(lexer*,double);
    int outputs_due(lexer*,double&);
    void print_lines(lexer*,int,double);
    void print_ini_stl(lexer*,ghostcell*);
	void print_stl(lexer*,ghostcell*);
    void write_stl(lexer*,double);
	void update_fbvel(lexer*,ghostcell*);
    
    
    
    
    double &Mass_fb;   // = rb.mass
    double Vfb, Rfb;
    

    // external dynamics (6DOF_external.h, e.g. REEF3D::CORAL): pose and velocity from the external
    // solver, the fluid loads and the added mass to it (6DOF_obj_external.cpp)
    void external_set_state(const Eigen::Vector3d&, const Eigen::Matrix3d&, const Eigen::Vector3d&, const Eigen::Vector3d&);
    void external_fluid_load(lexer*, Eigen::Matrix<double,6,1>&) const;
    // the load models (ship module, X 350) in the loads F for the external solver, at the time t of the loads; A: the added
    // mass blocks A[n6DOF*N + m] that go over with F (empty: none, a model with an added mass of its own makes them unless keep)
    void external_load_models(lexer*, double t, sixdof_fluid*, Eigen::Matrix<double,6,1> &F, std::vector<Eigen::Matrix<double,6,6>> &A, int N, bool keep=false);
    void external_unused(lexer*, const char*) const;

    // contacts with the particles of REEF3D::DEM (6DOF_obj_forces.cpp, see sixdof::contact_body)
    bool contact_body(sixdof::contact_hull&) const;
    void contact_load(const double*, const double*);
    void external_properties(double&, Eigen::Vector3d&, Eigen::Matrix3d&, Eigen::Matrix3d&) const;
    const Eigen::Matrix<double,6,6> &external_added_mass() const {return Aadd_;}
    bool external_added_mass_on() const {return am_on_;}
    bool external_on() const {return ext_on_;}
    
    // distributed loads (REEF3D::CORAL fluid_member): the hull forces of the load integration binned
    // along an axis a + s e, 0 <= s <= L, n strips (this rank's part); points beyond the ends to the end
    // strips
    void external_strips_set(const Eigen::Vector3d &a, const Eigen::Vector3d &e, double L, int n);
    bool external_strips_on() const {return strip_n_>0;}
    void external_strips_zero();
    void external_strips_add(double x, double y, double z, double fx, double fy, double fz)
    {
        if(strip_n_<=0)
        return;
        const double s = (x - strip_a_(0))*strip_e_(0) + (y - strip_a_(1))*strip_e_(1) + (z - strip_a_(2))*strip_e_(2);
        int k = int(s/strip_L_*strip_n_);
        k = k<0 ? 0 : (k>=strip_n_ ? strip_n_-1 : k);
        strip_F_[3*k] += fx;
        strip_F_[3*k+1] += fy;
        strip_F_[3*k+2] += fz;
    }
    // the pressure force -p n of the flat triangle a b c, p linear through the values pm at the edge
    // midpoints (ab, bc, ca; the 3-point rule of the load integration), split exactly at the strip
    // boundaries: the strip loads do not depend on the size of the STL triangles
    // (F: the strips the force goes to, strip_F_ if not given)
    void external_strips_tri(const double a[3], const double b[3], const double c[3], const double pm[3],
                             double nx, double ny, double nz, double *F=nullptr);
    // FNPF: the strips without the acceleration of the body + the acceleration times the strips of its unit modes
    void external_strips_acceleration();
    const std::vector<double> &external_strips() const {return strip_F_;}

    // prescribed deformation (X 195, undulatory swimming, 6DOF_obj_deform.cpp): the time of the
    // deformation for stage iter of the body (t^n + c_iter dt of its RK scheme), before its pose update
    void deform_stage(lexer*, int);
    bool deform_on() const {return fish_!=nullptr;}
    // X 198: the end of the step (the discrete recoil correction at t^n of the next step)
    void deform_step_end();


    // read-only access for the SFLOW mesh refinement (sflow_amr)
    int amr_tricount() const {return tricount;}
    double **amr_tri(int d) {return d==0?tri_x:(d==1?tri_y:tri_z);}
    double amr_u(int n) const {return u_fb(n);}
    double amr_c(int n) const {return c_(n);}
    double amr_ramp_draft(lexer *p) {return ramp_draft(p);}

    // ship waves with the STL hull (X 411 2, 6DOF_obj_ray2D.cpp): the draft as the volume of the hull on the cells, on
    // the grid of the lexer (level 0 and the patches of sflow_amr); threads: 0 one after the other, else on so many threads
    // (the windows of SFLOW on a device)
    static bool volume_draft(lexer*);
    void hull_volume(lexer*, double wl, int a0, int a1, int b0, int b1, int num, const int *list, slice &d, int threads=0);
    double volume_sign = 0.0;
    std::vector<double> vbuf;
    // ... X 411 3, with the pressure of the weight (X 402 1): smoothed with the depth of the hull (6DOF_obj_soft_draft.cpp);
    // whole_draft: the draft of the cells has the outline of the hull in it (volume_draft, or soft_draft)
    static bool soft_draft(lexer*);
    static bool whole_draft(lexer*);
    void soft_build(lexer*, ghostcell*);
    bool soft_slices(double wl);
    void soft_box(double&, double&, double&, double&) const;    // the rectangle around the smoothed hull (x0, x1, y0, y1)
    bool soft_water(lexer*, int ii, int jj) const;
    double soft_at(double x, double y) const;
    void soft_volume(lexer*, int a0, int a1, int b0, int b1, slice &d);
    bool soft_on = false;
    struct soft_hull
    {
    // the volume of the smoothed hull below the still water level per point, in the axes of the ship (origin cx, cy, heading
    // cs, sn), points a0..a0+nx-1, b0..b0+ny-1 times h; fine: m points per spacing
    double cx = 0.0, cy = 0.0, cs = 1.0, sn = 0.0, h = 1.0;
    int a0 = 0, b0 = 0, nx = 0, ny = 0;
    std::vector<double> V;
    double f = 1.0;                         // ... times f
    // its slices before the smoothing, T the draft; land: 1 water, 0 land; vol: the volume over the water
    std::vector<std::vector<double>> F;
    std::vector<unsigned char> land;
    std::vector<double> C;                  // all slices together
    double T = 0.0, vol = 0.0, hw = 0.0;    // hw: the depth of the water
    std::map<int,std::vector<double>> fine;
    // the hull it was made for
    bool body = false;
    int num = 0;
    Eigen::Matrix3d B = Eigen::Matrix3d::Zero();
    double z0 = 0.0;
    };
    soft_hull soft;

    // the hull triangles (X 185) are sized for the horizontal spacing times amr_hfac: the finest
    // level of a refinement zone around the body (set before the initialisation)
    double &amr_hfac;   // = geom.amr_hfac
    // and for the vertical spacing times amr_vfac: the finest level when it doubles the sigma
    // layers (FNPF and NHFLOW G 6 1)
    double &amr_vfac;   // = geom.amr_vfac

protected:

    void ini_fbvel(lexer*, ghostcell*);
    void maxvel(lexer*, ghostcell*);
    
    void ini_mooring(lexer*, ghostcell*);
public:
    void lines_in_water(std::shared_ptr<coral_fluid_sampler> w) {pwater = std::move(w);}
protected:
    void mooringForces(lexer*,  ghostcell*, double);
    void update_forces(lexer*);
    
    double ramp_vel(lexer*);
    double ramp_draft(lexer*);
    
    void objects_create(lexer*, ghostcell*);
    void piston(lexer*, ghostcell*,int,double);
    void flap_double(lexer*, ghostcell*,int,double);
   
    void ini_parallel(lexer*, ghostcell*);
    
    
	
    void geometry_stl(lexer*, ghostcell*);
    void geometry_parameters_surface(lexer*, ghostcell*, double);   // mass properties from the surface triangles
	void geometry_f(double&,double&,double&,double&,double&,double&,double&,double&,double&);
    
    // force
    
    
    void iniPosition_RBM(lexer*, ghostcell*);
    

    // right-hand side of the rigid-body equations incl. prescribed motions (sixdof_motionext)
    void get_trans(lexer*, ghostcell*);
    void get_rot(lexer*);
    
    
    void rk2(lexer*, ghostcell*,int);
    void rk3(lexer*, ghostcell*,int);
    void bed_friction(lexer*, const Eigen::Vector3d&, double);     // X 51
    void rkls3(lexer*, ghostcell*,int);
    void rkmid(lexer*, ghostcell*,int);
    
    // prescribed motion (motion file): the stage of the integrator ends at p->simtime + cend*p->dt
    void motion_stage_begin(lexer*, double cend);
    void motion_stage_end(lexer*);

   
   // ray cast 3D: geometry core kernels
    geo_raycast georay;
    
    // Raycast 3D
    // surface triangles: references into geom
    double **&tri_x,**&tri_y,**&tri_z,**&tri_x0,**&tri_y0,**&tri_z0;
    int &entity_sum;
    int *&tstart,*&tend;
    double xs,xe,ys,ye,zs,ze;
    int count, rayiter;
    double epsifb;
    const double epsi; 
    
    net_interface *pnetinter;
    coral_membranes *pmembranes = nullptr;   // impermeable membranes (X 330)
    
    int reiniter;
    
    
    
    
    double zmin,zmax;
    double NB;
    
    
    double A,Ax,Ay,Az;
    double Fx,Fy,Fz;
    
    double xp1,xp2,yp1,yp2,zp1,zp2;
    double sgnx,sgny,sgnz;
    double xloc,yloc,zloc;
	double xlocvel,ylocvel,zlocvel;
    double etaval,hspval;
    
    // -----
    

    
    // -----
    
    /* Rigid body state: references into the core (rb), so that the geometry, forcing and force
       routines keep their names
        - e: quaternions
        - h: angular momentum in body-fixed coordinates
        - c: position of mass centre in inertial system
        - p: linear momentum in inertial system
    */
    Eigen::Vector3d &p_, &c_, &h_, &dc_;
    Eigen::Vector4d &e_;
    Eigen::Matrix3d &R_, &I_, &quatRotMat;
    Eigen::Vector3d &omega_B, &omega_I;
    double &phi, &theta, &psi;
    
    Eigen::Matrix<double, 6, 1> u_fb;
    
    // external dynamics: velocity and angular velocity (inertial) of the external solver
    bool ext_on_ = false;
    Eigen::Vector3d ext_v_ = Eigen::Vector3d::Zero(), ext_w_ = Eigen::Vector3d::Zero();
    
    // strips of the distributed loads (external_strips_*); strip_collect_: the load integration of the
    // body's own loads is running (not an added-mass block)
    Eigen::Vector3d strip_a_ = Eigen::Vector3d::Zero(), strip_e_ = Eigen::Vector3d::UnitZ();
    double strip_L_ = 1.0;
    int strip_n_ = 0;
    std::vector<double> strip_F_;
    std::vector<double> strip_A_;   // FNPF: the strips of the unit accelerations (6 blocks of strip_F_)
    bool strip_collect_ = false;
    
    int &tricount, &entity_count;   // = geom
    
    double Uext, Vext, Wext, Pext, Qext, Rext;
    
    
    // extmotion
    sixdof_motionext *pmotion;
    
    // forces
    int **tri, **facet, *confac, *numfac,*numpt;
	double **ccpt, **pt, *ls;
	double   dV1,dV2,C1,C2,mi;
	int numtri,numvert, numtri_mem, numvert_mem;
	int countM,n,nn;
	int ccptcount,facount,check;
	int polygon_sum,polygon_num,vertice_num;
	const double zero,interfac;
    double eps;
    
    double x1,x2,x3,x4,y1,y2,y3,y4,z1,z2,z3,z4;
    double xc,yc,zc;
    double nx,ny,nz,norm;
    double nxs,nys,nzs;
    double uval,vval,wval,pval,viscosity,density,phival;
    double du,dv,dw;
    double at,bt,ct,st;
    char name[100];
	
    
    int triangle_token,printnormal_count;
    
    double alpha[3],gamma[3],zeta[3];
    
    
    // Parallel	
	double *xstart, *xend, *ystart, *yend, *zstart, *zend;
   

    // Print
    double curr_time;
    double printtime,printtimenormal;
    double *printtime_wT;
    double *printtime_wF=nullptr;   // next print time of each P 185 window (SFLOW, NHFLOW); printtime_wT: P 35
    int nCorr;
    int q,iin;
    float ffn;
    int offset[100];
    ofstream printpos,printforce,printvel;
    
    // Forces
    double Xext, Yext, Zext, Kext, Mext, Next;
    double Fcon[6] = {0.0,0.0,0.0,0.0,0.0,0.0};     // contacts with the particles of REEF3D::DEM
    Eigen::Vector3d &Ffb_, &Mfb_;   // = rb.F, rb.M
    double Xe, Ye, Ze, Ke, Me, Ne;
    
    // porous floating body: drag reaction of the fluid on the skeleton (X 16)
    double Xd, Yd, Zd, Kd, Md, Nd;
    double Apor_fb, Bpor_fb;
    double Dpor_t, Dpor_r[3];

    // Mooring
	vector<double> X311_xen, X311_yen, X311_zen;
	vector<coral_sixdof_mooring*> pmooring;
    std::shared_ptr<coral_fluid_sampler> pwater;   // the water at points, for the dynamic mooring lines (X 310 3)
	vector<double> Xme, Yme, Zme, Kme, Mme, Nme;    
    
    // Net Forces
    vector<double> Xne, Yne, Zne, Kne, Mne, Nne;   

    // Number
    int n6DOF;
    
    // Wavemaker
    double xwm1,zwm1,xwm2,zwm2;
    double *uwm,*wwm;
    
    void read_format_piston(lexer*,ghostcell*);
    void read_format_flap(lexer*,ghostcell*);
    void read_format_flap_double(lexer*,ghostcell*);
    
    double ts,te;
    double f0;
    int timecount,timecount_old;
    
    // wavemaker kinematics (X 170, X 172) at the time of the RK stage: wm_sample interpolates column
    // col of wavemaker.dat between the bracketing samples (B 118 on displacement and velocity),
    // wm_u is the paddle velocity at (x,z); wm_tri0 the first triangle of the paddle
    void wm_sample(lexer*, double, int, double&, double&);
    double wm_u(lexer*, double, double) const;
    double wm_v1=0.0, wm_v2=0.0;
    int wm_tri0=0;
    int rowcount,colcount;
    int colnum;
    int ptnum;
    double **kinematics;
    
    double DSM;
    
    // FNPF: classical RK4 stage derivatives and the added-mass coupling
    void rk4(lexer*, ghostcell*, int);
    void apply_added_mass(lexer*, const Eigen::Matrix<double,6,6>* = nullptr);
    void finish_added_mass(const Eigen::Matrix<double,6,1>&, const Eigen::Matrix3d&, const Eigen::Vector3d&, const bool*);
    bool p_fixed_dof(lexer*, int);
    Eigen::Matrix<double, 6, 6> Aadd_;
    // the acceleration of the last solve with added mass (free DOFs; translation and rotation, inertial frame)
    Eigen::Matrix<double,6,1> acc_ = Eigen::Matrix<double,6,1>::Zero();
    bool am_on_ = false;

    // CFD: the explicit coupling of a light body stabilised with an artificial added mass A
    // (am_cfd_ times the displaced fluid, cfd_added_mass): (M + A) a = F + A a_prev, a_prev the
    // acceleration of the last stage; 0 off (set by cfd_amr)
    double am_cfd_ = 0.0;
    double bed_normal_ = 0.0, bed_share_ = 1.0;     // X 51: force on the foundation, share of the friction in the momentum
    Eigen::Matrix<double,6,1> am_prev_ = Eigen::Matrix<double,6,1>::Zero();
    // the time of the loads am_prev_ was solved with, the time of the loads and the number of the
    // current stage, and for every stage of the step its accelerations of the last two time steps and
    // their running mean: the rate of change of the acceleration in time (cfd_added_mass)
    struct am_history
    {
        double t = 0.0;
        int n = 0;
        Eigen::Matrix<double,6,1> a[3][2];      // [stage][0 the last time step, 1 the one before]
        double ts[3][2] = {{0.0,0.0},{0.0,0.0},{0.0,0.0}};
        Eigen::Matrix<double,6,1> am[3];        // running mean of the accelerations of the stage
        double dtl[3] = {0.0,0.0,0.0};          // the time step of the last one
        int ns[3] = {0,0,0};
    };
    am_history am_h_, am_h_amr_;
    double am_tnow_ = 0.0;
    int am_iter_ = 0;
    void cfd_added_mass(lexer*);
    void lagged_added_mass(lexer*, const Eigen::Matrix<double,6,6>&);     // NHFLOW X 15 11, CFD X 14 11
    // CFD X 14 11: the added mass of the hull on the grid (sixdof_obj_cfd::added_mass_cfd), inertial frame,
    // moments about the centre of gravity; it replaces the artificial one of cfd_added_mass once it is there
    Eigen::Matrix<double,6,6> Acfd_ = Eigen::Matrix<double,6,6>::Zero();
    bool acfd_on_ = false;
    
    // the last step of sixdof_obj_cfd::loads_in_time: its loads without the reaction to the acceleration, their change per
    // time, the pose of the hull, the times of the last two steps and how many there are (0 to 2)
    Eigen::Matrix<double,6,1> lt_F_ = Eigen::Matrix<double,6,1>::Zero();
    Eigen::Matrix<double,6,1> lt_D_ = Eigen::Matrix<double,6,1>::Zero();
    Eigen::Vector3d lt_c_ = Eigen::Vector3d::Zero();
    Eigen::Matrix3d lt_R_ = Eigen::Matrix3d::Identity();
    Eigen::Matrix<double,6,1> lt_dF_ = Eigen::Matrix<double,6,1>::Zero();   // what the last step was taken on by
    double lt_t_[2] = {0.0,0.0};
    int lt_n_ = 0;
    
    // X 197: A from the added mass of the equivalent ellipsoid of the hull (2D: elliptic cylinder),
    // body frame, about the CoG (am_ell_: the ellipsoid in the box of the hull, its centre off the
    // CoG couples translations and rotations), plus the fluid inside the hull, instead of the displaced
    // fluid alone: a slender body (a fish) has a lateral added mass of many times its mass
    Eigen::Matrix<double,6,6> am_ell_ = Eigen::Matrix<double,6,6>::Zero();
    bool am_ell_on_ = false;
    
    // X 198: fluid-momentum coupling: the rigid-body velocity (U, omega) fitted to the predicted
    // velocity of the stage in the hull region (weights rho (2H - 1) dV, deformation velocity removed)
    Eigen::Matrix<double,6,1> mom_fit_ = Eigen::Matrix<double,6,1>::Zero();
    bool mom_ok_ = false;
    // ... the discrete recoil correction of a deforming body (X 195, sixdof_deform::correction): its
    // value at the start of the step (n), the register of the RK stage (k), the rates of the last
    // stage (low-storage RK3)
    double dcn_[6] = {0,0,0,0,0,0}, dck_[6] = {0,0,0,0,0,0}, dcr_[3] = {0,0,0};
    bool dc_on_ = false;
    double dc_amr_[6+6+3+6] = {};      // amr_save: the correction, dcn_, dck_ (first 3), dcr_

    void added_mass_ellipsoid(lexer*);

    // FNPF with several bodies (X 20 > 1): apply_added_mass only assembles the body's block
    // (Lc_, rc_), fnpf_6DOF solves the system of all bodies with the cross added mass and
    // hands the accelerations back (finish_added_mass)
    bool am_coupled_ = false, am_assembled_ = false;
    Eigen::Matrix<double,6,6> Lc_;
    Eigen::Matrix<double,6,1> rc_;
    Eigen::Matrix3d IIc_;
    Eigen::Vector3d gyroc_;
    bool fixedc_[6] = {false,false,false,false,false,false};

    // FNPF and NHFLOW: power take-off (X 500 - X 508, X 510, coral/reef3d/coral_sixdof_pto.cpp; elements in coral/pto)
    template<class P> void ckpt_fields(lexer*, P&);
    void ini_pto(lexer*, ghostcell*);
    void pto_forces(lexer*, ghostcell*, int);
    void pto_implicit(lexer*, Eigen::Matrix<double,6,6>&, Eigen::Matrix<double,6,1>&);
    void pto_stability_check(lexer*);
    void pto_ckpt_state(std::vector<double>&) const;      // checkpoints (P 48, I 45)
    bool pto_ckpt_restore(const std::vector<double>&);
    coral::pto_joint_prismatic pto_joint_;
    coral::pto_composite pto_;
    std::vector<std::unique_ptr<coral::pto_controller>> pto_ctrl_;
    void pto_tuned_passive(lexer*, ghostcell*);
    coral::pto_state pto_s_;
    coral::pto_output pto_out_;
    bool pto_on_ = false, pto_implicit_ = false, pto_warned_ = false;
    double pto_E_ = 0.0, pto_Estep_ = 0.0;
    double pto_Eloss_ = 0.0, pto_Elossstep_ = 0.0;     // dissipated in the drive-train losses (X 510)
    int pto_rk_ = 3;   // RK scheme of the body: 2 (NHFLOW A 510 2, FNPF A 310 5), 3 (TVD RK3), 4 (FNPF A 310 4)
    void pto_rk(int, double&, double&) const;
    ofstream printpto;
    
    // prescribed deformation (X 195): kinematics, velocity of the deformation at a point (inertial
    // frame), the power of the body on the fluid by the deformation (load integration), log
    sixdof_deform *fish_ = nullptr;
    double fish_t_amr_ = 0.0;
    double fish_power_ = 0.0;

    // X 34 2: the acceleration of the body from its velocities u_fb of the last two time steps (the
    // loads take the pressure of the probe points to the hull with it, forces_stl)
    Eigen::Matrix<double,6,1> x34_acc_ = Eigen::Matrix<double,6,1>::Zero();
    Eigen::Matrix<double,6,1> x34_uprev_ = Eigen::Matrix<double,6,1>::Zero();
    double x34_time_ = -1.0e20;
    // deforming body (X 195): the deformation velocity at the triangles at the last time step and their
    // acceleration over it, the part of the acceleration of the hull that x34_acc_ does not hold
    std::vector<Eigen::Vector3d> x34_vdef_, x34_adef_;
    void deform_setup(lexer*, ghostcell*);
    void deform_time(double);
    Eigen::Vector3d deform_vel(double, double, double) const;
    void print_fish(lexer*, double);
    ofstream printfish;
    
    // the tail beats of a deforming body (patch 0038): each step the energy the deformation puts into the water, the
    // speed, the gait and the tail; at the end of a tail beat (the phase of the undulation through a multiple of 2 pi)
    // one line of REEF3D_6DOF_fish_beats: the power, the cost of transport, the Strouhal and swimming numbers
    void fish_beats(lexer*, double);
    void fish_beats_state(std::vector<double>&) const;
    void fish_beats_restore(const std::vector<double>&);
    ofstream printbeats;
    int fb_n_ = 0;                              // the beats written
    bool fb_on_ = false;                        // a beat started
    double fb_k_ = 0.0, fb_t0_ = 0.0, fb_T_ = 0.0, fb_E_ = 0.0, fb_Ux_ = 0.0, fb_f_ = 0.0, fb_a_ = 0.0;
    double fb_tmin_ = 0.0, fb_tmax_ = 0.0;
    Eigen::Vector3d fb_c0_ = Eigen::Vector3d::Zero();
    
    // lateral line (X 194 id n d): probes a distance d outside the hull on both sides of n stations
    // along the body axis, as material points of the body frame (axial x, lateral l, third axis v),
    // and the station (s/L from the head) and side; the CFD coupling samples the fluid there
    void lateral_line_setup(lexer*);
    Eigen::Vector3d lateral_line_point(int, double, double) const;      // inertial frame
    double ll_dx_ = 0.0;
    std::vector<Eigen::Vector3d> ll_pts_;
    std::vector<double> ll_s_;
    std::vector<int> ll_side_;
    ofstream printll;
    
    // brain (X 193): the senses of each step, the decisions as gait targets (X 199) of the deforming
    // body, kept for the checkpoint; log
    sixdof_brain *brain_ = nullptr;
    std::vector<sixdof_deform::gait_target> gait_in_, gait_brain_;
    void brain_setup(lexer*);
    
    // checkpoint of the state of a coupling between the steps (sixdof_obj_cfd: X 198)
    virtual void ckpt_coupling(std::vector<double>&) const {}
    virtual void ckpt_coupling_restore(const std::vector<double>&) {}
    void brain_update(lexer*, ghostcell*, const std::vector<double>*, const std::vector<double>* =nullptr,
                      const std::vector<double>* =nullptr);
    sixdof_brain_link *brain_link_ = nullptr;        // external brain (X 191), rank 0
    bool brain_due(lexer*) const;
    int ear_n_ = -1;                                 // its ear in the underwater sound (W 60)
    void ear_place();
    ofstream printbrain;
};

#endif
