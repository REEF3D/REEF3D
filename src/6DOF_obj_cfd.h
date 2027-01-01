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

#ifndef SIXDOF_OBJ_CFD_H_
#define SIXDOF_OBJ_CFD_H_

#include<array>
#include<map>
#include"6DOF_obj.h"
#include"amr_grid_lookup.h"
#include"6DOF_reini_device.h"
#include<functional>
#include<vector>

class reinidisc_f;
class solver;
class field1;
class field2;
class field3;
class field4;

//  Fluid access of the load models (ship module) in REEF3D::CFD: velocity interpolated from the
//  staggered velocity fields
class sixdof_fluid_cfd : public sixdof_fluid
{
public:
    sixdof_fluid_cfd(lexer *pp, fdm *aa, ghostcell *gc) : p(pp), a(aa), pgc(gc) {}
    void velocity(int, const double*, double*) override;
private:
    lexer *p;
    fdm *a;
    ghostcell *pgc;
};

//  6DOF body coupled to REEF3D::CFD: level set of the body on the Cartesian grid, direct
//  forcing and surface force integration (X 60 1 STL triangles, 2 level-set triangulation).

class sixdof_obj_cfd : public sixdof_obj
{
public:
    
    sixdof_obj_cfd(lexer*, ghostcell*, int);
	virtual ~sixdof_obj_cfd();
    
    void solve_eqmotion_cfd(lexer*,fdm*,ghostcell*,int,bool);
    void initialize_cfd(lexer*,fdm*,ghostcell*);
    void update_forcing(lexer*, fdm*, ghostcell*,field&,field&,field&,field&,field&,field&,int);
    // the forcing weights of the solids and the topography at the faces in this stage (a->fbh1-3 of
    // ghostcell::solid_forcing), set by sixdof_cfd and cfd_amr_6dof for update_forcing: the weight of
    // a face of the body is limited so that the weights of the solids and of all bodies at the face
    // add up to 1 at most (a body that reaches into a solid or into another body)
    field *sfh[3] = {nullptr,nullptr,nullptr};
    void hydrodynamic_forces_cfd(lexer*, fdm*, ghostcell*,field&,field&,field&,int,bool);
    void loads_in_time(lexer*, fdm*, ghostcell*, field&, field&, field&, int);
    void update_position_3D(lexer*, fdm*, ghostcell*, bool);
    
    // X 14 11: the added mass of the hull on the grid, after the projection of the step with its matrix
    // (6DOF_obj_cfd_addedmass.cpp)
    void added_mass_cfd(lexer*, fdm*, ghostcell*, solver*);
    // ... with a solve of its own (cfd_amr::body_added_mass: over all grids of the mesh refinement)
    typedef std::function<double(double,double,double,int)> am_unit;    // the unit motion: velocity c at (x,y,z)
    typedef std::function<int(int,const am_unit&)> am_solve;
    typedef std::function<field&(int,fdm*)> am_pres;
    void added_mass_run(lexer*, fdm*, ghostcell*, const am_solve&, const am_pres&);
    // ... several bodies (X 20 > 1), this one with a free degree of freedom: the shares of the faces that this body took in
    // the forcing of the stage on each grid (update_forcing; fbw1-3 is the sum over the bodies)
    bool am_several(lexer*);
    void am_share_get(lexer*, const fdm*, int, field&);     // into a field, 0 elsewhere
    void am_share_clean(const std::vector<const fdm*>&);    // only the grids that are there are kept
    
    // lateral line (X 194): pressure and velocity relative to the hull at the probes, printed with
    // the body output
    void lateral_line(lexer*, fdm*, ghostcell*);
    // vision of the brain (X 193): the distances along its rays to the walls of the domain and the solids
    std::vector<double> vision(lexer*, fdm*, ghostcell*);
    // the nostrils of the brain (X 212): the scent (the concentration) at two points ahead of the snout
    void nose(lexer*, ghostcell*);
    
    // X 198: fluid-momentum coupling (6DOF_obj_cfd_momentum.cpp): the rigid-body motion fitted to the
    // predicted velocity of the stage in the hull region gives the loads of the body
    void momentum_fit(lexer*, fdm*, ghostcell*, field&, field&, field&, int);
    void momentum_deform(lexer*, fdm*, ghostcell*);
    // ... in parts for the mesh refinement (cfd_amr: the predicted velocity of the patches of the
    // finest level): begin, add the grids, end (sums over the ranks, the solve)
    void momentum_fit_begin(lexer*, int);
    void momentum_fit_add(lexer*, fdm*, field&, field&, field&);
    void momentum_fit_end(lexer*, ghostcell*);
    void momentum_deform_begin();
    void momentum_deform_add(lexer*, fdm*);
    void momentum_deform_end(lexer*, ghostcell*);
    template<class G> void momentum_acc(lexer*, fdm*, G, Eigen::Matrix<double,6,6>&, Eigen::Matrix<double,6,1>&);
    Eigen::Matrix<double,6,1> momentum_solve(lexer*, ghostcell*, Eigen::Matrix<double,6,6>&, Eigen::Matrix<double,6,1>&, bool&);
    Eigen::Matrix<double,6,6> mf_N_ = Eigen::Matrix<double,6,6>::Zero();
    Eigen::Matrix<double,6,1> mf_b_ = Eigen::Matrix<double,6,1>::Zero();
    double mf_c1_ = 0.0, mf_c2_ = 1.0, mf_tn_ = 0.0;
    bool mf_start_ = false, mf_first_ = true;
    void ckpt_coupling(std::vector<double>&) const override;
    void ckpt_coupling_restore(const std::vector<double>&) override;
    void momentum_loads(lexer*, int);
    void momentum_refit(lexer*, fdm*, ghostcell*, field&, field&, field&);
    void momentum_refit_set(lexer*, ghostcell*);
    
    // actuator disks of the load models (body-force propellers): acceleration of the fluid,
    // added to the forcing terms fx, fy, fz of the stage (water part of the cells outside the body)
    void actuator_forcing(lexer*, fdm*, ghostcell*, field&, field&, field&);
    
    // N 60 on one rank, no solids and no bed: the body in a box of cells around the hull (6DOF_obj_cfd_box.cpp). ready: the
    // fields of the whole grid have been made once. The forcing of the stage: the faces, the weights w, the velocities of
    // the body ub, u += w (ub - u); shell: the cells whose velocities the loads read
    bool box_on(lexer*) const;
    bool box_ready(lexer*, fdm*) const;
    void box_forced(lexer *p) {if(box_state==1) box_state = 2;}
    void forcing_box(lexer*, fdm*, ghostcell*);
    void forcing_fields(lexer*, field&, field&, field&, field&, field&, field&, int iter);
    const std::vector<int>& forcing_cells(int d) const {return flist_[d];}
    const std::vector<double>& forcing_weights(int d) const {return fwgt_[d];}
    const std::vector<double>& forcing_velocities(int d) const {return fvel_[d];}
    const std::vector<int>& forcing_shell() const {return shell_;}

    using sixdof_obj::print_vtp;

    // mesh refinement (cfd_amr, 6DOF_obj_cfd_amr.cpp): the level set of the body on the grid of a
    // patch, the cells around the patch included, with the workspace of that grid; both work in
    // the box of the body on the grid (box: is, ie, js, je, ks, ke, set by ray_cast_amr)
    void ray_cast_amr(lexer*, fdm*, ghostcell*, fieldint5&, fieldint5&, fieldint5&, int*);
    void reini_amr(lexer*, fdm*, ghostcell*, field&, reinidisc_f*, field4a&, field4a&, field4a&, const int*);
    // ... the loads (X 60 1) from the finest grid at each hull triangle (set by cfd_amr, G 7 1)
    const amr_grid_lookup *amr_loads = nullptr;
    // ... G 7 1: the level-0 cells under the patches (1, per cell of the level-0 arrays): the
    // predicted copy of level 0 does not force the body there (set by cfd_amr for its step)
    const char *amr_cover = nullptr;
    const double *amr_own = nullptr;    // several bodies: the number of the nearest body of the level-0 cells (sixdof_cfd::fbown)
    // ... G 7 1: stage iter of the body with the step of a level (p->dt): the loads of its last
    // stage, the pose and the body velocities (the hull is cast on the patches, not on level 0)
    void amr_stage_cfd(lexer*, fdm*, ghostcell*, int);
    // ... G 7 1: the loads of the pressure of the last synchronisation, which forces_stl adds to those of the
    // pressure of the finest level (cfd_amr::sync_loads: begin, the loads again, end)
    void amr_sync_begin();
    void amr_sync_end();
    void amr_sync_zero() { lt_F_ -= amr_sync_; amr_sync_.setZero(); }

private:
    
    // G 7 1: the loads of the pressure of the last synchronisation; the loads before the one that is made
    Eigen::Matrix<double,6,1> amr_sync_ = Eigen::Matrix<double,6,1>::Zero();
    Eigen::Matrix<double,6,1> amr_sync_before_ = Eigen::Matrix<double,6,1>::Zero();
    Eigen::Matrix<double,6,1> amr_sync_last_ = Eigen::Matrix<double,6,1>::Zero();

    // X 14 11: the loads of the pressure of a unit acceleration, the face velocities of the unit motion, the
    // pressures of the last solves and the log
    int added_mass_solve(lexer*, fdm*, ghostcell*, solver*, int, const am_unit&);
    void added_mass_loads(lexer*, fdm*, ghostcell*, const am_pres&, int, double*);
    void amr_loads_mine(lexer*, std::vector<char>&);
    field1 *am_u_ = nullptr;
    field2 *am_v_ = nullptr;
    field3 *am_w_ = nullptr;
    field4 *am_p_[6] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
    struct am_face
    {
        int q;          // the face in the array of the field
        double w;
    };
    typedef std::array<std::vector<am_face>,3> am_faces;
    std::map<const fdm*,am_faces> am_share_;
    ofstream amout_;
    
    void externalForces_cfd(lexer*, fdm*, ghostcell*, double, bool);
    void netForces_cfd(lexer*, fdm*, ghostcell*, double, bool);
    double Hsolidface(lexer*, fdm*, int,int,int);
    void face_normal(lexer*, fdm*, int, double&, double&, double&);
    double cover_share(lexer*, fdm*, int, double);
    double Hsolidface_t(lexer*, fdm*, int,int,int);
    void geometry_parameters(lexer*, fdm*, ghostcell*);
    void geometry_ls(lexer*, fdm*, ghostcell*);
    void forces_stl(lexer*, fdm*, ghostcell*,field&,field&,field&,int,bool);
    void forces_lsm(lexer*, fdm*, ghostcell*,field&,field&,field&,int,bool);
    void triangulation(lexer*, fdm*, ghostcell*, field&);
    void reconstruct(lexer*, fdm*, field&);
    void addpoint(lexer*,fdm*,int,int);
    void forces_lsm_calc(lexer* p, fdm *a, ghostcell *pgc,int,bool);
    void update_trimesh_3D(lexer*, fdm*, ghostcell*, bool);
    void ray_cast(lexer*, fdm*, ghostcell*);
    void reini_RK2(lexer*, fdm*, ghostcell*, field&);
    void hull_cells(lexer*, ghostcell*, int, int*);      // the cells around the hull that reini_RK2 needs
    
    // the level set of the body (fb) after its last ray cast and reinitialisation on the grid fbc_a,
    // with the triangles of that cast: a body that has not moved (a fixed body, X 11 0 0 0 0 0 0)
    // takes it instead of a new cast at every stage (update_trimesh_3D)
    bool fb_unchanged(lexer*, fdm*, ghostcell*);
    void fb_store(lexer*, fdm*);
    vector<double> fbc_tri, fbc_v;
    const fdm *fbc_a = nullptr;
    
    void box_place(lexer*, int*, int*);
    bool box_sides(lexer*, const int*, int m=4) const;     // m: cells from the side that its ghost cells see
    void box_begin(lexer*, fdm*);
    void box_shell(lexer*, fdm*);
    void cast_box(lexer*, fdm*, ghostcell*);
    void reini_box(lexer*, fdm*, ghostcell*);
    int box_b[6] = {0,0,0,0,0,0}, box_h[6] = {0,0,0,0,0,0};     // band and hull now
    int box_w[6] = {0,0,0,0,0,0};                               // the hull now and before: the cells to write
    int box_state = 0;                                          // 1: the cast of the whole grid is made, 2: its forcing too
    const fdm *box_a = nullptr;
    std::vector<int> rcell_, shell_, flist_[3];
    std::vector<double> rval_, fwgt_[3], fvel_[3];
    std::vector<unsigned char> mark_;
    sixdof_reini_device rdev_;
    std::vector<int> trng_[3], tlist_, tfirst_;                 // the cells under the triangles, the triangles of the slabs

    fieldint5 cutl,cutr,fbio;
    reinidisc *prdisc;
    field4a f, frk1, L, dt;
    fieldint5 vertice, nodeflag;
    field5 eta;
    
    void actuator_point(lexer*, int, Eigen::Vector3d&, double&);
    double actuator_fluid_fraction(lexer*, fdm*, int);
    bool actuator_warned = false;
};

#endif
