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

#ifndef SIXDOF_OBJ_FNPF_H_
#define SIXDOF_OBJ_FNPF_H_

#include"6DOF_obj.h"
#include"fnpf_deck_layer.h"
#include<vector>

//  Fluid access of the load models (ship module) in REEF3D::FNPF: velocity of the potential flow
//  (grad phi on the sigma grid)
class sixdof_fluid_fnpf : public sixdof_fluid
{
public:
    sixdof_fluid_fnpf(lexer *pp, fdm_fnpf *cc, ghostcell *gc) : p(pp), c(cc), pgc(gc) {}
    void velocity(int, const double*, double*) override;
    bool depth(int, const double*, double*, int*) override;
private:
    lexer *p;
    fdm_fnpf *c;
    ghostcell *pgc;
};

//  6DOF body coupled to REEF3D::FNPF: body boundary condition in the sigma grid, hull
//  pressure from Bernoulli with the instantaneous added mass.

class sixdof_obj_fnpf : public sixdof_obj
{
public:
    
    sixdof_obj_fnpf(lexer*, ghostcell*, int);
	virtual ~sixdof_obj_fnpf();
    
    void initialize_fnpf(lexer*, fdm_fnpf*, ghostcell*);
    // own: the unit modes are those of the body itself (its hull prescribes their normal gradient, that of others not)
    // Fs: the part of rho/2 |u|^2 in the loads from the pressure on the hull, Fm: the same from the momentum of the water
    // around the body (6DOF_obj_fnpf_momentum.cpp), area: the free surface with the weight of that, as visited
    struct fnpf_force_sum { double F[3], Mo[3], Am[36], Atot, Fs[6], Fm[6], F1[6], area, phi; bool own = true;
        double Fc[6], Q[6], Rw[2], Mw[2]; std::vector<double> tri; };   // momentum_rate
    void solve_eqmotion_fnpf(lexer*, fdm_fnpf*, ghostcell*, int, bool);
    // several bodies (X 20 > 1): the stage in two parts around the coupled added-mass solve
    // of fnpf_6DOF::motion: loads and the body's block, then the accelerations and the RK stage
    void eqmotion_assemble_fnpf(lexer*, fdm_fnpf*, ghostcell*, int, bool);
    bool eqmotion_block_fnpf(Eigen::Matrix<double,6,6>&, Eigen::Matrix<double,6,1>&, bool*) const;
    void eqmotion_advance_fnpf(lexer*, ghostcell*, int, const Eigen::Matrix<double,6,1>*);
    // cross added mass: -rho int psi_m N dS over this hull for the unit modes psi_m of another body
    void added_mass_block_fnpf(lexer*, fdm_fnpf*, ghostcell*, double*, double**, Eigen::Matrix<double,6,6>&);
    // the same from an integral already summed on this rank (several grids): reduce and store
    void added_mass_from_sum(ghostcell*, fnpf_force_sum&, Eigen::Matrix<double,6,6>&);
    bool dof_fixed_fnpf(lexer *p, int n) {return p_fixed_dof(p,n);}
    void update_position_fnpf(lexer*, ghostcell*, bool);
    // mesh refinement with subcycling (fnpf_amr, G 7 1): the stage of the predicted copy, the
    // loads frozen (6DOF_obj_amr.cpp)
    void amr_predict_fnpf(lexer*, ghostcell*, int);
    void print_fnpf(lexer*, ghostcell*, int);
    // lim >= 0 (FNPF on a device, fnpf_6DOF::band): ray_cast_fnpf returns the number of columns with a body node whose
    // column mask (fdm_fnpf::colmask) is larger than lim; face_data_fnpf visits only the columns with a mask up to lim
    int ray_cast_fnpf(lexer*, fdm_fnpf*, ghostcell*, double*, slice&, int lim=-1, bool ghosts=true);
    // the part of the cell faces that the hull closes (6DOF_obj_fnpf_faces.cpp)
    void face_cuts_fnpf(lexer*, fdm_fnpf*, double*, const std::vector<int>&, bool);
    void face_data_fnpf(lexer*, fdm_fnpf*, ghostcell*, int, double*, double*, double*, double*, int lim=-1, const int *box=nullptr);
    // box = {i0,i1,j0,j1}: the columns of the rank whose centres lie in x0 .. x1, y0 .. y1, and one more on every side
    void columns_box(lexer*, double x0, double x1, double y0, double y1, int *box) const;
    void forces_fnpf(lexer*, fdm_fnpf*, ghostcell*, double*, double**, bool);
    // body-following time derivative chi = phi_t + V.grad(phi) (V = u_c + w x r): free-surface
    // Dirichlet data of the psi_0 solve, chi = phi_t + V.grad(phi) outside the footprint
    void chi_fsf(lexer*, fdm_fnpf*, slice&, slice&, const signed char *mask=nullptr, int lim=0);
    // X 18 tau: remove the running mean (time constant tau) of chi at body-fixed points from the
    // free-surface data next to the body (the time mean of the exact chi, the derivative of phi
    // following a body point, vanishes in any statistically steady state)
    void chi_mean(lexer*, ghostcell*, slice&, slice&);
    // X 18 on the patches of FNPF mesh refinement (one body-frame grid per refinement level, cell
    // size of that level; the patch lexer, the level)
    void chi_mean_patch(lexer*, ghostcell*, slice&, slice&, int);
    static bool chi_on;   // psi_0 is chi (one body), otherwise phi_t with the m-terms neglected
    // forces_fnpf in two parts for several grids (FNPF mesh refinement): the hull triangles
    // whose centroid own(x,y) accepts are integrated on grid (p,c), then the
    // sums are reduced and stored
    // the nodes and weights for a value at a point of the hull, from the water on the side its normal n points to
    // (6DOF_obj_fnpf_faces.cpp): sum w f[q] + c V[axis], V the gradient of f that the hull prescribes
    struct hull_point
    {
        int q[8];
        double w[8], c = 0.0;
        int n = 0, axis = 0;
        
        double value(const double *f, const Eigen::Vector3d &V) const
        {
            double v = c*V(axis);
            for(int m=0; m<n; ++m)
            v += w[m]*f[q[m]];
            return v;
        }
    };
    void hull_point_set(lexer*, fdm_fnpf*, const Eigen::Vector3d &x, const Eigen::Vector3d &n, hull_point&);
    
    // the loads of several bodies at the same time (fnpf_6DOF::forces, host_par): the integrals of a body write its own
    // data only. They look up the grid with these, posf_i, posf_j, posc_sig and ccslipol4 of the grid without their shared
    // indices; where those would leave the regular search (a point outside of the grid), hull_odd is set and the
    // body is integrated again on its own, with the functions of the grid
    int hull_i(lexer*, double);
    int hull_j(lexer*, double);
    int hull_k(lexer*, int, int, double, double, double);
    double hull_slice(lexer*, slice&, double, double);
    void hull_threads(bool on) {hull_par = on; hull_odd = false;}
    bool hull_again() const {return hull_odd;}
    // forces_fnpf in two parts: the integrals of this rank, the reductions and the loads
    void forces_fnpf_part(lexer*, fdm_fnpf*, double *psi0, double **psi, bool computeA, fnpf_force_sum&);
    // the water around the body whose momentum gives the mean loads: h the cell size at the body
    void momentum_zone(lexer*, double h);
    // the horizontal rectangle of the hull along its heading: centre in that frame, cos, sin, half length, half width
    bool hull_frame(lexer*, double *z) const;
    bool momentum_box(lexer*, int cells, int *box) const;    // the columns it can reach and cells more, false: none
    double momentum_weight(double x, double y, bool plane) const {const double z[6]={mz_x0,mz_y0,mz_c,mz_s,mz_a,mz_b}; return momentum_weight(z,x,y,plane);}
    double momentum_weight(const double *z, double x, double y, bool plane) const;    // plane: 2D
    void momentum_sum(lexer*, fdm_fnpf*, const std::function<bool(double,double)>*, fnpf_force_sum&);
    // the hull's own velocity in it from the potential along the waterline (psi_0 as chi, 6DOF_obj_fnpf_momentum.cpp)
    bool momentum_line_on(lexer*) const;
    void momentum_line(lexer*, fdm_fnpf*, const Eigen::Vector3d&, const Eigen::Vector3d&, const Eigen::Vector3d&, double, fnpf_force_sum&);
    // the pressure from phi_t against the change of the potential at the hull over the time step: first, the evaluation
    // is that of the start of a step; Fa, the loads from the accelerations of the step, once these are known
    void momentum_first(bool on) {mr_first = on;}
    void momentum_hold(const Eigen::Matrix<double,6,1> &Fa);
    void momentum_rate(lexer*, ghostcell*, fnpf_force_sum&, double beta);
    double momentum_blend(lexer*, const fnpf_force_sum&) const;
    void forces_fnpf_zero(lexer*, fnpf_force_sum&);
    void forces_fnpf_sum(lexer*, fdm_fnpf*, double*, double**, bool, const std::function<bool(double,double)>*, fnpf_force_sum&);
    void forces_fnpf_set(lexer*, ghostcell*, fnpf_force_sum&, bool);
    // X 28 > 1 (added mass every X 28 steps): the pose the added mass was computed at (X 29), and the
    // added mass of a checkpoint
    Eigen::Vector3d fnpf_cog() const {return c_;}
    // the velocity of chi_fsf: u_fb (translation, rotation rate) and the centre
    void chi_velocity(double *v) const {for(int n=0; n<6; ++n) v[n] = u_fb(n); for(int n=0; n<3; ++n) v[6+n] = c_(n);}
    Eigen::Vector3d fnpf_angles() const {return Eigen::Vector3d(phi,theta,psi);}
    void fnpf_added_mass_restore(const Eigen::Matrix<double,6,6> &A) {Aadd_ = A; am_on_ = true;}
    bool fnpf_fixed(lexer*);
    // distributed loads (fluid_member): the hull sums from here on go into the strips as well (computeA: also those
    // of the unit accelerations), until switched off
    void strips_collect_fnpf(bool on, bool computeA);
    // the force log: the loads of this evaluation are kept for the line, written with Fa, the loads from the
    // accelerations, once these are known
    void hold_force_fnpf();
    void print_force_fnpf(lexer*, const Eigen::Matrix<double,6,1> &Fa);
    // the load on the hull from the acceleration of the body: -A a
    Eigen::Matrix<double,6,1> acceleration_load_fnpf() const;
    const Eigen::Matrix<double,6,1> &fnpf_acceleration() const {return acc_;}
    void fnpf_acceleration_set(const Eigen::Matrix<double,6,1> &a) {acc_ = a;}
    // external dynamics: the acceleration at the start of a step of dt that ends with the velocities v, from the mean
    // accelerations of the steps before and after it (the first step: that after it)
    void fnpf_acceleration_step(const Eigen::Matrix<double,6,1> &v, double dt);
    // (an external solver without a step yet can have no velocity to give: that of the body)
    void fnpf_acceleration_start(const Eigen::Matrix<double,6,1> &v) {vstep_ = v.allFinite() ? v : Eigen::Matrix<double,6,1>(u_fb);}
    bool fnpf_acceleration_started() const {return dtstep_>0.0;}
    // the acceleration of the prescribed DOFs (X 11 2) at the state of the next evaluation of the loads, for psi_0
    void prescribed_acceleration_fnpf(lexer*);
    bool fnpf_free(int n) const {return amfree_[n];}
    // checkpoints (P 48, I 45): the FNPF part of the state (the grid of the running mean of chi of
    // X 18, the hull loads of the last psi solve, the mean cell size), after that of the kernel
    // (sixdof_obj::ckpt_state)
    void ckpt_fnpf_state(std::vector<double>&) const;
    bool ckpt_fnpf_restore(const std::vector<double>&);
    // the running means of X 18 are kept by every rank for its columns (rank blob); on another
    // decomposition the mean over the ranks that hold a value
    void ckpt_fnpf_rank_state(std::vector<double>&) const;
    void ckpt_fnpf_rank_restore(const std::vector<std::vector<double>>&);

private:
    
    // the acceleration of the prescribed DOFs (X 11 2)
    Eigen::Matrix<double,6,1> apre_ = Eigen::Matrix<double,6,1>::Zero();
    
    // the added mass as integrated (rows of the DOFs that are held as well, their columns 0) and the free DOFs
    Eigen::Matrix<double,6,6> Araw_ = Eigen::Matrix<double,6,6>::Zero();
    bool amfree_[6] = {true,true,true,true,true,true};
    
    // the loads of the line of the force log that is due: Xe .. Ne, Fx, Fy, Fz and their time
    double hold_[9] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0}, hold_t_ = 0.0;
    
    // external dynamics: the velocities at the end of the last step, its mean acceleration and size
    Eigen::Matrix<double,6,1> vstep_ = Eigen::Matrix<double,6,1>::Zero(), astep_ = Eigen::Matrix<double,6,1>::Zero();
    double dtstep_ = 0.0;
    
    // momentum_rate: potential and wetted (1) at the centroids of the hull triangles at the last start of a step, its
    // time and loads from phi_t; the two stages of the running mean of the difference
    std::vector<double> mr_phi;
    double mr_t=0.0, mr_age=0.0, mr_w=0.0, mr_Fc[6]={0.0,0.0,0.0,0.0,0.0,0.0}, mr_E1[6]={0.0,0.0,0.0,0.0,0.0,0.0}, mr_E2[6]={0.0,0.0,0.0,0.0,0.0,0.0};
    bool mr_first=false;
    // the whole horizontal load at that time, the same from the water around the body: the flux Rw, its momentum Mw; the
    // part of the strip that was there, the zone (mz_)
    double mr_F[2]={0.0,0.0}, mr_Rw[2]={0.0,0.0}, mr_Mw[2]={0.0,0.0}, mr_b=0.0, mr_z[6]={0.0,0.0,1.0,0.0,0.0,0.0};
    
    std::vector<double> strip_q_;      // the strips' part of rho/2 |u|^2
    
    // momentum_zone: the rectangle around the hull with the heading of the body, the cell size
    double mz_x0=0.0, mz_y0=0.0, mz_c=1.0, mz_s=0.0, mz_a=0.0, mz_b=0.0, mz_h=0.0;
    
    // X 27: a point of the body that lies above still water when the body floats upright at its
    // starting height (a deck with freeboard); the columns over such a deck stay body columns
    // when a crest floods it
    bool freeboard(lexer*, double, double, double) const;
    double c0z=0.0;   // z of the centre of gravity at the start
    
public:
    // X 27 0: the highest water over a deck with freeboard so far (ray_cast_fnpf); -1: warned of it (fnpf_6DOF::deck_warning)
    double deck_water=0.0;
    
    // X 27: the water on the decks with freeboard and its load (6DOF_obj_fnpf_deck.cpp), once per time step
    void deck_step(lexer*, fdm_fnpf*, ghostcell*, const double *psi0);
    // what runs onto the deck leaves the waves around it, what runs off comes back: the change of a stage value
    void deck_source(lexer*, fdm_fnpf*, slice &eta, slice &Fifsf, double dt, bool l0);
    bool deck_exchange() const {return !dk_s.empty();}     // alike on all ranks
    double deck_volume() {const double v=dk_max; dk_max=0.0; return v;}    // the largest since the last call
    
private:
    void deck_ini(lexer*, ghostcell*);
    void deck_strips();
    void deck_source_ini(lexer*, fdm_fnpf*, ghostcell*, const std::vector<char> &wall, const std::vector<Eigen::Vector3d> &P, const std::vector<double> &ho, double dt);
    template<class F> void deck_samples(lexer*, fdm_fnpf*, F);
    fnpf_deck_layer dk;
    bool dk_ini=false;
    std::vector<double> dk_h, dk_hu, dk_hv;     // the layer of a checkpoint until deck_ini
    std::vector<double> dk_w;                              // the load on every cell of the deck (deck_strips)
    struct deck_face { double x, y, ox, oy, len, L, q; };  // a face of the rim, outwards, its length, the width and the volume rate of the source
    std::vector<deck_face> dk_s;
    std::vector<double> dk_S;                              // the source on level 0 [m/s]
    double dk_F[6]={0.0,0.0,0.0,0.0,0.0,0.0}, dk_lim[4]={0.0,0.0,0.0,0.0}, dk_t=-1.0e20, dk_max=0.0;
    Eigen::Matrix<double,6,1> dk_v = Eigen::Matrix<double,6,1>::Zero();
    
    bool hull_par=false, hull_odd=false;   // hull_threads
    
    void externalForces_fnpf(lexer*, ghostcell*, int, bool);
    
    // X 18: running mean of chi on a body-frame grid of cell size chim_h around the body
    std::vector<double> chim_, chim2_;
    int chim_nx=0, chim_ny=0, chim_count=-1;
    double chim_x0=0.0, chim_y0=0.0, chim_h=1.0;
    double chim_bx0=0.0, chim_bx1=0.0, chim_by0=0.0, chim_by1=0.0;   // body extent in the body frame
    struct chim_level
    {
        std::vector<double> m1, m2;
        int nx=0, ny=0;
        double x0=0.0, y0=0.0, h=1.0, t=-1.0e20;
    };
    // face_cuts_fnpf: the corners of the cell faces under the body: height, inside or outside, the crossings of the
    // edges with the hull, those of the vertical rays
    std::vector<double> cut_z;
    std::vector<char> cut_in;
    std::vector<float> cut_t[3];
    std::vector<std::vector<double>> cut_hits, col_hits;
    
    std::vector<chim_level> chim_lev_;   // X 18 on the patches, by refinement level
};

#endif
