/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

// Closed cages, bags and skirts of coral.txt as walls of the resolved water in NHFLOW (bag or skirt ... wall).
//
// The fabric is CORAL's: triangles with tension-field theory (aqua/coral_net_cloth.cpp), hung on collars, rings, ropes and
// weights of the same model. The water on both sides is that of the fluid solver, with its own free surface inside a bag:
// no drag coefficients and no model of the enclosed water. The grid side is coral_thin_wall with the sharp links.
//
// Coupling. In each stage of the explicit NHFLOW the projection is repeated until the water and CORAL agree on the
// velocities v of the fabric (nhflow_forcing::projection):
//     v -> wall velocities N v -> projection -> loads F = N^T f -> CORAL step -> v~ ,   v <- quasi-Newton (coral_iqn_ils)
// N^T the exact transpose of what makes the wall velocities (coral_thin_wall_work.cpp), so that the exchange conserves
// energy; the fabric, next to weightless against the water it moves, needs no artificial added mass.
// The stages of the Runge-Kutta method are U_s = (1 - a_s) U_n + a_s (U_s-1 + dt L): CORAL starts every solve at t_n, goes to
// t_n + c_s dt, c_s = a_s (c_s-1 + 1), with the impulse the water has given up to there, G_s = a_s (G_s-1 + F_s), as the
// constant force G_s/c_s. After the last stage c = 1, and the fabric has got the impulse of the whole step.
//
// Every rank holds the fabric, the loads are summed over the ranks.

#ifndef CORAL_CAGE_WALL_H_
#define CORAL_CAGE_WALL_H_

#include"coral/reef3d/coral_thin_wall.h"
#include"coral/reef3d/coral_iqn_ils.h"
#include"nhflow_moving_wall.h"
#include<fstream>
#include<functional>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class coral_case;
    class coupling;
}

// one bag or skirt
class coral_cage_wall final : public coral_thin_wall
{
public:
    coral_cage_wall(coral::coral_case&, int spec);
    void ini(lexer*, fdm_nhf*, ghostcell*);
    // the fabric where CORAL has it, as the fluid sees it
    void place();
    void mobility(lexer *p, fdm_nhf *d, ghostcell *pgc, double a);
    void walls(lexer *p) {sharp_walls(p,xdot_);}
    
    // the start of the iterations of a stage; dt: the time CORAL covers up to it
    void stage(lexer*, int iter, double dt);
    // the loads of the projection to CORAL: a = alpha, c = c_s
    void loads(lexer*, fdm_nhf*, ghostcell*, double a, double c);
    void stage_end() {G_ = G1_; L_ = L1_;}
    void ckpt_fields(lexer *p, const ckpt_field &f, bool restore) {ckpt_sides(p,"wall_"+name_,f,restore);}
    // checkpoints: the lengths and the Robin matrix from the grid of the start (its cells follow the water level)
    static const int nsize=4;
    void ckpt_sizes(double *v, bool restore);
    
    int n() const {return (int)x_.size();}
    // velocities of the nodes the water sees, P v (3 n): of the iterate, of CORAL
    void get(double *v) const;
    void set(const double *v);
    void model_velocity(double *v) const;
    
    const string &name() const {return name_;}
    Eigen::Vector3d force() const;
    const Eigen::Vector3d &links() const {return L_;}
    double speed() const;
    int spec() const {return spec_;}
    double robin() const {return wp_.robin;}
    double distance(double x, double y) const;   // horizontal, from its middle

private:
    coral::coral_case &c_;
    int spec_;
    string name_;
    vector<int> node_;                      // index in the net system
    Eigen::Vector3d L_, L1_;                // the same of the forces on the links of the grid, summed
    vector<Eigen::Vector3d> G_, G1_;        // impulse/dt given to the nodes up to the last stage, with the present one
};

// all of a run
class coral_cage_walls final : public nhflow_moving_wall, public increment
{
public:
    // step_end: called with the end of the step after CORAL's step (the samples of the fluid for its other loads)
    coral_cage_walls(coral::coral_case&, coral::coupling&, std::function<void(double)> step_end);
    // after the set-up of CORAL; true: the free surface was changed (level inside). restart: the water comes from a checkpoint
    bool ini(lexer*, fdm_nhf*, ghostcell*, bool restart=false);
    
    void forcing(lexer*, fdm_nhf*, ghostcell*, int iter, double alpha, double*, double*, double*, slice&) override;
    void reforce(lexer*, fdm_nhf*, ghostcell*, double alpha, double*, double*, double*, slice&) override;
    bool couple(lexer*, fdm_nhf*, ghostcell*, int iter, double alpha, slice&, int it) override;
    void reaction(lexer*, fdm_nhf*, ghostcell*, double alpha, slice&, bool finalize) override;
    
    // checkpoints: the history of the iterations and the counters, the same on all ranks; the fields on the grid
    void ckpt_state(vector<double>&) const;
    void flush_outputs() {for(auto &o : out_) if(o) o->flush();}     // before a checkpoint, which takes the sizes of the files
    bool ckpt_restore(const vector<double>&);
    void ckpt_fields(lexer*, const std::function<void(const char*,char,double*)>&, bool restore) override;

private:
    void links(lexer*, fdm_nhf*, ghostcell*, double a);
    // the columns with their free surface inside wall w: sum of their area, their mean level, the water inside
    bool column(lexer*, fdm_nhf*, int w, int i, int j) const;
    void inside(lexer*, fdm_nhf*, ghostcell*, int w, double &A, double &eta) const;
    void lower(lexer*, fdm_nhf*, ghostcell*, int w, double dV);
    void output(lexer*, fdm_nhf*, ghostcell*);
    
    coral::coral_case &c_;
    coral::coupling &cp_;
    std::function<void(double)> step_end_;
    vector<std::unique_ptr<coral_cage_wall>> w_;
    vector<std::unique_ptr<std::ofstream>> out_;
    coral_iqn_ils qn_;
    double cs_=0.0, cs1_=0.0;               // c of the last and of the present stage
    Eigen::VectorXd x0_;                    // the velocities at the start of the stage
    double rbest_=0.0, res_=0.0;
    Eigen::VectorXd xbest_;                 // iterate with the smallest residual of the stage
    bool last_=false;                       // the projection with xbest_ after the last iteration
    int its_=0, open_=0;
    long steps_=0, passes_=0;
};

#endif
