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
// The nets of ctrl.txt (X 320 - X 324, X 328) on the net element of REEF3D::CORAL (coral/aqua): for cases set up with these
// keys only, nets of new cases go into coral.txt. The set-up as before:
//   X 320  2, 3    rigid cylinder, rigid wall, carried by the body (or fixed)
//   X 320  4 - 10  the rigid sheets of a cage: cylinder, cone and three bulkheads
//   X 320 12, 13, 14   flexible cylinder, wall, cone, hanging on their top row, with the sinkers of X 323
//   X 321  solidity, twine diameter, bar length, knot diameter, density, meshes around (or over the width) and down
//   X 322  diameter (width), height, x, y, z of the bottom (wall: the middle of the lower edge), three angles
// X 325 (sub-step and damping of the knots), X 326 and X 327 have no meaning any more: the implicit time integration takes
// one step per time step, a bar stands for its share of twines, and the force on the water is spread over the panels.
//
// The net moves once per time step, in the last stage, with the water and the body of that stage; its force on the body
// and on the water stand over the next step. With a body step that takes the pose from the new momenta (the semi-implicit
// NHFLOW, sixdof_obj_nhflow::net_onestep) net and body are solved together: begin(), any number of trial() with the pose of
// the body at the end of the step, finish().

#ifndef CORAL_SIXDOF_NET_H_
#define CORAL_SIXDOF_NET_H_

#include<Eigen/Dense>
#include<fstream>
#include<memory>
#include<vector>

class lexer;
class ghostcell;
class coral_fluid_sampler;
class momentum_sink;

namespace coral
{
    class hung_system;
}

class coral_sixdof_net
{
public:
    // all nets of the case
    static std::vector<std::unique_ptr<coral_sixdof_net>> create(lexer*, ghostcell*);
    ~coral_sixdof_net();

    // to the end of the time step: the water of the sampler, the body turned by R from its body axes (centre of gravity
    // p->xg, yg, zg)
    void step(lexer*, ghostcell*, coral_fluid_sampler&, const Eigen::Matrix3d &R);
    // the same in parts: the water, the body at the start of the step (c its centre of gravity); the net over the step with
    // the body at c, R at its end, load() then; the last trial stands
    void begin(lexer*, ghostcell*, coral_fluid_sampler&, const Eigen::Vector3d &c, const Eigen::Matrix3d &R);
    void trial(lexer*, const Eigen::Vector3d &c, const Eigen::Matrix3d &R);
    void finish(lexer*);
    // force on the body and moment about its centre of gravity
    const Eigen::Matrix<double,6,1> &load() const {return F_;}

    // output num with the net at time t
    void output(lexer*, int num, double t);

    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&, size_t&);

private:
    coral_sixdof_net(lexer*, int n);
    void sample(lexer*, ghostcell*, coral_fluid_sampler&, double t);
    void take_forces(const Eigen::Vector3d &c);
    std::vector<Eigen::Vector3d> places(const Eigen::Vector3d &c, const Eigen::Matrix3d &R) const;
    void react();
    void open_logs(lexer*);
    void log(lexer*);

    const int n_;
    ghostcell *pgc_ = nullptr;
    Eigen::Vector3d o_;                         // the still water level: the zero of the net's frame
    std::unique_ptr<coral::hung_system> h_;
    std::unique_ptr<momentum_sink> sink_;
    std::vector<Eigen::Vector3d> x0_, s_;       // the supports: start, and in the frame of the body
    std::vector<double> xs_, fs_;               // points and forces on the water
    std::vector<int> probe_;                    // X 324: the nearest node
    std::vector<int> top_;
    std::vector<std::ofstream> out_;            // forces, probes (rank 0)
    Eigen::Matrix<double,6,1> F_;
    Eigen::Vector3d W_ = Eigen::Vector3d::Zero();   // the force of the water on the net (the force file; load() also holds weight and inertia)
    double T_ = 0.0;
    bool first_ = true;
};

#endif
