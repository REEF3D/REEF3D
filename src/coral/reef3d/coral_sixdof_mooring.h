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
// The mooring lines of the 6DOF bodies in ctrl.txt (X 310, X 311, X 312, X 314, X 315) on the elements of REEF3D::CORAL:
//   X 310 1, 2   the elastic catenary (coral/mooring/coral_catenary.h), on the bed at the height of the anchor
//   X 310 3      a dynamic line of rope elements (coral/aqua/coral_net.h) in the implicit time integration, with drag,
//                added mass and the bed at the height of the anchor; the axial stiffness of the line does not limit the time
//                step. In the water of the solver: its velocity (waves, current) and free surface at the middles of the
//                segments, sampled once per step, as for the nets (X 320). The lines do not act back on the water
//   X 310 4      a linear spring with pretension (X 312) that does not push
// For cases set up with X 310 only; the lines of coral.txt (mooring systems, multi-body farms) do more.
//
// The 6DOF body calls start() in every stage of the step with the fairlead (X 311_xe ..) of that stage: each stage takes
// the line from the state at the start of the step over the whole step.

#ifndef CORAL_SIXDOF_MOORING_H_
#define CORAL_SIXDOF_MOORING_H_

#include<Eigen/Dense>
#include<fstream>
#include<memory>
#include<vector>

class lexer;
class ghostcell;
class coral_fluid_sampler;

namespace coral
{
    class hung_system;
}

class coral_sixdof_mooring
{
public:
    explicit coral_sixdof_mooring(int line);
    ~coral_sixdof_mooring();

    // all lines of the case, set up; adds them to v
    static void create(lexer*, ghostcell*, std::vector<coral_sixdof_mooring*> &v);

    void start(lexer*, ghostcell*, coral_fluid_sampler *water = nullptr);   // no water: still water
    void initialize(lexer*, ghostcell*);
    void mooringForces(double&, double&, double&);           // of the line on the body, at the fairlead
    // output num with the shape of the line at time t, with the body: xf the fairlead of its pose
    void output(lexer*, int num, double t, const Eigen::Vector3d &xf);
    // checkpoints (P 48, I 45): the state of the line, whether it is broken
    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&, size_t&);

private:
    void solve(lexer*, double dt);
    void sample(ghostcell*, coral_fluid_sampler&, double t);
    void log(lexer*);
    void shape(const Eigen::Vector3d &xf, std::vector<Eigen::Vector3d> &x, std::vector<double> &T) const;

    const int line;
    int type_ = 0, count_ = -1;
    Eigen::Vector3d xa_, xf_;              // anchor, fairlead
    Eigen::Vector3d Fa_, Ff_;              // force of the line on them
    double T_ = 0.0, Ta_ = 0.0;            // tension at the fairlead and at the anchor
    double L_ = 0.0, w_ = 0.0, EA_ = 0.0;
    double HF_ = 0.0, VF_ = 0.0;           // catenary: start values
    double k_ = 0.0, T0_ = 0.0;            // spring
    int n_ = 1;                            // segments
    double zs_ = 0.0;                      // still water level: the zero of the dynamic line's frame
    std::unique_ptr<coral::hung_system> rope_;
    std::vector<int> nodes_;               // of the rope, from the anchor
    bool broken_ = false, told_ = false;
    double T_break_ = 0.0, t_break_ = 0.0;
    std::ofstream out_;
};

#endif
