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
--------------------------------------------------------------------*/

#ifndef HUMAN_COUPLING_H_
#define HUMAN_COUPLING_H_

//  People in the flood (Z 50 1, input human.dat): human_body, human_motor and human_brain coupled two-way to
//  REEF3D::NHFLOW.
//
//  Before the momentum step (start_nhflow): the water of t^n at the ~57 elements of every body (velocity from the
//  sigma grid, the level and its slope from a ring of points around the person, outside of the own disturbance), the
//  bodies advanced over the time step in sub-steps of 1 ms, their brains 10 times per second.  In the stages of the
//  momentum (forcing_nhflow): the force of every element on the water, the mean over the step, spread with the 4-point
//  Peskin kernel of the rod trees (Z 20).
//
//  The velocity at an element is that of the grid, already slowed down by the body's own force where the cells are
//  smaller than ~0.5 m.  The drag coefficients are those of a body in an undisturbed stream, so this part is added
//  again: for a force f per height, spread over a width eps, it is f/(4 sqrt(pi) rho eps U) (Martinez-Tossas &
//  Meneveau 2019 for the actuator line).
//
//  A person is computed by one rank (number modulo ranks); the positions, the samples and the forces are summed over the
//  ranks.  Output in REEF3D_NHFLOW_Human: the bodies as a surface (VTP, print in human.dat), a log per person, the
//  events of all (falls, swimming, arrivals).

#include"increment.h"
#include"human_body.h"
#include"human_motor.h"
#include"human_map.h"
#include"human_brain.h"
#include<vector>
#include<string>
#include<memory>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;

class human_coupling : public increment
{
public:
    human_coupling(lexer*, ghostcell*);
    virtual ~human_coupling();

    void start_nhflow(lexer*, fdm_nhf*, ghostcell*);
    void forcing_nhflow(lexer*, fdm_nhf*, ghostcell*, double alpha, double*, double*, double*, slice&);

    // checkpoints (P 48, I 45)
    void ckpt_state(lexer*, ghostcell*, std::vector<double>&);
    bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&);

private:
    struct person
    {
        std::string name;
        double x, y, heading;
        human_body body;
        human_motor motor;
        human_brain brain;
        int owner = 0;
        // what the person went through
        double under = 0.0, undermax = 0.0, undersum = 0.0, reserve = 1.0, tarrive = -1.0, hvmax = 0.0, way = 0.0;
        Eigen::Vector3d last;
        int lastact = -1, lastmode = -1, falls = 0;
        bool alive = true;
        std::vector<double> du;                     // the own disturbance of the velocity per element (x, y)
    };

    void read(lexer*, ghostcell*);
    void ini(lexer*, fdm_nhf*, ghostcell*);
    void read_map(lexer*, fdm_nhf*, ghostcell*, bool first);
    void sample(lexer*, fdm_nhf*, ghostcell*);
    void advance(lexer*, ghostcell*);
    void share(ghostcell*);
    double kernel(double) const;

    void ckpt_apply(lexer*);
    void events(lexer*, ghostcell*);
    void print_log(lexer*, ghostcell*);
    void print_surface(lexer*, ghostcell*);
    // the skin of a person: tubes of rings around the segments (the same number of points for everybody)
    struct ring {int s, s2; double w; Eigen::Vector3d x, x2, ea, eb; double a, b; int part, chain;};
    std::vector<ring> rings;
    static const int nside = 14;
    void skin_ini();

    std::vector<std::unique_ptr<person>> P;
    human_map map;
    std::vector<double> restored;                   // the checkpoint, until the first step
    bool started = false, oneway = false, reaction = true;
    double tmap = -1.0;

    int ne = 0;                                     // elements per person
    // of all persons, on every rank: per element position (3), force on the water (3), drag slope, submerged part
    static const int NS = 8;
    std::vector<double> es;
    // the samples per element: velocity (3), in the water (1); per person: the ring, the ground
    std::vector<double> sm, rg;
    static const int NR = 10;
    std::vector<double> ps;                         // per person: output state, for rank 0

    double dtprint = 0.1, tprint = 0.0, dtlog = 0.05, tlog = 0.0, dts = 0.001;
    int count = 0;
    double mu = 0.5, cd = 1.1, ct = 0.012, rho = 1000.0, grav = 9.81;
    double hmin = 1.0;                              // the smallest horizontal cell
    std::string outdir = "./REEF3D_NHFLOW_Human";
    std::vector<human_brain::refuge> refuges;
    static const int nring = 16;
    static const int NL = 34;
};

#endif
