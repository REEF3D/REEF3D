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

#ifndef SIXDOF_BRAIN_NET_H_
#define SIXDOF_BRAIN_NET_H_

#include<string>
#include<vector>

//  The learnt goal of a brain (X 213 id l): a small recurrent network in the place of the designed goals of sixdof_brain
//  (the target, the scent, the flight from a sound). At each decision it takes the senses, all in the units of the body
//  and in its frame, and gives the wanted velocity through the water: the angle to turn by and the speed. Everything below
//  the goal stays the designed brain: the estimate of the current and of the stride, the gait that gives that velocity,
//  the avoidance of what it sees, the escape. So it is learnt what to want, not how to swim, and the log still
//  shows what the fish wanted.
//
//    h' = tanh(A x + B h),   z = C (h',1),   turn = tanh(z0),   speed = (1.15 + 0.85 tanh(z1)) f0 s L
//
//  (The turn is at most 1 rad per decision, within what the bias of the gait gives in proportion. With pi in its place evolution
//  steered by asking for +180 and -180 deg in turns, which a cheap body follows and a resolved one does not.)
//
//  The genes (n_genes): A, B, C and three of the learning: evolved over a school by tools/fish_learning/fish_evolve.cpp,
//  which compiles this file and 6DOF_brain.cpp as they are; the weights file fish_brain_<id>.dat holds them.
//
//  Learning while it swims (l = 1): the fish tries small random changes xi of z (their size a gene) and keeps, by the
//  reward r it feels, those that did better than usual (reward-modulated, REINFORCE: Williams 1992):
//    e' = lambda e + xi h',   C += eta (r - r_mean) e'
//  eta and lambda are genes too, so evolution decides how much a fish learns. The changes last for its life (and go into
//  the checkpoint), not into the file. The random numbers are its own (a seed per body): the same on all ranks.

class sixdof_brain_net
{
public:
    static const int nx = 17, nh = 8, nz = 2;                // the senses (the last one 1), the neurons, the outputs
    static const int n_weights = nh*nx + nh*nh + nz*(nh + 1);
    static const int n_genes = n_weights + 3;

    void set(const std::vector<double> &genes, bool learn, unsigned long long seed);
    bool on() const {return !g_.empty();}
    bool learns() const {return learn_;}

    // a decision: the senses x[nx], the reward since the last one; the turn [rad] and the speed [f0 s L]
    void decide(const double *x, double reward, double &turn, double &speed);

    // the change of the weights by learning (rms)
    double learnt() const;

    static bool read(const std::string &file, std::vector<double> &genes, std::string &msg);
    static bool write(const std::string &file, const std::vector<double> &genes, const std::string &note);

    void state(std::vector<double>&) const;
    bool restore(const std::vector<double>&, size_t&);

private:
    double gauss();
    std::vector<double> g_, dC_, e_;                         // the genes, the learnt change of C, its trace
    double h_[nh] = {}, rm_ = 0.0;
    bool learn_ = false, first_ = true;
    unsigned long long s_ = 1;
};

#endif
