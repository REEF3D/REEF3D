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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef SIXDOF_SFLOW_CROSS_H_
#define SIXDOF_SFLOW_CROSS_H_

#include"6DOF_obj_2D.h"
#include<vector>

//  Ship waves of SFLOW (X 10 3) with X 402 3: the stations of one hull for the cross flow below it (6DOF_sflow_cross.cpp).
//  The stations lie at x0 + (s+1/2) dx along the hull, x forward from the centre of gravity.

struct sflow_cross
{
    int n = 0;                          // number of stations
    double x0 = 0.0, dx = 0.0;
    double T = 0.0;                     // largest draft

    // the sections of the hull at rest: ny drafts at the distance dy, from y0
    int ny = 0;
    double y0 = 0.0, dy = 0.0;
    std::vector<double> d;              // n x ny

    // the missing blockage over the depth, at depths T q^k (negative: not computed yet): n per depth
    static constexpr double q = 1.05;
    std::vector<std::vector<double>> tab;

    std::vector<double> N;              // int hat d dA of a station
    std::vector<double> h, e;           // depth beside it, missing blockage [m]
    std::vector<double> Jn, Js, J, I;   // e V: start of the step (at the new place), of the stage, end of the step; the impulse

    // the ship in the step: its axes, velocity and yaw rate
    sflow_hull_box box;
    double v[3] = {0.0,0.0,0.0}, vn[3] = {0.0,0.0,0.0};    // ... and in the step before
    bool first = true;

    // the place of the ship and the time step of the step before
    bool moved = false;
    double xc[2] = {0.0,0.0}, dtn = 0.0;

    // checkpoints (P 48, I 45): the sections, the impulses of the end of the step, the place of the ship
    std::vector<double> state() const;
    bool restore(const std::vector<double>&);
    void fields();
};

// the missing blockage of a section, ny drafts at the distance dy, in water of the depth h
double sflow_cross_blockage(const double *d, int ny, double dy, double h);

#endif
