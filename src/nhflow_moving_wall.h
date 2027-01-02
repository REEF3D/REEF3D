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

#ifndef NHFLOW_MOVING_WALL_H_
#define NHFLOW_MOVING_WALL_H_

// Thin walls in the water whose motion a structural model computes together with the projection (fdm_nhf::wall; the closed
// cages, bags and skirts of REEF3D::CORAL, coral/reef3d/coral_cage_wall.h). In every stage of the explicit NHFLOW:
//   forcing    before the projection: the walls in the grid at their present position (nhflow_forcing::forcing)
//   reforce    before each repeated projection: the wall velocities of this iteration
//   couple     after each projection: the loads to the structure; true when both agree (nhflow_forcing::projection)
//   reaction   after the stage (nhflow_forcing::reforcing); finalize: the last stage of the step

#include<functional>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;

class nhflow_moving_wall
{
public:
    virtual ~nhflow_moving_wall() = default;
    
    virtual void forcing(lexer*, fdm_nhf*, ghostcell*, int iter, double alpha, double *UH, double *VH, double *WH, slice &WL) = 0;
    virtual void reforce(lexer*, fdm_nhf*, ghostcell*, double alpha, double *UH, double *VH, double *WH, slice &WL) = 0;
    virtual bool couple(lexer*, fdm_nhf*, ghostcell*, int iter, double alpha, slice &WL, int it) = 0;
    virtual void reaction(lexer*, fdm_nhf*, ghostcell*, double alpha, slice &WL, bool finalize) = 0;
    
    // checkpoints: the fields of the walls on the grid, by name and kind, written or (restore) read
    virtual void ckpt_fields(lexer*, const std::function<void(const char*,char,double*)>&, bool restore) = 0;
};

#endif
