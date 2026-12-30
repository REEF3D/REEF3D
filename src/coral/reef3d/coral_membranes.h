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

// The impermeable membranes of a run (X 330, membrane.dat; closed and semi-closed cages) in NHFLOW: reads membrane.dat
// (coral_membranes.cpp has its keywords), owns the coral_membrane objects and applies them in every Runge-Kutta stage in
// the order the scheme needs. Held by the 6DOF object, whose body carries the top edge of a rigid or flexible bag (X 10),
// or by sixdof_void when there is none.

#ifndef CORAL_MEMBRANES_H_
#define CORAL_MEMBRANES_H_

#include"increment.h"
#include<Eigen/Dense>
#include<functional>
#include<memory>
#include<vector>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;
class coral_membrane;

class coral_membranes : public increment
{
public:
    coral_membranes();
    ~coral_membranes();

    void ini(lexer*, fdm_nhf*, ghostcell*);
    
    // per stage: positions, mobilities and blocked links, forcing (forcing); loads and structure (reaction)
    void forcing(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    void reaction(lexer*, fdm_nhf*, ghostcell*, double, slice&, bool);
    
    // iterated coupling of flexible membranes (nhflow_forcing::projection)
    bool iterated() const;
    void reforce(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    bool couple(lexer*, fdm_nhf*, ghostcell*, int, double, slice&, int);
    
    // the floating body that carries the top edge
    void attach(lexer*, const Eigen::Vector3d&, const Eigen::Matrix3d&);
    void set_body(const Eigen::Vector3d&, const Eigen::Matrix3d&, const Eigen::Vector3d&, const Eigen::Vector3d&);
    void body_load(lexer*, const Eigen::Vector3d&, const Eigen::Matrix3d&, double&, double&, double&, double&, double&, double&);
    double addedmass(lexer*);
    Eigen::Matrix3d addedinertia(lexer*);
    Eigen::Matrix3d stiffness(lexer*);
    
    // checkpoints (P 48, I 45; coral_membrane_ckpt.cpp): the fabric, the same on all ranks (restore false: of other
    // membranes), and its fields on the grid by name and kind
    void ckpt_state(std::vector<double>&);
    bool ckpt_restore(lexer*, const std::vector<double>&);
    void ckpt_fields(lexer*, const std::function<void(const char*,char,double*)>&, bool restore);

private:
    void links(lexer*, fdm_nhf*, ghostcell*, double);
    void pgrad(lexer*, fdm_nhf*, double, double*, double*, double*, slice&, int);
    
    std::vector<std::unique_ptr<coral_membrane>> pmem;
};

#endif
