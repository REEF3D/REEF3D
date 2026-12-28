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
Author: Hans Bihs
--------------------------------------------------------------------*/

/*--------------------------------------------------------------------
DEM interface: standalone discrete element module for rigid particles
of arbitrary shape, coupled to REEF3D::CFD and REEF3D::NHFLOW.
--------------------------------------------------------------------*/

#ifndef DEM_H_
#define DEM_H_

#include<vector>

class lexer;
class fdm;
class fdm_nhf;
class ghostcell;
class field;
class slice;
class dem_shape;
class sixdof;
struct dem_body;

// what the lines of REEF3D::CORAL (Z 40, rocks <name> fluid) do to a particle over the next fluid step: force and moment about
// its centre, how much they change with its velocity [N s/m] and rotation [N m s]
struct dem_line_load {int id; double F[3], T[3], c, cr;};

class dem
{
public:
    virtual ~dem() = default;

    // advance the particles over one fluid time step, called before the momentum step
    virtual void start_cfd(lexer*, fdm*, ghostcell*)=0;
    virtual void start_nhflow(lexer*, fdm_nhf*, ghostcell*)=0;

    // PIC (F 81 1, 2): the level set a->fb of the resolved particles, before the water is seeded
    virtual void ini_bodies_cfd(lexer*, fdm*, ghostcell*) {}

    // fluid forcing inside the momentum RK stages (resolved: direct forcing, unresolved: momentum source)
    virtual void forcing_cfd(lexer*, fdm*, ghostcell*, int, double, field&, field&, field&, bool)=0;
    virtual void forcing_nhflow(lexer*, fdm_nhf*, ghostcell*, int, double, double*, double*, double*, slice&, bool, bool)=0;

    // the floating bodies (X 10) that the particles touch
    virtual void structures(sixdof*) {}

    // checkpoints (P 48, I 45): the scalars (the same on all ranks) and the particles of the rank; the
    // restore is kept and applied at the first step, after the set-up from dem.txt (same: the same
    // decomposition, ranks: the particles of every piece of the checkpoint)
    virtual void ckpt_state(lexer*, std::vector<double>&, std::vector<double>&) {}
    virtual bool ckpt_restore(lexer*, const std::vector<double>&, const std::vector<std::vector<double>>&, bool) {return true;}
    // NHFLOW: the solid fraction kept over the steps (the CFD fields are in the registry)
    virtual double* ckpt_alpha() {return nullptr;}

    // the lines of REEF3D::CORAL on the particles (coral/reef3d/coral_dem_link). line_setup: before the first step, sets the particles up
    // from dem.txt (a restart: from the checkpoint) with level sets that reach that far from their surfaces; false: no DEM.
    // line_bodies: the particles that touch one of the boxes (6 numbers: lower, upper corner; none given: all), the same on every rank, in
    // the order of dem.txt. line_loads: for the next step, the same on every rank
    virtual bool line_setup(lexer*, ghostcell*, double) {return false;}
    virtual const std::vector<dem_shape>* line_shapes() const {return nullptr;}
    virtual void line_bodies(lexer*, ghostcell*, const std::vector<double>&, std::vector<dem_body>&) {}
    virtual void line_loads(const std::vector<dem_line_load>&) {}
};

#endif
