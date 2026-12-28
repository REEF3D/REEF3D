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

#ifndef PIC_H_
#define PIC_H_

#include<vector>

class lexer;
class fdm;
class ghostcell;
class field;
class cfd_amr;

// Particle-in-cell free surface flow for CFD (F 81; PICIN: Kelly et al. 2015, Chen et al. 2018)
// F 81 1: single-phase (water particles, p = 0 at the free surface)
// F 81 2: water particles, air phase Eulerian
// F 81 10: passive particles (phase 0)
//
// The water is seeded with particles (F 83 per cell and direction), which move with the CFD
// velocity, are exchanged between the subdomains and written to the LAGOON store (P 18).
// Phase 1 (F 81 1, 2): the free surface (phi) comes from the particles in place of the level set
// transport (pic_f_phi.cpp), particles are kept in the water (F 86, pic_f_reseed.cpp).
// Phase 2 (F 81 1, 2): the momentum of the water comes from the particles (APIC or FLIP, F 77,
// F 82; pic_f_flip.cpp). F 81 2: the air phase Eulerian, the pressure that of the two phases.
// F 81 1: single phase, no air in the momentum, p = 0 at the free surface (ghost fluid method,
// pic_gfm.cpp), the velocity of the water extended into the air (pic_f_extend.cpp).
// F 81 10: passive particles, the CFD unchanged.
//
// ini:   seeding in the water (phi > 0), phi from the particles, first output; after the
//        initial conditions, before the first CFD output
// step_begin (F 81 1, 2): the particle velocities to the faces in the water, before the momentum step
// start: every time step, after the momentum step and before the next time step is set:
//        advection with the new velocity over p->dt, walls and solids, MPI exchange,
//        phi from the particles and the density, keeping the particles in the water, output

class pic
{
public:
    virtual ~pic() = default;

    // F 81 1, 2 with N 40 5: the time over which the last step moved the positions and the velocities
    // (momentum_rk::step_ssp)
    static inline double dtposition = 0.0;
    static inline double dtvelocity = 0.0;

    virtual void ini(lexer*, fdm*, ghostcell*)=0;
    virtual void start(lexer*, fdm*, ghostcell*)=0;

    // F 81 1, 2: the particle velocities to the water faces, before the momentum step
    virtual void step_begin(lexer*, fdm*, ghostcell*) {}

    // F 81 1, 2: the momentum step leaves out the convection on the faces in the water
    // (momentum_rk::convection_start; before: the right-hand side without the convection)
    virtual bool flip() const { return false; }
    virtual void mask_convection(lexer*, fdm*, int, const double*, field&) {}

    // F 81 1, 2: the convection in the stages of the SSP step. u(n) comes from the particles with the convection of the
    // whole step in it, u(n) = u0 + dt C. In the stages u(s+1) = as u(n) + bs (u(s) + dt F) each then had
    // another part of dt C to project, 1, 3/4 and 1/3 of it over dt, dt/4 and 2/3 dt with SSP-RK3: the dynamic
    // pressure of the stages was 1, 3 and 1/2 times the true one, and the pressure of the step, that of
    // the last stage, had half of it. With (bs - as) dt C added in stage s the stages are
    // as u0 + bs (u(s) + dt F + dt C): the convection as a source of every stage, the same velocity at the end
    virtual void stage_convection(lexer*, int, double, field&) {}

    // F 81 1 (single phase, PICIN): no air in the momentum; after each projection the faces in the
    // air take the velocity of the water extended into them (momentum_rk::amr_project_after)
    virtual bool singlephase() const { return false; }
    virtual void air_velocity(lexer*, fdm*, ghostcell*, field&, field&, field&) {}

    // the mesh refinement (G 1), after its patches are made: the particles onto them (pic_f_amr.h)
    virtual void refinement(lexer*, fdm*, ghostcell*, cfd_amr*) {}

    // F 81 1 with F 41 2: the pressures of the closed air pockets, before step_begin (pic_f_pocket.cpp)
    virtual void pockets(lexer*, fdm*, ghostcell*) {}

    // F 81 1, 2 with F 76 1: the particles and their free surface move with the stages of the
    // SSP-RK3 step (momentum_rk::step_ssp): before stages 1 and 2 (s = 1, 2) with the input
    // velocity of the stage before, after the step (s = 3) with that of the last stage
    virtual void stage(lexer*, fdm*, ghostcell*, int, field&, field&, field&) {}

    // checkpoints (P 48, I 45; pic_f_ckpt.cpp): the counters (the same on all ranks), the particles of the rank;
    // same: the decomposition of the checkpoint, else the particles of all its ranks go where they are
    virtual void ckpt_state(lexer*, std::vector<double>&, std::vector<double>&) {}
    virtual bool ckpt_restore(lexer*, fdm*, ghostcell*, const std::vector<double>&, const std::vector<std::vector<double> >&, bool) { return true; }
};

#endif
