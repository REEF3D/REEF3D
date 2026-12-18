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

#ifndef SIXDOF_PROF_H_
#define SIXDOF_PROF_H_

#include<mpi.h>

class lexer;
class ghostcell;

// 6DOF step profile (CFD and NHFLOW): wall time of the parts of the floating bodies, per rank.
// The timers are exclusive: a part that calls another part (the position update calls the ray cast)
// is charged only with its own time, so the parts add up to the time of the bodies. Every grid counts
// (level 0 and the patches of the mesh refinement). report() prints the window since the last report:
// mean over the ranks, the slowest rank, and the share of the step (Metal GPU handoff 6, phase 0).
namespace sixdof_prof
{
    enum id
    {
        other,      // the body drivers themselves (sixdof_cfd, sixdof_nhflow, cfd_amr_6dof): fields, fills, prints
        motion,     // equations of motion, pose, transformation of the triangles
        check,      // G 42: has a vertex moved since the last cast, the stored level set
        ray_io,     // ray cast, inside/outside (cart_io, sigma_io)
        ray_dist,   // ray cast, distances (cart_dist, cart_vertexdist, sigma_band)
        ray_rest,   // ray cast, the rest: initialisation, signs, clamps, halo exchanges
        reini,      // reinitialisation of the body level set (CFD)
        forcing,    // direct forcing of the velocities
        forces,     // loads on the triangles
        N
    };

    extern double t[N];
    extern int cur;
    extern double tlast;
    extern long casts;

    // exclusive timer: the time of the enclosing part stops while this one runs
    struct scope
    {
        int prev;
        explicit scope(id k)
        {
            const double now = MPI_Wtime();
            if(cur>=0) t[cur] += now - tlast;
            prev = cur;
            cur = k;
            tlast = now;
        }
        ~scope()
        {
            const double now = MPI_Wtime();
            t[cur] += now - tlast;
            cur = prev;
            tlast = now;
        }
    };

    inline void cast() {++casts;}

    void step_end(double steptime);

    // collective: all ranks call it at the same steps
    void report(lexer*, ghostcell*, bool final);
}

#endif
