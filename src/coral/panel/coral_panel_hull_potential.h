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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: potential flow about a hull at rest in an outer flow (a stream, a propeller, both), without waves: the water plane is a mirror.
//
// Constant sources on the flat panels (rankine_panel, coral_panel_green.h) and on their images in z = 0; the condition at the centroids: no water through the hull.
// One dense matrix, factorised once: 8 n^2 bytes for n panels (both sides of the hull: the flow behind a turning propeller has none of its symmetry), 0.3 GB for 6300.
// Forces for the part of the hull below z = 0, two ways that agree when the mesh is fine enough:
//   from the sources (Lagally): F = - rho sum m v, m = sigma A the strength [m^3/s], v the flow of everything outside of the hull
//   from the pressures: p = - rho/2 V^2, V the whole velocity on the surface
// The first is the better one: the pressures need the velocities where the hull is most curved.
// The water plane: a rigid mirror (1), none (0), or the potential 0 on it (-1: motions far faster than waves of the size of the hull, w^2 L/g >> 1, as the blades of a
// propeller make them; the sources of the image have the other sign). There the forces above are not for use: the pressure is that of io/coral_hull_pressure.h.
//   With -1 the matrix is almost singular for flat panels closer to the plane than they are wide (a counter): not to be used for a ship until it is solved for the potential.
// Not here: waves (coral_panel_resistance.h), the boundary layer.

#ifndef CORAL_PANEL_HULL_POTENTIAL_H_
#define CORAL_PANEL_HULL_POTENTIAL_H_

#include"coral/core/coral_types.h"
#include"coral/panel/coral_panel_mesh.h"
#include<memory>
#include<vector>

namespace coral
{
    class hull_potential
    {
    public:
        // panels below z = 0, lids left out; water: 1, 0 or -1, see above; with 0 m is a closed body
        explicit hull_potential(const panel_mesh &m, int water=1);

        int size() const {return (int)p_.size();}
        const panel &at(int i) const {return p_[i];}
        int water() const {return water_;}
        bool mirror() const {return water_ > 0;}

        // source strengths [m/s] that keep the outer flow v (at the centroids) out of the hull; their sum over the area is 0, as for any closed body (not with the
        // potential 0 on the water plane: water goes through that)
        VecX sources(const std::vector<Vec3> &v) const;
        // velocity of the sources at x; at the panel 'self' from outside
        Vec3 velocity(const VecX &s, const Vec3 &x, int self=-1) const;
        std::vector<Vec3> on_hull(const VecX &s) const;         // the same at all centroids
        double potential(const VecX &s, const Vec3 &x, int self=-1) const;     // velocity: its gradient

        struct load {Vec3 F = Vec3::Zero(), M = Vec3::Zero();}; // M about the origin
        // on the sources s in the flow v of everything outside
        load force(const VecX &s, const std::vector<Vec3> &v, double rho) const;
        // of p = - rho/2 V^2, V the whole velocity at the centroids; part: of each panel, 0 to 1
        load pressures(const std::vector<Vec3> &V, double rho, const std::vector<double> *part=nullptr) const;

    private:
        Vec3 unit(int j, const Vec3 &x, bool self, double *phi=nullptr) const;      // velocity of the panel j with the strength 1, and of its image; its potential

        std::vector<panel> p_;
        int water_;
        std::shared_ptr<const Eigen::PartialPivLU<MatX>> lu_;
    };
}

#endif
