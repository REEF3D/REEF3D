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
// REEF3D::CORAL panel solver: the potential flow about a hull in a flow that changes far faster than waves of the size of the hull can follow (w^2 L/g >> 1), as the blades of a
// propeller make it: the potential is 0 on the water plane z = 0. Water goes through that plane, none through the hull.
//
// Constant dipoles, normal to them, on the flat panels, and on their images in z = 0 with the other sign of the potential; their velocities are those of vortex rings along the edges.
// The condition at the centroids: no water through the hull. One dense matrix, factorised once.
//   Why not sources (coral_panel_hull_potential.h): a flat panel close to the water plane, as in a counter, and its image have sources of opposite sign, which cancel. The matrix is
//   almost singular when a panel is wider than it is deep in the water, and the strengths follow the errors of the mesh. The same holds for the potential on the hull from Green's
//   identity without its derivative. The dipoles of a panel and of its image have the same direction and add up; with no depth at all they are the ones of a plate, a regular problem.
//   With a mirror as the water plane it is the other way round: there the sources add up.
// The potential on the hull is that of the dipoles, from outside. Its gradient: across the panel the given velocity, along it a straight fit through the panels that touch this one
// (at the water plane through their images too).
// A hull may have several parts, also closed ones below the water: for these the mean of the dipoles is set to 0, it has no effect outside.
// Memory: 16 n^2 bytes for n panels, both sides of the hull.

#ifndef CORAL_PANEL_HULL_DIPOLES_H_
#define CORAL_PANEL_HULL_DIPOLES_H_

#include"coral/panel/coral_panel_hull_potential.h"
#include<memory>
#include<vector>

namespace coral
{
    class hull_dipoles
    {
    public:
        explicit hull_dipoles(const panel_mesh &m);             // panels below z = 0, lids left out

        int size() const {return (int)p_.size();}
        const panel &at(int i) const {return p_[i];}

        // what the hull adds to an outer flow v (at the centroids), whose potential is 0 on z = 0: potential and velocity at the centroids, from outside
        struct flow {VecX phi; std::vector<Vec3> v;};
        flow answer(const std::vector<Vec3> &v) const;
        VecX dipoles(const std::vector<Vec3> &v) const;         // [m^2/s] per area
        double potential(const VecX &s, const Vec3 &x) const;   // of the dipoles, off the hull

    private:
        struct near {int j; bool image; Vec3 a;};               // the gradient along the panel i: sum of a (phi_j - phi_i)
        void neighbours(int i, std::vector<int> &with);         // with: the panels that touch it

        std::vector<panel> p_;
        std::shared_ptr<const Eigen::PartialPivLU<MatX>> lu_;
        MatX D_;                                                // potential at the centroids of dipoles 1
        std::vector<std::vector<near>> near_;
    };
}

#endif
