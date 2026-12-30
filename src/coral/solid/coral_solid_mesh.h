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
// REEF3D::CORAL: the mesh of an elastic solid (coral_solid_part.h): from the solid solver (hexahedra from boxes and STL
// surfaces, coral_fem_solid.h) or from a Gmsh file (.msh, ASCII, format 2.2, 4.1 or 4.2): tetrahedra of second order (10 nodes,
// gmsh -3 -order 2) and hexahedra (8 nodes). Curved surfaces with holes, fillets and welds need the Gmsh mesh: the
// hexahedra of the solid solver keep small steps there, which is enough for the stiffness but not for peak stresses.

#ifndef CORAL_SOLID_MESH_H_
#define CORAL_SOLID_MESH_H_

#include"coral/core/coral_types.h"
#include<array>
#include<iosfwd>
#include<string>
#include<vector>

namespace coral
{
    class fem_solid;

    struct solid_mesh
    {
        struct material {std::string name; double rho = 0.0, E = 0.0, nu = 0.0, fy = 0.0;};     // fy 0: no yield stress
        // hex: 8 nodes (bottom counter-clockwise, then top); tetrahedron: 4 corners, then the middles of the edges
        // 0-1, 1-2, 2-0, 0-3, 1-3, 2-3
        struct element
        {
            std::array<int,10> n;
            int nn = 8, mat = 0;
            bool regular = false;               // a box like all other regular elements of its material
        };
        std::vector<Vec3> X;
        std::vector<double> mass;               // of the nodes
        std::vector<element> elements;
        std::vector<material> materials;
        std::vector<std::array<int,4>> faces;   // surface, normal outwards; [3] = -1: a triangle
        std::vector<std::array<int,3>> middles;  // nodes in the middle of an edge of the surface, and the ends of the edge
        double h = 0.0;                         // size of the smallest element (its shortest edge)

        static solid_mesh from(const fem_solid&);
        // all elements of the file with one material, coordinates times scale; throws std::runtime_error
        static solid_mesh read_gmsh(std::istream&, const material&, double scale=1.0);
    };

    // derivatives of the shape functions of the 10-node tetrahedron with respect to (r, s, t), the barycentric coordinates
    // of its corners 1, 2, 3
    void tet10_derivatives(double r, double s, double t, Eigen::Matrix<double,10,3> &dN);
}

#endif
