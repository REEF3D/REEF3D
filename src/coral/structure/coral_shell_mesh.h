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
// REEF3D::CORAL: builder of shells (coral_shell): meshes of plates, cylinders (open, or closed by a flat or conical
// bottom: closed cages, bags) or from a file, the nodes as 6-DOF bodies "<shell>:<i>", the mass lumped on them, the
// supports. A node can instead be a point of a rigid body (attach), or a point of the ground (clamp: position and
// rotation held); support holds chosen displacements of a node with a constraint (its rotations are free).
//
// Mass: the mass per area times the area of the node. Rotary inertia of a node: m (t^2/12 + A/120) about every axis, A the
// area of the node (the second part only keeps the rotations of thin meshes from being massless; it vanishes with the
// mesh). Frequencies converge from below with the square of the cell size (free plate of 12 x 12 cells: 1 - 3.5 % low).
//
// Mesh file: text, lines "v x y z" and "f a b c [d]" (Wavefront .obj, node numbers from 1, "a/.." read as a), or an STL
// (ASCII or binary; corners closer than 1e-6 of the size of the mesh are one node).

#ifndef CORAL_SHELL_MESH_H_
#define CORAL_SHELL_MESH_H_

#include"coral/core/coral_constraint.h"
#include"coral/core/coral_types.h"
#include"coral/structure/coral_shell.h"
#include<string>
#include<vector>

namespace coral
{
    class model;

    struct shell_mesh
    {
        std::vector<Vec3> x;
        std::vector<std::vector<int>> cell;

        // nx x ny quadrilaterals from the corner p along the edges a and b, normal a x b
        static shell_mesh plate(const Vec3 &p, const Vec3 &a, const Vec3 &b, int nx, int ny);
        // vertical cylinder about (xc, yc) from z0 up to z1, nc cells around and nz up, normals outward; nr > 0: closed
        // below by a bottom of nr rings to the centre at the height zc (zc = z0: flat, below: a cone)
        static shell_mesh cylinder(double xc, double yc, double R, double z0, double z1, int nc, int nz, int nr=0, double zc=0.0);
        static shell_mesh read(const std::string &file);
        // x -> R (s x) + p
        void transform(double s, const Mat3 &R, const Vec3 &p);
        double area() const;
    };

    struct shell_box
    {
        Vec3 lo, hi;
        bool contains(const Vec3 &p, double tol) const;
    };

    struct shell_spec
    {
        std::string name;
        shell_mesh mesh;
        shell_section section;
        double beta = 0.0;                                      // stiffness-proportional damping [s]
        std::vector<shell_box> clamp;                           // nodes on the ground
        struct held {shell_box box; bool d[3];};
        std::vector<held> support;                              // displacements x, y, z held
        struct on_body {shell_box box; int body;};
        std::vector<on_body> attach;                            // nodes on a rigid body
        std::vector<std::pair<std::string, Vec3>> alias;        // names of the nodes nearest to points
    };

    // displacements of a point of body b held at their values at creation
    class point_support : public constraint
    {
    public:
        point_support(const model&, int b, const bool d[3], const std::string &name);
        std::string name() const override {return name_;}
        int size() const override {return (int)k_.size();}
        void eval(const model&, Eigen::Ref<VecX> g, Eigen::Ref<MatX> G) const override;

    private:
        std::string name_;
        std::vector<int> k_;
        Vec3 x0_;
    };

    // adds the nodes, the masses, the supports and the shell to the model
    shell &add_shell(model&, const shell_spec&);
}

#endif
