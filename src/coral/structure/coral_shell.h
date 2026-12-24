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
// REEF3D::CORAL: thin shells and plates (shell): a triangle mesh on 6-DOF nodes (node bodies, points of rigid bodies,
// or points of the ground), for plates, floating mats and flexible cages. Large displacements and rotations, small
// strains: every triangle has an element frame that follows it (co-rotational; its plane, and in it the rotation that
// fits the reference triangle best), in which the deformations are small and linear:
//   membrane  Felippa's optimal triangle with drilling freedoms (ANDES template, 2003): exact in-plane bending of
//             rectangles of any aspect ratio, no shear locking,
//   bending   the discrete Kirchhoff triangle DKT (Batoz, Bathe & Ho 1980): thin plates, no transverse shear.
// A quadrilateral is the mean of its two divisions into triangles (four triangles of half the stiffness), so that a
// regular mesh has no preferred diagonal.
// The generalized forces on the nodes are -B^T K d with B = dd/dq analytic (d: the 18 local displacements and rotations
// of a triangle); stiffness-proportional damping beta K. Analytic tangent: central differences of -B^T K d per triangle
// (material and geometric stiffness), damping -beta B^T K B.
// In the Newton iterations of the solvers (newton_mode) the geometric stiffness of a triangle takes the membrane forces of the
// strains predicted linearly from the last iterate instead of those at the iterate (the mixed integration point strategy,
// Magisano, Leonetti & Garcea 2017): the membrane of a thin shell is so much stiffer than its bending that the second-order
// strain of a trial step would give forces that have nothing to do with the solution, and Newton would diverge. The
// residual, and so the solution, is the same.
// The mass is lumped on the nodes by the mesh builder (coral_shell_mesh). Normal: counter-clockwise nodes seen from its
// tip; the thickness direction of the stresses (top: the side of the normal).
// Section: isotropic (E, nu, t), or the membrane stiffness Cm = E t/(1 - nu^2) and the bending stiffness D given apart
// (sandwich plates, floating structures with an equivalent plate). fabric: constant-strain triangles for the membrane, the
// drilling rotations held by 1 % of their stiffness: for covers and nets of cloth or foil, whose bending is so soft that the
// drilling freedoms of the optimal triangle, coupled to it at second order, dominate the Newton iterations. Poor in in-plane
// bending; compression is carried as tension (no wrinkling model).
// Pretension T0: the triangles are strained by T0/(Cm (1 + nu)) in all directions in the configuration of the set-up, so that
// a membrane held at its edge starts with the uniform tension T0 (a sheet with a free edge contracts).

#ifndef CORAL_SHELL_H_
#define CORAL_SHELL_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<array>
#include<string>
#include<vector>

namespace coral
{
    struct shell_section
    {
        double Cm = 0.0;        // membrane stiffness E t/(1 - nu^2) [N/m]
        double D = 0.0;         // bending stiffness E t^3/(12 (1 - nu^2)) [N m]
        double nu = 0.3;
        double t = 0.0;         // thickness [m] (stresses, position of the underside)
        double m = 0.0;         // mass per area [kg/m^2]
        bool fabric = false;    // membrane of constant strain, the drilling rotations only held (see above)
        double T0 = 0.0;        // pretension: uniform tension in all directions in the undeformed shell [N/m]

        static shell_section isotropic(double E, double nu, double t, double rho);
    };

    // a node of the mesh: a point s of body b (its node body, or a rigid body), or a point of the ground (b = -1)
    struct shell_node
    {
        int body = -1;
        Vec3 s = Vec3::Zero();
    };

    // resultants of a triangle at its centroid, element frame: membrane forces N [N/m] and moments M [N m/m] (xx, yy, xy)
    struct shell_resultants
    {
        Vec3 N = Vec3::Zero(), M = Vec3::Zero();
        // von Mises stress on the top and the bottom surface, the larger one
        double von_mises(double t) const;
    };

    class shell : public load
    {
    public:
        using Vec18 = Eigen::Matrix<double,18,1>;
        using Mat18 = Eigen::Matrix<double,18,18>;
        using Mat9 = Eigen::Matrix<double,9,9>;

        // cells: 3 or 4 node numbers each (quadrilaterals: the four corners in turn), nodes in the current configuration
        shell(const model&, const std::vector<shell_node> &nodes, const std::vector<std::vector<int>> &cells,
              const shell_section&, double beta=0.0, const std::string &name="shell");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        double potential(const model&) const override;
        bool damped_newton() const override {return true;}
        void newton_mode(bool on) const override {newton_ = on; last_.clear();}
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        int nnode() const {return (int)node_.size();}
        int ncell() const {return (int)cell_.size();}
        const shell_node &node(int i) const {return node_[i];}
        const std::vector<int> &cell(int c) const {return cell_[c];}
        const shell_section &section() const {return s_;}
        Vec3 position(const model&, int i) const;
        Vec3 velocity(const model&, int i) const;
        const Vec3 &position0(int i) const {return X_[i];}
        // the normal of the shell at a node now (the mean of the triangles around it)
        std::vector<Vec3> normals(const model&) const;
        // resultants per cell (mean of its triangles, in the frame of its first triangle turned to global x as near as
        // possible: xx along the projection of global x on the shell)
        std::vector<shell_resultants> resultants(const model&) const;

        // an output channel <name>_<sensor>_x, _y, _z: the displacement of the point of the undeformed shell nearest to P
        void sensor(const std::string &sensor_name, const Vec3 &P);

        // stiffness of a flat triangle in its own frame, for tests: corners x, y; membrane on (u, v, theta_z), bending on
        // (w, theta_x, theta_y) per node
        static void membrane_stiffness(const double x[3], const double y[3], const shell_section&, Mat9 &K,
                                       Eigen::Matrix<double,3,9> &N);
        static void bending_stiffness(const double x[3], const double y[3], const shell_section&, Mat9 &K,
                                      Eigen::Matrix<double,3,9> &M);

    private:
        struct triangle
        {
            int n[3];                           // nodes
            int cell;
            double X[3][2];                     // corners in the element frame at creation, about the centroid
            Mat3 Q[3];                          // element frame at creation in the frames of the bodies
            Mat9 Km, Kb;                        // stiffness (times the weight of the triangle in its cell)
            Eigen::Matrix<double,3,9> Nm, Mb;   // resultants at the centroid (not weighted)
            double w;                           // weight in the cell: 1, or 1/2 for the triangles of a quadrilateral
        };
        struct pose {Vec3 x[3]; Mat3 R[3];};    // corners (global) and the rotations of their bodies
        struct kin                              // the co-rotational kinematics at a pose
        {
            Mat3 E;                             // element frame
            double x[3][2];                     // corners in it, about the centroid
            double dN[3][2];                    // gradients of the linear shape functions
            double sxx;                         // sum X.x of the in-plane fit
            Vec3 th[3];                         // rotations of the corners against the element frame
            Vec18 d;                            // (u, v, w, theta) per corner
        };
        void kinematics(const triangle&, const pose&, kin&) const;
        // variation of d for corner velocities v (global) and spins om (global)
        void rates(const triangle&, const kin&, const Vec3 v[3], const Vec3 om[3], Vec18 &dd) const;
        // K d
        static void local_force(const triangle&, const Vec18 &d, Vec18 &f);
        // B^T f as forces F at the corners and moments M (global)
        void transpose(const triangle&, const kin&, const Vec18 &f, Vec3 F[3], Vec3 M[3]) const;
        void get_pose(const model&, const triangle&, pose&) const;

        std::string name_;
        std::vector<shell_node> node_;
        std::vector<Vec3> X_;
        std::vector<std::vector<int>> cell_;
        std::vector<triangle> tri_;
        shell_section s_;
        double beta_;
        // the last iterate of tangent() per triangle: its pose, membrane strains (u, v, theta_z) and their variation
        struct iterate {pose p; Eigen::Matrix<double,9,1> d; Eigen::Matrix<double,9,18> B;};
        mutable bool newton_ = false;
        mutable std::vector<iterate> last_;
        std::vector<std::string> sname_;
        std::vector<std::pair<int, Vec3>> spt_;         // sensor: triangle, barycentric weights
        std::vector<Vec3> sx0_;
    };
}

#endif
