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
// REEF3D::CORAL: an elastic solid as a part of a CORAL model (tower section, joint, padeye, bracket, concrete column).
//
// The mesh (coral_solid_mesh.h) comes from the solid solver (hexahedra from boxes and closed STL surfaces) or from Gmsh. Its
// linear elastic stiffness (hexahedra with incompatible modes, Taylor's QM6: they bend without locking, also one over the
// thickness; tetrahedra with 10 nodes) and its nodal masses are reduced once, before the run, to the motion of the interfaces
// and n vibration modes with the interfaces held (Craig-Bampton):
//   u_I = Phi u_R + Psi q,   Phi = -K_II^-1 K_IR,   K_II psi = w^2 M_II psi (psi^T M_II psi = 1)
// Interfaces: the nodes in a box, rigidly tied to a body (or held by the ground).
//
// Large motions: the deformation is taken in a frame R_f, x_f that moves with the first interface (the ground, if the
// solid is held by it). Displacement of interface i in the frame, axes of the reference configuration:
//   d_i = R_f^T (x_i - x_f) - (X_i - X_f),   theta_i = log(R_f^T R_i)        (R: rotation since the reference)
//   elastic forces K_R d, on the frame's body the opposite ones at their present places (equilibrium is exact)
//   velocities of the nodes R_f (S vt), vt = (R_f^T v_i, R_f^T w_i, q'), S = (Phi with the interfaces, Psi)
//   inertia forces S^T M (S vt' + w_f x S vt): momentum and energy of the mesh for rigid motions of any size
// The deformation is small in the frame: no stiffening or softening by the stresses (P-delta of the interface loads is
// in the equilibrium, not in the stiffness of the part).
// Damping: ratio zeta on the modes, stiffness-proportional beta on the interface part.
//
// Stresses: at the nodes of the surface, from the integration points of the elements extrapolated to their corners and
// averaged. With the static correction of the modes left out for the gravity and the inertia of the interface motion
// (mode acceleration). Next to an interface the rigid tie makes them singular: the elements at the interfaces are left
// out of the largest von Mises stress; a stress point there gives what the mesh gives. The hexahedra from STL surfaces keep
// small steps on curved surfaces: good for the stiffness and the stresses away from them, 20 % off at the edge of a hole;
// for peak stresses at holes, fillets and welds take a Gmsh mesh (a hole in a plate: 1 to 4 % off).

#ifndef CORAL_SOLID_PART_H_
#define CORAL_SOLID_PART_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<array>
#include<functional>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class model;
    struct solid_mesh;

    struct solid_interface
    {
        int body = -1;                              // -1: the ground
        Vec3 lo = Vec3::Constant(-1.0e300), hi = Vec3::Constant(1.0e300);     // the nodes in this box (global)
    };

    class solid_part : public load
    {
    public:
        // mesh: at its place in the model's reference configuration
        solid_part(model&, const std::string &name, const solid_mesh &mesh, const std::vector<solid_interface> &interfaces,
                   int nmode, double zeta, double beta, const Vec3 &g);
        ~solid_part() override;
        void initialize(const model&, double t0) override;
        void stress_point(const std::string &name, const Vec3 &p);          // the surface node next to p (global, reference)

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {for(int i : ib_) if(i >= 0) b.push_back(i);}
        void coupled_coordinates(std::vector<int> &c) const override {for(int k=0; k<nm_; ++k) c.push_back(c0_ + k);}
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        double potential(const model&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        int nnode() const {return (int)X_.size();}
        int nelem() const {return ne_;}
        int nmode() const {return nm_;}
        int first_coordinate() const {return c0_;}
        int interface_nodes(int i) const {return nif_[i];}
        double mass() const {return mass_;}
        const Vec3 &cog() const {return cog_;}
        const VecX &frequencies() const {return fmode_;}                    // interfaces held [Hz]
        // stiffness and mass of the interface motion (6 per interface: displacement, rotation about the body's centre;
        // the mass with the modes behind them)
        const MatX &reduced_stiffness() const {return KR_;}
        const MatX &reduced_mass() const {return Mr_;}

        // the surface at the present state: nodes, faces as node numbers ([3] = -1: a triangle), displacement since the
        // reference, stress
        const std::vector<std::array<int,4>> &surface() const {return faces_;}
        int nsurface() const {return (int)snode_.size();}
        void surface_state(const model&, std::vector<Vec3> &x, std::vector<Vec3> &u, std::vector<double> &von_mises) const;
        // stress (xx yy zz xy yz zx, axes of the reference configuration turned with the frame) at surface node k
        Eigen::Matrix<double,6,1> stress(const model&, int k) const;
        int surface_node(const Vec3 &p) const;                              // next to p in the reference configuration
        const Vec3 &surface_reference(int k) const {return X_[snode_[k]];}
        double max_von_mises(const model&, int *node=nullptr) const;

        // loads on the surface (solid_water): the nodes at the present state (global), from the motion of the interfaces and the
        // modes; forces on them (global) as generalized forces
        void surface_motion(const model&, std::vector<Vec3> &x, std::vector<Vec3> *v=nullptr, std::vector<Vec3> *a=nullptr) const;
        void add_surface_forces(const model&, const std::vector<Vec3> &F, VecX &f) const;
        // the forces (global) and moments (body axes) on every interface, the ground's too: of the part itself, and of such forces
        // (without modes)
        VecX interface_forces(const model&) const;
        VecX interface_forces(const model&, const std::vector<Vec3> &F) const;
        Mat3 frame(const model&) const;                                     // rotation of the part since the reference
        Vec3 frame_origin(const model&) const;                              // centre of the body of the first interface (or of the ground's)
        // surface nodes in the middle of an edge, and the ends of the edge (second-order elements)
        const std::vector<std::array<int,3>> &surface_middles() const {return middles_;}
        bool interface_face(int f) const;                                   // face f is where another part is joined
        // the local deformation and the stresses under such loads, which the few modes do not have: static shapes for load cases
        // F (3 per surface node, one per column, reference axes); the load gives their amplitudes. Before the run
        void load_shapes(const MatX &F, std::function<VecX()> amplitudes);
        static double von_mises(const Eigen::Matrix<double,6,1>&);

    private:
        struct bstate {Vec3 x, v, a; Mat3 R; Vec3 w, wd;};
        void gather(const model&, std::vector<bstate>&) const;
        struct frame_state {VecX d, vt, at; Vec3 w; Mat3 R; std::vector<Mat3> Ri;};
        void to_frame(const std::vector<bstate>&, const VecX &qd, const VecX &qdd, frame_state&) const;
        // forces (global) and moments (body axes) on the interfaces, forces of the modes
        void compute(const std::vector<bstate>&, const VecX &q, const VecX &qd, const VecX &qdd, VecX &fb, VecX &fq) const;
        VecX stress_coordinates(const model&) const;     // d, q and the static correction: columns of Us_ and Ss_

        std::string name_;
        int nm_ = 0, c0_ = 0, ne_ = 0, nR_ = 0, frame_ = 0;
        std::vector<int> ib_, nif_;                      // interfaces: body, number of nodes
        std::vector<Vec3> xr_;                           // reference: position of the bodies
        std::vector<Mat3> Rr_;                           // and orientation
        double mass_ = 0.0, beta_ = 0.0, fy_ = 0.0;
        Vec3 cog_ = Vec3::Zero(), g_ = Vec3::Zero();
        std::vector<Vec3> X_;
        MatX KR_, Mr_, Gr_[3], Fg_;                      // stiffness; mass, S^T M (e_k x) S; S^T M (1, 1, 1)
        VecX om2_, cm_, fmode_;
        // surface: nodes, faces; displacement and stress per unit of (d, q, static correction, load_shapes)
        std::vector<int> snode_;
        std::vector<std::array<int,4>> faces_;
        std::vector<char> inner_;                        // not at an interface
        std::vector<std::array<int,3>> middles_;
        std::vector<int> stie_;                          // interface of a surface node, -1: none
        MatX Us_, Ss_;
        std::function<VecX()> shapes_;
        struct setup;
        std::unique_ptr<setup> set_;
        struct spoint {std::string name; int k;};
        std::vector<spoint> points_;
        std::vector<std::string> ibname_;
    };
}

#endif
