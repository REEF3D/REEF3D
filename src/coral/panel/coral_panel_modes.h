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
// REEF3D::CORAL panel solver: generalized modes (Newman 1994): a displacement field u_j(x) of the body surface beside
// the six rigid modes, with the generalised normal n_j = u_j . n in the body condition and in the force integrals; the
// database then holds 6 nbody + M modes (hydro_db::nmode), the flexible ones after all bodies, as the generalized
// coordinates of the model after its bodies.
//
// A mode here is a beam shape: stations along x (the hull girder's nodes) with the translation u and the rotation theta
// of the section at each; a point p of the hull moves with its section,
//   u(p) = u(x) + theta(x) x (p - a(x)),      a(x) the beam axis at the station (linear between the stations),
// ahead of the first and behind the last station with the end section. Its gradient (the rotation of the sections and,
// where they turn against each other, the strain) enters the hydrostatic restoring.
//
// Sources: a mode of CORAL's linear analysis (mode_shapes.dat of a free-free member: the frequency and the modal mass
// come with it), the bending modes of a uniform free-free Euler-Bernoulli beam, or the stations given directly.

#ifndef CORAL_PANEL_MODES_H_
#define CORAL_PANEL_MODES_H_

#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    struct flex_mode
    {
        std::string name;
        int body = 0;                  // the body whose surface moves (0-based)
        std::vector<Vec3> a;           // the stations: points of the beam axis, x ascending
        std::vector<Vec3> u, th;       // translation and rotation (global axes) per unit modal amplitude
        double frequency = 0.0;        // [Hz], 0: not known (dry mode of the structure)
        double mass = 0.0;             // modal mass, 0: not known

        // the displacement of the point p and its gradient G(a, b) = d u_a/d x_b
        void displacement(const Vec3 &p, Vec3 &up, Mat3 &G) const;
        // the axis point and the rotation of the section at x (the end sections beyond the ends)
        void section(double x, Vec3 &ax, Vec3 &ts) const;
        // the curvature of the vertical bending d theta_y/dx at x (per unit amplitude; the bending moment is EI times it)
        double curvature(double x) const;
        // stations sorted along x (after filling a, u, th)
        void sort();

        // mode q (1-based) of mode_shapes.dat; the bodies whose name starts with prefix (a member's nodes "<member>:"),
        // empty: all
        static flex_mode read(const std::string &file, int q, const std::string &prefix="");
        // vertical bending mode n (1: two nodes, 2: three nodes, ...) of a uniform free-free beam from x0 to x1 with its
        // axis at the height za, the largest deflection (at the ends) 1, on ns stations; its modal mass is a quarter of
        // the beam's mass, its frequency (beta_n/L)^2 (EI/m')^(1/2) [rad/s], beta_n = free_free_beta(n)
        static flex_mode bending(int n, double x0, double x1, double za=0.0, int ns=201);
        static double free_free_beta(int n);
        // a rigid mode as a shape (tests): dof 0..5 about ref, stations from x0 to x1
        static flex_mode rigid(int dof, const Vec3 &ref, double x0, double x1, int ns=3);
        // the parity about the plane y = 0 (the beam axis in it): +1 for u_x, u_z, theta_y (vertical bending, axial), -1
        // for u_y, theta_x, theta_z (horizontal bending, torsion); throws for a mode with both
        int parity() const;
    };

    class panel_mesh;
    // the hydrostatic restoring of the generalized modes on body b of the mesh (reference point ref of its rigid modes):
    // the change of the generalized pressure force -int p (u_i . n) dS of mode i with the surface displaced by mode j, the
    // shapes moving with the body's material (p = -rho g z; n dS of the displaced surface by Nanson's formula):
    //   C_ij = -rho g int [w_j n_i + z (div u_j n_i - n . (u_i . grad) u_j)] dS,
    // for a rigid rotation i (about e_i, the lever taken to the displaced point) also - rho g int z (e_i x u_j) . n dS, and
    // for a generalized mode i with a rigid rotation j (the shape turns with the body) - rho g int z (e_j x u_i) . n dS;
    // the rigid modes as the fields e_i and e_i x (x - ref). (6 + k) square for the k modes, the six rigid ones first;
    // the pairs of two rigid modes left zero. The pressure being a conservative load, symmetric (to the quadrature)
    MatX flex_restoring(const panel_mesh &m, int b, const Vec3 &ref, const std::vector<const flex_mode*> &modes, double rho_g);
    // the stiffness of the still-water loads (the hydrostatic pressure on the hull and the weight) through the
    // second-order displacement of the sections, which flex_restoring (the change of the pressure load with the
    // first-order displacement) leaves out. The sections turn as rigid bodies and the axis keeps its length: with the
    // amplitudes q a point at r from the axis moves by sum_ij q_i q_j D_ij/2,
    //   D_ij = [theta_i x (theta_j x r) + theta_j x (theta_i x r)]/2 - e_x int^x (theta_yi theta_yj + theta_zi theta_zj) dx',
    // and a load F0 there gives the stiffness -F0 . D_ij:
    //   Cg_ij = -rho g int z n . D_ij dS + g int m' D_ij,z(x, 0, zg) dx,
    // the weight uniform along the hull of body b (mass, at the height zg). k square for the k modes. With it a rigid
    // rotation given as a shape about an axis through the reference point has the rigid mode's restoring
    // rho g (S + V z_b) - m g z_g; a box of draught T in bending: Cg_ij = -rho g B T (3 T/2 + zg) int w_i' w_j' dx
    // (the bottom, the thrust on the ends through the shortening, the weight). Only meaningful with the weight: the
    // modal structure does not hold it, and for dry free-free modes its first-order parts vanish
    MatX flex_geometric(const panel_mesh &m, int b, const std::vector<const flex_mode*> &modes, double rho_g, double g, double mass,
                        double zg);
}

#endif
