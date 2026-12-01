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
// REEF3D::CORAL panel solver: linear radiation and diffraction by constant source panels (the method of NEMOH and
// Capytaine), giving the hydrodynamic database of hydro_db.
//
// Source distribution sigma on the panels, collocation at the centroids, time factor exp(-i w t) inside (the results are
// conjugated to CORAL's exp(i w t) at the end):
//   phi(x) = -1/(4 pi) sum_j sigma_j int_Sj G(x, xi) dS,
//   dphi/dn(x_i) = sigma_i/2 - 1/(4 pi) sum_j sigma_j n_i . grad int_Sj G dS     (the fluid side, n into the fluid)
// G = 1/r + 1/r1 + the wave part (coral_panel_green.h); the Rankine parts exact over each panel, the wave part from the
// centroid (one point per panel).
//
// Problems at each frequency, for each body b and mode j (the generalised normal n_j: n, (x - ref_b) x n on body b):
//   radiation    dphi_j/dn = n_j,   A_ij = -rho Re int phi_j n_i dS,  B_ij = -rho w Im int phi_j n_i dS
//   diffraction  dphi_D/dn = -dphi_I/dn,  phi_I = -i g/w exp(K z) exp(i K (x cos beta + y sin beta)) (unit amplitude),
//                X_i = -i w rho int (phi_I + phi_D) n_i dS
// A_inf from G = 1/r - 1/r1 (w -> infinity). Hydrostatics from the mesh (panel_mesh::hydrostatics): the buoyancy part of
// the restoring matrix about the reference point (C33, C34, C35, C44, C45, C46, C55, C56; WAMIT's convention without the
// body's weight), with the volume and centre of buoyancy in the body data.
//
// Irregular frequencies: lid panels (panel::lid, panel_mesh::add_lid) inside the waterline just below z = 0 carry sources
// too, with dphi/dn = 0 taken below the lid (the extended boundary condition; the interior problem then has no
// eigenvalues). Lid panels have no generalised normal and enter no force integral.
//
// Mean drift (Maruo 1960, Newman 1967; Pinkster 1980), surge and sway, per unit wave amplitude squared:
//   far field: the far-field elevation of the disturbance, eta_s ~ A(theta) exp(i k R)/R^(1/2),
//     A(theta) = w C0f/(2g) (2/(pi k))^(1/2) exp(-i pi/4) sum_j sigma_j A_j f(zeta_j) exp(-i k (xi_j cos theta + eta_j sin theta))
//     (C0f = K, f = exp(K zeta) in infinite depth), the momentum balance with the stationary-phase interaction term:
//     F = -(rho g/2) Cg/c [2 (2 pi/k)^(1/2) Re{A(beta) exp(i pi/4)} e_beta + int |A|^2 e_theta dtheta]
//   near field: -1/4 rho g oint |zeta_r|^2 n dl + 1/4 rho int |grad phi|^2 n dS + 1/2 rho Re int (X . conj(-i w grad phi)) n dS
//     + 1/2 Re(alpha x conj(F1)), F1 the first-order fluid force (= -w^2 M xi - the external loads), on each body.
//   QTF (qtf, difference frequency, the part quadratic in the first-order solution; Pinkster's terms for the pair
//     w_k, w_l, exp(-i w t) inside): T_kl = sum_body 1/4 rho [grad phi_k . conj grad phi_l + X_k . conj(-i w_l grad phi_l)
//     + conj X_l . (-i w_k grad phi_k)] n A - sum_wl 1/4 rho g zeta_r,k conj zeta_r,l n dl
//     + 1/4 [alpha_k x conj F1_l + conj alpha_l x F1_k]; its diagonal is the near-field mean drift; stored conjugated
//     (WAMIT's exp(i w t) convention). The second-order potential's part is not included.
//   control surface (Ferreira & Lee 1994): the momentum balance of the fluid inside a fixed vertical cylinder about each
//     body (radius drift_control times the body's largest horizontal radius, closed by a disk below the body or by
//     the sea bed): F = int [1/4 rho |grad phi|^2 n - 1/2 rho Re(grad phi conj(dphi/dn))] dS - 1/4 rho g oint |zeta|^2 n dl,
//     and the yaw moment with r x n, r x grad phi; per body (bodies outside each other's cylinder). The field there is
//     smooth, so the integrals (Gauss-Legendre in z and r, trapezoidal in theta) converge fast; for one body it equals
//     the far field to the accuracy of the quadrature.
//
// Symmetry: when the mesh is symmetric about y = 0 (every panel has its mirror image, e.g. a .gdf with ISY or the
// shapes), only the half with y > 0 is solved, for the symmetric and the antisymmetric parts of every right-hand side
// (half the Green function evaluations, a quarter of the LU).
//
// Finite depth (depth > 0): G with the sea-bed image 1/r2 (exact over the panels) and the finite-depth wave part
// (fd_green), the incident potential with cosh k0(z + h)/cosh k0 h, A_inf from the images of phi = 0 at z = 0 and
// dphi/dz = 0 at z = -h.

#ifndef CORAL_PANEL_SOLVER_H_
#define CORAL_PANEL_SOLVER_H_

#include"coral/hydro/coral_hydro_db.h"
#include"coral/panel/coral_panel_mesh.h"
#include"coral/panel/coral_panel_green.h"
#include<string>
#include<vector>

namespace coral
{
    struct panel_options
    {
        double rho = 1025.0;
        double g = 9.81;
        double depth = -1.0;               // <= 0: infinite
        std::vector<double> w;             // rad/s
        std::vector<double> beta;          // rad
        std::vector<std::string> name;     // per body (default body_<i>)
        std::vector<Vec3> ref;             // per body (default the origin)
        bool ainf = true;
        bool verbose = true;
        bool symmetry = true;              // use a symmetry about y = 0 if the mesh has it
        // mean drift forces (surge, sway): 0 none, 1 the body held fixed, 2 the body free (motions from M, A, B, C, c_ext,
        // b_ext); method 0 far field (momentum, one body), 1 near field (pressure), 2 both (the far field stored),
        // 3 control surface (surge, sway, yaw per body), 4 all three (the control surface stored)
        int drift = 0;
        int drift_method = 0;
        double drift_control = 1.2;        // radius of the control cylinder / the body's largest horizontal radius
        bool qtf = false;                  // the difference-frequency QTF (near field, surge and sway) for all frequency pairs
        std::vector<double> mass;          // per body [kg]
        std::vector<Vec3> cog;             // per body, global
        std::vector<Mat3> inertia;         // per body, about the cog, global axes
        MatX c_ext, b_ext;                 // 6 nbody x 6 nbody additional stiffness and damping (empty: none)
    };

    class panel_solver
    {
    public:
        panel_solver(const panel_mesh &mesh, const panel_options &opt);

        // all frequencies and headings
        hydro_db solve();

        // the radiation potentials (6 nbody columns) and the diffraction potentials (one per heading) on the panels at
        // the last frequency solved, exp(-i w t)
        Eigen::MatrixXcd phi_rad, phi_dif;
        Eigen::MatrixXcd sigma_rad, sigma_dif;
        // drift at the last frequency: far and near field (surge, sway per heading, body 1 for the far field), the
        // motions per heading, and the energy balance of the far field (P_cross + P_scattered)/P_scattered
        Eigen::MatrixXd drift_far, drift_near;
        Eigen::MatrixXd drift_ctrl;        // control surface: surge, sway, yaw (about the reference point) per body
        Eigen::MatrixXcd rao;
        std::vector<double> energy_balance;

    private:
        const panel_mesh &m;
        panel_options o;
        int N, nb;
        bool fd = false;                   // finite depth
        bool sym = false;                  // symmetric about y = 0
        std::vector<int> rows;             // the panels of the rows (y > 0 with symmetry, else all)
        std::vector<int> mir;              // mirror image of each panel about y = 0
        Eigen::MatrixXd Sr, Si, Dr, Di;    // Rankine 1/r and 1/r1 parts: int G dS and n_i . grad int G dS
        Eigen::MatrixXd Sb, Db;            // finite depth: 1/r2 (image about the sea bed)
        Eigen::MatrixXd nj;                // N x 6 nbody generalised normals

        // the first-order quantities of the near field per frequency, for the QTF: [k][a nh + j] on the body panels
        // bp, [k] (nw x nh) at the waterline points, [k] (3 nb x nh) rotations and first-order forces
        std::vector<int> q_bp, q_wlp;
        std::vector<double> q_dl;
        std::vector<std::vector<Eigen::Vector3cd>> q_v, q_X;
        std::vector<Eigen::MatrixXcd> q_z, q_al, q_F;
        void build_qtf(hydro_db &db) const;

        void rankine();
        template<class Mat> void solve_system(const Mat &S, const Mat &D, const Mat &rhs, Mat &sigma, Mat &phi) const;
        void solve_frequency(double omega, hydro_db &db, int k);
        void solve_ainf(hydro_db &db);
        void hydrostatics(hydro_db &db) const;
        void drift(double omega, double kw, const fd_green *fg, const Eigen::MatrixXcd &sigma, const Eigen::MatrixXcd &phi,
                   const Eigen::MatrixXcd &phiI, hydro_db &db, int k);
    };
}

#endif
