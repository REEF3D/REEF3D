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
// Generalized modes (panel_options::modes, Newman 1994): M displacement fields u_j of the body surface after the 6 nbody
// rigid modes, n_j = u_j . n (the mean over the panel) in the same radiation problems and force integrals. Their
// hydrostatic restoring is the pressure's part with the shapes moving with the body (a surge of the body changes no
// generalized force):
//   C_ij = -rho g int [w_j n_i + z (div u_j n_i - n . (u_i . grad) u_j)] dS       (w the vertical displacement),
// for every pair with a generalized mode, with the terms of a rigid rotation turning the lever and the shape
// (panel_solver::hydrostatics); symmetric; rho g int_waterplane w_i w_j dA for vertical shapes of wall-sided bodies. Newman's C_ij = rho g int n_j (w_i + z div u_i) dS (WAMIT) takes the shapes fixed in
// space and leaves the difference to the weight's part; neither holds the weight or the stiffness of the structure under
// its still-water loads (terms of the order of the draught times the slope of the shape, squared).
//
// Irregular frequencies: lid panels (panel::lid, panel_mesh::add_lid) inside the waterline just below z = 0 carry sources
// too, with dphi/dn = 0 taken below the lid (the extended boundary condition; the interior problem then has no
// eigenvalues). Lid panels have no generalised normal and enter no force integral.
//
// Damping lid on the free surface between hulls (panel::gap, panel_mesh::add_gap_lid; Chen 2004, Newman 2004): there
//   dphi/dz = K (1 + i eps) phi       (phi the total potential, time factor exp(-i w t); eps > 0 takes energy out)
// instead of K phi: the losses of the narrow gap between side-by-side hulls or of a moonpool (separation at the bilges, friction)
// that potential flow leaves out and that limit the resonance of the water in it. The lid at z = 0 carries sources too. As
// the Green function has dG/dz = K G on z = 0, the jump of a source panel there is all that is left, and the condition becomes
//   sigma + i eps K phi_d = -i eps K phi_I,     phi_d = S sigma the disturbance (radiation: the right-hand side is zero).
// A and B stay symmetric; the energy balance of the far field has the lid's power 1/2 rho w K eps int |phi|^2 dS besides; for
// w -> infinity phi = 0 at z = 0 and the lid drops out. The logarithmic singularity of the wave part at R = 0 on z = 0: its mean over
// the panel (an equivalent distance). eps = 0: no sources, the elevation in the gap only. The lid's coefficient comes from
// measurements or CFD. Not with solver 1, interaction or qtf_potential.
//
// Mean drift (Maruo 1960, Newman 1967; Pinkster 1980), per unit wave amplitude squared:
//   far field: the far-field elevation of the disturbance, eta_s ~ A(theta) exp(i k R)/R^(1/2),
//     A(theta) = w C0f/(2g) (2/(pi k))^(1/2) exp(-i pi/4) sum_j sigma_j A_j f(zeta_j) exp(-i k (xi_j cos theta + eta_j sin theta))
//     (C0f = K, f = exp(K zeta) in infinite depth), the momentum balance with the stationary-phase interaction term:
//     F = -(rho g/2) Cg/c [2 (2 pi/k)^(1/2) Re{A(beta) exp(i pi/4)} e_beta + int |A|^2 e_theta dtheta]
//   near field (all six modes, inertial frame, moments about the reference point; Pinkster 1980): with the first-order
//     translation xi, rotation alpha, X = xi + alpha x r, H the second-order rotation (lower triangular: H21 = a4 a5,
//     H31 = a4 a6, H32 = a5 a6, H11 = -(a5^2 + a6^2)/2, ...), F1p, M1p the first-order pressure force and moment on the
//     mean surface (from Newton: the fluid load minus the rotated buoyancy, the moment also minus the weight's),
//     W_b = rho g int z n dS, M0 = rho g int z (r x n) dS:
//     F = -1/4 rho g oint |zeta_r|^2 n dl + int [1/4 rho |grad phi|^2 + 1/2 rho Re(X . conj grad phi_t)] n dS
//         + rho g int (H r)_z n dS + alpha x F1p + H W_b,
//     M = the same with r x n, + alpha x M1p + xi x F1p + H M0 + xi x (alpha x W_b)
//     (mean values: 1/2 Re of the products; in surge and sway the hydrostatic terms cancel).
//   QTF (qtf, difference frequency, the part quadratic in the first-order solution, all six modes): the same terms for
//     the pair (w_k, beta_k), (w_l, beta_l) of all frequencies and headings, each product B(P, Q) of two first-order
//     quantities as 1/4 [B(P_k, conj Q_l) + B(conj P_l, Q_k)] (exp(-i w t) inside); its diagonal is the near-field mean
//     drift; stored conjugated (WAMIT's exp(i w t) convention). qtf_potential adds the second-order potential's part
//     (coral_panel_second.cpp).
//   control surface (Ferreira & Lee 1994): the momentum balance of the fluid inside a fixed vertical cylinder about each
//     body (radius drift_control times the body's largest horizontal radius, closed by a disk below the body or by
//     the sea bed; where it would reach another body a surface fitted to the body that passes half way between the two,
//     coral_panel_control.h): F = int [1/4 rho |grad phi|^2 n - 1/2 rho Re(grad phi conj(dphi/dn))] dS - 1/4 rho g oint |zeta|^2 n dl,
//     and the yaw moment with r x n, r x grad phi; per body. The field there is
//     smooth, so the integrals (Gauss-Legendre in z and r, trapezoidal in theta) converge fast; for one body it equals
//     the far field to the accuracy of the quadrature, for several the sum over the bodies does. A damping lid in the gap
//     adds its force on the water, int <p grad eta> dS with p = rho w eps phi (to the first order in eps), which the far field
//     needs too to give the bodies' force.
//
// Symmetry: when the mesh is symmetric about y = 0 (every panel has its mirror image, e.g. a .gdf with ISY or the
// shapes), only the half with y > 0 is solved, for the symmetric and the antisymmetric parts of every right-hand side
// (half the Green function evaluations, a quarter of the LU). When it is symmetric about x = 0 as well, a quarter
// (x > 0, y > 0) is solved for the four parities (a quarter of the Green function evaluations, a sixteenth of the LU).
//
// Finite depth (depth > 0): G with the sea-bed image 1/r2 (exact over the panels) and the finite-depth wave part
// (fd_green), the incident potential with cosh k0(z + h)/cosh k0 h, A_inf from the images of phi = 0 at z = 0 and
// dphi/dz = 0 at z = -h.
//
// The linear systems (solver): 0 dense LU; 1 iterative (solve(): each frequency and A_inf): the influence of the sources
// as hierarchical matrices (coral_panel_hmatrix.h), the Rankine parts once and the wave part per frequency, with the
// symmetry about y = 0 one component per parity (the sum and the difference of a panel and its image), GMRES for all
// right-hand sides together with the sparse LU of the near field as the preconditioner. The same results to the
// tolerances (aca_eps, gmres_tol); the mean drift and the QTF's quadratic part follow from the sources as before.

#ifndef CORAL_PANEL_SOLVER_H_
#define CORAL_PANEL_SOLVER_H_

#include"coral/hydro/coral_hydro_db.h"
#include"coral/panel/coral_panel_mesh.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_modes.h"
#include<functional>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class hmatrix;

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
        bool gap_pairs = false;            // the elevation on a damping lid: heading h of the first half with that of h + nh/2 (quay)
        bool symmetry = true;              // use a symmetry about y = 0 if the mesh has it
        bool symmetry_x = true;            // and about x = 0 too
        // mean drift forces (surge, sway): 0 none, 1 the body held fixed, 2 the body free (motions from M, A, B, C, c_ext,
        // b_ext); method 0 far field (momentum, one body), 1 near field (pressure), 2 both (the far field stored),
        // 3 control surface (surge, sway, yaw per body), 4 all three (the control surface stored)
        int drift = 0;
        int drift_method = 0;
        double drift_control = 1.2;        // radius of the control cylinder / the body's largest horizontal radius
        bool qtf = false;                  // the difference-frequency QTF (near field, all modes) for all frequency pairs
        bool qtf_potential = false;        // and the second-order potential's part (indirect method) for 0 < w_k - w_l <= qtf_dw
        double qtf_dw = 0.5;               // [rad/s]
        double qtf_fs_radius = 4.0;        // free-surface integral: out to this times the bodies' largest radius (with
                                           // qtf_sum at least three beat lengths 2 pi/(k(s) - 2 k(s/2)), s = qtf_sum)
        double qtf_fs_ds = 0.0;            // its cell size [m] (0: a sixth of the shortest wave length)
        bool qtf_fs_far = true;            // free-surface points beyond 2.25 rho_max: the propagating wave by a multipole
                                           // expansion, the local field from clusters of panels (else every point directly)
        double qtf_sum = 0.0;              // > 0: the sum-frequency QTF for w_k + w_l <= qtf_sum (quadratic part, and with
                                           // qtf_potential the second-order potential's part)
        double qtf_band = 0.0;             // > 0: the difference-frequency QTF only for |w_k - w_l| <= qtf_band [rad/s] (the
                                           // mean drift k = l always); the other pairs are zero and not stored
        double qtf_heading_band = -1.0;    // >= 0: the QTF (difference and sum) only for the heading pairs with
                                           // |beta_1 - beta_2| <= qtf_heading_band [rad]; the other pairs are not stored
        bool interaction = false;          // identical bodies (translated copies of body 1): the isolated body and the
                                           // interaction by partial waves (Kagemoto & Yue; coral_panel_farm.cpp), near-field drift
        double interaction_dw = 0.0;       // > 0: the isolated body on a grid of this step [rad/s], interpolated (cubic) to
                                           // the frequencies, the interaction at every frequency (fine frequency steps for
                                           // farms at the cost of a coarse one)
        // the linear systems of solve() (each frequency, A_inf): 0 dense LU (N^3 time, N^2 memory), 1 iterative: the
        // influence as hierarchical matrices (ACA, coral_panel_hmatrix.h; the Rankine parts once, the wave part per
        // frequency) and GMRES preconditioned by the sparse LU of the near field (the dense blocks). With the symmetry
        // about y = 0 only (that about x = 0 is not used); not with interaction, qtf_potential or seakeeping()
        int solver = 0;
        double aca_eps = 1.0e-8;           //   iterative: relative accuracy of the low-rank blocks
        double aca_eta = 3.0;              //   admissibility of a block: max(diam) <= eta dist
        int aca_leaf = 64;                 //   the largest cluster not split
        double gmres_tol = 1.0e-10;        //   relative residual
        int gmres_restart = 100;
        int gmres_maxit = 3000;
        // damping of the free surface on the panels of a damping patch (panel::damp, panel_mesh::add_damping; solve()
        // with the dense solver only): the linear free-surface condition with a damping term, phi_tt + eps w phi_t
        // + g phi_z = 0 there (Chen 2005's epsilon), against the undamped resonance of the water between two bodies.
        // The patch's sources just below z = 0 take water in proportion to the pressure: sigma = -i eps K phi (K = w^2/g,
        // exp(-i w t)), which is that condition in the limit of the patch at z = 0. 0: no damping (sigma = 0 there).
        // The far-field drift is then the momentum the bodies and the patch take together
        double fs_damping = 0.0;
        // free-surface elevation at these points (z = 0), per frequency in panel_solver::probe_eta
        std::vector<Vec3> probes;
        std::vector<double> mass;          // per body [kg]
        std::vector<Vec3> cog;             // per body, global
        std::vector<Mat3> inertia;         // per body, about the cog, global axes
        MatX c_ext, b_ext;                 // 6 nbody x 6 nbody additional stiffness and damping (empty: none)
        // generalized modes (coral_panel_modes.h): radiation, excitation and hydrostatic restoring of 6 nbody + M modes
        // (solve() only; not with drift, qtf or interaction)
        std::vector<flex_mode> modes;
        // the weight of the flexible body, uniform along it (mass, at the height zg): with it the stiffness of the still-water
        // loads on the modes (flex_geometric, coral_panel_modes.h) is added to their restoring; mass <= 0: left out
        double mode_mass = 0.0, mode_zg = 0.0;
    };

    // a ship advancing at the speed U in regular waves of the frequency w0 (deep water): the radiation and diffraction at
    // the encounter frequency we = w0 - k0 U cos(beta) with the zero-speed Green function, the incident wave of the wave
    // number k0 = w0^2/g, the body conditions with the m-terms of the uniform stream (m5 = U n_z, m6 = -U n_y; the ship moves
    // in +x, beta = 180 deg head waves) and the forces by Tuck's theorem (Salvesen-Tuck-Faltinsen's speed terms), the motions
    // and the added resistance by Maruo's far-field formula with the Kochin function of the forward-speed waves
    // (Kashiwagi's form: kappa(m) = (we + m U)^2/g, -int_-inf^k1 + int_k2^k3 + int_k4^inf). One body.
    struct seakeeping_options
    {
        double U = 0.0;                    // [m/s]
        double beta = 3.141592653589793;   // wave heading [rad] (pi: head waves)
        std::vector<double> w0;            // wave frequencies [rad/s]
        std::vector<int> free;             // the free modes 0..5 (empty: all); the others held. Rankine with generalized
                                           // modes (rankine_options::modes): 6.. are these
        double mass = 0.0;                 // <= 0: rho times the displaced volume
        Vec3 cog = Vec3::Zero();
        Mat3 inertia = Mat3::Zero();       // about the cog, global axes
        double m_range = 10.0;             // Maruo: the open ranges of m out to this times max(g/U^2, k0)
        int m_order = 8;                   // Gauss points per segment
        // Rankine: > 0: the open ranges end where the wave 2 pi/kappa gets shorter than m_panel times the hull's mean
        // waterline panel (flat panels: beyond it the hull's and the waterline's integrals no longer cancel, and the
        // rest grows with m_range; panel/README.md). 0: m_range alone
        double m_panel = 0.0;
        // the structure of the generalized modes (Rankine): modal mass, stiffness and damping per mode; empty: the mass
        // and m (2 pi f)^2 of the mode (flex_mode::mass, frequency), no damping
        std::vector<double> mode_mass, mode_stiffness, mode_damping;
        // Rankine: the lift of the hull at forward speed as a linear damping (no wake or Kutta condition in the panel
        // model): the force -b w at x = lift_x (global), w = z' - (lift_x - ref_x) theta' + U theta, in heave and pitch.
        // 0: none
        double lift = 0.0, lift_x = 0.0;   // [N s/m], [m]
        // viscous roll damping on roll when it is free (both methods; hydro/coral_roll_damping.h, `roll_ikeda`):
        // roll_b44(phi_a, we, U) [N m s], the equivalent linear coefficient at the roll amplitude phi_a [rad], the
        // encounter frequency and the speed. With roll_wave_amp > 0 phi_a = |xi4| roll_wave_amp, solved for (equivalent
        // linearization: |xi4(B44(phi))| a - phi falls with phi, bisection), else phi_a = roll_amp. Empty: none
        // roll_b44_b: the second ship's (rankine_options::ships, its roll mode 9); both amplitudes are solved for together
        std::function<double(double, double, double)> roll_b44, roll_b44_b;
        double roll_amp = 0.0, roll_wave_amp = 0.0;   // [rad], [m]
    };
    // the motions (C - we^2 (M + A) - i we B) xi = b on the free modes fr: Z s = b with so's viscous roll damping added to
    // the roll row (fr holds 3), the second ship's to its own (fr holds 9); returns the B44 used (0: none), the second
    // ship's in b44_b
    double solve_motions(const seakeeping_options &so, const std::vector<int> &fr, const Eigen::MatrixXcd &Z,
                         const Eigen::VectorXcd &b, double we, Eigen::VectorXcd &s, double *b44_b = nullptr);

    struct seakeeping_result
    {
        double w0 = 0.0, we = 0.0, k0 = 0.0;
        MatX A, B;                         // 6 x 6 (Rankine with generalized modes: 6 + M) at we with the speed terms
        Eigen::VectorXcd X, xi;            // per unit wave amplitude, exp(-i we t), phase against the wave at the origin
        // Rankine: the mass and restoring matrices of the motions' equation, about the reference point (the structure's
        // stiffness of generalized modes in C): (C - we^2 (M + A) - i we B) xi = X on the free modes
        MatX M, C;
        double raw = 0.0;                  // added resistance per unit wave amplitude squared [N/m^2], free (moving) ship
        double raw_fixed = 0.0;            // the same held fixed (diffraction only)
        double b44_visc = 0.0;             // the viscous roll damping in the motions [N m s] (seakeeping_options::roll_b44)
        double b44_visc_b = 0.0;           // the second ship's (roll_b44_b)
        // Rankine only: the added resistance by pressure integration on the hull (near field, coral_panel_rankine.h), free
        // and fixed, and its parts for the free ship: waterline, |grad phi|^2, motion through the pressure gradient, rotation
        double raw_near = 0.0, raw_near_fixed = 0.0;
        // rankine_options::pair: these of ship B (raw_near and its parts above: ship A)
        double raw_near_b = 0.0, raw_near_fixed_b = 0.0;
        Eigen::Vector4d raw_near_parts_b = Eigen::Vector4d::Zero();
        Eigen::Vector4d raw_near_parts = Eigen::Vector4d::Zero();
        // Rankine with rankine_options::control: the added resistance from the momentum through a control surface about
        // the ship, free and fixed, its parts for the free ship (the surface below z = 0, its waterline); pair: about ship
        // A, about ship B, and from the box between the two (no body in it: zero if the free surface keeps the momentum)
        double raw_ctrl = 0.0, raw_ctrl_fixed = 0.0, raw_ctrl_b = 0.0, raw_ctrl_fixed_b = 0.0, raw_ctrl_gap = 0.0, raw_ctrl_fixed_gap = 0.0;
        Eigen::Vector2d raw_ctrl_parts = Eigen::Vector2d::Zero();
        // Rankine with the near field, the free ship: the relative wave elevation per unit wave amplitude at the middle of
        // the waterline edges of both sides (zeta: incident, diffracted and radiated waves less the vertical motion;
        // zeta_inc: the incident wave alone less the motion, what `fk` cuts the wetted surface at), the edge's length and
        // its weight n_x dl/|n_h| in the waterline part of the added resistance, -rho g/4 sum |zeta|^2 weight (0: left out),
        // and |n_h| of the panel above the edge (small on a flat counter: the elevation from the pressure is not one there)
        struct wl_point {Vec3 x; std::complex<double> zeta, zeta_inc; double len, weight, nh;};
        std::vector<wl_point> wl;
        // with rankine_options::hull_pressure, the free ship: the first-order pressure per unit wave amplitude on the hull
        // panels of both sides [Pa/m], exp(-i we t): p the dynamic pressure -rho (-i we + W . grad) phi of the incident,
        // diffracted and radiated waves at the panel's mean position, ph = -rho g (the panel's rise). p + ph is the change of
        // pressure on the moving panel but for the motion through the gradient of the steady dynamic pressure
        struct hull_point {panel q; std::complex<double> p, ph;};
        std::vector<hull_point> hull_p;
        // with rankine_options::probes: phi and grad phi (rows 4 i .. 4 i + 3 for point i) at the fixed points per unit of each mode, in the last
        // column the diffracted wave per unit wave amplitude (without the incident wave), exp(-i we t). A mode that was not solved (antisymmetric, waves along x): 0
        Eigen::MatrixXcd probe;
    };
    // these pressures as a VTK file: |p + ph|, its phase [deg] and the real and imaginary parts of p and p + ph, all
    // divided by rho g (per unit wave amplitude)
    void write_hull_pressure(const std::string &file, const seakeeping_result &r, double rho, double g);

    // the waves exp(i m x) of a ship at the speed U (along +x) and the encounter frequency we that travel along x, water of the
    // depth h (<= 0: deep): the roots of (we + m U)^2 = g |m| tanh(|m| h), k1 < k2 < 0 and, below the encounter frequency
    // we_c only, 0 < k3 < k4: the waves ahead of the ship. we_c = max over k of (g k tanh kh)^(1/2) - U k: g/(4 U) (tau = 1/4) in
    // deep water, less in finite depth, 0 from U = (g h)^(1/2) on. U > 0
    struct encounter_waves
    {
        encounter_waves(double U, double we, double g, double h);
        double k1, k2, k3 = 0.0, k4 = 0.0, we_c;
        bool low;
    };

    // Maruo's added resistance (Kashiwagi's form) from h2(m, kappa, n) = |H(m, n)|^2 + |H(m, -n)|^2, the Kochin function of the
    // sources' kind (H = int sigma exp(kappa z - i m x - i n y) dS, CORAL's sigma); the open ranges to m_range max(g/U^2, k0)
    double maruo_integral(double U, double we, double k0, double cos_beta, double g, double rho, double Lx, double m_range,
                          int order, const std::function<double(double, double, double)> &h2);
    // nout integrals on the same points of m at once: h2v(m, kappa, n, v) writes the nout integrands (each a sum of |H|^2)
    std::vector<double> maruo_integral(double U, double we, double k0, double cos_beta, double g, double rho, double Lx,
                                       double m_range, int order, int nout,
                                       const std::function<void(double, double, double, double *)> &h2v, double kap_max = 0.0,
                                       double depth = -1.0);
    // (kap_max > 0: the open ranges no further than kappa = kap_max)
    // depth h > 0: kappa(m) is the wave number of g kappa tanh(kappa h) = (we + m U)^2, H = int sigma cosh kappa(z + h)/cosh(kappa h)
    // exp(-i m x - i n y) dS, and the integrand has the factor 1/T'(kappa), T = kappa tanh(kappa h) (deep water: 1): the potential of
    // the waves that leave is H/(T(kappa) - (we + m U)^2/g) in wave-number space, its residue k/(n T') and the depth integral of
    // cosh^2/cosh^2(kappa h) = T'/(2 kappa); m - k0 cos(beta) as in deep water (wave action: the incident wave gives up as much as
    // leaves, with the momentum k0 cos(beta) per unit)

    class panel_solver
    {
    public:
        panel_solver(const panel_mesh &mesh, const panel_options &opt);

        // all frequencies and headings
        hydro_db solve();
        std::vector<seakeeping_result> seakeeping(const seakeeping_options &so);

        // the radiation potentials (6 nbody columns) and the diffraction potentials (one per heading) on the panels at
        // the last frequency solved, exp(-i w t)
        Eigen::MatrixXcd phi_rad, phi_dif;
        Eigen::MatrixXcd sigma_rad, sigma_dif;
        // drift at the last frequency: far field (surge, sway per heading, all bodies together), near field (6 per body), the
        // motions per heading, and the energy balance of the far field (P_cross + P_scattered)/P_scattered
        Eigen::MatrixXd drift_far, drift_near;
        Eigen::MatrixXd drift_ctrl;        // control surface: surge, sway, yaw (about the reference point) per body
        Eigen::MatrixXcd rao;
        std::vector<double> energy_balance;
        // the elevation at panel_options::probes, per frequency (sorted) a matrix probes x (6 nbody + M + headings),
        // exp(i w t): the radiated wave per unit displacement of each mode, then per heading the wave on the fixed
        // bodies (incident and diffracted) per unit wave amplitude
        std::vector<Eigen::MatrixXcd> probe_eta;

        // the elevation on the damping lid (gap panels), per frequency (sorted) and heading, unit wave amplitude: the mean over
        // the lid of |eta|, its largest value and that at the middle of the lid (the mean of eta over the panels nearest to its
        // centroid), [0] the hulls held, [1] with drift = 2 the hulls in their motions
        struct gap_elevation {double w = 0.0, beta = 0.0, mean[2] = {0.0, 0.0}, max[2] = {0.0, 0.0}, mid[2] = {0.0, 0.0};};
        std::vector<gap_elevation> gap_eta;
        void write_gap(const std::string &file) const;

    private:
        const panel_mesh &m;
        panel_options o;
        int N, nb;
        bool fd = false;                   // finite depth
        bool sym = false;                  // symmetric about y = 0
        bool symx = false;                 // and about x = 0
        int ndamp = 0;                     // panels of damping patches
        std::vector<int> rows;             // the panels of the rows (y > 0 with symmetry, else all)
        std::vector<int> mir;              // mirror image of each panel about y = 0
        std::vector<int> mirx;             // and about x = 0
        std::vector<int> gap;              // the panels of the damping lid
        std::vector<int> gap_mid;          // those nearest to its centroid
        std::vector<double> gap_R;         // and the distance of the wave part's own influence (the mean of ln R over the panel)
        bool absorbs = false;              // a damping lid or patch with eps > 0
        Eigen::MatrixXd Sr, Si, Dr, Di;    // Rankine 1/r and 1/r1 parts: int G dS and n_i . grad int G dS
        Eigen::MatrixXd Sb, Db;            // finite depth: 1/r2 (image about the sea bed)
        Eigen::MatrixXd nj;                // N x (6 nbody + M) generalised normals (M generalized modes: u_j . n)

        // the near field: per frequency the first-order quantities, [a nh + j] on the body panels bp, (nw x nh) at the
        // waterline points, (3 nb x nh) per body: translation, rotation, first-order pressure force and moment on the mean
        // surface; and the geometry: per body int r_m n dS, int r_m (r x n) dS (columns m = x, y, z; r from the
        // reference point), the buoyancy rho g int z n dS and its moment
        struct near_data
        {
            double w = 0.0;
            std::vector<Eigen::Vector3cd> v, X;
            Eigen::MatrixXcd z, xi, al, F1p, M1p;
            // second-order potential: the disturbance sources (N x nh), its potential and horizontal gradient on the
            // free-surface points and at the waterline points, d/dn grad phi (total) on the body panels
            Eigen::MatrixXcd st, fp, fx, fy, wp, wx, wy;
            std::vector<Eigen::Vector3cd> wn;
        };
        std::vector<near_data> q_;
        bool qtf_done_ = false;            // the QTF already made frequency by frequency (interaction with qtf_band)
        std::vector<int> q_bp, q_wlp;
        std::vector<Vec3> q_wmid;
        std::vector<double> q_dl;
        std::vector<Mat3> qI, qJ;
        std::vector<Vec3> qWb, qM0;
        void near_geometry(const std::vector<int> &bp, const std::vector<int> &wlp, const std::vector<Vec3> &wmid,
                           const std::vector<double> &dl);
        // the quadratic second-order load (6 nb, exp(-i w t)) of the pair of waves: frequency k (K) from heading jk and
        // frequency l (L) from heading jl:
        // T = 1/4 [B(P_k, conj Q_l) + B(conj P_l, Q_k)] summed over Pinkster's terms; T(K, K) real: the mean drift
        Eigen::VectorXcd near_pair(const near_data &K, const near_data &L, int jk, int jl) const;
        void build_qtf(hydro_db &db) const;
        // the pairs that qtf_band and qtf_heading_band keep
        bool qtf_freqs(double wk, double wl) const;
        bool qtf_heads(int j1, int j2) const;
        // the second-order potential (coral_panel_second.cpp): the free-surface points (area, window, its radial
        // derivative), the potential and gradient of sources at points, the first-order fields kept per frequency, and
        // the QTF part -i W rho [int phi2_I n_j dS + int psi_j (B - dphi2_I/dn) dS - 1/g int_SF psi_j Q dS]/2
        std::vector<Vec3> fs_x;
        std::vector<double> fs_a, fs_w, fs_dw;
        Vec3 fs_c = Vec3::Zero();
        void fs_setup();
        void field(double K, const fd_green *fg, const Eigen::MatrixXcd &src, const std::vector<Vec3> &pts,
                   std::vector<Eigen::MatrixXcd> &out) const;
        void second_store(near_data &cur, double omega, double kw, const fd_green *fg, const Eigen::MatrixXcd &st) const;
        void second_order(hydro_db &db, bool sum);

        void rankine();
        // solver 1: the Rankine parts of the rows as a hierarchical matrix, components 4 q + t: the parity q about y = 0
        // (0 the sum of a panel and its image, 1 the difference; without the symmetry q = 0, the panel alone) and t = 0, 1
        // S and D with 1/r + 1/r1, t = 2, 3 with 1/r - 1/r1 (A_inf); in finite depth both with 1/r2
        std::shared_ptr<hmatrix> hr_;
        void rankine_h();
        // D sigma = rhs, phi = S sigma at the frequency omega (ainf: w -> infinity) by GMRES
        void solve_h(double omega, const fd_green *fg, bool ainf, const Eigen::MatrixXcd &rhs, Eigen::MatrixXcd &sigma,
                     Eigen::MatrixXcd &phi);
        template<class Mat> void solve_system(const Mat &S, const Mat &D, const Mat &rhs, Mat &sigma, Mat &phi) const;
        void solve_frequency(double omega, hydro_db &db, int k);
        void solve_interaction(hydro_db &db);
        void influence(double omega, const fd_green *fg, Eigen::MatrixXcd &S, Eigen::MatrixXcd &D) const;
        void solve_ainf(hydro_db &db);
        void hydrostatics(hydro_db &db) const;
        void drift(double omega, double kw, const fd_green *fg, const Eigen::MatrixXcd &sigma, const Eigen::MatrixXcd &phi,
                   const Eigen::MatrixXcd &phiI, hydro_db &db, int k);
    };
}

#endif
