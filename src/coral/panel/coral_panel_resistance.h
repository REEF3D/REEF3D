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
// REEF3D::CORAL panel solver: the steady wave resistance, sinkage and trim of a ship in calm water (sinkage and trim fixed, or
// those of the running position: running_trim), in deep water or over a flat sea bed (depth), in open water or between the walls
// of a towing tank (tank).
//
// The ship advances at U along +x (bow at the largest x); in the ship's frame the flow is -U e_x. The hull mesh is the
// wetted surface below z = 0 (panel_mesh, normals into the fluid), symmetric about y = 0. k0 = g/U^2, Fr = U/(g L)^(1/2).
//
// Michell's thin-ship integral (Michell 1898; Newman, Marine Hydrodynamics), the hull y = +-f(x, z):
//   R = 4 rho g^2/(pi U^2) int_1^inf |P(l)|^2 l^2/(l^2 - 1)^(1/2) dl,  P = int int f_x exp(k0 l^2 z + i k0 l x) dx dz.
//   On the panel mesh of both sides n_x dS = -f_x dx dz, so P = -1/2 int_S n_x exp(a . x) dS with a = (i k0 l, 0, k0 l^2),
//   integrated exactly over each flat panel (in the panel's plane exp(a . x) = div_t(a_t exp(a . x))/(a_t . a_t), the
//   edges by exp(a . v)(exp(a . d) - 1)/(a . d)); small panels (|a| size < 0.5) and a_t . a_t near 0 by Gauss points.
//   l = cosh t removes the root singularity at l = 1; Gauss-Legendre in t on pieces short against the oscillation
//   2 pi/(k0 L) in l, up to lambda_max.
//
// Dawson's method (Dawson 1977; Raven 1996): Rankine sources on the hull and its image about z = 0 and on a panelled
// part of the still water plane, with the images about y = 0 (half the unknowns).
//   1. the double-body flow Phi = -U x + phi_db: hull sources with their images, dPhi/dn = 0 on the hull;
//   2. the wave perturbation phi (hull sources with images, free-surface sources without): dphi/dn = 0 on the hull and on
//      z = 0 the free-surface condition linearised about the double-body flow, l along its streamlines (Phi_z = 0 there),
//        d/dl (Phi_l^2 phi_l) + g phi_z = -Phi_l^2 Phi_ll = -1/3 d/dl (Phi_l^3),
//      d/dl by the upwind 4-point finite difference along the grid lines of the free-surface grid (Lagrange, the arc
//      length between the collocation points; no perturbation upstream of the grid), which carries the radiation
//      condition (no waves ahead of the ship).
//   The elevation zeta = (U^2 - Phi_l^2 - 2 Phi_l phi_l)/(2 g), the hull pressure p = rho/2 (U^2 - |grad (Phi + phi)|^2).
//   Resistance by pressure integration up to z = 0, minus that of the double-body flow alone (zero in exact arithmetic,
//   d'Alembert), and the waterline term rho g/2 oint zeta^2 n_x dl of the hull between z = 0 and zeta (n_x of the
//   horizontal normal; zeta from the first row of the free-surface grid).
//   The free-surface grid: x uniform from fs_up L ahead of the bow to fs_down L behind the stern, dx the smaller of
//   2 pi U^2/(g fs_per_wave) and fs_dx_max L; y from the waterline (y_w(x) of the mesh, 0 outside the hull) to
//   fs_width L, the spacing growing by fs_growth from dx at the hull. Slender hulls whose waterline closes at bow and
//   stern (no transom).
//   Sinkage and trim: the vertical force Fz and the moment My (about y through the origin, > 0 bow down) of the dynamic
//   pressure against the waterplane, rho g [Aw, -Sx; -Sx, Ixx] (s, theta) = (Fz, My) (s the rise, theta bow down). At the
//   fixed position that is an estimate (the hull's own change of the flow left out). running_trim: the mesh holds the hull
//   with its freeboard; the hull is rotated about y through the origin and raised (panel_mesh::below_water), and the
//   residual (Fz + rho g V - m g, My - rho g V x_B + m g x_G) with V, x_B, Aw, Sx, Ixx of the hull as it floats there is
//   driven to zero by the same matrix (Newton with the hydrostatic stiffness; each step one Dawson solution).
//   Sea bed and walls (dphi/dn = 0): the images of the sources in them (coral_panel_images.h). The condition on z = 0 is the
//   same; the double-body flow is that between the bed, the walls and their images, faster beside and below the hull, which
//   is what sinks a ship in shallow and narrow water. Speeds below (g h)^(1/2) only. Between walls the free-surface grid ends
//   at them. Michell's integral over a bed (Sretenskii 1937), k from the wave of the elementary direction,
//     R = 2 rho g/pi int_k1^inf |P|^2 k/(k^2 - k0 k tanh k h)^(1/2) dk,  P = int int f_x cosh k(z + h)/cosh k h exp(i m x) dx dz,
//   m^2 = k0 k tanh k h, k1 = k0 tanh k1 h the transverse wave; deep water: k = k0 l^2. Not between walls.
//   The nonlinear free surface: coral_panel_nonlinear.h.
//   The linear systems (solver): 0 the dense LU of the hull and free-surface sources; 1 iterative: the velocity of the
//   unit sources as hierarchical matrices (coral_panel_hmatrix.h; hull at hull once, free surface at hull and all
//   sources at the free-surface points per speed), the upwind difference as a sparse factor, GMRES with the sparse LU
//   of the near field as the preconditioner. The same results to the tolerances (aca_eps, gmres_tol).

#ifndef CORAL_PANEL_RESISTANCE_H_
#define CORAL_PANEL_RESISTANCE_H_

#include"coral/panel/coral_panel_mesh.h"
#include<string>
#include<complex>
#include<functional>
#include<memory>
#include<vector>

namespace coral
{
    class hmatrix;

    struct resistance_options
    {
        double rho = 1025.0;
        double g = 9.81;
        double L = 0.0;                    // reference length (<= 0: the waterline length of the mesh)
        double depth = 0.0;                // a flat sea bed at z = -depth (<= 0: deep water); U below (g depth)^(1/2). The nonlinear method
                                           //   puts walls at fs_width then, if there is no tank
        double tank = 0.0;                 // the walls of a tank at y = +-tank/2 (<= 0: none); then fs_width is not used, michell must be off
        std::vector<double> U;             // speeds [m/s]
        bool michell = true;
        bool dawson = true;
        double lambda_max = 60.0;          // Michell: the upper limit of the integral in l
        double fs_up = 0.75;               // Dawson: free-surface grid ahead of the bow, behind the stern, its half width
        double fs_down = 1.5;              //   [L]
        double fs_width = 0.6;
        double fs_per_wave = 24.0;         //   panels per transverse wave length 2 pi U^2/g along x
        double fs_dx_max = 0.025;          //   [L]
        double fs_growth = 1.02;           //   growth of the spacing in y
        int fs_points = 4;                 // points of the upwind difference d/dl along the grid lines (Dawson: 4; 2 - 8)
        std::string fs_out;                //   non-empty: the elevation (x y zeta) per speed to <fs_out>_<i>.dat
        std::string hp_out;                //   non-empty: the pressure on the hull panels per speed to <hp_out>_<i>.vtk
                                           //   (dawson_solver::write_hull; with running_trim at the running position)
        bool running_trim = false;         // Dawson at the running position: the mesh is the hull with its freeboard (at rest
                                           //   at the position given); per speed the hull is moved to the sinkage and trim
                                           //   where weight, buoyancy (of that position) and the dynamic force and moment
                                           //   balance, and solved again, until both change by less than trim_tol
        double mass = 0.0;                 //   [kg] (<= 0: rho V of the position given)
        bool has_cog = false;              //   the centre of gravity (x, z; without: above the centre of buoyancy, at z = 0)
        Vec3 cog = Vec3::Zero();
        int trim_iter = 20;                //   the most solutions per speed
        double trim_tol = 1.0e-5;          //   [L]: the change of the sinkage and of the trim's rise at L/2
        // Dawson's linear systems (the double-body flow, the free surface): 0 dense LU (N^3 time, N^2 memory), 1 iterative:
        // the influence as hierarchical matrices (ACA, coral_panel_hmatrix.h) and GMRES preconditioned by the sparse LU of
        // the near field (the dense blocks), as the Rankine method's (coral_panel_rankine.h)
        int solver = 0;
        double aca_eps = 1.0e-8;           //   iterative: relative accuracy of the low-rank blocks
        double aca_eta = 3.0;              //   admissibility of a block: max(diam) <= eta dist
        int aca_leaf = 64;                 //   the largest cluster not split
        double gmres_tol = 1.0e-10;        //   relative residual
        int gmres_restart = 100;
        int gmres_maxit = 3000;
        // raven > 0 (input: nonlinear <n>): after Dawson's solution the nonlinear steady flow by Raven's iteration (solve_nonlinear),
        // at most this many steps: the free surface and the hull's waterline on the last elevation, sources raised raven_raise
        // panel sizes above it, the combined condition linearised about the last flow; until the elevation changes by less than
        // raven_tol of the transverse wave 2 pi U^2/g; raven_relax the share of each step's change of the elevation. Near the
        // grid's downstream and outer edges (the last 15 %) the elevation is held at the first step's (Dawson's), where
        // the truncated grid lets the steps grow. Dense LU, fixed sinkage and trim. raven_raise 1.5: with 1 and 0.6 the
        // Wigley hull at Fn 0.3 diverged, with 1.5 and 2 it converged. The base flow of the Rankine seakeeping's steady_nonlinear
        int raven = 0;
        double raven_raise = 1.5;
        double raven_tol = 1.0e-4;
        double raven_relax = 1.0;
        // the nonlinear free surface (coral_panel_nonlinear.h) beside the linear methods; the hull with its freeboard
        bool nonlinear = false;
        int nl_iter = 40;                  //   the most iterations
        double nl_tol = 2.0e-3;            //   kinematic residual over U; the dynamic one, over the stagnation pressure, twice that
        double nl_relax = 1.0;             //   share of the change of the surface per iteration
        double fs_raise = 0.0;             //   height of the source panels above the surface [dx] (0: 0.8, 0.45 at low speed)
        bool verbose = true;
    };

    struct resistance_result
    {
        double U = 0.0, Fr = 0.0;
        double L = 0.0, S = 0.0;           // reference length, wetted surface
        double michell = 0.0;              // Michell's wave resistance [N]
        double dawson_p = 0.0;             // Dawson: pressure integral up to z = 0, the double-body part subtracted [N]
        double dawson_wl = 0.0;            //   the waterline term [N]
        double dawson_plin = 0.0;          //   the pressure integral with p linearised about the double-body flow [N]
        double dawson_db = 0.0;            //   the pressure integral of the double-body flow alone (numerical error) [N]
        double dawson_fz = 0.0;            //   vertical force of the wave part (> 0 up) [N]
        double dawson_fzt = 0.0;           //   vertical force of the whole dynamic pressure rho/2 (U^2 - |grad Phi|^2) [N]
        double dawson_my = 0.0;            //   its moment about the y axis through the origin (> 0 bow down) [N m]
        double sinkage = 0.0;              //   from them and the waterplane (linear hydrostatics): the rise of the origin
        double trim = 0.0;                 //   [m] (< 0: the hull sinks) and the trim [deg] (> 0 bow up)
        // running_trim: sinkage and trim above are those of the balance, the Dawson fields those at that position, and
        int iterations = 0;                //   the solutions it took (0: fixed position), converged or not
        bool converged = false;
        double sinkage_fixed = 0.0;        //   the estimate, the resistance and the waterline term at the position given (the
        double trim_fixed = 0.0;           //   first solution)
        double dawson_p_fixed = 0.0;
        double dawson_wl_fixed = 0.0;
        double S_run = 0.0;                //   the wetted surface at the running position (cw is per S, at rest)
        double res_fz = 0.0, res_my = 0.0; //   what is left of the balance [N, N m]
        // the nonlinear method
        double nl_R = 0.0, nl_S = 0.0;     //   wave resistance [N], wetted surface up to the wave [m^2]
        double nl_sinkage = 0.0, nl_trim = 0.0;  // [m] (< 0 sinks), [deg] (> 0 bow up): of the balance, or estimated at the fixed position
        int nl_iterations = 0, nl_hull = 0, nl_fs = 0;
        double nl_transom = 0.0;           //   half breadth over which the water leaves the edge of a transom [m]
        bool nl_converged = false;
        double nl_kin = 0.0, nl_dyn = 0.0; //   the largest residuals
        int n_hull = 0, n_fs = 0;          //   panels (half the hull, half the free surface)
        // raven: the steps taken, the last change of the elevation [m], converged, the resistance by the pressure
        // (hydrostatic and dynamic) on the hull wetted up to the wave [N], its vertical force [N] and the largest |zeta| at
        // the hull [m]
        int raven_steps = 0;
        double raven_eta = 0.0;
        bool raven_converged = false;
        double raven_R = 0.0, raven_fz = 0.0, raven_zwl = 0.0;
        double cw(double R, double rho) const {return R/(0.5*rho*U*U*S);}
    };

    // the hull's waterline: wetted length, half breadth y_w(x) (points sorted in x), wetted surface
    struct hull_waterline
    {
        std::vector<double> x, y;
        double xs = 0.0, xb = 0.0;         // stern, bow
        double S = 0.0;
        double half_breadth(double x) const;
    };
    // int exp(a . x) dS over the flat panel q, exactly (edge formula; Gauss quadrature where a is small on the panel)
    std::complex<double> panel_exp_integral(const panel &q, const Eigen::Vector3cd &a);

    hull_waterline waterline(const panel_mesh &m);
    // the hull's panels with the waterline moved to z = delta(x) (rankine_options::steady_surface, dawson_solver::solve_nonlinear): a vertex at depth z
    // above -zb moves up by dz = delta(x) (1 + z/zb) along the hull's section, dy = -(n_z/n_y) dz with the mean normal of
    // the panels at that vertex (|dy/dz| at most 3), x kept; the rest unchanged. dyw: per waterline vertex (z = 0) its
    // x and dy (the waterline's shift), sorted in x
    std::vector<panel> hull_band(const std::vector<panel> &h, const std::function<double(double)> &delta, double zb,
                                 std::vector<std::pair<double, double>> *dyw = nullptr);
    // the hull wetted up to z = zeta(x): the panels of a mesh with its freeboard cut at that surface (a pentagon as a
    // quadrilateral and a triangle; vertices within snap of the surface moved onto it, no slivers), per panel the mask of
    // its edges on the surface (bit k: v[k] to the next vertex) and the ends of those edges (pairs)
    // a dry transom: the panels of the cut hull's aft-most plane facing aft (n_x < -0.9, every vertex at its least x) taken
    // out (with their masks); returns how many
    int dry_transom(std::vector<panel> &h, std::vector<int> *mask = nullptr);
    std::vector<panel> hull_cut(const std::vector<panel> &h, const std::function<double(double)> &zeta, double snap,
                                std::vector<int> *wl_mask = nullptr, std::vector<Vec3> *wl_pts = nullptr);

    // Michell's wave resistance [N] of the hull at speed U
    double michell_resistance(const panel_mesh &m, double U, const resistance_options &o);

    class dawson_solver
    {
    public:
        dawson_solver(const panel_mesh &m, const resistance_options &o);
        // the wave resistance at speed U (fills the Dawson fields of r)
        void solve(double U, resistance_result &r);
        // the free surface of the last solve: collocation points and elevation (half, y >= 0)
        std::vector<Vec3> fs_c;
        std::vector<double> fs_zeta;
        // the velocity at the hull centroids (half, y > 0) of the last solve: double body, ship waves and speed [m/s]
        std::vector<Vec3> hull_v;
        // the dynamic pressure of the last solve on the panels of both sides, VTK: cp = (U^2 - |v|^2)/U^2, cp_double_body,
        // cp_wave = cp - cp_double_body and the velocity [m/s], seen from the ship
        void write_hull(const std::string &file, double U) const;
        // the double-body flow at the hull centroids (per U = 1): the velocity, the source strengths
        std::vector<Vec3> db_v;
        // the steady wave of the last solve (the perturbation phi alone, without the double-body flow and the stream) as a
        // base flow for the Rankine seakeeping (rankine_options::steady_wave) [m/s]:
        //   wave_velocity   grad phi at a point off the sources (the sum over the hull's and the free surface's sources)
        //   wave_field      grad phi at the free-surface centroids (the panel's own source as on the surface: its
        //                   horizontal part), once after solve
        //   fs_wave_velocity  its horizontal part at (x, y) on z = 0, bilinear between the centroids in the grid's
        //                   coordinates (column, row); zero upstream of the grid, faded to zero over the last tenth of
        //                   the grid's length and width (no jump where the grid ends); |y| by symmetry
        Vec3 wave_velocity(const Vec3 &x) const;
        void wave_field();
        Vec3 fs_wave_velocity(double x, double y) const;
        // the steady surface for the Rankine seakeeping (rankine_options::steady_surface), once after wave_field:
        // per free-surface centroid the elevation zeta (double body and wave), the wave's velocity V (all three
        // components, on the water's side of the sources), its derivatives H_ij = phi_ij and T_ij = phi_ijz on z = 0:
        // the horizontal ones by a least-squares quadratic over the 3 x 3 neighbours in the grid, the vertical ones from
        // Laplace's equation and curl V = 0 (phi_zz = -phi_xx - phi_yy, phi_xz = d/dx phi_z, ...). The order of H and T:
        // xx, yy, zz, xy, xz, yz
        void surface_field();
        // at (x, y), interpolated and faded as fs_wave_velocity (zero upstream of the grid; |y| by symmetry: V_y, H_xy,
        // H_yz, T_xy, T_yz odd in y) [m, m/s, 1/s, 1/(m s)]
        void surface_at(double x, double y, double &zeta, Vec3 &V, double H[6], double T[6]) const;
        // the nonlinear steady flow after solve and wave_field (resistance_options::raven, validation/27_steady_surface
        // DESIGN.md): fills nl_* of r; then fs_zeta, the wave's fields (wave_velocity, fs_wave_velocity, surface_at,
        // hull_wave) are those of the nonlinear flow less the double body, on its surface (surface_field keeps them)
        void solve_nonlinear(double U, resistance_result &r);
        bool nonlinear() const {return nl;}
        // the hull with its freeboard (both sides, the same hull as m below z = 0): solve_nonlinear cuts it at the wave
        // (hull_cut) instead of moving the hull at rest's band (hull_band)
        void set_freeboard(const panel_mesh &mf);
        // the steady wave's velocity on a panel of a hull wetted up to the wave: wave_velocity just off the panel, its
        // tangential part
        Vec3 wave_on(const panel &q) const;
        std::vector<Vec3> hull_wave;       // grad phi at the hull centroids (half y > 0) of the last solve
        int n_hull() const {return nH;}
    private:
        const resistance_options &o;
        hull_waterline wl;
        std::vector<panel> hull;           // the half y > 0
        int nH = 0;
        Eigen::MatrixXd Hx, Hy, Hz;        // velocity at the hull centroids of the unit sources (-1/(4 pi) grad S, images)
        std::shared_ptr<hmatrix> hh;       // the same as a hierarchical matrix (solver 1; components x, y, z)
        Eigen::VectorXd sdb;               // double-body sources per U = 1
        std::vector<int> wl_p;             // hull panels with a waterline edge, its midpoint and length
        std::vector<Vec3> wl_mid;
        std::vector<double> wl_len;
        // the last solve's free surface and sources (hull, then free surface), its grid
        std::vector<panel> fsp;
        Eigen::VectorXd sol_w;
        int gx = 0, gy = 0;
        double gx0 = 0.0, gdx = 0.0, gW = 0.0;
        std::vector<double> geta;
        std::vector<Vec3> fs_wv, fs_wv3;           // the wave's velocity at the centroids: horizontal part, all of it
        std::vector<Eigen::Matrix<double, 13, 1>> sf;   // surface_field: zeta, H (6), T (6)
        // the nonlinear flow: its hull (cut at the wave), raised free-surface sources, strengths, speed; the double body's
        // velocity per U = 1 at x, the nonlinear flow's (self: a hull panel's own centroid)
        bool nl = false;
        std::vector<panel> nl_hull, nl_src, full;   // (full: set_freeboard's half y > 0)
        Eigen::VectorXd nl_sig;
        double nl_U = 0.0;
        Vec3 db_at(const Vec3 &x) const;
        Vec3 nl_at(const Vec3 &x, int self = -1) const;
        // the nonlinear flow on the hull with its freeboard: the cut waterline's shift in y (x, dy; sorted, one per x), the
        // free-surface grid's lines moved with it (nl_shift: beyond the waterline's ends falling to 0 over one column)
        std::vector<std::pair<double, double>> nl_dy;
        bool nl_transom = false;                   // (the hull ends open at its aft end: no shift aft of it)
        double nl_shift(double x) const;
        // the cell of the grid's centroids at (x, y): corner (i0, j0), weights a, b, the fade s, the sign of y; false
        // upstream of the grid
        bool grid_cell(double x, double y, int &i0, int &j0, double &a, double &b, double &s, double &sg) const;
    };

    // Michell and / or Dawson at the speeds of o
    std::vector<resistance_result> ship_resistance(const panel_mesh &m, const resistance_options &o);
    void write_resistance(const std::string &file, const std::vector<resistance_result> &r, const resistance_options &o);
}

#endif
