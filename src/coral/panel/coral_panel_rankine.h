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

#ifndef CORAL_PANEL_RANKINE_H_
#define CORAL_PANEL_RANKINE_H_

// A ship advancing at the speed U in regular waves, in deep water or over a flat sea bed (rankine_options::depth), by a Rankine
// panel method in the frequency domain:
// Rankine sources on the hull and on a free-surface grid (Dawson's, coral_panel_resistance.h), the unsteady potential
// linearised about the double-body flow W = grad Phi:
//   free surface z = 0:  -w^2 phi - 2 i w W . grad phi + W . grad (W . grad phi) + g phi_z = forcing (exp(-i w t), w the
//                        encounter frequency), W . grad along the grid lines with an upwind difference of fs_points points (the
//                        radiation condition for tau = U w/g > 1/4: no waves ahead of the ship), or for any tau
//                        damping zones about the grid ((D + nu)^2 phi + g phi_z, D = -i w + W . grad) with a central
//                        difference; U = 0 allowed there
//   hull:                dphi_j/dn = -i w n_j + m_j, the m-terms of the double-body flow m_(1..3) = -(n . grad) W,
//                        m_(4..6) = -(n . grad)(r x W), dW/dn = -(div_S W) n - sum_a (W . dn/dt_a) t_a from the surface
//                        derivatives (W . n = 0, curl W = 0) by least squares over the neighbouring panels
//   incident wave:       phi_I satisfies the condition about the uniform stream; the difference of the conditions about W
//                        and about -U e_x applied to phi_I forces the diffraction potential on the free surface
//   forces:              p = -rho (-i w + W . grad) phi integrated on the hull, grad phi from the sources (tangential) and
//                        the body condition (normal); or by the theorem of Ogilvie and Tuck (W . n = 0 on the hull):
//                        F_i = rho [-i w int phi n_i dS - int m_i phi dS] (direct_pressure false), exact for a closed
//                        smooth hull but sensitive to the m-terms' second derivatives of the steady flow (KCS: B55 30 % low).
//                        The incident wave's part of X is its pressure about the uniform stream, i rho w0 phi_I, without
//                        -rho (W + U e_x) . grad phi_I; the near field and hull_pressure have that term (README)
// The ship moves along +x (the steady flow -U e_x far away); symmetric about y = 0 (the half y > 0 solved, the parts
// symmetric and antisymmetric about y = 0 apart). One body; the waterline integrals and the steady wave neglected.
//
// Generalized (flexible) modes (rankine_options::modes): for a displacement field u_j of the hull the linearised body
// condition on the mean surface is dphi/dn = n . [d(delta)/dt + (W . grad) delta - (delta . grad) W] (the point moved to
// x + delta, the normal turned by -(grad delta)^T n; W . n = 0), so n_j = u_j . n and
//   m_j = n . [(W . grad) u_j - (u_j . grad) W]         (the rigid modes' m-terms for u = e_j, e_j x r).
// The generalized force is int p (u_i . n) dS as for the rigid modes; Tuck's theorem holds for them as well
// (int n_i W . grad phi dS = -int m_i phi dS, from Stokes' theorem on phi u_i x W). The hydrostatic restoring is
// flex_restoring (coral_panel_modes.h); the near field takes delta with the modes and, for the turning of the normal,
// -mean of p1 d(n dS)_x with d(n dS) = (div delta n - (grad delta)^T n) dS and p1 with -rho g delta_z.
//
// Added resistance two ways (seakeeping_result):
//   raw       Maruo's far-field formula with the Kochin function by Green's identity (hull, the Neumann-Kelvin source
//             term on the free-surface grid, the waterline line integral). It does not converge in m for hulls whose
//             waterline ends with n_z != 0 (flare, a stern counter: KCS); fine for wall-sided hulls (Wigley).
//   raw_near  pressure integration on the mean hull (near field; complex amplitudes, the mean of a b = Re(a conj b)/2):
//             F = -rho g/4 oint |zeta_r|^2 n_x/|n_h| dl                  (the waterline strip)
//                 + rho/4 int |grad phi|^2 n_x dS                        (the quadratic pressure)
//                 - int Re(delta . conj grad p1)/2 n_x dS                (the motion through the first-order pressure)
//                 + mean (alpha x m a_G)_x                               (the rotation of the first-order force)
//             R = -F; p1 = -rho (-i w + W . grad) phi, zeta_r = p1/(rho g) - delta_z at the waterline (extrapolated
//             from the centroid with grad p1), delta = xi + alpha x x, phi the total (incident, diffraction, radiation),
//             m a_G = X + T xi - C xi the first-order force (with the restraints' reaction on held modes); the second-order
//             rotation of the hull in its hydrostatic pressure and -alpha x (alpha x (0, 0, rho g V)) cancel along x. grad phi on the hull: the influence's tangential part, the normal one of the body
//             condition. grad (W . grad phi): tangential by least squares over the neighbouring panels (across y = 0 by
//             parity), normal by the one-sided difference from the points c + h n, c + 2 h n (h = size/4, as the
//             m-terms). Left out: the steady flow's part of the relative elevation (-delta . grad |W|^2/(2 g): it grows
//             without bound at the stagnation points as the mesh is refined), the steady flow's second-order terms
//             (delta2 . grad pbar, delta delta : grad grad pbar/2, pbar on the second-order normal; their hydrostatic
//             parts give no force along x), the steady wave and the steady second-order potential.
//             At speed the waterline edges of panels with |n_h| < wl_min_nh (0.7: a stern counter meeting z = 0 at under
//             45 degrees) are left out of the strip: there U phi_x on the near knife edge between the counter and the
//             free surface is not resolved (KCS: the counter's strip -2 to -16 in sigma with the free-surface grid, the
//             rest within 5 %); at U = 0 all edges count (near = far needs them).
//             At U = 0 it equals the far field (Wigley III within 3 %; KCS within 15-30 % on 60 x 12 panels, the
//             waterline at the flared bow converges slowly). With speed: Wigley III within 10 % of the far field at
//             Fn 0.2, 10-30 % above it at the peak at Fn 0.3 and 0.4. KCS (Fn 0.26): with the double-body flow negative
//             and growing with the mesh (the terms of the steady flow's second derivatives left out above do not
//             balance at the bulb's stagnation point and the stern counter); with the uniform stream (double_body false)
//             converged on 100 x 16 panels (140 x 20 within 5 %, the free-surface grid within 5 %) and 5-25 % below the
//             experiment (validation/13_kcs/README.md).
//   near_body (rankine_options): raw_near in the ship's axes instead. psi = phi + delta . W is the unsteady potential at a point
//             that moves with the hull; W . n = 0 and the m-terms give dpsi/dn = n . d(delta)/dt, and with d = d(delta)/dt
//             F = -rho g/4 oint |p1'/(rho g)|^2 n_x/|n_h| dl + rho int mean[|grad psi|^2/2 - d . grad psi] n_x dS
//                 - rho int mean[d . (alpha x W)] n_x dS + mean (alpha x F1)_x,
//             p1' = -rho (-i w phi + W . grad psi + g delta_z), F1 = -int p1' n dS + alpha x (0, 0, rho g V). phi is this solution's
//             (its m-terms are in it), but the force has neither the gradient of W . grad phi nor that of W on the hull,
//             whose values at the stern grow with the mesh (KVLCC2, README.md). At U = 0 the same as raw_near but for the
//             discretisation; at speed the terms left out differ (W . grad psi_2 of the mean second-order potential here). The parts (raw_near_parts): the waterline strip, the quadratic pressure, d . (alpha x W), the rotation

#include"coral/panel/coral_panel_solver.h"
#include"coral/panel/coral_panel_resistance.h"
#include<functional>
#include<memory>
#include<utility>
#include<vector>

namespace coral
{
    struct rankine_options
    {
        double rho = 1025.0;
        double g = 9.81;
        Vec3 ref = Vec3::Zero();           // the reference point of the modes
        // the water depth (<= 0: deep), a flat sea bed at z = -depth: every source with its image about the bed, the double-body
        // flow, its m-terms and the limit of large frequency with the images between the bed and z = 0, the incident wave
        // cosh k0(z + h)/cosh k0 h with w0^2 = g k0 tanh k0 h, the wave systems of that depth for the grid and the radiation condition
        // (no waves ahead above encounter_waves::we_c), the far field by maruo_integral's finite-depth form, the control surface
        // down to the bed. Speeds below (g depth)^(1/2); the steady flow is the double body's, with steady_wave Dawson's of the
        // same depth; sinkage and trim are the mesh's (resistance ... running_trim finds them): for depth Froude numbers well below 1
        double depth = -1.0;
        // the walls of a towing tank at y = +-tank/2 (<= 0: open water): the images of every source in them (coral_panel_images.h),
        // of the steady flow too; the free-surface grid ends at the walls (fs_width, fs_wave without effect), damping zones only at its
        // two ends. One ship on the centre line, head or following waves. The far field (Maruo, open water) is not computed: raw,
        // raw_fixed NaN, the added resistance is the near field's
        double tank = 0.0;
        double fs_up = 0.3;                // free-surface grid ahead of the bow [L]
        double fs_down = 1.0;              // behind the stern [L]
        double fs_width = 0.6;             // from the centre plane [L]
        double fs_wave = 0.4;              // and at least this many lengths of the longest wave (the k2 wave; upwind only; 0: off)
        double fs_per_wave = 10.0;         // panels per the shortest wave (the k1-wave of Kashiwagi, behind the ship)
        double fs_dx_max = 0.03;           // [L]
        double fs_growth = 1.05;           // lateral growth of the panels
        // points of the upwind difference along the grid lines (2 - 4). 3: Re D = (1 - c)^2/dx, c = cos(k dx), never negative.
        // 4 (Dawson's, the only one up to coral 216): Re D = (1 - c)^2 (1 - 4 c)/(3 dx), negative for waves longer than 4.77
        // panels, which grow downstream (validation/29: held at Fn 0.2 the far field 0.65 -> 4.65 from 12 to 18 per wave)
        int fs_points = 3;
        bool double_body = true;           // false: the uniform stream (Neumann-Kelvin) in the m-terms and the free surface
        // the double-body flow faded to the uniform stream along x: W = -U e_x + s(x) (W_db + U e_x); per entry (x0, x1) of
        // fade a smooth step from 0 at x0 to 1 at x1 (x0 < x1 fades toward the stern, x0 > x1 toward the bow), s their
        // product; the same W in the m-terms (s m_db, the gradient of s left out), the hull pressure and the free-surface
        // condition. For hulls where the double-body flow at an end spoils the result (KCS's stern counter,
        // validation/13_kcs)
        std::vector<std::pair<double, double>> fade;
        // fade_potential: the fade in the hull condition of the steady flow instead, W = -U e_x + U grad Phi with
        // dPhi/dn = s(x) n_x on the hull: W stays a potential flow (irrotational, one field for the hull, the m-terms and
        // the free surface), tangent to the hull where s = 1 and with W . n = -(1 - s) U n_x elsewhere (the uniform
        // stream's condition at s = 0); the m-terms' dW/dn with the tangential gradient of W . n
        bool fade_potential = false;
        // steady_wave > 0: the steady wave of Dawson's method (coral_panel_resistance.h) at this speed [m/s] in the base
        // flow, W = W_db + grad phi_w (phi_w Dawson's wave perturbation, dphi_w/dn = 0 on the hull): in the m-terms, the
        // hull pressure, the free-surface condition (its horizontal part, interpolated from Dawson's grid; zero upstream
        // and beyond it) and the incident wave's forcing, all still on z = 0 and the mean hull (the steady elevation, the
        // running position and the steady wave's own second-order terms left out). Dawson's grid at least as long and
        // wide as fs_up, fs_down, fs_width (and 0.75, 1.5, 0.6 L), sw_fs_per_wave panels per transverse wave 2 pi U^2/g,
        // sw_points in the upwind difference (3: the four-point difference lets short waves grow far behind the stern on
        // fine grids, Wigley Fn 0.15: 36 U at 1.8 L behind it against 0.14 U at the hull). With the fades of uniform_fade the wave part is faded as the double-body
        // flow (base_flow); with fade_potential only if sw_fade. One ship; the speed of the solve must be this one
        double steady_wave = 0.0;
        double sw_fs_per_wave = 24.0;
        int sw_points = 3;
        bool sw_fade = false;
        // fs_dawson: the free-surface condition with the term (W . grad W) . grad phi = 1/2 grad |W|^2 . grad phi of the
        // linearisation about W (on z = 0 W_z = 0 and d|W|^2/dz = 0), -w^2 phi - 2 i w W . grad phi + W . grad (W . grad phi)
        // + (W . grad W) . grad phi + g phi_z; along a streamline Phi_l^2 phi_ll + 2 Phi_l Phi_ll phi_l + g phi_z, Dawson's
        // operator (coral_panel_resistance.h), which without the term has Phi_l Phi_ll phi_l once. In the operator, the
        // incident wave's forcing and the Kochin data. Off: the condition as before (coral 207 and earlier)
        bool fs_dawson = false;
        // fs_phizz: the term -Phi_zz (-i w + W . grad) phi of the linearisation about the steady flow (the kinematic
        // condition's Taylor term about z = 0: eta d/dz (Phi_x zeta_x + Phi_y zeta_y - Phi_z) = -Phi_zz eta, with
        // eta = -(-i w + W . grad) phi/g), which the condition left out. About the double body -Phi_zz = div_h W on z = 0,
        // taken as -W_z(x, y, h)/h (W_z odd in z, h 1e-3 of the panel's size); zero about the uniform stream. With
        // fs_dawson the condition is Nakos and Sclavounos's (1990) double-body linearisation. In the operator (dense,
        // iterative, the preconditioner), the incident wave's forcing and the Kochin data. On since coral 224; off: as before (coral 211)
        bool fs_phizz = true;
        // fs_cross: W . grad of the free-surface condition along the stream itself. Off: along the grid line, |W| d/dl, as if
        // the stream followed the line (Dawson's); the lines are the waterline moved outwards and at a blunt bow the stream
        // crosses them. On: the upstream points are those where the line through the point along W meets the grid's columns
        // i - 1, i - 2 (fs_points), the values there interpolated between the rows (three-point); where one of these points is not
        // on the water (more than half a cell inside the hull or outside the grid) the grid line as before (fs_stream_weights below).
        // The upwind difference with the damping zones too, not their central one: that carries waves of two to three panels
        // undamped and along the stream they grow (until coral 224: RIOS bulk carrier, tau < 0.6). Also W . grad W and the Kochin
        // data (there phi_xx along x instead of along the line), central. One ship; not with steady_surface
        bool fs_cross = false;
        // steady_surface (with steady_wave): the linearisation on the steady wave surface z = zeta_s (Dawson's elevation,
        // double body and wave) instead of z = 0 (Bunnik 1999, validation/27_steady_surface). The free-surface panels
        // raised to zeta_s; on them Newman's combined condition about the steady flow Phi (Bunnik eq. 1.12), all
        // derivatives three-dimensional:
        //   D^2 phi + (grad Phi . grad grad Phi) . grad phi + g phi_z - (dq/dz)/g* D phi = 0,  D = -i w + grad Phi . grad,
        //   q = grad Phi . grad (|grad Phi|^2/2) + g Phi_z,  g* = g + d/dz |grad Phi|^2/2,
        // grad Phi = the double body (differences at the point) + the steady wave (surface_field of Dawson's solver: on
        // z = 0, its vertical derivatives by Laplace). The hull wetted up to zeta_s: the vertices within ss_band of the
        // waterline moved along the hull's sections (hull_band), the base flow there from the hull at rest. The steady
        // wave (zeta_s and its velocity in the free-surface condition) is faded with the fades (fade, uniform_fade) as
        // the double-body flow. Includes fs_dawson and fs_phizz (their terms are in the condition). The near and far
        // field added resistance keep the waterline at z = 0 (not consistent with it yet)
        bool steady_surface = false;
        double ss_band = 0.0;              // the band's depth [m] (0: four times the deepest trough of zeta_s at the
                                           // waterline, at least a quarter of the draft, at most 0.6 of it)
        double ss_scale = 1.0;             // zeta_s and the steady wave in the free-surface condition times this (tests)
        // ss_freeboard: the hull with its freeboard (both sides; below z = 0 the hull of the mesh given, not necessarily
        // its panels): steady_surface cuts it at zeta_s (hull_cut) instead of moving the band (ss_band unused), and
        // steady_nonlinear cuts it at its wave
        panel_mesh ss_freeboard;
        // steady_nonlinear > 0: the steady wave of steady_surface from the nonlinear steady flow (dawson_solver::
        // solve_nonlinear, at most this many steps; nl_raise, nl_relax, nl_tol: raven_* of resistance_options) instead of Dawson's linear one
        int steady_nonlinear = 0;
        double nl_raise = 1.5, nl_relax = 1.0, nl_tol = 1.0e-4;
        // near_fade: two flows in one call. The motions, A, B and the wave forces from this flow as it is (near field
        // off); the added resistance (near and far field) and the waterline's relative motion from a second solve with
        // these fades and fade_potential, which is given the motions of the first. For hulls whose motions want the
        // double body without fades and whose near field needs them (KCS: the bulb's nose and the stern end,
        // validation/13_kcs). Twice the time, the memory of one solve
        std::vector<std::pair<double, double>> near_fade;
        // the motions given instead of the solve's own (near_fade's second solve): wave frequency, heading, xi
        struct given_motion {double w0, beta; Eigen::VectorXcd xi;};
        std::vector<given_motion> motions;
        // frequencies (solve, solve_headings) solved at once, each on one thread (1: one after the other, the loops
        // inside on all threads); the memory is that of so many frequencies together
        int frequency_threads = 1;
        bool m_surface = true;             // the m-terms' dW/dn from surface derivatives (false: the one-sided difference off the hull)
        int radiation = 0;                 // 0 auto (upwind for tau > damping_tau, else damping zones), 1 upwind, 2 damping zones
        double damping_tau = 0.25;         // auto: damping zones up to this tau (>= 1/4; the upwind A and B jump near tau = 1/4 and
                                           // settle from about 0.6, panel/README.md)
        double beach_width = 1.0;          // damping zones: width in the longest wave lengths (added around the grid); a warning
                                           // where a side wave comes back with more than 0.1 of its amplitude (damping_zone_return)
        double beach_strength = 1.0;       // their damping at the outer edge in w_e (nu = strength w_e r^2)
        double beach_kd = 4.0;             // with the damping zones, waves with k draft > beach_kd not resolved
        bool near_field = true;            // the near-field added resistance (raw_near)
        bool near_body = false;            // the near field in the ship's axes (above): one ship, rigid modes, the double body unfaded
        bool hull_pressure = false;        // with the near field: seakeeping_result::hull_p, the pressure on the hull panels
        double wl_min_nh = 0.7;            // near field at speed: the waterline edges of panels with |n_h| below this (a stern
                                           // counter meeting z = 0 at under 45 degrees) left out of the waterline strip (0: all kept;
                                           // 0.5 until coral 186: RIOS bulk carrier, the counter's edges with |n_h| 0.5 - 0.7)
        // kochin_strip: the far field (Kochin function) at speed takes the free-surface panels along the waterline
        // edges of such panels (|n_h| < wl_min_nh) directly, -int (phi_z - kappa phi) E dS, and the line integral moves
        // to their edges towards the rest of the grid: phi_x on a hull panel in the wedge between a counter and the
        // free surface is not resolved, and the waterline's line integral with it made the far field of the KCS at
        // Fn 0.26 2 - 10 times the near field (README.md, "The Kochin function next to flat waterline panels"). Off
        // by default: the strip's own error is of first order in the grid, and at low speed, where the waterline's
        // integral is small, it is the larger one (KVLCC2 at 2 knots)
        bool kochin_strip = false;
        // kochin_strip_all (with kochin_strip): the strip along the whole waterline, no line integral on it. In the
        // double-body flow the m-terms go with depth^-1/2 to the waterline of a section flared by 30 degrees, so phi_x has
        // no finite value there and the line integral, which takes it at the centre of the top panel, grows with the
        // hull mesh (KCS, the bow: Raw/1405 4.28 -> 7.51 on 160 -> 440 stations, with this 5.08 -> 5.17). The
        // free-surface grid has to resolve the strip: 24 panels per wave or more
        bool kochin_strip_all = false;
        // the square of the unsteady velocity (near field) is left out on the panels of such an overhang (|n_h| <
        // wl_min_nh, facing down) that lie within k0 |z| < wl_max_kz of the free surface: in the thin wedge of water
        // between a counter and the free surface the linear solution's velocity is singular (RIOS bulk carrier, lambda/L
        // 0.5: 300 - 500 per unit amplitude against 15 at the bow). 0: all panels (default)
        double wl_max_kz = 0.0;
        // the restoring of the steady pressure p_s = -rho (|W|^2 - U^2)/2 of the base flow (zero for the uniform stream):
        // the hull moving through its gradient, the turning of the normals and the strip at the water line that the
        // vertical motion wets, C_jk = int (a_k . grad p_s) N_j dS + int p_s dN_j/dxi_k dS - oint p_s N_j a_k,z dl/|n_h|
        // (a_k the displacement of a hull point in mode k, N the generalised normal). Added to the restoring of the
        // motions and to C_speed of the database. The unsteady wave's part of the strip is not in it.
        bool steady_restoring = false;
        // a restoring given from outside, added to that of heave and pitch about the reference point: C33 [N/m], C35 [N],
        // C53 [N], C55 [N m] (e.g. the steady flow's vertical force and trim moment differenced over the hull's position,
        // `resistance` at a few sinkages and trims, less the method's own speed terms). Rigid body's solve only; not
        // in the database
        Eigen::Vector4d restoring_add = Eigen::Vector4d::Zero();
        // where the base flow crosses the hull (W . n not zero: the uniform stream, the faded double-body flow) it carries
        // the unsteady momentum through it; the pressure integral alone then breaks Timman and Newman's symmetry (a damping
        // in the limit of high frequency). With this the flux is taken off the direct pressure's force,
        // F_j -= rho int (W . n) (a_j . grad phi) dS (a_j the displacement of a hull point in rigid mode j), which is
        // Tuck's theorem without the second derivatives of the steady flow. Nothing where W . n = 0.
        bool hull_flux = false;
        bool direct_pressure = true;       // the radiation and diffraction forces from p1 = -rho (-i w + W . grad) phi on the hull
                                           // (false: Tuck's theorem, int n_j W . grad phi = -int m_j phi)
        // the linear system per frequency and parity: 0 dense LU (N^3), 1 iterative: the influence of the hull and
        // free-surface sources as hierarchical matrices (ACA, coral_panel_hmatrix.h) and GMRES, preconditioned by the sparse
        // LU of the near field (the dense blocks with the free-surface operator); about N log N
        int solver = 0;
        double aca_eps = 1.0e-6;           // iterative: relative accuracy of the low-rank blocks
        double aca_eta = 3.0;              // admissibility of a block: max(diam) <= eta dist
        int aca_leaf = 64;                 // the largest cluster not split
        // the gradient of W . grad phi on the hull (near field) with the value on the panel itself, as until coral 191
        // (false: from the two values off the hull alone, which a thin stem or a sliver at the water line does not spoil)
        bool gp_on_panel = false;
        // pair > 0: two identical ships abreast at the same speed, their centre planes at y = +pair and y = -pair. The
        // mesh is ship A alone at y = +pair (both sides, all of it in y > 0, `ref` its reference point); ship B is its
        // mirror image about y = 0, which the solver's images supply: the double-body flow, the free surface (with a
        // strip of grid between the ships) and the unsteady potentials are those of the pair. Each rigid mode of A is
        // solved with B moving as its mirror image and as minus it (the two parities); results in the modes of the two
        // ships, 12: A's six about ref, then B's six about ref mirrored (global axes): A, B, X, xi, M, C of
        // seakeeping_result 12 x 12, raw_near ship A's and raw_near_b ship B's added resistance; raw (far field) of the
        // pair together. Dense solver; not with generalized modes, near_fade, steady_restoring or the database
        double pair = 0.0;
        // ships (one or two entries): the solution without the symmetry about y = 0, for two ships that differ or lie
        // anywhere abreast of each other at the same speed. The mesh holds body b = ship b whole (both sides), each
        // symmetric about its own centre plane y = ships[b].ref(1), the ships' waterlines apart; the free-surface grid
        // lies on both sides of every ship and between them, and nothing is mirrored. Six rigid modes per ship about
        // its ref (global axes), 6 n in all: A, B, X, xi, M, C of seakeeping_result in the ships' modes as for pair,
        // raw_near the first ship's and raw_near_b the second's added resistance, raw (far field) of all together.
        // Mass, centre of gravity and inertia per ship from here (those of seakeeping_options are not used; mass 0: the
        // displacement). Two identical ships abreast give the results of pair (the same panels: to rounding) at four
        // times the unknowns. The ships may differ in length and lie at different x; dense solver; not with pair,
        // generalized modes, near_fade, steady_restoring, control or the database
        struct ship {Vec3 ref = Vec3::Zero(), cog = Vec3::Zero(); double mass = 0.0; Mat3 inertia = Mat3::Zero();};
        std::vector<ship> ships;
        // control > 0: the added resistance a third way (seakeeping_result::raw_ctrl), from the momentum through a
        // vertical control surface about the ship, this far [L] from the waterline (ahead of the stem, behind the stern
        // and to the side; pair: one about each ship, the inner side at most half way to the centre plane, and one
        // about the water between them). It follows the free-surface grid's lines through the panel centroids and goes
        // down to control_depth/k of the longest wave. With R = -F_x, n out of the surface, zeta = -(-i w phi +
        // W . grad phi)/g:
        //   F_x = int [rho/4 |grad phi|^2 n_x - rho/2 Re(phi_x conj phi_n)] dS
        //         - oint [rho g/4 |zeta|^2 n_x + rho/2 (W . n) Re(zeta conj phi_x)] dl
        // exact for the linear solution where the steady flow on the surface is the uniform stream (then the mean
        // second-order potential's terms are -rho U times the mean mass flux through the surface, zero); with the
        // double-body flow its terms are left out (verbose: how far W is from the uniform stream there)
        double control = 0.0;
        double control_depth = 7.0;
        double gmres_tol = 1.0e-8;         // relative residual
        int gmres_restart = 300;           // the Krylov space per cycle, 16 N bytes per step taken and right-hand side. 100 until
                                           // coral 239: DTC in shallow water on wide grids 1386 steps against 210, or none in 3000
        int gmres_maxit = 3000;
        // solver iterative: the near-field preconditioner's LU on blocks of at most precond_block unknowns (the free
        // surface in slabs along x, each widened by precond_overlap grid steps on both sides, the hull with the slabs it
        // lies in; multiplicative Schwarz along x and back; a few blocks only: with 7 GMRES stalls, README.md). One block
        // (the whole near field) up to precond_block: the factors' fill grows much faster than the unknowns (KCS following
        // waves: 68k unknowns 3.6e8 entries, 78k 5.4e8; at 661k the single LU passed 2^31 entries in 4.7 h at 210 GB)
        int precond_block = 100000;
        double precond_overlap = 40.0;
        // generalized modes (coral_panel_modes.h) after the six rigid ones, each symmetric or antisymmetric about y = 0
        // (flex_mode::parity; body ignored): n_j = u_j . n and m_j = n . [(W . grad) u_j - (u_j . grad) W] at the centroids
        std::vector<flex_mode> modes;
        // points of the water, outside the hull and below z = 0, where the potential of the ship's own waves is wanted (seakeeping_result::probe); not with pair, ships
        std::vector<Vec3> probes;
        // the weight for the stiffness of the still-water loads on the modes (flex_geometric), as panel_options
        double mode_mass = 0.0, mode_zg = 0.0;
        bool verbose = true;
    };

    // fs_cross: the weights (point, weight) of the upwind derivative (points 2 - 4: columns i - 1 .. i - points + 1) along the stream W
    // on a free-surface grid with the points c, k = j nx + i, i = 0 upstream, j = 0 next to the hull. w: on entry the weights along the
    // grid line; replaced where the line through k along W meets all these columns on the water (at most half a cell inside the hull
    // or outside the grid); otherwise kept, as at the grid's upstream end. Returns the number of points kept, without that end
    typedef std::vector<std::pair<int, double>> fs_weights;
    int fs_stream_weights(const std::vector<Vec3> &c, int nx, const std::vector<Vec3> &W, int points, std::vector<fs_weights> &w);

    // The share of its amplitude with which a wave that leaves the ship sideways (no change along x, frequency we) comes back from a
    // damping zone b wide, nu = strength we (y/b)^2: (we + i nu)^2 = g k tanh(k h) gives the wave number k(y), phi'' + k^2 phi = 0 is
    // solved over it. The zone's own slope returns a part (most of it in deep water), the grid's end the rest, what the damping
    // exp(-2 strength we b/(3 c_g)) leaves; the two with any phase: the root mean square of a wall and of phi = 0 at the end.
    // depth <= 0: deep water
    double damping_zone_return(double we, double depth, double g, double b, double strength = 1.0);

    class rankine_seakeeping
    {
    public:
        rankine_seakeeping(const panel_mesh &mesh, const rankine_options &opt);
        // the wave frequencies, heading, free modes, mass and inertia of so; the speed so.U > 0
        std::vector<seakeeping_result> solve(const seakeeping_options &so);
        // several headings on one grid of encounter frequencies: w0[j][i] the wave frequency of heading beta[j] that meets
        // the ship at the i-th encounter frequency (the same i for every j). Per encounter frequency one system for all
        // headings (the free-surface grid, the matrix and the modes' right-hand sides depend on w_e alone), the diffraction
        // of every heading a column of it; result[j][i]
        std::vector<std::vector<seakeeping_result>> solve_headings(const seakeeping_options &so, const std::vector<double> &beta,
                                                                   const std::vector<std::vector<double>> &w0);

        // the limit of large encounter frequency at speed U (phi = 0 on z = 0): T(w) -> w^2 A + i w B - C, the radiation
        // force T xi with A_ij = -rho int psi_j n_i, B_ij = -rho int (chi_j + W . grad psi_j) n_i,
        // C_ij = -rho int (W . grad chi_j) n_i (dpsi_j/dn = n_j, dchi_j/dn = m_j); with Tuck's theorem (direct_pressure
        // false) B_ij = rho int (m_i psi_j - chi_j n_i), C_ij = rho int m_i chi_j
        // pn, pm: psi_j, grad psi_j and chi_j, grad chi_j at the probes (4 rows per point, a column per mode)
        struct infinite_limit {MatX A, B, C, pn, pm;};
        infinite_limit infinite_frequency(double U) const;
        // the steady pressure's restoring at speed U (rankine_options::steady_restoring), ND x ND, about the reference point
        MatX steady_restoring(double U) const;
        // the time-domain database (hydro_db, coral_hydro_load): the results of solve() at the encounter frequencies
        // (ascending), one heading, the hydrostatics about the reference point, A_inf, B_inf, C_speed of
        // infinite_frequency, the added resistance as the mean drift in surge (-Raw): raw[i] for r[i] if given (the near
        // field, or that of another linearisation at the same frequencies), else the far field r[i].raw
        hydro_db database(const std::vector<seakeeping_result> &r, const seakeeping_options &so,
                          const std::vector<double> &raw = {}) const;
        // several headings beta [rad, ascending] (r[j]: the results of heading j), all at the same encounter frequencies:
        // the radiation of the first heading (it depends on we only), X and the added resistance per heading (raw[j][i]
        // for r[j][i] if given)
        hydro_db database(const std::vector<std::vector<seakeeping_result>> &r, const std::vector<double> &beta,
                          const seakeeping_options &so, const std::vector<std::vector<double>> &raw = {}) const;

        int n_hull() const {return nH;}
        int n_fs() const {return nF;}
        int n_dof() const {return ND;}     // 6 + the generalized modes

        // the steady flow on the hull (half y > 0) per U = 1: the centroid's x, n_x and W . n (0 for the double body;
        // -(1 - s) n_x with fade_potential)
        void base_flow_normal(std::vector<double> &x, std::vector<double> &nx, std::vector<double> &wn) const
        {
            x.clear(); nx.clear(); wn.clear();
            for(int i = 0; i < nH; ++i) {x.push_back(hull[i].c(0)); nx.push_back(hull[i].n(0)); wn.push_back(db_v[i].dot(hull[i].n));}
        }
        // the steady flow per U = 1 at a point of the water (the double body's, faded as the options say; without the steady wave)
        Vec3 steady_velocity(const Vec3 &x) const {return base_flow(db_velocity(x, -1), x(0));}
    private:
        // one encounter frequency: so.w0[j] the wave frequency of heading beta[j] (one result per heading)
        std::vector<std::vector<seakeeping_result>> near_fade_solve(const seakeeping_options &so, const std::vector<double> &beta,
                                                                    const std::vector<std::vector<double>> &w0) const;
        std::vector<seakeeping_result> solve_we(const seakeeping_options &so, const std::vector<double> &beta);
        int frequency_threads(int n) const;
        int inner_threads(int nt) const;
        void set_inner_threads(int nt, int inner) const;
        rankine_options o;
        panel_mesh mesh;
        hull_waterline wl;
        std::vector<panel> hull;           // y > 0 (ships: all)
        int nH = 0, nF = 0;
        double L = 0.0;
        Eigen::VectorXd sdb;               // double-body sources per U = 1 (with images about y = 0 and z = 0)
        std::vector<Vec3> db_v;            // the double-body velocity at the hull centroids per U = 1
        std::vector<Vec3> db_v1, db_v2;    // and at c + h n, c + 2 h n (h = size/4)
        // steady_wave: Dawson's solution (its options must outlive it); the wave part is in db_v, db_v1, db_v2 (per U = 1)
        resistance_options sw_ro;
        std::shared_ptr<dawson_solver> sw;
        // steady_surface: the hull at rest (the double-body sources lie on it; hull is wetted up to zeta_s), the
        // waterline's shift in y (x, dy sorted), the steady surface at (x, y) faded (ss_zeta) and the waterline's height
        std::vector<panel> hull0;
        std::vector<std::pair<double, double>> wl_dy;
        // ss_freeboard: per hull panel its edges on zeta_s (bit k: v[k] to the next vertex); whether edge k of panel i is
        // on the waterline (at rest, the band's at rest, the cut's on zeta_s)
        std::vector<int> wl_mask;
        bool wl_edge(int i, int k) const;
        double ss_zeta(double x, double y) const;
        double wl_shift(double x) const;
        Vec3 fs_steady(const Vec3 &x) const;   // the base flow's velocity at a free-surface point per U = 1 (before base_flow)
        // the tangential gradient on the hull by least squares: per panel the neighbours (index, mirrored about y = 0)
        // and the weights of f_j - f_i for the components along t1, t2
        // (nbs: only those whose normal is within 45 degrees, not across a sharp edge such as the stem or the keel)
        struct nbr {int j; bool mirror; double a1, a2;};
        std::vector<std::vector<nbr>> nb, nbs;
        std::vector<Vec3> t1, t2;
        // grad f at the hull centroids of a field f of parity p about y = 0: f at the centroids, at c + h n and c + 2 h n
        template<class V> std::vector<Eigen::Matrix<typename V::Scalar, 3, 1>> hull_gradient(const V &f, const V &f1,
                                                                                             const V &f2, int p, bool smooth = false) const;
        Vec3 db_velocity(const Vec3 &x, int self) const;
        double db_share(double x) const;   // s(x) of fade (1 without)
        // the steady flow per U = 1 at x from the double-body velocity v there
        Vec3 base_flow(const Vec3 &v, double x) const {return o.fade_potential ? v : Vec3(Vec3(-1.0, 0.0, 0.0) + db_share(x)*(v + Vec3(1.0, 0.0, 0.0)));}
        // generalised normals and the m-terms (double-body or uniform stream) at the half hull's centroids, speed U
        // (then the generalized modes')
        void hull_modes(double U, std::vector<VecX> &nj, std::vector<VecX> &mj) const;
        int ND = 6;                        // 6 + the generalized modes (pair: 12, the six rigid modes in both parities)
        int nflex = 0;                     // the generalized modes
        bool pair = false;
        // ships (rankine_options::ships): no images about y = 0, every panel of every ship in hull, hb its ship
        bool whole = false;
        int nsh = 1;
        std::vector<int> hb;
        std::vector<hull_waterline> wls;   // per ship, about its centre plane
        double yc = 0.0;                   // pair: the centre plane of ship A
        std::vector<int> par;              // the parity of each mode about y = 0
        // the hydrostatic restoring (6 + M square) about the reference point, without the weight
        MatX restoring() const;
    };
}

#endif
