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
// REEF3D::CORAL: body-nonlinear Froude-Krylov and hydrostatic loads on a rigid body: the pressure of the undisturbed
// waves and the hydrostatic pressure integrated over the instantaneous wetted surface of the hull, the part of a
// ship's or a floater's response that grows with the wave height (bow flare, a stern counter, the deck edge, large
// roll), beside the linear radiation and diffraction of a database:
//   F = -int_{S_w(t)} p n dS,   p = -rho g z + p_d(x, y, z', t),   M = -int (r - x_G) x p n dS
// S_w(t): the triangles of the hull (with its freeboard) at the body's position, cut at the incident wave elevation
// eta (linear between the vertices). p_d: the dynamic pressure of the wave source; with Wheeler's stretching it is
// taken at z' = (z - eta) d/(d + eta) (deep water: z - eta), so that p = 0 on the surface z = eta; without, at
// min(z, 0) (the linear pressure, constant above the still water level). Three points per wet triangle (edge
// midpoints: exact for a pressure linear over the triangle).
// Forward speed U (a database at speed: the frame moves with the ship): the waves are taken at x + U t.
//
// Beside hydro_load (Cummins) with its full linear excitation: `linear_fk` subtracts the linear Froude-Krylov force of
// the same waves on the mean wetted surface (the triangles at the initial position below z = 0), so that the
// database's diffraction force remains, and the hydrostatics there are switched off (no_hydrostatics; the buoyancy and
// the restoring are in the integral here). Gravity is a separate load.
//
// `vertical`: the difference nonlinear - linear only in heave, roll and pitch. Its horizontal force and yaw moment have a mean that is
// one part only of the second-order wave drift, the part of the surface that is wet now and then: the diffraction and radiation
// force that turns with the pitching hull and the velocity squared are of the same size, and the database's loads do not have
// them. On a 21 m yacht in waves of 76 m x 2 m it gave 2.2 kN of drag. The mean drag then comes from a load that has all of
// it: hull_strips, or the drift of the database.
//
// Flexible hull (set_modes): generalized modes u_j (panel/coral_panel_modes.h) with the amplitudes of the model's generalized
// coordinates (a modal structure). The surface is the deformed one, x + R (r + sum_j q_j u_j(r)), and the pressure's
// generalized force on mode j is Q_j = -int p (u_j . n) dS over its wet part, u_j linear over each triangle: the
// nonlinear counterpart of the database's excitation and of its hydrostatic restoring of the modes (flex_restoring is
// the derivative of Q at rest). The generalized force of the still water on the hull at rest (the buoyancy's part of
// the still-water bending, balanced by the weight distribution, which the modal structure does not hold) is taken off:
// the coordinates are the deflection from the still-water state. linear_fk takes off the linear Froude-Krylov force on
// the modes as well.

//
// The diffracted and radiated waves in the wetted surface (set_waterline; beside a database, with linear_fk): the
// disturbance zeta_d = zeta - zeta_inc of a Rankine run along the waterline (seakeeping ... waterline <file>: per
// frequency, both sides, with the linear motions' radiation) is added to the incident elevation where the surface is
// cut, eta = eta_inc + sum_n Re(D(w_n, x, side) a_n exp(-i (we_n t + phase_n))), x and the side in the frame moving
// with the ship. Its pressure is rho g zeta_d at all depths, on the wetted surface and, taken off, on the mean one
// (the database has the linear pressure of these waves): what remains is the strip between the incident and the whole
// elevation, rho g (eta_inc zeta_d + zeta_d^2/2) per length of a vertical side, and the change of rho g zeta_d over
// the body's displacement. The incident pressure keeps its stretching to the incident elevation.

#ifndef CORAL_FK_LOAD_H_
#define CORAL_FK_LOAD_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<array>
#include<complex>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct fk_settings
    {
        double rho = 1000.0, g = 9.81;
        double depth = -1.0;          // for the stretching; <= 0: deep water
        double speed = 0.0;           // the frame moves with the ship at U along +x
        bool wheeler = true;
        bool hydrostatic = true;      // the hydrostatic pressure -rho g z
        bool dynamic = true;          // the waves' dynamic pressure
        bool linear_fk = false;       // subtract the linear Froude-Krylov force on the mean wetted surface
        bool displaced = false;       // that force where the body is now (its horizontal displacement), as hydro ... displaced_excitation:
                                      // for a boat that sails; without it a body that stays about its place
        bool vertical = false;        // with linear_fk: the nonlinear part only in heave, roll and pitch (see above)
    };

    // the disturbance of the waterline's elevation per unit wave amplitude, D[frequency][side (0: y >= 0)][station],
    // stations x0 + i dx; w0 ascending, we the encounter frequencies of the run, heading the waves' direction [rad]
    struct fk_waterline
    {
        double heading = 0.0, x0 = 0.0, dx = 1.0;
        std::vector<double> w0, we;
        std::vector<std::array<std::vector<std::complex<double>>,2>> D;
    };

    class fk_load : public load
    {
    public:
        // the file of 'seakeeping ... waterline <file>' on so many stations between the ends of its waterline: the mean
        // of zeta - zeta_inc over the edges of a station by their lengths; edges under panels with |n_h| < 0.5 (a flat
        // counter, where the pressure gives no elevation) count as no disturbance; stations without edges from their
        // neighbours
        static fk_waterline read_waterline(const std::string &file, int stations=200);
        // the waves' components must have the table's heading and, with the load's speed, its encounter frequencies;
        // frequencies outside the table take its first or last
        void set_waterline(const fk_waterline&, std::shared_ptr<const wave_field>);
        // the disturbance at x, y (the frame moving with the ship) and t
        double waterline_elevation(double x, double y, double t) const;
        // tri: the hull's triangles in global coordinates at the body's present position, (b - a) x (c - a) into the fluid
        fk_load(const model&, int body, const std::vector<std::array<Vec3,3>> &tri, std::shared_ptr<const wave_kinematics>,
                const fk_settings&, const std::string &name="fk");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void coupled_coordinates(std::vector<int> &c) const override {for(int q=0; q<nm_; ++q) c.push_back(c0_ + q);}
        // the hull flexible: u[j][k][v] the displacement of mode j at vertex v of triangle k (global axes, the hull at the
        // body's position at construction; flex_mode::displacement) and the first of the modes' generalized coordinates
        void set_modes(const model&, const std::vector<std::vector<std::array<Vec3,3>>> &u, int coord0);
        int nmode() const {return nm_;}
        // a stiffness on the modes, Q -= K q: the stiffness of the still-water loads through the second-order
        // displacement of the sections (flex_geometric, coral_panel_modes.h; the input's 'mode_weight'), which the
        // pressure on the deformed surface with shapes linear in q does not have
        void set_mode_stiffness(const MatX &K);
        // the generalized forces on the modes: of the load (as eval; still water at rest and linear_fk taken off)
        VecX mode_force(const model&, double t) const;
        void eval(const model&, double t, VecX &f) const override;

        // force and moment about the body's centre of gravity (global): the integral over the wetted surface at the
        // body's position; wet (if given): the wetted area
        Vec6 force(const model&, double t, double *wet=nullptr) const;
        // another mean wetted surface for linear_fk (global, the centre of gravity at x0): that of the database when it is of the
        // heeled hull (a sailing boat)
        void set_mean(const std::vector<std::array<Vec3,3>> &tri, const Vec3 &x0) {mean_ = tri; xm_ = x0;}
        // the linear Froude-Krylov force on the mean wetted surface, moment about the centre of gravity there
        Vec6 linear_fk(double t) const;
        // the same, with 'displaced' at the body's present horizontal position (the moment about its centre of gravity)
        Vec6 linear_fk(const model&, double t) const;
        // the load of eval: force - linear_fk (if set)
        Vec6 total(const model&, double t) const;

        void channel_names(std::vector<std::string> &c) const override;
        void channel_values(const model&, double t, std::vector<double> &v) const override;

    private:
        // -int p n dS and its moment about x0 over the triangles cut at f = z - eta = 0 (eta: the waves, or 0 with linear)
        // (then the modes' generalized forces; q: the modes' amplitudes, the surface deformed, or null)
        VecX integrate(const std::vector<std::array<Vec3,3>> &tri, const Mat3 *R, const Vec3 &x, const Vec3 &x0, double t,
                       bool linear, double *wet, const VecX *q=nullptr, const Vec3 &shift=Vec3::Zero()) const;
        Vec3 shift(const model&) const;
        // force and moment, then the modes' generalized forces, of eval
        VecX all(const model&, double t, double *wet=nullptr) const;

        std::string name_;
        int b_;
        std::vector<std::array<Vec3,3>> tri_;      // body frame
        std::vector<std::array<Vec3,3>> mean_;     // global, initial position
        Vec3 x0_, xm_;                             // the initial centre of gravity, that of mean_
        Mat3 R0_ = Mat3::Identity();
        int nm_ = 0, c0_ = -1;
        std::vector<std::array<Eigen::Matrix<double,3,Eigen::Dynamic>,3>> mu_;    // per triangle and vertex: u_j, body axes
        MatX Kg_;                                  // set_mode_stiffness (empty: none)
        VecX Q0_;                                  // the modes' generalized force of the still water at rest
        std::shared_ptr<const wave_kinematics> w_;
        fk_settings s_;
        // set_waterline: per component the complex amplitude a exp(-i phase) D on the stations of both sides, its
        // encounter frequency
        std::shared_ptr<const wave_field> wf_;
        double wx0_ = 0.0, wdx_ = 1.0;
        int wn_ = 0;
        std::vector<double> wwe_;
        std::vector<std::array<std::vector<std::complex<double>>,2>> wD_;
        void waterline_profile(double t, std::vector<double> prof[2]) const;
    };
}

#endif
