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
// REEF3D::CORAL: the loads of long waves on a moored ship (hull_flow): the primary wave of a passing ship, harbour
// oscillations, infragravity waves, tides and currents, everything long against the ship's beam, not against its length.
// The undisturbed water motion (the resolved fluid of REEF3D sampled without the ship in it, SFLOW, NHFLOW or FNPF, or
// the flow of CORAL's passing ships) is taken at n stations along the hull; per strip dx of the section S(x), waterline
// breadth b and centroid depth z_S, in the ship's axes at rest (x forward, y to port), a_y = dv/dt + u dv/dx:
//   surge    rho g eta dS (the pressure on the ends)  + rho c11 S dx du/dt
//   sway     rho S dx a_y + a22 dx a_y         (the undisturbed pressure and the ship's own disturbance, G. I. Taylor)
//   heave    rho g eta b dx
//   roll     -z_S rho S dx a_y - z_22 a22 dx a_y - rho b^3/12 dx a_y   (about the waterline)
//   pitch, yaw: the levers of these forces
// c11 = A11/(rho V), c22 = A22/(rho V): the ship's added mass at low frequency at this depth (and beside its quay),
// given or from a hydro database. With the database's damping (set_memory) the ship's own disturbance of the sway follows
// the frequency: a22 a_y -> a22/A22 [A_inf a_y + int_0^t K22(tau) v(t - tau) dtau], the radiation force of the ship moving
// against the water (the relative-motion hypothesis), good down to waves of about the ship's length. Along the ship a22 is
// c22 rho S in the sway force and c66 rho S in the yaw moment (c66 = A66/(rho int S x^2 dx) < c22, the water goes around the
// ends): the weights of the reciprocity relation at low frequency within 5 %. One distribution for both, a22 = rho S (p + q x^2),
// puts too much of the force amidships (3 to 12 % for a passing ship). The height z_22 of a22 holds the
// coupling A42; the roll keeps the constant A42 (the memory of the sway does not hold for it). In still water the load is zero: weight and buoyancy, the ship's
// own added mass, damping and restoring are those of 'hydro' (with no_excitation, or with the excitation of the short
// waves only).
// Beside a quay the flow across the ship is zero at the wall, while A22 is that of a ship pumping the water of the gap: the
// disturbance in surge, sway and yaw then follows from weights along the hull (set_quay, panel/coral_panel_hull_quay.h) in place of
// c11, a22 and c66. Without them the sway and the yaw moment are about 1.6 times model tests (CORAL/validation/110).
// Viscous part on the velocity relative to the moving ship: cross-flow drag 1/2 rho Cd T |v_r| v_r dx per strip, and skin
// friction 1/2 rho Cf (b + 2T) L |u_r| u_r along the hull.
// The stations stay at the ship's position at rest (a moored ship moves little against the length of the waves).

#ifndef CORAL_HULL_FLOW_H_
#define CORAL_HULL_FLOW_H_

#include"coral/core/coral_load.h"
#include"coral/hydro/coral_ship_sections.h"
#include"coral/hydro/coral_waves.h"
#include<deque>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    // the disturbance of a ship beside a quay in water that is at rest at the quay (panel/coral_panel_hull_quay.h)
    struct quay_weights
    {
        // per strip of the width dx about x[i]: the weights over rho of surge, sway and yaw (about amidships) [m3, m4]
        std::vector<double> u[3], v[3];
        double A[3] = {0.0, 0.0, 0.0};      // the ship's own added mass over rho in surge, sway and yaw beside the quay
    };

    struct hull_flow_settings
    {
        double rho = 1025.0, g = 9.81;
        double c11 = 0.0, c22 = 1.0;        // added mass coefficients of surge and sway
        double c66 = -1.0;                  // of yaw, < 0: c22
        double z22 = 1.0;                   // height at which the added mass of sway acts [m], > 0: the sections' centroids
        double Cd = 1.0;                    // cross-flow drag
        double Cf = 0.004;                  // skin friction (with a rough hull and form drag)
    };

    class hull_flow : public load
    {
    public:
        // origin: amidships at the still water line, heading [rad] of the ship's x axis (both at rest, global)
        hull_flow(const model&, int body, const ship_sections&, const Vec3 &origin, double heading,
                  std::shared_ptr<const wave_kinematics>, const hull_flow_settings&, const std::string &name="hull_flow");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;
        void initialize(const model&, double t0) override;
        void commit(const model&, double t, double dt) override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // the wave load at t about the origin, in the ship's axes at rest (without the viscous part)
        Vec6 wave_load(double t) const;
        // the viscous part for the ship's present velocity
        Vec6 viscous_load(const model&, double t) const;
        const ship_sections &sections() const {return h_;}
        // the frequency-dependent disturbance of the sway: A_inf/A22 and the retardation function K22/A22 [1/s^2] every dt
        // from 0 (A22 = c22 rho V, the value for long waves)
        void set_memory(double ainf, const std::vector<double> &K, double dt);
        // beside a quay; c11, c22, c66 stay the added mass of the swaying ship there (they scale the weights)
        void set_quay(const quay_weights&);

    private:
        // eta, u, du/dt; ay: the acceleration of the water across the ship, ad: the one that the ship's added mass takes
        struct sample {double eta = 0.0; Vec3 u = Vec3::Zero(), du = Vec3::Zero(); double ay = 0.0, ad = 0.0;};    // ship's axes
        double kernel(double tau) const;
        const std::vector<sample> &water(double t) const;

        std::string name_;
        int b_;
        ship_sections h_;
        quay_weights q_;                    // times rho, empty without a quay
        std::vector<double> a22_, a66_;     // added mass of sway per length [kg/m] in the force and in the yaw moment
        Mat3 A_;                            // ship's axes -> global, at rest
        Vec3 o_, so_;                       // the origin: global at rest, body frame
        std::vector<Vec3> p_;               // the stations (global)
        std::shared_ptr<const wave_kinematics> kin_;
        hull_flow_settings s_;
        mutable double tc_ = -1.0e300;      // the water at the time of the last evaluation (Newton's iterations)
        mutable std::vector<sample> w_;
        double ainf_ = 1.0;                 // the memory (none: 1, no kernel)
        std::vector<double> K_;
        double dtK_ = 0.0;
        std::deque<double> th_;             // the lateral velocities at the stations at the past steps
        std::deque<std::vector<double>> vh_;
    };
}

#endif
