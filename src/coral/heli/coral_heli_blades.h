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
// REEF3D::CORAL: the blades of a helicopter's main rotor, each by itself (heli_rotor .. flap_hinge, coral_heli_rotor.h).
//
// Blade: rigid, on a flap hinge at the distance e from the shaft, with a spring k: flap inertia I and first moment S about the hinge, mass
//   m; stiff in lag and torsion, constant rotor speed. psi from ahead to the left (seen from above), e_r along the arm, n the shaft,
//   e_s = cos b e_r + sin b n along the blade, e_b = -sin b e_r + cos b n, w = w_body + W n, acceleration operator
//   A x = w' x x + w x (w x x), exact for any motion of the hub (acceleration a, turning w_body, w_body'):
//   I b'' = int s dF.e_b - e_b.[S (a - g) + A (e S e_r + I e_s)] - k b
//   What goes to the hub: the air force less the inertia force of the blade's motion relative to a mass m at the hub, which is
//   part of the body's own mass; the moment of the hinge's shear, of the spring and the lag moment; not the torque about the shaft (the
//   tail rotor, heli_controls::yaw).
// Air force: blade elements (Gauss points from the cut-out to the tip loss B R, drag to the tip) with the air's velocity at each point:
//   wind, air wake of the ship, the air a heaving deck pushes up, induced velocity. cl = a alpha up to 13 deg, a flat plate from
//   20 deg on, steady (reduced frequency of the flapping c/2r about 0.04).
// Induced velocity: v = k_G v_0 + r/R (v_f cos psi + v_l sin psi), dynamic inflow of Pitt and Peters (1981), with the mass flow of
//   Peters and HaQuang (1988): M rho A R dv/dt + rho A V L^-1 v = (T, moments of the lift over R); without the harmonics the one state
//   of Carpenter and Fridovich. chi the skew angle of the wake, M = 8/(3 pi), 16/(45 pi).
// Swashplate: collective and cyclic pitch; the cyclic for a tilt of the tip-path plane from the flap equation in hover (so a command
//   of the pilot tilts the disc as with one disc), plus a trim found at the start: no tilt with the wind of the start.
// In time: Runge-Kutta of 4th order in steps of at most 6 degrees of azimuth from the state at the end of the last step, the hub's
//   motion that of the end of the step; the air of each element once per such step.

#ifndef CORAL_HELI_BLADES_H_
#define CORAL_HELI_BLADES_H_

#include"coral/core/coral_types.h"
#include<array>
#include<functional>
#include<vector>

namespace coral
{
    struct heli_blade_settings
    {
        int N = 4;
        double R = 0.0, chord = 0.0, omega = 0.0, twist = 0.0, a = 5.73, cd0 = 0.01, B = 0.97, rho = 1.225;     // as heli_rotor_settings
        double e = 0.0, I = 0.0, S = 0.0, m = 0.0, k = 0.0;     // hinge [m], about it: inertia, first moment; mass; spring [N m/rad]
        double cut = 0.12;                                      // the lift begins at this part of R
    };

    // the hub at the end of the step; all global
    struct heli_hub
    {
        Vec3 p = Vec3::Zero(), v = Vec3::Zero(), a = Vec3::Zero(), w = Vec3::Zero(), wd = Vec3::Zero(), g = Vec3::Zero();
        Vec3 f = Vec3::UnitX(), l = Vec3::UnitY(), n = Vec3::UnitZ();       // forward, left, shaft
        Vec3 V = Vec3::Zero();                  // of the disc relative to the air far from it
        double G0 = 0.0;                        // ground effect without wind
        double vG = 0.0;                        // for its factor: the induced velocity at the start of the step
    };

    struct heli_blade_state
    {
        static constexpr int most = 8;
        double t = 0.0, psi = 0.0;              // of the first blade
        std::array<double, most> b{}, bd{};     // flap angle, up, and its rate
        double v0 = 0.0, vf = 0.0, vl = 0.0;    // induced velocity [m/s]
    };

    struct heli_blade_loads
    {
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();        // on the body at the hub, global; M without the part about the shaft
        double T = 0.0, Q = 0.0, kG = 1.0;              // lift along the shaft, torque of the air
        double alpha = 0.0;                             // largest angle of attack beyond half the radius
    };

    class heli_blades
    {
    public:
        using air = std::function<Vec3(const Vec3 &p, double t)>;       // wind and wake at a point

        explicit heli_blades(const heli_blade_settings&);
        const heli_blade_settings &settings() const {return s_;}
        // pitch cos and sin parts for a tilt of the tip-path plane forward and to the left, in hover
        void cyclic(double fwd, double left, double &tc, double &ts) const;
        // from the state s to time t with the pitch theta (at 0.75 R) + tc cos psi + ts sin psi
        heli_blade_state advance(const heli_blade_state &s, double t, const heli_hub&, double theta, double tc, double ts, const air&) const;
        heli_blade_loads loads(const heli_blade_state&, const heli_hub&, double theta, double tc, double ts, const air&) const;
        // coning and tilt of the tip-path plane (forward, left) of the blades
        void disc(const heli_blade_state&, double &coning, double &fwd, double &left) const;
        double flap_frequency() const {return nu_;}     // per turn
        double hub_stiffness() const;                   // moment per tilt [N m/rad]

    private:
        struct rate {std::array<double, heli_blade_state::most> bd{}, bdd{}; double v0 = 0.0, vf = 0.0, vl = 0.0;};
        using field = std::vector<Vec3>;        // the air at the elements, blade by blade
        void sample(const heli_blade_state&, const heli_hub&, const air&, field&) const;
        void rates(const heli_blade_state&, const heli_hub&, double theta, double tc, double ts, const field&, rate&, heli_blade_loads*) const;
        double factor(const heli_hub&) const;

        heli_blade_settings s_;
        std::vector<double> r_, dr_;            // elements: distance from the shaft, width [m]
        std::vector<bool> lift_;
        double A_ = 0.0, nu_ = 1.0, mt_ = 0.0, mb_ = 0.0;       // flap moments per pitch and per flap rate over I W^2
    };
}

#endif
