/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
// REEF3D::CORAL: dynamic positioning (keyword dp). A body holds a place and a heading, or follows a track or a point of another body,
// with its thrusters (coral_thrusters.h). In the axes of the ship: x forward, y to port, heading psi from the x axis, all of them about
// the reference point; nu = (u, v, r).
//
// Every period (0.5 s) the controller takes the position and the heading and
//   - takes the motion of the waves out of them with the passive observer of Fossen and Strand (1999), Automatica 35, 3-16:
//       xi' = A_w xi + K1 e,  eta' = R(psi) nu + K2 e,  b' = -b/T_b + K3 e,  M nu' = -D nu + tau + tau_wind + R'(b + K4 e),
//       e = y - eta - C_w xi,    A_w: an oscillator of the wave frequency w_0 and damping 0.1 in each direction,
//       K1 = -2 (1 - 0.1) w_c/w_0 | 2 w_0 (1 - 0.1), K2 = w_c = 1.22 w_0 (a notch at w_0), K4 = M (0.3 w_0)^2, K3 = 0.05 w_0 K4.
//       tau is what the thrusters give. Only the slow part of the motion reaches the thrusters;
//   - asks for  tau = -K_p R'(eta - eta_d) - K_d (nu - nu_d) - R' int K_i (eta - eta_d) dt - tau_wind (feed forward),
//       K_p = M w_n^2, K_d = 2 zeta M w_n - D, K_i = w_n K_p/10, w_n = 2 pi/T of the period T that each direction is given;
//       the integral stands still in a direction that the thrusters cannot give. The way off counts no further than what brings the ship back
//       at twice the speeds below, without the integral (a ship blown off comes back without a long overshoot);
//   - eta_d runs behind the set point like a critically damped oscillator of the period T_ref, at most at the given speeds; a set point that moves is followed
//     without a lag;
//   - shares tau among the thrusters that work.
// M is the mass of the ship with the added mass of slow motion (its cross terms left out), D the linear damping if known. Without waves in the
// model (w_0 = 0) the observer is left out: position and velocity are taken as they are.
// The thrust acts at the thrusters, so it heels and trims the ship too; over a time step it is constant in the ship.
// Static equilibrium: the set point held by springs a hundred times K_p, whose force is what the integral and the thrusters start with.

#ifndef CORAL_DP_H_
#define CORAL_DP_H_

#include"coral/control/coral_thrusters.h"
#include"coral/core/coral_load.h"
#include<functional>
#include<string>
#include<vector>

namespace coral
{
    struct dp_settings
    {
        Vec3 point = Vec3::Zero();               // reference point, global at the set-up
        Vec3 M = Vec3::Zero(), D = Vec3::Zero(); // mass with added mass and linear damping in surge, sway, yaw
        Vec3 T = Vec3(100.0, 100.0, 100.0);      // periods of the controlled ship [s]
        double zeta = 0.8;
        double integral = 0.1;                   // K_i/(w_n K_p)
        double w0 = 0.0;                         // wave frequency of the observer [rad/s], 0: no waves
        double Tb = 1000.0;
        double period = 0.5;                     // of the controller [s]
        double T_ref = 60.0, v_max = 0.5, r_max = 0.5*M_PI/180.0;        // reference model
        double smooth = 0.1;                     // of the allocation
        double wind = 1.0;                       // share of the wind fed forward
        double start = -std::numeric_limits<double>::infinity();         // the thrusters are off before
        // set point: x y psi in time (linear, held at the ends; one row: fixed), or the point p of the body with the heading of the row
        std::vector<double> t;
        std::vector<Vec3> sp;
        int follow = -1;
        Vec3 p_follow = Vec3::Zero();            // global at the set-up
        Vec3 current = Vec3::Zero();             // the water at the thrusters
        std::vector<thruster> thr;
        // force of the wind (X, Y, N about the point) in the axes of the ship, as the wind sensor and its coefficients give it
        std::function<Vec3(const model&, double t)> wind_force;
        std::function<double(int, const Vec3&, double t)> elevation;     // at the thruster i
    };

    // the passive observer; order of the state: xi (6), eta (3), b (3), nu (3)
    class dp_observer
    {
    public:
        void setup(const Vec3 &M, const Vec3 &D, double w0, double Tb);
        void start(const Vec3 &y, const Vec3 &nu, const Vec3 &b);
        // y: the measured x, y, psi (psi continuous); tau: the thrust and the wind in the axes of the ship
        void step(const Vec3 &y, const Vec3 &tau, double dt);
        Vec3 xiw() const {return x_.segment<3>(3);}
        Vec3 eta() const {return x_.segment<3>(6);}
        Vec3 bias() const {return x_.segment<3>(9);}             // global axes
        Vec3 nu() const {return x_.segment<3>(12);}
        Eigen::Matrix<double,15,1> x_ = Eigen::Matrix<double,15,1>::Zero();
    private:
        Eigen::Matrix<double,15,1> rate(const Eigen::Matrix<double,15,1>&, const Vec3 &y, const Vec3 &tau) const;
        Vec3 M_ = Vec3::Ones(), D_ = Vec3::Zero();
        double w0_ = 0.8, Tb_ = 1000.0;
    };

    class dynamic_positioning : public load
    {
    public:
        dynamic_positioning(const model&, int body, const dp_settings&, const std::string &name="dp");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void static_mode(const model&, double t, bool on) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // x, y, psi of the reference point and its velocity in the axes of the ship
        void measure(const model&, Vec3 &eta, Vec3 &nu) const;
        const Vec3 &demand() const {return tau_;}
        const Vec3 &missing() const {return s_;}
        const Vec3 &reference() const {return ed_;}
        const dp_observer &observer() const {return obs_;}
        Vec3 given() const;                                      // by the thrusters now, about the reference point
        double power(double t) const;
        const thrust_allocation &allocation() const {return al_;}
        std::vector<Vec2> arms() const {return arm_;}
        const dp_settings &settings() const {return set_;}
        void set_source(const void *s) {src_ = s;}               // of the elevation (kinematics_points)

    private:
        void control(const model&, double t, double h);
        Vec3 set_point(const model&, double t) const;
        double share(int i, const model&, double t) const;       // of the thrust that arrives in the water
        std::vector<bool> working(double t) const;

        std::string name_;
        int b_;
        dp_settings set_;
        Vec3 s_ref_, sf_;
        std::vector<Vec3> st_;                   // the thrusters in the body
        std::vector<Vec2> arm_;
        thrust_allocation al_;
        dp_observer obs_;
        std::vector<thruster_state> th_;
        std::vector<Vec2> cmd_;
        std::vector<double> sh_;                 // the shares over the next step
        Vec3 ed_ = Vec3::Zero(), vd_ = Vec3::Zero();             // reference model, global axes
        Vec3 rl_ = Vec3::Zero(), vr_ = Vec3::Zero();             // the last set point and its speed
        Vec3 I_ = Vec3::Zero(), tau_ = Vec3::Zero(), s_ = Vec3::Zero(), tw_ = Vec3::Zero();
        double tn_ = 0.0, tl_ = 0.0, psi_ = 0.0, E_ = 0.0;       // next control, last control, continuous heading, energy
        bool static_ = false, held_ = false, ready_ = false, moving_ = false;
        Vec3 Fs_ = Vec3::Zero();                 // force of the static solution, global axes
        const void *src_ = nullptr;
    };
}

#endif
