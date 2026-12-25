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
// REEF3D::CORAL: a remotely operated vehicle (net inspection, net cleaning) on a body of the model: its hydrodynamics, its
// thrusters and the control that keeps it on its way. Its tether is a rope of a net system with an end on the body.
//
//   buoyancy     rho g V at the centre of buoyancy (over the centre of gravity: the vehicle stays upright)
//   drag         -1/2 rho CdA_i |u_i| u_i in each axis of the vehicle, moments -K_i |w_i| w_i, u relative to the water
//   added mass   -m_i a_i in each axis, and (m_i + rho V) of the water's acceleration
//   thrust       surge, sway, heave and yaw in the vehicle's axes, each up to its largest value, following the command with the
//                lag tau
//   control      command = m_eff (wn^2 e + 2 zeta wn de/dt + wn^3/10 int e dt) towards the wanted position and heading, plus
//                the drag of the vehicle at its present velocity through the water as far as it knows it (fraction ff)
// In a pen (the inspection of a net from inside) the current is that behind the net at its front (coral_net_shield.h). In the static
// equilibrium the vehicle is held where it starts.
// Wanted position: way points (time, position, heading; straight between them), or the inspection of a net: along the
// deformed net inside or outside of it at a distance, from z1 down to z2 in rounds at a speed, facing the net.
//
// Channels: <name>_x _y _z _heading, _error (distance to the wanted position), _X _Y _Z _N (thrust), _net (distance to the
// net, with inspect).

#ifndef CORAL_ROV_H_
#define CORAL_ROV_H_

#include"coral/core/coral_load.h"
#include"coral/hydro/coral_waves.h"
#include<array>
#include<functional>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class net_system;

    struct rov_props
    {
        double rho = 1025.0, g = 9.81;
        double V = 0.0, zb = 0.05;                       // displaced volume, its centre above that of gravity
        Vec3 CdA = Vec3::Zero(), K = Vec3::Zero();       // drag areas; moment per square of the rate [N m s^2]
        Vec3 ma = Vec3::Zero(), ia = Vec3::Zero();       // added mass and inertia
        std::array<double,4> T{0.0, 0.0, 0.0, 0.0};      // largest thrust: surge, sway, heave [N], yaw [N m]
        double tau = 0.2;                                // lag of the thrusters [s]
        double wn = 0.8, zeta = 0.9, ff = 0.8;           // control
    };

    class rov : public load
    {
    public:
        struct waypoint {double t; Vec3 p; double heading;};
        struct inspection {const net_system *net = nullptr; int part = 0; double distance = 1.0, z1 = -1.0, z2 = -10.0, speed = 0.2, step = 1.0,
                           t0 = 0.0, start = 0.0; bool outside = false;};
        rov(const model&, int body, const rov_props&, std::shared_ptr<const wave_kinematics>, std::function<Vec3(double z, double t)> current,
            const std::string &name);
        void set_way(const std::vector<waypoint> &w) {way_ = w;}
        void set_inspection(const inspection &i) {in_ = i;}
        // the wanted position and heading set from outside: 0..2 x y z, 3 heading [rad]; off the way from the first call on
        void set_wanted(int k, double v);
        double wanted_start(int k) const {return k < 3 ? set_[k] : set_[k]*180.0/M_PI;}

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void commit(const model&, double t, double dt) override;
        void static_mode(const model&, double, bool on) override {static_ = on;}
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        double error(const model&, double t) const;
        const std::array<double,4> &thrust() const {return th_;}

    private:
        double heading(const model&) const;
        void wanted(const model&, double t, Vec3 &p, double &psi) const;
        void on_net(double t, Vec3 &p, double &psi) const;
        void water(double t, Vec3 &u, Vec3 &a, double &eta) const;
        std::string name_;
        int b_;
        rov_props p_;
        std::shared_ptr<const wave_kinematics> waves_;
        std::function<Vec3(double, double)> current_;
        std::vector<waypoint> way_;
        inspection in_;
        std::array<double,4> th_{0.0, 0.0, 0.0, 0.0}, I_{0.0, 0.0, 0.0, 0.0};
        std::array<double,4> set_{0.0, 0.0, 0.0, 0.0};
        std::array<bool,4> given_{false, false, false, false};
        Vec3 xc_ = Vec3::Zero(), last_ = Vec3::Zero();
        double psi_last_ = 0.0;
        bool static_ = false;
        double inside_ = 1.0;                // share of the current left in the pen
        mutable double tw_ = -1.0e300;
        mutable Vec3 uw_ = Vec3::Zero(), aw_ = Vec3::Zero();
        mutable double ew_ = 0.0;
    };
}

#endif
