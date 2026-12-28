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
// REEF3D::CORAL: drivetrain of a wind turbine: the rotor (hub) turns in the shaft joint (revolute, nacelle -> hub),
// the generator either on the same body (rigid drivetrain, its inertia N^2 J_gen added to the hub) or on a body of
// its own in a coaxial revolute joint (nacelle -> generator) with the shaft's torsion spring and damper between them:
//   T_shaft = k (theta_hub - theta_gen) + c (omega_hub - omega_gen)      (low-speed shaft)
// Generator torque on the high-speed shaft, T_gen(omega_hss), omega_hss = N omega (omega of the generator side
// relative to the nacelle); the low-speed shaft takes N T_gen against the rotation, the nacelle the reaction:
//   none          free
//   constant T    T_gen = T
//   slip          T_gen = slope (omega_hss - omega_sync)        (induction generator; a large slope holds the speed)
//   k_omega2      T_gen = K omega_hss^2 (omega_hss > 0), at most T_max   (region 2 of a variable-speed turbine)
// The torque can be set from outside each step (controllers, 3.5: set_torque_command). Electric power
// P = eta T_gen omega_hss.
// In the static equilibrium with hold_in_static (a turning rotor, coral_static.h) the rotor is held: no generator
// torque, a brake between the generator side and the nacelle, -k_b (angle - start angle), k_b = 100 k (1e10 N m/rad
// for a rigid drivetrain).
// The generator's inertia N^2 J_gen turns with the low-speed shaft in the model; its angular momentum about the shaft is
// however J_gen (N omega + omega_n . e) (the generator turns N times faster), not N^2 J_gen (omega + omega_n . e). When
// the nacelle turns across the shaft (omega_n, a floating platform's pitch or yaw), the difference would add the
// gyroscopic moment omega_n x e (N^2 - N) J_gen omega: the drivetrain takes it out again (J_gen given), on the body
// that carries the generator's inertia (the generator's body, or the hub of a rigid drivetrain).
// The same about the shaft: with the speed w_g of that body and w_n of the nacelle about the shaft the generator has the
// kinetic energy 1/2 J_gen (N w_g - (N - 1) w_n)^2, not 1/2 N^2 J_gen w_g^2. The gearbox leads the generator's inertial
// torque into the nacelle, J_gen (N - 1)(N w_g' - (N - 1) w_n'): in a twisting drivetrain the nacelle feels the torque of
// the low-speed shaft (as ElastoDyn's), and in roll it has to turn the generator with the gear, (N - 1)^2 J_gen.
// All of it with J_gen given and a nacelle that is a body.

#ifndef CORAL_DRIVETRAIN_H_
#define CORAL_DRIVETRAIN_H_

#include"coral/core/coral_load.h"
#include<string>

namespace coral
{
    class joint;

    enum class generator_law {none, constant, slip, k_omega2, command};

    struct drivetrain_settings
    {
        double N = 1.0;                  // gearbox ratio (high-speed / low-speed shaft)
        double k = 0.0, c = 0.0;         // torsion of the low-speed shaft (flexible drivetrain only)
        generator_law law = generator_law::none;
        double T = 0.0;                  // constant torque, or the cap of k_omega2 (0: none)
        double slope = 0.0, omega_sync = 0.0;   // slip: N m s / rad and rad/s on the high-speed shaft
        double K = 0.0;                  // k_omega2 [N m s^2 / rad^2]
        double eta = 1.0;                // generator efficiency
        double J_gen = 0.0;              // generator inertia on the high-speed shaft (only for these corrections)
    };

    class drivetrain : public load
    {
    public:
        // gen: the generator's joint (nacelle -> generator body) of a flexible drivetrain, or nullptr (rigid)
        drivetrain(const joint &shaft, const joint *gen, const drivetrain_settings&, const std::string &name="drivetrain");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        double omega_rotor(const model&) const;     // rad/s, hub relative to the nacelle
        double omega_hss(const model&) const;       // rad/s, generator side times N
        double generator_torque(const model&) const;
        double shaft_torque(const model&) const;
        void set_torque_command(double T) {cmd_ = T;}
        void static_mode(const model&, double t, bool on) override;
        // in the static equilibrium: the rotor held (a stiff brake between the generator side and the nacelle about
        // the shaft, from the start's angle; no generator torque), else the drivetrain as in time
        bool hold_in_static = false;
        double brake_torque(const model&) const;     // the brake's torque in the static equilibrium (0 else)

        drivetrain_settings settings;

    private:
        std::string name_;
        const joint *shaft_, *gen_;
        double cmd_ = 0.0;
        bool static_ = false;
        double ref_ = 0.0;
    };
}

#endif
