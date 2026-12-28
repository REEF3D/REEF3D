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
// REEF3D::CORAL: Morison loads on slender cylindrical members of a body (strip theory). Per unit length,
// REEF3D::CORAL: an object on the hook of a crane that goes from air through the surface into the water and back (a
// subsea structure, a suction anchor, a box): `lifted`.
//
// One part: a box along the axes of its body or a cylinder along the body's z, plan area Ap, height H, cut into vertical columns, so that
// a wave passes along it. h = eta - z_bottom of a column is the submergence of its bottom, w_r the vertical velocity of the
// water relative to it. Vertical force of the columns (a: their share of Ap):
//
//   F = rho V(h) (g + dw/dt)                    buoyancy and Froude-Krylov force of the material's volume in the water
//     + A(h) (dw/dt - dv/dt)                    added mass at the infinite frequency (no waves made by the object)
//     + dA/dh w_r^2,  dh/dt > 0                 slamming: the momentum of the water it meets; none on the way out
//     + 1/2 rho Cd a |w_r| w_r                  drag, Cd_pierce while the column pierces the surface, Cd_z below it
//
// A(h): half the added mass of the double body while it pierces the surface, the added mass of the object in deep water
//   below it; both by the flat plate's value and the factor of the height of DNV-RP-N103,
//     A = f(H) A_plate,  f(H) = 1 + ((1 - l^2)/(2 (1 + l^2)))^(1/2),  l = Ap^(1/2)/(H + Ap^(1/2)),
//   A(h) = f(2 h) A_plate/2 for h < H, then to f(H) A_plate over 0.35 Ap^(1/2) of water above the top. Against the potential
//   flow with phi = 0 on the surface (boxes 1 x 1 x 0.2, 0.5, 1 and 2 x 1 x 0.5, 0.02 to 5 m deep): within 10 %.
//   At the first contact A grows with the slope 1/2 rho Cs Ap (Cs >= 5 for objects without round bottoms, DNV); the
//   impulse of the impact, A(0+) v, does not depend on Cs. Perforation p (0 .. 0.5): the factor of DNV-RP-N103 on A.
//   Or a table of A against h (from a panel code, NHFLOW, a test).
// Horizontal: the added mass of the sides by the same formula, 0.7 (h/H)^2 of it while they pierce the surface, drag
//   Cd_x, Cd_y on the wet part, Froude-Krylov force of the material.
//
// A chamber (suction anchor: open at the bottom; a hull or a box with a floor and drain holes) with vents in its lid:
// a column of water of the height s in it, air above. In the frame of the object, U = ds/dt:
//   rho (s + l_e) (dU/dt + dv/dt - dw/dt) = rho g (h - s) - p - losses at the bottom opening,
//   the air: isothermal, leaves and enters through the vents, dm/dt = -Cd_vent A_vent (2 rho_air |p - p_out|)^(1/2); vents under
//   water let bubbles out and water in; a cushion under the lid cannot leave.
// So the pressure under the lid carries: the trapped air on the way down (the wire may go slack), the impact of the water
// column on the lid, the water column as added mass once it is full, and the water it lifts out and that drains.
// Solved within the step, together with the motion of the body.
//
// Left out: waves made by the object, moments of the rotation of its own added mass (the columns give them), tilts beyond
// some 20 degrees, water on its top while it comes up, the seabed's effect on the added mass.
// The water: CORAL's waves or the fluid of REEF3D at the centre of every column (kinematics_points).

#ifndef CORAL_LIFTED_OBJECT_H_
#define CORAL_LIFTED_OBJECT_H_

#include"coral/core/coral_load.h"
#include"coral/hydro/coral_waves.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct lifted_settings
    {
        bool cylinder = false;
        double Lx = 1.0, Ly = 1.0, H = 1.0;     // cylinder: Lx = Ly = D
        double volume = -1.0;                   // of the material (< 0: the whole part)
        double perforation = 0.0;
        double Cs = 5.0, Cd_z = 2.5, Cd_pierce = 1.0, Cd_x = 2.0, Cd_y = 2.0;
        double k33 = 1.0, k11 = 1.0;            // factors on the added mass
        std::vector<double> th, tA;             // table: h [m], A [kg] (instead of the formula, with the perforation in it)
        int nx = 4, ny = 4;                     // columns (cylinder: nx ny of equal area)
        // chamber
        bool chamber = false;
        double A_bottom = -1.0;                 // opening at the bottom (< 0: open over its whole area)
        double A_vent = 0.0, Cd_vent = 0.62, Cd_bottom = 0.62;
        double cushion = 0.02;                  // height of the air that stays under the lid, per H
        double A_chamber = -1.0;                // plan area inside (< 0: Ap)
    };

    class lifted_object : public load
    {
    public:
        // bottom: centre of the bottom face (global, at creation)
        lifted_object(const model&, int body, const Vec3 &bottom, const lifted_settings&, std::shared_ptr<const wave_kinematics>,
                      double rho, double g, const std::string &name);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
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

        double Ap() const {return Ap_;}
        double added_mass(double h) const;              // vertical, whole part, submergence h of the bottom [kg]
        double added_mass_slope(double h) const;        // dA/dh [kg/m]
        double added_mass_side(double h, int d) const;  // horizontal, d = 0, 1 [kg]
        // DNV-RP-N103
        static double plate(double a, double b);        // added mass / rho of a rectangular plate in infinite water [m^3]
        static double height_factor(double H, double A);
        static double perforation_factor(double p);

        struct water {double s = 0.0, U = 0.0, m = 0.0, p = 0.0;};      // chamber: level, its rate, mass and pressure of the air
        const water &chamber() const {return w_;}

    private:
        struct sums {Vec3 F = Vec3::Zero(); double buoyancy = 0.0, slam = 0.0, drag = 0.0, h = 0.0, lid = 0.0;};
        // calls sink(point, force) for every force
        template<class Sink> void forces(const model&, double t, Sink sink, sums&, water&) const;
        // the chamber after dt from w_: h outside at its bottom, az: dv/dt - dw/dt of the object against the water
        water solve_chamber(double h, double az, double dt) const;
        double solid(double h) const;                   // A without the growth at the first contact
        std::string name_;
        int b_;
        lifted_settings c_;
        std::shared_ptr<const wave_kinematics> waves_;
        double rho_, g_;
        double Ap_, V_, A33o_, A11_, A22_, delta_, le_ = 0.0, Ac_ = 0.0, mc_ = 0.0;
        std::vector<Vec3> col_;                         // body frame: bottom of the columns
        Vec3 bottom_;                                   // body frame
        water w_;
        double t_ = 0.0;
        bool static_ = false;
    };
}

#endif
