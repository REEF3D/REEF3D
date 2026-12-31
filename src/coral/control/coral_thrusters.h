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
// REEF3D::CORAL: the thrusters of a ship with dynamic positioning, and how the demanded force is shared among them.
//
// Thruster i at (x_i, y_i) in the axes of the ship (x forward, y to port) gives the horizontal force T_i = (X_i, Y_i):
//   tunnel      along its axis (from starboard to port by default), both ways
//   azimuth     any direction, without the forbidden sectors (its wash would hit another thruster, a diver, a hull)
//   propeller   ahead up to T_max and astern up to T_min; with a rudder ahead inside of a sector +- rudder
// The set C_i of its forces is a disc, a sector or a line, or several of them next to each other (convex pieces).
//
// Allocation: the forces with the smallest effort that give the demand tau = (X, Y, N about the reference point),
//   min  sum_i w_i/2 |T_i|^2 + v_i/2 |T_i - T_i,last|^2 + s'Q s/2,    sum_i B_i T_i + s = tau,   T_i in C_i,
//   w_i = (F_0/T_max,i)^2 (equal use), v_i = smooth w_i (thrusters that do not jump), s what cannot be given, Q large, in yaw
//   5 times larger: when the thrusters are not enough both the place and the heading give way, the heading later. (The heading held
//   at any price costs the place: a stern thruster may then not push sideways.)
// Solved in the three multipliers of the demand: T_i = P_i((B_i' l + v_i T_i,last)/(w_i + v_i)) with the projection P_i on the
// convex piece, and tau - sum B_i T_i(l) - Q^-1 l = 0 by Newton's method on the concave dual function. All combinations of
// the pieces up to 4096 (the global minimum), beyond that one thruster after the other from the last choice.
//
// The thrusters themselves (thruster_state): the thrust follows the command with a first-order lag and at most the rate
// T_max/t_full, an azimuth turns at most at its rate the shorter way round and gives while it turns only the share cos(error)
// of the thrust. What arrives in the water is less: beta T (1 - k u), u the water that flows into the propeller along its
// thrust (loss, k [s/m]), and beta(h/R) for a propeller of the diameter D that comes near the surface or out of it
// (Minsaas, Faltinsen and Persson 1983: 1 - 0.675 (1 - 0.769 h/R)^1.258 below h/R = 1.3, h the depth of its axis).
// Power: P_max (|T|/T_max)^1.5.

#ifndef CORAL_THRUSTERS_H_
#define CORAL_THRUSTERS_H_

#include"coral/core/coral_types.h"
#include<limits>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    using Vec2 = Eigen::Vector2d;

    struct thruster
    {
        enum kind_t {tunnel, azimuth, propeller};
        std::string name;
        kind_t kind = azimuth;
        Vec3 p = Vec3::Zero();                   // global at the set-up
        double Tmax = 0.0, Tmin = -1.0;          // [N]; Tmin: the other way (< 0: Tmax for a tunnel, 0.6 Tmax for a propeller)
        double axis = 0.0;                       // direction of the thrust of tunnel and propeller in the ship [rad]
        double rudder = 0.0;                     // half angle of the thrust with a rudder [rad]
        std::vector<std::pair<double, double>> forbidden;        // of an azimuth: from, to [rad], anticlockwise, thrust directions
        double Pmax = 0.0;                       // [W]
        double lag = 2.0, t_full = 8.0;          // [s]
        double turn = 0.2;                       // [rad/s]
        double loss = 0.0, D = 0.0;
        double fail = std::numeric_limits<double>::infinity();   // lost from this time on
    };

    // the allocation for the arms (x, y) from the reference point in the axes of the ship
    class thrust_allocation
    {
    public:
        thrust_allocation() = default;
        // Lr: length that makes the yaw moment comparable with the forces
        thrust_allocation(const std::vector<thruster>&, const std::vector<Vec2> &arm, double Lr, double smooth);
        // T: in the last forces, out the new ones; on: the thrusters that work; returns s, what is missing of tau
        Vec3 solve(const Vec3 &tau, std::vector<Vec2> &T, const std::vector<bool> &on) const;
        // the demand in the direction d (|d| arbitrary) that can just be given, as a factor on d (0 .. fmax)
        double reach(const Vec3 &d, const std::vector<bool> &on, double fmax) const;

    private:
        struct piece {int type; double c, h, R0, R1;};           // 0 disc R1, 1 sector c +- h (h <= pi/2) R1, 2 line c, -R0 .. R1
        static Vec2 project(const piece&, const Vec2 &u, Eigen::Matrix2d &P);
        double solve_pieces(const Vec3 &tau, const std::vector<Vec2> &T0, const std::vector<int> &use, const std::vector<bool> &on,
                            std::vector<Vec2> &T, Vec3 &s, bool smooth) const;
        Vec3 solve_(const Vec3 &tau, std::vector<Vec2> &T, const std::vector<bool> &on, bool smooth) const;
        std::vector<std::vector<piece>> C_;
        std::vector<Eigen::Matrix<double,3,2>> B_;               // per force F0 and moment F0 Lr
        std::vector<double> w_;
        double F0_ = 1.0, Lr_ = 1.0, sm_ = 0.0;
    };

    // the thruster behind its command
    struct thruster_state
    {
        double T = 0.0, a = 0.0;                 // thrust (tunnel, propeller: < 0 the other way) and its direction in the ship
        Vec2 force() const {return T*Vec2(std::cos(a), std::sin(a));}
        void advance(const thruster&, const Vec2 &cmd, double dt);
        void set(const thruster&, const Vec2 &cmd);
        double power(const thruster &q) const {return q.Tmax > 0.0 ? q.Pmax*std::pow(std::fabs(T)/q.Tmax, 1.5) : 0.0;}
        // the share of the thrust that is left near the surface, h/R the depth of the axis over the radius
        static double ventilation(double hR);
    };
}

#endif
