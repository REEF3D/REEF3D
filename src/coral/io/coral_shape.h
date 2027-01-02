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
// REEF3D::CORAL: the shape of the structure as a triangle surface at the current state, for the output (the LAGOON
// store of REEF3D, P 18: coral_reef3d). Schematic, from what the model knows:
// * the members of the loads (load::tubes: strip theory and Morison members, beam elements) as closed tubes of `sides`
//   sides, consecutive strips of a member joined into one tube;
// * a beam section without a diameter (D): that of a rotor's tower where the element lies on the tower of the tower
//   potential flow (rotor ... tower: linear from D_base to D_top), else that of a thin-walled tube of the section's
//   stiffness (beam_element::tubes); the beam elements of flexible blades are left out (the blades are drawn below);
// * a rotor (rotor_aero::shape): each blade as its planform through the aerodynamic stations, from a quarter chord
//   before the station point (leading edge) to three quarters behind it, at the angle of the chord (twist, pitch,
//   elastic torsion); the hub as a drum of the hub diameter (2 R_hub) along the shaft; the nacelle as a cylinder of
//   0.9 of that diameter behind the hub along the shaft, as far behind the tower axis as the hub is before it, and
//   a post of the tower top diameter from the tower top up to the shaft;
// * sails, keels and rudders (lifting_system) as their planform in the same way, rotor sails as tubes;
// * mooring lines are not in it (they are written as lines of their own).
// Every triangle has its part (1: hull and Morison members, 2: beam elements, 3: blades, sails and foils, 4: hub and nacelle), every
// point the body it moves with (-1: the ground, or none).
// body_motion_output: the bodies with a surface of their own (shape <body> stl ...) as rigid bodies, their mesh once and
// the rigid motion per output (the LAGOON store's bodies, written by coral_reef3d). In the time of the fluid (the
// output shift of excitation fluid) the bodies of an output at fluid time t are written once CORAL has reached t +
// shift, with that output's time and step; the motion between two CORAL steps is interpolated (the centre of gravity
// linearly, the rotation by slerp).

#ifndef CORAL_SHAPE_H_
#define CORAL_SHAPE_H_

#include"coral/core/coral_types.h"
#include<Eigen/Geometry>
#include<array>
#include<deque>
#include<functional>
#include<vector>

namespace coral
{
    class model;

    struct shape_mesh
    {
        std::vector<Vec3> points;
        std::vector<int> body;                  // per point
        std::vector<std::array<int,3>> tri;     // outward for the tubes
        std::vector<int> part;                  // per triangle

        enum {hull = 1, beam = 2, blade = 3, hub = 4};
        void clear() {points.clear(); body.clear(); tri.clear(); part.clear();}
        bool empty() const {return tri.empty();}
    };

    // the shape of the structure at the current state of the model at time t (pitch tables), into out (cleared first)
    void structure_shape(const model&, double t, shape_mesh &out, int sides=16);

    class coral_case;

    class body_motion_output
    {
    public:
        // one output of one body (frame of the fluid): its mesh about the centre of gravity at the start x0 (3 per
        // corner, 3 corners per triangle), the corners now x = R x0 + c, R row major; false: no more outputs
        using writer = std::function<bool(int body, int points, const double *x0, const double *x, const double R[9],
                                          const double c[3], double time, long long step)>;

        // the bodies of c.body_shapes at their current state, CORAL's time t0 (the start or a restart), in the frame of
        // the fluid (fluid_coupling origin)
        body_motion_output(const coral_case &c, writer w, double t0);

        // an output of the fluid at time t: written now, or once CORAL is shift past it (after_step); t_now: CORAL's time
        void output(double t, long long step, double t_now);
        // after every CORAL step (time reached)
        void after_step(double t);
        bool on() const {return on_;}
        size_t waiting() const {return queue_.size();}
        // the outputs that wait for the shift (time, step), the oldest first (they go with a checkpoint)
        const std::deque<std::pair<double, long long>> &queue() const {return queue_;}

    private:
        const coral_case &c_;
        writer w_;
        bool on_ = true;
        std::deque<std::pair<double, long long>> queue_;
        double t_ = 0.0;
        std::vector<Vec3> cg_;
        std::vector<Eigen::Quaterniond> q_;
        std::vector<Mat3> R0_;
        std::vector<std::vector<double>> x0_;
        void now(std::vector<Vec3> &c, std::vector<Eigen::Quaterniond> &q) const;
    };
}

#endif
