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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: a propeller behind its ship, both ways (keyword hull_propeller): thrust deduction, and what the propeller makes of the wake it works in.
//
// The hull is a potential flow with the water plane as a mirror (panel/coral_panel_hull_potential.h), at the place on the ship and the draught it has at the start.
// Once per revolution of the propeller:
//   1. its mean velocities at the hull's panels, over 'looks' positions of the blades in one blade passage (one beyond 6 R), with its image in the water plane. Those of the blades
//      and their wakes: the boss is taken as a part of the hull, what it displaces is not counted as an effect of the propeller.
//   2. the change of the hull's sources that keeps them out of the hull. The force on the hull (Lagally): F = - rho sum A [(s_U + s_p) v_p + s_p U],
//      s_U the sources in the ship's own stream U, s_p the change, v_p the propeller's velocities. Along the shaft over the thrust: the thrust deduction t.
//      It is added to the forces on the ship. A second value from the pressures on the hull shows whether the mesh is fine enough.
//      The end of the boss that stands between the roots of the blades is in the hub and not in the water: the pressure on it is taken off again.
//   3. the propeller gets back, in the plane of its disc (r/R 0.2 to 1.2) and on along the shaft as continuity asks for (coral_prop_inflow.h):
//        interaction  the velocities of s_p, and of its own image in the water plane
//        contraction  with a wake_field: the sheared wake drawn together by the propeller (coral_prop_effective.h), the mean over the circles. Its own velocity in the
//                     disc: the mean of those R/4 ahead and R/4 behind
//      The change comes in over the next revolution, so nothing in the sound jumps.
// This repeats, so it converges in a few revolutions (channel _wake_change).
//
// Nominal wake + interaction + contraction = effective wake. The friction on the hull (more of it where the propeller speeds up the water, and the separation that it
// prevents) is left out, in t and in the wake; waves, the rudder and their part in t too. The pitch of the propeller's wake stays that of the nominal wake.
//
// 'save_wake <file>': the hull's own potential wake (no boundary layer) as a wake file. 'save_effective <file>': the effective wake after each revolution, likewise.
//
// Channels: <propeller>_hull_force [N] on the ship along the shaft, > 0 against the thrust; _hull_force_p: the same from the pressures; _t: thrust deduction;
// _wake_interaction, _wake_contraction: mean velocity added in the disc (0.2 to 1 R) over that of the water far ahead; _wake_change: of both, in the last repetition.
// How good it is: io/README.md.

#ifndef CORAL_HULL_PROPELLER_H_
#define CORAL_HULL_PROPELLER_H_

#include"coral/core/coral_load.h"
#include"coral/panel/coral_panel_hull_potential.h"
#include"coral/prop/coral_prop_inflow.h"
#include"coral/prop/coral_prop_load.h"
#include<string>
#include<vector>

namespace coral
{
    struct hull_propeller_settings
    {
        double core = 0.1;                      // of the vortices behind the blades, over R
        int looks = 4;                          // per blade passage
        bool interaction = true, contraction = true;    // false: not given to the propeller, to see how much it is
        std::string save_wake, save_effective;
    };

    class hull_propeller : public load
    {
    public:
        // hull: below z = 0, where it is at the start, on the same body as the propeller, which must be in the model before it
        hull_propeller(const hull_potential &hull, prop_load &prop, double rho, const hull_propeller_settings&);

        std::string name() const override {return "hull_propeller " + prop_.name();}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        const hull_potential &hull() const {return hull_;}
        const hull_propeller_settings &settings() const {return s_;}
        const prop_load &prop() const {return prop_;}
        double deduction() const {return thrust_ > 0.0 ? drag_/thrust_ : 0.0;}
        double added(bool contraction) const {return contraction ? wc_ : wi_;}  // mean over the disc / U
        double change() const {return change_;}
        // of the last repetition, for another body in the same water (a rudder, io/coral_slipstream.h), in the axes of the mesh: the hull's sources in the stream and the
        // propeller's velocities, the part of them that answers to the propeller, the flow at the panels without them. Empty from a restart on until the end of the revolution
        const VecX &sources() const {return all_;}
        const VecX &answer() const {return sp_;}
        const std::vector<Vec3> &around() const {return around_;}
        const Mat3 &axes() const {return A_;}                   // of the propeller there, and its centre
        const Vec3 &centre() const {return o_;}

    private:
        static constexpr int nr = 11, na = 24;                  // points in the disc
        void step();                                            // after a step of the propeller
        void look(double turned);                               // adds the velocities now
        bool far(int i) const {return X_[i].norm() > 6.0*R_;}
        void solve();                                           // from the sum of the looks
        std::vector<Vec3> plane(const VecX &s) const;           // velocities of the hull's sources in the disc, (ux, ur, ut)
        static Vec3 point(int i, double R);
        static Vec3 polar(int i, const Vec3 &v);
        double mean(const std::vector<Vec3> &u) const;
        void write(const std::string &file, const std::string &what, const std::vector<Vec3> &u) const;
        void start_table();

        prop_load &prop_;
        double rho_, R_;
        hull_propeller_settings s_;
        hull_potential hull_;
        Mat3 A_ = Mat3::Identity();                             // axes of the propeller at the start, global; origin
        Vec3 o_ = Vec3::Zero();
        std::vector<Vec3> X_, Y_;                               // centroids and their mirror images in the axes of the propeller
        VecX su_;                                               // sources in the stream of 1 m/s along the shaft
        std::vector<Vec3> vu_;                                  // and their velocities on the hull
        VecX all_, sp_;
        std::vector<Vec3> around_;
        std::vector<double> in_;                                // part of a panel that is in the hub: no water on it
        std::vector<int> when_;                                 // steps of a revolution with a look
        long steps_ = 0;
        int seen_ = 0;
        std::vector<Vec3> sum_, sumd_;                          // velocities at the hull, image in the disc
        std::vector<double> ua_;                                // own velocity in the disc, r/R 0.1 to 3
        double sumT_ = 0.0;
        int nT_ = 0;
        std::vector<Vec3> old_, new_;                           // in the disc
        prop_inflow a_, b_;                                     // the same as fields
        bool any_ = false;
        Vec3 F_ = Vec3::Zero(), M_ = Vec3::Zero();              // on the ship, axes of the propeller, M about its centre
        double drag_ = 0.0, dragp_ = 0.0, thrust_ = 0.0, wi_ = 0.0, wc_ = 0.0, change_ = 0.0;
    };
}

#endif
