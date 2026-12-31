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
// REEF3D::CORAL: a rudder (a foil of the nonlinear lifting line, coral/aero) in the slipstream of a propeller (panel method, coral/prop), and what it does
// to the propeller. Both are solved in turn, step by step in time, until they agree. Nothing in it is fitted to a measurement.
//
// Propeller to rudder. After each step the propeller's velocities are taken on five lines along the rudder (leading edge to trailing edge) in every element, and
// averaged over the last blade passage. The rudder feels this mean only: the blade rate is far beyond what a lifting line with lagged circulation can follow
// (omega c/(2 V) about 10, it is good to 0.4). So its mean force is computed, not the part that fluctuates with the blades. The vortices behind the blades have
// a core ('core', over the radius R).
//   The wake of the panel method keeps its radius. The real one contracts: the mean velocities at the distance x behind the propeller are taken at r R/Rc(x)
// instead of r, those around the shaft times R/Rc (their moment about the shaft stays). Rc from continuity, for the water that passes the tips:
//        pi Rc^2 U(x) = pi R^2 U(x) + int_0^x 2 pi R u_r(R) dx,   U(x): mean velocity over the circle R, u_r(R): mean one outwards on it
//   The edge of the stream: a round stream from the propeller on with the radius Rc and the mean speed U in the middle of the rudder, coral/aero/coral_stream_edge.h.
// It takes off much of the lift that the speed alone would give: 30 % at U/V 1.7 for a rudder with a chord of 1.9 Rc. Elements half in it: half the difference in speed.
//   The stream speeds up along the rudder, so the pressure falls: a force on its thickness (Lagally), F = - rho sum m u, m the sources of the thickness,
// u the propeller's velocity there. Thickness: that of the NACA four-digit sections, closed at the trailing edge.
//
// Rudder to propeller. The velocities of its horseshoe vortices and of the sources of its thickness come to the water at the blades and the hub, with their images
// in the plane of the foils (lift_plane). They rise to their strength over the first revolution. The blades turn through them, so the propeller's forces and
// its sound at the blade rate have them. Sources: d(U t)/dx per length, U the flow along the chord with the propeller's, t the thickness; their sum is 0.
//
// Behind a ship ('behind_hull', with hull_propeller for the same propeller, coral_hull_propeller.h). The mesh of the hull is where it is at the start; once per revolution:
//   the water at the rudder is that of the wake_field, which goes on along the shaft as continuity asks for and is drawn together with the stream (at r, that of r R/Rc), with what the
//     contraction makes of its shear there (coral_prop_effective.h, with the velocities of the propeller and the hull at the rudder), the velocities of the hull's sources
//     that answer to the propeller, and the propeller's image in the water plane. The jump at the edge of the stream is what the propeller adds, as without a ship
//   the hull answers to the rudder: its sources that keep the rudder's velocities out of it. Their velocities come back to the rudder; the force on the hull (Lagally):
//     F = - rho sum A [(s + s_r) v_r + s_r v], s the sources before and s_r these, v_r the velocities of the rudder, v those of the water and the propeller.
//     It goes to the body of the propeller. In water without shear and propeller the sum of the side forces is rho U times the integral of the circulation, whatever the
//     hull: what the rudder loses in the slower water behind the ship acts on the hull
//   The hub of the propeller is left out of what the rudder feels, as in hull_propeller: the ship's boss is there. A rudder with its leading edge at the end of the hub would also feel
//     single flat panels, and these the sources of its thickness: at full scale with 28 x 14 panels it grew without limit.
//   The plane of the images (lift_plane) belongs at the top of the rudder: the hull above it, closer than its panels are large. Then the panels feel a rudder without an upper end.
//   Left out: friction on the hull, the flow across the ship when it drifts, the hull's answer to the rudder at the propeller.
// The force at the blade rate ('blade_rate'): strips by thin sections in the velocities of the propeller at that time, all along the chord, coral/aero/coral_gust_lift.h; its mean over the
//   last blade passage taken off. For the sound (coral_sound.h) and the channel _rate; the ship and the propeller do not feel it. The strips do not feel each other: good as long
//   as the waves behind the blades are short against the span. The thickness is left out: an upper bound.
//
// Left out: the wake of the propeller is not moved by the rudder, does not roll up and has no friction (the water behind the blades and the hub is a little slower);
// images of the propeller in the plane; the change of the lift by the velocities that change along the chord but for what the two lines at 1/4 and 3/4 feel;
// scattering of sound by the rudder.
//
// Channels: <foil>_slip_u: mean velocity that the propeller adds along its shaft at the quarter-chord line [m/s]; _slip_radius: Rc/R in the middle of the foil;
// _slip_drag: force on the thickness along the shaft, downstream [N], it is in the foil's forces; _slip_back: velocity along the shaft from the foil at the
// propeller, mean over the circle 0.7 R [m/s].
// With behind_hull: _hull_side, _hull_along: force of the rudder on the hull across the shaft (z x downstream) and downstream [N]; _hull_yaw: its moment about the vertical through the
// propeller [N m]; _water: speed of the water along the shaft without the propeller's, mean over the rudder [m/s]. With blade_rate: _rate: force across the shaft on the
// rudder without its mean [N].
// How good it is: io/README.md.

#ifndef CORAL_SLIPSTREAM_H_
#define CORAL_SLIPSTREAM_H_

#include"coral/aero/coral_gust_lift.h"
#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_load.h"
#include"coral/prop/coral_prop_load.h"
#include<deque>
#include<functional>
#include<string>
#include<vector>

namespace coral
{
    class hull_propeller;

    struct slipstream_settings
    {
        double thickness = 0.0;                 // of the foil, over the chord; 0: no sources, no force on them
        double core = 0.1;                      // of the vortices behind the blades, over R
        bool contraction = true, width = true;  // of the stream; false: it keeps its radius, it has no edge, to see how much they are
        bool one_way = false;                   // the propeller does not feel the foil
        bool answer = true;                     // false: the hull does not feel the foil, to see how much it is
        int rate = 0;                           // points along the chord for the force at the blade rate; 0: without
    };

    class slipstream : public load
    {
    public:
        // both must be in the model before it, and the hull of the propeller if the foil is behind it too
        slipstream(lifting_system &foils, int surface, prop_load &prop, double rho, const slipstream_settings&, const hull_propeller *hull=nullptr);

        std::string name() const override {return "slipstream " + foils_.surface(k_).name;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override;          // on the hull; the others are in the forces of the foil
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        double radius(double x) const;                          // Rc/R at x behind the propeller's centre [m]
        Vec3 stream(const Vec3 &X, double turned=0.0) const;    // velocity of the contracted stream, in the axes of the propeller, at the present step
        Vec3 from_foil(const Vec3 &x) const;                    // velocity of the foil at a point, global, without the rise at the start
        double speed(double x) const;                           // mean speed along the shaft over the circle Rc at x [m/s]
        const slipstream_effect &effect() const {return jet_;}
        struct source {Vec3 x; double m;};                      // [m^3/s]
        const std::vector<source> &sources() const {return src_;}
        std::string foil() const {return foils_.surface(k_).name;}
        prop_load &prop() const {return prop_;}
        const Vec3 &on_hull() const {return Fh_;}               // axes of the propeller
        const std::vector<Vec3> &points() const {return X_;}    // five along the chord of each element, axes of the propeller
        const std::vector<Vec3> &from_ship() const {return wake_;}      // what the wake_field adds there [m/s]
        bool has_rate() const {return s_.rate > 0;}
        // called after every step of the propeller with its time: the strips' forces on the water at the blade rate as points (V 0), global
        std::function<void(double t, const std::vector<prop_volume>&)> listener;

    private:
        static constexpr int lines = 5;                         // along the chord: 0, 1/4, 1/2, 3/4, 1
        void place(const model&);                               // the points of the foil
        void contract();
        void edge(const model&, double t);
        void step();                                            // after a step of the propeller
        std::vector<Vec3> look(double turned) const;            // velocities at the points now
        void pass_on(const model&, double t, bool renew);       // renew: also the edge
        Mat3 turn() const;                                      // axes of the propeller now, global
        Vec3 wake(const Vec3 &X) const;                         // of the wake_field over that far ahead, axes of the propeller
        void water();                                           // what the ship makes of the water at the foil
        void answer();                                          // the hull and the foil
        void rate();

        lifting_system &foils_;
        int k_, i0_ = 0, n_ = 0;                                // surface, its first element, elements
        prop_load &prop_;
        double rho_, R_;
        slipstream_settings s_;
        int every_ = 1, count_ = 1;                             // steps between two looks, looks per mean
        long steps_ = 0, turns_ = 0;
        std::vector<Vec3> X_, x_, along_;                       // the points in the axes of the propeller, the same global; chord direction downstream, global
        std::vector<double> c_, w_;                             // chord and width of the elements
        std::deque<std::vector<Vec3>> past_;
        std::vector<Vec3> node_;                                // ends of the elements on the middle of the chord, in the axes of the propeller
        std::vector<double> rx_, rc_, ru_;                      // Rc/R and the mean velocity added
        slipstream_effect jet_;
        std::vector<lifting_system::result::vortex> v_;
        std::vector<double> g_;
        std::vector<source> src_;
        double plane_ = 0.0, u_ = 0.0, drag_ = 0.0;
        // behind a ship: velocities at the points, axes of the propeller: of the wake (slower water, no potential), of the hull and the image, of the hull's answer
        const hull_propeller *h_;
        std::vector<Vec3> wake_, near_, back_;
        Vec3 Fh_ = Vec3::Zero(), Mh_ = Vec3::Zero();            // on the hull, M about the propeller's centre
        // the force at the blade rate
        gust_lift gust_;
        std::vector<double> along_u_;                           // mean speed along the chord, per element
        std::deque<std::vector<double>> lift_;                  // of the last blade passage
        double rate_ = 0.0;
    };
}

#endif
