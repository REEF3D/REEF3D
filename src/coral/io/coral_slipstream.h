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
// Left out: the wake of the propeller is not moved by the rudder, does not roll up and has no friction (the water behind the blades and the hub is a little slower);
// images of the propeller in the plane; the change of the lift by the velocities that change along the chord but for what the two lines at 1/4 and 3/4 feel;
// scattering of sound by the rudder.
//
// Channels: <foil>_slip_u: mean velocity that the propeller adds along its shaft at the quarter-chord line [m/s]; _slip_radius: Rc/R in the middle of the foil;
// _slip_drag: force on the thickness along the shaft, downstream [N], it is in the foil's forces; _slip_back: velocity along the shaft from the foil at the
// propeller, mean over the circle 0.7 R [m/s].
// How good it is: io/README.md.

#ifndef CORAL_SLIPSTREAM_H_
#define CORAL_SLIPSTREAM_H_

#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_load.h"
#include"coral/prop/coral_prop_load.h"
#include<deque>
#include<string>
#include<vector>

namespace coral
{
    struct slipstream_settings
    {
        double thickness = 0.0;                 // of the foil, over the chord; 0: no sources, no force on them
        double core = 0.1;                      // of the vortices behind the blades, over R
        bool contraction = true, width = true;  // of the stream; false: it keeps its radius, it has no edge, to see how much they are
        bool one_way = false;                   // the propeller does not feel the foil
    };

    class slipstream : public load
    {
    public:
        // both must be in the model before it
        slipstream(lifting_system &foils, int surface, prop_load &prop, double rho, const slipstream_settings&);

        std::string name() const override {return "slipstream " + foils_.surface(k_).name;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override {}        // its forces are in those of the foil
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

    private:
        static constexpr int lines = 5;                         // along the chord: 0, 1/4, 1/2, 3/4, 1
        void place(const model&);                               // the points of the foil
        void contract();
        void edge(const model&, double t);
        void step();                                            // after a step of the propeller
        std::vector<Vec3> look(double turned) const;            // velocities at the points now
        void pass_on(const model&, double t, bool renew);       // renew: also the edge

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
    };
}

#endif
