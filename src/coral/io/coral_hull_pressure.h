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
// REEF3D::CORAL: the pressures that a turning propeller (prop/coral_prop_load.h) makes on a hull near it, at the blade rate and its harmonics ("pressure pulses").
//
// The potential of the blades (thickness, load, wakes, and a cavity if there is one) at the panels of the hull through one blade passage, the one that ends with the given
// number of revolutions, and from it the harmonics h of the blade rate. For each of them dipoles on the hull that let no water through it
// (panel/coral_panel_hull_dipoles.h). On the water plane z = 0 the potential is 0: a propeller is much faster than waves of the size of a ship. Pressure:
//   p = - rho (d/dt + V0 grad) phi,   phi: of propeller, hull and their images; V0: the flow about the hull without propeller, as a potential flow
// Linear: the products of the propeller's own velocities are left out, as in the sound of the blades. Water that does not give way: right
// near the propeller, where the distance is small against the wave length of the sound (8 Hz: 187 m), not along a whole ship. A hull that does not move or shake. No boundary
// layer (its effect is on the small term with V0).
// The slipstream: the changes of its strength fade over its last computed revolution (prop_bem::faded), and it must be full, which takes a revolution more than it is long. A slipstream
// that ends at once, or begins to fill, is a false force on the water, larger than the changing one of the blades: near the propeller it does not show, in the force on a long hull it did.
// 'deep': no water plane, the hull is a closed body in water without end (a plate, a wall), with sources on it (panel/coral_panel_hull_potential.h).
// The panels in the hub of the propeller (the end of the boss) get no pressure. Those of the boss that lie on the hub of the propeller's model, which goes on upstream, see the
// propeller's flow as it is one of its hub panels farther out, and none of it through them: on the hub itself it is that of one flat panel, 30 times as large.
// 'reach': panels farther than so many radii do not get the propeller's flow, only that of the other panels, to save time on a long ship: the pressures near the propeller stay, the
// force does not.
//
// File: per panel its centroid, normal, area; per harmonic the amplitude and phase, p = amplitude cos(2 pi f t + phase), t as in the sound (coral_sound.h), and
// the amplitude that the propeller alone would have there in water without end: their ratio is the "solid boundary factor", 2 at a large flat plate. In the head: the largest
// amplitude, the force on the hull, and the largest amplitude outside the radius of the propeller: the largest one of all is often on the end of the boss next to the roots of
// the blades, where it is that of the size of the panels. The same as .vtk for ParaView. Harmonics with at least 10 steps of the propeller per period.
// How good it is: io/README.md.

#ifndef CORAL_HULL_PRESSURE_H_
#define CORAL_HULL_PRESSURE_H_

#include"coral/core/coral_load.h"
#include"coral/io/coral_hull_place.h"
#include"coral/panel/coral_panel_hull_dipoles.h"
#include<complex>
#include<iostream>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct hull_pressure_settings
    {
        int turns = 0;                          // the last blade passage of so many revolutions; 0: one more than the wake is long (wake_length), when it is full
        int harmonics = 4;                      // at most
        double reach = 1.0e9;                   // over the radius of the propeller
        bool deep = false;
        std::string file;                       // without its ending; empty: none
    };

    class hull_pressure : public load
    {
    public:
        // hull: below z = 0, where it is at the start, on the same body as the propeller, which must be in the model before it
        hull_pressure(const panel_mesh &hull, prop_load &prop, double rho, const hull_pressure_settings&);

        std::string name() const override {return "hull_pressure " + prop_.name();}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override {}        // seen, not added: a ship does not follow the blade rate
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        using cd = std::complex<double>;                        // p(t) = Re(P exp(i 2 pi f t))
        const hull_potential &hull() const {return hull_;}
        bool done() const {return done_;}
        int harmonics() const {return nh_;}
        cd pressure(int h, int panel) const {return p_[h-1][panel];}    // h from 1
        cd free(int h, int panel) const {return q_[h-1][panel];}        // of the propeller alone in water without end
        Eigen::Vector3cd force(int h) const;                            // on the hull, global

    private:
        void step();
        void off_the_hub();
        void look();
        void solve();
        void write() const;
        bool early() const {return s_.turns < prop_.flow().settled() - 1e-9;}

        prop_load &prop_;
        double rho_;
        hull_pressure_settings s_;
        int nh_, passage_, every_;                              // steps
        hull_potential hull_;                                   // the flow of the water about the hull; deep: the pulses too
        std::unique_ptr<const hull_dipoles> fast_;              // the pulses, not deep
        hull_place at_;
        std::vector<Vec3> V0_;                                  // global
        Vec3 stream_ = Vec3::Zero();                            // of the water relative to the hull, far away
        std::vector<double> out_;                               // > 0: panel on or in the hub of the propeller's model, factor of its radius for a look outside it
        std::vector<int> near_;                                 // panels that feel the propeller
        long steps_ = 0;
        std::vector<double> sum_;                               // per harmonic, near panel: potential and velocity, of the propeller and of its image, cos and sin
        bool done_ = false;
        std::vector<std::vector<cd>> p_, q_;
        std::ostream *msg_ = &std::cout;
    };
}

#endif
