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
// REEF3D::CORAL: keywords of helicopters that land on a deck (coral/heli/)
//
//   heli_rotor <name> body <b> hub <x y z> R <R> blades <n> chord <c> rpm <rpm> [twist <deg>] [axis <x y z>] [forward <x y z>]
//        [mass <kg>] [lift_slope <5.73>] [cd0 <0.01>] [tip_loss <0.97>] [hub_k <N m/rad>] [fe <m^2>]
//        [deck <body> <x y z> size <L> <W> [normal <x y z>] [along <x y z>]] [wake <air_wake>]
//        [flap_hinge <m> flap_inertia <kg m^2> [flap_moment <kg m>] [blade_mass <kg>] [flap_spring <N m/rad>]]
//        (the main rotor of a helicopter, body b, close above a deck: thrust by the blade element theory with a dynamic induced
//        velocity, the ground effect of a deck that moves and ends, and the jet of the rotor as a load on the body of the deck;
//        twist: over the radius, negative: washout; axis 0 0 1: the shaft; forward 1 0 0; mass: all-up mass that the thrust
//        holds at the start (default the body's); hub_k: hub moment per tilt of the tip-path plane; fe: drag area of the
//        fuselage in the wind; deck: its centre, length along (1 0 0) and width, normal (0 0 1), rho_air, wind ...
//        channels <name>_T _vi _kG (factor of the induced velocity through the disc) _P _theta _fwd _left [deg], with a deck _z (hub
//        above it) _over_deck (part of the disc) _jet (force of the jet on the deck) _on_deck (part of the jet) _jet_x _jet_y (centre
//        of that force from the deck's centre) _outwash (largest mean velocity along the deck), with a wake _wake_ahead _wake_left _wake_up (its
//        mean over the disc [m/s]) _wake_tilt_fwd _wake_tilt_left [deg]; coral/heli/coral_heli_rotor.h;
//        flap_hinge, its distance from the shaft, and flap_inertia, about it: each blade by itself, flapping, through the wind and the wake; first
//        moment about the hinge and mass, default a uniform blade; hub_k then comes from them; channels _coning _disc_fwd _disc_left
//        (tilt of the tip-path plane) _blade1 (flap angle of the first blade) [deg] _M_right _M_down (hub moment, to the right side down
//        and nose down) _alpha (largest angle of attack beyond half the radius [deg]); coral/heli/coral_heli_blades.h)
//   air_wake <name> body <ship> file <file> at <x y z> [along <x y z>] [up <x y z>] U <m/s> [start <s>] [taper <m>]
//        (the difference between the wind around the ship and the undisturbed wind, from a resolved flow, carried along by the
//        ship; at: the zero point of the file's grid, along (1 0 0), up (0 0 1): its directions; U: the wind speed at the height that
//        the file is scaled with; start: seconds into the record, which repeats; taper: it fades out over the outer 2 m of the grid;
//        a heli_rotor with 'wake <name>' behind this line is in it; format: coral/wind/coral_air_wake.h)
//   oleo <name> a <body> <x y z> b <body> <x y z> F0 <N> gas <m> stroke <m> C <N s^2/m^2> [C_rebound <..>] [n <1.1>]
//        [friction <N>] [k_stop <N/m>] [L0 <m>]
//        (oleo-pneumatic strut: preload F0, height of the gas column (its volume over the pneumatic area), orifice C s'^2; the
//        axle b on a prismatic joint of the fuselage a; channels <name>_s _F; coral/heli/coral_oleo.h)
//   deck_pilot <name> rotor <rotor> foot <x y z> spot <x y z> wheels <contact 1> [<contact 2> ..] [hover <5>] [sink <1>]
//        [approach <t0> <T>] [go <t>] [quiet <roll deg> <pitch deg> <speed m/s> <time s>] [flat_pitch <deg>] [dump <s>] [level <1>]
//        [w_z <0.9>] [w_h <0.6>]
//        (flies the helicopter to above the spot, waits there until go and until the deck has been quiet for a time, sinks at
//        sink m/s and lowers the collective when the wheels carry load; level 1: he holds the fuselage level with the deck by the
//        stick until the wheels carry the weight, else he takes the stick to neutral at the first contact; foot: the point of the helicopter that lands on the
//        spot; the rotor (with a deck) and the contacts come before it in the file; channels <name>_phase (0 approach, 1 hover,
//        2 descent, 3 on the deck) _height _closing (foot to the deck) _ahead _port (foot from the spot) _wheels (their load)
//        _deck_roll _deck_pitch [deg] _deck_speed _quiet (seconds); coral/heli/coral_deck_pilot.h)

#ifndef CORAL_INPUT_HELI_H_
#define CORAL_INPUT_HELI_H_

#include"coral/io/coral_input_item.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<set>
#include<string>

namespace coral
{
    class model;

    const std::set<std::string> &heli_keywords();
    // the item (one of heli_keywords) into the model
    // dir: the folder of the input, for the files it names
    void build_heli(model&, const input_item&, std::shared_ptr<const wind_inflow> wind, double rho_air, const std::string &dir=".");
}

#endif
