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
// REEF3D::CORAL: keywords of propellers (coral/prop/) and of their sound (coral/acoustic/, coral_sound.h)
//
//   propeller <name> body <b | ground> file <geometry> hub <x y z> rps <n> [downstream <x y z>] [speed <m/s>] [wake_field <file>]
//        [wake_continuity <2>] [cavity <file> | cavitation <Pa> [smooth]] [thrust_deduction <t>] [nu <m^2/s>] [steps <120>] [panels <nc> <ns> <nh>] [kutta_edge]
//        [wake_length <revs> <far revs>] [turbulence <w> <length> [turbulence_seed <k>] [turbulence_waves <600>]]
//        [in_waves [hull_waves <file> | hull_length <L> | wave_factor <1>] [immersion <1.2>] [follow <0.2>]]
//        (a propeller at constant revolutions by an unsteady panel method, potential flow; geometry: file format in
//        coral/prop/coral_prop_geometry.h; hub: its centre; downstream -1 0 0: along the shaft, for a ship that goes to +x; the water
//        comes from the motion of the body and speed, that of the water along the shaft (0; a propeller in a tunnel: body ground);
//        wake_field: the flow behind the hull in the propeller plane as factors of that speed, coral/prop/coral_prop_inflow.h; ahead and
//        behind of the plane it changes as continuity asks for, over wake_continuity radii (0: it does not change);
//        cavity: a sheet cavity on the back of the blades, its length and thickness (or volume) over the angle of the blade, in this inflow, format in
//        coral/prop/coral_prop_cavity.h: it changes the flow, the forces and the sound; two more channels <name>_cavity [m^3] on all blades, _cavity_rate;
//        cavitation: a sheet cavity on either side of the blades that follows from the pressure, coral/prop/coral_prop_vapour.h; the static
//        pressure at the hub's centre minus that of vapour [Pa], for a ship 101325 + rho g depth - 1700 or so; also channels _cavity_area [m^2]
//        and _cavity_unsolved (steps without a full solution: their condition is between that on the blade and that on the surface of the
//        cavity); with both, last, _cavity_swept: mean over a revolution = part of the disc swept with a cavity. Its accuracy:
//        coral/prop/README.md, read it first;
//        smooth: no cavity where the layer on the blade is still laminar and attached, although the pressure is below that of vapour. A lower bound for
//        model propellers without roughness, often no cavity at all where the test has one; without it: an upper bound, 1.6 to 6.6 times the measured
//        area. Never the quieter one alone; not for a ship; needs panels 64 along the chord, with fewer the layer does not see the nose of the blade;
//        nu 1.19e-6: for the friction of the blades; steps: per revolution, whatever the time step of the run; panels 28 14 8: along
//        the chord on each side, along the span, on the hub between two blades; wake_length 3 6: revolutions with a row per step and
//        with 24 rows; kutta_edge, also in propeller_open_water: equal pressure at the trailing edge itself and not at the centres of the last panels: nearer to the result of many
//        panels with few; not with cavitation; turbulence: the inflow is shaken by frozen turbulence made of waves, coral/prop/coral_prop_turbulence.h; w: rms velocity of a
//        component [m/s], length: integral length [m], the user's, the same over the disc: the random part only, the mean is the wake_field.
//        Forces and sound are computed from it, up to a tenth of the steps per revolution times rps or what the panels carry: steps 240 or
//        more, 10 revolutions or more. What is between the tones: sound_broadband.dat, column turbulence_panels (coral_sound.h). Other
//        seeds: other turbulence of the same kind (default: 1 for the first propeller, 2 for the second);
//        in_waves: CORAL's waves (lines 'waves'; without them still water) at the propeller: their velocity, the static pressure that changes with the depth and the waves (for
//        cavitation <Pa>, that at the hub's centre at the start), a slipstream that follows the speed (follow: shapes of it at so much less and more of the speed, 0: it does not), and a stop
//        with a message when the centre comes closer to the surface than immersion times the radius. hull_waves: the waves that the ship makes herself at her stern, scattered and by her
//        motions, added to the incident ones, from a file of 'seakeeping ... database <..> hull_waves <file> <x y z> <R>' (coral/hydro/coral_hull_waves.h): made at this speed, at this size
//        of the ship, the place there is the hub here, the bow opposite to downstream; the ship stays where she is, 'speed' moves the water; the waves follow from her motion in this run.
//        hull_length (without such a file): what the hull leaves of waves from ahead at its stern, 0.2 l + 0.5,
//        l the wave length over L |cos(direction)|, 1 above 2.5 (Ueno, Tsukada and Tanizawa 2013, as in eq. 4 of the ITTC Specialist Committee on Manoeuvring in Waves); wave_factor: the same
//        factor for all waves. The height of the surface is that of the waves without the hull. With 'speed' the waves move with that water: a body that stays where it is meets
//        them at the encounter frequency, as with a seakeeping database at speed. Two more channels _immersion (centre over radius) _static [Pa] (at the centre, minus that at the start);
//        density: rho; channels <name>_thrust [N] _torque [N m] _KT _KQ (blades with friction) _J (mean speed through the disc
//        over n D) _side _up (forces across the shaft on the propeller, in its own axes: y = z x downstream) _blade1 (thrust of a blade)
//        _flux [m^3/s] (net source strength of the blades and the hub, 0 but for the size of the panels))
//   propeller_open_water <name> file <geometry> rps <n> J <from> <to> <number> | speed <m/s> thrust <N> [nu <..>] [panels <nc> <ns> <nh>] [kutta_edge] [save <file>]
//        [performance [trip <x/c>] [roughness <m>] [lift_loss]]
//        (KT, KQ and efficiency in uniform inflow, computed while the input is read; written to save (<name>_open_water.dat). speed and thrust: the revolutions and the
//        power for that thrust.
//        performance, here and in 'propeller': for thrust and power, the parts of a real fluid in coral/prop/coral_prop_viscous.cpp: a wake that becomes narrower, a vortex where the
//        flow leaves the nose of a section, friction by the boundary layers. A model: laminar where the layers are; trip 0: turbulent from the nose on, as on a ship; roughness: height
//        of the sand on her blades (ITTC 1978: 30e-6). lift_loss, with trip: the lift that the boundary layers take away, by a section in two dimensions per strip; a little better
//        for the B-series (3 % in thrust), worse for five modern propellers. How far to trust it: coral/prop/README.md)
//   slipstream <foil> <propeller> [thickness <t/c>] [core <0.1>] [no_contraction] [no_width] [one_way] [behind_hull [no_answer]] [blade_rate [<32>]]
//        (after the lines of both: a rudder behind the propeller, both solved in turn: the rudder in the mean velocities of the propeller over a blade passage, the
//        propeller in those of the rudder, coral/io/coral_slipstream.h. thickness: of the rudder, NACA four-digit sections: it slows the water at the propeller and feels
//        the falling pressure in the stream; without it neither. core: of the vortices behind the blades, over the radius. no_contraction, no_width, one_way: without the
//        contraction of the stream, without its edge, without the rudder's effect on the propeller: to see how much they are.
//        behind_hull: after the line hull_propeller of the propeller too: the rudder is in the wake_field of the ship, the hull answers to it: a force on the hull (on the body of the
//        propeller) and other water at the rudder; lift_plane at the top of the rudder; no_answer: the hull does not feel it. Four more channels <foil>_hull_side [N] _hull_along [N]
//        _hull_yaw [N m] _water [m/s]. blade_rate: also the force that fluctuates with the blades, from so many points along the chord, by thin sections: an upper bound; channel
//        <foil>_rate [N], and with 'acoustics' its sound, a source with the name of the foil. 24 steps per blade passage or more.
//        Channels <foil>_slip_u _slip_radius _slip_drag _slip_back; the forces of the foil and the propeller have the interaction in them. Accuracy: coral/io/README.md)
//   hull_propeller <propeller> hull <mesh> [at <x y z>] [scale <1>] [core <0.1>] [looks <4>] [no_interaction] [no_contraction] [save_wake <file>] [save_effective <file>]
//        (after the line of the propeller: the ship it is behind, a panel mesh below the water, .gdf .dat or .stl, moved by 'at' and scaled, where it is at the start and
//        z = 0 the water. Potential flow: the propeller draws on the hull (thrust deduction, added to the forces on the body: no thrust_deduction then), the hull changes
//        the water that comes to the propeller, and the propeller draws the sheared water of the wake_field together (nominal to effective wake), once per revolution.
//        no_interaction, no_contraction: the propeller does not get the one or the other. save_wake: the hull's potential wake, save_effective: the effective wake, both
//        as a file for wake_field. looks: positions of the blades in a blade passage. Channels <p>_hull_force [N] _hull_force_p (from the pressures) _t (thrust deduction)
//        _wake_interaction _wake_contraction _wake_change; method: coral/io/coral_hull_propeller.h, accuracy: coral/io/README.md. 8 n^2 bytes for n panels)
//   self_propulsion <propeller> resistance <N> | thrust <N>  [tow <N>] [thrust_deduction <t>] [turns <7>] [tolerance <0.001>] [runs <10>] [threads <1>] [save <file>]
//        (after the lines of the propeller and its hull_propeller, ahead of acoustics and slipstream: the revolutions at which thrust times (1 - thrust deduction) is resistance
//        minus tow, or at which the thrust is the given one. Found while the input is read, by runs of so many turns at the constant speed of the propeller's hub in calm water; the
//        propeller then starts with them, and its 'rps' is only the first guess. The time step of the run stays as given. resistance: of the hull without propeller, measured or
//        computed; not known to CORAL here. tow: a force that helps, as the friction deduction in a model test at the ship's point. thrust_deduction: a given one in the
//        balance in place of the computed one. threads: of these runs, 'threads' of the line time comes later. File (<propeller>_self_propulsion.dat): the runs, then n T Q KT KQ,
//        thrust deduction, effective wake fraction (thrust identity with the open water of this propeller), efficiencies, power; method: coral/io/coral_self_propulsion.h)
//   hull_pressure <propeller> hull <mesh> [at <x y z>] [scale <1>] [turns <n>] [harmonics <4>] [reach <r/R>] [deep] [save <name>]
//        (after the line of the propeller: the pressures that it makes on a hull, at the blade rate and its harmonics, from one blade passage at the end of so many turns after the
//        start, default one more than the slipstream is long (wake_length), when it is full: with fewer the force is wrong. The hull is as for hull_propeller, which may be there too; it reflects the pressures, the water plane z = 0 takes them away; deep: no water plane. reach: farther
//        panels do not get the propeller's own flow, to save time; default all. Nothing else in the run changes. Files <name>.dat and .vtk, name: <propeller>_hull_pressure;
//        method and columns: coral/io/coral_hull_pressure.h, accuracy: coral/io/README.md)
//   acoustics [c0 <1500>] [surface] [from <t>] [every <s>] [pref <1e-6>] [sampling <Hz>] [sidebands <T> [orders <3>]] [level_time]
//        (the sound of all propellers at the observers, Ffowcs Williams and Hawkings' thickness, loading and cavity noise in unbounded water;
//        surface: with the mirror image in a free surface at z = 0; from: of the tones, default two revolutions after the start; every: the
//        files also during the run; sampling: of the signals at the observers, default the steps of the propeller, at least 8 times the highest
//        frequency that these resolve; sidebands: a ship in waves with the encounter period T [s]: the tones beside the harmonics of the blade rate, so many orders to each side, in
//        sound_sidebands.dat (ten encounters or more after 'from'); level_time: the level over a revolution against time, sound_<observer>_level.dat;
//        files: coral_sound.h. The hull throws no sound back without acoustic_hull)
//   acoustic_hull <mesh> [at <x y z>] [scale <1>] [moving <body>]
//        (after the line acoustics: the tones of all propellers and rudders with what the hull of the ship throws back and keeps from passing; at the blade rate it raised the sound of
//        the KCS with a cavity by 9 dB, because it keeps the water surface away from the propeller. The mesh as for hull_propeller, where it is at t = 0, but round where the roots
//        of the blades pass it: the hub as the end of the boss, panels at equal angles about the shaft; with 'surface' the part below the water, else a closed body; moving: it goes on
//        with the velocity that the body has in the input, as the observers, which must go with it. Rigid; the harmonics of the blade rate that the steps resolve, no broadband sound.
//        12 panels per wave length, and panels near the propeller not larger than the distance to it.
//        Files sound_hull.dat, sound_hull_directivity.dat; all others stay without the hull. Method: coral/acoustic/coral_acoustic_scatter.h, accuracy: coral/acoustic/README.md.
//        32 n^2 bytes for n panels)
//   acoustic_permeable <name> propeller <P> [radius <1.4>] [from <x>] [to <1>] [caps <4>] [spacing <0.1>] [core <0.1>] [points <n>]
//        (after the lines acoustics and propeller: a closed cylinder around the propeller, for a check of the sound of the blades and for what
//        that leaves out, the quadrupoles around them, and in a wake field also errors of the model: coral/prop/README.md. Lengths over the
//        radius of the propeller, from and to along downstream from the hub's centre, from: 0.3 (or two spacings) ahead of the hub. Observers
//        must be outside. It is in no sum; files: coral_sound.h. About 1 GB of memory)
//   acoustic_broadband <propeller> turbulence <w> <length> | turbulence file <name> | trailing_edge [trip <x/c>] | cavitation [thruster] [from <Hz>] |
//                      tip_vortex [pressure <Pa>] [inception <sigma_n>]   and each: [to <20000>]
//        (after the lines acoustics and propeller: a model of the sound that the solver does not resolve, as mean squares per third octave beside and with
//        the resolved tones, no signal in time. turbulence: the leading edges in the turbulence of the inflow, Amiet's theory; w: rms velocity of
//        one component [m/s], length: integral length along the flow [m], both at the propeller, the user's: no part of CORAL computes them. Only
//        the random part of the inflow: its mean over the circumference and around it is the wake_field, whose sound is in the tones; file: lines
//        r/R w length; to: highest frequency [Hz]. The power goes with w^2, so its error is that of w first of all.
//        trailing_edge: the turbulence of the blades' own boundary layers at their trailing edges, for propellers without cavitation above about 1 kHz;
//        the layers from the pressure of the panels and 'nu', turbulent where they become it by themselves or from this part of the chord on (trip:
//        roughness on a model; 0 to 0.9).
//        cavitation: EMPIRICAL, Brown's formula, a level through measurements, for the part of the disc that the blades sweep with a sheet
//        cavity: the propeller needs 'cavity' or 'cavitation'. 163 + 10 log(Z D^4 n^3/f^2 a), below 10 kHz, from 50 rps on; thruster: 133 + 10
//        log(Z D^4 n^3/f a), ducted thrusters above 10 kHz, an upper limit; from: another lowest frequency [Hz], to its third octave.
//        tip_vortex: EMPIRICAL, Bosschers' hump of the cavity in the vortices from the tips, at low frequencies, from their circulation in the flow without
//        sheets (with 'cavitation' or 'cavity' a second flow is computed beside the first one); pressure: static
//        one at the shaft minus that of vapour, only if the line of the propeller has no 'cavitation <Pa>'; inception: the sigma_n (over rho/2 n^2 D^2)
//        at which the vortex of this propeller begins at this loading, from a test; else its core is that of other propellers ('nu'). Its two
//        constants are fitted to one propeller; behind wake screens and at sea 4 dB off (rms), the growth with the cavity not confirmed. In the total only the larger one of cavitation and tip_vortex.
//        One line per mechanism. Accuracy and limits: coral/acoustic/README.md; files: coral_sound.h)
//   acoustic_observer <name> <x y z> [moving <body>]
//        (global at t = 0; it stays there, or goes on with the velocity that the body has in the input)
//   acoustic_arc <name> <x y z> radius <R> plane <xy | xz | yz> [n <36>] [moving <body>]
//        (n observers on a circle around the point for the directivity of the tones, sound_directivity.dat; the angle goes from the first axis to
//        the second one)

#ifndef CORAL_INPUT_PROP_H_
#define CORAL_INPUT_PROP_H_

#include"coral/io/coral_input_item.h"
#include"coral/io/coral_sound.h"
#include<memory>
#include<ostream>
#include<set>
#include<string>

namespace coral
{
    class model;
    class wave_field;

    const std::set<std::string> &prop_keywords();
    // the item into the model or the sound output (made by the first line that needs it); check_only: read, not computed
    void build_prop(model&, std::shared_ptr<sound_output>&, const input_item&, double rho, const std::string &dir, bool check_only, std::ostream &out, std::shared_ptr<const wave_field> waves=nullptr);
    // after all lines: what the sound needs
    void finish_prop(model&, std::shared_ptr<sound_output>&, std::ostream &out);
}

#endif
