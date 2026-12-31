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
// REEF3D::CORAL input of dynamic positioning (coral/control/coral_dp.h):
//
//   dp <name> body <b> [point <x y z>] [mass <m11> <m22> <m66> | hydro <hydro>] [damping <d11> <d22> <d66>]
//        [setpoint <x> <y> <psi> | track <file> | follow <body> <x y z> [heading <psi>]] [periods <surge> <sway> <yaw>] [zeta <0.8>] [integral <0.1>]
//        [waves <Tp> | no_filter] [wind <hull_wind> [<share>] | no_wind] [current <Ux> <Uy>] [reference <T>] [speed <m/s> <deg/s>]
//        [control_period <s>] [smooth <0.1>] [start <t>]
//        (the ship holds a place and a heading with the thrusters of the lines 'thruster <name> ...'; point: held and measured, default the
//        centre of gravity; mass: with the added mass of slow motion, about the point; hydro: the added mass of that database at its
//        lowest frequency (default: the hydro line of the body, if there is one); setpoint: global, psi in deg, default where she is;
//        track: a file of 't x y psi', linear in time; follow: a point of another body, above which the reference point is kept;
//        periods: of the controlled ship, 100 s each; waves: the peak period that the wave filter takes out, default that of the
//        waves of the file, without waves none; wind: the wind loads of that hull_wind line are fed forward (default the one of the body);
//        reference: a new set point is approached like an oscillator of this period (60 s), at most at speed (0.5 m/s, 0.5 deg/s);
//        smooth: weight against changes of the thrust; the hydro, hull_wind and body lines come before this one.
//        The hydro line of the ship wants ship_axes (she yaws; then without drift_damping, and hull_calm without munk, which only a file for dp_capability keeps):
//        a warning without.
//        Channels <name>_ex _ey _epsi (off the reference: ahead, to port, heading [deg]), _X _Y _N (asked for), _Xg _Yg _Ng (given), _missing (force
//        that the thrusters cannot give [N]), _P [W], _E [J], and per thruster <name>_<thruster>_T [N], _dir [deg])
//   thruster <dp> <name> <tunnel | azimuth | propeller> at <x y z> T_max <N> [T_min <N>] [axis <deg>] [rudder <deg>]
//        [forbidden <from> <to>] ... [P_max <W>] [lag <s>] [t_full <s>] [turn <deg/s>] [loss <s/m>] [D <m>] [fail <t>]
//        (tunnel: axis 90 deg, across the ship, both ways; azimuth: thrust in any direction but the forbidden ones (of the thrust on the
//        ship, anticlockwise from its x axis; the wash goes the other way); propeller: ahead T_max, astern T_min (0.6 T_max), with a rudder ahead within +- rudder;
//        lag 2 s, t_full: from zero to T_max, 8 s; turn 12 deg/s; loss: share of the thrust lost per m/s of ahead speed; D: thrust is lost when the propeller comes near
//        the surface of the waves; fail: lost from t on)
//   dp_capability <dp> [file <file>] [step <10>] [sea dnv | sea <file> | sea none] [factor <1>] [V_max <60>]
//        (how much wind the thrusters hold, by the balance of the mean loads: the hull_wind and hull_calm lines of the body and the mean wave
//        drift of its hydro line, all from one direction, in steps of 10 deg around the ship; sea: Hs, Tp and the current that go with
//        a wind speed, dnv: the environment of DNV-ST-0111 (Beaufort 0 to 11), or a file of 'V Hs Tp Uc'; factor: on the loads, for
//        what the thrust needs for the motions; written while the input is read to <dp>_capability.dat: direction from the bow to
//        port, wind speed held by all thrusters, Hs there, its DP number, wind speed held after the worst loss of one thruster, that thruster, its DP number)

#ifndef CORAL_INPUT_DP_H_
#define CORAL_INPUT_DP_H_

#include"coral/hydro/coral_waves.h"
#include"coral/io/coral_input_item.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<ostream>
#include<set>
#include<string>
#include<vector>

namespace coral
{
    class model;

    const std::set<std::string> &dp_keywords();
    // the item (dp or dp_capability; the thruster lines are found in items) into the model; field: the waves of the file, kin: the source of
    // the elevation (the same or the resolved fluid)
    void build_dp(model&, const input_item&, const std::vector<input_item> &items, std::shared_ptr<const wave_field> field,
                  std::shared_ptr<const wave_kinematics> kin, const std::string &dir, bool check_only, std::ostream &msg);

    // the balance of the mean loads for weather from one direction
    struct dp_sea {std::vector<double> V, Hs, Tp, Uc;};
    dp_sea dp_sea_dnv();
}

#endif
