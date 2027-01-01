# CORAL: io/

Input and output.

## Content

* `coral_input.h/.cpp`: the CORAL input file (keywords documented in the header): bodies, joints, waves, hydrodynamic databases (CORAL format or WAMIT), PTOs (in joints or between two points, hydraulic, generator, `tune`, `schedule`, `user`, `mpc`), prescribed joint motion (`drive` sine or table) and force (`jforce`), wheels on board (`flywheel`), springs, contacts (`contact`), winches (`winch`), mass transfer (`transfer`), fluid bodies of REEF3D (`fluid_body` two-way or `one_way`, `fluid_member`, `fluid_kinematics`, `fluid_coupling` with `origin` and `record`), linear 6x6 elements, quasi-static and dynamic mooring lines, a ship at her berth (`hawser`, `fender`, `hull_flow`, `passing_ship`, `flow_wall`), Morison members, time and output settings; the wind inflow (`rho_air`, `wind steady|file|iec|event|turbulence|turbsim`, `wind_probe`); wind turbine rotors (`rotor`); errors name the line
  and the structure: shells and plates (`shell`) and shells on the water (`fluid_sheet`), cross-sections (`section`, tube or properties), beam members (`member`), superelements (`superelement`), elastic solids (`solid`), solids that crack and break and the bodies that strike them (`breaking_solid`), the water on both, with the flooding through holes (`solid_water`), point masses (on the body or at a point), soil profiles and pile springs (`soil`, `soil_layer`, `pile`), Morison loads on frame and superelement members (`morison ... member`), strip theory with nonlinear hydrostatics for floaters (`strip_member`), point forces (`force`, ending at `until`), full 6x6 foundation matrices (`linear6 ... K`), static equilibrium (`static`), linear analysis (`modes`), structural modes as generalized coordinates (`modal`) and the generalized modes of the panel solver (`hydro ... mode`, `seakeeping ... mode`), of `fk` and of the slamming of the hull's sections (`hull_slam`), VTP output (`output vtp`)
* `coral_input_dp.h/.cpp`: the keywords of dynamic positioning (`dp`, `thruster`, `dp_capability`; documented in the header)
* `coral_input_heli.h/.cpp`: the keywords of a helicopter that lands on a deck (`heli_rotor`, `oleo`, `deck_pilot`; documented in the header)
* `coral_input_prop.h/.cpp`: the keywords of propellers and their sound (`propeller`, `propeller_open_water` (also the revolutions and the power for a given speed and thrust), `acoustics`, `acoustic_permeable`, `acoustic_broadband`, `acoustic_observer`, `acoustic_arc`, `acoustic_hull`, `slipstream`, `hull_propeller`, `self_propulsion`, `hull_pressure`; documented in the header); `coral_sound.h/.cpp`: the panels of the propellers (`prop/`) and the permeable surfaces around them into the sound kernel (`acoustic/`), with a cavity, given (`propeller ... cavity`) or computed (`cavitation`), as sources and, beside it, as volumes; in turbulence (`propeller ... turbulence`) what the signal has between the tones, as a column of `sound_broadband.dat`; its files `sound_<observer>.dat`, `sound_tones.dat`, `sound_directivity.dat` for observers on arcs and, for each permeable surface on its own, `sound_permeable.dat`; the strips of the blades into the models of broadband sound (turbulence; trailing edges, with the boundary layers of `prop/`; sheet cavitation, empirical), `sound_broadband.dat` and `sound_broadband_density.dat`, with the sum of tones and broadband
* `coral_slipstream.h/.cpp`: a rudder in the slipstream of a propeller, both ways (keyword `slipstream`; method in the header, numbers below)
* `coral_hull_propeller.h/.cpp`: a propeller behind its ship, both ways: effective wake and thrust deduction in potential flow (keyword `hull_propeller`; method in the header, numbers below); `coral_hull_place.h/.cpp`: where the panels of a hull are from a propeller, which are in its hub, none in its disc
* `coral_self_propulsion.h/.cpp`: the revolutions at which the thrust carries the ship (keyword `self_propulsion`; method in the header, numbers below)
* `coral_hull_pressure.h/.cpp`: the pressures of a turning propeller on a hull, blade rate and harmonics (keyword `hull_pressure`; method in the header, numbers below)
* `coral_input_plan.h/.cpp`: the keywords of linear waves at breakwaters and in harbours (`section_waves`, `plan_waves`; documented in the header)
* `coral_input_farm.h/.cpp`: the keywords of fish farms and other aquaculture structures (nets, ropes, fabric, collars, frame moorings, longlines, ...; documented in the header); `coral_input_expand.cpp`: those that stand for many lines written out in the others (`CORAL <file> expand` prints them); `coral_input_farm_check.cpp`: every word and number of these lines checked before anything is built (unknown words, missing, wrong-signed or non-finite values, keys given twice); `coral_input_item.h`: one input line
* `coral_coupling.h/.cpp`: the coupling of a CORAL case with a resolved fluid without REEF3D headers or MPI (`coral_reef3d` is a thin wrapper around it): the mapping of the 6DOF bodies to `fluid_body` and `fluid_member` loads, the fluid frame (`origin`), the kinematics points and samples, the one-way step (CORAL trails the fluid to the time of its last loads), the two-way advance with the predictor and the stage poses; every input from the fluid can go into a binary journal (`record`), and `coupling::replay` runs the same CORAL case, or a changed one with the same fluid points, from the journal alone (`CORAL coral.txt replay <journal>`)
  shells on the water: `sheet_start`, `sheet_begin`, `sheet_pass`, `sheet_accept`, one CORAL step per fluid step, repeated with it (not in the journal)
* `coral_output.h/.cpp`: time series of the bodies and of the output channels of all loads (`only`: prefixes or `*`/`?` patterns; with `excitation fluid` in the time of the fluid, CORAL's time minus the common lag); `channel_statistics`: per channel the mean, std, min and max and their times over the run, sampled every step, angles unwrapped, kept in checkpoints (`statistics <file>`)
* `coral_cable_fatigue.h/.cpp`: fatigue of cables, risers and umbilicals (dynamic mooring lines) from tension and curvature (`cable_fatigue <line> <component> kT kC log_a m`): the stress at points around the cross-section at every node, rain flow at every step, Miner's sum; waves, floater motion and vortex-induced vibration in one signal; with `kM` the stress of the armour's friction moment (stick and slip, `mooring/coral_mooring_armour.cpp`) beside that of the curvature; a table per run (`cable_fatigue_output`), kept in checkpoints
* `coral_runner.h/.cpp`: a case advanced from outside piece by piece, with its state saved and set back
* `coral_live.h/.cpp`: the model beside measurements (`CORAL <input> live <measurements|->`): unknowns such as the current or the
  marine growth of a net estimated from measured channels by an extended Kalman filter with a copy of the model per unknown
* `coral_fmu_export.h/.cpp`: a case as an FMU for co-simulation, FMI 2.0 (`CORAL <input> fmu <name.fmu>`)
* `coral_vtp.h/.cpp`: the structure for ParaView: bodies as vertices, shells as polygons (displacement, von Mises stress, membrane forces, moments, water pressure), beam elements, superelement elements (recovered nodes) and mooring lines as lines, nets and ropes with their tension, fabric as triangles
* `coral_shape.h/.cpp`: the shape of the structure as a triangle surface at the current state (REEF3D's LAGOON store, `P 18`): the members of the loads as closed tubes (the strips of a member joined), beam sections without a diameter with that of a rotor's tower or of a thin-walled tube of their stiffness, the rotors' blades as their planform through the aerodynamic stations (twist, pitch, torsion), hub and nacelle; the part of each triangle and the body of each point; `body_motion_output`: the bodies with a surface of their own (`shape <body> stl ...`) as rigid bodies, the mesh once and the motion per output, in the time of the fluid (an output written once CORAL is the lag past it, interpolated between steps)
* `coral_modes_out.h/.cpp`: `modes.dat` (frequency, period, damping and the split of the modal kinetic energy over the six global directions, so fore-aft, side-side and torsion modes can be told apart) and `mode_shapes.dat` (per mode a comment line with the frequency and the modal mass, then the bodies' positions and shape; read back by `modal ... file` and `hydro ... mode <body> shapes`)

## Words the reader does not know (coral 234)

A word on a line that the reader does not ask for ends the run with the line and the word, instead of being passed over:

    CORAL input, line 1 (seakeeping): 'dept' is not known here (misspelt, not in this version of CORAL, or without effect with the
    other words of the line)

The reader keeps, per line, the keys it looked up and the words it read as values (`input_item::asked`, `taken`, coral_input_item.h); what is left over and is not a
number is refused (`finish`), at the end of the reading and, on `seakeeping`, `resistance` and `hydro ... panel`, before the flow is solved.
A new option needs nothing but its `it.has("...")`; on those three lines, an option asked for only after the solution goes into the list of the
`it.finish(...)` before it. Numbers too many are still passed over.

Why: three runs with `depth` on a CORAL built before `depth` gave deep water without a word (2026-12-24).

Tried in check mode (`CORAL <file> check`) on 5148 input files of the ship validation and 44 of `Regression/cases`: none refused without cause.
Refused: options of trial versions or taken out since (`side_width`, `near_gp_max`, `fs_raise`, `m_order`, `counter`), six files with a number in the wrong
form, one `pos` on a body (it is `cog`), and `Regression/cases/fnpf_3d_coral_line`: its `excitation fluid line 48 7 90` is of a patch
(Floating Bridge/0001) that is not in this branch, so the case ran with one point instead of seven. `verbose` on `seakeeping`, the default and never
read, is accepted. Unit test: `coral_io_test`, "unknown words on a known line".

Since the merge of hans_dev (2026-12-26) the check covers the lines of the fish farms, helicopters and harbours too. The farm lines that stand
for many others (`collar`, `mooring_grid`, `longline`, ...) are checked in `expand_farm`, what they write where it is read; a `seaweed` line
passes its words on, a wrong one is reported for the line `fronds` with the number of the `seaweed` line. The 55 inputs of
`Regression/cases` read as on hans_dev, `fnpf_3d_coral_line` now with its seven points. `coral_operations_test` had `pos` instead of `cog`
on two bodies, so a ship and an underwater vehicle had stood in the origin.

## Rudder behind a propeller: `slipstream` (2026-12-30)

    foil R ...
    propeller P ...
    slipstream R P thickness 0.2

The rudder (nonlinear lifting line) gets the mean velocities of the propeller (panel method) over a blade passage, the propeller those of the rudder; solved in turn, step by step. Nothing is fitted. The
method and what is left out: `coral_slipstream.h`; the edge of the stream: `aero/coral_stream_edge.h`.

Compared with the wind tunnel tests of Molland and Turnock (propeller 0.8 m, rudder NACA 0020, chord 0.667 m, span 1 m). The offsets of that propeller are not published in what we have, so its blades are a
**stand-in** (standard chord of the B-series, simple sections).

| | J 0.94 | J 0.51 | J 0.36 | limit |
|---|---|---|---|---|
| slope of the rudder's lift, +-10 deg | +7.5 % | -4.5 % | -9.4 % | 10 % |
| thrust with the rudder behind it | **+16 %** | +4.6 % | **-16.3 %** | 15 % |
| drag of the rudder at 10 deg | - | -12 % | - | 15 % |

**Use it for:** the lift of a rudder up to about 10 deg behind a working propeller, and what changes from one design to another.

**Do not use it for:**

* the change with load: from J 0.94 to J 0.36 the slope grows 2.1 times, measured 2.5 times. All three slopes are inside the limit, but the error goes steadily from + to -;
* large angles: at J 0.51 the lift is 21 and 11 % too small at 20 deg to the two sides, 23 and 18 % at 30 deg; the largest lift is 19 % too small and comes at a larger angle;
* the lift at zero angle, from the swirl: 1.5 times the measured one with the shaft near the tip of the rudder; a quarter of it with the propeller 0.25 D to the side;
* how much a rudder raises the thrust: +3 % computed at J 0.51 (measured +4.5 %), but only +2.5 % at J 0.36 where the experiment has +23 %. Not explained;
* forces at the blade rate and the sound of the rudder: only the mean force is computed.

**What each part does** (slope at J 0.51 if it is left out):

| left out | slope |
|---|---|
| edge of the stream (`no_width`) | +40 % |
| contraction (`no_contraction`) | +10 % |
| thickness of the rudder | -3 %, and no rise of the thrust |
| rudder's effect on the propeller (`one_way`) | -0.6 % |

**The edge of the stream was changed after a first result.** First it was in the method strip by strip, by two-dimensional images: slope 22 % too large at J 0.51. A separate linear solution with the edge in three
dimensions showed that the strips themselves are 24 % off (U/V 1.7), so they were replaced by that solution. The reason is that calculation, but the comparison with the experiment had been seen.

Numerics (slope, J 0.51): finer blades 48 x 20 -1.5 %, 80 steps a turn +0.1 %, 40 elements -0.9 %, core of the vortices 0.05 R -1.0 %. After four turns the lift still changes by 0.3 % a turn at J 0.36.
Cost: 23 s for 160 steps on 2 threads, the propeller alone 6 s; 0.57 GB, the propeller alone 0.55 GB. Without the word nothing changes, to the last digit.

Unit test: `coral_slipstream_test` (28 of 28 planted errors found). Validation: `acoustics/validation/07_propeller_rudder` in the working folder of the acoustics (not in this repository).

### Behind a ship: `behind_hull`, `blade_rate` (2026-12-31)

    propeller P ... wake_field nominal.txt
    hull_propeller P hull kcs.gdf
    slipstream R P thickness 0.18 behind_hull blade_rate
    acoustics ...

`behind_hull`: the rudder stands in the wake of the ship, drawn together with the stream, and in the flow of the hull's sources; the hull answers to the rudder, and the force of this on the hull goes to its body. `blade_rate`: the fluctuating force on the rudder as the blades pass, for the sound (a source with the rudder's name) and as a channel; the ship does not feel it. Nothing is fitted. Method, channels and what is left out: `coral_slipstream.h`; the unsteady lift: `aero/coral_gust_lift.h`.

**The side force of a ship at a rudder angle is far too small with this. Do not use it for steering.** KCS model of 3.77 m with KP505, change of the side force of the whole model from -10 to 20 deg of the rudder (raw signals of the University of Southampton, D3076):

| revolutions [1/s] | measured [N] | computed [N] | limit 20 % |
|---|---|---|---|
| no propeller | 17.1 (14.4 to 20.5) | 6.5 (-62 %) | missed |
| 9.9 | 23.0 (21.8 to 24.0) | 8.2 (-65 %) | missed |
| 15.2 | 31.9 | 12.3 (-61 %) | missed |
| 18.2 | 42.6 | 15.6 (-63 %) | missed |
| 19.1 | 45.0 | 17.1 (-62 %) | missed |

The growth with the revolutions is right: 2.1 times from 9.9 to 19.1 1/s, measured 2.0 times. What is known of the reasons:

* **the stall of the sections.** At the size of the model (Re 80 000 to 160 000) the measured sections of the NACA 0018 stall at 8 to 10 deg. With sections at Re 1e6 the change is 15.8 N, still 31 % too small. Which of the two the rudder of a model in the wake of its hull is like is not known;
* **the hull carries no lift.** Its sources answer to the rudder, but the skeg ahead of it sheds no vortices. The computed force on the hull is 0.06 of that on the rudder. The measured force attacks 0.33 m ahead of the stern on average (0.06 to 0.49), the computed one 0.17 m, the rudder's stock is at 0.10 m: a part of the measured force must be on the hull;
* **leeway** is not in the flow.

**What holds:** the sum of the side forces of hull and rudder in potential flow is rho U times the integral of the circulation, to 1.2 %; the lift in passing waves of upwash is that of Sears to 0.6 % with 24 steps per period or more; the sound of the rudder is that of point forces under a free surface to 0.5 %. The torque of the propeller behind this ship is within 6 % of the measured one at 15 to 19 1/s and 9 to 47 % too large at 9.9 1/s, where the runs themselves differ by 35 %.

**The sound,** ship of 230 m, 24 knots, blade rate 8.45 Hz (no measurement known):

* the force across the ship on the rudder changes by 31 kN, 1.3 % of the thrust. In its loudest direction the rudder is 27 dB below the propeller: its own sound does not count;
* the propeller itself is 1.6 dB louder with the rudder behind it, at a thrust 5 % higher: leave the rudder in the run for that, `blade_rate` is not needed;
* **the hull's part is not in it, and with a cavity it is large at the blade rate:** a rigid hull keeps the water surface away from the source. Of single sources at the propeller it raises the radiated power there by 7 dB (cavity) and 13 dB (thrust), from 100 Hz on by 1 dB or less, with 10 to 20 dB in single directions. `acoustic_hull` adds it (below; the KCS there: +8.6 dB with a cavity, -1 to -2 dB wetted).

**Two changes after the first results.** (1) The edge of the stream first took the speeds of the wake inside and outside of it as its jump (U/V 1.67). The shear of a wake is spread, not an edge, so now only what the propeller adds is the jump (about 1.2), as without a ship. The change at 9.9 1/s went from 7.2 to 8.1 N. (2) The hub of the propeller is left out of what the rudder feels: the ship's boss is there. With the leading edge of the rudder 5 cm from the end of the hub (full scale) and 28 x 14 panels on a blade the run grew without limit. This gave 8.2 for 8.1 N, and at full scale 31 for 40 kN of fluctuating force. Neither was chosen by the measurement, which stays far away in all of them.

Numerics: side force at 9.9 1/s with 40 elements for 20 -5 %, propeller 28 x 14 for 20 x 10 -4 %, hull 2112 for 1091 panels -4 %, 120 steps for 60 -7 % (limit 2 %, missed: elements next to the shaft stall). Fluctuating force: 120 steps for 60 -0.4 %, 64 points for 32 +0.1 %, propeller 28 x 14 -7 %; it is steady from the fourth turn on. Sound takes a turn or so to an observer 1000 m away: start `surface from` later than that.
Cost: about 2 min for 4 turns of 60 steps on 3 threads with 1091 half panels on the hull. Without the words nothing changes, to the last digit.

Validation: `acoustics/validation/10_kcs_rudder` in the working folder of the acoustics (not in this repository). Unit test: parts `ship` and `rate` of `coral_slipstream_test` (37 of 39 planted errors found; the other two change no result).

## Propeller behind its ship: `hull_propeller` (2026-12-30)

    propeller P body ship file kp505.txt ... wake_field nominal.txt
    hull_propeller P hull kcs.gdf

From a nominal wake (measured, or from a flow solver) to the effective one, and the thrust deduction. The hull is a potential flow with the water plane as a mirror; hull and propeller are solved in turn, once per revolution, and settle in about six. Nothing is fitted. Method and what is left out: `coral_hull_propeller.h`; the contraction of the wake: `prop/coral_prop_effective.h`.

KCS with KP505, nominal wake of a 3.2 m model:

| | computed | measured |
|---|---|---|
| effective wake fraction, 3.2 m model | 0.287 (nominal wake alone 0.426) | 0.325, with a rudder |
| effective wake fraction, 7.28 m model, same nominal wake | 0.298 | 0.208 |
| thrust deduction, 7.28 m model | 0.107 | 0.147 |

All three miss the limit of 0.03 set before.

**Use it for:** the step from a nominal to an effective wake of the *same* model, about 0.04 off here; the potential part of the thrust deduction, and what a change of the stern does to it.

**Do not use it for:**

* the thrust deduction of a ship as such: friction, boundary layer and waves are missing, 0.04 of 0.147 here. If it is known, give it (`thrust_deduction` on the propeller, not together with this word);
* a model of another size with the same wake file: the boundary layer is another one;
* a wake without a wake_field: the hull's potential part (`save_wake`) is 0.12 at 0.7 R where the whole is 0.29.

**The mesh:** closed, below z = 0, panels at the end of the boss of about 0.06 R (`acoustics/validation/08_kcs_wake/mesh.py` in the working folder). A coarse cone over the end of the boss that reaches into the disc is refused. The part of the boss between the roots of the blades is in the hub and carries no force. `_hull_force_p` far from `_hull_force` means too coarse; here they are 1 to 3 % apart.

Numerics (KCS): hull panels 0.003 in t, 0.001 in w; propeller panels 0.001. The uneven loading of the blades changes t by -0.007 here where linear theory has about +0.01: the potential part may be up to 0.02 higher. Harmonics of the thrust need 120 steps a turn.
Cost: 116 s for 7 turns with 2112 half panels on the hull, 28 x 14 on a blade and 3 threads, up to 1.9 GB with 3696. Without the word nothing changes, to the last digit.

Unit test: `coral_hull_propeller_test` (45 of 45 planted errors found), with the two words below. Validation: `acoustics/validation/08_kcs_wake` in the working folder of the acoustics (not in this repository).

## Revolutions of a ship under way: `self_propulsion` (2026-12-31)

    propeller P body ship file kp505.txt ... rps 9.5 wake_field nominal.txt
    hull_propeller P hull kcs.gdf
    self_propulsion P resistance 80.7 tow 30.25

Before the run starts, the propeller, and its hull if there is one, are run at constant revolutions until thrust times (1 - thrust deduction) is resistance minus tow. The run then goes on with these revolutions. `thrust <N>` in place of `resistance`: the revolutions for that thrust. The resistance is the user's: that of `resistance` in CORAL has no friction and too small waves. Method: `coral_self_propulsion.h`.

KCS, resistance and towing force as measured, nominal wake of a 3.2 m model:

| | computed | measured | limit set before | |
|---|---|---|---|---|
| 7.28 m model: revolutions | 9.00 1/s (-5.3 %) | 9.5 | 3 % | missed |
| KQ | 0.0307 (+6.4 %) | 0.0288 | 5 % | missed |
| 1 - t | 0.890 | 0.853 | 0.03 | missed |
| power | 137 W (-9.5 %) | 151 | none | |
| 3.2 m model at its measured thrust: revolutions | 16.87 1/s (+3.5 %) | 16.3 | 3 % | missed |
| torque | 0.170 N m (+12 %) | 0.151 | 5 % | missed |

**It is not a prediction of a ship's power.** On the large model both the wake (that of the small model, too strong for the large one) and the thrust deduction (too small) lower the revolutions. With the measured t (`thrust_deduction 0.147`) they are still 4.1 % too low; a wake 0.096 U faster would close the whole gap. The thrust of this propeller, 7 to 12 % too low in open water (`prop/README.md`), hides a part: it raises the revolutions by an estimated 2 to 3 %.

**Use it for:** the working point of a propeller for its sound and its pressures on the hull, when the revolutions are not known; differences between two propellers or two sterns in the same wake.

**The search itself:** an ordinary run at the revolutions found gives the force within 0.1 %; a start 10 % lower or higher changes them by 0.02 %; finer panels on propeller or hull by 0.1 % at most. Three runs were enough in all cases.
Cost: 166 s for the three runs of 7 turns with 2112 panels on the half hull, 28 x 14 on a blade and 5 threads, 1.1 GB. Give `threads` on this line: that of `time` is read later. Inside REEF3D leave it at 1.

The water 0.25 D behind the propeller, 0.3 to 0.9 R, against case 2.7 of the Tokyo workshop: rms 0.057 U in the circumferential velocity (limit 0.05) and 0.11 U in the axial one (limit 0.10), which is 0.10 U too slow on average, as the wake put in is.

## Pressures of the propeller on the hull: `hull_pressure` (2026-12-31, force corrected 2027-01-01)

    hull_pressure P hull kcs.gdf

Amplitude and phase of the blade rate and its harmonics on each panel, wetted or with a cavity, the ratio to the propeller alone, and the force on the hull. Potential flow, the hull rigid and reflecting, potential 0 on the water plane. Nothing else in the run changes. Method, files: `coral_hull_pressure.h`.

PPTC under the wall of the tunnel, wetted, shaft at 12 degrees, blade rate in kPa (smp'15):

| J | sensor | measured | `hull_pressure` | sound of the blades, twice | sound through a surface around the propeller, twice |
|---|---|---|---|---|---|
| 1.019 | p2 | 0.390 | 0.594 (+3.7 dB) | 0.603 | 0.597 |
| | p5 | 0.602 | 0.650 (+0.7) | 0.595 | 0.644 |
| | p10 | 0.137 | 0.155 (+1.1) | 0.176 | 0.159 |
| 1.269 | p2 | 0.328 | 0.481 (+3.3) | 0.473 | 0.483 |
| | p5 | 0.427 | 0.455 (+0.5) | 0.418 | 0.449 |
| | p10 | 0.071 | 0.077 (+0.7) | 0.114 | 0.081 |
| 1.408 | p2 | 0.329 | 0.453 (+2.8) | 0.440 | 0.455 |
| | p5 | 0.367 | 0.369 (+0.1) | 0.337 | 0.366 |
| | p10 | 0.040 | 0.041 (+0.2) | 0.073 | 0.044 |

* 7 of 9 within 3 dB of the measurement (9 were wanted). At p2 every method here is about 3 dB too high; why is not known.
* **Near the propeller use this word, not `acoustic_observer`.** The sound of the blades alone leaves out the quadrupoles, at this distance the vortices of the slipstream that pass by: up to 43 % off at p10 (limit 2 %, missed). A surface around the propeller (`acoustic_permeable`) has them and agrees with this word within 1.2 % at p2 and p5 and 7 % at p10.
* In the middle of a large plate the pressure is 2.0004 times that without it (exact: 2), with panels of 0.04 D.

**On the water plane the potential is 0: dipoles on the hull (`panel/coral_panel_hull_dipoles`), since 2026-12-31.** Before, there were sources, with the other sign on the image of the hull. In a flat counter close to the water the two cancel, and the velocity along the hull, a part of the pressure, comes out too small: on a plate 0.0001 radii deep it was missing altogether. The new one has it to 2 % there, and on half a sphere the force to 0.2 % (sources 2.5 %). What it changes on the KCS (same propeller, coarse: 12 x 8 panels, 100 steps):

| panels on the half hull | pressure on the counter, wetted: sources, dipoles [kPa] | with a cavity |
|---|---|---|
| 1091 | 1.61, 1.74 | 5.06, 5.22 |
| 2112 | 1.84, 2.04 | 5.55, 5.83 |
| 3313 | 1.97, 2.15 | 5.66, 5.94 |
| 3696 | 1.99, 2.12 | 5.73, 5.90 |

The pressure on the counter rises by 3 to 11 % and is the same within 5 % on the three finer hulls (sources: 8 %).

A note of 2026-12-31 in this place said that the pressures on a ship were 0.2 to 20 times the right ones. **That was wrong**: the error was in the test program that measured it, see `acoustics/validation/10_kcs_rudder`. `deep`, a wall and a plate have no water plane and give the same digits as before.

KCS, ship of 230 m, 24 knots, blade rate 8 Hz. **Not validated: no measured pressures of this hull were found.**

| blade rate | wetted | with the computed cavity (upper bound) |
|---|---|---|
| largest pressure outside the radius of the propeller, on the counter above it | 2.02 kPa | 7.4 kPa |
| vertical force | 14 kN, 0.8 % of the thrust; uncertain by a factor of two | 427 kN |

**What can be trusted there** (change of the wetted blade rate, 2400 panels on the half hull with a round hub):

| | pressure on the counter | vertical force | largest pressure of all |
|---|---|---|---|
| 1247 panels | -15 % | +88 % | -2 % |
| 4224 panels | +4 % | +2 % | +54 % |
| finer panels on the propeller | 0.0 % | +2 % | 0.5 % |
| 240 steps for 120 | 0.0 % | -2 % | 0.0 % |
| slipstream of 2 and of 6 turns (1247 panels) | 0.0, 0.1 % | -1.0, +0.1 % | 0.0 % |
| `reach 8` / `reach 16` | 0.0 % | -7 / -2 % | 0.0 % |

* **The largest pressure of all is on the end of the boss next to the roots of the blades and is that of the size of the panels there: do not use it.** The head of the file also gives the largest one outside the radius of the propeller: use that.
* **The pressure on the counter is good to 5 % or so as far as the panels go;** 1091 or 1247 half panels are too few (-15 %).
* **The force with a cavity agrees with that of an independent solver** (`acoustic/coral_acoustic_scatter`, same propeller, water that does not give way): vertical 321 for 338 kN, across 60 for 60, along 69 for 76.
* **The vertical force without a cavity is good to a factor of two only:** 15 kN here, 28 by the other solver. It is what is left of parts of 110 to 160 kN that cancel. The force across agrees within 15 % (35 for 41 kN). Use 2000 or more panels on the half hull.
* **Until 2026-12-31 the force without a cavity was false** (36, 77 and 64 kN with `wake_length` 2 4, 3 6 and 6 12): the slipstream was read before it was full, and it ended at once. Both are false forces on the water, far away larger than that of the blades. Now `turns` is by default one more than the slipstream is long (fewer are reported), and its changes fade over its last turn. 45 m from the propeller alone the pressure is 3 % (ahead) and 19 % (to the side) off the exact field of the forces on the blades, before 36 % and 230 %.
* The phase of the blade rate turns by 5 degrees for each degree around the shaft. One panel next to the centre line spans 130 degrees of it on the coarsest hull, 90 and 65 on the others: over the propeller, panels should not be wider than a fifth of its diameter.
* `reach 8` is enough for pressures; for the force take 16 or all.

**The hub.** The propeller's model has a hub that goes on upstream, inside the boss of the ship, and both can be one surface. Seen from the hull's own panels the flow there is that of one flat panel of the hub, 30 times too large, and it spread over the whole hull. These panels now look from 1.5 hub panels farther out, and no water goes through them. Check: what flows through hull and water plane together must be 0. At the blade rate it was 0.17 to 0.35 m3/s, now 0.02, at twice the blade rate 0.0005 (fine hull). `hull_propeller` does not have this error: it sees the blades and their wakes without the hub's panels. With them, and this rule, its t from the pressures would be 0.110 for 0.107.

**Do not use it for:**

* levels with a cavity: the computed sheet is too large (`prop/README.md`), so they are upper bounds;
* the vortex at the tips and its bursting, broadband, on many ships a large part;
* a hull that shakes with the pressures;
* places far from the propeller: the water does not give way here. At 8 Hz the wave length is 187 m, and at 20 m from the propeller the distance is no longer small against it (k r = 0.7). With sound the other solver has 6 % (cavity) and 13 % (wetted) more vertical force.

Cost: 198 s for 3 turns of 120 steps with 2112 panels on the half hull, 28 x 14 on a blade and 5 threads, 1.3 GB; 50 s with `reach 8`

Unit test: `coral_hull_propeller_test`, parts `plane pressure plate slipstream balance input` (51 of 52 planted errors found; the one left, 12 for 24 looks in a blade passage, changes nothing at these harmonics). Validation: `acoustics/validation/09_kcs_self_propulsion` in the working folder of the acoustics (not in this repository).

## The hull in the sound of the propeller: `acoustic_hull` (2026-12-31)

    acoustics surface from 1.2
    acoustic_hull kcs.gdf scale 31.6
    acoustic_observer below -111 0 -1000

The tones of all propellers and rudders with what the rigid hull adds: it throws sound back, keeps it from passing, and keeps the water surface away from the propeller. Boundary elements at each harmonic of the blade rate that the steps resolve (`acoustic/coral_acoustic_scatter`). It writes

* `sound_hull.dat`: for each observer, propeller (and their sum) and harmonic the pressure without the hull (that of `sound_tones.dat`), what the hull adds, both together, the level and its change;
* `sound_hull_directivity.dat`: the same levels for the observers on arcs. All other files stay without the hull, byte for byte.

**KCS of 230 m, 12.3 m/s, 1.69 1/s, blade rate 8.45 Hz**, straight below the propeller, level at 1000 m [dB re 1 uPa]. No measurement of it exists: not validated.

| blade rate | without the hull | with it | change |
|---|---|---|---|
| with the computed cavity (an upper bound), 1247 and 2400 panels on the half hull | 117.9 | 126.5, 126.5 | **+8.6, +8.6 dB** |
| wetted, 1247, 2400 and 4224 panels | 106.4 | 105.6, 104.9, 104.5 | **-0.8, -1.5, -1.9 dB** |

Across the ship (20 to 160 degrees below the water) the change is +8.5 to +8.6 dB with the cavity and -2.8 to -0.5 dB wetted. The wetted one is settled to about 0.5 dB: from 2400 to 4224 panels it changes by up to 0.52 dB, with finer panels on the propeller by 0.07 and with 240 steps by 0.23 dB. Twice the blade rate: +7.8 dB with the cavity, wetted between -0.1 and +1.6 dB.

**The hull must be round where the roots of the blades pass it**, with panels at equal angles about the shaft; best is a boss that goes on as the hub of the propeller. The load of a blade that is steady turning with it is many times what sounds. Beside a round hub it is silent, beside anything else it sounds at the blade rate. The mesh of the KCS first closed its boss with a wedge 0.4 m ahead of the propeller: that alone made the wetted ship 11 dB too loud. CORAL says how many panels of the blades are closer to the hull than one of its panels; if there are any, look at the mesh there. `validation/10b_hull_scattering/hub.py` in the working folder of the acoustics makes such a boss from a hull mesh.

* **The hub** of the propeller is not passed on: it is a part of the boss. Panels of the blades inside the hull are silent, in the part of the hull and in the sum; `sound_tones.dat` still has them. If they are more than 1 %, a message says so.
* **Observers** must move with the hull, as the hull with `moving <body>`, and can be as close to it as half a panel.
* **Mesh:** as for `hull_propeller`; panels in the water surface (a lid) are left out. 12 panels per wave length; at the blade rate the distance to the propeller decides, not the wave length.
* **Cost:** 32 n^2 bytes for n panels, both sides of the ship counted. KCS, 360 steps, 4 threads: 17 s without the hull, 152, 238 and 442 s with 1247, 2400 and 4224 panels on the half hull, 3.1 GB for the last one.
* **Not in it:** a hull that gives way or shakes, broadband sound, waves on the water. Not together with the pressures of `hull_pressure` as a second source: they are the same thing.

Unit test: `coral_scatter_test`, part `files` (a propeller and a force beside half a sphere against the exact series: 0.5 % of what the sphere adds). Validation: `acoustics/validation/10b_hull_scattering` in the working folder of the acoustics (not in this repository).

## Propeller in waves: `in_waves`, `sidebands`, `level_time` (2027-01-01)

    waves regular H 4.66 T 13.0 direction 180
    hydro ship file kcs.txt ...
    propeller P body ship file kp505.txt ... speed 12.35 wake_field wake.txt in_waves hull_length 230
    acoustics surface from 32 sidebands 8.1 orders 3 level_time

`in_waves` gives the blades the velocity of the waves, the static pressure of their depth and of the waves (for `cavitation`), and a slipstream that follows the speed of the water. The motions of the ship come from her `hydro` database as before. `hull_length`: what the hull leaves of waves from ahead at her stern, 0.2 (wave length over ship length) + 0.5, at most 1 (Ueno et al. 2013, in the report of the ITTC Specialist Committee on Manoeuvring in Waves, eq. 4). `sidebands`: the tones beside the blade rate that the encounter period makes, `sound_sidebands.dat`. `level_time`: the level of a revolution against time, `sound_<observer>_level.dat`. For a rudder in the same run: `waves_with_current` on its `foil` line. Methods: `prop/coral_prop_load.h`, `coral_sound.h`.

**The method against exact values and steady flow** (`acoustics/validation/11_propeller_in_waves`):

| | error |
|---|---|
| velocity and static pressure at the blades, two waves, heave and pitch | 6e-16 |
| thrust and torque in slow waves (40 revolutions, J 0.50 to 0.61) against steady flow | 0.7 % at most, amplitude 0.6 % |
| the same with a slipstream of fixed shape (`follow 0`) | amplitude 17 % too large |
| cavity in slow heave of 2 m against held depths | 2.7 %, where it grows fastest 7.3 % (limit 5 %, missed) |
| a source of known modulation: sidebands, level against time | 0.0004, 0.013 dB |
| first sidebands of a propeller in a ship's wake against steady runs at seven speeds, which leave out that the water of a wave goes up and down | 9.9 dB (limit 0.5 dB, missed) |
| the same against eight steady runs over the wave with that motion | 2.8 dB, in waves twice as slow 1.0 dB |

**Against the KCS in head waves**, free to heave and pitch, two tanks (`acoustics/validation/12_kcs_waves`), variation of the torque at the encounter frequency in % of its mean, and the error of its phase:

| wave over ship length | 0.65 | 1.15 | 1.37 |
|---|---|---|---|
| Osaka (3.2 m): computed, measured | 3.1, 1.1 | 3.9, 4.6 | 5.0, 7.1 |
| phase | 8 deg | 30 deg | 49 deg |
| Southampton (3.8 m): computed, measured | 1.5, 1.1 | 3.7, 4.0 | |
| phase, to the heave | 10 deg | 50 deg | |

* Amplitudes are right within a third from 1.15 ship lengths on, phases are not. In shorter waves the torque varies too much.
* Nearly all of the variation comes from the waves' velocity at the propeller, the ship's motions give 0.1 to 2.1 % of the mean. `hull_length` makes the waves smaller at the stern but does not delay them, and the waves that the hull throws back and her motions make are not at the propeller. With them (`hull_waves`, below) the amplitude is right in long waves, the phase only in part.
* In irregular waves the run is the sum of the regular answers (2 % in the standard deviation, correlation 0.996).
* The sidebands of the ship's sound have no measurement to compare with. With a computed cavity they are an upper bound, as the cavity.

### The ship's own waves at the propeller: `hull_waves` (2027-01-01)

    seakeeping kcs panel kcs.gdf ... method rankine ... database kcs.db hull_waves kcs_own.txt -111 0 -6.7 3.95      (once; the place: the hub, R of the propeller)
    propeller P body ship file kp505.txt ... speed 12.35 wake_field wake.txt in_waves hull_waves kcs_own.txt

In place of `hull_length`: the waves that the hull scatters and those of her motions, velocity and pressure, added to the incident ones at the blades. Her motions are those of the run, with a memory as in Cummins' equation. The table is made for
one speed, one size and one water depth; the run stops where they do not fit (speed 2 %, depth of the hub 0.25 R, radius 0.8 to 2 times that of the propeller). Waves from ahead and from the sides that the table has. The line of the run
says what the table leaves out: points near the stern boss are the worst, at the blades of the KCS it is 1 to 6 %. Methods: `hydro/coral_hull_waves.h`, `panel/coral_panel_own_waves.h`.

**Against the KCS in head waves**, the runs of the table above again (`acoustics/validation/12b_kcs_hull_waves`): variation of the torque in % of its mean, and the error of its phase:

| wave over ship length | 0.65 | 1.15 | 1.37 |
|---|---|---|---|
| Osaka: `hull_length`, `hull_waves`, measured | 3.1, 2.5, 1.1 | 3.9, 5.1, 4.6 | 5.0, 6.8, 7.1 |
| phase: `hull_length`, `hull_waves` | 8, 21 deg | 30, 12 deg | 49, 39 deg |
| Southampton: `hull_length`, `hull_waves`, measured | 1.5, 1.2, 1.1 | 3.7, 4.5, 4.0 | |
| phase, to the heave | 10, 24 deg | 50, 27 deg | |

* In long waves the size of the torque is right within 9 % (the thrust varies 18 to 35 % too much), in the short ones it is still up to 2.3 times too large. The phase is better in long waves and worse in short ones.
* A part of that is luck: the computed heave at 1.15 is 48 deg off. With the ship moved as measured the phase of the torque is 27 deg off at 1.15 and 54 deg at 1.37 (`hull_length`: 31 and 63). What is left is not explained; the wake that changes while the ship pitches is not modelled.

Unit test: `coral_hull_waves_test` (34 of 34 planted errors found).

**Not modelled:** a propeller that draws air or leaves the water. The run stops with a message when the centre is less than `immersion` radii deep (1.2; Kozlowska et al. 2020). Revolutions that change with the torque, a wake field that changes with the motions.

Sidebands need two encounters or more after `from`, ten for weak ones; an order is left out when it would meet that of the next harmonic. `level_time` uses windows of one revolution. Cost (CPU time, one thread, 20 x 10 panels): a revolution 1.13 s, 0.72 without waves, 0.81 with `follow 0`; the start 16 s for 5 s, as it makes the slipstream for three speeds.

Unit test: `coral_prop_sea_test` (24 of 24 planted errors found) and the keel with `waves_with_current` in `coral_lifting_test` (1 of 1).

## Planned

* readers of the data formats CORAL uses (cross-section properties, STL); the wind fields (TurbSim .bts, uniform wind) are read in `wind/`, the airfoil polars and AeroDyn blade files in `aero/`
* mode shapes as VTP animations
* restart files

## May include from

all physics folders
