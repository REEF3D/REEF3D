# CORAL: io/

Input and output.

## Content

* `coral_input.h/.cpp`: the CORAL input file (keywords documented in the header): bodies, joints, waves, hydrodynamic databases (CORAL format or WAMIT), PTOs (in joints or between two points, hydraulic, generator, `tune`, `schedule`, `user`, `mpc`), prescribed joint motion (`drive` sine or table) and force (`jforce`), wheels on board (`flywheel`), springs, contacts (`contact`), winches (`winch`), mass transfer (`transfer`), fluid bodies of REEF3D (`fluid_body` two-way or `one_way`, `fluid_member`, `fluid_kinematics`, `fluid_coupling` with `origin` and `record`), linear 6x6 elements, quasi-static and dynamic mooring lines, a ship at her berth (`hawser`, `fender`, `hull_flow`, `passing_ship`, `flow_wall`), Morison members, time and output settings; the wind inflow (`rho_air`, `wind steady|file|iec|event|turbulence|turbsim`, `wind_probe`); wind turbine rotors (`rotor`); errors name the line
  and the structure: shells and plates (`shell`) and shells on the water (`fluid_sheet`), cross-sections (`section`, tube or properties), beam members (`member`), superelements (`superelement`), elastic solids (`solid`) and the water on them (`solid_water`), solids that crack and break and the bodies that strike them (`breaking_solid`), point masses (on the body or at a point), soil profiles and pile springs (`soil`, `soil_layer`, `pile`), Morison loads on frame and superelement members (`morison ... member`), strip theory with nonlinear hydrostatics for floaters (`strip_member`), point forces (`force`, ending at `until`), full 6x6 foundation matrices (`linear6 ... K`), static equilibrium (`static`), linear analysis (`modes`), structural modes as generalized coordinates (`modal`) and the generalized modes of the panel solver (`hydro ... mode`, `seakeeping ... mode`), of `fk` and of the slamming of the hull's sections (`hull_slam`), VTP output (`output vtp`)
* `coral_input_dp.h/.cpp`: the keywords of dynamic positioning (`dp`, `thruster`, `dp_capability`; documented in the header)
* `coral_input_heli.h/.cpp`: the keywords of a helicopter that lands on a deck (`heli_rotor`, `oleo`, `deck_pilot`; documented in the header)
* `coral_input_prop.h/.cpp`: the keywords of propellers and their sound (`propeller`, `propeller_open_water`, `acoustics`, `acoustic_permeable`, `acoustic_broadband`, `acoustic_observer`, `acoustic_arc`, `slipstream`, `hull_propeller`; documented in the header); `coral_sound.h/.cpp`: the panels of the propellers (`prop/`) and the permeable surfaces around them into the sound kernel (`acoustic/`), with a cavity, given (`propeller ... cavity`) or computed (`cavitation`), as sources and, beside it, as volumes; in turbulence (`propeller ... turbulence`) what the signal has between the tones, as a column of `sound_broadband.dat`; its files `sound_<observer>.dat`, `sound_tones.dat`, `sound_directivity.dat` for observers on arcs and, for each permeable surface on its own, `sound_permeable.dat`; the strips of the blades into the models of broadband sound (turbulence; trailing edges, with the boundary layers of `prop/`; sheet cavitation, empirical), `sound_broadband.dat` and `sound_broadband_density.dat`, with the sum of tones and broadband
* `coral_slipstream.h/.cpp`: a rudder in the slipstream of a propeller, both ways (keyword `slipstream`; method in the header, numbers below)
* `coral_hull_propeller.h/.cpp`: a propeller behind its ship, both ways: effective wake and thrust deduction in potential flow (keyword `hull_propeller`; method in the header, numbers below)
* `coral_input_plan.h/.cpp`: the keywords of linear waves at breakwaters and in harbours (`section_waves`, `plan_waves`; documented in the header)
* `coral_input_farm.h/.cpp`: the keywords of fish farms and other aquaculture structures (nets, ropes, fabric, collars, frame moorings, longlines, ...; documented in the header); `coral_input_expand.cpp`: those that stand for many lines written out in the others (`CORAL <file> expand` prints them); `coral_input_item.h`: one input line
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
| thrust with the rudder behind it | **+19 %** | +6.7 % | -14.7 % | 15 % |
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

Unit test: `coral_hull_propeller_test` (45 of 45 planted errors found). Validation: `acoustics/validation/08_kcs_wake` in the working folder of the acoustics (not in this repository).

## Planned

* readers of the data formats CORAL uses (cross-section properties, STL); the wind fields (TurbSim .bts, uniform wind) are read in `wind/`, the airfoil polars and AeroDyn blade files in `aero/`
* mode shapes as VTP animations
* restart files

## May include from

all physics folders
