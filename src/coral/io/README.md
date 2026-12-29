# CORAL: io/

Input and output.

## Content

* `coral_input.h/.cpp`: the CORAL input file (keywords documented in the header): bodies, joints, waves, hydrodynamic databases (CORAL format or WAMIT), PTOs (in joints or between two points, hydraulic, generator, `tune`, `schedule`, `user`, `mpc`), prescribed joint motion (`drive` sine or table) and force (`jforce`), wheels on board (`flywheel`), springs, contacts (`contact`), winches (`winch`), mass transfer (`transfer`), fluid bodies of REEF3D (`fluid_body` two-way or `one_way`, `fluid_member`, `fluid_kinematics`, `fluid_coupling` with `origin` and `record`), linear 6x6 elements, quasi-static and dynamic mooring lines, a ship at her berth (`hawser`, `fender`, `hull_flow`, `passing_ship`, `flow_wall`), Morison members, time and output settings; the wind inflow (`rho_air`, `wind steady|file|iec|event|turbulence|turbsim`, `wind_probe`); wind turbine rotors (`rotor`); errors name the line
  and the structure: shells and plates (`shell`) and shells on the water (`fluid_sheet`), cross-sections (`section`, tube or properties), beam members (`member`), superelements (`superelement`), point masses (on the body or at a point), soil profiles and pile springs (`soil`, `soil_layer`, `pile`), Morison loads on frame and superelement members (`morison ... member`), strip theory with nonlinear hydrostatics for floaters (`strip_member`), point forces (`force`, ending at `until`), full 6x6 foundation matrices (`linear6 ... K`), static equilibrium (`static`), linear analysis (`modes`), structural modes as generalized coordinates (`modal`) and the generalized modes of the panel solver (`hydro ... mode`, `seakeeping ... mode`), of `fk` and of the slamming of the hull's sections (`hull_slam`), VTP output (`output vtp`)
* `coral_input_dp.h/.cpp`: the keywords of dynamic positioning (`dp`, `thruster`, `dp_capability`; documented in the header)
* `coral_input_heli.h/.cpp`: the keywords of a helicopter that lands on a deck (`heli_rotor`, `oleo`, `deck_pilot`; documented in the header)
* `coral_input_prop.h/.cpp`: the keywords of propellers and their sound (`propeller`, `propeller_open_water`, `acoustics`, `acoustic_permeable`, `acoustic_broadband`, `acoustic_observer`, `acoustic_arc`; documented in the header); `coral_sound.h/.cpp`: the panels of the propellers (`prop/`) and the permeable surfaces around them into the sound kernel (`acoustic/`), with a cavity, given (`propeller ... cavity`) or computed (`cavitation`), as sources and, beside it, as volumes; in turbulence (`propeller ... turbulence`) what the signal has between the tones, as a column of `sound_broadband.dat`; its files `sound_<observer>.dat`, `sound_tones.dat`, `sound_directivity.dat` for observers on arcs and, for each permeable surface on its own, `sound_permeable.dat`; the strips of the blades into the models of broadband sound (turbulence; trailing edges, with the boundary layers of `prop/`; sheet cavitation, empirical), `sound_broadband.dat` and `sound_broadband_density.dat`, with the sum of tones and broadband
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

## Planned

* readers of the data formats CORAL uses (cross-section properties, STL); the wind fields (TurbSim .bts, uniform wind) are read in `wind/`, the airfoil polars and AeroDyn blade files in `aero/`
* mode shapes as VTP animations
* restart files

## May include from

all physics folders
