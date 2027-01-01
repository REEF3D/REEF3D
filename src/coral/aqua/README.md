# CORAL: aqua/

Nets, ropes, fabric and pipes of fish farms and other aquaculture structures. Replaces the net and mooring classes of the
6DOF bodies (`net_barDyn`, `net_barQuasiStatic`, `net_sheet`, `mooring_*`, ctrl.txt X 320 and X 310), whose keys now run
on these elements through adapters in `reef3d/`.

## Content

* `coral_net.h/.cpp`, `coral_net_setup.cpp`: `net_system`, the nets, ropes, weights and fabric that belong together (one
  pen, one frame mooring) as one load of the model. Its nodes have three generalized coordinates each, or sit on bodies,
  on the ground or on supports moved from outside. All forces come with their tangents (3 x 3 blocks,
  `coral_net_blocks.h`), so that the nets are in the implicit time integration (generalized-alpha) with the rest of the
  structure: neither the stiffness of the twines nor the drag on light nodes limits the time step
  * a bar between two nodes stands for the twines of its tributary width; tension only, `T = EA (s + k2 s^2)`, exactly
    zero in a slack bar; stiffness-proportional damping within the tension
  * panels with the screen force, ropes with Morison drag and added mass, bending stiffness for fronds and hoses,
    weights and buoys that cross the free surface, breaking loads, a rope that lets go at a given time
* `coral_screen.h/.cpp`: the force on a panel: drag and lift from the solidity, the Reynolds number of the twine and the
  angle of the flow, with two laws: `towed`, fitted to towing tests of panels at the Reynolds numbers of full scale (solidity 0.15
  to 0.32, checked up to 0.7), the default of `net_type`, and that of Kristiansen and Faltinsen (2012), the one of X 320 (`X 328 2`: the towing tests there, too); smooth in the velocity and the area vector; the solidity of a
  sheared panel; the velocity upstream from the one at the net (momentum theory) where the fluid feels the net
* `coral_net_mesh.h/.cpp`: sheets, circular pens with a cone or a flat floor, box pens
* `coral_net_shield.h/.cpp`: without a fluid that feels the nets, the current behind a panel is reduced by
  `1 - 0.46 cd` (Loland 1991; cd of the panel face-on), within a pen and from pen to pen, on the deformed nets; also in the static equilibrium
* `coral_net_crowd.cpp`: ropes that are hauled in, the water left in the pen, the pressure of the fish that are packed in it
* wind on the part of the nets, ropes and pipes that is above the water (`net_system::set_wind`, `float_pipe::set_wind`): jump
  nets, bird nets, handrails, with the laws of the water at the density and viscosity of air
* `coral_pen_ship.h/.cpp`: the pipes of a collar against the side of a ship alongside (well boat): penalty with damping and
  friction, analytic tangent (since 2026-12-26 with the moment on the ship from the change of the force's arm: 6.0e-9 against
  differences of the force, 1.8e-3 without it, `coral_operations_test`)
* `coral_feeder.h/.cpp`: pellets from the surface to the fish or through the net: sink speed, current behind the net, waves,
  diffusion; fed, eaten and lost
* `coral_rov.h/.cpp`: a vehicle for the inspection of nets: drag, added mass, thrusters with limits and lag, control to way points
  or along the deformed net
* `coral_net_contact.cpp`: nets against the pipes of collar and sinker tube, chains against nets, nodes on the seabed:
  penalty with damping, regularized friction, the work of the friction as a measure of the wear
* `coral_net_cloth.cpp`: membrane triangles with tension field theory (no compression, wrinkles), for closed cages and
  lice skirts
* `coral_net_bag.cpp`: the water in a closed cage: its level follows from the volume, the head loads the fabric, its
  inertia and its first sloshing mode go to the nodes; pump, leakage, flow over the rim; pumped dry, a thousandth of the water stays
* `coral_net_wall.cpp`: fabric that is a wall of the resolved water in NHFLOW (`wall`): its load comes from the fluid solver
  node by node, the drag model and the model of the inner water drop out (`reef3d/coral_cage_wall`)
* `coral_biofouling.h/.cpp`: solidity, twine diameter and mass that grow over a deployment (table or logistic curve, less
  with depth, washing)
* `coral_float_pipe.h/.cpp`: buoyancy, drag and added mass of partly submerged pipes on beam elements (floating collar,
  sinker tube); of two pipes beside each other the one in the lee is in the wake of the other, once the water has gone 1.2 to
  1.9 times their distance since it last turned. After every turn the drag is up to 2.35 times that in a current, down to it over
  4 diameters of way. In linear waves the horizontal velocity goes on linearly above the still water level
* `coral_ballast.h`: water taken in or given off by a body (submersible cages)
* `coral_hung.h/.cpp`: a net system on supports moved from outside with its own time integration (the adapters of X 310
  and X 320)

Input: `io/coral_input_farm.h` (keywords `net`, `rope`, `collar`, `sinker_tube`, `mooring_grid`, `skirt`, `bag`, `fouling`,
`longline`, `seaweed`, `barge`, ...). Coupling with the resolved fluid: `reef3d/coral_farm_link`. Load cases:
`loadcase/coral_ns9415`. Tests: `Regression/unit/coral_net_test.cpp`, `coral_farm_test.cpp`,
`coral_operations_test.cpp`.

## Speed

`net_blocks` collects the 3 x 3 blocks of the tangents once per state, the water is asked for all points of a net at once, and
different nets run on different threads (`core/coral_parallel.h`; the results do not depend on their number).

## Limits

* the drag of whole cages at model scale (Lader and Enerhaug 2005) is too high with the law `towed`, by 20 to 40 % (with
  Kristiansen and Faltinsen's by 7 to 29 %), though it is right for single panels: the wake in a deformed cage is the uncertain part
* the wind sees no shelter: neither of the collar by the waves nor of the leeward net by the windward one
* the packed density and the stiffness of the fish in `crowd`, and the time in which they find a pellet in `feeding`, are inputs
  without a measurement behind them
* a bag or skirt is a wall of the water with the keyword `wall` in the explicit NHFLOW only. In CFD, and without the keyword, it
  acts on the resolved fluid with its drag and the fluid passes through it: the direct forcing of CFD would leak under a
  static head
* a net swept nearly flat (its weight in water a small part of its drag) has an uncertain drag: the screen force has none along
  the net, what is left comes from folded panels. The 12 m pen with 400 kg at 1 m/s takes 4.9 kN here, 9.3 kN with the former net
  code (it held the solidity of folded meshes at 0.45); no measurement decides. At 1200 kg 15.2 and 17.5 kN; on the model cage of
  Lader and Enerhaug (2005) both within 4 % of each other
* the orbital motion of waves passes the nets unreduced (a net wall takes about 1 % of the height of a wave), and counts more in
  the drag than the current, which the net slows down. What the waves do to the current is in `block_current`
  (`coral_net_shield.cpp`): it falls further than in calm water, as the mean drag is larger. The share of 0.4 in it comes from one pen
  resolved with NHFLOW in three sea states (validation 101), solidity 0.26, waves along the current. The mean loads need a few
  times half the size of the net over the current (50 s for a pen of 50 m in 0.5 m/s) before they stand
* irregular waves: under a group of high waves the water flows back against them (`wave_field::set_return_flow`, on in models with
  nets, finite depth). Without it the slow part of the load on a pen in a current is 1.3 to 1.4 times that of a pen resolved with
  NHFLOW (validation 113). The flow is taken as uniform over the depth, for groups long against it; in deep water it stays nearer
  to the surface and is stronger there
* pens in the lee of others: the wake of a pen fades over 4 of its widths behind it (`coral_net_shield.cpp`). From one row of four pens
  resolved with NHFLOW without turbulence in the inflow (validation 114), where the current wants 8 widths and waves with current 4;
  the loads of the pens in the lee come out 3 to 6 kN too high in the current (resolved 31, 18 and 14 kN). Other distances, solidities and pens side by side are not checked
* the collar does not lie in the wake of the net. The shelter of its two pipes (-0.4 of the drag of a single one in the lee) comes
  from 2D CFD of pipes held half in the water at 2 and 3 diameters (validation 108); at Reynolds numbers above some 2e5 the pipe in
  the lee may be drawn forward less. It applies to the mean load and to the drag, not to the inertia or to wind
* a collar in steep waves: at the front of a wave of 2.3 m and 6 s the force on the two pipes is 0.7 of that in 2D CFD (0.95 in a wave
  of 1 m), the mean drift force 0.25 of it (validation 111)
* the collar is not a contact partner for ropes, only for net nodes

## May include from

`core`, `structure`, `hydro`, `mooring`, `wind`
