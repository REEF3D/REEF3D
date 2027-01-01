# CORAL: reef3d/

The link between CORAL and REEF3D. The only folder that includes REEF3D headers and MPI.

## Content

* `coral_reef3d.h/.cpp`: (a thin wrapper around `coral/io/coral_coupling`, which does all the coupling work and can record it) REEF3D runs the CORAL model of `coral.txt` alongside the fluid solver (ctrl.txt `Z 40 1`; CFD, NHFLOW, FNPF, SFLOW): rank 0 reads and broadcasts the input, every rank advances the same model in step with the fluid time (its input from the fluid, loads, strips and sampled kinematics, broadcast from rank 0, so that the ranks stay bit for bit the same; the state of the model is compared over the ranks after each step and a difference is reported); a warning when REEF3D's still water level (F 60) is not at CORAL's z = 0 while dynamic mooring lines or Morison members do not sample the fluid (`fluid_kinematics`) (CORAL steps of at most the dt of `coral.txt` per fluid step), rank 0 writes the time series to `REEF3D_CORAL/`; the static equilibrium and the linear analysis (`modes.dat`, `mode_shapes.dat`) run before the first fluid step when `coral.txt` asks for them; in REEF3D checkpoints (P 48, restart I 45 1, rebalance G 46) the state of the model is a blob of the checkpoint (`ckpt_state`: the bodies, joint coordinates, the integrator with its Jacobian, every load with its history, the sampled kinematics, the tracks of the fluid bodies; `coral/core/coral_state.h`), set after the set-up of the restart, which skips the static equilibrium, the modes and the first output and continues the time series and the journal
* fluid bodies (`fluid_body` in `coral.txt`): `coral_reef3d` is the external dynamics of the REEF3D 6DOF
  bodies (`6DOF_external.h`; FNPF: `fnpf_6DOF_external.cpp`, NHFLOW: `6DOF_nhflow_external.cpp`, CFD:
  `6DOF_cfd_external.cpp`): the fluid hands over the loads of
  each body (force and moment about the CoG without the weight, the instantaneous added mass with the
  cross terms of several bodies) at the first stage of its step, with the predictor also the loads of
  the next stage at a predicted pose; CORAL steps the whole model (joints, PTO, mooring, structure) and
  returns the poses and velocities at the stage times of the fluid from the recorded motion of the step
  (`coral/core/coral_track.h`); mass and inertia come from REEF3D unless `own_mass`; the time series of
  `REEF3D_CORAL/` gets the fluid loads (`fluid_<body>_Fx` .. `Mz`, added-mass part included).
  FNPF with mesh refinement (G 1): the loads and the added mass of all grids; with subcycling (G 7 1)
  every finest step is a CORAL step and level 0 moves its copy of the bodies on poses CORAL predicts.
  NHFLOW integrates its loads at the end of each stage; with `X 15 11` (explicit schemes) it hands over the added mass of the
  hull on the grid with them, as FNPF, with the other forcings it has no instantaneous added mass: the first
  stage takes a predicted pose, its loads go over as provisional before CORAL steps, the loads of the
  step's end are committed; CORAL's artificial added mass (`fluid_body ... added_mass`) keeps light
  bodies stable; the same with X 13 and with the subcycling of the mesh refinement (G 7 1: every finest
  step is a CORAL step, the coarser levels take predicted poses)
* the ship module of ctrl.txt (`X 350 1`, `ship.dat`: friction, cross-flow drag, roll damping, propeller with its actuator disk in the
  water of NHFLOW and CFD, MMG rudder, zig-zag and autopilot, MMG hull forces, approach phase) on a two-way body (`X 10 1`; FNPF, NHFLOW, CFD): its loads go
  over with those of the fluid, at the same state and time, the added mass of the MMG model with the added mass (`sixdof_obj::external_load_models`).
  With forcings of NHFLOW other than `X 15 11` and in CFD that added mass is then the only one: `fluid_body ... added_mass` is not used beside `mmg_added_mass`.
  Give a load once: in `ship.dat` or in `coral.txt` (`hull_calm`, `roll_damping`, `dp`, `foil`). Not with the ship waves (`X 10 3`)
* CFD (several bodies, X 20) integrates its loads at the start of each stage like FNPF, without added
  mass: the loads of the first stage are committed, those of the second (at the predicted pose; 8/15 dt
  for the low-storage RK3 the bodies get) provisional; one-way and two-way, strips of `fluid_member`
  from the STL load integration (X 60 1); not yet with the subcycling of the CFD mesh refinement
* SFLOW (`6DOF_sflow_external.cpp`, ctrl.txt `X 10 3`, `Z 40 1`): the ship of the ship waves, a pressure on the water
  surface. Two-way, CORAL owns its surge, sway and yaw (tow lines, tugs, a guide rail, a thrust) and steps once per SFLOW
  step with the loads of the committed samples: the pressure patch does not answer the acceleration of the ship within
  the step, so there is no predictor and no artificial added mass. The vertical force is the weight; sinkage and trim are
  the plane of the water level under the hull (`REEF3D_SFLOW_6DOF/REEF3D_6DOF_squat_0.dat`). One-way, CORAL gets the
  horizontal loads of the moving ship. Not with checkpoints and not on the SFLOW device (N 60)
* one-way loads (FNPF, NHFLOW and CFD): `fluid_body ... one_way` puts the loads of a 6DOF body that REEF3D
  holds fixed (X 11 0) or moves itself on any CORAL body, at the REEF3D CoG; `fluid_member` distributes
  them along a flexible member: the 6DOF body bins its hull force in strips along the member axis
  (`sixdof_obj::external_strips_*`, filled by `forces_fnpf` and `force_calc_stl`: the pressure of each
  triangle of the load integration, linear through its quadrature values, is integrated exactly over
  the parts of the triangle in each strip, so the strips do not depend on the size of the STL
  triangles), reduced over the ranks. FNPF delivers the loads of the first stage (t^n), so CORAL runs one fluid step behind,
  with the load from the acceleration of a moving body, also on the patches of the mesh refinement (G 1); NHFLOW
  at the end of the step (`sixdof_nhflow::ext_loads`)
* lines on the stones of REEF3D::DEM (`rocks <name> fluid`, CFD and NHFLOW with E 10 1): `coral_dem_link.h/.cpp`: once per fluid step the stones near the lines
  to every rank (`dem::line_bodies`), the mean force and moment of the lines on each stone back (`dem::line_loads`, `dem_f_lines.cpp`), taken by the DEM in its
  next step; checkpoints; the stones are set up before CORAL, so that the lines find them at the start
* shells on the free surface (`fluid_sheet`, FNPF): `coral_sheet_fnpf.h/.cpp`: the facets of the shells matched with the
  cells by their shared areas (the match follows a drifting mat), their pressure in the dynamic free-surface condition
  (`fdm_fnpf::lidp`, `lidq`), the heights of the water under them summed over the ranks; the fluid step (`driver_loop_fnpf`)
  repeated from its start until both agree (2 - 3 passes, so 2 - 3 times the cost of the fluid step). A 310 3 and 4, 2D and
  3D, checkpoints; not with G 1, X 10, A 380 or on the device (N 60 falls back to the CPU). Facets of 1.5 to 2
  cells or more, draft below half a cell. No slamming, no water on the shells, no drag. `output vtp <dt>`: `REEF3D_CORAL/coral_shell_<n>.vtp`
* losses at the skirts of pontoons (`skirt_loss ... reaction`, FNPF): `coral_skirt_fnpf.h/.cpp`: the opposite force as a pressure on
  the free surface in a band beside each long side (`fdm_fnpf::lidp`), from the state at the start of the fluid step, each band
  over the cells it covers, summed over the ranks. Not with the mesh refinement (G 1), the ice (A 380) or the device (N 60: the run stays
  on the CPU). Without `reaction` nothing goes to the water and there is no such limit
* SFLOW (`sflow_f_coral.cpp`): one-way, `fluid_kinematics`: the depth-averaged velocity and the
  free surface at CORAL's points after every step, with mesh refinement and multi-block grids from the finest grid at the
  point, on curvilinear grids too, in checkpoints; on a device (`N 60`) only the cells around the points come to the host.
  SFLOW's own bodies stay SFLOW's without a `fluid_body` (`6DOF_sflow_external.cpp`): a passing ship as a pressure patch (`X 10 3`) and a ship moored in CORAL (`hull_flow`).
  The water under the patch is shallow water of the depth under her keel: from about 0.6 sqrt(g (h - T)) on it runs
  critical under the hull and the ship's waves come out too high (validation 66); a deep hull at speed belongs to NHFLOW
* ships of the NHFLOW ship waves (`X 10 3`, `X 20` ships; `6DOF_nhflow_external.cpp`): each ship with a `fluid_body` moves with
  CORAL in surge, sway and yaw, the others keep their prescribed motion; her hull is a pressure on the resolved water (X 400 2 or
  10), her loads (wave resistance, sway force, yaw moment; propeller and rudder come from CORAL, not from `X 350`) are integrated at the end of
  the step with the mean of the pressure of its start and end. Explicit schemes (A 510 2, 3); semi-implicit only one-way or
  prescribed. No checkpoints
* flexible strips of CFD (`Z 10 1`, `Z 11`, `Z 12`, `Y 2`): `coral_strips.h/.cpp` behind the small interface `src/fsi_interface.h`
  of the momentum steps: velocities interpolated to the points of `structure/coral_strip` and forces spread with the
  three-point kernel of Roma et al. (1999), omega of the k-omega model at the strips (T 10 2), output in `REEF3D_CFD_Beam`
  (X 19) and `REEF3D_CFD_Beam_STL` (P 20, P 30). Without `coral.txt`; not with the mesh refinement (G 1) and checkpoints
* rod trees (`Z 20 1`, `Z 21`, `rodtree.dat`; NHFLOW and CFD): `coral_rodtree_link.h/.cpp`, `coral_rodtree_nhflow.cpp`,
  `coral_rodtree_cfd.cpp`: the rods of `structure/coral_rodtree` thinner than the cells: velocities sampled at points along the
  elements, their reaction spread with the 4-point kernel, the drag point-implicit on the side of the fluid; one structural step
  per fluid step; with the mesh refinement of CFD (G 1); output in `REEF3D_RodTree`. Without `coral.txt`
* solids (`Z 30 1`, `Z 31`, `fem.dat`; CFD and NHFLOW): `coral_fem_link.h/.cpp`, `coral_fem_cfd.cpp`, `coral_fem_nhflow.cpp`,
  `coral_fem_strong.cpp`: the finite elements of `solid/` in the flow: direct forcing at the surface, pressure loads, debris,
  light floating bodies iterated with the fluid step (NHFLOW). Without `coral.txt`; not in the checkpoints
* resolved kinematics (`fluid_kinematics`, FNPF, NHFLOW, SFLOW and CFD: staggered velocities, the surface from the level set in the column): `coral_fluid_sampler.h/.cpp` interpolate
  velocity and free surface of the fluid grid at the CORAL points (FNPF: sigma grid, the top cell
  sampled just below the surface; NHFLOW: cell centres), once per fluid step, reduced over the ranks.
  FNPF with mesh refinement (G 1): a point reads the finest patch that holds it two cells inside its
  interior, on the rank of that patch (`amr_points`, as the probes P 65; with G 40 1 that need not be
  the rank of its level-0 cell), else level 0; the patches have their own U, V, W, WL, bed and Fi
  from the end of the step. Before, every point read level 0, also inside a refined zone.
  Regression cases `fnpf_2d_coral_kinematics_amr` (1 rank), `_amr_place_mpi2` (2 ranks, G 40 1) and
  `_fine` (uniform 0.05 m, the spacing of the patch), piles at x = 21 m, 15 s: the rms difference of
  the rigid pile's Morison force to the uniform 0.05 m grid over 5-15 s is 0.39 % reading level 0
  and 0.29 % reading the patch; the placed run gives the loads of the 1-rank run to 2e-7 N. A point
  within two cells of a patch edge (at x = 20 m the placed patches end at the rank cut) reads level 0.
  Moored box with dynamic lines and Morison members (Wu et al. 2019, wave 1, one level 0.04 → 0.02 m,
  2 ranks, 30 s), first harmonic over 10-30 s against the uniform 0.02 m grid, level-0 → patch
  sampling: pitch +8.3 → −0.1 %, face member Fx −25.0 → −1.1 %, bottom members Fz +157/+166 →
  +0.4/+1.5 %, pressure moment My −30.8 → +0.3 %, line tensions +2.1/+2.7 → 0.0/−0.2 %.
  Wave 2: pitch +7.9 → −0.4 %, face Fx −26.7 → +0.3 %, bottom Fz +134/+133 → +1.1/−1.0 %,
  My −28.7 → +0.1 %, line tensions +6.0/+8.0 → −0.1/−0.1 %.
  Wave 3: pitch +10.9 → +0.3 %, face Fx −26.9 → −0.7 %, bottom Fz +146/+142 → +0.9/−0.9 %,
  My −41.6 → −2.4 %, line tensions +1.1/+7.9 → −1.1/+0.3 %.
  NHFLOW still reads level 0.
* nets (`coral_farm_link.h/.cpp`): with `fluid_kinematics` in CFD and NHFLOW (explicit and semi-implicit) the nets, ropes and
  fabric of `coral.txt` act on the water: their mean force of a fluid step, at points on the panels at most a cell apart, goes
  into the momentum of the next one (`momentum_sink.h` in `src/`: one kernel for CFD, its refined patches and NHFLOW,
  normalized over the water cells, so that no force is lost at the surface, the bed or a wall). The panels then take the
  velocity at the net, without wake factors. FNPF, NHFLOW with refinement, CFD with subcycling and `no_net_reaction`: one-way
  with wake factors
* closed cages, bags and skirts as impermeable walls of the resolved water, NHFLOW:
  * `coral_thin_wall.h/.cpp`, `coral_thin_wall_link.cpp`, `coral_thin_wall_work.cpp`: the grid side for any triangulated
    surface: map of the cells near it, their sides, blocked links with wall velocities (`nhflow_thinbody` in `src/`), and the loads
    on its nodes as the exact partner of these velocities in the power of the projection
  * `coral_cage_wall.h/.cpp`: `bag` and `skirt ... wall` of `coral.txt`, through the interface `src/nhflow_moving_wall.h`: the projection
    of every stage is repeated until water and CORAL agree on the velocities of the fabric (`coral_iqn_ils`), no added mass, no
    drag coefficients; output `REEF3D_CORAL/coral_wall_<name>.dat`. Explicit schemes (A 510 2, 3), A 520 1 (2 is switched), 3D, one
    Cartesian grid; without `fluid_body`, X 330 and sharp hulls. Checkpoints: bitwise on the same ranks. Panels about as large as the cells, the bag at least about
    8 cells wide; the drag in a current comes out too low on such grids (validation 75)
  * `coral_membranes.h/.cpp`, `coral_membrane.h`, `coral_membrane*.cpp`: the membranes of ctrl.txt (`X 330 1`, `membrane.dat`): box, cylinder,
    cylinder on a cone; fixed, on a floating body, or flexible with their own collar; a porous layer, porous links or sharp walls.
    The flexible fabric is a tension-only spring network, solved to the end in every step (`structure/coral_fabric_step`); it lies
    on the bed where it reaches it. `membrane.dat` is checked against itself and the grid; a run whose loads are no numbers stops.
    Checkpoints (P 48, I 45; `coral_membrane_ckpt.cpp`): bitwise on the same ranks; `membrane.dat` has to give the same mesh and
    structure, stiffness and moorings may change; the time series goes on in the same file
* fish (`coral_cages.h/.cpp`, `fish_cage.h` in `src/`): the forces (X 340) and the oxygen (C 30) of a school inside a net named by
  `fish <net>` move and deform with it; a fish with a brain (X 193) sees the nets
* `coral_sixdof_mooring.h/.cpp`, `coral_sixdof_net.h/.cpp`: the mooring lines (X 310) and nets (X 320) of ctrl.txt on CORAL's
  elements: catenary, implicit dynamic line, spring; rigid and flexible nets. Semi-implicit NHFLOW (A 510 11/12/13): the nets
  and the floating body are solved together within the time step (`sixdof_obj_nhflow::net_onestep`)
* record and replay: `fluid_coupling record <file>` writes every fluid input into
  `REEF3D_CORAL/<file>`; the standalone `CORAL` replays it without the fluid (a changed structure
  with the same fluid points and strips: a tower, an RNA, a controller study on the same loads)
* LAGOON store (`P 18`): the nets (`particles/coral_net`, role net, `Tension` per twine), the mooring lines and ropes (`particles/coral_mooring`, role mooring, hawsers too, `Tension` at the points, each segment a line cell with its line number) and the
  shape of the structure (`particles/coral_structure`, role structure, triangles: `coral/io/coral_shape.h`; the CORAL
  body of each point, the part of each triangle: 1 hulls and members, 2 beam elements, 3 blades, 4 hub and nacelle),
  and the bodies with a shape (`shape <body> stl ...`) as rigid bodies (`bodies/nhflow_body` etc., the set LAGOON plays as floating bodies; beside
  the fluid solver's own 6DOF bodies in the same set, numbered after them, at their outputs; in `bodies/coral_body`, which
  LAGOON then does not play, when CORAL's bodies follow the fluid by a lag: the mesh once, the motion
  per output; in the time of the fluid an output is written once CORAL is the lag past it, so the last lag seconds of a
  run have none; not continued after a restart)
  in the store of the fluid solver, in its frame (`fluid_coupling origin`), at the outputs of the 6DOF bodies; without
  6DOF bodies (`X 10 0`, e.g. a farm on the sampled kinematics of FNPF) at the outputs the bodies would have (FNPF and
  NHFLOW: `P 181`/`P 182` and the windows `P 185`, with `P 19 1` `P 20`/`P 30`; CFD: `P 20`/`P 30`, windows `P 35`),
  continued after a restart
* `coral_sixdof_pto.cpp`: the PTO of the REEF3D 6DOF body of FNPF and NHFLOW (ctrl.txt X 500 - X 508;
  members of `sixdof_obj`, formerly `6DOF_obj_pto.cpp`): joint, elements and controllers from
  `pto/`, the stage times and energy weights of the body's Runge-Kutta scheme, the linearly implicit
  end stops (X 500 2), the stability check and `REEF3D_6DOF_pto_<n>.dat`

## Planned

* several rigid NHFLOW bodies (X 10 1; ship waves X 10 3 have them), CFD bodies with the subcycling of the mesh refinement (G 7 1)
* strong coupling with the fluid where needed: sub-iterations (Aitken, IQN-ILS)
* actuator line and actuator disk in the air phase
* adapters to existing REEF3D code until it moves into CORAL: `beam.h`, `6DOF_obj_*`
* MPI: the structural system is solved on every rank after one reduction of the loads

## May include from

everything in CORAL, REEF3D headers, MPI
