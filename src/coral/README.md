# REEF3D::CORAL

**C**oupled **O**ffshore **R**otor **A**nalysis and **L**oads: the structural solver of REEF3D for
offshore wind (fixed and floating), wave energy and aquaculture, built natively in REEF3D.

CORAL holds everything that moves, deforms or carries a load: rigid and flexible bodies, joints,
mooring lines, power take-offs, controllers, foundations, and the aerodynamic and engineering
hydrodynamic loads on them. The fluid comes from REEF3D's own solvers (CFD, NHFLOW, FNPF, SFLOW) or,
without a fluid grid, from CORAL's own wave and wind kinematics.

Architect: Hans Bihs

## Folders

| folder | content |
|---|---|
| `core/` | types, rotations, the multibody model (bodies, nodes, DOF numbering), constraints and joints, assembly, time integration (generalized-α), linear solvers |
| `structure/` | structural elements: rigid body, point mass, spring/damper, contact (fenders, supports, mating cones), winch, mass transfer, berthed ship's mooring lines on winches and fenders, nonlinear beam, linear frame, thin shells and plates, modal body, Craig-Bampton superelement, drivetrain |
| `linear/` | eigenanalysis, linearisation about an operating point, Campbell diagrams, multi-blade coordinate transform |
| `wind/` | wind fields: steady and sheared inflow, IEC gusts and direction changes, turbulence generation (Kaimal, Mann), field interpolation |
| `aero/` | airfoil polars, blade element momentum with corrections, dynamic inflow, dynamic stall, tower and nacelle influence; later vortex wake |
| `control/` | wind turbine controller (torque, pitch, peak shaving, floating feedback, individual pitch), pitch and yaw actuators, brakes, faults, tuned mass dampers, wave energy controllers; dynamic positioning with thrusters |
| `hydro/` | engineering hydrodynamics: hydrostatics, Cummins equation and radiation state-space models, wave excitation, drift forces, Morison, MacCamy–Fuchs, slamming, nonlinear Froude–Krylov loads, long waves and passing ships on a moored hull, the hydrodynamic database |
| `panel/` | linear radiation/diffraction panel solver that writes the hydrodynamic database (alternative to computing it with REEF3D's wave solvers); wave resistance and motions of a ship at speed, the resistance also with nonlinear waves; linear waves at floating breakwaters (2D sections) and in the plan of a harbour |
| `mooring/` | quasi-static and dynamic lines, seabed contact and friction, buoys, clump weights, anchors, winches; lines that clash and shelter each other, flow and slugs inside |
| `rock/` | movable rocks under and on the lines (scour protection, rock berm on a cable) with the discrete elements of REEF3D::DEM |
| `pto/` | power take-offs in joints or between two points: linear, Coulomb, end stops, losses, hydraulic (cylinder, valves, accumulators, motor), electrical generator (gear, efficiency map, permanent-magnet machine), wave energy controllers (latching, declutching, tuned, gain schedule, user library, MPC), prescribed joint motion and force |
| `soil/` | foundations: p-y, t-z and Q-z springs, apparent fixity, 6x6 foundation matrices |
| `ice/` | ice loads on structures |
| `solid/` | solids as volumes: elastic, plastic, concrete damage, failure and debris; elastic solids as parts of a model (tower section, joint, padeye) |
| `heli/` | a helicopter that lands on a deck that moves: rotor in ground effect and its jet on the deck, oleo struts, pilot |
| `sail/` | sails of cloth: the fabric of `aqua/` under the pressure of the sails in `aero/`, on mast or stay, with sheets, boom and battens |
| `aqua/` | aquaculture: nets, ropes, fabric of closed cages and skirts, floating collars, enclosed water, wakes between nets, contact, biofouling, wind on what is above the water, a ship alongside, crowding, feeding, vehicles |
| `acoustic/` | underwater sound of moving surfaces (propeller blades, surfaces around them): Ffowcs Williams-Hawkings in the time domain, levels, spectra and directivity; broadband sound of blades in turbulence and of their trailing edges from models, of sheet cavitation from an empirical formula; what a rigid hull adds to the tones (boundary elements) |
| `prop/` | propellers: geometry, steady and unsteady panel method, wake field of the ship, synthetic turbulence, sheet cavities, as a load on a body |
| `io/` | CORAL input file, model description, readers of the data formats CORAL uses, time-series and VTP output |
| `loadcase/` | load case definitions and batch runs (NS 9415 for fish farms; planned: IEC 61400-1/-3 design load cases, wave energy power matrices) |
| `post/` | fatigue damage, damage-equivalent loads, extremes of results, the fatigue of cables over several sea states |
| `reef3d/` | the link to REEF3D: driver hook, fluid interfaces (CFD, NHFLOW, FNPF), loads from the resolved fluid, body motion back to the fluid, adapters to existing REEF3D code (6DOF, mooring, PTO) |
| `app/` | standalone CORAL executable (no fluid grid); not part of the REEF3D build: `CORAL coral.txt` runs it, `CORAL coral.txt check` only reads it (the model built, the panel solver's work left out; errors with their line, exit 1), `CORAL coral.txt replay <journal>` replays a coupled run |

Each folder has a README with its scope and planned content.

## Layers

```
            reef3d/                app/
               |                     |
   io/   loadcase/   post/  <--------+
               |
  structure/ linear/ wind/ aero/ control/ hydro/ panel/ mooring/ rock/ pto/ soil/ ice/ aqua/ heli/ solid/ sail/ acoustic/ prop/
               |
             core/
```

A folder includes only from itself and the folders below it:

| folder | may include from |
|---|---|
| `core` | `core` |
| `structure`, `wind`, `control`, `hydro`, `acoustic`, `prop` | `core` |
| `solid` | `core`, `hydro` (wave kinematics) |
| `linear`, `pto`, `soil`, `ice` | `core`, `structure` |
| `mooring` | `core`, `structure`, `hydro` (wave kinematics) |
| `rock` | `core`, `hydro`, `mooring`, and `dem_core.h` of REEF3D::DEM (no flow solver in it) |
| `aqua` | `core`, `structure`, `hydro`, `mooring`, `wind` |
| `heli` | `core`, `structure`, `wind` |
| `sail` | `core`, `structure`, `wind`, `aero`, `hydro`, `mooring`, `aqua` |
| `aero` | `core`, `structure`, `wind` |
| `panel` | `core`, `hydro` |
| `io` | all physics folders |
| `post` | all physics folders, `io` |
| `loadcase` | all physics folders, `io`, `post` |
| `app` | everything except `reef3d` |
| `reef3d` | everything, and REEF3D's own headers |

Only `reef3d/` includes REEF3D headers (`lexer.h`, `fdm.h`, `ghostcell.h`, ...) and MPI.
Everything else builds without REEF3D and without MPI, so it can be unit tested and run on
its own. `Regression/unit/coral_layering_check.py` checks these rules.

## Conventions

* Namespace `coral`; REEF3D-facing classes in `reef3d/` are named `coral_...` like the rest of REEF3D.
* File names `coral_<topic>.h/.cpp`, unique across all folders (the build puts objects of several
  folders side by side).
* Includes with the path from `src/`: `#include"coral/core/coral_types.h"`.
* No non-constant static data (`Regression/unit/static_check.py` covers `src/coral/` as well).
* SI units, right-handed coordinates, z up, origin at the still water level unless stated.
* Every new kernel gets a unit test in `Regression/unit/` and, where a reference exists, a
  validation case.

## Reuse of existing REEF3D code

CORAL does not copy existing code. The 6DOF force integration on the body surface (`6DOF_obj_*`) is used
through adapters in `reef3d/`. The 6DOF bodies of FNPF and NHFLOW can be
driven by CORAL (`fluid_body`): REEF3D keeps the geometry and the loads, CORAL the equations of motion
(for NHFLOW, which has no instantaneous added mass, with an artificial added mass for light bodies).
SFLOW hands the depth-averaged velocity and the surface to CORAL's points (`fluid_kinematics`, one-way), e.g. the
water along a moored ship while another one passes on the grid (`hull_flow`). One-way, FNPF and NHFLOW hand their body loads (`fluid_body ... one_way`, `fluid_member`) and the
resolved velocity and surface at CORAL's points (`fluid_kinematics`) to CORAL, and a journal of
this input replays a run without the fluid (`fluid_coupling record`, `CORAL coral.txt replay`). Moved so far: the PTO joint,
elements and controllers of the 6DOF bodies (formerly `6DOF_pto_*`, now `pto/coral_pto_*`; the
6DOF side of X 500 - X 508 is `reef3d/coral_sixdof_pto.cpp`), and the mooring lines (X 310) and nets (X 320) of the 6DOF
bodies, rewritten in `aqua/` and `mooring/` (adapters `reef3d/coral_sixdof_mooring`, `reef3d/coral_sixdof_net`). The flexible strips of CFD (`Z 10`) are rewritten on
CORAL's beams (`structure/coral_strip`, `reef3d/coral_strips`), the rod trees (`Z 20`: `structure/coral_rodtree`,
`reef3d/coral_rodtree_*`) and the FEM solids (`Z 30`: `solid/`, `reef3d/coral_fem_*`) moved with their own solvers. Without CORAL switched on, REEF3D
runs as before.

## Roadmap

1. Core, rigid bodies, engineering hydrodynamics, hydrodynamic coefficients from REEF3D, PTO and
   mooring. First check: wave energy converters (RM3, OSWEC).
2. Structure: co-rotational frames with analytic tangents and sparse solvers, Craig-Bampton
   superelements, static equilibrium, eigenanalysis and linearisation, soil (API p-y, t-z, Q-z),
   Morison loads on flexible members; floating-frame superelements and modal bodies to follow.
3. Wind, aerodynamics and the native controller. Checks: OC3, OC4, IEA 15 MW (fixed and floating).
4. Coupling with the resolved fluid: CORAL drives the 6DOF bodies (FNPF first, then NHFLOW and CFD),
   PTO and mooring in CORAL, resolved kinematics for members and lines, flexible immersed geometry.
5. Load cases and post-processing; vortex wake, wind farms; marine operations with several bodies (contact, winches, mass
   transfer, damping lid in the gap: structure/README.md, panel/README.md).
