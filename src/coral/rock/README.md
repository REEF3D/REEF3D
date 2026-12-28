# CORAL: rock/

Movable rocks under, beside and on the dynamic lines: the scour protection of a monopile with its cable, a second rock layer (berm) dumped on
the cable. The rocks are the discrete elements of REEF3D::DEM (`src/dem_core`: rigid particles of any shape, STL included, with non-smooth
contact dynamics); that code has no flow solver in it, so it is part of the standalone CORAL too.

## Content

* `coral_fluid_rocks.h/.cpp`: `fluid_rocks` (`rocks <name> fluid`): the stones that REEF3D::DEM moves in the resolved water of REEF3D::CFD or NHFLOW, as the lines see them.
* `coral_rock_index.h/.cpp`: which rocks are near a point, their planes there, the height on which a tube lies.
* `coral_rock_bed.h/.cpp`: `rock_bed`: reads the rocks (a `dem.txt` of REEF3D::DEM with release times for rocks that are dropped), moves them after every
  step of CORAL under weight, buoyancy, the lines, waves and current, writes their positions and rotations; checkpoints; `frozen`: the same rocks, held.
* the line's side of the contact: `mooring/coral_obstacles.h` (what a line asks for), `mooring/coral_mooring_obstacles.cpp` (its forces).

## How the lines and the rocks act on each other

One step of CORAL (10 ms for rocks of some 50 kg):

1. every node and segment of a line takes the surfaces of the rocks close to it (level sets) as planes that move with the rocks,
2. the line makes its step on them: a spring `kb d l` and a damper `cb` normal to the surface, stick and slip along it with the friction of the line,
3. the rocks get the impulse of that step, move, and push each other.

With pebbles that are light against the contact of the line (`(cb + kb dt) d l dt`), the explicit exchange would shake them; they get the missing
inertia while a line touches them. A rock due for release waits until its place is free.

Water on a rock: drag (`Cd` 1.0), lift (`Cl` 0.4), the pressure of the accelerated water and added mass (`Ca` 0.5), with the velocity of waves, current
and `pile_flow` at its top, times how much of it is seen from above and how far it stands out of its neighbours, and how much of it is under the water
surface. Inside REEF3D with `fluid_kinematics` the water is sampled from the resolved fluid at every rock that can move.

```
bathymetry plane 0
rocks bed file dem.txt current_profile current.txt output rocks.bin 0.05
```

`output vtp <dt>` shows lines and rocks in ParaView (kind 9). The contact search and the sweeps of the solver use the threads of the standalone CORAL (up to 8;
the results do not depend on their number).

Channels `<name>_vmax` (fastest rock), `_nmoved` (rocks moved by more than half their size since the start or their release), `_dmax`, `_Fline` (largest force of the lines on one rock),
`_pen` (overlap), `_iter`. Unit test `Regression/unit/coral_rock_test.cpp`; validation CORAL/validation "cable on DEM rocks".

## Limits

* The rocks of `rock_bed` do not act on the water, and the sand below them is a wall. With `rocks <name> fluid` they do, and the sand can scour (below).
* The coefficients of the water on a rock are typical values, not fitted. For the flow between resolved rocks: REEF3D::CFD or NHFLOW with REEF3D::DEM.
* The coupling is explicit over a step. Light rocks (above) are held back by the added inertia; halve the step to see whether it matters.
* Lines and their free points (anchors, clump weights, as spheres of their contact radius) touch the rocks; bodies pass through them.
* A line touches the rocks at 2 to 8 points per segment, at most half a diameter apart. Against the exact path of a rigid pipe over the same stones (CORAL/validation 124)
  the mean sideways force is right within 4 %, its 95 % level within 9 %; single peaks are off by up to 23 %, with twice as many points too.

## In the resolved water of REEF3D

```
fluid_kinematics
bathymetry fluid
rocks bed fluid
mooring cable dynamic ... no_static
```

(`bathymetry fluid`: the bed of NHFLOW, also when it scours, S 10 1; in CFD `bathymetry plane`) in `coral.txt` (Z 40 1), with REEF3D::DEM (E 10 1, `dem.txt`; E 11 2: stones resolved by the grid, five cells across or more) in CFD or NHFLOW. In a fluid
step the DEM moves the stones with the loads of the lines from the step before, the water is solved with the stones in it, then CORAL goes over the
same time on stones that move with that velocity. `coral_dem_link` (in `reef3d/`) passes stones and loads on, on any number of ranks, and saves
the loads that wait in the checkpoints. The water does not see the lines (their drag comes from the sampled velocity).
With a slack line the static start may slide off the stones, as it knows no friction: `no_static`.

## May include from

`core`, `hydro`, `mooring`, and `dem_core.h` of `src/`
