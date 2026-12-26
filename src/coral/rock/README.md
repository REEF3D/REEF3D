# CORAL: rock/

Movable rocks under, beside and on the dynamic lines: the scour protection of a monopile with its cable, a second rock layer (berm) dumped on
the cable. The rocks are the discrete elements of REEF3D::DEM (`src/dem_core`: rigid particles of any shape, STL included, with non-smooth
contact dynamics); that code has no flow solver in it, so it is part of the standalone CORAL too.

## Content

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
bathymetry level 0
rocks bed file dem.txt current_profile current.txt output rocks.bin 0.05
```

`output vtp <dt>` shows lines and rocks in ParaView (kind 9). The contact search and the sweeps of the solver use the threads of the standalone CORAL (up to 8;
the results do not depend on their number).

Channels `<name>_vmax` (fastest rock), `_nmoved` (rocks moved by more than half their size since the start or their release), `_dmax`, `_Fline` (largest force of the lines on one rock),
`_pen` (overlap), `_iter`. Unit test `Regression/unit/coral_rock_test.cpp`; validation CORAL/validation "cable on DEM rocks".

## Limits

* The rocks do not act on the water, and the sand below them is a wall: no erosion, no sinking of rocks into the sand.
* The coefficients of the water on a rock are typical values, not fitted. For the flow between resolved rocks: REEF3D::CFD or NHFLOW with REEF3D::DEM.
* The coupling is explicit over a step. Light rocks (above) are held back by the added inertia; halve the step to see whether it matters.
* Only lines touch the rocks: free points, clump weights, anchors and bodies pass through them.

## May include from

`core`, `hydro`, `mooring`, and `dem_core.h` of `src/`
