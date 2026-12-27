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

Water on a rock: drag (`Cd` 1.0), lift (`Cl` 0.4), the pressure of the accelerated water and added mass (`Ca` 0.5), with the velocity of waves, current
and `pile_flow` at its top, times how much of it is seen from above and how far it stands out of its neighbours.

```
bathymetry level 0
rocks bed file dem.txt current_profile current.txt output rocks.bin 0.05
```

Channels `<name>_vmax` (fastest rock), `_nmoved` (rocks moved by more than half their size since the start or their release), `_dmax`, `_Fline` (largest force of the lines on one rock),
`_pen` (overlap), `_iter`. Unit test `Regression/unit/coral_rock_test.cpp`; validation CORAL/validation "cable on DEM rocks".

## Limits

* The rocks do not act on the water, and the sand below them is a wall: no erosion, no sinking of rocks into the sand.
* The coefficients of the water on a rock are typical values, not fitted. For the flow between resolved rocks: REEF3D::CFD or NHFLOW with REEF3D::DEM.
* The coupling is explicit over a step: it needs rocks that are not much lighter than the mass of line that lies on them.

## May include from

`core`, `hydro`, `mooring`, and `dem_core.h` of `src/`
