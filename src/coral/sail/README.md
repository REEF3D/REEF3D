# CORAL: sail/

Sails of cloth: they take their shape from the wind, the cut, the stretch of the cloth and the trim.

## Content

* `coral_sail_rig.h/.cpp`: `sail_rig`: the fabric of `aqua/` (`coral_net`: membrane triangles with wrinkling) cut to the sections of
  a `sail ... shape <file>`, on the mast or on a stay with pretension, with boom, battens and sheets (fixed length or a table). It is
  a `flexible_sail` of `aero/coral_sail_lattice`: after every converged step the lifting line takes over shape and velocity of the
  cloth and gives, with the vortex lattice, the pressure for the next step. The change of the lift with the velocity of the cloth and the
  mass of the air that moves with it (some ten times that of the cloth) are implicit in CORAL's equations, so the lag of one step
  in the rest of the pressure stays stable. A turning chord meets the mass of the air (M U dv/dx), as with rigid sections. Static equilibrium: shape and pressure by fixed-point iteration (Aitken);
  `static rig`: with the bodies held at their place and speed, for a yacht under way.

Keywords `sail_cloth`, `sail_sheet`: `io/coral_input.h`. Unit test `Regression/unit/coral_sail_cloth_test.cpp`; validation "Sailing and
Wind Propulsion" 06 and 07.

```
lift_section soft polars 0 p00.txt 0.12 p12.txt 0.15 p15.txt flip
sail main body yacht section soft shape main.txt elements 20 panels 10
sail_cloth main Et 5e5 mass 0.35 rows 12 cols 8 boom 5e6 8 battens 4 200
sail_sheet sheet sail main body yacht to -4.4 0.0 1.3 EA 5e5
```

## Limits

* The shape in the file is the sail without stress. A measured flying shape is already stretched: small at the stiffness of sailcloth.
* The pressure over the cloth is that of a steady flow at every instant, plus lift by the cloth's velocity and added mass: the start of the
  flutter of a leech is an estimate.
* No contact of the sail with shrouds, mast or itself; the bend of the mast is not in it (mast: a rigid body).

## Planned

* mast that bends (`structure/`), halyard and cunningham, spinnakers
