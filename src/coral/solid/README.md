# CORAL: solid/

Structures as volumes: stresses, damage, failure and collapse of solids, for REEF3D's `Z 30` (CFD and NHFLOW, input `fem.dat`)
through `reef3d/coral_fem_link`. Slender and thin structures belong to `structure/` (beams, shells).

## Content

* `coral_fem_solid.h`, `coral_fem_solid*.cpp`: explicit total-Lagrangian finite elements (class `fem_solid`), with a time
  integration of its own (central differences, lumped mass, sub-steps in the step of the fluid) instead of `core/coral_timeint`
  * `coral_fem_solid`: set-up, time loop, rigid bodies; `_read`: keywords of `fem.dat`; `_mesh`: hexahedra from boxes and
    closed STL surfaces; `_element`: hex8 with full or one-point integration, elastic, J2 plasticity, concrete with
    reinforcement; `_contact`: ground, walls, fragments and debris; `_dist`: the solid shared by the ranks; `_tools`: material
    presets, settling, natural frequencies, checks; `_print`: VTU
  * OpenMP threads when the build has them, the same result with any number of threads and ranks

Unit test `Regression/unit/coral_fem_test.cpp`: cantilever, objectivity, plasticity, crack energy, contact, collapse, debris,
reinforced column, threads and ranks.

## Planned

* solids on CORAL bodies (`coral.txt`), e.g. a concrete foundation or a float with stresses in a model of the whole structure

## May include from

`core`
