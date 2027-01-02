# CORAL: solid/

Structures as volumes: stresses, damage, failure and collapse of solids, for REEF3D's `Z 30` (CFD and NHFLOW, input `fem.dat`)
through `reef3d/coral_fem_link`. Slender and thin structures belong to `structure/` (beams, shells).

## Content

* `coral_fem_solid.h`, `coral_fem_solid*.cpp`: explicit total-Lagrangian finite elements (class `fem_solid`), with a time
  integration of its own (central differences, lumped mass, sub-steps in the step of the fluid) instead of `core/coral_timeint`
  * `coral_fem_solid`: set-up, time loop, rigid bodies; `_read`: keywords of `fem.dat`; `_mesh`: hexahedra from boxes and
    closed STL surfaces; `_element`: hex8 with full or one-point integration, elastic, J2 plasticity, concrete with
    reinforcement, on request (`aggregate <size>`, `rate` of the material) with the interlock of the grains in its cracks and strengths
    that grow with the strain rate; `_contact`: ground, walls, fragments and debris; `_dist`: the solid shared by the ranks; `_tools`: material
    presets, settling, natural frequencies, checks; `_print`: VTU
  * OpenMP threads when the build has them, the same result with any number of threads and ranks
* `coral_solid_part.h/.cpp`: an elastic solid as a part of a CORAL model (`solid` in `coral.txt`: tower section, joint, padeye, bracket,
  concrete column): the linear stiffness and the mass of the mesh reduced before the run to the motion of its interfaces with bodies and
  a few vibration modes (Craig-Bampton), in a frame that moves with the part, so on floating structures too; stresses at the surface
  (largest von Mises, points), surface in the VTP output. Small deformation, no failure, no change of the stiffness by the stresses
* `coral_solid_water.h/.cpp`: the water on its surface (`solid_water`), for concrete floaters and columns: hydrostatic pressure and that of the
  waves (CORAL's or sampled in REEF3D) up to the water surface, added mass and drag of a round column as a pressure around it; static
  shapes give the local stresses (hoop compression) that the few modes do not have
* `coral_breaking_solid.h/.cpp`: a solid that cracks, yields and breaks as a part of a model (`breaking_solid`): `fem_solid` in its own small
  steps between bodies that move and the implicit steps of the model, with the bodies that strike it (a ship's bow, a dropped object as a
  piece of the mesh). The bodies get exactly the impulse and the work of the solid. After the damage it can go on as an elastic part with the stiffness
  of what is left (`freeze`), for minutes of a damaged floater, and back to the finite elements for the largest loads (`thaw`). Checkpoints with cracks, fragments and the water
  inside: one collision, several storms
* `coral_breaking_water.h/.cpp`: the water on it (`solid_water` with its name): pressure on the surface as it is, buoyancy, drag and added mass of fragments
  and debris, flooding of cavities through the holes (orifice flow, a horizontal surface in the listing compartment, its weight and mass on the bodies)
* `coral_solid_mesh.h/.cpp`: its mesh, from the keywords of `fem.dat` (hexahedra from boxes and STL) or from Gmsh (tetrahedra with 10
  nodes). Hexahedra from STL leave small steps on curved surfaces: the stress at the edge of a hole in a plate 20 % off, with a Gmsh
  mesh 1 to 4 %

Unit test `Regression/unit/coral_solid_part_test.cpp`: stiffness, stresses and vibration against beam theory, a bar that flies and turns
(momentum, energy), weight at any attitude, tangent, Gmsh files. Validation 148: the lowest 19 m of the tower of the floating IEA 15 MW
turbine as a solid and as beams, the plate with a hole. Unit test `Regression/unit/coral_solid_water_test.cpp`: a floating block, a column in waves,
Morison's loads, hoop stresses. Validation 151: a floating concrete spar in irregular waves as a solid under the water's pressure and as beams with
Morison loads.

Unit test `Regression/unit/coral_breaking_solid_test.cpp`: a bar as a spring between bodies (period, amplitude, momentum), turning, weight, a blow in
free space against finite elements alone, strength and crack energy of concrete, a column that breaks. Validation 153: a ship against the concrete
column of a floater. Validation 156:
drop-weight tests on reinforced concrete beams (Saatci and Vecchio). Unit test `Regression/unit/coral_breaking_water_test.cpp`: pressure in waves, loose blocks and
debris that sink and float, a box that floods, a floating box with a flooded end. Validation 162: the column struck below the waterline, flooding and list. Validation 168:
the damaged floater in a storm.

Unit test `Regression/unit/coral_fem_test.cpp`: cantilever, objectivity, plasticity, crack energy, contact, collapse, debris,
reinforced column, threads and ranks.

## Planned

* breaking waves on it (slamming); air that cannot leave a flooding compartment
* the pressure of a resolved body of REEF3D (`fluid_body`) on the surface of a `solid_part`

## May include from

`core`, `hydro` (wave kinematics)
