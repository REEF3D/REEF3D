# CORAL: structure/

Structural elements.

## Content

* `coral_spring.h/.cpp`: spring-damper between two points (tether: tension-only, pretension; a rope that breaks at its break tension; an end on the ground that moves on its own, `core/coral_anchor.h`, e.g. a cleat on a floating pontoon; with `EA_curve` a hawser from its table of strain and tension; released at `break_time`); the rigid body itself is in `core/`
* `coral_curve.h`: a force curve from a table or a power law, with its work in closed form (fenders, hawsers)
* `coral_contact.h/.cpp`: unilateral contact of a point of one body with a surface of another (`contact`): a plane or a rectangle of it (fenders between ships, deck supports, grillages, sway fenders) or a cone with a seat (leg mating units, guides); normal force from a table or k d^p with the dissipation of Hunt and Crossley (no jump at touch-down, no tension), friction with stick and slip (a tangential spring anchored in both bodies up to mu N, no creep), lift-off and landing; both bodies loaded at the same point
* `coral_winch.h/.cpp`: a wire on a winch (`winch`): hoisting by speed intervals with ramps or a table, stiffness with the wire out and the crane's in series, constant tension solved within the step up to the winch's speed, heave compensation of the tip or relative to a point of another body, break tension, quick release
* `coral_mass_transfer.h/.cpp`: mass moved in time between points of two bodies (`transfer`): cargo from ship to ship, ballast from the sea; weight and inertia (not the momentum of the mass on its way, no free surfaces)
* `coral_hawser.h/.cpp`: a berthed ship's mooring line above the water (`hawser`), from a chock to a bollard: a straight elastic line that only pulls, its load-elongation curve in series with that of a tail, pretension, a damper while taut; the winch: a brake that slips at its holding capacity, or a constant-tension winch (dead band, drum speeds), both as a return mapping inside the implicit step; parting at the breaking load. Its weight is left out (short, highly tensioned lines)
* `coral_fender.h/.cpp`: a fender between the quay (or a body) and the plane side of a ship (`fender`): the reaction from a performance curve (or the generic curve of a cone fender, or linear), the share of it lost on the way back, friction along the side (a shear spring up to mu R, then sliding), a warning beyond the rated deflection; drawn as a tube that shortens. No angular berthing correction, no velocity or temperature factors (put them into the curve)
* `coral_linear6.h/.cpp`: linear 6x6 stiffness and damping against the ground about a reference point (linearized mooring, foundation matrix)
* `coral_beam.h/.cpp`: co-rotational 3D beam element between two bodies (frame nodes or rigid bodies, with offsets): element frame from the chord and the mean of the end triads, local Timoshenko stiffness (EA, EI about both axes, GJ, shear GA; GA = 0 gives Euler-Bernoulli), stiffness-proportional damping β, viscous damping of the section (`beam_damping`: per rate of axial strain, shear, torsion and bending); strain matrix B analytic (spin of the element frame, inverse left Jacobian of SO(3)), analytic tangent (material and geometric stiffness by differences of -Bᵀf, damping -β BᵀKB); `beam_section` with `tube()` (thin-walled κ = 0.5) and `blend()` for tapered members; `beam_sensor`: the section loads at end a of an element as output channels, with the weight and inertia of the half element lumped at that end (`beam_sensor` keyword)
* `coral_frame.h/.cpp`: members of n elements between two points, tapered or not; nodes are 6-DOF bodies named `<member>:<i>` and shared between members that meet; ends on the ground or on a rigid body (its half element becomes a point mass of the body); lumped mass (translation and rotary inertia per node)
* `coral_superelement.h/.cpp`: Craig-Bampton superelement of linear Timoshenko members (consistent mass, rotary inertia): ends on the ground clamped, ends on rigid bodies are the interface (rigid transition piece), Guyan shapes plus n fixed-interface modes as generalized coordinates, consistent gravity, modal and stiffness-proportional damping, analytic tangent; the nodes are material points (recovered motion for Morison loads, VTP output); fixed reference frame (fixed-bottom substructures)
* `coral_modal.h/.cpp`: structural modes as generalized coordinates (`modal`): modal mass, stiffness m w^2 and damping 2 zeta m w per mode, analytic tangent; the flexible modes of a hull whose rigid motion is a body of the model, their shapes the generalized modes of the hydrodynamic database (`panel/coral_panel_modes.h`, `hydro ... modal <name>`); from a linear analysis' `mode_shapes.dat` (frequency and modal mass), a uniform free-free beam (modal mass a quarter of the beam's, w = (beta_n/L)^2 (EI/m')^(1/2)), or given; channels `<name>_q<j>` and sensors (sums of factors times the coordinates; `moment <s> <x> <EI>`: the vertical bending moment EI d theta_y/dx at a section, for the modes of a file or of a beam). Linear, no coupling to the body's inertia (dry modes of a free structure are orthogonal to its rigid motion) and no weight. Unit tests: `coral_hydro_test` (heave and a mode coupled through A_inf and C: periods 4.25616 and 0.84248 s against 4.25607 and 0.84246 s of the eigenvalues), `coral_beam_test` (free-free member of 40 elements: 7.769 Hz against Euler-Bernoulli's 7.821 Hz, modal mass 0.2527 of the beam's)
* `coral_shell.h/.cpp`: thin shells and plates: co-rotational triangles on 6-DOF nodes, Felippa's optimal membrane triangle with drilling freedoms and the discrete Kirchhoff triangle DKT for bending; quadrilaterals as the mean of their two divisions; material (E, nu, t, rho) or membrane and bending stiffness and mass per area (floating structures as equivalent plates); `fabric`: constant-strain membrane for cloth and foil; analytic strain matrix, stiffness-proportional damping; Newton with the geometric stiffness of linearly predicted membrane forces (mixed integration points, Magisano et al. 2017); resultants and von Mises stress per cell, displacement sensors. Unit test `coral_shell_test`: patch tests, square plates against Timoshenko (16 x 16: -0.4 % simply supported, +0.5 % clamped), Scordelis-Lo roof (+0.3 %), pinched cylinder (-0.5 %), roll-up into a circle (exact), free plate frequencies (Leissa; 12 x 12: 1 - 3.4 % low, lumped mass)
* `coral_shell_mesh.h/.cpp`: meshes of plates, cylinders (open, flat or conical bottom) and from files (.obj, .stl); nodes `<shell>:<i>`, lumped mass, clamped and held nodes, nodes on rigid bodies, names for nodes (moorings, springs)
* `coral_drivetrain.h/.cpp`: drivetrain of a wind turbine: gearbox ratio, generator inertia (on the rotor body, or on a body of its own with the torsion spring and damper of the low-speed shaft), generator torque laws (constant, induction-generator slip, k omega^2 with a cap, a command from a controller), electric power with an efficiency
* `coral_pitch_actuator.h/.cpp`: blade pitch actuators: second-order drives of the pitch joints to a command (constant, a table in time, or per blade from a controller), stiffness and damping from the blade's pitch inertia, natural frequency and damping ratio
* `coral_blade_table.h/.cpp`: distributed structural properties of a blade (fraction of the span, pitch axis, structural twist, mass per length, flap and edge stiffness) from ElastoDyn's blade file (the columns by the header's names: with or without PitchAxis) or a plain table
* `coral_strip.h/.cpp`: a thin flexible strip in a resolved flow, clamped at its foot (REEF3D::CFD `Z 10`, through `reef3d/coral_strips`): a chain of `coral_beam` elements with surface points that each carry the fluid of a layer of one cell; direct forcing with the layer as added mass, implicit, momentum exchanged exactly; time and impulse in the stages of low-storage and of averaging (SSP) Runge-Kutta schemes. Unit test `coral_strip_test`: deflection small (-0.7 % with 10 elements) and large (elastica, within 0.2 %), torsion, first frequency with the water (+0.2 %), damping ratio (+0.2 %), the same motion with four Runge-Kutta schemes (within 0.4 %)
* `coral_rodtree.h/.cpp`: branching flexible rods (soft corals, gorgonians, vegetation, soft marine growth), from `rodtree.dat` (REEF3D `Z 20`, through `reef3d/coral_rodtree_link`): rigid cylinders joined by elastic 6-DOF joints, clamped roots, drag, added mass, buoyancy, polyps, contact with vertical cylinders, representative colonies; dynamic (linearly implicit Euler with sub-steps), quasi-static or rigid. Its own solver instead of `coral_beam` and `core/coral_timeint`: analytic joint Jacobians and one block elimination along the tree per sub-step, O(n), for canopies: 6400 elements 0.8 ms per sub-step on one core. Unit test `coral_rodtree_test`: deflection, frequency, elastica, reconfiguration in a current, implicit against explicit, tree solver against sparse LU, quasi-static against dynamic

## Operations with several bodies

Ship-to-ship transfer, float-over and crane lifts are set up from `contact`, `winch`, `spring ... EA_curve` and `transfer`
on bodies with one common hydrodynamic database (`hydro ... panel ... panel ... bodies a b`, with `gap_lid` for the water between
the hulls, panel/README.md) or on the bodies of the resolved fluid (`fluid_body`). A fender between two ships, a deck
support, a leg mating unit, a crane wire and ballast:

```
contact f1 a mother 40 24 1.5 b daughter plane 40 28.5 1 normal 0 -1 0 size 120 10 along 1 0 0 radius 4.5 curve fender.dat mu 0.15
contact d1 a deck -30 -12 20 b barge plane -30 -12 20 normal 0 0 1 k 3e8 chi 2 mu 0.2
contact l1 a deck -35 -25 18 b ground cone -35 -25 16.4 seat_radius 0.4 angle 30 height 1.2 radius 0.3 k 2e8 seat_k 4e8 chi 2
winch   h  a vessel 0 40 75 b hook 0 40 31 EA 2e9 k_a 4e7 T0 2e5 hoist 0.1 from 100 until 400 ramp 5 compensate 0.9 until 150 to barge 0 40 3
transfer b from ground to barge 0 0 -3 mass 2.4e7 start 100 duration 3600
```

Time step: the contact's (k/m)^(1/2) h of about 0.3 or less (a deck of 8000 t on supports of 1.2e9 N/m: 0.02 s). Unit test
`Regression/unit/coral_multibody_test.cpp`; validations 60 - 63 (Dropbox, CORAL/validation).

## Planned

* contact between surfaces of general shape (two hulls), wires over sheaves on several bodies
* shells: transverse shear (thick plates), wrinkling of fabrics, consistent mass, composite sections
* hawsers: weight and sag of long wires, friction in the chock
* full 6x6 cross-section stiffness and mass (composite blades, bend–twist coupling), consistent mass
* superelements in a floating frame of reference (floating substructures, fast blades and towers); `modal` is the modal body with the hydrodynamics of a database, without inertial coupling to large rotations

## May include from

`core`
