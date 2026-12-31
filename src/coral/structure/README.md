# CORAL: structure/

Structural elements.

## Content

* `coral_spring.h/.cpp`: spring-damper between two points (tether: tension-only, pretension; a rope that breaks at its break tension; an end on the ground that moves on its own, `core/coral_anchor.h`, e.g. a cleat on a floating pontoon); the rigid body itself is in `core/`
* `coral_linear6.h/.cpp`: linear 6x6 stiffness and damping against the ground about a reference point (linearized mooring, foundation matrix)
* `coral_beam.h/.cpp`: co-rotational 3D beam element between two bodies (frame nodes or rigid bodies, with offsets): element frame from the chord and the mean of the end triads, local Timoshenko stiffness (EA, EI about both axes, GJ, shear GA; GA = 0 gives Euler-Bernoulli), stiffness-proportional damping β; strain matrix B analytic (spin of the element frame, inverse left Jacobian of SO(3)), analytic tangent (material and geometric stiffness by differences of -Bᵀf, damping -β BᵀKB); `beam_section` with `tube()` (thin-walled κ = 0.5) and `blend()` for tapered members; `beam_sensor`: the section loads at end a of an element as output channels, with the weight and inertia of the half element lumped at that end (`beam_sensor` keyword)
* `coral_frame.h/.cpp`: members of n elements between two points, tapered or not; nodes are 6-DOF bodies named `<member>:<i>` and shared between members that meet; ends on the ground or on a rigid body (its half element becomes a point mass of the body); lumped mass (translation and rotary inertia per node)
* `coral_superelement.h/.cpp`: Craig-Bampton superelement of linear Timoshenko members (consistent mass, rotary inertia): ends on the ground clamped, ends on rigid bodies are the interface (rigid transition piece), Guyan shapes plus n fixed-interface modes as generalized coordinates, consistent gravity, modal and stiffness-proportional damping, analytic tangent; the nodes are material points (recovered motion for Morison loads, VTP output); fixed reference frame (fixed-bottom substructures)
* `coral_modal.h/.cpp`: structural modes as generalized coordinates (`modal`): modal mass, stiffness m w^2 and damping 2 zeta m w per mode, analytic tangent; the flexible modes of a hull whose rigid motion is a body of the model, their shapes the generalized modes of the hydrodynamic database (`panel/coral_panel_modes.h`, `hydro ... modal <name>`); from a linear analysis' `mode_shapes.dat` (frequency and modal mass), a uniform free-free beam (modal mass a quarter of the beam's, w = (beta_n/L)^2 (EI/m')^(1/2)), or given; channels `<name>_q<j>` and sensors (sums of factors times the coordinates; `moment <s> <x> <EI>`: the vertical bending moment EI d theta_y/dx at a section, for the modes of a file or of a beam). Linear, no coupling to the body's inertia (dry modes of a free structure are orthogonal to its rigid motion) and no weight. Unit tests: `coral_hydro_test` (heave and a mode coupled through A_inf and C: periods 4.25616 and 0.84248 s against 4.25607 and 0.84246 s of the eigenvalues), `coral_beam_test` (free-free member of 40 elements: 7.769 Hz against Euler-Bernoulli's 7.821 Hz, modal mass 0.2527 of the beam's)

* `coral_drivetrain.h/.cpp`: drivetrain of a wind turbine: gearbox ratio, generator inertia (on the rotor body, or on a body of its own with the torsion spring and damper of the low-speed shaft), generator torque laws (constant, induction-generator slip, k omega^2 with a cap, a command from a controller), electric power with an efficiency
* `coral_pitch_actuator.h/.cpp`: blade pitch actuators: second-order drives of the pitch joints to a command (constant, a table in time, or per blade from a controller), stiffness and damping from the blade's pitch inertia, natural frequency and damping ratio
* `coral_blade_table.h/.cpp`: distributed structural properties of a blade (fraction of the span, pitch axis, structural twist, mass per length, flap and edge stiffness) from ElastoDyn's blade file (the columns by the header's names: with or without PitchAxis) or a plain table

## Planned

* nonlinear springs and dampers
* full 6x6 cross-section stiffness and mass (composite blades, bend–twist coupling), consistent mass
* superelements in a floating frame of reference (floating substructures, fast blades and towers); `modal` is the modal body with the hydrodynamics of a database, without inertial coupling to large rotations

## May include from

`core`
