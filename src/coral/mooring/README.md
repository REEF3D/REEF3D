# CORAL: mooring/

Mooring lines and cables.

## Content

* `coral_catenary.h/.cpp`: elastic catenary with a seabed portion and friction (fairlead forces from the fairlead position, profile, anchor forces)
* lines of several sections (chain-wire-chain, lazy-wave buoyancy sections): junction points without mass (`mooring_junctions`: their start on the catenary of the whole line; a run of three and more short sections, buoyancy modules with bare cable between them, is one section of their mean weight on the way to the static start); a floating line's catenary is the catenary of its net buoyancy upside down
* bending stiffness of cables and risers (`EI`: energy EI/l (1 - cos phi) at each inner node, clamped ends on bodies with their moment, pinned otherwise)
* cables of several sections, bend stiffeners, curvature (`coral_mooring_cable.cpp`): the bending goes on through the
  points where the sections of one line with `EI` meet (`set_bend_joint`: a spring of the two half segments' flexibility in
  series; lines joined at a `point` of their own stay hinged); a conical bend stiffener at a clamped end
  (`bend_stiffener_a|b <length> <D_root> <D_tip> <E>`: EI + E pi/64 (D^4 - d^4), a spring per node), or on both sides of a
  junction (`bend_stiffener_p<i>`), on which other lines can end (`b <line>.p<i>`: a hold-back tether clamped to a cable); the curvatures at
  the nodes (`outputs c`) and the largest one times the smallest allowed bending radius (`MBR`, channel `<line>_MBR`, over
  1: too tight); the directions of the curvature and the line (`line_curvature`) for the fatigue around the cross-section
  (`io/coral_cable_fatigue.h`: `cable_fatigue`)
* stick and slip of the armour (`coral_mooring_armour.cpp`; `EI_stick`, `M_slip`, `M_slip_T` of a line type or line): the
  wires of the helical layers stick to the core while the cable bends little (`EI_stick`) and slide beyond, with `EI` and a
  friction moment `M_slip + M_slip_T T`. Three springs with friction sliders in parallel, fitted once to the closed form of a
  layer of helical wires (nothing to tune), with the curvature as a vector (bending in both planes), at the inner nodes, the
  clamped ends and the junctions of sections, kept in checkpoints. Loops of bending back and forth take out energy (up to
  4 M_f times the amplitude of the curvature per cycle and length), which holds small vibrations down; the cable starts
  without friction moment. The line has no roll about its own axis. Moments with `outputs m`, the stress of the friction with
  `kM` of `cable_fatigue`. Data: the moment over the curvature at several tensions of a cross-section analysis or test, `EI`
  its slope at large curvature, the friction moment where that straight line meets the axis, `EI_stick` the first slope
* single armour wires that slide (`coral_armour_wires.h/.cpp`; `layer` and `mu` of `cable_fatigue`): eight wires of every layer
  over the whole length of the cable, each an elastic bar on its helix that the bend of the cable stretches and presses and
  the friction holds, the contact pressure from the tension of the wires (and a pressure from the making of the cable, if given), held
  at both ends of the cable. An implicit solution at every step, on the threads of CORAL; kept in checkpoints. For the fatigue
  only: the wires do not act back on the bending of the cable, a clamp does not press on them, and they do not slip sideways.
  Lives on 20 elements per turn of the wires within 2 % of those on 80. CORAL/validation 149, 154, 164 (a riser with measured strains), 166
* bathymetry (`coral_seabed.h/.cpp`: plane, grid of heights; or the resolved fluid's bed at the nodes)
* a cable beside a monopile: the flow around the pile (`pile_flow`, `hydro/coral_pile_flow.h`), the lift and the missing vortex shedding near the bed (`near_bed`), the path slid on the bed and the contact force times it, for the wear (`outputs s`)
* bodies that a line lies on, slides along and pushes away (`coral_obstacles.h`, `coral_mooring_obstacles.cpp`): the rocks of `rock/`; contact of nodes, segments and free points (anchors, clump weights) with their surfaces, stick and slip, the static start laid on top of them (without current)
* line failure (`mooring_break`: at a time or a tension of an end segment; the end lets go of its body or point and moves free, checkpoints replay the failures)
* lines that touch each other and lines in the wake of each other (`coral_mooring_contact.cpp`, keyword `line_contact`): contact of the straight
  segments of two lines where they are nearest (crossing or side by side, without jumps from segment to segment), damping, friction, number and speed of the hits; the
  current behind a line upstream (Huse 1993) and the pull into its wake; both also in the static start. A line does not touch itself. CORAL/validation/128
* flow inside of a line (`coral_mooring_flow.cpp`; `contents`, `d_i`, `flow`, `slugs`): the turning force m U^2 in bends, the Coriolis force of a pipe that
  turns, a jet at a free end, slugs of another density that travel through the line. The stretch by the pressure inside is left out. CORAL/validation/129
* the seabed of a line (`default_seabed`): at its ground end (the lower of two); lines between two bodies (shared lines, bridles) have none unless given
* `coral_mooring.h/.cpp`: quasi-static line (`mooring_qs`) and the mooring system (`mooring_system`: dynamic lumped-mass lines whose ends sit on bodies or on free points — bridle nodes, clump weights, buoys — advanced together; `mooring_line`: a system of one line; dynamics in `coral_mooring.cpp`, set-up, outputs and checkpoints in `coral_mooring_setup.cpp`) with the dynamic lines (axial stiffness and damping: only while a segment is taut, or with `BA_slack` in every segment as MoorDyn, normal and tangential drag and added mass, waves and current (kinematics at the converged nodes at both ends of a step, linear in between; `exact_kinematics` at every stage), smooth free-surface crossing (submerged fraction per node), seabed contact and friction (across and along the line, elliptic limit; stick-slip: anchors on shear springs up to the static limit, sliding at the kinetic one, a line on a slope stays put; or the regularized Coulomb law with `v_eps`; the anchors in `coral_mooring_friction.cpp`), cross-flow vortex-induced vibration with `Cl` > 0 (Thorsen's synchronization model as MoorDyn v2: lift at the inner nodes, the shedding phases advanced with the RK4 stages; `coral_mooring_viv.cpp`), explicit RK4 sub-steps inside the multibody step with the ends on Hermite curves, the end nodes' mass and added mass carried by the bodies, start from the catenary, settling in the water at rest, stop with the line's name when unstable)
* `coral_mooring_friction.cpp`: seabed friction of the dynamic lines and points (`seabed_friction`, `stick_friction`: anchors on shear springs, stick up to `mu_static` times the kinetic limit, slide on the closest point of the kinetic ellipse; the regularized law with `v_eps` > 0), in its own file for the compiler's inlining of the sub-step loop
* `coral_mooring_viv.cpp`: coupled cross-flow and in-line VIV (`viv coupled`, `viv_coupled`): the time-domain force model of
  Thorsen, Ulveseter, Kim and co-workers (NTNU, VIVANA-TD) with, in CORAL: the lift growing with the amplitude of the
  vibration up to 0.4 d, the in-line force at twice the locked cross-flow shedding, the Strouhal number from the local
  Reynolds number, the mean drag of a vibrating cylinder (Vandiver 1983) without damping the vibration, and the slow
  motion of the line (waves, its floater) filtered out of the vibration. Coefficients (built in: Cl 1.15, cF 0.171, dF
  0.063, Cl_il 0.6, for Cdn 1.2) from VIVANA's excitation tables of rigid cylinders that move across the flow, with the
  frequencies times 0.9: a line that also moves along the flow sheds more slowly (cF 0.19 dF 0.07: the rigid cylinder).
  The added mass across the flow follows VIVANA's curve over the frequency of the vibration (`viv_added_mass`). Validated
  with Chaplin's riser in a stepped current, the NDP 38 m pipe and the lazy-wave cable of FloWave (CORAL/validation; the
  factor 0.9 is chosen with these three, nothing else); the frequency of a light cable stays up to 1.5 times too high.
  Amplitudes with `outputs v`.
  And the older model: cross-flow VIV of the dynamic lines (`viv_lift`: the lift 1/2 rho d |v| Cl cos(phi) (q x v) and the phase rate 2 pi |v| / d (cF + dF sin(phi_yd - phi)); the RK4 stages of the phases; the start phases 2 pi j / N as MoorDyn), in its own file like the friction
* MoorDyn v2 options of the dynamic lines: `BA` < 0 as the damping ratio of a segment's axial mode (`BA/-zeta`),
  nonlinear elasticity from a stress-strain table (`mooring_props::EA_strain`, `EA_tension`; input `EA_curve`), a
  current profile over the height (`mooring_system::set_current_profile`; input `current_profile`), outputs at the
  nodes (`set_line_outputs`: node positions, segment tensions; input `outputs p|t`)
* sub-step: from the stiffest of axial spring, bending and contact. `kb` and `cb` count also for a line that touches nothing: a light wire (some grams per metre) needs
  small ones of its own (`kb 1 cb 0`), else the default contact slows the whole system down
* pretension (`pretension <T> [pretension_end a|b]`, `mooring_system::set_pretension`): the unstretched length of a
  line from the tension of its end segment at an end, in the static equilibrium between the start positions of its ends
  (`attach_t::r0`, the same after a restart or a displaced start); a bracketed secant on the discretized line (the
  lines of a system together) from the start value `mooring_pretension_length` (elastic catenary, or the straight
  elastic line), before the static start; the quasi-static line takes the length of the elastic catenary. MoorDyn has
  no pretension (the length is set by hand)
* `coral_mooring_static.cpp`: static equilibrium of the dynamic line's segments (`mooring_system::equilibrium`: damped Newton on the inner nodes, block-tridiagonal Jacobian by coloured finite differences), the start of every dynamic line (`no_static` in the input: from the catenary); for systems with points first the points on the catenaries of their lines (quasi-static), then Newton on the sparse Jacobian of all nodes and points, with dynamic relaxation (kinetic damping) before it if Newton does not converge; cables of several sections (lazy wave: buoyancy modules) start as
  chains on the catenaries of their sections, then the bending is raised in steps, by pseudo-transient continuation
  (implicit steps of the overdamped motion, no node more than a quarter of a segment per step)

## Validation

`Regression/moordyn/`: the dynamic lines, line networks (bridle, clump weight, buoy, chain-wire-chain) and a
moored floating body against MoorDyn v2.7.2 (MoorDyn-C, prescribed fairlead motion and coupled planar body), in
still water, currents and waves (CORAL's wave field at MoorDyn's nodes); against published results: the flexible
jumper of Lowe and Langley (2006, top tension in motion and waves) and the chain of Azcona et al. (2017, measured
static tension, the ratios of the dynamic peaks); `Regression/unit/coral_moordyn_test.cpp` checks CORAL against
the stored MoorDyn time series and the published values. `Regression/unit/coral_cable_test.cpp`: cantilevers of two sections and with a bend
stiffener against beam theory, the static start of a lazy-wave power cable, the fatigue of a cantilever in closed form, a tether on a junction, the armour's stick and slip in a bending bench (loops, their energy, restart,
bending around, the limit over the tension); CORAL/validation 85: the bench against the finite elements of a 66 kV cable. CORAL/validation 125:
a lazy-wave cable in a current against the FloWave test (shape, vibration). Known differences:
MoorDyn's seabed damping also pulls a node that rises from the seabed (CORAL's contact only pushes: snap loads of
a chain lifting off differ a little), MoorDyn's points take their whole volume above the free surface (CORAL: the
submerged part), MoorDyn's initial condition leaves the current out (CORAL's static start takes it), MoorDyn holds
the last tension of a stress-strain table beyond it (CORAL: the last slope).

## Planned

* line length changes of the dynamic lines (a massless wire on a winch: `winch`, structure/)
* geometrically exact rods (torsion, shear) for risers and umbilicals in `structure/`

## May include from

`core`, `structure`, `hydro` (wave kinematics)
