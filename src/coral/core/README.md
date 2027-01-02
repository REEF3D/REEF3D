# CORAL: core/

Core of CORAL: the data types and the multibody machinery every other folder builds on.

## Content

* `coral_types.h`: Eigen types and the index type used across CORAL
* `coral_version.h/.cpp`: name and version
* `coral_state.h`: the state of a run as a vector of doubles (`state_out`, `state_in`) for the checkpoints of REEF3D and of the standalone program; the model, the integrator, the loads with a history (`save_state`, `load_state` of `load`) and the tracks write and read their part in a fixed order
* `coral_rotation.h/.cpp`: exponential and logarithm on SO(3), tangent operator, Euler angles
* `coral_body.h`: rigid body (mass, inertia, configuration x and R, velocities v global and w body frame)
* `coral_load.h`: the load interface (eval for trial states, commit per converged step) that gravity, structure, hydro, mooring, PTO, aero, soil and ice implement; optional analytic tangent (`has_tangent`, `tangent`: cK dF/dq + cC dF/dnu + cM dF/dnu' as triplets), such loads are left out of the finite-difference Jacobian; `kinematics_points`: the points at which a load needs the kinematics of a given wave source (for a resolved fluid that samples them); `tubes`: the members of a load as closed tubes at the current state (`tube_shape`; strip theory, Morison members, beam elements), for the shape of the structure (`io/coral_shape.h`)
* `coral_constraint.h/.cpp`: constraints and joints: fixed, spherical, revolute, prismatic, cylindrical, planar (joint coordinate and rate, actuator force and torque in the joint)
* `coral_model.h/.cpp`: bodies, generalized coordinates (scalar degrees of freedom such as modal amplitudes, after the 6 per body), point masses at offsets on bodies, constraints, loads; generalized forces, inertia forces, constraint Jacobian; configuration save/set for the solvers
* `coral_points.h/.cpp`: material points of the structure (`point_set`: position, velocity, acceleration, forces back to the generalized coordinates) for distributed loads; `body_points` for points on bodies and frame nodes
* `coral_force.h/.cpp`: point force and moment on a body, constant (optional ramp) and from a table in time (optional periodic), in global axes or in those of the body
* `coral_linsolve.h/.cpp`: the Newton systems as triplets: dense LU up to 400 unknowns, sparse LU (COLAMD) above, symbolic analysis kept while the pattern stays
* `coral_block_lu.h/.cpp`: LU of 3 x 3 blocks for models with nets (their unknowns come in threes): minimum degree order, subtrees
  of the elimination (the pens of a farm) on several threads, the residual checked; where it is not small the sparse LU takes over
* `coral_parallel.h/.cpp`: the threads of the standalone program (`time .. threads`), 1 inside REEF3D; the work is cut into the
  same pieces for any number of threads
* `coral_inputs.h`: values that may be set while a model runs (`live_input`), the inputs of an FMU and the unknowns of an estimation
* `coral_interface_qn.h/.cpp`: interface quasi-Newton (IQN-ILS) for a partitioned fixed point whose residual is measured apart from its unknowns; columns of the last steps kept and scaled with the step
* `coral_timeint.h/.cpp`: Lie group generalized-α on R3 x SO(3) with index-3 constraints and Lagrange multipliers, Newton with the analytic tangents of the loads that have one plus a coloured finite-difference Jacobian of the rest (modified Newton: the Jacobian is kept while Newton converges fast); the generalized coordinates with the same scheme on R^n; the step in two parts (`solve`, then `accept` or `retry`) for a coupling that repeats it; for models with thin shells (`load::damped_newton`) a third attempt with Deuflhard's damped Newton, and the Jacobian kept while the step changes by less than 5 %
* `coral_gravity.h/.cpp`: gravity on all bodies and point masses
* `coral_anchor.h`: `moving_point`, a point that moves on its own in time (the moving end of a spring), so that the structure can use what the hydrodynamics provides
* `coral_track.h/.cpp`: motion of bodies recorded at the ends of the (sub)steps and interpolated in between (cubic Hermite in position, velocity, rotation and angular velocity), for a coupled solver that needs the bodies at its own times (the stages of the fluid)
* `coral_static.h/.cpp`: static equilibrium (all loads at zero velocity, constraints by Lagrange multipliers): full Newton, falling back to Newton damped by the natural monotonicity test (Deuflhard) from the start configuration
* `coral_cycles.h/.cpp`: rainflow counting (ASTM E1049) of a history value by value, kept in checkpoints (`cycle_counter`), S-N curves (`sn_curve`, with those of DNV-OS-E301 for chain, wire and polyester rope)
* `coral_fdjac.h`: finite-difference Jacobian by columns grouped with a distance-2 colouring of the body coupling graph (`model::coloring`): a load declares which bodies it couples (`load::coupling()`: global, local to its bodies, or diagonal), so a frame of n nodes needs a few dozen residual evaluations instead of 6n

## Planned

* nodes with 3 DOF (lumped-mass lines) and flexible bodies in the same model
* sparse assembly of the constraint Jacobian (many joints)
* sub-cycling inside the fluid time step, predictor for the fluid coupling

## May include from

nothing outside `core`
