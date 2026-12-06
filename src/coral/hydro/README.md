# CORAL: hydro/

Engineering hydrodynamic loads (no resolved fluid needed).

## Content

* `coral_waves.h/.cpp`: `wave_kinematics`, the interface of every source of wave kinematics (elevation, velocity, acceleration, dynamic pressure; the keyed calls `elevation_at` / `kinematics_at` name the load and the point, for sources that are sampled at fixed points; `gradients`: the velocity gradient and the surface slope where the source has them); `wave_field`: incident waves as linear components (regular, JONSWAP, Pierson-Moskowitz with seeded phases; directional spreading cos^s with one direction per frequency, `spread`), dispersion, kinematics and dynamic pressure, their gradients, start ramp
* `coral_hydro_db.h/.cpp`: hydrodynamic database (C, A(w), B(w), A_inf, X(w, beta), mean drift D(w, beta), reference points, volume): CORAL text format (read/write), WAMIT reader (.1, .3, .hst, .12d: the difference-frequency QTF for pairs of headings and its diagonal, the mean drift); the QTF T(w1, w2, beta1, beta2); the excitation and the QTFs interpolated in frequency and heading with the incident wave's phase at each body's reference point taken out and put back (bodies away from the origin, farms); headings around the full circle interpolated periodically; `placed`: a database turned about z and moved (one hull's database for many boats, `hydro ... file <db> at <x y z> rotz <deg>`)
* `coral_radiation.h/.cpp`: retardation function K(t) (exact for B piecewise linear), A_inf from Ogilvie's relation, state-space realization of K (eigensystem realization, diagonal form, exact step for a linear velocity)
* `coral_hydro_load.h/.cpp`: Cummins equation for the database bodies: buoyancy, hydrostatics, excitation, radiation (convolution or state-space), linear and quadratic damping, mean and slowly varying drift (`slow_drift`: Newman's approximation, the full QTF, the QTF with the database's mean drift on its diagonal), wave drift damping by Aranha's formula (`drift_damping`)
* `coral_morison.h/.cpp`: Morison members on rigid bodies (strip theory, relative velocity, current, added mass of the member)
* `coral_body_drag.h/.cpp`: quadratic (viscous) damping of a body (`drag`): diagonal coefficients, or rho Cd A / 2 along an axis (the drag a potential-flow solver such as FNPF leaves out)
* `coral_fluid_load.h/.cpp`: loads of a resolved fluid (REEF3D, `fluid_body`) on rigid bodies: force and moment per body sampled at the fluid time levels, a polynomial in time through the last samples (a provisional sample of the next fluid stage turns the extrapolation into an interpolation, the predictor), the instantaneous added mass implicit on the accelerations of the current state; the artificial added mass with compensation for a fluid without its own (NHFLOW); one-way: the load acts at a point of the body (the REEF3D CoG, `set_attachment`) without added mass
* `coral_member_morison.h/.cpp`: Morison loads distributed along flexible members (frame nodes or superelement nodes through `point_set`), relative motion, current, buoyancy of the submerged strips, wet part of the strip cut by the surface; the slender-body models for steep waves and ringing (`model`: the particle acceleration, the axial divergence, Rainey's point force at the surface, Kristiansen and Faltinsen's scattering force at z = 0), the gradients of a sampled fluid from a stencil of points around each strip and waterline point
* `coral_member_slam.h/.cpp`: slamming of breaking waves on a flexible member (`slam`): the line force rho R V^2 Cs(V t/R) over the curling part of the crest (lambda eta_b below the crest eta_b), Cs of Wienke and Oumeraci, Goda / von Karman, Campbell and Weynberg (DNV) or a custom fitted coefficient; one impact per crest, triggered by the resolved fluid's breaking flag at the member, the kinematic criterion |u_h|/c or given times; impact velocity from the crest velocity
* `coral_sampled_kinematics.h/.cpp`: wave kinematics sampled by a resolved fluid (`fluid_kinematics`): the loads that use it (Morison on bodies and members, dynamic mooring lines) name their points (`load::kinematics_points`: strip centres, line nodes), the fluid fills velocity and elevation (and its breaking flag) at these points once per fluid time level, CORAL interpolates in time (Lagrange through the last 2 or 3 levels; the acceleration is the time derivative of the same polynomial); points outside the fluid domain and the times before the first sample use the `wave_field` of the input
* `coral_strip_hydro.h/.cpp`: strip theory for column-and-pontoon floaters on a rigid body (`strip_member`): nonlinear hydrostatics (buoyancy of the wet part of each strip at the instantaneous position and wave elevation), Morison normal to each member (Froude-Krylov plus diffraction with Cm, added mass Ca, drag on the relative velocity), the end faces (dynamic pressure, added mass Ca_end rho D^3/6, axial drag Cd_end, e.g. heave plates); `drag_only` keeps the drag of the members and end faces only, beside a potential-flow model (as HydroDyn's PropPot); the wave kinematics at the undisplaced strips cached per time like HydroDyn's, or exact at the displaced ones; force, moment and submerged volume as channels
* `coral_member_fluid_load.h/.cpp`: the loads of a resolved body (REEF3D 6DOF body, `fluid_member`) distributed along a flexible member: the force on the hull in strips along the member axis, each strip force at its centre on the member element below it (linear weights to the element ends), a polynomial in time through the last samples like `fluid_load`; `excitation` subtracts the first sample (the static part)

## Planned

* hydrostatics on the instantaneous wetted surface
* full difference- and sum-frequency QTFs (the mean drift and Newman's approximation are in `hydro_db` and `hydro_load`)
* MacCamy–Fuchs correction, marine growth
* slamming: pressure-impulse and 3D impact distributions (Ghadirian and Bredmose), a slamming model fitted to the WiFi JIP tests
* nonlinear Froude–Krylov loads from the incident wave field (REEF3D FNPF/NHFLOW or analytical)
* incident wave kinematics: REEF3D's wave theories when running without a fluid grid
* sampled pressure on the wetted surface of CORAL bodies (Froude–Krylov from the resolved field)

## May include from

`core`
