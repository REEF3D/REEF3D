# CORAL: hydro/

Engineering hydrodynamic loads (no resolved fluid needed).

## Content

* `coral_waves.h/.cpp`: `wave_kinematics`, the interface of every source of wave kinematics (elevation, velocity, acceleration, dynamic pressure; the keyed calls `elevation_at` / `kinematics_at` name the load and the point, for sources that are sampled at fixed points; `gradients`: the velocity gradient and the surface slope where the source has them); `wave_field`: incident waves as linear components (regular, JONSWAP, Pierson-Moskowitz with seeded phases; directional spreading cos^s with one direction per frequency, `spread`), dispersion, kinematics and dynamic pressure, their gradients, start ramp
* `coral_hydro_db.h/.cpp`: hydrodynamic database (C, A(w), B(w), A_inf, X(w, beta), mean drift D(w, beta), reference points, volume): CORAL text format (read/write), WAMIT reader (.1, .3, .hst, .12d: the difference-frequency QTF for pairs of headings and its diagonal, the mean drift); the QTF T(w1, w2, beta1, beta2); the excitation and the QTFs interpolated in frequency and heading with the incident wave's phase at each body's reference point taken out and put back (bodies away from the origin, farms); headings around the full circle interpolated periodically; `placed`: a database turned about z and moved (one hull's database for many boats, `hydro ... file <db> at <x y z> rotz <deg>`); forward speed (a ship's database from coral_panel_rankine: encounter frequencies, `speed`, `damping_inf` B_inf, `restoring_speed` C_speed; `omega0(we, beta)` the wave's own frequency, the reference phase with its wave number; headings of a sector taken to its nearer end)
* `coral_radiation.h/.cpp`: retardation function K(t) (exact for B piecewise linear), A_inf from Ogilvie's relation, state-space realization of K (eigensystem realization, diagonal form, exact step for a linear velocity); with forward speed K from B - B_inf and Ogilvie's A_inf with the C_speed/w^2 part; `ogilvie_fit`: A_inf and C_speed together by least squares over tau = U w/g > tau_min
* `coral_fluid_excitation.h/.cpp`: the excitation of a database's bodies from a wave field known at points (the resolved fluid sampled at the bodies, one-way): X(w, beta) expanded in the heading harmonics |n| <= 2 and driven by five channels at the body (elevation, horizontal velocity, the velocity gradients u_x - v_y and u_y + v_x from a stencil), so no wave direction is needed (standing and short-crested waves); or one heading with the elevation alone. Impulse-response kernels, not causal: the force follows the fluid by a lag of tau_c + dt (`hydro ... excitation fluid`). With `slow_drift newman` also the slowly varying drift from the same channels: the database's mean drift D(w, beta) split as r(w) times D/r, two filtered signals and their Hilbert transforms, Re(Z+ conj Z-) (Newman's approximation, exact mean drift, no sum-frequency part; `drift_tau` cuts the drift kernels); a forward-speed database: the channels at the points moving with the ship at its speed along `course` (the encounter frequency of the database), turned into the ship's frame; one heading: the elevation alone, X at it; several headings (`seakeeping ... encounter ... headings`, any sector between head and beam seas on both sides): the channel coefficients fitted in least squares over the headings with each channel's transfer at the wave's own frequency w0(we, beta) (short-crested seas at speed)
* `coral_hull_flow.h/.cpp`: long waves on a moored ship (`hull_flow`): the primary wave of a passing ship, harbour oscillations, infragravity waves, currents, strip by strip along the hull from the undisturbed water (the resolved fluid without the ship in it, passing ships, waves); see "Moored ships" below
* `coral_passing_ship.h/.cpp`: the flow of ships passing at constant speed without a fluid grid (`passing_ship`): slender-body theory in water of finite depth, subcritical, with quays as mirror images (`flow_wall`)
* `coral_ship_sections.h/.cpp`: section areas, breadths and centroids of a hull along its length, from a mesh or from length, beam, draft and block coefficient
* `coral_float_point.h/.cpp`: a point riding on the water surface at fixed x, y (a cleat on a floating pontoon) for the moving end of a spring: the elevation from the sampled fluid or CORAL's waves, as late as the bodies with `excitation fluid`, exactly or followed like a critically damped oscillator (`float [follow <T>]`)
* `coral_hydro_load.h/.cpp`: Cummins equation for the database bodies: buoyancy, hydrostatics, excitation (from the wave components or, `excitation fluid`, from the sampled fluid), radiation (convolution or state-space), linear and quadratic damping, mean and slowly varying drift (`slow_drift`: Newman's approximation, the full QTF, the QTF with the database's mean drift on its diagonal), wave drift damping by Aranha's formula (`drift_damping`); forward speed: the frame moves with the ship (the components arrive at w - k U cos beta), -B_inf xi' - C_speed xi, A_inf fitted to the database, C_speed fitted with it over tau = U w/g > 0.5 (`fit_restoring <tau_min>` changes the limit, `fit_restoring 0` keeps the database's C_speed; the model's A(w) then within 1 - 8 % of the database's instead of 8 - 45 %; KCS and Wigley time-domain motions within 3 % of the frequency domain, validation/14_kcs_time_domain), the added resistance as the mean (or Newman's) drift (`seakeeping ... drift far|near|uniform` chooses which, coral/panel/README.md)
* `coral_morison.h/.cpp`: Morison members on rigid bodies (strip theory, relative velocity, current, added mass of the member)
* `coral_hull_calm.h/.cpp`: the calm-water loads of a hull that travels (`hull_calm`), in the horizontal axes of the body: resistance from a table U R (e.g. of `resistance ... save` and a friction line), cross-flow drag along the hull with sway and yaw, the Munk moment; for ships and sailing boats without a resolved fluid
* `coral_body_drag.h/.cpp`: quadratic (viscous) damping of a body (`drag`): diagonal coefficients, or rho Cd A / 2 along an axis (the drag a potential-flow solver such as FNPF leaves out)
* `coral_roll_damping.h/.cpp`: viscous roll damping of a ship (`roll_damping`), the part a potential-flow database leaves out: M = -(B1 p + B2 |p| p) about the body's x axis, the coefficients given or from Ikeda's component method (friction, eddy, lift, bilge keels; see "Roll damping" below); in strips with their own velocities on a flexible hull (the modes' torsion)
* `coral_hull_slam.h/.cpp`: slamming of a ship's sections by the momentum theory (`hull_slam`; below)
* `coral_fk_load.h/.cpp`: body-nonlinear Froude-Krylov and hydrostatic loads (`fk`): the undisturbed waves' and the hydrostatic pressure integrated over the instantaneous wetted surface of a triangulated hull, beside the linear radiation and diffraction of a database (see "Body-nonlinear Froude-Krylov" below)
* `coral_fluid_load.h/.cpp`: loads of a resolved fluid (REEF3D, `fluid_body`) on rigid bodies: force and moment per body sampled at the fluid time levels, a polynomial in time through the last samples (a provisional sample of the next fluid stage turns the extrapolation into an interpolation, the predictor), the instantaneous added mass implicit on the accelerations of the current state; the artificial added mass with compensation for a fluid without its own (NHFLOW); one-way: the load acts at a point of the body (the REEF3D CoG, `set_attachment`) without added mass
* `coral_sheet_flow.h/.cpp`: linear potential flow under a thin sheet on the still water surface: the operator S from the surface potential of the facets to their vertical velocity (|k| tanh |k|h; doublet panels in closed form, images of the bed; 3D and 2D); its inverse is the added mass at infinite frequency (strip rho pi a^2/2, disc 4/3 rho a^3)
* `coral_sheet_fluid.h/.cpp`: the water under shells that float on it (`fluid_sheet`; floating solar, mats, very large floating structures): with FNPF coupled two ways and strongly, else hydrostatic pressure and added mass. The interface pressure acts on the fluid with the weights of CORAL's generalized-alpha scheme and the added mass is implicit in CORAL's equations of motion; the fluid step is repeated until water and shell are at the same height. No growth for structural masses from 0 to 100 times the added mass, any stiffness (mode analysis; unit test `coral_sheet_test`: 1e-3 .. 10 times the added mass, D over eight decades, at most 2.7 passes per step on average)
* `coral_member_morison.h/.cpp`: Morison loads distributed along flexible members (frame nodes or superelement nodes through `point_set`), relative motion, current, buoyancy of the submerged strips, wet part of the strip cut by the surface; the slender-body models for steep waves and ringing (`model`: the particle acceleration, the axial divergence, Rainey's point force at the surface, Kristiansen and Faltinsen's scattering force at z = 0), the gradients of a sampled fluid from a stencil of points around each strip and waterline point
* `coral_member_slam.h/.cpp`: slamming of breaking waves on a flexible member (`slam`): the line force rho R V^2 Cs(V t/R) over the curling part of the crest (lambda eta_b below the crest eta_b), Cs of Wienke and Oumeraci, Goda / von Karman, Campbell and Weynberg (DNV) or a custom fitted coefficient; one impact per crest, triggered by the resolved fluid's breaking flag at the member, the kinematic criterion |u_h|/c or given times; impact velocity from the crest velocity
* `coral_sampled_kinematics.h/.cpp`: wave kinematics sampled by a resolved fluid (`fluid_kinematics`): the loads that use it (Morison on bodies and members, dynamic mooring lines) name their points (`load::kinematics_points`: strip centres, line nodes), the fluid fills velocity and elevation (and its breaking flag) at these points once per fluid time level, CORAL interpolates in time (Lagrange through the last 2 or 3 levels; the acceleration is the time derivative of the same polynomial); points outside the fluid domain and the times before the first sample use the `wave_field` of the input; the points collected with the time of the sample (points moving in time); a point that has just entered the fluid domain interpolates over its levels inside only
* `coral_strip_hydro.h/.cpp`: strip theory for column-and-pontoon floaters on a rigid body (`strip_member`): nonlinear hydrostatics (buoyancy of the wet part of each strip at the instantaneous position and wave elevation), Morison normal to each member (Froude-Krylov plus diffraction with Cm, added mass Ca, drag on the relative velocity), the end faces (dynamic pressure, added mass Ca_end rho D^3/6, axial drag Cd_end, e.g. heave plates); `drag_only` keeps the drag of the members and end faces only, beside a potential-flow model (as HydroDyn's PropPot); the wave kinematics at the undisplaced strips cached per time like HydroDyn's, or exact at the displaced ones; force, moment and submerged volume as channels
* `coral_member_fluid_load.h/.cpp`: the loads of a resolved body (REEF3D 6DOF body, `fluid_member`) distributed along a flexible member: the force on the hull in strips along the member axis, each strip force at its centre on the member element below it (linear weights to the element ends), a polynomial in time through the last samples like `fluid_load`; `excitation` subtracts the first sample (the static part)

## Planned

* moored ships: wind and current coefficients (OCIMF), the ship's own disturbance in heave and surge by frequency
* `excitation fluid`: the bodies acting back on the fluid (a surface pressure patch per body, or a porous drag zone); the drift damping and a QTF beyond Newman's approximation from the sampled field
* full difference- and sum-frequency QTFs (the mean drift and Newman's approximation are in `hydro_db` and `hydro_load`)
* MacCamy–Fuchs correction, marine growth
* slamming: pressure-impulse and 3D impact distributions (Ghadirian and Bredmose), a slamming model fitted to the WiFi JIP tests
* nonlinear Froude–Krylov loads from a sampled fluid (REEF3D FNPF/NHFLOW); `fk` takes CORAL's own waves or any `wave_kinematics`, not yet tried with the sampled one
* incident wave kinematics: REEF3D's wave theories when running without a fluid grid
* sampled pressure on the wetted surface of CORAL bodies (Froude–Krylov from the resolved field)

## May include from

`core`

## Moored ships (`hull_flow`, `passing_ship`)

```
hydro h panel <hull> ... quay <y> frequencies 0.05 0.74 10 depth <h> bodies ship no_excitation memory 120 0.1 taper     (added mass, damping, hydrostatics)
passing_ship <name> length <L> beam <B> draft <T> cb <Cb> from <x> <y> heading <deg> speed <V> depth <h>     (or: fluid_kinematics)
flow_wall <x> <y> normal <nx> <ny>
hull_flow <name> body ship mesh <hull> hydro h [Cd <c>] [Cf <c>]
hawser <name> a ship <chock> b ground <bollard> curve <file> relative MBL <T> pretension <T> brake <T>
fender <name> at <x y z> direction <n> height <H> ship ship cone <R> loss <l> friction <mu>
```

The loads (formulas in `coral_hull_flow.h`): the undisturbed pressure on the sections, plus the ship's own disturbance as the
radiation force of the ship moving against the water (relative motion), with the added mass at the lowest frequency of the
database and, for a database of five frequencies or more, its damping (memory). Needs waves long against the beam;
everything is linear in the wave but the drag. Roll is the weakest (constant A42: 25 - 30 % low, 25 - 40 deg early from
1.5 L down). The surge and heave disturbance is not frequency dependent; no loads from
the ship's position (the stations stay at the berth), no wind.

The database: give the radiation a memory of the ship's scale (`hydro ... memory 120 0.1`; the default 20 s is cut off in the
middle of a 230 m ship's memory and its ripples drive the heave unstable). Beside a solid quay (`quay <y>`) the water in the gap
resonates (KCS, 1.3 m off the quay in 17 m: 0.8 rad/s, added mass of both signs): end the frequencies below the resonance and
add `taper` (K(t) (1 - t/T), damping nowhere negative, A_inf fitted).

Measured (unit test `coral_berth_test`; CORAL validation 66 - 68):

| check | result |
|---|---|
| box hull, L/B 7.5, depth/draft 1.5, against the panel solver's excitation, amplitude and phase | waves of 3 and 6 L: surge, heave, pitch, yaw, sway within 15 %, roll 30 %; sway with the memory within 9 % and 2 deg down to 1.5 L, 6 - 28 % at 1 L (without it 41 - 71 % and 32 - 41 deg) |
| passing ship in deep water against Wang's (1975) integrals over the whole passage | surge and sway within 0.3 % of the peaks |

## Generalized (flexible) modes

A database may hold M generalized modes after the 6 per body (`hydro_db::mode`, `nmode()`; `modes <M>` and `mode <j> name
... body <i> [frequency] [mass]` in the file): C, A, B, A_inf and X are (6N + M) square or long, as the panel solver
makes them (`panel/README.md`, "Generalized modes"). `hydro_load` takes the displacement, velocity and acceleration of
these modes from the model's generalized coordinates (`hydro ... modal <name>`: the coordinates of a `modal` structure,
`structure/coral_modal.h`) and puts their forces there: the Cummins equation of 6N + M coupled degrees of freedom
(A_inf, the memory kernels and C couple the modes with the bodies). Channels `<name>_<mode>_exc`, `_rad`, `_hs`. Not
with drift forces at zero speed, QTFs or `excitation fluid`; at forward speed from the Rankine solver's database (with
B_inf, C_speed and the added resistance as the mean drift; validation/19_flexible_wigley_speed: time domain within 1.7 %
of the frequency domain). Numbers: fnpf-coral validation/18_flexible_barge
(time domain within 0.3 % of the frequency domain at 16 frequencies, through the wet resonance of the two-node mode).

## Roll damping (`roll_damping`, Ikeda's method)

```
roll_damping <name> body <b> linear <B1> quadratic <B2>
roll_damping <name> body <b> ikeda (mesh <file> [scale <s>] [stations <n>] | section <x> <breadth> <draught> <sigma> ... | simple)
             [length <L>] [beam <B>] [draft <d>] [cb <Cb>] [cm <Cm>] [og <OG>] [bilge_keel <breadth> <x0> <x1>]
             [speed <U>] period <T> amplitude <deg> [nu <nu>] [rho <rho>]
```

The load is M = -(B1 p + B2 |p| p) about the body's x axis (p the roll velocity; channels `<name>_M`, `<name>_P`).
With `ikeda` the equivalent linear damping B44 = B_F + B_E + B_L + B_BK at the amplitude, period and speed given is
computed by Ikeda's component method (Ikeda, Himeno, Tanaka 1977, 1978; ITTC 7.5-02-07-04.5; the formulas are in
`coral_roll_damping.h`) and printed with its parts; B1 and B2 are fitted to it at the amplitude and at half of it
(B_e = B1 + 8/(3 pi) w phi B2). The wave part is not added: the hydrodynamic database has it.

- **Sections:** cut from a panel mesh (`mesh`, 40 stations by default: breadth, draught and area of each cut; L, B, d,
  Cb, Cm from them unless given), or given one by one (`section`), or none with `simple`: the regression of Kawahara,
  Maekawa and Ikeda (2009) from L, B, d, Cb, Cm alone (zero speed; a warning outside 0.5 <= Cb <= 0.85,
  2.5 <= B/d <= 4.5, -1.5 <= OG/d <= 0.2, 0.9 <= Cm <= 0.99, w sqrt(B/2g) <= 1).
- **`og`:** the centre of gravity below the water level, positive downward; by default -z of the body's centre of
  gravity (water level z = 0).
- **Where the printed formulas differ**, the 1977/78 papers are followed: the eddy bracket
  (1 - f1 R/d)(1 - OG/d - f1 R/d) (both ITTC revisions drop the last f1 R/d: C_R of fine sections doubles), OG^2 in
  the lift bracket and f^2 in the bilge keels' normal force (ITTC 2021), kappa = 0.3 for all C_M > 0.97 (the 1978
  table uses it for 0.991 - 0.995), and m4^3 in the first term of B0 of the bilge keels' hull pressure (the ITTC prints
  m2^2, which is not a volume and vanishes for OG = 0; not checked against Himeno 1981, which could not be read).
- **Limits:** sections with OG/d >= 0.9 (a stern counter above the centre of gravity) give no eddy damping; the bilge
  keels at zero-speed values at all speeds (as the method); the hull-pressure part of the bilge keels is not of the
  form B1 + B2: fitted at 10 deg, KCS with bilge keels is 0.7 % low at 5 deg and 7 % low at 20 deg. No skeg, rudder
  or other appendages; no wave part of the bilge keels.

Measured (unit test `test_roll_damping` in coral_hydro_test; fnpf-coral validation/16_kcs_roll_damping):

| check | result |
|---|---|
| eddy C_R of the ten 2-D models of the 1977 paper (Table 1) | within 1.2 % of an independent evaluation of the formulas; the six measured (Fig. 22, read off: 0.07, 0.02, 0.39, 0.10, 0.30, 1.0) against 0.077, 0.017, 0.423, 0.141, 0.308, 1.106 |
| lift slope k_N l_0/d of seven models (1978, Table 1, printed) | five to three digits, the two Series 60 rows with rounded dimensions within 2 % |
| Series 60 CB 0.6, 0.175 rad, w^ 0.44 (1978, Fig. 22, read off) | friction B44^ 0.00062 at Fn 0 (0.0006), 0.00091 at Fn 0.2 (0.0009), nu 1.0e-6; lift 0.00385 (0.0039 with the estimated k_N) |
| simple formula, the published case (B44^ 0.010156149) | to 1e-9 |
| sections' sum against the simple formula, synthetic hull (Cb 0.745, OG/d -0.2, 10 deg) | friction -1 %, eddy -9 %, bilge keels +5 % |
| the same on KCS (100 x 16 mesh, 40 stations), OG/d 0 and -0.5 | friction -1 %, eddy -30 % and -18 %, bilge keels -10 % and -8 % |
| stations 20 / 40 / 80 on KCS (eddy) | 0.166 / 0.172 / 0.170 (B44^ x 1000) |
| roll decay in the time domain (KCS model, from 20 deg) | the damping from the energy lost per half cycle equals B1 + 8/(3 pi) w phi B2 to 3 digits, naked and with bilge keels |

KCS model (L 7.2786 m, OG/d 0.31, T 6.2 s), B44^ x 1000 at 10 deg: naked hull at rest friction 0.104, eddy 0.173; at
Fn 0.26 friction 0.232, eddy 0.003, lift 1.937 (at speed the lift is nine tenths of the viscous damping); bilge
keels 0.02 B x 0.25 L add 1.13 (0.38 normal force, 0.75 hull pressure). Against the roll decay
tests of KCS at rest of Yu, Ma, Wang (2019, Ocean Eng. 188, 106298; model 1/100, GM 0.0127 m), run in
the time domain with the zero-speed database and `fk` (fnpf-coral validation/16_kcs_roll_damping/yu2019), decrement per
swing at 5 and 8 deg: with bilge keels 0.825 and 1.876 deg against 0.835 and 1.578 measured (-1 %, +19 %); naked
0.177 and 0.490 against 0.336 and 0.698 (-47 %, -30 %), and -12 %, -4 % with the friction at the test's scale and the
paper's own estimate of the rudder added as linear damping. Roll period 2.10 s against 2.160 s (with) and 1.997 s
(without bilge keels). No measured decay at speed in deep water at hand.

In the frequency domain at forward speed (`seakeeping ... roll_ikeda`, panel/README.md): the same coefficient on the
roll row of the motions' equation, at the encounter frequency and the amplitude of the computed roll (equivalent
linearization). The hull from a mesh's sections: `ikeda_from_sections` (shared with `ikeda mesh` here; the output of
validation 16's two decay inputs is unchanged by it).

In strips, on a flexible hull (`strips <n>`, `mode shapes | bending ... modal <name>` as `fk` has them; `set_strips`,
`ikeda_strips`): the hull in n strips of equal length, each with B1_s, B2_s (Ikeda's method with sections: `ikeda_fit`
of the strip's sections, scaled so that the sums are the hull's; with given coefficients or the simple formula: shares
by length over `span <x0> <x1>`) and its own roll velocity p_s = p + sum_j dq_j/dt theta_xj(x_s), theta_xj the rotation
about x of mode j at the strip. M_s = -(B1_s p_s + B2_s |p_s| p_s) on the body, Q_j = sum_s M_s theta_xj(x_s) on the
modes: the torsion of the hull is damped as its roll, each strip at its own amplitude. Without modes the strips give
the hull's moment (4e-16). Channels `<name>_Q<j>` beside `_M`, `_P` (the power of the strips at their own velocities).
Box barge 2.4 x 0.6 x 0.12 m at 0.05 rad, 4.6 rad/s: eddy 3.13 N m s, twelve equal strips. On the segmented barge of
fnpf-coral validation/20_malenica_barge (nine modes, waves 60 deg off the bow, no structural damping) the torsion peak
falls from 1.86 to 0.49, 0.38, 0.29 deg/mm at wave amplitudes of 5, 10, 20 mm (measured 0.224), the roll peak from 2.32
to 0.46, 0.37, 0.30 (measured 0.214); time domain against the frequency domain with the equivalent linear damping:
0.380 against 0.370.

## Flexible hull: `fk` on the modes and slamming of the sections (`hull_slam`)

```
modal hull ...
hydro h file <db with modes> bodies ship modal hull no_hydrostatics no_buoyancy
fk f body ship mesh <hull> speed <U> linear_fk mode shapes <mode_shapes.dat> <q> | mode bending <n> <x0> <x1> [axis <z>] ... modal hull
hull_slam s body ship mesh <hull> speed <U> [stations <n>] [levels <n>] [pileup <p> | wagner] mode ... modal hull
```

`fk` with modes (`fk_load::set_modes`; the shapes as in the database, `panel/coral_panel_modes.h`): the triangles' vertices
move with the modes, x + R (r + sum q_j u_j), and the pressure on the wet part of this deformed surface gives, beside the
force and moment on the body, Q_j = -int p (u_j . n) dS on each modal coordinate (u_j linear over a triangle). At rest
its derivative is the hydrostatic restoring of the modes (`flex_restoring`), so `no_hydrostatics` of the database holds
for the modes too. The still water's generalized force at rest is taken off (the buoyancy's part of the still-water
bending, balanced by the weight distribution that the modal structure does not hold): the coordinates are deflections
from the still-water state. `linear_fk` takes off the linear Froude-Krylov force on the modes as well.
`mode_weight <mass> <zg>` on the `fk` line adds the stiffness of the still-water loads through the second-order
displacement of the sections (`flex_geometric`, panel/README.md; from the load's own triangles below z = 0), Q -= Cg q,
as the same keyword does in the database: box 8 x 1 x 0.5 m, -dQ1/dq1 18 346.8 against `flex_restoring` +
`flex_geometric` 18 354.9 N/m (without 24 962.6). In the time domain (fnpf-coral validation/20_malenica_barge, regular
waves of 1 mm) `fk` with it repeats the database with it within 0.07 % (heave, pitch, two modes); the first mode's
response is 31 % larger than without.

`hull_slam` (`coral_hull_slam.h`): per section of the hull (cut from the mesh: `stations` along x, `levels` heights) the
rate of change of the added mass as it enters the water,

    f = d a33/dh V^2  for V > 0,   a33 = rho pi/2 c(p h)^2,   h = eta - z_keel,   V = D eta/Dt - w_section,

c the half breadth at the height above the keel (the widest so far), p the pile-up factor (1: von Karman; `wagner`:
pi/2). A wedge of deadrise beta: f = rho pi p^2 h V^2/tan^2 beta. The term a33 dV/dt is the database's; wall-sided
sections at their draught get no force; a flat bottom (an impulse in this theory) none either. The force acts upward
at the keel point of the section, and with modes on the modal coordinates, Q_j = sum f dx u_jz: the excitation of
whipping. The bending moment: `modal ... moment <name> <x> <EI>` (the modes' EI times curvature).

Measured (unit tests `test_fk_modes`, `test_hull_slam`; fnpf-coral validation/19_flexible_wigley_speed):

| check | result |
|---|---|
| box 8 x 1 x 0.5 m, two bending modes: -dQ/dq, -dQ/d(heave, pitch), -dF/dq at rest against `flex_restoring` | 5.8e-3 of C77 with 40 triangles along the length, 1.5e-3 with 80 (second order) |
| the still water's force on the modes at rest, after it is taken off | 0 |
| the modes' force in waves of 1 and 2 mm: without `linear_fk`; with it | 16.66, 33.33 N (linear); 0.0035, 0.0142 N (second order) |
| sections of a V-bottomed prism: keel, half breadth z/tan(beta) | 1e-16 |
| wedge entering still water at 2 m/s, keel 0.2 m deep, against rho pi p^2 h V^2 L/tan^2 beta (p = 1 and pi/2) | 2e-16; none leaving or with the chine wet |
| head waves at 3 m/s: V against the rate of h following the ship | 3e-6 m/s |
| flexible Wigley III, Fn 0.3, w0 4.0: a = 2 mm, `fk` on the mode against the linear run (heave, pitch, mode) | 0.2, 0.1, 0.4 % |
| a = 0.02 m: sagging moment; second harmonic of the mode (2 w_e near its wet frequency) | 1.56 of the linear one; 39 % of the first |
| a = 0.04 m (the bow leaves the water): slamming force; the mode's vibration above 3 w_e with and without it | 62 N per impact (weight 763 N); rms 5.1 against 2.3 N m per metre |

Cost: `fk` with modes on 9838 triangles 0.03 s per step (four Newton iterations). No comparison with a measured
slamming or whipping response yet; the momentum theory is the simplest of the slamming models (no pressure
distribution, no water exit, no 3-D or forward-speed correction).

## Body-nonlinear Froude-Krylov (`fk`)

```
fk <name> body <b> mesh <file> [scale <s>] [at <x y z>] [speed <U>] [linear_fk] [no_stretching] [no_hydrostatics]
   [no_waves] [depth <d>] [rho <rho>] [waterline <file>]
```

F = -int p n dS over the wetted surface at the body's present position, cut at the incident wave elevation;
p = -rho g z + p_d, the dynamic pressure of the waves with Wheeler's stretching (p = 0 on the surface; `no_stretching`:
the linear pressure, constant above z = 0). The mesh is the whole hull with its freeboard at the body's initial position
(`.gdf`, `.dat`, or `.stl`, of which all triangles are taken, not only those below z = 0); the part above the mesh's
upper edge is not there, so the freeboard must reach above the relative wave. Three points per wet triangle. Channels
`<name>_Fx ... _Mz` (about the centre of gravity) and `<name>_wet` (wetted area).

Beside a database: `hydro ... no_hydrostatics no_buoyancy` and `fk ... linear_fk`. The Cummins equation keeps its full
linear excitation and radiation; `fk` adds the integral minus the linear Froude-Krylov force of the same waves on the
mean wetted surface, so that the database's diffraction remains and buoyancy and restoring come from the integral.
`speed`: the waves at x + U t, for a database at forward speed (the frame moves with the ship). Gravity is its own
load, so the mass must be the displacement of the mesh (else the body settles to its own draught and trim).

Measured (unit test `test_fk_load`; fnpf-coral validation/17_kcs_nonlinear_fk):

| check | result |
|---|---|
| box in still water: sunk, heeled 0.3 rad, pitched 0.2 rad against rho g V and the wall-sided righting arm; wetted area | 1e-15 |
| linear Froude-Krylov force on the box against the integral of the Airy pressure (F_x, F_z, M_y) | 4e-9 of rho g a B L |
| nonlinear minus linear force on the fixed box | 0.0069 of rho g a B L at a 0.05 m, 0.0035 at half of it (second order) |
| free heave of the box from 0.4 m (gravity and `fk` alone) | period 2.0059 s against 2 pi sqrt(T/g) = 2.0061 s |
| KCS, Fn 0.26, head waves, H 0.01 m: `fk` beside the database against the database alone | heave within 1.3 %, pitch within 2.4 % (lambda/L 1.0 - 1.9) |
| the same at the experiment's steepness H = lambda/60 (a up to 0.12 m on a draught of 0.34 m) | heave 3 - 5 % lower than at small amplitude (lambda/L 1.16 - 1.92), pitch 1 - 2 % lower; against the experiment heave +0.3 .. +5 % (linear: +3 .. +9 %), pitch -4 .. +6 % (linear: -2 .. +7 %) |

Cost: 49 536 triangles (the KCS STL), one wave component: 27 ms per step (6000 steps in 165 s); it grows with the number
of triangles times the number of wave components. Limits: without `waterline` the incident wave only; linear waves stretched, not a nonlinear wave theory; no water on
deck (above the mesh's upper edge there is no hull).

**The diffracted and radiated waves in the wetted surface (`waterline <file>`; 2026-12-13).** The file of a Rankine run
at the same speed and heading (`seakeeping ... waterline <file>`, panel/README.md; on KCS at Fn 0.26 these waves raise
the relative elevation at the bow by 11 - 17 % and lower it along the middle by 13 - 46 %) gives the disturbance
zeta_d = zeta - zeta_inc along the waterline per frequency (both sides, on 200 stations; 0 under a flat counter,
|n_h| < 0.5; between the file's frequencies, its first or last outside them). It is added to the incident elevation
where the surface is cut, and its pressure rho g zeta_d (at all depths) acts on the wetted surface less the same on the
mean one, since the database has the linear pressure of these waves. What remains is the strip between the two
elevations, rho g (eta_inc zeta_d + zeta_d^2/2) per length of a vertical side. With `linear_fk` and CORAL's own waves
of one heading only; `fk_load::read_waterline`, `set_waterline`.

Measured (unit test `test_fk_waterline`; fnpf-coral validation/17_kcs_nonlinear_fk/waterline):

| check | result |
|---|---|
| fixed box, uniform zeta_d: the added force against rho g B zeta_d (eta_inc at the stern - at the bow) | 8.3e-4 with 32 triangles a side, 1.2e-2 with 8 (second order: the incident pressure on triangles cut elsewhere); no other force 2e-11 |
| the box heaved 0.05 m | the same force, no lift (7e-12) |
| KCS, Fn 0.26, head waves, H 0.01 m: with `waterline` against without | heave +0.1 .. +0.6 %, pitch 0 .. +0.3 % |
| H 0.06 m (the relative wave below the mesh's freeboard of 0.17 m), lambda/L 1.47 / 1.35 / 1.16: heave against H 0.01 m | -2.7 / -3.2 / -0.7 % (without: -1.7 / -2.1 / -0.6 %) |
| H = lambda/60 (the experiment's steepness), lambda/L 1.92 / 1.47 / 1.35 / 1.16 / 1.01: heave against without | +0.9 / +9.6 / +10.5 / +4.5 / +0.6 %; against the experiment +3 .. +15 % (without: +0.3 .. +5 %) |

Within the freeboard the correction acts as expected (the nonlinear loss of heave grows by about a half, up to 1 % of
the motion). The rise of 10 % at the experiment's steepness comes from the deck that closes the tank's STL 0.153 -
0.170 m above the water: the relative wave at the bow (up to 5 wave amplitudes with zeta_d, 0.36 - 0.39 m) stands on
it. With the deck taken off and vertical sides to 0.45 m (validation/17_kcs_nonlinear_fk/high) the correction changes
the heave by -1.5 / -2.5 / -1.0 / +1.0 / +2.3 % and the pitch by -0.2 .. +2.2 %; the heave is then 0 / -4 / -8 / +3 % from
the experiment at lambda/L 2.0 / 1.5 / 1.33 / 1.15 (without the file -2 .. +2 % but -7 % at 1.33; the old hull with its
deck +0.3 .. +5 %). The deck matters by itself (heave -6 and -7 % at lambda/L 1.47 and 1.35 without it): the mesh must
have the hull's real sides above the largest relative wave, which the tank's STL has not. No measurable cost (one interpolation per point).

**Parametric roll against the model tests of Yu et al. (2018) (2026-12-13; fnpf-coral validation/21_kcs_parametric_roll/yu).**
KCS 1/100, GM 0.0127 m, regular head waves of steepness 0.02, lambda/Lpp 1.00 / 1.15 / 1.30, 40 conditions with and
without bilge keels. `fk ... speed U linear_fk` with heave, roll and pitch free, Ikeda's damping at the speed, the
zero-speed database at the encounter frequency (no speed terms). CORAL has parametric roll in all 23 conditions where
it was measured and in 15 of the 17 where it was not: the upper speed limit at lambda/Lpp 1.15 is right, the lower one
is not. The steady amplitudes are too large: with bilge keels 11.8 - 17.0 deg against 5.4 - 12.2 deg (+16 % at best),
without 21.5 - 34.1 deg against 9.3 - 25.8 deg (+19 % at best). Pitch 1.7 - 3.5 deg, as read off the paper's records.
Not in the computation: speed terms of the roll radiation, surge and speed loss, the autopilot's rudder, the real
flare above the tank STL.
