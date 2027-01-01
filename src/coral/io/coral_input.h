/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/
// REEF3D::CORAL: the CORAL input file (model and run), read into a coral_case.
//
// One item per line, '#' starts a comment, a line ending in '\' continues on the next line.
// Keywords followed by key-value pairs; bodies and joints are referred to by name, "ground" is the
// fixed frame. Angles in degrees, SI units, z up, still water level z = 0.
// A word the reader does not know (misspelt, of a newer version, without effect) ends the run with its line.
//
//   gravity <gx> <gy> <gz>                        default 0 0 -9.81 (gravity on all bodies)
//   rho <rho>                                     water density for Morison and mooring (1025)
//   time dt <h> end <t> [start <t0>] [rho_inf <r>] [tol <tol>] [full_newton] [threads <n>] [then <h2> from <t2>]
//        then: a longer step from t2 on, a multiple of dt (after a collision; standalone CORAL only)
//        threads: of the standalone CORAL for the nets of a farm (default: up to 8; the results do not depend on them)
//        rho_inf: spectral radius of the time integration at high frequencies (default 0.8, with nets or ropes 0.4)
//   output dt <h> [file <name>] [only <prefix> ...] [model_time]   (only: the columns whose names start with one of the
//        prefixes; a prefix with * or ? is a pattern for the whole name instead, e.g. only *_tension b*_z: many bodies)
//        With excitation fluid the bodies follow the fluid by a lag; when all hydro loads with it share one lag and no
//        other load takes the waves or the fluid (only hydro loads with excitation fluid, springs and gravity), the
//        output is in the time of the fluid: t = CORAL's time - lag, from the start on (the common lag rounded up to a
//        multiple of the output interval, or of the step); model_time: CORAL's own time
//   shape <body> stl <file> [at <x y z>] [rotz <deg>] [scale <s>]
//        the surface of a body for the output of REEF3D (P 18: the LAGOON store, bodies/<solver>_body, numbered
//        after the fluid solver's own 6DOF bodies; coral_body beside those with excitation fluid's lag: the mesh once and the
//        rigid motion per output, in the time of the fluid): the STL (all its triangles) scaled, turned by rotz about z,
//        then moved by at, in the configuration of the input (the same placement as a hull's database: hydro ... at ...
//        rotz ...); each STL file read once
//   statistics <file> [from <t>] [every <s>] [only <prefix> ...]
//        per column (all, or those of only, as for output): number of samples, mean, standard deviation, min and max and
//        their first times, sampled every step from t = from (the start; in the time of the output), angles unwrapped;
//        written anew every s (60) of simulated time and at the end; kept in checkpoints
//   cable_fatigue <line> <component> kT <Pa/N> kC <Pa m> [kM <Pa/(N m)>] log_a <a> m <m> [m2 <m2> N_knee <N>] [points <n>]
//        fatigue of the dynamic lines that match (a name, also of a line of sections; or a pattern with * ?) from tension
//        and curvature: the stress kT T - (kC c + kM m) . e(theta) at n (16) points around the cross-section (c the
//        curvature, m the friction moment of the armour, EI_stick of the line), rain flow at every step,
//        Miner with N = 10^a R^-m (range R in MPa; slope m2 above N_knee). Several components (conductor, armour)
//        by several statements (io/coral_cable_fatigue.h)
//   cable_fatigue_output [file <file>] [from <t>] [every <s>]
//        its table (cable_fatigue.dat): counted from t = from (the start), written anew every s (600) and at the end; kept
//        in checkpoints
//   body <name> mass <m> [inertia <Ixx Iyy Izz> [<Ixy Ixz Iyz>]] [cog <x y z>] [rpy <r p y>]
//        [velocity <vx vy vz>] [omega <wx wy wz>] [offset <dx dy dz>]
//        (inertia about the CoG, body axes; the joints and loads are set up in the configuration given by
//        cog and rpy, the equilibrium; offset displaces the body afterwards, e.g. for a decay test)
//   initial_pose [offset <dx dy dz>] [rpy <r p y>] [about <x y z>]
//        (after the set-up, every body is turned by rpy about the point and moved by offset: a floater with all
//        on it starts displaced, as OpenFAST's initial platform DOFs; the lines start from there; refused when beam
//        elements end on the ground, whose clamped elements would start strained)
//   joint <name> <fixed|spherical|revolute|prismatic|cylindrical|planar> <body a> <body b>
//        point <x y z> [axis <ax ay az>]
//   waves regular H <H> T <T> [direction <deg>] [phase <deg>]
//        (eta = a cos(w t - k x + phase). Beside a fluid_body in regular waves of FNPF (B 92) the foils still take the water's
//        motion from here: 'phase 90' matches FNPF, whose waves are -a sin(w t - k x) from the point of B 105. Irregular: the
//        same components on both sides, 'waves component' here and waverecon.dat (B 92 51: a w phase direction, a cos(k x - w t
//        - phase), without B 105 from the corner of the basin))
//   waves component a <a> w <w> [direction <deg>] [phase <deg>]
//   waves <jonswap|pm> Hs <Hs> Tp <Tp> [gamma <g>] [wmin <w>] [wmax <w>] [n <n>] [seed <s>] [direction <deg>]
//        [spread <s>]                             (spread: each component its own direction about 'direction', drawn
//                                                 from cos^s, |theta| <= 90 deg; the same frequencies, amplitudes and
//                                                 phases as without spread)
//   waves depth <d> | ramp <t>                    (apply to all components; depth <= 0: infinite)
//        (periods and frequencies are those in the moving water. In a current U along the waves a wave of w0 at a fixed point,
//        a gauge in a tank, has w = w0 - k U, w^2 = g k tanh(k d). With a net in the model irregular waves in finite depth
//        have the return flow under their groups, hydro/coral_waves.h)
//   hydro <name> <file <db> | wamit <root> ulen <L> | panel ...> bodies <b1> [<b2> ...] [state_space]
//        [memory <T> <dt>] [taper] [no_radiation] [no_excitation] [displaced_excitation] [no_hydrostatics] [no_buoyancy]
//        [damping <mode> <value>] [drag <mode> <value>] [volume <i> <V>] [ref <i> <x y z>]
//        (memory: length and sampling of the retardation functions, 20 s and 0.01 s: a ship needs more, e.g. memory 120 0.1;
//        taper: K(t) (1 - t/T) and A_inf fitted to the database's A: the damping is nowhere negative, for a database that ends
//        where the damping is not small, e.g. beside a quay below the resonance of the gap)
//        (modes 1..6N of the database; damping linear, drag quadratic, diagonal entries; displaced_excitation: CORAL's
//        waves' linear excitation at each body's displaced reference point, the phase of each component at its horizontal
//        displacement, as HydroDyn's ExctnDisp 1, for a large offset)
//        [excitation fluid [harmonics <1|2> | heading <deg>] [lag <s>] [sample_depth <z>] [stencil <d>]
//          [kernel_dt <s>] [kernel_tol <x>] [kernel_modes <1-6> ...] [kernel_wmax <w>] [drift_tau <s>] [course <deg>]]
//        a forward-speed database (seakeeping ... database): the elevation sampled at the reference point moving with
//          the ship at its speed along course (the direction of advance in the fluid's frame, 0: +x; 180: -x, head seas
//          of waves made along +x), so at the encounter frequency; X at the database's heading (or heading - course);
//          forces and motions in the ship's frame (CORAL's model), which moves with it
//        excitation fluid: the excitation from the waves at the bodies: the sampled fluid (fluid_kinematics), or CORAL's
//          waves at points, one-way (coral/hydro/coral_fluid_excitation.h): the elevation, the horizontal velocity at
//          sample_depth (-1 m) and its gradients (stencil +-d, 1 m) at each body's reference point drive X expanded in
//          the heading harmonics |n| <= 2 (no wave direction needed; harmonics 1: elevation and velocity; heading: the
//          elevation alone with X at that heading; or line <L> <n> [<deg>]: a body as long as the waves: elevation and velocity at
//          n points (odd) on a line of length L through the reference point, deg from the database's x axis, fitted to X
//          over all headings);
//          kernels every kernel_dt (0.05 s), not causal (tau_c, where their
//          tail is below kernel_tol, 0.01, over the modes of kernel_modes: all with an excitation by default; the modes
//          the joints hold need not lengthen it), tapered to zero up to kernel_wmax (the database's highest frequency): the
//          force follows the waves by lag (tau_c + kernel_dt; several hydro lines without lag: all the largest of
//          theirs, so that all bodies move with the waves of the same time); slow_drift newman: the slowly varying drift
//          from the same channels (Newman's approximation with the database's D(w, beta), no sum-frequency part; the
//          drift kernels count in the lag; drift_tau cuts them at |tau| <= s, D smoothed over about 2 pi/s in w: a D with
//          narrow resonance peaks otherwise lengthens the lag); not with slow_drift mean|qtf|qtf_mean, sum_frequency or
//          drift_damping (they need CORAL's wave components);
//          channel <name>_<body>_eta (the elevation at t - lag)
//        file and wamit: [at <x y z>] [rotz <deg>] places the database (its frame turned by rotz about z, then moved by
//          at, z = 0): one hull's database for many bodies (boats in their berths); reference points moved, A, B, C and
//          A_inf turned, X, the drift and the QTFs turned and with the incident waves' phase at the new place; each
//          database file is read once
//        panel: the database from CORAL's panel solver (coral/panel/coral_panel_solver.h), one 'panel' per body:
//          panel <mesh.gdf | mesh.dat | mesh.stl | sphere <R> <n> <m> | cylinder <R> <draft> <n> <m> <nr>
//                | box <Lx> <Ly> <draft> <nx> <ny> <nz> | wigley <L> <B> <T> <nx> <nz>> [scale <s>] [rotz <deg>] [at <x y z>]
//          frequencies <w_min> <w_max> <n> [headings <deg> ...] [depth <h>] [lid] [heel <deg>] [quay <y>] [save <db>] [vtk <file>]
//          [gap_lid <x0> <x1> <y0> <y1> <epsilon> [<nx> <ny>]] ... [gap_elevation <file>]
//          (heel: the hull (one STL file with its freeboard) at this roll angle, afloat with the same volume: the loads in her steady
//          position, for a sailing boat or a ship with a list; at 20 deg every heave also rolls her, which the upright hull
//          does not have; quay: beside a solid vertical wall along x at y, by the bodies' mirror images; X with the reflected wave, per
//          unit incident amplitude; first order only; coral/panel/coral_panel_quay.h)
//          [drift <fixed|free> [drift_method <far|near|both|control|all>] [drift_control <factor>]
//                 [drift_stiffness <mode> <k>] [drift_mass <i> <m> <x y z> <Ixx Iyy Izz>] [qtf | qtf_potential
//                 [qtf_dw <dw>] [qtf_fs <factor> <ds>] [qtf_fs_direct]] [qtf_sum <s_max>] [qtf_band <dw>]
//                 [qtf_heading_band <deg>]] [interaction [interaction_dw <dw>]]
//          (the mesh in the global frame at equilibrium, still water level z = 0; references default to the bodies'
//          positions; gap_lid: a damping lid on the free surface between the hulls (this rectangle outside of the waterlines,
//          nx x ny cells; dphi/dz = w^2/g (1 + i epsilon) phi): the gap resonance of side-by-side hulls or a moonpool, which potential flow
//          overpredicts; 0: no damping, the elevation only; gap_elevation: amplitude there per frequency and heading:
//          mean, largest, at the middle (hulls held; with drift free also moving); lid: panels inside the waterlines against irregular frequencies; save writes the database
//          in CORAL's format for 'file'; depth from 'depth' or 'waves depth', <= 0 infinite; drift: the mean drift
//          forces and moments, the body held fixed or free with its mass, cog and inertia from the model (or
//          drift_mass: those of the whole system, inertia about its cog), the
//          'damping' entries and drift_stiffness (moorings, linear) in its motions; far field (momentum, one body,
//          the default for one body), near field (pressure, each body) or control surface (momentum through a
//          cylinder about each body, radius drift_control (1.2) times the body's; surge, sway and yaw; the default
//          for several bodies, with fs_damping > 0 the near field) in surge and sway; heave, roll and pitch from the near field; qtf: the
//          difference-frequency QTF of all frequency and heading pairs (near field, six modes); qtf_potential: with the
//          second-order potential's part (indirect method) for the pairs with w_k - w_l <= dw (0.5 rad/s), the
//          free-surface integral out to factor (4) times the bodies' radius, cells ds (0: a sixth of the shortest wave);
//          qtf_sum: the sum-frequency QTF for w_k + w_l <= s_max, likewise; the free surface then out to at least
//          three beat lengths 2 pi/(k(s_max) - 2 k(s_max/2)); the free-surface points beyond 2.25 times the bodies'
//          radius take the propagating wave by a multipole expansion and the local field from clusters of panels,
//          qtf_fs_direct evaluates every point from the panels; qtf_band: the difference-frequency QTF only for
//          |w_k - w_l| <= dw, qtf_heading_band: only for the heading pairs within deg of each other (the rest zero,
//          not computed or stored; for slow drift in directional seas); interaction: bodies that are translated copies of body 1
//          by the isolated body and its interaction through partial waves (Kagemoto & Yue), near-field drift;
//          interaction_dw: the isolated body every dw only, interpolated, the interaction at every frequency; panel/README.md)
//        [slow_drift <mean|newman|qtf|qtf_mean>] [drift_damping] [sum_frequency] [current <U> <dir deg>] (the drift
//        forces of the database in the time domain: the mean of all wave components, the slowly varying force by
//        Newman's approximation, by the full difference-frequency QTF, or by the QTF with its diagonal the database's
//        mean drift; drift_damping: wave drift damping by Aranha's formula from D(w, beta) on the bodies' horizontal
//        velocities relative to the current (current: U [m/s] towards dir; it implies drift_damping, and the drift
//        then includes Aranha's change of the mean drift in the current); sum_frequency: the sum-frequency force of
//        the database's QTF)
//        [ship_axes] (one body: the database turns and moves with it, for a ship that swings at her mooring or drifts: added
//        mass, damping, memory and restoring in her axes with the terms of the turning axes (Munk's yaw moment too: no 'munk' in
//        hull_calm), waves by their direction relative to her and at her place; without it, a line on the screen once she has
//        turned by 10 deg; coral/hydro/coral_hydro_load.h)
//   resistance <name> panel <mesh.gdf | mesh.dat | mesh.stl | wigley <L> <B> <T> <nx> <nz> [a2 <a>] [freeboard <h> <n>] | box ...> [scale <s>] [rotz <deg>]
//          [at <x y z>] (froude <Fr> ... | speeds <U> ...) [length <L>] [method <michell|dawson|both|nonlinear|all>] [lambda_max <l>]
//          [fs_up <a>] [fs_down <b>] [fs_width <w>] [fs_per_wave <n>] [fs_dx_max <d>] [fs_growth <q>]
//          [nonlinear <n> [nl_raise <x>] [nl_relax <x>] [nl_tol <x>]] [nl_iterations <40>] [nl_tolerance <0.002>] [nl_relax <1>] [fs_raise <a>]
//          [depth <h>] [tank <W> | tank_width <W>] [mass <m>] [cog <x y z>] [running_trim [iterations <n>] [tolerance <t>]]
//          [free_surface <prefix>] [save <file>] [vtk <file>]
//        the steady wave resistance in calm water of a hull advancing along +x (bow at the largest x), deep water or over a flat
//        bed (depth <h>), between the walls of a tank (tank <W>: y = +-W/2, method dawson or nonlinear; tank_width the same for the
//        nonlinear one), fixed sinkage and trim or the running ones, computed while the input is read and written to save (<name>_resistance.dat): Michell's
//        thin-ship integral and Dawson's double-body linearised Rankine panel method (coral/panel/coral_panel_resistance.h).
//        The mesh is the wetted hull below z = 0, symmetric about y = 0; length: the reference length of Fr (default the
//        waterline length). fs_*: Dawson's free-surface grid (in L: 0.75 ahead, 1.5 behind, 0.6 wide; 24 panels per
//        transverse wave, at most 0.025 L, lateral growth 1.02); free_surface writes the elevation per speed.
//        nonlinear <n> (method dawson, both or all): from Dawson's solution on by Raven's iteration on the wave surface, on the same grid, at
//        most n steps; nl_raise: height of the sources over the surface in panels (1.5), nl_relax: share of each step (1), nl_tol: change of
//        the elevation over 2 pi U^2/g at which it stops (1e-4).
//        method nonlinear (all: the three of them): both conditions of the water surface on the surface itself, the hull wet up to the wave along
//        her side, by iteration (coral/panel/coral_panel_nonlinear.h); the mesh then reaches above the water (freeboard, higher than
//        the bow wave), and a transom stern has its transom in the mesh, plane and across: the water leaves its lower edge if that is less than
//        0.3 U^2/(2 g) above the still water, dry behind (the counter ahead of it needs panels narrow enough across to give the waterline
//        there); running_trim: she sinks and trims with the iteration; nl_iterations, nl_tolerance:
//        the residual of the kinematic condition over U; nl_relax: share of each change of the surface (halved by itself, twice at most, if it
//        diverges); fs_raise: height of the source panels above the water, in their length (0.8; 0.45 if more than 8 waves
//        lie along the grid behind the bow). depth, tank_width with this method: a flat bed h below the still water, vertical walls
//        at y = +-W/2, she in their middle (fs_width is then W/2; without it, over a bed, walls at fs_width, by default 2.5; squat with running_trim;
//        a slow ship, Fr below about 0.13: fs_per_wave 3 or 4, too coarse for her small waves, which then stay out, the squat does not need them). In save after the columns of the others;
//        free_surface then writes <prefix>_nl_<i>.dat and the wave along the side, <prefix>_side_<i>.dat.
//        Nothing else needed in the file ('time dt 1 end 0' skips the time integration).
//   seakeeping <name> panel <mesh | wigley ... | box ...> [scale] [rotz] [at] (froude <Fr> ... | speeds <U> ...) [length <L>]
//          (wavelengths <lambda_min/L> <lambda_max/L> <n> | frequencies <w0_min> <w0_max> <n> | encounter <we_min> <we_max> <n>)
//          [heading <deg> | headings <deg> ...] [mass <m>]
//          [cog <x y z>] (gyration <kxx> <kyy> <kzz> | inertia <Ixx> <Iyy> <Izz>) [free <modes 1..6>] [m_range <r>] [lid]
//          [method <encounter | rankine>] [fs_up <a>] [fs_down <b>] [fs_width <w>] [fs_per_wave <n>] [fs_dx_max <d>]
//          [fs_growth <q>] [neumann_kelvin] [uniform_fade <x0> <x1>]... [fade_potential] [frequency_threads <n>] [waterline <file>] [radiation <auto | upwind | damping>] [damping_tau <t>] [beach_width <b>] [beach_strength <s>]
//          [mode shapes <mode_shapes.dat> <q> [nodes <prefix>] | mode bending <n> <x0> <x1> [axis <z>]] ... [modal <name>]
//          [depth <h>] [tank <W>] [save <file>] [database <file> [hull_waves <file> <x y z> <R>]...] [quiet]
//        motions and added resistance of a ship advancing along +x in regular waves of deep water or, with depth, over a flat
//        sea bed (heading 180: head waves, the default), computed while the input is read and written to save (<name>_seakeeping.dat), per speed and wave
//        frequency w0: radiation and diffraction at the encounter frequency with the zero-speed Green function, the
//        m-terms of the uniform stream and the forces by Tuck's theorem (the speed terms of Salvesen-Tuck-Faltinsen), the
//        motions of the free modes (default all; free 3 5: heave and pitch), the added resistance by Maruo's far-field
//        formula with the forward-speed Kochin function of the sources (free and held fixed) (panel_solver::seakeeping).
//        mass default rho times the volume; the gyration radii about the cog; lid: the waterplane lid against the
//        irregular frequencies (recommended); m_range: Maruo's open ranges of m to this times max(g/U^2, k0) (10).
//        method rankine (coral/panel/coral_panel_rankine.h): Rankine sources on the hull and on a free-surface grid per
//        frequency, the unsteady potential linearised about the double-body flow (its m-terms, the free-surface condition
//        along the grid lines by Dawson's upwind difference; tau = U w_e/g > 1/4 only), Maruo with the Kochin function by
//        Green's identity (hull, waterline, the free-surface forcing of the Neumann-Kelvin condition); fs_*: the grid in L
//        (0.3 ahead, 1.0 behind, 0.6 wide, 10 panels per the shortest wave, at most 0.03 L, lateral growth 1.05);
//        neumann_kelvin: the uniform stream instead of the double-body flow. uniform_fade: the double body faded to the
//        uniform stream from x1 to x0 (may repeat); fade_potential: that fade in the hull condition of the steady flow
//        (W stays a potential flow; panel/README.md).
//        waterline <file>: the relative wave elevation at the waterline edges per unit wave amplitude (the whole one and
//        the incident wave's alone, less the vertical motion), a block per frequency; with the near field, one heading.
//        depth <h> (rankine): the water depth, for the whole calculation and the database (its depth <h>; use it with 'waves depth <h>');
//        without it deep water, whatever 'waves depth' says. The speed below (g h)^(1/2) (panel/README.md);
//        tank <W> (rankine): the walls of a towing tank at y = +-W/2, head or following waves, near field only.
//        hull_waves (rankine, with a database, one ship, without mode; may repeat): the waves that the ship makes herself within R of the place x y z, in the axes of the mesh: those she
//        scatters and those of her motions, for 'propeller ... in_waves hull_waves <file>' (coral/panel/coral_panel_own_waves.h); the place: the centre of the propeller, R its radius;
//        near_body: the near-field added resistance (Raw_near) in the ship's axes, without the second derivatives of phi and of
//        the steady flow on the hull (one ship, the double body without fades; panel/README.md).
//        frequency_threads <n>: so many frequencies solved at once (default 1), the memory of n frequencies together.
//        radiation: upwind (tau = U w_e/g > 1/4),
//        damping (zones b longest waves wide about the grid, nu = s w_e r^2, a central difference; any tau, U = 0 too; default
//        b 1, a warning where they return more than 10 % of a side wave),
//        mode (rankine; may repeat): a generalized mode after the six rigid ones, the mode q of a linear analysis' file or
//        the bending mode n of a uniform free-free beam (coral_panel_modes.h), symmetric or antisymmetric about y = 0;
//        free 7 ..: these modes; their modal mass, stiffness and damping from 'modal <name>' (defined before), else the
//        mass and frequency of the file; their amplitudes and phases after the last column of save; the database holds
//        them ('hydro ... file <db> ... modal <name>').
//        auto (default: upwind above tau damping_tau, else damping; damping_tau default 1/4; the upwind A and B settle only
//        from tau of about 0.6, panel/README.md). The symmetric hull, one body. database (rankine): the
//        hydrodynamic database for the time domain (hydro ... file), one per speed (several speeds: _1, _2 before the
//        extension): encounter frequencies, A, B, X, the added resistance as mean drift, A_inf, B_inf, C_speed; hydro
//        then runs in the frame moving with the ship (the waves arrive at w - k U cos beta), radiation
//        -A_inf xi'' - B_inf xi' - C_speed xi - int K xi' (K from B - B_inf, A_inf fitted to the database);
//        slow_drift mean or newman (the added resistance); excitation fluid with the sampling points moving with the ship
//        (course). encounter (database only): the encounter frequencies of the database, w0 = w0(we) per heading;
//        headings (with encounter): several headings in one database (a heading and its mirror 360 - heading solved once),
//        any between head and beam seas on both sides (following seas only where w0(we) exists): excitation fluid fits
//        the channels over them (harmonics 1 or 2: short-crested seas, coral/hydro/coral_fluid_excitation.h)
//   pto <name> (joint <joint> [rotational] | a <body> <x y z> b <body> <x y z>) [k <k>] [c <c>] [q0 <q>] [F0 <F>]
//        [coulomb <Fc>] [v_eps <v>] [c_loss <c>] [coulomb_loss <Fc>] [F_max <F>] [P_max <P>]
//        [stops <qmin> <qmax> <k_stop> [<c_stop>]] [latching <t_hold> <c_latch> [<k_latch>]] [declutching <t_hold>]
//        [hydraulic ...] [generator ...] [tune ...] [schedule <file> | user <library> ... | mpc ...]
//        (elements and controllers of the PTO library, coral/pto/coral_pto_element.h; in a joint, or between a
//        point on body a and one on body b (link: q the change of their distance, the force along the line,
//        positive pushing them apart; an actuator or cylinder between a flap and the ground, a rod, a tether: the
//        motion conversion of the geometry is exact), coral/pto/coral_pto.h)
//        hydraulic A_a <A> [A_b <A>] V_a0 <V> [V_b0 <V>] A_v <A> V_hp <V> p_hp_pre <p> [p_hp0 <p>] V_lp <V> p_lp_pre <p>
//            [p_lp0 <p>] D <D> J <J> b_gen <b> [beta <B>] [rho_oil <rho>] [Cd <c>] [dp_crack <p>] [dp_open <p>]
//            [kappa <k>] [C_leak <c>] [eta_m <e>] [c_w <c>] [w0 <w>] [T_max <T>] [p_relief <p> K_r <K>] [dt_sub <dt>]
//            (PTO-Sim type hydraulic PTO, coral/pto/coral_pto_hydraulic.h: double-acting cylinder (areas cap and rod
//            side, chamber volumes at the start with the hoses, A_b and V_b0 default to A_a and V_a0), four check
//            valves (open area, discharge coefficient 0.61, cracking pressure 0, opening range 1e5 Pa), HP and LP gas
//            accumulators (volume, precharge, initial pressure: default the precharge; polytropic kappa 1.4), motor
//            (displacement [m^3/rad], leakage [m^3/(s Pa)], torque efficiency), shaft (inertia, friction), generator
//            torque b_gen w (|T| <= T_max), relief valve HP -> LP; bulk modulus 1.5e9 Pa, oil 850 kg/m^3; pressures
//            relative to the ambient (a single-rod cylinder pushes with p (A_a - A_b) at rest); sub-step 1e-3 s of the
//            implicit integration; channels <name>_pa, _pb, _php, _plp, _w, _Qm, _Pgen (generator shaft power) and with
//            a generator _Pe, _Ee)
//        generator (ideal [eta <e>] | map <file> | pmsg kt <kt> [R <R>] [k_fe <k>]) [ratio <n>] [eta_gear <e>]
//            [eta_conv <e>]
//            (electrical side, coral/pto/coral_generator.h: of the direct drive, or on the shaft of the hydraulic motor;
//            ideal efficiency, an efficiency map (first line 0 T_1 .. T_m, then w eta_1 .. eta_m; speed and torque
//            absolute, bilinear), or a permanent-magnet machine with field-oriented control (torque or force constant
//            kt = 3/2 p lambda or 3/2 pi/tau lambda, phase resistance R, iron losses k_fe w^2); a gear, rack and
//            pinion or ball screw turns the PTO rate into the shaft speed ratio qd and the force into F/ratio with the
//            efficiency eta_gear; power electronics eta_conv; motoring (reactive control) pays the losses; channels
//            <name>_Pe (delivered power), _Ee, with pmsg _I)
//        tune (passive | reactive) T <T> (table <file> | hydro <hydro> mode <i>) [mass <m>] [C <C>]
//            (gains of a single-DOF absorber at the period T: passive c = B_opt, reactive k = w^2 (m + A) - C,
//            c = B (with c_loss the loss in parallel); A(w), B(w) from a table 'w A B' (the pto_hydro.dat of X 506,
//            C needed) or mode i of a hydro database (C from it); mass: default the mass of body b of a translational
//            joint, needed for a link or rotation)
//        schedule <file>
//            (K, B, F0 of the generator from a table 't k c [F0]', linear in time: gains per sea state in long runs)
//        user <library> [params <n> <p1> .. <pn>] [period <T>]
//            (a controller of one's own in a shared library, C interface in coral/pto/coral_pto_wec_control.h: from
//            t, q, qd, F, P and the parameters it sets K, B, F0 of the generator, every step or every period T;
//            optional functions to save and load its state for restarts; example
//            Regression/unit/coral_pto_user_example.c)
//        mpc Tc <T> [N <n>] [r <r>] [q_max <q>] [w_q <w>] (hydro <hydro> mode <i> | [A_inf <A>] [C <C>]) [B <B>]
//            [mass <m>] [excitation <t Fe table>] [no_radiation]
//            (model predictive control of a single-DOF absorber, coral/pto/coral_pto_wec_control.h: every period Tc the
//            force sequence over N periods (default 40) that maximises the absorbed energy minus r/2 F^2 (a regularisation
//            0.01 Tc/(m + A_inf) is always added to r), |F| <= F_max of
//            the PTO, a soft stroke limit q_max (quadratic penalty w_q, default automatic); the model: mass, A_inf, C and
//            the radiation memory (state space of the database mode) of the hydro database or given, linear damping B
//            (plus c_loss); the excitation predicted from the linear excitation of the hydro database (CORAL's waves)
//            or from a table t Fe (e.g. with a resolved fluid); a horizon of about two wave periods; channel _Fmpc)
//        (schedule, user and mpc set the force once per step or period: they replace latching and declutching; the
//        generator, the limits, the stops and the losses stay)
//   drive <name> joint <joint> (sine <amplitude> <period> [phase <deg>] | file <t q table> [scale <s>] [periodic])
//        [ramp <t>] [q0 <q>] [rotational] [k <k>] [c <c>]
//        (prescribed joint motion by a stiff spring-damper, default k 1e7, c 1e4; a sine, or any motion from a
//        table through a C1 cubic Hermite curve, held at the end values outside the table unless periodic;
//        forced oscillation in a resolved fluid, coral/pto/coral_joint_drive.h)
//   jforce <name> joint <joint> file <t F table> [scale <s>] [ramp <t>] [periodic] [rotational]
//        (prescribed force along the joint axis, or torque about it, interpolated in the table, 0 outside
//        it unless periodic; system identification with a multisine or chirp force, coral/pto/coral_joint_force.h)
//   flywheel <name> body <b> axis <ex ey ez> J <J> (speed | torque) (sine <amplitude> <period> [phase <deg>] | file <t y table>)
//        [scale <s>] [periodic] [rpm0 <n>] [ramp <t>]
//        (a balanced wheel on board, its axis in the axes of the body (1 0 0: roll), inertia J about it [kg m^2]; mass and
//        inertia of the body include the wheel at rest on board. speed: relative to the body, in rpm (table: C1 curve, held at its
//        end values), plus rpm0; ramp: cosine ramp of the sine or table. torque: of the motor on the wheel [N m] (table: linear,
//        zero outside), rpm0 the speed at t = 0. The body gets the reaction -J W' e and the gyroscopic moment -w x J W e: roll
//        exciters of model tests, gyroscopic stabilisers, coral/pto/coral_flywheel.h.
//        Channels <name>_rpm, _T (motor torque), _P (its power), _Mx _My _Mz (moment on the body, axes of the body))
//   spring <name> a <body> <x y z> b <body> <x y z> (k <k> [T0 <T>] [tension_only] | EA_curve <file>) [c <c>] [L0 <L>]
//        [break_time <t>] [break_tension <T>]
//                                                 (EA_curve: a rope or hawser by its table of strain and tension, as the mooring
//                                                 lines', slack below L0; break_time: released at that time)                      (break_tension: lets go for good when the tension reaches T, e.g. a
//                                                 mooring rope at its breaking load; the time is printed, channel
//                                                 <name>_broken)
//        [float [follow <T>]]                     (float: end b on the ground rides on the water surface, a cleat on a
//                                                 floating pontoon: its z is the height above the water at its x, y;
//                                                 the elevation from fluid_kinematics, else CORAL's waves, as late as
//                                                 the bodies with excitation fluid (the lag; at least 0.05 s); follow:
//                                                 the pontoon follows like a critically damped oscillator of period T
//                                                 (0: exactly); channel <name>_float_z)
//   contact <name> a <body> <x y z> b <body> (plane <x y z> normal <nx ny nz> [size <l> <w> along <ax ay az>]
//          | cone <x y z> [axis <ax ay az>] seat_radius <R> angle <deg> height <H> [seat_k <k> | seat_curve <file>])
//        [radius <r>] (k <k> [exponent <p>] | curve <file>) [chi <s/m>] [mu <mu> [kt <kt>] [ct <ct>]]
//        (a point of body a against a surface of body b, pushing only: fenders between ships, deck supports and grillages, the
//        mating cones of a float-over; coral/structure/coral_contact.h. plane: normal towards a; size: only a rectangle
//        about the point, l along 'along', w across; cone: a receptor, its seat's centre, the axis out of the mouth (0 0 1),
//        half angle from the axis; radius: the free height of the fender in front of a's point, or the radius of the pin's
//        round tip about it; force k d^p or a table of compression [m] and reaction [N], times (1 + chi d'); mu: friction with
//        stick and slip (kt, ct: tangential stiffness and damping while it sticks); channels <name>_gap (< 0: compressed), _N,
//        _Ft, plane: _E (energy absorbed on the curve), cone: _seat_gap, _seat_N, _offset, _in (1: the pin inside))
//   winch <name> a <body> <x y z> b <body> <x y z> EA <EA> [k_a <k>] [c <c>] [L0 <L> | T0 <T>]
//        [hoist <v> [from <t>] [until <t>] [ramp <s>]] ... [hoist file <t h table>]
//        [tension <T> [from <t>] [until <t>]] [compensate <eta> [from <t>] [until <t>] [tau <s>] [ramp <s>] [delay <s>]
//        [stroke <m>] [centre <s>] [to <body> <x y z>]] [wire_mass <kg/m> [wire_weight <N/m>]]
//        [v_max <v>] [break_tension <T>] [break_time <t>]
//        (a wire from the winch or crane tip at a to the hook at b, pulling only, its stiffness with the length out, k_a in
//        series (the crane); L0: the unstretched wire out at the start, or T0: from this tension (0) in the configuration of
//        the input; hoist: speed (> 0 up) within an interval, may repeat, or a table of the length hoisted; tension: a
//        constant-tension winch (exact up to the speed v_max); compensate: pays out eta times the vertical velocity
//        of a (heave compensation), or of a relative to a point of another body (landing on a moving deck); ramp: fades it in and
//        out inside of its interval, delay: of the measured velocity, stroke: of the compensator's cylinder (in wire, both
//        ways together), centre: time constant that leads it back to the middle (then channel <name>_stroke); wire_mass,
//        wire_weight: the wire's own mass, and its weight in water (default in air), for long wires (then channel
//        <name>_tension_tip, _tension is that at the load);
//        break_time: a quick release; channels <name>_length, _wire (unstretched, out), _tension; coral/structure/coral_winch.h)
//   lifted <name> body <b> at <x y z> (box <Lx> <Ly> <H> | cylinder <D> height <H>) [volume <m^3>] [perforation <p>]
//        [Cs <5>] [Cd_z <2.5>] [Cd_pierce <1>] [Cd_x <2>] [Cd_y <2>] [k33 <1>] [k11 <1>] [added_mass <file>] [columns <nx> <ny>]
//        [chamber (open | holes <m^2>) [area <m^2>] [vent <m^2>] [Cd_vent <0.62>] [Cd_holes <0.62>] [cushion <0.02>]]
//        (an object on a crane's hook through the surface of the water: buoyancy, added mass that grows with the submergence,
//        slamming, drag, in CORAL's waves or the fluid's (fluid_kinematics) along it. at: the centre of its bottom; a box along
//        the body's axes, or a cylinder along its z; volume: of its material (default all of it); perforation: open share of its plan
//        area, 0 to 0.5; Cs: slamming coefficient at the first contact; Cd_pierce: drag while it pierces the surface; k33, k11:
//        factors on the added mass; added_mass: a table of the submergence of the bottom [m] and the vertical added mass [kg];
//        chamber: water and air inside, a suction anchor open at the bottom or a hull with holes, the vents of its lid (area; 0:
//        closed), cushion: the air that stays under the lid, per height. Several parts on one body: several lines.
//        channels <name>_Fx _Fy _Fz _h (mean submergence of the bottom) _buoyancy _slam _drag, chamber: _lid (its force on the
//        body) _level (water inside) _pressure (of the air); coral/hydro/coral_lifted_object.h)
//   transfer <name> from <body|ground> [<x y z>] to <body|ground> [<x y z>] (mass <m> [start <t>] duration <T> | file <t m table>)
//        (mass moved in time between points of two bodies, weight and inertia: cargo from ship to ship, ballast; ground: from or
//        to outside, no point; channel <name>_mass; coral/structure/coral_mass_transfer.h)
//   hawser <name> a <body> <x y z> b <body|ground> <x y z> (EA <EA> | curve <file> [relative]) [MBL <T>] [no_break]
//        [tail <L> (tail_EA <EA> | tail_curve <file>)] [inboard <L>] [pretension <T> | L0 <L>] [c <c>]
//        [brake <T>] [constant_tension <T> [band <b>] [winch_speed <in> <out>]]
//        (a mooring line of a berthed ship from its chock (a) to a bollard (b): straight, only pulling, its stiffness EA or
//        a load-elongation curve (a file of strain and tension [N], per MBL with relative), in series a tail (pennant) of
//        the unstretched length L with its own; inboard: the length from the drum to the chock; pretension: the tension in
//        the configuration of the input (or the whole unstretched length L0); parts for good at MBL unless no_break;
//        brake: the winch's drum slips at this tension; constant_tension: an automatic winch that pays out above
//        (1 + band) T and heaves in below (1 - band) T (band 0.1) at most at the drum speeds (in 0.2, out 0.5 m/s);
//        for hoisting and heave compensation: winch, a plain hawser: spring ... EA_curve;
//        channels <name>_length, _tension, _payout (with a winch), _broken (with MBL); structure/coral_hawser.h)
//   fender <name> [on <body>] at <x y z> direction <nx ny nz> height <H> ship <body> [side <x y z>]
//        (cone <R> | curve <file> | linear <k>) [rated_deflection <d>] [loss <l>] [friction <mu> [shear <k>]] [diameter <D>]
//        (a fender on the quay (or on a body) at the point 'at', H long along 'direction' towards the ship, against the
//        plane side of the ship (through 'side', across the direction; default: just touching the fender); the reaction
//        of a generic cone fender with the rated reaction R at 72 % deflection, a performance curve (a file of deflection
//        [m] and reaction [N]) or k d; loss: the share of the reaction lost on the way back; friction along the
//        ship's side through the shear stiffness k (default a fifth of the initial stiffness); a warning beyond the rated
//        deflection; channels <name>_deflection, _R, _friction; structure/coral_fender.h;
//        between two ships: contact)
//   passing_ship <name> (length <L> beam <B> draft <T> [cb <Cb>] | mesh <file> [scale <s>]) from <x> <y> [heading <deg>]
//        speed <V> [t0 <t>] [depth <h>] [stations <n>]
//        (the potential flow of a slender ship passing at constant speed, amidships at 'from' at t0 (the start), for the
//        hull_flow loads without a fluid grid; subcritical, without its waves; the depth of all of them from one 'depth' or
//        'waves depth'; hydro/coral_passing_ship.h)
//   flow_wall <x> <y> normal <nx> <ny>
//        (a vertical wall, a quay, that reflects the passing ships' flow: the point on it and its normal; at most two,
//        parallel)
//   hull_flow <name> body <b> (length <L> beam <B> draft <T> [cb <Cb>] | mesh <file> [scale <s>]) [at <x> <y>]
//        [heading <deg>] [stations <n>] (hydro <hydro> | added_mass <c22> [added_mass_surge <c11>]) [Cd <c>] [Cf <c>]
//        [with_waves] [memory <T> | no_memory] [quay <y> [depth <h>]]
//        (the loads of long waves, passing ships and currents on a moored ship, strip by strip along the hull (40): the
//        water from the resolved fluid (fluid_kinematics: SFLOW, NHFLOW, FNPF, the ship not in it), else from the
//        passing_ships (with_waves: and the waves of the case), else from the waves; the hull with its bow along heading
//        (default: the body's), amidships at 'at' (default: the body's cog); added mass coefficients A11/(rho V) and
//        A22/(rho V) of a hydro line above at its lowest frequency, or given; a database of five frequencies or more: the
//        ship's own disturbance of the sway follows the frequency through its damping, memory T (60 s), for waves down to
//        about the ship's length (no_memory: not); quay: a solid quay along x at y, as in 'hydro ... panel ... quay': the
//        water of a passing ship is at rest there and meets only a part of the sway added mass (panel/coral_panel_hull_quay.h;
//        without it sway and yaw are about 1.6 times model tests beside a quay); cross-flow drag Cd (1) and skin friction Cf
//        (0.004) on the velocity relative to the ship; beside 'hydro ... no_excitation' for the ship's own hydrostatics,
//        added mass and damping; channels <name>_Fx .. _Mz (ship's axes, about amidships at the water line), _eta
//        (amidships); hydro/coral_hull_flow.h)
//   linear6 <name> body <b> point <x y z> [k <k1..k6>] [c <c1..c6>]       (diagonal stiffness, damping)
//        [K <36 values>] [C <36 values>]           (full 6x6 matrices, row by row, e.g. coupled springs)
//   force <name> body <b> [point <x y z>] [F <fx fy fz>] [M <mx my mz>] [ramp <t>] [until <t>]
//        [file <t Fx Fy Fz Mx My Mz table> [scale <s>] [periodic]] [frame <global|body>]
//        (constant load; until: released at that time, e.g. a free decay from the equilibrium under the load with static;
//        file: plus a force and moment in time (global, at the point moving with the body, linear in time, zero outside
//        the table), e.g. another code's wave excitation replayed on the body; periodic: the table repeats; frame body:
//        F, M and the table in the axes of the body (those of its inertia) and turning with it: loads made on board, e.g. the
//        measured moment of an exciter in a ship model; for a flywheel see 'flywheel')
//   roll_damping <name> body <b> (linear <B1> quadratic <B2> | ikeda ...) [strips <n>] [span <x0> <x1>]
//        [mode shapes <mode_shapes.dat> <q> [nodes <prefix>] | mode bending ... modal <name>]
//        (viscous roll damping M = -(B1 p + B2 |p| p) about the body's x axis, p the roll velocity [N m s, N m s^2];
//        ikeda: Ikeda's component method (friction, eddy, lift, bilge keels; coral_roll_damping.h):
//          ikeda (mesh <file> [scale <s>] [stations <n>] | section <x> <breadth> <draught> <sigma> ... | simple)
//                [length <L>] [beam <B>] [draft <d>] [cb <Cb>] [cm <Cm>] [og <OG>] [bilge_keel <breadth> <x0> <x1>]
//                [speed <U>] period <T> amplitude <deg> [nu <nu>] [rho <rho>]
//        axis <ex ey ez>: the hull's longitudinal direction, global at the set-up (default: the body's x axis);
//        the sections cut from a panel mesh (40 stations) or given; L, B, d, Cb, Cm from them unless given; og: the
//        centre of gravity below the water level (default: -z of the body's cog); B1 and B2 fitted to the equivalent
//        damping at the amplitude and at half of it, at the period; simple: the regression of Kawahara et al. (2009)
//        from L, B, d, Cb, Cm alone, zero speed; the components are printed;
//        strips <n> (20 with modes): the hull in n strips with their own coefficients (Ikeda's method with sections:
//        fitted per strip; else shares of B1, B2 by length over 'span <x0> <x1>') and, with 'mode ... modal <name>'
//        (as fk), their own roll velocity p + sum dq_j/dt theta_xj(x_s): the torsion of a flexible hull is damped as
//        its roll, the modes get Q_j = sum M_s theta_xj; channels <name>_M, _P, _Q<j>)
//   fk <name> body <b> mesh <file> [scale <s>] [at <x y z>] [speed <U>] [linear_fk [displaced] [vertical] [heel <deg>]] [no_stretching] [no_hydrostatics]
//        [no_waves] [depth <d>] [rho <rho>] [mode shapes <mode_shapes.dat> <q> [nodes <prefix>] | mode bending <n> <x0> <x1>
//        [axis <z>]] ... [modal <name>] [waterline <file>]
//        (body-nonlinear Froude-Krylov and hydrostatic loads: the waves' and the hydrostatic pressure integrated over
//        the instantaneous wetted surface of the hull (coral_fk_load.h). mesh: the whole hull with its freeboard at
//        the body's initial position, water level z = 0 (.gdf, .dat, or .stl: all its triangles); speed: the waves at
//        x + U t (a database at speed); linear_fk: minus the linear Froude-Krylov force on the mean wetted surface,
//        beside 'hydro ... no_hydrostatics no_buoyancy' with its full excitation (the diffraction remains);
//        displaced: that linear force where the body is now, for 'hydro ... displaced_excitation': a boat that sails;
//        vertical: the nonlinear part only in heave, roll and pitch: its horizontal mean is one part of the wave drift and far too
//        large alone; the mean drag then from hull_strips or the drift of the database;
//        heel: the mean wetted surface heeled by this roll angle, for a database of the heeled hull (hydro ... panel ... heel);
//        Wheeler's stretching unless no_stretching; mode ... modal <name>: the hull flexible, the modes of the database
//        (coral_panel_modes.h) with the coordinates of the modal structure: the surface deformed, the pressure's
//        generalized force on the modes (the still water's at rest taken off); waterline <file>: the diffracted and
//        radiated waves of 'seakeeping ... waterline <file>' (same speed and heading as the waves, with linear_fk)
//        added to the elevation the wetted surface is cut at (not with heel or displaced); channels <name>_Fx .. _Mz, _wet, _Q<j>)
//   hull_slam <name> body <b> mesh <file> [scale <s>] [at <x y z>] [speed <U>] [stations <n>] [levels <n>]
//        [pileup <p> | wagner] [rho <rho>] [mode ... modal <name>]
//        (slamming of the hull's sections by the momentum theory, coral_hull_slam.h: per section the rate of change of the
//        added mass rho pi/2 c^2 of what the water has reached while it enters, with the half breadth c at the height above
//        the keel and the water piled up beside the section (from its shape) and ahead of the front, the weight of that
//        water, and the added mass at the keel's submergence h over that at the draught times dV/dt (0.7 of it below the
//        draught: a pull in deceleration), the velocity on the water that runs along the hull and the waves' acceleration
//        at the draught that the section has, the sections' forces exchanged along the wetted hull (3-D flow); pileup <p>:
//        the plain theory with c(p h) and nothing else piled up, 1 von Karman, wagner: pi/2 (three times too high on a
//        flared bow); stations (40) along the hull of the mesh (as fk), levels (40) per section;
//        with modes also on the modal coordinates (whipping); channels <name>_Fz, _My (about the cog), _fmax [N/m], _n
//        (sections pushed up), _Q<j>)
//   hull_strips <name> body <b> mesh <file> hydro <hydro> [tau <s>] [stations <n>] [scale <s>] [at <x y z>] [no_drag] [no_speed]
//        (what strip theory adds to a zero-speed database for a hull that travels in waves, coral_hull_strips.h; with
//        'fk ... linear_fk ... vertical' and 'hydro ... displaced_excitation', waves from ahead to abeam; the hydro line first.
//        The mean drag of the waves from the energy that she radiates (Gerritsma and Beukelman): k/w_e int b V^2 dx in the
//        direction of the waves, V the velocity of the sections against the water, b the heave damping of the database shared
//        out by the square of their breadth (no_drag: without; not beside slow_drift). The terms of forward speed in sway, heave,
//        roll, pitch and yaw (no_speed: without; not with a database at speed). mesh as fk; tau: the running means (5 s), the
//        loads come in between tau and 2 tau; channels <name>_X, _Y (drag ahead, to port), _N, _we (the encounter frequency),
//        _Fy _Fz _Mx _My _Mz (speed terms: to port, up, about her length, the axis to port, up))
//   modal <name> (file <mode_shapes.dat> modes <q1> [<q2> ...] | beam <mass> <EI> <length> modes <n> |
//        mass <m1> [...] frequency <f1 Hz> [...]) [zeta <z> | <z1> <z2> ...] [sensor <s> <factor per mode>]
//        [moment <s> <x> <EI>]
//        (structural modes as generalized coordinates (coral_modal.h), the flexible modes of a hull: from the linear
//        analysis of its beam model ('modes': mode_shapes.dat holds frequency and modal mass), the vertical bending
//        modes of a uniform free-free beam (largest deflection 1), or given; channels <name>_q<j>, <name>_<s> = sum of
//        the factors times the coordinates; moment (modes of a file; of a beam: x from its middle): the vertical bending
//        moment at x, EI d theta_y/dx.
//        'mode_weight <mass> <zg>' beside the modes of 'hydro ... panel', 'seakeeping' and 'fk': the weight of the flexible
//        body, uniform along it, for the stiffness of the still-water loads on the modes (flex_geometric).
//        Before the 'hydro' that names it: 'hydro ... modal <name>' gives the database's generalized modes these
//        coordinates; in 'hydro ... panel': 'mode <body> shapes <mode_shapes.dat> <q> [nodes <prefix>]' or
//        'mode <body> bending <n> <x0> <x1> [axis <z>]' adds a generalized mode (coral_panel_modes.h))
//   drag <name> body <b> [point <x y z>] (Q <q1..q6> | Cd <Cd> area <A> [axis <ex ey ez>]) [rho <rho>]
//        (quadratic damping F_i = -Q_i |u_i| u_i of the point velocity (default point: the CoG) and the
//        angular velocity, global axes; with Cd and area along the axis (default z) Q = rho Cd A / 2,
//        e.g. the viscous drag of a heaving float that a potential-flow fluid (FNPF) leaves out;
//        channels <name>_Fx .. _Mz, _P; coral/hydro/coral_body_drag.h)
//   skirt_loss <name> body <b> p1 <x y z> p2 <x y z> breadth <B> (Q <Q3> <Q5> | Cd <Cd> skirts <D> [rho <rho>])
//        [strips <n>] [band <w>] [reaction]
//        (the vortices at the skirts of a long pontoon that FNPF or a database leaves out: quadratic losses per metre between
//        p1 and p2, the ends of its centre line at the water level: heave Q3 [N s^2/m^2] and rotation about the length Q5
//        [N m s^2], of the motion relative to the water surface in a band (default half the breadth) beside each long side:
//        riding a long wave costs nothing; needs fluid_kinematics or waves, else the water is still. Cd with the depth D of the
//        skirts: Q3 = rho/2 Cd B^2/D, Q5 = 0.18 rho/2 Cd B^3 D, Cd 0.96 from REEF3D::CFD (validation 105). strips along the
//        length (1). reaction: the opposite force on the water as a pressure on the bands (FNPF; for pontoons held still, a free
//        one lets too much through with it). Channels <name>_Fz _M _P_body _P_loss (power on the body; on body and water, never
//        positive); coral/hydro/coral_skirt_loss.h)
//   line_type <name> d <d> mass <m/L> (EA <EA> | EA_curve <file>) [BA <BA>] [CB <CB>] [Cdn <c>] [Cdt <c>] [Can <c>] [Cat <c>]
//        [kb <k>] [cb <c>] [mu <mu>] [mu_axial <mu>] [mu_static <r>] [ks <k>] [cs <c>] [v_eps <v>] [EI <EI>] [MBR <R>] [BA_slack]
//        [EI_stick <EI> M_slip <M> [M_slip_T <c>]]
//        [viv coupled] [Cl <Cl>] [cF <cF>] [dF <dF>] [Cl_il <Cl>] [viv_tau <t>] [near_bed <Cl>]
//        (properties of mooring lines for 'type' and 'section'; EA_curve: nonlinear elasticity of the dynamic line,
//        a file of 'strain tension' per line (strains increasing from >= 0, '#' comments), linear in between and
//        beyond the last point with its slope (MoorDyn's stress-strain table, which holds the last tension there);
//        the quasi-static line and the catenary start take the secant stiffness of the last point; BA < 0: -BA is
//        the damping ratio of the axial mode of a segment, BA = -BA l sqrt(EA m/L), l = L/nseg (MoorDyn's BA/-zeta))
//   mooring <name> <quasi_static|dynamic> a <body> <x y z> | a <point>  b <body> <x y z> | b <point>
//        (L <L> d <d> mass <m/L> EA <EA> | type <line type> L <L> | section <line type> <L> <nseg> [section ...])
//        [BA <BA>] [CB <CB>] [Cdn <c>] [Cdt <c>] [Can <c>] [Cat <c>] [kb <k>] [cb <c>] [mu <mu>]
//        [mu_axial <mu>] [mu_static <r>] [ks <k>] [cs <c>] [v_eps <v>] [BA_slack] [viv coupled] [Cl <Cl>] [cF <cF>] [dF <dF>]
//        [Cl_il <Cl>] [viv_tau <t>] [near_bed <Cl>] (over those of the type, in all sections)
//        [nseg <n>] [seabed <z> | no_seabed] [dt_line <dt>] [settle <T>] [current <ux uy uz>] [exact_kinematics]
//        [no_static] [break_time <t>] [break_tension <T>] [break_end <a|b>] [EI <EI>] [EI_stick <EI> M_slip <M> [M_slip_T <c>]] [MBR <R>] [clamp_a [<dx dy dz>]] [clamp_b [...]]
//        [bend_stiffener_a <length> <D_root> <D_tip> <E>] [bend_stiffener_b ...] [bend_stiffener_p<i> ...]
//        [EA_curve <file>] [current_profile <file>] [outputs <flags of p t c m v s>] [pretension <T> [pretension_end <a|b>]]
//        [contents <rho> d_i <D_i> [flow <kg/s>] [slugs <rho> <length> <period> [from <t>] [count <n>]]]
//        (contents: a pipe of the inner diameter d_i filled with a fluid of the density rho, its mass comes on top of 'mass' (the empty
//        pipe); flow: it runs from end a to end b (< 0: from b to a) with this mass flow, the same in every section: the force of the flow in
//        bends, its Coriolis force where the pipe turns; ends on bodies, on the ground and at other lines with a flow take it up, at a free
//        end it leaves as a jet (coral_mooring_flow.cpp); the tensions are effective ones; slugs: pieces of another density and this length in
//        the pipe enter with the flow every period, from a time on (default the start), count of them (default without end); dynamic lines;
//        contents, d_i and flow also in line_type)
//        (pretension: the unstretched length L is solved so that the line carries the tension T at its end
//        (pretension_end; default the end on a body, b if both ends or neither are on one) in the static
//        equilibrium at the start positions of its ends, in the water at rest; L is then optional, the start value
//        (default: the elastic catenary with T at that end, or the straight elastic line for a vertical one); the
//        dynamic line solves its discretized static equilibrium (the lengths of all such lines of a mooring system
//        together, before the static start; needs the static start), the quasi-static line the elastic catenary;
//        the solved length is printed. A line of one section; T above the weight of the line hanging from that end
//        onto its seabed; MoorDyn has no pretension: there the length is set by hand)
//        (current_profile: a file of 'z ux uy uz' per line, z increasing, linear in z, the end values outside, added to
//        'current' (MoorDyn's steady current profile); the lines of a mooring system take that of its first line;
//        outputs: channels of the dynamic line at its nodes, p the node positions <name>_n<i>_x .. _z (i = 0 .. nseg,
//        from end a), t the segment tensions with the axial damping <name>_T<j> (j = 0 .. nseg-1), c the
//        curvatures [1/m] at the nodes <name>_c<i>, the largest <name>_cmax and its place <name>_cs (arc length from a),
//        m the bending moments there <name>_m<i> [N m] (with the friction of the armour),
//        v (viv coupled) the amplitudes of the vibration over d at the nodes, across the flow <name>_ay<i> and along it
//        <name>_ax<i>, and the largest <name>_ay, <name>_ax,
//        s (stick-slip friction) the path slid on the bed <name>_s<i> [m] and the contact force times it per length <name>_w<i>
//        [N] (times a wear rate [m^2/N] the area worn off the cross-section))
//        (near_bed: a cable near the bed, the mean lift 1/2 rho d Cl v^2 off the bed while it touches it, none with a gap of
//        0.3 d, and no vortex shedding with a gap below 0.2 d, all from 0.4 d)
//        (sections: a line of several properties in order from a to b, e.g. chain-wire-chain: lines <name>.1 ..
//        <name>.n joined at points <name>.p1 .. (no mass or volume of their own), started on the catenary of the
//        whole line; another dynamic line can end there with 'a <name>.p<i>' or 'b <name>.p<i>' (a tether clamped to a
//        cable; it stands after the line of the sections); dynamic lines only; failure: the line lets go of its end at break_time or when the tension of an
//        end segment reaches break_tension (break_end: that end only; default: b at the time, the end that reaches
//        the tension), the end then moves free; channel <name>_broken; EI: bending stiffness of a cable or riser
//        (dynamic lines), the ends pinned unless clamped to their body or the ground along a direction into the
//        line (default: the start tangent), the body then takes the bending moment;
//        the bending goes on through the junctions of the sections of one line where both have EI (a cable with
//        buoyancy modules; lines that meet at a 'point' are hinged there); bend_stiffener: a cone of the given length,
//        diameters and modulus around the cable at a clamped end, EI + E pi/64 (D^4 - d^4), inside the first or last
//        section (segments of a tenth of its length or so; its weight in water and drag are left out); bend_stiffener_p<i>: on
//        both sides of the junction <name>.p<i>, the root there (the clamp of a tether); EI_stick, M_slip,
//        M_slip_T: stick and slip of the armour in bending, EI_stick while its wires stick to the core, EI once they
//        slide, with the friction moment M_slip [N m] (pressure of the sheath) + M_slip_T [m] times the tension between
//        them (a moment-curvature curve over the tension from a cross-section analysis or test; the loops of
//        bending back and forth damp; no friction moment in the start shape; coral_mooring_armour.cpp); MBR: the
//        smallest allowed bending radius, channel <name>_MBR: the largest curvature times MBR, over 1: too tight)
//        (seabed: default the z of the ground end, the lower one if both ends are on the ground; a line between
//        two bodies (shared line, bridle) has no seabed unless given; the dynamic line takes the wave kinematics at
//        its converged nodes at the start and end of a step, linear in between (exact_kinematics: at every
//        Runge-Kutta stage, costly with many wave components); the dynamic line starts in the static
//        equilibrium of its segments between the ends at the start (no_static: from the continuous catenary,
//        whose chords are shorter than the segments); settle: relaxed in the water at rest before; seabed
//        friction of the dynamic line (default none): kinetic coefficients mu across and mu_axial (default mu) along
//        the line (elliptic limit), static ones mu_static times them; each node in contact sticks to an anchor
//        through a shear spring ks [Pa/m] and damper cs [Pa s/m] per contact area (default kb, cb) until the static
//        limit, then slides at the kinetic one, so a line stays where it lies under a load below the static limit
//        (on a slope across it, under a steady pull); the static start and settling are frictionless, the nodes stick
//        where they lie when the run starts. v_eps > 0: the regularized law of 0034 instead, mu Fn tanh(v / v_eps)
//        without static friction (a line creeps under any steady load). For example studless chain across 1.0,
//        along 0.69, mu_static 1.33 (the VolturnUS-S baseline of NREL's MoorDyn seabed friction study, 2023); use
//        values for the soil where known;
//        BA_slack: the axial damping BA in every segment of the dynamic line, also slack and compressed ones,
//        T = max(0, EA e) + BA de/dt (MoorDyn's and MoorDyn-F's law: a slack line resists folding up, snap loads
//        and a falling line as in MoorDyn); default: max(0, EA e + BA de/dt) while a segment is taut, nothing
//        when slack (a chain or rope never pushes);
//        Cl > 0: cross-flow vortex-induced vibration of the dynamic line (Thorsen's synchronization model, as
//        MoorDyn v2; default none): at each inner node the lift 1/2 rho d |v| Cl cos(phi) (q x v) per length across
//        the relative flow v normal to the line, the shedding phase following dphi/dt = 2 pi |v| / d (cF + dF
//        sin(phi_yd - phi)) with phi_yd the phase of the node's cross-flow motion, so it locks in to vibrations at
//        frequencies (cF +- dF) |v| / d (defaults cF 0.18, dF 0.08); viv_tau: the time over which the rms of the
//        cross-flow velocity and acceleration are taken (default five local shedding periods; MoorDyn: 500 dtM);
//        in-line VIV is left out (as MoorDyn), the static start and settling have none;
//        viv coupled: the vibration across and along the flow instead (recommended for cables and risers; with its own
//        coefficients Cl 1.15, cF 0.171, dF 0.063, Cl_il 0.6 for Cdn 1.2, from forced-vibration tests of rigid cylinders;
//        coral_mooring_viv.cpp): the lift grows with the amplitude, a force along the flow at twice the shedding, the
//        Strouhal number from the local Reynolds number, the drag and the added mass of the vibrating line; cF 0.19 dF 0.07:
//        a line that can hardly move along the flow; about ten segments per half
//        wave of the highest mode across the flow (twice as high along it);
//        channels <name>_Fa_x .. _Fb_z (forces on the bodies), _Tmax, _Ta, _Tb (end segment tensions, negative
//        for a segment that pushes with BA_slack); the quasi-static line has a seabed portion
//        with friction CB only at a ground end on the seabed, else it hangs free between its ends; the names of lines and other loads must not be keywords of the line, e.g. not "d" or "L"; the
//        dynamic line takes the free surface and kinematics of the waves of coral.txt, of the resolved fluid
//        with fluid_kinematics, or else still water at z = 0 of CORAL's frame: with REEF3D set
//        fluid_coupling origin 0 0 <F 60> or fluid_kinematics, CORAL warns otherwise)
//   line_contact <name> lines <l1> [<l2> ...] [against <l3> ...] [k <k>] [c <c>] [mu <mu>] [v_eps <0.01>] [wake [lift <c>]] [no_contact]
//        (dynamic lines that touch each other (clashing risers, crossing mooring lines, a cable over a line): every two of the lines, or each of
//        the first with each of those after 'against'; names or patterns with * and ?, a name stands for all sections of the line; a line does not
//        touch itself. k: stiffness of the contact [N/m] (default: two nodes that meet at 2 m/s press the lines into each other by 5 % of the sum of their
//        radii, softer if the time step of the lines does not bear it; a given one may make the time step smaller), c: damping [N s/m] (default a tenth of the critical one), mu: friction, v_eps: its speed [m/s]. The impulse of a hit hardly
//        depends on k, its largest force does: for the force on a coating give the stiffness of both walls in series.
//        wake: the lines stand in the wake of each other in the current (Huse 1993: less current and drag for the line downstream, which is why
//        risers clash), also in the static start; lift: the pull into the middle of the wake (Rawlins' hypothesis; from tests, default 0);
//        no_contact: the wake alone; a pretension is that of the line on its own, without contact and wakes; coral_mooring_contact.cpp.
//        Channels <name>_gap (smallest gap [m], < 0: contact), _F (total force between the lines [N]), _hits (hits so far), _speed (the speed
//        of the last hit [m/s]), _sa, _sb (arc length from end a of the two lines where they are nearest))
//   pile_flow <x> <y> <D>
//        (a vertical pile, a monopile, beside the dynamic mooring lines: the waves and the current of coral.txt go around it
//        as potential flow, up to twice as fast at its sides, hydro/coral_pile_flow.h; not with a resolved fluid that has the
//        pile in it)
//   rocks <name> file <dem.txt> [frozen] [current_profile <file>] [current <x y z>] [output <file> <dt>]
//        [Cd <1.0>] [Cl <0.4>] [Ca <0.5>] [dt <0.055 sqrt(d/g)>] [iterations <150>]
//        (movable rocks under, beside and on the dynamic mooring lines and their free points (anchors, clump weights): a scour protection, a berm on a cable; the discrete
//        elements of REEF3D::DEM, input as its dem.txt with release times for rocks that are dropped, STL shapes relative to that file.
//        Lines and rocks push on each other, with the kb, cb and friction of the line; waves, current and pile_flow act on
//        the rocks that the water sees (rock/coral_rock_bed.h); frozen: the same rocks, but they do not move; output: positions
//        and rotations, binary. The time step of the run is the one of the coupling: 0.01 s for rocks of some 50 kg and kb 1e6.
//        Without a wall that faces up in dem.txt the floor is the bathymetry plane, else the depth of the waves. The lines start on top
//        of the rocks that are there: rocks that are to cover them have a release time (they wait until their place is free).
//        With fluid_kinematics the water at the rocks comes from the resolved fluid. output vtp shows them (kind 9). threads: up to 8
//        unless given.
//        Channels <name>_vmax, _nmoved, _dmax, _Fline, _pen, _iter)
//   rocks <name> fluid
//        (the lines lie on the stones that REEF3D::DEM moves in the resolved water of CFD or NHFLOW (E 10 1, dem.txt of the case; E 11 2:
//        resolved, with flow between them): both ways, rock/coral_fluid_rocks.h and reef3d/coral_dem_link.h. With bathymetry fluid
//        also on the bed that scours (S 10). Channels <name>_near (stones near the lines), _touched, _Fline, _vmax)
//   bathymetry plane <z0> [<sx> <sy>] | grid <file> | fluid
//        (the seabed of the dynamic mooring lines and points that have one, instead of their flat heights, except those
//        with 'seabed <z>': the plane z0 + sx x + sy y, a grid of heights (header 'nx ny x0 y0 dx dy', then nx*ny heights,
//        x fastest; bilinear, its edge outside), or the bed of the resolved fluid at the nodes (FNPF, NHFLOW, with
//        fluid_kinematics; elsewhere the flat height); contact along the normal of the plane or grid, vertical on the
//        fluid's bed; the quasi-static lines keep their flat seabed)
//   point <name> <x y z> [mass <m>] [volume <V>] [CdA <A>] [Ca <c>] [radius <r>] [kb <k>] [cb <c>] [mu <mu>] [mu_static <r>]
//        [ks <k>] [cs <c>] [v_eps <v>]
//        [seabed <z> | no_seabed]
//        (a free point of a mooring system: bridle node, clump weight, buoy, junction of two lines; dynamic lines
//        end on it with 'a <point>' or 'b <point>' (no coordinates); weight, buoyancy of the submerged volume,
//        drag 1/2 rho CdA |u - v| (u - v), added mass rho V Ca, seabed contact of a sphere of the radius (default:
//        volume-equivalent; without volume or radius only the line ends touch the seabed; of rocks: a sphere of that radius; friction mu, mu_static, ks, cs
//        as for the lines, isotropic); the lines connected through points form one mooring system (advanced together),
//        whose seabed defaults to the lowest ground end of its lines; channels <point>_x, _y, _z)
//   morison <name> body <b> p1 <x y z> p2 <x y z> D <D> [Cd <c>] [Ca <c>] [Cm <c>] [n <n>] [current <u v w>]
//   strip_member <name> body <b> p1 <x y z> p2 <x y z> D <D> [Cd <c>] [Ca <c>] [Cm <c>] [n <n>] [end1] [end2]
//        [Ca_end <c>] [Cd_end <c>] [no_buoyancy] [drag_only] [current <u v w>] [exact_kinematics]
//        (strip theory of a rigid floater with nonlinear hydrostatics: buoyancy of the wet part of each strip below the
//        instantaneous elevation, Morison normal to the member, and at closed ends below the surface (end1, end2) the
//        waves' dynamic pressure, added mass Ca_end rho D^3/6 and drag along the axis; channels <name>_Fx .. _Mz
//        (moment about the body's CoG), _V (submerged volume); the wave kinematics at the undisplaced strips once per
//        time unless exact_kinematics; drag_only: the drag of the members and ends only, beside a potential-flow
//        model as HydroDyn's PropPot members; coral/hydro/coral_strip_hydro.h)
//   morison <name> member <m> [D <D>] [Cd <c>] [Ca <c>] [Cm <c>] [n <strips per element>] [current <u v w>]
//        [no_buoyancy] [wall_pressure [Cp_end <c>] | end_pressure [Cp_end <c>]] [wet_to_swl] [seabed <z>] [flooded <D_inner>] [model <morison|lagrangian|extended|rainey|kf>] [step <d>] [plane]
//        (distributed on a frame or superelement member, buoyancy of the submerged strips, rho g A per length upwards;
//        wall_pressure: the buoyancy as the pressure on the wall and on the member's end faces in the water, the same
//        resultant but the wall's axial force (a closed brace compressed by the pressure on its ends, a pile in the
//        soil without buoyancy), as HydroDyn, with the waves' dynamic pressure on the end faces times Cp_end (1,
//        HydroDyn's AxCp); end_pressure: Archimedes' buoyancy and only the waves' dynamic pressure on the end faces
//        (times Cp_end; HydroDyn's joint loads with AxCp, which wall_pressure has too); the faces are the member's ends in
//        the water at the set-up; wet_to_swl: the strips wet up to z = 0, not to the elevation (HydroDyn's WaveStMod 0,
//        no stretching: no load above the still water level, the buoyancy to it); no load below the seabed,
//        at z = -depth of CORAL's waves or at seabed <z> (with REEF3D's waves, in still water); D defaults to the section's; flooded: the inner water
//        below z = 0 (and above the seabed) as node mass, frame members only; with wall_pressure a flooded member
//        is open to the sea, its end faces annuli and its inner water weightless on it (it stands on the pressure
//        under it, in a pile on the soil plug); model: the
//        slender-body load for steep waves and ringing, lagrangian the particle acceleration, extended with
//        the axial divergence, rainey with Rainey's point force at the surface, kf with Kristiansen and
//        Faltinsen's scattering force at z = 0; step: the stencil of a sampled fluid's gradients (D/2), plane:
//        a 2D fluid; channels <name>_Fx .. _Mz and for rainey, kf _Fpx _Fpy _Fpz, the point force;
//        coral/hydro/coral_member_morison.h)
//   slam <name> member <m> [D <D>] [model <wo|goda|cw|custom>] [lambda <l>] [cs0 <c> tau <t> [constant]]
//        [trigger <breaking|kinematic|time>] [B <Bc>] [period <T>] [depth <h>] [at <t1> [<t2> ...]] [eta <eta_b>]
//        [velocity <V|crest>] [vfac <f>] [n <n>]
//        (slamming of breaking waves on a frame or superelement member, besides its morison loads: the line force
//        rho R V^2 Cs(V t/R) uniformly from (1 - lambda) eta_b to the crest eta_b (lambda 0.46), in the direction of
//        the crest velocity; Cs of Wienke and Oumeraci (wo, default), Goda / von Karman (goda), Campbell and
//        Weynberg / DNV (cw) or custom (cs0 decaying linearly to 0 at tau = V t/R, constant: cs0 throughout);
//        trigger: the fluid's breaking flag at the member (default; REEF3D::FNPF A 350), the kinematic criterion
//        |u_h|/c >= B (0.85) or the given times 'at' (eta: eta_b, else the elevation then); the impact starts after
//        the crest passed the member, once per crest; V: vfac c (c: the celerity of period at depth, the sampled bed
//        or the waves' depth; period is required) unless given, velocity crest: vfac |u_h| at the crest; channels <name>_Fx .. _Mz, _eta (at the member), _B (breaking flag or
//        index), _n (impacts so far); coral/hydro/coral_member_slam.h)
//   section <name> tube D <D> t <t> E <E> G <G> rho <rho>
//   section <name> EA <EA> EIy <EI> EIz <EI> GJ <GJ> m <m/L> [GAy <GA>] [GAz <GA>] [rIx <r>] [rIy <r>] [rIz <r>] [D <D>]
//   member <name> p1 <x y z> p2 <x y z> n <n> section <s> [section2 <s>] [orient <x y z>] [beta <b>]
//        [end1 <body|ground>] [end2 <body|ground>]
//        (co-rotational beam elements on nodes "<name>:0" .. "<name>:n", usable as bodies by the items
//        below; members meeting at a point share the node; end1/end2 put an end on a body or the ground)
//   modal_damping <name> members <m1> [<m2> ...] zeta <z1> [<z2> ...] [tip_mass <m>] [beta <b>]
//        (damping of a chain of frame members, a tower, mode by mode instead of their beta: the first n modes of the
//        chain held where it stands on a body or the ground, else at its first node (the set-up, at rest, without gravity) get the ratios z1
//        .. zn, a round tower's modes in pairs; the modes above beta K with b, default 2 zn/wn, carrying on from the
//        last. tip_mass: a mass on the last node of the last member in these modes (the nacelle and rotor, for ratios of
//        the tower with them); without it the modes are the tower's alone, whatever sits on it, as ElastoDyn's TwrFADmp and TwrSSDmp, and
//        the turbine's modes get less, about z f/f0. A rigid motion of the chain gives no force;
//        coral/structure/coral_beam_modes.h)
//   point_mass <body> mass <m> [inertia <Ixx Iyy Izz>] [at <x y z>]
//        (added to a body, e.g. a node; with at: rigidly attached at that global point)
//   shell <name> plate <x0 y0 z0> size <Lx> <Ly> cells <nx> <ny> | cylinder <xc yc> radius <R> z <z0> <z1> cells <nc> <nz>
//        [bottom <nr> [tip <z>]] | mesh <file> [scale <s>] [rotz <deg>] [at <x y z>]
//        (E <E> nu <nu> t <t> rho <rho> | Cm <Cm> D <D> mass <m> [nu <nu>] [t <t>]) [fabric] [pretension <T0>] [beta <b>]
//        [clamp <x0 x1 y0 y1 z0 z1>] [support <x|y|z|xy|xz|yz|xyz> <box>] [attach <body> <box>] [node <name> <x y z>]
//        [sensor <name> <x y z>]
//        (thin shell or plate, coral_shell.h: a horizontal plate, a vertical cylinder, open or closed below by a flat or
//        conical bottom of nr rings, or a mesh file (.obj lines v and f with 3 or 4 nodes, .stl); the material, or the
//        membrane stiffness Cm = E t/(1 - nu^2) [N/m], the bending stiffness D [N m] and the mass per area; fabric: a
//        constant-strain membrane for cloth and foil; pretension: a uniform tension T0 [N/m] in the set-up, e.g. of a
//        membrane in a ring; beta:
//        stiffness-proportional damping [s]; clamp: the nodes in the box are held on the ground, support: their
//        displacements only, attach: they belong to a rigid body; a bound '*' of a box is open; node: the node nearest
//        to the point gets the name, as a body for mooring lines, springs and forces (the others are <shell>:<i>); clamp,
//        support, attach, node and sensor can be repeated; channels <name>_vonMises_max, <name>_<sensor>_x _y _z)
//   fluid_sheet <name> shell <s1> [<s2> ...] [offset <d>] [tol <x>] [passes <n>]
//        (the shells float on the water, coral_sheet_fluid.h: with REEF3D::FNPF coupled two ways with the free surface, the
//        fluid step repeated until the water and the shells are at the same height, within tol (1e-4) of their
//        deflection, at most n (12) times; stable for any ratio of structural to added mass; the density is the fluid's
//        (W 1), the facets have to be 1.5 to 2 cells wide or more, 'static' starts the shells at rest; without REEF3D
//        hydrostatic pressure and added mass; offset: the underside below the nodes (t/2); channels <name>_Fz _p_max
//        _p_min _z_mean)
//   superelement <name> members <m1> [<m2> ...] [modes <n>] [zeta <z>] [beta <b>]
//        (the listed members form a Craig-Bampton superelement instead of frame members: ends on the
//        ground clamped, ends on bodies are the interface; n fixed-interface modes (10), modal damping
//        ratio, stiffness-proportional damping of the interface part)
//   solid <name> file <mesh.dat> interface <body>|ground <x0> <x1> <y0> <y1> <z0> <z1> [interface ...] [modes <n>] [zeta <z>]
//        [beta <b>] [stress <point> <x> <y> <z>] ... [material <type> <grade>|elastic <rho> <E> <nu>] [fy <fy>] [scale <s>]
//        (an elastic solid between bodies: tower section, joint, padeye, concrete column; coral/solid/coral_solid_part.h.
//        The mesh file has the keywords of fem.dat that describe a solid: material, lattice <hx> <hy> <hz> [<x0> <y0> <z0>] (two
//        elements or more through a curved wall), box, remove, stl,
//        remove_stl, snap; in the coordinates of this input, STL files from the folder of the case. A file <mesh.msh> is a
//        Gmsh mesh (text, format 2.2, 4.1 or 4.2; tetrahedra of second order, gmsh -3 -order 2, or 8-node hexahedra), all of it of
//        the 'material' of this line (steel S355, concrete C30, ..., or its numbers), coordinates times scale (0.001: mm):
//        the one for peak stresses at holes, fillets and welds, where hexahedra from STL are rough. Every interface: the
//        nodes in its box (* : open) are rigidly tied to the body, two different interfaces share no node. n modes (10) with
//        the interfaces held, damping as for the superelement; follows its first interface through motions of any size,
//        small deformation in it, no failure (steel and concrete with their elastic stiffness). Its mass and weight are its
//        own: give the bodies only what is there besides it, mass 0 for a plain connection. Channels <name>_svm_max (largest
//        von Mises stress at the surface, without the elements at the interfaces), <name>_util (over the smallest yield
//        stress), <name>_<body>_Fx .. _Mz (on the interfaces, global axes), <name>_<point>_svm _sxx _syy _szz _sxy _syz _szx
//        (surface node next to the point, axes that turn with the part); surface with displacement and stress in the VTP
//        output)
//   breaking_solid <name> file <fem.dat> interface <body>|ground <x0> <x1> <y0> <y1> <z0> <z1> [interface ...] [tolerance <e>] [max_runs <n>]
//        [freeze <t>] [freeze_quiet <s>]
//        (a solid that cracks, yields and breaks, and the bodies that strike it; coral/solid/coral_breaking_solid.h. The file is that of
//        REEF3D's solid (Z 30), in the coordinates of this input: lattice, material (concrete C30, steel S355, ...), rebar, box, stl, remove,
//        element, damping, contact, ground, ... without fix. For a blow on concrete without stirrups: 'material concrete C30 aggregate 0.016 rate' (cracks
//        close again and pass on shear by the interlock of the grains, of the given largest size [m]; strengths that grow with the strain
//        rate). With stirrups the plain material was closer to tests, and under slow loads members without stirrups come out
//        too strong with it. Interfaces as for 'solid'. What strikes the solid gets a piece of the mesh too
//        (a second box or STL surface beside it, 0.8 elements or more away) with an interface to its body: all nodes of it in the box
//        make a rigid block of that shape, those at its back only one that crushes. Give the body what it weighs besides. The solid has small
//        steps of its own (the time step of the model should follow the impact: 1/50 of it or less) and is run again within a step until the
//        forces are right within tolerance (0.001), at most max_runs (4) times. Water: solid_water.
//        freeze: at time t, freeze_quiet: when nothing has failed for s seconds since the first failure, the small steps end; what is left goes on
//        as an elastic part with the stiffness of the damaged elements (minutes of a damaged floater in waves, its flooding included); what
//        struck it should be clear by then, parts that have broken off are left behind. Channels
//        <name>_<body>_Fx .. _Mz (of the solid on the body, mean over the last step, global, about its centre, with the contact and the weight of what is tied to it),
//        <name>_damage (largest, 0 - 1), _eroded and _fragments (parts of the mass that failed or broke off), _dissipated [J], _svm_max, _runs
//        (of the solid in the last step), and for every 'monitor <point> <x> <y> <z>' of the file <name>_<point>_ux _uy _uz (displacement of the
//        nearest node since the reference, global); surface with displacement, stress and damage in the VTP output)
//   solid_water <name> solid <solid> [Ca <Ca>] [Cd <Cd>] [D <D>] [axis x|y|z] [strips <n>] [flooded] [no_waves] [no_stretching]
//        [dry <x0> <x1> <y0> <y1> <z0> <z1>] ...
//        (the water's pressure on the surface of an elastic solid, coral/solid/coral_solid_water.h: hydrostatic and of the undisturbed
//        waves up to their elevation (Wheeler's stretching; no_stretching: the values of z = 0 above it, as morison .. member); for a round column of diameter D along the axis (z) in waves that are long against it the
//        added mass Ca and the drag Cd as a pressure around it, together Morison's force with an inertia coefficient 1 + Ca.
//        With the loads of the whole floater from a database (hydro) these would count twice. The faces at the interfaces are dry,
//        so are cavities (the inside of a tube between two interfaces) unless flooded, and faces in the 'dry' boxes (* : open).
//        strips (12): along the axis, of the local deformation under the pressure, for the stresses; the pressure in between is
//        fitted, so take more for a column with much detail or short waves. Channels <name>_Fx .. _Mz (global, moments about
//        the centre of the body at the first interface), <name>_area (wet))
//   solid_water <name> solid <breaking_solid> [hole <C>] [loose_Ca <Ca>] [loose_Cd <Cd>] [flooded] [no_waves] [no_stretching] [dry ...] ...
//        (the same on a breaking_solid, coral/solid/coral_breaking_water.h: pressure on the surface as it is, also on the parts that break off
//        (buoyancy; with their drag Cd (1) and added mass Ca (0.5)). Cavities are dry until a hole opens: then water flows in, and between
//        cavities, through it with the coefficient C (0.6; 0: none), the air free to leave, and acts with its weight and mass,
//        its surface horizontal. Added mass and drag of the solid itself: Morison loads on the bodies. Further channels of the
//        solid: <solid>_water_Fx _Fy _Fz (of the sea), _flooded (water inside [m3]), and for every cavity <solid>_c1_hole (area [m2]),
//        _c1_water [m3], _c1_level (z of its surface, 0 when dry))
//   soil <name> mudline <z>
//   soil_layer <soil> sand top <d> bottom <d> phi <deg> k <N/m3> [gamma <N/m3>] [delta <deg>] [K <K>] [Nq <Nq>] [cyclic]
//   soil_layer <soil> clay top <d> bottom <d> su <Pa> [su_bottom <Pa>] [gamma <N/m3>] [eps50 <e>] [J <J>]
//        [residual <r>] [cyclic]
//   soil_layer <soil> linear top <d> bottom <d> kh <N/m2> [kv <N/m2>] [kq <N/m>]
//        (depths below the mudline; gamma: submerged unit weight; API p-y, t-z and Q-z curves, see
//        soil/coral_soil.h)
//   pile <frame member> soil <soil> D <D> [py] [tz] [qz] [linear]
//        (springs at the member's nodes below the mudline; all three kinds unless some are listed;
//        linear: initial slopes only)
//   fluid_body <body> [n <k>] [own_mass] [added_mass <a1 .. a6>] [one_way [excitation]]
//        (REEF3D with Z 40 1: the body is driven by CORAL, the resolved fluid acts on it; k: number of the
//        REEF3D 6DOF body (X 20 order, default: the order of the fluid_body lines); mass and inertia are
//        taken from the REEF3D body unless own_mass; FNPF, NHFLOW and CFD, see coral/reef3d.
//        SFLOW and NHFLOW: the ship of the ship waves (X 10 3) in its horizontal motion (surge, sway, yaw), its weight carried by the
//        water; loads off the CoG in height need a planar or prismatic joint; no added_mass needed.
//        added_mass: an artificial added mass (diagonal, surge sway heave roll pitch yaw, global axes about
//        the CoG) for a fluid without its own (NHFLOW, CFD): implicit in CORAL and compensated by the same mass
//        times the acceleration the fluid saw; it stabilises the staggered coupling of light bodies. Use it
//        only where needed; not with NHFLOW and X 15 11 (explicit schemes), which hands over the added mass of the hull on
//        the grid as FNPF does (added_mass is then not used). With the other forcings NHFLOW reacts to the body acceleration within a step with much less than the
//        added mass of the body's motion: half to once that added mass stabilised a box 9 times lighter
//        than it (validation 08) at a few percent error in the start transient, a quarter did not, and
//        twice made the 4 kg box unstable too; for bodies not much lighter than their added mass leave it
//        out (more accurate). CFD reacts within a step with about the full added mass: a 1.5 kg box in waves
//        (added mass about 4 kg) needed about once its added mass in heave and pitch (half of it was
//        unstable), a 0.3 kg box (added mass 0.37 kg) was stable from zero to once (validation 10).
//        A ship module of ctrl.txt (X 350 1, ship.dat: propeller, rudder, friction, MMG) acts on a two-way body as well, its loads come with
//        those of the fluid; give a load once, there or here (hull_calm, roll_damping, dp, foil).
//        one_way: REEF3D keeps its body fixed (X 11 0) or prescribed, only its loads act on the CORAL body,
//        at the REEF3D CoG, which may be any CORAL body (FNPF, NHFLOW and CFD); excitation: without the load of
//        the start (still water), e.g. with the hydrostatics and radiation of a hydro database)
//   fluid_member <name> member <m> [n <k>] [strips <ns>] [order <0|1|2>] [excitation]
//        (REEF3D with Z 40 1, FNPF, NHFLOW or CFD (X 60 1): the loads on the hull of the REEF3D 6DOF body k, kept fixed or
//        prescribed there, integrated in ns strips along the frame or superelement member m (default two per
//        element) and applied along it; order of the time polynomial (2); excitation: without the loads of
//        the start; see coral/hydro/coral_member_fluid_load.h)
//   fluid_kinematics [order <0|1|2>]
//        (REEF3D with Z 40 1, FNPF, NHFLOW or SFLOW: the hull_flow stations, the Morison members (on bodies and frame/superelement members)
//        and the dynamic mooring lines take the velocity, acceleration and free surface of the resolved
//        fluid, sampled at their points once per fluid step and interpolated in time with this order
//        (default 2); the waves of coral.txt act outside the fluid domain and before the first sample)
//   fluid_coupling [order <0|1|2>] [no_predictor] [origin <x y z>] [record <file>] [no_net_reaction]
//        (fluid loads in time over a CORAL step: polynomial of this order through the last loads of the
//        fluid, default 2; predictor (default): the load of the next fluid stage, computed at a predicted
//        pose, enters the CORAL step, which then interpolates; see coral/hydro/coral_fluid_load.h);
//        origin: the point of the REEF3D grid that is CORAL's origin (default 0 0 0; e.g. 0 0 <depth> for
//        CORAL's still water level z = 0 with REEF3D's bed at z = 0); record: a journal of all fluid input
//        (REEF3D_CORAL/<file>) for the standalone CORAL: CORAL coral.txt replay <file> (io/coral_coupling.h)
//   rho_air <rho>                                air density for the aerodynamic loads (1.225)
//   wind steady U <U> [z_ref <z>] [direction <deg>] [shear <alpha> | log <z0>] [veer <deg/m>] [upflow <deg>]
//        [origin <x y>] [ramp <t>]
//   wind file <uniform wind file> [z_ref <z>] [L_ref <L>] [shear ...] [veer ...] [origin <x y>] [ramp <t>]
//        (U at the height z_ref (default: z_hub of wind iec), direction of propagation counterclockwise from +x, power-law
//        or logarithmic shear, veer: turning of the direction with height, origin: the hub's horizontal position (lateral
//        shear, events, turbulence); the file: InflowWind's uniform wind, columns t U direction (deg, positive clockwise
//        from above) [w] [horizontal shear] [shear exponent] [linear vertical shear] [gust], the linear shears per L_ref
//        (default the rotor diameter of wind iec), linear in time; coral/wind/coral_wind.h)
//   wind iec <I|II|III> <A+|A|B|C> z_hub <z> D <D>    IEC 61400-1 ed. 3 turbine class: events and turbulence
//   wind event <eog|edc+|edc-|ecd+|ecd-|ews_v+|ews_v-|ews_h+|ews_h-> t0 <t>
//        (extreme operating gust, direction change, coherent gust with direction change, vertical or horizontal shear,
//        from t0, at the hub speed of the steady wind; normal turbulence model sigma_1)
//   wind turbulence kaimal [ntm|etm|ewm] [ny <n>] [nz <n>] [width <w>] [height <h>] [T <T>] [dt <dt>] [seed <s>]
//        [coherence_vw] [scale_hub] [write <file.bts>]
//        (IEC Kaimal turbulence with the exponential coherence (u; v and w too with coherence_vw) on a grid around the
//        hub, default 15 x 15 points over 1.1 D, T end + 10 s, dt 0.05 s, rounded up to 2^n levels (periodic); frozen and
//        convected with the hub speed; write: the full field (mean + turbulence) as a TurbSim .bts for other codes;
//        coral/wind/coral_wind_grid.h)
//   wind turbsim <file.bts> [direction <deg>] [origin <x y>] [x0 <xi0>]
//        (TurbSim full field, frozen: a point at the downwind distance xi from the origin sees the grid at
//        t + (xi0 - xi)/u_hub; outside the grid its edge, below it the tower points)
//   wake [k <k> | TI <I0>] [sum linear|rss] [no_added_ti] [advection <c>] [dt <s>] [startup] [length <n>]
//        [meander [k_m <k>] [filter <n>]]
//        (the wakes of the rotors: each rotor sees the wind minus the Gaussian deficits of the others (Bastankhah and
//        Porte-Agel), from the thrust of its blade element momentum theory; growth rate k, or 0.3837 I + 0.003678 from
//        the ambient turbulence intensity TI (default 0.06) and what upstream rotors add (no_added_ti: not); several
//        wakes: the sum of the deficits or the root of the sum of squares; the wake travels with advection (1) times
//   wind_drag <name> member <m> [member <m2> ...] [Cd <Cd>] [D <D> | table <n> <z D Cd> ...] [n <strips>]
//        (the wind's drag on frame or superelement members, a tower as AeroDyn's TwrAero: 1/2 rho_air Cd D |u_n| u_n per
//        length with u_n the inflow relative to the member across its axis; n strips per element (2) at their centres,
//        shared by the element's ends; D and Cd constant (Cd 1, D from the section) or interpolated in the table by the
//        strip's z at the set-up (AeroDyn's TwrElev, TwrDiam, TwrCd; held beyond its ends); no load below z = 0;
//        channels <name>_Fx _Fy _Fz; coral/aero/coral_wind_drag.h)
//        the inflow of its rotor and carries the hub position and thrust of the time it left (records every dt,
//        default 1 s); startup: the wakes grow from the rotors (default: developed at the start); followed over
//        length (30) diameters; meander: the wake centres move with the ambient wind's fluctuations across the mean
//        wind, filtered over filter (2) wake diameters, the deficit with the growth rate k_m (default k) about the
//        moving centre; channels wake_<rotor>_U _dU _Ct _TI [_y _z]; a wind_probe sees all wakes;
//        coral/aero/coral_wake.h)
//   sheet_wind <name> shell <s> [z <z_ref>] [Cf <Cf>] [Cp <n> <d Cp> ...] [Cp_lee <n> <d Cp> ...]
//        [edge <CdD_windward> <CdD_lee>]
//        (the wind on a shell that floats flat on the water, a membrane with solar modules in a ring; all coefficients refer
//        to the wind at the height z_ref (10 m) above the still water, less the velocity of the point; Cf: friction along the
//        wind per area; Cp: the pressure coefficient over the distance d [m] from the edge the wind comes over, n rows
//        (negative: suction, the shell is pulled up), times cos^2 of the angle between the wind and the normal of that
//        edge; Cp_lee: the same over the distance to the edge the wind leaves by, added; edge: drag coefficient times
//        height [m] of what stands above the water along the edge (a collar, a railing) on the side the wind comes from
//        and on the lee side; channels <name>_Fx _Fy _Fz _friction _edge _U; coral/aero/coral_sheet_wind.h)
//   wind_probe <name> <x y z> [body <b>]          (output channels <name>_u _v _w _U of the inflow at the point)
//   lift_section <name> (polar <file> [flip] | polars <camber> <file> [<camber> <file> ...] [flip] | rotor <file>) [whole]
//   lift_section <name> frictionless      (thin sections without friction, for sails with 'shape')
//        (the section of sails and foils: a polar (AeroDyn's file or rows alpha cl cd [cm], deg), or a rotating cylinder,
//        rows k cl cd [cp] against the spin ratio k = omega R/V, cp = P/(1/2 rho D L V^3); whole: the coefficients of the
//        whole surface (measured on a full rotor or sail: its induced drag is in them); flip: the camber changes side
//        with the tack (soft sails, wings with a flap: cl odd, cd even in alpha);
//        polars: sections with these cambers (of the chord), each element of a sail with 'shape' takes the one of its camber; a polar that does not reach +-180 deg
//        goes over to a flat plate from its ends on)
//   sail <name> body <b> section <s> root <x y z> tip <x y z> (chord <c_root> [<c_tip>] [twist <deg>] | planform <file>)
//        [elements <n>] [angle <deg> | incidence <deg> | rpm <n> | spin <k> | control_file <file>] [rate <r>] [limit <l>]
//        [pivot <fraction>] [quasi_steady]
//   sail <name> body <b> section <s> shape <file> [panels <n>] [elements <n>] [angle ... as above]
//        (a soft sail by its shape, coral/aero/coral_sail_lattice.h: rows x y z x y z ..., one per section from foot to
//        head, three points or more from luff to leech, global in the set-up; quarter-chord line, chord, angle and
//        camber follow from it, angle 0 is the sail as given, incidence that of its mean chord; with a section that
//        flips it is mirrored on the other tack. The output shows the cloth itself, output vtp the
//        pressure over it (panels along the chord, default 10): the loads of the lifting line spread by a vortex lattice)
//   sail_cloth <sail> Et <N/m> mass <kg/m^2> [nu <nu>] [rows <n>] [cols <n>] [stay <EA> <T>] [boom <EA> <kg/m>] [battens <n> <EI>] [beta <s>]
//        [sag <e>] [foot_fixed] [leech_fixed]
//        (the sail with 'shape' as cloth, coral/sail/coral_sail_rig.h: without stress in the shape given, Et: stiffness times
//        thickness; cells from foot to head and from luff to leech, default 12 x 8; luff on the body, or on a stay from tack to
//        head with the pretension T; boom: a strut from tack to clew; battens: strips from luff to leech (EI [N m^2]), and a headboard
//        on a head with a chord,
//        without them the leech flutters in more than a light wind. The loads reach the body through luff, stay and sheets. 'static'
//        starts from the sail at rest in the wind: its body must be held (ground, or a body with something that holds it);
//        'static rig' holds the bodies: a yacht under way)
//   sail_sheet <name> sail <sail> body <b> to <x y z> EA <EA> [length <L> | length_file <file>] [mass <kg/m>]
//        (a rope from the clew to a point of a body; unstretched length, default the distance; file: rows t L)
//   foil <name> ... as sail ... [helm <heading deg> <Kp> <Kd> [Ki <Ki>]] [current <Ux Uy>] [no_waves | waves_with_current [<factor 1>]]
//        (lifting surfaces by a nonlinear lifting line, coral/aero/coral_lifting.h: sails in the wind (wind ..., rho_air),
//        foils (keel, rudder, daggerboard, hydrofoil) in the water at rest or in a current (one for all foils), with the
//        orbital velocity of the waves, or of the resolved fluid with fluid_kinematics (no_waves: without, all foils); all sails
//        (waves_with_current: the waves are in the water that the current moves, so that a ship under way computed at rest, with
//        a current against her, meets them at the encounter frequency, as 'in_waves' of a propeller and a 'hydro' at
//        forward speed do; factor: of their velocities, for a rudder behind the hull; all foils)
//        together and all foils together, with their interaction. root, tip: the quarter-chord line (mast, rudder stock),
//        global in the set-up configuration; chord: linear from root to tip, a rotor's diameter; twist at the tip;
//        planform: rows fraction chord [twist]; elements 20; pivot: root and tip are instead the line about which the
//        surface turns, at this fraction of the chord (a square sail 0.5, a jib on its stay 0); quasi_steady: without the
//        added mass and the lag of the circulation. The angle turns the chord about the line, positive
//        counterclockwise from above, 0: leading edge forward along the body's x. incidence: trimmed every step to this
//        angle to the apparent wind, on the driving side; rpm: positive counterclockwise from above; spin: the spin ratio
//        to the apparent wind, turning so that it drives; helm: an autopilot, angle = Kp (psi - heading) + Kd r +
//        Ki int (psi - heading) [deg per deg, s], for a rudder behind the centre of gravity; control_file: rows t angle
//        [deg] or t rpm; rate: per second, limit: largest |angle| or |rpm|. body ground: a fixed model.
//        channels <name>_Fx .. _Mz (global, about the body's cog), _drive, _side (forward, to port), _CL, _CD (across and
//        along the apparent wind), _U, _beta (apparent wind, deg from ahead, positive from port), _alpha (chord to the
//        apparent wind; rotor: spin ratio at mid-span), _angle or _rpm, rotor: _P (shaft power))
//   dp, thruster, dp_capability: dynamic positioning, see coral/io/coral_input_dp.h
//   heli_rotor, oleo, deck_pilot, air_wake: a helicopter that lands on a deck that moves, see coral/io/coral_input_heli.h
//   propeller, propeller_open_water, acoustics, acoustic_observer: a ship's propeller and its sound, see coral/io/coral_input_prop.h
//   section_waves, plan_waves: linear waves at the section of a floating breakwater and in the plan of a harbour, see
//        coral/io/coral_input_plan.h
//   lift_plane <air|water> <wall|free_surface|none> [<z>]
//        (the plane that mirrors the surfaces of the medium, default the still water level as a wall for both; the deck
//        as a wall for sails that stand on it; free_surface: images of the opposite sign, foils at high Froude number)
//   hull_calm <name> body <b> [point <x y z>] [resistance <U R table>] [crossflow <Cd> <draught> <x0> <x1>]
//        [munk <A22 - A11> | side <draught> <x>] [windage <CdA ahead> <CdA abeam> <x y z>]
//        [current <Ux Uy> | current_file <file>]     (file: rows t Ux Uy, the mean over the draught)
//        (the calm-water loads of a hull that travels, coral/hydro/coral_hull_calm.h; with waves relative to their orbital
//        motion: resistance at the point (default the
//        cog) along the body's heading, cross-flow drag of the hull between x0 and x1 from the point, the Munk moment; side:
//        the side force of the hull at an angle of leeway as a slender wing, 1/2 rho pi T^2 u v at x from the point (ahead of
//        midships, an estimate is 0.15 of the length), instead of munk; windage: the wind's drag on hull, superstructure and rigging,
//        drag areas [m^2] ahead and abeam, at a point (global in the set-up); channels <name>_u _v _leeway _X _Y _N
//        [_wind_drive _wind_side])
//   hull_wind <name> body <b> length <L> area_front <AF> area_side <AL> (type <ship> | coefficients <file>) [point <x y z>]
//        [centroid <s_L> <s_H>] [height <z>] [strips <file> [front <speed>] [shelter <port|starboard> <z_quay> [gaps <P>] [z0 <z0>]]]
//        (the wind on hull and superstructure of a ship, coral/aero/coral_hull_wind.h: the inflow (wind ...) at the height z
//        (10 m) above the point (default: the cog's x, y at z = 0; amidships) relative to the ship; areas above the water;
//        centroid: of the lateral area, forward of the point and above the water (0, half of AL/L); type: Blendermann's
//        coefficients, car_carrier cargo_loaded container_loaded ferry gas_tanker supply_vessel tanker_loaded tanker_ballast;
//        coefficients: a file of 'angle CX CY CN' per line, 0 (from ahead) to 180 deg, CX on AF (< 0 from ahead), CY on AL
//        (towards the lee side), CN on AL L (its lever forward of the point);
//        strips: the ship's side in pieces, rows 'x0 x1 h [H d]': from x0 to x1 forward of the point, height h above the water
//        (the centroid follows from them); in one wind the same loads as without. front: speed at which a squall travels over
//        the ship. shelter: the wind from this side has crossed stacks of the height H, d from the ship's side, on a quay
//        z_quay above the water; gaps: the share of openings, weakens their wake, z0: roughness (0, 0.03 m);
//        channels <name>_V, _angle (apparent wind, deg from ahead, positive from port), _X, _Y, _N (ship's axes))
//   beam_sensor <name> element <beam element>      (output channels <name>_Fx _Fy _Fz _Mx _My _Mz: the loads the element
//        exerts on its end a with the half element lumped there (the section at the end point, as ElastoDyn's TwrBs and
//        Root channels), the moment about the end point, in the frame of the body at end a (global for the ground);
//        elements <member>.e<k> (k from 0), blades <rotor>_b<k>e<i>.e0; coral/structure/coral_beam.h)
//   member_sensor <name> member <m> [end <a|b>] [static_correction <on|off>]   (output channels <name>_N _Vy _Vz _T
//        _My _Mz: the section forces of a frame or superelement member at its end a (its first point, default) or b, in
//        the member's axes (x along it, y from orient, z = x cross y; N tension positive; what the part towards the
//        second point exerts across the section): the element there, of a superelement member its elastic forces K u
//        from the nodes' displacements (Guyan and modes, and with static_correction on, the default, the static
//        response of the modes left out to the loads on the interior: a brace's local bending under its own waves with
//        few modes); the nominal stresses of a brace at a joint for fatigue (sigma_x = N/A, the bending M/W in and out
//        of the plane); coral/structure/coral_superelement.h)
//   rotor <name> hub <x y z> axis <ax ay az> R_hub <r> blade <AeroDyn blade file> airfoils <n> <file 1> .. <file n>
//        [blades <B>] [structure <ElastoDyn blade file>] [hub_mass <m>] [hub_inertia <J> [<J_across>]] [precone <deg>]
//        [azimuth <deg>] [ccw] [nacelle <body>] [rpm <rpm>] [pitch <deg> | pitch_file <t deg table>]
//        [gearbox <N>] [gen_inertia <J_hss>] [shaft <k> <c>] [efficiency <eta>]
//        [generator none | constant <T> | slip <slope> <rpm_sync> | k_omega2 <K> [<T_max>]]
//        [no_skew | skew_no_loss] [no_tip_loss] [no_hub_loss] [no_tangential] [no_induction] [no_drag_induction]
//        [dynamic_inflow [di_tau1 <s>] [di_k <k>]] [dynamic_stall oye | hgm [ds_T_f0 <T>] [ds_T_p <T>]]
//        [tower <x y z base> <x y z top> <D_base> <D_top> [tower_body <b>]]
//        [pitch_joints [pitch_freq <Hz>] [pitch_zeta <z>] [pitch_ki <kappa>]] [blade_elements <n> [blade_beta <s> | blade_zeta <z1> [<z2> ...]] [ea_per_mass <EA/m>] [gj_factor <f>]]
//        (wind turbine rotor: hub (body <name>_hub, <name>_gen with the shaft torsion) turning in the revolute joint
//        <name>_shaft on the nacelle (default the ground) about the axis
//        pointing downwind, clockwise looking downwind unless ccw; blade 1 up at azimuth 0; the stations of AeroDyn's
//        blade file at R_hub + BlSpn from the hub centre, airfoils in the order of its BlAFID; the blade mass from
//        ElastoDyn's blade file (BMassDen); precone positive with the tips downwind; generator torque on the high-speed
//        shaft (N m, rad/s; rpm_sync of the high-speed shaft), shaft torsion k [N m/rad], c [N m s/rad] on the
//        low-speed shaft with the generator on a body of its own (gen_inertia: N^2 J_hss on the low-speed side, its
//        gyroscopic moment that of J_hss turning N times faster); quasi-steady blade element momentum with
//        Prandtl's tip and hub loss, Buhl's correction and the skewed wake (Pitt-Peters, the skew from the relative inflow
//        averaged over the stations, the correction times the tip and hub loss as AeroDyn's BEM_Mod 2; skew_no_loss:
//        without, as its BEM_Mod 1); tower potential flow;
//        dynamic_inflow: Øye's filter of the induced velocities (tau1 from the mean induction and the hub wind, or
//        di_tau1; k 0.6, or di_k; channel <name>_tau1); dynamic_stall: Øye's (T_f0 6) or the Beddoes-Leishman model of
//        Hansen, Gaunaa and Madsen (A1, A2, b1, b2, T_f0, T_p from the airfoil file, else Jones' 0.165, 0.335, 0.0455, 0.3
//        and AeroDyn's 3, 1.7; ds_T_f0 and ds_T_p override) (coral/aero/coral_unsteady_aero.h);
//        channels <name>_azimuth _rpm _T _Q _P _Cp _Ct _lambda _U _yaw _pitch _b<k>_Moop _b<k>_Mip and
//        <name>_dt_rpm_rotor _rpm_gen _T_gen _P_gen _T_shaft; blades rigid on the hub unless: pitch_joints: each blade
//        on a pitch bearing (body <name>_pitch<k>, revolute joint <name>_pitch<k> on the hub, positive towards feather)
//        driven to the pitch command by a second-order actuator (default 2 Hz, damping 0.7) with integral action
//        (pitch_ki: the integral gain kappa omega k, default 0.2, so the blade holds its command under the steady
//        aerodynamic moment; 0: none, the blade then sits off its command by that moment over the actuator's
//        stiffness; channels <name>_pitch_cmd, _pitch_b<k>, _pitch_b<k>_T); blade_elements n: flexible blades of n co-rotational beam elements from the
//        structural table (lumped mass: the NREL 5 MW blade's first flap, first edge and second flap modes come 1.4, 2.4
//        and 4.2 % low with 12 elements, 0.3, 0.3 and 1 % with 24, below 0.3 % with 48; structure is then required; EA = ea_per_mass m (2e7), GJ = gj_factor EI_flap (0.3), damping
//        blade_beta (0.0022 s), or mode by mode the ratios blade_zeta of a blade's first modes at rest in the order of
//        their frequencies, flap 1, edge 1, flap 2, ... (ElastoDyn's BldFlDmp, BldEdDmp/100; modal_damping below)),
//        nodes <name>_b<k>e<i>:1; coral/aero/coral_rotor.h)
//   controller <name> rotor <rotor> [tune (P_rated <W> | P_electrical <W>) rpm_rated <rpm> [omega_n <rad/s>] [zeta <z>] [write <file>]]
//        [K <N m s^2>] [rpm_cutin <rpm>] [rpm_rgn2 <rpm>] [rpm_rated_torque <rpm>] [P_rated <W> | P_electrical <W>] [slip <%>] [T_max <N m>]
//        [T_rate <N m/s>] [T_rgn3 <N m>] [pitch_rgn3 <deg>] [rpm_ref <rpm>] [KP <s>] [KI <->] [theta_K <deg>] [theta_min <deg>]
//        [theta_max <deg>] [theta_rate <deg/s>] [corner <Hz>] [dt <s>] [no_pitch] [no_torque]
//        [floating [U_float <m/s>] [float_gain <g>] [float_A <1/s> float_B <rad/s^2 per m/s>]]
//        (wind turbine controller of the NREL 5 MW baseline type on the filtered generator speed: variable-speed
//        torque (regions 1, 1.5, 2 k omega^2, 2.5, 3 constant power, or constant torque T_rgn3 as DISCON_OC3Hywind) and
//        gain-scheduled PI collective pitch; speeds and
//        torque on the generator (high-speed) side, K in N m s^2/rad^2; the defaults are the NREL 5 MW's (DISCON);
//        P_rated is the mechanical power at the generator shaft (DISCON's VS_RtPwr: 5.29661 MW for the 5 MW), the
//        electrical output is the rotor's efficiency times it; P_electrical gives the generator's output instead
//        (P_rated = P_electrical/efficiency: 15 MW at 95.756 % is P_rated 15.665 MW); it sets
//        the rotor's generator torque and the pitch command of its pitch actuators (or the pitch of rigid blades without
//        pitch bearings) once per step; tune: the gains for this rotor from CORAL's steady BEM at the rated power and the
//        rated rotor speed (K from Cp_max and lambda_opt, the PI gains from dP/dtheta for a response at omega_n
//        (0.6 rad/s) and zeta (0.7) with the rotor's and generator's inertia, theta_K from the fit of dP/dtheta,
//        rpm_ref = N rpm_rated (the rotor speed), rpm_rated_torque (region 3 of the torque law) 0.99 of it, rpm_cutin, rpm_rgn2 0.57 and 0.74 of rpm_ref
//        and T_max 1.1 rated torque as the NREL 5 MW; K Omega_rated^3 must stay below P_rated: the baseline torque law
//        reaches the rated power at the rated speed, not before; a tip-speed limited rotor whose K at lambda_opt would
//        reach it earlier, as the IEA 15 and 22 MW, takes a given K below P_rated/Omega_rated^3), given values override; write: the steady operating curve and the
//        tuning; floating: the platform's part of the speed out of the pitch loop's error (parallel compensation of
//        the negative damping of platform pitch, the hub's velocity along the shaft through a first-order drivetrain
//        model; with tune from CORAL's BEM at U_float, 1.25 U_rated by default, else float_A and float_B given;
//        float_gain 1); channels <name>_wf (rpm), _T, _pitch (deg), _region, floating: _wplat (rpm), _vnac (m/s);
//        coral/control/coral_turbine_controller.h)
//   nets, collars, frame moorings, closed cages, longlines, biofouling, ...: coral_input_farm.h
//   static [thrust | rig]                        static equilibrium before the time integration; a rotor turning at
//                                                its rpm is held by its drivetrain (a brake, no generator torque) and
//                                                keeps its speed: without its aerodynamic loads (the structure settled
//                                                under gravity and buoyancy, as OpenFAST starts), with thrust: with its
//                                                loads at the initial speed and wind (the mean thrust: a shorter start)
//                                                rig: the bodies stay at their place and speed (velocity ..), only the cloth, stays
//                                                and sheets of sails find their rest (a yacht under way)
//   modes <n> [damped]                           linear analysis: the first n modes (modes.dat, mode_shapes.dat)
//   output vtp <dt>                              VTP of the structure (coral_vtp/)

#ifndef CORAL_INPUT_H_
#define CORAL_INPUT_H_

#include"coral/core/coral_inputs.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/core/coral_static.h"
#include"coral/hydro/coral_waves.h"
#include"coral/wind/coral_wind.h"
#include"coral/aero/coral_rotor.h"
#include"coral/aero/coral_wake.h"
#include"coral/io/coral_cable_fatigue.h"
#include"coral/io/coral_sound.h"
#include"coral/io/coral_live.h"
#include<iostream>
#include<limits>
#include<map>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class joint;
    class fluid_load;
    class sampled_kinematics;
    class member_fluid_load;
    class net_system;
    class sheet_fluid;
    class shell;

    struct run_settings
    {
        int threads = 0;                  // of the standalone program (0: chosen by itself)
        double t_start = 0.0;
        double t_end = 10.0;
        double dt = 0.01;
        double dt_then = 0.0, t_then = 0.0;   // another step from t_then on (standalone program)
        double out_dt = 0.0;          // 0: every step
        std::string out_file = "coral_results.dat";
        std::vector<std::string> out_only;    // output ... only: column name prefixes (empty: all)
        bool out_model_time = false;  // output ... model_time: no shift to the time of the fluid
        double out_shift = 0.0;       // the time of the fluid = CORAL's time - out_shift (excitation fluid; set by read)
        std::string stats_file;       // statistics <file> (empty: none)
        double stats_from = 0.0;      // statistics ... from <t> (in the time of the output)
        double stats_every = 60.0;    // statistics ... every <s>: the file written anew
        std::vector<std::string> stats_only;
        std::vector<cable_component> fatigue;                    // cable_fatigue
        std::string fatigue_file = "cable_fatigue.dat";          // cable_fatigue_output
        double fatigue_from = std::numeric_limits<double>::quiet_NaN(), fatigue_every = 600.0;     // (the start)
        double vtp_dt = -1.0;         // < 0: no VTP output of the structure
        bool static_ini = false;      // static equilibrium before the time integration
        bool static_thrust = false;   // static thrust: a turning rotor's aerodynamic loads at its initial speed in it
        bool static_rig = false;      // static rig: the bodies held at their place and speed, the cloth of the sails finds its rest
        int modes = 0;                // number of modes of the linear analysis (0: none)
        bool modes_damped = false;
        timeint_settings ti;
    };

    class coral_case
    {
    public:
        // read the input file; throws std::runtime_error with the line number on errors
        void read(const std::string &file);
        // the same from a string (tests)
        void read_string(const std::string &text, const std::string &dir=".");
        // the lines of a file or a text as words: comments off, continued lines joined, with their line numbers
        static std::vector<std::pair<int, std::vector<std::string>>> split_file(const std::string &file);
        static std::vector<std::pair<int, std::vector<std::string>>> split(const std::string &text);

        model m;
        run_settings run;
        std::ostream *msg_out = &std::cout;     // the messages of read (REEF3D: rank 0 only)
        // read to check the input only (CORAL <file> check, LAGOON's parts editor): the items are read and the model built
        // as for a run, but the panel solver's work is left out (hydro ... panel: the mesh is read, no database is solved
        // and the hydro load is not made; resistance and seakeeping: read, not computed)
        bool check_only = false;
        // shape <body> stl ...: the surface of a body for the output, its triangles' corners in the body's frame (about
        // its centre of gravity), 3 per triangle
        struct body_shape {int body = -1; std::vector<Vec3> vertices;};
        std::vector<body_shape> body_shapes;
        std::shared_ptr<sound_output> sound;    // acoustics: of the propellers
        std::shared_ptr<wave_field> waves;
        std::shared_ptr<wind_inflow> wind;
        std::shared_ptr<wake_field> wakes;
        std::map<std::string, rotor_handles> rotors;       // rotor <name>
        // the settings of the static equilibrium (static): a turning rotor (initial rpm) held by its drivetrain, its
        // rates kept, its aerodynamic loads off (static) or at the initial speed (static thrust); the rotors held are
        // said in held (names)
        static_settings static_settings_for(std::vector<std::string> *held=nullptr);
        double rho_air = 1.225;
        std::map<std::string, joint*> joints;
        double rho = 1025.0;

        // bodies driven by the resolved fluid of REEF3D (fluid_body) and their load
        struct fluid_body_spec {int body = -1; int n = 0; bool own_mass = false; bool one_way = false; bool excitation = false;
                               Vec6 added_mass = Vec6::Zero();};
        std::vector<fluid_body_spec> fluid_bodies;
        fluid_load *fluid = nullptr;
        std::shared_ptr<sampled_kinematics> fluid_kin;     // fluid_kinematics
        bool fluid_bed = false;                             // bathymetry fluid: the mooring lines on the fluid's bed
        bool sample_bed = false;                            // the fluid's bed under the points (slam: the depth of the celerity)
        struct fluid_member_spec {member_fluid_load *load = nullptr; int n = 0;};
        std::vector<fluid_member_spec> fluid_members;       // fluid_member
        std::map<std::string, shell*> shells;               // shell <name>
        sheet_fluid *sheet = nullptr;                       // fluid_sheet: the shells on the water
        double sheet_tol = 1.0e-4;
        int sheet_passes = 12;
        Vec3 fluid_origin = Vec3::Zero();
        std::string fluid_record;                           // fluid_coupling record <file>
        int fluid_order = 2;
        bool fluid_predictor = true;
        std::vector<net_system*> nets;                      // nets, ropes, cloths (coral_input_farm.h; owned by the model)
        std::vector<live_input> inputs;                     // input: values that may be set while the model runs
        live_settings live;                                 // estimate, measure, live (coral_live.h)
        std::vector<net_system*> sail_nets;                 // the cloth of sails (coral/sail; owned by the model)
        std::vector<std::pair<net_system*,int>> fish_nets;  // fish <net>: the pens that carry the schools of REEF3D (system, part)
        // bag or skirt ... wall: fabric that is a wall of the resolved water. resolved_walls: set before reading by a fluid
        // solver that has them (NHFLOW), else such a bag gets the model of its enclosed water, as without the keyword
        struct wall_spec {net_system *s = nullptr; int part = -1, wall = -1; bool closed = false; double head = 0.0, filling = 1.0,
                          Q = 0.0, t0 = 0.0, t1 = 0.0;};
        bool resolved_walls = false;
        std::vector<wall_spec> walls;
        bool net_reaction = true;                           // fluid_coupling ... no_net_reaction: the fluid does not feel the nets

    private:
        std::map<std::string, rotor_spec> rotor_specs_;
        void parse(const std::vector<std::pair<int, std::vector<std::string>>> &lines, const std::string &dir);
    };
}

#endif
