# CORAL: panel/

CORAL's linear radiation and diffraction panel solver, the method of NEMOH and Capytaine (constant source panels,
collocation at the centroids). It writes the hydrodynamic database of `hydro/` (`hydro_db`).

## Files

| file | content |
|---|---|
| `coral_panel_hmatrix` | hierarchical matrices for the influence of source panels at points: cluster trees (bisection of the bounding box), admissible blocks (max(diam) <= eta dist, with the image about y = 0) by adaptive cross approximation with partial pivoting and a stratified check of rows and columns (blocks such as [0 A; B 0] that partial pivoting alone misses), several kernels on one block structure; restarted GMRES with a right preconditioner, several right-hand sides stepped together; used by `solver iterative` of the Rankine method, of Dawson's method and of the zero-speed solver |
| `coral_panel_mesh` | panels (triangles and quadrilaterals, normals into the fluid) from WAMIT `.gdf` (ISX/ISY mirrored), NEMOH/Capytaine `.dat`, STL (cut at z = 0) and the shapes sphere, cylinder and box; with `cut_warped` (`hydro`) a warped quadrilateral at the waterline is cut into two triangles (its edge stays at z = 0, for the lid and the near-field drift; not for ships with speed, "Waterline edges of warped panels"); lids against irregular frequencies; hydrostatics of each body; VTK output; `sections`: transverse cuts of a body (breadth, draught, area at n stations) for Ikeda's roll damping (hydro/, `roll_damping ... ikeda mesh`): a box exactly, Wigley 60 x 12 within 1 % |
| `coral_panel_control` | the control surface of the drift fitted to a hull close to others: a convex outline (12 half planes about the narrowest rectangle, cut half way to each neighbour), wall, bottom and waterline points with elements sized by the distance from the panels; the damping lid's part inside |
| `coral_panel_farm` | the interaction of identical bodies (`interaction`, Kagemoto & Yue): the isolated body's diffraction transfer matrix, radiation characteristics and partial-wave forces, the bodies coupled by Graf's addition theorem (propagating partial waves); A, B, X of all bodies, the near-field drift and QTF per body |
| `coral_panel_quay` | a hull beside a solid quay (`quay <y>`): the body and its mirror image as one problem, reduced to the body: added mass and damping beside the wall, the excitation with the reflected wave; damping against Haskind's relation over the half plane within 3.4 % (hemisphere, 324 panels, 5 m off the quay); `drift` and `qtf` too (near field, the part quadratic in the first-order solution; not `qtf_potential`): incident and reflected wave of both waves of a pair; `gap_lid` damps the water between hull and quay |
| `coral_panel_hull_dipoles` | `hull_dipoles`: a hull in a flow much faster than waves of its size, the potential 0 on the water plane: dipoles on its panels, potential and velocity on the hull. Half a sphere at the water, 1024 panels: potential 0.2 % off the exact one, velocity 0.9 %, force 0.2 %. A plate on the water, 0.0001 radii deep: velocity 2 %, force 4 %. Sources with an image of the other sign, used until 2026-12-31, had 2.5 % for the force on the half sphere, and on the plate no velocity along it at all: 100 % off. For `hull_pressure`. Two dense matrices, 16 n^2 bytes |
| `coral_panel_hull_potential` | `hull_potential`: a closed hull in any given flow, constant sources on its panels, the water plane as a mirror (no waves): velocities on and off the hull, the force by Lagally's theorem and by the pressures. For `hull_propeller` and `hull_pressure` (`io/coral_hull_propeller`, `io/coral_hull_pressure`, numbers in `io/README.md`). Dense matrix, first order in the panel size |
| `coral_panel_hull_quay` | the weights along a hull beside a quay for `hull_flow ... quay <y>` (a passing ship): rigid water surface, images in the surface, the bed and the quay; the water of the passing ship is at rest at the quay. CORAL/validation/110 |
| `coral_panel_green` | Bessel, Struve and modified Bessel functions; the Rankine panel integral (exact for flat panels, Newman 1986); the infinite-depth free-surface Green function and its gradient (Newman 1985, about 1e-12; tabulated with cubic interpolation and Gauss-Laguerre far below the surface, about 1e-6); the finite-depth Green function (wave-number integral with the closed-form images, or John's series; the remainder tabulated per frequency) |
| `coral_panel_second` | the second-order potential's part of the difference-frequency QTF (indirect method): radiation potentials at the difference frequencies, the second-order incident potential, the body condition of moving bodies, the free-surface integral (window-summed) |
| `coral_panel_forward` | `panel_solver::seakeeping`: a ship advancing in regular waves, radiation and diffraction at the encounter frequency with the m-terms of the uniform stream, motions, Maruo's added resistance with the forward-speed Kochin function |
| `coral_panel_rankine` | `rankine_seakeeping`: a ship advancing in regular waves by a Rankine panel method (hull and free-surface sources, double-body or uniform-stream linearisation, Dawson's grid and upwind difference), motions, Maruo's added resistance with the Kochin function by Green's identity, the near-field added resistance by pressure integration |
| `coral_panel_images` | a Rankine source panel with its images in y = 0, z = 0, a flat sea bed and the two walls of a tank (`panel_images`): the steady flow and the seakeeping |
| `coral_panel_resistance` | the steady wave resistance of a ship in calm deep water at a fixed position or at its running sinkage and trim (`running_trim`: the hull moved and cut at the water level, solved again until weight, buoyancy and the dynamic force balance); Dawson's solution also gives the dynamic vertical force and trim moment and from them the sinkage and trim by linear hydrostatics (KCS, Fn 0.227 - 0.282: sinkage within 7 %, trim within 15 % of the measured, validation/13_kcs): Michell's thin-ship integral on the panel mesh (each panel integrated exactly) and Dawson's method (double-body flow, Rankine sources on the hull, its images and the still water plane, the free-surface condition linearised about the double-body flow with an upwind 4-point difference along the grid lines); pressure integral, waterline term, elevation |
| `coral_panel_nonlinear` | `nonlinear_waves` (`resistance ... method nonlinear`): the steady waves of a ship with both conditions on the wave surface itself and the hull wet up to the wave (Raven's raised panels, 1996): 5 to 9 iterations; also free to sink and trim. Needs the hull above the water too. A transom in the mesh runs dry if its edge is less than 0.3 U^2/(2 g) above the still water: the surface behind it starts at the edge (7 to 20 iterations); an iteration that diverges starts again, with lower source panels or smaller steps. `depth` and `tank_width`: a flat bed and vertical walls, for squat (images; a source sheet behind the grid keeps the discharge of the canal). Slender hull in a canal within 4 % of Tuck's theory (unit test). Wigley hull and KCS (Fn 0.195 - 0.282, free to sink and trim) against measurements: CORAL/validation/130; squat of the KCS in two shallow tanks: CORAL/validation/136 |
| `coral_panel_own_waves` | the waves that a ship makes herself around one place, e.g. her propeller (`seakeeping ... hull_waves`): points, limit of high frequency, the table of `hydro/coral_hull_waves` |
| `coral_panel_modes` | generalized modes (`flex_mode`): beam shapes (stations along x with the translation and rotation of the section) from a linear analysis' `mode_shapes.dat`, of a uniform free-free beam, or given; the displacement of a hull point and its gradient |
| `coral_panel_solver` | the influence matrices, radiation and diffraction at each frequency (OpenMP), A_inf, the buoyancy part of the restoring matrix, the volume and centre of buoyancy; infinite and finite depth; mean drift forces and moments (far field by momentum in surge and sway, control surface in surge, sway and yaw, near field by pressure in all six modes), the body fixed or free; the difference-frequency QTF; the symmetry about y = 0 |
| `coral_section_waves` | linear waves past the cross-section of a long floating body in 2D (`section_waves`): transmission, reflection, motions, forces, free and held still, oblique waves; see the end of this file |
| `coral_plan_waves` | linear diffraction in the plan of a harbour (`plan_waves`): shores and moles that reflect a part, breakwaters that let a part through, irregular short-crested seas; see the end of this file |

## Use

```
hydro <name> panel <mesh> [scale <s>] [rotz <deg>] [at <x y z>] [panel <mesh of the next body> ...] bodies <b1> [<b2> ...]
      frequencies <w_min> <w_max> <n> [headings <deg> ...] [depth <h>] [lid] [save <db>] [vtk <file>]
      [fs_damping <eps> <x0> <x1> <y0> <y1> <h>] [elevation <file> <x> <y> [<x> <y> ...]]
      [drift <fixed|free> [drift_method <far|near|both|control|all>] [drift_control <factor>] [drift_stiffness <mode> <k>]
             [drift_mass <i> <m> <x y z> <Ixx Iyy Izz>] [qtf]]
      [solver <dense | iterative>] [aca_eps <e>] [aca_eta <h>] [aca_leaf <n>] [gmres_tol <t>] [gmres_restart <m>]
      [gmres_maxit <n>]
      [gap_lid <x0> <x1> <y0> <y1> <epsilon> [<nx> <ny>]] ... [gap_elevation <file>]
      [slow_drift <mean|newman|qtf|qtf_mean>] [drift_damping] [the hydro options]
```

`<mesh>` is a file (`.gdf`, `.dat`, `.stl`) or `sphere <R> <n> <m>`, `cylinder <R> <draft> <n> <m> <nr>`,
`box <Lx> <Ly> <draft> <nx> <ny> <nz>`, in the global frame at equilibrium with the still water level at z = 0. The
references default to the bodies' positions (`ref <i> <x y z>` sets them). `save` writes the database in CORAL's format,
so that later runs read it with `file`. The depth comes from `depth` or `waves depth` (<= 0: infinite).

`lid` closes the waterline of each hull with panels 0.1 cell below z = 0, against the irregular frequencies. A_inf is solved without it: with
phi = 0 on z = 0 there are no such frequencies, and the lid only disturbed the hull close to it. Until coral 238 it stayed in, dense and
iterative alike. A33, A55 in kg, kg m^2, A35 in kg m; the lid's depth in brackets:

| | A_inf with `lid`, before | now, and without `lid` |
| - | - | - |
| KCS, L 7.28 m, 160 stations: A33, A35, A55 (thin counter at the stern) | 2393, 935, 6018 | 2333, 718, 5335 |
| KCS, 100 stations | 2345, 762, 5488 | 2339, 715, 5342 |
| cylinder R 1 m, draught 0.02 / 0.05 / 0.2 / 1 m (0.013; 0.020 m): A33 | 1086 / 1337 / 1603 / 1828 | 1406 / 1455 / 1615 / 1828 |
| Wigley III, L 3 m: A33, A55 | 52.3, 16.5 | 52.6, 16.5 |
| barges of validation 18, 20: the diagonal | | + 0.5 % at most |

What A(w) and B(w) of the KCS database need by the Kramers-Kronig relation is 730 for A35 and 5375 for A55. A, B, X at the frequencies do not change. In the time
domain a zero-speed database takes its A_inf from here (not with `taper`): the pitch of KCS at Fn 0.26 with `hull_strips`, lambda/L 1.15 and 1.25, was 0.69 and
0.78 k zeta_a, now 0.62 and 0.70; the frequency domain has 0.64 and 0.72 (fnpf-coral validation 40).

`drift` adds the mean drift forces and moments (all six modes, per unit amplitude squared) to the database:
- `fixed`: the body held fixed; `free`: in its motions from the model's mass, centre of gravity and inertia (or
  `drift_mass`: those of the whole floating system when tower and RNA are other bodies), the database
  and the line's `damping` and `drift_stiffness` entries (linearised moorings);
- far field (default, one body): momentum balance on the Kochin function (Maruo, Newman), with the finite-depth group
  velocity; near field (`drift_method near`): pressure integration (Pinkster), per body (several bodies); it converges
  slowly at sharp edges (bottom corners, heave plates) and near heave resonance, where its terms cancel. Heave, roll
  and pitch always come from the near field (in the inertial frame, moments about the reference point, with the
  hydrostatic terms of the second-order rotation as WAMIT);
  control surface (`drift_method control`, the default for several bodies): the momentum balance of the fluid inside a
  vertical cylinder about each body (radius `drift_control` times the body's largest horizontal radius, default 1.2,
  closed by a disk below the body or by the sea bed), surge, sway and the yaw moment about the reference point, per
  body. The field there is smooth and the result does not depend on the radius; for one body it equals the momentum
  flux of the far field. The cylinder of a body must not cut a damped patch (`fs_damping`). Where the cylinder would reach
  another body (ships side by side) the surface is fitted to the hull at the distance (`drift_control` - 1) times the
  radius and passes half way between the two (`coral_panel_control.h`; the outlines in the plan must not overlap): the
  sum over the bodies is the far field's on every mesh, and the force on each converges much faster than by pressure
  integration (validation 74); not together with `fs_damping`. `all`: far, near and control (stored).

WAMIT databases (`wamit <root>`) read the mean drift from `root.12d` (the diagonal of the difference-frequency QTF)
when it is there.

`qtf` adds the difference-frequency QTF of all pairs of frequencies and headings (six modes per body): Pinkster's
near-field terms, the part quadratic in the first-order solution; its diagonal is the near-field mean drift.
`qtf_potential` adds the second-order potential's part (indirect method, Molin) for the pairs with
0 < w_k - w_l <= `qtf_dw` (default 0.5 rad/s): the radiation potentials at the difference frequencies, the second-order
incident potential (analytic, finite depth), the second-order body condition of moving bodies, and the free-surface
integral of the quadratic forcing out to `qtf_fs <factor> <ds>` (default 4 times the bodies' radius, cells of a sixth
of the shortest wave), summed with a window over its outer half (validation 46).

`qtf_band <dw>` keeps the difference-frequency QTF of the pairs with |w_k - w_l| <= dw (rad/s) and
`qtf_heading_band <deg>` the pairs of headings within deg of each other (difference and sum frequency, and the
second-order potential's part); the other pairs are neither computed nor stored (zero). For slow drift in directional
seas, with many headings: the slow drift at mu needs |w_k - w_l| up to mu, and in the time domain one frequency step
more (the QTF is interpolated between the frequencies). Validation 54, a row of 10 VolturnUS-S with 41 headings:
`qtf_band 0.1` writes 218 MB instead of 753 MB in 283 s instead of 608 s, the slow drift at 0.05 rad/s unchanged; with
`qtf_heading_band 60` 147 MB, the slow drift within 0.3 % for cos^10 spreading but 8 % low for cos^2 (in broad seas
the pairs of distant headings count). The QTF within `qtf_band` is stored banded (the frequency pairs within the band
only, `qtf_band` in the database file), and with `interaction` it is made frequency by frequency, keeping the
first-order fields of the frequencies within the band only.

**Damping of the free surface between two bodies (`fs_damping`) and the elevation at points (`elevation`;
2026-12-18).** Potential flow leaves the water in the gap between two hulls side by side undamped but for its
radiation; the resonance comes out several times too high. `fs_damping <eps> <x0> <x1> <y0> <y1> <h>` puts a patch of
source panels on the rectangle (cells of about h, 0.1 h below z = 0; cells that reach inside a waterline are left
out) which take water in proportion to the pressure, sigma = -i eps K phi: in the limit of the patch at z = 0 the
free-surface condition phi_tt + eps w phi_t + g phi_z = 0 (Chen 2005's epsilon) on the rectangle. eps is not known
beforehand: it stands for the losses at the bilges and is set against a measurement. `elevation <file> <x> <y> ...`
writes the elevation at points per frequency: per heading with the bodies fixed (incident and diffracted wave, per
unit amplitude), then the radiated wave per unit displacement of each mode. Dense solver only; not with
`interaction`, `qtf_potential` or the forward-speed solvers; A_inf has no sources on the patch.
Two fixed boxes 2.47 x 0.6 x 0.18 m, gap 0.12 m, beam waves, elevation at the gap's centre (fnpf-coral validation 25;
40 x 10 x 4 panels a box, patch cells 0.06 m):

| eps | peak | at w [rad/s] | damping ratio from the half-power band | its rise over eps = 0 | eps/2 |
|---|---|---|---|---|---|
| 0 (no patch; with a patch of eps 0 the same to 7e-15) | 6.69 | 5.760 | 0.0110 | | |
| 0.01 | 4.64 | 5.755 | 0.0157 | 0.0047 | 0.005 |
| 0.02 | 3.53 | 5.747 | 0.0208 | 0.0098 | 0.010 |
| 0.05 | 2.04 | 5.705 | 0.0393 | 0.0283 | 0.025 |
| 0.1 | 1.24 | 5.575 | (no half-power band) | | |

The damping ratio of the gap's mode rises by eps/2, as for an oscillator with the damping eps w. With eps 0.05 the
peak changes by 0.4 % for patch cells of 0.03 m instead of 0.06 (2.038 / 2.030) and by 2 % for the boxes' panels
halved (1.991; cells 0.015: 1.986); undamped 6.61 / 6.69 on the two box meshes. Unit test: eps = 0 as without the
patch (7e-15), the solve with both symmetries as the full one (1e-15), the steps of 1/peak for eps 0.02, 0.04, 0.06 in
the ratio 0.998, the elevation far from a small sphere the incident wave (3e-4).
Against the tests of Molin et al. (2009; the same barges; read off Feng et al. 2017, Fig. 18): measured peak 4.8 at
w 5.70, CORAL 6.69 at 5.76 without damping (the paper's linear curve: 6.4 at 5.76) and 4.79 with eps 0.009; the
second mode (measured 1.4 - 1.65 near w 6.8) stays at 3.0 with that eps (3.9 without): one eps does not fit both
modes. The peaks of the paper's CFD for wave heights 0.01, 0.02, 0.04 m (4.44, 3.25, 2.27) need eps 0.0115, 0.024,
0.044: eps goes with the wave height (a quadratic loss), so one value holds for one sea state.

Mean drift with `fs_damping` (2026-12-24, coral 222). The patch absorbs energy, incident = scattered + absorbed, so the
far field must take the interaction term itself, not minus the scattered energy; until coral 221 it did so with `gap_lid`
only and came out too low with `fs_damping`. Vertical cylinder R 1 m, draft 1 m, held, patch 1.5 x 2 m in its lee
(x 1.3 - 2.8 m, cells 0.1 m), deep water, surge drift in N/m^2 per unit amplitude squared; the control surface (radius
3.4 m) encloses cylinder and patch and does not use the energy:

| w, eps | far field before | now | control surface | `gap_lid`, same rectangle | energy left over / scattered: before, now, `gap_lid` |
|---|---|---|---|---|---|
| 2.0, 0.02 | 1062.6 | 1163.2 | 1163.2 | 1164.4 | -0.150, 0.009, 0.009 |
| 2.0, 0.1 | 1222.3 | 1728.5 | 1728.5 | 1734.1 | -0.644, 0.008, 0.008 |
| 2.0, 0.3 | 1641.0 | 3013.2 | 3013.2 | 3027.3 | -1.221, 0.006, 0.006 |
| 3.0, 0.1 | 5247.9 | 6049.6 | 6049.5 | 6057.3 | -0.201, 0.007, 0.007 |
| 4.0, 0.1 | 5774.5 | 6738.0 | 6738.1 | 6760.0 | -0.158, 0.008, 0.008 |

Two barges 40 x 10 x 3 m, gap 2 m damped, beam waves, both hulls together (far field, N/m^2): eps 0.02 at w 1.4 150 888
before, 162 927 now, 163 038 with `gap_lid`; eps 0.1 at w 1.2 146 938, 151 760, 151 786; at w 0.8 (away from the
resonance) 79 873, 80 221, 80 222 with eps 0.02. Without damping (no patch, eps 0) and with `gap_lid` nothing changed.
Taking minus the scattered and absorbed energy instead of the interaction term differs by less than 1.4 % and is not
better throughout (three meshes, w 0.7 - 4).

The far field (stored in surge and sway for one body) is what the body and the patch take together: with the cylinder
above, w 2.0, eps 0.1, the near field on the body is 1390.8 and the patch's own share 441.0 (eps K phi times the slope of
the surface); between the two barges the patch takes less than 0.3 %. The body alone: `drift_method near`. The control
surface gives the body alone if the patch lies outside of it (R 1.2 m: 1290.9) and both if it encloses the patch. Through
the patch it gave a value in between without a meaning (R 2 m: 1459.5 without a word); since coral 223 this is refused with
eps > 0, for the cylinder of each body, and the message names the `drift_control` factors that leave the patch outside or
enclose it (here below 1.3 and above 2.97) and `drift_method near`; `gap_lid` refuses the control surface altogether. The
patch no longer counts as body 1 in the check that the cylinder of a body reaches no other body. Of 21 inputs run with the
program before and after, only the one with the cylinder through the patch changes. Unit test: the far field against the
control surface about body and patch 5e-5 (held, free, depth 3 m; headings 0 and 0.6 rad), energy left over 1.4 % of the
scattered on the coarse mesh (the code before coral 222 fails both, 0.40 and 0.63); refused through the patch, also where
the cylinder enters a cell between two corners, and for the second of two bodies; not refused outside, about it or with eps 0.

Several bodies with a patch of eps > 0 and no `drift_method` take the near field by themselves (2026-12-24; as with
`gap_lid`); `drift_control <factor>` in the line keeps the control surface, eps 0 the default as without a patch. Before,
the default was the control surface, which two hulls side by side cannot have: two boxes 1.0 x 0.3 x 0.1 m, gap 0.1 m,
eps 0.05 stopped with "the control surface of body 1 reaches body 2"; now the near field (sway of the first box 1100.9
N/m^2 at 6 rad/s, identical to `drift_method near`; unit test through the input). The near field converges slowly: the two
barges above (28 x 7 x 5 panels each) come out 10 - 22 % above the far field of both together.

`interaction` (several bodies that are translated copies of body 1, not rotated, references translated with them):
the isolated body is solved once per frequency and the bodies are coupled through cylindrical partial waves
(Kagemoto & Yue 1986): the diffraction of each incident partial wave and the radiation of each mode give the body's
diffraction transfer matrix, radiation characteristics and partial-wave forces; the waves incident on each body are the
ambient wave and the other bodies' outgoing waves (Graf's addition theorem). The added mass, damping and excitation of
all bodies (coupled), the motions, and the near-field mean drift and QTF per body follow. The evanescent modes between
the bodies are left out (spacings of several body sizes; A_inf is the isolated body's, block-diagonal); the bodies'
circles must not overlap. Drift by the near field only; no `qtf_potential`. Validation 52: three VolturnUS-S 300 m
apart against the direct solution within 1e-3 (A, B, X) and 0.1 % median (drift), 40 times faster.
`interaction_dw <dw>` solves the isolated body every dw only and interpolates it (cubic) to the frequencies; the
interaction, which turns quickly with the frequency, is solved at every frequency. The waves reflected between the
bodies make the farm's coefficients oscillate with a period of about 2 pi g/(2 w L) in w for a path difference L, so a
farm needs a fine frequency grid (validation 54: 0.0125 rad/s for 5 hulls 300 m apart); with `interaction_dw 0.05`
it costs about as much as a coarse one (validation 55: 145 frequencies in 155 s instead of 1078 s, the mean drift per
hull within 0.1 %).

`slow_drift mean` applies the mean drift of all wave components in the time domain, `slow_drift newman` the slowly
varying drift by Newman's approximation, `slow_drift qtf` by the full QTF, `slow_drift qtf_mean` by the QTF with its
diagonal shifted to the stored mean drift (far field or control surface). `drift_damping`: wave drift damping by
Aranha's formula from D(w, beta).

## Hulls side by side: the damping lid in the gap

Between two hulls side by side (ship-to-ship transfer, a barge beside a crane vessel) and in a moonpool the water resonates; potential
flow has only the radiation to limit it and gives elevations, second-order forces and radiation memories far too large.
`gap_lid <x0> <x1> <y0> <y1> <epsilon>` lays source panels on the free surface of a rectangle outside of the waterlines (may repeat;
nx x ny cells, default 4 across and up to three times as long along the gap), where

    dphi/dz = w^2/g (1 + i epsilon) phi     (exp(-i w t); epsilon > 0 takes energy out; 0: no damping, the elevation only).

With the free-surface Green function only the source's own jump is left on z = 0: sigma + i epsilon K S sigma = -i epsilon K phi_I, so
the lid costs its panels and nothing else. `gap_elevation` writes |eta| per frequency and heading: the mean over the lid, the largest,
at its middle (hulls held; with `drift free` also in their motions). Not with `solver iterative`, `interaction`, `qtf_potential` and the
control-surface drift (several bodies then take the near field); with a lid the far-field drift takes the interaction term itself.

Beside a quay (`quay <y0>`) the rectangle lies between the hull and the wall (y0 one of its sides) and is mirrored with the hull; `gap_elevation`
is then that of the incident and the reflected wave together. Without it the slow sway of a container ship 3.9 m off a quay came out 2 to 3 times
too large in a 10 s sea; epsilon 0.075, set from the measured wave forces, brought it to 1.06 to 1.66 (validation 150).

epsilon comes from measurements or CFD and grows with the wave height (quadratic losses at the bilges). Measured
(unit test `coral_multibody_test`; validation 60, two barges 2.47 x 0.6 x 0.18 m in beam seas):

| check | result |
|---|---|
| epsilon 0 against no lid: A, B, A_inf | round-off |
| energy: incident = scattered + absorbed by the lid, infinite and finite depth, epsilon 0.1 | 0.8 % of the scattered energy (0.13 % without lid; 0.5 % with the hull twice as fine) |
| A, B, without lid, two barges, against Capytaine 3.1 on the same panels, six frequencies through the resonance | sway, heave, roll: A within 0.8 % of the row's largest, A33 and B33 within 0.5 % away from the resonance, 1.4 and 2.8 % on it |
| first three gap resonances, gaps 0.116, 0.2, 0.3 m, against the panel results of the literature (J. Zhejiang Univ. Sci. A, doi 10.1631/jzus.A1500017) | within 0.6 % |
| elevation in the middle of the gap (0.12 m) at the first resonance, epsilon 0, 0.008, 0.016, 0.032, 0.064 | 6.2, 4.4, 3.4, 2.4, 1.5; the CFD of Feng et al. (2017) for square bilges: 4.5 at H 0.01 m, 2.1 at H 0.05 m, so epsilon about 0.008 and 0.04 |
| time domain against the frequency domain, two ships 4.5 m apart (validation 61) | epsilon 0.03: 16 of 18 responses within 2.3 %, the two smallest 6 and 11 %; without damping up to 24 % (the memory of the gap modes is longer than the frequency step resolves) |

The mean drift of each hull is a small difference of large forces near the gap resonance, and pressure integration converges
slowly: two ships of 450 panels, sway of both together against the far field: 9 % high in beam seas, 50 - 100 % in quartering seas
at 0.7 - 0.9 rad/s; with 1200 panels 6 % and 35 - 40 %. `drift_method control`, the default, has the far field's sum on every mesh.
The lid is a pressure on the sloping free surface, a horizontal force on the water: the far field and the control surface hold it, so
that both give the force on the hulls.

`gap_lid` and `fs_damping` (above) are two implementations of the same condition, `gap_lid` on z = 0, `fs_damping` 0.1 h below
it; one of the two in an input, neither with `quay` (`fs_damping`, `elevation` refused there). Two barges 2.47 x 0.6 x 0.18 m, gap
0.12 m, held in beam waves, 13 frequencies 5.0 - 6.2 rad/s through the resonance, 82 x 4 cells in the gap:

| epsilon | elevation at the middle, largest over the frequencies: `fs_damping`, `gap_lid` | A, B, X: largest difference / largest value |
|---|---|---|
| 0 | 5.575, 5.574 | 8e-16, 6e-16, 3e-16 |
| 0.02 | 3.427, 3.401 | 0.010, 0.005, 0.004 |
| 0.06 | 1.779, 1.754 | 0.014, 0.011, 0.005 |

Beside a quay the mirrored panels keep the hull's `warp`, so that the lid finds the waterline of a hull with warped panels (Wigley
2.47 x 0.6 x 0.18 m, 1.5 m off the quay, 25 frequencies 3 - 9 rad/s, heave damping against the mesh twice as fine: largest
difference 4 % of its largest value; 16 % when the lid was left out).

## Wave resistance

```
resistance <name> panel <mesh | wigley <L> <B> <T> <nx> <nz> | box ... | sphere <R> <n> <m>> [scale <s>] [rotz <deg>] [at <x y z>]
           (froude <Fr> ... | speeds <U> ...) [length <L>] [method <michell|dawson|both>] [lambda_max <l>]
           [fs_up <a>] [fs_down <b>] [fs_width <w>] [fs_per_wave <n>] [fs_dx_max <d>] [fs_growth <q>] [fs_points <n>]
           [running_trim [iterations <n>] [tolerance <t>] [mass <m>] [cog <x y z>]] [depth <h>] [tank <W>]
           [solver <dense | iterative>] [aca_eps <e>] [aca_eta <h>] [aca_leaf <n>] [gmres_tol <t>] [gmres_restart <m>]
           [gmres_maxit <n>]
           [free_surface <prefix>] [hull_pressure <prefix>] [save <file>] [vtk <file>]
```

The hull advances along +x (bow at the largest x), the mesh is its wetted surface below z = 0, symmetric about y = 0
(Dawson solves the half y > 0 with the images). The table (`save`, default `<name>_resistance.dat`) has per speed
R and Cw = R/(rho/2 U^2 S) of Michell and of Dawson (pressure integral up to z = 0 minus that of the double-body flow),
the waterline term rho g/2 oint zeta^2 n_x dl apart (not added: it puts Dawson above every reference for the Wigley hull),
the pressure integral with p linearised, and the vertical force of the wave part (sinkage); `free_surface`
writes the elevation of Dawson's grid; `hull_pressure` the dynamic pressure on the hull panels (below). 'time dt 1 end 0'
in the same file skips the time integration.

Wigley hull (B/L 0.1, T/L 0.0625; unit test and fnpf-coral validation 08): Michell on 80 x 16 panels within 0.3 % of the
separable integral of the analytic hull and equal to the published Michell values to three digits; Dawson: no waves
ahead of the bow, sinkage force down; Cw inside the band of the published inviscid methods (linear and nonlinear panel,
Euler) at the six Fn of the ITTC tests (Kajitani 1983), 5 - 25 % above the hull pressure integral measured on the fixed
model, above the measured wave resistance at Fn 0.25 - 0.29 (viscous stern) and within 10 % above Fn 0.35; the total
resistance of Journee's Wigley III with (1 + k) C_F within -7 .. +15 % (k = 0.095). With the default grid (24 panels per transverse wave) the upwind
difference makes the waves about 5 - 9 % short and damps them downstream; Cw at Fr 0.3 changes by about 5 % from 24 to
32 panels per wave (ahead 0.5 -> 1.0 L: 2 %; width, length behind: 1 %). The cost is a dense LU of the hull and
free-surface panels (half): Fr 0.3, 1280 + 2900 panels, 1.5 s; Fr 0.2, 1280 + 12100 panels, 35 s (no OpenMP).

**The upwind difference (`fs_points <n>`, 2 - 8, default 4).** d/dl (Phi_l^2 phi_l) along the grid lines takes n points
upstream; 4 is Dawson's. Measured (fnpf-coral validation/13_kcs, "Calm water with the new meshes"):
- More points do not work: with 5 and with 6 the free-surface system has no solution GMRES finds (KCS, 6200 hull
  panels, residual 2.5 and 0.67 after 400 iterations). A higher order of this one-sided difference is unstable.
- 4 points leave short waves that grow downstream once the grid is fine. Wigley, Fr 0.3, the row next to the centre
  plane behind the stern: at 32 panels per wave the largest elevation there is 0.0196 L against 0.0072 L with 3 points,
  and the half waves are no longer regular (at 24 per wave the first three are 0.90, 0.97, 1.03 of 2 pi U^2/g, then
  irregular); with 3 points they are 0.94 - 0.98 at 24 and 0.95 - 0.99 at 32 per wave (1 - 6 % short).
- Cw of the parabolic Wigley hull (120 x 24) over 16 / 24 / 32 / 44 panels per wave moves by 1 - 7 % with 3 points
  (Fn 0.250: 1.130 / 1.143 / 1.144 / 1.140 x 1e-3; Fn 0.289: 1.263 / 1.315 / 1.327 / 1.355) and by 1 - 17 % with 4
  (1.273 / 1.215 / 1.175 / 1.335; 1.144 / 1.227 / 1.279 / 1.354). Both go to the same values.
- KCS at a fixed position (6200 hull panels), 24 / 32 / 44 per wave, Cw x 1e3: 4 points 0.094 / 0.210 / 4.70 at Fn
  0.195 and 0.643 / 0.744 / 0.836 at Fn 0.282; 3 points 0.108 / 0.104 / 0.106 and 0.818 / 0.843 / 0.883. With 3 points
  the hull mesh (6200 -> 12000 panels) changes Cw by less than 3 % at Fn 0.227 - 0.282.
So on a hull with a fine mesh use `fs_points 3`; the default stays 4 (Dawson's, and the numbers above for the Wigley
hull). The free-surface grid finer than the hull's waterline panels breaks the 4-point solution, not the 3-point one.

**Sinkage and trim.** At the fixed position Dawson's vertical force Fz and trim moment My against the waterplane,
rho g [Aw, -Sx; -Sx, Ixx] (s, theta) = (Fz, My), give an estimate (columns 14, 15). With `running_trim` the mesh is the
hull *with its freeboard* (panels above z = 0, at rest at the position given); per speed the hull is rotated about y
through the origin, raised and cut at z = 0 (`panel_mesh::below_water`: vertices within 2e-5 of the extent put on
z = 0, a cut pentagon as a quadrilateral and a triangle, what is left in the centre plane dropped) and Dawson is solved
again, until the residual (Fz + rho g V - m g, My - rho g V x_B + m g x_G), with V, x_B and the waterplane of the hull as
it floats there, moves sinkage and trim by less than `tolerance` (1e-5 L; at most `iterations`, 20). `mass` (default
rho V at rest) and `cog` (default above the centre of buoyancy) as in `seakeeping`. Columns 5 - 15 are then at the
running position, 16 - 22: the solutions taken, converged, the fixed-position estimate of sinkage and trim, R and the
waterline term at the fixed position, the wetted surface at the running position (Cw stays per S at rest).
- Wigley with wall sides above the water (unit test; 40 x 8, Fr 0.3): 4 solutions; sinkage -2.09e-3 L estimated,
  -2.17e-3 L in balance; trim 0.060 -> 0.070 deg bow up; Cw 1.600e-3 -> 1.748e-3 (+9 %); the balance left 2e-5 of Fz.
- KCS (fnpf-coral validation/13_kcs, "Running trim"; 160 x 20 + 3 freeboard rows, Fn 0.195 / 0.227 / 0.260 / 0.282):
  3 solutions per speed, 4 speeds in 5 min 51 s. Sinkage -7.33 / -10.31 / -14.02 / -16.91 mm (measured -5.99 / -9.44 /
  -13.94 / -17.02; the fixed-position estimate -7.21 / -10.11 / -13.66 / -16.54); trim -0.103 / -0.140 / -0.186 /
  -0.206 deg (measured -0.097 / -0.127 / -0.169 / -0.159; estimate -0.097 / -0.129 / -0.170 / -0.177). So the balance
  improves the sinkage at Fn 0.26 - 0.28 (within 1 %) and makes the trim worse (6 - 29 % too much bow down against
  0 - 11 %): the counter immerses as the hull sinks, and Dawson's closed waterline has no dry transom.
  Cw x 1e3: 0.106 / 0.145 / 0.220 / 0.619 fixed, 0.080 / 0.110 / 0.214 / 0.625 at the running position (C_R measured
  0.142 / 0.221 / 0.539 / 1.373).
- The cut hull against a mesh made anew at the same position (KCS, 160 x 20): Fz within 0.8 %, My 2 - 8 % lower,
  R +8 / +5 / +5 / -0.4 %. The pressure-integrated R of this hull depends on the panelling of the stern counter at that
  level (two ways of placing the stations change Cw at rest by 15 %), which is as large as the effect of the trim.
- The same with the hull mesh of `kcs_mesh2.py` (the counter as its own patch, a thin top row, 6 freeboard rows;
  2026-12-12, `solver iterative`, 4 speeds in 31 s): the trim is -0.095 / -0.130 / -0.173 / -0.191 deg (measured
  -0.097 / -0.127 / -0.169 / -0.159), within 2 % at three speeds, and with `fs_points 3` -0.093 / -0.127 / -0.173 /
  -0.176 on 220 stations (+11 % at Fn 0.282); sinkage -7.51 / -10.50 / -14.18 / -17.33 mm (+25 / +11 / +2 / +2 %).
  The double-body pressure integral, which must vanish, is -0.01 .. -0.16 N on these meshes and -3.5 .. -7.3 N on the
  old one: at three speeds the trim error above was the old mesh at the counter, not the missing transom. At the running position
  the transom's lower edge is 3 - 6 mm under still water: a dry transom at rest would take rho g/2 int z_T^2 dy of
  about 0.06 N from 5 - 20 N. A counter wetted by Dawson's own stern wave (the free-surface points under the hull
  above z = 0 given the hull's condition where the elevation exceeds its height, p = rho g (zeta - h) on it) was tried
  and not kept: the wet set flips between solutions (14 / 15 points for ever), the balance does not converge at Fn
  0.26 and 0.282, and where it does the trim is worse (-0.140 deg at Fn 0.227).
- Total resistance, Cw at the running position + 1.1 C_F (ITTC 1957), against the measured C_T (x 1e3; 220 stations,
  `fs_points 3`, 32 per wave): 3.408 / 3.371 / 3.407 / 3.963 against 3.475 / 3.467 / 3.711 / 4.501, that is -1.9 /
  -2.8 / -8.2 / -12.0 %. Cw is 0.075 / 0.124 / 0.236 / 0.835 against C_R 0.142 / 0.221 / 0.539 / 1.373: 0.44 - 0.61 of
  the measured residuary resistance. The grids move Cw by a few percent (at Fn 0.282 by 8 % from 24 to 44 per wave,
  still rising), not by the factor missing. Of the measured C_T only 3.467 is read from the case file; the others are
  C_R + 1.1 C_F with C_R as listed in validation/13_kcs.

**The linear systems of Dawson's method (`solver`).** `dense` (default): the matrix of the hull and free-surface
sources (half) and its LU, N^3 work and about 3 x 8 N^2 bytes (the matrix, the rows t . grad on the free surface, the
velocities at the hull). `iterative`: the velocity of the unit sources as hierarchical matrices (coral_panel_hmatrix; hull
at hull once per hull, the free-surface sources at the hull and all sources at the free-surface points per speed; ACA to
`aca_eps` 1e-8, `aca_eta` 3, `aca_leaf` 64), the upwind difference d/dl (Phi_l^2 .) as a sparse factor, and GMRES
(`gmres_tol` 1e-10, restart 100) with the sparse LU of the near field (the dense blocks) as the preconditioner; the
double-body flow the same way. The tolerances are tighter than the Rankine method's defaults: with 1e-6 / 1e-8 the
resistance of the Wigley hull differs from the dense LU by 1.3e-6, with 1e-8 / 1e-10 by 1e-8.
- Unit test (Wigley 30 x 6, Fr 0.3, clusters of 16): resistance, waterline term, vertical force, trim moment, sinkage
  and trim within 4.5e-9 of the dense LU; the keyword's table the same to its six digits.
- KCS, 8 threads (M-series Mac; fnpf-coral validation/13_kcs even-keel meshes; wall time and peak memory of the whole
  run, one speed; the largest difference of R, the waterline term, Fz, My, sinkage, trim from the dense LU):

  | hull x free surface (half) | N | dense LU | iterative | storage of dense | GMRES | difference |
  |---|---|---|---|---|---|---|
  | 160 x 20, Fn 0.26: 3785 + 4995 | 8780 | 2.8 s, 2.7 GB | 1.1 s, 0.97 GB | 0.11 / 0.15 | 21 | 3e-9 |
  | 220 x 24, Fn 0.26: 5988 + 4995 | 10983 | 5.2 s, 4.2 GB | 1.5 s, 1.3 GB | 0.10 / 0.13 | 22 | 1e-8 |
  | 220 x 24, Fn 0.195: 5988 + 13160 | 19148 | 18.5 s, 11.4 GB | 4.2 s, 2.5 GB | 0.07 / 0.09 | 25 | 1e-8 |
  | 220 x 24, Fn 0.26, 44 per wave: 5988 + 13899 | 19887 | 21.4 s, 12.2 GB | 4.1 s, 2.6 GB | 0.07 / 0.08 | 25 | 1e-8 |

  (storage: hull rows / free-surface rows; largest rank 42 - 52). One thread: 160 x 20 12.2 s against 2.2 s, 220 x 24
  24.9 s against 3.0 s. The gain grows with N: 2.6 times faster and 2.8 times less memory at N = 8780, 4.4 - 5.2 times
  and 4.6 times at N = 19000 - 20000.

### Shallow water and tank walls (`depth <h>`, `tank <W>`; coral 235)

`resistance ... depth <h>` puts a flat sea bed at z = -h, `tank <W>` the walls of a towing tank at y = +-W/2: every source of the hull and
of the free surface with its images (`coral_panel_images`; rows without end, the ones far away as line sources), so no flow through them. Sinkage,
trim and `running_trim` (squat) follow from the pressure as before. Michell's integral becomes Sretenskii's,
R = 2 rho g/pi int |P|^2 k/sqrt(k^2 - k0 k tanh kh) dk; not between walls (`tank` needs `method dawson` or `nonlinear`). With `tank` the free-surface grid ends at
the walls (no `fs_width`). `seakeeping ... steady_wave` and `steady_surface` take their Dawson flow over the same bed. Without the two words
nothing changes (deep-water files byte for byte). The speed must be below (g h)^(1/2). Take `fs_points 3`, see the DTC below.

- Images: no flow through bed and walls to 4e-15 of the source's, the flux out of a length of the duct is the sources' (unit test).
  100 m deep = deep water to 1.4e-7, walls 200 m apart = open water on the same grid to 1.2e-5, dense = iterative to 1e-9.
- Sinkage [mm] of Wigley hulls (L 3 m, B 0.3 m) against Tuck's (1966) slender-ship theory for shallow water:

  | draught, depth | U [m/s] (Fn_h) | Dawson | Tuck | deep water |
  |---|---|---|---|---|
  | 0.1, 0.15 m | 0.8 (0.66), 1.0 (0.82) | 3.84, 7.37 | 3.68, 7.64 | 0.81, - |
  | 0.1, 0.3 m | 0.8 (0.47), 1.0 (0.58) | 1.81, 2.93 | 1.57, 2.66 | |
  | 0.1875, 0.5 m | 1.2 (0.54), 1.6 (0.72), 1.8 (0.81), 2.0 (0.90) | 4.84, 10.3, 14.2, 24.0 | 4.17, 9.01, 13.5, 22.7 | 3.03, 6.05, -, 9.90 |
  | the same, 6 m wide tank | 1.2, 1.6, 2.0 | 5.40, 11.6, 53.9 | 4.68, 10.6, 31.9 | |

  (at 2.0 m/s in the tank the blockage is near critical, linear theory does not hold there)
- Wave resistance of a thin hull (B 0.06 m), Dawson with the waterline term over Michell / Sretenskii, free-surface panels 0.025 -> 0.008 L: in 0.5 m
  1.48 -> 1.21, 0.95 -> 1.04, 1.11 -> 1.05, 0.73 -> 0.83 at 1.4, 1.6, 1.8, 2.0 m/s; deep 1.58 -> 1.27, 0.83 -> 0.99, 1.44 -> 1.23, 0.92 -> 1.04.
- DTC container ship 1:89.11 in a 7 m wide tank (Gourlay et al. 2019, 5th MASHCON; fnpf-coral validation/38_finite_depth/squat), `running_trim`,
  100 stations, `fs_points 3`; sinkage at midship [mm, down], trim [mm/m, bow up]:

  | U, h/T | measured | walls and bed | bed only |
  |---|---|---|---|
  | 0.327 m/s, 2.0 | 0.73, -0.04 | 0.75, -0.11 | 0.65, -0.10 |
  | 0.327 m/s, 1.2 | 1.47, -0.03 | 1.41, -0.17 | 1.20, -0.16 |
  | 0.872 m/s, 2.0 (mean in the waves of test CW3) | 7.05, -0.60 | 6.25, -1.06 | 5.26, -1.02 |

  The walls (blockage 4 and 7 %) make 15 - 19 % of the sinkage. The bow goes down too much by 0.07 - 0.46 mm/m: the pressure recovers fully at the
  stern of a potential flow, in the experiment not (likely, not checked). Third row: the experiment has the mean second-order force of the waves too.
  At 0.327 m/s the transverse wave is 0.07 m long on a 4 m ship: 1 and 2 panels per wave give the same sinkage to 1 %, the double-body flow does it.
  With the default `fs_points 4` the 0.872 m/s case does not converge (trim -0.04, 0.80, 1.39 mm/m on 8, 12, 16 panels per wave);
  with 3 points it does (sinkage 5.96, 5.99, 5.99, 6.02 mm, trim -0.82, -0.89, -0.91, -0.92 on 8 - 24, fixed position).

Two ways to the nonlinear free surface, both after Raven, share `depth` and `tank`: `nonlinear <n>` goes on from Dawson's solution (same grid, sources
1.5 panels up; also the base flow of the seakeeping, `steady_nonlinear`), `method nonlinear` (`coral_panel_nonlinear`) starts anew on its own grid and is also
free to sink and trim. Their columns in the output file follow each other. `nl_iterations`, `nl_tolerance`, `fs_raise` belong to the second,
`nl_raise`, `nl_tol` to the first, `nl_relax` to both.

Not yet: transom sterns in Dawson's method (its free-surface grid assumes a waterline closing at bow and stern; `method nonlinear` has them), the wave-cut
analysis.

## Forward speed in waves: motions and added resistance

```
seakeeping <name> panel <mesh | wigley ...> (froude ... | speeds ...) (wavelengths <min/L> <max/L> <n> | frequencies ...)
           [heading <deg>] [mass <m>] [cog <x y z>] [ref <x y z> | ref cog] (gyration <kxx kyy kzz> | inertia ...) [free <modes>]
           [m_range <r>] [m_panel <c>] [lid]
           [method <encounter | rankine>] [save <file>] [database <file> [drift <far | near | uniform>] [hull_waves <file> <x y z> <R>]...]
           [roll_linear <B44>] [roll_ikeda [roll_stations <n>] [roll_og <OG>] [roll_bilge_keel <b> <x0> <x1>] [roll_nu <nu>]
            (roll_amplitude <deg> | roll_wave_amplitude <a>)]   with ship2: [roll_linear2 <B44>] [roll_og2 <OG>] [roll_bilge_keel2 <b> <x0> <x1>]
  rankine: [depth <h>] [tank <W>] [neumann_kelvin] [uniform_fade <x0> <x1>] ... [fade_potential] [frequency_threads <n>] [waterline <file>]
           [pair <d> [whole]] [ship2 <mesh> [scale <s>] at <x> <y> <z> gyration2 <kxx> <kyy> <kzz> [mass2 <m>] [cog2 <x> <y> <z>]] [control <c> [control_depth <f>]] [hull_pressure <prefix>] [equations <file>] [steady_restoring] [hull_flux] [restoring_add <C33> <C35> <C53> <C55>] [near_fade <x0> <x1>]... [hull_lift <b | auto> [x_p]] [radiation <auto|upwind|damping>] [damping_tau <t>] [beach_width <w>] [beach_strength <s>]
           [fs_up <a>] [fs_down <b>] [fs_width <w>] [fs_wave <f>] [fs_per_wave <n>] [fs_dx_max <d>] [fs_growth <q>] [fs_points <n>] [near_body] [wl_min_nh <v>] [wl_max_kz <v>] [kochin_strip [all]] [fs_dawson] [no_fs_phizz] [fs_cross]
           [solver <dense | iterative>] [aca_eps <e>] [aca_eta <h>] [aca_leaf <n>] [gmres_tol <t>] [gmres_restart <m>]
           [gmres_maxit <n>] [precond_block <n>] [precond_overlap <grid steps>]
```

`panel_solver::seakeeping` (coral_panel_forward.cpp), one body, deep water, the ship advancing along +x. The radiation
and diffraction problems are solved at the encounter frequency w_e = w0 - k0 U cos(beta) with the zero-speed Green
function (the encounter-frequency approximation); the incident wave has the wave number k0 = w0^2/g; the body condition
of the motions carries the m-terms of the uniform stream (m5 = U n_z, m6 = -U n_y, so phi_m5 = U phi_3, phi_m6 = -U phi_2,
no extra solve); the pressure -rho (d/dt - U d/dx) phi is integrated with Tuck's theorem, which gives exactly the
Salvesen-Tuck-Faltinsen speed terms (unit test). The added resistance follows Maruo's far-field formula in Kashiwagi's
form (JSR 57(4), 2013, eq. 16): R = rho/(8 pi) [-int_-inf^k1 + int_k2^k3 + int_k4^inf] sum_(+-) |H(m)|^2 kappa (m - k0 cos beta)
/sqrt(kappa^2 - m^2) dm, kappa = (w_e + m U)^2/g, with H the integral of the source strength times exp(kappa z - i m x -+ i n y),
each panel integrated exactly; the end-point singularities removed by substitution, the open ranges to m_range times
max(g/U^2, k0). At zero speed it is the far-field drift of the zero-speed solver (unit test, 1e-3). Green's identity form of
H does not converge in m without the waterline integral of the forward-speed Kochin function; the sources' does.

Wigley III (Journee 1992; fnpf-coral validation 09, 90 x 18 panels with lid, heave and pitch free): restrained heave force
and pitch moment within 0 - 10 % for lambda/L >= 1 (pitch up to 25 % high at Fn 0.4); motions at the right level away from
resonance, the peaks 20 - 30 % high and at shorter waves (heave Fn 0.3: 1.68 at lambda/L 1.1 against 1.35 - 1.38 at
1.1 - 1.25); the speed coupling (A35, B35, A53, B53) and B55's growth with speed are 2 - 3 times the forced oscillation's
(the uniform-stream m-terms); Raw'' peak 11 / 17 / 22 at Fn 0.2 / 0.3 / 0.4 against 19 - 22 / 18 - 23 / 15 - 22 measured,
shifted to shorter waves with the motion peaks. 16 wave lengths, 3 speeds, 2 x 1700 panels: 3 min.

Not yet: following waves (w_e <= 0), finite depth, several bodies; the time-domain use of the forward-speed
coefficients. The Rankine method below has the double-body m-terms and the forward-speed free-surface condition, and
finite depth (`depth <h>`).

### Rankine panel method (`method rankine`)

`rankine_seakeeping` (coral_panel_rankine.cpp): Rankine sources on the half hull (y > 0) and on Dawson's free-surface
grid with the images about y = 0 of parity +1 (modes 1, 3, 5) and -1 (2, 4, 6; oblique waves only), the grid made per
frequency (its panels from the shortest wave, Kashiwagi's k1-wave behind the ship). The unsteady potential is linearised
about the double-body flow W: on z = 0, -w^2 phi - 2 i w W.grad phi + W.grad(W.grad phi) + div_h W (-i w + W.grad) phi + g phi_z = 0
(the div_h W term: `fs_phizz` below, `no_fs_phizz` without it) with the outer
derivative by an upwind difference of `fs_points` (3) points along the grid lines (the radiation condition; tau = U w_e/g > 1/4, no
waves ahead), the incident wave forcing it by the difference of the conditions about W and about -U e_x; the body
condition with the m-terms of W, dW/dn from surface derivatives (W.n = 0 and curl W = 0 on the hull give
dW/dn = -(div_S W) n - sum_a (W.dn/dt_a) t_a, the tangential derivatives by least squares over the neighbouring panels,
the curvature not across sharp edges); the forces by integrating p1 = -rho (-i w + W.grad) phi with grad phi on the hull
(`direct_pressure`; Ogilvie and Tuck's theorem as the alternative). Both choices matter for full hulls: the one-sided
difference of W off the hull (at c + n size/4, as before) has a 47 % rms error of dW/dn on a sphere on any mesh (the
surface derivatives 7, 2.3, 1.4 % on 16, 32, 48 panels around) and gives a hemisphere pitching about its centre, which
does not disturb the flow, B_inf35 = -B_inf53 = 0.33 U A33/R instead of 0; Tuck's theorem needs those second
derivatives to be resolved, which on KCS (aft run, stern counter) they are not: B55 30 % low on 60 x 12 and 100 x 16
panels alike, the pitch RAO 19 - 28 % above the experiment (5 - 14 % with both changes, validation 13). On the smooth
Wigley III the direct pressure approaches Tuck's theorem slowly with the mesh (B_inf35 74, 78, 80 on 30 x 6, 60 x 12,
120 x 24 panels against 85) and the motions are the same within a few per cent. Maruo as above, the Kochin function by Green's identity with the Neumann-Kelvin
condition: H = int_SH (phi_n - phi d/dn) E dS - 1/g oint [2 i w U phi + i m U^2 phi + U^2 phi_x] E n_x/|n_h| dl
- 1/g int_SF q E dS, q = (L_U - L_W)[phi] the difference of the free-surface operators (nonzero near the hull only); the
waterline term integrated exactly along each edge (point values alias at large m and diverge). Not included: the steady
wave, the waterline integrals of the forces (Tuck's theorem only), the m-terms in the restoring, the double-body second derivatives in the
free-surface condition (only along the grid lines), transom sterns.

Wigley III (validation 09): see its README for the tables; at Fn 0.3 the motions at lambda/L 1 and 1.5 within 5 % of the
experiment and Raw'' 21 at the peak (21.7 measured), where the encounter-frequency method misses the peak; about 4 s per
frequency on 60 x 12 hull panels (one parity).

Near-field added resistance (`raw_near`, columns 25-30 of the .dat): the pressure integrated on the mean hull, the
waterline strip with the relative elevation, |grad phi|^2, the motion through grad p1 and the rotation of the first-order
force (coral_panel_rankine.h has the formula). The free-surface grid has nodes at the stem and the stern (the hull's
length a whole number of cells), else the panel across the stem changes from one frequency to the next and the near
field with it (KCS: 50 % between lambda/L 1.32 and 1.33). At speed the waterline edges of panels with |n_h| < `wl_min_nh`
(default 0.7, 0.5 until coral 186: a stern counter meeting z = 0 at under 45 degrees) are left out of the strip: KCS's counter meets z = 0 at
about 8 degrees, and its strip went -2, -3.5, -16, -10 in sigma with 8, 12, 16, 24 free-surface panels per wave while
the rest stayed within 5 %. At zero speed all edges count (the near field equals the far field only with them).
On KCS (Fn 0.26, validation 13) only the uniform stream (`neumann_kelvin`) gives a usable near field: converged on
100 x 16 panels (140 x 20 within 5 % at the peak) and 5 - 25 % below the experiment (sigma 8.7, 7.9, 4.4 against 11.1, 8.6,
5.7 at lambda/L 1.15, 1.33, 1.5); with the double-body flow it is negative and grows with the mesh (the steady flow's
second-derivative terms that are left out do not balance at the bulb's stagnation point and the stern counter). The
motions are better with the double-body flow (Wigley III heave at Fn 0.3 and 0.4: the uniform stream 25 - 45 % high at
the peaks), so for a full hull with a bulb and a stern counter: motions with the double-body flow, the added resistance
with the uniform stream.

**The double-body flow faded to the uniform stream at the ends (`uniform_fade <x0> <x1>`, may repeat).** The steady flow
becomes W = -U e_x + s(x) (W_db + U e_x), s a smooth step from 0 at x0 to 1 at x1 (x0 < x1 fades toward the stern,
x0 > x1 toward the bow; several steps multiply), the same W in the m-terms (s m_db; the gradient of s left out), the
hull pressure, the free-surface condition and the near field. An empirical regularisation, not a consistent base flow:
W is neither tangent to the hull nor irrotational where 0 < s < 1. Unit test (Wigley III, Fn 0.3): steps beyond both
ends give the double body and a step ahead of the bow the uniform stream, both to round-off; over the stern quarter
A, B, X, xi and the near field lie between the two.
KCS, Fn 0.26, 220 x 24, width 1 L (fnpf-coral validation/13_kcs, "part 4"), the uniform stream aft of -3.4 m and ahead of
3.4 m, the double body between -2.8 and 2.8 m (L 7.28 m; `uniform_fade -3.4 -2.8 uniform_fade 3.4 2.8`), against the
experiment at lambda/L 1.15 / 1.33 / 1.5 / 2.0 (mean of 8 and 12 panels per wave):

| | heave | pitch | sigma_aw (near field) |
|---|---|---|---|
| experiment | 0.950 / 1.107 / 1.00 / 0.94 | 0.693 / 0.971 / 1.05 / 1.05 | 11.05 / 8.62 / 5.70 / 1.90 |
| double body | 1.064 / 1.329 / 1.244 / 1.054 | 0.808 / 1.161 / 1.344 / 1.367 | -105 / -154 / -184 / -142 |
| uniform stream | 1.207 / 1.398 / 1.228 / 1.015 | 0.783 / 1.100 / 1.174 / 1.104 | 9.3 / 7.8 / 4.5 / 1.6 |
| faded at both ends | 1.015 / 1.174 / 1.106 / 1.004 | 0.701 / 0.933 / 1.016 / 1.016 | 10.3 / 8.8 / 6.2 / 2.3 |

So one run gives motions and added resistance: heave +6 .. +11 % (double body +12 .. +24, uniform +8 .. +27), pitch
-4 .. +1 % (+17 .. +30, +5 .. +13), sigma -7 .. +22 % (the uniform stream -10 .. -19 %). Over 8 - 24 panels per wave the
pitch varies by +-3.4 % at lambda/L 1.2 and +-1.1 % at 1.5 (double body +-4.5, +-7.1; uniform +-1.6, +-0.5), sigma by
+-6 and +-12 %. The 160 x 20 hull: heave and pitch within 2 %, sigma 7 - 10 % lower. The steps 0.2 m further in or out:
heave +-3 %, pitch +-2 - 5 %, sigma +-10 %. One end alone does not do it: faded at the stern only, the pitch is right
(1.04 at lambda/L 1.5) and the near field turns positive but stays at half (5.8 at 1.2, 0.3 at 1.5) and the pitch
varies by +-8 %; faded at the bow only, the near field stays at -122 and the pitch at the double body's. So the negative
near field of the double body comes from the stern counter, not from the bulb as written above; the bulb and stem
account for the heave and the rest of the scatter. Other cases (2026-12-12): KCS at Fn 0.20, Fn 0.33 and at 150 degrees (no experiment): the near field positive
everywhere (double body -40 .. -380), 10 - 45 % above the uniform stream's and within +-2 - 8 % over 8, 12, 16 panels
per wave; the pitch within +-1 % over the grids at Fn 0.20 and at 150 degrees (at Fn 0.33 all three base flows vary by
+-4 - 9 %). Wigley III, Fn 0.2 - 0.4, the steps at the same share of the length (validation 09, `fade/`): the motions
stay the double body's (rms from the experiment: heave 6 % against 7 %, pitch 21 % against 19 %; the uniform stream 21
and 18 %), the near field within 12 % of it; the far field (Maruo) falls 15 - 25 % at the peaks, so with `uniform_fade`
take the near field (`drift near` for a database).

**The fade as a potential flow (`fade_potential`, with `uniform_fade`; 2026-12-12).** The same s(x), now in the hull
condition of the steady flow: W = -U e_x + U grad Phi with dPhi/dn = s n_x. W is then one potential flow (irrotational)
for the m-terms, the hull pressure, the free surface and the near field, tangent to the hull where s = 1, with
W . n = -(1 - s) U n_x elsewhere (the uniform stream's condition at s = 0); in the m-terms t . dW/dn = d(W . n)/dt -
W . dn/dt, grad (W . n) = n_x s' e_x - (1 - s) grad n_x. Unit test (Wigley III, Fn 0.3, 30 x 6): steps beyond both ends
= double body 5e-15, ahead of the bow = uniform stream 1e-14, W . n + (1 - s) n_x on the hull 3e-16 (largest W . n
0.22 U), the result 1.7 % from `uniform_fade` alone over the stern quarter.
KCS on the mesh of `kcs_mesh2.py` (validation/13_kcs, part 5; Fn 0.26, 220 x 30, mean of 8, 12, 16 per wave; lambda/L
1.15 / 1.33 / 1.5 / 2.0; deviation from the experiment, half the range over the grids):

| | heave | pitch | sigma_aw (near field) |
|---|---|---|---|
| double body | +14 / +21 / +25 / +13 % (±1 - 2) | +12 / +18 / +23 / +26 % (±4 - 9) | +12 / +65 / +68 / +77 % (±4 - 27) |
| uniform stream | +29 / +26 / +23 / +8 % (±0.2 - 0.8) | +13 / +13 / +11 / +5 % (±1 - 2) | -18 / -19 / -32 / -45 % (±2 - 10) |
| `uniform_fade` | +8 / +6 / +10 / +6 % (±0.1 - 1) | +3 / -4 / -4 / -4 % (±1 - 4) | -8 / -5 / -7 / -7 % (±4 - 10) |
| with `fade_potential` | +9 / +7 / +11 / +7 % (±0 - 1) | +3 / -6 / -7 / -4 % (±0.2 - 4) | -8 / -5 / -5 / 0 % (±3 - 7) |

The motions are the same within 1 - 3 %, so the result of the fade does not rest on its W being rotational. The near
field of `fade_potential` depends more on the hull mesh: on 160 x 24 it is 9.0 / 6.9 / 4.5 / 1.4 (-19 … -24 %) against
10.1 / 8.2 / 5.4 / 1.9 on 220 x 30, `uniform_fade` alone 9.7 / 7.7 / 5.3 / 1.8 against 10.1 / 8.2 / 5.3 / 1.8. Wigley
III (validation 09, `fade/w3_p2`): within 1 % of `uniform_fade` in heave, pitch, near and far field; the far field's
fall (20.8 against 24.1 at the Fn 0.3 peak) stays. Neither removes the choice of the steps: the double body without a
fade stays unusable on KCS on the clean mesh too (near field 12.4 on 220 x 30, 22.5 on 160 x 24).

**The hull mesh at the water line and at a shallow stern (2026-12-12, validation/13_kcs part 5).** (1) The top row of
hull panels must be thin: KCS 220 x 24 with uniform instead of cosine levels in z (14 mm instead of 1.5 mm at
midship), uniform stream, lambda/L 1.2: pitch 0.862, 0.423 with 12, 16 free-surface panels per wave instead of 0.897,
0.904. (2) On KCS's counter (0.3 m wide, 0 - 50 mm deep) one set of levels per station from the lowest point to z = 0
gives twisted panels where the propeller boss ends and normals that change sign along the plate; the m-terms of the
double body there reach 1356 U/m, and the -100 … -380 in sigma of the near field and 12 % of the pitch came from them
(with the counter as a patch of its own: near field +12, largest m-term 131 U/m on the aft counter).

**Grid series with `fade_potential` (2026-12-12; fnpf-coral validation/13_kcs and 09_wigley_seakeeping, "task 4").**
Wigley III (60 x 12, 90 x 18, 120 x 24 with 8, 12, 16 free-surface panels per wave; Fn 0.2, 0.3, 0.4): heave, pitch
and both added resistances agree within 1 - 3 % over the grids; rms deviation from Journee's measurements: heave 5 / 5
/ 9 %, pitch 9 / 12 / 35 %, near-field R_aw 37 / 24 / 80 %. KCS, Fn 0.26, head waves, 14 grids (100 - 320 stations, 8 - 20
per wave): with 220 or 320 stations no grid fails; heave spreads by up to 2 % (7 - 11 % above Simonsen's measurement),
pitch by 0.4 - 8.5 % (mean within 2 - 6 %), sigma by 15 - 20 % (mean 6 - 12 % low). With 100 and 160 stations single
grids fail at 14 - 16 per wave (160/16, lambda/L 1.5: pitch 0.556 for 0.98, sigma 40 for 5), and not by the ratio of
the free-surface dx to the waterline panel: use 220 stations or more on this hull. Between 160 and 220 stations the
motions agree within 1 - 6 % at Fn 0.20 - 0.40 and headings 180 - 60 deg, sigma only within 10 - 55 %. Following and
quartering seas (0, 30 deg at Fn 0.26): the free-surface grid grows to 51 000 half panels (9 400 in head waves), 8 - 12
min and up to 15 GB per wavelength: run them one at a time.

**Threads of the Rankine method (`frequency_threads <n>`, default 1; 2026-12-13).** Three loops were serial and took
half of the time: the exponential integrals of the far field (Maruo: one per panel, image and point of the integral),
the gradient at the two offset points of each hull panel for the near field (2 nH (nH + nF) influences, not in the
hierarchical matrices), and the frequencies themselves. The first two now run over the panels on all threads; with
`frequency_threads n` that many frequencies are solved at once and the loops inside each share the threads left
(OpenMP threads / n, nested). The memory is that of n frequencies together. Measured on 8 threads (KCS, Fn 0.26,
fnpf-coral validation/13_kcs/task5; coral 174 -> now with 1 / 4 / 8 frequencies at once):
- 8 wavelengths in head waves, 6200 hull + 4100 - 12000 free-surface panels: 186 s -> 91 / 65 / 56 s (2.0 / 2.9 / 3.3
  times); largest memory 5.0 -> 5.0 / 8.7 / 17.2 GB. The table of results is the same to the last digit in all runs.
- a database, 8 encounter frequencies x 3 headings, 3626 hull panels: 314 s -> 140 / 84 / 66 s (2.2 / 3.7 / 4.7 times);
  2.6 -> 2.6 / 5.5 / 9.5 GB. The frequency-domain table is the same to the last digit; the database file differs in its
  last digits (relative 2 - 7e-11), as two runs of coral 174 do among themselves (the threaded sums of the
  hierarchical matrices in the infinite-frequency limit).
- What is left per frequency (1 at a time, 91 s): the hierarchical matrices and the sparse LU of the preconditioner
  28 s, GMRES 28 s, the influence 9 s; the sparse LU is serial (Eigen).
Following and quartering seas need up to 15 GB per frequency: keep `frequency_threads` at 1 or 2 there.

**Hull lift as a linear damping (`hull_lift <b> [x_p]` | `hull_lift auto [x_p]`, default off; 2026-12-13).** A test of a
hypothesis, not a model to rely on. The panel model has no wake and no Kutta condition; this adds the lift force -b w at
x_p (from the reference point, default 0) with w = z' - x_p theta' + U theta to heave and pitch of the equation of
motion: Z33 += -i we b, Z35 += b (i we x_p + U), Z53 += i we x_p b, Z55 += -x_p b (i we x_p + U). `auto`: the hull as a
wing of low aspect ratio, b = rho pi U B^2/4 (B from the mesh). A, B, X of the output are without it; it is not written
into a database (fails with `database`). Unit test: the motions satisfy the 2 x 2 equation with these terms within
4.0e-16. Measured (fnpf-coral validation/13_kcs/task8_lift, head waves, x_p = 0): KCS Fn 0.26 with kyy 0.25 L, heave at
lambda/L 1.25 / 1.5: 1.333 / 1.293 -> 1.033 / 1.094 (measured 0.93 / 0.87), pitch within 6 %; the same lift on
Simonsen's model (kyy 0.2226 L) puts heave 15 % below the measurement at lambda/L 1.15 and 1.33 (from +9 / +7 %), and
on Wigley III at Fn 0.3 it takes 25 % off a heave that was right at lambda/L 1.0. At x_p = +L/4 heave and pitch lose
23 - 47 %; at -L/4 almost nothing changes. Not confirmed: keep it off.

**The steady pressure's restoring (`steady_restoring`, default off; 2026-12-14).** The linearisation about the
double-body flow W leaves a steady pressure p_s = -rho (|W|^2 - U^2)/2 on the hull. A hull point displaced by a_k in
mode k moves through its gradient, the normals turn, and the vertical motion wets a strip at the water line where p_s is
not zero: C_jk = int (a_k . grad p_s) N_j dS + int p_s dN_j/dxi_k dS - oint p_s N_j a_k,z dl/|n_h| (N the generalised
normal about the reference point; grad p_s along the hull by the surface derivatives of the m-terms, across it from
n . grad (|W|^2/2) = W . (n . grad) W; the strip not under a flat counter, `wl_min_nh`). This was the term listed as "the
m-terms in the restoring"; the unsteady wave's share of the strip is still left out. `rankine_seakeeping::steady_restoring`,
added to the restoring of the motions and to C_speed of the database; zero for the uniform stream.
Unit test (hemisphere, R 1 m, U 1 m/s): C33 2867 N/m on 48 x 16 panels against 2898 from the analytic flow about the
sphere (2823 and 2884 on 24 x 8 and 96 x 32); a turn about the centre leaves body and flow as they are, so its force
must vanish: C15 -162, -43, -11 N on the three meshes (0.04 rho U^2 R^2 on the test's).
Measured on the RIOS bulk carrier (Fn 0.18, 160 stations, fnpf-coral validation/22_rios_bulker; forced-motion tests and
motions of Suzuki et al. 2024). The term is +268 N/m in C33 (3 %), -50 N in C35 and C53, +222 N m in C55 (7 %) with
the unfaded double-body flow, where C_speed of the m-terms alone is -238, 76, 76, -288: together 30 N/m and -67 N m,
against -60 and -44 from Dawson's steady flow differenced over five positions. Heave (at the cog) and pitch against the
measured ones at lambda/L 1.0 / 1.25 / 1.5 / 2.0:

| base flow | heave [%] | pitch [%] |
|---|---|---|
| double-body, faded at both ends (`uniform_fade`, `fade_potential`) | -8 / +8 / +32 / +13 | -16 / -18 / +10 / +7 |
| the same with `steady_restoring` | -4 / +9 / +25 / +10 | -15 / -17 / +6 / +2 |
| double-body, no fades | -19 / +4 / +33 / +15 | -21 / -14 / +18 / +20 |
| double-body, no fades, `steady_restoring` | -9 / +4 / +6 / +2 | -13 / -6 / +6 / +5 |

On 100 / 160 / 220 stations C33 with the term is 8439 / 8450 / 8467 N/m and C55 3255 / 3268 / 3287 N m (the mesh's
hydrostatics in it; the term grows slowly with the mesh, the gradient of |W|^2 near the stagnation points), heave
and pitch at lambda/L 1.0 and 1.5 within 2.5 % and 4 %.
The fades also leave a damping in the limit of high frequency that Timman and Newman's symmetry forbids (B_inf33 -12,
B_inf55 -13 against -0.3 and -0.7 without them, -24 and -23 with the uniform stream). KCS (Fn 0.26, 220 stations, fnpf-coral
validation/13_kcs/task10_steady): with the fades the term takes the heave at lambda/L 1.5 from +49 to +31 % (IIHR) and
from +11 to -2 % (Simonsen) with the pitch within 11 %, but the near-field added resistance falls to 14 - 24 % below
Simonsen's; without the fades the pitch is 3 - 9 % high against Simonsen and 10 - 28 % against IIHR. The unfaded
flow's motions do not depend on the mesh there (160 / 220 / 320 stations: heave 0.984 / 0.990 / 0.967, pitch 1.018 /
1.020 / 1.026 at lambda/L 1.33), but its near-field added resistance does (sigma 19 / 8 / -1; the parts of the unsteady
velocity's square and of the motion through the pressure's gradient grow with the mesh at the sharp bow, -35 / -37 /
-65 and 39 / 29 / 50, against -2 and -3 with the fades): on a hull with sharp ends keep `uniform_fade` for the added
resistance. Off by default. No cost (one pass over the hull panels).

**The momentum the base flow carries through the hull (`hull_flux`, default off; 2026-12-14).** Where the base flow
crosses the hull (W . n not zero: the uniform stream of `neumann_kelvin`, the double-body flow faded by `uniform_fade`)
it carries the unsteady momentum rho grad phi through the surface. The direct pressure integral does not know of it
and then breaks Timman and Newman's symmetry: a damping B_inf33, B_inf55 in the limit of high frequency and
B_inf35 not -B_inf53. For any W with div W = 0, int N_j (W . grad phi) dS = int (W . n)(a_j . grad phi) dS
- int m_j phi dS + waterline (a_j the displacement of a hull point in rigid mode j); `hull_flux` takes the first term
off the force, F_j -= rho int (W . n)(a_j . grad phi) dS, in the radiation and diffraction forces and in B_inf and
C_speed. This is Tuck's theorem without the second derivatives of the steady flow (which are not resolved on a full
hull). Rigid modes only; nothing changes where W . n = 0 (the unfaded double body: 2e-16).
Unit test (a Wigley hull with the beam growing 0.5 to 1.5 times from stern to bow, 30 x 6 panels, U 1 m/s):
|B_inf35 + B_inf53|/B_inf35 0.598 -> 0.065 with the uniform stream and 0.139 -> 0.078 with the faded flow; |B_inf55|
2.72 -> 0.37 and 1.87 -> 0.09 (on 60 x 12 panels 0.030 and 0.037; 0.18 and 0.11).
RIOS bulk carrier (Fn 0.18, 160 stations, fnpf-coral validation/22_rios_bulker): B_inf33 / B_inf55 -11.8 / -13.3 ->
-1.9 / -2.5 with the fades, -23.8 / -23.4 -> -2.9 / -3.2 with the uniform stream (-0.3 / -0.7 without fades);
B_inf35, B_inf53 119.8, -117.6 -> 117.2, -123.8. Against the forced-motion tests (load cells) at lambda/L 1.0 / 1.25 /
1.5, faded flow: B55/(rho V L^2 we) 0.0255 / 0.0324 / 0.0369 -> 0.0296 / 0.0373 / 0.0426 (measured 0.0290 / 0.0375 /
0.0446: from 12 - 17 % low to within 5 %); B33 0.421 / 0.601 / 0.764 -> 0.444 / 0.627 / 0.794 (measured 0.401 / 0.622 /
0.816); A33, A55 1 - 2 % smaller; A35 and A53 0.002 - 0.004 more negative (away from the measured ones). Motions:
heave at lambda/L 1.25 / 1.5 from +8 / +32 % to -3 / +23 %, but the pitch at 1.0 / 1.25 from -16 / -18 % to -20 / -25 %.
KCS (Fn 0.26, 220 stations, validation/13_kcs/task10_steady): heave and pitch 0 - 4 % smaller, the near-field added
resistance 1 - 7 % smaller. The damping is the measured one with it, the motions are not better for it (the pitch
is low for another reason): off by default. No cost.

**The near-field added resistance under a stern counter (`wl_min_nh`, `wl_max_kz <v>`; 2026-12-14).** In the thin
wedge of water between an overhanging counter and the free surface the linear solution's unsteady velocity is singular.
On the RIOS bulk carrier (Fn 0.18, 160 stations, faded flow; fnpf-coral validation/22_rios_bulker, where the added
resistance is measured) it is 300 - 500 per unit amplitude on the counter's panels within 5 mm of the surface at
lambda/L 0.5, against 15 at the bow; the potential itself, the linear forces and the motions are not touched. Two
terms of the near field take it up:
- the waterline strip: the counter's edges with |n_h| 0.5 - 0.7 give -18 / -4.9 / -5.9 in sigma at lambda/L 0.5 / 0.8 /
  1.0 and make it negative (-11.0 / -1.9 / 1.3; measured 2.1 / 2.6 / 6.6). `wl_min_nh 0.7` leaves them out: 7.0 / 3.0 /
  7.2, and 6.0 / 3.7 at 1.25 / 1.5 as before (measured 8.8 / 3.5);
- the square of the velocity on those panels, +5.7 at lambda/L 0.5. New: `wl_max_kz <v>` leaves the term out on the
  panels of an overhang (|n_h| < wl_min_nh, facing down) within k0 |z| < v of the free surface. With 0.03: sigma 1.4 /
  2.0 / 4.3 / 3.5 at lambda/L 0.5 / 0.8 / 1.0 / 1.5 (0.01: 2.6 / 2.1 / 4.8; 0.1: 1.3 / 1.9 / 4.1 / 3.2). The agreement
  at lambda/L 0.8 - 1.0 without it (3.0 / 7.2) rests on the same singular panels (+1.1 / +2.9); without them the
  added resistance is 25 - 35 % low in short waves, as the diffraction force and the relative motion at the bow are.
KCS (Fn 0.26, validation/13_kcs/task10_steady, Simonsen's model at lambda/L 1.15 / 1.33): `wl_min_nh 0.7` changes
nothing (10.04 / 8.24); `wl_max_kz 0.03` takes 0.5 / 0.4 off (9.51 / 7.85) and 0.1 0.9 / 0.8, the same on 160, 220 and
320 stations (no sign there that the counter's part is a fault of the mesh). The mesh scatter of sigma on KCS is in
another term, the motion through the pressure's gradient: -4.6 / -3.5 / -4.4 on 160 / 220 / 320 stations at lambda/L 1.33,
sigma 7.07 / 8.24 / 7.48 against the measured 8.62: the 220 stations used so far flatter it by 10 %.
**`wl_min_nh` is 0.7 by default from coral 186** (0.5 before; `wl_max_kz` stays 0: all panels). Measured with the new
default: KCS, 220 stations, faded flow, both models, lambda/L 0.5 - 2.0, with and without `steady_restoring` (18 runs):
heave, pitch and sigma the same to the three digits printed. RIOS: sigma of the base setting -11.0 / 1.3 / 6.0 ->
7.0 / 7.2 / 6.0 at lambda/L 0.5 / 1.0 / 1.25; with the unfaded flow and `steady_restoring` (whose waterline strip uses
the same threshold) heave and pitch change by 0.002 and 0.007 at most (pitch 1.231 -> 1.238 at lambda/L 1.5), the
effective A35, A53 by 0.001, sigma 12.1 -> 13.6 at lambda/L 1.0 and by 0.05 at 1.25 - 2.0. For a hull whose counter
meets the water at a small angle (RIOS) add `wl_max_kz 0.03`. Unit test: on a Wigley hull with every panel declared an overhang
the velocity's square is -81.3, -38.7 with the upper half of the draught left out and 0 with all of it, the other
parts unchanged.

**Viscous roll damping in the motions (`roll_linear`, `roll_ikeda`; 2026-12-18; both methods).** With roll free
(`free ... 4 ...`) B44 [N m s] is added to the roll row of the motions' equation as -i we B44 (not to the database's B,
so not in a time-domain run, which has `roll_damping`): `roll_linear` a constant, `roll_ikeda` Ikeda's component
method (hydro/README.md, "Roll damping": friction, eddy, lift, bilge keels; no wave part, the panel method has it) on
`roll_stations` sections of the seakeeping mesh (40), at the encounter frequency and the speed, OG = -cog z unless
`roll_og`. Ikeda's coefficient grows with the roll amplitude: at `roll_amplitude <deg>` it is taken at that amplitude;
with `roll_wave_amplitude <a>` at the amplitude of the roll the solve gives in waves of amplitude a (equivalent
linearization; |xi4(B44(phi))| a - phi falls with phi, bisection to 1e-12, about 40 solves of the free modes'
equation per frequency, no cost beside the panel solve). The coefficient used and the roll's phase are the last two
columns of the save file (`B44_visc arg_xi4`). `seakeeping_options::roll_b44`, `solve_motions`
(coral_panel_forward.cpp).
Unit test (`test_seakeeping_roll_damping` in coral_panel_test; Wigley hull, Fn 0.2, heading 135 deg, heave, roll,
pitch free, encounter method): B44 = 0 the undamped solve exactly; the roll for B44 = 3 b from those for 0 and b by
Sherman-Morrison (-i we B44 on the roll row) to 5e-17; at the roll peak |xi4| 17.07 -> 11.57 -> 5.26 rad/m for B44 0,
b, 3 b; Ikeda at the computed roll: the coefficient used is Ikeda's at |xi4| a to 6e-14, waves of 2 / 4 cm: roll
16.7 / 32.9 deg, B44 0.432 / 0.464 N m s; head waves unchanged. KCS against the roll of the IIHR model in oblique waves:
fnpf-coral validation/13_kcs/task14_roll.

**The reference point of the modes (`ref <x y z>`, `ref cog`; 2026-12-19; both methods).** The six rigid modes, and with
them xi, A, B, X, C and M of the save file, the `equations` file and the database (`ref` of its body, which the time
domain takes), are about this point (global; default the origin, for the KCS meshes of validation 13 on the waterline amidships). A mode left
out of `free` is held at the reference point: a model on a gimbal at its centre of gravity, sway held there and roll
about it, is `free 3 4 5 ref cog`; about the waterline the same `free` holds sway at the waterline, 0.11 m (0.015 L) below the cog
of the KCS model, and the roll is that of another restraint. With all six modes free the motions do not depend on the
point. Encounter method: any point (`panel_options::ref`, used by the hydrostatics, the normals and the mass matrix since
the zero-speed solver). Rankine (`rankine_options::ref`, used by `pair` before): on the centre plane, ref y = 0 (pair: the
centre plane of ship A), the modes are split by their parity about y = 0; off it refused. Unit test
(`test_seakeeping_reference_point` in coral_panel_test; Wigley hull, Fn 0.2, heading 135 deg, lambda/L 1.2, all six free,
the reference point at (0.4, 0.05, -0.06) against the origin): the motions about it are those about the origin moved
there (rotations equal, translations + theta x d) to 5e-15 (encounter) and 3e-14 (Rankine, at (0.4, 0, -0.06)); A, B
and X transform with T = [I [d]x; 0 I] to 7e-16 / 5e-16 / 7e-16 and 9e-15 / 5e-14 / 8e-16; the added resistance stays
to 1e-15 / 8e-14 (Rankine far and near field); sway 0.422 -> 0.288 m/m; Rankine off the centre plane refused.
KCS against the IIHR model on its gimbal (Fn 0.26, lambda/L 1.0, beam waves, `free 3 4 5`): roll 0.818 kA about the
waterline, 0.235 with `ref cog`, measured 0.17 (fnpf-coral validation/13_kcs/task14_roll).

**A restoring given from outside (`restoring_add <C33> <C35> <C53> <C55>`; 2026-12-15).** Added as it is to the
restoring of heave and pitch about the reference point [N/m, N, N, N m] in the motions' solve (not in the database).
Meant for the restoring of the steady flow taken from the steady solver itself: `resistance ... method dawson` with
the hull fixed at five positions (even, raised and sunk, trimmed both ways), the vertical force and the trim moment
differenced (fnpf-coral validation/13_kcs/task10_steady/steady, 22_rios_bulker/steady), less the method's own speed
term C_speed of the database. That quantity is the motion equation's restoring at zero frequency and holds the
steady wave's share, which neither C_speed nor `steady_restoring` has.
KCS, Fn 0.26, 220 stations (validation/13_kcs/task10_steady; C33 60398 N/m, C55 200734 N m hydrostatic). The speed's
restoring C33 / C35 / C53 / C55:

| | C33 [N/m] | C35 [N] | C53 [N] | C55 [N m] |
|---|---|---|---|---|
| Dawson differenced, 220 stations (160) | 789 (692) | 8709 (8152) | 8354 (8034) | 13232 (11811) |
| C_speed, double body without fades | -2417 | 2067 | 2374 | -22769 |
| the same with `steady_restoring` | 1207 | 1733 | 2044 | 2636 |
| C_speed, faded flow | -1688 | -988 | -436 | -16337 |
| the same with `steady_restoring` | 370 | -1654 | -1122 | -9670 |

The m-terms alone take 8 - 11 % off the pitch restoring where the steady solver adds 7 %; `steady_restoring` mends
most of it with the unfaded flow and half of it with the faded one. Heave / pitch against Simonsen et al. (2013) at
lambda/L 1.15 / 1.33 / 1.5 / 2.0 with the unfaded flow and `restoring_add 3206 6642 5980 36001` (Dawson less C_speed):
+6 / +2 / +6 / +6 % and -6 / -5 / +1 / -5 % (faded flow, the setting so far: +9 / +7 / +11 / +7 % and -2 / -2 / -7 /
-5 %; unfaded with `steady_restoring`: +7 / -11 / -12 / -6 % and +7 / +5 / +9 / +3 %). On 160 / 220 / 320 stations
heave 1.109 / 1.133 / 1.158 and pitch 0.894 / 0.918 / 0.936 at lambda/L 1.33. With the faded flow the same restoring
gives a pitch 20 - 25 % low: the fades change A and B of the cross terms, the two do not go together. Against the
IIHR model the heave at lambda/L 1.25 - 1.5 stays 42 - 44 % high. The near-field added resistance of the unfaded
flow depends on the mesh as before. RIOS bulk carrier: the same replacement gave heave -9 / +3 / +14 % and pitch
-13 / -11 / +3 % at lambda/L 1.0 / 1.25 / 1.5, no better than `steady_restoring` (-9 / +4 / +6 %, -13 / -6 / +6 %).
Wigley III, Fn 0.3 (validation/09_wigley_seakeeping/task5_restoring; Dawson -225 N/m, 42 N, -17 N, -308 N m, the same
on three meshes, softer than C_speed -131, 0, 0, -200): rms deviation from Journee's tests over lambda/L 0.907 - 2.0
heave 5 -> 9 %, pitch 12 -> 9 %, near-field added resistance 24 -> 35 %. So the gain is KCS's, not a rule.
The method's own restoring toward zero frequency, C_speed - we^2 A(we) (2026-12-16), is not Dawson's either: Wigley
about -520 N/m and -610 N m (Dawson -225, -308), KCS about -7000 N/m and -61000 N m (Dawson +789, +13232). The
correction consistent with that (Dawson less this limit; Wigley `restoring_add 295 39 -5 300`) gives rms heave 12 %,
pitch 35 %: a restoring is a zero-frequency quantity and the steady wave does not follow the motion at the resonance
(tau 1.2). On KCS the keyword with Dawson less C_speed is therefore a fit to Simonsen's tests at Fn 0.26, not a
derivation; use it as such.
Unit test: C33, C35, C53, C55 changed by the given numbers and nothing else, A, B and the wave forces unchanged.

**Two flows in one call (`near_fade <x0> <x1>`, may repeat; 2026-12-15).** The motions, A, B and the wave forces
come from the flow as given (near field off); the added resistance (near and far field) and the waterline's relative
motion come from a second solve with these fades and `fade_potential`, which is given the motions of the first
(`rankine_options::motions`). For hulls whose motions want the double body without fades while its unsteady velocity
at the ends spoils the near field. Twice the time, the memory of one solve. sigma = Raw/(rho g A^2 B^2/L), near field:

| KCS, Fn 0.26, Simonsen (validation/13_kcs/task10_steady) | lambda/L 1.15 | 1.33 | 1.5 | 2.0 |
|---|---|---|---|---|
| measured | 11.05 | 8.62 | 5.7 | 1.9 |
| no fades, `restoring_add`, own near field, 160 / 220 / 320 stations | 18.0 / 9.7 / 5.5 | 17.3 / 8.3 / 1.4 | 12.9 / 4.4 / -2.6 | - / 1.6 / - |
| the same with `near_fade -3.4 -2.8 near_fade 3.4 2.8` | 8.5 / 9.3 / 8.5 | 6.1 / 7.5 / 7.0 | 4.5 / 6.4 / 5.7 | 1.7 / 2.4 / 1.9 |
| faded flow with its own motions, 220 | 10.0 | 8.2 | 5.6 | 2.0 |

The motions are those of the run without `near_fade` to all digits (heave +6 / +2 / +6 / +6 %, pitch -6 / -5 / +1 /
-5 % on 220 stations). The mesh divergence of the near field is gone; what is left is the faded flow's scatter between
meshes (10 - 20 %), and on 320 stations sigma is 23 / 18 / 1 / -1 % below / above the tests, lower in the short waves than
the faded flow's own because the motions are smaller. The far field of the unfaded flow is no measure on KCS (120 -
1180); with `near_fade` it is the faded flow's (25 - 50 at lambda/L 1.15 - 1.33, still three to five times the near field).
RIOS bulk carrier (validation/22_rios_bulker, `steady_restoring near_fade -1.12 -0.92 near_fade 1.12 0.92 wl_max_kz
0.03`): sigma 1.44 / 1.99 / 4.59 / 5.89 / 3.14 at lambda/L 0.5 / 0.8 / 1.0 / 1.25 / 1.5 (measured 2.10 / 2.64 / 6.55 /
8.83 / 3.50; the faded flow's own 1.44 / 1.96 / 4.31 / - / 3.53; the unfaded flow's own 4.6 / 4.3 / 12.1 / 8.4 / 3.8).
Wigley III, Fn 0.3 (validation/09_wigley_seakeeping/task5_restoring): rms deviation of the near field over lambda/L
0.907 - 2.0 24 % (no fades) -> 20 % (faded: 23 %), motions unchanged.
Unit test: xi, A, B, X those of the unfaded solve, Raw that of the faded solve given these motions (Wigley: 1360
against 1111 with the faded flow's own motions and 1435 unfaded).

**The pressure gradient of the near field from the values off the hull (2026-12-16, coral 191; `gp_on_panel`: as
before).** Of the four parts of the near-field added resistance three were converged in the hull mesh on KCS and one, the
motion through the gradient of the first-order pressure, was not (-4.61 / -3.35 / -3.57 / -5.58 in sigma on 160 / 220 /
320 / 440 stations at lambda/L 1.33), from a few panels of 1e-5 - 1e-4 m² ahead of x 3.4 m and aft of -3.0 m. A limit
on |grad p1| (`near_gp_max`, coral 190) cut them out and gave 7.4 - 8.0; it is removed again (coral 192), this is the cure. The
gradient of W . grad phi on a panel came from three values: on the panel and 0.25 and 0.5 panel sizes off it. On the
panels of a thin part (KCS's stem above the bulb, 2 mm thick: the other side's panel that close; the triangles at the
bulb's tip) and on slivers at the water line of the counter the on-panel value differs from the two off the hull by a
factor of 2 - 5 (2.5 against 4.9 and 5.3; 12.2 against 6.9 and 6.2), and over a step of 1.5 mm that makes a gradient 1e3
- 1e4 times the hull's median. Now the on-panel value is replaced by the one extrapolated from the other two: the
normal derivative is (f2 - f1)/h, the tangential ones are those of 2 f1 - f2. KCS, faded flow, near-field sigma on 160
/ 220 / 320 / 440 stations, 12 free-surface panels per wave:

| lambda/L | measured | before | now |
|---|---|---|---|
| 1.15 | 11.05 | - / 10.04 / - / 8.23 | 9.12 / 10.01 / 10.02 / 10.07 |
| 1.33 | 8.62 | 7.07 / 8.24 / 7.48 / 5.61 | 7.64 / 8.61 / 8.65 / 8.69 |
| 1.5 | 5.7 | - / 5.63 / - / 3.47 | 5.14 / 5.86 / 5.90 / 5.87 |
| 2.0 | 1.9 | - / 2.04 / - / - | 1.76 / 2.25 / 2.14 / - |

Converged from 220 stations on (1 %); against Simonsen's tests -9 / +1 / +3 / +13 %. The motion's term of the near
field at lambda/L 1.33 with the free surface refined too (12 / 16 / 24 / 24 per wave): -4.01 / -2.81 / -2.75 / -2.82
(before -4.61 / -3.35 / -3.57 / -5.58). Wigley III, 30 x 6 / 60 x 12 / 90 x 18, old against new: the near field within
0.2 / 0.4 / 0.9 %, also with a fifth of the beam (1.2 / 0.7 / 0.4 %): on a regular hull nothing changes (rms against
Journee 23 %, as before). RIOS bulk carrier (`wl_max_kz 0.03`): 1.44 / 1.96 / 4.31 / 3.53 -> 1.35 / 1.86 / 4.32 / 3.32
at lambda/L 0.5 / 0.8 / 1.0 / 1.5 (measured 2.10 / 2.64 / 6.55 / 3.50). The motions do not use this gradient. Unit
test: on the Wigley hull the motion's term with and without `gp_on_panel` within 2 %, the rest identical.

**The motions' equation in a file (`equations <file>`; 2026-12-14).** Per frequency one line with Fr, lambda/L, w0,
we, the complex wave forces X1..X6 and motions xi1..xi6 (re, im; per unit wave amplitude, exp(-i we t), phase against
the wave at the origin) and, for (i,j) = 33, 35, 53, 55, the terms M, C, A, B of (C - we^2 (M + A) - i we B) xi = X
(`seakeeping_result::M`, `C`: mass and restoring about the reference point, the mesh origin; the save file has the
forces' amplitudes only). `hull_lift` is not in these terms. Made to solve heave and pitch again with single terms
replaced by measured ones. Unit test (Wigley 30 x 6, Fr 0.3, cog 0.05 m ahead of the origin): heave and pitch solved
from the file equal the run's within 1e-7; M35 = -m xG. Measured on the RIOS bulk carrier (Fn 0.18, 160 stations,
fnpf-coral validation/22_rios_bulker, against the forced-motion tests of Suzuki et al. 2024): the diagonal terms
are within 6 % (B55 -13 … -18 %), A53 is 0.014 - 0.024 rho V L more negative than the load cells' (scatter 0.007 -
0.015); with the four measured cross terms in place of CORAL's the pitch at lambda/L 1.25 goes from -18 % to
-3 … -7 % of the measured one and the heave at 1.5 from +32 % to +4 … +16 %. No cost.

**The pressure on the hull panels (`hull_pressure <prefix>`; 2026-12-16).** ASCII VTK polydata (ParaView) of the panels of
both sides with the fields as cell data; off by default, no cost beyond the files (KCS, 12400 panels: 3 MB each).
- `resistance ... hull_pressure <prefix>` (Dawson): `<prefix>_<i>.vtk` per speed with cp = (U^2 - |v|^2)/U^2 of the dynamic
  pressure, `cp_double_body`, `cp_wave` (their difference) and the velocity seen from the ship; with `running_trim` the
  hull at its running position. Unit test: R, Fz, My and the wetted surface integrated from the file alone are the
  solver's within 1e-8.
- `seakeeping ... method rankine hull_pressure <prefix>` (not with a database; needs the near field, the default):
  `<prefix>[_<speed>]_<i>.vtk` per frequency with the first-order pressure over rho g per unit wave amplitude,
  exp(-i we t): `p_dyn_re/im` = -rho (-i we + W . grad) phi of all waves at the panel's mean position, `p_re/im`, `p_abs`,
  `p_phase` with -rho g (the panel's rise) added, the pressure on the moving panel but for its motion through the steady
  dynamic pressure's gradient. With `near_fade` that of the second solve. In the code: `seakeeping_result::hull_p`.
- Unit test (Wigley III, Fn 0.3, 180 and 135 deg): about the uniform stream the file's forces are X + T xi within 3e-9.
  **About the double-body flow they are not**: the solver's X takes the incident wave's pressure with the uniform stream
  (i rho w0 phi_I, Froude-Krylov), the local pressure here and in the near field with W; the difference is
  rho int (W + U e_x) . grad phi_I n dS, equal to the file's within 2e-9 (4.9 % of X3 on this hull). Its size on KCS and
  RIOS and the comparison with the load cells: fnpf-coral validation/13_kcs, "Pressure on the hull". With that term X3
  changes by -17 / -10 / -4 % on KCS at lambda/L 1.15 / 1.33 / 2.0 and by up to 40 - 60 % in short waves; against the RIOS load
  cells it is better at lambda/L >= 0.8 and worse at 0.5 - 0.7 (rms the same). X is therefore left as it is.

**The ship's own waves at one place (`hull_waves <file> <x y z> <R>`; 2027-01-01).** With `method rankine` and a database (one ship, no modes) the
velocity and the pressure of the waves that the ship scatters and that her motions make, at up to 75 points that move with the ship within R of the
place (and their mirror images), per frequency, with the limit of high frequency that the time domain needs. For a propeller:
`propeller ... in_waves hull_waves <file>` (`io/README.md`). Off by default; the database is the same with and without it (KCS: 4e-10, the spread of
the iterative solver). KCS, 38 frequencies, one place: 19 min with 12 threads.
- Water through the hull at the panels' centres: 2.8 % of the speed by the motions, 0.9 % by the waves (Wigley, unit test `coral_hull_waves_test`).
- Forces integrated from these pressures against those of the solver: 5e-6 (motions), 4e-6 (waves); the limit of high frequency gives the solver's
  added mass, damping and restoring within 2e-5.
- The solver's Froude-Krylov force uses the uniform stream only (see `hull_pressure` above), the table the steady flow W; the test accounts for it.

**Relative wave elevation at the waterline (`waterline <file>`; 2026-12-13).** With the near field the relative
elevation at the middle of each waterline edge is written per unit wave amplitude, a block per frequency: the whole one
(incident, diffracted and radiated waves less the vertical motion, the one in the waterline part of the added
resistance) and the incident wave's alone less the motion, which is what `fk` cuts the wetted surface at
(`seakeeping_result::wl`; columns x, y, |zeta|, phase, |zeta_inc|, phase, edge length, weight n_x dl/|n_h|, |n_h|).
The steady wave is not in it; under a flat counter (|n_h| small) the pressure gives no elevation. KCS at Fn 0.26 in
head waves (220 stations, 16 per wave; fnpf-coral validation/13_kcs/task6), rms along the waterline without the
counter, whole / incident alone:

| lambda/L | all | stern third | middle | bow third | largest | waterline part of sigma_aw |
|---|---|---|---|---|---|---|
| 0.5 | 1.03 / 1.02 | 0.97 / 1.04 | 0.84 / 0.96 | 1.24 / 1.06 | 1.57 / 1.10 | 2.89 / 1.99 |
| 1.0 | 1.70 / 1.59 | 0.69 / 0.66 | 0.86 / 1.19 | 2.71 / 2.37 | 3.81 / 2.76 | 13.97 / 10.12 |
| 1.15 | 2.03 / 1.86 | 0.66 / 0.47 | 0.79 / 1.17 | 3.34 / 2.93 | 5.07 / 3.64 | 21.05 / 15.43 |
| 1.33 | 1.85 / 1.67 | 0.54 / 0.22 | 0.56 / 0.86 | 3.08 / 2.74 | 4.80 / 3.58 | 17.87 / 13.36 |
| 1.5 | 1.45 / 1.31 | 0.45 / 0.16 | 0.35 / 0.58 | 2.43 / 2.18 | 3.68 / 2.96 | 11.02 / 8.42 |
| 2.0 | 0.78 / 0.69 | 0.31 / 0.12 | 0.13 / 0.24 | 1.29 / 1.15 | 2.06 / 1.65 | 3.12 / 2.34 |

The diffracted and radiated waves are 0.31 - 0.85 wave amplitudes rms (37 - 46 % of the incident relative elevation).
At the bow they raise the relative elevation by 11 - 17 % (its largest value by 24 - 39 %), along the middle they lower
it by 13 - 46 %, and the waterline part of the added resistance is 31 - 45 % larger with them. Not compared with a
measured relative motion.

The linear system of the Rankine method (`solver`): `dense` (default) assembles the complex N x N matrix of the hull and
free-surface sources and solves it by LU (N^3 work, 16 N^2 bytes); `iterative` keeps the real influence of the sources
(S, grad S at the hull and at the free-surface points, frequency-independent kernels) as hierarchical matrices
(coral_panel_hmatrix, ACA to `aca_eps` 1e-6, `aca_eta` 3, `aca_leaf` 64), applies the frequency-dependent parts (the
free-surface operator (D + nu)^2 + g d/dz with the difference weights along the grid lines) as sparse and diagonal factors,
and solves by GMRES (`gmres_tol` 1e-8, `gmres_restart` 300, below) with all right-hand sides together, preconditioned by the sparse LU
of the near field (the dense blocks with the same operator). Unit test: Wigley III (head waves, 150 degrees with five modes,
damping zones) A, B, X, xi and both added resistances within 1e-6 of the dense LU. KCS 100 x 16 at Fn 0.26 (1884 + 5874
half panels, N = 7758, one thread): the H-matrices 17 % of the dense storage (largest rank 32), built in 1.0 s, the
preconditioner 2.1 s, GMRES 53 iterations in 4.4 s: 8.3 s per parity instead of 23.5 s, 1.8 GB instead of 3.9 GB,
heave, pitch and both added resistances the same to the digits printed.

The preconditioner on blocks (`precond_block` 100000 unknowns, `precond_overlap` 40 grid steps): above precond_block
unknowns the near field is factorised in nb = ceil(N / precond_block) blocks, the free surface cut along x into slabs of
equal counts, each widened by precond_overlap dx on both sides, the hull's panels with the slabs their centroids lie in;
the blocks are factorised in parallel and swept along x and back (multiplicative Schwarz: symmetric block Gauss-Seidel,
each block's residual from its rows of the near field). At most precond_block unknowns: one block, the whole near field,
as before (KCS lambda/L 1.5: the same to the digits printed). The sparse LU has 64-bit indices. Why: the factors' fill grows much faster than N (KCS
following waves, COLAMD: 68k unknowns 3.6e8 entries, 78k 5.4e8; Eigen's AMD and natural orderings worse); at lambda/L 0.5
(tau 0.07, 6200 + 654784 unknowns) the single LU passed 2^31 entries and Eigen's int index overflowed (a segfault in
copy_to_ucol after 4.7 h at 210 GB, jobs 3301, 2799, 2801). KCS following lambda/L 1.5 (67820 unknowns, 4 blocks of
20000): the same heave and pitch to 7 digits; GMRES iterations 64 (one block), 481 (overlap 10 dx), 99 (40 dx), 93
(80 dx), 351 (2 blocks, 10 dx). Tried and dropped: the blocks solved independently (additive Schwarz: residual 4e-6 after
3000 iterations, the free surface's transport along x lost) and the near field cut at 3 dx (residual 0.32 after 3000).
Unit test: Wigley III head waves on 2 blocks of 1000, overlap 4 and 40 dx, = dense LU within 5e-7.
The blocks do not scale: the same case on 7 blocks (precond_block 10000) has residuals of 0.29 - 0.52 after 50 iterations
(one block: 1.7e-5), and no other order of the sweep helps (odd and even blocks in turn 0.26 - 0.47, from
the bow aft only 0.23 - 0.45): the waves crossing the cuts are left to GMRES. The 661k unknowns above on 12 blocks (job 2803) had no
result after 19 h and were stopped. So a few blocks at most; at low tau narrower damping zones (`beach_width`) instead:
the same case (longest wave 677 m) with zones 0.05 / 0.1 / 0.15 / 0.2 / 0.25 of it (26k - 133k unknowns, one block)
converges in 16 - 25 iterations, heave within 2 % and pitch within 0.5 % of each other (validation/13_kcs).
The preconditioner is applied to the right-hand sides in parallel (Eigen's sparse triangular solves are serial) and so is
the orthogonalisation: KCS lambda/L 1.5, one block, GMRES 79 -> 26 s on 8 threads, the motions the same to 7 digits.
Verbose: the residual every 50 iterations.

`gmres_restart` is 300 since coral 240 (100 before): the steps after which GMRES starts again and loses what it has built. A run of at most 100
steps is the same bit for bit, in time and memory too (the space is used as the steps come). DTC, 0.872 m/s, h/T 1.2, 5 threads, before / now
(validation/38_finite_depth/dtc):

| | steps | GMRES | whole run | peak memory | results |
|---|---|---|---|---|---|
| upwind, 25 211 unknowns | 81 / 81 | 13 / 15 s | 68 / 69 s | 6.2 / 6.3 GB | the same file |
| zones 0.5 wide, 38 834 unknowns | 376 / 166 | 114 / 61 s | 238 / 186 s | 10.4 / 10.5 GB | the same file |
| grid 1.4 L wide (100 / 300 given) | 1386 / 210 | 265 / 57 s | | | the same to the digits printed |
| grid 1.8 L wide (100 / 300 given) | none in 3000 / 219 | - / 59 s | - / 165 s | - / 11 GB | |
| ten headings, 13 right-hand sides per parity | 387, 142 / 167, 107 | 595 / 385 s | | 12.1 / 12.4 GB | within 1.4e-6 |

The space costs 16 N bytes per step and right-hand side: with 39 000 unknowns 0.06 GB per 100 steps and column.

Maruo's far-field integral evaluates the exponential
integral of each panel and its mirror image once per m and sign of n for both passes (held fixed, free) and every parity
together (before: once per combination, pass and sign, 8 times as often): KCS 100 x 16, two frequencies, 59.8 s in all
before, 28.3 s now, the results the same to the last digit. Without OpenMP (Apple clang
without libomp) everything runs on one thread; the H-matrix construction and products are parallel with it.

Radiation condition for tau < 1/4 (`radiation damping`, or `auto`: the default below tau 1/4): damping zones about the
grid (upstream, downstream and the outer side, each the longest wave wide, k2 or k3) where the condition becomes
(D + nu)^2 phi + g phi_z = 0, D = -i w + W.grad, nu = s w_e r^2 rising across the zone; the derivatives along the grid
lines central, waves with k T > 4 (T the draft) left unresolved. At zero speed it gives the exact Green function's A, B,
X within 7 %; at Fn 0.3 the upwind results within 2 %. Near tau = 1/4 linear theory is singular (the k2 and k3 waves
merge): A and B there are not usable with the upwind scheme. Across tau = 1/4 (Wigley III, Fn 0.2, lambda/L 3 - 8,
tau 0.37 - 0.21): upwind above 1/4 gives A and B that jump wildly within tau < 0.3 (B33 -65 at tau 0.274, -203 at
0.259), the damping zones at every frequency give smooth A and B on both sides with a step of 20 - 40 % in B at the
crossing (B33 301 -> 247); the motions are smooth with either (heave 0.94 - 1.01). For databases that span tau 1/4 use
the damping zones up to a tau `damping_tau` (`radiation auto damping_tau <t>`, upwind above it, per frequency). At
Fn 0.3 (Wigley III, head seas) the upwind A and B settle only from tau of about 0.6 (A33 -334, 4, 62, 78 at tau 0.33,
0.40, 0.46, 0.53); there the damping zones agree with them (tau 0.66: B33 268 vs 266, B55, X3, X5 within 3 %, the
motions within 1 %, A33 59 vs 72), so `damping_tau 0.6`. Near tau 1/4 the longest wave (k2) is many ship lengths long
(36 m, 12 L at tau 0.265) and the zones one wave wide do not fit in memory (57 000 grid panels, a 54 GB dense
matrix): `beach_width 0.25` (a quarter wave) agrees with 0.5 within 10 % in A and B and 1 % in X and the motions at tau
0.33 - 0.40; at tau 0.265 the A and B of the two differ by 30 - 75 % (the singular neighbourhood), the motions by 2 - 7 %.

**How much a damping zone returns** (`damping_zone_return`; coral 240). A wave that leaves the ship sideways meets the wave number k(y) of (w_e + i nu)^2 = g k tanh(k h);
phi'' + k^2 phi = 0 over the zone gives the part that comes back: from the zone's own slope, and from the grid's end what the damping leaves. (exp(-2 w_e b/(3 c_g)), the damping
alone, is far too low in deep water: 0.015 for half a wave at zero speed instead of 0.20.) Return in % for zones of b longest waves, deep water:

| tau | b 0.25 | 0.35 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| 0 | 49 | 35 | 20 | 7 | 2 |
| 0.1 | 42 | 28 | 14 | 4 | 1 |
| 0.2 | 36 | 22 | 10 | 2 | 0.4 |
| 0.3 | 31 | 18 | 7 | 1 | 0.5 |
| 0.6 | 20 | 9 | 2 | 0.5 | 0.3 |

In shallow water a little less (k h 0.5, tau 0: 48, 32, 16, 4, 1). What it does, Wigley hull (L 3 m, draught 0.1875 m), the largest change against zones of 1.5 on grids 0.8, 1.0, 1.2 L wide [%]:

| U, depth, lambda/L (tau) | b | return | B33 | B55 | heave, pitch | near field |
|---|---|---|---|---|---|---|
| 0, 0.25 m, 1 (0) | 0.25 / 0.5 / 0.75 / 1 | 48 / 16 / 4 / 1 | 7 / 9 / 4 / 0.4 | 13 / 7 / 2 / 0.2 | 1 / 0.3 / 0.2 / 0.1 | 3 / 2 / 1 / 0.1 |
| 0, deep, 1 (0) | 0.25 / 0.5 / 0.75 / 1 | 49 / 20 / 7 / 2 | 20 / 10 / 5 / 2 | 20 / 12 / 2 / 1 | 3 / 1 / 1 / 0.2 | 15 / 13 / 2 / 1 |
| 0.6 m/s, 0.25 m, 1 (0.27) | 0.25 / 0.35 / 0.5 / 0.75 | 30 / 15 / 5 / 1 | 3 / 4 / 1 / 0.3 | 13 / 9 / 3 / 1 | 3 / 3 / 1 / 0.3 | 22 / 11 / 3 / 1 |
| 0.6 m/s, deep, 1.5 (0.28) | 0.25 / 0.35 / 0.5 / 0.75 | 32 / 18 / 7 / 1 | 5 / 3 / 2 / 0.3 | 13 / 17 / 7 / 1 | 2 / 1 / 1 / 0.2 | 21 / 19 / 8 / 1 |

KCS (L 7.28 m, 60 x 12) at Fn 0.142 in deep water, lambda/L 0.8, 1.2, 1.6 (tau 0.56 - 0.36), against zones of 1: b 0.25 (return 21 - 28 %) at most 2 % on the motions, 6 % on A33, B33, B55, 3 % on the near
field; b 0.35 (up to 15 %) 0.5, 1.3 and 4 %; 0.5 and 0.75 0.2, 0.6 and 5 % (the near field on this coarse hull is no steadier). At zero speed and lambda/L 2 up to 28 % on B55 with b 0.25.

So the motions hardly mind, A, B and the added resistance do, in deep water as in shallow. CORAL warns (verbose) above a return of 10 % and names the width that returns 5 %: about
0.85 at zero speed, 0.65 at tau 0.2, 0.45 at 0.5. Not with `tank` (no zones at the walls) and not where the condition is upwind. `beach_strength` 0.7 would return a quarter to two thirds
less from half a wave, 1.4 half as much again and more (computed, not tried in the solver). validation/38_finite_depth/damping_zones.

Time domain (`database <file>`): `database()` writes a hydro_db at the encounter frequencies with the speed: A, B, X,
the added resistance as the mean drift (-Raw in surge), and the limit of large frequency from `infinite_frequency()`
(phi = 0 on z = 0): T(w) -> w^2 A_inf + i w B_inf - C_speed, A_inf = -rho int psi n, B_inf = -rho int (chi + W.grad psi) n,
C_speed = -rho int (W.grad chi) n (Tuck's theorem: B_inf = rho int (m psi - chi n), C_speed = rho int m chi). hydro_load
(coral/hydro) uses K(t) of B - B_inf, -B_inf xi' - C_speed xi and an A_inf fitted to the database (validation 10).
`drift` chooses the added resistance: `far` (default) Maruo's, `near` the near field of the run, `uniform` the near
field with the uniform stream, for a run about the double-body flow a second solve at the same frequencies and headings
(the motions' A, B, X about the double-body flow, the added resistance about the uniform stream: KCS, validation 13,
where the double-body far field is 35 - 80 sigma on 60 x 12 panels and 2000 - 3600 on 100 x 16 against 2 - 11 measured). Several headings (`encounter <we_min> <we_max> <n> headings <deg> ...`): one grid of
encounter frequencies for all, each heading solved at w0(we) = 2 we/(1 + sqrt(1 - 4 U cos(beta) we/g)) (deep water; a
following heading only where tau < 1/4 has its root; with `depth` the root of w0 - k0(w0) U cos(beta) = we), a heading and its mirror 360 - heading solved once (sway, roll
and yaw change sign), the radiation of the first heading (it depends on we only). The headings are solved together
(`solve_headings`): per encounter frequency one free-surface grid and one system (the grid, the matrix and the modes'
right-hand sides depend on we alone), the diffraction of every heading one more column, one LU (or one H-matrix,
preconditioner and block GMRES) for all; the same results as each heading alone (unit test, 1e-13), except that head
or following seas among oblique headings get the antisymmetric modes' radiation too; `hydro ... excitation fluid
harmonics 2` then fits the channels over them (short-crested seas at speed, validation 12).

### Two identical ships abreast (`pair <d>`)

`seakeeping ... method rankine pair <d>`: two identical ships side by side at the same speed and course, their centre
planes at y = +d and y = -d (ship A at +d, ship B at -d; d larger than the half breadth). The solver's symmetry about
y = 0 is used for the pair instead of for the two sides of one hull: the mesh given (centred as usual) is moved to
y = +d and all of it is the "half" y > 0, the images are ship B. The double-body flow, the free surface and the unsteady
potentials are then those of the pair. The free-surface grid has a second block of lines between y = 0 and the inner
waterline of ship A (at least 3 cells across, about dx wide) next to the usual one outward of the outer waterline. Each
rigid mode of ship A is solved with ship B moving as its mirror image and as minus it (the two parities, always both),
which gives the 12 x 12 added mass and damping of the two ships and the wave forces on each; the motion equation is
solved for both ships (`free` holds for both). Output: the usual columns are ship A's, then |xi1| arg .. |xi6| arg of
ship B and Raw_near, Raw_near_fixed of ship B; `Raw` (far field, Maruo) is of the pair together. In the code:
`rankine_options::pair`, results in the modes of the two ships (A's six about `ref`, then B's six about `ref` mirrored).
Limits: identical ships, abreast (no stagger), same speed; dense solver; not with generalized modes, `near_fade`,
`steady_restoring`, a database, `encounter`, roll damping or `equations`.

Measured (validation/26_two_ships; Wigley III, L 3 m, 48 x 10 panels a side, `fs_per_wave 8`, heave and pitch free):

- Far apart (centre planes 2 L apart, Fn 0.3, head waves) against the single ship, lambda/L 2, 1.5, 1: heave 1.020,
  1.012, 0.925 (single 1.014, 1.012, 0.925), pitch 1.372, 2.513, 1.824 rad/m (1.366, 2.519, 1.827); A33 +2.5, -0.2,
  -0.1 %, B33 -2.4, +0.3, 0.0 %; near-field added resistance per ship 136.7, 1494, 3926 N/m2 (single 139.8, 1519, 3952);
  far field of the pair 708.7, 3228, 5545 (twice the single: 701.2, 3238, 5510).
- Zero speed, centre planes 0.6 m apart (gap 0.3 m), against the two-body panel solver (the exact radiation condition
  there, damping zones here): A33 +1.2, +1.1, +0.1 %, B33 -3.6, -1.6, -4.5 %, A55 -1.7, -0.6, +0.5 %, B55 -3.6, -6.0,
  -6.9 %, |X3| in beam waves -0.2, +0.2, -2.1 %, in head waves -1.2, -0.9, -4.1 %, |X5| +0.3, -0.1, -2.2 %. The single
  ship at zero speed differs from the panel solver by as much (B33 -3.4, -1.5 %, B55 -3.1, -5.1 % at lambda/L 2 and 1),
  so this is the zero-speed grid, not the pair. The coupling between the ships (unit test, 30 x 6 panels, lambda/L 1.5):
  A39 +5.2 %, B39 +0.7 %.
- Fn 0.3, gap 0.3 m, head waves: heave 0.893, 0.738, 1.707 (single 1.014, 1.012, 0.925), pitch 1.368, 2.451, 1.386
  rad/m (1.366, 2.519, 1.827). Heading 150 deg: ship A (the side the waves leave) heave 0.902, 0.810, 0.954, ship B
  0.971, 0.909, 2.169; the heading mirrored (210 deg) swaps the ships to 1e-15 (unit test).
- Cost: the same ship takes 960 + 1501 unknowns in the pair against 480 + 1185 alone at lambda/L 2 (gap 0.3 m), both
  parities always.

Not verified: the added resistance of the close pair. Near and far field agree with the single ship when the ships
are far apart, but for the gap of 0.3 m they differ by a factor of 3 to 10 (far field of the pair 928, 3536, 13800
N/m2, near field per ship 47, 694, 637), on a grid on which the single ship's two values already differ by up to 2.5.
The control surface (next section) does not decide it; the far field is the one to use, the reason is open.

Against an experiment (Siregar 1995, TU Delft report 1024: a Wigley model, L 2.5 m, beside the tank wall at Fn 0.3 in
head waves, the wall being the mirror plane; validation/26_two_ships section 4): heave and pitch free, rms difference
of heave 0.11 (single hull), 0.16 and 0.11 (side 0.185 and 0.375 m from the wall), of pitch per wave slope 0.13, 0.17,
0.42; the heave peak 1.77, 1.97, 2.25 in the tests, 1.74, 1.85, 2.16 here. Forced heave, omega 3 - 8 rad/s: the damping
with the wall (B33 + B39) within 17 %, the single hull's within 6 %; the added mass 5 - 20 kg high in every case, the
single hull included. On a larger grid for omega < 6 (fs_up 1.0, fs_down 3.0, fs_width 2.5: the default one gives the
single hull's B33 at omega 3 as 151 against 362 kg/s, test 385); omega 2 (tau 0.30) is useless for the single hull too.
The output has A39 and B39 at the end of the pair's row. Oblique waves and sway, roll, yaw of two ships: no experiment.

### Two ships without the symmetry about y = 0 (`rankine_options::ships`, `pair <d> whole`; coral 202)

The first step towards two different ships anywhere abreast of each other (route B). With `rankine_options::ships`
(one entry per ship: reference point, centre of gravity, mass, inertia) the solver uses no image about y = 0: the mesh
holds every ship whole (body b = ship b, each symmetric about its own centre plane y = `ref(1)`), the free-surface grid
lies above the first ship, between the ships (twice the rows of the pair's half gap) and below the last, the double-body
flow and the unsteady potentials are solved in one system with all 6 n rigid modes and the whole incident wave. Results
as for `pair`: 12 x 12 A, B, M, C, X and xi in the ships' modes, `raw_near` and `raw_near_b` per ship, `raw` (far field)
of both. The ships may differ (hull, mass, length, position along x: the next section); the solver is dense, and
generalized modes, near_fade, steady_restoring, control and the database are refused. In the input `pair <d> whole`
(the identical pair solved this way, as a check) and `ship2` (next section).

Measured (Wigley L 3 m, 30 x 6 panels per side, Fn 0.3, lambda/L 1.5, fs_per_wave 8; unit test `test_rankine_ships`):

| case | against | A, B, X, xi | Raw | Raw_near |
|---|---|---|---|---|
| one ship, heading 150 deg (360 + 2656 panels) | the half with images (180 + 1328) | 5e-15 | 2e-15 | 6e-16 |
| two identical ships 0.6 m apart, heading 150 deg (720 + 3320) | `pair 0.3` (360 + 1660) | 9e-7 | 4e-6 | 7e-5 |
| two different ships (B 0.3 / 0.2 m, T 0.1875 / 0.15 m) 2 L apart, head waves | each alone | heave 0.2 %, 0.07 %; pitch 0.4 %, 0.08 % | 1890 against 1896 (sum) | 1404 / 1442, 289 / 295 |
| the different ships 0.6 m apart, heading 150 deg | swapped, heading 210 deg (mirror image) | motions 1.3e-7 | 1.4e-6 | 8e-6 |

(Numbers with the grid of coral 203, columns at both ships' ends. The pair is not reproduced to rounding because ship
B's panels are the shifted hull's, not the mirror image's.) In the close case the two different ships move differently: heave 0.861 and 0.841 per unit wave
amplitude.

Cost, Siregar's model beside the wall (validation/26_two_ships, `pair 0.7385`, 60 x 12 mesh, lambda 3.61 m): 1440 +
2464 panels, 6.6 s, 1.2 GB with `pair`; 2880 + 4928 panels, 15.1 s, 3.9 GB with `pair 0.7385 whole`; heave 1.740317 /
1.740318, pitch 4.227038 / 4.227044, Raw 16089.0 / 16089.1, A33 57.32406 / 57.32408, B33 257.7839 / 257.7840, Raw_near
9032.97 / 9032.95.

### Two ships of different length, one ahead of the other (`ship2`; coral 203)

Route B, step 2. The free-surface grid of `rankine_options::ships` now has a column at the stem and at the stern of
every ship: between two of these points next to each other a whole number of cells, none longer than the grid's dx
(points within 1e-3 L of each other count as one); upstream and downstream as before. A small offset gives a short
cell at both ends. L in the grid's sizes (fs_up, fs_width, ...) is
the longest ship's.

Input: `ship2 <mesh> | wigley <L> <B> <T> <nx> <nz> [a2 <a>] [scale <s>] at <x> <y> <z>` on a `seakeeping ... method
rankine` line puts a second ship beside the first, its mesh moved by `at` (y < 0: the first ship, with its centre
plane on y = 0, on the second's port side; the other arrangement by the heading 360 - beta or by swapping the ships).
`gyration2 <kxx> <kyy> <kzz>` or `inertia2 <Ixx> <Iyy> <Izz>` (required), `mass2 <m>` (default the displacement),
`cog2 <x> <y> <z>` in the second mesh's own coordinates (default the first ship's numbers). The second ship's
reference point is the first's moved by `at` (`ref cog`: its centre of gravity); the same modes are free on both.
The output's row as with `pair`: the first ship's columns, then |xi|, arg xi of the second ship's six modes, its
Raw_near and Raw_near_fixed, A39 and B39; Raw is the far field of both, lambda/L and Fn with the first ship's L.
Not with pair, database, encounter, drift, hull_lift, restoring_add, equations.

Viscous roll damping of both ships (coral 220): with `roll_ikeda` each hull has Ikeda's coefficient from its own
sections (`roll_stations`, `roll_nu` common; the second's roll axis `roll_og2`, default -cog2 z, and its bilge keels
`roll_bilge_keel2 <b> <x0> <x1>`, x in its own coordinates); `roll_linear <B44>` needs `roll_linear2 <B44>` for the second
ship (0: none). `roll_amplitude` holds for both; with `roll_wave_amplitude` each is taken at the amplitude of its own
roll, the two solved for together (`solve_motions`: bisection for one ship with the other's damping held, in turn until
neither changes by 1e-9). The second ship's coefficient is one more column after `B44_visc arg_xi4`. Before, `ship2`
refused roll damping, and a free roll near its resonance had only the wave damping. Unit test (`test_ships_roll_damping`):
on a coupled heave-roll matrix each coefficient at its own amplitude to 2e-13, the equation to 3e-16, the ships' numbers
exchanged to 4e-13; two different Wigleys 0.6 m apart in the Rankine method at 150 deg: the motions' equation with B44 4
and 1.5 N m s on the two rolls to 6e-16, roll 1.070 -> 0.797 and 5.137 -> 3.659 rad/m.

Measured (Wigley L 3 m, B 0.3 m, T 0.1875 m, 30 x 6 panels per side, and a short one L 2 m, B 0.2 m, T 0.125 m,
20 x 6, 0.4 m aft; Fn 0.3 of the long ship, lambda 4.5 m, fs_per_wave 8, m_range 5; unit test
`test_rankine_ships_offset`):

| case | against | result |
|---|---|---|
| long and short ship 2 L apart, head waves | each alone (complex motions) | heave 0.09 %, 0.5 %; pitch 0.3 %, 0.3 %; Raw_near 1424 / 1442 and 36 / 54; Raw 1745 / 1731 (sum) |
| the two 0.6 m apart, heading 150 deg | swapped, heading 210 deg (mirror image) | motions 2.8e-8, Raw_near 7e-6, Raw 5e-7; heave 0.925 and 1.132, pitch 1.956 and 1.303 |
| the two 0.6 m apart at zero speed (damping zones), heading 150 deg, lambda = L | the zero-speed solver with two bodies (exact Green function, lids) | A33, A55 of both 2.5 %; B33, B55 7.7 %; X3, X5 3.7 %; B39 140.6 / 147.2, B93 3.6 %, B5,11 5.3 % |
| two identical ships 2 L apart, one 0.03 to 0.5 m ahead, head waves | no offset | heave 0.3 %, pitch 0.3 %, A33 0.1 %, Raw_near 1.8 %, Raw 0.7 % (the short cells do no harm) |
| `ship2 wigley ... at 0 -0.6 0` (input) | `pair 0.3 whole` | heave, pitch, A39, B39 to 7 digits, Raw 3046.959 / 3046.960 |

The zero-speed row at lambda = 1.5 L: A33 0.5 %, B33 1.2 %, A39 5.63 / 5.25, B39 126.6 / 126.7, X3 0.01 %, X9 1.4 %;
sway is worse on this 6-row hull (A22 158 / 180, B22 61 / 79), as for one ship.

Close ships at speed react strongly to the offset (validation/26_two_ships, section 7: two identical Wigleys 0.6 m
apart, head waves, the second 0.3 m aft: pitch 3.11 of the first and 1.82 of the second against 2.37 abreast). The
motions hold on a finer hull (60 x 12: 3.24 and 1.77) and a finer free surface (fs_per_wave 12: 3.04 and 1.74); the
added resistance does not (far field 10700, 10700, 7400 N/m2; near field of the two 614 + 862, 569 + 616, 1114 + 124).
The added resistance of close ships is not usable.

Against model tests (coral 220, repeated with coral 240; fnpf-coral validation/35_two_ships_mctaggart; McTaggart et al., from Li 2001): a supply
ship of 180 m and a frigate of 122 m, 30 m of water between them, head seas, 6.18 m/s, hulls rebuilt from the body plans. The
frigate's heave, 0.2 to 1.7 times its heave alone in the tests: the direction right in all ten points, six within 24 % or 0.03, abreast and with the
frigate 45 m ahead (lambda 122 m, measured / CORAL: alone 0.35 / 0.34, abreast 0.51 / 0.74, ahead 0.11 / 0.11); the dip measured at 91.5 m
lies 8 % off in wave length. Pitch within 11 % or 0.02 in nine of ten. Its roll: abreast 3.05 / 3.41 k a at 183 m, 0.3 - 1.4 of the
measured in shorter waves; at resonance (244 m, 3.9) 22 with the wave damping alone, 12.6 with `roll_ikeda`, 5.1 with
bilge keels of a guessed size. With `no_fs_phizz` nine of the ten heaves were within 21 % or 0.03 (abreast 0.59 at 122 m); the frigate alone, the
supply ship's pitch, and the frigate's pitch and roll 45 m ahead are better with `fs_phizz`. The term raises the
heave force on the frigate (122 m: +30 %) through the supply ship's flow; it is right (see `fs_phizz`), so the better heaves without it were partly two errors that
cancelled. CORAL stays 0.08 - 0.23 a too high abreast from 61 to 183 m (finer grid 0.70 at 122 m), not explained; the thesis's own computation is as high (0.76).

Below tau 0.6 use the damping zones (`radiation auto damping_tau 0.6 beach_width 0.5`): with the upwind condition at tau 0.42 the supply ship's
pitch is 1.46 instead of 0.88 (measured 0.96; coral 220). The zones' width moved the two ships' motions little here: 0.25 against 0.75 within 2 % in heave and
pitch, 4 % in roll. But one grid gave an outlier (244 m, zones of 0.5, `fs_phizz`: heave of the two 0.70 and 0.73 against 0.78 and 0.65 - 0.68 on
widths of 0.25, 0.4, 0.6 and 0.75, the frigate's roll 15.7 against 11.7 - 12.5); `fs_growth 1.06` instead of 1.08 takes it away. Near a roll resonance
check on a second grid.

A side observation, the same for one ship: on the coarse 30 x 6 hull Maruo's integral grows with `m_range` (the
next section). The unit tests' far-field numbers are at m_range 5.

### Maruo's integral and the hull's panels (`m_panel <c>`; coral 204)

The far-field added resistance of the Rankine solver grows with `m_range` without end, faster on a coarse hull (one
Wigley, L 3 m, Fn 0.3, head waves, lambda/L 1.5, fs_per_wave 8; Raw free / held fixed [N/m2]):

| hull | m_range 0.5 | 1 | 2 | 3 | 5 | 10 | 20 | 40 | near field |
|---|---|---|---|---|---|---|---|---|---|
| 30 x 6 | 369 / 120 | 957 / 133 | 1411 / 138 | 1459 / 140 | 1499 / 141 | 1562 / 150 | 1723 / 189 | 2975 / 531 | 1442 / 299 |
| 60 x 12 | 353 / 121 | 1062 / 134 | 1545 / 139 | 1591 / 141 | 1615 / 142 | 1639 / 143 | 1680 / 148 | 1776 / 167 | 1539 / 300 |
| 90 x 16 | 349 / 122 | 1092 / 135 | 1585 / 139 | 1631 / 141 | 1652 / 142 | 1666 / 142 | 1688 / 145 | 1731 / 151 | 1570 / 300 |

The cause, from the integrand split into its parts (per octave of |m| g/U^2, 90 x 16 against 30 x 6): for |m| above
4 g/U^2 the hull's surface integral and the waterline's line integral are each 2500 to 14000 N/m2 per octave and cancel:
to 4 - 19 on the fine hull, to 16 - 414 on the coarse one, the rest growing with m (the free-surface panels' part is
below 1 there). kappa = (w_e + m U)^2/g is then 40 to 6000 1/m: waves of 0.17 m down to 1 mm, most of them shorter
than any panel. The two integrals cancel where the wave's direction is the hull's normal; on flat panels the corners
of the waterline's polygon leave a rest that no m_range ends (the likely mechanism; measured is the cancellation and
its dependence on the mesh). Most of the integral lies within m_range 3 to 5 here.

`m_panel <c>` (seakeeping_options::m_panel, default 0: off, nothing changes) ends the open ranges where the wave
2 pi/kappa gets shorter than c mean waterline panels of the hull. With it Raw no longer depends on m_range:

| hull | m_panel 2 | 1 | 0.5 | near field |
|---|---|---|---|---|
| 30 x 6 | 1422 / 138 | 1469 / 140 | 1494 / 141 | 1442 / 299 |
| 60 x 12 | 1598 / 141 | 1614 / 141 | 1626 / 142 | 1539 / 300 |
| 90 x 16 | 1648 / 141 | 1658 / 142 | 1665 / 142 | 1570 / 300 |

(the same at m_range 10 and 40 to the digits shown; m_range 5 cuts earlier than m_panel 0.5 on the two finer hulls:
1615, 1652.) Unit test `test_rankine_m_panel`: 30 x 6, m_panel 1: 1469.6 at m_range 10 and at 40, without it 1499.5
at 5 and 2975.5 at 40. With m_panel 1 the far field follows the mesh as the near field does (1469, 1614, 1658 against
1442, 1539, 1570). The difference between the far and the near field of the ship held fixed (141 against 300) is not
from this.

Not the cause of the close ships' added resistance (previous section): two Wigleys 0.6 m apart, the second 0.3 m aft,
m_panel 1: 8521 (30 x 6), 9742 (60 x 12), 6379 (60 x 12, fs_per_wave 12) against 10718, 10693, 7413 without; abreast
2890, 3468, 3237 against 3370, 3601, 3353. The KCS (validation/13_kcs, task19_m_panel; 220 stations) does
not gain from it: its far field is 2 to 10 times the measured sigma and, held fixed, grows by 5 to 8 per doubling of m_range in waves
longer than two panels (lambda/L 1.5, held fixed: 5.4 / 11.5 / 20.0 at m_range 5 / 10 / 20; m_panel 2: 5.8, 1: 9.5;
near field 1.85), the same for the faded, the unfaded and the uniform base flow. The default stays off. The cause there is the hull
mesh too, chiefly the panels of the flat stern counter just under the water (no decay of exp(kappa z) over them; one
value of the potential per panel): held fixed at m_range 5 the far field is 6.53 / 5.18 / 3.17 / 2.04 on 160 / 220 /
320 / 440 stations against the near field's 1.86, and no cut of the integral gives a plateau. (That reading was
wrong: the waterline edges under the counter were missing from the integral, see the next section; repaired in
coral 208, held fixed at m_range 5 now 0.98 / 1.00 / 1.10 / 1.25.)

### Waterline edges of warped panels (coral 208)

A panel of four vertices that do not lie in one plane is made planar when it is added (the mean plane through the
vertex average), so a vertex given at z = 0 ends up to `panel::warp` off it. The tests "both ends of the edge at
z = 0" (1e-3 of the panel's size in the Rankine method and the wave resistance, 1e-6 in the zero-speed solver, the lid
and the second-order waterline terms) then dropped the edge, and with it its part of every waterline integral. Now all
of them use `waterline_edge(panel, k, tol)` (coral_panel_mesh.h), whose tolerance is widened by the panel's own warp;
`panel_mesh::add` records it, and `append` and the mirrors pass it on. Panels that are planar as given (the Wigley
hulls here: 240 of 240 edges before and after) do not change.

Edges found on the ship meshes of the validation folders (whole hull; before -> now):

| mesh | Rankine (1e-3 size) | zero speed (1e-6): edges, length |
|---|---|---|
| KCS 160 / 220 / 320 / 440 stations | 266 -> 306, 374 -> 420, 552 -> 604, 794 -> 842 | 144 -> 296, 238 -> 408 (9.57 -> 15.33 m), 432 -> 592, 704 -> 814 |
| KCS 60 x 12 / 100 x 16 | 86 -> 110, 156 -> 178 | 36 -> 106 (6.80 -> 15.41 m), 68 -> 176 |
| KVLCC2 100 / 160 / 220 stations | 160 -> 188, 284 -> 302, 408 -> 414 | 104 -> 188, 206 -> 302 (7.65 -> 10.10 m), 308 -> 414 |
| RIOS bulker 160 / 220 | 262 -> 298, 388 -> 408 | 226 -> 296 (4.12 -> 5.00 m), 322 -> 406 |

On the KCS the lost edges lie under the stern counter (x -3.78 to -2.78 m of L 7.28 m on 220 stations: 35 of the half hull's 218,
0.70 m of 7.73 m, the waterline's vertices 2e-5 to 5e-5 m off z = 0 against the test's 1.5e-5), where the waterline
turns in and n_x is largest. This was the far field's growth with m_range on that hull (validation/13_kcs, "The far
field on the KCS"): uniform stream, lambda/L 1.5, Fn 0.26, sigma of the ship held fixed at m_range 5 on 160 / 220 /
320 / 440 stations 6.53 / 5.18 / 3.17 / 2.04 before, 0.98 / 1.00 / 1.10 / 1.25 now (near field 1.82 - 1.85); free
8.77 / 7.36 / 5.56 / 5.31 before, 4.55 / 4.71 / 4.77 / 5.22 now (near field 4.92 / 4.87 / 4.83 / 4.82). The motions
change in the third digit (pitch 0.660 -> 0.661 on 220 stations; the free-surface grid follows the waterline), the
near field by up to 3 % on the KCS (it leaves out the edges under a counter, `wl_min_nh`) and 0.5 to 4 % on the
KVLCC2 at 2 knots (validation/24). The zero-speed near-field drift on these hulls (they lost a quarter to a half of
the waterline before) was wrong and is repaired by it (fnpf-coral validation/28_drift_208; CORAL 192 -> 211, N/m2,
far field and control surface unchanged): KCS 220 stations, free, head waves, surge at w 3 / 4 / 5 rad/s near field
99 / 140 / 396 -> -755 / -2031 / -1412 against the far field's -807 / -2072 / -1425; beam waves, sway 2020 / 9568 ->
14621 / 31603 at w 4 / 5 against 13330 / 30414; KVLCC2 160 stations, head waves, w 4 / 5 / 6: 6 / -414 / -378 ->
-2365 / -2381 / -1728 against -2128 / -2341 / -1692. Now the near field is within 1 - 3 % of the far field in surge on
the KCS above w 3.5 and 2 - 11 % on the KVLCC2, 2 - 10 % in sway. The quadratic QTF's diagonal is this near field. With
`lid` the far field moves by up to 9 % at single frequencies on the KCS with 160 stations (-2132 -> -1946 at w 4.5; 220
stations 2 %): the default lid is coarse in a slender waterline, as above.

`add_lid` changes with it: `panel_mesh::wigley` hulls placed with `append` had 8 of 100 waterline edges (30 x 6 and
20 x 6 side by side; vertices 7e-6 m off z = 0 against 1e-6), so no lid panel was added at all; now 64. The default
lid (one cell per waterline edge) is coarse in a slender waterline: two-body B39 at lambda = L 151.07 with it against
147.20 without, and 148.64 / 148.11 / 147.71 with lids of 384 / 1476 / 5828 panels (`add_lid(0, h)`). Two unit tests
that compared the Rankine method at zero speed with "the exact Green function, lids" therefore had no lid before;
they now ask for none (far below the first irregular frequency), with the numbers they had. Unit test `test_waterline_warped`: a
side whose flare changes along the length, 30 x 6 panels: 30 of 30 edges found (3 without the warp; vertices off
z = 0 by up to 0.0074 of the panel), the same after `append` with a scale and a rotation.

Two triangles instead (coral 371): `panel_mesh::add` cuts a warped quadrilateral with an edge at the waterline, so that the
edge stays at z = 0. This is on for `hydro ... panel` and off for the ships of `resistance`, `seakeeping` and
`hull_propeller` (`cut_warped`; the readers and `wigley` take it as an argument). At zero speed, with the exact Green
function, it brings the near field closer to the far field (KCS 160 stations, free, head waves, w 3 / 4 / 5 rad/s: -7.6 /
-2.4 / -1.2 % -> -4.5 / -1.8 / -0.6 %; the far field stays the same). With speed the far field is wrong with it. KCS 220
stations, Fn 0.26, head waves, added resistance in N/m2, whole -> cut:

| lambda/L | far, held | near, held | far, free | near, free |
|---|---|---|---|---|
| 0.75 | 3367 -> 5334 | 2844 -> 2854 | 2916 -> 3459 | 5158 -> 5216 |
| 1.15 | 3152 -> 5072 | 2982 -> 3006 | 8756 -> 9216 | 15001 -> 15262 |
| 1.5 | 2855 -> 4540 | 3057 -> 3086 | 6688 -> 7739 | 8056 -> 8249 |

The motions change in the fourth digit. Wigley hull with a beam of 0.6 to 1.4 from stern to bow, Fn 0.25, heading 150 deg,
free, far field on 24 x 5 / 48 x 10 / 72 x 15 / 96 x 20 panels: whole 1691 / 1885 / 1952 / 1967, cut 1614 / 1834 / 1930 / -.
A Wigley hull of 60 x 12 panels is cut for a warp of 1e-7 m and changes by 3 %: it is the shape of the triangles, not the
warp, that matters. The free-surface grids are never cut: with the cut `steady_surface` stopped with "degenerate
free-surface panel".

### The Kochin function next to flat waterline panels (`kochin_strip`; coral 211)

The far field's Kochin function is the hull's integral, the Neumann-Kelvin source term q on the free-surface grid and
the waterline's line integral -1/g oint [2 i w U phi + i m U^2 phi + U^2 phi_x] E n_x/|n_h| dl, with phi and phi_x
taken on the hull panel above the edge. Under a stern counter that panel lies in the thin wedge of water between
the hull and the free surface, where phi_x is not resolved (the near field leaves those edges out, `wl_min_nh`).
With `kochin_strip` the free-surface panels S along the waterline edges of hull panels with |n_h| < `wl_min_nh` are
taken without the Neumann-Kelvin condition,

    -int_S (phi_z - kappa phi) E dS  -  1/g oint_dS [2 i w U phi + i m U^2 phi + U^2 phi_x] E n_x dl,

the line integral on the edges between S and the rest of the grid (n out of S, phi and phi_x the mean of the two
panels' values), in place of the waterline's along S and of q on S. S is the row of panels whose boundary edge lies
along such a waterline edge; a waterline edge that S covers in part keeps the rest. phi, phi_x, phi_z at the centroids
from the sources. Both forms are the same Green's identity; they differ by what the grid does not resolve. Off by
default (no result changes without the keyword); at zero speed it does nothing. Verbose prints the number of edges
replaced.

What was measured before it (KCS, 220 stations, Fn 0.26, head waves, lambda/L 1.15, free, m_range 5; sigma; the scratch
build's switches are not in the code):
- The far field of the free ship with the faded flow was 45.1 against the near field's 9.90. The source term q is not
  it: alone it gives 0.31, without it 45.4 (lambda/L 0.5: 0.25 and 19.8 of 19.5). phi_xx across the grid lines in q
  (the lines follow the waterline): 48.2. The unfaded double body and the uniform stream show the same at lambda/L
  0.5 held fixed (13.2 and 5.4 against a near field of 1.6).
- It is the free-surface grid: 12 / 18 / 24 / 30 / 36 panels per wave (dx 0.099 to 0.033 m) give 45.1 / 92.0 / 33.6 /
  17.2 / 9.55 with the faded flow and 17.2 / 18.0 / 9.50 / 4.50 / 4.43 with the uniform stream, the near field 9.6 to
  10.3 throughout.
- It is U^2 phi_x on the waterline: with the surface gradient of the hull's potential in its place 12.3 and 6.1 on 12
  and 24 per wave (uniform stream), without the term 6.1 and 5.5; without it on the edges of panels with |n_h| < 0.7
  only (47 of 210, the counter) 4.7 and 4.0.
- The strip along the whole hull gives the fine grid's value sooner on the KCS (6.05 / 4.48 on 12 / 24 per wave
  against 17.2 / 9.50; limit 4.4) and later on the Wigley hull (60 x 12, Fn 0.3, lambda/L 1.25, uniform stream, Raw
  on 8 / 16 / 24 per wave: 10811 / 8069 / 7654 against the waterline's 7128 / 7292 / 7379): its error is of first
  order in dx, where the waterline's integral on a wall-sided hull is good from the coarse grid on. Hence the strip
  at the flat panels only.

With it (validation/13_kcs/task21_kochin_strip; 10 free-surface panels with 12 edges for 47 of the half hull's 210
waterline edges on dx 0.099 m), sigma free at m_range 5 / 10:

| lambda/L | faded flow, waterline | strip | near field | uniform stream, waterline | strip | near field | exp. |
|---|---|---|---|---|---|---|---|
| 0.5 | 19.5 / 21.3 | 1.44 / 1.73 | 1.82 | 4.81 / 5.79 | 0.89 / 0.99 | 1.78 | 2.5 |
| 1.15 | 45.1 / 49.0 | 6.97 / 7.76 | 9.90 | 17.2 / 18.6 | 4.55 / 4.95 | 9.97 | 11.05 |
| 1.33 | 19.2 / 20.2 | 6.14 / 6.52 | 8.55 | 11.6 / 12.2 | 4.41 / 4.79 | 8.44 | 8.62 |
| 1.5 | 10.5 / 11.5 | 4.47 / 4.80 | 5.84 | 4.71 / 5.73 | 2.78 / 3.16 | 4.87 | 5.7 |
| 2.0 | 2.04 / 2.36 | 1.59 / 1.74 | 2.23 | 1.22 / 1.56 | 0.71 / 0.86 | 1.25 | 1.9 |

lambda/L 1.15, m_range 5, against the grids (waterline -> strip; near field):

| | faded flow | uniform stream | near field (faded) |
|---|---|---|---|
| 12 per wave (dx 0.099 m) | 45.1 -> 6.97 | 17.2 -> 4.55 | 9.90 |
| 18 (0.066 m) | 92.0 -> 6.16 | 18.0 -> 3.93 | 10.27 |
| 24 (0.050 m) | 33.6 -> 5.87 | 9.50 -> 3.84 | 9.72 |
| 30 (0.040 m) | 17.2 -> 5.05 | 4.50 -> 3.75 | 9.72 |
| 36 (0.033 m) | 9.55 -> 5.09 | 4.43 -> 3.70 | 9.62 |
| 160 stations, 12 per wave | 38.0 -> 6.37 | | 9.13 |
| 320 | 49.2 -> 7.53 | | 9.97 |
| 440 | 59.7 -> 9.59 | | 10.04 |

- With the strip the far field of the faded flow is 0.7 to 0.8 of the near field over the wave lengths (before 0.9 to
  11 times), and it no longer jumps with the free-surface grid (6.97 to 5.05 against 9.55 to 92.0).
- It is not converged: it falls with the free-surface grid (6.97 -> 5.09) and rises with the hull's stations (6.37 ->
  9.59 on dx 0.099 m), and it still grows with m_range (by 0.3 to 0.8 from 5 to 10). On the fine grids it is half of
  the near field with the faded flow and 0.36 of it with the uniform stream, where the stream crosses the hull
  along its whole length and the momentum through the hull is not the pressure force (the control surface's section
  above). The agreement of the two in long waves in the uniform stream (4.71 against 4.87 at lambda/L 1.5) was the
  waterline integral's error on that grid: 2.78 with the strip.
- The motions and the near field do not change (they do not use the Kochin function). The near field stays the
  result for the KCS.
- KVLCC2 at 2 knots (validation/24, `kv_160.gdf`, 5 of 151 edges, 2 free-surface panels), Raw far field, waterline ->
  strip (near field): lambda/L 0.3 1720 -> 2421 (1921), 0.5 2326 -> 2460 (2455), 1.0 1845 -> 1854 (2723). At that
  speed the waterline's integral is small and the strip's error is the larger one at lambda/L 0.3: the reason it is
  off by default.

Unit test `test_rankine_kochin_strip` (Wigley 30 x 6, Fn 0.3, uniform stream, lambda/L 1.5; the top panels' |n_h| is
0.991 amidships and 1 at the ends): with `wl_min_nh` 0.7 no panel is flat and Raw is the waterline's to the last
digit (1181.7); with 0.995 the strip runs along the middle half: 1230.6 against 1181.7 on 8 per wave, 1166.5 against
1150.3 on 16; with 1.5 all along: 1997.5 and 1401.4 (on 24 per wave 1227 against 1135).

#### The strip along the whole waterline (`kochin_strip all`; coral 218)

S along every waterline edge, whatever its |n_h|: no line integral is left on the hull. Off by default, `kochin_strip` alone is unchanged.
It is for a far field that grows with the hull mesh. In the double-body flow (faded or not) the m-terms go to the waterline of a flared
section as a power of the depth, and with them phi_x on the hull; the line integral takes phi_x at the centre of the top panel, nearer to
the waterline on every finer mesh. On the KCS's bow shoulder (flare 30 degrees: hull and image make 120 degrees of water, theory
depth^-1/2) the m-terms grow as depth^-0.51. KCS, Fn 0.26, head waves, lambda/L 1.15, faded flow, 3 points, sigma far
(fnpf-coral validation/13_kcs, `task23_station_growth`):

| stations, per wave | `kochin_strip` | `kochin_strip all` | near field |
|---|---|---|---|
| 160, 12 | 4.28 | 5.08 | 8.90 |
| 220, 12 | 4.82 | 5.10 | 9.66 |
| 320, 12 | 5.46 | 5.15 | 9.67 |
| 440, 12 | 7.51 | 5.17 | 9.75 |
| 160, 24 / 36 | 4.28 / - | 3.97 / 3.81 | 8.94 / 8.91 |

- The dependence on the hull mesh is gone (75 % -> 1.8 %), one on the free-surface grid takes its place: the strip's error is of first
  order in dx. Use 24 panels per wave or more, and check it with a second grid.
- It is not the better one on every hull. V sections (L 3 m, B 0.3 m, T 0.1875 m, flare 39 degrees amidships, Fn 0.3, lambda/L 1.5, double body), Raw on
  10 / 20 / 30 / 40 per wave: strip 1825 / 1148 / 987 / 892, line integral 771 / 770 / 758 / 757, which moves by 5 % only when the top panel goes from
  8.3 to 0.13 mm. The strip comes down to the line integral there. Use `all` where the far field grows with the stations.
- Near field and motions do not change. The far field stays 0.4 of the near field on the KCS; this does not explain that.

Unit test `test_rankine_kochin_strip_all` (Wigley 30 x 6, Fn 0.3, double body): Raw 2579.2 as with `wl_min_nh` 1.5, near field 1377.9 as without the
strip (`wl_min_nh` 1.5 spoils it: -2090.9); without `kochin_strip` the option does nothing (1535.3).

### The upwind difference along the grid lines (`fs_points <n>`, 2 - 4, default 3; coral 217)

Up to coral 216 W . grad along the grid lines took Dawson's 4 points upstream. The symbol of that difference has
Re D = (1 - c)^2 (1 - 4 c)/(3 dx), c = cos(k dx): negative for every wave longer than 4.77 panels, which it feeds on the way
downstream. With 3 points Re D = (1 - c)^2/dx, never negative. `fs_points 4` gives the former results. The damping zones keep
their central difference (with `fs_cross` upwind there too, coral 230); the steady solver's `fs_points` (default 4) is a separate option.
- Modified Wigley held fixed (fnpf-coral validation/29_fixed_modified_wigley, slender model, Fn 0.2, lambda/L 1.1), max |phi|
  next to the hull and the centre plane, bow to the end of the grid: 4 points 0.46 -> 10.1, 3 points 0.45 -> 0.65.
- Its added resistance R/(rho g A^2 B^2/L), far / near, 12, 15, 18 panels per wave: 4 points 0.65 / 0.73, 1.21 / 0.62, 4.65 / -0.26;
  3 points 0.41 / 0.82, 0.42 / 0.83, 0.42 / 0.83 (blunt model 0.89 / 1.01 ... 1.60 / 0.73 -> 0.40 / 1.20 ... 0.41 / 1.21). Measured
  (dynamometer) 1.1 - 1.4 and 1.6 - 1.8: the near field is 25 - 40 % low, the far field 60 - 80 %.
- KCS, Fn 0.26, head waves, faded flow, 220 stations, 12 per wave, `kochin_strip`, sigma, 4 -> 3 points:

| lambda/L | near field, free | near, held | far field, free | far, held | heave | pitch/kA |
|---|---|---|---|---|---|---|
| 0.65 | 1.90 -> 1.85 | 1.61 -> 1.57 | 0.89 -> 0.69 | 0.88 -> 0.57 | 0.070 -> 0.071 | 0.040 -> 0.039 |
| 0.85 | 4.65 -> 4.46 | 1.69 -> 1.66 | 2.71 -> 2.09 | 0.70 -> 0.63 | 0.263 -> 0.260 | 0.258 -> 0.263 |
| 1.15 | 9.90 -> 9.66 (measured 11.05) | 1.78 -> 1.76 | 6.97 -> 4.82 | 0.74 -> 0.70 | 1.032 -> 1.033 | 0.509 -> 0.518 |
| 1.37 | 7.93 -> 7.78 | 1.80 -> 1.80 | 5.31 -> 4.49 | 0.78 -> 0.71 | 1.163 -> 1.168 | 0.573 -> 0.591 |
| 1.95 | 2.41 -> 2.30 | 1.88 -> 1.88 | 1.73 -> 1.57 | 0.70 -> 0.68 | 1.014 -> 1.013 | 0.444 -> 0.447 |

  So the near field moves by 2 - 5 %, heave by up to 1.4 %, pitch by up to 3 %, the far field by 9 - 31 %. At lambda/L 1.15 the far field
  is the same on 12, 18 and 24 per wave (4.82, 4.77, 4.83; before 6.97, 6.16, 5.87), but still grows with the hull's
  stations (160 - 440: 4.28 -> 7.51): another cause, not found.
- The numbers elsewhere in this README and in fnpf-coral validation from before coral 217 are with 4 points.
- Unit test (Wigley 40 x 6 held, Fn 0.2, a narrow grid, 10 and 16 per wave): 3 points 547.1 / 282.5 and 556.4 / 288.7, 4 points
  757.6 / 192.8 and 2336.4 / -540.5; 5 points refused.

### The free-surface grid's width at low frequency (`fs_wave <f>`; coral 200)

With the upwind scheme the grid is now at least `fs_wave` (default 0.4) lengths of the longest wave wide (the k2
wave, 2 pi/k2 with k2 = g/(2 U^2) (1 + 2 tau - sqrt(1 + 4 tau))), where that is more than `fs_width` L; `fs_wave 0`:
as before. Verbose says when it widens. Not with the damping zones (they add their own width).

Why: on the default 0.6 L the radiation of low frequencies was wrong. Forced heave of Siregar's single hull (L 2.5 m,
Fn 0.3, 60 x 12; validation/26_two_ships, `grid.sh`), A33 [kg] / B33 [kg/s]:

| we [rad/s] | longest wave [L] | width 0.6 L | 1.0 L | 1.5 L | 2.0 L | 3.0 L | now (default) | test |
|---|---|---|---|---|---|---|---|---|
| 3 | 4.92 | 87 / 151 | 131 / 341 | 110 / 368 | 109 / 363 | 109 / 361 | 109 / 363 (1.97 L) | 95 / 385 |
| 4 | 3.13 | 101 / 288 | 83 / 336 | 82 / 325 | 82 / 325 | 82 / 325 | 82 / 329 (1.25 L) | 64 / 341 |
| 5 | 2.23 | 71 / 336 | 68 / 306 | 69 / 307 | 69 / 307 | 69 / 307 | 68 / 309 (0.89 L) | 56 / 317 |
| 6 | 1.70 | 60 / 282 | 61 / 282 | 61 / 281 | 61 / 281 | 61 / 281 | 60 / 280 (0.68 L) | 51 / 285 |
| 8 | 1.13 | 55 / 208 | 55 / 208 | 55 / 208 | 55 / 208 | 55 / 208 | 55 / 208 (0.6 L) | 48 / 215 |

The width is converged from 0.3 - 0.45 of the longest wave on. The extents ahead and behind do not matter here
(we 3: fs_up 0.3 - 2 L, fs_down 1 - 5 L at width 2.5 L: A33 108 - 113, B33 358 - 365). The lateral panels grow by 5 %
a row, so the cost is small (we 3: 79 x 15 becomes 79 x 31). Beside the wall (`pair 0.3635`), we 3 and 4: B33 528 and
393 now, 523 and 400 on the wide grid used before by hand, 340 and 383 on the old default. Wigley III (L 3 m, Fn 0.3,
48 x 10), old / now / 3 L wide: lambda/L 2.5: B33 322 / 295 / 293, A33 61 / 54 / 55, far-field added resistance 201 /
190 / 191; lambda/L 2: B33 300 / 287 / 287; lambda/L 1.5 (longest wave 1.48 L): unchanged. Results of long waves at
speed computed before coral 200 on the default grid change accordingly (KCS, Fn 0.26, lambda/L 2: the longest wave
2.0 L, so 0.8 L instead of 0.6 L: heave 0.993 -> 1.005, 1.011 on 3 L; the paper's runs have `fs_width 1.0` and do not
change, validation/13_kcs `task18_fs_wave/`).

### Finite depth (`depth <h>`; coral 231)

`seakeeping ... method rankine depth <h>` puts the ship over a flat sea bed. Without the keyword nothing changes: eleven
deep-water inputs (upwind and damping, Fn 0 - 0.25, headings 135 - 180 deg, dense and iterative, `pair`, `ship2`, `steady_wave`,
`neumann_kelvin`, `control`, a database of two headings, `method encounter`) give the files of coral 230 byte for byte.

- Every source has its image about the bed. The steady double body has the images of both z = 0 and the bed: the three
  nearest over the panels, the rest by `bed_images` (within 3e-6/h^2 of direct sums, 20 ns). The same with alternating
  signs for A_inf.
- Incident wave cosh k0(z + h)/cosh k0 h, w0^2 = g k0 tanh k0 h (`wavelengths`, `encounter`, `omega0` of the database).
- Maruo's integral in finite depth: kappa(m) from g kappa tanh(kappa h) = (w_e + m U)^2,
  R = rho/(8 pi) [-int_-inf^k1 + int_k2^k3 + int_k4^inf] sum_(+-) |H|^2 kappa (m - k0 cos beta)/(sqrt(kappa^2 - m^2) T') dm,
  T' = tanh(kappa h) + kappa h/cosh^2(kappa h), H with cosh kappa(z + h)/cosh kappa h for exp(kappa z). Waves ahead of the
  ship below w_e,c, which is less than g/(4 U) and zero at U = (g h)^(1/2).
- The grid's width `fs_wave` counts up to three times in shallow water (times 1 + 2 (2 k h)/sinh(2 k h) of the longest
  wave). Wigley hull below at 1.085 m/s, 20 x 4, `neumann_kelvin`, B33 [kg/s] / B55 [kg m^2/s]:

  | depth, lambda/L | 0.45 of the longest wave | 0.8 | 1.1 (2.2 L) | damping zones | default |
  |---|---|---|---|---|---|
  | 0.25 m, 1.25 | 406 / 173 (0.48) | 454 / 114 | 443 / 117 (1.4 L) | 442 / 118 | 443 / 117 |
  | 0.25 m, 2.0 | 324 / 11 (0.4) | 461 / 139 (0.7) | 446 / 123 | 446 / 121 | 443 / 119 |
  | 0.4 m, 2.0 | 303 / -1 (0.4) | 281 / 118 (0.7) | 348 / 88 | 352 / 95 | 345 / 91 |

- Use the database with `waves depth <h>`; the `hydro` keyword prints a note where the two differ, `seakeeping` one where
  `waves depth` is given and `depth` is not. `excitation fluid` needs a `sample_depth` above the bed (default -1 m).

Measured on the modified Wigley hull (L 3 m, B 0.3 m, T 0.1875 m, a2 0.2; validation/38_finite_depth).

*At zero speed* against the zero-speed solver and its finite-depth Green function (24 x 5 panels, head waves), Rankine / Green:

| h [m], lambda/L | A33 [kg] | B33 [kg/s] | B55 [kg m^2/s] | X1 [N/m] | X3 [N/m] | X5 [N] | held drift, far [N/m^2] |
|---|---|---|---|---|---|---|---|
| 0.25, 0.8 | 40.2 / 37.3 | 471 / 472 | 172 / 177 | 148 / 152 | 476 / 490 | 1541 / 1560 | 197 / 212 |
| 0.25, 1.0 | 51.2 / 47.5 | 504 / 505 | 157 / 162 | 390 / 391 | 1494 / 1511 | 2224 / 2231 | 199 / 211 |
| 0.25, 1.5 | 105.2 / 100.1 | 498 / 508 | 93 / 98 | 602 / 602 | 3432 / 3450 | 2574 / 2572 | 165 / 175 |
| 0.25, 3.0 | 256.3 / 255.6 | 348 / 359 | 20.3 / 21.1 | 479 / 480 | 5198 / 5195 | 1837 / 1843 | 125 / 131 |
| 0.4, 1.5 | 74.7 / 72.2 | 387 / 394 | 72 / 75 | 579 / 578 | 3233 / 3247 | 2417 / 2415 | 165 / 176 |

A_inf: heave 74.63 / 74.65 at 0.25 m, 61.37 / 61.38 at 0.4 m. A33 is 3 - 5 kg high in shallow water (3.7 -> 3.0 with free-surface
panels of 0.02 L instead of 0.03 L); B55 and the drift are off by as much in deep water. `control` is 6 - 54 % off at zero speed,
in deep water too: use far or near there.

*At speed* there is no second solver, so: two radiation conditions, three ways to the added resistance, refinement and the
deep-water limit. U 1.085 m/s (Fn 0.2), lambda/L 1.25, heave and pitch free; added resistance per a^2 [N/m^2]:

| | hull, per wave | A33 | B33 | A55 | B55 | pitch L [rad] | far | near | control 0.12 |
|---|---|---|---|---|---|---|---|---|---|
| deep, double body | 40 x 8, 12 | 39.4 | 292 | 15.4 | 80 | 6.47 | 1138 | 1173 | 1169 |
| 0.25 m, double body | 20 x 4, 6 | 40.3 | 441 | 17.6 | 132 | 4.42 | 693 | 556 | 509 |
| | 30 x 6, 9 | 39.2 | 436 | 17.5 | 130 | 4.47 | 633 | 572 | 514 |
| | 40 x 8, 12 | 38.6 | 433 | 17.4 | 129 | 4.49 | 607 | 569 | 510 |
| 0.25 m, `neumann_kelvin` | 40 x 8, 12 | 40.0 | 436 | 17.9 | 115 | 4.56 | 535 | 477 | 388 |

- The depth (h/T 1.33, Fn_h 0.69) raises the heave damping by half, lowers pitch by 30 % and halves the added resistance.
- Motions change by at most 1.5 % with refinement. The added resistance is less certain: far and near 7 % apart on the
  fine grid, the control surface 10 % below them; it depends on the surface's distance (485, 547, 511 at 0.06,
  0.2, 0.28 on 30 x 6). In deep water the three are within 3 %.
- Upwind and damping zones (20 x 4): A33 40.3 / 39.8, B33 441 / 440, B55 132 / 133, pitch 1.475 / 1.476 rad/m.
- Depth 6 m against deep water: B33 298.5 / 297.6, pitch 2.097 / 2.091, far 1324 / 1318, near 1120 / 1114.
- *Time domain* (database at 0.3 m, 40 encounter frequencies, regular head waves; frequency domain / wave components /
  `excitation fluid` with sample_depth -0.1), heave [m/m] and pitch [rad/m]:

  | w0 [rad/s] | heave | pitch | mean drift [N], a 0.01 m (frequency / time domain) |
  |---|---|---|---|
  | 2.6 | 0.703 / 0.702 / 0.697 | 1.420 / 1.421 / 1.422 | 0.0503 / 0.0504 |
  | 3.4 | 0.465 / 0.465 / 0.469 | 1.895 / 1.899 / 1.896 | 0.1815 / 0.1821 |
  | 4.0 | 0.356 / 0.357 / 0.353 | 2.253 / 2.240 / 2.238 | 0.4657 / 0.4584 |
  | 4.8 | 0.179 / 0.174 / 0.176 | 0.678 / 0.667 / 0.663 | 0.1493 / 0.1532 |

*Against model tests* (DTC container ship 1:89.11, Lpp 3.984 m, T 0.163 m, head waves of lambda/L 0.55, heave and pitch free, 7 m wide
tank; Gourlay et al. 2019, 5th MASHCON; validation/38_finite_depth/dtc). Amplitude at the aft / forward perpendicular per wave amplitude and
phase [deg] ahead of the wave at the centre of gravity:

| | measured | CORAL | other codes |
|---|---|---|---|
| U 0, h/T 2.0 | 0.330, 52 / 0.502, 191 | 0.271, 53 / 0.526, 177 | WAMIT 0.245, 59 / 0.513, 176 |
| U 0, h/T 1.2 | 0.275, 36 / 0.392, 180 | 0.352, 52 / 0.455, 160 | WAMIT 0.349, 59 / 0.439, 158 |
| U 0.872 m/s, h/T 2.0 | 0.282, 22 / 0.342, 133 | 0.283, 18 / 0.325, 119 | FATIMA 0.277, 355 / 0.427, 111 |
| U 0.327 m/s, h/T 2.0 | not published | 0.259, 45 / 0.517, 149 | FATIMA 0.280, 50 / 0.534, 148 |
| U 0.327 m/s, h/T 1.2 | not published | 0.310, 37 / 0.314, 136 | FATIMA 0.352, 37 / 0.293, 135 |

At 0.872 m/s the hull is given at its measured mean sinkage (7 mm); at the rest position the aft amplitude is 0.246. With the tank's walls (a row
of ships 7 m apart in the zero-speed solver) U 0 becomes 0.311, 42 / 0.543, 180 and 0.338, 34 / 0.493, 173. Added resistance at
0.872 m/s, h/T 2.0, 12 panels per wave (Mei et al. 2019, read off a figure; the tests scatter by up to a factor of two above lambda/L 0.9):

| lambda/L | 0.55 | 0.65 | 0.75 | 0.95 | 1.05 | 1.2 |
|---|---|---|---|---|---|---|
| sigma, measured | 2.3 | 3.0 | 4.6 | 4.4 | 3.4 | 3.5 |
| near field | 2.4 | 3.6 | 5.5 | 5.8 | 5.1 | 4.0 |
| far field (`kochin_strip m_panel 2`) | 2.0 | 2.9 | 4.2 | 3.9 | 3.3 | 2.4 |

Over all 15 points computed/measured is 1.06 (near field, scatter a factor of 1.36) and 0.75 (far field, 1.43); in deep water, 6 points,
1.28 and 0.80. At the running position and lambda/L 0.55 the near field is 2.41, measured 2.33 - 2.38. 8 panels per wave are not enough at
lambda/L 0.95 (near 3.5, far 6.0). At h/T 1.2 the measured is 1.6 to 7 times the computed; the waves there are 20 mm high. At 0.327 m/s take the
near field (1.9): the far field is 3.6 with `m_panel 2`, 14.6 without. All on a free-surface grid 1.0 L wide with `beach_width 0.5` (see "The grid's width" below). (The text of coral 232 called the near field 1.5 - 2 times too
high: it had one of its parts, column 27 of the save file, for the near field, column 25.)

Limits: one hull and one wave length compared for the motions in shallow water. Speeds below (g h)^(1/2), more is refused; near it the linear theory fails
earlier (nothing checked above Fn_h 0.69). `steady_wave` and `steady_surface` have the same bed (coral 235; 50 m = deep water to 2e-4).
Sinkage and trim (squat) are not included: give the hull at its running position (`resistance ... depth <h> running_trim`).
`method encounter` remains deep water. A warning where the hull's bottom panels are longer than twice the gap to the bed.

### The walls of a towing tank (`tank <W>`; coral 236)

`seakeeping ... method rankine tank <W>`: walls at y = +-W/2 by the images of every source in them (`coral_panel_images`, with `depth` too; the
double body and the m-terms as well). The free-surface grid ends at the walls: no `fs_width`, no damping zone there, the rows as fine at the wall as the
longest open-water wave needs. One ship on the centre line, head or following waves (oblique ones do not meet the walls' condition). The far
field is Maruo's of open water and is not computed (nan in the file): the added resistance is `Raw_near`; with `database` say `drift near`. No `control`.

- Damping zones at the two ends. A transverse mode (2 pi p/W) can make waves along the tank that are long or, relative to the ship, slow; a zone of one open-water
  wave length throws them back. The zones are as wide, and as much weaker, as these waves need (`coral_panel_rankine.cpp`, `stretch`, from their relative
  group velocities; at most 8 times; the log says how much). DTC, 7 m, zero speed, lambda 2.19 m, third mode 6.4 m long, za / zf with 0.3, 0.6, 1.0, 1.5 L
  before the zones: 0.322, 0.323, 0.323, 0.321 / 0.500, 0.498, 0.500, 0.501 (zones 5.7 times as wide); 0.304 - 0.342 on zones two thirds of that.
- *Energy.* In a tank narrower than the wave only the plane wave travels, so B_jj = (|X_j(0)|^2 + |X_j(pi)|^2)/(4 rho g c_g W). Wigley hull, W 2 m, 0.4 m deep,
  lambda 3.3 m: surge, heave, pitch 3.6, 65.4, 91.7 against 3.9, 62.2, 90.7 from the forces (24 x 5 panels); 3.7, 63.8, 91.4 against 3.9, 62.4, 91.6 (80 x 12).
- *Wide tank.* 24 m at 1.1 m/s = open water on a grid of 12 m: motions 7e-4, near field 1165 / 1167; 2 m wide: motions 30 % different.
- Open water without the word: files byte for byte.
- Cost: the influence matrix takes 4 - 10 times as long (rows of images), 12600 free-surface panels 26 s against 2.3 s; memory as in open water.

DTC in its 7 m tank (fnpf-coral validation/38_finite_depth/dtc, lambda/L 0.55), za / zf as above:

| | measured | open water | `tank 7` |
|---|---|---|---|
| U 0, h/T 2.0 | 0.330, 52 / 0.502, 191 | 0.271, 53 / 0.526, 177 | 0.329, 41 / 0.498, 180 |
| U 0, h/T 1.2 | 0.275, 36 / 0.392, 180 | 0.352, 52 / 0.455, 160 | 0.347, 28 / 0.455, 172 |
| 0.872 m/s, h/T 2.0, running position | 0.282, 22 / 0.342, 133 | 0.283, 18 / 0.325, 119 | 0.272, 19 / 0.316, 117 |
| 0.327 m/s, h/T 2.0 | not published | 0.253, 44 / 0.515, 149 | 0.338, 35 / 0.370, 154 |
| 0.327 m/s, h/T 1.2 | not published | 0.302, 36 / 0.319, 136 | 0.299, 19 / 0.287, 150 |

At 0.872 m/s the walls change the motions by 3 - 4 %, at the low speeds, where waves run ahead of the ship, by up to a third.
Near-field added resistance at 0.872 m/s, 160 stations, 12 per wave, hull at rest position, h/T 2.0:

| lambda/L | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | 1.05 | 1.2 |
|---|---|---|---|---|---|---|---|---|
| sigma, measured | | 2.3 | 3.0 | 4.6 | | 4.4 | 3.4 | 3.5 |
| open water | 2.17 | 2.36 | 3.57 | 5.45 | 6.06 | 5.75 | 5.14 | 4.04 |
| `tank 7` | 2.16 | 2.32 | 3.60 | 5.47 | 5.96 | 5.21 | 4.79 | 4.39 |

Over the measured points computed/measured is 1.05 (factor 1.32) against 1.06 (1.36), 15 points with lambda/L to 1.5 (there 3.58 against 2.44 computed). At h/T 1.2 and lambda/L 0.95 the pitch has a peak in the tank (|xi5| L 4.4 - 4.7
per amplitude, open water 3.1) and the near field there is uncertain: 5.6 with damping zones, 9.7 - 10.4 upwind.

**The grid's width with `depth`** is 1.0 L now where `fs_width` is not given (0.6 L before, still so in deep water). DTC, 0.872 m/s, 160 stations, 12 panels per wave,
half width 0.6 / 1.0 / 1.4 L:

| h/T, lambda/L | za | zf | near field | far field |
|---|---|---|---|---|
| 2.0, 0.55, running position | 0.281 / 0.283 / 0.278 | 0.345 / 0.325 / 0.325 | 2.43 / 2.41 / 2.40 | 1.90 / 1.93 / 1.92 |
| 2.0, 0.75 | 0.642 / 0.656 / 0.657 | 1.269 / 1.272 / 1.271 | 5.95 / 5.57 / 5.65 | 4.31 / 4.28 / 4.30 |
| 2.0, 0.85 | 1.020 / 0.989 / 0.990 | 1.656 / 1.620 / 1.618 | 6.40 / 5.94 / 6.06 | 4.61 / 4.34 / 4.31 |
| 2.0, 1.2 | 1.480 / 1.488 / 1.518 | 2.063 / 2.035 / 2.052 | 4.23 / 4.01 / 4.03 | 2.56 / 2.40 / 2.36 |
| 1.2, 0.55 | 0.228 / 0.212 / 0.215 | 0.214 / 0.192 / 0.178 | 2.55 / 2.22 / 2.05 | 3.06 / 2.76 / 2.49 |

At h/T 2.0 1.0 L is within 3 % (motions) and 2 % (added resistance) of 1.4 L. At h/T 1.2 and lambda/L 0.55 it seemed not enough: that was the
damping zones, below (the table has `beach_width 0.25`). The tables above are on 1.0 L since 2026-12-27 (on
0.6 L before: zf 0.345 in the third row of "Finite depth", 5 % low now; the mean of the near field 1.10). Deep water: 0.6 -> 1.0 L changes the near field by up to 7 % (lambda/L 1.2),
heave and pitch by up to 3 % and 5 %.

**The damping zones with `depth`: `beach_width 0.5` or more** (see "How much a damping zone returns"; the text of coral 239 blamed the depth alone). h/T 1.2, lambda/L 0.55:

| condition | grid before the zones | za | zf | near field | far field |
|---|---|---|---|---|---|
| zones 0.25 | 1.0 / 1.4 / 1.8 L | 0.212 / 0.215 / 0.208 | 0.192 / 0.178 / 0.175 | 2.22 / 2.05 / 1.96 | 2.76 / 2.49 / 2.54 |
| zones 0.5 | 1.0 / 1.4 L | 0.198 / 0.197 | 0.166 / 0.166 | 2.06 / 2.09 | 2.55 / 2.50 |
| zones 1.0 | 1.0 L | 0.197 | 0.164 | 2.07 | 2.42 |
| upwind | 1.0 / 1.4 L | 0.206 / 0.199 | 0.165 / 0.165 | 2.02 / 2.01 | 1.71 / 1.70 |

lambda/L 0.65 changes by about as much (zf -8 % at h/T 1.2, -7 % at 2.0; near field -12, -11 %), 0.75 - 1.5 by 5 % or less, deep water by 3 % or less. The far field at lambda/L 0.55 is not converged with zones
(2.3 - 3.0 with refinement, upwind 1.7 - 1.8): take the near field. A free-surface panel at 0.4 of the hull's waterline panel spoils the near field with zones (2.55; 2.15 on a finer hull): the warning counts.
validation/38_finite_depth/dtc.

**Far field below near field** (validation/39_far_near_dtc): on the DTC the difference does not come from the meshes. Held, lambda/L 0.75, far / near 1.07 - 1.18 / 1.66 - 1.70 on
hulls of 60 - 160 stations and 8 - 15 panels per wave; at zero speed 0.87 / 0.87. It is the fade at the bow: free far / near 3.66 / 5.07 with both fades, 4.22 / 5.33 with the
bow's alone, 5.49 / 6.22 with the stern's alone, 6.20 / 6.53 with none, 2.86 / 4.60 with `neumann_kelvin`. A base flow that crosses the hull carries momentum the two
formulas count differently. Without the fade both are further from the experiment (4.6): keep the fades and take the near field.

### The near field with roll and yaw free (2026-12-24; coral 227)

The rotation of the first-order force, mean (alpha x F1)_x, takes F1 = m a_G. The code took F1 - alpha x (0, 0, rho g V) up to
coral 226: this leaves -rho g V mean(xi4 xi6) in the force along x, which the second-order rotation of the hull in its hydrostatic
pressure cancels (R + R^T = alpha alpha^T - |alpha|^2 at second order; the zero-speed solver has that term). Zero in head
waves and with roll or yaw held: every KCS, KVLCC2 and Wigley result of the validation folders has `free 3 5` or `3 4 5`, none
changes. With all modes free, Wigley hull 3 x 0.3 x 0.1875 m (40 x 8 panels but where given), cog -0.08 m, heading 150 deg, Raw [N/m^2]:

| case | roll [rad/m] | far | near before | near now |
|---|---|---|---|---|
| U 0, lambda/L 1, kxx 0.12 m (30 x 6) | 2.8 | 103.5 | 69.1 | 94.4 |
| kxx 0.14 m | 9.2 | 153.8 | -76.5 | 126.4 |
| kxx 0.15 m | 27.9 | 440.9 | -1154.3 | 351.1 |
| kxx 0.16 m | 5.5 | 99.3 | 54.0 | 96.3 |
| Fn 0.2, lambda/L 1.25, kxx 0.10 m (fs_phizz) | 4.6 | 873.7 | 377.9 | 675.7 |
| kxx 0.12 m | 9.9 | 796.6 | 43.3 | 718.4 |
| kxx 0.20 m | 0.56 | 681.1 | 603.8 | 592.9 |

The rest at the resonance (kxx 0.15 m: 0.80 of the far field; 0.81 on 40 x 8 and on 56 x 10) is the near field's own: the zero-speed
solver's near field is 0.77 (40 x 8) and 0.79 (56 x 12) of its far field at its resonance (kxx 0.14 m). Unit test
`test_rankine_near_roll` (one ship, `ships`, `pair`): the old term fails it (-1947 against the far field's 700).

### The near field in the ship's axes (`near_body`; coral 228)

Raw_near takes the motion through the first-order pressure, -delta . grad p1, on the mean hull; p1 has W . grad phi and phi carries
the m-terms' gradient of W, so the term holds second derivatives, and at a full stern it grows with the hull mesh. With
`near_body` the force is integrated at the points that move with the hull (formulas in `coral_panel_rankine.h`): the unknown is
psi = phi + delta . W with dpsi/dn = n . d(delta)/dt, the waterline strip, |grad psi|^2/2 - d(delta)/dt . grad psi,
d(delta)/dt . (alpha x W) and the rotation of the first-order force. The motions, A, B, X and the far field are untouched; Raw_near,
Raw_near_fixed and the database with `drift near` take it. It needs W . n = 0 on the hull: refused with `neumann_kelvin`,
`uniform_fade`, `near_fade`, `steady_wave`, and with `pair`, `ship2` and flexible modes. Off by default.

KVLCC2, Fn 0.1423, head waves, unfaded, fs_phizz + fs_cross + steady_restoring, 12 per wave, sigma = R/(rho g a^2 B^2/L) on
160 / 220 stations (fnpf-coral validation 31; measured: mean and range of the facilities):

| lambda/L | Raw_near | near_body | far | measured |
|---|---|---|---|---|
| 1.0 | 8.58 / 9.62 | 7.64 / 7.82 | 6.73 / 5.94 | 6.20 (5.35 - 7.20) |
| 1.2 | 11.62 / 12.33 | 10.98 / 10.99 | 8.53 / 7.84 | 7.50 (5.25 - 9.45) |
| 1.4 | 7.96 / 9.06 | 7.80 / 8.08 | 7.19 / 6.18 | 4.40 (2.95 - 5.90) |
| 2.0 | 2.52 / 3.21 | 1.55 / 1.53 | 1.51 / 0.98 | 0.70 (0.55 - 1.15) |

(lambda/L 1.0 run again with the option: 11587 and 11854 N/m^2, the trial's digits; the rest from the trial.) So the growth with the mesh
falls from 6 - 27 % to at most 4 %, but the converged value stays 26 - 84 % above the measurement at lambda/L 0.9 - 1.4: `near_body` is a
mesh-independent near field, not a better agreement. On the KCS without a fade it does not converge either (11.1 / 23.2 / 8.0 on
160 / 220 / 320 stations at lambda/L 1.15), one edge at the stem carries half of the 220-station value: there the fade stays needed,
and with it Raw_near.

The two are the same integral only at U = 0. At speed both leave out the mean second-order potential, W . grad phi_2 on the mean hull
and W . grad psi_2 on the moving one, and these differ by the products of the motion and the first-order flow; Raw_near also leaves out
the steady pressure's second derivatives. Measured on a Wigley hull with the beam growing 0.6 to 1.4 times from stern to bow, head
waves, lambda/L 1.25, heave and pitch free [N/m^2]:

| Fn | hull | far | Raw_near | near_body | difference |
|---|---|---|---|---|---|
| 0 | 24 x 5 / 40 x 8 / 56 x 12 | 46.9 / 48.2 / 48.6 | 43.2 / 46.6 / 47.1 | 38.7 / 43.7 / 45.1 | 4.5 / 2.9 / 2.0 |
| 0.10 | 40 x 8 | (683.9) | 68.6 | 110.1 | 42 |
| 0.18 | 40 x 8 | 1055 | 1069 | 1185 | 116 |
| 0.25 | 24 x 5 / 56 x 12 | 3575 / 4159 | 3984 / 4422 | 4129 / 4939 | 144 / 517 |
| 0.30 | 40 x 8 | 8533 | 9973 | 11099 | 1126 |

At U = 0 the difference goes with the mesh, at speed it stays and grows with the speed: on this hull near_body is 12 - 30 % above the
far field, Raw_near 1 - 17 %. (The far field at Fn 0.10 is not usable, held 688 against 392 of the near field: tau 0.27, close to 1/4.)

Wigley III (60 x 12), Raw_near and near_body [N/m^2]: U 0, lambda/L 1.0 147.0 / 145.8; Fn 0.2, 1.108 2828 / 2829; Fn 0.3, 1.25
8068 / 8413. Heading 150 deg, all modes free (40 x 8), Fn 0.2, lambda/L 1.25: roll 4.6 rad/m 675.7 / 673.6 (far 873.7), roll 9.9
718.4 / 750.3 (far 796.6). Unit test `test_rankine_near_body` (the hull with the growing beam, all
modes free, heading 150 deg: Fn 0 within 2 % of the held force, Fn 0.25 within 15 %; the refusals).

### The added resistance a third way: the control surface (`control <c>`; coral 197)

`control <c>` adds the mean force from the momentum through a vertical surface about the ship, c L from the waterline
(ahead of the stem, behind the stern, to the side), down to `control_depth`/k of the longest wave (default 7). The
surface follows the free-surface grid's lines through the panel centroids; phi and grad phi on it from the sources.
With n out of the surface, zeta = -(-i w phi + W . grad phi)/g and R = -F_x:

    F_x = int [rho/4 |grad phi|^2 n_x - rho/2 Re(phi_x conj phi_n)] dS - oint [rho g/4 |zeta|^2 n_x + rho/2 (W . n) Re(zeta conj phi_x)] dl

For the uniform stream the line integral is -(rho/4g) oint (w^2 |phi|^2 - U^2 |phi_x|^2) n_x dl, which is what the
free surface between the hull and the surface leaves of the stress integral of a harmonic phi with the Neumann-Kelvin
condition: the result does not depend on the surface as long as the free-surface condition holds on the grid. With
the double-body flow the mean second-order potential's terms are left out (verbose prints how far W is from the
uniform stream on the surface: 2 % of U at 0.1 L for the Wigley hull). `pair`: a surface about each ship (the inner
side at most half way to the centre plane) and one about the water between them, which holds no body and must give
zero. Output: Raw_ctrl Raw_ctrl_fixed after the other columns (pair: of ship B and of the water between as well).

Measured (Wigley III, 48 x 10, head waves, lambda/L 1.5; validation/26_two_ships section 5), N/m2:
- Zero speed, held: 247, 250, 254 from surfaces 0.1, 0.2, 0.3 L away and 252 from the first grid line (finer depth
  quadrature: no change); the far field 200, the near field 205, the wave-Green panel solver 207 (far) and 207 (its
  control surface). So 20 % high, whatever the hull's mesh (24 x 6: 251; 80 x 16 on dx 0.06 m: 240). Boxes with no
  body in them give -0.7 and -0.5 ahead of the bow (their two terms 150 each) and 0.3 to 13 beside the hull (terms of
  1400); the first-order mass balance between the hull and the first grid line closes within 2 %. Free: 11.4 against
  17.0 (far) and 15.6 (near).
- Fn 0.3, uniform stream: the result depends on the surface. Free 557, 654, 734, 809 at 0.005, 0.05, 0.1, 0.2 L (near
  field 1167, far field 1175), held 510, 472, 442, 391 (near 256, far 133); on dx 0.045 m 585 and 748 at 0.005 and
  0.2 L. The discrete free-surface condition (the upwind difference of W . grad along the lines) does not keep the
  momentum: the pair's box between the ships gives 296, 115, 90 on dx 0.081, 0.045, 0.030 m (free; held -37, -36, -17).
- Fn 0.3, double-body flow, 0.1 L: 1296 against 1619 (far) and 1519 (near); 80 x 16 panels on dx 0.045 and 0.030 m:
  1165 and 1143 against 1603 and 1557 (far), 1465 and 1445 (near).

Why it is off, and what it can decide (momentum budget with the fields sampled 3 x 3 per panel; the same case):
- Zero speed, held: the stress integral on the hull itself gives 212 (|grad phi|^2 -45, waterline 249, flow through the
  panels between their centroids 8): the near field's 205. The free-surface condition holds at the centroids only,
  and in the half panel next to the hull it does not (the hull's source sheet ends at the waterline): that strip
  gives 28 - 36, the rows beyond under 1 each. 212 + 28 = 240 against the surface's 247 - 252. The 20 % are the
  free-surface panels at the waterline, not the hull's pressure.
- Fn 0.3, uniform stream: the surface gives the momentum through the mean hull, which is not the pressure force
  there, the stream crossing the hull (W . n not zero): held, stress integral 455 (with the free surface's residual
  448, surface 442) against the pressure's 256 and the far field's 133; free 780 (801; 734) against 1167 and 1175; the
  pair free 1143 (970; 864) against 619 and 1826. Three different quantities; it decides nothing.
- Double-body flow: near the hull the mean second-order potential's terms are missing, away from it the free surface's
  residual grows (single ship 1363, 1303, 2187 at 0.1, 0.25, 0.45 L on a wider grid).
So the control surface is no judge at speed, and it is not the default. One thing is left of it: the momentum through
a surface about both ships and the water between them goes from the single ship to the pair as the far field does
(0.90, 0.97, 0.94 of the single ship's at 0.1, 0.25, 0.45 L; far field 0.98, near field 0.18).

The close pair (centre planes 1.2
m apart, per ship, far / near / control, in brackets the box between the ships):

| | single | pair | pair / single |
|---|---|---|---|
| Fn 0.3 (80 x 16, dx 0.030 m) | 1557 / 1445 / 1143 | 1414 / 376 / 1183 (76) | 0.91 / 0.26 / 1.03 |
| Fn 0.3 (48 x 10, dx 0.081 m) | 1619 / 1519 / 1296 | 1582 / 278 / 987 (305) | 0.98 / 0.18 / 0.76 |
| Fn 0.25 | 885 / 746 / 613 | 1777 / 828 / 1166 (320) | 2.01 / 1.11 / 1.90 |
| Fn 0.2 | 529 / 389 / 387 | 871 / 320 / 584 (77) | 1.65 / 0.82 / 1.51 |
| Fn 0.3, heave alone free | 1002 / 1023 / 750 | 2439 / 988 / 1997 (139) | 2.43 / 0.97 / 2.66 |
| Fn 0.3, pitch alone free | 3133 / 3250 / 3348 | 4079 / 2599 / 3689 (433) | 1.30 / 0.80 / 1.10 |

The near field of the close pair was looked at term by term (heave alone free): the elevation at the hull's waterline
is that of the free surface beside it within 5 - 10 % on both sides, bow to stern; on the inner side it rises to 2.1
at x = -0.8 m, where ship B's waves arrive (1.5 on the outer side, 1.3 alone). Its terms are what the linear solution
gives; refining does not change them (80 x 16: near field 329 and 376 on dx 0.045 and 0.030 m, far field 1373 and
1414). Held fixed near and far field agree (140 / 150), at zero speed too; the difference of about 1300 N/m2 needs
speed and motion, and heave alone shows it (no rotation term).
Not found. A candidate was tried: the pressure -rho W . grad phi2 of the mean second-order potential, which the near
field leaves out (coral_panel_rankine.h) and the momentum of the far field holds. For the ship held fixed (hull
condition zero) phi2 was solved on the same grid: W . grad (W . grad phi2) + g phi2_z = -[W . grad (|grad phi|^2/2) +
Re(zeta conj d/dz (D^2 phi + g phi_z))/2] on the free surface (D = -i w + W . grad; the forcing from phi and grad phi
at z = 0 and three depths below the centroids, 1e-3 of its largest value ahead of the ship), upwind as the steady
problem. Its added resistance, Fn 0.3, lambda/L 1.5: -66 (48 x 10, dx 0.081 m; -66 and -60 with the depths halved and
doubled), -79 (dx 0.045 m), -73 (80 x 16, dx 0.045 m); uniform stream -41. The term is not small (a quarter of the
near field's 301), and it goes toward the far field's 144, but it closes less than half of the 157; the steady pressure
on the strip that the mean second-order elevation wets adds +7 to +14. For the held pair it goes the wrong way: 1.2 m
apart -106 where near and far field already agree (140 / 150), 2.4 m apart -73 (302 / 146). So it is a term the near
field lacks, of 70 - 100 N/m2 for the held ship, and not what separates near and far field. The moving ship needs
phi2's hull condition as well; not done, the trial code is not kept. For the close pair the far field (`raw`, the
pair together) is the one to use; the reason for the near field's difference stays open.

### The steady wave in the base flow (`steady_wave`; coral 207)

`seakeeping ... method rankine steady_wave [sw_fs_per_wave <n>] [sw_points <n>] [sw_fade]` (one speed): the Rankine
solver runs Dawson's method (coral_panel_resistance) on the same hull at that speed and adds the wave perturbation's
velocity to the double-body flow, W = W_db + grad phi_w, on the hull (centroids and the two points off it: m-terms,
pressure, near field; grad phi_w . n = 0 there) and on the free surface (its horizontal part, bilinear from Dawson's
centroids, zero upstream, faded over the last tenth of Dawson's grid): free-surface condition and incident-wave forcing.
Still on z = 0 and the mean hull; the steady elevation, the running position and the steady wave's own second-order
terms are left out (FATIMA, Sadat-Hosseini et al. 2015, has them). Dawson's grid at least as large as the Rankine grid
(and 0.75 / 1.5 / 0.6 L), 24 per transverse wave, `sw_points` 3 by default (with 4 points, short waves grow far behind
the stern on fine grids: Wigley Fn 0.15, 36 U at 1.8 L behind the stern against 0.14 U at the hull). With
`fade_potential` the wave part is unfaded unless `sw_fade`.

Unit test (Wigley III 30 x 6, Fn 0.3): |grad phi_w| up to 0.146 U on the hull, its normal part 0.000 of that; off the
hull within 0.016 of the centroid value; on z = 0 the interpolation within 0.014 of the sources' value, continuous
(5.9e-6), zero upstream, symmetric; head waves λ/L 1.5: heave and pitch change by 0.7 % at Fn 0.3 (heave 1.008 ->
1.015, experiment 1.01 - 1.05), 0.3 % at Fn 0.15; another speed refused.

KCS (IIHR model, Fn 0.26, 220 stations, faded flow; validation/25_steady_wave): Dawson 6200 + 7332 panels in 3.4 s,
sinkage 13.6 mm and trim 0.149 deg bow down (measured 13.9 mm, 0.169 deg). It does not explain what it was built for:

| | measured | without | steady_wave |
|---|---|---|---|
| following waves, pitch λ/L 1.25 / 1.5 / 2.0 | 0.23 / 0.33 / 0.54 | 0.352 / 0.493 / 0.757 | 0.341 / 0.467 / 0.717 |
| head waves, σ λ/L 0.5 | 4.5 | 1.84 | 1.83 |
| head waves, σ λ/L 1.25 on 160 / 220 / 320 stations | 9.4 | 12.2 / 13.0 / 13.5 | 11.5 / 10.0 / 7.2 |

The unfaded wave part makes the near field mesh-dependent (the bulb and the stern end, as the unfaded double body);
with `sw_fade` everything stays within 1 - 3 % of the run without it. An option for studies, not the default.

### Dawson's operator in the free-surface condition (`fs_dawson`; coral 210)

`seakeeping ... method rankine fs_dawson`: linearising the free-surface condition about the double body W gives,
besides -w^2 phi - 2 i w W . grad phi + W . grad (W . grad phi) + g phi_z, the term (W . grad W) . grad phi
(= 1/2 grad |W|^2 . grad phi on z = 0), which the solver left out. With it the operator along a streamline is
Dawson's, d/dl (Phi_l^2 phi_l) + g phi_z, and the zero-frequency radiation problem is the hull-displacement
derivative of Dawson's linear problem. The term goes into the dense and the iterative operator (and the near-field
preconditioner), twice W . grad W into the incident wave's forcing, and into the Kochin data. Off by default.

Unit test (Wigley III 30 x 6, Fn 0.3): head waves λ/L 1.5 heave 1.008 -> 1.020, pitch 1.175 -> 1.178 (measured heave
1.03); λ/L 1.0 heave 0.894 -> 0.899 (0.97); dense and iterative within 4.6e-7; about the uniform stream nothing
changes.

KCS (IIHR model, Fn 0.26, 220 stations, faded flow; validation/26_fs_dawson): head waves heave +1 to +2 %, pitch
unchanged, σ +1 to +11 %; following waves λ/L 1.25 / 1.5 / 2.0 pitch 0.352 / 0.493 / 0.757 -> 0.353 / 0.494 / 0.758
(measured 0.23 / 0.33 / 0.54), A33 and A55 near τ = 1/4 within 1 %. A correction of the linearisation, not the cause
of the following-wave pitch.

### The transfer term on z = 0 (`fs_phizz`; coral 212, the default since coral 224; `no_fs_phizz` without it)

`seakeeping ... method rankine`: the linearisation about a steady flow Phi transfers the kinematic condition to
the steady surface with the term eta d/dz (Phi_x zeta_x + Phi_y zeta_y - Phi_z); about the double body on z = 0 this is
-Phi_zz eta, and with eta = -(-i w + W . grad) phi/g the condition gains -Phi_zz (-i w + W . grad) phi (Bunnik 1999,
eq. 1.12, "transfer term"; with `fs_dawson` the condition is Nakos and Sclavounos's double-body linearisation).
-Phi_zz = div_h W, taken as -W_z(x, y, h)/h (W_z is odd in z; h 1e-3 of the panel's size); zero about the uniform
stream. In the dense and the iterative operator, the preconditioner, the incident wave's forcing and the Kochin data.
`no_fs_phizz` gives the former results to the last digit; `fs_phizz` is still accepted.

Why the default (fnpf-coral validation/34_fs_defaults; rms deviation from the experiment without -> with it, in %): KCS Fn 0.26 head waves
heave 9 -> 10, pitch 5 -> 4, σ 16 -> 7; Fn 0.40 heave 6 -> 2, pitch 12 -> 15, σ 6 -> 13; IIHR model mu 45 heave 26 -> 29, pitch 9 -> 11, mu 135
heave 8 -> 5, mu 180 heave 6 -> 8, pitch 48 -> 50; RIOS heave 19 -> 20, pitch 15 -> 13, σ 34 -> 29; Wigley III Fn 0.3 heave 5 -> 7, pitch
12 -> 14, σ 24 -> 26. It conserves energy (below) and mends the added resistance in short waves (KCS λ/L 0.5 -31 -> -11 %); the motions do not
get better on the whole. `fs_cross` stays off (what made it fail on RIOS is fixed in coral 230, below).

Timman and Newman's relation as a check (2026-12-28; fnpf-coral validation/35_two_ships_mctaggart, section 7): two Wigley hulls of 188 and 124 m abreast, 6.18 m/s, head
waves of 122 m; the force on mode i by mode j against that on j by i, 15 pairs of heave, roll and pitch: rms difference 8.8 % of the diagonal -> 2.5 %. The frigate of the
model tests beside the supply ship: heave 0.59 -> 0.74; with the uniform stream, consistent too, 0.70.

Unit test (Wigley III 30 x 6, Fn 0.3, λ/L 1.5): heave 1.008 -> 1.070 (measured 1.03), pitch 1.175 -> 1.165, Raw 1561 ->
1283; dense and iterative within 4e-7; about the uniform stream nothing changes.

KCS (IIHR model, Fn 0.26, 220 stations, faded flow; fnpf-coral validation/27_steady_surface): following waves λ/L
1.25 / 1.5 / 2.0 pitch 0.352 / 0.493 / 0.757 -> 0.367 / 0.501 / 0.727 (measured 0.23 / 0.33 / 0.54), heave +24 / +13 / +5 %;
head waves λ/L 1.25 heave unchanged, pitch +3 %, σ +8 %.

Energy (2026-12-23, fnpf-coral validation/30_far_near_energy): with this term, and only with it, the condition about the double body
conserves energy (D^2 phi + div_h W D phi + g phi_z = 0), and Maruo's formula for the far-field added resistance uses that balance in place
of the interaction with the incident wave. Without it both fields of the held ship are too low: thin Wigley hull (B/L 0.0125, Fn 0.3) far / near
3.45 / 5.82 -> 7.29 / 8.68 N/m2, the balance's error -2.5 -> -0.001 of 8.7; KCS σ (near field, faded flow, λ/L 0.5 / 1.15 / 1.33 / 1.5 / 2.0)
1.72 / 9.66 / 8.49 / 5.77 / 2.12 -> 2.23 / 10.60 / 8.60 / 5.75 / 2.08 (measured 2.5 / 11.05 / 8.62 / 5.7 / 1.9). No gain on Wigley III against Journee.

### W . grad along the stream (`fs_cross`; coral 219, 225)

`seakeeping ... method rankine fs_cross`: the free-surface condition has (W . grad)^2 phi. Without the option it is taken along the grid line,
|W| d/dl (|W| phi_W), as if the stream followed the line (Dawson's). The lines are the waterline moved outwards; at a blunt bow the stream
crosses them, an error that does not fall with the grid. With the option the difference's upstream points are where the line through the panel
centre along W meets the grid's columns i - 1, i - 2 (`fs_points`), the values there interpolated between the rows (three-point, in the distance
from that line). Where one of these points is not on the water (more than half a cell inside the hull or outside the grid) the grid line as before
(0 - 4 of 20000 points on the KVLCC2). The same upwind difference with the damping zones, in place of their central one (coral 230). Also W . grad W
(the incident wave's forcing) and the Kochin data (there phi_xx along x), both central. Uniform stream too. One ship; not with `pair`, `ships`, `steady_surface`. Off by default (then the results are
the former ones to the last digit).

Measured with `fs_phizz` (validation/30_far_near_energy), without -> with (coral 219; the upwind rule of coral 230 moves the near field of the
blunt hull by up to 2 %, of the KCS by up to 0.7 %; KVLCC2 not run again):
- Kashiwagi's blunt modified Wigley, Fn 0.2, λ/L 1.1, R/(ρgA²B²/L): free, far / near 5.81 / 9.70 -> 9.16 / 9.26 (dynamometer 8.7 - 9.7), held 0.91 / 1.82
  -> 1.41 / 1.74; the error of the energy balance -0.18 -> -0.03. Slender one: free 10.91 / 13.06 -> 11.65 / 12.85 (11.5 - 12).
- KVLCC2, Fn 0.142, λ/L 0.7, unfaded: the balance's error -0.40 -> +0.03 of its |H|² part; near field σ 3.18 - 3.22 on hulls of 100 - 220 stations and 8 -
  18 panels per wave (measured 3.00, 2.35 - 3.90).
- KCS, Fn 0.26, faded flow: the near field moves by at most 1.4 % (λ/L 1.15: 10.60 -> 10.47), the far field comes up from 6.2 to 7.4 and no longer falls
  with the grid (24 per wave: 4.9 -> 7.1).
- Without `fs_phizz` it does little (KCS λ/L 1.15: 9.66 -> 9.56). Use the two together.
- Where the ship moves (KVLCC2 λ/L 0.9 - 1.4, unfaded) σ stays 40 - 80 % above the measurement; there it grew with the hull mesh without the option
  (with it only 160 stations were run): not this term.

Coral 230: the option failed with the damping zones (RIOS bulk carrier, Fn 0.18, tau 0.42 - 0.57; σ at λ/L 1.25 on 12 / 16 / 20 per wave 7.05 / 412 /
7.33; fnpf-coral validation/34_fs_defaults). Cause and change:
- The zones' central difference has no damping, not even for waves of 2.5 - 3 panels, which it carries as free waves (most of the short-wave power on
  RIOS is at 0.71 and 0.80 of the Nyquist wave number). Along the grid line it neither damps nor feeds them; interpolated between the rows it feeds them. Worst
  where the stream leaves the hull (the faded flow at the stern): the upstream point is inside the hull, was dropped, and the difference was a downwind one
  (eigenvalues of W . grad down to -0.85 U/dx, source strength there 465 against 32). Without that alone σ is 6.6 / 6.5 / 9.2: the damping is what is missing.
- The upwind difference of `fs_points` is taken with the zones too; σ 5.89 / 5.86 / 5.84, far field 5.31 on all three; λ/L 1.5
  3.41 / 3.30 / 3.20, 2.0 0.52 / 0.50 / 0.49 (`fs_phizz` alone: 6.32 / 6.08 / 6.25, 3.37 / 3.26 / 3.44, 0.50 / 0.51 / 0.48). Along the grid line the
  two differences give the same σ (6.10 central, 6.09 upwind; small grid).
- The rows for the interpolation are one grid line's for both upstream columns, not the nearest to each point (a wave of two rows grew by up to 30 % per
  column between them), and all upstream points must be on the water, else the grid line.
- Without the option the results are the former ones to the last digit. With it and tau above `damping_tau` only the rows' rule changes them.

Unit tests. `test_fs_stream_weights`: a grid about a blunt waterline with a stream through the hull: the grid line only where an upstream point is not
on the water; a linear field exact; a wave of two rows after 25 columns 1.6 of its start (530 before). `test_rankine_fs_cross` (blunt hull 48 x 8, 10
per wave): free, far / near 5.48 / 9.90 -> 8.80 / 9.63; with the damping zones 9.04 / 9.91 (coral 219: 14.98 / 10.14); dense and iterative within 2e-6; Wigley III heave 1.069 -> 1.075, pitch unchanged; refused with `pair`.

### The linearisation on the steady wave surface (`steady_surface`; 2026-12-21, not yet committed)

`seakeeping ... method rankine steady_wave steady_surface`: the free-surface panels on Dawson's elevation zeta_s and
Newman's combined condition about the steady flow there (Bunnik 1999, eq. 1.12; three-dimensional derivatives: the
double body by central differences, the steady wave from `dawson_solver::surface_field` with Laplace for the vertical
ones; contains fs_dawson and fs_phizz); the hull wetted up to zeta_s (`hull_band`: vertices within `ss_band` of the
waterline moved along the sections), the base flow there from the hull at rest. Not yet consistent: the far field on the
hull at rest and z = 0, the near field's strip at z = 0.

Unit test: the band on a flared plane side to round-off; with zeta_s = 0 (no steady wave) it gives fs_dawson + fs_phizz
within 0.1 % (Wigley III Fn 0.3 λ/L 1.5); dense and iterative within 7e-7. Wigley III with the steady wave: heave 1.095
-> 1.083, pitch 1.169 -> 1.184 (measured 1.03, 1.19 - 1.23). KCS (Fn 0.26, task17 setting; fnpf-coral
validation/27_steady_surface): following waves λ/L 1.25 / 1.5 / 2.0 pitch 0.356 / 0.479 / 0.697 -> 0.348 / 0.479 / 0.702
(measured 0.23 / 0.33 / 0.54); head waves λ/L 1.25 pitch +3 %, σ 11.2 -> 8.2 (measured 9.4).

`ss_freeboard <mesh>` (the hull meshed above the still water level too): the hull cut at zeta_s (`hull_cut`: vertices
within 2 % of the waterline panels' size put on the surface, edges cut where they cross it, per panel the mask of its
waterline edges) instead of the band; the double body stays on the hull at rest, the base flow on every cut panel as
on a moved one; the Kochin function on the cut panels lowered to z = 0. With `steady_nonlinear` (and in resistance with
a freeboard mesh and `nonlinear`) the nonlinear steady flow cuts it at its wave each step, and Dawson's grid follows the
cut waterline. Unit test: a flared side cut to round-off (area, waterline edges, no slivers at the snap); Wigley Fn 0.3
nonlinear Cw 1.579e-3 cut, 1.604e-3 band; Wigley III steady_surface heave 1.087 / 1.084, pitch 1.188 / 1.191 (cut /
band). KCS following waves λ/L 1.5 on Dawson's wave: pitch 0.489 cut, 0.480 band.

The dry transom (`solve_nonlinear` on the cut hull): the aft-most plane's panels facing aft taken out (`dry_transom`);
where the hull ends at an open edge below the wave, the grid's column boundary moved onto it, the lines behind not
shifted, and per line a transom point behind the edge (elevation z_t, Bernoulli's row, the line's differences starting
there); the wave at the hull ahead of the transom taken beside it. The transom's lines are fixed by the geometry (behind
the transom's plane), z_t = min(the edge's z, the wave beside the transom). `nl_tol` of the Rankine input. Unit test: a box's aft
face taken out with its masks. KCS (nl_relax 0.5): the change falls to 1.3e-3 m in 8 steps (as on the band's hull), then
grows by about 1.8 per step and breaks at step 15 (not converged to nl_tol 1e-4; the motions below are from step 8 with
nl_tol 4e-4); R 6 - 12 N (band 26 N). Pitch in following waves λ/L 1.25 / 1.5 / 2.0 on that flow 0.349 / 0.487 / 0.711 (linear wave 0.348 /
0.479 / 0.702, band 0.425 / 0.604 / 0.925, measured 0.23 / 0.33 / 0.54).

## Accuracy and cost

- Against Capytaine 3.0 on the same meshes: 1e-4 – 5e-4 (hemisphere, truncated cylinder, OC3 spar), with and without lid.
- Finite depth: the Green function agrees with John's series to 1e-9; a cylinder in 3 m depth converges towards the
  eigenfunction solution (validation 40).
- Mean drift: a bottom-mounted cylinder in finite depth converges to the exact solution (far and near field, about 3 %
  with 64 sides); the free OC4 semi against WAMIT (validation 41); the IEA 15 MW VolturnUS-S (validation 42); the control
  surface against far and near field and for two bodies (validation 43). Without
  external damping and damped water the far field takes the interaction term as minus the scattered energy (exact for a body that absorbs
  nothing), which keeps it accurate in long waves where the drift is a small difference of the two.
- Cost per frequency for N panels: N^2/2 Green function evaluations and an LU of N x N complex. The wave part of the
  Green function comes from tables (infinite depth: about 0.2 us, 1e-6; finite depth: the remainder of the
  wave-number integral tabulated per frequency for N > 300, 1e-9). A mesh symmetric about y = 0 (detected) is solved as
  two half systems, about 4 times faster; symmetric about x = 0 as well, as four quarter systems.
- `solver iterative` (hydro keyword; `panel_options::solver`) of the zero-speed solver, for each frequency and A_inf:
  the influence as hierarchical matrices (coral_panel_hmatrix; ACA to `aca_eps` 1e-8, `aca_eta` 3, `aca_leaf` 64), the
  Rankine parts (1/r, 1/r1, in finite depth 1/r2) once and the wave part per frequency; with the symmetry about y = 0
  one component per parity (the sum and the difference of a panel and its image), so that each half system needs one
  Rankine and one complex wave component; GMRES (`gmres_tol` 1e-10, restart 100) for the six modes and all headings
  together, preconditioned by the sparse LU of the near field. Lids, finite depth (A_inf with its far images) and the
  mean drift and quadratic QTF (they follow from the sources) as with the dense LU. Not used: the symmetry about x = 0
  (the half is solved); refused: `interaction`, `qtf_potential` and `seakeeping()` (dense only).
  - Unit test (clusters of 16): A, B, X, A_inf and the drift of a hemisphere (half) within 4e-12 of the dense LU, a
    hemisphere in 4 m depth without the symmetry 3e-10, a cylinder with a lid 7e-11; the hydro keyword's database 2e-12.
  - 8 threads, three frequencies (2, 4, 6 rad/s), two headings and A_inf; wall time and peak memory of the whole run,
    the largest relative difference of A, B, X, A_inf from the dense LU:

    | mesh | panels (solved) | dense LU | iterative | storage of dense: Rankine, wave | GMRES | difference |
    |---|---|---|---|---|---|---|
    | KCS model 160 x 20 (L 7.28 m; its symmetry not detected) | 7570 (7570) | 17.4 s, 6.2 GB | 14.0 s, 2.4 GB | 0.20, 0.23 - 0.39 | 12 - 29 | 2e-9 |
    | KCS model 220 x 24 | 11976 (11976) | 59.3 s, 11.8 GB | 36.3 s, 4.6 GB | 0.15, 0.19 - 0.32 | 14 - 30 | 3e-9 |
    | cylinder R 10 m, draft 20 m | 12800 (iterative 6400, dense 3200) | 30.7 s, 4.2 GB | 15.9 s, 1.9 GB | 0.27, 0.16 - 0.13 | 15 - 41 | 6e-7 |

    The wave part compresses less than the Rankine part and less as the frequency rises on the ship (the largest
    ranks 400 - 900: the oscillating kernel near the free surface over the hull's length, k L = 3 - 27), and building
    it by ACA takes most of the time (KCS 220 x 24: 5.5 - 12.5 s of 8 - 16 s per frequency; each component evaluates
    the Green function anew). So the gain here is the memory (2.2 - 2.6 times less) more than the time (1.2 - 1.9
    times); the dense LU stays the default.
  - The KCS meshes are not seen as symmetric (160 x 20: 27 panels at the keel and the ends have their centroid within
    1e-4 of the extent of the centre plane, which the symmetry check refuses), so both solvers took the whole hull there.

## Generalized (flexible) modes

```
modal <name> file <mode_shapes.dat> modes <q1> [<q2> ...] [zeta <z>] [moment <s> <x> <EI>]
hydro <name> panel <mesh> ... mode <body> shapes <mode_shapes.dat> <q> [nodes <prefix>] [mode ...] bodies <b> modal <name>
                              mode <body> bending <n> <x0> <x1> [axis <z>]
```

Newman's (1994) generalized modes: M displacement fields u_j of a body's surface after the 6 nbody rigid modes, with
n_j = u_j . n (the mean over each panel) as the body condition of their radiation problems and in all force integrals;
the database then has 6 nbody + M modes (`hydro/README.md`). A shape is a beam's: stations along x with the
translation and rotation of the section, a hull point moving with its section (`coral_panel_modes.h`): the mode `q` of
the linear analysis of the hull girder (a free-free `member`, input `modes <n>`: `mode_shapes.dat`; `nodes`: the
bodies whose name starts so, a member's nodes `<member>:`), or the bending mode n of a uniform free-free beam. In the
time domain the modes are the coordinates of a `modal` structure (`structure/coral_modal.h`) with the dry modes'
frequency and modal mass. `solve()` (dense or iterative, with the symmetries); not with `drift`, `qtf`,
`interaction`. At forward speed: the Rankine solver, below.

Hydrostatic restoring: the pressure's part with the shapes moving with the body's material and turning with the body,

    C_ij = -rho g int [w_j n_i + z (div u_j n_i - n . (u_i . grad) u_j)] dS    (+ the terms of a rigid rotation),

symmetric, rho g int w_i w_j dA over the waterplane for vertical shapes of a wall-sided hull, and without any
generalized force from a surge or sway of the body. Newman's C_ij = rho g int n_j (w_i + z div u_i) dS (WAMIT) takes
the shapes fixed in space and leaves the difference to the weight's part, which a time-domain model without that part
would see as a force growing with the drift of the body.

The stiffness of the still-water loads (`mode_weight <mass> <zg>` in `hydro ... panel` and `seakeeping ... method
rankine`; `flex_geometric`): the hydrostatic pressure and the weight (uniform along the hull, at the height zg) act
through the second-order displacement of the sections, which turn as rigid bodies while the axis keeps its length,

    Cg_ij = -rho g int z n . D_ij dS + g int m' D_ij,z dx,
    D_ij = sym[theta_i x (theta_j x r)] - e_x int^x (theta_yi theta_yj + theta_zi theta_zj) dx'.

A box of draught T in bending: Cg_ij = -rho g B T (3 T/2 + zg) int w_i' w_j' dx (the bottom, the thrust on the ends
through the shortening, the weight). Left out without `mode_weight` (the pressure's part alone, without the weight,
would be wrong); of the order of (draught x slope of the shape)^2 of the leading term: 15 % of C77 on the short,
deep-draught model barge of validation 20, 26 % on the box of the unit test. `fk` with modes takes the same keyword
(hydro/README.md): the database beside it has `no_hydrostatics`, and the pressure on the deformed surface gives the
first-order part alone.

Measured (unit test `test_flex_modes`; fnpf-coral validation/18_flexible_barge: a box barge 80 x 10 x 5 m, 4100 t, its
girder a free-free member of 40 elements with the two-node mode at 0.249 Hz):

| check | result |
|---|---|
| heave and pitch given as shapes against the rigid modes: A, B, A_inf, X | 4e-16 |
| heave as a shape in C against the rigid heave; the field e_y x r against rho g (S_xx - 2 V z_b) | 1e-14, 1e-10 |
| C77 of the two-node mode on a box 8 x 1 x 0.5 m against rho g B [int (w^2 + 2 T^2 w'^2) - T^2 [w w']] | 24353.8 against 24358.2 N/m (the waterplane term alone 19623.0) |
| C symmetric with two bending modes (pitch and the three-node mode couple) | 5e-4 of C77 |
| `flex_geometric`: pitch and roll given as shapes on a box and a Wigley hull, with it, against rho g (S + V z_b) - m g z_g | 4e-5 (box: 416 435 N m; the first-order part alone 449 135) |
| `flex_geometric`: box 8 x 1 x 0.5 m in bending against -rho g B T (3 T/2 + zg) int w'^2 | -6607.70, -14544.36 against -6607.98, -14546.48 N/m |
| damping from the excitation over 36 headings (Haskind), w = 2 rad/s | bending 1.003, heave 1.005 of B |
| heave-bending added mass and damping symmetric | 5e-4, 1.2 % of (B33 B77)^(1/2) |
| barge: shapes of the beam model against the analytic ones (A77, B77, X7 at w 0.8) | 0.1 %, 0.1 %, 0.05 % |
| barge: 710, 2500, 5880 panels: A77 | 1.068, 1.062, 1.056 e6 kg (-0.6 % per step) |
| B77; X7; the wet frequency of the two-node mode | 0.03 %; 0.3 %; 1.6577, 1.6622, 1.6646 rad/s (dry 1.5662) |
| barge, hull 1000 times stiffer: midship bending moment in long waves against rho g B a k^2 L^4/384 | lambda/L 19: 1.000 (1.021 against the limit times exp(-kT)); 8.6: 0.964 (1.010) |
| barge in head waves, 16 frequencies 0.4 - 2.0 rad/s: time domain against the frequency domain (heave, pitch, both modes, midship moment) | within 0.3 % where the response is above 2 % of its peak, through the wet resonance at 1.66 rad/s |

Cost: the modes are right-hand sides more (2500 panels, 80 frequencies, 8 modes: 8 s).

Against an experiment (fnpf-coral validation/20_malenica_barge: the segmented barge of Malenica et al. 2003 as a
monohull, numbers from Bašić, Degiuli and Malenica 2023): wet natural frequencies of the first two bending modes 1.29
and 2.44 Hz against the measured 1.24 and 2.40 Hz with the dry frequencies of that paper's FEM model;
1.34 and 2.77 Hz with a uniform beam of the plates' EI. The hydrostatic stiffness of the modes carries the first mode
(4364 N/m against the structure's 2717 N/m; without it 0.77 Hz). The stiffness of the still-water loads on the
second-order displacement of the sections (`mode_weight`) is -691 N/m there (-4.3 % in frequency): with it 1.286 and
2.438 Hz (+3.7 %, +1.6 %). The radiation damping, 2.3 % and 0.5 %, is well below the measured 7.3 % and 6.2 %
(gap flow between the pontoons).
With the particulars of Senjanović et al. (2007; rod of EI 175 N m², 171.77 kg) against the RAOs of the tests in
waves 60 deg off the bow (points read from the paper's figures): the vertical bending peaks at 0.88 s against the
measured 0.91 - 0.95 s (0.82 s without `mode_weight`) with 0.316 deg/mm against 0.285 - 0.314 when the modes have 5 %
structural damping (0.47 without); heave and pitch are 20 - 50 % too large about the heave resonance at 1.0 - 1.4 s
(rms difference 0.17 on 0.56 in heave), where the tests have damping that the monohull's potential flow has not.
With the dry modes of the rod and the pontoons' masses from a frame model (four vertical bending, five coupled horizontal
bending and torsion modes as `mode shapes`) and 5 % structural damping: torsion peak 0.209 deg/mm at 0.805 s against the
measured 0.224 at 0.82 s, vertical bending 0.303 at 0.92 s against 0.285 - 0.314 at 0.91 - 0.95 s, horizontal bending
0.673 at 1.335 s against 0.407 at 1.32 s (it sits at the roll resonance, which has almost no damping in potential
flow: roll 0.6 against 0.214 deg/mm, 0.232 with 5 % of critical added).

### At forward speed (`seakeeping ... method rankine`)

```
modal <name> ...
seakeeping <name> panel <mesh> ... method rankine mode shapes <mode_shapes.dat> <q> [nodes <prefix>] [mode ...]
           [modal <name>] free 3 5 7 ... [database <db>]
                                      mode bending <n> <x0> <x1> [axis <z>]
```

The modes follow the six rigid ones in A, B, X, the motions (`free 7 ..`; their amplitude and phase after the last
column of `save`) and the database (`hydro ... file <db> ... modal <name>`, with A_inf, B_inf, C_speed of the modes and
the added resistance as the mean drift). Each mode symmetric or antisymmetric about y = 0 (`flex_mode::parity`). For a
displacement field delta of the hull the linearised body condition on the mean surface is

    dphi/dn = n . [d(delta)/dt + (W . grad) delta - (delta . grad) W],

so n_j = u_j . n and m_j = n . [(W . grad) u_j - (u_j . grad) W] (the rigid m-terms for u = e_j, e_j x r), with grad u_j
of the beam shape and (n . grad) W as for the rigid modes. Forces: int p (u_i . n) dS; Tuck's theorem holds for the
modes as well. Restoring: the hydrostatic matrix above, no speed terms of the steady pressure (as for the rigid modes).
The structure of the modes for the motions: `modal <name>`, else the frequency and modal mass of the shapes' file. The
far-field added resistance takes the modes' radiation; the near field their displacement in the relative elevation and
the pressure gradient, and the turning of the normal as -mean of p1 d(n dS)_x, d(n dS) = (div delta n - (grad delta)^T n) dS.

Measured (unit test `test_rankine_flex`, Wigley III 30 x 6 panels, Fn 0.3; fnpf-coral validation/19_flexible_wigley_speed):

| check | result |
|---|---|
| sway, heave, pitch given as shapes, 150 deg: A, B (shape-shape, rigid-shape, shape-rigid), X, motions | 8e-17, 0, 1e-15 of the rigid modes' |
| their added resistance: far field; near field with the uniform stream, its turning of the normal | 919.3 = 919.3; 385.61 = 385.61, -777.89 = -777.89 N/m2 |
| near field about the double-body flow | 501.4 against 528.7: the rigid rotation's term takes the force with the Froude-Krylov part about the uniform stream, the shapes' the local pressure about the double-body flow |
| two-node bending mode, zero speed (damping zones), against the exact Green function: A77, B77, X7, A37 | -1.0 %, -1.6 %, +0.1 %, +0.5 % |
| limit of large frequency: heave-bending A_inf symmetric; B_inf pitch-bending antisymmetric (Tuck; direct pressure) | 9e-5; 66.95, -66.78 (60.75, -63.51) |
| flexible Wigley III (60 x 12, two-node mode dry at 12.0 rad/s), 8 frequencies: time domain against the frequency domain | heave, pitch, mode within 1.7 % (7 % at a heave of 0.04) |
| its effect at Fn 0.3: wet resonance of the mode at w_e 12.3 (mode 1.18 per metre of wave; added resistance 378 against 133 N/m2 rigid) | fd_compare.txt |

Cost as without modes (35 frequencies, 720 + 2360 panels: 82 s against 79 s). No comparison with an experiment or
another code at forward speed (springing of a flexible ship model) yet.

## Not yet

- generalized modes with the zero-speed drift forces and the QTF; the encounter-frequency method (`method encounter`) with modes;
- the yaw moment in the far field; the sum-frequency QTF;
- bodies standing on the sea bed (their bottom open).

## May include from

`core`, `hydro`

## Breakwaters and harbours: theory before the fluid grid

`section_waves` and `plan_waves` answer in seconds to minutes what a floating breakwater lets through and how high the waves
are behind it; FNPF, NHFLOW or CFD are then for the cases that matter. Both are computed while the input is read, as
`resistance` is; keywords in `io/coral_input_plan.h`. A marina:

```
section_waves inner box -1.65 1.65 -0.42 box -1.65 -1.35 -1.35 box 1.35 1.65 -1.35 mass 2000 gyration 1.1 periods 1.8 6 43 depth 20
plan_waves marina grid -150 480 -400 130 1 sea 1.04 3.69 direction -68 spread 10 depth 20 \
    land shore.xy 0.3 land mole.xy 0.3 wall inner.xy section inner free area basin basin.xy vtk marina.vtk
time dt 1 end 0
```

- **Section** (`coral_section_waves`): finite volumes on a grid that follows the edges of the rectangles, one sparse LU per
  period and heading, about 50 ms. The free body follows the waves along its length (short elements), `held` is the long, stiff
  one; a breakwater of real elements lies between them.
- **Plan** (`coral_plan_waves`): Helmholtz equation, five-point finite volumes, the scattered field leaves through sponges, one
  factorisation (nested dissection) per frequency for all directions: 334 000 cells and 9 directions 3.4 s and 0.5 GB on one core.
  Keep 1.5 wavelengths of water, or land, between what matters and the edges, and 8 cells or more per wavelength.

| check (`coral_plan_test`) | result |
|---|---|
| section: thin barrier in deep water, transmission against Ursell (1947), k D 0.3 and 1 | 0.990 / 0.988, 0.315 / 0.321 |
| section: energy, damping against Haskind's relation, A and B symmetric; normal and 40 deg | within 1 %, 0.5 %, exact |
| plan: diffraction at a half-infinite closed wall against Sommerfeld, seven points behind it | within 0.02 of the incident height |
| plan: a wall that lets 0.3 or 0.7 through, along the grid and at 10, 25, 45 deg to it | 0.30 - 0.34, 0.70 - 0.73 |
| plan: a shore that reflects 0 or 0.3, along the grid and at 25 and 45 deg | 0.00 - 0.02, 0.31 - 0.33 |

Limits: linear waves; no viscosity (near the resonances of pitch and heave the free body needs `pitch_damping` and `heave_damping`), no water on the deck,
no breaking; the plan has one depth (no shoaling or refraction), and a wall's transmission is that of normal incidence.
