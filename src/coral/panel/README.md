# CORAL: panel/

CORAL's linear radiation and diffraction panel solver, the method of NEMOH and Capytaine (constant source panels,
collocation at the centroids). It writes the hydrodynamic database of `hydro/` (`hydro_db`).

## Files

| file | content |
|---|---|
| `coral_panel_mesh` | panels (triangles and quadrilaterals, normals into the fluid) from WAMIT `.gdf` (ISX/ISY mirrored), NEMOH/Capytaine `.dat`, STL (cut at z = 0) and the shapes sphere, cylinder and box; lids against irregular frequencies; hydrostatics of each body; VTK output |
| `coral_panel_farm` | the interaction of identical bodies (`interaction`, Kagemoto & Yue): the isolated body's diffraction transfer matrix, radiation characteristics and partial-wave forces, the bodies coupled by Graf's addition theorem (propagating partial waves); A, B, X of all bodies, the near-field drift and QTF per body |
| `coral_panel_green` | Bessel, Struve and modified Bessel functions; the Rankine panel integral (exact for flat panels, Newman 1986); the infinite-depth free-surface Green function and its gradient (Newman 1985, about 1e-12; tabulated with cubic interpolation and Gauss-Laguerre far below the surface, about 1e-6); the finite-depth Green function (wave-number integral with the closed-form images, or John's series; the remainder tabulated per frequency) |
| `coral_panel_second` | the second-order potential's part of the difference-frequency QTF (indirect method): radiation potentials at the difference frequencies, the second-order incident potential, the body condition of moving bodies, the free-surface integral (window-summed) |
| `coral_panel_solver` | the influence matrices, radiation and diffraction at each frequency (OpenMP), A_inf, the buoyancy part of the restoring matrix, the volume and centre of buoyancy; infinite and finite depth; mean drift forces and moments (far field by momentum in surge and sway, control surface in surge, sway and yaw, near field by pressure in all six modes), the body fixed or free; the difference-frequency QTF; the symmetry about y = 0 |

## Use

```
hydro <name> panel <mesh> [scale <s>] [rotz <deg>] [at <x y z>] [panel <mesh of the next body> ...] bodies <b1> [<b2> ...]
      frequencies <w_min> <w_max> <n> [headings <deg> ...] [depth <h>] [lid] [save <db>] [vtk <file>]
      [drift <fixed|free> [drift_method <far|near|both|control|all>] [drift_control <factor>] [drift_stiffness <mode> <k>]
             [drift_mass <i> <m> <x y z> <Ixx Iyy Izz>] [qtf]]
      [slow_drift <mean|newman|qtf|qtf_mean>] [drift_damping] [the hydro options]
```

`<mesh>` is a file (`.gdf`, `.dat`, `.stl`) or `sphere <R> <n> <m>`, `cylinder <R> <draft> <n> <m> <nr>`,
`box <Lx> <Ly> <draft> <nx> <ny> <nz>`, in the global frame at equilibrium with the still water level at z = 0. The
references default to the bodies' positions (`ref <i> <x y z>` sets them). `save` writes the database in CORAL's format,
so that later runs read it with `file`. The depth comes from `depth` or `waves depth` (<= 0: infinite).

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
  flux of the far field. The cylinder of a body must not reach another body. `all`: far, near and control (stored).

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

## Accuracy and cost

- Against Capytaine 3.0 on the same meshes: 1e-4 – 5e-4 (hemisphere, truncated cylinder, OC3 spar), with and without lid.
- Finite depth: the Green function agrees with John's series to 1e-9; a cylinder in 3 m depth converges towards the
  eigenfunction solution (validation 40).
- Mean drift: a bottom-mounted cylinder in finite depth converges to the exact solution (far and near field, about 3 %
  with 64 sides); the free OC4 semi against WAMIT (validation 41); the IEA 15 MW VolturnUS-S (validation 42); the control
  surface against far and near field and for two bodies (validation 43). Without
  external damping the far field takes the interaction term as minus the scattered energy (exact for a body that absorbs
  nothing), which keeps it accurate in long waves where the drift is a small difference of the two.
- Cost per frequency for N panels: N^2/2 Green function evaluations and an LU of N x N complex. The wave part of the
  Green function comes from tables (infinite depth: about 0.2 us, 1e-6; finite depth: the remainder of the
  wave-number integral tabulated per frequency for N > 300, 1e-9). A mesh symmetric about y = 0 (detected) is solved as
  two half systems, about 4 times faster; symmetric about x = 0 as well, as four quarter systems.

## Not yet

- the yaw moment in the far field; the sum-frequency QTF;
- bodies standing on the sea bed (their bottom open).

## May include from

`core`, `hydro`
