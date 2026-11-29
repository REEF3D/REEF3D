# CORAL: panel/

CORAL's linear radiation and diffraction panel solver, the method of NEMOH and Capytaine (constant source panels,
collocation at the centroids). It writes the hydrodynamic database of `hydro/` (`hydro_db`).

## Files

| file | content |
|---|---|
| `coral_panel_mesh` | panels (triangles and quadrilaterals, normals into the fluid) from WAMIT `.gdf` (ISX/ISY mirrored), NEMOH/Capytaine `.dat`, STL (cut at z = 0) and the shapes sphere, cylinder and box; lids against irregular frequencies; hydrostatics of each body; VTK output |
| `coral_panel_green` | Bessel, Struve and modified Bessel functions; the Rankine panel integral (exact for flat panels, Newman 1986); the infinite-depth free-surface Green function and its gradient (Newman 1985, about 1e-12); the finite-depth Green function (wave-number integral with the closed-form images, or John's series) |
| `coral_panel_solver` | the influence matrices, radiation and diffraction at each frequency (OpenMP), A_inf, the buoyancy part of the restoring matrix, the volume and centre of buoyancy; infinite and finite depth |

## Use

```
hydro <name> panel <mesh> [scale <s>] [rotz <deg>] [at <x y z>] [panel <mesh of the next body> ...] bodies <b1> [<b2> ...]
      frequencies <w_min> <w_max> <n> [headings <deg> ...] [depth <h>] [lid] [save <db>] [vtk <file>] [the hydro options]
```

`<mesh>` is a file (`.gdf`, `.dat`, `.stl`) or `sphere <R> <n> <m>`, `cylinder <R> <draft> <n> <m> <nr>`,
`box <Lx> <Ly> <draft> <nx> <ny> <nz>`, in the global frame at equilibrium with the still water level at z = 0. The
references default to the bodies' positions (`ref <i> <x y z>` sets them). `save` writes the database in CORAL's format,
so that later runs read it with `file`. The depth comes from `depth` or `waves depth` (<= 0: infinite).

## Accuracy and cost

- Against Capytaine 3.0 on the same meshes: 1e-4 – 5e-4 (hemisphere, truncated cylinder, OC3 spar), with and without lid.
- Finite depth: the Green function agrees with John's series to 1e-9; a cylinder in 3 m depth converges towards the
  eigenfunction solution (validation 40).
- Cost per frequency for N panels: N^2/2 Green function evaluations (about 4 us in infinite depth, 3 – 30 us in finite
  depth) and an LU of N x N complex.

## Not yet

- mean drift forces (far field and near field), second order;
- symmetry planes in the solver (meshes with ISX/ISY are mirrored to the full body);
- bodies standing on the sea bed (their bottom open).

## May include from

`core`, `hydro`
