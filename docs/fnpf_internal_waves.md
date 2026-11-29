# REEF3D::FNPF two-layer internal waves

Fully nonlinear potential flow for a stably stratified two-layer fluid with a free surface, after
Latheef & Kong Yi Ting (2026, Ocean Engineering, submitted): each layer has its own velocity potential and its
own sigma coordinate, and the surface pair (eta, Phi_s) and the interface pair (eta_l, psi) are advanced in
Zakharov form. 2D and 3D, variable bathymetry, MPI.

The model is a separate module (`fnpf_iwave*`). It owns its two sigma grids, metric terms, potentials and
multigrid hierarchy and does not touch the single-layer FNPF sigma system (`p->sig`, `p->ZN`, `c->Fi`, `c->M`).
When `A 450 1` is set, the driver advances the two-layer model instead of the single-layer RK scheme. From
REEF3D it uses the horizontal grid and decomposition, the bed, the relaxation-zone lengths (`B 96`) and the gauges
(`P 51`); the surface is copied to `c->eta` / `c->Fifsf` after every step, so the standard FNPF surface gauges keep
working.

## Activation (ctrl.txt)

| Flag | Type | Meaning | Default |
|---|---|---|---|
| `A 450` | int | 1: two-layer internal-wave model | 0 |
| `A 451` | double | upper-layer thickness at rest h_u [m]; the lower layer is h_l = F 60 - h_u - bed | 0.1 |
| `A 452` | double | density ratio R = rho_u/rho_l, 0 < R < 1 | 0.97 |
| `A 453` | int | sigma cells in the upper layer | 10 |
| `A 454` | int | sigma cells in the lower layer | 10 |
| `A 455` | int | 0: uniform sigma; 1: clustered - lower layer towards the interface (sine map), upper layer towards interface and surface (cosine map) | 1 |
| `A 456` | int | wave: 0 none, 1 linear regular wave, 2 KdV internal solitary wave, 3 interface hump released from rest | 0 |
| `A 457` | double | amplitude [m]: interface amplitude (A 456 1 internal mode, A 456 3), surface amplitude (A 456 1 surface mode), signed interface amplitude for A 456 2 (negative = depression) | 0.01 |
| `A 458` | double | wave period [s] (A 456 1) | 10.0 |
| `A 459` | double | initial crest position x [m] (A 456 2), hump centre x (A 456 3) | 0.0 |
| `A 460` | int | regular-wave mode: 0 internal (baroclinic), 1 surface (barotropic) | 0 |
| `A 461` | int | 1: initialise the whole domain from the theory at t = 0 | 0 |
| `A 462` | double | ramp-up time of the regular wave [s] | 0.0 |
| `A 463` | int | Picard iterations for the lagged sigma cross-derivative terms | 0 |
| `A 464` | double | output interval of the slice (and section) files [s], <= 0 off | -1.0 |
| `A 465` | int | fourth-order low-pass filter every n steps, 0 off | 0 |
| `A 466` | int | 1: also print the vertical section (node positions, phi, u, w of both layers) | 0 |
| `A 467` | double | relaxation zones: e-foldings over the zone crossing time | 4.0 |
| `A 468` | double | hump centre y [m] (A 456 3) | 0.0 |
| `A 469` | double | hump radius [m] (A 456 3) | 1.0 |
| `A 470` | int | vertical order: 2 second-order sigma stencils; 4 fourth-order (five-point) sigma stencils, see below | 2 |

Also used: `F 60` still water level, `W 22` gravity, `B 96 L_gen L_beach` relaxation zones from x_min and before
x_max, `P 51` gauges, `N 44` / `N 46` solver tolerance and iteration limit, `N 12` / `N 13` / `N 15` REEFMG options,
`N 47` CFL number (the time step follows the surface-mode long-wave speed). `B 90` is not needed.
The single-layer FNPF still allocates its grid, so a DIVEMesh grid with few vertical cells (`B 2 nx ny 4`) is enough.

## Model

Layers of constant density, inviscid and irrotational, rho_u over rho_l. With the still water level d = F 60:

```
interface  zeta = d - h_u + eta_l          surface  z = d + eta          bed  z = z_b
sigma_l = (z - z_b)/d_l,  d_l = zeta - z_b        sigma_u = (z - zeta)/d_u,  d_u = d + eta - zeta
```

Prognostic variables and their evolution (horizontal gradients, G_s = 1+|grad eta|^2, G_i = 1+|grad eta_l|^2):

```
eta_t   = -grad eta . grad Phi_s + w_s G_s
Phi_s_t = -g eta - |grad Phi_s|^2/2 + w_s^2 G_s/2
eta_l_t = w G_i - grad eta_l . grad phi^I                         (either layer, averaged)
psi_t   = g (1-R) eta_l + |grad phi_l^I|^2/2 - G_i w_l^2/2 - R (|grad phi_u^I|^2/2 - G_i w_u^2/2)
psi     = R phi_u^I - phi_l^I
```

## Laplace problem and REEFMG

Both layers are stacked into one vertical line per column: lower-layer nodes k = 0 .. N_l-1 (bed node k = 0),
the interface node k = N_l with the unknown X = phi_u^I, upper-layer nodes k = N_l+1 .. N_l+N_u-1; the surface node
is Dirichlet. The lower interface value is eliminated with the dynamic condition phi_l^I = R X - psi. The interface
row is the sum of the two layer equations at the interface, each with a mirror ghost node, with both ghosts removed by
normal-flux continuity

```
G_i (Phi_u,sigma/d_u - Phi_l,sigma/d_l) = grad zeta . ((1-R) grad X + grad psi)
```

and scaled to unit horizontal-Laplacian weight. The bed uses the ghost-node Neumann condition of the single-layer
model. Every row is therefore a 7-point stencil that is tridiagonal in the vertical, and the whole two-layer problem is a
single `reefmg_core` solve (x-y semicoarsening, exact vertical line relaxation, BiCGStab with one V-cycle as
preconditioner). As in the single-layer Laplace, the sigma cross derivatives are lagged into the right-hand side
(`A 463` for Picard iterations). Vertical velocities at the surface and on both sides of the interface are one-sided
four-point Fornberg derivatives in sigma; horizontal derivatives are fourth-order central.

**Fourth-order vertical operator, `A 470 4`.** The same rows with five-point sigma stencils: the Laplace
equation at the nodes, the bed row with a Hermite stencil through the Neumann derivative, flux continuity with
five-point one-sided derivatives at the interface. REEFMG then keeps the second-order matrix, stored in fp32, for the
V-cycle only, and its BiCGStab iterates on the exact fourth-order operator through `sc_operator::fine_apply`, so
the fourth-order system is solved to tolerance in every solve. About 4 iterations per solve instead of 2-3, roughly
twice the cost. It pays off where the vertical resolution limits the accuracy (short waves, k h_l > 3, or few
layers); at moderate kh the second-order horizontal operator dominates the error.

Time stepping: classical RK4 (four solves per step).

## Wave generation and absorption

Relaxation zones (`B 96`): generation from x_min over L_gen towards the theory, absorption over L_beach before x_max.
Internal waves are slow, a period spans hundreds to thousands of time steps, so blending with a weight every
step or stage would make the zone entrance reflect. The zones are a relaxation term

```
df/dt = -mu G/(1-G) (f - f_target),   mu = A 467 c / L_zone,   G = (1 - (exp(xi^3.5)-1)/(e-1))^2
```

integrated exactly once per step: independent of the time step, exact at the outer boundary, quadratic onset at the
zone entrance. About 1% reflection with zones of one to two wavelengths.

- `A 456 1` linear regular wave, Lamb (1932) two-layer dispersion relation; internal or surface mode.
- `A 456 2` KdV internal solitary wave, eta_l = a sech^2((x - x_s - c t)/lambda), two-layer rigid-lid KdV
  coefficients (non-Boussinesq), free-surface long-wave speed, surface eta = gamma eta_l of the internal long-wave
  mode, layer-mean velocities to second order. Start the crest upstream of the domain (x_s < x_min) to generate it
  in the zone, or inside with `A 461 1`.
- `A 456 3` interface hump a exp(-r^2/r0^2) released from rest (initial condition; the zones only absorb).

## Output (`REEF3D_FNPF_IW/`)

- `REEF3D-FNPF-IW-Gauges.dat` eta and eta_l at the `P 51` gauges, every step
- `REEF3D-FNPF-IW-Energy.dat` E/rho_l = R/2 int(g eta^2 + Phi_s eta_t) + 1/2 int((1-R) g eta_l^2 - psi eta_l_t),
  kinetic and potential parts, displaced volumes, mean solver iterations, every step
- `REEF3D-FNPF-IW-Slice-<n>-<rank>.dat` x y bed eta eta_l Phi_s phi_u^I psi w_s w_I, every `A 464` s
- `REEF3D-FNPF-IW-Section-<n>-<rank>.dat` x y z phi u w layer at all nodes of both layers (`A 466 1`)
- `REEF3D-FNPF-IW-Parameters.dat` layer and wave parameters for post-processing

VTP (`REEF3D_FNPF_IW_VTP/`), with the FNPF FSF print keys `P 180 1` and `P 181` / `P 182` (the single-layer
`REEF3D_FNPF_VTP_FSF` output is switched off with `A 450 1`, its velocities would be those of the unused
single-layer solution):

- `REEF3D-FNPF-IW-FSF-<n>.pvtp` free surface z = d + eta: `eta`, `Phi_s`, `velocity`
- `REEF3D-FNPF-IW-Interface-<n>.pvtp` interface z = d - h_u + eta_l: `eta_l`, `phi_u_I`, `phi_l_I`, `psi`,
  `velocity_upper`, `velocity_lower` (both layers at the interface; the tangential velocity jumps)

With `P 18 1` both surfaces go into the LAGOON store of the run (`FNPF`, outputs `free_surface` and
`interface`) instead of the VTP files, with `P 18 2` into the store and the files.

Wave gauges: `P 51 x y` gives eta and eta_l in `REEF3D-FNPF-IW-Gauges.dat` every step; the standard
`REEF3D_FNPF_WSF` gauge file keeps the free surface.

## Limitations

- No wetting and drying of either layer: the bed must stay below the interface, the interface below the surface.
- Second order in the horizontal. Second order in the vertical by default (as the single-layer FNPF), fourth
  order with `A 470 4`.
- No periodic boundaries (REEFMG). Waves are generated in x only.
- No wave breaking, no floating bodies or ice in the two-layer model.

## Tutorials

`Tutorials/REEF3D_FNPF/9_7 Two-Layer Regular Internal Wave`, `9_8 Two-Layer Internal Solitary Wave`,
`9_9 Two-Layer Internal Solitary Wave Over a Slope`, `9_10 Two-Layer Internal Solitary Wave Over a Seamount` (3D,
2 ranks), `9_11 Two-Layer Internal Ring Waves` (3D, 2 ranks).
