# REEF3D::DEM

Standalone discrete element module for rigid particles of arbitrary shape, coupled to
REEF3D::CFD and REEF3D::NHFLOW. It does not depend on the 6DOF module or on the
particle container (`part`) of the sediment/CPM code.

## Method

* **Shapes (level-set DEM).** Every shape template has a signed distance function in its
  body frame (analytic for sphere, box and cylinder; a grid SDF from the triangulation for
  ellipsoids and STL files), a set of surface nodes and a volume quadrature. Mass, centroid and
  principal inertia are computed from the triangulation (Eberly), and the template is stored in
  its principal frame. All particles of one shape share the template. An STL shape keeps the
  rotation from its principal frame to the frame of the file, so a particle placed with zero
  angles looks as in the file (see `dem.txt`).
* **Contacts.** Surface nodes of one particle are tested against the level set of the other,
  both ways; sphere centres are tested directly. Curved and meshed shapes also get a contact at
  their deepest point against a plane, a grid wall or another particle (support point: the ends
  of the generator line of a cylinder, the analytic point of an ellipsoid, the vertex of a mesh),
  so a cylinder rolls on its surface and not on its nodes. Against planes and grid walls the nodes
  of an ellipsoid and of the curved side of a cylinder make no contacts (the support point is
  exact there), nor the rim nodes of a cylinder lying on its side. Two boxes in contact are treated by
  separating axes: a face contact gives the clipped contact polygon, crossing edges give an edge
  contact. Walls are planes (`dem.txt`) and, optionally, the REEF3D level sets: `topo` and `solid`
  in CFD, the bed and `SOLID` in NHFLOW. The contact points of a body pair are reduced to at most
  `E 21` points per normal cluster (farthest-point sampling plus the deepest point).
* **Broad phase.** A hash grid with the cell of the small particles (bounding radius up to twice
  the median). Larger particles are tested against the cells in their bounding box and against
  each other on a second grid, so a few large particles among many small ones cost little.
* **Time stepping: non-smooth contact dynamics** (Moreau-Jean). Contacts are hard and resolved
  as velocity-level impulses. A contact is active if its midpoint-predicted gap is closed (Newton
  impact law with restitution). Otherwise it is speculative (no penetration within the step;
  the approach velocity is kept for the restitution in the next step). Friction uses a Coulomb
  disc projection with an isotropic tangential mass, so the converged solution satisfies maximum
  dissipation. Contacts are solved with symmetric projected Gauss-Seidel and warm-started from the
  previous step. Within a sweep the contacts of one body pair get two passes, and contacts that
  carried no impulse in three sweeps are visited in every eighth sweep only; convergence is
  accepted from a sweep over all contacts. Penetration is removed with split impulses, which move
  positions but add no energy. The torque-free rotation is integrated with the implicit midpoint
  rule, which keeps the rotational energy and the magnitude of the angular momentum (implicit
  Euler, Catto 2015, as fallback above about one radian per step). The step is limited by kinematics
  (`E 20`), not by contact stiffness, so the DEM normally runs at the fluid time step or with a
  few substeps.
* **Rolling and twisting friction** (optional, material values `mu_r`, `mu_t`). A contact resists
  rolling with a moment up to `mu_r r_eff P_n` and twisting about the normal with a moment up to
  `mu_t r_eff P_n`, as rows on the relative angular velocity solved with the friction rows.
  `r_eff = r_a r_b/(r_a + r_b)` from the volume-equivalent diameters (`r_a` against a wall). The
  coefficients of the two materials are averaged, as for friction and restitution. Piles with
  rolling friction are stiffer for the solver and need more sweeps.
* **Restitution in water** (`E 35 1`). `e = e_dry exp(-35/St)` (Legendre et al. 2005) with the
  Stokes number of the impact `St = m* u_n/(6 pi mu r*^2)`: reduced mass with added mass
  (coefficient 0.5), reduced radius, normal approach velocity and the viscosity of the fluid at
  the particles. For a sphere on a wall `St = (rho_p + 0.5 rho_f) d u_n/(9 mu)`. A particle
  without fluid around it keeps the dry value.
* **Parallelisation (domain decomposition).** A particle whose bounding radius is at most `E 24`
  times the smallest subdomain extent is *distributed*. It is owned by the rank that holds its
  centroid, and it moves to a new owner after each DEM substep. Copies (ghosts) are sent to every
  partner rank whose subdomain lies within the particle's halo, which covers the contact range
  plus the reach of its fluid coupling. Larger particles are *replicated* on all ranks. A contact
  is solved by one rank: the owner of the lower global id, the owner of the distributed particle
  in a mixed pair, or rank 0 for two replicated particles.
  - **Solver:** contacts of particles solved on one rank only are swept locally. Contacts of
    particles shared by several ranks are swept in colour phases: ranks closer than twice the halo
    get different colours, and one colour sweeps at a time. After each phase, the velocity
    corrections of ghosts go back to their owners and the new velocities out to the ghosts. The
    warm-start impulses are synchronised once before the first sweep.
    - For distributed particles this is a Gauss-Seidel iteration with a different contact order,
      not a Jacobi iteration between ranks.
    - Replicated particles touched by several ranks are mass-split (Tonge et al. 2012), and their
      corrections are averaged.
    - Convergence is tested globally.
    - Summed ghost corrections (block Jacobi) and mass splitting for all particles were tried
      first; they did not converge for stacks across rank boundaries.
  - **Fluid coupling:** fluid data, forcing integrals, kernel sums and wall contacts are
    evaluated where the grid point lies and returned to the particle's owner by point-to-point
    exchange with the partner ranks. Only replicated particles need global reductions.
  - **Consequences:** memory and work scale with the local particles plus their halo. With
    `E 24 0` all particles are replicated. Because contact forces in piles are statically
    indeterminate, results depend slightly on the decomposition.

## Fluid coupling (`E 11`)

| E 11 | mode | description |
|---|---|---|
| 0 | dry | gravity and contacts only |
| 1 | unresolved | particles smaller than the grid |
| 2 | resolved | particles larger than the grid |
| 3 | hybrid | per particle: resolved if d_eq/dx >= `E 12`, else unresolved |

**Unresolved.** Drag follows Haider & Levenspiel (1989), with the particle's sphericity computed
from the template and the Di Felice (1994) voidage correction. Drag is implicit in the DEM step
through the effective mass `m + m_a + dt K`, so particles with a response time shorter than the
fluid step stay stable. Buoyancy is integrated over the volume quadrature with the local fluid
density (CFD: two-phase level set) or the local free surface (NHFLOW), which also gives the
righting moment of floating particles. In NHFLOW a quadrature cell that the water level cuts
counts with its wet fraction, so buoyancy and righting moment are continuous in draft and heel.
Added mass is `C_a = E 17`. The fluid acceleration force (`E 22`) uses `Du/Dt`: the change of the
fluid velocity along the particle path plus `(u - v).grad u` at the centroid. Optional lift
forces: shear lift (`E 32`) and rotational lift (`E 33`). The reaction force (drag and added mass) is spread to the fluid momentum
with a compact quartic kernel of radius `max(d_eq, E 23 dx)`, normalised globally so the momentum
exchange is exact. The solid volume fraction is spread with the same kernel and enters the voidage
correction.

**Resolved.** The fluid velocity inside the smoothed particle indicator (Heaviside half width
`E 18 dx`) is forced to the rigid-body velocity in every RK stage. The hydrodynamic force is the
volume integral of the forcing, averaged with the weights of the RK stages (SSP-RK3, RK2 and
low-storage RK3 are recognised). In NHFLOW the forcing after the projection is included as well;
it carries the non-hydrostatic pressure. To that is added the
rate of change of the fluid momentum inside the particle, taken from the fluid field (Kempe &
Froehlich 2012), which is stable at lower density ratios than the rigid-body estimate. In CFD the
forced fluid is subject to gravity, so the buoyancy correction is `-m_f g` with
`m_f = rho_mean V`. Fixed resolved particles act as obstacles.

**NHFLOW specifics.** A forced particle has no free surface inside it, so resolved forcing is used
only while a particle is fully submerged (below the ambient water level). A surface-piercing
particle larger than the grid switches automatically to unresolved loads and is coupled one-way
(fluid to particle); its buoyancy uses the local water level at each quadrature point, so it
follows the slope of a wave. Radiation damping of large floating bodies is therefore not
represented. A floating unresolved particle that is coupled two-way would see the dip of the
water level that its own reaction force makes; its buoyancy therefore uses the ambient water
level, a plane fitted through two rings of samples around the particle.

Further NHFLOW options for the unresolved coupling: exchange at the volume quadrature points
instead of the centroid (`E 26`), point-implicit drag on the fluid side (`E 27`), the particle
volume as porosity (`E 28`, `E 30`), and drag of fixed particles on the fluid (`E 29`).

The fluid forcing is applied in the momentum schemes that use `momentum_forcing` (for example
`N 40 3`) and in NHFLOW. With `N 40 14` the particles feel the fluid, but they do not force it back.

## Control file (`ctrl.txt`)

| key | type | default | meaning |
|---|---|---|---|
| E 10 | int | 0 | DEM on (1), input in `dem.txt` |
| E 11 | int | 1 | coupling: 0 dry, 1 unresolved, 2 resolved, 3 hybrid |
| E 12 | double | 5.0 | hybrid threshold d_eq/dx |
| E 13 | int | 1000 | max contact solver iterations |
| E 14 | double | 1e-5 | solver tolerance (velocity change per sweep relative to max(v_max, 1 mm/s)) |
| E 15 | double | 0.1 | print interval [s] for VTP and state file, 0 off |
| E 16 | int | 1 | minimum DEM substeps per fluid step |
| E 17 | double | 0.5 | added mass coefficient (unresolved) |
| E 18 | double | 1.5 | resolved: Heaviside half width in cells |
| E 19 | double | 0.2 | penetration correction factor (split impulse) |
| E 20 | double | 0.25 | max travel per DEM step, fraction of the smallest bounding radius |
| E 21 | int | 6 | contact points per pair and normal cluster, 0 keeps all |
| E 22 | int | 1 | unresolved: fluid acceleration force (pressure gradient and added mass of `Du/Dt`), 0 off, 1 on |
| E 23 | double | 2.0 | unresolved: kernel radius in cells |
| E 24 | double | 0.25 | distributed particles: max bounding radius as fraction of the smallest subdomain extent, larger ones are replicated; 0 replicates all |
| E 25 | double | 2.0 | unresolved: radius of the solid volume fraction kernel in equivalent diameters |
| E 26 | int | 0 | NHFLOW unresolved: 0 exchange at the centroid, 1 at the volume quadrature points |
| E 27 | int | 0 | NHFLOW unresolved: fluid-side drag point-implicit, 0 off, 1 on |
| E 28 | int | 0 | NHFLOW: particle volume as porosity, 0 off, 1 moving particles, 2 moving and fixed particles |
| E 29 | int | 0 | NHFLOW unresolved: fixed particles exert drag on the fluid, 0 off, 1 on |
| E 30 | double | 1.0 | NHFLOW: relaxation time of the particle porosity [s] (`E 28`), 0 instantaneous |
| E 32 | int | 0 | unresolved: shear lift, 0 off, 1 Saffman-Mei (fluid vorticity at the centroid), 2 bed grains (velocity difference over the grain, `E 34`) |
| E 33 | int | 0 | unresolved: rotational lift (Magnus, Oesterle & Bui Dinh), 0 off, 1 on |
| E 34 | double | 0.2 | unresolved: lift coefficient of the bed-grain lift (`E 32 2`) |
| E 35 | int | 0 | restitution in water: 0 dry value, 1 `e = e_dry exp(-35/St)` |

`E 31` is not read.

Gravity is taken from `W 20-22`, so `W 22 -9.81` has to be set. For CFD cases in still water,
initialise the pressure (`I 10 1`), otherwise the start-up flow disturbs the particles.

`E 13`: a low limit can cost more than it saves, because a step that is not converged leaves
more work for the next one. `E 28` with `B 265 0`: the VRANS inertia factor of NHFLOW makes long
waves in the particle layer too fast.

## Particle input (`dem.txt`)

Lines starting with `#` are comments. Angles are in degrees (rotation about x, then y, then z).

```
material <id> <density> <friction> <restitution> [<mu_r> [<mu_t>]]
wall_material <friction> <restitution> [<mu_r> [<mu_t>]]
shape <id> sphere <r>
shape <id> box <lx> <ly> <lz>
shape <id> cylinder <r> <length>                 # axis along body z
shape <id> ellipsoid <a> <b> <c>
shape <id> stl <file> [scale]                    # ASCII or binary, closed surface
node_spacing <f>           # surface node spacing as fraction of d_eq (default 0.15)
sdf_resolution <n>         # grid SDF cells along the longest axis (default 32)
quadrature <n>             # volume quadrature points along the longest axis (default 6)
grid_walls <0|1>           # contacts with the REEF3D topo/solid/bed level sets (default 1)
wall <nx> <ny> <nz> <px> <py> <pz>               # plane, normal pointing into the domain
particle <shape> <mat> <x> <y> <z> [<rx> <ry> <rz> [<u> <v> <w> [<wx> <wy> <wz>]]]
fixed <shape> <mat> <x> <y> <z> [<rx> <ry> <rz>]  # immovable, acts as obstacle when resolved
block <shape> <mat> <nx> <ny> <nz> <x0> <y0> <z0> <dx> <dy> <dz> [<random rotation 0|1> [<seed>]]
```

* `mu_r`, `mu_t`: rolling and twisting friction, default 0 (off).
* `x y z` is the position of the centroid, for all shapes.
* STL shapes: with zero angles the particle has the orientation of the STL file; the angles turn
  it from there. The file's origin does not matter, only its orientation. (The shape is stored in
  its principal frame; with equal principal moments the axes of the file are kept.)
* `node_spacing`: the surface nodes carry the contacts of flat faces and of mesh shapes. The
  default 0.15 d_eq is enough for boxes (their pairs use face clipping) and for curved shapes
  (support points). Reduce it for STL stones with sharp features; the cost of the narrow phase
  grows with the number of nodes.
* `block`: with random rotation the orientations are uniform random (Shoemake), the same for the
  same seed.

In 2D cases (one cell in y) the particles move in the x-z plane, and the y offset is ignored in
all particle-grid distances. The particles keep their 3D mass, and the fluid feedback is
distributed over the one-cell-wide slab. The resolved forcing integral covers only the slab, so in
2D, resolved particles should be extruded shapes whose y extent equals the cell width.

## Output

* `REEF3D_DEM_VTP/REEF3D-DEM-*.vtp`: particle surfaces with velocity, id and coupling mode
  (ParaView).
* `REEF3D_DEM/REEF3D-DEM-state.dat`: time, id, position, quaternion, velocity, angular velocity,
  active flag, mode, hydrodynamic force and fluid velocity at the particle.
* `REEF3D_DEM/REEF3D-DEM-contact.dat`: force and moment of the particles on each wall plane of
  `dem.txt`, on the grid walls and on each fixed particle, at every print time as the mean over
  the last fluid time step. Columns `time target id Fx Fy Fz Mx My Mz`; target 0: wall plane
  (id = number of the `wall` line, from 1), 1: grid walls (topo, solid, bed as one target, id 0),
  2: fixed particle (id = particle id; with more than 100 fixed particles only those with a
  load). Moment about the origin for the walls, about the centroid for a fixed particle.
* With lift (`E 32`, `E 33`) the state file has three more columns with the lift force.
* `P 18`: the particle surfaces go to the LAGOON store (`P 18 1` instead of the VTP files, `P 18 2`
  as well as them). The state and contact files are text files in both cases.
* Restart (`P 48`, `I 45`): particles, ghosts and the warm-start impulses are in the checkpoint;
  the state and contact files are cut back to the checkpoint and continued.
* Screen: substeps, contacts, solver iterations, residual, maximum penetration, kinetic energy
  and DEM time per step.

## Verification

Unit test of the core, without REEF3D: `Regression/unit/dem_core_test.cpp` (69 checks; build line
in `Regression/README.md`). Regression cases: `Regression/cases/*dem*`. Tutorials:
`Tutorials/REEF3D_DEM`.

**Core (December 2026).**
* Rebound of a sphere: rebound height within 0.5 % of e^2 h for dt up to 1 ms, 2 % at 5 ms.
* Box on a 30 degree incline: acceleration g(sin - mu cos) for mu = 0.3 and 0.5, at rest for 0.7.
* Free rotation of a box about its intermediate axis: rotational energy and magnitude of the
  angular momentum kept; the direction of the angular momentum is first order in dt.
* Cylinder rolling on a plane and on the grid bed: 2/3 g sin, at z = r.
* Crossed cylinders and crossed box edges: interpenetration below 1e-12 mm.
* Rolling friction: a rolling sphere decelerates with (5/7) mu_r g, stays on an incline for
  tan < mu_r; twisting friction slows a spin with (5/2) mu_t g/r. Angle of repose of a heap of
  970 spheres: 0.3, 2.5, 7.7, 14.2, 19.0 degrees for mu_r = 0, 0.05, 0.1, 0.2, 0.4.
* Restitution in water: e/e_dry = exp(-35/St) for St = 5 to 1000.
* Broad phase: one sphere of 0.5 m beside 3000 of 5 mm does not change the time per step.
* Cost: piles of 60 cubes, cylinders or ellipsoids (0.6 s at dt = 2 ms) take 9, 6 and 10 s on one
  core. A stack of 10 cubes rests at dt = 10 ms (about 500 iterations per step); a stack of 20
  drifts 4 mm in 5 s at the iteration limit.

**Coupled.**
* CFD unresolved: a 3 mm glass sphere reaches a terminal velocity of 0.3515 m/s
  (Haider-Levenspiel: 0.3513 m/s), and its hydrodynamic force balances its weight to 4 digits.
* CFD resolved (d/dx = 5, Re ~ 8000, narrow tank): the sphere is stable at density ratio 1.25. Its
  terminal velocity is about half the unbounded value, so resolved coupling needs finer grids
  (d/dx >= 10) to be quantitative.
* NHFLOW: a submerged resolved sphere settles onto the bed and rests with the correct buoyancy.
  Floating unresolved and surface-piercing boxes reach the correct draft; draft and righting
  moment are continuous in draft and heel (wet fraction).
* NHFLOW, floe in regular waves (`nhflow_2d_dem_floe_waves`, tutorial 5): for waves much longer
  than the floe, heave follows the wave amplitude and pitch the wave slope; for short waves both
  are smaller.
* Contact file: a box at rest on the floor in water reports its weight in water (ratio 1.00000),
  a pile of 250 particles 0.998.

**Domain decomposition** (September 2026, 1/2/4 ranks):
- Settling sphere on a rank boundary: same terminal velocity to 10 digits on 1 and 2 ranks.
- NHFLOW floating/submerged case: same mean positions on 1 and 2 ranks.
- 7-box stack across the boundary with alternating owners: at rest on 1, 2 and 4 ranks, with
  similar iteration counts (about 60-600 once settled) and less than 0.01 mm drift in 1.5 s.
- Replicated box resting on distributed spheres across two ranks: same resting height as on one
  rank.
- 250-particle pile: same final statistics on 1, 2 and 4 ranks.

## Limitations and next steps

* Projected Gauss-Seidel converges slowly for tall stacks and for piles at rest, more so with
  rolling friction; such steps end at the iteration limit `E 13`. Accelerated solvers or sleeping
  of resting particles would reduce the cost.
* A cylinder rolling on a plane or on a grid wall keeps its velocity. Rolling on another particle
  it still loses some, depending on the time step: there the surface nodes beside the rolling line
  take part of the load. The same holds for ellipsoids on other particles.
* The roll of a floating box is hardly damped (no radiation or viscous roll damping in the
  unresolved coupling).
* Replicated (large) particles: their contacts with each other are solved on rank 0, and their
  velocity corrections are summed globally at every synchronisation, so keep their number small.
* Distributed solver: every sweep needs one synchronisation per colour. That is typically 2-8
  colours for a Cartesian decomposition, and more when the halo is wider than a subdomain.
  Warm-start caches stay on the rank that solved a contact, so a contact that changes rank starts
  cold once. Particles whose centroid leaves all subdomains, or that jump beyond the partner ranks
  in one substep, stay with their owner.
* The unresolved coupling has no correction for the self-induced velocity. It is small for
  d/dx < 0.5 with the default kernel.
* NHFLOW surface-piercing particles are coupled one-way, without radiation damping.
* With several DEM substeps per fluid step, the reaction force returned to the fluid uses the
  end-of-step particle velocity, not the impulse accumulated over the substeps.
* When an NHFLOW particle switches from unresolved to resolved, it has no forcing integral for
  one step.
* No particle-6DOF contacts yet.
