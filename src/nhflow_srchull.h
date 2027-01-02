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
Author: Ahmet Soydan
--------------------------------------------------------------------*/

#ifndef NHFLOW_SRCHULL_H_
#define NHFLOW_SRCHULL_H_

#include<vector>

// EXPERIMENT (branch ahmet_dev_ship; switched on with environment variables, no input parameters yet).
//
// NHFLOW floating body (X 10 1) as a distribution of mass sources instead of forced body cells.
//
// The direct forcing holds the water in the cells of the hull at the body velocity. Next to them the water loses
// its tangential momentum (every variant X 15 0-11): the inviscid solver then has a boundary layer of numerical
// viscosity that separates at the stern, a wake with 10 times the momentum deficit of the real ship, and no stern
// and transverse waves (KCS, 2D ellipse; Cases/forcing_tests). Without body cells NHFLOW makes the waves of a
// surface pressure to 0.5 % of the linear theory.
//
// Here the hull is replaced by the sources that make the water flow around it (Hogner; Neumann-Michell, Noblesse
// et al. 2013): with the hull indicator chi (1 inside, the smoothed Heaviside of the body level set) and the
// stream Us relative to the body in x,
//
//      div u = q,     q = (1 + k1) Us d(chi)/dx      [1/s]
//
// (surface sources of density -(1 + k1) Us n_x, n the outward normal of the hull; grad(chi) = -n delta)
//
// sources where the hull opens (bow), sinks where it closes (stern), sum 0. The water moves through the hull
// region as through the stream; there is no wall, no forcing and no wake. For an ellipsoid the flow outside is
// exact with k1 its added mass coefficient in x (ellipse: b/a, circle: 1); for a slender ship k1 ~ 0.03.
// The sources enter
//      the pressure projection (right-hand side, nhflow_pjm::rhs, nhflow_pjm_corr::rhs),
//      the water level (nhflow_fsf_f::rk2_step1/2), the sigma velocity (nhflow_sigma::omega_update),
//      the momentum equations (the water enters with the local velocity; nhflow_HLL::aij_U/V/W).
// Resistance: the wave pattern behind the ship (wave cut), and Lagally's theorem, Fx = -rho sum q u dV
// (REEF3D_NHFLOW_6DOF/REEF3D_srchull.dat).
//
//      NHF_SRC    = Us [m/s]   stream in +x relative to the (fixed) body; set: sources instead of forcing
//      NHF_SRC_K  = k1         default 0
//      NHF_SRC_FB = 1          the strength from the flow: q <- (1 - chi) q + (u - u_body).grad(chi) every time step,
//                              no flow through the hull from outside (6DOF_obj_forcing_nhflow.cpp); NHF_SRC then
//                              only switches the sources on
//      NHF_SRC_WL = 1          water line term (line sources -(Us^2/g) sigma n_x t_y in the top layer), see
//                              6DOF_obj_forcing_nhflow.cpp; factor
//      NHF_SRC_STL = file      the sources from the hull facets and the water line (Cases/WIGLEY/srcpts.py) instead of
//                              the level set; the water line term then needs NHF_SRC_WL
//      NHF_SRC_TOP = 1         with NHF_SRC_STL: facets above the free surface of their column keep their source (top layer)
//      NHF_SRC_FORCE = 1       transparent interior: the cells of the hull forced to the stream (NHF_SRC, 0, 0); with the
//                              sources no flow through the hull for any shape (k1 = 0), see 6DOF_obj_forcing_nhflow.cpp
//      NHF_SRC_FORCE = 3       mirror hull, NO sources: the cells inside the hull are ghost cells of a free-slip wall (velocity of a
//                              probe point outside, tangential part unchanged, normal part reflected), see
//                              6DOF_obj_forcing_nhflow.cpp; NHF_SRC_PROBE (cells, 1.5), NHF_SRC_MDEPTH (cells, 2.6)
//      NHF_SRC_PSI = psi [m]   the same band half width everywhere instead of A 526 x cell size (grids refined to the hull: >= 2 cells
//                              normal to the hull, small against the half beam)
//      NHF_SRC_ANISO = 1       band half width from the grid spacing normal to the hull (grids stretched to the hull)
//      NHF_SRC_ANISO = 2       the same with the vertical part of the normal and the layer thickness (band below the hull)
//      NHF_SRC_ANISO = 3       as 2, the derivative of chi in the sources with the band width of the cell itself (no sources from
//                              the change of the band width along the hull); uniform stream inside only (not NHF_SRC_VMATCH)
//      NHF_SRC_WATER = 1       the cells of the hull stay water for the solver (DF = 1 instead of -2): the usual wave speeds
//                              of the HLL flux at and inside the hull (with DF < 0: the left state inside, dry-bed speeds at
//                              the faces to the water) and no mirrored no-slip wall in the diffusion
//      NHF_SRC_VMATCH = 1      the stream inside follows the outer flow: V_x(x, layer) = mean x-velocity of the water in the shell
//                              1.5-3 psi outside the hull, sources q = d(chi V_x)/dx (no slip between the stream inside and the
//                              water beside the hull, see 6DOF_obj_forcing_nhflow.cpp); NHF_SRC_VREL = relaxation per step (0.02)
//      NHF_SRC_VMATCH = 2      the field inside is the tangential extension of the outer flow (probe NHF_SRC_PROBE cells outside
//                              the hull, normal part linear through zero at the hull), sources q = div(chi V): no band of
//                              sources with a jump of the normal velocity (see 6DOF_obj_forcing_nhflow.cpp)
//      NHF_SRC_VMATCH = 3      tangent stream: V = Us (1, eta b_x + c_x, 0) with the half beam b and the centre c of the hull in the row
//                              of cells (2D: in the column), tangent to the hull; sources q = div(chi V) spread over the beam, none in
//                              the band; the projection takes u - chi V (see 6DOF_obj_forcing_nhflow.cpp); NHF_SRC_TBMIN, NHF_SRC_TVMAX
//      NHF_SRC_VFLUX = 1       with NHF_SRC_VMATCH=3: the stream inside follows the water level inside the hull, V_x = Us T0/(T0 + eta),
//                              tangent to the level: the flux and the sources of the still hull whatever the waves along the hull
//      NHF_SRC_MOVE = 1        with NHF_SRC_VMATCH=3 and NHF_SRC_VFLUX=1 (experiment, 2 Dec 2026): the hull
//                              moves. The cells inside are forced to F = V + the velocity u_b of the hull (its vertical part
//                              falling to 0 at the water level inside the hull), the sources are q = div(chi (F - u_b)): the
//                              water outside gets u_e.n = u_b.n at the hull (added mass, radiation damping). Without it the
//                              hull is at rest for the water wherever it is (see 6DOF_obj_forcing_nhflow.cpp).
//                              Test cases Cases/WIGLEY/mk_osc.py, analysis osc.py. Only the forced core moves: added mass too low
//      NHF_SRC_MOVE = 2        (3 Dec 2026) the sources carry the velocity of the hull, the cells inside keep the stream; the one
//                              used for the moving hull (forced heave and pitch, free model in head waves, Cases/WIGLEY/wwave.py)
//      NHF_SRC_WALL = 1..4     with NHF_SRC_FORCE=2 (experiment, 3 Dec 2026, off by default): the cells between the forced core and
//                              the hull surface are held too, 4 = slip wall (all components, tangential part from the water
//                              outside); NHF_SRC_WALLC = 1 only where the core lies below the cell, 2 = also over a shallow flat bottom
//                              (no core there; shallow sterns), NHF_SRC_WALLD, NHF_SRC_WALLN
//                              (see 6DOF_obj_forcing_nhflow.cpp). Needs a band of about 0.8 cells or more (0.56: unstable)
//      NHF_SRC_PHELD = 1       (8 Dec 2026) with NHF_SRC_WALL=2..4: no source of pressure at the nodes that lie between held
//                              cells only (every cell of the divergence of the node is held in all three components: the
//                              core, and the wall cells with a complete target). Why: the incremental projection (A 520 2)
//                              adds a pressure correction at every stage, and at such a node its right-hand side is the
//                              divergence of the targets, which no pressure can change. The slip wall target (blend of the
//                              core field and the flow at the probe point) is not free of divergence, so the pressure of
//                              these nodes grows without bound (Wigley, Fn 0.40, job 1865852: the old pressure gradient
//                              throws a wall cell near the water line to 25 m/s at 6.8 s and 47 m/s at 8.3 s in every
//                              predictor, the forcing takes it back). It acts on held cells only, until the layers move
//                              with the water level and such a node gets a water cell: the velocity bursts next to the
//                              hull (2 % of the steps at Fn 0.20, 14 % at 0.30, 40 % at 0.40, where one does not recover).
//                              With the right-hand side 0 the pressure of these nodes is the continuation of the pressure
//                              around them, and the divergence of the targets no longer leaks to the water as a source.
//                              (nhflow_pjm_corr::rhs, nhflow_pjm::rhs; flags nhflow_srchull::held)
//                              2 (28 Dec 2026): the right-hand side of these nodes stays, their pressure is not added up. Why:
//                              the slip part E = (1 - chi) (u_p - u_b)_t of the wall cells is not free of divergence. With 1
//                              the projection leaves it out and the water level counts it: along a curved bow the skipped
//                              part does not sum to 0 (2D hull across a shallow stream, h/T 1.3: 7 % of the stream leaves
//                              the water at the bow and comes back at the stern, below 1 % with 0). With 2 the correction of the stage is
//                              that of 0; the pressure of the nodes themselves, which no water cell uses, is not
//                              increased by it but follows the pressure around them (three sweeps of the Laplace equation
//                              per stage), so nothing piles up. A 520 2 only; with A 520 1 the pressure is new at every stage: as 0
//      NHF_SRC_WALLM = bits    (24 Dec 2026, default 0) with NHF_SRC_WALL=4 and NHF_SRC_PHELD=1: the slip velocity of the held
//                              wall cells in the mass balance. The target of a wall cell is F - (1 - chi) S, whose divergence
//                              is the source q, plus the slip part E = (1 - chi) (u_p - u_b)_t of the flow outside. E is not
//                              free of divergence (gap under a flat keel: V / gap), and the three places that use it did not
//                              count it alike: the projection only at the nodes with a right-hand side (not NHF_SRC_PHELD),
//                              the water level and the sigma velocity in every layer. The difference moved the level inside the
//                              hull with the pressure under the keel and came out at the edge of the keel (2D box in heave, gap
//                              0.2 T: level inside 3.4 / 4.8 / 8.5 % of the heave with 19 / 38 / 76 layers, radiated wave +6.3 /
//                              +8.0 / +12.0 %; without E, NHF_SRC_WALL=2: 0.4 %, +2.6 %). The momentum keeps the slip.
//                              1: E counts at the pressure nodes that touch water in their own column (the keel) and nowhere
//                                 else, with the same weights in the projection, the water level and the sigma velocity
//                              2: with 1: under a keel (|n_z| > 0.5) the held layer on the water carries (u_p - u_b)_t in the
//                                 part of its height below the hull surface (-0.5 to 0.5) instead of E
//                              (nhflow_bodyflux::wallmass_part, wallmass_rhs, wallmass_flux)
//      NHF_SRC_WREL = 1        (1 Jan 2027, default 0) with NHF_SRC_WALL=4 and NHF_SRC_PHELD: a wall cell that the moving hull sets
//                              free, and the faces between held and free cells, take the tangential velocity of the water
//                              outside. Why: a held wall cell at the hull surface has 1 - chi = about half of it. When the hull
//                              moves on and sets the cell free, it starts with that half, while the mass balance has counted
//                              the whole (NHF_SRC_WALLM=3): a pressure kick, of a whole layer at once where a flat keel passes
//                              the centre of the layer. The kicks take energy from the motion, and the damping grows with the
//                              amplitude (tanker in heave, h/T 1.2, 2 mm with layers of 14 mm: 8 to 14 % above panel theory,
//                              with this 1 to 6 %; 2D section with 5 mm: +41 -> +18 %, the rest is not explained).
//                              (a) in the step in which it is set free the cell is set to the tangential velocity of its probe
//                              point, the normal part stays (6DOF_obj_forcing_nhflow.cpp); (b) the convection of the tangential
//                              momentum through a face between a held and a free cell takes the velocity of the free cell,
//                              in x and y with A 511 2 only (nhflow_HLL.cpp).
//                              FOR ZERO SPEED ONLY, a warning is printed with a stream (NHF_SRC not 0). Tested in a stream in 2D
//                              (1 Jan 2027, NHF_SRC_WALLC=1 without NHF_SRC_WALLM): the false drag coefficient of a cylinder goes
//                              from 0.16 to 0.40 (exact 0, no better on the finer grid), the pressure under a flat keel gets up
//                              to 7.5 points worse; that is part (b), no cell is set free by a hull at rest. The damping of a
//                              section in heave still gets better there. A hull that moves ahead through water at rest is the
//                              same flow, but is not recognised.
//                              At zero speed tested in forced heave with NHF_SRC_WALLC=2, NHF_SRC_WALLM=3 and NHF_SRC_GB=1 only:
//                              not in waves, not with a free hull. After a restart the cells set free in the first step are not
//                              seen
//      NHF_SRC_WALL = 5        (4 Dec 2026, experiment) the slip wall of 4 inside the pressure projection: the held cells (core and
//                              wall cells) take no pressure correction, their faces are closed in the Poisson matrix and carry
//                              a prescribed velocity in the divergence (the body-flux terms of X 15 11, nhflow_bodyflux.h, with
//                              open fractions 0 or 1); the pressure of the closed nodes is continued from the water. Why: with 4
//                              the held cells are set before and again after the projection, which treats them as water; the
//                              loads then depend on the time step and the pressure of the first cell outside the hull is wrong
//                              (Cases/forcing_tests, 2D cylinder and box).
//                              NHF_SRC_WALLP = bits, default 1: 1 projection, 2 the continuity flux of the water level with the
//                              same face velocities, 4 the momentum fluxes at the closed faces as a reflective wall, 8 with 4:
//                              tangential momentum at the closed faces with the velocity of the water cell and the HLL flux
//                              at the open faces (without 8: the continuity flux times the upwind cell in all columns near
//                              the hull, as X 15 11; no effect with A 511 2, whose tangential fluxes take the flux of the
//                              layer through a closed face with the velocity of the water side), 16 with 4: normal momentum at the closed faces without the jump term
//                              of the mirror pair (c D (u_water - u_face), c = sqrt(g D): where the faces of the steps
//                              carry less than the flow along the hull it holds the water back, the staircase again);
//                              the pressure terms of the water side and its momentum carried by the flux of the face, as
//                              at a domain wall; 32 with 2: the continuity flux of the wall at the closed faces only, the
//                              open faces near the hull keep the HLL flux; 64 with 2 and 32: the continuity flux without the
//                              HLL jump term also in the open layers of a face that is closed in the top layer, the water line
//                              (the level under the hull does not follow the waves, and the jump lets the water level through
//                              below the keel; 2D box 0.67 -> 0.90, but no dissipation in a stream: DTMB 5512, job 1851180,
//                              unstable in the ramp); 128 with 2: the open part of these faces takes the water depth from the
//                              side the water comes from instead of the mean (nhflow_bodyflux.h); 256 with 2 and 32: the open faces keep the HLL flux, and
//                              a column with a free surface gets back what the jump term takes from it through a face to a column
//                              under the hull (the level there is no free surface: it follows the level outside as before, but
//                              not with the water of the wave); 512: the jump term for the total head eta + q / g, q the
//                              non-hydrostatic pressure of the layer, at the faces that lost it (with 64 or without 32) or, with
//                              256, as what the water outside keeps of it. With 2 or 4 the closed faces carry two velocities: the
//                              projection works on u - chi S, the fluxes on u (wfx, fcx below). Why 2 and 4: a face between
//                              a held cell and the water is otherwise a face between two water columns, and a difference of
//                              their levels drives water and momentum through the hull (2D box in waves, exact reflection 1:
//                              0.46-0.60 with the projection alone, 0.63-0.66 with every forcing hull before, 1.01 with 7)
//                              NHF_SRC_WALLU = what the closed faces carry: 1 (default) the velocity the held cell is forced to,
//                              2 the mean of the two cells of the face, 0 the normal velocity of the hull (the staircase as the
//                              wall; drag as the plain direct forcing); 3 the held cells as cells with a given velocity: they
//                              keep their pressure nodes and their continuity, the faces to the water are half open (only the
//                              water cell of the face is corrected), the held cells take no correction; 4 as 1, the faces to
//                              the water with the flow outside continued into the held cell (normal velocity of the hull,
//                              full tangential velocity of the water at the probe point) instead of its target
//                              NHF_SRC_WALLS = sources next to the wall: 0 (default) all as with 4, 1 none in the water within
//                              two cells of a held cell (unstable), 2 none in the held cells either
//                              NHF_SRC_WALLH = 1 (default) only the wall cells with a complete target (slip wall with its
//                              probe point in the water) are held in the projection, the others stay cells of the
//                              projection as with 4; 0 all (a ship hull then fails: free tangential velocity in held cells)
//                              NHF_SRC_DIAG = n test print of the fastest cell and the held cell with the largest target
//                              (sixdof_obj_nhflow::srcwall_links)
//      NHF_LOAD_D = d          loads of the source hull from the water outside its band, sampled at the distance d along the
//                              normal, with the mass of the water layer in between; NHF_LOAD_PAR = 1 two samples (d, 2 d);
//                              NHF_LOAD_DN = c the distance is at least c cells along the normal, c (|n_x| dx + |n_y| dy +
//                              |n_z| dz) at the point (the pressure of the first cell and a half in front of a held cell
//                              is not that of the water); NHF_LOAD_PROBE = "d1,d2,.." loads at these distances written beside the run;
//                              NHF_LOAD_MASK = 1 the pressure of the loads interpolated from the nodes of the water only (nodes
//                              between two closed cells of NHF_SRC_WALL=5 dropped); NHF_LOAD_BINS = "n,x0,x1" test output of the
//                              vertical load in n sections along the hull (6DOF_obj_nhflow_forces_stl.cpp)
//      NHF_AM = c | "a1,..,a6" free hull: a given added mass on both sides of the equation of motion beside the layer of NHF_LOAD_D,
//                              c times mass and inertia of the body or the diagonal [kg, kg m2]. Needed with NHF_SRC_WALL=5
//                              where the added mass of the hull exceeds its mass (the alternating mode of the explicit
//                              coupling, 6DOF_obj_solve.cpp)
//      NHF_SRC_RAMP = T        the sources grow from 0 over the first T seconds (soft start, see 6DOF_obj_forcing_nhflow.cpp); with
//                              NHF_SRC_VMATCH=3 the stream the interior is held at grows with them, U0 + ramp (V - U0)
//      NHF_SRC_LOCAL = 1|2|3   with NHF_SRC_VMATCH=3 (experiment, 20 Nov): rows of cells where the hull is thinner than the band
//                              (no forced cell: ends, keel) take the local flow as the stream, V = (u_r, ., w_r) with the
//                              chi-weighted mean velocity of the row (1: u and w, 2: u only, 3: w only), relaxed over
//                              NHF_SRC_LTAU [s] (0.2); their sources then follow the local velocity, 2 (u_r b_x + w_r b_z)
//                              RESULT (Wigley, Fn 0.289): C_wp 1.428e-3 -> 1.620e-3, wrong direction. div(chi V) keeps the flux of the
//                              row: what the sources of the tip lose reappears where the row meets the cored rows (blunter bow)
//      NHF_SRC_THIN = 1        with NHF_SRC_FORCE=2 and NHF_SRC_VMATCH=3 (experiment, 20 Nov): rows of cells where the hull is thinner
//                              than the band (no forced cell) get a core: the cells inside the hull next to the centre plane of the
//                              row are forced to the stream in x and z (v free)
//                              RESULT (Wigley, Fn 0.289): C_wp -3 % (psi 0.043) / -5 % (0.060), band dependence halved, but a
//                              numerical wake (u/U 0.94-0.97 behind the stern, C 0.55e-3): the level-following stream
//                              (NHF_SRC_VFLUX) has not the total head of the outer flow, forced up to the stern end it leaves
//                              the hull with a deficit. Do not use as it is
//      NHF_SRC_QV = theta      momentum of the source water: theta V + (1 - theta) u per mass, V = ((1 + k1) Us, 0, 0) the
//                              stream inside the hull, u the velocity of the cell (default theta = 0). With the transparent
//                              interior the sources make the water of the stream inside and the sinks take it away again:
//                              two fluids in the band, the one inside with V. With u (theta = 0) the sinks at the stern take
//                              less momentum than the stream brings, the rest leaves as a jet (Wigley double body: u = 1.04 U
//                              behind the stern, thrust 20 N = -2.9e-3 of 1/2 rho U^2 S, Cases/WIGLEY/db_n075)
// Explicit RK2 (A 510 2), Cartesian grid. On a curvilinear grid the sigma velocity (nhflow_sigma_omega) has no source term, with
// RK3 (A 510 3) the water level (nhflow_fsf_rk3) has none: check() refuses both.

class lexer;
class ghostcell;

namespace nhflow_srchull
{
    bool active();
    void check(lexer*, ghostcell*);     // start of the run: stops it where a term of the sources is missing (driver_logic_nhflow)
    double stream();
    double k1();
    bool water();                       // NHF_SRC_WATER=1: the body cells are water for the solver (DF = 1)
    double qv();                        // NHF_SRC_QV = theta: the source water carries theta V + (1 - theta) u, V the stream inside
    bool mirror();                      // NHF_SRC_FORCE=3: mirror hull, the cells inside the hull (FB < 0) are ghost cells and no water:
                                        // out of the pressure projection (rhs 0 at the nodes inside), the water level and the sigma velocity
    int feedback();                     // NHF_SRC_FB: 1 strength from the local flow (no k1), 2 without the w term, +10 every stage
    int wallp();                        // NHF_SRC_WALL=5: bits of NHF_SRC_WALLP (default 1), 0 otherwise
    int wallu();                        // NHF_SRC_WALL=5: NHF_SRC_WALLU (default 1), -1 otherwise
    int opt();                          // NHF_SRC_OPT, tests: 1 no momentum term, 2 no sigma velocity term, 4 no water level term
    
    extern std::vector<double> q;       // source of the cells [1/s], index IJK; empty until the first stage
    
    // NHF_SRC_VMATCH=3: chi V, the field inside the hull times the hull indicator (index IJK, with ghost cells; empty: not used).
    // The pressure projection then takes u - chi V instead of u and no q (nhflow_pjm::rhs, nhflow_pjm_corr::rhs)
    extern std::vector<double> cv1, cv2, cv3;
    
    // NHF_SRC_WALL=5 with the wall in the fluxes of the water level and the momentum (NHF_SRC_WALLP bits 2, 4); index IJK, with
    // ghost cells; empty: not used (sixdof_obj_nhflow::srcwall_links).
    // wfx, wfy: the velocity of the closed x and y faces for the pressure projection, in its field u - chi S. d->FBUX, FBUY
    //           then hold the velocity of these faces in the field u of the fluxes: wfx + the mean chi S of the two cells,
    //           the face value that the source q = div(chi S) of the water level is the divergence of
    // fcx, fcy: the faces in the fluxes: 1 open, 0 closed with the velocity d->FBUX, FBUY, -1 closed with the mean velocity
    //           of the two cells (NHF_SRC_WALLU=3)
    extern std::vector<double> wfx, wfy, fcx, fcy;
    
    // NHF_SRC_WALLP bit 256: what the jump term of the HLL continuity flux takes from a cell of a column with a free surface
    // through its faces to the columns under the hull, given back to the cell [m/s per unit sigma; index IJK; empty: not used]
    // (nhflow_bodyflux::continuity_flux; water level nhflow_fsf_rk2, sigma velocity nhflow_sigma_omega, momentum nhflow_HLL)
    extern std::vector<double> gb;

    // NHF_SRC_PHELD: 1 in the cells that the forcing holds in all three components (the core and the wall cells with a
    // complete target), 0 elsewhere; index IJK, with ghost cells; empty: not used (sixdof_obj_nhflow::forcing_kernel_nhflow).
    // A pressure node with held cells only around it gets no right-hand side in the projection (nhflow_pjm_corr::rhs, nhflow_pjm::rhs)
    extern std::vector<double> held;
    bool pheld();                       // NHF_SRC_PHELD>0
    int pheldm();                       // NHF_SRC_PHELD: 1 no right-hand side between held cells, 2 no sum of the pressure there

    // NHF_SRC_WALLM: the horizontal slip part of the held wall cells (index IJK, with ghost cells; empty: not used).
    // sw: the slip part E in the velocity of the cell, sm: what it counts at a pressure node of the mass balance,
    // sl: the part of E that is no flux of the water level, E - (share of the live nodes of the cell) sm,
    // sr: the slip velocity (u_p - u_b)_t, sh: height of the hull surface above the lower face of the cell / layer thickness
    // (below -10: not under a keel), sb: weight of the keel part
    extern std::vector<double> sw1, sw2, sm1, sm2, sl1, sl2, sr1, sr2, sh, sb;
    int wallm();                        // NHF_SRC_WALLM (0 without NHF_SRC_WALL=4 and NHF_SRC_PHELD=1)
    bool wrel();                        // NHF_SRC_WREL (off without NHF_SRC_WALL=4 and NHF_SRC_PHELD)

    // momentum budget of the hull representation (REEF3D_srchull.dat): x and z momentum that the level reset of the pierced
    // columns (X 13 1, nhflow_fsf_body) gave to the water in its last stage [kg m/s] of this rank, and alpha dt of that stage
    extern double x13_mx, x13_mz, x13_adt, x13_dv;
    
    inline double at(int n) {return q.empty() ? 0.0 : q[n];}
    inline double back(int n) {return gb.empty() ? 0.0 : gb[n];}
}

#endif
