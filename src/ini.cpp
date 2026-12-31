/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs
 *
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

#include "control.h"
#include <math.h>

void control::ini_default()
{
    // Hydrodynamic Models
    A10 = 6;  // int hydrodynamic models: 2 SFLOW, 3 FNPF, 5 NHFLOW, 6 CFD, 7 Spectral

    // SFLOW
    A209 = 1;       // int interpolation sweeps for bed
    A210 = 3;       // int time scheme for SFLOW velocities: 2 / 3 explicit SSP-RK2 / RK3, 11 / 12 / 13 semi-implicit with a one-step (BCG) / SSP-RK2 / RK3 predictor
    A211 = 4;       // int convection scheme for SLOW velocities
    A212 = -1;      // int diffusion treatment for SFLOW velocities (-1: not set, becomes 1 with a turbulence model A 260 > 0, else 0)
    A213 = 1;       // int SFLOW WENO5 nonlinear weights (A 211 4): 0 WENO-JS, 1 WENO-Z (default), 2 TENO5
    A214 = 1;       // int convection for vertical velocity
    A225 = 1;       // int SFLOW Riemann solver: 1 HLL, 2 HLLC (contact-resolving tangential fluxes)
    A217 = 2;       // int slip or no-slip boundary conditions
    A218 = 0;       // int turn on roughness
    A219 = 1;       // int additional courant number constraint
    A220 = 2;       // int non-hydrostatic pressure scheme for SFLOW
    A221 = 1;       // int SFLOW non-hydrostatic pressure at the shoreline: 0 off within two cells of a dry cell, 1 off in the cells next to a dry cell, 2 as 1 and dry land above the water of a cell deeper than its cell size is a wall (sflow_drywall.h)
    A222 = 1.0e-5;  // double SFLOW TENO5 cutoff C_T (A 213 2)
    A224 = 1.159;   // double dispersion parameter alpha for A 220 3 (1: quadratic, 1.159: optimised)
    A240 = 1;       // int FSF algorithm SFLOW
    A242 = 0;       // int non-hydostatic pressure for shallow areas
    A243 = 2;       // int turn on wetting-drying (SFLOW explicit and semi-implicit; 0 off)
    A244 = 0.001;   // double absolute wetting criterion value
    A246 = 1;       // int turn on breaking
    A247 = 0.6;     // double breaking parameter alpha
    A248 = 0;       // int turn on breaking persistence
    A249 = 0.3;     // double breaking persistence parameter beta
    A250 = 1.86;    // double viscosity breaking wave
    A226 = 0;       // int SFLOW free surface: 0 explicit (HLL), 1 semi-implicit theta method (set from A 210 12 / 13, lexer_read)
    A227 = 0.55;    // double SFLOW semi-implicit: implicitness theta of the free surface
    A228 = 0.0;     // double SFLOW semi-implicit: maximum time step (s), 0 no cap
    A229 = 1;       // int SFLOW semi-implicit: wetting and drying iteration (Casulli 2009), 0 off (set from A 243, lexer_read)
    A232 = 0.05;    // double SFLOW thin water depth: semi-implicit, below it the cell velocities of the momentum predictor are desingularised; with B 60, below it the Froude number next to a dry cell is limited to 0.1 A 531
    A233 = 0;       // int SFLOW semi-implicit, hydrostatic eta system: 0 BiCGStab with one V(1,1) cycle as preconditioner, started from eta^n; 1 V(2,2) cycles (BiCGStab where they stall), started from the level extrapolated from the last two steps
    A234 = 1;       // int SFLOW semi-implicit with the non-hydrostatic pressure (A 220 2/3), coupled eta-P solve: the preconditioner (its matrices and multigrid levels) is set up again after at most this many steps; 1 every step. Earlier when the non-hydrostatic cells change, the time step changes by more than a quarter, a cell dries, or the solve needs two iterations more than with the new preconditioner
    A231 = 0.0;     // double SFLOW semi-implicit: mass flux dissipation for transcritical flow, 0 off
    A236 = 1;       // int SFLOW semi-implicit, RK predictors (A 210 12/13), hydrostatic: 1 in fast flow (Froude number above 0.5, full from 1) the later stages advect with the state of the stage time (discharge, depth and velocity with the acceleration of gravity and bed friction at t^n), flow Courant number there at most 0.8 (A 210 13) or 0.5 (A 210 12); 2 also in slow flow where the step resolves the gravity waves (gravity wave Courant number of the cell up to 1, fading to 2); 0 off (q^n and H^n in all stages)
    A235 = -1.0;    // double SFLOW semi-implicit: flow Courant number of the step, dt max(|u|/dx + |v|/dy); not given (< 0): 0.8 N 47 (A 210 11), 2 N 47 (A 210 12/13)
    A251 = 0;       // double fsf-slope in x-dir
    A260 = 0;       // int turbulence model
    A270 = 0;       // int SFLOW on a device (sflow_device.h), the explicit hydrostatic step (A 210 2/3, A 220 0) with wetting and drying in a closed basin on one rank, in single precision: 0 CPU, 1 Metal GPU (macOS), 2 reference device (the kernels on the CPU, single precision), 3 reference device in double (as the CPU path to round-off)
    A500 = 0;       // int NHFLOW on a device (nhflow_device.h), the explicit hydrostatic step (A 510 2/3, A 520 0) with all cells wet on one rank, in single precision: 0 CPU, 1 Metal GPU (macOS), 2 reference device (the kernels on the CPU, single precision), 3 reference device in double (as the CPU step to round-off); a case it cannot run stays on the CPU step
    A261 = 0.267;   // double length scale factor
    A262 = 0.0667;  // double parabolic turbulence model factor
    A263 = 10.0;    // double eddyv limiter factor set to high
    A264 = 3.6;     // double epsilon coefficient ce_gamma (Rastogi & Rodi 1978: nu_t = 0.077 u* h)

    // FNPF
    A305 = 0.5;     // double FNPF theta of the theta-Robin time integration (A 310 5), A 300 before fnpf_theta_robin/0012
    A301_1 = 0.0;   // double FNPF initial standing wave: amplitude [m], 0 off
    A301_2 = 1.0;   // double FNPF initial standing wave: wave length [m]
    A304 = 1.0e-3;  // double FNPF theta-Robin (A 310 5): corrector stops when the change is below A304 times the solution (0: always A302 passes)
    A379_1 = 0.0;   // double FNPF theta-Robin (A 310 5), A 343 >= 1: theta + A379_1 within A379_2 [m] of the still-water coastline (0: off; patch 0034)
    A379_2 = 0.0;   // double FNPF theta-Robin (A 310 5): distance [m] from the still-water coastline of A 379
    A333 = 0.0;     // double FNPF theta-Robin (A 310 5), A 343 >= 1: > 0 the coastline relaxation per time as RK3 at N 47 A333 (0: as the zones, A 303)
    A303 = -200.0;  // double FNPF theta-Robin (A 310 5): relaxation zones, >0: factors r^(dt/A303); 0: r per step; -1<A303<0: per time as the three RK3 stages at N 47 -A303; <=-1: as an RK3 run with -A303 steps per period of the wave input (patch 0032); per step at least as one RK3 step
    A306 = 1;       // int FNPF theta-Robin (A 310 5): linear solver, 1 REEFMG (N 10 1, 2D/3D, MPI), 2 Eigen SparseLU (2D, serial)
    A308 = 0.0;     // double FNPF theta-Robin (A 310 5, A 305 0.5): safety factor c of the 4th-order phase (Newmark beta = max(1/12, 1/4 - 1/(c omega_max dt)^2)); 0: Crank-Nicolson (beta 1/4)
    A307 = 1.0e-2;  // double FNPF theta-Robin (A 310 5), REEFMG with corrector passes: each solve reduces its residual by A307 from the warm start (0: N 44)
    A302 = 4;       // int FNPF theta-Robin (A 310 5): max corrector passes (sigma grid of eta^n+1, N at t^n+1/2 trapezoidal, cross terms of the last solution)
    A309 = 1;       // int interpolation sweeps for bed
    A310 = 3;       // int time scheme for FNPF velocities
    A311 = 5;       // int convection scheme for FNPF velocities
    A312 = 2;       // int discretization for second-order gradient
    A313 = 3;       // int discretization for bed bc
    A314 = 2;       // int linear/non-linear
    A316 = -1;      // int wet-dry WENO5 near the shoreline: 0 legacy (zero gradient), 1 first-order fallback from wet neighbours; -1 (not given): 1 with dynamic wetting-drying (A 343 2/3), 0 with the static coastline (A 343 0/1)
    A318 = 0;       // int WENO5 nonlinear weights for FNPF free-surface gradients: 0 WENO-JS, 1 WENO-Z, 2 TENO5
    A319 = 1.0e-5;  // double TENO5 cutoff C_T for FNPF (A318 2)
    A320 = 1;       // int FNPF Laplace equation: 1 second order (cds2); 2 the horizontal derivatives (d2/dx2, d2/dy2 and the x, y differences of the sigma cross terms) of fourth order in the RK3 / RK4 stage solves, as a correction of the right-hand side from the start value of the solve (A 321 >= 1; exact with the Picard passes A 324); mirror image at walls; second order within two cells of dry columns, the wave maker B 98 3/4 and the active beach B 99 3/4, with mesh refinement (G 1), resolved bodies (X 10) and theta-Robin (A 310 5)
    A430 = 0.0;     // double FNPF Laplace, RK3/RK4 stage solves (REEFMG): residual tolerance relative to the right-hand side of the potential without its mean surface value (0: N 44, relative to the full right-hand side)
    A321 = 2;       // int FNPF Laplace, RK3/RK4 stage solves: 1 start value extrapolated in time from the solution of the last step (one 3D array), 2 (default) as 1 and the coarse levels of REEFMG of the first stage solve kept for the other stages of the step; 0 start value and coarse levels as before 11 November 2026
    A324 = 0;       // int FNPF Laplace: max Picard iterations for the explicit sigma cross-derivative terms (0 = lagged by one RK stage, legacy)
    A325 = 1.0e-3;  // double FNPF Laplace: Picard stop when the change is below A325 times the change of the first solve (A324>0)
    A328 = -1;      // int FNPF Laplace: 1 sigma cross-derivatives implicit, 15-point (2D: 9-point) operator in REEFMG's BiCGStab, 7-point V-cycle preconditioner (N 10 1 only); 0 explicit; default: 1 with RK4 (A 310 4) and REEFMG, else 0
    A326 = 0.0;     // double static coastline (A343 1): coastline relaxation towards the running mean of eta, Fi over this time scale (s) instead of 0; 0 = relax to 0
    A329 = 1;       // int wave maker BC order

    A330 = 10;      // int dynamic wetting-drying (A343 2/3): minimum number of time steps a rewetted cell stays wet
    A331 = 1.0;     // double dynamic wetting-drying (A343 2/3): rewetting hysteresis margin as factor of A344
    A332 = 2;       // int dynamic wetting-drying (A343 2/3): width in cells of the front viscosity band (viscosity A346 with A358 1, needs A350 1), 0 off
    A334 = 1;       // int dynamic wetting-drying (A343 2/3): redistribute wet-dry clamp volume to wet neighbours: 1 on, 0 off
    A335 = 1.0e20;  // double runup (A343 2): maximum bed elevation above still water level that can become wet
    A336 = 1;       // int dynamic wetting-drying (A343 2/3): eta gradients at the wet-dry front from wet cells only: 1 on, 0 off
    A337 = 1;       // int static coastline (A343 1): 0 legacy (no coastline viscosity); 1 wet-only Fifsf clamp average, clamp volume redistribution (A334), wet-only eta gradients and Exx=0 at the coast (A336), coastline viscosity A346 (with A358 1) relaxed from 0 at the edge of the coastline band (A341, A342) to A346 at the coastline (needs A350 1, 4 or 5); 2 as 1 plus A346 in thin-film cells (WL < 10*A344); 3 as 2
    A338 = 1;       // int remove wet areas not connected to the main water body (coastline ini): 1 on, 0 off
    A339 = 1;       // int coastline initialization: 1 = fast sweeping, 0 = PDE reinitialization
    A341 = 0.0;     // double coastline damping distance factor for dxm
    A342 = 0.0;     // double coastline damping absolute distance
    A343 = 1;       // int wetting-drying: 0 off, 1 static coastline, 2 dynamic runup and rundown (no coastline damping), 3 dynamic rundown only
    A344 = 0.001;   // double wetting criterion value
    A346 = 1.86;    // double viscosity of the coastline viscosity, used with A358 1
    A347 = 1;       // int coastline relaxation for Fi and eta
    A348 = 1;       // int beach relaxation for Fi and eta
    A349 = 10.0;    // double initial coastline damping distance factor for dxm

    A350 = 0;     // int turn on breaking (which method)
    A351 = 3;     // int type of breaking detection (deep / shallow)
    A352 = 0;     // int additional filtering to viscosity based breaking; A 350 1: 1 shallow (flag 2), 2 deep (flag 1), 3 all; A 350 4/5: 1-3 the filter in all breaking zones; A 350 1, 4, 5: 5 instead of the filter the viscosity dx c/(4*0.5) in the depth-induced zone (A 351 1/3; c the phase speed of the 2 dx wave)
    A354 = 0.6;   // double breaking parameter alpha
    A355 = 1.25;  // double breaking parameter slope alpha
    A356 = 0.1;   // double breaking parameter slope beta
    A357 = 1;     // int breaking for Fi and eta
    A358 = 0;     // int FNPF coastline viscosity A346 (needs A350 1, 4 or 5; A343 1: ramp in the coastline band A341/A342 and A337 2/3 thin-film cells; A343 2/3: front band A332): 0 off (default, as before A337), 1 on

    A361 = 5;     // int breaking filter outer iter
    A362 = 2;     // int breaking filter inner iter
    A365 = 1.86;  // double viscosity breaking wave
    A366 = 1.0;   // double viscosity breaking wave alpha_eta
    A359 = 0.85;  // double breaking A350 4/5 (FNPF), A550 4 (NHFLOW): onset threshold of B = u_s/C at the crest
    A360 = 8.0;   // double breaking A350 4/5 (A350 5: bores only), A550 4: termination when the largest front-face slope is below this angle (deg)
    A364 = 1.0;   // double breaking A350 4: coefficient of the bore (hydraulic jump) dissipation g C H^3/(4 h_c)
    A367 = 1;     // int breaking A350 4/5, A550 5: deep-water breaking strength, 0 off; A350 4: 1 b(Gamma) of Derakhti et al. (2018); A350 5: 1 b(S) = 0.4 (S - 0.08)^2.5 of Romero et al. (2012) with the breaker slope S = k H/2, 2 b(Gamma) of Derakhti et al. (2018) with Gamma fitted over |B - Bth| < A 411
    A369 = 1.64;  // double breaking A350 4/5, A550 5: onset in deep and intermediate water at B > A359 - A369/sqrt(N), N = cells per crest wavelength (0: A359 everywhere); A350 5, A550 5: faded out between N = 120 and 200

    A370 = 0;                                     // int wind model
    A371_u = 0.0;                                 // double wind velocity
    A371_dir = 0.0;                               // double wind direction
    A372 = 0;                                     // int wind forcing area
    A372_xs = A372_xe = A372_ys = A372_ye = 0.0;  // double wind forcing area
    A373 = 1;                                     // int wind forcing region
    A374 = 0;                                     // int wind decay
    A375 = 32.0;                                  // double Miles/Plant wind input coefficient beta, p_a = beta*rho_a*u*^2*deta/dn
    A376_s = 0.5;                                 // double Jeffreys sheltering coefficient
    A376_sc = 0.3;                                // double Jeffreys critical slope
    A376_c = 0.0;                                 // double Jeffreys wave phase speed, <=0: use wave generation celerity
    A377 = 0.0;                                   // double reference depth for wind setup, <=0: mean still water depth
    A378 = 4;                                     // int low-pass filter passes on the wind forcing slope

    A380 = 0;        // int FNPF ice floes, 1: read ice_floes.dat
    A381 = 20.0;     // double ice lid stiffness k/(rho_w*g)
    A382 = 0.2;      // double ice lid damping ratio (of critical, per floe)
    A383 = 0.0055;   // double ice-water drag coefficient
    A384_mu = 0.3;   // double ice contact friction coefficient
    A384_e = 0.0;    // double ice contact restitution coefficient
    A385 = 1;        // int ice floes: domain boundaries act as walls
    A386 = 4;        // int ice footprint supersampling per cell direction
    A387 = -1.0;     // double ice floe print interval in s, <0: follow fsf print settings
    A388 = 30;       // int ice contact solver iterations
    A389 = 2.0;      // double ice footprint edge taper half width in cells
    A390 = 0;        // int ice breaking, bits: 1 flexural, 2 contact splitting, 4 spalling (7 all)
    A391 = 0.5e6;    // double ice flexural strength [Pa]
    A392_K = 1.0e5;  // double ice fracture toughness K_IC [Pa m^0.5] for splitting
    A392_C = 1.0;    // double splitting load coefficient, F = C*K_IC*h*sqrt(D)
    A393 = -1.0;     // double minimum floe size after breaking [m], <0: 4 mean cells
    A394 = 1;        // int ice breaking check every n steps
    A395_dir = 12;   // int flexural cut directions
    A395_off = 64;   // int flexural beam bins (cut positions) per direction
    A396 = 0.05;     // double contact force averaging time for splitting [s]
    A397_E = 5.0e9;  // double ice Young's modulus [Pa] for the flexural stress, <=0: rigid-floe statics
    A397_nu = 0.3;   // double ice Poisson ratio
    A398 = 0.0;      // double ice crushing strength [Pa], contact force cap sigma_c*h*w, <=0: off
    A399_m = 0.0;    // double Weibull modulus of the flexural strength, <=0: no scatter, no size effect
    A399_A = 1.0;    // double Weibull reference area [m^2]
    A399_seed = 1;   // int Weibull random seed
    A400 = 1;        // int ice: max flexural cracks per floe and check
    A401 = 1;        // int ice: radial cracks per contact splitting event
    A402_L = -1.0;   // double ice spall length [m], <0: floe thickness
    A402_C = 3.0;    // double ice spall locality: chip chord <= C*chip depth
    A402_T = 1.0;    // double ice rubble lid fade-out time [s]
    A406 = 3;        // int FNPF theta-Robin (A 310 5): a step whose Laplace solves fail is repeated with half the step, at most A406 times (0: off; patch 0038)
    A404 = 0.44;     // double breaking A350 5 (FNPF), A550 5 (NHFLOW): limiting slope k H/2 of a breaker (Stokes 0.44): onset above 1.25 A404 whatever B, no end and the largest absorption above A404 (0: off)
    A407 = 0.068;    // double breaking A350 5 (FNPF), A550 5 (NHFLOW): largest breaking strength b of the deep-water breakers (the largest b of the data of Derakhti et al. 2018; Mohanlal et al. 2023 used 0.02)
    A408 = 0.75;     // double breaking A350 5, A550 5: active breaking duration of a deep-water breaker in breaker periods T_b (Derakhti et al. 2018: 0.75)
    A409 = 0.25;     // double breaking A350 5, A550 5: largest energy loss of one deep-water breaker as fraction of g H_b^2 L_b / 8 (Rapp & Melville 1990, Tian et al. 2010: up to 0.25)
    A412 = 3;        // int breaking A350 5 (FNPF): dissipation of the deep-water breakers, 1 eddy viscosity on the front face (as A350 4), 2 absorbing surface pressure, 3 half each (NHFLOW A550 5: the breaking viscosity alone)
    A411 = 0.03;     // double breaking A350 5, A550 5: half width of the B window |B - Bth| of the fit Gamma = T_b dB/dt (Derakhti et al. 2018: 0.03)
    A405 = 1.0;      // double breaking A350 4/5 (FNPF): crest points kept out of this fraction of each relaxation zone, from its outer end (1: the whole zone; 0.5: breaking in the inner half, where the target weight is below 5 %)
    A403 = 1.0;      // double ice lid time step factor, dt <= A403/omega_lid; <0: old limit dt*1/sqrt(1+A381)
    A414 = 0;        // int ice: overwash, 1: water washing over the floe tops (weir flow over the edges, weight, inertia and inflow momentum on the floe)
    A416 = 1.0;      // double ice: cap of the lid pressure in units of the full-submergence buoyancy rho_w*g*(h + h_over); 0: no cap
    A417 = 0.5;      // double ice: form drag coefficient C_e of the submerged floe edges (0: off); resists the mean drift, without it floes accelerate
    A415 = 0.4;      // double ice overwash: weir coefficient C_w of q = C_w*sqrt(2g)*dh^1.5 per edge length
    A413 = 1.5e-3;   // double ice: air-ice drag coefficient of the floes' top surface (wind A 371), tau = rho_a*A413*|U10-u|*(U10-u); 0: no wind drag

    // FNPF two-layer internal waves
    A450 = 0;     // int FNPF two-layer internal wave model, 1: on
    A451 = 0.1;   // double upper layer thickness h_u at rest [m]
    A452 = 0.97;  // double density ratio R = rho_u/rho_l
    A453 = 10;    // int upper layer sigma cells
    A454 = 10;    // int lower layer sigma cells
    A455 = 1;     // int two-layer sigma grid, 0: uniform, 1: clustered at the interface and surface
    A456 = 0;     // int two-layer wave, 0: none, 1: linear regular wave, 2: KdV internal solitary wave
    A457 = 0.01;  // double two-layer wave amplitude (interface; surface for A 460 1) [m], solitary: signed
    A458 = 10.0;  // double two-layer regular wave period [s]
    A459 = 0.0;   // double two-layer solitary wave initial crest position x [m]
    A460 = 0;     // int two-layer regular wave mode, 0: internal, 1: surface
    A461 = 0;     // int two-layer initialise the whole domain from the theory, 0: off, 1: on
    A462 = 0.0;   // double two-layer regular wave ramp-up time [s]
    A463 = 0;     // int two-layer Laplace Picard iterations for the sigma cross terms
    A464 = -1.0;  // double two-layer slice output interval [s], <=0: off
    A465 = 0;     // int two-layer filter every n time steps, 0: off
    A466 = 0;     // int two-layer print vertical section with velocities at the slice interval
    A467 = 4.0;   // double two-layer relaxation zones: e-foldings over the zone crossing time
    A468 = 0.0;   // double two-layer interface hump (A 456 3) centre y [m]
    A469 = 1.0;   // double two-layer interface hump (A 456 3) radius [m]
    A470 = 2;     // int two-layer vertical discretisation order, 2 or 4 (defect correction)

    // PTF

    // NHFLOW
    A509 = 1;        // int interpolation sweeps for bed
    A510 = 2;        // int NFHLOW time scheme: 2 / 3 explicit SSP-RK2 / RK3; 11 / 12 / 13 semi-implicit theta step with a one-step (BCG advection) / SSP-RK2 / SSP-RK3 predictor
    A511 = 1;        // int NHFLOW flux of the explicit step: 1 HLL, 2 HLLC (the semi-implicit A 510 11/12/13 has its own)
    A512 = 0;        // int NHFLOW diffusion
    A513 = 1;        // int NHFLOW wall diffusion
    A514 = 4;        // int NHFLOW reconstruction
    A515 = 1;        // int Dirichlet wave BC type: 1 still-water flux, 2 actual-depth flux, 3 theoretical eta, 4 mass-conservative (still-water flux, U=UH/D, exact face flux)
    A516 = 1;        // int forcing WL/eta treatment
    A517 = 1;        // int preserve tangential velocities for forcing
    A518 = 1;        // int NHFLOW bed BC of the velocity: 1 wall-function bed (mirrored ghosts, bed shear from A 519), 2 resolved no-slip bed (u = 0 on the bed face)
    A519 = -1;       // int turn on bed roughness (not given: 1 with a turbulence model A 560 or sediment S 10, else 0; lexer_read)
    A520 = 2;        // int NHFLOW pressure scheme: 0 hydrostatic, 1 projection, 2 incremental projection
    A521 = 0;        // int wetdry/forcing flux
    A524 = 2;        // int sigma gradients
    A526 = 1.1;      // double direct forcing factor
    A527 = 0;        // int NHFLOW WENO5 nonlinear weights (A514 4,5): 0 WENO-JS (default), 1 WENO-Z, 2 TENO5
    A528 = 1.0e-5;   // double NHFLOW TENO5 cutoff C_T (A527 2)
    A529 = 0;        // int NHFLOW Poisson sigma cross terms: 0 explicit (P of the last solve), 1 implicit in the matrix, 15-point (2D: 9-point) operator in REEFMG's BiCGStab (N 10 1 only)
    A530 = 0;        // int NHFLOW Poisson sigma cross terms in porous cells (POR < 1): 0 off, 1 on
    A531 = 3.0;      // double Froude number limiter
    A532 = 1;        // int  Froude number limiter area
    A533 = 0;        // int  add veritcal velocity to CFL
    A534 = 0;        // int NHFLOW semi-implicit free surface (theta method), set from A 510 11/12/13 (lexer_read; no longer a ctrl.txt key)
    A535 = 0.5;      // double NHFLOW semi-implicit: theta
    A536 = 0.0;      // double NHFLOW semi-implicit: maximum time step (s), 0: explicit gravity wave limit
    A537 = 1;        // int NHFLOW semi-implicit: wetting and drying iteration (Casulli 2009), 0 off
    A505 = 0;        // int NHFLOW semi-implicit: relaxation zones (B 98 2, B 99 1/2, B 520) 0 blended once after the step (B 95 as given), 1 inside the step as an implicit damping term of momentum and water level (one Cartesian grid, else blended), sigma dt = -ln r of the zone weight of the step; with B 95 0 the zones relax per unit time with the reference step 0.2 dx/sqrt(g h_max) from the grid, the zone strength of the explicit RK2 step, for any time step
    A538 = 0.0;      // double NHFLOW semi-implicit: mass flux dissipation for transcritical flow, 0 off
    A506 = 1.0e-4;   // double NHFLOW semi-implicit with A 520 > 0 (2D, MPI): tolerance of the coupled eta-phi solve relative to the residual of the step's guess (FGMRES, max |r| <= A 506 max |r0|, rows in metres); the band LU of one row of columns is direct
    A539 = 0;        // int no longer used on one grid: the semi-implicit NHFLOW takes the non-orthogonal part of the face gradients on a non-orthogonal curvilinear grid by itself (still read; multi-block and refined grids: 1 as before)
    A540 = 1;        // int NFHLOW wetdry scheme
    A508 = 0;        // int NHFLOW explicit (A 510 2/3, A 520 1/2): 1: fourth-order horizontal divergence and pressure gradient of the projection (nhflow_pjm_ho.h; second order next to boundaries, dry cells and solids, and on curvilinear, multi-block and refined grids, with membranes, thin bodies and 6DOF), 0: second order (default: the fourth-order projection grew grid-scale noise in breaking waves, Cox et al. 1996). No effect on the semi-implicit step (A 510 11/12/13), which uses its fourth-order operators on one Cartesian grid anyway
    A507 = 0;        // int NHFLOW semi-implicit with A 520 > 0 (2D, MPI): 1: eta and phi solved one after the other (one block Gauss-Seidel pass over the coupled system, eta with phi of the guess, then phi with the new eta), 0: the coupled solve
    A541 = 0.0;      // double NHFLOW dry land next to deep water: a column deeper than A 541 times its horizontal cell size keeps its non-hydrostatic pressure next to dry cells, which are walls for it (dp/dn = 0, mirrored normal velocity; explicit and semi-implicit); 0: every column next to dry cells is hydrostatic and the dry cells are p = 0 boundaries (the shoreline of a beach)
    A542 = 0.0;      // double NHFLOW breaking (A 550 3/4/5): onset test and viscosity with deta/dt filtered over A 542 h (a front of the captured bore is 4-5 cells wide on every grid; filtered over a physical length the onset does not depend on dx), 0: the cell value
    A543 = 0.0;      // double NHFLOW breaking (A 550) with k-eps / k-omega: share of the energy taken out by the breaking viscosity, vb (2 du/dx^2 + 2 dv/dy^2 + (du/dy+dv/dx)^2), as production of k (and eps/omega); the vertical mixing, the sediment diffusivity and the bed shear of S 16 2 come from k; 0: off
    A544 = 0.001;    // double wetting & drying criterion
    A545 = 10.0;     // double deep criterion
    A547_c = 0.0;    // double NHFLOW semi-implicit (A 547 c nu0): algebraic eddy viscosity, nu_t = c kappa u* z (1 - z/h) + nu0 with u* from the log law of the bed layer (A 519 1); vertical in the column operator, horizontal in the predictor; 0 off (A 560 > 0: the turbulence model instead)
    A547_nu0 = 0.0;  // double NHFLOW semi-implicit: A 547 c nu0, background eddy viscosity (m2/s)
    A600 = 0;        // int NHFLOW semi-implicit (A 510 11/12/13): tracers, 0 off, 1 salinity, 2 salinity and temperature (nhflow_tracer_SI)
    A601_s = 0.0;    // double NHFLOW tracers: A 601 S T, initial salinity (psu) and temperature (deg C), uniform
    A601_t = 15.0;   // double NHFLOW tracers: A 601 S T, initial temperature
    A602 = 0;        // int NHFLOW tracers: A 602 x1 y1 S1 x2 y2 S2 given, initial salinity linear between two points (constant beyond them)
    A602_x1 = A602_y1 = A602_c1 = A602_x2 = A602_y2 = A602_c2 = 0.0;
    A603 = 0;  // int NHFLOW tracers: A 603 x1 y1 T1 x2 y2 T2 given, initial temperature linear between two points
    A603_x1 = A603_y1 = A603_c1 = A603_x2 = A603_y2 = A603_c2 = 0.0;
    A604 = 0.0;           // double NHFLOW tracers: horizontal diffusivity along the sigma layers (m2/s), explicit
    A605_sig = 0.7;       // double NHFLOW tracers: A 605 sigma_t K0, vertical diffusivity K_v = EV/sigma_t + K0 (turbulent Schmidt/Prandtl number)
    A605_k0 = 0.0;        // double NHFLOW tracers: A 605 sigma_t K0, background vertical diffusivity (m2/s)
    A606_s = 0.0;         // double NHFLOW tracers: A 606 S T, inflow values of the discharge boundaries (rivers: B 60, G 54)
    A606_t = 15.0;        // double NHFLOW tracers: A 606 S T, inflow temperature of the discharge boundaries
    A607_s = 35.0;        // double NHFLOW tracers: A 607 S T, inflow values of the water level and radiating boundaries (sea)
    A607_t = 15.0;        // double NHFLOW tracers: A 607 S T, inflow temperature of the sea boundaries
    A608 = 0.0;           // double NHFLOW tracers: Thatcher-Harleman return time of the sea boundaries (s), 0 the sea value at once
    A609 = 2;             // int NHFLOW tracers: horizontal advection, 1 first-order upwind, 2 TVD van Leer, 3 TVD monotonised central
    A611 = 0;             // int NHFLOW tracers: number of A 611 z S points, the initial salinity a function of z (linear between the points sorted by z, constant beyond; over A 601/602)
    A612 = 0;             // int NHFLOW tracers: number of A 612 z T points, the initial temperature a function of z
    A623 = 0;             // int NHFLOW density: mixing damped by the stratification (needs A 620), 0 off, 1 on: A 547 with the stability functions of A 625, k-epsilon with the buoyancy term
    A624 = 0.0;           // double NHFLOW density, k-epsilon with A 623: c3e of the buoyancy term in the epsilon equation for stable stratification (G_b < 0); unstable: 1
    A625_am = 10.0;       // double NHFLOW density, A 547 with A 623: A 625 a_m p_m a_h p_h, nu = nu_n (1 + a_m Ri)^p_m (Munk and Anderson 1948)
    A625_pm = -0.5;       // double
    A625_ah = 3.33;       // double K = nu_n/sigma_t (1 + a_h Ri)^p_h
    A625_ph = -1.5;       // double
    A626_kmin = 1.0e-7;   // double NHFLOW density, k-epsilon with A 623: A 626 k_min c_lim, the floor of k (m2/s2)
    A626_clim = 0.53;     // double the length limit l <= c_lim sqrt(2k)/N (Galperin et al. 1988)
    A549 = 0;             // int NHFLOW semi-implicit (A 510 11/12/13): A 549 m C, momentum advection, 0 flux form in the SSP-RK predictor, 1 semi-Lagrangian (one stage)
    A549_c = 2.0;         // double the Courant number of the time step with A 549 1 (0 < C <= 2.5; at most 1 with a turbulence model)
    A627_c = 0.0;         // double NHFLOW semi-implicit, turbulence model (A 560 > 0): A 627 c h, eddy viscosity >= c times the parabolic profile of A 547 (thin water), 0 off
    A627_h = 0.0;         // double in the columns with depth <= h, tapered to 0 at 2h; h <= 0: all columns
    A613 = 0;             // int NHFLOW tracers: vertical advection, 1 implicit upwind, 2 implicit upwind with the explicit TVD correction (Lax-Wendroff, A 609 limiter); 0: 2 with A 620, else 1
    A620 = 0;             // int NHFLOW semi-implicit: density from the tracers and its pressure gradient, 0 off (passive tracers), 1 linear equation of state, 2 UNESCO 1981 (one atmosphere)
    A621_rho0 = 1025.0;   // double NHFLOW density: A 621 rho0 T0 S0 alpha beta, reference density (Boussinesq; kg/m3)
    A621_t0 = 10.0;       // double NHFLOW density: reference temperature (deg C; and the temperature without A 600 2)
    A621_s0 = 35.0;       // double NHFLOW density: reference salinity (psu)
    A621_alpha = 2.0e-4;  // double NHFLOW density, linear: thermal expansion (1/K)
    A621_beta = 7.6e-4;   // double NHFLOW density, linear: haline contraction (1/psu)
    A614 = 0;             // int NHFLOW tracers: A 614 m a l x0, the A 611/A 612 profiles displaced vertically by eta_i(x): 0 off, 1 a cos(pi (x - x0)/l)
                          // (an internal seiche, mode 1 for l the basin length), 2 a/2 (1 - tanh((x - x0)/l)) (a step of the interface for x < x0 over the width l)
    A614_a = A614_l = A614_x0 = 0.0;
    A622 = 1;     // int NHFLOW density: the pressure gradient on the sigma layers, 1 Shchepetkin and McWilliams (2003), 2 the two-term form (without the cubic corrections)
    A610 = 4;     // int NHFLOW tracers: largest number of substeps of a time step (cells beyond it: first-order outflow of the mixed content)
    A548 = 0;     // int NHFLOW semi-implicit: still water depth of a face between two wet cells, 0 the mean of the two cells, 1 the smaller one (the higher bed, Stelling and Duinmeijer 2003), 2 the smaller one only where one of the cells holds less than 10 A 544 (shoreline films: no flip-flop over bed steps, the conveyance of the channels kept)
    A546 = 0.05;  // double NHFLOW semi-implicit: depth below which the cell velocities of the momentum predictor are desingularised

    A501 = 0.15;  // double breaking eddy viscosity (A 550 3): end of breaking, deta/dt > A 501 sqrt(g h) (Kennedy et al. 2000: 0.08-0.15)
    A502 = 0.5;   // double breaking eddy viscosity (A 550 3): spread over a band of A 502 h around the breaking columns (the crest behind the front); A 550 4: A 502 L_k, L_k = tanh(k h)/k
    A503 = 5.0;   // double breaking eddy viscosity (A 550 3): transition time T* = A 503 sqrt(h/g) (Kennedy et al. 2000: 5)
    A504 = 1.2;   // double breaking eddy viscosity (A 550 3): mixing length coefficient delta_b (Kennedy et al. 2000: 1.2)
    A550 = 0;     // int turn on breaking (1 breaking viscosity A 557, 3 eddy viscosity of Kennedy et al. 2000, 4 as 3 with the deep-water form and the onsets of the crest tracking B = u_s/C of Barthelemy et al. 2018, A 359, A 360; 5 as 4 plus the deep-water breakers of FNPF A 350 5 with the energy-matched viscosity, A 367, A 369, A 404, A 407-A 409, A 411)
    A551 = 3;     // int type of breaking detection (deep / shallow)
    A552 = 0;     // int additional filtering to viscosity based breaking

    A553 = 0.0;   // double NHFLOW breaking viscosity (A 550) in thin water: none below the depth A 553 [m], linear to the full value at 2 A 553 (swash, run-up), 0: off
    A554 = 0.6;   // double breaking parameter alpha (A 550 3: start of breaking, deta/dt > A 554 sqrt(g h); Kennedy et al. 2000: 0.35-0.65)
    A555 = 1.25;  // double breaking parameter slope alpha
    A556 = 1.0;   // double NHFLOW breaking viscosity (A 550): its share on the faces between the layers (vertical stress), 1: in full on all faces (as before); below 1 the horizontal part acts along the sigma layers (no mixed sigma terms) and the undertow keeps its vertical shear; 0: vertical mixing by the turbulence model only (Cox et al. 1996, A 550 3: undertow -11.9 / -9.4 cm/s at L3 / L4, measured -11.6 at L4)
    A557 = 1.86;  // double viscosity breaking wave
    A558 = 0.0;   // double NHFLOW semi-implicit with A 520 > 0: breaking limiter of the vertical velocity |w| <= A 558 sqrt(g H) (Popinet 2020, 0.1 there), 0 off

    A560 = 0;        // int turbulence model
    A564 = 1;        // int eddyv limiter (NHFLOW: 1 realizability, 2 SST; >= 1 also the length-scale limit l <= kappa h)
    A565 = 0;        // int stabilization
    A566 = 0;        // int buoyancy
    A567 = 0;        // int NHFLOW k-eps / k-omega free-surface value of eps / omega with the length scale y' = T 37 (1: k-omega y' = T 37, k-eps y' = T 37 h; 2: T 37; 3: T 37 h) in the top layer; 4: in every layer with y = T 37 + depth of the cell centre below the surface; 5: Naot & Rodi 1982, y' = T 37 h and the distance to the nearest side wall, top layer
    A568 = 1.0;      // double URANS C3 coefficient
    A561 = 0;        // int horizontal/vertical eddy viscosity split (HLES): 0 off, 1 nu_h = nu_t + nu_sgs (vertical-shear production), 2 nu_h = nu_sgs
    A562_cs = 0.15;  // double horizontal Smagorinsky constant for A 561
    A562_nub = 0.0;  // double background horizontal eddy viscosity for A 561
    A563 = 0.0;      // double QCR coefficient C_cr1 (0: off, Spalart 2000: 0.3)
    A559 = 0;        // int NHFLOW EARSM (Wallin & Johansson 2000) with k-omega (A 560 2/22): 0 off, 1 on

    A570 = 0;                                     // int wind model
    A571_u = 0.0;                                 // double wind velocity
    A571_dir = 0.0;                               // double wind direction
    A572 = 0;                                     // int wind forcing area
    A572_xs = A572_xe = A572_ys = A572_ye = 0.0;  // double wind forcing area
    A573 = 1;                                     // int wind forcing region
    A574 = 0;                                     // int wind decay
    A575 = 32.0;                                  // double Miles/Plant wind input coefficient beta
    A576_s = 0.5;                                 // double Jeffreys sheltering coefficient
    A576_sc = 0.3;                                // double Jeffreys critical slope
    A576_c = 0.0;                                 // double Jeffreys wave phase speed, <=0: use wave generation celerity
    A577 = 0.0;                                   // double NHFLOW breaking A 550 4/5: events start only at the onset of the crest tracking (B > A 359), their viscosity waits until the front face is steeper than A 577 deg (the front of the overturning crest), at the latest A 595 sqrt(L_k/g) after the onset; 0 off
    A578 = 4;                                     // int low-pass filter passes on the wind forcing slope
    A579 = 0.0;                                   // double NHFLOW breaking A 550 3/4/5: breaking viscosity at most A 579 h sqrt(g h) (the scale of the surf-zone turbulence, 0.01-0.03), 0 off
    A582 = 0;                                     // int NHFLOW breaking A 550 3/4/5: no breaking viscosity on the rising faces (deta/dt > 0) steeper than A 582 deg (45: the steep bore front free, the undulations behind it damped; 1: all rising faces), 0 off; with A 577 > 0 only in plunging events
    A595 = 2.0;                                   // double NHFLOW breaking A 577: latest start of the breaking viscosity after the onset of the crest tracking, in sqrt(L_k/g)
    A597 = 0.0;                                   // double NHFLOW breaking A 550: no breaking viscosity on the swash (still-water depth WL - eta <= 0, the bed above the still water level), linear to the full value at the still-water depth A 597 [m]; the flags are kept; 0: off
    A598 = 0.0;                                   // double NHFLOW breaking A 597: height above the still water level [m] up to which the breaking viscosity stays on (the lower swash; the taper runs from bed level A 598 above the still water level to A 597 - A 598 below it), 0: as A 597
    A596 = 0.3;                                   // double NHFLOW breaking A 577: plunging events, Iribarren number tan(beta)/sqrt(H_b/L_0) at the onset >= A 596; the others keep A 550 4
    A580 = 0;                                     // int DIVEMesh solids (S): 0 bed level, 1 immersed solids (direct forcing)

    A581 = 0;  // int solid box
    A583 = 0;  // int solid cylinder y
    A584 = 0;  // int solid cylinder z
    A585 = 0;  // int solid cylinder jacket member
    A586 = 0;  // int solid sphere
    A587 = 0;  // int solid wedge x
    A588 = 0;  // int solid wedge y
    A589 = 0;  // int solid wedge z

    A590 = 0;                           // int STL
    A591 = 0;                           // int scaling of stl geometry on/off (set by A 591)
    A591_x = A591_y = A591_z = 1.0;     // double scaling of stl geometry
    A592 = 0;                           // int translation on/off
    A592_dx = A592_dy = A592_dz = 0.0;  // double translation of stl geometry
    A593 = 0;
    A593_x = A593_y = A593_z = A593_phi = A593_theta = A593_psi = 0.0;
    A599 = 0;  // use dlm instead of df

    // Spectral
    A700 = 1;                   // int mode: 1 nonstationary, 2 stationary
    A701 = 32;                  // int number of frequencies (logarithmic spacing)
    A702_fmin = 0.04;           // double lowest frequency [Hz]
    A702_fmax = 1.0;            // double highest frequency [Hz]
    A703 = 36;                  // int number of directions (full circle)
    A704 = 16;                  // int tile size (cells) of the block-sparse action storage
    A784 = 0;                   // int the tile size [cells] of the threaded sweeps on one rank (A 798 > 1, Phase 33): 0 automatic (16, halved while the tile graph has less than 3 tiles per thread along its longest chain)
    A705 = 0.05;                // double minimum water depth of an active (wet) cell [m]
    A706 = 60.0;                // double time step [s]
    A707 = 0;                   // int iterations per time step (0: 1 nonstationary, 50 stationary)
    A708 = 0.001;               // double stationary convergence: max. relative change of Hs per iteration
    A709 = 100.0;               // double convergence: percentage of the active cells that must meet A 708 (stationary) or A 779 (nonstationary, Phase 28) (SWAN npnts, e.g. 99.5)
    A710 = 0;                   // int initial spectrum: 0 zero, 1 parametric (B 85 spectrum, B 93 Hs Tp, B 88 gamma, B 130/131/134 spreading)
    A711 = 0;                   // int boundary spectrum: 0 none, 1 parametric (as A 710 1), 2 SWAN 2D spectrum file seastate-boundary.spc, 3 time series of spectra at many locations (seastate-boundary.spc)
    A712_xm = 1;                // int side x-: 0 open (no incoming waves), 1 boundary spectrum, 2 zero gradient
    A712_xp = 0;                // int side x+ (as x-)
    A712_ym = 0;                // int side y- (as x-)
    A712_yp = 0;                // int side y+ (as x-)
    A713 = 1;                   // int depth and current refraction
    A714 = 1;                   // int frequency shift
    A716_w = 0.0;               // double automatic fine direction sector around the parametric boundary spectrum: largest bin width there [deg] (0 off)
    A716_m = 15.0;              // double ... margin on both sides of the boundary spreading [deg]
    A717 = 0;                   // int computational direction sector (as SWAN CGRID SECTOR): 1 on, set by the key
    A717_th1 = A717_th2 = 0.0;  // double ... from this direction counter-clockwise to this one [deg], ccw from +x (propagation direction); the directions outside are not computed and hold no energy; on uniform directions only those of the sector are stored (Phase 12)
    A720 = 0;                   // int prescribed current (stand-alone runs): 0 none, 1 U linear in x (A 721)
    A721_us = A721_ue = 0.0;    // double U at xs and at xe [m/s]
    A721_xs = A721_xe = 0.0;    // double xs, xe [m]
    A727_x0 = A727_y0 = 0.0;
    A727_x1 = A727_y1 = -1.0;  // double x0 x1 y0 y1 [m]: the initial spectrum of A 710 1 only in the cells with the centre inside the box (Phase 25), off with x1 < x0
    A728 = 4;                  // int drag law of the wind input with A 729 2, numbered as W 207: 1 Garratt, 2 Wu, 3 Smith-Banke, 4 Zijlema et al. (2012), 5 Garratt capped at W 213, 6 Zijlema with the floor W 214
    A729 = 0;                  // int drag of the wind input: 0 Wu (1982), 1 the met drag law W 207 (W 213, W 214), 2 its own law A 728
    A730 = 0;                  // int wind: 0 none, 1 uniform (A 731), 2 the met forcing W 200 (uniform, met-forcing.r3m, vortex, blend)
    A731_u10 = 0.0;            // double wind speed U10 [m/s]
    A731_dir = 0.0;            // double wind direction [deg], direction the wind blows to, ccw from +x
    A732 = 0;                  // int deep-water physics: 0 off, 1 Komen (wind input with wind, whitecapping, quadruplets A 733), 2 van der Westhuysen (Yan wind input, saturation-based whitecapping), 3 Ardhuin et al. 2010 (ST4 as ecWAM IPHYS 1: input with sheltering, swell damping, saturation whitecapping, u* from the wave stress, diagnostic tail), 4 Janssen and Bidlot 2023 (A 732 3 with the gravity-capillary roughness and the renormalised growth rate, ecWAM LLGCBZ0 and LLNORMAGAM)
    A763 = 0.0;                // double A 732 3, 4: beta_max of the Janssen growth rate (ecWAM BETAMAX), 0: the default (1.40 for A 732 3, 1.39 for A 732 4)
    A764 = -1.0;               // double A 732 3, 4: sheltering of the input by the wave stress of the lower frequencies (ecWAM TAUWSHELTER), 0 off, negative: the default (0.25 for A 732 3, 0 for A 732 4)
    A765 = 1;                  // int A 732 3: diagnostic f^-5 tail above max(2.5 f_m, 3 f_PM) (ecWAM IMPHFTAIL), 0 off
    A766 = 1;                  // int A 732 3: swell damping of Ardhuin et al. (2009), 0 off
    A768 = 1;                  // int A 732 3, 4, nonstationary: 1 u* from the wave stress of the last time step per cell (ecWAM, Phase 23), 0 the fixed point of u* and the wave stress in every evaluation (no state; stationary runs always)
    A733 = 1;                  // int quadruplets with A 732 1: 0 off, 1 DIA
    A734 = 1.5e-3;             // double linear wind growth (Cavaleri and Malanotte-Rizzoli), 0 off
    A735 = 0.1;                // double action density limiter with A 732 1 (SWAN, Ris 1997), 0 off
    A740 = 0;                  // int depth-induced breaking: 0 off, 1 Battjes-Janssen
    A741_alpha = 1.0;          // double breaking alpha
    A741_gamma = 0.73;         // double breaking gamma
    A742 = 0;                  // int bottom friction: 0 off, 1 JONSWAP
    A743 = 0.038;              // double JONSWAP friction coefficient [m^2/s^3]
    A744 = 0;                  // int triads: 0 off, 1 LTA (Eldeberky)
    A745 = 0.05;               // double triads proportionality coefficient alpha_EB
    A736_cutfr = 2.5;          // double triads: highest sum frequency / sigma_m01 (SWAN cutfr)
    A736_urcrit = 0.63;        // double triads: critical Ursell number of the biphase (SWAN urcrit; SWAN 40.x-41.31: 0.2)
    A736_urslim = 0.1;         // double triads: lowest Ursell number with triads (SWAN urslim; SWAN 40.x-41.31: 0.01)
    A737 = 1;                  // int with Battjes-Janssen breaking (A 740 1): 1 the total energy of a cell is limited to (gamma d)^2/4 as in SWAN, 0 off
    A746 = 10.0;               // double Roelvink breaking (A 740 2) exponent n
    A747 = 2.0;                // double surfbeat: maximum wave height to water depth ratio H/h (cap)
    A748 = 1;                  // int surfbeat: roller 0 off, 1 on
    A749 = 0.1;                // double surfbeat: roller front slope beta
    A750 = 0;                  // int coupling with SFLOW (A 10 2): 0 off, 1 SEASTATE <-> SFLOW (wave forcing, water level and currents back)
    A751 = 1;                  // int wave forcing of SFLOW: 1 radiation stress, 2 vortex force (SFLOW velocity Eulerian, Stokes transport in the continuity)
    A752 = 0.0;                // double ramp-up time of the wave forcing [s], 0: none
    A753 = 2;                  // int feedback SFLOW -> SEASTATE: 0 none, 1 water level, 2 water level and currents
    A760 = 0;                  // int number of handover points (A 760 x y): 2D spectrum files for the wave generation (B 85 11)
    A761 = 90.0;               // double half-width of the handover direction sector around the mean direction [deg]
    A770 = 0;                  // int surfbeat (wave-group action balance, single representative frequency): 0 off, 1 on
    A771 = 0.0;                // double surfbeat: representative period T_rep [s], 0: Tm-1,0 of the boundary spectrum
    A772 = 3600.0;             // double surfbeat: record length of the boundary time series [s] (repeats afterwards)
    A773 = 1;                  // int surfbeat: seed of the random phases and directions
    A774 = 1;                  // int surfbeat: long waves at the offshore boundary of the host: 0 absorbing only, 1 bound long wave in, absorbing out
    A787 = 0;                  // int online collocation: 0 off, 1 the observations of seastate-collocation.csv (time, x, y, hs, source, id) sampled during the run -> REEF3D_SEASTATE_Collocation
    A788 = 0.0;                // double online collocation: model time [s] from which the matchups are counted in the statistics (the spin-up)
    A789 = 21600.0;            // double online collocation: model time [s] between the summaries in the log, 0 at the end only
    A785 = 0;                  // int nesting output: 0 off, 1 2D spectra at the points of seastate-spcout.dat into REEF3D_SEASTATE_SPC/seastate-spcout.spc (SWAN, the boundary file of a nested run, A 711 3)
    A786 = 3600.0;             // double nesting output: time between the records [s], 0 every step
    A780 = 0.0;                // double model start date-time YYYYMMDD.HHMMSS of the forcing files (A 711 3, A 730 2), 0: first time in the files
    A790 = 0;                  // int bathymetry raster seastate-bathy.dat (stand-alone): 0 off (bed of the 2D grid, patches interpolated), 1 bed of all grids from the raster
    A791 = 0.0;                // double mesh refinement (G 1): refine where the water depth is below this value [m], 0 off
    A792 = 0;                  // int mesh refinement (G 1): refine within this many cells of a dry or land cell (1-3), 0 off
    A793 = 0.0;                // double mesh refinement (G 1): refine where the depth changes by more than this fraction to a neighbour cell, 0 off
    A794 = 4;                  // int mesh refinement (G 1): no refinement within this many level-0 cells of the sides with boundary spectra or zero gradient (A 712 1, 2)
    A795 = 0.0;                // double spectral sparsity (stationary): bins with less than this fraction of the energy of the cell are set to zero and not solved, 0 off
    A796 = 1;                  // int geographic advection: 1 first-order upwind, 2 second-order upwind (SORDUP type)
    A715_th1 = 0.0;            // double fine direction sector from this direction ... [deg], ccw from +x
    A715_th2 = 0.0;            // double ... counter-clockwise to this direction [deg]
    A715_k = 1;                // int ... the A 703 directions with centres in the sector divided into this many bins each (1 off)
    A718 = 0;                  // int diffraction (phase-decoupled, Holthuijsen et al. 2003): 0 off, 1 from the total energy (as SWAN), 2 per frequency
    A719 = 0;                  // int diffraction: smoothing steps of the energy (0: 0.4 (L/dx)^2 from the mean wavelength and the smallest cell)
    A723_kr = 0.0;             // double reflecting coasts (A 723 Kr pown): wave-height reflection coefficient of the faces to land (0: off)
    A723_pown = 0.0;           // double reflecting coasts: 0 specular, > 0 diffuse with cos^pown around the specular direction (as SWAN RDIFF)
    A724 = 3;                  // int reflecting coasts: the coastline from the land faces within this many cells (0: the face itself, at most 3)
    A725 = 0;                  // int number of obstacle structures (A 725 n type a b c): 1 d'Angremond (slope [deg], crest width), 2 per frequency from seastate-obstacle-n.dat, 3 porous (width, porosity, stone diameter)
    A726 = 0;                  // int number of diffuse obstacle reflections (A 726 n pown)
    A754 = 0;                  // int vegetation: 0 off, 1 Dalrymple / Suzuki et al. (2011) (as SWAN VEGETATION 1), 2 per frequency, Jacobsen et al. (2019) (SWAN 2)
    A755_h = 0.0;              // double vegetation: height [m]
    A755_d = 0.0;              // double vegetation: stem diameter [m]
    A755_n = 0.0;              // double vegetation: stems per m^2
    A755_cd = 1.0;             // double vegetation: drag coefficient
    A756 = 0;                  // int vegetation: 1 stems per m^2 per cell from seastate-vegetation.dat (raster as seastate-bathy.dat)
    A722 = 0;                  // int number of obstacles (A 722 xs ys xe ye Kt Kr zc): line obstacles, energy transmission Kt^2 (Kt < 0: Goda with crest level zc), reflection Kr^2
    A738 = 1;                  // int stationary: source iterations per cell and sweep (max.), the source terms evaluated again from the spectrum just solved
    A739 = 1.0e-4;             // double ... until the estimated distance of the energy of the cell to its balance is below this fraction
    A798 = 1;                  // int threads per MPI rank: the tiles of the sweeps, the patches of a refinement level, the loops over the cells
    A781 = 1;                  // int MPI: 1 the sweeps pipelined across the ranks (the result of one rank; grids without refinement or with the composite sweep A 797 1), 0 each rank from the halo of the last exchange
    A767 = 0;                  // int 1 the source terms of a cell evaluated once per iteration, in the sweep of the first quadrant, and kept for the others (wind sea; Phase 21b); with A 769 2 the conservative DIA once per iteration without its second pass (Phase 29)
    A783 = 0;                  // int stationary runs with the deep-water physics (A 732): 0 no time term, as without the deep-water physics; the pseudo time step A 706 only with A 767 1 (the lagged source terms need it), 1 always the pseudo time step A 706 (every iteration is a time step of A 706: waves cross the domain in L/(cg A 706) iterations)
    A769 = 0;                  // int the source-term limiter (A 735 > 0): 0 SWAN (Ris 1997), 1 Hersbach and Janssen (1999), as ecWAM (nonstationary; Phase 25), 2 none with A 732 1, 2: the DIA conservative in action (modified Patankar, two passes per solve), the whitecapping linearised with its degree in N, with A 732 2 the upper bound of ecWAM (FLMAX, 0.031)
    A776 = 0;                  // int GSE closure (Phase 25): 0 off, 1 the flux inside a bin as a diffusion D = t_a Sigma over each step (nonstationary) with the age t_a = A 777, 2 with t_a the model time (a field released at t = 0, the test of the closure)
    A777 = 0.0;                // double the age t_a [s] of A 776 1
    A782 = 0.001;              // double the settled cells of an iteration are not solved again (Phase 29): a cell is solved in an iteration only if its spectrum or that of a neighbour changed by more than A 782 of its energy in the iteration before (0: every cell in every iteration); the first iteration of a step solves all cells. Nonstationary runs, also on refined grids (G 1, Phase 30); off by itself in stationary runs (A 700 2), with the surfbeat model (A 770 1), the spectral sparsity (A 795) and the FAS correction (A 758)
    A779 = 0.0;                // double nonstationary: iterations of a step until the largest relative change of Hs is below A 779 (0 off)
    A778 = 2;                  // int GSE closure: Gauss-Seidel iterations of the diffusion per step
    A799 = 0;                  // int stationary convergence test: 0 change of Hs per iteration (A 708), 1 estimated distance of Hs to the solution
    A757_cds2 = 5.0e-5;        // double A 732 2 (van der Westhuysen): coefficient Cds2 of the saturation-based whitecapping (SWAN cds2)
    A757_br = 1.75e-3;         // double ... saturation threshold B_r (SWAN br)
    A762 = 0;                  // int mesh refinement (G 1): refine where the water width (shortest wet run through the level-0 cell along x, y and the diagonals) is below this many cells of the level, 0 off
    A758_n = 0;                // int FAS coarse-grid correction every this many iterations (nonstationary: of the step), 0 off; mesh refinement (G 1): level 0 the coarse grid, all levels corrected; uniform grid (Phase 12): a V-cycle over coarse grids of 2 x 2 cells
    A759 = 0;                  // int the DIA quadruplets (A 733 1) of all cells on a device, single precision: 0 off (the CPU), 1 the GPU of an Apple Silicon Mac (Metal), 2 the reference device (the same kernels on the threads of the CPU); with A 767 1, one rank, a uniform grid
    A758_m = 4;                // int ... coarse-grid iterations of each correction (uniform grid: m/2 before and m/2 after the next coarser grid, 4 m on the coarsest)
    A797 = 0;                  // int mesh refinement (G 1): 0 sweeps level by level (V-cycle), 1 composite sweep (the finer cells within the sweep of their parent cell)
    A775 = 2;                  // int surfbeat: geographic advection of the wave groups: 1 first-order upwind, 2 second order (van Leer)

    // NHFLOW Lagrangian particles
    L10 = 0;        // int particle tracking
    L11 = 1;        // int random seed
    L21 = 0;        // int point releases
    L22 = 0;        // int line releases
    L23 = 0;        // int box releases
    L31 = 0.0;      // double horizontal diffusivity Kh
    L32 = 0;        // int vertical diffusion: 0 off, 1 constant Kv, 2 Kv + nu_t/Sc
    L33 = 0.0;      // double vertical (background) diffusivity Kv
    L34 = 1.0;      // double turbulent Schmidt number
    L41 = 0;        // int windage wind given
    L41_u = 0.0;    // double U10 for windage
    L41_dir = 0.0;  // double wind direction for windage
    L51 = 0;        // int beaching: 0 refloat when rewetted, 1 permanent
    L52 = 1;        // int bed contact: 0 reflect, 1 deposit sinking particles
    L53 = 0;        // int domain boundaries: 0 remove, 1 reflect
    L61 = 1.0;      // double print interval
    L62 = 1;        // int output: 1 vtp, 2 csv, 3 both

    // Boundary Conditions
    B10 = 0;                                             // int wall function velocities on/off
    B11 = 1;                                             // int wall function turbulence on/off
    B20 = 2;                                             // int slip or no-slip boundary condition for velocity
    B21 = 1;                                             // int preserve tangential velocities for forcing
    B22 = 2;                                             // int smooth vs rough wall law
    B23 = 1;                                             // int ghostcell extrapolation or reflective
    B29 = 0.5;                                           // double gamma for gc image point
    B30 = 0;                                             // int type of pressure reference point
    B31 = 0.0;                                           // double pressure reference value
    B32 = 0;                                             // int pressure reference location
    B32_x = B32_y = B32_z = 0.0;                         // double pressure reference location
    B33 = 1;                                             // int pressure gage virtual or inline
    B50 = 0.0001;                                        // double global wall roughness ks
    B51 = -1.0;                                          // double global wall roughness ks
    B52 = -1.0;                                          // double global wall roughness ks
    B53 = -1.0;                                          // double global wall roughness ks
    B54 = -1.0;                                          // double global wall roughness ks
    B55 = -1.0;                                          // double global wall roughness ks
    B56 = -1.0;                                          // double global wall roughness ks
    B57 = 0.0001;                                        // double global side wall roughness
    B58 = 0;                                             // int bed roughness map: 1 ks per cell from ./ks-map.dat (raster, bilinear; outside: B 50)
    B60 = 0;                                             // int ioflow discharge
    B61 = 2;                                             // int plain or logarithmic inflow profile
    B62 = 0;                                             // int SFLOW/NHFLOW discharge inflow across the face: 0 as B 61, 1 by conveyance (depth average u ~ h^(2/3))
    B71 = 0;                                             // double distance for use relaxation method for fixed water level ini
    B75 = 1;                                             // int type of outflow boundary conditions
    B76 = 1;                                             // int type of pressure inlet boundary condition
    B77 = 1;                                             // int outflow pressure: 0 zero gradient, 1 hydrostatic from F 62, 2 free surface condition (F 62, F 64), 3 as 1 with the density of the smoothed interface integrated, 4 as 3 in the water, the cell value in the air (outflow_pressure.h), 10 free stream
    B81 = 0;                                             // int focussed wave parameter
    B81_1 = B81_2 = 0.0;                                 // double focused wave: focus location x, focus time
    B81_3 = 0.0;                                         // double unidirectional focused wave y is condisered 0
    B82 = 1;                                             // int type of focus point and time calculation
    B83 = 0.0025;                                        // double wave steepness parameter for focused breaking waves
    B84 = 1;                                             // Peak enhance method
    B85 = 1;                                             // int PM or JONSWAP spectrum for irregular waves
    B86 = 10;                                            // int number of regular waves for irregular wave generation
    B87 = 0;                                             // int give ws and we for irregular wave generation
    B87_1 = B87_2 = 0.0;                                 // double ws, we (B 87)
    B88 = 3.3;                                           // double gamma for JONSWAP spectrum
    B89 = 0;                                             // int wave generation optimization
    B90 = 0;                                             // int iowave
    B91 = 0;                                             // int wave parameter wL
    B91_1 = 0.0;                                         // double wave amplitude
    B91_2 = 0.0;                                         // double wave length
    B92 = 0;                                             // int wave type
    B93 = 0;                                             // int wave parameter wT
    B93_1 = 0.0;                                         // double wave amplitude
    B93_2 = 0.0;                                         // double wave period
    B94 = 0;                                             // int set water depth for wave theory
    B94_wdt = 0.0;                                       // double water depth for wave theory
    B95 = 0.0;                                           // double SFLOW, NHFLOW and FNPF (RK3, RK4) relaxation zones (B 98 2): 0 as before (NHFLOW semi-implicit with A 505 1: from the grid, 0.2 dx/sqrt(g h_max)); >0 step-size consistent, reference step [s]: targets at the time of every stage output, relaxation factor r^(dt/B95) per stage; -1 the same with the reference step of the finest level (dt/2^G1 with G 7 1, else dt)
    B96_1 = 0.0;                                         // double dist1 for wave relax
    B96_2 = 0.0;                                         // double dist2 for wave relax
    B97 = 0;                                             // int NHFLOW and CFD numerical beach (B 99 1|2) relaxes to the inflow current (waves on a current)
    B98 = 0;                                             // int type of wave generation
    B99 = 0;                                             // int type of numerical beach
    B100 = 0;                                            // int CFD relaxation wave generation (B 98 2): 0 wall at the inlet face as before; 1 the wave flux through the inlet face in the water, balanced by the air (net flux 0): no pressure of the order rho u L/dt at the inlet
    B101 = -1;                                           // int ramp function wave generation: 0 off, 1 over B102 wave periods, 2 over B102 s; not given (-1): FNPF (A 10 3) starting from rest (no I 12, I 30, I 40, I 45) with wave generation (B 90 > 0) ramps over B102 wave periods as 1, otherwise 0
    B102 = 1.0;                                          // double factor ramp function wave generation
    B105 = 0;                                            // int wave generation origin changed
    B105_1 = 0.0;                                        // double wave generation direction and line origin in Cartesian coordianate system
    B105_2 = 0.0;                                        // double wave generation line x origin
    B105_3 = 0.0;                                        // double wave generation line y origin
    B106 = 0;                                            // int read wave generation origin
    B107 = 0;                                            // int read numerical beach origin
    B108 = 0;                                            // int read wave generation  origin
    B500 = B501 = B502 = B504 = B520 = B521 = B524 = 0;  // int iowave redesign: wave sources (B 500-504), zones (B 520-524)
    B525 = 0;                                            // int iowave redesign: discharge of a clamped discharge edge (B 525 id Q t_ramp), repeatable
    B522 = 0;                                            // int multi-block grid (G 50 1): zones on a face of a block 1.. (B 522 id b: the B 521 edge of zone id is a face of block b), repeatable
    B513 = 0;                                            // int iowave redesign: vertical profile of the background current (B 513 id profile par), repeatable
    B505 = 0;                                            // int iowave: frame of a wave source (B 505 id frame; 0: B 92 generation frame, 1: global)
    B510 = B511 = B514 = B523 = 0;                       // int iowave redesign: tidal / current background (B 510-514), zone background (B 523)
    B515 = 0;                                            // int iowave: number of B 515 entries (counted by read_control)
    B530 = -1;                                           // int iowave redesign: waves on the background, 1: on h_eff, 2: h_eff + Doppler, -1: auto (2 with a current, 1 with a level only)
    B530_N = 10;                                         // int iowave redesign: k update interval [steps] of B 530
    B529 = 0;                                            // int iowave redesign: edge mass balance log every B 529 steps (0: off)
    B526 = 0.0;                                          // double iowave: low-pass time scale of the combined beach B 99 6 (0: peak period of the B 92 wave / 4)
    B527 = 0.0;                                          // double iowave: low-pass time scale of the combined generation B 98 6 (0: peak period of the B 92 wave / 4)
    B528 = 0.0;                                          // double iowave: reference period of the two-band absorption B 98 7 / B 99 7 (0: peak period of the B 92 wave)
    B534_d = B534_dx = B534_fl = B534_fh = 0.0;          // double iowave: SIRW absorption at x- (B 98 8), 0: automatic from the reference period
    B535_d = B535_dx = B535_fl = B535_fh = 0.0;          // double iowave: SIRW absorption at x+ (B 99 8), 0: automatic from the reference period
    B537 = 0;                                            // int iowave: mean set-down and return current of the 2nd-order irregular waves (FNPF, or with B 532 1)
    B532 = 0;                                            // int iowave: active beach relative to the wave theory at x+
    B533 = 0;                                            // int iowave: NHFLOW generating edge without the mean wave mass flux (A 515 2)
    B536 = 0;                                            // int iowave NHFLOW: wavemaker absorption target, 0 shallow water (legacy), 1 linear paddle theory
    B538_fl = B538_fh = B538_tf = 0.0;                   // double iowave NHFLOW: paddle absorption x- (B 98 9): band, filter length, 0: automatic
    B538_a = 1.0;                                        // double iowave NHFLOW: paddle absorption x- (B 98 9): amplification coefficient
    B539_fl = B539_fh = B539_tf = 0.0;                   // double iowave NHFLOW: paddle absorption x+ (B 99 9): band, filter length, 0: automatic
    B539_a = 1.0;                                        // double iowave NHFLOW: paddle absorption x+ (B 99 9): amplification coefficient
    B531 = 0;                                            // int iowave NHFLOW: 1 start with the background current (B 510-514, B 523) in the whole domain (ship frame: the hull fixed in surge, the water passing it), 0 at rest
    B110 = 0;                                            // int read wave generation  origin
    B111_zs = 0.0;                                       // double flap start
    B111_ze = 0.0;                                       // double flap end
    B112_zs = 0.0;                                       // double flap start
    B112_z2 = 0.0;                                       // double flap2 end/flap2 start
    B112_ze = 1.0;                                       // double flag end
    B113 = 0;                                            // int 2nd-order wavemaker correction for piston/flap: 0 off, 1 sub+super, 2 sub, 3 super
    B113_J = 10;                                         // int number of evanescent modes for the 2nd-order correction
    B114_fmin = 0.0;                                     // double lower frequency of first-order components [Hz]
    B114_fmax = 0.0;                                     // double upper frequency of first-order components [Hz], 0: automatic
    B114_f2min = 0.0;                                    // double lowest corrected 2nd-order frequency [Hz], 0: 0.1 x peak frequency
    B115 = 0;                                            // int activate vertical velocity component for flap wavemaker theory
    B116 = 1;                                            // int x or beta input for flap wavemaker theories
    B117 = 0.0;                                          // double starting time shift for timeseries input
    B118 = 1.0;                                          // double wavemaker correction factor for NHFLOW
    B119 = 0;                                            // int FNPF paddle BC with 2nd-order Taylor terms (moving paddle) for piston/flap
    B120 = -90.0;                                        // doubel delta t for wave generation
    B123 = 0.0;                                          // double flap AWA hinge location
    B125 = 0;                                            // int take 2D slice input for HDC
    B125_y = 0.0;                                        // double 2D slice y-coor input for HDC
    B127 = 0;                                            // int turn of y-dir velociteis for HDC
    B130 = 0;                                            // int directional spreading for irregular waves
    B131 = 0.0;                                          // double main direction for multidirectional irregular waves
    B132_s = -90.0;                                      // double start directional spreading
    B132_e = 90.0;                                       // double end directional spreading
    B133 = 1;                                            // int number of direction intervals for spreading function
    B134 = -1.0;                                         // double shape parameter for spreading function
    B135 = 10.0;                                         // double peak value
    B136 = 1;                                            // int double summation method frequency vector
    B137 = 0.0;                                          // double solitary waves (B 92 9, 10): a train of solitary waves, one every B 137 seconds of wave time; 0: a single wave
    B138 = 0;                                            // int seed number multidir waves
    B138_1 = B138_2 = 0;                                 // int seeds (B 138)
    B139 = 0;                                            // int seed number wave spectrum
    B140 = 1;                                            // int SWAN spectral file (B 85 12): location number
    B141 = 0;                                            // int SWAN spectral file: location closest to B 141 x y
    B141_x = B141_y = 0.0;                               // double location in the coordinates of the file
    B142 = 1;                                            // int SWAN spectral file: record number, -1 the last one
    B143 = -1;                                           // int 2D spectrum: number of components, single summation; 0 double summation; -1 default
    B144 = -1.0;                                         // double 2D spectrum: fraction of the energy dropped with the weakest bins (double summation); -1 default
    B145 = 0;                                            // int 2D spectrum: 1 scale to the Hs of the full spectrum after the sector and band limits
    B146 = 0;                                            // int 2D spectrum: 1 interpolate to the REEF3D bins B 86, B 133, B 84, B 136
    B160 = 5;                                            // int number of vertical layers for 2D wave generation
    B170 = 1024;                                         // int number of Fourier modes for the generation of steady surface gravity waves
    B180 = 0;                                            // int gravity waves
    B181 = 0;                                            // int x-dir motion
    B181_1 = 0.0;                                        // double x-acceleration amplitude
    B181_2 = 0.0;                                        // double x-acceleration frequency
    B181_3 = 0.0;                                        // double wave phase change
    B182 = 0;                                            // int y-dir motion
    B182_1 = 0.0;                                        // double y-acceleration amplitude
    B182_2 = 0.0;                                        // double y-acceleration frequency
    B182_3 = 0.0;                                        // double wave phase change
    B183 = 0;                                            // int z-dir motion
    B183_1 = 0.0;                                        // double z-acceleration amplitude
    B183_2 = 0.0;                                        // double z-acceleration frequency
    B183_3 = 0.0;                                        // double wave phase change
    B191 = 0;                                            // int rotation around x-axis
    B191_1 = 0.0;                                        // double angle for rotation around x-axis
    B191_2 = 0.0;                                        // double frequency for rotation around x-axis
    B191_3 = 0.0;                                        // double y-coordinate for rotation around x-axis
    B191_4 = 0.0;                                        // double z-coordinate for rotation around x-axis
    B192 = 0;                                            // int rotation around y-axis
    B192_1 = 0.0;                                        // double angle for rotation around y-axis
    B192_2 = 0.0;                                        // double frequency forrotation around y-axis
    B192_3 = 0.0;                                        // double x-coordinate for rotation around y-axis
    B192_4 = 0.0;                                        // double z-coordinate for rotation around y-axis
    B194_s = -1.0e9;                                     // double start rotation
    B194_e = 1.0e9;                                      // double end rotation

    B200 = 0;          // int VRANS on/off -> assigned as 1 for VRANS Structure, 2 for Vegetation, 3 for Net interaction
    B201 = 0;          // int porosity
    B208 = 0;          // int print porous force
    B209 = 1.1;        // double eps for porous heaviside
    B201_n = 1.0;      // double porosity n
    B201_d50 = 0.01;   // double porosity d50
    B201_alpha = 0.0;  // double porosity alpha
    B201_beta = 0.0;   // double porosity beta
    B202 = 0;          // int number of porous layers (NHFLOW), counted from the structure surface inwards
    B203 = 1;          // int VRANS surface: 1 faces resting on the bed do not define the porous interface / layer depth, 0 all faces
    B204 = 1;          // int NHFLOW VRANS drag: 0 explicit, 1 point-implicit with the stage update
    B205 = 1;          // int NHFLOW VRANS projections per stage (pressure passes, as for membranes)
    B221 = 2;          // int NHFLOW VRANS moving sigma grid in the porous structure: 0 off, 1 omega with the porosity of the swept volume, 2 as 1 and the grid-motion part of the vertical momentum flux not scaled by the inertia factor
    B206 = 1;          // int NHFLOW VRANS wave speeds of the porous equations in the HLL flux and the time step: 0 open-water speeds, 1 porous speeds
    B210 = 0;          // int solid box
    B212 = 0;          // int solid cylinder y
    B213 = 0;          // int solid cylinder z
    B214 = 0;          // int solid cylinder jacket member
    B215 = 0;          // int solid sphere
    B217 = 0;          // int solid wedge x
    B218 = 0;          // int solid wedge y
    B219 = 0;          // int solid wedge z

    B230 = 0;                           // int STL
    B231 = 0;                           // int scaling of stl geometry on/off (set by B 231)
    B231_x = B231_y = B231_z = 1.0;     // double scaling of stl geometry
    B232 = 0;                           // int translation on/off
    B232_dx = B232_dy = B232_dz = 0.0;  // double translation of stl geometry
    B233 = 0;
    B233_x = B233_y = B233_z = B233_phi = B233_theta = B233_psi = 0.0;

    B240 = 0;       // int porous media
    B241 = 1;       // int porous media in x-direction
    B242 = 1;       // int porous media in y-direction
    B243 = 1;       // int porous media in z-direction
    B260 = 0.34;    // double C coefficient for VRANS
    B264 = 1.0e20;  // double KC number for VRANS
    B265 = 0;       // int NHFLOW VRANS inertia factor: 0 1/(1+C(1-n)/n^2), 1 n/(1+C(1-n)/n)
    B266 = 1;       // int CFD VRANS added mass: 0 C_m = B 260 in the porous zone, 1 C_m = B 260 (1-n)/n
    B268 = 1;       // int CFD VRANS drag: 0 explicit source, 1 point-implicit in the RK stages (momentum_rk)
    B270 = 0;       // int VRANS porous media box
    B274 = 0;       // int VRANS porous media vertical cylinder
    B281 = 0;       // int VRANS porous media wedge in x-direction
    B282 = 0;       // int VRANS porous media wedge in y-direction
    B291 = 0;       // int VRANS porous media plate in x-direction
    B295 = 1;       // int VRANS source treatment fo turbulence model
    B307 = 0;       // int VRANS interface smoothing interations
    B308 = 1;       // int porosity effects on fluid acceleration for vegetation
    B309 = 2.0;     // double Cm for vegetation
    B310 = 0;       // int VRANS vegetation box
    B311 = 0;       // int VRANS vegetation
    B321 = 0;       // int VRANS vegetation wedge in x-direction
    B322 = 0;       // int VRANS vegetation wedge in y-direction

    B411 = 0;  // int patchBC discharge
    B412 = 0;  // int patchBC pressure BC
    B413 = 0;  // int patchBC waterlevel
    B414 = 0;  // int patchBC perpendicular velocity
    B415 = 0;  // int patchBC velocity components
    B416 = 0;  // int patchBC horizontal inflow angle
    B417 = 0;  // int patchBC inflow normals
    B418 = 0;  // int patchBC outflow pressure condition
    B421 = 0;  // int patchBC hydrograph discharge
    B422 = 0;  // int patchBC hydrograph waterlevel
    B440 = 0;  // int patch BC inflow line
    B441 = 0;  // int rectangular inflow patch BC
    B442 = 0;  // int circular inflow patch BC

    // Concentration
    C1 = 10.0;     // double density concentration in water
    C2 = 0.0;      // double viscosity water + concentration
    C3 = 10.0;     // double density concentration in air
    C4 = 0.0;      // double viscosity air + concentration
    C10 = 0;       // int concentration transfer on/off
    C15 = 5;       // int concentration convection: WENO5 in the non-conservative form, which keeps a uniform concentration uniform (the flux form C 15 4 does not where the discrete velocity has a divergence: at in- and outflow, where the cells grow); the refinement (G 1) takes 0, 1 or 4
    C20 = 0;       // int concentration diffusion
    C30 = 0.0;     // double the concentration at saturation [kg/m3]: the sink of fish_oxygen.dat on, the concentration over it
    C50_1 = 1.0;   // double fill ration concentration area 1
    C50_2 = 0.0;   // double fill ration concentration area 2
    C51 = -1.0e7;  // double i-dir zero level set start
    C52 = -1.0e7;  // double j-dir zero level set start
    C53 = -1.0e7;  // double k-dir zero level set start
    C54 = 1.0e7;   // double i-dir zero level set end
    C55 = 1.0e7;   // double j-dir zero level set end
    C56 = 1.0e7;   // double k-dir zero level set end
    C57_1 = 0.0;   // a, plane
    C57_2 = 0.0;   // b
    C57_3 = 0.0;   // c
    C57_4 = 0.0;   // d
    C58_1 = 0.0;   // x0, sphere
    C58_2 = 0.0;   // y0
    C58_3 = 0.0;   // z0
    C58_4 = 0.0;   // r
    C75 = 0;       // int number of tiltboxes

    // Discretization
    D10 = 4;       // int convection scheme
    D11 = 2;       // int convection velocity scheme
    D12 = 0;       // int WENO5 nonlinear weights for momentum (D 10 4,5): 0 WENO-JS, 1 WENO-Z, 2 TENO5
    D13 = 1.0e-5;  // double TENO5 cutoff C_T (D 12 2)
    D20 = 2;       // int diffusion scheme
    D21 = 0;       // int print out implicit diffusion time and iterations
    D22 = 1;       // int diffusion wall boundary condition
    D24 = -1;      // int dynamic form (1/rho) div(mu (grad u + grad u^T)) of the implicit momentum diffusion (D 20 2): 0 kinematic, 1 arithmetic face viscosity, 2 harmonic shear viscosity; -1: 2 with W 130 or W 140, else 0
    D23 = 2;       // int time accuracy of the implicit momentum diffusion (D 20 2): 1 first order, 2 second order
    D30 = 1;       // int pressure scheme
    D1 = 1;        // int CFD: the static solids (S) and the bed: 1 direct forcing, 2 cut cells (impermeable walls of the pressure projection with the open fractions of the cell faces, solid_aperture.h); the moving bodies: direct forcing with both
    D32 = 0;       // int CFD: the faces of the projection closed inside the direct-forcing solids and the bed (solid_closed.h): 0 off (the projection solves through the solids), 1 where both cell centres lie in the solid, 2 where one of them does (thin solids of 1 cell)

    // Free Surface
    F30 = 3;        // int level set scheme
    F35 = 5;        // int convection scheme for fsf
    F37 = 0;        // int WENO5 nonlinear weights for level set convection (F 35 4,5; F 305 4,5) and reini (F 40 3,23): 0 WENO-JS, 1 WENO-Z, 2 TENO5
    F41 = 0;        // int the level set single phase: 1 the water only (p = 0 at the free surface by the ghost fluid method, the velocity of the water extended into the air), 2 as 1 with the closed air pockets at the adiabatic pressure of their volume (W 33, W 36), 0 two phases
    F38 = 1.0e-5;   // double TENO5 cutoff C_T (F 37 2)
    F40 = 3;        // int reini scheme
    F42 = -1.0;     // double maxlength
    F43 = 0.55;     // double factor for reini timestep
    F44 = 3;        // int number reini time step
    F45 = 2.1;      // factor for calculation of epsi
    F46 = 0;        // int picard iteration for lsm or reini
    F66 = 0.0;      // double F 41 1 (the single-phase level set): a cell counts as water in the ghost fluid method from phi >= F 66 h (h the mean spacing), as PIC (F 81 1, 0.01). A cell with the surface just above its centre then counts as air, and the cell below places the surface beyond it (theta 1 to 1 + F 66). With 0 such a cell is water with theta below 0.05, clipped to 0.05: the surface is moved up to 0.05 cells away from the water, each time it passes a cell centre and always the same way (the water volume drifts, waves are damped, the more the finer the grid). 0.05 recommended. Default 0
    F67 = 0;        // int F 41 1 (the single-phase level set): after the extension of the velocities into the air, the cells of the first F 67 layers in the air next to the water (1 or 2) are made free of divergence: a potential q there with div(u - grad q) = 0, q = 0 beyond the layers, the faces next to the water (from the projection), to a solid and to the outside unchanged. The extension alone (the mean of the neighbours) is not free of divergence: the level set moved with it loses water (8 mm of 0.5 m in 60 s in a wave flume) and the waves lag (120 degrees after 20 wavelengths). On the patches of the mesh refinement each patch alone, closed at its edges. Where the solver does not converge or the correction would be larger than the velocities of the band, the extension of that grid is kept as it is for the step. With F 66 0.05; 2 recommended. Default 0
    F69 = 0;        // int the level set (F 30, uniform grids): a local volume correction. 0 (default): none. 1: once per step, after the transport and the reinitialisation, the water volume is compared with that of a conservative transport of H(phi) of the start of the step (first-order upwind fluxes with the velocity of the transport: the in- and outflow at the boundaries included), and the difference is put back by phi += lambda w h in the cells of the interface band, w = |kappa| h (at most 1): where the surface is curved (the tips of tongues, jets and breakers, where the level set loses its water), not on a flat or calm surface (unlike the uniform shift of F 46). lambda by three Newton steps; a step that would need |lambda| > 0.5 (a flat surface, waves: no loss at a tip) is not corrected. With the single phase (F 41 1) and two phases. Validation CFD AMR speed/32. Default 0
    F47 = 10;       // int number of picard iterations
    F48 = 0.0;      // double CFD level set (F 30 with the reinitialisation F 40 3): the narrow band, the reinitialisation and the transport of the level set (F 35 5) only in the cells within F48 cells of the free surface and two layers around them; the level set further away keeps its value (its sign) until the band reaches it; at least F 45 + 3, G 24 F 45 + 1 and N 57 + 2 cells; 0 off (all cells)
    F49 = 1;        // int CFD level set: the reinitialisation (F 40 3) on a device: 0 CPU; 1 (default) the Metal GPU on an Apple Silicon Mac for grids from 100,000 cells, the CPU on other machines and for smaller grids; 2 reference device (the device kernels in loops on the CPU, for testing); 3 Metal GPU whatever the size of the grid. Single precision on the device, the level set stays in double on the CPU; one box of fluid cells (solids of the direct forcing are fine), else on the CPU with the reason printed
    F50 = 2;        // int bc phi, 1: inflow or 2: outflow
    F50_flag = 0;   // int flag for lsm description
    F51 = -1.0e20;  // double i-dir zero level set start
    F52 = -1.0e20;  // double j-dir zero level set start
    F53 = -1.0e20;  // double k-dir zero level set start
    F54 = 1.0e20;   // double i-dir zero level set end
    F55 = 1.0e20;   // double j-dir zero level set end
    F56 = 1.0e20;   // double k-dir zero level set end
    F57_1 = 0.0;    // a, plane
    F57_2 = 0.0;    // b
    F57_3 = 0.0;    // c
    F57_4 = 0.0;    // d
    F58_1 = 0.0;    // x0, sphere
    F58_2 = 0.0;    // y0
    F58_3 = 0.0;    // z0
    F58_4 = 0.0;    // r
    F59_xm = 0.0;   // xm, cylinder
    F59_ym = 0.0;   // ym
    F59_zs = 0.0;   // zs
    F59_ze = 0.0;   // ze
    F59_r = 0.0;    // r
    F60_flag = 0;   // int F60 flag
    F60 = -1.0e20;  // double ini z-dir
    F61 = -1.0e20;  // double inflow  ini
    F62 = -1.0e20;  // double outflow  ini
    F63 = -1.0e20;  // double xstart phi interpolate with outflow h
    F64 = 0;        // int iterations for relaxing outflow waterlevel
    F65 = 0;        // int SFLOW river free-surface ini along i: 1 linear F 61 to F 62, 2 steady 1D flow of W 10 from F 62
    F68 = 0;        // int seaward free surface level
    F70 = 0;        // int number of phi 1 ini boxes
    F71 = 0;        // int number of phi 2 ini boxes
    F72 = 0;        // int number of phi 1 ini regions
    F74 = 0;        // int SFLOW: staged release from the file sflow-release.dat (as sflow-level.dat; the release time [s] of every cell): the material of F 73 is part of the bed until its time
    F73 = 0;        // int SFLOW: initial free-surface level from the file sflow-level.dat (regular grid: nx ny x0 y0 dx dy, then nx*ny levels, i fastest; < -9000: no data), where it lies above the bed
    F80 = 0;        // int time scheme VOF
    F81 = 0;        // int PIC free surface flow: 1 single phase (water particles, p = 0 at the surface), 2 water particles with Eulerian air, 10 passive particles
    F82 = 0.96;     // double PIC FLIP share of the particle velocity update (F 81 1, 2), 1 - F82 PIC
    F83 = 2;        // int PIC particles per cell and direction
    F75 = 0;        // int PIC single phase (F 81 1): 1 the faces at the free surface (one of their cells in the air) keep the velocity of the grid, not that of the particles: no damping of non-breaking waves, not for breaking waves (their momentum is not carried there); 0 the particles' velocity on all faces next to the water
    F76 = 1;        // int PIC (F 81 1, 2): 1 the particles and their free surface move in the stages of the SSP-RK3 step (N 40 3, 13, 23), 0 once per step with u(n+1)
    F77 = 1;        // int PIC velocity transfer (F 81 1, 2): 0 FLIP/PIC (F 82), 1 APIC, 2 FLIP/PIC (F 82) with the affine velocities of APIC
    F78 = 30;       // int PIC redistribution of the particles every F78 steps at CFL 0.25 (adaptive time step: every F78 0.25/N47 steps, the same interval in time; 0: off)
    F86 = 1;        // int PIC particles kept in the water every F86 steps (0: off)
    F87 = -1.0;     // double PIC output interval in seconds; <= 0: with the CFD output (P 30, P 20)
    F79 = 0.1;      // double PIC redistribution step (particle spacings per unit of the neighbour push)
    F85 = 0;        // int convection scheme VOF
    F88 = 10;       // int interface normal for VOF PLIC: 10 centred columns (2D) as default, 3D runs take 13 (driver::logic_cfd)
    F90 = 4;        // int vof transport scheme for VOF PLIC, 2D COSMIC as default
    F91 = 0.1;      // rho threshold input for FCCRK3 PLIC
    F92 = 2;        // PLIC density method, fine vof-based as default
    F93 = 0.001;    // PLIC air phase threshold
    F94 = 0.999;    // PLIC water phase thresold
    F95 = 0.999;    // PLIC threshold for water in phasemarker functions
    F96 = 0;        // PLIC density softening from superfine to fine x direction start & end
    F96_xs = -1.0e20;
    F96_xe = -1.0e20;
    F97 = 0;  // PLIC density softening from superfine to fine y direction start & end
    F97_ys = -1.0e20;
    F97_ye = -1.0e20;
    F98 = 1;  // Spray deletion algorithm

    F100 = 0;       // Csaba's Similiarity runup case setup
    F101_nx = 0.0;  // vof ini for Csaba's similiarity runup case
    F101_ny = 0.0;
    F101_nz = 0.0;
    F101_s = 0.0;
    F101_e = 0.0;

    F112 = 0;        // int wedge x-dir
    F113 = 0;        // int wedge y-dir
    F114 = 0;        // int inv. wedge x-dir
    F115 = 0;        // int inv. wedge y-dir
    F150 = 0;        // int benchmark
    F151 = 0;        // int benchmark inverse sign of level set
    F300 = 0;        // int multiphase flow level set
    F305 = 5;        // int multiphase flow lsm convection
    F310 = 3;        // int multiphase flow reini
    F321 = 1.6;      // double epsi12
    F322 = 1.6;      // double epsi13
    F323 = 1.6;      // double epsi23
    F360 = -1.0e20;  // double ini x-dir ls1
    F361 = -1.0e20;  // double ini y-dir ls1
    F362 = -1.0e20;  // double ini z-dir ls1
    F369 = 0;        // int number of phi 1 ini tiltboxes ls1
    F370 = 0;        // int number of phi 1 ini boxes ls1
    F371 = 0;        // int number of phi 2 ini boxes ls1
    F374 = 0;        // int number of pos ls1 ycyl
    F375 = 0;        // int number of neg ls1 ycyl
    F378 = 0;        // int number of pos ls1 sphere
    F379 = 0;        // int number of neg ls1 sphere
    F380 = -1.0e20;  // double ini x-dir ls2
    F381 = -1.0e20;  // double ini y-dir ls2
    F382 = -1.0e20;  // double ini z-dir ls2
    F390 = 0;        // int number of phi 1 ini boxes ls2
    F391 = 0;        // int number of phi 2 ini boxes ls2
    F394 = 0;        // int number of pos ls2 ycyl
    F395 = 0;        // int number of neg ls2 ycyl
    F398 = 0;        // int number of pos ls2 sphere
    F399 = 0;        // int number of neg ls2 sphere

    // Grid
    // mesh refinement (SFLOW, FNPF, NHFLOW)
    G1 = 0;         // int SFLOW, FNPF and NHFLOW mesh refinement: number of refined levels
    G2 = 4;         // int SFLOW, FNPF, NHFLOW and CFD mesh refinement: regrid interval in time steps (0: static; FNPF and NHFLOW: with G 12, G 20, G 21, G 22 or G 23; CFD: with G 12, G 24, G 25 or G 26)
    G3 = 2;         // int SFLOW, FNPF, NHFLOW and CFD mesh refinement: buffer cells around flagged cells
    G4 = 8;         // int SFLOW, FNPF, NHFLOW and CFD mesh refinement: tile size in cells of the refined level
    G5 = 4;         // int SFLOW, FNPF, NHFLOW and CFD mesh refinement: regrids a refined tile is kept after its last flag (hysteresis)
    G6 = 0;         // int FNPF and NHFLOW mesh refinement: 1 doubles the sigma layers on every refined level
    G7 = -1;        // int SFLOW, NHFLOW and CFD mesh refinement: 0 one time step for all levels, 1 subcycling (every level two steps per step of the next coarser one); not given (-1): SFLOW 1 for A 220 0 and 4 without the semi-implicit water (A 210 11-13) and multi-block grids, otherwise 0 (read_control, sflow_amr)
    G8 = 0;         // int CFD mesh refinement: the coarse value at the position of a fine cell at a patch edge (the pressure, its correction and the hydrostatic pressure, linear in the density-weighted distance across the coarse cell): 1 the density of the coarse column from its own level set, interpolated to the height of the fine cell, so that the weights are those of the coarse column; 0 the level set of the fine cell at its end (the weights grow without bound where the fine cell lies closer to the free surface than the coarse column: the faces of a patch edge in the air near the free surface then oscillate and grow)
    G10 = 0;        // int SFLOW, FNPF and NHFLOW mesh refinement: number of static refinement boxes
    G60 = 0;        // int SFLOW mesh refinement: 1 the bed from the fine bed file amr-bed.dat: level-0 cells inside a tile take the mean of its samples, the refined levels the samples (sflow_amr_bed.cpp; without G 1 the grid takes the means); DIVEMesh G 70 r writes the file from geo.dat; 2 the samples from the geometry of the grid file (solids and topography, S and T keys: the highest crossing of the vertical ray at the cell centres of the finest level, over the geodat bed of amr-bed.dat or bilinear between the level-0 cells), whole domain, uniform grids
    G61 = 0.0;      // double SFLOW mesh refinement with the fine bed (G 60 1, 2): flag the cells whose fine bed crosses the water surface by more than this (m): a wet cell with samples above its surface (a dike, an island narrower than the cell), a dry cell with samples below the surface of a wet neighbour (a channel); the shoreline of the fine bed, refined from the start (sflow_amr::tag); 0 off
    G15 = 0;        // int CFD mesh refinement: number of static refinement boxes xs xe ys ye zs ze
    G16 = 0;        // int CFD mesh refinement: number of static refinement boxes refined up to level l: l xs xe ys ye zs ze (G 15: up to the finest level G 1)
    G11 = 0;        // int SFLOW, FNPF and NHFLOW mesh refinement: number of boxes without refinement
    G12 = 0;        // int SFLOW, FNPF, NHFLOW and CFD mesh refinement: refine around the moving body (SFLOW X 10 2/3, FNPF X 10 1, NHFLOW X 10 1/2, CFD X 10 1) and around the fixed solids (NHFLOW A 581-590)
    G12_r = 0.5;    // double SFLOW, FNPF, NHFLOW and CFD mesh refinement: margin around the hull
    G13_L = 0.0;    // double SFLOW, NHFLOW and CFD mesh refinement: length of the refined wake wedge from the bow (0: off)
    G13_a = 19.47;  // double SFLOW, NHFLOW and CFD mesh refinement: half angle of the wake wedge in degrees
    G20 = 0.0;      // double SFLOW, FNPF and NHFLOW mesh refinement: surface jump between neighbour cells that flags a cell (0: off)
    G21 = 0.0;      // double SFLOW, FNPF and NHFLOW mesh refinement: second difference of the surface along x or y that flags a cell (0: off)
    G22 = 0;        // int SFLOW, FNPF and NHFLOW mesh refinement: flag the shoreline (SFLOW: 1 where its water moves, faster than 5 % of the wave speed in 3 A 244, 2 every shoreline; NHFLOW and FNPF with G 30 1: the cells within this many cells (1-3) of the shoreline); 0 off
    G23 = 0;        // int NHFLOW mesh refinement with A 550 1, FNPF with A 350 1: 1 flags the breaking cells (the breaking zone on the finest grid)
    G9 = 0;         // int CFD mesh refinement with the level set: the interface width of the density of the faces between a fine and a coarse cell at a patch edge (the predictor, the matrix and the correction of these faces): 0 (default) that of the fine level, 1 the mean of the widths of the fine and the coarse level, 2 that of the coarse level. The pressure across such a face is that of the coarse cell, in the interface width of its level; with 0 a face in the air next to a coarse cell inside its band is accelerated by the pressure of a mixture
    G17 = 0;        // int CFD mesh refinement with the level set: where the hydrostatic columns of the faces of a patch edge start (pr_hydro, and the pressure under the patches G 29). 0 (default): both the coarse and the fine column at the plane on top of the patch, each with half of its first cell; with the free surface near that plane the two half cells do not weigh the same, and under a surface that is not level the difference changes along the edge: a pressure gradient in the air below the top of the patch (a sloshing surface through the top of a static band: 2.7 m/s against 0.3 m/s on one grid). 1: the coarse column starts at the coarse cell above the plane, whose value is that of the fine cell below it less the weight between the two centres with the density of the face between them; no change where the plane lies in one phase. Still water in a refined box whose top lies inside the interface width of level 0 and whose sides run through the surface: with 0 and G 28 0 at 1e-7 m/s for 1 s, then growing (1 m/s after 3 s); with 1, or with one width (G 28 3), at rest. Best with one interface width on all levels (G 28 1, 2 or 3): with G 28 0 the mixture of the coarse level lies above the air of the fine one
    G18 = 0;        // int CFD mesh refinement with the single phase (F 41 1): the coarse value at the position of a fine cell of a patch edge (pr_weights: the coarse cell and its neighbours across the edge, linear) from the water only. 0 (default): a neighbour in the air enters with its p = 0, the value of the row of the ghost fluid method. Under a surface that crosses the edge the coarse value of the fine cells next to the surface is then not hydrostatic: still water moves in and out of the patch there (0.06 m/s after 0.5 s, validation CFD AMR speed/27). 1: a neighbour in the air takes the ghost value of the ghost fluid method, p of its water neighbour extrapolated to p = 0 at the surface (theta as pic_gfm_matrix); a coarse cell in the air with the fine cell in the water: the value on the line from its water neighbour to the surface. Linear pressures (hydrostatic) are then exact. The hydrostatic columns (pr_hydro) keep the linear weights. Recommended 1 with F 41 1
    G19 = 0;        // int CFD mesh refinement with the single phase (F 41 1, 2): the velocities around a patch for the extension into the air (cfd_amr::single_extend). The faces around a patch between two fluid cells count as known there. 0 (default): they hold the velocity of the projection (fill_vel_after, before any extension), which in the air is that of the predictor: free fall, g dt per step. The extension of the patch took it into the first air layers of the columns at the patch edge, and still water there moved (5e-4 m/s, in the water next to the edge; validation CFD AMR speed/29). 1: the faces around the patch in the air (neither cell in the water) take the velocity of the coarser level after its extension (and of the siblings), the air beyond its layers at rest. Recommended 1 with F 41 1
    G14 = -1;       // int SFLOW mesh refinement: the patches of a level from its marked tiles: 0 row by row (a run of marked tiles continues the patch of the row before only with the same first and last tile, so a front at an angle to the grid gives one strip per tile row), 1 the largest rectangle of marked tiles first, then the largest of the rest (the same refined cells and the same results with fewer of the cells the patches compute around their boxes), 2 as 1, then neighbouring rectangles merged into their box where it computes fewer cells than they do with the cells around their boxes (fewer, larger patches: unmarked tiles in the boxes are refined as well); not given (-1): 2
    G24 = 0.0;      // double CFD mesh refinement: flag the cells with |phi| below this many interface thicknesses (psi of the flagging level); 0 off
    G25 = 0;        // int CFD mesh refinement: flag the cells within this many cells of a solid, the topography or a floating body; 0 off
    G26 = 0.0;      // double CFD mesh refinement: flag the cells with a vorticity above this value [1/s]; 0 off
    G27 = 0.0;      // double CFD mesh refinement with CPM: flag the cells near the bed where it is mobile, the bed shear stress above this many times the critical one or the bed moved by a cell of the grid of CPM; 0 off
    G28 = 0;        // int CFD mesh refinement: the half width of the smoothed interface of the density and the viscosity (the Heaviside of F 45): 0 (default) F 45 times the cell size of every level, 1 one width on all levels, that of level 0 (F 45 times its spacing, as without refinement), 2 one width on all levels, that of the finest level G 1, 3 one width on all levels, F 45 times the arithmetic mean of the cell sizes of the levels 0 to G 1 (kept for the whole run)
    G29 = 0;        // int CFD mesh refinement with the level set: 1 the pressure of the cells under a patch restricted relative to the discrete hydrostatic pressure of each grid (p = h_coarse + mean of p - h_fine over the children; h: the sum of g rho dz of the face densities of the grid down from the top of the patch, as pr_hydro), so that the coarse cells under a patch keep the hydrostatic pressure of the coarse grid across the free surface (every level smears the free surface over F 45 of its own cells); with G 7 0 (with G 7 1 the pressure is not restricted); 0 (default) the mean of the children
    G30 = 0;        // int NHFLOW and FNPF mesh refinement: 1 patches may cover dry and shallow cells (wetting and drying in the patches; FNPF: the static coastline A 343 1 or the moving one A 343 2, 3), 0 they keep 4 level-0 cells away
    G31 = 1;        // int NHFLOW mesh refinement with A 512 2: 1 one implicit diffusion solve over the leaf cells of all grids (composite), 0 every grid solves its own
    G52 = 0;        // int curvilinear NHFLOW (G 50): 1 the i-walls are slip walls as the j-walls (normal velocity mirrored, the pressure correction Neumann), so that a wall acts the same in any index direction (set on multi-block grids); 0 the Cartesian x-walls
    G54 = 0;        // int multi-block grid (G 50 1): number of open boundaries on the blocks 1.. (G 54 b t v: block b, t 1: discharge v in through its -i face, t 2: water level v at its +i face, t 3: discharge time series discharge-<v>.dat through the -i face, t 4: water level time series waterlevel-<v>.dat at the +i face; t 5-8 the same through the -j / at the +j face, t 9-12 through the +i / at the -i face, t 13-16 through the +j / at the -j face: the block is turned so that these faces are its -i and +i face, geo_mesh::turn_blocks)
    G55 = 0;        // int multi-block grid (G 50 1): 0 the blocks 1.. of DIVEMesh as they are, m > 0 cut into pieces of at most (cells of the blocks 1..) / (m ranks) cells, so that they spread over the ranks (geo_mesh_split.cpp)
    G57 = 0;        // int NHFLOW semi-implicit multi-block grid: coarse space across the grids in the preconditioner of the eta solve, aggregates of G 57 x G 57 columns (two-level: the coarse correction, then the V-cycle of every grid on the remaining residual); 0 off
    G58 = 0;        // int multi-block grid (G 55): 1 the blocks without open faces cut into tiles in both index directions (the cuts of all tiles aligned), 0 strips along one direction
    G56 = 0;        // int multi-block grid (G 50 1): G 56 a dz places the blocks on the ranks and cuts them (G 55) by their load: a wet cell 1, a cell whose bed lies above the still water level (F 60, else F 62 with F 65) + dz the load a (Tagus, SI: a = 0.66 measured); the placement is improved by moves and swaps of blocks between the ranks; 0: by the number of cells, largest block first
    G56_a = 1.0;    // double multi-block grid: G 56 a dz, a
    G56_z = 0.0;    // double multi-block grid: G 56 a dz, dz (m)
    G53 = 4;        // int NHFLOW multi-block grid: coarse space across the blocks in the preconditioner of the composite solves, aggregates of this many columns in i and j (0: off)
    G51 = 2;        // int NHFLOW multi-block grid (G 50 1, DIVEMesh R 20 1): passes of the block-local V-cycles in the preconditioner of the pressure, the corrections of the neighbour blocks filled in between
    G50 = 0;        // int curvilinear horizontal grid (SFLOW): 0 Cartesian, 1 nodes of the CURV section of grid-geometry.dat, 2 nodes of curvgrid.dat
    G40 = 0;        // int mesh refinement on several ranks (NHFLOW, SFLOW, FNPF, CFD): 0 patches on the rank of the level-0 cells below, 1 placed for the load of the ranks, 2 test of 1, 3 (CFD) the boxes cut at the rank boxes of level 0 and moved only to lower the heaviest rank
    G42 = 0.0;      // double CFD mesh refinement with floating bodies (X 10 1): a patch, and level 0, cast a body again when a vertex has moved more than G 42 times the cell size of that grid since its last cast there (the stages in between keep that level set; their forcing velocity is that of the stage); 0 at every change of the pose
    G43 = 0;        // int mesh refinement (SFLOW, FNPF, NHFLOW, CFD): load statistics of the ranks every G 43 steps (busy and MPI time, patch and regrid time, predicted and measured load, the measured cost of a patch cell; REEF3D_<M>_AMR/REEF3D_<M>_AMR_load*.dat); 0 off
    G41 = 1.0;      // double mesh refinement on several ranks (NHFLOW, SFLOW, FNPF, CFD): the work of a patch cell against a level-0 cell in the placement of G 40 1, 2; 0 measured in the run (CFD: the timers of the ranks at every regrid, with a report of the measured load, and for the load map of a rebalance (G 46) the busy times of the ranks fitted to their level-0 and patch cells; NHFLOW, SFLOW, FNPF: the measured cost model, the busy time of the ranks fitted to their level-0 cells that are not solid, their patch cells and the parent cells they serve, at every regrid; a static refinement is placed once more at step 15)
    G45 = 0;        // int NHFLOW, SFLOW, FNPF and CFD mesh refinement: the load map every G 45 steps, the work per step of every level-0 column (CFD: cell, averaged over the window of G 47 steps) averaged over the run (its level-0 cells that are not solid plus the weight of a patch cell (G 41, or measured) times the patch cells over it), for the weighted partition of DIVEMesh (M 20 5, M 35 1); REEF3D_<M>_AMR/REEF3D_<M>_AMR_loadmap.dat; SEASTATE (stand-alone): the measured work of the cells per iteration of every level-0 column [microseconds], the patch cells over it included, REEF3D_SEASTATE_Log/REEF3D_SEASTATE_loadmap.dat; CFD with CPM (no refinement): a map of the cells, 1 per fluid cell plus the measured cost of the parcel updates in the cell, REEF3D_CFD_CPM_Particle/REEF3D_CFD_CPM_loadmap.dat; 0 off
    G46 = 0.0;      // double SFLOW, FNPF, NHFLOW, CFD, SEASTATE (stand-alone) on several ranks: rebalance when the measured load max/mean of the ranks (busy time, the MPI waits taken out; SEASTATE: the time of the solves of its cells) exceeds G 46 (SEASTATE: and the weighted partition lowers it by 10 % by its load map): checkpoint, load map, stop with exit code 3; the next start (tools/reef3d_rebalance.sh) decomposes with the weighted partition and the load map and continues (needs DIVEMesh M 50 1, 2); 0 off
    G48 = 0;        // int CFD mesh refinement: the cycle of the composite preconditioner: 0 (default) the up sweep, the composite residual of the level and all finer ones before every level solve; 1 (with G 40, otherwise as 0) as 0 with the down sweep, the levels finest first before level 0; 2 the up sweep with the residual of every level on its own rows only (the solution of the coarser level prolonged into it first, every row once per cycle) and the half-step exit of BiCGStab: fewer residuals per iteration, the same or fewer iterations
    G47 = 100;      // int G 46: steps between the checks of the load (and at least before the first); SEASTATE stationary: iterations of the step
    G44 = 0.0;      // double NHFLOW, SFLOW and FNPF mesh refinement with G 40 1: weight of the patch phase in the placement (the cost of a placement is the maximum work of the ranks plus G 44 times their maximum patch work); 0 the total work only
    // grid
    G502 = 0;  // int sigma grid
    G505 = 0;  // int turn of topo and solid cells
    G540 = 3;  // int reini scheme for topo/solid/floating
    G541 = 2;  // int reini iterations

    // Heat
    H1 = 1.4e-7;     // thermal diffusivity water
    H2 = 2.216e-5;   // thermal diffusivity air
    H3 = 1;          // type of density calculation
    H4 = 0;          // int use beta coeff
    H4_beta1 = 0.0;  // double beta1
    H4_beta2 = 0.0;  // double beta2
    H9 = 1;          // int air-water assignment
    H10 = 0;         // int heat transfer on/off
    H15 = 5;         // int convection for heat transfer
    H50_1 = 20.0;    // double temperature 1
    H50_2 = 20.0;    // double temperature 2
    H51 = -1.0e7;    // double i-dir zero level set start
    H52 = -1.0e7;    // double j-dir zero level set start
    H53 = -1.0e7;    // double k-dir zero level set start
    H54 = 1.0e7;     // double i-dir zero level set end
    H55 = 1.0e7;     // double j-dir zero level set end
    H56 = 1.0e7;     // double k-dir zero level set end
    H57_1 = 0.0;     // a, plane
    H57_2 = 0.0;     // b
    H57_3 = 0.0;     // c
    H57_4 = 0.0;     // d
    H58_1 = 0.0;     // x0, sphere
    H58_2 = 0.0;     // y0
    H58_3 = 0.0;     // z0
    H58_4 = 0.0;     // r
    H61 = 0;         // int heat bc
    H62 = 0;         // int heat bc
    H63 = 0;         // int heat bc
    H64 = 0;         // int heat bc
    H65 = 0;         // int heat bc
    H66 = 0;         // int heat bc
    H61_T = 0.0;     // double heat bc
    H62_T = 0.0;     // double heat bc
    H63_T = 0.0;     // double heat bc
    H64_T = 0.0;     // double heat bc
    H65_T = 0.0;     // double heat bc
    H66_T = 0.0;     // double heat bc

    // Initialize
    I10 = 0;         // int initialize all
    I11 = 0;         // int initialize velocities with potential flow
    I12 = 0;         // int initialize pressure
    I13 = 0;         // int initialize turbulence
    I16_1 = 0.0;     // double CFD: initial log profile of an atmospheric boundary layer with random perturbations (I 16 ustar z0 amp zp), u* [m/s] (0: off)
    I16_2 = 0.1;     // double roughness length z0 [m] of the log profile u = (ustar/0.4) ln(z/z0), z above the bottom of the domain
    I16_3 = 0.0;     // double amplitude [m/s] of the random perturbations of u, v, w (uniform in [-amp, amp])
    I16_4 = 0.0;     // double the perturbations below this height above the bottom [m]
    I21 = 0;         // int set phase 2 velocities to zero after potential flow solver
    I30 = 0;         // int Fully intialize NWT
    I31 = -1.0;      // double I 30 2: exposure mask smoothing length (< 0: automatic, 1 peak wave length)
    I32 = 32;        // int I 30 2: number of direction bins of the exposure masks
    I33 = -1.0;      // double I 30 2: cell size of the coarse exposure mask grid (< 0: automatic)
    I35 = 15.0;      // double I 30 2: angular blur of the exposure masks across directions [deg] (0: off)
    I34 = 0.159155;  // double I 30 2: diffraction spreading coefficient, variance = I34*Lp*distance (1/(2 pi); 0: off)
    I40 = 0;         // int ini from state file
    I41 = 0;         // int ID of state file
    I44 = 0;         // int FNPF state with Fi
    I45_count = 0;   // int I 45 <count> (count > 1): from the checkpoint REEF3D_Checkpoint/<count> instead of the latest (control::parse)
    I45 = 0;         // int SFLOW, FNPF, NHFLOW, CFD, SEASTATE (stand-alone): 1 restart from the latest checkpoint (REEF3D_Checkpoint/latest, P 48; it may hold a bare count) on any decomposition, <count> (> 1) from REEF3D_Checkpoint/<count> (SEASTATE stationary: the step continues at the iteration of the checkpoint)
    I50 = 0;         // double simtime ini
    I55 = 0.0;       // double reference pressure
    I56 = 0;         // int pressure above F56 set to zero
    I58_1 = 0.0;     // double vertical velocity for sphere initialization
    I58_2 = 0.0;     // double radius for sphere initialization
    I230 = 0;        // int read 2D flowfile
    I231 = 0.0;      // double starting x for flowfile
    I232 = 0.0;      // double starting y for flowfile
    I233 = 0.0;      // double starting z for flowfile
    I241 = 0.0;      // double delta t for flowfile
    I242 = 3;        // int FNPF coupling (B 92 62): time interpolation, 1 linear, 3 cubic
    I243 = 0;        // int FNPF coupling (B 92 62): the 6DOF bodies of the receiver drive the FNPF bodies (two-way, bodies)
    I244 = 0;        // int FNPF coupling (B 92 62): overlap box xs xe ys ye of the receiver, FNPF relaxed towards CFD there (two-way)
    I244_xs = I244_xe = I244_ys = I244_ye = 0.0;
    I246 = -1;   // int FNPF coupling (B 92 62): app number of the FNPF source (chains), -1: the lowest FNPF app that is no receiver
    I245 = 0.0;  // double FNPF coupling (B 92 62): ramp width of the I 244 box [m] (0: 1/4 of the smaller box side)

    // Numerics
    N10 = 1;        // int linear poisson solver: 1 REEFMG; hypre (10-39) only in builds with make HYPRE=1
    N11 = 11;       // int precondioner
    N12 = 0;        //  int REEFMG solver mode
    N13 = 0;        //  int REEFMG max number of coarse levels, 0: automatic
    N14 = 32;       //  int REEFMG V-cycle precision: 32 single, otherwise double
    N18 = 1;        //   int permuting axes for hypre
    N20 = 20;       //  int precondioner switch iter
    N22 = 0;        //  int precondioner switch SFLOW
    N15 = -1;       //  int REEFMG coarse-grid agglomeration on several ranks: 0 off, 1 on (-1: not set, becomes 1 for CFD and 0 otherwise, lexer_read; the CFD pressure then keeps the iterations of one rank, also the level-0 multigrid of the CFD mesh refinement, G 1)
    N16 = 1;        //  int REEFMG device: 0 CPU; 1 (default) the Metal GPU where it pays: on an Apple Silicon Mac, for the uniform 3D solver on grids from 1,250,000 cells (FNPF) or 2,500,000 cells (NHFLOW, CFD), else the CPU without a message (SFLOW's 2D solver and the level-0 multigrids of the mesh refinement stay on the CPU); 2 Metal with the Krylov solve on the GPU; 3 reference device; 4 reference with the Krylov solve; 5 Metal GPU whatever the solver and the size of the grid
    N17 = 0;        //  int REEFMG device: V-cycles per preconditioner application, 0: 2 (N 16 2, 4: in the device solve, 0: 1)
    N19 = 0;        //  int REEFMG device: pre- and post-smoothing sweeps, 0: 2
    N21 = 0;        //  int REEFMG device: precision of the smoother coefficients, 16 (0: 16) or 32
    N27 = 0;        //  int FNPF Laplace, REEFMG: 1 the products with the exact operator matrix-free in the regular columns (the 7-point operator, A 328 0), 2 as 1 and compared with the stored rows in every solve; 0 the stored rows
    N28 = 0;        //  int FNPF Laplace, REEFMG with a V-cycle device (N 16 1, 3, 5): 1 the outer BiCGStab on the device as well, in double-float with the exact operator; 0 on the CPU ranks
    N23 = 0;        //  int precondioner switch FNPF
    N25 = 0;        //  int precondioner switch NHFLOW
    N26 = 1;        //  int precondioner switch CFD
    N40 = 3;        // int time scheme
    N56 = 2.0;      // double N 40 5: the momentum first-order upwind in the air further than N56 cells from the free surface (0: second order everywhere)
    N41 = 1.0e+19;  // double total time
    N43 = 1.0e-5;   // double stopping criteria convection-diffusion
    N44 = 1.0e-8;   // double stopping criteria pressure
    N45 = 1e8;      // max outer iter
    N46 = 250;      // int max number of solver iterations
    N47 = -1.0;     // double relaxation factor for time stepping (-1: not set, becomes 0.3, SFLOW A 210 11: 0.5, lexer_read)
    N48 = 1;        // int time step: 0 fixed (N 49), 1 adaptive; FNPF: 1 RK3/RK4 with sqrt(g h_max), theta-Robin (A 310 5) the step of the accuracy target N 55, 2 N 47 x the stability step of the scheme on the grid (theta-Robin: of RK3); other solvers: 2 as 1
    N49 = 1.0;      // double max timestep or fixed timesteps
    N50 = 1;        // int adaptive timestepping method
    N59 = 0;        // int CFD N 40 5, 6 with the level set: 1 the momentum per volume rho u carried with the mass flux (godunov), 2 as 1 with the face density of the mass flux from the level set at the half step of its transport, 3 as 2 with the face density above that of the upwind control volume carrying the velocity of the receiving control volume (air flowing into a face the level set makes heavier no longer gives the water its velocity), 0 the velocity
    N63 = 0;        // int CFD N 40 5, 6: the convection of the level set, 0 Godunov (as the momentum), 1 the scheme of F 35 in one forward-Euler step with the projected velocity, 2 in SSP-RK2 stages, 3 in SSP-RK3 stages (the velocity held fixed)
    N64 = 0;        // int FNPF time step N 48 1 (theta-Robin A 310 5): 1 the step ignores the coastline bound (A 343 >= 1): at most 4 x the RK3 step (N 48 2, N 47 0.75) as without a coastline; 0 at most 1 x with a coastline
    N65 = 0;        // int CFD N 40 5, 6 with N 57: 1 the momentum of the air beyond the band of N 57 semi-Lagrangian (stable at any Courant number), the air out of the time step but for the reach of the departure point (2 cells); 0 the Godunov convection
    N66 = 0.0;      // double CFD with the adaptive time step (N 48): a step is repeated with half the time step when the time step the criterion gives after it is below the one it was taken with divided by N66 (the velocities jumped within the step: an impact), or when the velocities after it are above N 61, at most three times per step; the state of the start of every step is kept in memory for it (what a checkpoint holds, one pass over all arrays per step); not with floating bodies, sediment, DEM, PIC, FSI or the runtime coupling; 0 off; 2 for a run; -k the test: every k. step is taken back and done again with the same time step, the run is the run without N 66 bit for bit (step_repeat.h)
    N67 = 0;        // int CFD N 40 5: the face density of the pressure gradient p(n) in the momentum step, 0 that of the current level set, 1 that of the level set of the last projection (before its last transport)
    N52 = 0.0;      // double FNPF time step accuracy cap: shortest relevant wave period T_min [s], 0 off
    N53 = 40.0;     // double FNPF time step accuracy cap: time steps per T_min, dt <= N52/N53
    N54 = 0.0;      // double CFD time step: 0 the acceleration term with gravity; > 0 gravity out of the acceleration term (the projection balances it) and the gravity-wave limit omega_max dt <= N54
    N55 = 1.5;      // double FNPF time step of theta-Robin (A 310 5, N 48 1): phase-speed error [%] of the reference wave (N 52, or the period of the wave input)
    N57 = 0.0;      // double CFD time step with the level set: 0 off; > 0 the criterion N 47 over the water and a band of N57 cells into the air, the air beyond the band with the stability limit N 58
    N58 = 0.9;      // double CFD time step, N 57 > 0: Courant number of the air beyond the band, dt <= N58/max(|u|/dx + |v|/dy + |w|/dz)
    N61 = 500.0;    // double stopping criteria velocities

    // MPI
    M10 = 0;  // number of MPI processes
    M41 = 0;  // int M 40: 1 the weighted partition with the load map of the run (REEF3D G 45) whatever DIVEMesh M 20 is, the layout of DIVEMesh M 30 if it gives the ranks, else the layout by the load; set by a rebalance restart (G 46)
    M40 = 0;  // int grid: 0 the grid files of the ranks from DIVEMesh, else its global grid file (DIVEMesh M 50 1, 2) decomposed by REEF3D; 1 always the global grid file, REEF3D decomposes for M 10 ranks with the decomposition keys of DIVEMesh (M 20, ...), M 20 1 into the same subdomains as DIVEMesh

    // Printer
    P10 = 1;    // int print file type
    P12 = 1;    // int terminal print frequency
    P15 = 1;    // int print file numbering
    P16 = 1;    // int add timestamp (and run id) to paraview files
    P18 = 1;    // int LAGOON store: 0 off (the vtu/vtp files only), 1 instead of the vtu/vtp files (default), 2 as well as them
    P19 = 2;    // int print NHFLOW floating  based on vtp or vtu interval
    P20 = -10;  // ith iteration file printed
    P21 = 0;    // int time averaged vtu print out
    P22 = 0.0;  // double start averging after transients
    P23 = 0;

    // int print test to vtu file
    P24 = 0;       // int print density to vtu file
    P25 = 0;       // int print solid to vtu file
    P26 = 0;       // int print cbed and conc to vtu file
    P27 = 0;       // int print topo to vtu file
    P28 = 0;       // int print fb to vtu file
    P29 = 0;       // int print walldist to vtu file
    P30 = -1.0;    // double time between file printout in seconds
    P34 = -1.0;    // double time between file printout in seconds for sediment
    P35 = 0;       // int print for interval
    P37 = 1;       // int print restart state file
    P38 = 100;     // int print restartstate file each ith iteration
    P40 = 0;       // int print state file
    P41 = 1;       // int print state file each ith iteration
    P42 = -1.0;    // double print state file each ith sec
    P43 = 0;       // int state print out selected area
    P44 = 1;       // int state print out components for FNPF
    P45 = 2;       // int print into single or continous state file
    P46 = 0;       // int print state iteration window
    P47 = 0;       // int print state time window
    P48_dt = 0.0;  // double P 48 N dt: also a checkpoint every dt seconds of simulated time (at the first step at or past each multiple of dt); P 48 0 dt: by time only
    P49 = -1;      // int the newest P 49 checkpoints are kept (REEF3D_Checkpoint/history), older ones removed; 0: all kept; not given: 2 (SEASTATE 1)
    P48 = 0;       // int SFLOW, FNPF, NHFLOW, CFD, SEASTATE (stand-alone): a checkpoint every P 48 steps (REEF3D_Checkpoint/<count>, for I 45 on any decomposition); SEASTATE stationary: every P 48 iterations of the step (REEF3D_Checkpoint/<count>_<iteration>); kept: P 49; 0 off
    P50 = 0;       // int wave theory wave gages
    P51 = 0;       // int print out wsf
    P52 = 0;       // int print out wsfline in x-dir
    P53 = 0;       // int print out wsfline for wave theory
    P54 = 10;      // int ith iteration wsfline file  print out
    P55 = -1.0;    // double ith second wsfline files print out
    P56 = 0;       // int print out wsfline in y-dir
    P57 = 0;       // int add aditional info to WSF gage in FNPF
    P58 = 0;       // int print wave time series
    P59 = 0;       // int print breaking wave log FNPF
    P61 = 0;       // int print point probes
    P170_1 = 0.0;  // double CFD ABL statistics (P 170 dt_sample t_start dt_write, on with dt_write > 0): plane averages every dt_sample s (0: every step)
    P170_2 = 0.0;  // double CFD ABL statistics: time averages from t_start [s]
    P170_3 = 0.0;  // double CFD ABL statistics: write the profiles and the time averages every dt_write s (0: off)
    P171_1 = 0.0;  // double CFD ABL statistics: streamwise spectra at up to four heights (P 171 z1 z2 z3 z4, <= 0: unused)
    P171_2 = 0.0;
    P171_3 = 0.0;
    P171_4 = 0.0;
    P62 = 0;         // int print line probes
    P63 = 0;         // int print depth averaged point probe
    P64 = 0;         // int print pressure probes
    P65 = 0;         // int print velocity probes
    P66 = 0;         // int print velocity probes from wave theory
    P67 = 0;         // int print vertical velocity profile in x-direction
    P68 = 0;         // int print vertical velocity profile in y-direction
    P69 = 0;         // int print vertical velocity profile in  horiontal direction
    P71 = 0;         // int print viscosity to vtu
    P72 = 0;         // int print vof function
    P73 = 0;         // int print hx and hy for sflow vtp
    P74 = 0;         // int print omega nhflow
    P75 = 0;         // int print out vorticity vec
    P76 = 0;         // int print out bedload
    P77 = 0;         // int print out sediment parameters: 1
    P78 = 0;         // int print out sediment parameters: 2
    P79 = 0;         // int print out bed shear stress when running sediment transport
    P80 = 1;         // int force print out interval
    P81 = 0;         // int force print out
    P82 = 0;         // int add eddyv to viscous force
    P85 = 0;         // int ALE force print out for FNPF
    P88 = 0;         // int kinematics print out for FNPF
    P83 = 0;         // int scour gauges, Sumer-Fredsoe incremental (FNPF, NHFLOW)
    P84 = 0;         // int scour gauges, sediment balance (FNPF, NHFLOW)
    P86_Tw = 0.0;    // double scour gauges: statistics window [s], 0: 50 Tp
    P86_Tp = 0.0;    // double scour gauges: peak period [s], 0: wave input, else from the bed velocity
    P86_cb = 1.0;    // double scour gauges: backfilling time scale factor (P 83)
    P86_dt = 0.0;    // double scour gauges: output interval [s], 0: every time step
    P87_amax = 4.0;  // double sediment balance scour: bed shear stress amplification at the pile (S = 0)
    P87_beta = 0.0;  // double sediment balance scour: decay of the amplification with S/D, 0: ln(amax)/1.3
    P87_k = 1.65;    // double sediment balance scour: rate coefficient
    P89 = 0;         // int scour gauges: equilibrium scour, 0 Sumer & Fredsoe (2001), 1 Hoballah Jalloul et al. (2026)
    P90_Sc = 1.3;    // double scour: current limit of S_eq/D at Ucw = 1 (P 83, P 84 with P 89 0, P 187, P 198); 1.3 Sumer & Fredsoe
    P90_u0 = 0.5;    // double scour: Ucw from which the current limit rises linearly from 1.3 to P90_Sc
    P91 = 0.25;      // double factor used in force calculation algorithm
    P92 = 0;         // int force from water or from water+air
    P101 = 0;        // int print sloshing forces
    P110 = 0;        // int print significant wave height
    P111 = 0.0;      // double start averging after transients
    P112 = 0;        // int SFLOW maxima of the run (REEF3D_SFLOW_MAX); NHFLOW: max_eta, time_max_eta, max_depth, max_speed in the FSF output (P 180 1)
    P113 = 0.0;      // double SFLOW maxima: start time (after the spin-up)
    P114 = 0.05;     // double SFLOW maxima: flooding depth
    P115 = 0;        // int SFLOW maxima at points
    P121 = 0;        // int bed level gages
    P122 = 0;        // int max bed level gages
    P123 = 0;        // int topoline in x-direction
    P124 = 0;        // int topoline in y-direction
    P125 = 0;        // int bed shear stress gages
    P126 = 0;        // int bed shear stress maxval
    P131 = 0;        // int max wetdry in vtp
    P133 = 0;        // int runup gage x-crossection
    P134 = 0;        // int runup gage y-crossection
    P140 = 0;        // int runup gage cylinder
    P141 = 0;        // int runup cylinder radius
    P144 = 0;        // int print NHFLOW depth-averaged velocity line probes
    P145 = 0;        // int print NHFLOW depth and time-averaged velocity line probes
    P146 = 0;        // int print NHFLOW time-averaged wsf line in x-direction
    P147 = 0;        // int print NHFLOW time-averaged wsf line in y-direction
    P148 = 0;        // int print NHFLOW time-averaged horizontal velocity profile
    P150 = 0;        // int number of data points to read from grid file
    P151 = 1;        // int type of data
    P152 = 4;        // int type of boundary condition for data
    P160 = 0;        // int NHFLOW long-run statistics (P 160 t0 dt_out): harmonic analysis and time averages
    P160_ts = 0.0;
    P160_dt = 0.0;
    P162 = 0;  // int NHFLOW long-run statistics: P 162 year month day hour minute, the start of the run (UTC): nodal corrections (f, u at the middle of the record) and Greenwich phases (V0 at the start) of the constituents
    P162_y = 2000;
    P162_mo = 1;
    P162_d = 1;
    P162_h = 0;
    P162_mi = 0;
    P161 = 1.0;         // double NHFLOW long-run statistics: Rayleigh criterion of the constituents
    P166 = 0;           // int print discharge to terminal
    P167 = 0;           // int discharge gages in x-direction
    P168 = 0;           // int discharge gages in x-direction
    P180 = 0;           // int print fsf
    P181 = -10;         // int ith iteration vtp (fsf, bed) printed
    P182 = -1.0;        // double time between vtp (fsf, bed) file printout in seconds
    P183 = -1.0;        // double time between vtp (fsf, bed) file printout in seconds for sediment time
    P184 = 0;           // int time between file printout in iterations
    P185 = 0;           // int time between file printout in seconds
    P186 = 0;           // int time-averaged fsf vtp printouts
    P187 = 0;           // int FNPF scour parameters in the bed output, written with the fsf output
    P188_D = 1.0;       // double FNPF scour structure diameter
    P188_ts = 0.0;      // double FNPF scour start of the bed velocity statistics
    P188_T = -1.0;      // double FNPF scour wave period for KC, <= 0: Tp (spectrum) or T of the wave input
    P189_U = 0.0;       // double FNPF scour ambient current speed
    P189_dir = 0.0;     // double FNPF scour ambient current direction (deg, towards, counterclockwise from x)
    P196 = 0;           // int FNPF scour ambient current from scour_current.dat (x y Ux Uy)
    P197_d = 0.5;       // double FNPF scour armour stone size
    P197_rho = 2650.0;  // double FNPF scour armour stone density
    P197_aamp = 1.1;    // double FNPF scour protection: velocity amplification alpha (REEF_Tools)
    P197_kt = 1.1;      // double FNPF scour protection: velocity factor kt (REEF_Tools)
    P197_gE = 1.3;      // double FNPF scour protection: environmental factor gamma_E on tau_max (REEF_Tools)
    P197_nr = 1.5;      // double FNPF scour protection: roughness ks = n_r D50 (REEF_Tools)
    P193 = 0;           // int FNPF scour protection gauges
    P198 = 0;           // int FNPF scour gauges
    P199_dt = -1.0;     // double FNPF scour gauge output interval, <= 0: every time step
    P199_Tw = -1.0;     // double FNPF scour statistics time window (exponential), <= 0: all from P 188 t_s on
    P199_m = 0;         // int FNPF scour U_m: 0 sqrt(2) sigma_u (irregular waves), 1 maximum orbital velocity (regular waves)
    P190 = 0;           // int print topo
    P191 = -10;         // int ith iteration topo printed
    P192 = -1.0;        // double time between topo file printout in seconds
    P194 = 0;           // int time between file printout in iterations
    P195 = 0;           // int time between file printout in seconds
    P230 = 0;           // int print flowfile
    P240 = 0;           // int print potentialfile
    P250 = 0;           // int print CPM variables to vtu
    P310 = 0;           // int print breaking to fnpf vtu
    P311 = 0;           // int print breaking viscosity to fnpf vtu
    P351 = 0;           // int print out wsf lsm1
    P352 = 0;           // int print out wsf lsm2

    // DEM
    E10 = 0;       // int DEM on/off (input in dem.txt)
    E11 = 1;       // int fluid coupling: 0 dry, 1 unresolved, 2 resolved, 3 hybrid
    E12 = 5.0;     // double hybrid: resolved if d_eq/dx >= E12
    E13 = 1000;    // int max contact solver iterations
    E14 = 1.0e-5;  // double contact solver tolerance (relative velocity residual)
    E15 = 0.1;     // double print interval [s] for VTP and state file, 0 off
    E16 = 1;       // int min DEM substeps per fluid time step
    E17 = 0.5;     // double added mass coefficient (unresolved)
    E18 = -1.0;    // double resolved: Heaviside half width in cells; -1 default: 0.75 in CFD, 1.5 in NHFLOW
    E19 = 0.2;     // double penetration stabilisation factor
    E20 = 0.25;    // double max particle travel per DEM step, fraction of the smallest bounding radius
    E21 = 6;       // int contact manifold reduction: max points per pair and normal cluster, 0 off
    E22 = 1;       // int unresolved: fluid acceleration force (pressure gradient and added mass of the fluid acceleration), 0 off 1 on
    E23 = 2.0;     // double unresolved: kernel radius for the momentum exchange in cells (at least d_eq)
    E24 = 0.25;    // double distributed particles: max bounding radius as fraction of the smallest subdomain, larger ones are replicated; 0 replicates all
    E25 = 2.0;     // double unresolved: radius of the solid volume fraction kernel in equivalent diameters
    E26 = 0;       // int NHFLOW unresolved: 0 exchange at the centroid, 1 at the volume quadrature points (Peskin kernel)
    E27 = 0;       // int NHFLOW unresolved: fluid-side drag point-implicit (0 off, 1 on)
    E28 = 0;       // int NHFLOW: particle volume as porosity (0 off, 1 moving particles, 2 moving and fixed particles)
    E29 = 0;       // int NHFLOW unresolved: fixed particles exert drag on the fluid (0 off, 1 on)
    E30 = 1.0;     // double NHFLOW: relaxation time of the particle porosity [s] (E 28), 0 instantaneous
    E32 = 0;       // int unresolved: shear lift, 0 off, 1 Saffman-Mei (fluid vorticity at the centroid), 2 bed grains (velocity difference over the grain, E 34)
    E33 = 0;       // int unresolved: rotational lift (Magnus, Oesterle & Bui Dinh), 0 off, 1 on
    E35 = 0;       // int restitution in water: 0 off (dry value), 1 e = e_dry exp(-35/St) with the Stokes number of the impact (Legendre et al. 2005)
    E34 = 0.2;     // double unresolved: lift coefficient of the bed-grain lift (E 32 2)
    E37 = 0.01;    // double max displacement by the acceleration of a particle without contact per DEM step (a dt^2/2), fraction of its bounding radius; 0 off
    E36 = 1;       // int unresolved (CFD, NHFLOW with E 26 0): the particle's own disturbance removed from the fluid velocity at the particle (Balachandar et al. 2019), 0 off 1 on

    // Particles
    R10 = 0;                           // int HYDRO rain: 0 off, 1 constant R 11, 2 time series rain.dat, 3 raster series rain_series.dat
    R11 = 0.0;                         // double HYDRO constant rain rate [mm/h]
    R12 = 0;                           // int HYDRO rain in time: 0 piecewise constant (a value holds until the next time), 1 linear
    R20 = 0.0;                         // double HYDRO open-water evaporation [mm/day]
    R30 = 0;                           // int HYDRO infiltration: 0 off, 1 constant loss rate R 31, 2 Green-Ampt R 32
    R31 = 0.0;                         // double HYDRO constant infiltration (loss) rate [mm/h]
    R32_Ks = R32_psi = R32_dth = 0.0;  // double HYDRO Green-Ampt: Ks [mm/h], wetting-front suction head [m], moisture deficit [-]
    R40 = 0;                           // int HYDRO number of point sources (R 40 ID x y Q)
    R41 = 0;                           // int HYDRO number of point sources with a hydrograph file hydrograph_src_<ID>.dat (R 41 ID)
    R33 = 0;                           // int HYDRO infiltration parameters from rasters: R 30 1 inf_rate.asc, R 30 2 ga_ks.asc ga_psi.asc ga_dtheta.asc
    R34 = 0.0;                         // double HYDRO sealed fraction of every cell [0..1]
    R35 = 0;                           // int HYDRO sealed fraction from sealed.asc
    R50 = 0;                           // int HYDRO roughness raster: 1 Manning n from manning.asc
    R90 = 60.0;                        // double HYDRO volume budget output interval [s], <= 0: every step
    R100 = 0;                          // int HYDRO catchment model from hydro_grid.dat (DIVEMesh W 10): 0 off, 1 catchment model only, 2 coupled with SFLOW
    R101 = 3600.0;                     // double HYDRO catchment model time step [s]
    R102 = 3600.0;                     // double HYDRO catchment model output interval of gauges, budget and means [s], <= 0: every step
    R103 = 0.0;                        // double HYDRO catchment model grid output interval [s] (REEF3D_HYDRO/*.vtk), <= 0: off
    R104 = 60.0;                       // double HYDRO latitude [deg] for the potential evaporation (Oudin) without PET columns
    R105 = 1.0;                        // double HYDRO day of the year at t = 0
    R106 = 1;                          // int HYDRO catchment routing: 0 downstream within the step, 1 kinematic wave
    R107 = 0;                          // int HYDRO catchment model: write the state REEF3D_HYDRO/hydro_state.dat at the end
    R108 = 0;                          // int HYDRO catchment model: start from hydro_state.dat (hot start)
    R110 = 0;                          // int HYDRO catchment model: reservoirs from hydro_reservoir.dat
    R109 = 0.0;                        // double HYDRO coupled (R 100 2, R 108 1): SFLOW time of the river start state [s], 0 none
    Q10 = 0;                           // int particle sediment model (S 10>0): 0 Eulerian bedload/exner, 1 CPM explicit Euler, 2 CPM RK2
    Q11 = 1;                           // int particle movement model: 1 plain (empirical threshold), 2 MP-PIC
    Q12 = 2;                           // int inter-particle stress model: 0 off, 1 Snider (2001), 2 packed bed (Johnson-Jackson contact pressure + mu(I) friction)
    Q13 = 1;                           // int frictional shear stress for Q 12 2: 0 off, 1 on
    Q14 = 10;                          // double continuum particle stress model parameter following Snider (2001) [Pressure]
    Q15 = 3.5;                         // double continuum particle stress model parameter following Snider (2001)
    Q16 = 10e-7;                       // double continuum particle stress model parameter following Snider (2001)
    Q17 = 0.6;                         // double critical solid volume fraction
    Q18 = 0.5;                         // double CFL coefficient for the particle sub-step based on the particle stress wave speed
    Q19 = 1;                           // int grid-limited step: parcels enter a cell only if it has free volume (0 off, 1 on)
    Q26 = 0.5;                         // double bed interface: solid fraction threshold relative to 1-S 24
    Q27 = 1;                           // int number of smoothing passes for the solid volume fraction
    Q28 = 100;                         // int maximum number of particle sub-steps per fluid time step
    Q32 = -1.0;                        // double packed bed: close packing, maximum solid fraction (<0: 1-S 24 + 0.035)
    Q33 = 0.05;                        // double packed bed: contact pressure coefficient Fr [Pa] (Johnson & Jackson 1987), 0 off
    Q34 = 3.0;                         // double packed bed: contact pressure exponent eta0
    Q35 = 5.0;                         // double packed bed: contact pressure exponent eta1
    Q36 = 0.63;                        // double packed bed: static friction coefficient mu_s
    Q37 = 1.13;                        // double packed bed: dynamic friction coefficient mu_2
    Q38 = 0.6;                         // double packed bed: inertial number scale I0
    Q24 = 0;                           // int particles per cell
    Q25 = 1.25;                        // double safety factor particle allocate
    Q29 = 1;                           // int seed type
    Q30 = 0.58;                        // double friction factor
    Q41 = 0;                           // double default parcel factor
    Q45 = -1.0;                        // double solid fraction of the seeded region, default 1-S 24
    Q44 = 0;                           // int all parcels fixed (e.g. flow through a fixed bed), 0 off, 1 on
    Q50 = 0;                           // int fluid coupling of the parcels: 0 one-way, 1 two-way (drag reaction on the fluid, mixture continuity in the pressure equation)
    Q51 = 1;                           // int drag law: 1 Andrews & O'Rourke (1996), 2 Gidaspow (Ergun below fluid fraction 0.8, Wen & Yu above)
    Q58 = 0;                           // int sub-grid bedload layer (S 10 1): 0 off (resolved near-bed drag), 1 bedload layer, 2 bedload layer and pickup into the suspension, 3 bedload layer and Eulerian suspended load (hybrid), 4 as 3 without the onset criterion of the suspension (as the Eulerian model)
    Q59 = 6.5;                         // double bedload layer: grain velocity coefficient, u_b = Q59 sqrt(R g d)(sqrt(theta) - 0.7 sqrt(theta_c))
    Q60 = 0.047;                       // double bedload layer: critical Shields number theta_c of d50
    Q62 = 50.0;                        // double bedload layer: mean hop length in grain diameters
    Q63 = 10.0;                        // double bedload layer: relaxation time [s] of the bed level seen by the fluid, in bed time (Q 65 t)
    Q64 = 0.6;                         // double bedload layer: thickness of the mobile surface layer of the bed in cells, the bed below is jammed
    Q65 = 1.0;                         // double bedload layer: morphological factor, the pickup into the layer and the hops are Q 65 times faster
    Q66 = 0.0;                         // double bedload layer: reference height of the bed shear stress in cells above the bed, 0: first cell
    Q67 = 0;                           // int bedload layer: jammed bed only within the Mohr-Coulomb yield of the column (deep slope failures), 0 off, 1 on
    Q68 = 1;                           // int bedload layer: bed shear stress, 0 log law, 1 max(log law, 0.3 rho k) with the turbulent kinetic energy, 2 sqrt(log law * 0.3 rho k) (two velocity scales)
    Q69 = 0;                           // int bedload layer: seepage flow in the bed (Darcy), pore pressure and its force on the contact network, 0 off, 1 on (rigid bed, Laplace), 2 the pore pressure of the soil stress model S 200
    Q85 = 0;                           // int CFD mesh refinement: the region of the grid of CPM, Q 85 xs xe ys ye zs ze (the mobile bed; default the bounding box of the boxes G 15)
    Q85_xs = Q85_xe = Q85_ys = Q85_ye = Q85_zs = Q85_ze = 0.0;
    Q86 = 0;        // int CFD mesh refinement, CPM bedload layer: the common reference height of the bed shear stress where a column takes the fluid of a coarser grid, 0 the centre of the first cell of that grid, 1 the centre of its second cell (velocity; k of the first fluid cell)
    Q87 = 0;        // int CPM: diagnostics of the packed bed in the VTU output, 1: shear rate CPM_Gd, inertial number CPM_I and yield ratio CPM_Yr (no change to the physics)
    Q88 = 0.0;      // double CPM: implicit Coulomb friction of the packed bed on the horizontal planes of the grid, regularisation shear rate [1/s] (0: off, the friction of the parcels on their substrate; 1e-4 as tested, CPM_shear_implicit.cpp)
    Q89 = 0.0;      // double CPM with Q 88: the packed bed dilates down to Q 89 theta_0 at most, below it its vertical velocity keeps the volume of the column (0: off; 0.85 as tested, CPM_shear_implicit.cpp)
    Q90 = 0;        // int bedload layer: bed slope of the Shields vector, 0 central difference, 1 the difference to the column the bed shear stress points to (the grain climbs or descends to that column; damps the unevenness of the bed level from column to column)
    Q91 = 0.0;      // double CPM with Q 67: the grains below the mobile surface layer sleep where the yield ratio of their column is at most Q 91 (0.5 as tested; at most 0.95, where the jam weight is 1), as without Q 67; 0: every grain is updated in every sub-step
    Q70 = 0.0;      // double seepage (Q 69): excess pore pressure [Pa] at the bottom of the domain (upflow tests), 0: closed bottom
    Q72 = 2;        // int bedload layer: passes of a 1-2-1 filter over the columns of the bed level seen by the fluid, 0: off
    Q74 = 0;        // int bedload layer: 1 grains of the bed not released into the suspension see no resolved flow and no dispersion
    Q75 = 0.0;      // double bedload layer: sand slide of the bed surface beyond this slope (tan of the angle of repose), 0: off
    Q76 = -1.0e20;  // double fixed (non-erodible) parcel bed upstream of x = Q76
    Q77 = 1.0e20;   // double fixed (non-erodible) parcel bed downstream of x = Q77
    Q79 = 1;        // int bedload layer: distance of the log law of the bed shear stress, 1 from the face under the first fluid cell (the wall of the k-omega wall law of the fluid at the bed), 0 from the bed level set (before patch 0039)
    Q78 = 0;        // int parcel merge and split: about Q78 parcels per cell; resting grains of the jammed bed (Q 58, S 10 1) merge in pairs in cells that hold more, and split again when they move or reach smaller cells; 0 off
    Q57 = 1;        // int Bagnold sheltering of the bed by the moving grains (S 10 1): 0 off, 1 on
    Q52 = 0;        // int turbulent dispersion of the parcels: 0 off, 1 random displacement with the eddy diffusivity
    Q56 = 0.0;      // double ride-over: blocked grains turn Q56 |u_blocked| upward (tan of the pivot angle), 0: off
    Q55 = 0.0;      // double dilatancy: theta_0(I) = theta_0 - Q55 I in sheared layers (Q 12 2), 0: off
    Q54 = 0.0;      // double lift coefficient C_L on the exposed grains (S 10 1 near-bed closure), 0: no lift
    Q53 = 1.0;      // double turbulent Schmidt number for Q 52
    Q61 = 0;        // point source x,y,z, iterations between particles
    Q73 = 0;        // int relax
    Q110 = 0;       // int ini particle as box
    Q111 = 0;       // int ini particle as box for dummy particles
    Q180 = 0;       // int print vtp
    Q181 = -10;     // int print vtp iter interval
    Q182 = -1.0;    // double print vtp time interval

    // Sediment Transport
    S10 = 0;           // int sediment transport module
    S11 = 0;           // int bedload formula
    S12 = 0;           // in Suspended Sediment, formula for boundary condition
    S13 = 10.0;        // double timestep for sediment transport
    S14 = 0.3;         // double relaxation timestep size for sediment transport
    S15 = 0;           // int sediment time step: 0 S17*min(S13,CFL) 1 min(S17*dt,CFL) 2 S17*S13 3 S17*dt 4 S17*flow time since the last bed update
    S16 = 1;           // int bed shear stress formulation
    S17 = 1.0;         // double decoupling factor dtsed
    S18 = 0.823;       // double mu_d
    S19 = 1.0e+19;     // double total time sediment
    S20 = 0.001;       // double sediment d50
    S21 = 3.0;         // double factor for d50 for calculation of ks in bedshear routine
    S22 = 2650.0;      // double sediment density
    S23 = 0.001;       // double sediment fall velocity
    S24 = 0.5;         // double porosity of sediment layer
    S25 = 1;           // int automatic sediment fall velocity
    S26_a = 650.0;     // double alpha for VRANS sediment
    S26_b = 2.2;       // double beta for VRANS sediment
    S27 = 1;           // int number of inner iterations
    S28 = 1;           // int use S21 in roughness BC
    S29 = 0;           // int sediment time step ramp up
    S30 = 0.047;       // double Shields parameter
    S31 = 2;           // int Exner formulation: 1 face flux qb*s_face, 2 upwinded cell flux vector qb*s (both conservative), 3 advective s*grad(qb) (not conservative)
    S32 = 1;           // int Exner discretisation: 1 FOU, 2 CDS, 4 WENO flux (conservative); 3 CDS-HJ (not conservative with S 31 1), 5 WENO-HJ (not conservative)
    S33 = 0;           // int non-equillibrium bedload
    S34 = 1;           // int type of suspedned load D and E calculation
    S35 = 1.0;         // double Exner magnification factor
    S36 = 0;           // int alluvial/bedform/effective roughness
    S37 = 0;           // int inertia bedshear stress: 1 inertia stress of the grains rho cm cv cn d50 du/dt (NHFLOW: signed, added as a vector), 2 NHFLOW phase-lead velocity of Nielsen (2006) with S 140, S 141 (bed shear of S 16 1 and the log-law part of S 16 2, bed-load direction)
    S38 = 0;           // int shallow water bedshear calculation
    S39 = 100.0;       // double blend factor
    S40 = 0.1;         // double bedload adaptation length [m] (S33=1), number of saltation lengths [-] (S33=2, >= 1) or factor on water depth [-] (S33=4)
    S41 = 1;           // int type of sediment start criterion
    S42 = 1;           // int type of sediment interval criterion
    S43 = 1000;        // int number of water iteration, before sediment transport starts
    S44 = 10;          // int number of water timesteps between bed calculation
    S45 = 1.0;         // double flow simulation time, before sediment transport starts
    S46 = 1.0;         // double flow simulation time between bed calculation
    S47 = 1.0;         // double t/T, before sediment transport starts
    S48 = 0.1;         // int nt/T between bed calculation
    S49 = 200;         // int max number of non-equillibrium Gauss-Seidel sweeps (stops at convergence)
    S51 = 0;           // int number of sediment fractions (count of S 51 lines), 0: single fraction d50=S20
    S52 = 0.0;         // double active layer thickness, <=0: 2*d90 of initial mixture
    S53 = 10.0;        // double initial substrate layer thickness
    S54 = 1;           // int hiding/exposure function, 0: off, 1: Wu, Wang & Jia (2000)
    S55 = 0.6;         // double hiding/exposure exponent m
    S56 = 0;           // int grain size for bed roughness ks=S21*d, 0: S20, 1: local d50, 2: local dm, 3: local d90
    S68 = 0;           // int grading curve from the file grading.dat (d [mm], percent finer) in place of S 51: >=2 number of fractions (equal in log d), 1: the sieve intervals of the file; S 20 becomes the d50 of the curve
    S50 = 4;           // int bc phi, 1: inflow fix or 2: outflow fix, 3: both fix
    S57 = -1.0e20;     // double ini z-dir
    S58 = 0.0;         // double wave period for the wave friction bed shear stress S 16 9, <=0: period of the wave generation
    S59 = 0;           // int S 16 9 combination: 0 max(tau_log, tau_w), 1 max(tau_log, Soulsby DATA13), 2 Soulsby DATA13 (current from the running mean)
    S59_phi = 0.0;     // double S 16 9 phase lead of the wave friction stress in deg
    S61 = 1;           // int reference height for cb
    S62 = 1;           // int type of suspended Exner solution
    S63 = 0.0;         // double S 16 10: reference height of the log law in cells above the bed, 0: first cell centre at least half a cell above the bed
    S70 = 0.0;         // double S 16 1 (NHFLOW): fixed reference height of the log law above the bed in m, velocity linear in ln z between the cell centres, at most half the water depth (0: first cell centre)
    S71 = -1.0e20;     // int x start of erosion
    S72 = 1.0e20;      // int x end of erosion
    S73 = 0;           // double distance for use relaxation method for the sediment bed
    S74 = 0;           // int no erosion zone
    S76 = 0;           // int fixed-bed zones (S 76 xs xe ys ye): the bed held, the cells carry their bed load (supply of a reach)
    S75 = 0;           // double distance for use relaxation method for the sediment bed
    S77 = 0;           // int active sediment domain in x-direction
    S77_xs = -1.0e20;  // double active sediment domain x_start
    S77_xe = 1.0e20;   // double active sediment domain x_end
    S78 = 1;           // int inflow guard
    S80 = 0;           // int type of slope reduction
    S81 = 35.0;        // double midphi for slope reduction
    S82 = 5.0;         // double delta phi for slope reduction
    S84 = 1;           // int type of critical bed shear stress reduction limiters
    S85 = 1;           // int bedload direction Koch and Flokstra
    S86 = 0;           // int transverse bed slope effect on the bed-load direction: 1 f(theta) = S87 theta^S88 (d/h)^S89
    S87 = 9.0;         // double slope factor A_sh of f(theta) (Talmon et al. 1995: 9)
    S88 = 0.5;         // double Shields exponent B_sh of f(theta) (0.5)
    S89 = 0.3;         // double d/h exponent C_sh of f(theta) (0.3)
    S95 = 0;           // int spiral-flow correction of the bed-load direction (depth-averaged SFLOW): 1 tan(delta) = alpha_I h/R_s
    S96 = 1.0;         // double spiral-flow intensity factor E_spir of alpha_I = E_spir 2/kappa^2 (1 - sqrt(g)/(kappa C))
    S98 = 0.0;         // double S 95 with SFLOW: beta_c of the dispersion of the main-flow momentum by the spiral flow (0 off; Delft3D-FLOW secondary flow, 0.5 typical)
    S97 = 1.0;         // double S 95 2: factor of the adaptation length of the spiral flow L_a = S97 (m-1) h/(2 kappa^2), m = kappa C/sqrt(g)
    S69 = 0;           // int log-law bed shear: 0 |u| of the velocity sample, 1 its bed-parallel part (without the component normal to the bed); NHFLOW S 16 1, 2, 3, 9; CFD S 16 1, 9: 1 also samples at most half the local water depth above the bed (not 1.6 DZN, in the air above thin swash films) and gives no shear on a dry bed
    S67 = 0.0;         // double SFLOW: bed load in shallow water, none below S 67 d50 of water, full from 2 S 67 d50 (0: off)
    S64 = 0.0;         // double SFLOW: suspended part f_s of the transport formula, relaxed over L_s = h|U|/(S65 ws) (0: off)
    S65 = 1.0;         // double S 64: ratio of the near-bed to the depth-averaged concentration in L_s
    S90 = 0;           // int sandslide on/off
    S91 = 1;           // int number of sandslide iterations
    S92 = 1.0;         // double sandslide correction factor
    S93 = 0.0;         // double delta phi for sandlide correciton
    S94 = 1;           // int sandslide intervall
    S100 = 3;          // int number of bed filter outer iterations
    S101 = 5;          // int number of bed filter inner iterations
    S102 = 0.0;        // double filter: fraction of the centre value kept per pass (0: 2dx wave removed)
    S103 = 0.0;        // double bed celerity CFL number for dtsed, 0: off
    S104 = 0.0;        // double limit of bed celerity x morphological factor / near-bed flow speed for dtsed, 0: off
    S105 = 0.0;        // double ramp time [s] of the morphological factor after the sediment start (sin^2), 0: off
    // SFLOW: waves in the sediment transport (sediment_waves)
    S110 = 0;    // int wave effects on the bed (SFLOW): 0 off, 1 from REEF3D::SEASTATE (A 750 1), 2 prescribed uniform waves S 111-113
    S111 = 0.0;  // double S 110 2: significant wave height Hs [m]
    S112 = 0.0;  // double S 110 2: peak period Tp [s]
    S113 = 0.0;  // double S 110 2: direction of propagation [deg], ccw from +x
    S114 = 0.6;  // double S 110 2: depth limitation Hs <= S 114 h
    S115 = 1;    // int bed shear stress of the formulas S 11 1-5 with waves: 1 tau_m (mean, Soulsby DATA13), 2 tau_max
    S116 = 1;    // int near-bed orbital velocity of the wave cycle: 0 sinusoidal, 1 skewed and asymmetric (Ruessink et al. 2012, Abreu et al. 2010)
    S117 = 0.1;  // double asymmetry transport velocity u_a = S117 (Sk - As) Urms (S 11 6, suspended load S 120)
    S118 = 0;    // int stirring by wave breaking (turbulence of the roller or Baldock dissipation): 0 off, 1 on
    S119 = 0;    // int current of the sediment transport with SEASTATE: 0 Eulerian (host velocity minus the Stokes drift), 1 Lagrangian
    // SFLOW: depth-averaged suspended load (sediment_susp2D)
    S120 = 0;        // int depth-averaged suspended load (SFLOW): 0 off, 1 C_eq from the van Rijn reference concentration, 2 C_eq from the suspended part of S 11 6/8
    S121 = 0.0;      // double profile factor F = c_a/C, 0: Rouse profile
    S122 = 0.0;      // double horizontal diffusivity K0 [m^2/s], added to the eddy viscosity / S 123
    S123 = 1.0;      // double Schmidt number of the eddy viscosity
    S124 = -1.0;     // double inflow concentration, <0: equilibrium C_eq, >=0: prescribed (volume concentration)
    S125 = 2;        // int advection: 1 first-order upwind, 2 MUSCL minmod
    S126 = 0.05;     // double maximum equilibrium concentration (volume)
    S127 = 0;        // int hindered settling (Richardson-Zaki), SFLOW S 120 and NHFLOW S 12: 0 off, 1 on
    S128 = 0.01;     // double minimum water depth of the suspended load [m]
    S129 = 0;        // int sediment inflow: 0 equilibrium, 1 constant (bed load S 130, concentration S 124), 2 time series sediment-inflow.dat
    S130 = 0.0;      // double bed load at the inflow for S 129 1 [m^2/s], sediment volume per width
    S131 = 0.0;      // double NHFLOW thin water: bed load at most S131 h |u| (sediment volume per water volume of the flow), 0: off
    S132 = 0.0;      // double NHFLOW thin water: depth [m] below which there is no bed load and no pick-up, full transport from 2 S132, 0: off
    S135 = 0.0;      // double NHFLOW suspended load: the breaking viscosity (A 550) in the sediment diffusivity, along the layers in full and on the sigma faces (vertical mixing) with the share S 135 (e.g. 0.03-0.1); 0: off (the breaking stirs no sediment)
    S136 = 0.0;      // double NHFLOW bed shear: stirring by the breaking turbulence (A 550), XBeach-type u_eff^2 = u^2 + 1.45 k_b, k_b = S 136 (D_b/rho)^(2/3) with the dissipation D_b of the breaking viscosity in the column; S 136 the share reaching the bed (about 0.4 in a saturated surf zone); 0: off
    S137 = 0.0;      // double NHFLOW: impact of the plunging jet (A 550 3/4/5, nhflow_breaking::plunge): turbulent kinetic energy S 137 c^2 at the surface where the front of a breaking event is a plunge distance S 138 H_b past the onset, into the bed shear and the suspended-load diffusivity; 0: off
    S138 = 2.0;      // double NHFLOW S 137: plunge distance l_p / H_b (1.5-4, Galvin 1969, Smith & Kraus 1991)
    S139 = 1.0;      // double NHFLOW S 137: decay depth of the impact turbulence below the surface / H_b
    S142 = 0.0;      // double NHFLOW S 137: decay time of the impact turbulence after the impact, S 142 sqrt(H_b/g); 0: only while the front crosses the impact point
    S143 = 0.0;      // double NHFLOW S 137: 1: the breaker height H_b of an event from the crest of the last wave at its columns, H_b = eta_c/0.75 (eta_c the largest eta between an up- and a down-crossing of the still water level), at the onset and over the front until the impact window opens; 0: eta/0.75 of the onset column (the front, well below the crest)
    S144 = 1.0;      // double NHFLOW S 137: share of the impact turbulence in the suspended-load diffusivity (0.1 H_b sqrt(k)); the bed shear keeps it in full; 1: as before, 0: the impact lifts sand but does not mix it up the column
    S145 = 0;        // int NHFLOW S 137: impact point of the plunging jet, 0: after the time S 138 H_b/c since the onset (the front with the local c), 1: at the distance S 138 H_b from the onset column (carried with the event)
    S146 = 1.0;      // double NHFLOW S 137: width of the impact window in H_b (S 145 1: the columns S 138 H_b to (S 138 + S 146) H_b from the onset; S 145 0: the time S 146 H_b/c)
    S133 = 0.0;      // double NHFLOW: upper limit of the Shields number of the bed shear stress, 0: off
    S134 = 0;        // int NHFLOW: the solids of the grid (DIVEMesh, A 580 0) are part of the sediment bed: 0 erodible as sediment (as before), 1 not erodible: where the bed has come down to the solid surface no bed load, no pick-up and no sand slide from the column (as SFLOW); a rigid apron or sill
    S140 = 51.0;     // double S 37 2: phase lead of the near-bed velocity in deg (Nielsen 2006)
    S150 = 0;        // int NHFLOW sediment: seepage (sediment_seepage.cpp), beach groundwater table with infiltration under the swash and exfiltration at the seepage face; 0: off, 1: modified Shields parameter (Nielsen 1997) and the infiltration/exfiltration as a mass sink/source of the flow, 2: modified Shields parameter only
    S151 = -1.0;     // double NHFLOW S 150: hydraulic conductivity K of the bed [m/s], <=0: 0.01 (d50[mm])^2 (Hazen)
    S152 = 16.0;     // double NHFLOW S 150: alpha of the modified Shields parameter (boundary layer thinning/thickening), theta' = theta (1 - alpha w/u*) (s-1)/(s-1 - beta w/K)
    S153 = 0.4;      // double NHFLOW S 150: beta of the modified Shields parameter (seepage force on the grains)
    S155 = 1.0;      // double NHFLOW S 150: largest vertical hydraulic gradient at the bed, |w| <= S 155 K
    S156 = 0.0;      // double NHFLOW sediment: transient pore pressure in the bed (sediment_porepressure.cpp), consolidation coefficient c_v [m2/s] of the bed above the still water level (S 158 below); the upward pressure gradient of the rundown lifts part of the weight of the grains, theta' = theta/(1 - f); 0: off
    S158 = 1.0;      // double NHFLOW S 156: c_v [m2/s] of the bed below the still water level (saturated, little air: fast), S 156 above it (the swash zone, air in the pores: slow)
    S159 = 0.05;     // double NHFLOW S 156: c_v changes from S 156 at the still water level to S 158 at S 159 [m] below it (log-linear in the depth below the still water level)
    S157 = 0.2;      // double NHFLOW S 156: depth of the pore pressure column below the bed [m]
    S154 = -1.0e10;  // double NHFLOW S 150: elevation of the impermeable base of the aquifer [m], -1e10: the lowest initial bed level
    S141 = 0.0;      // double S 37 2: wave period of the phase lead [s], <=0: S 58, else the period of the wave generation

    // CFD: soil stress model (soil_stress.h), Biot u-p in the cells below the bed
    S200 = 0;           // int soil stress model: 0 off, 1 quasi-static, 2 dynamic (soil inertia)
    S201 = 1.333e7;     // double Young's modulus Ev (vertical) [Pa]
    S202_hh = 0.3333;   // double Poisson's ratio mu_hh (horizontal)
    S202_vh = 0.3333;   // double Poisson's ratio mu_vh (vertical-horizontal)
    S203_O = 1.0;       // double anisotropy Eh/Ev
    S203_L = -1.0;      // double vertical shear modulus Gv/Ev, < 0: isotropic 1/(2(1+mu_vh))
    S204_x = 1.0e-2;    // double hydraulic conductivity in x [m/s]
    S204_y = 1.0e-2;    // double hydraulic conductivity in y [m/s]
    S204_z = 1.0e-2;    // double hydraulic conductivity in z [m/s]
    S205 = 0.4;         // double porosity
    S206 = 0.995;       // double degree of saturation
    S207 = 2.2e9;       // double bulk modulus of the pore water [Pa]
    S208 = -1.0;        // double absolute pore water pressure Pw0 of the storage [Pa], < 0: atmosphere + CFD pressure
    S209 = 2650.0;      // double density of the grains [kg/m^3]
    S210 = 0.5;         // double coefficient of lateral earth pressure K0 (liquefaction potential)
    S211 = 1;           // int lateral edges of the domain: 1 roller, 2 fixed
    S212 = 1;           // int soil step every S 212 CFD steps
    S213 = 0.0;         // double start time; the CFD pressure then is the reference of the bed pressure
    S214_n = 5000;      // int maximum number of MINRES iterations
    S214_tol = 1.0e-8;  // double relative tolerance of MINRES
    S215 = 0;           // int VTU output of the soil, REEF3D_CFD_Soil (interval of the volume output, P 20 / P 30)
    S216 = 0;           // int number of soil probes (x, y, z)
    S217 = 0;           // int prescribed bed pressure p0 cos(kx - wt) instead of the CFD pressure (verification)
    S217_p0 = 0.0;      // double amplitude of the bed pressure [Pa]
    S217_L = 0.0;       // double wave length [m]
    S217_T = 0.0;       // double wave period [s]

    // Turbulence
    T10 = 0;                // int turbulence model
    T12 = 5;                // int convection scheme
    T21 = 0;                // int type of LES filter
    T23 = 1.0;              // double URANS C3 coefficient
    T31 = 1.0 / sqrt(3.0);  // double factor for limiter for eddy limiter
    T33 = 0;                // int kin source
    T34 = 1;                // int eddyv limiter
    T36 = 0;                // int explciti free surface dampong through dissipation
    T37 = 0.07;             // double free-surface length scale y' for T36 / NHFLOW A567
    T38 = 1.6;              // double epsi fsf turbulence damping
    T39 = 0;                // blend fsf eddyv with sgs-eddyv
    T41 = 0;                // int RANS stabilization
    T42 = 0.05;             // double lambda2 factor (Larsen & Fuhrman stabilization)
    T44 = 1.0;              // double komega_func wall BC velocity factor for DF
    T45 = 0;                // int buoyancy term
    T46_I = 0.0;            // double inflow turbulence intensity I (k = 1.5 (I U)^2); 0: open-channel profile
    T46_L = 0.0;            // double inflow turbulence length scale L [m] (omega = sqrt(k)/(cmu^0.25 L))

    // Water Properties
    W1 = 998.2;                            // double density water
    W2 = 1.004e-6;                         // double viscosity water
    W3 = 1.205;                            // double density air
    W4 = 1.41e-5;                          // double viscosity air
    W5 = 0.0;                              // double surface tension between phase 1 and phase 2
    W6 = 840.0;                            // double density oil
    W7 = 3.0e-4;                           // double viscosity oil
    W10 = 0.0;                             // double discharge
    W11 = 0;                               // int velocity inlet face 1
    W11_u = 0.0;                           // double u-velocity inlet face 1
    W11_v = 0.0;                           // double v-velocity inlet face 1
    W11_w = 0.0;                           // double w-velocity inlet face 1
    W12 = 0;                               // int velocity inlet face 2
    W12_u = 0.0;                           // double u-velocity inlet face 2
    W12_v = 0.0;                           // double v-velocity inlet face 2
    W12_w = 0.0;                           // double w-velocity inlet face 2
    W13 = 0;                               // int velocity inlet face 3
    W13_u = 0.0;                           // double u-velocity inlet face 3
    W13_v = 0.0;                           // double v-velocity inlet face 3
    W13_w = 0.0;                           // double w-velocity inlet face 3
    W14 = 0;                               // int velocity inlet face 4
    W14_u = 0.0;                           // double u-velocity inlet face 4
    W14_v = 0.0;                           // double v-velocity inlet face 4
    W14_w = 0.0;                           // double w-velocity inlet face 4
    W15 = 0;                               // int velocity inlet face 5
    W15_u = 0.0;                           // double u-velocity inlet face 5
    W15_v = 0.0;                           // double v-velocity inlet face 5
    W15_w = 0.0;                           // double w-velocity inlet face 5
    W16 = 0;                               // int velocity inlet face 6
    W16_u = 0.0;                           // double u-velocity inlet face 6
    W16_v = 0.0;                           // double v-velocity inlet face 6
    W16_w = 0.0;                           // double w-velocity inlet face 6
    W20 = 0.0;                             // double gi
    W21 = 0.0;                             // double gj
    W22 = 0.0;                             // double gk
    W29_x = 0.0;                           // double pressure gradient x-direction
    W29_y = 0.0;                           // double pressure gradient y-direction
    W29_z = 0.0;                           // double pressure gradient z-direction
    W30 = 0;                               // int air compressibility on/off
    W31 = 20.0;                            // double temperature for air compressibility in celsius
    W32 = 0;                               // int isentropic air compressibility
    W33 = 1.4;                             // double ratio of specific heats
    W34 = -1.0;                            // double interface band width
    W35 = -1.0;                            // double compensation layer width
    W36 = 101325.0;                        // double reference pressure
    W41 = 0;                               // int velocity source phase 1
    W50 = 0.0;                             // double air inflow
    W50_air = 0;                           // int air inflow switch
    W90 = 0;                               // int non-newtownian flow
    W95 = 0.001;                           // double nu_0 maximum kinetic viscosity
    W96 = 1.0;                             // double tau_0
    W97 = 0.00001;                         // double K consitency parameter (viscosity)
    W98 = 1.0;                             // int Herschel-Bulkley exponent (shear thinning/thickening)
    W101 = 0;                              // int turn on Mohr-Coloumb
    W102_phi = 30.0;                       // double angle of repose
    W102_c = 0.0;                          // double coheasion
    W103 = 1.0;                            // double MC transition factor
    W104 = 1.0;                            // double shear rate dependent excess pore pressure factor
    W105_tau_00 = 0.0;                     // double grid-size dependency of the shear rate
    W105_C_total = 0.0;                    // double vol/vol concentration solids in total
    W105_C_kaolinite_chlorite = 0.0;       // double vol/vol concentration of kaolinite_chlorite
    W105_C_illite = 0.0;                   // double vol/vol concentration of illite
    W105_C_montmorillonite = 0.0;          // double vol/vol concentration of montmorillonite
    W106_b = 0.3;                          // double consitency parameter k relation to tau_y
    W106_m_y = 0.2;                        // double numerical parameter in Coulomb model [s]
    W107_mu_min = 0.0;                     // double minimal dynamic viscosity
    W107_delta = 0.0;                      // double internal friction angle
    W107_mu_0 = 0.0;                       // double maximal dynamic viscosity
    W108_a_2 = 0.3;                        // double slurry phase volume contribution (only slurry and gravel)
    W110 = 1;                              // int add rheology as source term or viscosity
    W111 = 1;                              // int which pressure for MC
    W112 = 2.1;                            // double threshold factor for pressure blening in W111 3
    W120 = 0;                              // int depth-integrated basal rheology (SFLOW): 1 Coulomb, 2 Voellmy, 3 Pouliquen-Forterre, 4 mu(I), 5 Herschel-Bulkley, 6 Herschel-Bulkley-Coulomb
    W121 = 30.0;                           // double basal friction angle [deg]
    W122 = 1000.0;                         // double Voellmy turbulence coefficient xi [m/s^2]
    W123_z1 = 21.0;                        // double Pouliquen-Forterre zeta1 [deg]
    W123_z2 = 30.7;                        // double Pouliquen-Forterre zeta2 [deg]
    W123_z3 = 22.2;                        // double Pouliquen-Forterre zeta3 [deg]
    W123_beta = 0.136;                     // double Pouliquen-Forterre beta
    W123_L = 0.00065;                      // double Pouliquen-Forterre L [m]
    W124_ds = 20.9;                        // double mu(I) static friction angle [deg]
    W124_d2 = 32.76;                       // double mu(I) limiting friction angle [deg]
    W124_I0 = 0.279;                       // double mu(I) I0
    W124_d = 0.0005;                       // double mu(I) grain diameter [m]
    W124_phis = 0.6;                       // double mu(I) solids volume fraction
    W125_tauy = 0.0;                       // double Herschel-Bulkley yield stress (cohesion for W 120 6) [Pa]
    W125_K = 1.0;                          // double Herschel-Bulkley consistency [Pa s^n]
    W125_n = 1.0;                          // double Herschel-Bulkley exponent
    W126 = 0;                              // int basal pore pressure: 1 constant ratio, 2 advected and dissipating
    W127_lambda = 0.0;                     // double pore pressure ratio p_b/(rho g h), initial or constant
    W127_lambdah = 0.0;                    // double hydrostatic pore pressure ratio the excess decays to
    W127_D = 0.0;                          // double hydraulic diffusivity [m^2/s]
    W128 = 0;                              // int bed-normal gravity cos^2(theta) from the bed slope in the basal normal stress
    W129 = 0;                              // int SFLOW semi-implicit with the rheology core: extra solves of the eta system with the friction of the new level (W 120)
    W130 = 0;                              // int local rheology (CFD): 1 Herschel-Bulkley, 2 Herschel-Bulkley-Coulomb, 3 mu(I), 4 Coulomb-viscoplastic
    W131 = -1;                             // int effective pressure (-1: 3 with the rheology core W 130 and the three-phase model W 140, else 2): 2 solved pressure, 3 solved pressure and the interface band (p' at least the hydrostatic pressure of the band, the material viscosity over the band), 1 lithostatic from the level set (rho (g.n) phi: only for surfaces without steep flanks)
    W132 = 1000.0;                         // double Papanastasiou regularisation m [s]
    W133_min = -1.0;                       // double minimum effective dynamic viscosity [Pa s] (< 0: W 1 W 2)
    W133_max = 1.0e4;                      // double maximum effective dynamic viscosity [Pa s]
    W134 = 1.9;                            // double mu(I) partial regularisation alpha (<= 0: no regularisation)
    W135_dw = 0.0;                         // double side-wall friction angle [deg] of an unresolved channel (CFD rheology, 2D x-z), 0: off
    W135_b = 0.0;                          // double channel width [m] of the side-wall friction W 135
    W136_S0 = 1.0;                         // double three-phase slide (W 140): initial pore saturation (1: saturated, the bulk density W 141 stays; < 1: water fills the pores below the water surface)
    W136_v = 0.0;                          // double speed of the imbibition front [m/s] (<= 0: a submerged cell in contact with water saturates at once)
    W140 = 0;                              // int three-phase slide model (CFD): slide fraction alpha_s (conservative transport), water/air level set
    W141 = 2000.0;                         // double bulk density of the slide [kg/m^3]
    W142 = 2650.0;                         // double grain density [kg/m^3] (mu(I), mu(J) inertial number of the three-phase model)
    W143 = 1;                              // int pore pressure in the slide: 0 none (p' = p), 1 drained hydrostatic, 2 hydrostatic + excess pore pressure field
    W144_lambda = 0.0;                     // double initial excess pore pressure ratio p_e/(p - p_hyd)
    W144_k = -1.0;                         // double permeability [m^2] (<= 0: Carman-Kozeny from W 124 d and phi)
    W144_beta = 1.0e-6;                    // double compressibility of the slide [1/Pa]
    W145_phi0 = -1.0;                      // double initial solid volume fraction (<= 0: no dilatancy)
    W145_K3 = 4.09;                        // double dilatancy constant tan(psi) = K3 (phi - phi_eq(J))
    W145_phic = 0.585;                     // double critical volume fraction, phi_eq = phi_c/(1 + sqrt(J))
    W146_J0 = 0.005;                       // double mu(J) J0 (Boyer et al. 2011)
    W146_aK = 0.0;                         // double mixed number K = J + aK I^2 (Trulsson et al. 2012; 0: J)
    W147 = 0;                              // int number of slide boxes
    W148 = 0;                              // int number of slide triangles (x-z, extruded in y)
    W149 = 1;                              // int mixture viscosity of slide and fluid: 1 arithmetic, 2 harmonic
    W150 = 0;                              // int two-layer landslide (SFLOW): depth-averaged slide layer under the water, basal law W 120 - W 128
    W151 = 0;                              // int slide boxes: material between the bed and z_top (xs xe ys ye z_top)
    W152 = 0;                              // int slide boxes: layer of the thickness d over the bed (xs xe ys ye d)
    W153 = 0;                              // int slide mounds: semi-ellipsoid (xc yc Lx Ly T)
    W154 = 2000.0;                         // double bulk density of the slide [kg/m^3]
    W155 = 0.0;                            // double interface drag coefficient C_d water/slide
    W156 = 0.01;                           // double water depth [m] over which the slide becomes fully submerged (buoyancy, water pressure)
    W157 = 0.4;                            // double CFL of the slide sub-steps
    W158 = 1.0e-5;                         // double slide depth threshold [m] (dry below)
    W160_u = 0.0;                          // double initial slide velocity u [m/s]
    W160_v = 0.0;                          // double initial slide velocity v [m/s]
    W162 = 0.0;                            // double filtered transfer of the slide to the water bed: D = W 162 d^2 (0 off; 0.5 Kajiura-like)
    W164 = 0.0;                            // double slide layer dilatancy: shear rate W 164 |u|/h (0 off; 3 parabolic, 2 linear profile), W 145, W 144 k
    W163 = 0;                              // int slide layer: the non-hydrostatic water pressure at the bed on the slide (1 on, 0 off)
    W161 = 0;                              // int slide top level from the file slide-level.dat (1; format of sflow-level.dat, F 73)
    W159 = 100;                            // int maximum slide sub-steps per water step (the water step is limited to W 159 slide steps)
    W200 = 0;                              // int atmospheric forcing (SFLOW, NHFLOW): 0 off, 1 uniform (W 201, W 202), 2 met file met-forcing.r3m, 3 vortex, 4 blend
    W201_u = 0.0;                          // double uniform wind speed U10 [m/s]
    W201_dir = 0.0;                        // double uniform wind direction [deg], counter-clockwise from the x axis, the direction the wind blows to
    W202 = 101325.0;                       // double uniform air pressure [Pa]
    W203 = 0.0;                            // double model start date-time YYYYMMDD.HHMMSS of the met forcing, 0: the first record of the file
    W204 = 0.0;                            // double ramp time of the met forcing [s]
    W205 = 0;                              // int geographic frame given (W 205 lon0 lat0 rot)
    W205_lon = W205_lat = W205_rot = 0.0;  // double frame: transverse Mercator about lon0, lat0 [deg], x axis rot [deg] from east
    W206_x = W206_y = 0.0;                 // double model coordinates of (lon0, lat0) [m]
    W207 = 0;                              // int drag law of the met forcing: 0 auto (1 for W 200 1/2, 5 for the vortex W 200 3), 1 Garratt, 2 Wu, 3 Smith and Banke, 4 Zijlema et al., 5 Garratt capped at W 213, 6 Zijlema et al. with the floor W 214, 7 wave-dependent (Taylor and Yelland 2001, SEASTATE coupling A 750)
    W208 = 1;                              // int air pressure gradient of the met forcing: 0 off, 1 on
    W209 = 101325.0;                       // double reference air pressure of the inverse barometer [Pa]
    W210 = 1;                              // int inverse barometer on the open edges and relaxation zones (B 520): 0 off, 1 on
    W211 = 0;                              // int Coriolis force (SFLOW, NHFLOW): 0 off, 1 f-plane, 2 f per cell from the frame W 205
    W212 = 0.0;                            // double f-plane Coriolis parameter [1/s], 0: 2 Omega sin(lat0) of W 205
    W213 = 2.5e-3;                         // double cap of the drag coefficient of W 207 5 (saturation, Donelan et al. 2004)
    W214 = 1.5e-3;                         // double floor of the drag coefficient of W 207 6 beyond the peak of Zijlema et al.
    W215 = 2;                              // int vortex model of W 200 3: 1 Holland (1980), 2 GAHM, 3 Holland et al. (2010)
    W216 = 0.9;                            // double vortex: reduction of the gradient wind to 10 m
    W217 = 0.8928;                         // double vortex: 1-min to 10-min wind averaging factor
    W218 = 1;                              // int vortex: inflow angle, 0 none, 1 ADCIRC (10 deg inside Rmax to 25 deg beyond 1.2 Rmax)
    W219 = 1;                              // int vortex: translation, 0 none, 1 scaled by Vg/Vmax (ADCIRC), 2 full
    W220_n = 0;                            // int blend W 200 4: nest layer met-nest.r3m, 0 off, 1 on
    W220_v = 1;                            // int blend W 200 4: vortex layer met-vortex.trk, 0 off, 1 on
    W221_w = 50000.0;                      // double blend: taper width at the edges of the nest [m]
    W221_t = 3600.0;                       // double blend: taper after the first and before the last nest record [s]
    W222 = 1;                              // int blend: basis of the vortex radii, 1 rmw of the track, 2 mean 34 kt radius, 3 metres
    W222_r1 = 3.0;                         // double blend: pure vortex inside r1
    W222_r2 = 6.0;                         // double blend: pure background beyond r2
    W223 = 1;                              // int blend: vortex pressure, 0 as fitted, 1 deficit rescaled to the background on the ring r2
    W224 = 21600.0;                        // double blend: taper of the vortex after the first and before the last track record [s]
    W225 = 1;                              // int blend: taper, 1 cosine, 2 linear (ADCIRC NWS 29/30)
    W226 = 0;                              // int blend: environment, 1 the background minus the vortex on the ring r2 (mean wind, pressure gradient) added to the vortex
    W227 = 0;                              // int blend: nest in time, 0 linear at fixed points, 1 storm-relative (records shifted with the track centre)
    W228 = 3.5e-3;                         // double cap of the drag coefficient of the wave-dependent law W 207 7
    W229 = 1;                              // int floor of the roughness of W 207 7: 0 none (Taylor and Yelland alone), 1 Charnock (0.011 u*^2/g)
    W_fb = 0.0;                            // double density of floating body

    // 6DOF
    X10 = 0;                                            // int turn 6DOF on
    X11_u = X11_v = X11_w = X11_p = X11_q = X11_r = 1;  // int turn on degrees of freedom
    X12 = 1;                                            // int turn force calculation on
    X13 = 0;                                            // int NHFLOW floating body (X 10 1/2): water level in the pierced columns from the surrounding free surface (harmonic extension, 0 off)
    X14 = 1;                                            // int tangential velocity cfd: 1 the normal of the cell below the face, 2 the normal at the face and the reinitialisation of fb without the round-off switches of the upwind direction (a symmetric body forced symmetrically), 11 as 1 with the added mass of the hull on the grid in the coupling of the body instead of the artificial one of X 197 (one Poisson solve per free degree of freedom after the projection of every X 28 th step; one body, N 40 5, X 60 1, X 49 1, no mesh refinement; NHFLOW: X 15 11)
    X15 = 1;                                            // int tangential velocity nhflow (0 no slip, 1 tangential kept outside the body, 2 normal projection outside, 3 as 1 with the forcing inside the body only and the momentum fluxes at body faces from the fluid side, for bodies moving at speed, 4 normal projection outside ramped over the shell of 1, rotation invariant, 5 as 1 with the sharp switch at the hull surface instead of the shell ramp, 6 as 1 with the faces between body and fluid cells as reflective walls moving with the body in the HLL fluxes (mirror state of the fluid side about the body velocity; Cartesian grid, on the curvilinear grid the fluxes of 3), for wave reflection and wave loads, 7 as 6 with the forcing of 3 (inside the body only), for bodies at speed in waves, 8 the hull as a sharp thin body, 10 the body as a solid with cut faces, 11 direct forcing with cell and face fractions of the body, the body in the pressure projection and in the fluxes at its faces, the water level of the columns it covers from the surrounding free surface (as X 13 1) and the added mass of the hull on the grid in the coupling (X 28), for floating bodies)
    X16 = 0;                                            // int porous floating body (NHFLOW)
    X16_n = 0.5;                                        // double porosity of the floating body
    X16_d50 = 0.01;                                     // double characteristic grain / element size of the floating body
    X16_alpha = 1000.0;                                 // double linear (Darcy) resistance coefficient
    X16_beta = 1.1;                                     // double quadratic (Forchheimer) resistance coefficient
    X28 = 1;                                            // int FNPF: the added mass of the floating bodies (unit-mode psi solves, with several bodies the cross terms) every X28 time steps; in between the last one is used (1: every step); NHFLOW X 15 11, CFD X 14 11: the added mass of the hull on the grid (one Poisson solve per free degree of freedom) every X28 time steps
    X30 = 1.0;                                          // double FNPF: tolerance of the psi solves of the body loads (pressure psi_0, added-mass unit modes) as a factor on N 44 (1: as the phi solves)
    X35 = 0;                                            // int FNPF: 1: the psi solves of the body loads start from the linear extrapolation in time of the last two solutions of their kind (psi_0 of the same stage, a unit mode) instead of the last one
    X36 = 0;                                            // int FNPF with mesh refinement (G 1, the zones G 12, not G 7 1): the unit-mode psi solves of the added mass of a body on its own patches only (the patches that reach into its zone, hull box grown by G 12), psi 0 at their edge and on level 0, instead of on all grids: 1 with the calibration (at the first added mass and after a new layout of the patches, every body also on all grids once; the differences of the added mass and of the cross terms are added to the window results), 2 without; the cross added mass from the bodies inside the patches only
    X37 = 0;                                            // int FNPF X 36 1: the calibration also every X 37 added-mass refreshes (0: at the first and after a new layout of the patches only)
    X29_d = X29_a = 0.0;                                // double FNPF with X28 > 1: the added mass again as soon as a body has moved by more than X29_d [m] or turned by more than X29_a [deg] since it was computed (0: off)
    X27 = 0;                                            // int FNPF: a free-surface column with a body node within X27 sigma layers below its free-surface node belongs to the footprint of the body (0: off)
    X17 = 0.5;                                          // double FNPF: relaxation of eta in the free-surface columns next to the footprint of a body, once per stage (0: off)
    X18 = 0.0;                                          // double FNPF: time constant [s] of the running mean of chi at body-fixed points, removed from the psi_0 free-surface data (0: off)
    X47 = -1.0;                                         // double FNPF: weight of the 5-point sawtooth filter (Longuet-Higgins and Cokelet) of eta and Fifsf in the free-surface columns within X47_n columns of the footprint of a body, once per stage (0: off; 1: the filtered value; not given (-1): 1.0 when the top sigma layer at the bodies is more than 2.5 times the finest cell, otherwise off, fnpf_6DOF::sigma_aspect)
    X47_n = 2;                                          // int FNPF: width of the filtered band at the footprint in columns (X 47)
    X19 = 1;                                            // int print out interval 6DOF log files
    X20 = 1;                                            // int number of floating body
    X21 = 1;                                            // int presribe homogeneous density floating body
    X21_d = 900.0;                                      // double presribe homogeneous density floating body
    X22 = 0;                                            // int prescribe mass floating body
    X22_m = 0;                                          // double prescribe mass floating body
    X23 = 0;                                            // int prescribe center of gravity
    X24 = 0;                                            // int prescribe moments of inertia
    X25_Cp = X25_Cq = X25_Cr = 0.0;                     // double damping rotation
    X26_Cu = X26_Cv = X26_Cw = 0.0;                     // double damping translational
    X31 = 4;                                            // int
    X32 = 1;                                            // int
    X33 = 1;                                            // int
    X34 = 0;                                            // int CFD loads (X 60 1): the pressure of the probe point (X 42 cells off the hull) taken to the hull with the pressure gradient of the fluid at the wall: 1 hydrostatic, 2 with the acceleration of the hull over the last time step (free and prescribed motion); 1 is for bodies at rest or in steady motion; 3 as 2 with two probe points (X 42 and twice X 42 cells off the hull, 1 and 2 cells where X 42 is not set, at most 1.25 and 2.5) and a parabola through them with the gradient of the wall, the first point alone where the free surface lies between the two
    X38 = 0;                                            // int type of viscous force calculation CFD
    X39 = 0;                                            // int type of viscous force calculation NHFLOW
    X40 = 3;                                            // int type of force calculation
    X41 = 0.6;                                          // double eps for continuous forcing heaviside
    X42 = 0.0;                                          // double distance for pressure force evaluation (NHFLOW X 15 11: distance of the first of the two pressure samples from the hull in cells, 0: 1 cell)
    X43 = 1.0;                                          // double distance for shear stress evaluation
    X44 = 0.0;                                          // double viscosity in body
    X45 = 0;                                            // int type of lsm convection disc at fb
    X46 = -1;                                           // int direct forcing, tangential mode (X 14 > 0, B 21 1): the share of a face continuous across the surface (forcing_share.h): 1 the 6DOF bodies, 2 the bodies and the solids and the bed (not tested yet); 0 the switch from the normal component outside to all of it inside at the level set 0. Not set: as X 49
    X48 = -1;                                           // int solid forcing level set: 1 copied into the flagged solids (G 505 1), 2 extrapolated into the solids of the direct forcing, 3 as 2 and into the 6DOF bodies (X 10); not set: 3 with 6DOF bodies, else 2
    X49 = -1;                                           // int CFD projection (D 30 1): the share of a face that the direct forcing took to its target velocity is not corrected by the pressure (forcing_share.h), no flow through the body: 1 the 6DOF bodies, 2 the bodies and the solids and the bed (not tested yet); 0 off. Not set: 1 for bodies (X 10) with the one-step scheme N 40 5 and the loads X 60 1, without X 198 and without the subcycled mesh refinement (G 7 1); else 0. With X 49: X 46 1, the loads from probe points off the hull (X 42 1.5, X 34 2) and the stabilised coupling X 197 1 where these are not set
    X50 = 1;                                            // int type of print out format for 6DOF structure
    X60 = 1;                                            // int type of print of force calculation
    X100 = 0;                                           // int delta x,y,z
    X100_x = X100_y = X100_z = 0.0;
    X101 = 0;  // int ini Euler angles
    X101_phi = X101_theta = X101_psi = 0.0;
    X102 = 0;  // int ini linear velocity
    X103 = 0;  // int ini angular velocity
    X103_p = X103_q = X103_r = 0.0;
    X110 = 0;  // int rectangular box floating body
    X111 = 0;  // int degrees of freedom of single bodies (body id, then as X 11), overrides X 11 for that body
    X120 = 0;  // int sphere floating bod
    X120_rad = X120_xc = X120_yc = X120_zc = 0.0;
    X131 = 0;  // int cylinder floating bod
    X131_rad = X131_h = X131_xc = X131_yc = X131_zc = 0.0;
    X132 = 0;  // int cylinder floating bod
    X132_rad = X132_h = X132_xc = X132_yc = X132_zc = 0.0;
    X133 = 0;  // int cylinder floating bod
    X133_rad = X133_h = X133_xc = X133_yc = X133_zc = 0.0;
    X153 = 0;  // int symmetric wedge
    X163 = 0;  // int wedge
    X164 = 0;  // int hexahedron
    X170 = 0;  // int piston wavemaker
    X170_xs = X170_xe = X170_ys = X170_ye = X170_zs = X170_ze = 0.0;
    X171 = 0;  // int flap wavemaker
    X171_xs = X171_xe = X171_ys = X171_ye = X171_zs = X171_z1 = X171_ze = 0.0;
    X172 = 0;  // int double-hinged flap wavemaker
    X172_xs = X172_xe = X172_ys = X172_ye = X172_zs = X172_z1 = X172_z2 = X172_ze = 0.0;
    X180 = 0;                           // int read .stl file for floating body geometry
    X181 = 1.0;                         // double scale .stl geometry
    X181 = 0;                           // int scale .stl geometry on/off
    X181_x = X181_y = X181_z = 1.0;     // double scaling of stl geometry
    X182 = 0;                           // int translation on/off
    X182_dx = X182_dy = X182_dz = 0.0;  // double translation of stl geometry
    X183 = 0;
    X183_x = X183_y = X183_z = X183_phi = X183_theta = X183_psi = 0.0;
    X184 = 1;                                 // int remeshing (X 185 4, 5): close gaps and fill holes, 0 off, 1 harmonic patch, 2 biharmonic patch
    X185 = 4;                                 // int stl refinement: 0 off, 1-3 split triangles longer than X 186 cells (1 DXM, 2 the smallest cell, 3 the cell at the triangle), 4 remeshing towards the cell size that keeps the shape of the STL (flat faces and straight edges are remeshed, curved parts and thin walls keep their triangles, split where too long; the distance to the STL is printed), 5 remeshing that approximates the surface with triangles of the target size (X 185 4 before: chords across curved parts, thin walls are lost)
    X179 = 0.05;                              // double remeshing (X 185 4): largest distance of the remeshed surface from the STL, in fluid cells (curved parts are coarsened only as far as the chords stay within it, walls and details larger than it are kept; halved until a closed body keeps its volume within 1 %); 0 the shape is kept exactly (only flat faces and straight edges are remeshed)
    X186 = 1.0;                               // double refinement factor: target triangle size in fluid cells
    X187 = 30.0;                              // double remeshing (X 185 4, 5): feature angle in degrees
    X189 = 10;                                // int remeshing (X 185 4, 5): number of iterations
    X190 = 2;                                 // int remeshing (X 185 4, 5): cell size, 1 grid metric (anisotropic), 2 geometric mean of dx,dy,dz, 3 smallest spacing
    X188 = 1;                                 // int ray cast algorithm
    X195 = 0;                                 // int deforming bodies (X 195 id type a lambda f t_ramp): undulatory swimming, number of entries; type 1 linear, 2 carangiform, 3 anguilliform envelope (lateral shear of the hull), 11-13 the same on an inextensible midline
    X196 = 1;                                 // int deforming bodies (X 195): recoil correction (no net momentum and angular momentum of the deformation), 0 off, 2 with X 198 also the discrete correction of the grid (the deformation without the rigid-body part of its velocity in the hull region of the grid, each stage)
    X191 = 0;                                 // int external brain of a deforming body (X 191 id port), number of entries: the brain (X 193) asks a process on 127.0.0.1:port at each decision (one line of JSON each way: the senses and its own decision out, the gait targets back)
    X192 = 0;                                 // int brain (X 193): target points (X 192 id t x y z), number of entries; the target linear in t between them
    X193 = 0;                                 // int brain of a deforming body (X 193 id U_des b_max D th_esc), number of entries: once per half tail beat it sets the gait targets (X 199) from the senses: the target (X 192) at the speed U_des [m/s] over the ground (0: the X 195 frequency), with the current estimated from the gait and the track (station holding; in still water a glide, early enough for the coast to stop it at the target, burst and coast; the stride prior and the turn rate of the bias: X 200), with the bias up to b_max (0: 1), a turn away from the walls and solids seen within D [L] by 7 rays from the head (0: no vision), an escape (C-start) when the lateral line (X 194) at the head exceeds th_esc q (0: off), q = rho U_w^2/2 through the water
    X200 = 0;                                 // int deforming body (X 195): its swimming (X 200 id s0 k w), number of entries: for the brain (X 193) the prior of the stride s0 [L per tail beat at full amplitude] (0: 0.5) and the turn rate k of the bias (omega = k b U/L through the water, 0: 1.3; negative when the body turns away from the bias); w the bias along the body (types 11-13): 0 uniform curvature, 1 along the envelope (the tail bends)
    X201 = 0;                                 // int deforming body (X 195): how fast its swimming speed follows the gait, for the brain (X 193) (X 201 id tau_u tau_d), number of entries: the speed of the gait f a L that the brain expects rises to a faster gait with the time tau_u [s] and falls to a slower one with tau_d [s] (0: 0.8 s); a body that keeps its speed for seconds after its frequency drops (the 3D salmon) needs a larger tau_d, or the brain reads the excess speed as a tailwind
    X202 = 0;                                 // int deforming body (X 195): how its swimming speed follows the gait in tail beats, for the brain (X 193) (X 202 id n_u n_d), number of entries: the speed of the gait f a L that the brain expects rises to a faster gait with n_u tail beats and falls to a slower one with n_d tail beats (the time n/f at the frequency f of the gait: slow at a slow gait; the 2D swimmer 0.8 and 0.65, validation 23); replaces the times of X 201; the brain then also models the start: the body at rest over the ground at t = 0, its speed from rest over the ramp of the gait, so that the first interval reads the current (validation 25)
    X203 = 0;                                 // int deforming body (X 195): how well the brain (X 193) knows its stride (X 203 id sd), number of entries: the spread of the stride about the prior s0 of X 200 (sd s0, default 0.3 s0) and of its drift; a small sd (0.05) holds the stride the body has (measured: the 2D swimmer 0.52 L per beat at 0.3-0.7 Hz, validation 23), so that at a single gait the filter does not trade the stride for the current (validation 24)
    X204 = 0;                                 // int deforming body (X 195): its coasting time, for the brain (X 193) (X 204 id tau_c), number of entries: the prior of the time [s] with which the speed of the body decays when its tail is still (default 2 s; the brain learns it from its glides); with X 202 the water that passed the body at rest at the start decays with it (the 2D swimmer about 11 s, the 3D salmon at L/80 at least 9 s, validations 13, 26)
    X208 = 0;                                 // int deforming body (X 195) with a lateral line (X 194): the speed through the water that the head probes (s/L < 0.1) give the brain (X 193) (X 208 id kappa), number of entries: the probes read kappa times the speed of the body through the water along its axis (default 1: the 2D swimmer, 0.98-1.03, validation 29); 0: the brain does not use them
    X209 = 0;                                 // int deforming body (X 195): the drag law of its glide, for the brain (X 193) (X 209 id C_d), number of entries: with the tail still the speed decays as dU/dt = -C_d U|U|/L (the prior of the drag coefficient, learnt from the glides; the 2D swimmer 0.46, validation 30), the coasting distance of the brain is that to rest with the drag turning linear below its slowest swimming speed, and X 204 is then only the decay of the water that passed the body at the start; 0 (default): the exponential glide with the coasting time of X 204
    X194 = 0;                                 // int lateral line of a 6DOF body (X 194 id n d), number of entries: probes d [m] (0: one cell) outside the hull on both sides of n stations along the body axis, pressure and velocity relative to the hull, CFD
    X199 = 0;                                 // int deforming bodies (X 195): gait control (X 199 id t f a b t_s), number of entries: from time t the targets frequency f [Hz], amplitude factor a, curvature bias b (curvature times L, > 0 tail towards the lateral axis), settling time t_s [s] (0: half a tail beat)
    X198 = 0;                                 // int CFD: fluid-momentum coupling of the bodies (X 198 1 c): the rigid-body motion fitted to the predicted velocity in the hull region gives the loads, no added-mass stabilisation (X 197) needed; neutrally buoyant or heavier bodies; c relaxation of the fluid momentum (default 1); X 198 2 c: with the SSP Runge-Kutta stages (CFD mesh refinement) the bodies are fitted again to the projected velocity after each projection, the hulls forced and projected again (one more pressure solve per stage)
    X198_c = 1.0;                             // double CFD: X 198 relaxation factor
    X197 = 0.0;                               // double CFD: stabilised body coupling (M + A) a = F + A a_prev, A = X197 times (the added mass of the equivalent ellipsoid of the hull, 2D elliptic cylinder, + the fluid inside the hull); 0: off (mesh refinement G 7: 0.5 times the displaced fluid); neutrally buoyant slender bodies (X 195 fish): about 8-32, larger on finer grids (too small: the loads oscillate and grow)
    X205 = 1;                                 // type of ramp up function
    X206 = 0;                                 // int ramp up velocity
    X206_ts = 0.0;                            // double ramp start
    X206_ts = 0.0;                            // double ramp start
    X207 = 0;                                 // int ramp up draft
    X207_ts = 0.0;                            // double ramp start
    X207_ts = 0.0;                            // double ramp start
    X210 = 0;                                 // int give fixed linear velocity
    X210_u = 0.0;                             // double fixed u vel
    X210_v = 0.0;                             // double fixed v vel
    X210_w = 0.0;                             // double fixed w vel
    X211 = 0;                                 // int give fixed angular velocity
    X240 = 0;                                 // int read 6DOF motion file
    X241 = 0.0;                               // double delta t for motion file
    X242_x = 0.0;                             // double delta x for motion file
    X242_y = 0.0;                             // double delta x for motion file
    X242_z = 0.0;                             // double delta x for motion file
    X243 = 0.0;                               // double delta CoG for motion file
    X310 = 0;                                 // int mooring model
    X311 = 0;                                 // int number of simple taut mooring lines
    X312 = 0;                                 // int number of springs
    X313 = 0;                                 // int initial rotation of mooring end points with 6DOF body
    X314 = 0;                                 // int breaking mooring lines due to tension
    X315 = 0;                                 // int breaking mooring lines due to time
    X320 = 0;                                 // int net model
    X321 = 0;                                 // int number of nets
    X323_m = X323_d = X323_l = 0.0;           // double dynamic net sinker properties
    X325_dt = 0.001;                          // double dynamic net time step
    X324 = 0;                                 // int number of nets
    X326 = 1;                                 // int dynamic nets: 1 the stiffness of a bar that of the twines it stands for (the tensions meet the bars' lengths, a folded screen's solidity held at 0.45, the sub-step below the explicit drag limit), 0 that of one twine
    X328 = 1;                                 // int dynamic nets: the lift coefficients of the screen model, 1 those of Martin, Kamath and Bihs (2020) (b2 1.22905, b4 0.11155, b6 0), 0 the earlier set (b2 1.45, b4 0.05369, b6 0.000367)
    X327 = 1;                                 // int dynamic nets: the force on the fluid, 1 the reaction of the knots' drag spread over the net's meshes as a sheet, 2 the same at the knots (patch 0050), 0 a screen model on the net's triangles
    X330 = 0;                                 // int impermeable membranes, geometry in membrane.dat
    X340 = 0;                                 // int the forces of a school of fish on the water, from fish_forces.dat
    X350 = 0;                                 // int ship module, parameters in ship.dat
    X325_relX = X325_relY = X325_relZ = 0.0;  // double dynamic net relaxation factors: linear damping -rel*xdot [N s/m] of every knot (0: off; was 0.01, which damped light nets in waves)
    X400 = 0;                                 // sflow external pressure term
    X401_p0 = 0.0;                            // sflow external pressure term p0
    X401_cl = 2.0;                            // sflow external pressure term cl
    X401_cb = 16.0;                           // sflow external pressure term cb
    X401_a = 16.0;                            // sflow external pressure term a
    X410 = 0;                                 // int etaval for draft
    X411 = 0;                                 // int STL draft (X 400 10) extended outside the hull outline over the smoothing width X 41: no pressure jump at the hull side
    X402 = 1;                                 // int sflow pressure patch (X 10 3): 1 well-balanced, the pressure head is part of the HLL hydrostatic flux; 0 cell-centred source (before)
    X500 = 0;                                 // int PTO: 0 off, 1 explicit, 2 linearly implicit coupling
    X501 = 0;                                 // int PTO joint attachment point given
    X501_ax = X501_ay = 0.0;                  // double PTO joint axis
    X501_az = 1.0;
    X501_xa = X501_ya = X501_za = 0.0;  // double PTO joint attachment point, default CoG
    X502 = 0;                           // int PTO linear damper
    X502_B = 0.0;                       // double damping coefficient [N s/m]
    X503 = 0;                           // int PTO spring-damper
    X503_K = X503_B = 0.0;              // double stiffness [N/m], damping [N s/m]
    X504 = 0;                           // int PTO end-stops
    X504_qmin = -1.0e20;                // double lower stroke limit [m]
    X504_qmax = 1.0e20;                 // double upper stroke limit [m]
    X504_K = X504_C = 0.0;              // double end-stop stiffness [N/m], damping [N s/m]
    X505 = 0;                           // int PTO generator limits
    X505_Fmax = X505_Pmax = 0.0;        // double force [N] and power [W] limit, 0: none
    X506 = 0;                           // int PTO tuned passive damping (pto_hydro.dat)
    X506_T = 0.0;                       // double period [s], 0: wave input period (B 93)
    X506_C = 0.0;                       // double hydrostatic stiffness along the joint [N/m]
    X507 = 0;                           // int PTO latching
    X507_t = 0.0;                       // double latching time [s]
    X507_K = X507_C = 0.0;              // double latch stiffness [N/m], damping [N s/m]
    X508 = 0;                           // int PTO declutching
    X508_t = 0.0;                       // double declutching time [s]
    X510 = 0;                           // int PTO drive-train losses
    X510_B = X510_Fc = 0.0;             // double loss damping [N s/m], loss Coulomb friction [N]
    X510_veps = 0.0;                    // double regularisation velocity of the loss friction [m/s], <= 0: 1e-3

    // Developer
    Y1 = 0;  // int turn on/off experimental screen force model
    Y2 = 0;  // int turn external moments on/off
    Y3 = 0;
    Y4 = 0;
    Y40 = 3;
    Y60 = 1;  // int require
    Y71 = 0;  // int turn on/off solid gcparax
    Y72 = 0;  // int turn on/off solid gcparax
    Y73 = 0;  // int turn on/off solid gcparax
    Y74 = 0;  // int turn on/off solid gcparax

    // FSI
    Z10 = 0;                                                          // int turn FSI on
    Z11 = 0;                                                          // int number of FSI beams (counted in read_control)
    Z12_ckx = Z12_cky = Z12_ckz = Z12_cdx = Z12_cdy = Z12_cdz = 0.0;  // double fsi beam structural damping coefficients
    Z20 = 0;                                                          // int flexible rod trees (soft corals, vegetation), 1: unresolved coupling, input rodtree.dat
    Z21 = 0.0;                                                        // double rod-tree VTP print interval [s], 0: off
    Z30 = 0;                                                          // int FEM solid structures (elastic, plastic, concrete damage, collapse), 1: coupling with CFD or NHFLOW, input fem.dat
    Z31 = 0.0;                                                        // double FEM VTU print interval [s], 0: off
    Z40 = 0;                                                          // int REEF3D::CORAL structural solver, 1: run the CORAL model of coral.txt with the fluid solver (CFD, NHFLOW, FNPF)

    // values of keys that also set their switch (read only with it): defined for the broadcast of
    // the control parameters to the other ranks (controlfill_send)
    A251_val = 0.0;
    G501 = 0;  // (set by control::parse after the broadcast)
    B110_zs = B110_ze = 0.0;
    F68_x = F68_y = F68_z = 0.0;
    P43_xs = P43_xe = P43_ys = P43_ye = 0.0;
    P46_is = P46_ie = 0;
    P47_ts = P47_te = 0;
    P101_xm = P101_ym = P101_zs = P101_ze = P101_r1 = P101_r2 = 0.0;
    S29_ts = S29_te = S29_dts = S29_dte = 0.0;
    X23_x = X23_y = X23_z = 0.0;
    X24_Ix = X24_Iy = X24_Iz = 0.0;
    X141 = X142 = X143 = 0;
    X153_xs = X153_xe = X153_ys = X153_ye = X153_zs = X153_ze = 0.0;
    X206_te = X207_te = 0.0;
    X211_p = X211_q = X211_r = 0.0;
}
