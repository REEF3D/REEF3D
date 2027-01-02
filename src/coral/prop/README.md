# CORAL: prop/

Propellers in potential flow: geometry, a panel method in steady and in unsteady inflow, the wake field of a ship, and the
propeller as a load on a body. Its surfaces, and permeable ones around it, go to the sound kernel (`acoustic/`) through `io/coral_sound`.

**State:** for thrust and power there is `performance` (off by default). It makes heavy load much better on five known propellers, but **a blind test with 21 propellers of the Wageningen B-series failed (KT +13.7 %)**. Two errors of my blade files were found afterwards: the shape of the tail, and no thickness of the edges.
With both repaired (sections of the models from Kuiper 1992) KT is still 14 % too high on average, up to 24 %, power 11 % too low; with `trip 0 lift_loss` +10 % (up to 20 %) and -3.6 %. Most of the rest is probably lift that the small models of the tests lost (Re 1.2 to 4.6e5); not proven. Good for differences between similar propellers, not for the power of a new design to a few per cent: section Open water for thrust and power.
`lift_loss` is the lift that the boundary layers take away; with it five modern propellers become worse (KT 6.2 % off for 3.5 %).
Without it open water is compared with experiments of four propellers: around the design point KQ is within 10 %, KT of E779A within 5 %, of the three others at one of eight points within 5 %, else 5 to 12 % too low.
A sheet cavity is either given (a file) or computed from the pressure. The computed one is compared with experiments without tuning (sections Computed cavity and Three other propellers): **it gives trends, not
levels.** On sections its length is right within 16 %, mostly 10. On propellers in uniform inflow its area is 1.6 to 6.6 times the measured one (mostly 2 to 3), in a wake 0.7 to 1.6 times: where a sheet begins on a smooth blade
is not in the method. The pressures on the walls of the tunnel of E779A are consistent with the measured ones at the first harmonic of the blade rate and, without strong cavitation, at the second, not at the third and fourth;
those above PPTC are within 3 dB at six of nine points at the first, up to 11 dB off at the others.
Of the unsteady flow without cavities the pressures above PPTC with an inclined shaft are compared with an experiment (the largest within 0.7 dB, others up to 5 dB too high), the unsteady forces only with exact
two-dimensional solutions and with themselves. **No tone is compared with a measured sound under water.** The permeable surface and the given cavity are checks of the method against itself.

## Content

* `coral_prop_geometry.h/.cpp`, `prop_geometry`: the file of a propeller (format in the header), its sections, the grids of a blade
  and of the hub.
* `coral_prop_bem.h/.cpp`, `prop_bem`: Morino's method for the perturbation potential on one blade, its share of the hub and its wake,
  the others by symmetry (steady) or as unknowns of their own (unsteady).
* `coral_prop_flow.h/.cpp`, `propeller`: the wake's shape, friction, forces, `steady` and `start`/`step`; restart.
* `coral_prop_viscous.cpp`, also `propeller`: what a real fluid changes in thrust and torque, for `performance`: the vortex at the nose, the friction by the layers, how fast the water of the wake becomes.
* `coral_prop_section.h/.cpp`, `prop_section_flow`: a section in two dimensions with its boundary layers, both solved together (the method of XFOIL, written anew, its constants), for `lift_loss`.
* `coral_prop_inflow.h/.cpp`, `prop_inflow`: a wake field from a file (format in the header), continued ahead and behind free of divergence.
* `coral_prop_effective.h/.cpp`, `prop_effective`: how a sheared wake is drawn together by the propeller: vorticity over radius stays on a stream surface (Huang & Groves 1980), mean over the circles; for `hull_propeller`.
* `coral_prop_permeable.h/.cpp`, `prop_permeable`: pressure and velocity of the same flow on a closed cylinder around the propeller.
* `coral_prop_cavity.h/.cpp`, `prop_cavity`: the file of a given sheet cavity (format in the header); `prop_sheet`: its sources and volumes on
  the grid of a blade.
* `coral_prop_vapour.h/.cpp`, `prop_vapour`: a sheet cavity on either side of the blades that follows from the pressure, solved together with the flow.
* `coral_prop_turbulence.h/.cpp`, `prop_turbulence`: synthetic turbulence, frozen waves without divergence (method in the header).
* `coral_prop_boundary.h/.cpp`, `boundary_layer`: the layer on one side of a section up to its trailing edge, laminar (Thwaites) and turbulent (Head), for the sound of the edges, for `smooth` and for `performance` (method in the header).
* `coral_prop_load.h/.cpp`, `prop_load`: on a body or at rest; steps of a fixed angle whatever the time step of the run. `outside`: more water that comes to it, from a rudder
  (`io/coral_slipstream`, keyword `slipstream`; numbers in `io/README.md`) or from the ship (`io/coral_hull_propeller`, keyword `hull_propeller`; likewise). Its revolutions are fixed in a run; `self_propulsion` finds them before it starts (`io/coral_self_propulsion`).

## Use

    rho 1025
    body ship ...
    propeller P body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt thrust_deduction 0.18
    acoustics c0 1500 surface
    acoustic_observer H1 0 0 -100
    acoustic_observer H2 0 50 -20 moving ship
    acoustic_arc A 2.1 0 -3.9 radius 100 plane yz moving ship                # optional: directivity, 36 points on a circle (those above the surface left out)
    acoustic_permeable S propeller P                                         # optional: radius 1.4, x/R -2.3 to 1, 4 caps
    acoustic_broadband P turbulence 0.45 0.79                                # optional: rms velocity m/s, length m of the turbulence: yours
    acoustic_broadband P trailing_edge                                       # optional: the edges below their boundary layers; 'trip 0.05': turbulent from there on
    acoustic_broadband P cavitation                                          # optional, with a cavity: EMPIRICAL level of sheet cavitation
    acoustic_broadband P tip_vortex inception 5.2                            # optional: EMPIRICAL hump of the vortex from the tip, not confirmed; sigma_n at which it begins

    propeller Q body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt cavity cavity.txt     # with a given cavity
    propeller C body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt cavitation 139000     # computed; Pa at the hub: 101325 + rho g 3.9 - 1700

    propeller W body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 speed 8 wake_field wake.txt in_waves hull_length 120     # in CORAL's waves (numbers: io/README.md)

    propeller H body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 speed 8 wake_field wake.txt in_waves hull_waves own.txt     # and in those that the ship makes herself: a table of 'seakeeping ... hull_waves'

    propeller T body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt steps 360 panels 28 20 8 wake_length 1 6 turbulence 0.45 0.79     # shaken by turbulence: rms m/s, length m

    propeller_open_water E file e779a.txt rps 11.79 nu 1.11e-6 J 0.3 1.1 9       # KT, KQ, efficiency
    propeller_open_water E file e779a.txt rps 11.79 nu 1.11e-6 J 0.3 1.1 9 performance       # for thrust and power: also N, N m, W. A model propeller
    propeller_open_water F file ship.txt speed 9 thrust 1.2e6 performance trip 0 roughness 30e-6     # a ship's propeller: the revolutions and the power for that thrust
    propeller_open_water B file b_series.txt rps 10 nu 1e-6 J 0.3 0.9 7 performance trip 0 lift_loss # and the lift that the boundary layers take away

All keywords: `io/coral_input_prop.h`. A geometry to start from: `Regression/unit/coral_prop_e779a.txt`.

A cavity file (angles of the blade from the top in degrees, length over the chord, volume of one blade's cavity over D^3):

    angles     -40    -30    -20    -10    0      10     20     30     40
    section 0.7
      length    0     0.05   0.1    0.17   0.2    0.17   0.1    0.05   0
    section 1.0
      length    0     0.1    0.2    0.35   0.4    0.35   0.2    0.1    0
    volume      0     2e-6   2e-5   7e-5   1e-4   7e-5   2e-5   2e-6   0      # or a line 'thickness' (over D) in every section

## Method, and why

* **Panels of four triangles** around a point on the true surface. Flat panels leave gaps on twisted blades: E779A at J 0.88 then
  gives KT 0.124 with 18 panels along the chord and 0.078 with 28, instead of 0.157.
* **Panel points in the middle of the angles** (cosine spacing), not at the mean of the corners: with those the lift of a wing is too
  large by 1/n.
* **Exact integrals at every distance.** A far-field formula for the panels let the circulation drift with their number.
* **Kutta condition: equal pressures** at the trailing edge (Newton), but Morino's condition (jump of the potential) outside
  0.95 of the radius (`tip`), where equal pressures have no solution on fine grids.
* **`kutta_edge`: equal pressures at the edge itself** (off by default). Without it they are equal at the centres of the last panels, a little ahead of the edge. Near a wedge the difference of the pressures of a flow that
  leaves the edge smoothly follows a known power of the distance, so two panels on each side tell whether there is flow around the edge (`prop_bem::trailing_edge_law`; no constants to choose, the angle of the edge is taken from the panels).
  Both conditions go to the same value with many panels (within 0.4 % in KT with 112 along the chord), this one faster. Validation 17, KT of seven propellers, mean size of the error from too few panels along the chord:

  | panels along the chord | 20 | 28 | 40 | 56 |
  |---|---|---|---|---|
  | at the centres of the last panels | 2.8 % | 1.5 % | 0.7 % | 0.4 % |
  | `kutta_edge` | 2.1 % | 1.0 % | 0.4 % | 0.2 % |

  So it takes away a third with 28 panels and half with 40 or more, less than the target (half with 28: failed). KP505 gains next to nothing (-2.0 to -1.8 %): its error with few panels is not at the edge. In a wake the amplitude at the blade rate is off by 6.2 for 7.5 %.
  Sections with known circulation, 20 panels per side: -1.3 for -2.5 %, -1.9 for -2.8 % (edge of 25 degrees), -1.6 for -4.3 % (camber alone). It costs no time. Not with `cavitation`, whose solution has its own condition there (an error says so).
  It makes the result nearer to that of many panels, not nearer to a measurement: KT rises, which helps KP505 and PPTC and not the propellers that are too high.
* **First row of the wake in parts** that grow from half a panel, with a strength linear in time. With one row of a mean strength
  the error went with dt^0.65.
* **The trailing edge is made sharp** (`sharp 0.95` in the file): potential flow cannot leave a round one.
* **Wake:** helices, the pitch per radius from the velocities in the wake (up to 6 repetitions at the start, then kept). No roll-up, contraction only with `performance`. A repetition takes 0.7 of the difference; **at high load that diverged** (PPTC, shaft at 12 degrees, J 0.6), or ended at a wrong wake without a message (at 6 degrees KT 1.20 instead
  of 0.58). Where the wake leaps by more than 2 nD the search now begins again with half the step; the result does not depend on the wake it starts from (11 cases within 0.6 %, most within 0.1 %).
  Where it converged before nothing changes, to the last digit.
* **Wake field free of divergence.** Measured in one plane and used for every x, a wake field has a net flow into or out of any closed
  surface, and the blades get sources with a sum that is not zero. Behind and ahead of the plane the field is therefore
  ux = ux0 - g div, u_r and u_t = g' times those of the plane, with g = L tanh(x/L) and div their divergence in the plane. All measured
  values stay as they are in the plane; making the field in the plane free of divergence would take the measured flow towards the shaft away.
  L (`wake_continuity`, 2 radii) is a choice: from 0.5 to 100 it changes the sound by 0.3 %.
* **Sources from the flow through each panel** (2 x 2 points), not the velocity at its centre: the sum over the closed surface is then zero.
* **Permeable surface:** Bernoulli's full pressure with dphi/dt from the strengths of the panels, not from differences at a point, where
  phi jumps when a sheet of the wake passes. The wake's vortices have a core (Lamb-Oseen, `core` 0.1 R) on it. The downstream end is the
  mean of `caps` ends over one wave length of the blade rate in the wake. Never add its sound to that of the blades.
* **Given cavity: sources on the blade** (transpiration), q = dh/dt + div(h V). The blade stays the surface, so no grid moves. By the
  flow through the edges of the panels: the sum of q dS is dV/dt to the last digit, and the sound needs one derivative in time instead of two.
* **V is the velocity along the blade without what the cavity itself induces there** (first order in h). With it, the repetition of a step grows
  without bound on narrow strips; without it a step needs 3 repetitions for 1e-10.
* **Force with a cavity: the pressures on the blade are not enough.** The water that leaves the blade takes its momentum with it, so the force on the
  propeller is - int (p n + rho u q) dS + d/dt int rho h u dS, u in axes that do not turn. With the pressures alone the change of the thrust is 3 to
  40 times too large (table below).
* **The same term is a dipole in the sound of a cavity as a point.** A volume V(t) alone (the usual monopole) misses it.
* **Over the angle, squares of cubic splines** through the square roots of the data: never negative, 0 between two zeros, no kink where the cavity
  begins or ends (a kink in the volume is a peak in the sound).
* **It grows over the first revolution**, so the start is no blow; sound is evaluated after it. For a computed one the pressure of vapour rises to its value in that time, and none begins in the first
  twentieth of it: the wetted solution starts with a blow of its own (shaft at 12 degrees, 240 steps: suction 26 in the first step, 7 half a revolution later, in rho (nD)^2/2).
* **The circulations are part of the test that ends Newton's method**, with a cavity or without. Without them it stopped after one step where no blade had a cavity, and the error grew from step to step
  (shaft at 12 degrees, 240 steps: until there was no solution). Now a run with a pressure too high for cavities is the wetted one to 1e-9.
* **Computed cavity: p = pv on its surface, and where it ends its thickness is 0.** Unknown are the sources on the cells, the ends and the jumps in the wake, of all strips and
  blades together (Newton). The last cell is a cavity in part, so the length is no number of cells.
* **The surface of the cavity is not a surface of the solution, the blade is.** The speed on the blade is that on the cavity times a factor, from the slope and the curvature of the cavity and the curvature of
  the blade (a series, in `coral_prop_vapour.h`). With p = pv on the blade itself, as here until 2026-12-29, a sheet on a section is 15 to 57 % too long; now -1 to +16 %. Without the curvature of the cavity: 3 to 27 %.
* **On the back or on the face, per strip on one side at a time:** on that with the lower pressure. Sheets on both at the same place are not computed.
* **A sheet leaves the blade along it.** In a small first cell at the nose there is a second solution, a jet across the flow with 13 times its speed, and the momentum of that jet was a false thrust (PPTC, KT 0.29 for 0.16). Slopes of
  sound sheets are up to 0.95, of the false ones 1.5 to 14: above 1 the sheet begins one cell later.
* **The step in which a cavity leaves the trailing edge** keeps the linear condition there (the jump of phi in the wake is that on the blade). Equal pressures are a quadratic equation for the circulation, and with the blow
  of the collapse it has no real solution on the strip beside the cavity (E779A in the mirrored wake, sigma0 3.5: KT 0.10 for 0.16, then wild steps).
* **A step without a solution** begins again with the condition on the blade, and goes from there to the surface in four parts. The last part with a solution stays, and the step is counted (`_cavity_unsolved`).
* **p = pv as a speed forwards.** The pressure alone knows only the square of the speed: the solution then can jump to a flow backwards under the cavity.
* **dphi/dt of the cavity's own sources with two levels in time, not three.** When a cavity collapses its sources end in one step. Three levels answer in the next step with a third of
  that blow as suction, new cavities open, and with 180 steps per revolution the run diverged. With two levels it does not; the volume is first order in time as well.
* **Two cavities per strip, one behind the other.** On a blade that leaves the wake the sheet becomes thin in the middle first. With one cavity the thickness there fell below 0 (and the largest
  cavities had no solution); now the sheet divides, and the rear part leaves with the flow.
* **A cavity that reaches the trailing edge is open:** what it holds leaves with the flow (its rate is known), and is not followed into the wake.
* **The end of a cavity can lie at the edge of a cell**, where the equation for it has a kink. Newton's method then went to and fro over the edge (in uniform inflow about one step
  in 3000); an end that has crossed an edge nine times in a step is now bisected.
* **No cavity on strips whose centre is outside of 0.98 R:** there the flow is that of the tip vortex, which a sheet does not describe.
* **Friction:** drag of the sections by the line of ITTC 1978, in the forces only. No viscous loss of lift.
* **`performance`, three parts, none fitted to a propeller** (numbers: Open water for thrust and power). Off by default: then every byte of a run is as before.
  * *The wake becomes narrower.* The blades give n Z circulation of work to each kg of water that passes a strip; far behind it is in its speed, u (V + u/2), half of u at the blades. As much water between two lines of the
    wake as at the blade. Then what the water gains in momentum is the thrust within 1 to 3 %, with a wake of constant radius it was 4 to 27 % more (test, thrust loadings 0.13 to 1.72).
  * *A vortex at the nose.* The water turns around the nose with the speed ua/root(x) and pulls it forwards with pi rho ua^2 per length. A laminar layer on a parabola leaves it from the angle ua root(2/rho)/Un = 1.1556 on
    (computed here: 1.156 with steps of 0.001 to 0.0005). What is beyond is lost ahead and acts normal to the blade (Polhamus' suction analogy). No other number is in it. ua is taken from the potential at the nose; against the
    pressures along the chord it is right within 4 to 11 % with 90 panels. **With few panels the pressures have less of the suction than the nose has** (sections 1.5 % thick, 30 panels: 0.6 of it), and this part then takes away
    what was not there: E779A and KP505 at J 0.4, 28 instead of 80 panels: KQ 1.4 and 1.7 % too high.
  * *Friction by the layers* of each strip (Squire and Young from 0.97 of the chord on): laminar at first, or with `trip 0` turbulent from the nose on, as on a ship; `roughness`: not below ITTC 1978 for rough blades.
  * *Left out: the lift that the layers take away*, unless `lift_loss` is given. Their displacement as sources on the blades is no way to it: a NACA 0012 at 4 degrees, Re 6e6, lost 2 % of its lift, measured are about 10 %.
* **`lift_loss`, with `performance trip <x/c>`:** every strip gets a section in two dimensions (`prop_section_flow`, 120 panels) with its offsets and a camber that puts its circulation where the strip has it between the
  other blades. The angle at which this section has the strip's lift *with* its layers, less the angle without them, is lost. The water at the panels is turned by it, as by a change of the camber (x^3 along the chord), and the
  force of the pressures turned back, so that no drag comes from it. Repeated until the angles change by less than 1e-4 rad.
  * *Turned about the span at every station of the chord.* One axis per strip, from the leading edge, took only 0.67 to 0.83 of what blades turned by the same angle lose: a wide blade goes far around the shaft. Now 0.95 to 0.99 (DTMB 4119).
  * *Only with a trip*, from 0.05 of the chord on. Laminar layers that separate on the face gave strips more lift, against all measurements; the word alone is an error.
  * *In time* the angles stay as at the start. **The sound** takes the pressures as they are, not turned back.
  * *A strip without a solution* takes the angle of its neighbour (1.1 % of the strips in the runs below, heavy load near the root).
  * *Where the offsets end in a small hook* (the rounded edge of the measured E779A) a strip can gain lift, 0.26 degrees: the flow without layers feels the hook, the layers do not.

## Accuracy

### Wings and sections (exact or lifting-surface theory)

| case | result |
|---|---|
| Karman-Trefftz airfoil, 20 / 40 panels per side | lift -2.1 % / -0.4 %, mean error of cp 0.007 |
| square wing 1 % thick, lift slope 1.4602 | 1.4561 / 1.4586 with 10 / 18 strips (circulation) |
| square wing 4 % thick, 12 strips, 12 / 24 / 48 / 80 panels | circulation 1.460, 1.475, 1.481, 1.483; pressures 1.609, 1.532, 1.489, 1.479 |
| sudden start (Wagner), after half a chord | within 0.0073 of the steady lift, 0.0025 for a section 0.5 % thick |
| sinusoidal gust (Sears), k 0.5 / 1 / 2 | error 0.010 / 0.004 / 0.008 |

The lift by the pressures needs more panels along the chord than the circulation: +10 % with 12, +4 % with 24, +0.5 % with 48.

**Sections with boundary layers** (`prop_section_flow`, for `lift_loss`; validation 14 and 14b, unit test `coral_prop_section_test`):

| against | result |
|---|---|
| XFOIL 6.90, its own polars, E387, Re 1e5, 0 to 6 degrees | cl within 0.037, cd within 7 %, transition within 0.007 of the chord |
| NACA 0012, Re 6e6, turbulent (Ladson) | lift slope +2.1 % (without layers +11 %), cl at 10 degrees +3.0 %, cd +0.5 to +2.9 % |
| Clark Y, E387, S7075, MA409, Re 2e5 to 4e5 (UIUC), nine runs | **the loss of lift is 0.27 to 0.59 of the measured one**; cl 0.04 to 0.21 too high; cd -0.5 % on average, up to +19 % |
| Clark Y tripped at 2 and 5 %, S7075 at 58 %, Re 2e5 to 4e5 (UIUC) | **loss 0.58 to 0.67 (Clark Y), 0.43 to 0.46 (S7075) of the measured one**; cd -8 to +6 % |
| 200 for 120 panels | cl 0.009, cd 3.5 % at most; of 184 angles none without a solution |

So at Re 6e6 (one section only) the lift is right within 3 %, at the Re of models the loss is too small. This is the method, not an error in the code: XFOIL gives the same.

### E779A in open water (INSEAN, 11.79 rps, polynomials of the report), default panels 28 x 14

| J | KT | experiment | | 10 KQ | experiment | |
|---|---|---|---|---|---|---|
| 0.4 | 0.3464 | 0.3848 | -10 % | 0.548 | 0.640 | -14 % |
| 0.5 | 0.3112 | 0.3382 | -8 % | 0.514 | 0.572 | -10 % |
| 0.6 | 0.2736 | 0.2911 | -6 % | 0.473 | 0.504 | -6 % |
| 0.7 | 0.2335 | 0.2437 | -4 % | 0.425 | 0.435 | -2 % |
| 0.8 | 0.1909 | 0.1957 | -2 % | 0.370 | 0.364 | +2 % |
| 0.9 | 0.1461 | 0.1466 | 0 % | 0.307 | 0.290 | +6 % |
| 1.0 | 0.0989 | 0.0956 | +3 % | 0.234 | 0.212 | +10 % |

**KT is within 5 % from J 0.7 to 1.0, not below.** More panels do not change that (next table). At low J the leading-edge vortex and
the contraction of the wake are missing: with `performance`, which has them, KT is within 2.4 % and KQ within 3.7 % from J 0.4 to 0.9. The measured KT itself moves from 0.154 to 0.165 at
J 0.87 with the Reynolds number.

| panels along the chord x span | 16x14 | 24x14 | 36x14 | 54x14 | 80x14 | 28x10 | 28x20 | 28x28 |
|---|---|---|---|---|---|---|---|---|
| KT, J 0.88 (experiment 0.1566) | 0.1489 | 0.1537 | 0.1567 | 0.1584 | 0.1594 | 0.1572 | 0.1542 | 0.1537 |
| KT, J 0.6 (0.2911) | 0.2701 | 0.2728 | 0.2741 | 0.2749 | 0.2755 | | | |

At J 0.88, default 0.1552 / 10 KQ 0.3200: hub panels 5 to 14 +-0.2 %; near wake 1.5 to 6 revolutions 0.1 %; far wake 12 instead of 6 -0.1 %,
none +0.5 %; `tip` 0.9 / 0.97 -0.3 / -0.2 %; Morino's condition everywhere +1.5 %; no friction 0.1609 / 0.2840; **a wake with the
pitch of the inflow, not aligned: -4 %, at J 0.4 -21 %.**

### Three other propellers: PPTC VP1304, KP505, Princess Royal

Measurements of SVA Potsdam (workshops smp'11 and smp'15), NMRI/SRI and KRISO, and of a round robin of five tunnels. Nothing was adjusted. The geometries are fits to the published CAD files
(rms 0.08 to 0.09 mm; PPTC half the points within 0.12, a tenth more than 0.80 mm off, on a diameter of 250 mm). All cases with their targets, which were written down before the first run:
`fnpf-coral/acoustics/checks/14_*` (`sh 14_run.sh`, results in `14_results.txt`).

**Open water**, 28 x 14 panels, difference from the measurement:

| | J 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 1.0 | 1.2 | 1.4 | 1.5 |
|---|---|---|---|---|---|---|---|---|---|
| PPTC, hub of the test, KT (10 KQ) | | | -9 % (-11) | | -7 % (-6) | **-6 % (-2)** | **-5 % (+2)** | **-6 % (+3)** | -5 % (+4) |
| KP505, KT (10 KQ) | -8 % (-10) | -7 % (-7) | **-7 % (-5)** | **-8 % (-3)** | **-12 % (-4)** | | | | |
| Princess Royal, KT (10 KQ) | **-5 % (-4)** | **-2 % (+1)** | | | | | | | |

* Bold: around the design point, target 5 % for KT, 10 % for KQ. **KQ is within it at all eight points, KT at one** (Princess Royal at J 0.5): PPTC is 5.1 to 6.1 % low, KP505 6.7 to 12.4 %, Princess Royal at J 0.4 5.4 %.
* **PPTC, corrected on 2027-01-01.** Two things were wrong here before, and they hid each other. The measured curve was that of the blades *and* the hub (page 2.11 of SVA report 3752); the computed thrust is that of the blades, page 2.13.
  And the hub behind the blades was a cylinder of 0.3 D; in the test a cone goes down to the shaft of 0.16 D. The table had -7, -4, -1, +3, +10, +24 % at J 0.6 to 1.5. With the right curve and the cylinder it is -8.0, -5.4, -3.5, -1.5,
  +0.7, +6.3 %. The cylinder adds 0.007 to 0.014 to KT. The other PPTC cases below still have it, unless they say otherwise.
* **KP505 has too little thrust: four parts, not one error** (found on 2027-01-01, `fnpf-coral/acoustics/validation/16_modern_propellers`; numbers for `performance`, J 0.8, in % of KT). 28 panels along the chord are too few at light load (1.3, all propellers; 56 are within 1 % of 80).
  The hub of its file has the shaft ahead, as on the ship and not as in a tank (2.4). What the blades do to the hub is in a measured KT, not in ours (1.3). The 4.8 left are less than the difference between two tests: KRISO measured 5.3 less than NMRI/SRI, the curve used here.
* **KT and KQ here are of the blades.** A test subtracts the drag of a hub without blades; the force of the blades on the hub stays in its KT. For PPTC at J 1.4 that is +4 % of KT or more (+10 % if the gap is taken at the end of the boss: this method cannot say it better). `propeller::hub()` gives the force on the closed hub, without a gap.
* Other panels change KT by 1.2 % or less, Princess Royal with 28 strips along the span by 2 %.

**Shaft inclined by 12 degrees** (PPTC, thrust along the shaft, 24 x 12 panels, 60 steps): -5.6, -2.7, 0.0, +3.1, +11.1 % at J 0.6, 0.8, 1.0, 1.2, 1.4; with the hub of the test -6.7, -4.2, -2.2, -0.4,
+4.5 %. That is 2 to 11 % better than in open water. Where the measured values are published it is not said whether the force of the hub is in them; if it is, they are 1 to 9 % too low for this comparison.

**Pressures on the wall of the tunnel above that propeller**, blade rate, against the mean of the measurement (sensors p2 19 mm ahead of the centre of the propeller, p5 31 mm and p10 81 mm behind it; 240 steps):

| dB | J 1.019 | J 1.269 | J 1.408 |
|---|---|---|---|
| wetted, p2 / p5 / p10 | +3.8 / -0.1 / +2.2 | +3.2 / -0.2 / +4.1 | +2.5 / -0.7 / +5.1 |
| with the computed cavity | +2.8 / +0.1 / -3.5 | +5.0 / -1.1 / -0.8 | +2.6 / +11.2 / +2.9 |
| the same, twice the blade rate | -9.0 / +5.8 / +6.7 | +10.3 / +11.4 / +8.6 | -15.9 / -4.1 / -0.8 |

* **Wetted: the largest pulse (p5) is right within 0.7 dB, the two beside it are 2 to 5 dB too high.** Four of nine are outside of the target of 3 dB. Steps and panels change them by 0.2 dB. The calculations of
  the workshop scatter as much (J 1.019: p2 0.44 to 0.71 kPa, here 0.60, measured 0.39). 
  Twice the blade rate, without a target, is -6.6 to +4.5 dB off (measured: 3 to 6 % of the first at p2 and p5, 8 to 35 % at p10).
* **With the computed cavity the target is missed at 3 of 9 points, for twice the blade rate (6 dB) at 5.** With 120 instead of 240 steps p10 is 2.8 dB higher at J 1.019. No levels from it: the extent of the sheet is not right, see the next sections.

### Open water for thrust and power: `performance`

Errors of KT / 10 KQ [%] against the model tests, 28 x 14 panels; these five were in use while it was made. In brackets: without the word.

| J | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 1.0 | 1.2 | 1.4 |
|---|---|---|---|---|---|---|---|---|
| E779A | -2 / +4 (-10 / -14) | -2 / +2 (-8 / -10) | -2 / 0 (-6 / -6) | -1 / 0 (-4 / -2) | 0 / 0 (-2 / +2) | +6 / +2 (+3 / +10) | | |
| KP505 | -1 / -2 (-9 / -10) | -2 / -4 (-7 / -7) | -3 / -7 (-7 / -5) | -5 / -8 (-8 / -3) | -10 / -12 (-12 / -4) | | | |
| PPTC | | | -1 / +11 (-9 / -11) | | -2 / +3 (-7 / -5) | -3 / -3 (-6 / -1) | -3 / -2 (-5 / +2) | -5 / -2 (-6 / +3) |
| Princess Royal | +7 / +6 (-5 / -4) | +6 / +1 (-2 / +1) | | | | | | |
| DTMB 4119 | | -1 / -4 (-3 / -8) | | +3 / -4 (+1 / 0) | +4 / -2 (+2 / +4), J 0.833 | | | |

Power for the measured thrust and speed, seven points without Princess Royal: -6.2 to +5.8 %, mean size 3.1 % (without the word +1.3 to +7.8 %, 3.7 %: hardly better); revolutions within 1.2 % (2.7 %). With `trip 0` the power is +2.4 to +8.5 %.

**Correction of 2027-01-02: the blade files of the B-series were wrong** near the trailing edge (drawn round between the last two stations of the tables, like a tiny flap; `validation/13c_b_series_blades`). Two tables below, the blind test and the loss of lift, have these files and 28 x 14 panels. The right ones, 21 propellers at 0.75 J0, mean (largest), 56 x 14 panels:

| | `performance` | `trip 0` | `trip 0 lift_loss` |
|---|---|---|---|
| KT | +18.3 (+28.8) % | +17.0 (+27.7) % | **+14.0 (+23.8) %** |
| KQ | +8.9 (+14.5) % | +14.2 (+20.7) % | **+11.2 (+16.7) %** |
| power for a given thrust and speed | -8.7 (-14.7) % | -2.7 (-9.0) % | **-2.7 (-9.1) %** |
| revolutions for it | (-5.5) % | (-5.3) % | (-4.7) % |

80 panels along the chord change these by 0.9 % at most, 28 make KT 1 to 2 % lower. 

**With the sections of the models themselves** (`validation/19_b_series_book`; coordinates of Troost 1951 in Kuiper, *The Wageningen Propeller Series*, MARIN 1992, which hold the edges: nose 0.14 to 0.24, tail 0.05 to 0.14 of the largest thickness), 56 x 14 panels:

| | `performance` | `trip 0` | `trip 0 lift_loss` |
|---|---|---|---|
| KT | +13.9 (+24.4) % | +12.5 (+23.2) % | **+9.8 (+19.7) %** |
| KQ | +3.0 (+7.4) % | +9.0 (+12.9) % | **+6.4 (+10.1) %** |
| power for a given thrust and speed | -10.7 (-19.0) % | -3.8 (-12.5) % | **-3.6 (-12.2) %** |

* This replaces a test with the thicker edges of E779A (`18_b_series_edges`: KT +7.4, +6.0, +3.6 %). The edges explain a quarter of the excess, not most of it.
* **The edges belong in every blade file.** On a blade with a flat face 0.001 D of edge left out is 3 to 5 % too much thrust, nearly all of it by the tail.
* **The rest is probably the lift that the small models lost.** They ran at Re 1.2 to 4.6e5, and for the published curves at 2e6 only the drag was corrected. With `lift_loss` at the Reynolds number of each test, natural transition, KT is -1.8 % on average (-9 to +2), and near zero thrust (0.9 J0, 5 to 7 blades) -1 to -3.5 % instead of +32 to +52 %.
* Not proven: this was looked at after the run, without a target; near 0.6 J0 most strips have no solution for the layers; and the B4.40 of Southampton (800 mm, geometry partly assumed) is still 3 to 28 % too high with it.

**Blind test:** 21 propellers of the Wageningen B-series (3, 5, 6, 7 blades), set aside before the first change, run once after the last. All targets failed:

| | `performance` | `trip 0` | without |
|---|---|---|---|
| KT at 0.75 J0: mean, largest | +13.7, +23.0 % | +12.2, +21.8 % | +11.5, +20.4 % |
| KQ: mean, largest | +3.9, +8.3 % | +9.9, +15.4 % | +9.2, +14.2 % |
| power for a given thrust and speed: mean, largest | -9.1, -14.3 % | -2.2, -7.6 % | -2.6, -9.3 % |
| revolutions, largest | -4.5 % | -4.3 % | -4.3 % |

* The error grows from 6 to 19 % in KT from 3 to 7 blades, as the chord at 0.7 R becomes shorter, 0.47 to 0.21 D; near zero thrust it is up to 55 %. The measured curves are plausible (for 3 and 5 blades they agree with DTMB 4119 and KP505 within 2 % near the
  design point), and an independent vortex lattice gives these blades more circulation, not less. The tables of
  the blades and the coefficients agree with the paper (565 numbers, none differs). Two causes are known: the blades were built without the thickness of the edges, which the paper asks for but does not give, and
  the measured lift is that of models at Re 1e5 to 5e5, only the drag was corrected to 2e6. The second is probably the larger one, see above.
* **Which friction:** run both, the power differs by 3 to 10 %. For the B-series `trip 0` is the fair one, its drag was corrected with the line of turbulent flow. Without edges the power of the B-series looks right with `trip 0` only because KT and KQ are both too high.
* The B-series did not settle with finer panels; that was the error of the blade files, not the panels and not the trailing edge.
* 40 x 20 panels change KT and KQ by 2.1 % at most, 0.7 % in the middle; chord and span partly cancel in that check. The force of the vortex is on the body and in KT and KQ, **not in the sound**.
* All numbers, targets and blades: `fnpf-coral/acoustics/validation/13_open_water`, its README section. Unit test `coral_prop_open_water_test`; of 19 planted errors it finds all.

**With the loss of lift** (`performance trip 0 lift_loss`, validation 15; targets written before, but none of these propellers is blind any more):

| mean (largest) error | `performance` | `trip 0` | `trip 0 lift_loss` |
|---|---|---|---|
| 21 of the B-series, KT at 0.6 J0 | | +7.6 (+13.2) % | +0.7 (+4.4) % |
| KT at 0.75 J0 | +13.7 (+23.0) % | +12.2 (+21.8) % | **+1.5 (+8.2) %** |
| KT at 0.9 J0 | | +29 (+52) % | +2.7 (+20) % |
| KQ at 0.75 J0 | +3.9 (+8.3) % | +9.9 (+15.4) % | **-0.6 (-6.0) %** |
| power for a given thrust and speed | -9.1 (-14.3) % | -2.2 (-7.6) % | **-2.0 (-7.8) %** |
| five modern propellers near the design point, size of the error of KT / KQ | 3.9 / 3.6 % | 4.7 / 4.3 % | **7.6 / 4.3 %** |
| the same with 56 x 14 panels, KP505 with the hub of a tank test | 3.5 / 3.3 % | 3.9 / 4.4 % | **6.2 / 3.6 %** |

KT / 10 KQ [%] of the five with it: E779A -5 / 0 to +3 (J 0.7 to 0.9), PPTC -9 / -5, -12 / -5, -17 / -6 (J 1.0, 1.2, 1.4), KP505 -6 / -3, -8 / -3, -15 / -5 (J 0.6 to 0.8), Princess Royal +5 / +11, +3 / +8, DTMB 4119 -1 / +2.

* **The B-series rows are overtaken:** with right blade files the loss takes 3 points off KT, not 11. Most of it was lost at the false flap.
* **KP505 and PPTC were too low before, and every loss of lift makes that worse.** Why they were: above, and validation 16. These two cannot decide whether the loss is right, tests of KP505 differ by as much. At the root of PPTC, sections of more than 0.2 of the chord in thickness, 6 to 8 degrees are lost: no measured section was that thick.
* The loss computed for models is smaller than that of measured sections (above).
* **Which words:** sections with a flat face, like the B-series: `performance trip 0 lift_loss`. Modern sections: `performance`, with and without `trip 0`. The difference between the two is a fair measure of how unsure the result is.
* 40 x 20 panels change KT and KQ by 1.8 % at most. Seven points with one thread: 62 s, without it 40 s.
* Both tests together find 13 of 13 planted errors. Without the word every result is the same to the last byte (five runs).

### In time

| case | result |
|---|---|
| uniform inflow: change of KT | 1e-14 |
| in a wake field: harmonics that are not multiples of the 4 blades | 1e-4 of the 4th, falling with time |
| blade-rate KT x 1e4 with 48 / 72 / 96 / 144 steps per revolution (16 x 10 panels) | 70.6 / 65.2 / 63.2 / 61.7 |
| the same, 96 steps, 24 x 10 / 24 x 16 panels | 61.8 / 61.9 |
| on a ship in water at rest against a tunnel | thrust 2e-8, sound 1e-8 |
| left-handed in the mirrored wake field | the mirror image, 1e-13 |
| KT, 10 panels along the chord, 60 / 480 steps (shorter than the panels at the trailing edge) | 0.2807 / 0.2814 |
| 1 thread against 4; restart | the same to the last digit |

The test (`Regression/unit/coral_prop_test.cpp`, 77 s with 4 threads) found each of 15 deliberate errors in the code (a sign, a term left out, the mirror, the
reaction on the ship, ...), of 22 in the permeable surface and the inflow and of 24 in the given cavity, of 3 in the difference in `sound_permeable.dat`, 33 of 34 in the
computed cavity and 8 of 9 in its surface and in the sheets on the face. The two it does not find are in the iteration: one shows only in a measured wake (case 8, see below), the other gives the same solution.
It runs clean under the address and undefined-behaviour sanitizers.

### Sound: Bernoulli's pressure in the field against FW-H from the blades

Both from the same flow (uniform inflow, sound speed 1e5 m/s, first harmonic of the blade rate), in the plane of the propeller:

| r / R | 1.2 | 1.5 | 2 | 3 | 5 | ahead, x/R -2 |
|---|---|---|---|---|---|---|
| J 0.60 | -0.94 dB | -0.41 | -0.26 | -0.17 | -0.13 | +0.34 |
| J 0.88 | -0.38 dB | -0.13 | -0.06 | -0.02 | -0.01 | +0.12 |
| J 1.14 | -0.15 dB | -0.16 | -0.16 | -0.16 | -0.15 | 0.00 |

The second harmonic: up to 0.9 dB at J 0.60, 0.4 at 0.88, 0.3 at 1.14. **The difference grows with the load and towards the blades**; more panels do not
change it (36 x 20: 0.04 dB). It is that of the quadrupoles and of the force on the wake's sheets (section Quadrupoles). **Beside the
slipstream (x/R 2, r/R 1.5) it is +2.4 to +2.8 dB**: there the pressure of the wake's vortices counts. Use observers outside of it.

E779A in a wake field (made up: 35 % less speed at the top), J 0.84, level of the blade rate in dB re 1 uPa:

| | 60 steps | 120 | 240 | 16 x 10 panels | 40 x 20 |
|---|---|---|---|---|---|
| 1 m ahead on the shaft | 108.0 | 107.3 | 107.1 | 107.5 | 107.2 |
| 1 m above | 104.2 | 104.0 | 104.0 | 104.2 | 103.9 |
| 0.3 m above | 132.4 | 132.3 | 132.3 | 132.5 | 132.2 |
| twice the blade rate, 1 m ahead | | 54.7 | 54.0 | 58.7 | **52.8** |
| twice the blade rate, 1 m above | | 67.6 | 67.6 | 69.6 | **66.7** |

**The first harmonic is converged to 0.2 dB, the second only to 1 to 2 dB** with the default panels. From 100 to 200 to 400 m the
level falls by 6.03 and 6.02 dB. From the fourth harmonic on the numbers are a floor at 1e-4 of the first or less, not sound.

### Permeable surface

**Uniform inflow**, J 0.60, first harmonic of the blade rate against Bernoulli's pressure of the same flow, which has all quadrupoles in it:

| x/R, r/R | 0, 1.8 | 0, 2 | 0, 3 | 0, 5 | -3, 1.5 | -4, 0.3 | 1, 2 |
|---|---|---|---|---|---|---|---|
| blades and hub alone | -0.31 dB | -0.27 | -0.18 | -0.14 | +0.26 | +0.23 | +0.11 |
| permeable, default | 0.00 dB | 0.00 | 0.00 | +0.01 | -0.01 | -0.01 | +0.06 |
| radius 1.2 / 1.6 | +0.01 / +0.02 | 0.00 / 0.00 | +0.01 / 0.00 | +0.03 / +0.01 | -0.02 / -0.01 | -0.02 / -0.01 | +0.22 / +0.05 |
| first end at x/R 2 / 4 | 0.00 / 0.00 | 0.00 / 0.00 | -0.01 / -0.01 | 0.00 / -0.01 | -0.02 / -0.02 | -0.01 / -0.01 | -0.02 / -0.02 |
| 1 / 2 / 16 caps | -0.01 / 0.00 / 0.00 | -0.01 / 0.00 / 0.00 | -0.02 / -0.01 / 0.00 | 0.00 / +0.01 / +0.01 | -0.02 / -0.01 / -0.02 | -0.01 / -0.01 / -0.01 | -0.18 / -0.06 / +0.05 |
| spacing 0.2 / 0.07 | -0.01 / 0.00 | -0.01 / 0.00 | -0.02 / -0.01 | -0.02 / 0.00 | -0.02 / -0.02 | -0.01 / -0.01 | -0.32 / +0.01 |
| core 0.02 / 0.2 | +0.06 / +0.01 | +0.08 / +0.01 | +0.18 / 0.00 | +0.29 / +0.01 | +0.01 / -0.01 | +0.01 / -0.01 | **+1.59** / +0.03 |

**In and ahead of the plane of the propeller it is within 0.05 dB (0.1 to 1 % in the complex amplitude) wherever the surface is, with a core as
large as the spacing; the blades alone are up to 0.3 dB (4 to 5 %) off.** So what FW-H on the blades leaves out in uniform inflow is
close to them. At J 0.88: -0.01 dB, blades up to -0.07. The second harmonic: -0.11 dB in the plane with 60 points per ring, -0.56
with 40, 0.00 with 120 (blades -0.3 to -0.4).

* Keep the `core` at least as large as the `spacing`: a core of 0.02 with a spacing of 0.1 is the largest error of the table.
* Beside the wake far downstream (x/R 3, r/R 3) it is +1.4 dB with 3 near-wake revolutions and +0.02 dB with 7: `wake_length` for such observers.
* Velocity and pressure on it: 1e-7 of those from the panels directly. In the wake field dphi/dt agrees with differences in time to 4 % at 60 steps.

**In a wake field** (made up, with flow towards the shaft in its peak, J 0.88, c0 1500 m/s) there is no exact field to compare with. Permeable
surface against the blades, first harmonic:

| distance / R | 5 ahead | 10 | 40 | 80 | 5 above | 10 | 40 | 80 |
|---|---|---|---|---|---|---|---|---|
| the same field for all x (`wake_continuity 0`) | -13.0 dB | -1.6 | +13.7 | +16.7 | +9.1 | +14.7 | +24.0 | +26.3 |
| **free of divergence (default)** | +0.8 dB | +0.8 | +1.0 | +1.0 | 0.0 | -0.2 | -0.1 | +0.3 |
| the same, no downstream ends | +3.4 dB | +6.1 | +12.8 | +14.5 | +2.8 | +9.8 | +20.4 | +22.9 |
| radius 1.2 / 1.6 | +0.8 / +0.8 | +0.9 / +0.8 | +1.2 / +1.0 | +1.2 / +1.0 | -0.1 / 0.0 | -0.3 / -0.2 | +0.1 / -0.1 | +0.8 / +0.2 |
| first end at x/R 2 | +0.7 | +0.6 | +0.5 | +0.4 | +0.2 | 0.0 | +0.2 | +0.2 |
| 40 x 20 panels | +0.9 | +0.9 | +0.9 | +0.9 | +0.4 | +0.2 | +0.5 | +0.8 |

* **The net source was a false monopole.** At the blade rate it was 4.8e-4 of the flow through the disc, now 3.8e-7 (channel `<name>_flux` of
  each run). It changes the sound of the blades too, by +0.9 to +1.2 dB. In uniform inflow the ends make no difference (0.05 dB); in a wake field the
  surface must be closed.
* **The permeable surface is not better than the blades here.** It differs by about 1 dB, 15 to 24 % in the complex amplitude (33 % beside the
  propeller with 40 x 20 panels), and that does not go away with the steps, the panels or the distance. Most of it is not sound that the blades miss
  but the model: the next section takes it apart. **Take the sound of the blades as the result.**
* Harmonics below 1e-3 of the first are not reliable: in a run of 1 m distance the third is 24 dB from the blades and 39 dB from a surface
  of 120 points.
* A tunnel, the left-handed mirror image and a ship in water at rest give the same sound from it, 1e-10 and 4e-5.

### Quadrupoles

What the sound of the blades (thickness and loading) leaves out is the stress rho u_i u_j of the water around them. `sound_permeable.dat` has the
difference permeable - blades and its share, but the panel method adds two forces of its own to it: its wake sheets stay where they are put, so they carry
a force, and in a wake field with vorticity w Bernoulli's pressure leaves out -rho grad phi x w. All three were summed over cells of the water around the
blades (23 000 per blade, 1.4 radii) and over the sheets. First harmonic of the blade rate, amplitudes in % of the sound, which add with their phases;
left: what remains of the difference.

**Uniform inflow**, difference: Bernoulli's pressure - blades. The first of two numbers with 28 x 14 panels, the second with 40 x 20.

| x/R, r/R | J | difference | stress of the water | sheets | left | level of the blades, with stress and sheets |
|---|---|---|---|---|---|---|
| 0, 1.8 | 0.40 | 7.8 / 8.8 | 5.9 / 5.8 | 1.1 / 0.4 | 3.0 / 3.4 | -0.45 / -0.57 dB, -0.21 / -0.27 |
| 0, 1.8 | 0.60 | 4.6 / 5.4 | **3.1 / 2.9** | 1.0 / 0.5 | 2.8 / 3.0 | -0.30 / -0.39 dB, -0.11 / -0.19 |
| 0, 5 | 0.60 | 4.9 / 5.1 | 2.8 / 3.0 | 1.0 / 0.5 | 3.1 / 2.7 | -0.14 / -0.24 dB, -0.07 / -0.14 |
| -3, 1.5 | 0.60 | 4.5 / 3.3 | 5.7 / 5.6 | 4.1 / 3.9 | 0.5 / 1.0 | +0.29 / +0.18 dB, -0.01 / -0.09 |
| 0, 1.8 | 0.88 | 0.9 / 1.3 | **2.3 / 2.4** | 0.7 / 0.5 | 1.3 / 1.0 | -0.08 / -0.11 dB, +0.03 / +0.01 |
| 0, 5 | 0.88 | 0.9 / 0.7 | 1.2 / 1.3 | 0.2 / 0.0 | 1.9 / 1.6 | -0.01 / -0.04 dB, +0.04 / +0.03 |
| 0, 1.8 | 1.14 | 1.9 / 2.2 | 3.7 / 3.3 | 0.6 / 0.7 | 1.8 / 1.0 | -0.17 / -0.18 dB, +0.11 / +0.07 |

**In a wake field** (the one above, J 0.88), difference: permeable surface - blades. Two numbers as above.

| point / R | difference | stress of the water | sheets | vorticity of the inflow | left |
|---|---|---|---|---|---|
| 5 ahead | 14 / 14 | 3.0 / 3.1 | 8 / 8 | 19 / 19 | 4 / 5 |
| 10 ahead | 16 / 15 | 1.3 / 1.3 | 9 / 9 | 18 / 18 | 4 / 4 |
| 1.8 above | 12 / 15 | **9 / 10** | 16 / 17 | 10 / 10 | 5 / 9 |
| 5 above | 23 / 30 | **3.4 / 3.5** | 15 / 19 | 17 / 17 | 10 / 2 |
| 10 above | 23 / 30 | 1.7 / 1.7 | 14 / 18 | 18 / 17 | 14 / 4 |
| 5 beside | 17 / 19 | 1.8 / 1.9 | 2 / 6 | 21 / 20 | 11 / 5 |

* **The quadrupoles of the wetted propeller are 0.5 to 7 % of the first harmonic in uniform inflow** (10 % ahead of it at J 0.40), and the blades alone are at
  most 0.6 dB off, with the stress and the sheets 0.3 dB. In the wake field they are 1 to 4 % from 5 radii on and 10 % close to the blades.
* **Most of the 12 to 30 % between the permeable surface and the blades in a wake field is the model**, not sound: two forces that no real wake
  has. In an inflow without vorticity (a source ahead of the propeller) the one of the vorticity is gone (below 1 %).
* **How sure:** up to 5 radii the stress changes by up to 1 % of the sound with 40 x 20 and 56 x 28 panels, smaller cells and cores (0.005, 0.02 R), at 10 radii by 2 to 3 %;
  in the wake field by 0.3 % with panels and steps (60, 120), by 1.6 % at 1.8 radii. The force on the sheets is the weak part: it depends on the first
  row behind the trailing edge, where the velocity of the panels is not usable (the Kutta condition is used instead). What is left in uniform inflow, 0.3 to 3.6 %
  (once 5 %), is as large as the stress at J 0.88 and above. **Above and beside the propeller in the wake field the sum is not closed:** 2 to 14 % are left, with 120 steps up
  to 22 %; in the inflow without vorticity 2 to 12 %, 20 % at 10 radii above.
* **The second harmonic does not close:** in uniform inflow 6 to 16 % are left up to J 0.60, 1 to 6 % above. No share is given; in the wake field it was not measured.
* The kernel's quadrupoles (`acoustic/`) with the same cells, turning with the blades at 1500 m/s, give the stress to 1 to 2 %.
* Bernoulli's pressure 10 radii away needs `wake_length` 6: with 3 the blades seem to be 0.19 dB above it, with 6 they are 0.13 dB below.
* A flow solver with a turbulent wake has more of them: these are only those of a potential flow with thin, frozen sheets.

Programs and all numbers: case 7 of the plan of the sound solver (`checks/07_*`, not in this repository).

### Given cavity

E779A, J 0.88, 120 steps, 28 x 14 panels, a made-up cavity: around the top, a Gaussian over the angle with a standard deviation of 20 degrees, largest volume
1e-4 D^3 per blade, up to 0.4 chords long. S2: as sources on the blades, the result. S3: as a volume with a force per strip, a check.
S4: permeable surface.

**Uniform inflow**, blade rate, against Bernoulli's pressure of the same flow (amplitude and phase together, over the amplitude):

| x/R, r/R | 0, 1.5 | 0, 2 | 0, 3 | 0, 5 | 0, 10 | -2, 0 | -5, 0 |
|---|---|---|---|---|---|---|---|
| S2 against Bernoulli | 2.2 % | 0.9 % | 0.4 % | 0.3 % | 0.3 % | 1.7 % | 0.3 % |
| the same as a level | -0.10 dB | -0.04 | 0.00 | -0.01 | -0.02 | +0.10 | +0.02 |
| without a cavity, level | -0.13 dB | -0.06 | -0.02 | -0.01 | | | |
| S3 against S2 | 1.3 % | 1.2 % | 0.9 % | 0.6 % | 0.3 % | 0.7 % | 0.3 % |
| S3 without the force | 7.1 % | 4.6 % | 2.7 % | 1.4 % | 0.6 % | 8.9 % | 2.7 % |

What S2 misses is the sound of the quadrupoles around the blades, as without a cavity: on a permeable surface the difference from Bernoulli is 0.2 to
0.4 % at the blade rate, at J 0.60 0.3 to 0.6 % where S2 has 0.8 to 2.1 %.

**In a wake field** (made up, c0 1500 m/s):

| x/R, r/R | 0, 1.5 | 0, 2 | 0, 3 | 0, 5 | 0, 10 | -5, 0 | -10, 0 |
|---|---|---|---|---|---|---|---|
| level with the cavity, dB re 1 uPa | 157.5 | 150.1 | 142.5 | 135.6 | 128.0 | 133.1 | 126.8 |
| without | 152.6 | 141.9 | 128.9 | 116.0 | 102.0 | 118.5 | 106.7 |
| S3 against S2, blade rate | 1.7 % | 1.4 % | 1.0 % | 0.6 % | 0.3 % | 0.3 % | 0.2 % |
| twice the blade rate | 4.0 % | 2.5 % | 1.3 % | 0.7 % | 0.3 % | 0.6 % | 0.3 % |
| S3 without the force, blade rate | 15 % | 9.8 % | 5.9 % | 3.3 % | 1.5 % | 5.9 % | 3.1 % |
| S4 against S2, blade rate | 7.6 % | 6.5 % | 5.0 % | 3.2 % | 1.6 % | 3.7 % | 2.2 % |

* **S2 and S3 agree to 1 % from 3 R on, not closer:** there the size of the cavity counts, which S3 does not have. Half the volume halves the difference.
* **Convergence** at 10 R: 60, 120, 240 steps give 128.0, 128.0, 128.0 dB at the blade rate, 114.2, 114.4, 114.4 at twice and 80.8, 82.0, 82.1 at
  three times. 20 x 10, 28 x 14, 40 x 20 panels (uniform inflow): 127.5, 127.5, 127.5 and 114.4, 114.4, 114.4; the third harmonic within 0.3 dB beside
  the propeller, but up to 7 dB at points where it cancels (x/R 0, 2 R to the side).
* A ship in water at rest, a tunnel and the left-handed mirror image: the same to 1e-7, 1e-13. The net flux of the permeable surface is dV/dt to 6e-4.

**Forces against a blade with a back thicker by the same shape** (steady, from 0.1 to 0.6 of the chord, change of KT and KQ over that of the thick blade):

| largest thickness / D | 0.001 | 0.002 | 0.004 | 0.008 |
|---|---|---|---|---|
| KT | 1.08 | 1.03 | 0.91 | 0.60 |
| KQ | 1.07 | 1.00 | 0.83 | 0.43 |
| difference of the pressures along a strip | 4 % | 6 % | 9 % | 16 % |

**So up to a thickness of 0.004 D the change of the forces is right to 10 to 20 %, beyond that it is not.** The change itself is small (KT +0.0007 at 0.002).

**Angles of the file.** Error of the harmonics of the volume, worst of three positions of the angles, for a cavity that grows slowly and ends fast:

| angles per period of the harmonic | 4.5 | 6 | 9 | 12 | 18 |
|---|---|---|---|---|---|
| first harmonic of the blade rate | 16 % | 9 % | 2.5 % | 1.0 % | 0.3 % |
| second harmonic | 33 % | 13 % | 3.3 % | | |

The sound files therefore stop at harmonics with 8 angles per period (4 blades: 10 degrees for the first, 5 for the second), with a warning if the first has
fewer. What the data do not have, a spline does not know.

**Noise in the volume** (1e-3 of its largest value, random; error of the sound pressure, rms; full scale, observer at 100 D):

| steps per revolution | 180 | 360 | 720 |
|---|---|---|---|
| volume differenced twice | 35 % | 136 % | 555 % |
| rate from the sources (S2, S3) | 1.8 % | 3.5 % | 7.1 % |
| volume fitted over +-8 degrees | 6.3 % | 6.1 % | 6.0 % |

### Computed cavity

**Sections against linear theory** (Acosta: flat plate, sigma/(2 alpha) = (2 - l + 2 sqrt(1 - l))/sqrt(l (1 - l)); here a thin plate at 0.3 degrees, with p = pv on the plate as in the theory: `surface` false, not a word of the input), length l over the chord:

| sigma/(2 alpha) | theory | 80 panels per side | 120 |
|---|---|---|---|
| 12 | 0.111 | 0.095 | 0.103 |
| 8 | 0.253 | 0.231 | 0.241 |
| 6 | 0.467 | 0.426 | 0.446 |

The error goes with the number of panels to the power -1.5. Lift by the pressures within 2 %. NACA 0004 at 4 degrees, sigma 1.2 (56 panels): lift 0.484 by the circulation, 0.477 with the momentum of the sources,
drag 0.0000 (exact: 0); with pv set as the pressure under the cavity 0.563 and 0.0247, wrong. The change of the volume is the sum of the sources to 1e-7, what leaves an open cavity is the rest.

**E779A in uniform inflow**, 36 rps, against Table 6 of the report (24 x 12 panels, 60 steps, two revolutions; A0 = area of the back outside of 0.36 R):

| J | sigma_n | area/A0 measured | computed | KT measured | computed | 10 KQ measured | computed |
|---|---|---|---|---|---|---|---|
| 0.71 | 0.757 | 0.348 | 1.014 | 0.229 | 0.162 | 0.426 | 0.306 |
| 0.71 | 1.007 | 0.268 | 0.780 | 0.249 | 0.210 | 0.456 | 0.387 |
| 0.71 | 1.259 | 0.205 | 0.461 | 0.254 | 0.226 | 0.463 | 0.409 |
| 0.71 | 1.764 | 0.120 | 0.270 | 0.255 | 0.230 | 0.460 | 0.411 |
| 0.71 | 2.775 | 0.049 | 0.111 | 0.256 | 0.228 | 0.464 | 0.407 |
| 0.77 | 1.188 | 0.155 | 0.396 | 0.224 | 0.205 | 0.417 | 0.380 |
| 0.77 | 1.783 | 0.077 | 0.182 | 0.224 | 0.202 | 0.417 | 0.374 |
| 0.83 | 1.029 | 0.099 | 0.597 | 0.192 | 0.179 | 0.368 | 0.341 |
| 0.83 | 1.719 | 0.042 | 0.114 | 0.192 | 0.178 | 0.368 | 0.343 |

* **The area is too large at every one of the 26 points**, 1.8 to 3.1 times, 4.1 to 6.0 at three points with strong cavitation. More panels do not change it (J 0.71, sigma_n 1.764: 0.270, with 36 along
  the chord 0.276, with 20 along the span 0.257, with 120 steps 0.268). The same tendency is published for this propeller with another panel method (Baltazar and Falcao de Campos, 2012). Why: section Why the computed sheet is too large.
* **The thrust holds down to sigma_n 1.1 (J 0.71) as measured, then falls too early:** at 1.0 by 8 %, measured 3 %.

**Behind the wake generator**, 6.22 m/s, 30.5 rps (J 0.90), sigma0 with the speed of the tunnel, 180 steps. The wake was read from the figure of the report; its radial and tangential parts were not
measured (0). Nominal: without the propeller. Effective: the total wake measured in front of the propeller minus what the propeller induces there in this calculation.
Largest area over A0, and the area from -40 to 20 degrees over the measured one:

| sigma0 | 2.5 | 3.5 | 4.5 | 5.5 | 6.5 | 7.5 |
|---|---|---|---|---|---|---|
| measured | 0.568 | 0.328 | 0.231 | 0.139 | 0.128 | 0.116 |
| nominal wake | 0.516 | 0.345 | 0.244 | 0.179 | 0.120 | 0.097 |
| effective wake | 0.405 | 0.256 | 0.179 | 0.124 | 0.084 | 0.070 |
| nominal, over measured | 0.93 | 1.25 | 1.48 | 1.54 | 1.19 | 1.13 |
| effective, over measured | 0.73 | 0.90 | 1.02 | 1.04 | 0.79 | 0.76 |

* Largest between the top and 10 degrees after it, measured between 10 degrees before the top and the top: the computed cavity lasts longer after the top.
* **The effective wake is the consistent one and fits better, but at a thrust that is too low:** KT 0.151, measured 0.175 (nominal 0.167). With the area too large in uniform inflow, the agreement is
  partly two errors that cancel.
* 60, 120, 180, 240 steps: largest area at sigma0 4.5 0.239, 0.243, 0.244, 0.245; 36 panels along the chord 0.250, 16 along the span 0.226; left and right of the wake exchanged 0.241.

**Pressures on the walls of the tunnel** (0.6 m square, four points in the plane of the propeller), first four harmonics of the blade rate. The walls are in it (images). The volume of the cavities also
moves the water column of the whole tunnel, a pressure that is the same at the four points and depends on a circuit that is not known. Independent of it are the differences between the points; two measured
amplitudes a, b allow them from |a - b| to a + b. Number of differences in these bounds, effective / nominal wake:

| harmonic | sigma0 2.5, 3.5 | 4.5 to 7.5 |
|---|---|---|
| 1 | 6 / 6 of 6 | 9 / 10 of 12 |
| 2 | 0 / 0 of 6 | 10 / 10 of 12 |
| 3 | 0 / 0 of 6 | 7 / 3 of 12 |
| 4 | 0 / 0 of 6 | 1 / 1 of 12 |

* For the first harmonic the bounds are wide: this is no proof of a level, only no contradiction.
* **At sigma0 2.5 and 3.5 harmonics 2 to 4 are far too low** (the third at the top: measured 1124 and 548 Pa; the differences computed 9 to 220). Pereira, Di Felice and Salvatore (2016) connect the high
  harmonics below sigma0 4.5 with the tip vortex and with clouds that separate: not in the method.
* **At sigma0 5.5 to 7.5 harmonics 3 and 4 are too high** (differences 20 to 122 Pa, measured amplitudes 9 to 72), and at sigma0 4.5 harmonic 4 is 4 to 5 times larger with 16 instead of 12 strips.
* The hydrophones of the experiment are not in the open report.

**Sound against Bernoulli's pressure** of the same flow (uniform inflow, blade rate, four points, 16 x 9 panels): within 3.2 %.

**Steps without a full solution** (they keep a condition between that on the blade and that on the surface, and are counted): 25 of 31 000 in 84 runs in the wake (6 sigma0, 4 wakes, 60, 90, 180, 240 steps, 36 panels
along the chord, 16 along the span), 23 of 3120 in uniform inflow at the 26 points above, most of them at 0.7 of the first revolution, while the cavity grows. None had no solution at all. 7 to 11 iterations per step, up to 27 with the
strongest cavitation. One section (NACA 0004, 4 degrees, sigma 0.8, p = pv on the section: the cavity ends at the trailing edge) has no solution with 80 panels, but with 28, 40, 56 and 120.

Without a computed cavity all results are those from before the condition on the surface, to the last digit. Programs and all numbers: case 8 of the plan of the sound solver (`checks/08_*`, not in this repository).

**Two other propellers in uniform inflow** (24 x 12 panels, 60 steps, sigma_n with nD; checks 14):

| | sigma_n | KT without | with cavity | measured without | with |
|---|---|---|---|---|---|
| PPTC, J 1.019 | 2.024 | 0.375 | 0.365 | 0.387 | 0.373 |
| PPTC, J 1.269 | 1.424 | 0.252 | 0.229 | 0.245 | 0.206 |
| PPTC, J 1.408 | 2.000 | 0.182 | 0.181 | 0.167 | 0.136 |

* **The loss of thrust is too small:** at J 1.269 9 % (measured 16), at 1.408 1 % (measured 18; the sheet is on the face there, in the test and here). At 1.019 it is 2.7 % (measured 3.7), but only by the coarse panels: with
  64 x 16 there is none. For E779A it is too large. KT itself with the cavity: -1.9, +10.9, +32.7 %.
* **Princess Royal, J 0.4:** the sheet begins at 0.84 R at sigma_n 2.22, observed in five tunnels 0.70 to 0.80 R, and at 0.29 R at 0.72, observed 0.30 to 0.80 R. (Until 2026-12-29 0.23 and 0.18 R stood here: read
  by the wrong index.) More panels: 0.54 and 0.35 R (36 x 18). Over a revolution it sweeps 0.28 (24 x 12 panels) or 0.70 of the disc (36 x 18) at sigma_n 2.22: thin sheets at the leading edge come and go with the
  panels. At 0.72 it is 0.91 or 0.88.

### Why the computed sheet is too large, and `smooth`

Steps, revolutions, panels and the pressure of the wetted blade are not the reason. The large one is where a sheet begins (64 x 16 panels, 40 steps; programs and all numbers: cases 05 and 05b of the validation, not in this
repository):

* **In a model test there is no sheet at a pressure peak on a smooth nose.** For PPTC the sheet begins where the lowest computed pressure is 2.1 to 3.1 times that of the test if it is such a peak, 0.9 and 1.3 times
  where the low pressure is wide. A sheet does not hold on to a laminar layer that follows the wall (Franc and Michel, 1985; Kuiper, 1981).

Two more were found and corrected on 2026-12-29:

* **p = pv was set on the blade, not on the surface of the cavity.** Against an independent solver that moves the surface until it stands still (sections 4, 6 and 10 % thick, 2 to 6 degrees, sheets of 0.1 to 0.4 of the chord,
  23 conditions, 80 panels): length +15 to +57 % before, **-1 to +16 % now, 20 of 23 within 10 %;** volume +15 to +59 % before, -17 to +3 % now. 160 panels change the length by 1.4 %. The worst are short sheets at 4 and 6 degrees.
  On E779A it takes only 6 % off the area. **Open:** one cell at the end of a sheet can become much too thick. At 6 degrees with 160 panels the volume of two sheets does not settle because of it (without the correction there is
  no solution at all); on propellers such cells hold at most 16 % of the volume (PPTC at J 1.269), in most conditions less than 0.5 %.
* **There were no sheets on the face.** A symmetric section has on the face at minus the angle what it has on the back at the angle, to all 10 digits. PPTC at J 1.408 has its sheet on the face now, from 0.30 to 0.98 R (test: 0.45 to
  0.90), but three times as long as in the test, and **loses 2 % of the thrust, not 18 %.** So the missing sheet was not the reason. The photographs show foam at the root there, which is not in the method.

`cavitation <Pa> smooth` begins a sheet only where the layer is turbulent or has separated before the pressure rises above that of vapour again (Thwaites, Michel). **It is a lower bound, not the extent;** without
it: an upper bound. The measured area of E779A is between the two at 31 of 38 points, that of PPTC at 3 of 3. At the other seven, the strongest
cavitation (sigma_n 1.0 and below), `smooth` too is up to 2.4 times too large.

| | measured | `smooth` | without |
|---|---|---|---|
| E779A, area over the measured one, mean of 38 points | 1 | 0.54 (0.00 to 2.4) | 2.74 (1.6 to 6.2) |
| E779A, KT, worst point | | -10 % | -15 % |
| PPTC, area over R^2, KT 0.439 / 0.382 / 0.387 | 0.15 / 0.04 / 0.03 | 0.018 / 0 / 0 | 0.27 / 0.09 / 0.10 |
| Princess Royal, inner radius, sigma_n 2.22 / 0.72 | rough blades 0.70 / 0.30, smooth 0.76 / 0.60 | 0.74 / 0.32 | 0.45 / 0.21 |

* **Ten of twelve targets are missed** (area 30 %, inner radius 0.1 R, thrust of PPTC 10 %, length on a section by 0.4 %; met: the section with the same condition as its reference, the thrust of E779A). At J 0.77 and 0.83 `smooth` leaves almost nothing of the sheets of E779A, for PPTC
  nothing at the leading edge: nuclei, small defects of the edge and the turbulence of the tunnel are not in it. **Never use `smooth` alone: no cavity makes no sound.** A ship's blades are not laminar.
* It needs 64 panels along the chord. With 24 the layer does not see the nose, and the Princess Royal has no sheet at all at sigma_n 2.22.
* Without the word the results are those without `smooth`, to the last digit.

### Broadband sound

`acoustic_broadband` gives the strips of the blades (`propeller::strips`: chord, axes and the water over them with the wake field, at 24 or more angles of
the revolutions of the tones) to the model of `acoustic/`, whose accuracy is in the README there. Strips against the geometry: area 0.6582, expanded blade area 0.6576;
the same sound on a ship and in a tunnel to 1e-8 dB, left-handed 1e-15 dB, 24 angles against 240 less than 0.001 dB; broadband + tones = total to 4e-6.

An example, E779A at full scale (7.9 m, 1.6 1/s, J 0.71, wake field of the unit test, hub 6 m below the surface, turbulence 5 % and 0.1 D), whole range, dB re 1 uPa:

| observer | tones (3 harmonics of 6.4 Hz) | broadband | together |
|---|---|---|---|
| 94 m below | 122.2 | 123.0 | 125.7 |
| 300 m beside, 20 m deep | 90.1 | 100.0 | 100.4 |
| on the hull, 6 m away | 165.6 | 157.5 | 166.2 |

It takes 0.1 s of 5.6 s. The tones are the same to the last digit. 14 deliberate errors in this part were each found by the test.

* **The speed over the blades is without what the propeller itself induces:** by the actuator disc 2.5 % more at 0.7 R at J 0.71, 1.7 % at J 0.88, up to 0.5 dB.
* The files `sound_broadband.dat` and `sound_broadband_density.dat`: `io/coral_sound.h`.

**With sheet cavitation** (`acoustic_broadband P cavitation`, a cavity given or computed): Brown's formula, an empirical level, `acoustic/README.md` says how good. From here it gets the part of the disc that the
blades sweep with a sheet cavity, `propeller::swept`: the rings of the strips that have one, however short, averaged over whole periods of the blades; channel `_cavity_swept`. The strips beyond `reach` (0.98 R), that never have
a computed cavity, count as the one beside them. A given ring and sector: exact to 1e-12; the level of a run against the formula by hand: 0.02 dB.

The computed extent has **no measurement behind it**: the photographs of E779A are not in the report. The measured area of the cavity gives a lower bound only (a sheet from the tip inwards over the whole chord):

| E779A | area, computed over measured | a computed | a at least | level too high by at most |
|---|---|---|---|---|
| uniform inflow, 26 points of J and sigma_n | 1.8 to 6.6 | 0.28 to 0.96 | 0.06 to 0.52 | 2.7 to 6.8 dB, mean 4.7 |
| behind the wake generator, 6 sigma, 65 degrees around the top | see above | 0.05 to 0.16 | 0.02 to 0.09 | 1.8 to 5.8 dB |

* 12, 18 and 24 strips: a changes by up to 16 %, 0.8 dB; in the wake with 36 instead of 24 panels along the chord by up to 1.5 dB, for short cavities. That is small against the 8 dB of the formula.
* In uniform inflow the computed sheet reaches the hub (a = 0.96) at sigma_n 0.9 to 1.0 and below. Its area is wrong there, too: use a given cavity if you know one.

The example above with `cavitation 159957` (sigma_n 1.95; a = 0.63), dB re 1 uPa; cavitation from 71 Hz on:

| observer | tones | turbulence | cavitation | together |
|---|---|---|---|---|
| 94 m below | 128.4 | 123.0 | 153.6 | 153.6 |
| 300 m beside, 20 m deep | 94.8 | 100.0 | 139.2 | 139.2 |
| on the hull, 6 m away | 166.6 | 157.5 | 176.2 | 176.7 |

### Boundary layers and trailing edges

`acoustic_broadband P trailing_edge` computes the boundary layer on both sides of every strip (`propeller::strips(true, trip)`) from the velocities of the panels, at the instant and along the strip, from the stagnation point to 0.97 of
the chord: Thwaites, then Michel's criterion, laminar separation or a trip, then Head with the friction of Ludwieg and Tillmann. The model of `acoustic/` makes the sound of the edge from it; how good that is says the README there.
Forces and pressures do not know the layers; the friction in KT and KQ is computed as before.

| check | result |
|---|---|
| laminar plate: momentum thickness, friction, H | 0.671, 0.656, 2.61 (exact 0.664, 0.664, 2.59) |
| laminar, U = 1 - s: separation at | 0.123 (exact 0.120) |
| turbulent plate from Reynolds number 1.7e6 on: friction, H | within 5.8 %, 2.6 % of the laws of the wall and the wake |
| NACA 0012, 69.5 m/s, chord 0.61 m, 18 mm ahead of the edge, against XFOIL (table 2 of Rozenberg et al. 2012) | displacement 2.18 (2.36) mm, momentum 1.38 (1.57) mm, whole thickness 9.7 (14.2) mm, wall stress 4.9 (5.4) Pa, gradient 4.3 (3.5) |
| the same 77 mm ahead | 1.38 (1.62), 0.95 (1.12), 7.4 (9.7) mm, 7.6 (8.5) Pa, 0.59 (0.60) |
| tripped section, displacement thickness against that measured behind the edge (Brooks et al. 1989), four speeds | **34 to 37 % less** |

**What the edges add**, E779A, J 0.71, no cavity, dB at 1 m, to turbulence of 5 % and of 1 % of the speed of advance (length 0.1 D):

| | 158 Hz | 631 Hz | 2.5 kHz | 10 kHz |
|---|---|---|---|---|
| full scale, 7.9 m, 1.6 1/s: turbulence 5 % | +0.1 | +0.6 | +1.7 | +2.3 |
| turbulence 1 % | +1.3 | +6.7 | +11.0 | +12.7 |
| model, 0.227 m, 25 1/s: turbulence 5 % | 0.0 | 0.0 | +0.8 | +3.1 |
| turbulence 1 % | 0.0 | +1.0 | +7.6 | +14.3 |

So they matter in quiet water and at high frequency; with a sheet cavity they do not: with the one of the example above the total stays the same to 0.1 dB. The example without a cavity, 300 m beside: 100.0 dB from the turbulence, 100.8 with the edges.

* **Panels:** 14, 20 and 40 along the chord instead of 28: up to 0.5 dB below 1 kHz, 1.6 dB at 10 kHz; 8 and 20 strips instead of 14: 0.5 dB.
* **Laminar or not** matters for models: tripped at 0.05 of the chord the model propeller is 4.5 dB louder at 20 to 80 Hz, 0.2 dB at 10 kHz; at full scale 0.5 dB, and 1.3 dB less at 10 kHz.
* **Separated ahead of the edge:** 9 % of the area of the blades of the model (near the hub), none at full scale. The method has no separated layers: the last values before are used.
* **None on the back of a strip with a cavity,** given or computed. A viscosity (`nu`) is needed.
* **Quasi-steady, no flow along the span:** no history of the layer in a wake field, no turning of the water by the revolution. Not checked against a measurement on a propeller.
* **Cost:** 0.5 s of 5 s in the example (720 steps of the run, 3 observers).

### Turbulence in the inflow

`propeller ... turbulence <w> <length>`: a sum of 600 frozen waves with von Karman's spectrum goes through the propeller with the water; the panel method gives the forces, the kernel the
sound. The inflow is a **model**, the answer of the blades is computed: several blades in one eddy, the finite, swept and thick blade, small distances, the free surface. What is between the tones of the signal is
the column `turbulence_panels` of `sound_broadband.dat`. **It is not compared with a measurement of the sound; there is none in water that we know of.** The one measurement of the thrust is not met, see below.
All numbers here: `fnpf-coral/acoustics/checks/12_*`, E779A at J 0.71, turbulence 5 % of the speed.

**How to use it.** Resolved are 10 steps per period, two of the widest strips and three of the longest panels per wave length at 0.7 R; the head of the file says up to which frequency. The default 120 steps reach 12 times the
shaft rate only, `steps 360 panels 28 20 8 wake_length 1 6` 9 blade rates of E779A. Ten revolutions or more: a third octave at the blade rate is known to 4.34/sqrt(0.23 f T) dB, 1.4 dB for 4 blades and 10 revolutions.

| the field | |
|---|---|
| energy in the waves against the spectrum | 1e-4 |
| variance in the three directions; covariances | equal to 0.6 %; below 0.5 % of w^2 |
| correlation along and across a line, 0.2 to 3 lengths, against von Karman | within 0.04, 3 seeds |
| divergence | 1e-6 of the gradient |

| a long wing in a sinusoidal gust, against Sears' function, k = pi f chord/U | k 1 | 3 | 6 | 10 | 17 |
|---|---|---|---|---|---|
| 2 % thick, 28 panels along the chord, 40 steps per period | +0.7 | +0.2 | +0.5 | -0.2 | -0.2 dB |
| the same, 10 steps per period | +1.8 | +0.8 | +1.6 | -0.1 | +0.3 dB |
| 12 % thick, 40 steps per period | -0.6 | +0.9 | +1.2 | -0.3 | -1.8 dB |

E779A at 9 blade rates is at k 17 (0.7 R). 14 panels: 1 dB more at k 3 and 6. Target from here on: 1 dB for a thin wing with 28 panels and 40 steps per period, met.

| change of a third octave from the blade rate on, thrust; plane of the disc | |
|---|---|
| 240, 160 against 360 steps, up to 6 and 4 blade rates | 0.5, 0.4; 0.4, 0.6 dB |
| 20, 14 against 28 panels along the chord | 0.1, 0.3; 0.3, 0.8 dB |
| 16, 12, 8 against 24 strips | 0.1, 0.2, 0.9; 0.1, 0.3, 1.0 dB |
| near wake of 2 against 1 revolution | below 0.1 dB |
| w = 0; ten times w | the tones without the word, to the last digit; +20.0 dB, to 0.1 |

**Against the strips of `acoustic/`** (Amiet, what `acoustic_broadband ... turbulence` uses), sound on the axis, mean from 2.5 blade rates on, length 0.08 D; 5 or 8 seeds, standard error 0.2 to 0.7 dB in a third octave:

| propeller | panels minus strips | minus strips across a swept edge |
|---|---|---|
| **E779A**, swept by 22 degrees at 0.74 R and 50 at 0.91 R, 2.5 to 8 blade rates | **-6.9 dB** | -3.2 dB |
| plates without sweep, chord 0.1 D | -1.2 dB | -1.2 dB |
| chord 0.35 D | -4.7 dB | -4.5 dB |
| chord 0.2 D, swept by 40 degrees | -6.4 dB | -2.9 dB |

* **The strips are too loud for wide and swept blades**, those of ships. Two reasons, both seen on their own: the sweep of the leading edge, which Amiet's strip does not know (taking speed and chord across the edge explains 3.5 dB), and
  the short blade: a wing that does not turn has 3.3 dB less than its strips at a span of 1.15 chords, 0.4 dB at 4 (k 1.5). The target, 3 dB, is met by narrow blades without sweep only. `acoustic/` is not changed.
* **Several blades in one eddy** (Z length/(J D) > 1): with a length of 0.4 D the thrust of E779A has a hump just above the blade rate and a gap at half of it. Strips correlated by the exact tensor of the turbulence (`12_correlated.h`, independent of
  the waves and the panels) have the same: blades together against blades on their own +2.5 dB at the blade rate, -13 dB at half of it. Panels minus these strips from 2.5 blade rates on: -0.5 to -1 dB for the narrow plate, -3.5 dB for E779A.
* **The one measurement in water is not met:** the thrust of Sevik's ten-bladed propeller behind two grids (NASA SP-304, 1974). Panels minus measurement: -6 to -10 dB away from the humps, -15 to -20 dB at them (at the first, 200 Hz, the panels have a hump of 2 and 4 dB
  instead of 10). Half or twice the length of the eddies does not help. The correlated strips give the same within 3 dB, so it is not the panels. The paper does not give the length, the sections and the hub, and its author reports a resonance of the blades in this
  range. This is no validation, neither for nor against; the strips of `acoustic/` are nearer (-3.4, -1.5 dB between the humps).

| as a load | |
|---|---|
| against the same built by hand (ramp, drift, shortest wave) | 2e-13 of the shaking |
| on a ship as in a tunnel; left-handed, the mirror image | thrust 1e-8, sound 2e-8; 1e-13 |
| restart, also of a ship that gets faster; 1 thread | the same to the last digit |
| a shear and a flow across as a gust and as the inflow, thrust of a blade | 9 % of its change apart: the hub |

* **The gust is on the blades only,** what flows into their open roots leaves evenly through the hub. With the gust on it too, a hub of 4 panels between two blades gives up to 2.4 dB more sound in the plane of the disc than one of 16 (2.5 to 4 blade rates); on the
  blades only the two agree to 0.3 dB, but for 1.8 dB in one third octave (0.63 blade rates). What is left out with it, the hub of 16 panels in the gust: up to 1.3 dB in the plane up to the blade rate, 0.5 dB elsewhere (one field, `12_hub.sh`).
* **The tones have a random part:** the density times 1/(time of the tones). Compare tones without the word.
* **A body that moves in waves** changes the sound of its propeller, and what that puts between the tones is in the column too.
* **Total with the strips:** if the same propeller has both, the total takes the panels as far as they go and the strips above, never both. With the 7 dB above, the level steps up there.
* **w and the length are yours,** the same over the disc; the level goes with w^2. Not in it: eddies stretched by the hull and by the suction of the propeller, turbulence that changes on its way.

44 deliberate errors in this part were each found by the test. **Cost:** 12.8 instead of 8.8 ms per step (`steps 360 panels 28 20 8 wake_length 1 6`, 10 threads, M4 Pro), 1 GB: 12 revolutions of a ship's propeller with 3 observers in 55 s.

### Steps, panels, distance, sampling: a ship's propeller

E779A with D 7.9 m, 1.6 rps, blade rate 6.4 Hz, wetted, in a smooth wake; five hydrophones that move with the ship, 10 to 1000 m away. Change of the level of the blade rate [dB], largest of the five:

| against the default (120 steps, 28 x 14 x 8 panels) | blade rate | twice, 100 m ahead / below / beside, wake with 3 % of its 8th harmonic |
|---|---|---|
| 60 steps | 0.70 | -1.4 / -4.2 / -1.2 |
| 240 steps | 0.20 | +0.2 / +0.9 / +0.2 |
| 20 x 10 panels | 0.28 | +0.4 / +2.4 / +1.4 |
| 40 x 20 panels | 0.20 | -0.2 / -0.4 / -0.7 |

* **A tone that the wake does not excite is not a result.** In the smooth wake twice the blade rate is 52 dB below the blade rate on the axis; it is what is left of rings of the blade that cancel, and changes by up to
  10 dB with the panels.
* **On the axis** the sound is that of the force of all panels on a ring, to 0.002 dB at the blade rate, 0.2 dB at twice that (default steps and panels, and finer). From 100 to 1000 m it follows the exact field to 0.03 dB.
* **Permeable surface against the blades,** radius 1.4 and 1.7: -0.56 to +0.52 dB at the blade rate, target 0.5 dB just missed; the radius changes it by 0.05 dB. Twice the blade rate: not usable (up to 11 dB).
* **Sampling of the hydrophones** (`acoustics ... sampling`) of 154, 200 and 1000 Hz instead of the 192 Hz of the propeller: blade rate 0.000 dB, twice that 0.03 dB; the third harmonic, more than 80 dB below the first, up to 1.2 dB.
* 1, 4 and 7 threads: all files the same bytes. Without `acoustics` 5.4 s instead of 5.5 s, no file of sound, the forces the same bytes.

## Cost

Default panels, 120 steps per revolution, Apple M4 Pro, 8 threads: 2 s for the start, 8 ms per step, 0.6 GB. Four
revolutions with 9 observers: 4 s; with a permeable surface (default, 6360 points) 8 s and 1.5 GB. 40 x 20 panels: 12 s, 1.8 GB. `propeller_open_water`, 7 points with 8 threads beside other runs: 37 s, with `performance` 41 s. A given
cavity: 7.7 instead of 4.4 ms per step (uniform inflow, without sound).

A computed cavity in a wake (E779A, sigma0 4.5), default panels, 3 revolutions without sound, 0.6 GB; the matrix of Newton's method is built and solved with all threads, with the same bytes for any number of them:

| threads | 1 | 4 | 8 | 14 |
|---|---|---|---|---|
| wetted | 16.9 s | 5.4 s | 3.0 s | 2.7 s |
| with the cavity | 22.0 s | 7.9 s | 5.4 s | 5.5 s |
| times | 1.3 | 1.5 | 1.8 | 2.0 |
| with p = pv on the blade (until 2026-12-29) | 19.0 s | 6.5 s | 4.1 s | 4.0 s |

The same bytes hold for `threads <n>`. The program built by the Makefile has OpenMP, with which Eigen opens threads of its own in products of matrices, as many as there are cores. They change the last digits (1e-11 in KT), and in an
unsteady computed cavity that grows: up to 0.004 in KT at single steps after two revolutions, 0.1 dB or less in the level (E779A, 600 steps, 12 x 8 panels). `OMP_NUM_THREADS=1` gives the same bytes everywhere, takes the same time for
one run and is needed when several runs share a machine.

12 instead of 11 iterations per step, and each costs more. With stronger cavitation (sigma0 2.5, 8 threads) 9.7 s, before 5.7 s; with 64 x 16 panels up to twice, with 96 along the chord four times as long as before.

In a
run coupled to REEF3D every rank computes the propeller, with that memory.

## Not covered

* **A given cavity** is where the file says, whether or not the pressure there is that of vapour, and its sound is as good as the
  file: a level follows the second derivative of the volume. Only on the back of the blades, ending on the blade.
* **The flow without sheets beside the one with them** (`propeller::keep_wetted`, switched on by `acoustic_broadband <p> tip_vortex`): the vortex from the tip needs the circulation that the
  sheets do not change. Both are solved in each step with the same matrices: 6.2 s against 6.5 s for one turn and a half with 24 x 10 panels, no measurable cost. In a restart file too.
* **A computed cavity** is a sheet, per strip on the back or on the face. No cavity of the tip or hub vortex, no clouds that separate from the sheet, no bubbles, no foam at the root; no effect
  of gas or nuclei, of the boundary layer only with `smooth`. On its surface dphi/dt is that on the blade, its slope and curvature are those along the strip. Expect the errors of the sections above: trends at the first and
  second harmonic of the blade rate, no levels; harmonics above are not to be used. A step without a full solution is counted (`_cavity_unsolved`) and goes on; a run stops where there is none at all (residual 0.05).
* Broadband sound: a potential flow with a smooth sheet has none, that of collapsing bubbles above all. In synthetic turbulence it has that of the leading edges at low frequency. `acoustic_broadband` puts models and an empirical level beside it. That of the cavity in the tip vortex is a fitted hump that a test on other conditions did not confirm (`acoustic/README.md`); that of blunt trailing edges (singing) is nowhere.
* Friction stays that of the wetted blade under a cavity.
* The roll-up of the wake; the contraction of the wake and the vortex at the nose only with `performance`, the viscous loss of lift only with `lift_loss`. Else the layers are for the sound and for the friction.
* Inflow from the resolved fluid of REEF3D: the wake field is a file and stays as it is. Its effect on the propeller's own
  suction (effective wake) is up to the user.
* A wake that moves with the unsteady flow, see above.
* Whether the wake field changes along the shaft as assumed: only the divergence is right, the measured plane does not tell more.
* Scattering and shielding by the hull; hub upstream of the propeller as in the file.
* Revolutions that change; the wake's pitch after the start, but for `in_waves`: there its shape is between shapes of three speeds (`follow`), the whole wake at once. Without it thrust and torque of KP505 vary 17 and 18 % too much when the speed changes slowly by 10 %, with it 1.6 %.
* The free surface at the propeller: a run with `in_waves` stops when the centre comes closer to it than 1.2 radii (air drawn in, a propeller that leaves the water).
* The state of the sound kernel is not in a checkpoint: after a restart the sound begins anew, in files of its own.

## May include from

`core`
