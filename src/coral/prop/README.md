# CORAL: prop/

Propellers in potential flow: geometry, a panel method in steady and in unsteady inflow, the wake field of a ship, and the
propeller as a load on a body. Its surfaces, and permeable ones around it, go to the sound kernel (`acoustic/`) through `io/coral_sound`.

**State:** cavitation only as a sheet that is given (from an experiment or another code), not computed. Open water is compared with an experiment (E779A). The unsteady part is compared with exact
two-dimensional solutions and with itself, **not with an experiment**: the wake field and the pressures measured for this
propeller are not in the open report. The permeable surface is a check of the method against itself, no comparison with an experiment. **Every cavity in the tests is made up.**

## Content

* `coral_prop_geometry.h/.cpp`, `prop_geometry`: the file of a propeller (format in the header), its sections, the grids of a blade
  and of the hub.
* `coral_prop_bem.h/.cpp`, `prop_bem`: Morino's method for the perturbation potential on one blade, its share of the hub and its wake,
  the others by symmetry (steady) or as unknowns of their own (unsteady).
* `coral_prop_flow.h/.cpp`, `propeller`: the wake's shape, friction, forces, `steady` and `start`/`step`; restart.
* `coral_prop_inflow.h/.cpp`, `prop_inflow`: a wake field from a file (format in the header), continued ahead and behind free of divergence.
* `coral_prop_permeable.h/.cpp`, `prop_permeable`: pressure and velocity of the same flow on a closed cylinder around the propeller.
* `coral_prop_cavity.h/.cpp`, `prop_cavity`: the file of a given sheet cavity (format in the header); `prop_sheet`: its sources and volumes on
  the grid of a blade.
* `coral_prop_load.h/.cpp`, `prop_load`: on a body or at rest; steps of a fixed angle whatever the time step of the run.

## Use

    rho 1025
    body ship ...
    propeller P body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt thrust_deduction 0.18
    acoustics c0 1500 surface
    acoustic_observer H1 0 0 -100
    acoustic_observer H2 0 50 -20 moving ship
    acoustic_permeable S propeller P                                         # optional: radius 1.4, x/R -2.3 to 1, 4 caps

    propeller Q body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt cavity cavity.txt     # with a given cavity

    propeller_open_water E file e779a.txt rps 11.79 nu 1.11e-6 J 0.3 1.1 9       # KT, KQ, efficiency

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
* **First row of the wake in parts** that grow from half a panel, with a strength linear in time. With one row of a mean strength
  the error went with dt^0.65.
* **The trailing edge is made sharp** (`sharp 0.95` in the file): potential flow cannot leave a round one.
* **Wake:** helices, the pitch per radius from the velocities in the wake (up to 6 repetitions at the start, then kept). No contraction,
  no roll-up.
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
* **It grows over the first revolution**, so the start is no blow; sound is evaluated after it.
* **Friction:** drag of the sections by the line of ITTC 1978, in the forces only. No viscous loss of lift.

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
the contraction of the wake are missing, which is the likely reason (not tested). The measured KT itself moves from 0.154 to 0.165 at
J 0.87 with the Reynolds number.

| panels along the chord x span | 16x14 | 24x14 | 36x14 | 54x14 | 80x14 | 28x10 | 28x20 | 28x28 |
|---|---|---|---|---|---|---|---|---|
| KT, J 0.88 (experiment 0.1566) | 0.1489 | 0.1537 | 0.1567 | 0.1584 | 0.1594 | 0.1572 | 0.1542 | 0.1537 |
| KT, J 0.6 (0.2911) | 0.2701 | 0.2728 | 0.2741 | 0.2749 | 0.2755 | | | |

At J 0.88, default 0.1552 / 10 KQ 0.3200: hub panels 5 to 14 +-0.2 %; near wake 1.5 to 6 revolutions 0.1 %; far wake 12 instead of 6 -0.1 %,
none +0.5 %; `tip` 0.9 / 0.97 -0.3 / -0.2 %; Morino's condition everywhere +1.5 %; no friction 0.1609 / 0.2840; **a wake with the
pitch of the inflow, not aligned: -4 %, at J 0.4 -21 %.**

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

The test (`Regression/unit/coral_prop_test.cpp`, 30 s) found each of 15 deliberate errors in the code (a sign, a term left out, the mirror, the
reaction on the ship, ...), of 22 in the permeable surface and the inflow and of 24 in the cavity. It runs clean under the address and undefined-behaviour sanitizers.

### Sound: Bernoulli's pressure in the field against FW-H from the blades

Both from the same flow (uniform inflow, sound speed 1e5 m/s, first harmonic of the blade rate), in the plane of the propeller:

| r / R | 1.2 | 1.5 | 2 | 3 | 5 | ahead, x/R -2 |
|---|---|---|---|---|---|---|
| J 0.60 | -0.94 dB | -0.41 | -0.26 | -0.17 | -0.13 | +0.34 |
| J 0.88 | -0.38 dB | -0.13 | -0.06 | -0.02 | -0.01 | +0.12 |
| J 1.14 | -0.15 dB | -0.16 | -0.16 | -0.16 | -0.15 | 0.00 |

The second harmonic: up to 0.9 dB at J 0.60, 0.4 at 0.88, 0.3 at 1.14. **The difference grows with the load and towards the blades**, as the
quadrupoles and the wake that FW-H on the blades leaves out would do; more panels do not change it (36 x 20: 0.04 dB). **Beside the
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
large as the spacing; the blades alone are up to 0.3 dB (4 to 5 %) off.** So what FW-H on the blades leaves out in uniform inflow is the
quadrupoles close to them. At J 0.88: -0.01 dB, blades up to -0.07. The second harmonic: -0.11 dB in the plane with 60 points per ring, -0.56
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
  propeller with 40 x 20 panels), and that does not go away with the steps, the panels or the distance. The sheets of the wake stay where they
  are put instead of moving with the flow, so they carry a force that no blade has. In an unsteady inflow without vorticity (a source ahead of
  the propeller) the difference is -1.5 to +2.6 dB, 22 to 41 % of the sound of the blades, and with the force on the sheets added to the blades 8
  to 18 %. In the wake field with vorticity that does not explain it (11 to 23 % left), and Bernoulli's pressure is not exact there. **Take the
  difference as the uncertainty of the model, and the sound of the blades as the result.**
* Harmonics below 1e-3 of the first are not reliable: in a run of 1 m distance the third is 24 dB from the blades and 39 dB from a surface
  of 120 points.
* A tunnel, the left-handed mirror image and a ship in water at rest give the same sound from it, 1e-10 and 4e-5.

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

## Cost

Default panels, 120 steps per revolution, Apple M4 Pro, 8 threads: 2 s for the start, 8 ms per step, 0.6 GB. Four
revolutions with 9 observers: 4 s; with a permeable surface (default, 6360 points) 8 s and 1.5 GB. 40 x 20 panels: 12 s, 1.8 GB. A given
cavity: 7.7 instead of 4.4 ms per step (uniform inflow, without sound). In a
run coupled to REEF3D every rank computes the propeller, with that memory.

## Not covered

* **Computed cavitation.** A given cavity is where the file says, whether or not the pressure there is that of vapour, and its sound is as good as the
  file: a level follows the second derivative of the volume. Only on the back of the blades, ending on the blade; no tip or hub vortex.
* Broadband sound, that of collapsing bubbles above all: a potential flow with a smooth sheet has none.
* Friction stays that of the wetted blade under a cavity.
* The contraction and the roll-up of the wake, the leading-edge vortex, viscous loss of lift: low J, see above.
* Inflow from the resolved fluid of REEF3D: the wake field is a file and stays as it is. Its effect on the propeller's own
  suction (effective wake) is up to the user.
* A wake that moves with the unsteady flow, see above.
* Whether the wake field changes along the shaft as assumed: only the divergence is right, the measured plane does not tell more.
* Scattering and shielding by the hull; hub upstream of the propeller as in the file.
* Revolutions that change; the wake's pitch after the start.
* The state of the sound kernel is not in a checkpoint: after a restart the sound begins anew, in files of its own.

## May include from

`core`
