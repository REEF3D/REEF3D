# CORAL: prop/

Propellers in potential flow: geometry, a panel method in steady and in unsteady inflow, the wake field of a ship, and the
propeller as a load on a body. Its surfaces go to the sound kernel (`acoustic/`) through `io/coral_sound`.

**State:** without cavitation. Open water is compared with an experiment (E779A). The unsteady part is compared with exact
two-dimensional solutions and with itself, **not with an experiment**: the wake field and the pressures measured for this
propeller are not in the open report.

## Content

* `coral_prop_geometry.h/.cpp`, `prop_geometry`: the file of a propeller (format in the header), its sections, the grids of a blade
  and of the hub.
* `coral_prop_bem.h/.cpp`, `prop_bem`: Morino's method for the perturbation potential on one blade, its share of the hub and its wake,
  the others by symmetry (steady) or as unknowns of their own (unsteady).
* `coral_prop_flow.h/.cpp`, `propeller`: the wake's shape, friction, forces, `steady` and `start`/`step`; restart.
* `coral_prop_inflow.h/.cpp`, `prop_inflow`: a wake field from a file (format in the header).
* `coral_prop_load.h/.cpp`, `prop_load`: on a body or at rest; steps of a fixed angle whatever the time step of the run.

## Use

    rho 1025
    body ship ...
    propeller P body ship file e779a.txt hub 2.1 0 -3.9 rps 1.9 wake_field wake.txt thrust_deduction 0.18
    acoustics c0 1500 surface
    acoustic_observer H1 0 0 -100
    acoustic_observer H2 0 50 -20 moving ship

    propeller_open_water E file e779a.txt rps 11.79 nu 1.11e-6 J 0.3 1.1 9       # KT, KQ, efficiency

All keywords: `io/coral_input_prop.h`. A geometry to start from: `Regression/unit/coral_prop_e779a.txt`.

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
| 0.4 | 0.3456 | 0.3848 | -10 % | 0.547 | 0.640 | -14 % |
| 0.5 | 0.3109 | 0.3382 | -8 % | 0.513 | 0.572 | -10 % |
| 0.6 | 0.2736 | 0.2911 | -6 % | 0.473 | 0.504 | -6 % |
| 0.7 | 0.2338 | 0.2437 | -4 % | 0.426 | 0.435 | -2 % |
| 0.8 | 0.1914 | 0.1957 | -2 % | 0.371 | 0.364 | +2 % |
| 0.9 | 0.1467 | 0.1466 | 0 % | 0.308 | 0.290 | +6 % |
| 1.0 | 0.0996 | 0.0956 | +4 % | 0.235 | 0.212 | +11 % |

**KT is within 5 % from J 0.7 to 1.0, not below.** More panels do not change that (next table). At low J the leading-edge vortex and
the contraction of the wake are missing, which is the likely reason (not tested). The measured KT itself moves from 0.154 to 0.165 at
J 0.87 with the Reynolds number.

| panels along the chord x span | 16x14 | 24x14 | 36x14 | 54x14 | 80x14 | 28x10 | 28x20 | 28x28 |
|---|---|---|---|---|---|---|---|---|
| KT, J 0.88 (experiment 0.1566) | 0.1495 | 0.1543 | 0.1573 | 0.1590 | 0.1600 | 0.1585 | 0.1544 | 0.1537 |
| KT, J 0.6 (0.2911) | 0.2701 | 0.2728 | 0.2741 | 0.2749 | 0.2755 | | | |

At J 0.88, default 0.1558 / 10 KQ 0.3209: hub panels 5 to 14 +-0.1 %; near wake 1.5 to 6 revolutions 0.0 %; far wake 12 instead of 6 -0.1 %,
none +0.4 %; `tip` 0.9 / 0.97 -0.3 / -0.2 %; Morino's condition everywhere +1.5 %; no friction 0.1615 / 0.2849; **a wake with the
pitch of the inflow, not aligned: -4 %, at J 0.4 -21 %.**

### In time

| case | result |
|---|---|
| uniform inflow: change of KT | 1e-14 |
| in a wake field: harmonics that are not multiples of the 4 blades | 1e-4 of the 4th, falling with time |
| blade-rate KT x 1e4 with 48 / 72 / 96 / 144 steps per revolution (16 x 10 panels) | 71.2 / 65.7 / 63.7 / 62.3 |
| the same, 96 steps, 24 x 10 / 24 x 16 panels | 62.4 / 62.1 |
| on a ship in water at rest against a tunnel | thrust 2e-8, sound 1e-8 |
| left-handed in the mirrored wake field | the mirror image, 1e-13 |
| 1 thread against 4; restart | the same to the last digit |

The test (`Regression/unit/coral_prop_test.cpp`, 10 s) found each of 15 deliberate errors in the code (a sign, a term left out, the mirror, the
reaction on the ship, ...). It runs clean under the address and undefined-behaviour sanitizers.

### Sound: Bernoulli's pressure in the field against FW-H from the blades

Both from the same flow (uniform inflow, sound speed 1e5 m/s, first harmonic of the blade rate), in the plane of the propeller:

| r / R | 1.2 | 1.5 | 2 | 3 | 5 | ahead, x/R -2 |
|---|---|---|---|---|---|---|
| J 0.60 | -1.01 dB | -0.49 | -0.32 | -0.23 | -0.17 | +0.35 |
| J 0.88 | -0.45 dB | -0.17 | -0.09 | -0.05 | -0.02 | +0.12 |
| J 1.14 | -0.19 dB | -0.16 | -0.17 | -0.16 | -0.16 | -0.03 |

The second harmonic: up to 1.0 dB at J 0.60, 0.6 at 0.88, 0.9 at 1.14. **The difference grows with the load and towards the blades**, as the
quadrupoles and the wake that FW-H on the blades leaves out would do; more panels do not change it (36 x 20: 0.03 dB). **Beside the
slipstream (x/R 2, r/R 1.5) it is +3 dB**: there the pressure of the wake's vortices counts. Use observers outside of it.

E779A in a wake field (made up: 35 % less speed at the top), J 0.84, level of the blade rate in dB re 1 uPa:

| | 60 steps | 120 | 240 | 16 x 10 panels | 40 x 20 |
|---|---|---|---|---|---|
| 1 m ahead on the shaft | 107.9 | 107.2 | 107.0 | 107.5 | 107.1 |
| 1 m above | 104.1 | 103.9 | 103.9 | 104.2 | 103.8 |
| 0.3 m above | 132.5 | 132.4 | 132.4 | 132.6 | 132.2 |
| twice the blade rate, 1 m ahead | | 55.2 | 54.5 | 59.2 | **53.2** |
| twice the blade rate, 1 m above | | 67.7 | 67.7 | 70.0 | **66.7** |

**The first harmonic is converged to 0.2 dB, the second only to 1 to 2 dB** with the default panels. From 100 to 200 to 400 m the
level falls by 6.03 and 6.02 dB.

## Cost

Default panels, 120 steps per revolution, Apple M4 Pro, 8 threads: 2 s for the start, 8 ms per step, 0.6 GB. Four
revolutions with 9 observers: 5 s. 40 x 20 panels: 12 s, 1.8 GB. In a run coupled to REEF3D every rank computes the propeller, with that memory.

## Not covered

* Cavitation (sheet, tip vortex, hub vortex) and its sound; broadband sound.
* The contraction and the roll-up of the wake, the leading-edge vortex, viscous loss of lift: low J, see above.
* Inflow from the resolved fluid of REEF3D: the wake field is a file and stays as it is. Its effect on the propeller's own
  suction (effective wake) is up to the user.
* A wake field that is not free of divergence is taken as it is.
* Scattering and shielding by the hull; hub upstream of the propeller as in the file.
* Revolutions that change; the wake's pitch after the start.
* The state of the sound kernel is not in a checkpoint: after a restart the sound begins anew, in files of its own.

## May include from

`core`
