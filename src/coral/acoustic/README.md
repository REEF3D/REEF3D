# CORAL: acoustic/

The sound that moving surfaces radiate in water, by the acoustic analogy of Ffowcs Williams and Hawkings (FW-H) in the time
domain, and its levels and spectra. Nothing here knows where the pressures come from: a flow solver hands over its panels at
every time step.

**State:** the kernel and the spectra are complete and tested. In the CORAL input they are used for propellers (`prop/`) through
`io/coral_sound` (`acoustics`, `acoustic_observer`), and for permeable surfaces around them (`acoustic_permeable`).

## Content

* `coral_acoustic_kernel.h/.cpp`, `fwh_kernel`: Farassat's formulation 1A for impermeable surfaces (thickness and loading) and
  permeable ones (di Francescantonio), with all terms of the motion; transpiration (what comes out of an impermeable surface: a cavity on a
  blade) and small volumes with a force on the water (a cavity as a point); quadrupoles, the stress of the water in cells (Lighthill's
  tensor, `fwh_surface::quadrupole`). Several surfaces, each with signals of its own; moving
  observers; images for the free surface (weight -1) and a rigid bed (+1); the frame of a flow solver in which the water moves
  (`set_medium_velocity`); any step sizes; threads over the observers; ranks by summing. The equations are in the header.
* `coral_acoustic_spectrum.h/.cpp`: mean square and level (dB re 1 uPa), tones by least squares, power density (Welch), third
  octaves (base ten), and their files. The definitions are in the header.

## Use

    fwh_kernel k(1500.0, 1000.0, dto);                           // sound speed, density, observer time step
    const int blades = k.add_surface(fwh_surface::impermeable, np);
    const int o = k.add_observer(x);                             // or (x, v): moves with a ship
    k.add_mirror(o, z_surface, -1.0);
    for(...) k.step(t, panels);                                  // y, v, n, dS, p' (u for permeable surfaces) per panel
    double t0;
    const std::vector<double> p = k.complete_signal(o, t0);      // only times at which the sound of all panels has arrived
    const auto tones = sound_tones(p, t0, k.dt(), blade_frequency, 10);

* **Steps:** 10 source steps per period of the highest tone of interest (table below); 120 per revolution for the third blade
  frequency of a four-bladed propeller.
* **p' is without the hydrostatic pressure**, and from the full Bernoulli equation.
* **Do not add** the sound of a permeable surface to that of what is inside it, nor of nested surfaces, nor a cavity as transpiration to the
  same cavity as volumes.
* **Quadrupoles** are for what is outside of the surfaces: never add cells inside a permeable surface to its sound. T_ij = rho u_i u_j +
  (p' - c0^2 rho') d_ij with u relative to the water at rest; the cells may move and change their size as long as they fill the same water without
  gaps. No part of a CORAL run makes such cells: a flow solver or a check program does (`prop/README.md`, Quadrupoles).
* **A volume needs V and dV/dt**, and is differentiated once: twice makes noise of 1e-3 in V an error of 35 to 550 % (`prop/README.md`).
* **A closed permeable surface hears every net source inside.** An inflow that is not free of divergence makes a false monopole that is louder far
  away than the rest (up to 26 dB, `prop/README.md`).
* **Observers** need a distance of a few panel sizes: a panel is a point source at its centre.
* **Observer in motion:** its pressure is p'(x(t),t). Casalino (2003, eq. 26) has further thickness terms for this case, from a
  derivative along the observer's path; they are not used here. The exact fields below confirm that.

## Accuracy (`Regression/unit/coral_acoustic_test.cpp`)

Largest error of the signal over its largest value, amplitude and phase together; the inputs are exact fields of point sources
in motion, 40 steps per period of the highest frequency unless stated.

| case | error |
|---|---|
| order in panel size | 2.0 (1.3 %, 0.31 %, 0.08 % with 5, 10, 20 panels per m) |
| order in time step | 3.95 (0.40 %, 0.026 %, 0.0017 % with 10, 20, 40 steps per period) |
| monopole moving straight, Mach 0.02, 0.3, 0.6; observers ahead, behind, beside, with it, towards it | 2e-5 |
| frequency ahead and behind at Mach 0.3 | 1.4285 and 0.7690 (exact 1.4286 and 0.7692) |
| monopole in a circle, Mach 0.02 and 0.3, surface turning with it | 2e-5 |
| the same in a surface at rest | 2e-5 and 9e-5 |
| rigid oscillating sphere, impermeable, ka 0.1, 1, 3 | 1e-5 to 3e-5 |
| below a free surface, one observer moving | 3e-5 |
| water moving at Mach 0.3 against water at rest | the same to 3e-11 |
| random time steps, +-40 % | 5e-5 |
| 4 ranks, one without panels; 4 threads | 2e-15; bitwise |
| small volume at rest; moving straight, Mach 0.02 and 0.3; in a circle, Mach 0.02 and 0.3 | 2.5e-5; 2.5e-5, 2.6e-5; 4.3e-5, 5.9e-5 |
| the same with 20 steps per period, order | 5.2e-4, 3.1 |
| a force that turns, at a moving point: straight at Mach 0.3; in a circle, Mach 0.02 and 0.3 | 1.1e-5; 3.1e-6, 2.6e-5 |
| thickness noise of a pulsating sphere in a circle of 0.5 m against its volume, radius 0.04 m / 0.02 m | 2.5e-4 / 6.1e-5 |
| permeable surface against impermeable + transpiration | 2.5e-16 |
| point quadrupole, along the path / across it, Mach 0; 0.02 and 0.3 straight | 1.1e-6 / 9.8e-7; 1.3e-6 / 2.0e-6; 3.2e-6 / 4.7e-5 |
| any tensor, Mach 0, 0.02, 0.3; with 20 steps per period, order | 2.1e-5, 4.9e-5, 2.4e-5; 4.3e-4, 3.1 |
| the same 2000 m away against d2Q/dt2 along r alone | 3.7e-4 |
| sphere in surge: its surface + the stress up to a permeable surface around it, against that surface | 3.4e-7 (stress: 0.06 to 3 % of the sound) |

**The compact formula rho V''/(4 pi r) is for a volume at rest:** 3 m from a volume in a circle of 0.5 m at Mach 0.02 it is 6 % wrong.

18 deliberate errors in the kernel (a term left out, a wrong sign, the wrong boundary condition) were each found by the test, and 18 more in the
quadrupoles.

The unit test of the CFD kernel (`fwh_permeable` on the branch ahmet_dev, surface at rest) passes with this kernel behind the
same class, except the check that its order in time is between 1.8 and 2.3: it is 4.2 here. Error with 10, 20, 40 steps per
period: 6.5 %, 1.6 %, 0.41 % with the CFD kernel, 0.47 %, 0.025 %, 0.011 % with this one (the last is that of the panels).

Tones of four rotating blade forces at full scale (D 7.9 m, 1.6 rev/s, observer at 790 m), against 2880 steps per revolution:

| steps per revolution | BPF | 3 BPF | 5 BPF | 10 BPF |
|---|---|---|---|---|
| 72 | -0.01 dB | -0.45 dB | -3.01 dB | -9.47 dB |
| 120 | 0.00 dB | -0.06 dB | -0.45 dB | -5.88 dB |
| 240 | 0.00 dB | 0.00 dB | -0.03 dB | -0.45 dB |
| 360 | 0.00 dB | 0.00 dB | -0.01 dB | -0.09 dB |

The step size, not the kernel, limits the frequency range: 10 steps per period of a tone give 0.06 dB, 6 give 0.45 dB.

## Cost

12 ns per panel, observer point (mirrors count) and step on one thread of an Apple M4 Pro; 4.0 ns with 4 threads, 2.7 ns with
10. 4800 panels, 20 observers with mirrors, 5 revolutions of 120 steps: 1.4 s on one thread. Memory: 96 bytes per panel and
observer point (18 MB there) and the signals.

## Not covered

* Viscous stress. Quadrupoles outside of the surfaces unless cells are given.
* Scattering by a hull or a rudder; a free surface that is not flat; sound speed that varies.
* Observers in accelerated motion; restart from a checkpoint.
* Broadband sound: a spectrum of numerical noise is not one.

## May include from

`core`
