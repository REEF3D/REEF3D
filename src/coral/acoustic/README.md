# CORAL: acoustic/

The sound that moving surfaces radiate in water, by the acoustic analogy of Ffowcs Williams and Hawkings (FW-H) in the time
domain, and its levels and spectra. What a rigid hull does to this sound comes from a second solver, for the Helmholtz equation, by
the boundary element method (BEM) in the frequency domain. Nothing here knows where the pressures come from: a flow solver hands over
its panels at every time step.

**State:** the kernel, the spectra and the Helmholtz solver are complete and tested; no measurement of a ship with its hull was found. In the CORAL input they are used for propellers (`prop/`) through
`io/coral_sound` (`acoustics`, `acoustic_observer`, `acoustic_arc`), for permeable surfaces around them (`acoustic_permeable`), and with the hull of the ship (`acoustic_hull`). Broadband sound comes from
models beside them (`acoustic_broadband`): the leading edges in turbulence, the trailing edges and, empirical, sheet cavitation and the cavity in the vortex from the tip.

## Content

* `coral_acoustic_kernel.h/.cpp`, `fwh_kernel`: Farassat's formulation 1A for impermeable surfaces (thickness and loading) and
  permeable ones (di Francescantonio), with all terms of the motion; transpiration (what comes out of an impermeable surface: a cavity on a
  blade) and small volumes with a force on the water (a cavity as a point); quadrupoles, the stress of the water in cells (Lighthill's
  tensor, `fwh_surface::quadrupole`). Several surfaces, each with signals of its own; moving
  observers; images for the free surface (weight -1) and a rigid bed (+1); the frame of a flow solver in which the water moves
  (`set_medium_velocity`); any step sizes; threads over the observers; ranks by summing. The equations are in the header.
* `coral_acoustic_spectrum.h/.cpp`: mean square and level (dB re 1 uPa), tones by least squares, power density (Welch), third
  octaves (base ten), and their files. The definitions are in the header.
* `coral_acoustic_broadband.h/.cpp`: broadband sound of blades from models of a section, as densities, no signals. `section_noise`: what a mechanism has to
  give, the force of a strip or its share of a measured source level; `turbulence_noise`: Amiet's theory of a leading edge in turbulence; `trailing_noise`: his theory of a trailing edge below a turbulent boundary layer, with an empirical spectrum of the wall pressure; `cavitation_noise`: Brown's formula for sheet
  cavitation, empirical; `vortex_noise`: Bosschers' hump of the cavity in the vortex from the tip, empirical and not confirmed; `strip_sound`: from the strips of turning blades
  to an observer, the same for every mechanism. The equations are in the header.
* `coral_acoustic_scatter.h/.cpp`: the Helmholtz equation by a boundary element method (BEM): what a rigid body in the water (the hull of a ship) adds to the tones of
  sources near it. For each tone, with the wave number k = 2 pi f/c0: Laplacian(p) + k^2 p = 0 in the water, dp/dn = 0 on the body, p = 0 at the water surface (images), waves that
  only go out far away. Unknown: the pressure on the body, linear on each panel, equation at the centroids, full matrix, solved directly; with the term of Burton and Miller (1971)
  against the frequencies without a unique answer. `scatter_body`, `sound_harmonics` (the sound that arrives, from the kernel's panels, step by step), `sound_scatter`. The equations
  are in the header. In the CORAL input: `acoustic_hull`.

## Use

    fwh_kernel k(1500.0, 1000.0, dto);                           // sound speed, density, observer time step
    const int blades = k.add_surface(fwh_surface::impermeable, np);
    const int o = k.add_observer(x);                             // or (x, v): moves with a ship
    k.add_mirror(o, z_surface, -1.0);
    for(...) k.step(t, panels);                                  // y, v, n, dS, p' (u for permeable surfaces) per panel
    double t0;
    const std::vector<double> p = k.complete_signal(o, t0);      // only times at which the sound of all panels has arrived
    const auto tones = sound_tones(p, t0, k.dt(), blade_frequency, 10);

    const turbulence_noise g(0.45, 0.79);                        // rms velocity of a component [m/s], integral length [m]
    const std::vector<double> S = strip_sound(g, medium, strips, x, v, t0, t1, edges);     // Pa^2/Hz in every cell between the edges
    const cavitation_noise c(4, 7.9, 1.6);                       // blades, diameter [m], n [1/s]; the strips with their 'swept'
    const trailing_noise e;                                      // the strips with the boundary layers of their two sides, 'layer'

    const auto hull = std::make_shared<scatter_body>(polygons, true);        // below the water surface z = 0
    sound_harmonics h(hull, 1500.0, U, blade_frequency, 2, steps);           // U: of the water relative to the hull; 2 harmonics; equal steps in a revolution
    for(...) h.step(t, sources);                                 // y, and q, F of strength(kind, panel, U, c0, rho0), as the kernel has them
    const sound_scatter s(hull, h.wave_number(1));
    const auto p = s.at(h, 1, observers);                        // to be added to P of the tones without the hull: p(t) = Re(P e^{iwt})

* **Broadband sound is added as mean squares** per band to the tones and to other mechanisms, never as levels, never into a signal in time.
* **The turbulence is the user's.** Nothing in CORAL computes it: the panel method has none. The power goes with w^2: twice the intensity is 6 dB.
* **Steps:** 10 source steps per period of the highest tone of interest (table below); 120 per revolution for the third blade
  frequency of a four-bladed propeller.
* **Another step at the observers** than at the source is free: the kernel interpolates. From 8 values per period of a tone on it changes the tone by 0.003 dB, with 4 a weak one by up to
  1.8 dB (`acoustics ... sampling` stops below 8).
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

**Directivity:** a monopole and a dipole on a circle of 36 observers, 20 steps per period, follow the exact pattern to 0.005 dB, at k r 0.5 and 20 (fnpf-coral, `acoustics/checks/14_directivity.cpp`).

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

Tones by a second method, without time: a series of spherical waves for a turning source with harmonics (in the unit test). Four blades, 0.7 to 100 D away, 120 steps,
amplitude and phase, BPF / 2 BPF: forces 9e-5 / 1.5e-3 at Mach 0.02 and 0.3, order 4; volumes 3e-4 / 1.7e-3 at Mach 0.02, 3e-3 / 1e-2 (0.09 dB) at Mach 0.3, **order 2**:
the third derivative of the distance comes from five source times. The series against Gutin's formula: 7.5e-9. 8 deliberate errors were each found. The loads of a
propeller with panels: `fnpf-coral/acoustics/validation/04_tones`.

### A rigid body beside the sources: Helmholtz equation by BEM, `sound_scatter` (`Regression/unit/coral_scatter_test.cpp`)

Error of the level where it is within 20 dB of the largest one, against the exact series of spherical waves:

| case | error |
|---|---|
| half sphere in the water surface beside a point source, ka 1 / 2 / 4.49 / 5, 12 panels per wave length | 0.05 / 0.04 / 0.06 / 0.26 dB |
| the same with triangles, ka 2 | 0.04 dB |
| sphere in water without end, ka 1 / pi / 4.49: at the last two the plain equation has no unique answer | 0.06 / 0.07 / 0.08 dB |
| half sphere, ka 0.05 and 0.3, source 0.3 radii away: a hull at the blade rate | 0.004 dB |
| five blades that turn beside the half sphere, two harmonics, from the steps in time | 0.05 dB; 1.5 % of what the sphere adds |
| energy that arrives far away over that which the source gives, four bodies | 0.005 dB or less |
| ship moves / water moves | 1e-14 |

* **Steady loads.** The load of a blade that is steady turning with it is many times what sounds, and the body must not take its passing for a sound. Loads 50 times the unsteady ones, 0.05 radii
  from the half sphere: error of the blade rate 2.8, 0.8, 0.5, 0.3 % with 8, 12, 16, 24 panels on a quarter of a circle. Panels with a constant pressure gave 50 %, and twice the blade rate 40 dB too loud.
* **A body that blades turn close to must be round there, with panels at equal angles about the shaft.** A steady load that turns beside a round body makes no sound at the blade rate, and with
  equal angles the errors of the panels cancel too. The roots of the KCS's blades (r < 0.3 R) with the hull gave 114 dB beside a boss that the mesh closes with a wedge, 107 and 102 dB beside a round
  hub with 24 and 32 uneven panels around, 87 and 85 dB with equal angles; the whole propeller without the hull has 106 dB. `io/README.md` has the KCS.
* **Term with the derivative** (Burton and Miller's, against frequencies without a unique answer): without it the error at ka 4.507 is 2.0 dB, with it 0.08 dB.
* **Gradient of the pressure on a panel.** It counts in the sum at the observers: without it twice the blade rate of the turning blades is wrong by a factor 14 / 0.95 / 0.04 with 8 / 12 / 16 panels, with
  it 2.4 / 0.07 / 0.02. In the matrix it is neither better nor worse: without it the spheres have half the error, the energy at the KCS a slightly larger one (0.10 for 0.07 dB). It is in both.
* **Force close to the body** (ka 0.3, 16 panels on a quarter of a circle), error over the largest pressure: 0.3 % one panel away, 1.3 % at a quarter of a panel, 7 % at 0.02.
* **Observers close to the body** (half sphere, source 0.4 radii away, ka 0.3 and 2, 8 and 16 panels on a quarter of a circle): 0.06 dB or less from half a panel (its diagonal) on, 0.15 dB at a quarter.
* **Size:** 32 n^2 bytes for n panels (the matrix and its factors), for each frequency anew.
* **Planted errors:** 57, the unit test finds 51. The other six change nothing that can be seen: two are the variants of the last two points, one is a second guard of the same thing, one writes values
  that nobody reads, two are smaller than the error of the panels.
* **Not in it:** a hull that gives way or shakes, and broadband sound. Never add the pressures on the hull (`io/coral_hull_pressure`) as loading noise: they are the same thing.

### Broadband sound: a leading edge in turbulence

Against measurements, all with turbulence that was measured too; nothing is fitted here:

| measurement | mean | rms |
|---|---|---|
| section NACA 0012 in air, 40 to 165 m/s, 101 levels (Paterson and Amiet, NASA CR-2733, 1976), in the unit test | +1.7 dB | 2.3 dB |
| of these where f thickness/U < 0.5, 75 levels | | 1.7 dB |
| propeller in air, 2 blades, 0.30 m, 6000 1/min, behind a grid (Go et al., J. Sound Vib. 571, 118044, 2024), harmonics 3 to 20, 3 directions | -1.9 dB | 2.9 dB |
| the same, the authors' own theory (with the stretching of the eddies and the correlation of the blades) | -1.3 dB | 2.1 dB |
| **fluctuating thrust** (no sound) of a propeller in water, 10 blades, 0.20 m, two grids (Sevik, NASA SP-304, 1974), between the humps | -3.4, -1.5 dB | 6.3, 5.1 dB |
| the same, the author's own theory | -2.0, -0.9 dB | 4.8, 4.4 dB |

* **The propeller in air:** its chord is not published. It was scaled from a photograph, +-20 %: +-1 dB. Harmonics 3 to 10: -0.3 dB, 11 to 20: -3.1 dB.
* **The propeller in water is a weak check:** the length of the eddies is not in the paper (taken from the usual formula for grids), and its axis says dB re 1 lb where the
  author's own formula gives his curve only in N. The numbers above take N; with lb they are 13 dB lower.
* **Humps:** where an eddy is cut by more than one blade (blades x n x length/axial speed > 1) the sound has humps at the harmonics of the blade rate. The model has their
  mean only: at the first hump of the thrust above (1.6 and 2.1 blades) it is 14 to 17 dB too low, a part of which is a resonance of the blades there.
* **There is no measurement of the sound in water behind it.**
* **For wide or swept blades, those of ships, it is probably too loud:** the panel method in synthetic turbulence (`prop/README.md`, Turbulence in the inflow) gives 6.9 dB less for E779A, 1.2 dB less for a narrow blade without sweep. The strips
  know neither the sweep of the leading edge (3.5 of the 6.9 dB) nor the short span. The measurements above are of a section without sweep and of propellers with narrow blades. Nothing is corrected for it.

Against exact fields and other ways to the same number:

| case | error |
|---|---|
| spectrum in the force against the integral of von Karman's spectrum tensor | 1.8e-4 |
| Fresnel's integral | 7e-10 |
| the two forms of the lift where they meet (mu 0.4) | 1.5 dB apart |
| a force of random history that turns, the FW-H kernel in time against the formula: Mach 0.02; 0.3, water moving; 0.3, observer coming at Mach 0.1; 1 m from the circle; below a free surface | mean 0.0 to -0.2 dB, rms 0.2 to 0.4, largest 0.4 to 0.8 dB in a third octave |
| force and image at rest, close | 1.4e-7 |
| observer rising at Mach 0.27 below a free surface | 0.004 dB |
| 1 strip against 30; 3 cells per third octave against 300 | 1.7e-3; 9e-4 |

* **From twice the shaft rate on.** Below, a blade does not go straight on while the sound forms: at 1.75 times the shaft rate and Mach 0.3 the error is +2 to +5 dB. The
  output starts at the blade rate.
* **Thick sections** are up to 6 dB quieter than the model where f thickness/U > 0.5. The files say from which frequency on; in the measurements above it ends at 0.9.

26 deliberate errors in the model were each found by the test.

### Broadband sound: a trailing edge

`trailing_noise`: Amiet's theory (1976) turns the pressure that a turbulent boundary layer puts on the wall into sound at the edge. The spectrum of that pressure is an EMPIRICAL fit (Rozenberg, Robert and Moreau, AIAA J.
50, 2012), so is the length of the eddies along the span (Corcos). The layers come from outside (`prop/coral_prop_boundary.h`). Theory minus measurement, in air, digitised; nothing is fitted here
(`fnpf-coral/acoustics/checks/13_*`; in the unit test only the second section, with the layer of XFOIL: -2.7 dB, rms 3.4):

| measurement | mean | rms |
|---|---|---|
| **section NACA 0012, chord 0.30 m, tripped, 32 to 71 m/s**, 66 third octaves (Brooks, Pope and Marcolini, NASA RP-1218, 1989), layers computed from the panels | +0.6 dB | **2.7 dB** |
| the same section, chord 0.61 m, 69.5 m/s, 24 values (Brooks and Hodgson, J. Sound Vib. 78, 1981), layers from the panels | -1.9 dB | **3.0 dB** |
| the last one with the measured wall pressure instead of the fit: Amiet's step alone | +0.6 dB | 2.3 dB |
| wall pressure itself, 18 and 77 mm ahead of the edge, layers from the panels | -3.2, -2.8 dB | 3.5, 3.3 dB |
| propeller in air without turbulence, 2 blades, 0.30 m, 100 1/s, Reynolds number 1e5 (Go et al. 2024), 1 to 4 kHz, 3 directions, read by eye (+-2 dB) | **-19 to -8 dB** | |

* **No propeller confirms it.** The one measured is 8 to 19 dB louder. Its sections are not published (three guesses are within 1 dB of each other). The authors see two possible reasons
  for this sound: small eddies left in the stream, or the trailing edges themselves. If it is the edges, the model is that much too low at such small Reynolds numbers. Bubbles in a laminar layer and blunt edges are not in the model either.
* **There is no measurement in water behind it.**
* **Two errors cancel in part at the first section:** the computed layers are 34 to 41 % thinner than those measured just behind the edge, the fit makes more pressure than that of Goody (which gives -6.3 dB, rms 7.6 there).
* **A cambered section at 16 m/s** (figure 18 of Rozenberg et al.) is not used for the level: the band of its axis is not given. The theory is 14.7 dB below it, the curve of the authors 8 to 12 dB above ours.
* **Chords that are short against the sound wave,** as in water at low frequency: the theory lets the plate go on ahead without end. With a finite chord in water without compressibility (`13_short_chord`) the force is 2.1 dB smaller
  for reduced frequencies w b/U above 10, 1.5 dB at 2, 0.7 at 1. The model is that much too loud there. Nothing is corrected.
* **Not in it:** a blunt edge and its tone (singing), the tones of laminar layers, the sound of separated water, roughness. Where a layer separates ahead of the edge its last values before are used; the files say on what part of the blades.

| case | error |
|---|---|
| lift: its closed form against the integral over the chord | 3.0e-7 |
| the force against Amiet's formula by hand | 5.5e-8 |
| wall pressure: five curves drawn by its authors, read by eye; without a gradient against Goody's formula | 1.1 dB; 0.95 dB |
| the image of a free surface, against both paths by hand | 0.0004 dB |

19 deliberate errors in this model were each found by the test, 38 in the layers and in what lies between.

### Broadband sound: sheet cavitation, EMPIRICAL

`cavitation_noise` is a formula through measured levels (N. A. Brown), no model of the collapsing bubbles that make the sound. Two forms, chosen by the user on 28 December 2026: `propeller`
(the default), 163 + 10 log(Z D^4 n^3/f^2 a), as others quote it, below 10 kHz; `thruster`, 133 + 10 log(Z D^4 n^3/f a), Brown's own text of 1999, above 10 kHz, meant as an upper limit; a: part of the disc
swept with a sheet cavity. Brown's paper of 1976 was not available. Formula minus measurement, digitised; nothing is fitted here (`fnpf-coral/acoustics/validation/06_broadband`, `checks/11_*`, and in the unit test):

| measurement | `propeller` | `thruster` |
|---|---|---|
| models of an open propeller, uniform inflow, six facilities, six conditions, third octaves from 1 kHz as scaled to a ship, **sheets computed by CORAL** (Tani et al., Ocean Eng. 213, 107599, 2020), 440 values | **+12.7 dB, standard deviation 8.0** | +23.5 dB, 6.8 (193 values) |
| the same for each facility: SSPA, KRISO, NMRI, CNR-INM, UNIGE, MARIN | +3, +7, +11, +13, +17, +22 dB | +16 to +30 dB |
| two of the conditions, with the sheets that each facility saw | +7.8, +9.9 dB | |
| ducted thrusters of six ships, full scale, 10 kHz (Brown, Dynamic Positioning Conf. 1999, figure 1), a not known: the whole disc | **-4.4 dB, 3.1** | +5.6 dB, 3.1; above all six |

* **Correction of 2026-12-29:** +5.8 dB (standard deviation 8.0) stood here for the open propeller. That was 10 values with the sheets as seen, and the formula at the size of the ship against measurements that their authors had
  scaled to it. The law of the scaling holds the cavitation number and other powers of speed and diameter than the formula, so the formula belongs to the size of each test and is scaled as the measurement: +7.9 dB (8.8) for the same
  10 values. Put directly at the size of the ship it is +11.3 dB (7.6) with computed sheets: the error does not come from the scaling.
* **Most of it is the formula:** in the two conditions with observed sheets 8 and 10 dB are left with those. The computed sheets are too large and add 3 and 2 dB.
* **An order of magnitude,** not a prediction: too loud by about 13 dB for this open propeller, too low by 4 dB or more for ducted thrusters. No correction for its mean error: one propeller is not enough for that.
* **It does not know the cavitation number.** From step to step of the conditions the sound, scaled to a ship, rose by 3.6 to 10 dB; the formula at the size of the ship gives 0.3 to 3.2 dB, by the swept area only. Do not use it to compare
  cavitation numbers.
* **Panels:** with 28 x 14 there is no sheet, so no cavitation sound at all, in the condition with the smallest one (sigma_n 3.5), and up to 3.6 dB less in the others. 64 x 16 is within 0.3 dB of 96 x 16 and 64 x 24.
* **Nothing is counted twice** (checked in the files of whole runs): the total is the sum of its columns to the digits printed, each part alone is its column, a mechanism given twice is refused, also the two forms together, and the turbulence is
  that of the panels or that of the strips in every band. Resolved tones and turbulence of the panels end at n steps/10, this formula begins at 50 n, moved down to the edge of its third octave: below about 440 steps per turn they do not meet.
  With 600 steps the tones add 0.05 dB in one third octave.
* **For ducted thrusters `propeller` is too low**, even if the whole disc cavitates. `thruster` is the form for them.
* **Slope:** both are straight lines. Measured propellers fall with f^-1 to f^-2 above some kHz (Miglianti's thesis: mostly between -1 and -2 from 10 to 80 kHz).
* **Lowest frequency:** 50 times the shaft rate (`propeller`), 10 kHz (`thruster`), moved down to the edge of the third octave. Below lies the hump of the vortex from the tip, which is not in it (`tip_vortex`, next section). Without that, the
  total in the bands below is without cavitation: too low.
* **No sheet, no sound:** the vortex from the tip cavitates first and is heard before there is a sheet.

| case | error |
|---|---|
| a ring and two sectors of it, 1 km away, against the formula by hand | below 1e-4 dB |
| tips at Mach 0.3; observer going away at Mach 0.2 | below 1e-4; 0.007 dB |
| below a free surface, against both paths by hand | 0.004 dB |

The strips with a cavity share the level, so the sound knows where the cavities are: with the cavity only at the top, 3 m closer to the surface on a propeller of 7.9 m 6 m below it, there are 6.8 dB less at 20 Hz than for the same
part of the disc around the shaft. 39 deliberate errors here and in `prop/` and `io/` were each found by the tests.

### Broadband sound: the cavity in the vortex from the tip, EMPIRICAL AND NOT CONFIRMED

`vortex_noise` (`acoustic_broadband <P> tip_vortex`, off unless asked for) follows Bosschers (thesis, Twente 2018; J. Mar. Sci. Eng. 6(2), 49, 2018): the radius a of the cavity from the circulation at 0.95 R and a viscous core, then a hump at a frequency
~ n sigma_n^0.5/(a/D) with the shape of his figure 7.7. Changed on 2026-12-30, after the first version had failed its test (targets 5 dB and a third of an octave; it was +12.8, -9.1, +8.5 dB off):

* **Level from the energy of the cavity** (his section 8.3): rho^2 n^3 D^6 Z (a/D)^4 sigma_n. Before: his empirical (a/D)^6.
* **Circulation of the flow without sheets,** as he does. Before, computed sheets raised it by up to 15 %. With `cavitation` or `cavity` on the propeller's line a second flow without cavities runs beside the first one, with the same matrices; it does not touch the first one.
* **The two constants** are not published. Here: means over C1, C2, C5, C6 of the Princess Royal in five facilities.

Tested on data that had not been looked at: the same propeller behind wake screens (UNIGE) and at sea (`fnpf-coral/acoustics/validation/06c_tip_vortex_wake`; `inception` given; predictions stored first).

| | level | frequency |
|---|---|---|
| **test: wake screens, 6 conditions** | mean **-1.0 dB**, rms **3.6 dB** | mean -0.03, rms **0.70 octaves** (target 0.5: not met) |
| growth from sigma_n 3.7 to 1.9 | **7 and 9 dB too small** (target 5: not met) | computed 0.8 and 1.1 octaves down, measured 1.2 and 0.2 up |
| **test: sea, 3 speeds** | mean **+3.0 dB**, rms 4.4 dB | mean **+0.96 octaves** (target 0.333: not met); +0.14 where the measured hump is clear |
| round robin, 21 and 22 values, seen before | rms 5.2 dB (first version 8.8 dB) | rms 0.40 octaves |

* **Is it better than the first version?** Over the round robin yes, 5.2 instead of 8.8 dB. **On the new test no:** the old formula with the right circulation is 1.4 dB off there and its growth is right. All 27 tunnel values together: 4.9 against 7.8 dB. How the level grows with the cavity is open:
  the model has (a/D)^4 in the power, the round robin asks for ^3.5 (2.0 to 4.7 from facility to facility), the wake screens for ^6.8. The overall levels of a submarine (Strasberg, after Bosschers) do not decide it.
* **The measured frequency** behind the screens is in the third octave of 800 Hz of the model in five of six conditions, whatever sigma_n was. The authors name a vibration of a hydrophone's support at 730 Hz, weaker in the other hydrophones. Whether it makes the hump there is not known.
* **Use it for** the order of the level (5 dB) of a developed vortex of a propeller like this one, not for differences between conditions. Another propeller was never tested.
* **Give `inception`.** Without it the core is that of other propellers: the vortex begins at 0.79 times the measured cavitation number in uniform inflow (mean of 11), 1.04 times behind the wake screens (5 values), and some tests have no cavity where there was one.
* **Near its beginning the level is arbitrary:** the radius goes to 0 there. The file gives the change of the level for a beginning 10 % higher and lower.
* **Never added to Brown's formula,** which is through levels of whole propellers with their vortices: in every cell of the total the larger one counts.
* **Panels and steps:** 64 x 16 panels are within 0.4 dB of 64 x 24 and 0.1 dB of 96 x 16; twice the steps change 0.2 dB.
* A vortex that breaks up: C3 7 dB too loud, V4 behind the screens 1.5 and 4 dB too weak. Two propellers were not tested.

16 deliberate errors in the new parts were each found by the tests, and 19 in the first version.

## Cost

12 ns per panel, observer point (mirrors count) and step on one thread of an Apple M4 Pro; 4.0 ns with 4 threads, 2.7 ns with
10. 4800 panels, 20 observers with mirrors, 5 revolutions of 120 steps: 1.4 s on one thread. Memory: 96 bytes per panel and
observer point (18 MB there) and the signals.

Broadband: 0.3 us per strip, time and frequency on one thread, with a free surface: 0.24 s for 56 strips, 96 times and 148 frequencies per observer. Cavitation: a tenth of that.

## Not covered

* Viscous stress. Quadrupoles outside of the surfaces unless cells are given.
* A free surface that is not flat; sound speed that varies.
* Scattering (`sound_scatter`) is that of tones by one rigid body, the hull. Not in it: broadband sound, a hull that gives way or shakes, a sea bed, scattering by a rudder or by the blades, what the sound from
  the hull does to the blades. A rudder is a source of sound only.
* Observers in accelerated motion; restart from a checkpoint.
* Broadband sound of the vortex from the tip without a cavity in it (with one: a hump that was not confirmed, above); of trailing edges what is listed above. That of cavities is a level through measurements only: how bubbles collapse is not computed. A spectrum of
  numerical noise is not broadband sound. In the turbulence noise: humps, the sweep of the leading edge and the short blade (all three, at low frequency: `propeller ... turbulence`), eddies that are stretched ahead of a loaded propeller, eddies longer than a blade.

## May include from

`core`
