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
Architect: Hans Bihs
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: broadband sound of blades from models of what happens on a section: spectra at an observer, no signals in time. The flow
// solvers here do not resolve these sources; what they compute must not be called broadband sound.
//
// Two parts, so that other mechanisms need only the first one again:
//
// 1) section_noise: what a strip of a blade does to the water. Either
//    force: across its chord, as a one-sided density [N^2/Hz] at the frequency f' of the strip. It depends on the direction, for the chord is not
//    small against the wave length. Returned as its root with a phase about the leading edge, so that the sound along two paths can be added; or
//    source: the same in all directions, as the density of p^2 r^2 [Pa^2 m^2/Hz] at the frequency f of the observer: a measured source level.
//
//    turbulence_noise: the leading edge in turbulence (R. K. Amiet, J. Sound Vib. 41, 1975; as in R. W. Paterson and R. K. Amiet, NASA
//    CR-2733, 1976): a flat plate, a gust that does not change while it passes, isotropic turbulence after von Karman,
//        S = 32 pi^4 rho^2 b^2 U d |L|^2 Phi(w/U, w Y/c0),    b = chord/2, d: span, w = 2 pi f'
//        Phi(kx, ky) = 4/(9 pi) w^2/ke^2 q/(1 + q)^(7/3),     q = (kx^2 + ky^2)/ke^2, ke = 0.7468/length
//    L: Sears' function with compressibility for mu = w b/(c0 (1 - M^2)) < 0.4, above that the plate that is long against the wave
//    (leading edge, and the correction of the trailing edge). Eddies longer than the blade, blades that cut the same eddy (humps at the
//    harmonics of the blade rate), the stretching of the eddies ahead of a loaded propeller and the thickness of the section (it weakens
//    the sound where f' thickness/U > 0.5) are not in it.
//
//    trailing_noise: the turbulence of the blade's own boundary layers as it passes the trailing edge (R. K. Amiet, J. Sound Vib. 47, 1976, with
//    the leading edge infinitely far ahead; as in S. Sinayoko et al. 2013): each side with the spectrum G of its wall pressure just ahead of the
//    edge, the two sides not correlated,
//        S = 2 b^2 d l |L|^2 (G1 + G2),    l = 0.62/(0.62^2 + (ky/kx)^2)/kx (Corcos), kx = w/(0.8 U), ky = w Y/c0
//        L: the pressure exp(-i kx x) of the wall and what the edge adds to it, over the chord
//    The force is at the trailing edge. EMPIRICAL is G: a fit through measured wall pressures under layers in a rising pressure (Y. Rozenberg,
//    G. Robert and S. Moreau, AIAA J. 50(10), 2012, equation 12), from the thicknesses and the friction of the layer, which must be given with
//    the strip (sound_layer; for propellers coral/prop/coral_prop_boundary.h):
//        G U/(tau^2 delta1) = 2 pi [2.82 D^2 (6.13 D^-0.75 + F)^A (4.2 P/D + 1)] q^2/[(4.76 q^0.75 + F)^A + (8.8 R^-0.57 q)^B],   q = w delta1/U
//        D = delta/delta1, A = 3.7 + 1.5 beta, F = 4.76 (1.4/D)^0.75 (0.375 A - 1), P = 0.8 (beta + 0.5)^0.75, B = min(3, 19 R^-0.5) + 7
//    beta: Clauser's parameter, here at most 21, the largest one of the fit, and 0 where the pressure falls: that is within 3 dB of Goody's spectrum
//    without a gradient (AIAA J. 42(9), 2004) below its steep end. Their tau is the largest shear stress in the layer; here that of the wall.
//    Laminar layers make no such sound. Not in it: blunt trailing edges and the singing of a wake, tones of laminar layers, separated flow, the
//    tip vortex, roughness. A chord that is short against the wave length feels its leading edge too: there S is 2.1 dB too large.
//
//    cavitation_noise: sheet cavitation. EMPIRICAL: a formula through measured levels of whole propellers (N. A. Brown), no theory of the
//    collapse of the bubbles, which is what sounds and which nothing here computes. Level of the source density, dB re 1 uPa^2 m^2/Hz, for Z
//    blades, diameter D [m], n revolutions per second, the part a of the disc that the blades sweep with a sheet cavity:
//        propeller   163 + 10 log10(Z D^4 n^3/f^2 a)     as quoted by S. Ekinci et al., Brodogradnja 61(4), 2010, and others, below 10 kHz
//        thruster    133 + 10 log10(Z D^4 n^3/f a)       N. A. Brown, Thruster noise, Dynamic Positioning Conf. 1999: ducted thrusters above
//                                                        10 kHz, meant as an upper limit
//    They are equal at 1 kHz. Not in them: the length and thickness of the cavity, the pressure (cavitation number), the wake, the hump of the
//    vortex from the tip at low frequencies: nothing is given below a lowest frequency.
//    The formula is linear in a: every strip with a cavity gets its share, where and when it has it. So the sound knows how deep the
//    cavities are (the image in a free surface); the sum is that of the formula.
//
//    vortex_noise: the hump at low frequencies from the vortex that leaves the tip of a blade with a cavity in it. EMPIRICAL (J. Bosschers, thesis,
//    Twente 2018, chapters 7 and 8; J. Mar. Sci. Eng. 6(2), 49, 2018), from the radius a of that cavity. The pressure at a is that of vapour in a
//    vortex of the circulation G bound at 0.95 R (largest one of a revolution, of the flow without sheets) with a core of radius c after Lamb and
//    Oseen, u = r/c, z = 1.2564:
//        s/2 (n D)^2 = (G/(2 pi c))^2 K(a/c),   K(u) = int_u^oo (1 - exp(-z x^2))^2/x^3 dx,   s = (static pressure - vapour)/(rho/2 n^2 D^2)
//    No cavity and no sound for s above that with K(0) = z ln 2. The core: 1.7 (Bosschers) times 0.6 % of R, measured close to the tip of P4119 (S.
//    Jessup 1989, after Bosschers), scaled with the chord C at 0.95 R and the Reynolds number Re there, c/C ~ (log Re)^-2.58 (Y. Shen et al. 2009); or
//    from the s at which the vortex of this propeller at this loading was seen to begin or to end. Density of p r, blades not correlated:
//        largest: 10 log10[rho^2 n^3 D^6 Z (a/D)^4 s] + A  dB re 1 uPa^2 m^2/Hz    at    fc = B n s^0.5/(a/D)
//        over fc: 0.8 sinc^2((x - 1)/0.664) for |x - 1| < 0.664, + 0.2 3 x^4/(1 + 2 x^6),   x = f/fc    (read from his figure 7.7)
//    The level is that of his section 8.3: the energy a^2 L s rho n^2 D^2 of a cavity of the length L ~ a, Z n times in a second, of which the part
//    n D s^0.5/c0 is heard, over a band as wide as fc. His other form, (a/D)^6 without s, was here first: it grows too fast (acoustics/validation/06b).
//    A and B are not published. Here: fitted to four conditions of one propeller in five facilities (README.md: what else they were compared with).
//    Brown's formula is that of whole propellers with their vortices: where both are given, the larger one counts, not the sum (io/coral_sound.h).
//
// 2) strip_sound: from the strips to the observer. Every strip is a point force at its leading edge that moves straight on while the sound
//    of a frequency forms (Amiet 1977: good for frequencies well above the shaft rate), with the near field:
//        4 pi p = { i w' n.r/(c0 r (1 - Mr)^2) + [n.r (1 - M^2) - n.M (1 - Mr)]/(r^2 (1 - Mr)^3) } F,  distance r and direction at emission
//    At the observer f = D f', D = (1 - Mo)/(1 - Mr) (Mo: of the observer along r), and the density over all angles, in the time of the observer,
//        S(f) = mean of |p/F|^2 S(f/D)/D^2                    (exponent 2: S. Sinayoko et al., Proc. R. Soc. A 469, 2013)
//    A source level goes with 1/r alone: what the motion does to it is in the measured level.
//    Different strips, blades and times are not correlated: their densities are added. A strip and its mirror image in a free surface are the
//    same source: their pressures are added, each with the times at which it arrives, with the phase between the two paths averaged over the
//    span of the strip and the width of the frequency cell. So the result does not depend on the number of strips or cells.
//
// How good it is: README.md.

#ifndef CORAL_ACOUSTIC_BROADBAND_H_
#define CORAL_ACOUSTIC_BROADBAND_H_

#include"coral/core/coral_types.h"
#include<complex>
#include<string>
#include<vector>

namespace coral
{
    // the water, and a plane z = mirror that reflects the sound times 'weight' (-1: free surface; 0: none)
    struct sound_medium
    {
        double c0 = 1500.0, rho = 1025.0;
        Vec3 U = Vec3::Zero();                                  // velocity of the water far away
        double mirror = 0.0, weight = 0.0;
    };

    // the turbulent boundary layer on one side of a strip just ahead of the trailing edge
    struct sound_layer
    {
        double U = 0.0;                                         // of the water outside it over the blade [m/s]; 0: there is none
        double delta = 0.0, delta1 = 0.0;                       // whole thickness, displacement thickness [m]
        double shear = 0.0;                                     // stress tau at the wall [Pa]
        double gradient = 0.0;                                  // beta = theta/tau dp/ds, theta: momentum thickness
        double scales = 0.0;                                    // R = delta tau/(rho U nu): its longest times over the shortest ones
        bool separated = false;                                 // ahead of the edge: the values are those there
    };

    // what leaves the tip of a blade
    struct sound_vortex
    {
        double circulation = 0.0;                               // bound to the blade at 0.95 R [m^2/s], of the flow without sheet cavities
        double chord = 0.0, U = 0.0;                            // there [m], velocity of the water over it [m/s]
    };

    // a piece of a blade
    struct sound_strip
    {
        Vec3 y = Vec3::Zero();                                  // its leading edge, in the middle of its span
        Vec3 v = Vec3::Zero();                                  // its velocity
        Vec3 W = Vec3::Zero();                                  // of the water over it, relative to it
        Vec3 e = Vec3::UnitX(), s = Vec3::UnitY();              // unit vectors: along the chord to the trailing edge, along the span
        double chord = 0.0, span = 0.0, thickness = 0.0;
        double place = 0.0;                                     // radius over that of the tip
        double swept = 0.0;                                     // its ring over the disc and the number of blades while there is a sheet cavity on it,
                                                                // else 0: the sum over all strips, averaged over a revolution, is a
        sound_layer layer[2];                                   // face, back: only for mechanisms that need them (of_layer)
        sound_vortex vortex;                                    // of the last strip of a blade
    };
    // all of them at a time
    struct sound_strips {double t = 0.0; std::vector<sound_strip> s;};

    class section_noise
    {
    public:
        virtual ~section_noise() = default;
        virtual std::string name() const = 0;                   // one word
        // root of the density of the force [N/Hz^0.5] at the frequency f of the strip, towards an observer at X along the chord and Y along
        // the span, over the distance: Amiet's x/sigma and y/sigma, (e.r + M)/(1 - Mr) and s.r/(1 - Mr)
        virtual std::complex<double> force(const sound_strip&, double, double, double, const sound_medium&) const {return 0.0;}
        // or root of the density of p r [Pa m/Hz^0.5] at the frequency f of the observer
        virtual double source(const sound_strip&, double) const {return 0.0;}
        virtual bool of_cavity() const {return false;}          // nothing without a sheet cavity
        virtual bool of_layer() const {return false;}           // needs sound_strip::layer, turbulent from this part of the chord on:
        virtual double trip() const {return -1.0;}              // < 0: where they become it by themselves
        virtual bool of_vortex() const {return false;}          // needs sound_strip::vortex, the strongest one of a revolution for all blades
        // one line for the files: what it is, how good, and its limits for a blade with this strip in the middle, the blade rate [Hz], the water
        // along the shaft [m/s] and the part of the disc swept with a cavity
        virtual std::string note(const sound_strip&, double, double, double) const {return "";}
    };

    class turbulence_noise : public section_noise
    {
    public:
        turbulence_noise() = default;
        turbulence_noise(double w, double length) {table_ = {{0.0, w, length}};}
        // lines: r/R, w [m/s], length [m]; # comment
        bool read(const std::string &file, std::string &msg);

        std::string name() const override {return "turbulence";}
        std::complex<double> force(const sound_strip&, double f, double X, double Y, const sound_medium&) const override;
        std::string note(const sound_strip&, double blade_rate, double along, double swept) const override;

        double velocity(double place) const {return at(place, 1);}      // rms of one component
        double length(double place) const {return at(place, 2);}        // integral length scale along the flow
        double span_scale = 1.0;                                // length across the flow over that of isotropic turbulence

        enum plate {automatic, compact, long_plate};
        static std::complex<double> lift(double K, double M, double X, plate=automatic);     // L; K = w b/U

    private:
        double at(double place, int column) const;              // linear between the radii, constant outside
        struct row {double q[3];};
        std::vector<row> table_;
    };

    class trailing_noise : public section_noise
    {
    public:
        explicit trailing_noise(double trip=-1.0);

        std::string name() const override {return "trailing_edge";}
        std::complex<double> force(const sound_strip&, double f, double X, double Y, const sound_medium&) const override;
        bool of_layer() const override {return true;}
        double trip() const override {return trip_;}
        std::string note(const sound_strip&, double blade_rate, double along, double swept) const override;

        static double wall_pressure(const sound_layer&, double f);      // G, one-sided [Pa^2/Hz]
        static std::complex<double> lift(double K, double M, double X, double Y);       // L about the trailing edge; K = w b/U

    private:
        double trip_;
    };

    class cavitation_noise : public section_noise
    {
    public:
        enum formula {propeller, thruster};
        // nothing below 'from' [Hz], moved down to the edge of its third octave; 0: 50 n for propeller (above the hump of the tip vortex), 10 kHz for
        // thruster
        cavitation_noise(int blades, double D, double n, formula=propeller, double from=0.0);

        std::string name() const override {return "cavitation";}
        double source(const sound_strip&, double f) const override;
        bool of_cavity() const override {return true;}
        std::string note(const sound_strip&, double blade_rate, double along, double swept) const override;

        double level(double f, double a) const;                 // of the formula [dB re 1 uPa^2 m^2/Hz], also below from()
        double from() const {return from_;}

    private:
        formula kind_;
        double q_, from_;                                       // Z D^4 n^3
    };

    class vortex_noise : public section_noise
    {
    public:
        // pressure: static one at the shaft minus that of vapour [Pa]; inception: s at which the vortex begins at this loading, 0: from the core
        vortex_noise(int blades, double D, double n, double rho, double nu, double pressure, double inception=0.0);

        std::string name() const override {return "tip_vortex";}
        double source(const sound_strip&, double f) const override;
        bool of_vortex() const override {return true;}
        std::string note(const sound_strip&, double blade_rate, double along, double swept) const override;

        struct cavity {double core = 0.0, inception = 0.0, radius = 0.0, f = 0.0, level = 0.0;};    // radius 0: none; f, level: of the hump
        cavity of(const sound_vortex&, double inception=1.0) const;     // inception: times this one
        double number() const {return s_;}                      // s

        static double deficit(double u);                        // K
        static double shape(double x);

        static constexpr double A = 144.8, B = 0.0496;

    private:
        double Z_, D_, n_, rho_, nu_, s_, begin_;
    };

    // int_0^x exp(-i t)/sqrt(2 pi t) dt
    std::complex<double> sound_fresnel(double x);

    // one-sided density [Pa^2/Hz] at an observer (x + v t), mean over each cell between two of the 'edges' [Hz], of what arrives there in the time
    // t0 < t <= t1. The strips at equal intervals that cover the angles of the blades evenly. Empty: nothing arrives in that time
    std::vector<double> strip_sound(const section_noise&, const sound_medium&, const std::vector<sound_strips>&, const Vec3 &x, const Vec3 &v,
                                    double t0, double t1, const std::vector<double> &edges);
}

#endif
