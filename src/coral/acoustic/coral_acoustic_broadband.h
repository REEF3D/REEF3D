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
// 1) section_noise: the force of a strip of a blade on the water across its chord, as a one-sided density [N^2/Hz] at the frequency f' of the
//    strip. It depends on the direction, for the chord is not small against the wave length. Returned as its root with a phase about the leading
//    edge, so that the sound along two paths can be added.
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
// 2) strip_sound: from the strips to the observer. Every strip is a point force at its leading edge that moves straight on while the sound
//    of a frequency forms (Amiet 1977: good for frequencies well above the shaft rate), with the near field:
//        4 pi p = { i w' n.r/(c0 r (1 - Mr)^2) + [n.r (1 - M^2) - n.M (1 - Mr)]/(r^2 (1 - Mr)^3) } F,  distance r and direction at emission
//    At the observer f = D f', D = (1 - Mo)/(1 - Mr) (Mo: of the observer along r), and the density over all angles, in the time of the observer,
//        S(f) = mean of |p/F|^2 S(f/D)/D^2                    (exponent 2: S. Sinayoko et al., Proc. R. Soc. A 469, 2013)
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

    // a piece of a blade
    struct sound_strip
    {
        Vec3 y = Vec3::Zero();                                  // its leading edge, in the middle of its span
        Vec3 v = Vec3::Zero();                                  // its velocity
        Vec3 W = Vec3::Zero();                                  // of the water over it, relative to it
        Vec3 e = Vec3::UnitX(), s = Vec3::UnitY();              // unit vectors: along the chord to the trailing edge, along the span
        double chord = 0.0, span = 0.0, thickness = 0.0;
        double place = 0.0;                                     // radius over that of the tip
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
        virtual std::complex<double> force(const sound_strip&, double f, double X, double Y, const sound_medium&) const = 0;
        // one line for the files: what it is, how good, and its limits for a blade with this strip in the middle, the blade rate [Hz] and the water
        // along the shaft [m/s]
        virtual std::string note(const sound_strip&, double, double) const {return "";}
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
        std::string note(const sound_strip&, double blade_rate, double along) const override;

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

    // int_0^x exp(-i t)/sqrt(2 pi t) dt
    std::complex<double> sound_fresnel(double x);

    // one-sided density [Pa^2/Hz] at an observer (x + v t), mean over each cell between two of the 'edges' [Hz], of what arrives there in the time
    // t0 < t <= t1. The strips at equal intervals that cover the angles of the blades evenly. Empty: nothing arrives in that time
    std::vector<double> strip_sound(const section_noise&, const sound_medium&, const std::vector<sound_strips>&, const Vec3 &x, const Vec3 &v,
                                    double t0, double t1, const std::vector<double> &edges);
}

#endif
