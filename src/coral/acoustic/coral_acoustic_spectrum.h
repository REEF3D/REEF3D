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
// REEF3D::CORAL: levels and spectra of a sound pressure signal p(t0 + m dt) [Pa], and their files.
//
//   mean square    of the signal without its mean (the steady pressure near a propeller is no sound)
//   level          10 log10(mean square / pref^2) [dB], pref = 1 uPa in water. Signals are added as pressures, before that
//   tones          a_m cos(2 pi m f1 t) + b_m sin(...), m = 0 .. nh, by least squares over the largest whole number of
//                  periods 1/f1 in the signal: exact for a signal of these tones, for any dt (no window, no leakage)
//   power density  one-sided [Pa^2/Hz], averaged over segments with a Hann window that overlap by half (Welch), scaled with
//                  the window's power: sum S df = mean square. Bins at m df
//   third octaves  base-ten bands (IEC 61260): centre 1000 10^(k/10) Hz, edges 10^(+-1/20) of it; the integral of the power
//                  density, each bin spread evenly over its width df. Only bands wider than 2 df and below fmax

#ifndef CORAL_ACOUSTIC_SPECTRUM_H_
#define CORAL_ACOUSTIC_SPECTRUM_H_

#include<string>
#include<vector>

namespace coral
{
    constexpr double sound_pref = 1.0e-6;               // reference pressure in water [Pa]

    double sound_mean_square(const std::vector<double> &p);
    double sound_level(double mean_square, double pref=sound_pref);     // -infinity for 0

    struct sound_tone
    {
        double f = 0.0;                                 // [Hz]
        double a = 0.0, b = 0.0;                        // cosine and sine part [Pa]
        double amplitude() const;                       // peak [Pa]
        double phase() const;                           // p = amplitude cos(2 pi f t + phase) [rad]
        double mean_square() const {return f > 0.0 ? 0.5*(a*a + b*b) : 0.0;}
    };
    // tones 0 .. nh of f1; throws if the signal is shorter than a period or nh f1 is not below 1/(2 dt)
    std::vector<sound_tone> sound_tones(const std::vector<double> &p, double t0, double dt, double f1, int nh);

    // tones of any frequencies f > 0 (all below 1/(2 dt)) and, as the first one, the mean, by least squares over the whole signal: exact for a signal of these tones. It must be as long as
    // some periods of the smallest distance between two of them
    std::vector<sound_tone> sound_tones(const std::vector<double> &p, double t0, double dt, const std::vector<double> &f);

    struct sound_density
    {
        double df = 0.0;                                // [Hz]
        int segments = 0;
        std::vector<double> S;                          // [Pa^2/Hz] at m df
        double mean_square() const;
    };
    sound_density sound_power_density(const std::vector<double> &p, double dt, int nseg);
    double sound_mean_square(const sound_density&, double f0, double f1);       // between two frequencies, each bin spread evenly over df

    struct sound_band {double fc = 0.0, f0 = 0.0, f1 = 0.0, mean_square = 0.0;};
    std::vector<sound_band> sound_third_octaves(const sound_density&, double fmax);
    std::vector<sound_band> sound_third_octaves(double from, double to);        // empty ones, from the one with 'from' in it to that of 'to'

    // text files with the units in the header; lines of numbers, throw if they cannot be written
    void write_sound_signals(const std::string &file, double t0, double dt, const std::vector<std::string> &names,
                             const std::vector<std::vector<double>> &p);
    void write_sound_tones(const std::string &file, const std::vector<sound_tone>&);
    void write_sound_density(const std::string &file, const sound_density&, double fmax);
    void write_sound_bands(const std::string &file, const std::vector<sound_band>&);
}

#endif
