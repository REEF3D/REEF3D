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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef WAVE_LIB_SPECTRUM_H_
#define WAVE_LIB_SPECTRUM_H_

#include <string>

class lexer;
class fdm;
class ghostcell;

using namespace std;

class wave_lib_spectrum
{
public:
    wave_lib_spectrum();
    virtual ~wave_lib_spectrum();

    void irregular_parameters(lexer *);
    double wave_spectrum(lexer *, double);
    void wavepackets_parameters(lexer *);

    double PM(lexer *, double);
    double JONSWAP(lexer *, double);
    double Goda_JONSWAP(lexer *, double);
    double TMA(lexer *, double);
    double TMA_shape(lexer *, double);
    double Torsethaugen(lexer *, double);
    double spectrum_file(lexer *, double);

    void spectrum_file_read(lexer *);
    void spectrum_file_2d_read(lexer *);

    void amplitudes_irregular(lexer *);
    void amplitudes_focused(lexer *);

    void phases_irregular(lexer *);
    void phases_focused(lexer *);

    void directional_spreading(lexer *);
    double spreading_function(lexer *, double, double);

    void print_spectrum(lexer *);
    void print_amplitude_spectrum(lexer *);
    void print_components(lexer *);
    void print_spreading(lexer *);
    void print_spectrum_2d(lexer *);
    void print_components_2d(lexer *);

    // 2D spectrum to wave components (wave_lib_spectrum_swan.cpp): B 85 12, and B 85 11 with B 143 or B 144
    bool spec2d_active(lexer *);
    void spec2d_parameters(lexer *);

    double *Si, *Ai, *Li, *ki, *Ti, *wi, *ei, *ww, *cdf, *wee, *dee, *Sn;
    int NN, ND;
    double wp, ws, we, *dw;

    // directional spreading
    double *beta, *cosbeta, *sinbeta, *Dn, *Dcdf, *Ddee, *betat, *beta_n, *Di, *Di_n;
    double dbeta;

    // recon
    void recon_read(lexer *, ghostcell *);
    void recon_parameters(lexer *, ghostcell *);
    int wavenum;
    double ts, te;
    double **recon;
    bool recon_dir = false;  // waverecon.dat with a direction column (B 92 51, 52, 53)

private:
    double S, Sval, sigma, wD;
    double tma_scale = -1.0;  // B 85 22: factor that gives the TMA spectrum the input Hs, m0 = Hs^2/16
    double wL0, k0, S0;
    double s_f, G_0;
    double beta_J;

    int ptnum;
    int numcomp;

    // 2D spectrum file
    int ptnum_freq_2d;
    int ptnum_dir_2d;
    double *spectrum_2d_1d;  // Changed from 2D to 1D array for proper alignment
    double *freq_2d;
    double *dir_2d;

    double **spectrum;

    void spec2d_abort(lexer *, int, const std::string &);
};

#endif
