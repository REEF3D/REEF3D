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

#ifndef WAVE_LIB_H_
#define WAVE_LIB_H_

#include <vector>

class lexer;
class fdm;
class ghostcell;
class field;

//  a wave as a sum of harmonics of one phase theta = k x - omega t + phase0 (x the cached coordinate, the
//  direction of the wave in cosg, sing), for an evaluation outside the library (the NHFLOW device, A 500):
//      eta = sum_n E[n] cos(n theta)
//      u_h = sum_n A[n] cosh(n k (depth + z))/cosh(n k depth) cos(n theta),   u = cosg u_h, v = sing u_h
//      w   = sum_n A[n] sinh(n k (depth + z))/cosh(n k depth) sin(n theta)
//  n = 1 .. nh
struct wave_harm
{
    int nh = 0;
    double k = 0.0, omega = 0.0, phase0 = 0.0, depth = 0.0, cosg = 1.0, sing = 0.0;
    double E[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double A[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
};

// a first-order irregular wave as its components (wave_lib_irregular_1st, the NHFLOW device: nhflow_device_waves.h):
// eta = sum A cos(k (cosb x + sinb y) - w t - e), u, v, w with the cosh and sinh ratios of the depth d; the
// velocities times mu, mv (cos and sin of the direction B 105 without spreading, B 130 0; else 1)
struct wave_irr
{
    int M = 0;
    double d = 0.0, mu = 1.0, mv = 1.0;
    std::vector<double> k, w, e, A, cb, sb;
};

using namespace std;

class wave_lib
{
public:
    virtual double wave_u(lexer *, double, double, double) = 0;
    virtual double wave_u_space_sin(lexer *, double, double, double, int) = 0;
    virtual double wave_u_space_cos(lexer *, double, double, double, int) = 0;
    virtual double wave_u_time_sin(lexer *, int) = 0;
    virtual double wave_u_time_cos(lexer *, int) = 0;

    virtual double wave_v(lexer *, double, double, double) = 0;
    virtual double wave_v_space_sin(lexer *, double, double, double, int) = 0;
    virtual double wave_v_space_cos(lexer *, double, double, double, int) = 0;
    virtual double wave_v_time_sin(lexer *, int) = 0;
    virtual double wave_v_time_cos(lexer *, int) = 0;

    virtual double wave_w(lexer *, double, double, double) = 0;
    virtual double wave_w_space_sin(lexer *, double, double, double, int) = 0;
    virtual double wave_w_space_cos(lexer *, double, double, double, int) = 0;
    virtual double wave_w_time_sin(lexer *, int) = 0;
    virtual double wave_w_time_cos(lexer *, int) = 0;

    virtual double wave_eta(lexer *, double, double) = 0;
    virtual double wave_eta_space_sin(lexer *, double, double, int) = 0;
    virtual double wave_eta_space_cos(lexer *, double, double, int) = 0;
    virtual double wave_eta_time_sin(lexer *, int) = 0;
    virtual double wave_eta_time_cos(lexer *, int) = 0;

    virtual double wave_fi(lexer *, double, double, double) = 0;
    virtual double wave_fi_space_sin(lexer *, double, double, double, int) = 0;
    virtual double wave_fi_space_cos(lexer *, double, double, double, int) = 0;
    virtual double wave_fi_time_sin(lexer *, int) = 0;
    virtual double wave_fi_time_cos(lexer *, int) = 0;

    // second-order moving-paddle BC terms Q = X_z*phi_z - X*phi_xx at x=0
    // for piston/flap wavemakers (z relative to still water level)
    virtual double wave_paddle_Q(lexer *, double) { return 0.0; }

    // active absorption at the wavemaker (FNPF B 98 4/7): linear surface elevation of the paddle signal at
    // distance x0 from the paddle (progressive and evanescent modes), the target the computed surface is
    // compared with; wave_arc(): this wave theory provides it
    virtual double wave_eta_arc(lexer *, double) { return 0.0; }
    virtual bool wave_arc() { return false; }

    // one-time set-up of the 2nd-order correction (B113) and moving-paddle terms (B119)
    // for piston/flap wavemakers; depth = still-water depth at the paddle
    virtual void wavemaker_setup(lexer *, ghostcell *, double) {}

    virtual void parameters(lexer *, ghostcell *) = 0;
    virtual void wave_prestep(lexer *, ghostcell *) = 0;

    // ---- cached-point evaluation ------------------------------------------
    // The relaxation-zone cells are fixed, so iowave registers their
    // horizontal coordinates once (wave_cache_points) and afterwards evaluates
    // by cell index. The defaults simply call the plain functions at the
    // stored coordinates, so every wave type works unchanged;
    // wave_lib_irregular_1st overrides them with precomputed spatial phases.
    // checkpoints (P 48, I 45): the state of the library that carries over to the next step (cached
    // evaluation), local to the rank
    virtual void ckpt_state(std::vector<double> &) {}
    virtual void ckpt_restore(const std::vector<double> &, size_t &) {}

    virtual void wave_cache_points(lexer *, const std::vector<double> &x, const std::vector<double> &y)
    {
        cache_x = x;
        cache_y = y;
    }

    // points of several ranks in one cache (iowave: the wave generation spread over the ranks): the rank
    // of each registered point, set by the caller around wave_cache_points (nullptr: one rank). Points of
    // different ranks never share state (the groups of wave_lib_zgroup).
    const std::vector<int> *cache_tag = nullptr;

    // the points of the cache that share state over the steps (a group: their results depend on the
    // values asked for the other points of the group); default: none, every point its own group
    virtual void wave_cache_groups(std::vector<int> &g) const
    {
        g.resize(cache_x.size());
        for(size_t q = 0; q < g.size(); ++q)
            g[q] = int(q);
    }

    // the wave as harmonics (wave_harm); false if the library is not of this form
    virtual bool wave_harmonics(wave_harm &) const { return false; }

    // the wave as components of a first-order irregular sea (wave_irr); false if the library is not of this form
    virtual bool wave_irregular(wave_irr &) const { return false; }

    virtual double wave_eta_c(lexer *p, int q) { return wave_eta(p, cache_x[q], cache_y[q]); }
    virtual double wave_fi_c(lexer *p, int q, double z) { return wave_fi(p, cache_x[q], cache_y[q], z); }
    virtual double wave_u_c(lexer *p, int q, double z) { return wave_u(p, cache_x[q], cache_y[q], z); }
    virtual double wave_v_c(lexer *p, int q, double z) { return wave_v(p, cache_x[q], cache_y[q], z); }
    virtual double wave_w_c(lexer *p, int q, double z) { return wave_w(p, cache_x[q], cache_y[q], z); }

    virtual void wave_uvw_c(lexer *p, int q, double z, double &u, double &v, double &w);

    // eta at one point for the times tv (iowave::timeseries, REEF3D_Log-Wave); the default
    // evaluates wave_eta at each time, the 2nd-order theories use their cached evaluation
    virtual void wave_eta_series(lexer *p, double x, double y, const std::vector<double> &tv, std::vector<double> &ev);

    // ---- waves on a background (iowave, B 530) ----------------------------
    // A wave on a tide or current keeps the absolute frequency omega of each
    // component; iowave re-solves k on the background depth h_eff (and with
    // Doppler from omega = sigma + k U_n) and hands the state back. The
    // libraries that support it evaluate eta and the phase with k, the orbital
    // velocities with sigma and sinh(k h_eff); the height above the bed stays
    // wdt + z. A component blocked by an opposing current gets amplitude
    // factor 0.
    //   wave_ncomp        number of components (0: not supported)
    //   wave_comp         component n: k, omega, sigma, direction beta [rad] relative
    //                     to the library's B 105 frame, amplitude factor
    //   wave_depth0/depth construction depth wdt / current h_eff
    //   wave_comp_set, wave_depth_set, then wave_comp_update once to refresh derived data
    virtual int wave_ncomp() const { return 0; }

    // mean of the second-order wave (B 537 1): set-down eta0 and Eulerian return current (ux, uy) of zero
    // mean mass flux, in the global frame; 0 for the other theories
    virtual void wave_mean(lexer *, double &eta0, double &ux, double &uy) { eta0 = ux = uy = 0.0; }

    // B 533: mean mass flux per unit width of the waves, linear theory per component sum g a^2 k / (2 sigma),
    // in the directions of the wave velocities; false when the library does not give it. 0 when the library
    // balances it itself (2nd-order waves with the return current of B 537)
    virtual bool wave_mass_flux(lexer *, double &Mx, double &My)
    {
        Mx = My = 0.0;
        return false;
    }
    virtual void wave_comp(int n, double &k, double &omega, double &sigma, double &beta, double &af) const {}
    virtual double wave_depth0() const { return 0.0; }
    // propagation direction (rad, in the wave frame of B 105) of the decomposed component n (B 89 /
    // I 30 2); 0 for unidirectional waves
    virtual double wave_comp_dir(int n) const { return 0.0; }
    virtual double wave_depth() const { return 0.0; }
    virtual void wave_comp_set(int n, double k, double sigma, double af) {}
    virtual void wave_depth_set(double h) {}
    virtual void wave_comp_update() {}

    // lexer fields the evaluation reads (iowave redesign, step 2): 0 none (the wave parameters are
    // members, set at construction), 1 only wN and B130 (irregular theories), 2 the whole wave
    // context (default). wave_field swaps a source's context into the lexer only as far as needed.
    virtual int wave_lexer_fields() const { return 2; }

    virtual ~wave_lib() = default;

protected:
    std::vector<double> cache_x, cache_y;
};

#endif
