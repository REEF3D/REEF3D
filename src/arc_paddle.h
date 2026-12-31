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
--------------------------------------------------------------------*/

#ifndef ARC_PADDLE_H_
#define ARC_PADDLE_H_

#include <string>
#include <vector>

class lexer;

// Active absorption at a piston paddle from the surface elevation at the paddle front (near field), as AwaSys
// system 2 (Lykke Andersen et al. 2016, Coastal Engineering 114): B 98 9 at the wavemaker x-, B 99 9 at an
// absorbing paddle x+, NHFLOW.
//
// The deviation e of the surface elevation at the paddle face from the elevation the paddle generates by itself
// (the linear near field of the generation signal, zero at x+) is the incoming wave plus the near field of the
// correction. Linear wavemaker theory of a piston (progressive and evanescent modes): a paddle velocity U makes
// the elevation G U = (P + iQ) U at the face, P the progressive part (Biesel), Q the evanescent ones; full
// absorption needs U = H_i e with
//     H_i(f) = 1 / (-P + iQ)          (paddle at x-, U into the domain; x+: the opposite sign).
// A causal FIR filter (time step dtf = 1/(16 fhigh), length tf) approximates the target in the band; below the
// band the target rolls off as a first-order high pass with the corner 0.2 flow (theoretical reflection 0.1 at
// flow, 0.2 at flow/2, 0.45 at flow/5, 1 at 0 Hz: no drift of the paddle), above fhigh it is tapered to 0 at
// 1.5 fhigh with a falling weight. In deep water (kh >> 1 at fhigh) a causal filter absorbs the upper part of the
// band less well (h = 1.3 m, 0.33 - 2 Hz: 0.05 - 0.2; h = 0.7 m, 0.15 - 1.2 Hz: 0.03 - 0.07).
// Least squares with the relative error |H/H_i - target|, under the condition that the paddle is passive at all
// frequencies, Re(-H) >= 0 (reflection coefficient <= 1; active set of these constraints).
// amp (0..1) scales the filter (AwaSys amplification coefficient): 0 leaves a fixed wall.
//
// The moving face (second order, B 98 9 and B 99 9): the paddle stays at the edge of the grid, the real one stands at
// its displacement X from it. The edge then passes d(X D)/dt = U D + X eta_t (D the depth at the face), the depth
// integral of the Taylor term U - X du/dx of the moving paddle, not U D alone. X stays bounded (stroke, drift
// compensation of the lab), so over a test the paddle passes no net volume, as in a closed flume: the mass flux of the
// waves (Stokes transport, U and eta in phase) comes back as the return current. With U D alone an absorbing paddle
// lets that transport out and the flume drains (x+), a wavemaker pumps it in (x-).
// Taken with eta_t from the surface at the face the term is unstable (loop gain X / dx, it diverged at X = dx), and its
// oscillating part (twice the wave frequency) only radiates a small second-order wave; so the face gets its slow part:
// with X bounded the mean of X eta_t is -mean(U eta), and the face gets the low-pass (time constant tface = 2 / flow)
// of the second-order discharge U eta of the paddle with the opposite sign: face() once per step with U eta,
// face_velocity(D) = -lowpass / D added to the paddle velocity. Only U eta, not U D: the low-pass of the first-order
// U h leaks (1 / (w tface), 5 % at 0.5 Hz) and changed the absorption.
class arc_paddle
{
public:
    // side -1: x-, +1: x+; h still-water depth, flow / fhigh band [Hz], tf filter length [s], amp amplification
    void ini(lexer *, int side, double h, double flow, double fhigh, double tf, double amp);

    // once per time step (all ranks the same value): deviation e [m] at time t
    void update(lexer *, double e, double t);

    // velocity correction [m/s] along +x at time t (linear extrapolation over at most one filter step)
    double velocity(double t) const;

    // the moving face, once per step (all ranks the same value): q the second-order discharge of the paddle per unit
    // width [m^2/s] along +x (paddle velocity, without the current and the face velocity, times the surface elevation
    // at the face), dt the step [s]; face_velocity(D) the velocity [m/s] along +x to add at a column of depth D.
    // Without the filter too (tface from paddle_ini).
    void face(lexer *, double q, double dt);
    double face_velocity(double D) const { return tface > 0.0 ? -qlp / std::max(D, 1.0e-6) : 0.0; }
    double face_discharge() const { return qlp; }

    // theoretical reflection coefficient of the designed filter at f [Hz]
    double reflection(double f) const;

    // the reflection coefficient and the filter response over frequency (rank 0)
    void write(lexer *, const std::string &file) const;

    // checkpoints (P 48, I 45): samples and outputs (the filter comes again from ini)
    void ckpt_state(std::vector<double> &) const;
    void ckpt_restore(const std::vector<double> &, size_t &);
    void ckpt_face_state(std::vector<double> &) const;
    void ckpt_face_restore(const std::vector<double> &, size_t &);

    bool on = false;
    int side = 0, L = 0;
    double hd = 1.0, flow = 0.0, fhigh = 0.0, tf = 0.0, amp = 1.0, dtf = 0.0;
    double tface = 0.0;  // time constant of the moving face [s] (0: none)

private:
    void transfer(double f, double &P, double &Q) const;

    int count_last = -1;
    std::vector<double> hx;   // taps, along +x for the paddle orientation of side
    std::vector<double> buf;  // ring buffer of the samples, newest at head
    int head = 0, nsample = 0;
    double tnext = 0.0, tprev = -1.0, eprev = 0.0;
    double ycur = 0.0, yprev = 0.0, tcur = -1.0;

    // the moving face: low-passed second-order discharge of the paddle [m^2/s]
    int count_face = -1;
    double qlp = 0.0;
};

#endif
