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
// REEF3D::CORAL: wave excitation of the bodies of a hydrodynamic database from a wave field that is only known at
// points (the resolved fluid of REEF3D sampled at the bodies, or any wave_kinematics), through the database's
// excitation X(w, beta) as impulse responses (one-way: the bodies do not act back on the fluid).
//
// X(w, beta) of each body, with the incident wave's phase at its reference point c taken out, is expanded in the
// heading: X = a0 + a1 cos b + b1 sin b + a2 cos 2b + b2 sin 2b (Fourier over the database's headings, which must go
// around the full circle, equally spaced). A plane wave of complex amplitude A at c (eta = Re A e^{i w t}) from b gives
// at c, at the depth z_s of the sampling points (F(z) = cosh k(z + h)/sinh k h):
//   eta = A,   u = A w F cos b,   v = A w F sin b,
//   u_x - v_y = -i k w F A cos 2b,   u_y + v_x = -i k w F A sin 2b
// so that X A = a0 eta + a1/(w F) u + b1/(w F) v + a2 i/(k w F) (u_x - v_y) + b2 i/(k w F) (u_y + v_x) for any
// superposition of waves from any directions: no heading is needed, standing and short-crested seas included, as far
// as X is captured by the harmonics |n| <= 2 (the share is reported). The five channels come from five points: the
// centre c at z_s (eta, u, v) and c +- d e_x, c +- d e_y (central differences of u and v).
// harmonics 1: the first three channels only; heading <b0>: eta alone with X(w, b0) (one wave direction).
// Forward speed (a ship's database at encounter frequencies we, the sampling points moving with the ship): a wave of
// frequency w0 from beta arrives at we = w0 - k U cos beta, its velocity channels carry w0 F(k) at k = k(w0): the channel
// coefficients c(we) are fitted in least squares over the database's headings, X(we, beta) = sum_ch c_ch(we) T_ch(we,
// beta) with T = 1, w0 F cos b, w0 F sin b, -i k w0 F cos 2b, -i k w0 F sin 2b at w0 = w0(we, beta) (the Fourier series
// above is this fit at w0 = we, equally spaced headings around the circle). Any sector of headings (head to beam seas,
// both sides) where w0(we) is unique (no following seas beyond tau = 1/4); the channels are turned into the ship's frame
// by its course (velocity rotated by -course, the gradients by -2 course); the share of X held is reported.
// line <L> <n>: a body as long as the waves or longer (a bridge pontoon, a barge: k L/2 > 2), whose X turns with the heading far
// quicker than the harmonics |n| <= 2: the elevation and the horizontal velocity at n points on a line of length L through c
// (n odd, the centre first), 3 n channels. A plane wave from b gives at the point p on the line e^{-i k p.(cos b, sin b)}
// times (1, w F cos b, w F sin b) A; the channel coefficients c(w) are fitted to the database's X(w, beta) in least squares
// over its headings (around the full circle, equally spaced, close enough for the lobes of X), damped (Tikhonov, 1 % of the
// largest singular value: the points tell long waves apart badly, and the noise of the sampled channels must not grow). As for
// the harmonics no heading is needed: any superposition of waves from any directions, and the waves may vary along the body.
// The drift's D/r is fitted to the same channels.
// Each channel's transfer function H(w) gives the kernel K(tau) = 1/pi int_0^inf Re[H(w) e^{i w tau}] dw, and
// F(t) = sum_channels int K(tau) ch(t - tau) dtau. Below the database's lowest frequency w0, H goes linearly to its
// limit at w = 0: the real part of the eta channel's heave, roll and pitch (the hydrostatic force of a long wave), zero
// for the rest (forces that vanish with k); a constant H there would give the kernel a tail of 2 pi/w0. Above, H is
// tapered to zero over [0.7 w_max, w_max] (or the database's top tenth): the waves the fluid resolves; a database's X
// at high frequency also depends on its mesh. The kernels are not causal: they reach tau_c into the future (|K|
// beyond tau_c below tol of its integral, cosine-tapered there). So the force at t is that of the waves at t - lag,
// lag >= tau_c + dt: the bodies follow the fluid lag seconds late (one-way coupling: the motions are those of the
// waves lag seconds earlier). The channels are sampled every dt from the kinematics source as the time passes (every
// sample up to the current time at each evaluation: the sampled fluid keeps only its last time levels) and kept as long
// as needed; before the start they are zero (still water).
//
// drift: also the slowly varying drift force from the same channels, by Newman's approximation with the database's mean
// drift D(w, beta) per unit amplitude squared. For each DOF d, with r_d(w) = sqrt(max_beta |D_d(w, beta)|), two
// signals are filtered from the channels like the excitation: z+ with the transfer r_d(w) (eta alone: no heading
// needed) and z- with D_d(w, beta)/r_d(w) (in the heading harmonics, as X), each with its Hilbert transform (transfer
// times -i), so that Z = z + i H[z] holds only positive frequencies. The drift is Re(Z+ conj Z-): a wave component of
// amplitude a from beta gives a^2 D_d(w, beta), exactly the mean drift, two of them in addition the difference-
// frequency term a1 a2 (r1 D2/r2 + r2 D1/r1)/2 cos(...) per pair (Newman: the QTF off the diagonal from the diagonal,
// here its arithmetic mean for r smooth in w), no sum-frequency part. The product r D/r splits D so that the factor with
// the heading is D itself, as smooth in beta as the drift is (surge ~ cos, sway ~ sin, yaw ~ sin 2 beta), and so held by
// the harmonics |n| <= 2 (the share is reported). Waves of two directions at once give the cross terms of D at each of
// them (Newman's approximation has no bidirectional drift either). The drift kernels count in tau_c and so the lag; a
// D(w) with narrow peaks (a hull's resonances with radiation damping only) gives long kernels: drift_tau cuts them,
// which smooths D in w.

#ifndef CORAL_FLUID_EXCITATION_H_
#define CORAL_FLUID_EXCITATION_H_

#include"coral/core/coral_types.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/hydro/coral_waves.h"
#include<deque>
#include<string>
#include<vector>

namespace coral
{
    struct fluid_excitation_settings
    {
        int harmonics = 2;          // 2: five channels, 1: eta, u, v; 0: eta alone with X(w, heading)
        double heading = 0.0;       // harmonics 0: the waves' direction [rad, global]
        int line = 0;               // > 0: eta, u, v at this many points (odd) on a line through the centre (harmonics unused)
        double line_length = 0.0;   // its length [m]
        double line_angle = 0.0;    // its direction [rad, global]
        double z_sample = -1.0;     // depth of the velocity points [m] (<= 0, from the still water level)
        double spacing = 1.0;       // d of the stencil c +- d e_x, c +- d e_y [m]
        double dt = 0.05;           // step of the kernels and of the sampled channels [s]
        double lag = -1.0;          // < 0: tau_c + dt
        double tol = 0.01;          // tau_c: the share of int |K| beyond it
        bool tauc_modes[6] = {true, true, true, true, true, true};   // the excitation rows (surge to yaw) that set tau_c; the
                                    // kernels of the others are cut (tapered) at it. Rows without excitation (below
                                    // 1e-9 of the largest force or moment: sway, roll, yaw in head waves) never set it
        double t_max = 30.0;        // the kernels are computed over |tau| <= t_max
        double w_max = 0.0;         // > 0: the kernels tapered to zero over [0.7 w_max, w_max] (the band the fluid
                                    // resolves and the database is good for; 0: the database's highest frequency, taper
                                    // over its top tenth)
        bool drift = false;         // also the slowly varying drift (Newman, from the database's mean drift)
        double course = 0.0;            // a forward-speed database: the ship's course in the fluid's frame [rad] (0: along +x;
                                        // pi: along -x, head seas of waves made along +x); the forces stay in the ship's frame
        Vec3 velocity = Vec3::Zero();   // the sampling points move with it (a ship's frame advancing at its speed, the
                                        // database at encounter frequencies): at time t at c + velocity t
        double drift_tau = 0.0;     // > 0: the drift kernels cut to |tau| <= drift_tau (cosine taper over its last fifth),
                                    // so that they do not lengthen the lag: D(w) smoothed over about 2 pi/drift_tau
    };

    class fluid_excitation
    {
    public:
        fluid_excitation(const hydro_db&, const fluid_excitation_settings&);

        int nchannels() const {return nch_;}
        int npoints_per_body() const {return npt_;}
        double tau_c() const {return tauc_;}
        double lag() const {return lag_;}
        // a longer lag (>= tau_c + dt; before the run): several loads that follow the same fluid by the same time
        void set_lag(double lag);
        // the share of sum_beta |X|^2 in the harmonics used, per body and DOF (at the frequency of its largest |X|)
        const std::vector<Vec6> &captured() const {return captured_;}
        // drift: the same for D(w, beta) (at the frequency of its largest |D|)
        bool has_drift() const {return s_.drift;}
        const std::vector<Vec6> &drift_captured() const {return dcaptured_;}
        // the sampling points of all bodies (global, at the reference points at rest), npoints_per_body() each
        void points(std::vector<Vec3> &pts, double t=0.0) const;      // at time t (settings' velocity)
        // start: no samples, the channels zero before t0
        void reset(double t0);
        // the excitation (6N, global, at the reference points) at time t: that of the waves at t - lag. The channels
        // are sampled from kin (owner/index: the points in the order of points()) at times <= t as needed
        VecX force(const wave_kinematics &kin, const void *owner, double t) const;
        // the elevation at the centre of body b at t - lag (the waves the force belongs to)
        double eta(const wave_kinematics &kin, const void *owner, int b, double t) const;
        // drift: the slowly varying drift force (6N, global, at the reference points) at t, of the waves at t - lag
        VecX drift(const wave_kinematics &kin, const void *owner, double t) const;
        // drop the samples no longer needed after time t
        void commit(double t);

        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

        // the kernels of body b, channel ch: 6 x n (tau = -tau_c + i dt), for tests; with drift rows 0-5 the
        // excitation, then per DOF z-, H[z-], z+, H[z+] (rows 6 + d, 12 + d, 18 + d, 24 + d): 30 rows for eta, 18 for the
        // other channels
        const MatX &kernel(int b, int ch) const {return K_[b][ch];}
        std::string summary() const;

    private:
        // forward speed: the channel coefficients (nch x 6) at encounter frequency we that fit xt (per heading of the
        // database) best in least squares, with each channel's transfer at the wave's own frequency omega0(we, beta);
        // captured, peak, kpk: the share of sum_beta |xt|^2 the fit holds, kept at each DOF's largest sum (frequency k)
        Eigen::MatrixXcd fit_headings(const hydro_db &db, double we, const std::vector<Eigen::VectorXcd> &xt, Vec6 &captured,
                                      Vec6 &peak, std::vector<int> &kpk, int k) const;
        // line: the same for the points on the line, the transfers of eta, u, v at each of them, damped least squares
        Eigen::MatrixXcd fit_line(const hydro_db &db, double om, const std::vector<Eigen::VectorXcd> &xt, Vec6 &captured,
                                  Vec6 &peak) const;
        Vec3 line_point(int p) const;               // point p of the line relative to the centre (0: the centre)
        void sample_to(const wave_kinematics &kin, const void *owner, long n) const;
        const VecX &f_grid(const wave_kinematics &kin, const void *owner, long j) const;
        // all rows (nrow_ per body) at t, of the waves at t - lag; empty before the kernels reach the start
        VecX rows_at(const wave_kinematics &kin, const void *owner, double t) const;
        double channel(long n, int b, int ch) const;
        // the rows channel ch carries: all for eta, without z+ for the others
        int nrows(int ch) const {return (ch == 0 || nrow_ == 6) ? nrow_ : 18;}

        fluid_excitation_settings s_;
        int N_ = 0, nch_ = 0, npt_ = 0, nrow_ = 6;
        std::vector<Vec3> c_;                       // the reference points (centres)
        std::vector<std::vector<MatX>> K_;          // [body][channel] nrow_ x nk
        int nk_ = 0;
        double tauc_ = 0.0, lag_ = 0.0;
        Vec6 tauc_dof_ = Vec6::Zero();     // tau_c of each excitation row alone (the largest over the bodies) [s]
        std::vector<Vec6> captured_, dcaptured_;
        // the channels every dt from t0: sample n at t0 + n dt, kept from n0_ on; the force on the same grid
        double t0_ = 0.0;
        mutable long n0_ = 0;
        mutable std::deque<VecX> ch_;               // nch N values per sample
        mutable long j0_ = 0;
        mutable std::deque<VecX> fg_;               // the rows at t0 + j dt from j0_ on (computed lazily)
        mutable std::deque<bool> fok_;
    };
}

#endif
