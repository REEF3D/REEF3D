/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
// REEF3D::CORAL: linear potential-flow loads on the bodies of a hydrodynamic database (Cummins
// equation), the engineering hydrodynamics of WEC-Sim / HydroDyn type:
//   F = rho g V e_z - C xi + F_exc(t) [+ F_drift(t)] - A_inf xi'' - int K(t - tau) xi'(tau) dtau - B_lin xi' - Q |xi'| xi'
// xi = [p - p0; theta] of the reference point of each database body (theta = log(R R0^T)), forces at
// the reference point in the global frame. Buoyancy acts at the reference point (the hydrostatic
// matrix of WAMIT-type databases holds the buoyancy terms about that point), with the moment of the buoyancy at the
// centre of buoyancy about it where the database knows that centre (panel solver, CORAL format): a body with its
// centre of gravity above the centre of buoyancy floats level whatever its reference point; gravity is a separate
// load at the centre of gravity. Unknown volume: buoyancy = weight of the body (equilibrium).
// The hydrostatics (C and the buoyancy's moment) turn with the heading psi of each body, R = Rz(psi) Q': heave and the tilt
// log(Q') in the turned axes, their forces turned back (as HydroDyn's); surge, sway and yaw in the fixed axes.
// The roll and pitch moments that C gives for a yaw are the buoyancy's moment turned by it: left out, it turns already (centre of
// buoyancy known).
// Radiation memory by convolution with the committed velocity history or by state-space.
// Excitation from the incident waves (wave_field) and X(w, beta) of the database, or from a wave field known at points
// (the resolved fluid sampled at the bodies: use_fluid_excitation, coral_fluid_excitation.h), the waves lag seconds
// earlier.
// Generalized modes of the database (flexible modes, hydro_db::nmode): xi continues with the model's generalized
// coordinates from coord0, their forces go to these coordinates (A_inf, the memory and C couple them with the bodies).
//
// ship_axes: the database turns and moves with the body (a moored ship that swings round, a drifting one). The linear theory above
// holds for small motions about the first position and heading; a ship that has yawed keeps the added mass and damping of her
// first axes and her roll can grow by itself. With ship_axes, psi the heading since the start, R = Rz(psi):
//   v' = R^T v,   heel and trim from R^T Q (Q the rotation since the start), no restoring by surge, sway (and yaw but C66 psi)
//   F  = R F',    F' = -C xi' - A_inf dv'/dt - int K(t - tau) v'(tau) dtau - r k x P - (0; v' x P)_yaw,   P = A(w_1) v'
// dv'/dt = R^T a - r k x v', r the yaw rate: the inertia of the water carried with the ship (Kirchhoff), with the low-frequency
// added mass, for the slow motion; the yaw moment -(A22 - A11) u v is Munk's (leave hull_calm's munk out).
// Waves: X and D of the direction relative to the ship, every component with its phase at the ship's present place (hence also
// its Doppler shift), both from the last step. One body, no forward speed; the drift: mean or Newman.

#ifndef CORAL_HYDRO_LOAD_H_
#define CORAL_HYDRO_LOAD_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_state.h"
#include"coral/hydro/coral_fluid_excitation.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/hydro/coral_radiation.h"
#include"coral/hydro/coral_waves.h"
#include<complex>
#include<map>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct hydro_settings
    {
        bool hydrostatics = true;
        bool buoyancy = true;
        bool excitation = true;
        bool radiation = true;
        bool state_space = false;     // radiation memory as states (default: convolution)
        double t_memory = 20.0;       // length of the radiation memory [s]
        double dt_memory = 0.01;      // sampling of K(t) [s]
        bool taper_memory = false;    // K(t) tapered linearly to zero at t_memory, A_inf fitted to the database's A with it
        double fit_restoring = 0.5;   // forward speed: C_speed fitted with A_inf to the database over tau > this (0: the database's C_speed)
        bool fit_restoring_required = false;   // set by the input: fail (rather than keep the database's C_speed) with fewer than three frequencies above it
        double ss_tol = 1.0e-4;       // state-space: discarded Hankel singular values
        int ss_order = 12;            // state-space: max order per DOF pair
        MatX linear_damping;          // 6N x 6N (empty: none)
        MatX quadratic_drag;          // 6N x 6N, F_i = -Q_ij |xi'_j| xi'_j (empty: none)
        int drift = 0;                // mean drift forces of the database: 0 off, 1 mean, 2 slowly varying (Newman),
                                      // 3 the full difference-frequency QTF, 4 the QTF with its diagonal the mean drift D
        bool drift_damping = false;   // wave drift damping (Aranha) from D(w, beta) on the bodies' horizontal velocities
                                      // relative to the current
        Vec3 current = Vec3::Zero();  // uniform current [m/s] (horizontal): the wave components (intrinsic frequencies)
                                      // arrive at w + k . U (excitation at that frequency, the drift's time series),
                                      // the drift by Aranha: D(w) - B (v - U)
        bool displaced_excitation = false;    // the linear excitation at each body's displaced reference point: the phase of
                                      // each component at its horizontal displacement, exp(-i k (cos beta dx + sin beta dy)),
                                      // as HydroDyn's ExctnDisp 1 (a large mean offset, a drifting barge)
        bool sum_frequency = false;   // the sum-frequency force of the database's QTF
        bool ship_axes = false;       // the database turns and moves with the body (one body; see above)
    };

    class hydro_load : public load
    {
    public:
        // bodies[i]: model body of database body i
        // coord0: the first of the model's generalized coordinates that are the database's generalized modes (flexible
        // modes after the 6 per body; a modal_structure owns them), as many as hydro_db::nmode()
        hydro_load(const model&, std::shared_ptr<const hydro_db>, const std::vector<int> &bodies,
                   std::shared_ptr<const wave_field>, const hydro_settings& = hydro_settings(),
                   const std::string &name="hydro", int coord0=-1);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.insert(b.end(), map_.begin(), map_.end());}
        void coupled_coordinates(std::vector<int> &c) const override {for(int q=0; q<db_->nmode(); ++q) c.push_back(c0_ + q);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        // restart from a checkpoint (coral_state.h)
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;

        // the excitation from a wave field known at points (kin: the sampled fluid, or any wave_kinematics) instead of the
        // components of the wave_field: the channels sampled at each body's reference point at rest. drift 2 (Newman)
        // then comes from the same channels (fluid_excitation_settings::drift, set here); the other drift forces need the
        // wave_field's components and are refused
        void use_fluid_excitation(std::shared_ptr<const wave_kinematics> kin, const fluid_excitation_settings&);
        const fluid_excitation *fluid() const {return fe_.get();}
        // a longer lag of the fluid excitation (set before the run)
        void set_fluid_lag(double lag);

        // 6N vectors of the database bodies in the current state of the model (then the generalized modes)
        VecX displacement(const model&) const;
        VecX velocity(const model&) const;
        VecX acceleration(const model&) const;

        // force parts (6N) for the current state at time t
        VecX hydrostatic_force(const model&) const;
        VecX excitation_force(double t) const;
        // with displaced_excitation at the bodies' present positions, else excitation_force(t)
        VecX excitation_force(const model&, double t) const;
        // second order: the mean drift of all components, sum a^2 D(w, beta), or Newman's approximation
        // 2 (S+^2 - S-^2), S+- = sum over the components with D > 0 (< 0) of a |D|^(1/2) cos(w t + phase), or the full
        // QTF: Re sum_kl A_k conj(A_l) T(w_k, w_l) exp(i (w_k - w_l) t), A_k = a_k exp(i phase_k); qtf_mean: T shifted by
        // (D_k - T_kk + D_l - T_ll)/2, so that its diagonal is the database's mean drift; with excitation fluid the
        // slowly varying drift of the sampled waves (fluid_excitation::drift: Newman's, no sum-frequency part)
        VecX drift_force(double t) const;
        // wave drift damping: -sum_k a_k^2 B(w_k, beta_k) (v - U) on the horizontal velocity of each body's reference point
        // relative to the current U (with a current: the mean drift in the current to first order in U),
        // Aranha (1994): for a velocity along x, B_i = (2 cos b/cg) D_i + k cos b dD_i/dw - (sin b/cg) dD_i/db; along y
        // with sin and cos exchanged (and + (cos b/cg) dD_i/db) (deep water; with k and cg of the depth otherwise)
        VecX drift_damping_force(const model&, double t) const;
        // sum frequency: Re sum_kl A_k A_l T+(w_k, w_l) exp(i (w_k + w_l) t)
        VecX sum_frequency_force(double t) const;
        const MatX &drift_damping_matrix() const {return Bw_;}
        VecX radiation_force(const model&, double t) const;
        VecX drag_force(const model&) const;

        const MatX &ainf() const {return Ainf_;}
        // the largest heading since the start [rad]: beyond some 10 deg the linear theory without ship_axes is off
        double largest_heading() const {return psi_max_;}
        const hydro_db &database() const {return *db_;}
        const hydro_settings &settings() const {return set_;}
        const retardation &memory() const {return K_;}
        const radiation_ss &state_space() const {return ss_;}

    private:
        VecX memory_force(const VecX &v1, double t) const;
        // ship_axes: the heading since the start, 6-vectors into the ship's axes (sgn -1) and back (+1), the waves' loads for
        // the headings k dpsi, the excitation or Newman's sums at the committed place
        double heading(const model&) const;
        static VecX turn(const VecX &x, double psi, int sgn);
        struct wave_loads {std::vector<VecXc> X; std::vector<VecX> D;};
        const wave_loads &loads_at(int k) const;
        std::complex<double> place(size_t c, double t) const;

        std::string name_;
        std::shared_ptr<const hydro_db> db_;
        std::shared_ptr<const wave_field> waves_;
        hydro_settings set_;
        std::vector<int> map_;
        int c0_ = -1;                     // generalized modes: the model's first coordinate
        std::vector<Vec3> s_, p0_;        // reference points (body frame), at equilibrium (global)
        std::vector<Mat3> R0_;
        std::vector<double> buoy_;
        std::vector<Vec3> buoy_m_;          // the moment of the buoyancy at the centre of buoyancy about the reference point
        MatX Ainf_;
        MatX Cspeed_;                 // forward speed: the database's or the fitted one
        retardation K_;
        radiation_ss ss_;
        std::vector<VecXc> Xc_;           // excitation of the wave components, a X exp(i phase)
        std::vector<double> we_;          // their frequency at the bodies (Doppler-shifted by the current)
        std::vector<double> kc_;          // their wave number
        std::vector<VecX> Dc_;            // mean drift of the wave components, D(w, beta)
        std::vector<int> qdof_;           // QTF: the DOFs with a QTF, and per DOF the matrix T(w_k, w_l) of the components
        std::vector<Eigen::MatrixXcd> Qm_;
        std::vector<int> Qb_;             // per DOF: the pairs further apart than this in the list of components are zero
        std::vector<int> sdof_;           // sum frequency: the DOFs and the matrices T+(w_k, w_l)
        std::vector<Eigen::MatrixXcd> Sm_;
        mutable double drift_t_ = -1.0e300;
        mutable VecX drift_f_;
        MatX Bw_;                         // wave drift damping, sum a^2 B (6N x 6N, surge and sway rows and columns)

        // committed history (convolution) or states (state-space)
        std::vector<double> th_;
        std::vector<VecX> vh_;
        std::vector<Eigen::VectorXcd> xs_;
        VecX v_last_;
        double t_last_ = 0.0;
        bool started_ = false;
        double psi_ = 0.0;                // ship_axes: heading and place at the last commit, the largest heading seen
        Vec3 dx_ = Vec3::Zero();
        double psi_max_ = 0.0;
        MatX Alow_;
        mutable std::map<int, wave_loads> wl_;

        // caches for the Newton iterations at one time
        mutable double cache_t_ = -1.0e300;
        mutable size_t cache_n_ = 0;
        mutable VecX cache_hist_;
        mutable double exc_t_ = -1.0e300;
        mutable VecX exc_f_;
        std::shared_ptr<const wave_kinematics> kin_;
        std::unique_ptr<fluid_excitation> fe_;
    };
}

#endif
