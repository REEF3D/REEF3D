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
// REEF3D::CORAL: what strip theory adds to a zero-speed database (hydro) for a hull that travels in waves: the mean drag of the waves
// and the terms of forward speed. For a boat with fk ... linear_fk ... vertical.
//
// The hull is cut into sections. V(x,t) is the velocity of a section against the water, normal to the hull's length in the vertical plane
// (so with the part U theta of a hull that pitches while she goes), the water's orbital velocity taken at the mean draught of the section
// below still water. b(x): the damping of the section, B33(w_e) of the database shared out as the square of the breadth.
// One frequency of encounter stands for all waves: for the drag that of the motion against the water, rms(dV/dt)/rms(V) over the hull,
// for the speed terms that at which she meets the waves, by the square of their vertical velocity.
//
// Drag, from the energy that she radiates (Gerritsma and Beukelman 1972, the method behind the Delft formulas for yachts): the waves
// that her motion against the water makes take their energy from the incident waves, and with it the momentum k/w_e per energy,
//   F = d k/w_e P,   P = int b (V - mean)^2 dx  (a running mean),   d the direction of the waves,
// k from w_e = w - k (U . d) with the dispersion relation of the depth, and the yaw moment of the sections. A section that is out of the
// water has none (its velocity still counts for w_e, which would see a jump). P is a small difference of large velocities: it needs
// good motions.
//
// Speed (Salvesen, Tuck and Faltinsen 1970): the force on a section is -(d/dt - U d/dx)(m V) - b V. The database has it for U = 0;
// what the speed adds is, with V_U = U theta the part of V from the speed, w the water's velocity,
//   force    -M dV_U/dt - B V_U + int m (dw/dt + U dw/dx) + b w dx - int m0 dw/dt + b0 w dx,
//   moment   U (M V + B int V dt)  about the axis to port, and that of the force along the hull,
// (m0, b0 at the waves' own frequency and not at that of encounter, as the database's diffraction force has them),
// the terms A35, B35, A53, B53, A55 and B55 of strip theory and its diffraction force at the frequency of encounter. The means (trim in
// still water) are taken off. A hull that sails heeled is also pushed to the side and rolled by the same velocity: A23, B23, A43 and B43 of
// her database in the place of A33 and B33, and the yaw moment -U (A23 V + B23 int V dt) of the sideways part.
// The forces act upright, not normal to the pitching hull: turned with her they had a mean along her course, which is one part of the
// second-order drift only (2 kN on a 21 m yacht in 43 m x 1.2 m waves). The drag above has all of it.
//
// The running means are over tau (5 s). At the start they settle for tau, then the load comes in over another tau: a boat that is
// pushed up to her speed is not mistaken for one that pitches. The drift of a database (hydro ... slow_drift) and the drag count
// twice, and so do a database at speed and the speed terms. Waves from the bow to abeam.
//
// Channels: <name>_X, _Y (drag ahead, to port), _N, _we (that of the drag), _Fy .. _Mz (the speed terms: to port, up; about her length, the axis to port, up)

#ifndef CORAL_HULL_STRIPS_H_
#define CORAL_HULL_STRIPS_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<functional>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct strip_section
    {
        Vec3 p = Vec3::Zero();         // on the centreline at the mean draught (global, the hull at the body's position at construction)
        double share = 0.0;            // of the damping (any scale)
        double keel = 0.0;             // the keel below p [m]
    };

    class hull_strips : public load
    {
    public:
        // A3, B3: the forces of the whole hull by heave at a frequency, the column of the added mass and damping (ship's axes)
        hull_strips(const model&, int body, const std::vector<strip_section>&, std::function<Vec6(double)> A3,
                    std::function<Vec6(double)> B3, std::shared_ptr<const wave_field>, bool drag, bool speed, double tau,
                    const std::string &name="strips");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        double encounter_frequency() const {return we_;}
        const Vec3 &force() const {return F_;}          // of the committed state, global
        double moment() const {return N_;}
        // the wave number to the encounter frequency we at the velocity Ud of the hull along the waves
        double wave_number(double we, double Ud) const;
        // the speed terms in the present state at the centre of gravity: 0, to port, up; about her length, the axis to port and up
        Vec6 speed_terms(const model&, double t) const;

    private:
        // the velocity of each section against the water, and whether it is in the water (if given)
        std::vector<double> velocity(const model&, double t, std::vector<char> *wet=nullptr) const;
        // along the hull, the same horizontally, the normal, to port, the speed and V_U
        struct axes {Vec3 x, e, n, y; double U, VU;};
        axes frame(const model&) const;

        std::string name_;
        int b_;
        std::vector<strip_section> sec_;
        std::vector<Vec3> s_;
        std::function<Vec6(double)> A3_, B3_;
        std::shared_ptr<const wave_field> w_;
        bool drag_, speed_;
        double tau_;
        Vec3 dir_ = Vec3::UnitX();
        // committed: per section V, its running mean, (V - mean)^2 in the water (twice); over the hull (V - mean)^2 and (dV/dt)^2 (twice)
        std::vector<double> V_, m_, q1_, q2_, h_;
        bool started_ = false;
        double we_ = 0.0, N_ = 0.0;
        Vec3 F_ = Vec3::Zero();
        // speed: the running means of V_U and of the sections' share-weighted V, the integral of its fluctuation with
        // its mean, and the time
        double mu_ = 0.0, mv_ = 0.0, I_ = 0.0, mi_ = 0.0, d_ = 0.0, t_ = 0.0, t0_ = 0.0;
        double wg_ = 0.0;               // the waves' own frequency, by the square of their vertical velocity
        double frequency(const model&) const;   // that at which the hull meets them
        double ramp(double t) const;    // 0 until t0 + tau, 1 from t0 + 2 tau
    };
}

#endif
