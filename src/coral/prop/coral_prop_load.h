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
// REEF3D::CORAL: a propeller at constant revolutions on a body (a ship) or held in a flow (body -1), by the panel method in time
// (coral_prop_flow.h): thrust, torque and the forces and moments across the shaft on the body, and its surface for the sound.
//
// Water relative to the propeller at a point: minus the velocity of the body there (its rotations too) plus 'speed' along the shaft
// (a current, a tunnel); the part along the shaft, Ua at the centre, times the factors of the wake field (coral_prop_inflow.h).
//
// Time: steps of a fixed angle, 2 pi/steps, as many as fit into a step of the model; the body's motion in between by cubics through
// its positions and velocities (kinks would sound). The body gets the mean force of these steps in the next step of the model.
//
// With a cavity (coral_prop_cavity.h, coral_prop_vapour.h): channels _cavity [m^3] and _cavity_rate [m^3/s], the volume on all blades and
// the strength of its sources, which is the rate of the volume but for what leaves open cavities. With a computed one also _cavity_area
// [m^2] on all blades and _cavity_unsolved, the number of steps so far without a solution to the tolerance; a residual above 0.05 of the
// velocity stops the run. The static pressure is that at the centre at the start: its change with the depth of the propeller is not in it.
// _cavity_swept: propeller::swept, its mean over a revolution is the part of the disc swept with a cavity (of a given one from the start as in
// its file).
//
// With turbulence (coral_prop_turbulence.h): frozen, carried along the shaft with the mean speed of the water through the disc, in the axes of the
// propeller; it rises from 0 to its strength over the first revolution. It shakes the forces on the body, the blades and the sound. Resolved up to
// turbulence_top(): 10 steps per period, two of the widest strips and three of the longest panels per wave length at 0.7 R; the shortest wave has
// half that length.
//
// In waves (sea_settings; the waves themselves are given as functions, so this folder knows none): the velocity of the water in the waves is added to what comes to the blades, not
// times the wake field: the wake is that of the ship's own speed (Ueno, Tsukada and Tanizawa 2013 as quoted by the ITTC Specialist Committee on Manoeuvring in Waves, eq. 3). The waves
// are those of the water that moves with 'speed': for a body that stays where it is in a current (a ship in axes that move with it) they come at the encounter frequency.
// own_waves: the waves that the ship makes herself (scattered, and by her motions) are added in the same way, velocity and pressure; given as an object, as this folder knows no ships.
// The static pressure of a computed cavity follows the depth: that of every point now minus that at the centre at the start, with the pressure of the waves. So it also changes
// with the angle of a blade, as without waves. Waves and their pressure rise over the first revolution, the depth does not. The wake follows the speed (prop_settings::follow).
// A run stops with a message when the immersion of the centre over the radius falls below 'immersion': air drawn in and a propeller that leaves the water are not modelled. In
// model tests the free surface ventilates propellers below 1.2 (Kozlowska, Dalheim, Savio and Steen, J. Mar. Sci. Eng. 8, 2020, 31). Two more channels: _immersion, that ratio,
// and _static [Pa], the static pressure at the centre minus that at the start; _J has the waves in it.
//
// Not in it: the change of the hull's resistance by the propeller but for thrust_deduction t (thrust times 1 - t on the body); the
// free surface; without waves changes of the wake's pitch when the speed changes much: that of the start is kept (channel _J: the mean
// speed through the disc over n D).
// The forces of the hub's surface are not passed on: it goes on into the ship.

#ifndef CORAL_PROP_LOAD_H_
#define CORAL_PROP_LOAD_H_

#include"coral/core/coral_body.h"
#include"coral/core/coral_load.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_inflow.h"
#include"coral/prop/coral_prop_permeable.h"
#include"coral/prop/coral_prop_turbulence.h"
#include<functional>
#include<memory>
#include<optional>
#include<string>
#include<vector>

namespace coral
{
    struct prop_load_settings
    {
        int body = -1;
        Vec3 hub = Vec3::Zero();                        // centre of the propeller, global at the set-up, as downstream
        Vec3 downstream = -Vec3::UnitX();
        double n = 0.0;                                 // [1/s]
        double speed = 0.0;                             // of the water along downstream [m/s]
        double thrust_deduction = 0.0;
        prop_settings flow;
        std::shared_ptr<const prop_inflow> wake;
        struct turbulence_settings {double w = 0.0, length = 0.0; int waves = 600, seed = 1;};     // rms of a component [m/s], integral length [m]
        std::optional<turbulence_settings> turbulence;
        struct sea_settings
        {
            // velocity of the waves and their pressure over rho at a point of the water at rest (z = 0 the surface without waves); the height of the surface there. Empty: still water
            std::function<void(const Vec3 &x, double t, Vec3 &u, double &p)> waves;
            std::function<double(double x, double y, double t)> surface;
            double immersion = 1.2;                     // of the centre over the radius, below it the run stops
            // the waves that the ship of the propeller makes herself: move: at a step of the propeller, with the ship in this state; at: then at a global point near the propeller
            struct own_waves
            {
                virtual ~own_waves() = default;
                virtual void move(double t, const Vec3 &x, const Mat3 &R, const Vec3 &v, const Vec3 &w) = 0;     // of the body, v at its CoG, w in its axes
                virtual void at(const Vec3 &x, Vec3 &u, double &p) const = 0;
                virtual void save(std::vector<double>&) const = 0;
                virtual bool load(const std::vector<double>&, size_t &k) = 0;
            };
            std::shared_ptr<own_waves> own;
        };
        std::optional<sea_settings> sea;
    };

    class prop_load : public load
    {
    public:
        prop_load(const model&, const prop_geometry&, const prop_load_settings&, const std::string &name="propeller");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {if(s_.body >= 0) b.push_back(s_.body);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        const propeller &flow() const {return *p_;}
        void keep_wetted() {p_->keep_wetted();}                         // before the start (coral_prop_flow.h)
        int unsolved() const {return unsolved_;}                        // steps
        const prop_load_settings &settings() const {return s_;}
        void set_rate(double n) {s_.n = n;}                             // revolutions per second, before the start and before anything that asks for them
        double dt() const {return 1.0/(s_.n*s_.flow.steps);}            // of the propeller
        double blade_rate() const {return s_.n*p_->geometry().blades;}  // [Hz]
        double time() const {return t0_ + (double)k_*dt();}             // of its last step
        Vec3 water() const {return s_.speed*down_;}                     // global velocity of the water far away
        const prop_turbulence *turbulence() const {return turb_.get();}         // after the start
        double turbulence_top() const {return top_;}                    // highest frequency resolved [Hz]
        // the cavities as volumes, per blade and strip, global at its last step
        std::vector<prop_volume> cavities() const;
        std::vector<prop_strip> strips(bool layers=false, double trip=-1.0) const;      // of the blades, likewise
        // called after every step of the propeller with its surface in global axes
        std::function<void(double t, const std::vector<prop_surface>&)> listener;
        // more water that comes to the propeller, from a body near it (a rudder, io/coral_slipstream.h; the hull, io/coral_hull_propeller.h): global velocity at a global point, steady over
        // a blade passage, free of divergence, called from several threads. Not in the start, the wake and the channel _J
        std::function<Vec3(const Vec3&)> outside;
        std::vector<std::function<void()>> after;                       // called after every step of the propeller
        // between global axes and those of the propeller at its last step
        Vec3 inside(const Vec3 &x) const {return S_*(A_.transpose()*(now_.R.transpose()*(x - now_.x) - sh_));}
        Vec3 there(const Vec3 &X) const {return now_.x + now_.R*(sh_ + A_*(S_*X));}
        Vec3 turned(const Vec3 &v) const {return now_.R*(A_*(S_*v));}
        double advance() const;                                         // of the water along the shaft without the wake field, relative to the propeller
        double through() const {return speed_;}                         // with it, mean over the disc, at the last step; without the waves
        double immersion() const {return immersion_;}                   // with a sea: of the centre over the radius at the last step
        // static pressure over rho at a point of the propeller (its axes, not turning) minus that at the centre at the start; with a sea
        double static_pressure(const Vec3 &X) const;
        // permeable surfaces around it (coral_prop_permeable.h), before the start; they move with the body. Returns the number
        int add_permeable(const prop_permeable_settings &s) {around_.push_back({s, nullptr}); return (int)around_.size() - 1;}
        const prop_permeable *permeable(int i) const {return around_[i].s.get();}       // after the start
        void clear_permeable() {around_.clear(); permeable_listener = nullptr;}
        std::function<void(int number, double t, const std::vector<prop_surface>&)> permeable_listener;

    private:
        struct pose {Vec3 x = Vec3::Zero(); Mat3 R = Mat3::Identity(); Vec3 v = Vec3::Zero(), w = Vec3::Zero();};    // as rigid_body
        static pose of(const rigid_body &b) {return {b.x, b.R, b.v, b.w};}
        static pose between(const pose&, const pose&, double dt, double q);
        Vec3 water_at(const Vec3 &X) const;                             // relative to the propeller at now_, in its frame
        std::vector<prop_surface> global(const std::vector<prop_surface>&) const;       // of the propeller's axes into global ones, now_
        void make_turbulence();
        void wave(const Vec3 &x, Vec3 &u, double &p) const;     // at a global point at the last step, in global axes, with their rise at the start; with the ship's own
        void look_at_surface();                                 // the immersion now; stops the run

        std::string name_;
        prop_load_settings s_;
        std::shared_ptr<propeller> p_;
        struct surrounding {prop_permeable_settings set; std::shared_ptr<prop_permeable> s;};
        int unsolved_ = 0;
        std::vector<surrounding> around_;
        double R_, wm_ = 1.0;                           // radius; mean of the wake field over the disc
        Vec3 sh_, down_;                                // centre in the body's frame; downstream, global at the set-up
        Mat3 A_, S_;                                    // axes of the propeller in the body's frame; mirror for a left-handed one
        double t0_ = 0.0, dir_ = 1.0;
        long k_ = 0;                                    // steps done
        pose old_, now_;
        prop_load_sum f_;                               // mean of the last steps, in the propeller's axes
        double blade_ = 0.0;                            // thrust of the first blade at the last step
        std::shared_ptr<const prop_turbulence> turb_;
        double top_ = 0.0, drift_ = 0.0;                // way of the turbulence along the shaft [m]
        Vec3 gravity_ = Vec3::Zero(), hub0_ = Vec3::Zero();             // global; centre at the start
        double immersion_ = 0.0;
        double speed0_ = 0.0, speed_ = 0.0;             // mean speed through the disc at the start, at the last step
    };
}

#endif
