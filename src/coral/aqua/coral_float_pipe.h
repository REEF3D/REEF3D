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
// REEF3D::CORAL: water loads on slender floating or sunken pipes made of beam elements: the pipes of a floating collar, a
// sinker tube. Unlike the Morison members of hydro/, whose strips are wet or dry, a pipe lying in the free surface is
// partly submerged: per strip, with the depth h of its axis below the surface and x = h/R,
//   submerged section   A(h) = R^2 (acos(-x) + x sqrt(1 - x^2)),  0 above and pi R^2 below
//   buoyancy            rho g A, upwards
//   inertia             rho A ((1 + Ca) a_w - Ca a_s), normal to the axis
//   drag                1/2 rho D s (Cd |u_n| u_n + pi Cdt |u_t| u_t),  s = (1 + x)/2 between 0 and 1
// The slope of A (the width of the waterline) is the hydrostatic stiffness of the collar: the load has an analytic
// tangent. Water at the strips' converged positions at the time of the evaluation, as for the nets.
// Two pipes beside each other (element::na, nb: the element of the other pipe), at the distance s, D their diameter: across
// the flow the pipe in the lee is in the wake of the other one. Its drag along the line d between them is lee(s/D) times that
// of a single pipe, lee < 0 up to three diameters: it is drawn towards the front one. The wake needs way to form and turns
// with the flow, so that a strip keeps the way l of the water along d since the last turn, -s2 .. s2:
//   dl/dt = u_d while the flow is within the wake (its angle to d below asin(D/s)), share of the shelter g(-l), 0 up to
//   s1 = 1.2 s and 1 from s2 = 1.9 s on
//   drag = 1/2 rho D s Cd |u_n| (u_n - (1 - k) u_d d),  k = 1 - (1 - lee) g  if u_d comes from the other pipe, else 1
// lee and the way: two pipes half in the water, resolved with REEF3D::CFD (validation 108). l is kept over a time step.
// Drag after a turn of the flow: the wake that comes back and the one that has to form anew raise it. With the way w of the water
// across the pipe since its last turn,
//   Cd (1 + 1.35 (1 - w/(4 D))^2) up to w = 4 D, Cd beyond: a steady current, once it has passed
// from a pipe towed to and fro with REEF3D::CFD, checked against a pair floating in waves (validation 111).
// Linear waves (wave_field) end at the still water level; a floating pipe is in the crests: there the horizontal velocity and
// acceleration go on linearly to the pipe.
// Wind (set_wind) on the share 1 - s above the water: drag 1/2 rho_a D (1 - s) Cd_a |u_n| u_n, for the pipes of a collar as
// for its handrail and posts, which are such pipes in the air as long as no crest reaches them.

#ifndef CORAL_FLOAT_PIPE_H_
#define CORAL_FLOAT_PIPE_H_

#include"coral/core/coral_load.h"
#include"coral/hydro/coral_waves.h"
#include"coral/wind/coral_wind.h"
#include<limits>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct float_pipe_props
    {
        double D = 0.5;
        double Cd = 1.0, Cdt = 0.02, Ca = 1.0;
        double Cda = 1.0;            // drag in the wind
        int n = 2;                   // strips per element
    };

    class float_pipe : public load
    {
    public:
        // bodies and global points of the ends (at creation), D < 0: that of the props; na, nb, qa, qb: the same of the
        // element of the pipe beside it, na < 0: none
        struct element {int a = -1, b = -1; Vec3 pa, pb; double D = -1.0; int na = -1, nb = -1; Vec3 qa, qb;};
        float_pipe(const model&, const std::vector<element>&, const float_pipe_props&, std::shared_ptr<const wave_kinematics>,
                   double rho, double g, const Vec3 &current, const std::string &name);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        bool has_tangent() const override {return true;}
        int threading() const override {return 2;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void commit(const model&, double t, double dt) override;
        void static_mode(const model&, double t, bool on) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // total force, and the submerged share of the volume of the pipes
        Vec3 total(const model&, double t, double *submerged=nullptr) const;
        void set_current_ramp(double t) {ramp_ = t;}
        void set_wind(std::shared_ptr<const wind_inflow> w, double rho_air) {wind_ = std::move(w); rho_a_ = rho_air;}
        Vec3 wind_force(const model&, double t) const;
        // drag of a pipe in the lee of one at the distance s, over that of a single pipe (in the line between them)
        static double lee(double s_over_D);
        // drag after the way w (in diameters) since the last turn of the flow, over that in a steady current
        static double after_turn(double w_over_D);
        // a current that may change while the model runs, added without the ramp
        void set_live_current(std::shared_ptr<const Vec3> u) {live_ = std::move(u);}

    private:
        struct elem_t {int a, b; Vec3 sa, sb; double D; int na, nb; Vec3 ta, tb;};
        struct turn_t {Vec3 x = Vec3::Zero(); double w = 0.0;};                 // since the last turn: displacement, way
        struct beside_t {Vec3 d = Vec3::Zero(); double s = 0.0, l = 0.0;};      // to the other pipe (unit vector), distance, way
        struct strip_t {Vec3 p, u, a, e; double L;};          // centre, velocity, acceleration, axis, length
        struct water_t {double t = std::numeric_limits<double>::quiet_NaN(); long gen = -1; std::vector<Vec3> u, a, w; std::vector<double> eta;};
        void positions(const model&, std::vector<Vec3>&) const;
        void neighbours(const model&);                         // d and s of beside_
        void way(const model&, double t, double dt);           // the ways of the water after dt, dt < 0: as if it had flowed for long
        const water_t &water(double t) const;
        // force on a strip; K: with its height, C: with its velocity, M: with its acceleration
        Vec3 strip_force(double D, const strip_t&, double eta, const Vec3 &uw, const Vec3 &aw, double turn, const beside_t*, Vec3 *Kz, Mat3 *C, Mat3 *M) const;
        // of the wind on it, added to Kz and C
        Vec3 strip_wind(double D, const strip_t&, double eta, const Vec3 &ua, Vec3 *Kz, Mat3 *C) const;
        template<class Sink> void strips(const model&, double t, Sink sink, bool derivatives) const;

        std::string name_;
        std::vector<elem_t> el_;
        float_pipe_props p_;
        std::shared_ptr<const wave_kinematics> waves_;
        std::shared_ptr<const wind_inflow> wind_;
        double rho_, g_, ramp_ = 0.0, rho_a_ = 1.225;
        Vec3 current_;
        std::shared_ptr<const Vec3> live_;
        std::vector<Vec3> xc_;
        std::vector<turn_t> turn_;                             // per strip
        std::vector<beside_t> beside_;                         // per strip, empty: no pipe beside another one
        long gen_ = 0;
        mutable water_t w_;
    };
}

#endif
