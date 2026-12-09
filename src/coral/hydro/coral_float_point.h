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
// REEF3D::CORAL: a point that floats on the water surface, e.g. a cleat on a floating pontoon: x, y fixed, z = the
// elevation at (x, y) plus its height above the water (freeboard). The elevation comes from a wave field known at
// points (the resolved fluid sampled there, fluid_kinematics, or CORAL's waves), sampled every dt as the time passes
// (every sample up to the current time at each evaluation and commit: the sampled fluid keeps only its last time levels)
// and kept as long as needed; the point follows the elevation lag seconds late, as the bodies with
// excitation fluid do (lag >= dt; the same lag for all, so that the boats and their pontoons see the waves of the same
// time). follow T > 0: the pontoon follows the water like a critically damped oscillator of period T (it does not ride
// waves much shorter than itself; trapezoidal rule on the grid of the samples); T = 0: exactly.
// A load without forces: it gives its point to the sampled fluid (kinematics_points), its state to the checkpoints
// and the channel <name>_z. Springs use it as their moving end (structure/coral_spring.h, core/coral_anchor.h).

#ifndef CORAL_FLOAT_POINT_H_
#define CORAL_FLOAT_POINT_H_

#include"coral/core/coral_anchor.h"
#include"coral/core/coral_load.h"
#include"coral/hydro/coral_waves.h"
#include<deque>
#include<memory>
#include<string>

namespace coral
{
    class float_point : public load, public moving_point
    {
    public:
        // kin: the source of the elevation; x, y: the point; height: above the water surface
        float_point(std::shared_ptr<const wave_kinematics> kin, double x, double y, double height, double follow=0.0,
                    double dt=0.05, const std::string &name="float");

        void set_lag(double lag);
        double lag() const {return lag_;}
        double follow() const {return T_;}

        // moving_point: the point at t (its elevation lag seconds earlier)
        void at(double t, Vec3 &p, Vec3 &v) const override;

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override {}
        void commit(const model&, double t, double dt) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

    private:
        void sample_to(long n) const;
        double z_grid(long n) const;

        std::shared_ptr<const wave_kinematics> kin_;
        std::string name_;
        double x_, y_, h_, T_, dt_, lag_;
        double t0_ = 0.0;
        // the samples every dt from t0: n0_ the first one kept; z: the elevation followed (filtered), w: its rate
        mutable long n0_ = 0;
        mutable std::deque<double> eta_, z_, w_;
    };
}

#endif
