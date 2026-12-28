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
// REEF3D::CORAL: feeding in a pen: pellets from a spreader at the surface, how much of the feed the fish get and how much is
// lost through the net.
//
// The feed of each time step is spread over parcels of equal mass, dropped evenly over a ring or disc of the spreader. A
// parcel sinks at the speed w_s of its pellets and drifts with the water: the current in the pen (behind the net at its
// front: the current times the wake factor of the net's panels that face it, their mean), the orbital velocity of the
// waves, and a random walk with the diffusivity D of the turbulence. The fish stand between the depths z1 and z2 and eat a
// parcel there with the probability 1 - exp(-dt/tau): tau, the time in which a pellet is found, stands for the appetite and the
// density of the fish and has to come from observations. What leaves the pen (through the deformed net) or arrives at
// its bottom is lost.
//
// Channels [kg]: <name>_fed _eaten _lost _water, and _loss, the share of the feed lost so far.

#ifndef CORAL_FEEDER_H_
#define CORAL_FEEDER_H_

#include"coral/core/coral_load.h"
#include"coral/hydro/coral_waves.h"
#include<cstdint>
#include<functional>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class net_system;

    struct feeder_props
    {
        double rate = 0.0;                   // [kg/s]
        double t0 = 0.0, t1 = 1.0e300;
        double R0 = 0.0, R1 = 5.0;           // the ring on which the pellets land
        double x = 0.0, y = 0.0;
        double sink = 0.10;                  // [m/s]
        double D = 0.01;                     // diffusivity [m^2/s]
        double z1 = -1.0, z2 = -10.0, tau = 10.0;        // where the fish are, the time in which a pellet is found there
        int parcels = 20;                    // per second
        unsigned seed = 1;
    };

    class feeder : public load
    {
    public:
        feeder(const net_system &net, int part, const feeder_props&, std::shared_ptr<const wave_kinematics>,
               std::function<Vec3(double z, double t)> current, const std::string &name);
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void eval(const model&, double, VecX&) const override {}
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        double fed() const {return fed_;}
        double eaten() const {return eaten_;}
        double lost() const {return lost_;}
        // the share of the current that is left in the pen
        double inside_factor(double t) const;

    private:
        struct parcel {Vec3 x; double m;};
        double random();                     // evenly in [0, 1)
        double gauss();
        bool in_net(const Vec3 &p) const;
        std::string name_;
        const net_system *net_;
        int part_;
        feeder_props p_;
        std::shared_ptr<const wave_kinematics> waves_;
        std::function<Vec3(double, double)> current_;
        std::vector<parcel> q_;
        double fed_ = 0.0, eaten_ = 0.0, lost_ = 0.0, rest_ = 0.0;
        std::uint64_t s_;
        std::vector<std::vector<int>> col_;  // the triangles over the cells of a grid in plan, for in_net()
        double gx_ = 0.0, gy_ = 0.0, gh_ = 1.0;
        int gn_ = 0;
        void grid();
    };
}

#endif
