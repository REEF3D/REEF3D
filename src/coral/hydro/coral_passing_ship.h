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
// REEF3D::CORAL: the flow of ships passing at constant speed, without a fluid grid: potential flow of slender hulls
// between a rigid water surface and a flat bed (the theory of Wang 1975 for the loads on a moored ship, here as a source of
// the flow at any point), for the long-wave loads of coral_hull_flow.h. For passing speeds well below the shallow-water wave
// speed; the waves of the ship are left out (REEF3D's SFLOW and NHFLOW have them).
//
// A ship with the section areas S(x) moving at V pushes the water aside like sources of the strength q dx = -V dS (x
// forward: sources at the bow, sinks at the stern) along its axis at the depth of its centroid. Its images in the surface
// and the bed (z = +-z_s + 2 n h) make both impermeable: |n| <= 8 as they are, the rest as the integral over n, so the
// far field is the two-dimensional flow over the depth, q/(2 pi h R). The free surface to first order in V/sqrt(g h): the
// lateral distance shrunk by beta = sqrt(1 - V^2/(g h)), the sources by 1/beta (Tuck 1966, subcritical shallow water).
// Walls (quays): the mirror image of the ship in each vertical wall (one, or two parallel ones with their first images).
// The surface elevation from Bernoulli, eta = V u_s/g - |u|^2/(2 g), u_s the velocity along the track at the surface.

#ifndef CORAL_PASSING_SHIP_H_
#define CORAL_PASSING_SHIP_H_

#include"coral/hydro/coral_ship_sections.h"
#include"coral/hydro/coral_waves.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct passing_ship
    {
        std::string name;
        ship_sections hull;
        Vec3 p0 = Vec3::Zero();         // amidships at the time t0 (z not used)
        double t0 = 0.0;
        double heading = 0.0;           // [rad], direction of its motion
        double speed = 0.0;             // [m/s]
    };

    // a vertical wall: a point on it and its horizontal normal
    struct flow_wall
    {
        Vec3 p = Vec3::Zero(), n = Vec3::UnitY();
    };

    class passing_ship_flow : public wave_kinematics
    {
    public:
        // depth: the water depth (> 0); background: added to the ships' flow (the waves of the case), may be empty
        passing_ship_flow(double depth, double g, std::shared_ptr<const wave_kinematics> background=nullptr);
        void add_ship(const passing_ship&);         // throws at V >= 0.95 sqrt(g h)
        void add_wall(const flow_wall&);            // at most two, parallel
        int nships() const {return (int)ships_.size();}
        double depth() const {return h_;}

        double elevation(double x, double y, double t) const override;
        // u, the local acceleration du/dt and g eta (the pressure of the long wave, uniform over the depth)
        void kinematics(const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &p_rho) const override;

        // position of ship i amidships at t
        Vec3 position(int i, double t) const;

    private:
        struct source {double x, q;};               // along the ship, from amidships
        struct hull {passing_ship s; std::vector<source> q; double zs, beta;};
        void one(const hull&, const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &phit) const;

        double h_, g_;
        std::shared_ptr<const wave_kinematics> bg_;
        std::vector<hull> ships_;
        std::vector<flow_wall> walls_;
    };
}

#endif
