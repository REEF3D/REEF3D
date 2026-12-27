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
// REEF3D::CORAL: biofouling of a net over a deployment: the solidity and the mass per area of net grow with the days in
// the sea. Growth curve: a table (day, increase of the solidity, mass per area), or the logistic curve
//   G(d) = (L(d) - L(0))/(1 - L(0)),  L(d) = 1/(1 + exp(-(d - d50)/tau)),
// times the increase of the solidity and the mass at the end of the growth. The growth falls with the depth as
// exp(z/z0) (light), and washing leaves a share of it: from there it goes on along the curve.
// The day of the run: day0 + rate t (rate in days per second of the simulation; 1/86400: real time, larger: a
// deployment in fast motion, 0: the fouling of day0 throughout).

#ifndef CORAL_BIOFOULING_H_
#define CORAL_BIOFOULING_H_

#include<utility>
#include<vector>

namespace coral
{
    class biofouling
    {
    public:
        struct state {double Sn = 0.0, mass = 0.0;};     // solidity, mass per area of net [kg/m^2]
        struct row {double day, dSn, mass;};

        static biofouling table(std::vector<row> rows);
        static biofouling logistic(double dSn, double mass, double d50, double tau);

        void set_time(double day0, double rate) {day0_ = day0; rate_ = rate;}
        void set_depth_scale(double z0) {z0_ = z0;}                 // <= 0: the same at all depths
        void set_density(double r) {rho_ = r;}
        void add_washing(double day, double keep);
        double density() const {return rho_;}                       // of the growth [kg/m^3]

        double day(double t) const {return day0_ + rate_*t;}
        // at the time t [s] of the run, at the height z of a net of solidity Sn0
        state at(double t, double z, double Sn0) const;
        // growth on a day without the depth: increase of the solidity, mass
        std::pair<double,double> growth(double day) const;

    private:
        std::pair<double,double> curve(double age) const;
        std::vector<row> rows_;
        double dSn_ = 0.0, mass_ = 0.0, d50_ = 30.0, tau_ = 10.0;
        double day0_ = 0.0, rate_ = 1.0/86400.0, z0_ = 0.0, rho_ = 1100.0;
        std::vector<std::pair<double,double>> wash_;
    };
}

#endif
