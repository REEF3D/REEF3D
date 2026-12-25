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
// REEF3D::CORAL: the wind load on a ship above the water, hull and superstructure, by coefficients over the direction of
// the apparent wind (a moored ship in a squall, the windage beside sails).
//
// In the horizontal axes of the body (x forward, y to port, heading psi; heel and trim do not turn them). The apparent wind
// is that of the inflow at the height z above amidships (the point) less the velocity of the ship there, V its horizontal part;
// eps the angle it comes from: 0 from ahead, 90 deg from the beam, 180 from astern, q = 1/2 rho_a V^2:
//   X = q A_F CX(eps),   Y = q A_L CY(eps) towards the lee side,   N = x_c Y about the point,   x_c = L CN/CY
// Y acts at the height z_c above the water: the roll moment.
//
// Blendermann (1994), J. Wind Eng. Ind. Aerodyn. 51, 339-351:
//   CX = -CDl_AF cos(eps)/D,  CY = CDt sin(eps)/D,  D = 1 - delta/2 (1 - CDl/CDt) sin^2(2 eps),  CDl = CDl_AF A_F/A_L
//   x_c = s_L - 0.18 L (eps - pi/2),  z_c = kappa s_H
// CDl_AF for the wind from ahead and from astern (they change at 90 deg, where CX = 0), s_L, s_H: the centroid of the lateral
// area forward of the point and above the water. The coefficients of a type of ship: hull_wind_type.
// Or a table eps CX CY CN (0 .. 180 deg, linear): model tests, OCIMF (whose angle is 180 deg from ahead: turn it).
// The coefficients are those of the mean flow: the wind is taken as uniform over the ship.

#ifndef CORAL_HULL_WIND_H_
#define CORAL_HULL_WIND_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct hull_wind_settings
    {
        Vec3 point = Vec3::Zero();               // amidships at the water line, global at the set-up
        double L = 0.0, AF = 0.0, AL = 0.0;      // length over all [m], frontal and lateral area above the water [m^2]
        double sL = 0.0, sH = 0.0;               // centroid of A_L: forward of the point, above the water (sH 0: half of A_L/L)
        double z = 10.0;                         // height of the wind above the water line [m]
        double rho = 1.225;
        double CDt = 0.0, CDl_bow = 0.0, CDl_stern = 0.0, delta = 0.0, kappa = 1.0;     // Blendermann
        std::vector<double> eps, CX, CY, CN;     // table, eps in rad from 0 to pi (empty: Blendermann)
    };

    // Blendermann's coefficients of a type of ship; false if unknown
    bool hull_wind_type(const std::string &type, hull_wind_settings&);

    class hull_wind : public load
    {
    public:
        hull_wind(const model&, int body, std::shared_ptr<const wind_inflow>, const hull_wind_settings&, const std::string &name="wind");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // CX, CY >= 0 and the lever x_c [m] at the angle eps [rad], 0 .. pi
        void coefficients(double eps, double &cx, double &cy, double &xc) const;
        struct result {double V, eps, X, Y, N;};        // eps signed, positive from port; horizontal axes, N about the point
        result loads(const model&, double t) const;

    private:
        std::string name_;
        int b_;
        Vec3 s_;
        std::shared_ptr<const wind_inflow> wind_;
        hull_wind_settings set_;
    };
}

#endif
