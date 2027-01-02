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
// REEF3D::CORAL: the wind load on a ship above the water, hull and superstructure, by coefficients over the direction of
// the apparent wind (a moored ship in a squall, the windage beside sails).
//
// In the horizontal axes of the body (x forward, y to port, heading psi; heel and trim do not turn them). The apparent wind
// is that of the inflow at the height z above amidships (the point) less the velocity of the ship there, V its horizontal part;
// eps the angle it comes from: 0 from ahead, 90 deg from the beam, 180 from astern, q = 1/2 rho_a V^2:
//   X = q A_F CX(eps),   Y = q A_L CY(eps) towards the lee side,   N = q A_L L CN(eps) about the point,   lever x_c = L CN/CY
// Y acts at the height z_c above the water: the roll moment.
//
// Blendermann (1994), J. Wind Eng. Ind. Aerodyn. 51, 339-351:
//   CX = -CDl_AF cos(eps)/D,  CY = CDt sin(eps)/D,  D = 1 - delta/2 (1 - CDl/CDt) sin^2(2 eps),  CDl = CDl_AF A_F/A_L
//   x_c = s_L - 0.18 L (eps - pi/2),  z_c = kappa s_H
// CDl_AF for the wind from ahead and from astern (they change at 90 deg, where CX = 0), s_L, s_H: the centroid of the lateral
// area forward of the point and above the water. The coefficients of a type of ship: hull_wind_type.
// Or a table eps CX CY CN (0 .. 180 deg, linear): model tests, OCIMF (whose angle is 180 deg from ahead: turn it).
// The coefficients are those of the mean flow: the wind is taken as uniform over the ship.
//
// Strips (optional): the side above the water cut along the ship, x0 .. x1 forward of the point, h its height, and each strip
// into layers. Every piece of the area dA feels the wind of its own, relative to the velocity of the ship there:
//   W = s(z) U(P_i, t - tau_i) - v_i,   tau_i = (r_i - r_0).e/c_f
// tau: the front of a squall that travels with the wind (direction e) at the speed c_f (0: no delay); s: the shelter below.
//   dY = q CY(eps) f_i g(z/h) dA,   f_i = a + b x_i,   sum f_i A_i = A, sum f_i A_i x_i = A x_c:  in one wind over the whole ship
//   the strips give Y and N of the coefficients exactly, more on the end where the wind arrives
//   g = (1 + m) (z/h)^m with its centre at kappa h/2 (kappa > 1: the upper part takes more; 0.95 h at most). The roll moment
//   has the lever kappa s_H, and what shelter moves the force up in the strip
// X is taken with the unsheltered wind at the end where it arrives. The areas are scaled to A_L.
//
// Shelter behind an obstacle beside the ship (a container yard on the quay), height H above the ground at z_q, distance d
// across from the ship's side, for the wind from its side only, d/|sin| along the wind. Perera (1981), J. Wind Eng. Ind.
// Aerodyn. 8, 93-104, the far wake of fences, with the wind at its own height (1/7 profile, n = 0.14):
//   s = 1 - 9.75 (1 - P) (H/x) eta exp(-0.67 eta^1.5) (H/z)^n,   eta = z/H (K x/H)^(-1/(n+2)),   K = 0.32/ln(H/z0)
// P: gaps, or what else makes the wake weaker. Below the height of the largest deficit (and below the ground, the quay's face)
// its value. The formula was fitted from x = 7.5 H on; full-scale fences show less shelter below H (Pena et al. 2016,
// Wind Energ. Sci. 1, 101-114).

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

        struct strip {double x0, x1, h, H = 0.0, d = 0.0;};     // H 0: open
        std::vector<strip> strips;               // empty: one force on the ship
        double front = 0.0;                      // speed of the front [m/s], 0: the same wind everywhere at once
        int lee = 0;                             // the obstacles to port 1, to starboard -1, none 0
        double zq = 0.0, gaps = 0.0, z0 = 0.03;  // ground of the obstacles above the water, P, its roughness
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

        // CX, CY and CN at the angle eps [rad], 0 .. pi
        void coefficients(double eps, double &cx, double &cy, double &cn) const;
        // V, eps: the wind at amidships without shelter; eps signed, positive from port; horizontal axes, N and K (roll) about
        // the point
        struct result {double V, eps, X, Y, N, K;};
        result loads(const model&, double t) const;
        // of a steady wind V from the angle eps on the ship at rest, without strips and shelter
        result steady(double V, double eps) const;
        Vec3 point() const {return s_;}          // in the body

        // wind at the height z above the ground over the free one, x behind an obstacle of the height H
        static double shelter(double z, double H, double x, double gaps, double z0);

    private:
        std::string name_;
        int b_;
        Vec3 s_;
        std::shared_ptr<const wind_inflow> wind_;
        hull_wind_settings set_;

        static const int layers = 12;
        struct piece {double x, h, A, H, d;};
        std::vector<piece> p_;                   // the strips, areas scaled to A_L
        double A1_ = 0.0, A2_ = 0.0;             // sum A x, sum A x^2
        double g_[layers], zl_[layers], zc_ = 0.0;     // share of the side force of a layer, its centre and that of all over h
        result strip_loads(const model&, double t) const;
    };
}

#endif
