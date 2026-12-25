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
// REEF3D::CORAL: linear waves past the cross-section of a long floating body in two dimensions (section_waves): the waves a
// floating breakwater lets through and reflects, its motions, held still and free, in seconds and before any fluid grid.
//   problem      waves of the frequency w and the heading beta (from the normal of the breakwater, x) on a body that is the same
//                along y: phi(x,z) exp(i ky y - i w t), ky = k sin beta: phi_xx + phi_zz - ky^2 phi = 0 in the water,
//                phi_z = w^2/g phi on its surface, no flow through the bed and the body, waves that leave at both ends
//   body         a union of rectangles below the still water surface (box: from x0 to x1, down to z0); they are taken exactly:
//                the grid lines follow their edges
//   method       finite volumes on a grid of rectangles, fine at the body and stretched away from it (per frequency), one sparse
//                LU for the diffraction and the radiation in surge, heave and pitch
//   motions      (-w^2 (M + A) - i w (B + D) + C) xi = X, about the centre of gravity; hydrostatics of the section, springs of the
//                mooring, and a damping of pitch and heave as shares of the critical one: skirts shed vortices, which the theory
//                leaves out, and without damping the pitch at its resonance is far too large
// With oblique waves a free section means a body that follows the wave along its length (short elements); 'held' is the other
// limit (long and stiff, or on piles). A breakwater of real elements lies between them.
// Not in it: viscosity (but for the damping), water on the deck, breaking.

#ifndef CORAL_SECTION_WAVES_H_
#define CORAL_SECTION_WAVES_H_

#include"coral/core/coral_types.h"
#include<array>
#include<complex>
#include<string>
#include<vector>

namespace coral
{
    struct section_box {double x0, x1, z0;};           // from the surface down to z0 < 0

    struct section_waves_options
    {
        std::vector<section_box> box;
        double depth = 0.0;                             // <= 0: deep water
        double rho = 1025.0, g = 9.81;
        double mass = 0.0;                              // [kg/m], <= 0: the displaced water
        double cog_x = 0.0, cog_z = 0.0;
        double gyration = 0.0;                          // about the cog, <= 0: a third of the breadth
        double spring_x = 0.0, spring_z = 0.0;          // [N/m per m]
        double pitch_damping = 0.0;                     // share of the critical damping
        double heave_damping = 0.0;                     // share of the critical damping
        double cell = 0.0;                              // at the body, <= 0: chosen
    };

    struct section_waves_result
    {
        double T, beta, k;
        double Kt, Kr, Kt_held, Kr_held;                // transmitted and reflected over incident amplitude, free and held still
        std::array<std::complex<double>, 3> xi;         // surge, heave [m/m], pitch [rad/m] (positive: the side +x goes down)
        std::array<std::complex<double>, 3> X;          // forces on the body held still [N/m, N m/m per m of amplitude]
        std::array<std::array<double, 3>, 3> A, B;      // added mass and damping per metre
        double drift, drift_held;                       // mean force along x [N/m per m^2 of amplitude]
        int cells;
    };

    class section_waves
    {
    public:
        explicit section_waves(const section_waves_options &o);     // throws on a body without breadth, below the bed, ...
        section_waves_result solve(double T, double beta) const;    // beta [rad], |beta| < 90 deg

        double displaced() const {return rho_area_;}    // [kg/m]
        double mass() const {return mass_;}
        double breadth() const {return x1_ - x0_;}
        double draught() const {return -zb_;}
        static void write(const std::string &file, const section_waves &s, const std::string &name, const std::vector<section_waves_result> &r);

    private:
        section_waves_options o_;
        double x0_, x1_, zb_, area_, rho_area_, mass_, I_;
        double C_[3][3];
        bool solid(double x, double z) const;
    };
}

#endif
