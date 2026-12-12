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
// REEF3D::CORAL: body-nonlinear Froude-Krylov and hydrostatic loads on a rigid body: the pressure of the undisturbed
// waves and the hydrostatic pressure integrated over the instantaneous wetted surface of the hull, the part of a
// ship's or a floater's response that grows with the wave height (bow flare, a stern counter, the deck edge, large
// roll), beside the linear radiation and diffraction of a database:
//   F = -int_{S_w(t)} p n dS,   p = -rho g z + p_d(x, y, z', t),   M = -int (r - x_G) x p n dS
// S_w(t): the triangles of the hull (with its freeboard) at the body's position, cut at the incident wave elevation
// eta (linear between the vertices). p_d: the dynamic pressure of the wave source; with Wheeler's stretching it is
// taken at z' = (z - eta) d/(d + eta) (deep water: z - eta), so that p = 0 on the surface z = eta; without, at
// min(z, 0) (the linear pressure, constant above the still water level). Three points per wet triangle (edge
// midpoints: exact for a pressure linear over the triangle).
// Forward speed U (a database at speed: the frame moves with the ship): the waves are taken at x + U t.
//
// Beside hydro_load (Cummins) with its full linear excitation: `linear_fk` subtracts the linear Froude-Krylov force of
// the same waves on the mean wetted surface (the triangles at the initial position below z = 0), so that the
// database's diffraction force remains, and the hydrostatics there are switched off (no_hydrostatics; the buoyancy and
// the restoring are in the integral here). Gravity is a separate load.

#ifndef CORAL_FK_LOAD_H_
#define CORAL_FK_LOAD_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<array>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct fk_settings
    {
        double rho = 1000.0, g = 9.81;
        double depth = -1.0;          // for the stretching; <= 0: deep water
        double speed = 0.0;           // the frame moves with the ship at U along +x
        bool wheeler = true;
        bool hydrostatic = true;      // the hydrostatic pressure -rho g z
        bool dynamic = true;          // the waves' dynamic pressure
        bool linear_fk = false;       // subtract the linear Froude-Krylov force on the mean wetted surface
    };

    class fk_load : public load
    {
    public:
        // tri: the hull's triangles in global coordinates at the body's present position, (b - a) x (c - a) into the fluid
        fk_load(const model&, int body, const std::vector<std::array<Vec3,3>> &tri, std::shared_ptr<const wave_kinematics>,
                const fk_settings&, const std::string &name="fk");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;

        // force and moment about the body's centre of gravity (global): the integral over the wetted surface at the
        // body's position; wet (if given): the wetted area
        Vec6 force(const model&, double t, double *wet=nullptr) const;
        // the linear Froude-Krylov force on the mean wetted surface, moment about the initial centre of gravity
        Vec6 linear_fk(double t) const;
        // the load of eval: force - linear_fk (if set)
        Vec6 total(const model&, double t) const;

        void channel_names(std::vector<std::string> &c) const override;
        void channel_values(const model&, double t, std::vector<double> &v) const override;

    private:
        // -int p n dS and its moment about x0 over the triangles cut at f = z - eta = 0 (eta: the waves, or 0 with linear)
        Vec6 integrate(const std::vector<std::array<Vec3,3>> &tri, const Mat3 *R, const Vec3 &x, const Vec3 &x0, double t,
                       bool linear, double *wet) const;

        std::string name_;
        int b_;
        std::vector<std::array<Vec3,3>> tri_;      // body frame
        std::vector<std::array<Vec3,3>> mean_;     // global, initial position
        Vec3 x0_;
        std::shared_ptr<const wave_kinematics> w_;
        fk_settings s_;
    };
}

#endif
