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
// REEF3D::CORAL: the wind on a shell that floats flat on the water (a membrane with solar modules in a ring), quasi-steady.
// The wind is taken at one height z_ref above the still water, w = u(x, y, z_ref, t) - v with v the velocity of the point: a
// flat sheet rides on the waves, and all coefficients refer to that wind (q = 1/2 rho_air |w_h|^2, w_h its horizontal part).
//   friction   Cf q along the wind, per area
//   pressure   -Cp q along the upward normal n, per area (Cp < 0: suction, the sheet is pulled up). Cp from a table over the
//              distance d from the edge the wind comes over; the flow separates at the edge and comes back to the sheet.
//              Where it crosses the edge at the angle phi to its normal: Cp = cos^2(phi) Cp(d), d = s cos(phi), s the
//              distance along the wind (the flow along an edge does not separate: the independence principle)
//              A second table over the distance to the edge the wind leaves by is added in the same way: the wind is held up in
//              front of the collar there
//   edge       what stands above the water along the edge (a floating collar, a railing): 1/2 rho_air CdD |w_n| w_n per
//              length, w_n the wind across the edge, CdD [m] for the side the wind comes from and for the lee side
// The outline of the sheet is taken as convex. The water below knows nothing of the wind but through the sheet: with fluid_sheet
// the suction is taken over by the water, whose pressure under the sheet falls by it (no air under the sheet).
// Channels <name>_Fx _Fy _Fz (all together), _friction and _edge (their size along the wind at the centre) and _U (that wind).

#ifndef CORAL_SHEET_WIND_H_
#define CORAL_SHEET_WIND_H_

#include"coral/core/coral_load.h"
#include"coral/structure/coral_shell.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    class sheet_wind : public load
    {
    public:
        struct settings
        {
            double rho = 1.225, z_ref = 10.0;
            double Cf = 0.0;
            std::vector<std::pair<double, double>> Cp, Cp_lee;      // distance from the edge [m], Cp; held beyond the ends
            double CdD_wind = 0.0, CdD_lee = 0.0;           // [m]
        };
        // the shell has to live as long as the load (both belong to the model)
        sheet_wind(const model&, const shell&, std::shared_ptr<const wind_inflow>, const settings&, const std::string &name="wind");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.insert(b.end(), body_.begin(), body_.end());}
        void eval(const model&, double t, VecX &f) const override;
        // the damping by the relative wind and the pressure that turns with the facets; the change of the distances and of the
        // wind with the position is left out
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        struct parts {Vec3 friction = Vec3::Zero(), pressure = Vec3::Zero(), edge = Vec3::Zero();};
        parts total(const model&, double t) const;
        // the pressure coefficient of every facet now
        std::vector<double> pressure_coefficients(const model&, double t) const;

    private:
        struct state {std::vector<Vec3> x, v; Vec3 mid, w; double L;};
        void points(const model&, double t, state&) const;
        double coefficient(const state&, const Vec3 &c, const Vec3 &e) const;
        // the shares of the corners of a cell in its mean Cp, from the coefficient at 16 points: the suction behind the edge is
        // narrower than a facet, and one point per facet would make the force depend on how the mesh lies to the wind
        void shares(const state&, const std::vector<int> &cell, const Vec3 &e, double cp[4]) const;
        // from c against e to the outline: the share of one table
        double behind_edge(const state&, const Vec3 &c, const Vec3 &e, const std::vector<std::pair<double, double>>&) const;
        static double table(const std::vector<std::pair<double, double>>&, double d);
        Vec3 wind(const Vec3 &p, double t) const {return wind_->velocity(Vec3(p(0), p(1), s_.z_ref), t);}

        std::string name_;
        const shell &sh_;
        std::shared_ptr<const wind_inflow> wind_;
        settings s_;
        std::vector<int> body_;
        struct edge {int a, b; double side;};       // side +1: the sheet is left of a -> b
        std::vector<edge> edge_;
    };
}

#endif
