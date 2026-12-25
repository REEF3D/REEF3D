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
// REEF3D::CORAL: the wind's drag on slender members (towers, as AeroDyn's TwrAero): per length
//   f = 1/2 rho_air Cd D |u_n| u_n,   u_n = (u - v) - ((u - v) . e) e,
// u the inflow at the point (wind field, frozen turbulence, the tower points of a TurbSim file), v the member's velocity, e
// its axis; strips along each element at their centres, the force shared by the element's two end points (linear).
// D and Cd per strip from a table in z (AeroDyn's TwrElev, TwrDiam, TwrCd), taken at the set-up position, or constant.
// No load where the strip is below the still water level (z < 0). Channels <name>_Fx _Fy _Fz (global, N).

#ifndef CORAL_WIND_DRAG_H_
#define CORAL_WIND_DRAG_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_points.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    class member_wind_drag : public load
    {
    public:
        struct element
        {
            std::shared_ptr<const point_set> pts;
            int a = -1, b = -1;                 // its end points in pts
            std::vector<double> D, Cd;          // per strip
        };
        member_wind_drag(std::vector<element> elements, std::shared_ptr<const wind_inflow> wind, double rho_air,
                         const std::string &name);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.insert(b.end(), bodies_.begin(), bodies_.end());}
        void coupled_coordinates(std::vector<int> &c) const override {c.insert(c.end(), coords_.begin(), coords_.end());}
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // total force (global) of all strips
        Vec3 total(const model&, double t) const;

    private:
        template<class Sink> void strips(const model&, double t, Sink sink) const;
        std::vector<element> elem_;
        std::shared_ptr<const wind_inflow> wind_;
        double rho_;
        std::string name_;
        std::vector<int> bodies_, coords_;
    };
}

#endif
