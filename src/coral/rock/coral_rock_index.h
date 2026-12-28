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
// REEF3D::CORAL: which rocks are near a point of a line: cells over (x, y) with the rocks whose centre lies in them, the level sets
// of their shapes. Used by the rocks of CORAL (rock_bed) and by those of the resolved fluid (fluid_rocks).

#ifndef CORAL_ROCK_INDEX_H_
#define CORAL_ROCK_INDEX_H_

#include"dem_core.h"
#include"coral/mooring/coral_obstacles.h"
#include<algorithm>
#include<cmath>
#include<vector>

namespace coral
{
    class rock_index
    {
    public:
        void build(const std::vector<dem_shape>&, const std::vector<dem_body>&);
        // as line_obstacles, id: the index of the body
        void find(const std::vector<dem_shape>&, const std::vector<dem_body>&, const Vec3 &x, double r, double margin, std::vector<obstacle_contact>&) const;
        double top(const std::vector<dem_shape>&, const std::vector<dem_body>&, double x, double y, double r) const;
        // for f(body) over the bodies in the cells within R of (x, y); f returns false to stop; false: stopped
        template<class F> bool around(double x, double y, double R, F &&f) const
        {
            if(nx_ == 0) return true;
            const int m = (int)std::ceil((hc_ + R)/hc_);
            const int i0 = (int)std::floor((x - xc_)/hc_), j0 = (int)std::floor((y - yc_)/hc_);
            for(int j=std::max(0, j0-m); j<=std::min(ny_-1, j0+m); ++j)
                for(int i=std::max(0, i0-m); i<=std::min(nx_-1, i0+m); ++i)
                    for(int b : cells_[(size_t)j*nx_ + i])
                        if(!f(b)) return false;
            return true;
        }
        // a body that has joined; false: outside the cells (build again)
        bool add(int b, double x, double y);

    private:
        long cell(double x, double y) const;
        double hc_ = 1.0, xc_ = 0.0, yc_ = 0.0;
        int nx_ = 0, ny_ = 0;
        std::vector<std::vector<int>> cells_;
    };
}

#endif
