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

#include"coral/rock/coral_rock_index.h"
#include<algorithm>
#include<cmath>

namespace coral
{

long rock_index::cell(double x, double y) const
{
    const int i = (int)std::floor((x - xc_)/hc_), j = (int)std::floor((y - yc_)/hc_);
    return i < 0 || j < 0 || i >= nx_ || j >= ny_ ? -1 : (long)j*nx_ + i;
}

void rock_index::build(const std::vector<dem_shape> &shapes, const std::vector<dem_body> &bodies)
{
    double x0 = 1.0e30, x1 = -1.0e30, y0 = 1.0e30, y1 = -1.0e30, rm = 0.0;
    for(const dem_body &B : bodies)
    {
        if(!B.active) continue;
        const double r = shapes[B.shape].rbound;
        x0 = std::min(x0, B.x(0) - r);
        x1 = std::max(x1, B.x(0) + r);
        y0 = std::min(y0, B.x(1) - r);
        y1 = std::max(y1, B.x(1) + r);
        rm = std::max(rm, r);
    }
    for(auto &c : cells_) c.clear();
    if(!(x1 > x0))
    {
        nx_ = ny_ = 0;
        return;
    }
    hc_ = std::max({rm, (x1 - x0)/1000.0, (y1 - y0)/1000.0});
    // a tube beside the outermost rocks still finds them
    xc_ = x0 - 2.0*hc_;
    yc_ = y0 - 2.0*hc_;
    nx_ = (int)((x1 - x0)/hc_) + 5;
    ny_ = (int)((y1 - y0)/hc_) + 5;
    cells_.resize(std::max(cells_.size(), (size_t)nx_*ny_));
    for(size_t i=0; i<bodies.size(); ++i)
        if(bodies[i].active)
            cells_[cell(bodies[i].x(0), bodies[i].x(1))].push_back((int)i);
}

void rock_index::find(const std::vector<dem_shape> &shapes, const std::vector<dem_body> &bodies, const Vec3 &x, double r, double margin, std::vector<obstacle_contact> &out) const
{
    if(nx_ == 0) return;
    const int m = (int)std::ceil((hc_ + r + margin)/hc_);
    const int i0 = (int)std::floor((x(0) - xc_)/hc_), j0 = (int)std::floor((x(1) - yc_)/hc_);
    for(int j=std::max(0, j0-m); j<=std::min(ny_-1, j0+m); ++j)
        for(int i=std::max(0, i0-m); i<=std::min(nx_-1, i0+m); ++i)
            for(int b : cells_[(size_t)j*nx_ + i])
            {
                const dem_body &B = bodies[b];
                const dem_shape &S = shapes[B.shape];
                const Vec3 d = x - B.x;
                if(d.norm() > S.rbound + r + margin) continue;
                const Vec3 y = B.R.transpose()*d;
                const double f = S.sdf(y);
                if(f - r > margin) continue;
                Vec3 n = B.R*S.sdf_grad(y);
                const double nn = n.norm();
                if(!(nn > 0.0)) continue;
                obstacle_contact c;
                c.id = b;
                c.n = n/nn;
                c.gap = f - r;
                c.xb = x - f*c.n;
                if(!B.fixed) c.v = B.v + B.w.cross(Vec3(c.xb - B.x));
                out.push_back(c);
            }
}

double rock_index::top(const std::vector<dem_shape> &shapes, const std::vector<dem_body> &bodies, double x, double y, double r) const
{
    if(nx_ == 0) return -1.0e30;
    const int m = (int)std::ceil((hc_ + r)/hc_);
    const int i0 = (int)std::floor((x - xc_)/hc_), j0 = (int)std::floor((y - yc_)/hc_);
    std::vector<int> near;
    double z = -1.0e30, zl = 1.0e30;
    for(int j=std::max(0, j0-m); j<=std::min(ny_-1, j0+m); ++j)
        for(int i=std::max(0, i0-m); i<=std::min(nx_-1, i0+m); ++i)
            for(int b : cells_[(size_t)j*nx_ + i])
            {
                const dem_body &B = bodies[b];
                const double R = shapes[B.shape].rbound + r;
                if(std::hypot(B.x(0) - x, B.x(1) - y) >= R) continue;
                near.push_back(b);
                z = std::max(z, B.x(2) + R);
                zl = std::min(zl, B.x(2) - R);
            }
    // down in steps of the distance to the nearest rock
    while(z > zl)
    {
        double d = 1.0e30;
        for(int b : near)
        {
            const dem_body &B = bodies[b];
            d = std::min(d, shapes[B.shape].sdf(B.R.transpose()*(Vec3(x, y, z) - B.x)) - r);
        }
        if(d < 1.0e-4) return z;
        z -= d;
    }
    return -1.0e30;
}

bool rock_index::add(int b, double x, double y)
{
    const long c = cell(x, y);
    if(c >= 0) cells_[c].push_back(b);
    return c >= 0;
}

}
