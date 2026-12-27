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

#include"coral/reef3d/coral_cages.h"
#include"coral/aqua/coral_net.h"
#include"coral/io/coral_input.h"
#include<algorithm>
#include<cmath>

using coral::Vec3;
using coral::Mat3;

coral_cages::coral_cages(coral::coral_case &c) : c_(c)
{
    for(const auto &f : c.fish_nets)
    {
        pen p;
        p.s = f.first;
        const auto &x = p.s->converged();
        const auto &P = p.s->panels();
        for(int k : p.s->part_panels(f.second))
        {
            const auto &q = P[k];
            for(int i=2; i<q.np; ++i) p.tri.push_back({x[q.n[0]], x[q.n[i-1]], x[q.n[i]]});
            for(int i=0; i<q.np; ++i) p.n.push_back(q.n[i]);
        }
        std::sort(p.n.begin(), p.n.end());
        p.n.erase(std::unique(p.n.begin(), p.n.end()), p.n.end());
        // the lid over the top row, its triangles turned as the panels: outwards
        const std::vector<int> &top = p.s->part_top(f.second);
        Vec3 m = Vec3::Zero();
        for(int i : top) m += x[i]/double(top.size());
        std::vector<int> ring(top);
        std::sort(ring.begin(), ring.end(), [&](int a, int b)
            {return std::atan2(x[a](1) - m(1), x[a](0) - m(0)) < std::atan2(x[b](1) - m(1), x[b](0) - m(0));});
        for(size_t i=0; i<ring.size(); ++i) p.tri.push_back({m, x[ring[i]], x[ring[(i+1)%ring.size()]]});

        p.c0.setZero();
        for(int i : p.n) {p.x0.push_back(x[i]); p.c0 += x[i]/double(p.n.size());}
        Mat3 S = Mat3::Zero();
        for(const Vec3 &q : p.x0) S += (q - p.c0)*(q - p.c0).transpose();
        p.G = S.inverse();
        p.A.setIdentity();
        p.c = p.c0;
        pens_.push_back(p);
    }
}

void coral_cages::update()
{
    for(pen &p : pens_)
    {
        const auto &x = p.s->converged();
        p.c.setZero();
        for(int i : p.n) p.c += x[i]/double(p.n.size());
        Mat3 S = Mat3::Zero();
        for(size_t i=0; i<p.n.size(); ++i) S += (x[p.n[i]] - p.c)*(p.x0[i] - p.c0).transpose();
        p.A = S*p.G;
    }
    ++moves_;
}

bool coral_cages::carry(double *x) const
{
    const Vec3 q = Vec3(x[0], x[1], x[2]) - c_.fluid_origin;
    for(const pen &p : pens_)
    {
        // inside: the panels and the lid fill the whole solid angle around the point
        double w = 0.0;
        for(const auto &t : p.tri)
        {
            const Vec3 a = t[0] - q, b = t[1] - q, c = t[2] - q;
            const double la = a.norm(), lb = b.norm(), lc = c.norm();
            w += 2.0*std::atan2(a.dot(b.cross(c)), la*lb*lc + a.dot(b)*lc + b.dot(c)*la + c.dot(a)*lb);
        }
        if(std::fabs(w) < 2.0*M_PI)
            continue;
        const Vec3 y = p.c + p.A*(q - p.c0) + c_.fluid_origin;
        for(int d=0; d<3; ++d) x[d] = y(d);
        return true;
    }
    return false;
}

double coral_cages::see(const double *x, const double *e, double D) const
{
    const Vec3 o = Vec3(x[0], x[1], x[2]) - c_.fluid_origin, d(e[0], e[1], e[2]);
    double best = D;
    for(const coral::net_system *s : c_.nets)
    {
        const auto &X = s->converged();
        for(const auto &q : s->panels())
            for(int i=2; i<q.np; ++i)
            {
                // Moeller-Trumbore
                const Vec3 &a = X[q.n[0]];
                const Vec3 e1 = X[q.n[i-1]] - a, e2 = X[q.n[i]] - a, h = d.cross(e2);
                const double det = e1.dot(h);
                if(std::fabs(det) < 1.0e-14)
                    continue;
                const Vec3 r = o - a, k = r.cross(e1);
                const double u = r.dot(h)/det, v = d.dot(k)/det, t = e2.dot(k)/det;
                if(u >= 0.0 && v >= 0.0 && u + v <= 1.0 && t >= 0.0)
                    best = std::min(best, t);
            }
    }
    return best;
}
