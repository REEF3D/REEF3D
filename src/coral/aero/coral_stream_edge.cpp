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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
#include"coral/aero/coral_stream_edge.h"
#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<cmath>

namespace coral
{

namespace
{
    // velocity of a flat panel with one source per area; on the panel: along it only
    Vec3 source_panel(const Vec3 &p, const Vec3 *c, const Vec3 &n)
    {
        Vec3 v = Vec3::Zero(), r[4];
        double d[4];
        for(int i=0; i<4; ++i) {r[i] = c[i] - p; d[i] = r[i].norm();}
        for(int i=0; i<4; ++i)
        {
            const int j = (i + 1)%4;
            const Vec3 e = c[j] - c[i];
            const double l = e.norm(), s = d[i] + d[j];
            if(l > 0.0) v += std::log((s + l)/std::max(s - l, 1.0e-12*l))/l*e.cross(n);
        }
        // the solid angle, by two triangles; the corners run anticlockwise about n
        double a = 0.0;
        for(int k=1; k<3; ++k)
        {
            const int i = k, j = k + 1;
            a += 2.0*std::atan2(r[0].dot(r[i].cross(r[j])), d[0]*d[i]*d[j] + r[0].dot(r[i])*d[j] + r[0].dot(r[j])*d[i] + r[i].dot(r[j])*d[0]);
        }
        return (v - a*n)/(4.0*M_PI);
    }
}

stream_edge::stream_edge(const shape &s, double q, int around, int along) : s_(s), q_(q)
{
    const Vec3 ax = s_.axis.normalized(), e1 = ax.unitOrthogonal(), e2 = ax.cross(e1);
    // rows: from the start to the surface and from there to the end, their lengths grow from it to both sides
    const int n1 = std::max(2, along/3), n2 = along - n1;
    const double x1 = std::clamp(s_.at, 0.0, s_.length);
    std::vector<double> x;
    auto grow = [](double t, double len, double h) {const double p = std::max(1.0, std::log(len/h)/std::log(4.0)); return len*std::pow(t, p);};
    for(int i=n1; i>0; --i) x.push_back(x1 - grow((double)i/n1, x1, 0.5*s_.scale));
    for(int i=0; i<=n2; ++i) x.push_back(x1 + grow((double)i/n2, s_.length - x1, 0.5*s_.scale));
    // a polygon with the area of the circle
    const double R = s_.radius*std::sqrt(2.0*M_PI/around/std::sin(2.0*M_PI/around));
    for(size_t i=1; i<x.size(); ++i)
    {
        if(!(x[i] - x[i-1] > 1.0e-9*s_.length)) continue;
        for(int k=0; k<around; ++k)
        {
            auto at = [&](double y, int j) -> Vec3 {const double t = 2.0*M_PI*j/around; return s_.start + y*ax + R*(std::cos(t)*e1 + std::sin(t)*e2);};
            panel p;
            p.c[0] = at(x[i-1], k); p.c[1] = at(x[i-1], k + 1); p.c[2] = at(x[i], k + 1); p.c[3] = at(x[i], k);
            p.x = 0.25*(p.c[0] + p.c[1] + p.c[2] + p.c[3]);
            p.n = (p.c[1] - p.c[0]).cross(p.c[3] - p.c[0]).normalized();
            if(p.n.dot(p.x - s_.start) < 0.0) {std::swap(p.c[1], p.c[3]); p.n = -p.n;}
            if(s_.mirror != 0.0 && s_.side*(p.x.z() - s_.plane) <= 0.0) continue;
            pan_.push_back(p);
        }
    }
    const int m = panels();
    MatX A(m, m);
    parallel_for(m, [&](int i) {for(int j=0; j<m; ++j) A(i, j) = (i==j ? 0.5 : 0.0) + q_*with_image(pan_[i].x, pan_[j]).dot(pan_[i].n);});
    if(m) lu_.compute(A);
}

Vec3 stream_edge::with_image(const Vec3 &p, const panel &k) const
{
    // of a panel on itself: from its edges, along it, nothing across
    Vec3 v = source_panel(p, k.c, k.n);
    if(&k >= pan_.data() && (p - k.x).squaredNorm() == 0.0) v -= v.dot(k.n)*k.n;
    if(s_.mirror != 0.0)
    {
        const Vec3 w = source_panel(Vec3(p.x(), p.y(), 2.0*s_.plane - p.z()), k.c, k.n);
        v += s_.mirror*Vec3(w.x(), w.y(), -w.z());
    }
    return v;
}

std::vector<Vec3> stream_edge::answer(const std::vector<horseshoe> &h, const std::vector<Vec3> &points) const
{
    const int n = (int)h.size(), m = panels(), np = (int)points.size();
    std::vector<Vec3> v((size_t)np*n, Vec3::Zero());
    if(!m || !n) return v;
    MatX B(m, n);
    parallel_for(m, [&](int i)
    {
        const Vec3 &p = pan_[i].x, r(p.x(), p.y(), 2.0*s_.plane - p.z());
        for(int j=0; j<n; ++j)
        {
            Vec3 w = horseshoe_velocity(p, h[j].a, h[j].b, h[j].ua, h[j].ub, 0.0);
            if(s_.mirror != 0.0)
            {
                const Vec3 u = horseshoe_velocity(r, h[j].a, h[j].b, h[j].ua, h[j].ub, 0.0);
                w += s_.mirror*Vec3(u.x(), u.y(), -u.z());
            }
            B(i, j) = -q_*w.dot(pan_[i].n);
        }
    });
    const MatX X = lu_.solve(B);
    parallel_for(np, [&](int i)
    {
        for(int k=0; k<m; ++k)
        {
            const Vec3 w = with_image(points[i], pan_[k]);
            for(int j=0; j<n; ++j) v[(size_t)i*n + j] += X(k, j)*w;
        }
    });
    return v;
}

}
