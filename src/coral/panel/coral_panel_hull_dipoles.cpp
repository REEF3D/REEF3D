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
#include"coral/panel/coral_panel_hull_dipoles.h"
#include"coral/core/coral_parallel.h"
#include"coral/panel/coral_panel_green.h"
#include<algorithm>
#include<cmath>

namespace coral
{
namespace
{
    Vec3 below(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}

    // velocity at x of dipoles 1 on the panel: a vortex ring along its edges
    Vec3 ring(const panel &q, const Vec3 &x)
    {
        Vec3 v = Vec3::Zero(), a = x - q.v[q.nv - 1];
        double A = a.norm();
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 b = x - q.v[k];
            const double B = b.norm(), d = A*B*(A*B + a.dot(b));
            if(d > 1e-24*A*A*B*B) v -= (A + B)/d*a.cross(b);
            a = b;
            A = B;
        }
        return v/(4.0*M_PI);
    }
    // their potential: the solid angle, over 4 pi
    double angle(const panel &q, const Vec3 &x, bool self)
    {
        double s;
        Vec3 g;
        rankine_panel(q, x, self, s, g);
        return -q.n.dot(g)/(4.0*M_PI);
    }
    double to_edge(const Vec3 &x, const Vec3 &a, const Vec3 &b)
    {
        const Vec3 e = b - a;
        const double L = e.squaredNorm(), t = L > 0.0 ? std::min(1.0, std::max(0.0, e.dot(x - a)/L)) : 0.0;
        return (x - a - t*e).norm();
    }
    // a vertex of the one on an edge of the other: also where a panel has two smaller ones beside it
    bool touch(const panel &p, const panel &q)
    {
        const double w = 1.5*(p.warp + q.warp) + 1e-3*std::min(p.size, q.size);
        if((p.c - q.c).norm() > p.size + q.size + w) return false;
        for(int i = 0; i < p.nv; ++i) for(int j = 0; j < q.nv; ++j)
            if(to_edge(p.v[i], q.v[j], q.v[(j + 1)%q.nv]) < w || to_edge(q.v[j], p.v[i], p.v[(i + 1)%p.nv]) < w) return true;
        return false;
    }
}

hull_dipoles::hull_dipoles(const panel_mesh &m) : p_(closed_hull(m, true))
{
    const int n = size();
    MatX A(n, n);
    D_.resize(n, n);
    parallel_for(n, [&](int j)
    {
        for(int i = 0; i < n; ++i)
        {
            const Vec3 &x = p_[i].c, y = below(x);
            A(i, j) = p_[i].n.dot(ring(p_[j], x) - below(ring(p_[j], y)));
            D_(i, j) = angle(p_[j], x, i == j) - angle(p_[j], y, false);
        }
    });
    near_.resize(n);
    std::vector<std::vector<int>> with(n);
    parallel_for(n, [&](int i) {neighbours(i, with[i]);});
    // parts that are closed below the water: equal dipoles all over them move no water. Their mean is set to 0, and what water the mesh lets through is taken out evenly
    std::vector<char> seen(n, 0);
    for(int k = 0; k < n; ++k)
    {
        if(seen[k]) continue;
        std::vector<int> part{k};
        seen[k] = 1;
        double S = 0.0, up = 0.0;
        for(size_t l = 0; l < part.size(); ++l)
        {
            const panel &p = p_[part[l]];
            S += p.area;
            up += p.area*p.n.z();
            for(int j : with[part[l]]) if(!seen[j]) {seen[j] = 1; part.push_back(j);}
        }
        if(std::fabs(up) < 1e-3*S) for(int j : part) for(int i : part) A(i, j) += p_[j].area/(S*std::sqrt(S));
    }
    lu_ = std::make_shared<const Eigen::PartialPivLU<MatX>>(std::move(A));
}

void hull_dipoles::neighbours(int i, std::vector<int> &with)
{
    const panel &p = p_[i];
    const Vec3 e = (p.v[1] - p.v[0]).normalized(), f = p.n.cross(e);
    Eigen::Matrix2d C = Eigen::Matrix2d::Zero(), I = C;
    auto along = [&](const Vec3 &a) {return Eigen::Vector2d(a.dot(e), a.dot(f));};
    std::vector<near> &o = near_[i];
    for(int j = 0; j < size(); ++j)
        for(int s = 0; s < 2; ++s)
        {
            panel q = p_[j];
            if(s)
            {
                for(Vec3 &x : q.v) x = below(x);
                q.c = below(q.c);
            }
            if((!s && j == i) || !touch(p, q)) continue;
            const Vec3 a = q.c - p.c;
            o.push_back({j, s == 1, a});
            C += along(a)*along(a).transpose()/a.norm();        // the squares of the differences weigh 1/distance
            if(!s) with.push_back(j);
        }
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> s(C);
    for(int k = 0; k < 2; ++k) if(s.eigenvalues()(k) > 1e-3*s.eigenvalues()(1)) I += s.eigenvectors().col(k)*s.eigenvectors().col(k).transpose()/s.eigenvalues()(k);
    for(near &q : o)
    {
        const Eigen::Vector2d a = I*along(q.a)/q.a.norm();
        q.a = a(0)*e + a(1)*f;
    }
}

VecX hull_dipoles::dipoles(const std::vector<Vec3> &v) const
{
    VecX b(size());
    for(int i = 0; i < size(); ++i) b(i) = -p_[i].n.dot(v[i]);
    return lu_->solve(b);
}

hull_dipoles::flow hull_dipoles::answer(const std::vector<Vec3> &v) const
{
    flow f;
    f.phi = D_*dipoles(v);
    f.v.resize(size());
    parallel_for(size(), [&](int i)
    {
        f.v[i] = -p_[i].n.dot(v[i])*p_[i].n;
        for(const near &k : near_[i]) f.v[i] += ((k.image ? -1.0 : 1.0)*f.phi(k.j) - f.phi(i))*k.a;
    });
    return f;
}

double hull_dipoles::potential(const VecX &s, const Vec3 &x) const
{
    double f = 0.0;
    for(int j = 0; j < size(); ++j) f += s(j)*(angle(p_[j], x, false) - angle(p_[j], below(x), false));
    return f;
}

}
