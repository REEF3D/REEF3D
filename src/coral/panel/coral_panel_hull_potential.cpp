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
#include"coral/panel/coral_panel_hull_potential.h"
#include"coral/core/coral_parallel.h"
#include"coral/panel/coral_panel_images.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

std::vector<panel> closed_hull(const panel_mesh &m, bool water)
{
    std::vector<panel> p;
    for(const panel &q : m.p) if(!q.lid) p.push_back(q);
    if(p.size() < 4) throw std::runtime_error("hull flow: no panels");
    double top = 0.0, big = 0.0;
    for(const panel &q : p) {for(int k = 0; k < q.nv; ++k) top = std::max(top, q.v[k].z()); big = std::max(big, q.size);}
    if(water && top > 0.01*big) throw std::runtime_error("hull flow: the mesh reaches above the water, z = 0");
    // open edges leave a hole through which water would go
    Vec3 a = Vec3::Zero();
    double S = 0.0;
    for(const panel &q : p) {a += q.area*q.n; S += q.area;}
    if(water) a.z() = 0.0;
    if(a.norm() > 1e-3*S) throw std::runtime_error("hull flow: the mesh is not closed below the water (sum of its normals " + std::to_string(a.norm()/S) + " of its area)");
    return p;
}

hull_potential::hull_potential(const panel_mesh &m, bool mirror) : p_(closed_hull(m, mirror)), mirror_(mirror)
{
    const int n = size();
    MatX A(n, n);
    parallel_for(n, [&](int j) {for(int i = 0; i < n; ++i) A(i, j) = p_[i].n.dot(unit(j, p_[i].c, i == j));});
    lu_ = std::make_shared<const Eigen::PartialPivLU<MatX>>(std::move(A));
}

Vec3 hull_potential::unit(int j, const Vec3 &x, bool self, double *phi) const
{
    double s;
    const Vec3 g = -panel_images(p_[j], x, self, 0, mirror_ ? 1 : 0, s)/(4.0*M_PI);
    if(phi) *phi = -s/(4.0*M_PI);
    return g;
}

VecX hull_potential::sources(const std::vector<Vec3> &v) const
{
    VecX b(size());
    for(int i = 0; i < size(); ++i) b(i) = -p_[i].n.dot(v[i]);
    VecX s = lu_->solve(b);
    // a closed hull neither gives nor takes water. On flat panels a little is left; in the ship's own stream it would be a force that is not there
    double m = 0.0, S = 0.0;
    for(int i = 0; i < size(); ++i) {m += s(i)*p_[i].area; S += p_[i].area;}
    s.array() -= m/S;
    return s;
}

Vec3 hull_potential::velocity(const VecX &s, const Vec3 &x, int self) const
{
    Vec3 v = Vec3::Zero();
    for(int j = 0; j < size(); ++j) v += s(j)*unit(j, x, j == self);
    return v;
}

double hull_potential::potential(const VecX &s, const Vec3 &x, int self) const
{
    double f = 0.0, q;
    for(int j = 0; j < size(); ++j) {unit(j, x, j == self, &q); f += s(j)*q;}
    return f;
}

std::vector<Vec3> hull_potential::on_hull(const VecX &s) const
{
    std::vector<Vec3> v(size());
    parallel_for(size(), [&](int i) {v[i] = velocity(s, p_[i].c, i);});
    return v;
}

hull_potential::load hull_potential::force(const VecX &s, const std::vector<Vec3> &v, double rho) const
{
    load f;
    for(int i = 0; i < size(); ++i)
    {
        const Vec3 d = -rho*s(i)*p_[i].area*v[i];
        f.F += d;
        f.M += p_[i].c.cross(d);
    }
    return f;
}

hull_potential::load hull_potential::pressures(const std::vector<Vec3> &V, double rho, const std::vector<double> *part) const
{
    load f;
    for(int i = 0; i < size(); ++i)
    {
        const Vec3 d = (part ? (*part)[i] : 1.0)*0.5*rho*V[i].squaredNorm()*p_[i].area*p_[i].n;
        f.F += d;
        f.M += p_[i].c.cross(d);
    }
    return f;
}

}
