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
#include"coral/structure/coral_shell_mesh.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<cstdint>
#include<cstring>
#include<fstream>
#include<limits>
#include<map>
#include<memory>
#include<sstream>
#include<stdexcept>

namespace coral
{

namespace
{
    Vec3 cell_area(const std::vector<Vec3> &x, const std::vector<int> &c)      // area vector
    {
        if(c.size()==3)
            return 0.5*(x[c[1]] - x[c[0]]).cross(x[c[2]] - x[c[0]]);
        return 0.5*(x[c[2]] - x[c[0]]).cross(x[c[3]] - x[c[1]]);
    }
}

shell_mesh shell_mesh::plate(const Vec3 &p, const Vec3 &a, const Vec3 &b, int nx, int ny)
{
    if(nx < 1 || ny < 1)
        throw std::runtime_error("coral::shell_mesh: a plate needs at least one cell along each edge");
    shell_mesh m;
    for(int j=0; j<=ny; ++j)
        for(int i=0; i<=nx; ++i)
            m.x.push_back(p + double(i)/nx*a + double(j)/ny*b);
    for(int j=0; j<ny; ++j)
        for(int i=0; i<nx; ++i)
        {
            const int n = j*(nx+1) + i;
            m.cell.push_back({n, n+1, n+nx+2, n+nx+1});
        }
    return m;
}

shell_mesh shell_mesh::cylinder(double xc, double yc, double R, double z0, double z1, int nc, int nz, int nr, double zc)
{
    if(nc < 3 || nz < 1 || R <= 0.0 || z1 <= z0)
        throw std::runtime_error("coral::shell_mesh: a cylinder needs R > 0, z1 > z0, at least 3 cells around and 1 up");
    shell_mesh m;
    auto ring = [&](double r, double z)
    {
        for(int i=0; i<nc; ++i)
        {
            const double a = 2.0*M_PI*i/nc;
            m.x.push_back(Vec3(xc + r*std::cos(a), yc + r*std::sin(a), z));
        }
    };
    for(int k=0; k<=nz; ++k)
        ring(R, z0 + (z1 - z0)*k/nz);
    for(int k=0; k<nz; ++k)
        for(int i=0; i<nc; ++i)
        {
            const int j = (i+1)%nc;
            m.cell.push_back({k*nc + i, k*nc + j, (k+1)*nc + j, (k+1)*nc + i});
        }
    if(nr > 0)
    {
        // rings from the edge (the lowest ring of the wall) to the centre
        int outer = 0;
        for(int q=1; q<nr; ++q)
        {
            const double s = 1.0 - double(q)/nr;
            const int inner = (int)m.x.size();
            ring(s*R, zc + s*(z0 - zc));
            for(int i=0; i<nc; ++i)
            {
                const int j = (i+1)%nc;
                m.cell.push_back({inner + i, inner + j, outer + j, outer + i});
            }
            outer = inner;
        }
        const int c = (int)m.x.size();
        m.x.push_back(Vec3(xc, yc, zc));
        for(int i=0; i<nc; ++i)
            m.cell.push_back({c, outer + (i+1)%nc, outer + i});
    }
    return m;
}

shell_mesh shell_mesh::read(const std::string &file)
{
    std::ifstream in(file, std::ios::binary);
    if(!in)
        throw std::runtime_error("coral::shell_mesh: cannot open " + file);
    std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    shell_mesh m;
    std::string ext = file.substr(std::min(file.size(), file.find_last_of('.') + 1));
    std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c){return std::tolower(c);});
    if(ext=="stl")
    {
        std::vector<Vec3> p;
        uint32_t n = 0;
        if(s.size() >= 84)
            std::memcpy(&n, s.data() + 80, 4);
        if(s.size() >= 84 && s.size() == 84 + 50*size_t(n))
            for(uint32_t q=0; q<n; ++q)
                for(int k=0; k<3; ++k)
                {
                    float v[3];
                    std::memcpy(v, s.data() + 84 + 50*size_t(q) + 12 + 12*k, 12);
                    p.push_back(Vec3(v[0], v[1], v[2]));
                }
        else
        {
            std::istringstream is(s);
            std::string w;
            while(is >> w)
                if(w=="vertex")
                {
                    Vec3 v;
                    if(!(is >> v(0) >> v(1) >> v(2)))
                        throw std::runtime_error("coral::shell_mesh: " + file + ": a vertex cannot be read");
                    p.push_back(v);
                }
        }
        if(p.empty() || p.size()%3)
            throw std::runtime_error("coral::shell_mesh: " + file + " has no triangles");
        Vec3 lo = p[0], hi = p[0];
        for(const Vec3 &v : p) {lo = lo.cwiseMin(v); hi = hi.cwiseMax(v);}
        // corners within the tolerance are one node: search in the neighbouring boxes of a grid of that size
        const double tol = 1.0e-6*std::max((hi - lo).norm(), 1.0e-30);
        std::map<std::array<long long,3>, std::vector<int>> box;
        std::vector<int> id;
        for(const Vec3 &v : p)
        {
            std::array<long long,3> b;
            for(int k=0; k<3; ++k) b[k] = (long long)std::floor((v(k) - lo(k))/tol);
            int f = -1;
            for(int q=0; q<27 && f<0; ++q)
            {
                const auto it = box.find({b[0] + q%3 - 1, b[1] + (q/3)%3 - 1, b[2] + q/9 - 1});
                if(it != box.end())
                    for(int i : it->second)
                        if((m.x[i] - v).norm() <= tol) {f = i; break;}
            }
            if(f < 0)
            {
                f = (int)m.x.size();
                m.x.push_back(v);
                box[b].push_back(f);
            }
            id.push_back(f);
        }
        for(size_t q=0; q<id.size(); q+=3)
            if(id[q]!=id[q+1] && id[q+1]!=id[q+2] && id[q]!=id[q+2])
                m.cell.push_back({id[q], id[q+1], id[q+2]});
        return m;
    }
    std::istringstream is(s);
    std::string line;
    int ln = 0;
    while(std::getline(is, line))
    {
        ++ln;
        std::istringstream ls(line);
        std::string k;
        if(!(ls >> k)) continue;
        if(k=="v")
        {
            Vec3 v;
            if(!(ls >> v(0) >> v(1) >> v(2)))
                throw std::runtime_error("coral::shell_mesh: " + file + ", line " + std::to_string(ln) + ": v x y z");
            m.x.push_back(v);
        }
        else if(k=="f")
        {
            std::vector<int> c;
            std::string w;
            while(ls >> w) c.push_back(std::atoi(w.c_str()) - 1);
            if(c.size() < 3 || c.size() > 4)
                throw std::runtime_error("coral::shell_mesh: " + file + ", line " + std::to_string(ln) + ": cells have 3 or 4 nodes");
            m.cell.push_back(c);
        }
    }
    if(m.cell.empty())
        throw std::runtime_error("coral::shell_mesh: " + file + " has no cells (lines f)");
    for(const auto &c : m.cell)
        for(int i : c)
            if(i < 0 || i >= (int)m.x.size())
                throw std::runtime_error("coral::shell_mesh: " + file + ": a cell names a node that does not exist");
    return m;
}

void shell_mesh::transform(double s, const Mat3 &R, const Vec3 &p)
{
    for(Vec3 &v : x)
        v = R*(s*v) + p;
}

double shell_mesh::area() const
{
    double a = 0.0;
    for(const auto &c : cell)
        a += cell_area(x, c).norm();
    return a;
}

bool shell_box::contains(const Vec3 &p, double tol) const
{
    for(int k=0; k<3; ++k)
        if(p(k) < lo(k) - tol || p(k) > hi(k) + tol)
            return false;
    return true;
}

// ---- supports

point_support::point_support(const model &m, int b, const bool d[3], const std::string &name) : name_(name), x0_(m.body(b).x)
{
    body_a = b;
    body_b = -1;
    for(int k=0; k<3; ++k)
        if(d[k])
            k_.push_back(k);
}

void point_support::eval(const model &m, Eigen::Ref<VecX> g, Eigen::Ref<MatX> G) const
{
    for(size_t r=0; r<k_.size(); ++r)
    {
        g(r) = m.body(body_a).x(k_[r]) - x0_(k_[r]);
        G(r, 6*body_a + k_[r]) = 1.0;
    }
}

// ---- the shell in the model

shell &add_shell(model &m, const shell_spec &sp)
{
    const shell_mesh &q = sp.mesh;
    const int n = (int)q.x.size();
    Vec3 lo = q.x[0], hi = q.x[0];
    for(const Vec3 &v : q.x) {lo = lo.cwiseMin(v); hi = hi.cwiseMax(v);}
    const double tol = 1.0e-6*(hi - lo).norm();
    // area and mass of the nodes
    std::vector<double> A(n, 0.0);
    for(const auto &c : q.cell)
    {
        const double a = cell_area(q.x, c).norm()/c.size();
        for(int i : c) A[i] += a;
    }
    std::vector<shell_node> node(n);
    std::vector<int> own(n, -1);
    for(int i=0; i<n; ++i)
    {
        const Vec3 &x = q.x[i];
        const double mi = sp.section.m*A[i];
        const Mat3 J = mi*(sp.section.t*sp.section.t/12.0 + A[i]/120.0)*Mat3::Identity();
        int on = -2;        // -2: a node of its own
        for(const auto &b : sp.clamp)
            if(b.contains(x, tol)) on = -1;
        for(const auto &b : sp.attach)
            if(on==-2 && b.box.contains(x, tol)) on = b.body;
        if(on==-2)
        {
            if(A[i] <= 0.0)
                throw std::runtime_error("coral::shell " + sp.name + ": node " + std::to_string(i+1) + " belongs to no cell");
            rigid_body b;
            b.name = sp.name + ":" + std::to_string(i);
            b.x = x;
            b.mass = mi;
            b.inertia = J;
            own[i] = m.add_body(b);
            node[i].body = own[i];
        }
        else
        {
            node[i].body = on;
            node[i].s = m.body(on).to_body(x);
            m.add_point_mass(on, x, mi, J);
        }
    }
    int nheld = 0;
    for(const auto &h : sp.support)
        for(int i=0; i<n; ++i)
            if(own[i] >= 0 && h.box.contains(q.x[i], tol))
            {
                m.add_constraint(std::make_unique<point_support>(m, own[i], h.d, sp.name + "_support" + std::to_string(++nheld)));
            }
    if(!sp.support.empty() && !nheld)
        throw std::runtime_error("coral::shell " + sp.name + ": no node in the boxes of support");
    auto s = std::make_unique<shell>(m, node, q.cell, sp.section, sp.beta, sp.name);
    shell &r = *s;
    m.add_load(std::move(s));
    // names of nodes, for mooring lines, springs and forces
    for(const auto &a : sp.alias)
    {
        int best = -1;
        for(int i=0; i<n; ++i)
            if(own[i] >= 0 && (best < 0 || (q.x[i] - a.second).norm() < (q.x[best] - a.second).norm()))
                best = i;
        if(best < 0 || m.find_body(a.first) >= 0)
            throw std::runtime_error("coral::shell " + sp.name + ": node name '" + a.first + "' is taken, or the shell has no free node");
        m.bodies[own[best]].name = a.first;
    }
    return r;
}

}
