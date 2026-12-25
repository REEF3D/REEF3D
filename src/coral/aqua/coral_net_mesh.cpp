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

#include"coral/aqua/coral_net_mesh.h"
#include<algorithm>
#include<cmath>
#include<map>
#include<stdexcept>
#include<utility>

namespace coral
{

Vec3 net_mesh::area(const panel &p, const std::vector<Vec3> &x)
{
    if(p.np==3)
        return 0.5*(x[p.n[1]] - x[p.n[0]]).cross(x[p.n[2]] - x[p.n[0]]);
    return 0.5*(x[p.n[2]] - x[p.n[0]]).cross(x[p.n[3]] - x[p.n[1]]);
}

Vec3 net_mesh::centroid(const panel &p, const std::vector<Vec3> &x)
{
    Vec3 c = Vec3::Zero();
    for(int i=0; i<p.np; ++i) c += x[p.n[i]];
    return c/p.np;
}

double net_mesh::total_area() const
{
    double A = 0.0;
    for(const panel &p : panels) A += area(p, x).norm();
    return A;
}

double net_mesh::volume(const std::vector<Vec3> &y) const
{
    // divergence theorem about the centroid of the top row: the lid over it adds nothing but its own out-of-plane part
    if(top.empty())
        return 0.0;
    Vec3 o = Vec3::Zero();
    for(int i : top) o += y[i];
    o /= (double)top.size();
    double V = 0.0;
    for(const panel &p : panels)
        V += area(p, y).dot(centroid(p, y) - o)/3.0;
    return V;
}

void net_mesh::place(const Vec3 &d, double rotz)
{
    const Mat3 R = Eigen::AngleAxisd(rotz, Vec3::UnitZ()).toRotationMatrix();
    for(Vec3 &p : x) p = R*p + d;
}

void net_mesh::make_bars()
{
    std::map<std::pair<int,int>, int> index;
    for(const panel &p : panels)
    {
        double L[4];
        for(int e=0; e<p.np; ++e) L[e] = (x[p.n[(e+1)%p.np]] - x[p.n[e]]).norm();
        for(int e=0; e<p.np; ++e)
        {
            // half the mean width of the panel across the edge
            const double w = p.np==4 ? 0.25*(L[(e+1)%4] + L[(e+3)%4])
                                     : area(p, x).norm()/std::max(L[e], 1.0e-12)*(e==0 ? 1.0 : 0.5);   // half the height; a quarter of the base
            int a = p.n[e], b = p.n[(e+1)%p.np];
            const std::pair<int,int> k(std::min(a, b), std::max(a, b));
            const auto q = index.find(k);
            if(q != index.end())
                bars[q->second].width += w;
            else
            {
                index[k] = (int)bars.size();
                bar r;
                r.a = a; r.b = b; r.width = w;
                r.dir = p.np==4 ? e%2 : (e==0 ? 0 : 1);
                bars.push_back(r);
            }
        }
    }
}

net_mesh net_mesh::sheet(const Vec3 &p0, const Vec3 &e1, const Vec3 &e2, int n1, int n2)
{
    if(n1 < 1 || n2 < 1) throw std::runtime_error("net sheet: at least one panel in each direction");
    net_mesh m;
    for(int j=0; j<=n2; ++j)
        for(int i=0; i<=n1; ++i)
            m.x.push_back(p0 + e1*((double)i/n1) + e2*((double)j/n2));
    auto id = [&](int i, int j) {return j*(n1 + 1) + i;};
    for(int j=0; j<n2; ++j)
        for(int i=0; i<n1; ++i)
        {
            panel p;
            p.n = {id(i,j), id(i+1,j), id(i+1,j+1), id(i,j+1)};
            m.panels.push_back(p);
        }
    for(int i=0; i<=n1; ++i) {m.top.push_back(id(i,0)); m.bottom.push_back(id(i,n2));}
    m.make_bars();
    return m;
}

net_mesh net_mesh::circular(const Vec3 &c, double R, double Rb, double z_top, double z_bottom, double z_apex, int nc, int nz, int nr)
{
    if(nc < 3 || nz < 1 || nr < 0) throw std::runtime_error("circular net: nc >= 3, nz >= 1, nr >= 0");
    // without a bottom also a net that rises inwards or lies flat (the ring of a bird net): its rows go inwards then
    if(!(z_bottom < z_top) && !(nr == 0 && Rb < R)) throw std::runtime_error("circular net: the bottom below the top");
    if(!(R > 0.0) || !(Rb > 0.0)) throw std::runtime_error("circular net: radii > 0");
    net_mesh m;
    m.ring = true;
    auto ring = [&](double r, double z)
    {
        const int i0 = (int)m.x.size();
        for(int i=0; i<nc; ++i)
        {
            const double a = 2.0*M_PI*i/nc;
            m.x.push_back(Vec3(c(0) + r*std::cos(a), c(1) + r*std::sin(a), z));
        }
        return i0;
    };
    std::vector<int> rows;
    for(int j=0; j<=nz; ++j)
    {
        const double s = (double)j/nz;
        rows.push_back(ring(R + s*(Rb - R), z_top + s*(z_bottom - z_top)));
    }
    for(int i=0; i<nc; ++i) {m.top.push_back(rows[0] + i); m.bottom.push_back(rows[nz] + i);}
    for(int j=1; j<nr; ++j)
    {
        const double s = (double)j/nr;
        rows.push_back(ring(Rb*(1.0 - s), z_bottom + s*(z_apex - z_bottom)));
    }
    // from ring to ring downwards; the outward normal: along the ring (counterclockwise from above), then up
    for(size_t j=0; j+1<rows.size(); ++j)
        for(int i=0; i<nc; ++i)
        {
            const int k = (i + 1)%nc;
            panel p;
            p.n = {rows[j+1] + i, rows[j+1] + k, rows[j] + k, rows[j] + i};
            p.part = (int)j < nz ? 0 : 1;
            m.panels.push_back(p);
        }
    if(nr > 0)
    {
        m.centre = (int)m.x.size();
        m.x.push_back(Vec3(c(0), c(1), z_apex));
        for(int i=0; i<nc; ++i)
        {
            const int k = (i + 1)%nc;
            panel p;
            p.np = 3;
            p.n = {rows.back() + k, rows.back() + i, m.centre, m.centre};
            p.part = 1;
            m.panels.push_back(p);
        }
        m.closed = true;
    }
    m.make_bars();
    return m;
}

net_mesh net_mesh::box(const Vec3 &c, double Lx, double Ly, double z_top, double z_bottom, int nx, int ny, int nz, bool floor)
{
    if(nx < 1 || ny < 1 || nz < 1) throw std::runtime_error("box net: at least one panel in each direction");
    if(!(z_bottom < z_top) || !(Lx > 0.0) || !(Ly > 0.0)) throw std::runtime_error("box net: the bottom below the top, lengths > 0");
    net_mesh m;
    m.ring = true;
    const int nc = 2*(nx + ny);
    // the perimeter counterclockwise from above, from the corner (-, -)
    std::vector<Vec3> per;
    for(int i=0; i<nx; ++i) per.push_back(Vec3(-0.5*Lx + Lx*i/nx, -0.5*Ly, 0.0));
    for(int j=0; j<ny; ++j) per.push_back(Vec3(0.5*Lx, -0.5*Ly + Ly*j/ny, 0.0));
    for(int i=0; i<nx; ++i) per.push_back(Vec3(0.5*Lx - Lx*i/nx, 0.5*Ly, 0.0));
    for(int j=0; j<ny; ++j) per.push_back(Vec3(-0.5*Lx, 0.5*Ly - Ly*j/ny, 0.0));
    for(int k=0; k<=nz; ++k)
        for(const Vec3 &p : per)
            m.x.push_back(Vec3(c(0) + p(0), c(1) + p(1), z_top + (z_bottom - z_top)*k/nz));
    for(int i=0; i<nc; ++i) {m.top.push_back(i); m.bottom.push_back(nz*nc + i);}
    for(int k=0; k<nz; ++k)
        for(int i=0; i<nc; ++i)
        {
            const int q = (i + 1)%nc;
            panel p;
            p.n = {(k+1)*nc + i, (k+1)*nc + q, k*nc + q, k*nc + i};
            m.panels.push_back(p);
        }
    if(floor)
    {
        // the floor: its edge nodes are those of the lowest ring
        std::vector<std::vector<int>> f(nx + 1, std::vector<int>(ny + 1, -1));
        const int b0 = nz*nc;
        for(int i=0; i<=nx; ++i) f[i][0] = b0 + i;
        for(int j=0; j<=ny; ++j) f[nx][j] = b0 + nx + j;
        for(int i=0; i<=nx; ++i) f[i][ny] = b0 + nx + ny + (nx - i);
        for(int j=1; j<=ny; ++j) f[0][j] = b0 + (2*nx + ny + (ny - j));
        for(int i=1; i<nx; ++i)
            for(int j=1; j<ny; ++j)
            {
                f[i][j] = (int)m.x.size();
                m.x.push_back(Vec3(c(0) - 0.5*Lx + Lx*i/nx, c(1) - 0.5*Ly + Ly*j/ny, z_bottom));
            }
        for(int i=0; i<nx; ++i)
            for(int j=0; j<ny; ++j)
            {
                panel p;
                p.n = {f[i][j], f[i][j+1], f[i+1][j+1], f[i+1][j]};
                p.part = 1;
                m.panels.push_back(p);
            }
        double best = 1.0e300;
        for(int i=0; i<(int)m.x.size(); ++i)
        {
            const double r = (m.x[i] - Vec3(c(0), c(1), z_bottom)).norm();
            if(r < best - 1.0e-9) {best = r; m.centre = i;}
        }
        m.closed = true;
    }
    m.make_bars();
    return m;
}

}
