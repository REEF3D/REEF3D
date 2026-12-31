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

#include"coral/panel/coral_panel_mesh.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<cstdint>
#include<cstring>
#include<fstream>
#include<iterator>
#include<map>
#include<sstream>
#include<stdexcept>

namespace coral
{

void panel_mesh::add(const std::vector<Vec3> &vin, int body, bool lid, double warp)
{
    // consecutive duplicate vertices (a triangle written as a quadrilateral) removed
    std::vector<Vec3> v;
    for(const Vec3 &x : vin)
        if(v.empty() || (x - v.back()).norm() > 1.0e-12*(1.0 + x.norm()))
            v.push_back(x);
    while(v.size() > 1 && (v.front() - v.back()).norm() <= 1.0e-12*(1.0 + v.front().norm()))
        v.pop_back();
    if(v.size() < 3 || v.size() > 4)
        return;
    panel q;
    q.nv = (int)v.size();
    q.body = body;
    q.lid = lid;
    Vec3 nn = q.nv == 3 ? Vec3((v[1] - v[0]).cross(v[2] - v[0])) : Vec3((v[2] - v[0]).cross(v[3] - v[1]));
    const double a2 = nn.norm();
    double ext = 0.0;
    for(const Vec3 &x : v) ext = std::max(ext, (x - v[0]).norm());
    if(a2 <= 1.0e-12*ext*ext || ext <= 0.0)
        return;
    q.n = nn/a2;
    // the mean plane through the vertex average
    Vec3 m = Vec3::Zero();
    for(const Vec3 &x : v) m += x;
    m /= (double)v.size();
    // a warped quadrilateral with an edge at the waterline: the projection would lift the edge off z = 0, and the lid and the
    // waterline integral of the drift forces would miss it; two triangles keep it (cut along the shorter diagonal, of two equal
    // ones that at the waterline vertex farther from the origin: mirror images are cut as mirror images)
    if(q.nv == 4 && !lid && cut_warped)
    {
        const double tol = 1.0e-6*(1.0 + ext);
        for(int i=0; i<4; ++i)
        {
            const int j = (i + 1)%4;
            if(std::fabs(v[i](2)) > tol || std::fabs(v[j](2)) > tol || (v[j] - v[i]).norm() <= tol) continue;
            if(std::max(std::fabs((v[i] - m).dot(q.n)*q.n(2)), std::fabs((v[j] - m).dot(q.n)*q.n(2))) <= 0.1*tol) continue;
            const double di = (v[(i + 2)%4] - v[i]).norm(), dj = (v[(j + 2)%4] - v[j]).norm();
            const bool at_i = std::fabs(di - dj) > 1.0e-6*ext ? di < dj : std::hypot(v[i](0), v[i](1)) > std::hypot(v[j](0), v[j](1));
            const int a = at_i ? i : j;
            add({v[a], v[(a + 1)%4], v[(a + 2)%4]}, body, lid, warp);
            add({v[a], v[(a + 2)%4], v[(a + 3)%4]}, body, lid, warp);
            return;
        }
    }
    q.warp = warp;             // of a panel added again (moved, mirrored): what it was moved by before
    for(int i=0; i<q.nv; ++i)
    {
        q.v[i] = v[i] - (v[i] - m).dot(q.n)*q.n;
        q.warp = std::max(q.warp, warp + std::fabs((v[i] - m).dot(q.n)));
    }
    // area and centroid from the triangle fan
    double A = 0.0;
    Vec3 c = Vec3::Zero();
    for(int i=1; i+1<q.nv; ++i)
    {
        const double a = 0.5*(q.v[i] - q.v[0]).cross(q.v[i+1] - q.v[0]).dot(q.n);
        A += a;
        c += a*(q.v[0] + q.v[i] + q.v[i+1])/3.0;
    }
    if(A <= 0.0)
        return;
    q.area = A;
    q.c = c/A;
    for(int i=0; i<q.nv; ++i) q.size = std::max(q.size, (q.v[i] - q.c).norm());
    if(q.nv == 3) q.v[3] = q.v[2];
    p.push_back(q);
}

void panel_mesh::append(const panel_mesh &m, int body, double scale, double rotz, const Vec3 &shift)
{
    const double c = std::cos(rotz), s = std::sin(rotz);
    for(const panel &q : m.p)
    {
        std::vector<Vec3> v;
        for(int i=0; i<q.nv; ++i)
        {
            const Vec3 x = scale*q.v[i];
            v.push_back(Vec3(c*x(0) - s*x(1), s*x(0) + c*x(1), x(2)) + shift);
        }
        const size_t n0 = p.size();
        add(v, body, q.lid, scale*q.warp);
        for(size_t k = n0; k < p.size(); ++k) p[k].gap = q.gap;
    }
}

int panel_mesh::nbody() const
{
    int n = 0;
    for(const panel &q : p) n = std::max(n, q.body + 1);
    return n;
}

namespace
{
    std::vector<std::string> tokens(std::istream &in)
    {
        std::vector<std::string> t;
        std::string w;
        while(in >> w) t.push_back(w);
        return t;
    }
    double num(const std::vector<std::string> &t, size_t i, const std::string &file)
    {
        if(i >= t.size()) throw std::runtime_error("panel mesh " + file + ": unexpected end of file");
        try {return std::stod(t[i]);}
        catch(...) {throw std::runtime_error("panel mesh " + file + ": '" + t[i] + "' is not a number");}
    }
    // mirror a panel list about x = 0 (ax 0) or y = 0 (ax 1), the vertex order reversed
    void mirror(panel_mesh &m, int ax)
    {
        const size_t n = m.p.size();
        for(size_t k=0; k<n; ++k)
        {
            const panel q = m.p[k];
            std::vector<Vec3> v;
            for(int i=q.nv-1; i>=0; --i) {Vec3 x = q.v[i]; x(ax) = -x(ax); v.push_back(x);}
            m.add(v, q.body, false, q.warp);
        }
    }
}

panel_mesh panel_mesh::read_gdf(const std::string &file, bool cut)
{
    std::ifstream in(file);
    if(!in) throw std::runtime_error("panel mesh: cannot open " + file);
    std::string header;
    std::getline(in, header);
    const std::vector<std::string> t = tokens(in);
    // ULEN GRAV, ISX ISY, NPAN, 12 numbers per panel
    const int isx = (int)num(t, 2, file), isy = (int)num(t, 3, file);
    const int np = (int)num(t, 4, file);
    panel_mesh m;
    m.cut_warped = cut;
    size_t k = 5;
    for(int i=0; i<np; ++i)
    {
        std::vector<Vec3> v;
        for(int j=0; j<4; ++j, k+=3)
            v.push_back(Vec3(num(t, k, file), num(t, k+1, file), num(t, k+2, file)));
        m.add(v, 0);
    }
    if(isx) mirror(m, 0);
    if(isy) mirror(m, 1);
    return m;
}

panel_mesh panel_mesh::read_nemoh(const std::string &file, bool cut)
{
    std::ifstream in(file);
    if(!in) throw std::runtime_error("panel mesh: cannot open " + file);
    std::string line;
    std::getline(in, line);
    int isym = 0;
    {
        std::istringstream s(line);
        int two;
        s >> two >> isym;
    }
    std::map<long, Vec3> node;
    while(std::getline(in, line))
    {
        std::istringstream s(line);
        long id;
        double x, y, z;
        if(!(s >> id)) continue;
        if(id == 0) break;
        if(!(s >> x >> y >> z)) throw std::runtime_error("panel mesh " + file + ": bad node line '" + line + "'");
        node[id] = Vec3(x, y, z);
    }
    panel_mesh m;
    m.cut_warped = cut;
    while(std::getline(in, line))
    {
        std::istringstream s(line);
        long a[4];
        if(!(s >> a[0] >> a[1] >> a[2] >> a[3])) continue;
        if(a[0] == 0) break;
        std::vector<Vec3> v;
        for(long id : a)
        {
            const auto f = node.find(id);
            if(f == node.end()) throw std::runtime_error("panel mesh " + file + ": unknown node " + std::to_string(id));
            v.push_back(f->second);
        }
        m.add(v, 0);
    }
    if(isym) mirror(m, 1);
    return m;
}

std::vector<std::array<Vec3,3>> panel_mesh::stl_triangles(const std::string &file)
{
    std::ifstream in(file, std::ios::binary);
    if(!in) throw std::runtime_error("panel mesh: cannot open " + file);
    std::string all((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::vector<std::array<Vec3,3>> tri;
    const bool ascii = all.compare(0, 5, "solid") == 0 && all.find("facet") != std::string::npos && all.find("vertex") != std::string::npos;
    if(ascii)
    {
        std::istringstream s(all);
        std::string w;
        std::vector<Vec3> v;
        while(s >> w)
            if(w == "vertex")
            {
                double x, y, z;
                s >> x >> y >> z;
                v.push_back(Vec3(x, y, z));
                if(v.size() == 3) {tri.push_back({v[0], v[1], v[2]}); v.clear();}
            }
    }
    else
    {
        if(all.size() < 84) throw std::runtime_error("panel mesh " + file + ": not an STL file");
        uint32_t n;
        std::memcpy(&n, all.data() + 80, 4);
        if(all.size() < 84 + 50*(size_t)n) throw std::runtime_error("panel mesh " + file + ": truncated binary STL");
        for(uint32_t i=0; i<n; ++i)
        {
            const char *b = all.data() + 84 + 50*(size_t)i + 12;
            std::array<Vec3,3> t;
            for(int j=0; j<3; ++j)
            {
                float f[3];
                std::memcpy(f, b + 12*j, 12);
                t[j] = Vec3(f[0], f[1], f[2]);
            }
            tri.push_back(t);
        }
    }
    return tri;
}

panel_mesh panel_mesh::read_stl(const std::string &file)
{
    return below_water(stl_triangles(file));
}

std::vector<std::array<Vec3,3>> panel_mesh::heeled(const std::vector<std::array<Vec3,3>> &tri, const Vec3 &cog, double roll, double &rise)
{
    const double c = std::cos(roll), s = std::sin(roll), V = below_water(tri).hydrostatics(0).volume;
    std::vector<std::array<Vec3,3>> q = tri;
    double lo = 1.0e30, hi = -1.0e30;
    for(auto &t : q)
        for(Vec3 &x : t)
        {
            const Vec3 r = x - cog;
            x = cog + Vec3(r.x(), c*r.y() - s*r.z(), s*r.y() + c*r.z());
            lo = std::min(lo, x.z()); hi = std::max(hi, x.z());
        }
    const auto moved = [&q](double z)
    {
        std::vector<std::array<Vec3,3>> w = q;
        for(auto &t : w) for(Vec3 &x : t) x.z() += z;
        return w;
    };
    // the volume falls with the rise: from the top at the water (all under) to the keel at the water (0)
    double a = -hi, b = -lo;
    if(!(V > 0.0) || below_water(moved(a)).hydrostatics(0).volume < V)
        throw std::runtime_error("panel_mesh::heeled: the hull does not float upright at z = 0 (all of it, with its freeboard, is needed)");
    for(int i=0; i<60 && b - a > 1.0e-7*(hi - lo); ++i)
    {
        const double z = 0.5*(a + b);
        if(below_water(moved(z)).hydrostatics(0).volume > V) a = z;
        else b = z;
    }
    rise = 0.5*(a + b);
    return moved(rise);
}

panel_mesh panel_mesh::below_water(const std::vector<std::array<Vec3,3>> &tri)
{
    // the part below z = 0 (Sutherland-Hodgman against z <= 0); triangles lying in the waterplane are dropped
    panel_mesh m;
    double ext = 0.0;
    for(const auto &t : tri) for(const Vec3 &x : t) ext = std::max(ext, x.norm());
    const double eps = 1.0e-9*(1.0 + ext);
    for(const auto &t : tri)
    {
        std::vector<Vec3> out;
        for(int i=0; i<3; ++i)
        {
            const Vec3 &a = t[i], &b = t[(i+1)%3];
            const bool ia = a(2) <= eps, ib = b(2) <= eps;
            if(ia) out.push_back(a);
            if(ia != ib)
            {
                const double s = a(2)/(a(2) - b(2));
                Vec3 x = a + s*(b - a);
                x(2) = 0.0;
                out.push_back(x);
            }
        }
        bool flat = true;
        for(const Vec3 &x : out) if(std::fabs(x(2)) > eps) flat = false;
        if(out.size() < 3 || flat) continue;
        if(out.size() <= 4) m.add(out, 0);
        else for(size_t i=1; i+1<out.size(); ++i) m.add({out[0], out[i], out[i+1]}, 0);
    }
    return m;
}

panel_mesh panel_mesh::read(const std::string &file, bool cut)
{
    std::string e = file.substr(file.find_last_of('.') == std::string::npos ? file.size() : file.find_last_of('.'));
    std::transform(e.begin(), e.end(), e.begin(), ::tolower);
    if(e == ".gdf") return read_gdf(file, cut);
    if(e == ".stl") return read_stl(file);
    if(e == ".dat" || e == ".nemoh") return read_nemoh(file, cut);
    throw std::runtime_error("panel mesh " + file + ": unknown format (.gdf, .dat / .nemoh, .stl)");
}

namespace
{
    // add with the normal turned towards dir
    void add_oriented(panel_mesh &m, std::vector<Vec3> v, const Vec3 &dir)
    {
        const Vec3 n = v.size() == 3 ? Vec3((v[1] - v[0]).cross(v[2] - v[0])) : Vec3((v[2] - v[0]).cross(v[3] - v[1]));
        if(n.dot(dir) < 0.0) std::reverse(v.begin(), v.end());
        m.add(v, 0);
    }
}

panel_mesh panel_mesh::sphere(double R, double zc, int n, int m)
{
    panel_mesh s;
    if(zc >= R) return s;
    const double th1 = zc <= -R ? M_PI : std::acos(std::clamp(zc/R, -1.0, 1.0));
    auto pt = [&](double th, double ph) {return Vec3(R*std::sin(th)*std::cos(ph), R*std::sin(th)*std::sin(ph), zc - R*std::cos(th));};
    const Vec3 C(0, 0, zc);
    for(int i=0; i<m; ++i)
        for(int j=0; j<n; ++j)
        {
            const double ta = th1*i/m, tb = th1*(i + 1)/m, pa = 2*M_PI*j/n, pb = 2*M_PI*(j + 1)/n;
            std::vector<Vec3> v = {pt(ta, pa), pt(ta, pb), pt(tb, pb), pt(tb, pa)};
            Vec3 c = Vec3::Zero();
            for(const Vec3 &x : v) c += x/4.0;
            add_oriented(s, v, c - C);
        }
    return s;
}

panel_mesh panel_mesh::cylinder(double R, double draft, int n, int m, int nr, bool bottom)
{
    panel_mesh s;
    auto pt = [&](double r, double ph, double z) {return Vec3(r*std::cos(ph), r*std::sin(ph), z);};
    for(int i=0; i<m; ++i)
        for(int j=0; j<n; ++j)
        {
            const double za = -draft*i/m, zb = -draft*(i + 1)/m, pa = 2*M_PI*j/n, pb = 2*M_PI*(j + 1)/n;
            std::vector<Vec3> v = {pt(R, pa, za), pt(R, pb, za), pt(R, pb, zb), pt(R, pa, zb)};
            const double pm = 0.5*(pa + pb);
            add_oriented(s, v, Vec3(std::cos(pm), std::sin(pm), 0.0));
        }
    if(bottom)
        for(int i=0; i<nr; ++i)
            for(int j=0; j<n; ++j)
            {
                const double ra = R*i/nr, rb = R*(i + 1)/nr, pa = 2*M_PI*j/n, pb = 2*M_PI*(j + 1)/n;
                std::vector<Vec3> v = i == 0 ? std::vector<Vec3>{pt(0, 0, -draft), pt(rb, pa, -draft), pt(rb, pb, -draft)}
                                             : std::vector<Vec3>{pt(ra, pa, -draft), pt(rb, pa, -draft), pt(rb, pb, -draft), pt(ra, pb, -draft)};
                add_oriented(s, v, -Vec3::UnitZ());
            }
    return s;
}

panel_mesh panel_mesh::box(double Lx, double Ly, double draft, int nx, int ny, int nz)
{
    panel_mesh s;
    const double ax = 0.5*Lx, ay = 0.5*Ly;
    // sides x = +-ax, y = +-ay, bottom z = -draft
    for(int sg : {-1, 1})
    {
        for(int i=0; i<ny; ++i)
            for(int k=0; k<nz; ++k)
            {
                const double ya = -ay + Ly*i/ny, yb = -ay + Ly*(i + 1)/ny, za = -draft*k/nz, zb = -draft*(k + 1)/nz;
                add_oriented(s, {Vec3(sg*ax, ya, za), Vec3(sg*ax, yb, za), Vec3(sg*ax, yb, zb), Vec3(sg*ax, ya, zb)}, Vec3(sg, 0, 0));
            }
        for(int i=0; i<nx; ++i)
            for(int k=0; k<nz; ++k)
            {
                const double xa = -ax + Lx*i/nx, xb = -ax + Lx*(i + 1)/nx, za = -draft*k/nz, zb = -draft*(k + 1)/nz;
                add_oriented(s, {Vec3(xa, sg*ay, za), Vec3(xb, sg*ay, za), Vec3(xb, sg*ay, zb), Vec3(xa, sg*ay, zb)}, Vec3(0, sg, 0));
            }
    }
    for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        {
            const double xa = -ax + Lx*i/nx, xb = -ax + Lx*(i + 1)/nx, ya = -ay + Ly*j/ny, yb = -ay + Ly*(j + 1)/ny;
            add_oriented(s, {Vec3(xa, ya, -draft), Vec3(xb, ya, -draft), Vec3(xb, yb, -draft), Vec3(xa, yb, -draft)}, -Vec3::UnitZ());
        }
    return s;
}

panel_mesh panel_mesh::wigley(double L, double B, double T, int nx, int nz, double a2, double freeboard, int nf, bool cut)
{
    // y = +-B/2 (1 - xi^2)(1 + a2 xi^2)(1 - (z/T)^2), xi = 2x/L: x uniform (bow at x = L/2), z uniform; the panels at the
    // stem, stern and keel, where the two sides meet, are triangles (a repeated vertex)
    panel_mesh s;
    s.cut_warped = cut;
    auto f = [&](double x, double z){const double q = 4.0*x*x/(L*L); return 0.5*B*(1.0 - q)*(1.0 + a2*q)*(1.0 - z*z/(T*T));};
    for(int sg : {-1, 1})
        for(int i=0; i<nx; ++i)
            for(int k=0; k<nz; ++k)
            {
                const double xa = -0.5*L + L*i/nx, xb = -0.5*L + L*(i + 1)/nx, za = -T*k/nz, zb = -T*(k + 1)/nz;
                const double ym = sg*f(0.5*(xa + xb), 0.5*(za + zb));
                add_oriented(s, {Vec3(xa, sg*f(xa, za), za), Vec3(xb, sg*f(xb, za), za), Vec3(xb, sg*f(xb, zb), zb),
                                 Vec3(xa, sg*f(xa, zb), zb)}, Vec3(0.0, ym == 0.0 ? sg : ym, 0.0));
            }
    for(int sg : {-1, 1})
        for(int i=0; i<nx; ++i)
            for(int k=0; k<nf; ++k)
            {
                const double xa = -0.5*L + L*i/nx, xb = -0.5*L + L*(i + 1)/nx, za = freeboard*(k + 1)/nf, zb = freeboard*k/nf;
                add_oriented(s, {Vec3(xa, sg*f(xa, 0.0), za), Vec3(xb, sg*f(xb, 0.0), za), Vec3(xb, sg*f(xb, 0.0), zb),
                                 Vec3(xa, sg*f(xa, 0.0), zb)}, Vec3(0.0, sg, 0.0));
            }
    return s;
}

panel_mesh panel_mesh::below_water(double rise, double pitch) const
{
    panel_mesh m;
    m.cut_warped = cut_warped;
    double ext = 0.0;
    for(const panel &q : p) for(int i=0; i<q.nv; ++i) ext = std::max(ext, q.v[i].norm());
    const double snap = 2.0e-5*ext, cs = std::cos(pitch), sn = std::sin(pitch);
    for(const panel &q : p)
    {
        Vec3 v[4];
        bool wet = false, dry = false;
        for(int i=0; i<q.nv; ++i)
        {
            const Vec3 &x = q.v[i];
            v[i] = Vec3(x(0)*cs + x(2)*sn, x(1), -x(0)*sn + x(2)*cs + rise);
            if(std::fabs(v[i](2)) < snap) v[i](2) = 0.0;
            if(v[i](2) < 0.0) wet = true;
            if(v[i](2) > 0.0) dry = true;
        }
        if(!wet) continue;                // above the water or in the waterplane
        std::vector<Vec3> out;
        for(int i=0; i<q.nv; ++i)
        {
            const Vec3 &a = v[i], &b = v[(i+1)%q.nv];
            if(a(2) <= 0.0) out.push_back(a);
            if((a(2) < 0.0 && b(2) > 0.0) || (a(2) > 0.0 && b(2) < 0.0))
            {
                Vec3 x = a + a(2)/(a(2) - b(2))*(b - a);
                x(2) = 0.0;
                out.push_back(x);
            }
        }
        if(!dry || out.size() <= 4) m.add(out, q.body, q.lid);
        else
        {
            m.add({out[0], out[1], out[2], out[3]}, q.body, q.lid);
            for(size_t i=3; i+1<out.size(); ++i) m.add({out[0], out[i], out[i+1]}, q.body, q.lid);
        }
    }
    return m;
}

std::vector<std::array<double,4>> panel_mesh::sections(int body, int n) const
{
    // the cut of each triangle by the plane x = xs is a segment along t = n x e_x; the area is the sum of y dz along
    // the cuts (closed by the centre plane, where y = 0, and the waterplane, where dz = 0)
    double x0 = 1.0e300, x1 = -1.0e300, ymin = 0.0, ymax = 0.0;
    for(const panel &q : p)
    {
        if(q.body != body || q.lid) continue;
        for(int i=0; i<q.nv; ++i)
        {
            x0 = std::min(x0, q.v[i](0)); x1 = std::max(x1, q.v[i](0));
            ymin = std::min(ymin, q.v[i](1)); ymax = std::max(ymax, q.v[i](1));
        }
    }
    const bool half = ymin > -1.0e-6*(ymax - ymin) || ymax < 1.0e-6*(ymax - ymin);
    std::vector<std::array<double,4>> out;
    for(int k=0; k<n; ++k)
    {
        const double xs = x0 + (k + 0.5)*(x1 - x0)/n;
        double A = 0.0, yb = 0.0, zb = 0.0;
        for(const panel &q : p)
        {
            if(q.body != body || q.lid) continue;
            for(int i=1; i+1<q.nv; ++i)
            {
                const Vec3 tri[3] = {q.v[0], q.v[i], q.v[i+1]};
                Vec3 c[2];
                int nc = 0;
                for(int e=0; e<3 && nc<2; ++e)
                {
                    const Vec3 &a = tri[e], &b = tri[(e+1)%3];
                    if((a(0) >= xs) != (b(0) >= xs))               // a vertex in the plane counts to the side x > xs
                        c[nc++] = a + (xs - a(0))/(b(0) - a(0))*(b - a);
                }
                if(nc < 2) continue;
                const Vec3 t = q.n.cross(Vec3::UnitX());
                if((c[1] - c[0]).dot(t) < 0.0) std::swap(c[0], c[1]);
                A += 0.5*(c[0](1) + c[1](1))*(c[1](2) - c[0](2));
                for(const Vec3 &v : c)
                {
                    yb = std::max(yb, std::fabs(v(1)));
                    zb = std::min(zb, v(2));
                }
            }
        }
        out.push_back({xs, 2.0*yb, -zb, std::fabs(A)*(half ? 2.0 : 1.0)});
    }
    return out;
}

panel_hydrostatics panel_mesh::hydrostatics(int body) const
{
    // the wetted surface closed by the waterplane z = 0: int over the waterplane of f(x, y) = -int_S f n_z dS, volume
    // integrals by the divergence theorem with fields along z; quadratic integrands, exact with the edge midpoints of
    // the triangles
    panel_hydrostatics h;
    double vxb = 0.0, vyb = 0.0, vzb = 0.0;
    for(const panel &q : p)
    {
        if(q.body != body || q.lid) continue;
        for(int i=1; i+1<q.nv; ++i)
        {
            const Vec3 &a = q.v[0], &b = q.v[i], &c = q.v[i+1];
            const double A = 0.5*(b - a).cross(c - a).dot(q.n), nz = q.n(2);
            for(const Vec3 &x : {Vec3(0.5*(a + b)), Vec3(0.5*(b + c)), Vec3(0.5*(c + a))})
            {
                const double w = -A*nz/3.0;
                h.awp += w;
                h.sx += w*x(0); h.sy += w*x(1);
                h.sxx += w*x(0)*x(0); h.syy += w*x(1)*x(1); h.sxy += w*x(0)*x(1);
                h.volume += w*x(2);
                vxb += w*x(0)*x(2); vyb += w*x(1)*x(2); vzb += w*0.5*x(2)*x(2);
            }
        }
    }
    // the volume integrals are +int f n_z dS (int_V df/dz dV, f = z, x z, y z, z^2/2; f = 0 on the waterplane), the
    // opposite sign of the weights w
    if(std::fabs(h.volume) > 0.0)
        h.cob = Vec3(vxb, vyb, vzb)/h.volume;
    h.volume = -h.volume;
    return h;
}

void panel_mesh::write_vtk(const std::string &file) const
{
    std::ofstream f(file);
    if(!f) throw std::runtime_error("panel mesh: cannot write " + file);
    int nv = 0, nc = 0;
    for(const panel &q : p) {nv += q.nv; nc += q.nv + 1;}
    f<<"# vtk DataFile Version 3.0\nREEF3D::CORAL panel mesh\nASCII\nDATASET POLYDATA\nPOINTS "<<nv<<" double\n";
    for(const panel &q : p)
        for(int i=0; i<q.nv; ++i) f<<q.v[i](0)<<" "<<q.v[i](1)<<" "<<q.v[i](2)<<"\n";
    f<<"POLYGONS "<<p.size()<<" "<<nc<<"\n";
    int k = 0;
    for(const panel &q : p)
    {
        f<<q.nv;
        for(int i=0; i<q.nv; ++i) f<<" "<<k++;
        f<<"\n";
    }
    f<<"CELL_DATA "<<p.size()<<"\nSCALARS body int 1\nLOOKUP_TABLE default\n";
    for(const panel &q : p) f<<q.body<<"\n";
    f<<"SCALARS lid int 1\nLOOKUP_TABLE default\n";
    for(const panel &q : p) f<<(q.gap >= 0.0 ? 2 : (q.lid ? 1 : 0))<<"\n";
}

void write_panel_fields(const std::string &file, const std::string &title, const std::vector<panel> &p,
                        const std::vector<panel_field> &fl)
{
    std::ofstream f(file);
    if(!f) throw std::runtime_error("panel fields: cannot write " + file);
    f.precision(9);
    size_t nv = 0, nc = 0;
    for(const panel &q : p) {nv += q.nv; nc += q.nv + 1;}
    f<<"# vtk DataFile Version 3.0\n"<<title.substr(0, 255)<<"\nASCII\nDATASET POLYDATA\nPOINTS "<<nv<<" double\n";
    for(const panel &q : p)
        for(int i=0; i<q.nv; ++i) f<<q.v[i](0)<<" "<<q.v[i](1)<<" "<<q.v[i](2)<<"\n";
    f<<"POLYGONS "<<p.size()<<" "<<nc<<"\n";
    size_t k = 0;
    for(const panel &q : p)
    {
        f<<q.nv;
        for(int i=0; i<q.nv; ++i) f<<" "<<k++;
        f<<"\n";
    }
    f<<"CELL_DATA "<<p.size()<<"\n";
    for(const panel_field &a : fl)
    {
        if(a.v.size() != a.nc*p.size() || (a.nc != 1 && a.nc != 3))
            throw std::runtime_error("panel fields: " + a.name + " does not fit the panels");
        if(a.nc == 3) f<<"VECTORS "<<a.name<<" double\n";
        else f<<"SCALARS "<<a.name<<" double 1\nLOOKUP_TABLE default\n";
        for(size_t i=0; i<a.v.size(); i+=a.nc)
            for(int c=0; c<a.nc; ++c) f<<a.v[i + c]<<(c + 1 < a.nc ? " " : "\n");
    }
}

panel mirrored_y(const panel &q)
{
    panel m = q;
    for(int i=0; i<q.nv; ++i) {m.v[i] = q.v[q.nv - 1 - i]; m.v[i](1) = -m.v[i](1);}
    m.c(1) = -m.c(1);
    m.n(1) = -m.n(1);
    return m;
}

int panel_mesh::add_lid(double z, double h)
{
    // the waterline: panel edges with both ends at z = 0
    const int nb = nbody();
    int added = 0;
    for(int b = 0; b < nb; ++b)
    {
        std::vector<std::array<double,4>> seg;
        double len = 0.0;
        for(const panel &q : p)
        {
            if(q.body != b || q.lid) continue;
            const double tol = 1e-6*(1.0 + q.size);
            for(int k = 0; k < q.nv; ++k)
            {
                const Vec3 &a = q.v[k], &c = q.v[(k + 1) % q.nv];
                if(waterline_edge(q, k, tol) && (c - a).norm() > tol)
                {
                    seg.push_back({a(0), a(1), c(0), c(1)});
                    len += (c - a).norm();
                }
            }
        }
        if(seg.empty()) continue;
        const double hc = h > 0.0 ? h : len/seg.size();
        double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for(const auto &s : seg)
        {
            x0 = std::min({x0, s[0], s[2]}); x1 = std::max({x1, s[0], s[2]});
            y0 = std::min({y0, s[1], s[3]}); y1 = std::max({y1, s[1], s[3]});
        }
        // inside the waterline by the even-odd rule (each edge appears once in a closed waterline)
        auto inside = [&seg](double x, double y)
        {
            bool in = false;
            for(const auto &s : seg)
                if((s[1] > y) != (s[3] > y) && x < s[0] + (y - s[1])*(s[2] - s[0])/(s[3] - s[1]))
                    in = !in;
            return in;
        };
        int nx = std::max(1, (int)std::ceil((x1 - x0)/hc));
        int ny = std::max(1, (int)std::ceil((y1 - y0)/hc));
        // a waterline symmetric about y = 0 (x = 0): an even number of rows (columns), so that no lid panel lies across
        // the plane and the solver can use the symmetry
        if(std::fabs(y0 + y1) < 1e-9*(y1 - y0) && ny % 2) ++ny;
        if(std::fabs(x0 + x1) < 1e-9*(x1 - x0) && nx % 2) ++nx;
        const double dx = (x1 - x0)/nx, dy = (y1 - y0)/ny;
        const double zl = z < 0.0 ? z : -0.1*hc;
        // cells inside, cut to the waterline approximately: corners outside moved towards the cell centre until inside;
        // with a symmetric waterline the cells of the half (quarter) are built and mirrored, so that the lid is exactly
        // symmetric
        const bool sy = std::fabs(y0 + y1) < 1e-9*(y1 - y0), sx = std::fabs(x0 + x1) < 1e-9*(x1 - x0);
        for(int i = 0; i < nx; ++i)
            for(int j = 0; j < ny; ++j)
            {
                const double xc = x0 + (i + 0.5)*dx, yc = y0 + (j + 0.5)*dy;
                if((sy && yc < 0.0) || (sx && xc < 0.0)) continue;
                if(!inside(xc, yc)) continue;
                std::vector<Vec3> v;
                const double cx[4] = {-0.5, 0.5, 0.5, -0.5}, cy[4] = {-0.5, -0.5, 0.5, 0.5};
                for(int k = 0; k < 4; ++k)
                {
                    double f = 1.0;
                    while(f > 0.05 && !inside(xc + f*cx[k]*dx, yc + f*cy[k]*dy)) f *= 0.8;
                    v.push_back(Vec3(xc + f*cx[k]*dx, yc + f*cy[k]*dy, zl));
                }
                for(int mx = 0; mx < (sx ? 2 : 1); ++mx)
                    for(int my = 0; my < (sy ? 2 : 1); ++my)
                    {
                        std::vector<Vec3> u = v;
                        for(Vec3 &x : u) {if(mx) x(0) = -x(0); if(my) x(1) = -x(1);}
                        if((mx + my) % 2) std::reverse(u.begin(), u.end());     // a mirror image keeps the orientation
                        const size_t n0 = p.size();
                        add(u, b, true);
                        added += (int)(p.size() - n0);
                    }
            }
    }
    return added;
}

int panel_mesh::add_damping(double x0, double x1, double y0, double y1, double h, double z)
{
    if(!(x1 > x0) || !(y1 > y0) || !(h > 0.0))
        throw std::runtime_error("coral::panel_mesh: damping patch: x1 > x0, y1 > y0, h > 0");
    // the waterlines of all bodies: panel edges with both ends at z = 0
    std::vector<std::array<double,4>> seg;
    for(const panel &q : p)
    {
        if(q.lid) continue;
        const double tol = 1e-6*(1.0 + q.size);
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &c = q.v[(k + 1) % q.nv];
            if(waterline_edge(q, k, tol) && (c - a).norm() > tol)
                seg.push_back({a(0), a(1), c(0), c(1)});
        }
    }
    auto inside = [&seg](double x, double y)
    {
        bool in = false;
        for(const auto &s : seg)
            if((s[1] > y) != (s[3] > y) && x < s[0] + (y - s[1])*(s[2] - s[0])/(s[3] - s[1]))
                in = !in;
        return in;
    };
    int nx = std::max(1, (int)std::ceil((x1 - x0)/h - 1e-9)), ny = std::max(1, (int)std::ceil((y1 - y0)/h - 1e-9));
    if(std::fabs(y0 + y1) < 1e-9*(y1 - y0) && ny % 2) ++ny;
    if(std::fabs(x0 + x1) < 1e-9*(x1 - x0) && nx % 2) ++nx;
    const double dx = (x1 - x0)/nx, dy = (y1 - y0)/ny, zl = z < 0.0 ? z : -0.1*h;
    int added = 0;
    for(int i = 0; i < nx; ++i)
        for(int j = 0; j < ny; ++j)
        {
            const double xc = x0 + (i + 0.5)*dx, yc = y0 + (j + 0.5)*dy;
            // the centre and the corners (taken a little inside the cell: a hull side may lie on the patch's edge)
            bool in = inside(xc, yc);
            const double cx[4] = {-0.5, 0.5, 0.5, -0.5}, cy[4] = {-0.5, -0.5, 0.5, 0.5};
            std::vector<Vec3> v;
            for(int k = 0; k < 4; ++k)
            {
                in = in || inside(xc + 0.998*cx[k]*dx, yc + 0.998*cy[k]*dy);
                v.push_back(Vec3(xc + cx[k]*dx, yc + cy[k]*dy, zl));
            }
            if(in) continue;
            const size_t n0 = p.size();
            add(v, 0, true);
            if(p.size() > n0) {p.back().damp = true; ++added;}
        }
    return added;
}

int panel_mesh::add_gap_lid(double x0, double x1, double y0, double y1, double eps, int nx, int ny)
{
    if(!(x1 > x0) || !(y1 > y0) || eps < 0.0)
        throw std::runtime_error("coral::panel_mesh: gap lid: x0 < x1, y0 < y1, epsilon >= 0");
    // the waterlines of all bodies: panel edges with both ends at z = 0
    std::vector<std::vector<std::array<double,4>>> seg(nbody());
    for(const panel &q : p)
    {
        if(q.lid) continue;
        const double tol = 1e-6*(1.0 + q.size);
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &c = q.v[(k + 1) % q.nv];
            if(waterline_edge(q, k, tol) && (c - a).norm() > tol)
                seg[q.body].push_back({a(0), a(1), c(0), c(1)});
        }
    }
    auto wet = [&seg](double x, double y)
    {
        for(const auto &b : seg)
        {
            bool in = false;
            for(const auto &s : b)
                if((s[1] > y) != (s[3] > y) && x < s[0] + (y - s[1])*(s[2] - s[0])/(s[3] - s[1]))
                    in = !in;
            if(in) return false;
        }
        return true;
    };
    const double Lx = x1 - x0, Ly = y1 - y0, hs = std::min(Lx, Ly)/4.0;
    const bool sx = std::fabs(x0 + x1) < 1e-9*Lx, sy = std::fabs(y0 + y1) < 1e-9*Ly;
    if(nx <= 0) nx = Lx <= Ly ? 4 : (int)std::ceil(Lx/std::min(3.0*hs, 0.25*Lx) - 1e-9);
    if(ny <= 0) ny = Ly < Lx ? 4 : (int)std::ceil(Ly/std::min(3.0*hs, 0.25*Ly) - 1e-9);
    if(sx && nx % 2) ++nx;
    if(sy && ny % 2) ++ny;
    const double dx = Lx/nx, dy = Ly/ny;
    int added = 0;
    for(int i = 0; i < nx; ++i)
        for(int j = 0; j < ny; ++j)
        {
            // a rectangle symmetric about a plane is built symmetric to the last digit
            const double xc = sx ? (i - 0.5*(nx - 1))*dx : x0 + (i + 0.5)*dx, yc = sy ? (j - 0.5*(ny - 1))*dy : y0 + (j + 0.5)*dy;
            if(!wet(xc, yc)) continue;
            std::vector<Vec3> v;
            const double cx[4] = {-0.5, 0.5, 0.5, -0.5}, cy[4] = {-0.5, -0.5, 0.5, 0.5};
            for(int k = 0; k < 4; ++k)
            {
                // a corner on a waterline counts as outside
                double f = 1.0;
                while(f > 0.05 && !wet(xc + 0.999*f*cx[k]*dx, yc + 0.999*f*cy[k]*dy)) f *= 0.8;
                v.push_back(Vec3(xc + f*cx[k]*dx, yc + f*cy[k]*dy, 0.0));
            }
            const size_t n0 = p.size();
            add(v, 0, true);
            for(size_t k = n0; k < p.size(); ++k) p[k].gap = eps;
            added += (int)(p.size() - n0);
        }
    return added;
}

bool panel_mesh::has_gap_lid() const
{
    for(const panel &q : p)
        if(q.gap >= 0.0) return true;
    return false;
}

}
