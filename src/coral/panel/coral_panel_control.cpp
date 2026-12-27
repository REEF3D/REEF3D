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

#include"coral/panel/coral_panel_control.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<string>

namespace coral
{
namespace
{
    constexpr double pi = 3.14159265358979323846;
    typedef std::array<double,2> vec2;
    double cross2(const vec2 &o, const vec2 &a, const vec2 &b) {return (a[0] - o[0])*(b[1] - o[1]) - (a[1] - o[1])*(b[0] - o[0]);}

    // convex hull, counter-clockwise (Andrew)
    plan_polygon convex_hull(std::vector<vec2> p)
    {
        std::sort(p.begin(), p.end());
        p.erase(std::unique(p.begin(), p.end()), p.end());
        const int n = (int)p.size();
        if(n < 3) return p;
        plan_polygon h(2*n);
        int k = 0;
        for(int i = 0; i < n; ++i)
        {
            while(k >= 2 && cross2(h[k-2], h[k-1], p[i]) <= 0.0) --k;
            h[k++] = p[i];
        }
        for(int i = n - 2, t = k + 1; i >= 0; --i)
        {
            while(k >= t && cross2(h[k-2], h[k-1], p[i]) <= 0.0) --k;
            h[k++] = p[i];
        }
        h.resize(k - 1);
        return h;
    }

    plan_polygon plan_hull(const panel_mesh &m, int b)
    {
        std::vector<vec2> p;
        for(const panel &q : m.p)
            if(q.body == b && !q.lid)
                for(int e = 0; e < q.nv; ++e) p.push_back({q.v[e](0), q.v[e](1)});
        return convex_hull(p);
    }

    bool inside(const plan_polygon &a, const vec2 &x)
    {
        for(size_t i = 0; i < a.size(); ++i)
            if(cross2(a[i], a[(i + 1) % a.size()], x) < 0.0) return false;
        return a.size() > 2;
    }

    // the part of a convex polygon with n . x <= d
    plan_polygon clip(const plan_polygon &a, double nx, double ny, double d)
    {
        plan_polygon r;
        for(size_t i = 0; i < a.size(); ++i)
        {
            const vec2 &p = a[i], &q = a[(i + 1) % a.size()];
            const double u = nx*p[0] + ny*p[1] - d, v = nx*q[0] + ny*q[1] - d;
            if(u <= 0.0) r.push_back(p);
            if((u < 0.0 && v > 0.0) || (u > 0.0 && v < 0.0))
                r.push_back({p[0] + u/(u - v)*(q[0] - p[0]), p[1] + u/(u - v)*(q[1] - p[1])});
        }
        return r;
    }

    // the closest points of two convex polygons that do not overlap: a vertex of one and a point on an edge of the other
    double closest(const plan_polygon &a, const plan_polygon &b, vec2 &pa, vec2 &pb)
    {
        double d2 = 1e300;
        for(int s = 0; s < 2; ++s)
        {
            const plan_polygon &u = s ? b : a, &v = s ? a : b;
            for(const vec2 &x : u)
                for(size_t i = 0; i < v.size(); ++i)
                {
                    const vec2 &p = v[i], &q = v[(i + 1) % v.size()];
                    const double ex = q[0] - p[0], ey = q[1] - p[1], l2 = ex*ex + ey*ey;
                    const double t = l2 > 0.0 ? std::min(1.0, std::max(0.0, ((x[0] - p[0])*ex + (x[1] - p[1])*ey)/l2)) : 0.0;
                    const vec2 y = {p[0] + t*ex, p[1] + t*ey};
                    const double r2 = (x[0] - y[0])*(x[0] - y[0]) + (x[1] - y[1])*(x[1] - y[1]);
                    if(r2 < d2) {d2 = r2; pa = s ? y : x; pb = s ? x : y;}
                }
        }
        return std::sqrt(d2);
    }

    bool overlap(const plan_polygon &a, const plan_polygon &b)
    {
        for(const vec2 &x : a) if(inside(b, x)) return true;
        for(const vec2 &x : b) if(inside(a, x)) return true;
        for(size_t i = 0; i < a.size(); ++i)
            for(size_t j = 0; j < b.size(); ++j)
            {
                const vec2 &p = a[i], &q = a[(i + 1) % a.size()], &r = b[j], &s = b[(j + 1) % b.size()];
                if(cross2(p, q, r)*cross2(p, q, s) < 0.0 && cross2(r, s, p)*cross2(r, s, q) < 0.0) return true;
            }
        return false;
    }

    // distance of x from a triangle (Ericson, Real-Time Collision Detection, 5.1.5)
    double tri_dist(const Vec3 &x, const Vec3 &a, const Vec3 &b, const Vec3 &c)
    {
        const Vec3 ab = b - a, ac = c - a, ap = x - a;
        const double d1 = ab.dot(ap), d2 = ac.dot(ap);
        if(d1 <= 0.0 && d2 <= 0.0) return ap.norm();
        const Vec3 bp = x - b;
        const double d3 = ab.dot(bp), d4 = ac.dot(bp);
        if(d3 >= 0.0 && d4 <= d3) return bp.norm();
        const double vc = d1*d4 - d3*d2;
        if(vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) return (ap - d1/(d1 - d3)*ab).norm();
        const Vec3 cp = x - c;
        const double d5 = ab.dot(cp), d6 = ac.dot(cp);
        if(d6 >= 0.0 && d5 <= d6) return cp.norm();
        const double vb = d5*d2 - d1*d6;
        if(vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) return (ap - d2/(d2 - d6)*ac).norm();
        const double va = d3*d6 - d5*d4;
        if(va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0) return (bp - (d4 - d3)/((d4 - d3) + (d5 - d6))*(c - b)).norm();
        const double dn = 1.0/(va + vb + vc);
        return (ap - vb*dn*ab - vc*dn*ac).norm();
    }

    // distance from the nearest panel of the hulls
    double mesh_dist(const panel_mesh &m, const Vec3 &x)
    {
        double d = 1e300;
        for(const panel &q : m.p)
        {
            if(q.lid || (x - q.c).norm() - q.size >= d) continue;
            d = std::min(d, tri_dist(x, q.v[0], q.v[1], q.v[2]));
            if(q.nv == 4) d = std::min(d, tri_dist(x, q.v[0], q.v[2], q.v[3]));
        }
        return d;
    }
}

plan_polygon control_outline(const panel_mesh &m, int b, double margin)
{
    const plan_polygon h = plan_hull(m, b);
    if(h.size() < 3) throw std::runtime_error("coral::panel_solver: control surface: body " + std::to_string(b + 1) + " has no plan area");
    // the narrowest rectangle: one side along an edge of the hull
    double best = 1e300, th0 = 0.0;
    for(size_t i = 0; i < h.size(); ++i)
    {
        const vec2 &p = h[i], &q = h[(i + 1) % h.size()];
        const double l = std::hypot(q[0] - p[0], q[1] - p[1]), nx = (q[1] - p[1])/l, ny = -(q[0] - p[0])/l;
        double lo = 1e300, hi = -1e300;
        for(const vec2 &x : h) {const double s = nx*x[0] + ny*x[1]; lo = std::min(lo, s); hi = std::max(hi, s);}
        if(hi - lo < best*(1.0 - 1e-9)) {best = hi - lo; th0 = std::atan2(ny, nx);}
    }
    double ext = margin;
    for(const vec2 &x : h) ext = std::max(ext, std::max(std::fabs(x[0]), std::fabs(x[1])));
    ext = 4.0*(ext + margin);
    plan_polygon a = {{-ext, -ext}, {ext, -ext}, {ext, ext}, {-ext, ext}};
    for(int i = 0; i < 12; ++i)
    {
        const double nx = std::cos(th0 + i*pi/6.0), ny = std::sin(th0 + i*pi/6.0);
        double d = -1e300;
        for(const vec2 &x : h) d = std::max(d, nx*x[0] + ny*x[1]);
        a = clip(a, nx, ny, d + margin);
    }
    for(int c = 0; c < m.nbody(); ++c)
    {
        if(c == b) continue;
        const plan_polygon hc = plan_hull(m, c);
        if(hc.empty()) continue;
        vec2 p = {0.0, 0.0}, q = {0.0, 0.0};
        const bool ov = overlap(h, hc);
        const double d = ov ? 0.0 : closest(h, hc, p, q);
        if(ov || d < 1e-9*ext)
            throw std::runtime_error("coral::panel_solver: no control surface between body " + std::to_string(b + 1) + " and body "
                                     + std::to_string(c + 1) + " (their outlines overlap in the plan); drift_method near");
        const double nx = (q[0] - p[0])/d, ny = (q[1] - p[1])/d;
        a = clip(a, nx, ny, 0.5*(nx*(p[0] + q[0]) + ny*(p[1] + q[1])));
    }
    return a;
}

std::vector<control_point> control_points(const panel_mesh &m, const plan_polygon &ol, double zb, bool bed, double k)
{
    static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
    const double fac = 1.5, lam = 2.0*pi/k;
    std::vector<control_point> r;
    // the wall: strips along each side of the outline, elements downwards in each
    struct strip {vec2 p, q;};
    std::vector<strip> todo, st;
    for(size_t i = 0; i < ol.size(); ++i) todo.push_back({ol[i], ol[(i + 1) % ol.size()]});
    while(!todo.empty())
    {
        const strip s = todo.back(); todo.pop_back();
        const double l = std::hypot(s.q[0] - s.p[0], s.q[1] - s.p[1]);
        if(l <= 0.0) continue;
        const vec2 c = {0.5*(s.p[0] + s.q[0]), 0.5*(s.p[1] + s.q[1])};
        // the nearest panel over the depth
        double d = 1e300;
        for(int i = 0; i <= 8 && l > 1e-6*lam; ++i) d = std::min(d, mesh_dist(m, Vec3(c[0], c[1], zb*i/8.0)));
        if(l > std::min(fac*d, lam/3.0) && l > 1e-6*lam) {todo.push_back({c, s.q}); todo.push_back({s.p, c});}
        else st.push_back(s);
    }
    std::vector<std::vector<control_point>> part(st.size());
#pragma omp parallel for schedule(dynamic, 4)
    for(int i = 0; i < (int)st.size(); ++i)
    {
        const strip &s = st[i];
        const double l = std::hypot(s.q[0] - s.p[0], s.q[1] - s.p[1]);
        const Vec3 n((s.q[1] - s.p[1])/l, -(s.q[0] - s.p[0])/l, 0.0);
        const vec2 c = {0.5*(s.p[0] + s.q[0]), 0.5*(s.p[1] + s.q[1])};
        double xs[4], ys[4];
        for(int g = 0; g < 4; ++g)
        {
            const double t = 0.5*(gx[g] + 1.0);
            xs[g] = s.p[0] + t*(s.q[0] - s.p[0]); ys[g] = s.p[1] + t*(s.q[1] - s.p[1]);
            part[i].push_back({Vec3(xs[g], ys[g], 0.0), n, 0.5*l*gw[g], 1, 0.0});
        }
        double z = 0.0;
        while(z > zb*(1.0 - 1e-9))
        {
            // the element's height from the distance at its own middle; near z = 0 the wave's depth scale
            double dz = std::min(z - zb, std::max(2.0/k, -z));
            for(int it = 0; it < 40; ++it)
            {
                const double lim = fac*mesh_dist(m, Vec3(c[0], c[1], z - 0.5*dz));
                if(dz <= lim) break;
                dz = std::max(lim, 0.7*dz);
            }
            if(z - dz - zb < 0.3*dz) dz = z - zb;
            for(int g = 0; g < 4; ++g)
                for(int e = 0; e < 4; ++e)
                    part[i].push_back({Vec3(xs[g], ys[g], z - 0.5*dz*(gx[e] + 1.0)), n, 0.25*l*dz*gw[g]*gw[e], 0, 0.0});
            z -= dz;
        }
    }
    for(const auto &q : part) r.insert(r.end(), q.begin(), q.end());
    if(bed) return r;
    // the bottom: triangles bisected across their longest side, seven points each (degree 5)
    struct tri {vec2 v[3];};
    std::vector<tri> tq;
    for(size_t i = 1; i + 1 < ol.size(); ++i) tq.push_back({{ol[0], ol[i], ol[i + 1]}});
    const double a1 = 0.0597158717897698, b1 = 0.4701420641051151, a2 = 0.7974269853530873, b2 = 0.1012865073234563;
    const double w0 = 0.225, w1 = 0.1323941527885062, w2 = 0.1259391805448272;
    while(!tq.empty())
    {
        const tri t = tq.back(); tq.pop_back();
        int e = 0; double l = 0.0;
        for(int i = 0; i < 3; ++i)
        {
            const double q = std::hypot(t.v[(i + 1) % 3][0] - t.v[i][0], t.v[(i + 1) % 3][1] - t.v[i][1]);
            if(q > l) {l = q; e = i;}
        }
        const double area = 0.5*std::fabs(cross2(t.v[0], t.v[1], t.v[2]));
        if(area <= 0.0) continue;
        const vec2 c = {(t.v[0][0] + t.v[1][0] + t.v[2][0])/3.0, (t.v[0][1] + t.v[1][1] + t.v[2][1])/3.0};
        // deeper than half a wave length the wave no longer counts
        const double lw = -zb > 0.5*lam ? 1e300 : lam/3.0;
        if(l > std::min(fac*mesh_dist(m, Vec3(c[0], c[1], zb)), lw))
        {
            const vec2 &p = t.v[e], &q = t.v[(e + 1) % 3], &o = t.v[(e + 2) % 3];
            const vec2 h = {0.5*(p[0] + q[0]), 0.5*(p[1] + q[1])};
            tq.push_back({{p, h, o}}); tq.push_back({{h, q, o}});
            continue;
        }
        auto put = [&](double u, double v, double s, double w)
        {
            r.push_back({Vec3(u*t.v[0][0] + v*t.v[1][0] + s*t.v[2][0], u*t.v[0][1] + v*t.v[1][1] + s*t.v[2][1], zb), Vec3(0.0, 0.0, -1.0), w*area, 0, 0.0});
        };
        put(1.0/3.0, 1.0/3.0, 1.0/3.0, w0);
        put(a1, b1, b1, w1); put(b1, a1, b1, w1); put(b1, b1, a1, w1);
        put(a2, b2, b2, w2); put(b2, a2, b2, w2); put(b2, b2, a2, w2);
    }
    return r;
}

std::vector<control_point> lid_points(const panel_mesh &m, const plan_polygon *ol)
{
    std::vector<control_point> r;
    for(const panel &q : m.p)
    {
        if(!(q.gap > 0.0)) continue;
        plan_polygon a;
        for(int e = 0; e < q.nv; ++e) a.push_back({q.v[e](0), q.v[e](1)});
        double A = 0.0;
        for(size_t i = 1; i + 1 < a.size(); ++i) A += cross2(a[0], a[i], a[i + 1]);
        if(A < 0.0) std::reverse(a.begin(), a.end());
        if(ol)
            for(size_t i = 0; i < ol->size() && !a.empty(); ++i)
            {
                const vec2 &p = (*ol)[i], &s = (*ol)[(i + 1) % ol->size()];
                const double nx = s[1] - p[1], ny = -(s[0] - p[0]);
                a = clip(a, nx, ny, nx*p[0] + ny*p[1]);
            }
        A = 0.0; double cx = 0.0, cy = 0.0;
        for(size_t i = 1; i + 1 < a.size(); ++i)
        {
            const double t = 0.5*cross2(a[0], a[i], a[i + 1]);
            A += t; cx += t*(a[0][0] + a[i][0] + a[i + 1][0])/3.0; cy += t*(a[0][1] + a[i][1] + a[i + 1][1])/3.0;
        }
        // just below the panel, on the water's side
        if(A > 1e-9*q.area) r.push_back({Vec3(cx/A, cy/A, -1e-4*q.size), Vec3(0.0, 0.0, 1.0), A, 2, q.gap});
    }
    return r;
}

}
