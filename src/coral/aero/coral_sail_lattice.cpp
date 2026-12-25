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
#include"coral/aero/coral_sail_lattice.h"
#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_model.h"
#include<Eigen/Dense>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{

bool read_sail_sections(const std::string &file, sail_sections &s, std::string &msg)
{
    s.clear();
    std::ifstream in(file);
    if(!in) {msg = "cannot open '" + file + "'"; return false;}
    std::string raw;
    for(int ln=1; std::getline(in, raw); ++ln)
    {
        std::istringstream ws(raw.substr(0, raw.find('#')));
        std::vector<double> v;
        for(std::string w; ws >> w; )
        {
            try {size_t n; v.push_back(std::stod(w, &n)); if(n != w.size()) throw 0;}
            catch(...) {msg = file + ", line " + std::to_string(ln) + ": '" + w + "' is not a number"; return false;}
        }
        if(v.empty()) continue;
        if(v.size() < 9 || v.size()%3)
        {
            msg = file + ", line " + std::to_string(ln) + ": a section is a row x y z x y z ... of three points or more from luff to leech";
            return false;
        }
        s.emplace_back();
        for(size_t i=0; i<v.size(); i+=3) s.back().push_back(Vec3(v[i], v[i+1], v[i+2]));
    }
    if(s.size() < 2) {msg = file + ": needs two sections or more, from foot to head"; return false;}
    return true;
}

std::vector<double> chord_spline(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &u)
{
    const int n = (int)x.size();
    std::vector<double> r;
    if(n==3)
    {
        for(double a : u)
            r.push_back(y[0]*(a-x[1])*(a-x[2])/((x[0]-x[1])*(x[0]-x[2])) + y[1]*(a-x[0])*(a-x[2])/((x[1]-x[0])*(x[1]-x[2]))
                      + y[2]*(a-x[0])*(a-x[1])/((x[2]-x[0])*(x[2]-x[1])));
        return r;
    }
    // the second derivatives M; the third one continuous at the second and the last but one point
    MatX A = MatX::Zero(n, n);
    VecX b = VecX::Zero(n);
    for(int i=1; i+1<n; ++i)
    {
        const double h0 = x[i] - x[i-1], h1 = x[i+1] - x[i];
        A(i, i-1) = h0/6.0; A(i, i) = (h0 + h1)/3.0; A(i, i+1) = h1/6.0;
        b(i) = (y[i+1] - y[i])/h1 - (y[i] - y[i-1])/h0;
    }
    const double a0 = x[1]-x[0], a1 = x[2]-x[1], c0 = x[n-2]-x[n-3], c1 = x[n-1]-x[n-2];
    A(0, 0) = a1; A(0, 1) = -(a0 + a1); A(0, 2) = a0;
    A(n-1, n-3) = c1; A(n-1, n-2) = -(c0 + c1); A(n-1, n-1) = c0;
    const VecX M = A.partialPivLu().solve(b);
    for(double a : u)
    {
        int i = 0;
        while(i+2<n && a > x[i+1]) ++i;
        const double h = x[i+1] - x[i], p = (x[i+1] - a)/h, q = (a - x[i])/h;
        r.push_back(p*y[i] + q*y[i+1] + ((p*p*p - p)*M(i) + (q*q*q - q)*M(i+1))*h*h/6.0);
    }
    return r;
}

std::vector<double> span_spline(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &u)
{
    const int n = (int)x.size();
    std::vector<double> h(n-1), s(n-1), d(n, 0.0), r;
    for(int i=0; i+1<n; ++i) {h[i] = x[i+1] - x[i]; s[i] = (y[i+1] - y[i])/h[i];}
    if(n==2) d[0] = d[1] = s[0];
    else
    {
        for(int i=1; i+1<n; ++i)
            if(s[i-1]*s[i] > 0.0)
            {
                const double a = 2.0*h[i] + h[i-1], b = h[i] + 2.0*h[i-1];
                d[i] = (a + b)/(a/s[i-1] + b/s[i]);
            }
        auto end = [](double h0, double h1, double s0, double s1)
        {
            const double e = ((2.0*h0 + h1)*s0 - h0*s1)/(h0 + h1);
            return e*s0 <= 0.0 ? 0.0 : (s0*s1 <= 0.0 && std::fabs(e) > 3.0*std::fabs(s0) ? 3.0*s0 : e);
        };
        d[0] = end(h[0], h[1], s[0], s[1]);
        d[n-1] = end(h[n-2], h[n-3], s[n-2], s[n-3]);
    }
    for(double a : u)
    {
        a = std::clamp(a, x.front(), x.back());
        int i = 0;
        while(i+2<n && a > x[i+1]) ++i;
        const double t = (a - x[i])/h[i], t2 = t*t, t3 = t2*t;
        r.push_back((2.0*t3 - 3.0*t2 + 1.0)*y[i] + (t3 - 2.0*t2 + t)*h[i]*d[i] + (3.0*t2 - 2.0*t3)*y[i+1] + (t3 - t2)*h[i]*d[i+1]);
    }
    return r;
}

namespace
{
    // a point at the fraction f of the chord line of each section, and the fractions of the span from the first to the last
    std::vector<double> stations(const sail_sections &s, double f, std::vector<Vec3> &q)
    {
        q.clear();
        for(const auto &p : s) q.push_back(p.front() + f*(p.back() - p.front()));
        const Vec3 D = q.back() - q.front();
        if(!(D.norm() > 0.0)) throw std::runtime_error("the first and the last section of the sail are at the same place");
        std::vector<double> e;
        for(const Vec3 &p : q) e.push_back((p - q.front()).dot(D)/D.squaredNorm());
        e.front() = 0.0;
        e.back() = 1.0;
        for(size_t i=0; i+1<e.size(); ++i)
            if(!(e[i+1] > e[i])) throw std::runtime_error("the sections of the sail must run from its foot to its head");
        return e;
    }
}

std::vector<double> sail_stations(const sail_sections &s)
{
    std::vector<Vec3> q;
    return stations(s, 0.25, q);
}

void sail_axis(const sail_sections &s, double pivot, Vec3 &root, Vec3 &tip)
{
    std::vector<Vec3> q;
    const std::vector<double> e = stations(s, pivot, q);
    // least squares for q = (1 - e) root + e tip, weighted with the chord
    double a = 0.0, b = 0.0, c = 0.0;
    Vec3 f = Vec3::Zero(), g = Vec3::Zero();
    for(size_t i=0; i<e.size(); ++i)
    {
        const double w = (s[i].back() - s[i].front()).norm(), x = 1.0 - e[i], y = e[i];
        a += w*x*x; b += w*x*y; c += w*y*y;
        f += w*x*q[i]; g += w*y*q[i];
    }
    const double D = a*c - b*b;
    if(!(D > 1.0e-12*a*std::max(a, c)))      // one end without a chord and nothing between: the ends themselves
    {
        root = q.front();
        tip = q.back();
        return;
    }
    root = (c*f - b*g)/D;
    tip = (a*g - b*f)/D;
}

sail_cloth make_cloth(const sail_sections &s, const Vec3 &root, const Vec3 &tip, const std::vector<double> &eta, int nc, bool moving)
{
    const int S = (int)s.size();
    std::vector<Vec3> q;
    const std::vector<double> e = stations(s, 0.25, q);
    const Vec3 sp = (tip - root).normalized();
    std::vector<double> u;
    for(int j=0; j<=nc; ++j) u.push_back(double(j)/nc);
    std::vector<std::vector<Vec3>> C(S), H(S);
    for(int i=0; i<S; ++i)
    {
        const std::vector<Vec3> &p = s[i];
        const Vec3 c = p.back() - p.front();
        const double L = c.norm();
        for(double x : u) C[i].push_back(p.front() + x*c);
        H[i].assign(nc+1, Vec3::Zero());
        if(!(L > 1.0e-6*(tip - root).norm())) continue;         // the head of a jib: a point
        std::vector<double> x;
        std::vector<Vec3> h;
        for(const Vec3 &a : p)
        {
            x.push_back((a - p.front()).dot(c)/(L*L));
            h.push_back(a - p.front() - x.back()*c);
            if(x.size() > 1 && moving) x.back() = std::clamp(x.back(), x[x.size()-2] + 0.02, std::max(x[x.size()-2] + 0.02, 1.0 - 0.02*(p.size() - x.size())));
            else if(x.size() > 1 && !(x.back() > x[x.size()-2])) throw std::runtime_error("the points of a section must run from the luff to the leech");
        }
        x.front() = 0.0;
        x.back() = 1.0;
        if(moving && !(x.back() > x[x.size()-2])) for(size_t i=0; i<x.size(); ++i) x[i] = double(i)/(x.size() - 1);
        for(int d=0; d<3; ++d)
        {
            std::vector<double> y;
            for(const Vec3 &a : h) y.push_back(a(d));
            const std::vector<double> r = chord_spline(x, y, u);
            for(int j=0; j<=nc; ++j) H[i][j](d) = r[j];
        }
    }
    sail_cloth o;
    o.nc = nc;
    o.eta = eta;
    o.chord.resize(eta.size()*(nc+1));
    o.camber.resize(eta.size()*(nc+1));
    o.depth.assign(eta.size(), 0.0);
    for(int j=0; j<=nc; ++j)
        for(int d=0; d<3; ++d)
            for(int g=0; g<2; ++g)
            {
                std::vector<double> y;
                for(int i=0; i<S; ++i) y.push_back(g ? H[i][j](d) : C[i][j](d));
                const std::vector<double> r = span_spline(e, y, eta);
                for(size_t k=0; k<eta.size(); ++k) (g ? o.camber : o.chord)[k*(nc+1) + j](d) = r[k];
            }
    for(size_t k=0; k<eta.size(); ++k)
    {
        const Vec3 c = o.chord[k*(nc+1) + nc] - o.chord[k*(nc+1)];
        const Vec3 n = sp.cross(c - c.dot(sp)*sp);
        const double L = (c - c.dot(sp)*sp).norm();
        if(!(L > 0.0)) continue;
        for(int j=0; j<=nc; ++j)
        {
            const double h = o.camber[k*(nc+1) + j].dot(n)/(L*L);
            if(std::fabs(h) > std::fabs(o.depth[k])) o.depth[k] = h;
        }
    }
    return o;
}

// the cloth of the sail i at the control's angle u [k*(nc+1) + j], global
std::vector<Vec3> lifting_system::cloth(const model &m, int i, double u) const
{
    const surf &s = sf_[i];
    std::vector<Vec3> p;
    if(s.cloth.nc < 1) return p;
    const rigid_body &b = m.body(s.d.body);
    const int M = s.cloth.nc + 1;
    // on the other tack its mirror image about the plane of the body's forward direction and the span
    const Vec3 y = s.s.cross(s.x0);
    const Mat3 T = b.R*Eigen::AngleAxisd(u, s.s).toRotationMatrix();
    for(size_t k=0; k<s.node.size(); ++k)
        for(int j=0; j<M; ++j)
        {
            Vec3 q = s.cloth.chord[k*M + j] + s.cloth.camber[k*M + j];
            if(s.side < 0.0) q -= 2.0*q.dot(y)*y;
            p.push_back(b.point(s.node[k]) + T*q);
        }
    return p;
}

void lifting_system::sheets(std::vector<sail_sheet> &out, std::vector<int> &own, int &n) const
{
    out.clear();
    own.assign(sf_.size(), -1);
    n = 0;
    for(size_t i=0; i<sf_.size(); ++i)
        if(sf_[i].cloth.nc > 0)
        {
            own[i] = (int)out.size();
            out.emplace_back();
            out.back().surface = (int)i;
            n += sf_[i].d.n*sf_[i].cloth.nc;
        }
}

void lifting_system::pressures(const model &m, double t, std::vector<sail_sheet> &out, bool friction) const
{
    std::vector<int> own;
    int n = 0;
    sheets(out, own, n);
    if(out.empty()) return;
    result r;
    solve(m, t, r);
    pressures(m, t, r, out, friction);
}

void lifting_system::pressures(const model &m, double t, const result &r, std::vector<sail_sheet> &out, bool friction) const
{
    std::vector<int> own;
    int n = 0;
    sheets(out, own, n);
    if(out.empty()) return;

    const double im = plane_==image_plane::none ? 0.0 : (plane_==image_plane::wall ? 1.0 : -1.0);
    struct strip {int sheet, k, a, b, first, nc, e; Vec3 xc, yc, s; double c, w; bool on;};     // a, b: the edges upper, lower
    struct edge {std::vector<Vec3> p; Vec3 u;};                                                   // bound points, the leech; the leg
    std::vector<strip> st;
    std::vector<edge> ed;
    std::vector<Vec3> col(n), mid(n);
    std::vector<double> xi(n), xb(n);
    std::vector<Vec3> quart;                                                                      // per strip: its quarter chord
    int q = 0;
    for(sail_sheet &o : out)
    {
        const surf &s = sf_[o.surface];
        const rigid_body &b = m.body(s.d.body);
        const int nc = s.cloth.nc, M = nc + 1, e0 = (int)ed.size();
        const double u = control_at(o.surface, t);
        o.body = s.d.body;
        o.ns = s.d.n;
        o.nc = nc;
        o.node = cloth(m, o.surface, u);
        auto at = [&](int k, int j) -> const Vec3& {return o.node[k*M + j];};
        const Vec3 sp = b.R*s.s;
        for(int k=0; k<=o.ns; ++k)
        {
            edge e;
            for(int j=0; j<nc; ++j) e.p.push_back(at(k, j) + 0.25*(at(k, j+1) - at(k, j)));
            e.p.push_back(at(k, nc));
            const Vec3 pb = b.to_body(at(k, nc));
            Vec3 d = flow_->velocity(at(k, nc), t) - b.point_velocity(pb);
            if(im != 0.0) d.z() = 0.0;
            const Vec3 aft = -(b.R*s.x0);
            e.u = lifting_leg(d.norm() > 1.0e-9 ? Vec3(d.normalized()) : aft, sp, im != 0.0 && d.norm() > 1.0e-9, aft);
            ed.push_back(e);
        }
        for(int k=0; k<o.ns; ++k)
        {
            strip a;
            a.sheet = own[o.surface];
            a.k = k;
            a.a = e0 + (s.sgn > 0.0 ? k + 1 : k);
            a.b = e0 + (s.sgn > 0.0 ? k : k + 1);
            a.first = q;
            a.nc = nc;
            a.e = s.i0 + k;
            a.s = sp;
            a.xc = -chord_dir(s, b.R, u + s.side*s.tw[k]);
            a.yc = sp.cross(a.xc);
            a.c = s.c[k];
            a.w = s.w[k];
            // cut by the plane: no load; next to a pointed head: too small for the lattice, the force of the lifting line as it is
            a.on = !(im != 0.0 && r.cut[a.e] < 1.0) && a.c > 0.03**std::max_element(s.c.begin(), s.c.end());
            const Vec3 l0 = 0.5*(at(k, 0) + at(k+1, 0)), p4 = l0 + 0.25*(0.5*(at(k, nc) + at(k+1, nc)) - l0);
            quart.push_back(p4);
            for(int j=0; j<nc; ++j, ++q)
            {
                const Vec3 &A = at(k, j), &B = at(k, j+1), &C = at(k+1, j+1), &D = at(k+1, j);
                Vec3 N = 0.5*(C - A).cross(D - B);
                if(N.dot(a.yc) < 0.0) N = -N;
                const double S = N.norm();
                o.area.push_back(S);
                o.normal.push_back(S > 0.0 ? Vec3(N/S) : a.yc);
                o.centre.push_back(0.25*(A + B + C + D));
                col[q] = 0.5*(A + D) + 0.75*0.5*((B - A) + (C - D));
                mid[q] = 0.5*(ed[a.a].p[j] + ed[a.b].p[j]);
                xi[q] = (j + 0.75)/nc;
                xb[q] = (mid[q] - p4).dot(a.xc);
            }
            st.push_back(a);
        }
    }

    // the velocities at p of all panels with unit circulation
    std::vector<Vec3> ev;
    auto infl = [&](const Vec3 &p, std::vector<Vec3> &v)
    {
        v.assign(n, Vec3::Zero());
        for(int g=0; g<(im != 0.0 ? 2 : 1); ++g)
        {
            const Vec3 x = g ? Vec3(p.x(), p.y(), 2.0*zp_ - p.z()) : p;
            ev.clear();
            size_t w = 0;
            for(const edge &e : ed) w = std::max(w, e.p.size());
            ev.resize(ed.size()*w);
            for(size_t i=0; i<ed.size(); ++i)
            {
                // from the leech upstream: what runs behind each bound vortex along the cloth, and the leg
                const edge &e = ed[i];
                const int c = (int)e.p.size() - 1;
                Vec3 z = vortex_leg_velocity(x, e.p[c], e.u);
                for(int j=c-1; j>=0; --j)
                {
                    z += vortex_segment_velocity(x, e.p[j], e.p[j+1]);
                    ev[i*w + j] = z;
                }
            }
            for(const strip &s : st)
                if(s.on)
                    for(int j=0; j<s.nc; ++j)
                    {
                        Vec3 z = vortex_segment_velocity(x, ed[s.a].p[j], ed[s.b].p[j]) + ev[s.b*w + j] - ev[s.a*w + j];
                        if(g) z = im*Vec3(z.x(), z.y(), -z.z());
                        v[s.first + j] += z;
                    }
        }
    };
    // the flow without the sails of the lattice: the wind, the body's motion, the wakes and the horseshoes of the others
    auto onset = [&](const Vec3 &p, const strip &s, double x) -> Vec3       // x: the place along the chord, in panels
    {
        const rigid_body &b = m.body(out[s.sheet].body);
        Vec3 v = flow_->velocity(p, t) - b.point_velocity(b.to_body(p)) + def_[s.e];
        const surf &own_sf = sf_[out[s.sheet].surface];
        if(!own_sf.vel.empty())
        {
            const int M = s.nc + 1, j = std::min((int)x, s.nc - 1);
            const double w = x - j;
            const Vec3 *a = &own_sf.vel[s.k*M + j], *c = &own_sf.vel[(s.k+1)*M + j];
            v -= 0.5*((1.0 - w)*(a[0] + c[0]) + w*(a[1] + c[1]));
        }
        for(size_t k=0; k<sf_.size(); ++k)
        {
            if(own[k] >= 0) continue;
            for(int l=sf_[k].i0; l<sf_[k].i0+sf_[k].d.n; ++l)
            {
                if(r.cut[l] <= 0.0) continue;
                const result::vortex &h = r.v[l];
                v += r.gamma(l)*horseshoe_velocity(p, h.a, h.b, h.ua, h.ub, h.rc, h.rb, h.wa, h.wb);
                if(im != 0.0)
                {
                    const Vec3 w = horseshoe_velocity(Vec3(p.x(), p.y(), 2.0*zp_ - p.z()), h.a, h.b, h.ua, h.ub, h.rc, h.rb, h.wa, h.wb);
                    v += r.gamma(l)*im*Vec3(w.x(), w.y(), -w.z());
                }
            }
        }
        return v;
    };

    // tangential flow; per strip the turning of the section and a parabolic camber
    const int S = (int)st.size();
    MatX A(n, n), B = MatX::Zero(n, 2*S + 1);
    std::vector<Vec3> v;
    for(int i=0; i<S; ++i)
        for(int j=0; j<st[i].nc; ++j)
        {
            const int c = st[i].first + j;
            // the slope of the cloth at the three quarters of the panel: that of the panel is the one at its middle
            const std::vector<Vec3> &nr = out[st[i].sheet].normal;
            const int q0 = st[i].k*st[i].nc + j;
            const Vec3 N = (nr[q0] + 0.25*(j+1 < st[i].nc ? Vec3(nr[q0+1] - nr[q0]) : Vec3(nr[q0] - nr[q0-1]))).normalized();
            if(!st[i].on)
            {
                A.row(c).setZero();
                A(c, c) = 1.0;
                continue;
            }
            infl(col[c], v);
            for(int l=0; l<n; ++l) A(c, l) = v[l].dot(N);
            for(int l=0; l<S; ++l)
                if(!st[l].on) for(int h=0; h<st[l].nc; ++h) A(c, st[l].first + h) = 0.0;
            const Vec3 V = onset(col[c], st[i], j + 0.75);
            B(c, 2*S) = -V.dot(N);
            const double U = std::max(r.speed[st[i].e], 1.0e-6);
            B(c, 2*i) = -U;
            B(c, 2*i+1) = -U*(1.0 - 2.0*xi[c]);
        }
    const MatX X = A.partialPivLu().solve(B);
    VecX G = X.col(2*S);
    double misfit = 0.0;
    if(friction)
    {
        MatX P = MatX::Zero(2*S, 2*S);
        VecX R = VecX::Zero(2*S);
        double big = 0.0;
        for(int i=0; i<S; ++i)
        {
            const strip &s = st[i];
            const bool cm = s.on && r.has_cm[s.e];
            if(!s.on) P(2*i, 2*i) = 1.0;
            if(!cm) P(2*i+1, 2*i+1) = 1.0;
            for(int j=0; j<s.nc && s.on; ++j)
            {
                const int c = s.first + j;
                P.row(2*i) += X.row(c).head(2*S);
                R(2*i) -= G(c);
                if(!cm) continue;
                P.row(2*i+1) += xb[c]/s.c*X.row(c).head(2*S);
                R(2*i+1) -= xb[c]/s.c*G(c);
            }
            if(s.on) R(2*i) += r.circ[s.e];
            // sum rho V Gamma_j x_j = -1/2 rho V^2 c^2 cm
            if(cm) R(2*i+1) += -0.5*r.speed[s.e]*s.c*r.cm[s.e];
            big = std::max(big, std::fabs(r.circ[s.e]));
        }
        // regularized: what is left of the misfit goes into the linear pressure below. Rows and columns over the speed and chord
        // of the strip: the unknowns are angles, their coefficients of order one
        VecX sc(2*S);
        for(int i=0; i<S; ++i) sc(2*i) = sc(2*i+1) = 1.0/(std::max(r.speed[st[i].e], 1.0e-6)*std::max(st[i].c, 1.0e-6));
        for(int i=0; i<S; ++i) if(!st[i].on) sc(2*i) = sc(2*i+1) = 1.0;
        const MatX Q = sc.asDiagonal()*P;
        MatX L = Q.transpose()*Q;
        L.diagonal().array() += 1.0e-4;
        const VecX d = L.ldlt().solve(Q.transpose()*VecX(sc.asDiagonal()*R));
        if(d.allFinite())
        {
            G += X.leftCols(2*S)*d;
            misfit = big > 0.0 ? (P*d - R).cwiseAbs().maxCoeff()/big : 0.0;
        }
    }

    // the forces on the vortices, those along the cloth half to each side (the last one at a free edge to its strip). The
    // pressure is that of the bound vortices, as the lifting line has it: the vorticity along the cloth in the flow along the
    // span would add a peak at the free edges (a heeled sail) that grows with the number of elements, where a real edge separates
    std::vector<Vec3> F(n, Vec3::Zero()), Q(n, Vec3::Zero());
    auto total = [&](const Vec3 &p, const strip &s, double x) -> Vec3
    {
        infl(p, v);
        Vec3 V = onset(p, s, x);
        for(int l=0; l<n; ++l) V += G(l)*v[l];
        return V;
    };
    for(const strip &s : st)
        for(int j=0; j<s.nc && s.on; ++j)
        {
            const int c = s.first + j;
            F[c] = Q[c] = rho_*G(c)*total(mid[c], s, j + 0.25).cross(ed[s.b].p[j] - ed[s.a].p[j]);
        }
    for(size_t e=0; !friction && e<ed.size(); ++e)
    {
        const strip *sa = nullptr, *sb = nullptr;
        for(const strip &s : st)
        {
            if(!s.on) continue;
            if(s.a==(int)e) sa = &s;
            if(s.b==(int)e) sb = &s;
        }
        if(!sa && !sb) continue;
        double g = 0.0;
        for(int j=0; j+1<(int)ed[e].p.size(); ++j)
        {
            if(sb) g += G(sb->first + j);
            if(sa) g -= G(sa->first + j);
            const Vec3 dl = ed[e].p[j+1] - ed[e].p[j];
            const double h = rho_*g/((sa ? 1.0 : 0.0) + (sb ? 1.0 : 0.0));
            const Vec3 V = total(ed[e].p[j] + 0.5*dl, sa ? *sa : *sb, std::min(j + 0.75, (double)(sa ? sa->nc : sb->nc)));
            for(const strip *s : {sa, sb})
                if(s) F[s->first + j] += h*V.cross(dl);
        }
    }
    for(sail_sheet &o : out)
    {
        o.dp.assign(o.area.size(), 0.0);
        o.gamma.assign(o.area.size(), 0.0);
        o.force.assign(o.area.size(), Vec3::Zero());
        o.residual = misfit;
        o.rest.assign(o.ns, Vec3::Zero());
        o.eta.clear();
        o.sgn = sf_[o.surface].sgn;
        o.section_moment = friction;
        for(int k=0; k<o.ns; ++k) o.eta.push_back(0.5*(1.0 - std::cos(M_PI*(k + 0.5)/o.ns)));
    }
    for(const strip &s : st)
    {
        sail_sheet &o = out[s.sheet];
        const double w = friction ? r.wake[s.e] : 1.0;
        double S1 = 0.0;
        for(int j=0; j<s.nc; ++j) S1 += o.area[s.k*s.nc + j]*std::fabs(o.normal[s.k*s.nc + j].dot(s.yc));
        const double even = S1 > 0.0 ? r.F[s.e].dot(s.yc)/S1 : 0.0;
        for(int j=0; j<s.nc; ++j)
        {
            const int c = s.k*s.nc + j;
            o.gamma[c] = G(s.first + j);
            o.force[c] = F[s.first + j];
            if(!s.on || !(o.area[c] > 0.0)) continue;
            o.dp[c] = w*Q[s.first + j].dot(o.normal[c])/o.area[c] + (1.0 - w)*even;
        }
        if(s.on)
        {
            // a cloth that flogs: a pressure beyond 15 times the dynamic one is taken back towards the mean of the strip
            const double q = 0.5*rho_*r.speed[s.e]*r.speed[s.e];
            double top = 0.0, mean = 0.0;
            for(int j=0; j<s.nc; ++j)
            {
                top = std::max(top, std::fabs(o.dp[s.k*s.nc + j]));
                mean += o.dp[s.k*s.nc + j]/s.nc;
            }
            if(top > 15.0*q)
                for(int j=0; j<s.nc; ++j) o.dp[s.k*s.nc + j] = std::clamp(mean, -15.0*q, 15.0*q) + (o.dp[s.k*s.nc + j] - mean)*15.0*q/top;
        }
        // what is not a pressure
        auto left = [&]()
        {
            Vec3 f = Vec3::Zero(), g = Vec3::Zero();
            for(int j=0; j<s.nc; ++j)
            {
                const int c = s.k*s.nc + j;
                f += o.dp[c]*o.area[c]*o.normal[c];
                g += F[s.first + j];
            }
            o.rest[s.k] = s.on ? Vec3((friction ? r.F[s.e] : g) - f) : r.F[s.e];
        };
        if(!friction || !s.on || !(S1 > 0.0)) {left(); continue;}
        // what is left (the normal part of the drag, the added mass) as a linear pressure: the normal force and the moment of the
        // strip are those of the lifting line
        const bool cm = r.has_cm[s.e];
        double N0 = r.F[s.e].dot(s.yc), M0 = r.M[s.e].dot(s.s), a11 = 0.0, a12 = 0.0, a22 = 0.0;
        for(int j=0; j<s.nc; ++j)
        {
            const int c = s.k*s.nc + j;
            const double f = o.area[c]*o.normal[c].dot(s.yc), x = (o.centre[c] - quart[&s - st.data()]).dot(s.xc);
            N0 -= o.dp[c]*f;
            M0 -= o.dp[c]*f*x;
            a11 += f; a12 += f*x; a22 += f*x*x;
        }
        const double D = a11*a22 - a12*a12;
        const bool two = cm && D > 1.0e-9*a11*a22;
        const double p0 = two ? (a22*N0 - a12*M0)/D : N0/a11, p1 = two ? (a11*M0 - a12*N0)/D : 0.0;
        for(int j=0; j<s.nc; ++j)
        {
            const int c = s.k*s.nc + j;
            if(o.area[c] > 0.0) o.dp[c] += p0 + p1*(o.centre[c] - quart[&s - st.data()]).dot(s.xc);
        }
        left();
    }
}

}
