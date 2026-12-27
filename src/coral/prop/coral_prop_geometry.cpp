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

#include"coral/prop/coral_prop_geometry.h"
#include<set>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<sstream>

namespace coral
{

namespace
{
    // monotone cubic (Fritsch and Carlson; harmonic means of the slopes) through x, y at p; linear beyond the ends
    template<class F>
    double monotone(const std::vector<double> &x, const F &y, double p)
    {
        const int n = (int)x.size();
        if(n == 1) return y(0);
        const int k = std::min(n - 2, std::max(0, (int)(std::upper_bound(x.begin(), x.end(), p) - x.begin()) - 1));
        auto d = [&](int i) {return (y(i + 1) - y(i))/(x[i + 1] - x[i]);};
        auto slope = [&](int i)
        {
            if(i == 0) return d(0);
            if(i == n - 1) return d(n - 2);
            const double a = d(i - 1), b = d(i), ha = x[i] - x[i - 1], hb = x[i + 1] - x[i];
            if(!(a*b > 0.0)) return 0.0;
            const double wa = 2.0*hb + ha, wb = hb + 2.0*ha;
            return (wa + wb)/(wa/a + wb/b);
        };
        if(p <= x[0]) return y(0) + slope(0)*(p - x[0]);
        if(p >= x[n - 1]) return y(n - 1) + slope(n - 1)*(p - x[n - 1]);
        const double h = x[k + 1] - x[k], s = (p - x[k])/h, s2 = s*s, s3 = s2*s;
        return (2.0*s3 - 3.0*s2 + 1.0)*y(k) + (s3 - 2.0*s2 + s)*h*slope(k) + (3.0*s2 - 2.0*s3)*y(k + 1) + (s3 - s2)*h*slope(k + 1);
    }

    std::vector<double> spline(const std::vector<double> &x, const std::vector<double> &y)      // slope 0 at both ends
    {
        const int n = (int)x.size();
        std::vector<double> m(n, 0.0), u(n, 0.0);
        m[0] = -0.5;
        u[0] = 3.0*(y[1] - y[0])/((x[1] - x[0])*(x[1] - x[0]));
        for(int i = 1; i < n - 1; ++i)
        {
            const double s = (x[i] - x[i - 1])/(x[i + 1] - x[i - 1]), p = s*m[i - 1] + 2.0;
            m[i] = (s - 1.0)/p;
            u[i] = (6.0*((y[i + 1] - y[i])/(x[i + 1] - x[i]) - (y[i] - y[i - 1])/(x[i] - x[i - 1]))/(x[i + 1] - x[i - 1]) - s*u[i - 1])/p;
        }
        const double h = x[n - 1] - x[n - 2];
        m[n - 1] = (-3.0*(y[n - 1] - y[n - 2])/(h*h) - 0.5*u[n - 2])/(0.5*m[n - 2] + 1.0);
        for(int i = n - 2; i >= 0; --i) m[i] = m[i]*m[i + 1] + u[i];
        return m;
    }

    Vec3 polar(double x, double r, double th) {return Vec3(x, r*std::sin(th), r*std::cos(th));}
}

bool prop_geometry::read(const std::string &file, std::string &msg)
{
    std::ifstream f(file);
    if(!f) {msg = "cannot read the propeller file " + file; return false;}
    std::string line, k;
    int n = 0;
    double unit = 0.0;
    sec.clear();
    auto bad = [&](const std::string &m) {msg = file + ", line " + std::to_string(n) + ": " + m; return false;};
    while(std::getline(f, line))
    {
        ++n;
        line = line.substr(0, line.find('#'));
        std::istringstream s(line);
        if(!(s>>k)) continue;
        std::vector<double> v;
        if(k == "name" || k == "rotation")
        {
            std::string w;
            if(!(s>>w)) return bad("a word is missing");
            if(k == "name") name = w;
            else if(w != "right" && w != "left") return bad("rotation right or left");
            else right = w == "right";
            continue;
        }
        static const std::set<std::string> known = {"diameter", "blades", "offset_unit", "sharp", "stations", "hub", "section", "back", "face"};
        if(!known.count(k)) return bad("'" + k + "' is not known");
        double q;
        while(s>>q) v.push_back(q);
        if(!s.eof()) return bad("not a number");
        if(v.empty()) return bad("values are missing");
        if(k == "diameter") D = v[0];
        else if(k == "blades") blades = (int)v[0];
        else if(k == "offset_unit") unit = v[0];
        else if(k == "sharp") sharp = v[0];
        else if(k == "stations") xi = v;
        else if(k == "hub")
        {
            if(v.size()%2) return bad("pairs x r");
            hub_x.clear();
            hub_r.clear();
            for(size_t i = 0; i < v.size(); i += 2) {hub_x.push_back(v[i]*D); hub_r.push_back(v[i + 1]*D);}
        }
        else if(k == "section")
        {
            if(v.size() != 5) return bad("section r/R P/D c/D lead/D rake/D");
            prop_section q1;
            q1.r = 0.5*D*v[0]; q1.pitch = D*v[1]; q1.chord = D*v[2]; q1.lead = D*v[3]; q1.rake = D*v[4];
            sec.push_back(q1);
        }
        else        // back, face
        {
            if(sec.empty()) return bad("before the first section");
            if(v.size() != xi.size()) return bad("one value per station");
            for(double &y : v) y *= unit > 0.0 ? unit : sec.back().chord;
            (k == "back" ? sec.back().back : sec.back().face) = v;
        }
        if(!(D > 0.0) && k != "blades" && k != "offset_unit" && k != "sharp" && k != "stations") return bad("the diameter comes first");
    }
    if(!prepare(msg)) {msg = file + ": " + msg; return false;}
    return true;
}

bool prop_geometry::prepare(std::string &msg)
{
    const int nx = (int)xi.size();
    if(!(D > 0.0) || blades < 1) {msg = "diameter and blades are required"; return false;}
    if(sec.size() < 2) {msg = "at least two sections"; return false;}
    if(nx < 4 || xi.front() != 0.0 || xi.back() != 1.0) {msg = "stations from 0 to 1"; return false;}
    for(int i = 1; i < nx; ++i) if(!(xi[i] > xi[i - 1])) {msg = "stations must increase"; return false;}
    if(!(sharp > 0.0 && sharp < 1.0)) {msg = "sharp between 0 and 1"; return false;}
    if(hub_x.size() < 3 || hub_r.front() != 0.0 || hub_r.back() != 0.0) {msg = "the hub must begin and end with r = 0"; return false;}
    for(size_t i = 1; i < hub_x.size(); ++i) if(!(hub_x[i] > hub_x[i - 1])) {msg = "x of the hub must increase"; return false;}
    for(size_t i = 0; i < sec.size(); ++i)
    {
        if((int)sec[i].back.size() != nx || (int)sec[i].face.size() != nx) {msg = "back and face of every section are required"; return false;}
        if(!(sec[i].chord > 0.0) || !(sec[i].r > (i ? sec[i - 1].r : 0.0))) {msg = "sections: radii must increase, chords be > 0"; return false;}
    }

    t_.resize(2*nx - 1);
    for(int i = 0; i < nx; ++i)
    {
        const double t = std::acos(std::min(1.0, std::max(-1.0, 1.0 - 2.0*xi[i])));
        t_[nx - 1 - i] = -t;
        t_[nx - 1 + i] = t;
    }
    y_.assign(sec.size(), std::vector<double>(2*nx - 1));
    y2_.resize(sec.size());
    for(size_t s = 0; s < sec.size(); ++s)
    {
        // thickness at 'sharp', by the values next to it
        const prop_section &q = sec[s];
        int k = 0;
        while(k < nx - 2 && xi[k + 1] < sharp) ++k;
        const double w = (sharp - xi[k])/(xi[k + 1] - xi[k]), th = (1.0 - w)*(q.back[k] - q.face[k]) + w*(q.back[k + 1] - q.face[k + 1]);
        for(int i = 0; i < nx; ++i)
        {
            const double m = 0.5*(q.back[i] + q.face[i]);
            double h = 0.5*(q.back[i] - q.face[i]);
            if(xi[i] > sharp) h = 0.5*th*(1.0 - xi[i])/(1.0 - sharp);
            y_[s][nx - 1 + i] = m + h;
            y_[s][nx - 1 - i] = i ? m - h : m;
        }
        y_[s][nx - 1] = 0.5*(q.back[0] + q.face[0]);
        y2_[s] = spline(t_, y_[s]);
    }
    if(!(root_radius() < 0.9*tip_radius())) {msg = "the hub is wider than the propeller"; return false;}
    return true;
}

prop_section prop_geometry::section(double r) const
{
    std::vector<double> x(sec.size());
    for(size_t i = 0; i < x.size(); ++i) x[i] = sec[i].r;
    prop_section q;
    q.r = r;
    q.pitch = monotone(x, [&](int i) {return sec[i].pitch;}, r);
    q.chord = monotone(x, [&](int i) {return sec[i].chord;}, r);
    q.lead = monotone(x, [&](int i) {return sec[i].lead;}, r);
    q.rake = monotone(x, [&](int i) {return sec[i].rake;}, r);
    return q;
}

double prop_geometry::offset(double r, double t) const
{
    std::vector<double> x(sec.size()), y(sec.size());
    const int n = (int)t_.size(), k = std::min(n - 2, std::max(0, (int)(std::upper_bound(t_.begin(), t_.end(), t) - t_.begin()) - 1));
    const double h = t_[k + 1] - t_[k], b = (t - t_[k])/h, a = 1.0 - b;
    for(size_t i = 0; i < x.size(); ++i)
    {
        x[i] = sec[i].r;
        y[i] = a*y_[i][k] + b*y_[i][k + 1] + ((a*a*a - a)*y2_[i][k] + (b*b*b - b)*y2_[i][k + 1])*h*h/6.0;
    }
    return monotone(x, [&](int i) {return y[i];}, r);
}

double prop_geometry::thickness(double r) const
{
    double m = 0.0;
    for(int i = 1; i < 40; ++i) {const double t = M_PI*i/40.0; m = std::max(m, offset(r, t) - offset(r, -t));}
    return m;
}

double prop_geometry::hub_radius(double x) const
{
    if(x <= hub_x.front() || x >= hub_x.back()) return 0.0;
    // the square of the radius is smooth at a round end
    return std::sqrt(std::max(0.0, monotone(hub_x, [&](int i) {return hub_r[i]*hub_r[i];}, x)));
}

double prop_geometry::area_ratio() const
{
    const double a = root_radius(), b = tip_radius();
    double s = 0.0;
    const int n = 2000;
    for(int i = 0; i < n; ++i) s += section(a + (b - a)*(i + 0.5)/n).chord*(b - a)/n;
    return blades*s/(0.25*M_PI*D*D);
}

prop_grid prop_geometry::blade_grid(int nc, int ns) const
{
    prop_grid g(2*nc, ns);
    g.m.assign(g.panels(), Vec3::Zero());
    const double R = tip_radius();
    // e: from the hub (0) to the tip (1); h: part of the thickness
    auto point = [&](double t, double e, double h)
    {
        const double z = 0.5*(1.0 - std::cos(t));
        double x = 0.0, r = 0.0, th = 0.0;
        for(int it = 0; it < 60; ++it)
        {
            const double rh = hub_radius(x), rn = rh + e*(R - rh);
            if(it && std::fabs(rn - r) < 1e-14*R) break;
            r = rn;
            const prop_section s = section(r);
            const double y = 0.5*((1.0 + h)*offset(r, t) + (1.0 - h)*offset(r, -t));
            const double ph = std::atan(s.pitch/(2.0*M_PI*r)), u = -s.lead + s.chord*z;
            x = s.rake + u*std::sin(ph) - y*std::cos(ph);
            th = (-u*std::cos(ph) - y*std::sin(ph))/r;
        }
        return polar(x, r, th);
    };
    // finer towards the tip like a cosine (the load goes to 0 there like the root of the distance), a little towards the hub
    auto span = [&](double q) {const double s = std::sin(0.5*M_PI*q); return 0.5*(q + s*s)*(1.0 - q) + q*s;};
    for(int j = 0; j <= ns; ++j)
    {
        const double e = j == ns ? 1.0 : span((double)j/ns);
        for(int i = 0; i <= 2*nc; ++i) g.at(i, j) = point(-M_PI + M_PI*i/nc, e, j == ns || i == 0 || i == 2*nc ? 0.0 : 1.0);
        // The panels' points: in the middle of the angles, not of the lengths, in both directions. With square-root singularities at the
        // edges this makes the lattice exact to high order; at the mean of the corners the lift of a wing is too large by 1/ns.
        // Along the chord on the true section, across the strip on the straight line between its two sides (the curved surface there
        // stands high above the panels at the edges, which are wide and short).
        for(int i = 0; i < 2*nc; ++i)
        {
            const Vec3 p = point(-M_PI + M_PI*(i + 0.5)/nc, e, j == ns ? 0.0 : 1.0);
            auto w = [&](int k) {const double a = span((double)k/ns), b = span((k + 1.0)/ns); return (span((k + 0.5)/ns) - a)/(b - a);};
            if(j < ns) g.m[(size_t)i*ns + j] += (1.0 - w(j))*p;
            if(j > 0) g.m[(size_t)i*ns + j - 1] += w(j - 1)*p;
        }
    }
    return g;
}

prop_grid prop_geometry::hub_grid(const prop_grid &b, int nt, double pitch, double growth) const
{
    const int nc = b.ni/2;
    // the profile by its length, fine
    const int nf = 4000;
    std::vector<double> sx(nf + 1), ss(nf + 1, 0.0);
    double rp = 0.0;
    for(int i = 0; i <= nf; ++i)
    {
        const double q = 0.5*(1.0 - std::cos(M_PI*i/nf));
        sx[i] = hub_x.front() + (hub_x.back() - hub_x.front())*q;
        const double r = hub_radius(sx[i]);
        if(i) ss[i] = ss[i - 1] + std::hypot(sx[i] - sx[i - 1], r - rp);
        rp = r;
    }
    auto at = [](const std::vector<double> &a, const std::vector<double> &v, double p)
    {
        const int k = std::min((int)a.size() - 2, std::max(0, (int)(std::upper_bound(a.begin(), a.end(), p) - a.begin()) - 1));
        return v[k] + (v[k + 1] - v[k])*(p - a[k])/(a[k + 1] - a[k]);
    };
    // distances from an edge of the root to the end of the hub
    const double big = 2.0*M_PI*root_radius()/(blades*nt);
    auto stretch = [&](double h, double len)
    {
        std::vector<double> d(1, 0.0);
        while(d.back() < len) {d.push_back(d.back() + h); h = std::min(growth*h, 1.5*big);}
        if(d.size() > 2 && len - d[d.size() - 2] < 0.4*(d.back() - d[d.size() - 2])) d.pop_back();
        const double f = len/d.back();
        for(double &q : d) q *= f;
        return d;
    };
    auto angle = [](const Vec3 &p) {return std::atan2(p(1), p(2));};
    const Vec3 le = b.at(nc, 0), te = b.at(2*nc, 0);
    const double sl = at(sx, ss, le(0)), st = at(sx, ss, te(0));
    const std::vector<double> up = stretch((b.at(nc + 1, 0) - le).norm(), sl), dn = stretch((te - b.at(2*nc - 1, 0)).norm(), ss.back() - st);
    const int nu = (int)up.size() - 1, nd = (int)dn.size() - 1;
    prop_grid g(nt, nu + nc + nd);
    const double dth = 2.0*M_PI/blades, rr = root_radius();
    // in the plane of x and rr*th
    MatX X(nt + 1, g.nj + 1), T(nt + 1, g.nj + 1);
    auto row = [&](int j, double xa, double ta, double xb, double tb)
    {
        for(int i = 0; i <= nt; ++i)
        {
            const double w = (double)i/nt;
            X(i, j) = xa + w*(xb - xa);
            T(i, j) = rr*(ta + w*(tb - ta));
        }
    };
    // upstream the lines leave with the direction of the root section and turn into the axis' within a root radius
    const double kl = -2.0*M_PI/section(std::hypot(le(1), le(2))).pitch, kt = -2.0*M_PI/pitch;
    for(int k = 0; k <= nu; ++k)
    {
        const double x = k == 0 ? le(0) : k == nu ? hub_x.front() : at(ss, sx, sl - up[k]), th = angle(le) + kl*rr*(std::exp((x - le(0))/rr) - 1.0);
        row(nu - k, x, th, x, th - dth);
    }
    for(int k = 1; k <= nc; ++k)
    {
        const Vec3 p = b.at(nc + k, 0), q = b.at(nc - k, 0);
        row(nu + k, p(0), angle(p), q(0), angle(q) - dth);
    }
    for(int k = 1; k <= nd; ++k)
    {
        const double x = k == nd ? hub_x.back() : at(ss, sx, st + dn[k]);
        row(nu + nc + k, x, angle(te) + kt*(x - te(0)), x, angle(te) + kt*(x - te(0)) - dth);
    }
    // the lines between the blades smooth (Winslow's elliptic equations): behind the thick leading edge of a root the back runs upstream
    // at first, where straight lines would cross
    for(int it = 0; it < 4000; ++it)
    {
        double change = 0.0;
        for(int i = 1; i < nt; ++i)
            for(int j = 1; j < g.nj; ++j)
            {
                const double xi = 0.5*(X(i + 1, j) - X(i - 1, j)), ti = 0.5*(T(i + 1, j) - T(i - 1, j)), xj = 0.5*(X(i, j + 1) - X(i, j - 1)), tj = 0.5*(T(i, j + 1) - T(i, j - 1));
                const double a = xj*xj + tj*tj, b = xi*xj + ti*tj, c = xi*xi + ti*ti;
                auto next = [&](const MatX &F)
                {
                    const double m = 0.25*(F(i + 1, j + 1) - F(i + 1, j - 1) - F(i - 1, j + 1) + F(i - 1, j - 1));
                    return (a*(F(i + 1, j) + F(i - 1, j)) + c*(F(i, j + 1) + F(i, j - 1)) - 2.0*b*m)/(2.0*(a + c));
                };
                const double x = next(X), t = next(T);
                change = std::max(change, std::fabs(x - X(i, j)) + std::fabs(t - T(i, j)));
                X(i, j) = x;
                T(i, j) = t;
            }
        if(change < 1e-7*D) break;
    }
    for(int i = 0; i <= nt; ++i)
        for(int j = 0; j <= g.nj; ++j) g.at(i, j) = polar(X(i, j), hub_radius(X(i, j)), T(i, j)/rr);
    // the nodes of the roots, to the last digit (the surface stays closed)
    const Mat3 R = (Mat3()<<1.0, 0.0, 0.0, 0.0, std::cos(dth), -std::sin(dth), 0.0, std::sin(dth), std::cos(dth)).finished();
    for(int k = 0; k <= nc; ++k) {g.at(0, nu + k) = b.at(nc + k, 0); g.at(nt, nu + k) = R*b.at(nc - k, 0);}
    return g;
}

}
