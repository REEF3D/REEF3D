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
// REEF3D::CORAL unit test of the waves that a ship makes herself around her propeller (coral/hydro/coral_hull_waves, coral/panel/coral_panel_own_waves, 'propeller ... in_waves hull_waves').
// In time: a table with a known memory against exact answers, waves between its frequencies and headings. The table from the Rankine solver, of a Wigley hull at speed: no water through the
// moving hull, by motions and by scattered waves, and the forces of the same solution from the pressures. At the propeller: water that goes with the ship, waves that cancel the incident ones.
// Author: Ahmet Soydan
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_rotation.h"
#include"coral/hydro/coral_hull_waves.h"
#include"coral/io/coral_input.h"
#include"coral/panel/coral_panel_own_waves.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<functional>
#include<iostream>
#include<sstream>
#include<stdexcept>
#include<string>
#include<vector>

using namespace coral;
typedef std::complex<double> cplx;
typedef Eigen::Matrix<double,6,1> Vec6;
static const cplx I(0.0, 1.0);
static int nfail = 0;
static const char *const geo = "coral_prop_e779a.txt";

static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0)
{
    char s[400];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e);
    return s;
}
static bool throws(const std::function<void()> &f, const std::string &word="")
{
    try {f();} catch(const std::exception &e) {return std::string(e.what()).find(word) != std::string::npos;}
    return false;
}

static std::vector<Vec3> rings(const Vec3 &c, double R)
{
    std::vector<Vec3> p;
    for(double x : {-0.5, 0.0, 0.5}) for(double r : {0.35, 0.7, 1.0}) for(int k = 0; k < 8; ++k) p.push_back(c + R*Vec3(x, r*std::sin(k*M_PI/4.0), r*std::cos(k*M_PI/4.0)));
    return p;
}

// ------------------------------------------------- a table that is known: velocity grad of q(d), pressure 1 + 0.3 x, times an answer with the memory K(s) = c exp(-a s) cos(b s)
struct known
{
    double R = 0.2, a = 0.8, b = 1.7, c = 0.6, m0 = 0.35, m1 = 0.9, m2 = 0.4, U = 1.5, g = 9.81;
    Vec3 C = Vec3(-3.0, 0.1, -0.5);
    Eigen::Vector4d shape(const Vec3 &x) const {const Vec3 d = (x - C)/R; const double a = d(0), b = d(1), c = d(2);
        // a stream, a strain and harmonic polynomials of the third degree: z^3 - 3 z x^2, x y z, y^3 - 3 y z^2
        return Eigen::Vector4d(0.2 + 0.1*c, 0.05*b, 1.0 + 0.1*a - 0.05*c, 1.0 + 0.3*a) + 0.04*Eigen::Vector4d(-6.0*a*c + b*c, a*c + 3.0*b*b - 3.0*c*c, 3.0*c*c - 3.0*a*a + a*b - 6.0*b*c, 0.0);}
    cplx velocity(double w) const {const cplx s = a + I*w; return m0 + I*w*(m1 + c*s/(s*s + b*b));}
    cplx pressure(double w) const {return velocity(w) - w*w*m2;}
    // the scattered wave, over the incident one at the centre
    cplx scattered(double w, double beta) const {return (0.3 + 0.1*w)*std::polar(1.0, 0.2*w + 0.5*(beta - M_PI));}
    // a share of its own for every motion
    static double share(int j) {return 1.0 - 0.3*j;}
    hull_wave_table table(double depth=-1.0, double dw=0.25, double top=9.0) const
    {
        hull_wave_table t;
        t.g = g; t.depth = depth; t.speed = U; t.ref = Vec3(0.2, 0.0, -0.1); t.centre = C; t.radius = R; t.x = rings(C, R);
        t.beta = {150.0*M_PI/180.0, M_PI};
        const int n = (int)t.x.size();
        for(int k = 0; k < 3; ++k)
        {
            t.M[k] = MatX::Zero(4*n, 6);
            for(int i = 0; i < n; ++i) for(int j = 0; j < 6; ++j) t.M[k].block<4,1>(4*i, j) = share(j)*(k == 0 ? m0*shape(t.x[i]) : k == 1 ? m1*shape(t.x[i]) : Eigen::Vector4d(0.0, 0.0, 0.0, m2*shape(t.x[i])(3)));
        }
        for(double w = 0.5; w < top; w += dw)
        {
            t.w.push_back(w);
            Eigen::MatrixXcd T(4*n, 8);
            for(int i = 0; i < n; ++i)
            {
                const Eigen::Vector4d s = shape(t.x[i]);
                for(int j = 0; j < 6; ++j) {T.block<4,1>(4*i, j) = share(j)*velocity(w)*s.cast<cplx>(); T(4*i + 3, j) = share(j)*pressure(w)*s(3);}
                for(int h = 0; h < 2; ++h)
                {
                    const double be = t.beta[h], w0 = wave_field::own_frequency(w, U*std::cos(be), depth, g), k = wave_field::wavenumber(w0, depth, g);
                    T.block<4,1>(4*i, 6 + h) = scattered(w, be)*std::polar(1.0, -k*(C(0)*std::cos(be) + C(1)*std::sin(be)))*s.cast<cplx>();
                }
            }
            t.T.push_back(T);
        }
        return t;
    }
};

static void test_time()
{
    std::cout<<"in time"<<std::endl;
    const known q;
    const hull_wave_table t = q.table();
    hull_waves h(t, nullptr);
    check(h.field_error() < 1e-9 && h.memory_error() < 0.01, fmt("the table: field %.1e, memory of %.1f s %.2f %%", h.field_error(), h.memory(), 100.0*h.memory_error()));
    // at frequencies between those of the table, six motions at once, each its own phase
    double e = 0.0, ep = 0.0, ea = 0.0;
    const Vec3 d(0.05, -0.08, 0.11);
    const Eigen::Vector4d s = q.shape(q.C + d);
    for(double w : {0.9, 2.1, 4.37})
    {
        hull_waves f(t, nullptr);
        const double dt = 2.0*M_PI/w/160.0;
        const int n = (int)(40.0/dt);
        double x = 0.0;
        for(int i = 0; i <= n; ++i)
        {
            Vec6 xi, v;
            cplx sum = 0.0;
            x = i*dt;
            const double r = x < 10.0 ? std::pow(std::sin(0.05*M_PI*x), 2) : 1.0, r1 = x < 10.0 ? 0.05*M_PI*std::sin(0.1*M_PI*x) : 0.0;
            for(int j = 0; j < 6; ++j)
            {
                const double a = 0.1*(1 + j);
                const cplx z = a*std::polar(1.0, w*x + 0.7*j);
                xi(j) = r*z.real(); v(j) = (I*w*z).real()*r + r1*z.real();
                sum += known::share(j)*z;
            }
            f.move(x, xi, v, Vec3::Zero());
            if(i < n - 320) continue;
            Vec3 u;
            double p;
            f.at(d, u, p);
            const double size = std::abs(sum*q.velocity(w))*s.head<3>().norm();
            e = std::max(e, (u - (sum*q.velocity(w)).real()*s.head<3>()).norm()/size);
            ep = std::max(ep, std::fabs(p - (sum*q.pressure(w)).real()*s(3))/std::abs(sum*q.pressure(w)*s(3)));
        }
        for(int j = 0; j < 6; ++j) ea = std::max(ea, std::abs(f.answer(j, w, d)(2)/(known::share(j)*q.velocity(w)*s(2)) - 1.0));
    }
    check(e < 0.01 && ep < 0.025 && ea < 0.01, fmt("six motions at 0.9, 2.1, 4.37 rad/s between the frequencies of the table: velocity within %.2f %%, pressure %.2f %%; as a frequency answer %.2f %%", 100.0*e, 100.0*ep, 100.0*ea));
    // a motion that is no wave, with steps of two sizes: against the integral with the known memory
    hull_waves f(t, nullptr);
    auto x = [](double a) {return std::exp(-std::pow((a - 6.0)/0.9, 2));};
    auto v = [&](double a) {return -2.0*(a - 6.0)/0.81*x(a);};
    double worst = 0.0, top = 0.0, now = 0.0;
    for(int i = 0; now < 16.0; ++i)
    {
        Vec6 xi = Vec6::Zero(), r = Vec6::Zero();
        xi(2) = x(now); r(2) = v(now);
        f.move(now, xi, r, Vec3::Zero());
        Vec3 u;
        double p, m = 0.0;
        f.at(d, u, p);
        if(i%40 == 0)
        {
            const double ds = 0.002;
            for(int k = 0; k*ds < now; ++k) m += (k ? 1.0 : 0.5)*ds*q.c*std::exp(-q.a*k*ds)*std::cos(q.b*k*ds)*v(now - k*ds);
            const double exact = known::share(2)*(q.m0*x(now) + q.m1*v(now) + m)*s(2);
            worst = std::max(worst, std::fabs(u(2) - exact));
            top = std::max(top, std::fabs(exact));
        }
        now += i%3 ? 0.01 : 0.017;
    }
    check(worst < 0.01*top, fmt("one push: within %.2f %% of the largest value", 100.0*worst/top));
    // steps longer than those of the memory: a speed that grows evenly is known between them
    {
        hull_waves l(t, nullptr);
        for(int i = 0; i <= 8; ++i) {const double b = 0.5*i; Vec6 xi = Vec6::Zero(), r = Vec6::Zero(); xi(2) = 0.5*b*b; r(2) = b; l.move(b, xi, r, Vec3::Zero());}
        Vec3 u;
        double p, m = 0.0;
        l.at(d, u, p);
        for(int k = 0; k < 4000; ++k) {const double x = 0.001*(k + 0.5); m += 0.001*q.c*std::exp(-q.a*x)*std::cos(q.b*x)*(4.0 - x);}
        const double exact = known::share(2)*(8.0*q.m0 + 4.0*q.m1 + m)*s(2);
        check(std::fabs(u(2) - exact) < 0.005*std::fabs(known::share(2)*m*s(2)), fmt("steps of 0.5 s: %.5f m/s, exact %.5f, by the memory %.5f", u(2), exact, known::share(2)*m*s(2)));
    }
    // far from the centre: kept
    Vec3 u1, u2;
    double p1, p2;
    f.at(Vec3(0.0, 0.0, 1.5*q.R), u1, p1);
    f.at(Vec3(0.0, 0.0, 9.0*q.R), u2, p2);
    check((u1 - u2).norm() < 1e-14 && p1 == p2, "beyond 1.5 radii: as at 1.5");
    // the field in space: no divergence, no rotation
    Mat3 G;
    for(int k = 0; k < 3; ++k) {f.at(d + 1e-4*Vec3::Unit(k), u1, p1); f.at(d - 1e-4*Vec3::Unit(k), u2, p2); G.col(k) = (u1 - u2)/2e-4;}
    check(std::fabs(G.trace()) < 1e-8 && (G - G.transpose()).norm() < 1e-8, "the field: free of divergence and rotation");
}

static void test_waves()
{
    std::cout<<"scattered waves"<<std::endl;
    const known q;
    for(double depth : {-1.0, 1.2})
    {
        // the ship's x axis 25 deg off that of the waves
        const double turn = 25.0*M_PI/180.0;
        auto w = std::make_shared<wave_field>(depth);
        struct one {double a, w, b, ph;};
        const std::vector<one> c = {{0.05, 2.35, M_PI, 0.3}, {0.03, 3.1, 162.0*M_PI/180.0, -1.0}, {0.02, 1.9, 150.0*M_PI/180.0, 2.0}};
        for(const one &x : c) w->add_component(x.a, x.w, x.b + turn, x.ph);
        const hull_wave_table t = q.table(depth);
        hull_waves h(t, w, turn);
        double e = 0.0, size = 0.0;
        const Vec3 d(0.02, 0.05, -0.04);
        const Eigen::Vector4d s = q.shape(q.C + d);
        for(int i = 0; i < 50; ++i)
        {
            const double x = 0.3*i;
            const Vec3 at(1.0 + 0.4*i, -0.3*i, -0.5);
            h.move(x, Vec6::Zero(), Vec6::Zero(), at);
            Vec3 u;
            double p, sum = 0.0;
            h.at(d, u, p);
            for(const one &y : c)
            {
                const double k = wave_field::wavenumber(y.w, depth, q.g), we = y.w - k*q.U*std::cos(y.b);
                sum += y.a*(q.scattered(we, y.b)*std::polar(1.0, y.w*x - k*(at(0)*std::cos(y.b + turn) + at(1)*std::sin(y.b + turn)) + y.ph)).real();
            }
            e = std::max({e, (u - sum*s.head<3>()).norm(), std::fabs(p - sum*s(3))});
            size = std::max(size, std::fabs(sum));
        }
        check(e < 0.005*size && h.beyond() == 0.0, fmt(depth > 0.0 ? "1.2 m deep: within %.2f %%" : "three waves, from ahead, from a heading between two and from one of the table, a ship on another course: within %.2f %%", 100.0*e/size));
    }
    auto w = std::make_shared<wave_field>(-1.0);
    w->add_component(0.03, 2.0, M_PI);
    w->add_component(0.01, 8.0, M_PI);
    w->add_component(0.02, 0.2, M_PI);
    const hull_waves h(q.table(), w);
    check(std::fabs(h.beyond() - 1.0/14.0) < 1e-12, fmt("%.3f of the energy beyond the last frequency: told", h.beyond()));
    // longer and shorter waves than the table has, and the rise of the waves at the start
    for(double w0 : {0.25, 6.5})
    {
        auto f = std::make_shared<wave_field>(-1.0);
        f->add_component(0.03, w0, M_PI, 0.4);
        f->set_ramp(8.0);
        const hull_wave_table t = q.table();
        hull_waves x(t, f);
        const double k = w0*w0/q.g, we = w0 + k*q.U;
        const cplx z = we < 0.5 ? we/0.5*q.scattered(0.5, M_PI) : q.scattered(t.w.back(), M_PI);
        double e1 = 0.0;
        for(double a : {0.0, 2.0, 5.0, 20.0})
        {
            x.move(a, Vec6::Zero(), Vec6::Zero(), Vec3(0.7, 0.0, 0.0));
            Vec3 u;
            double r = a < 8.0 ? 0.5*(1.0 - std::cos(M_PI*a/8.0)) : 1.0, pr;
            x.at(Vec3::Zero(), u, pr);
            e1 = std::max(e1, (u - 0.03*r*(z*std::polar(1.0, w0*a + k*0.7 + 0.4)).real()*q.shape(q.C).head<3>()).norm());
        }
        check((we < 0.5 || we > t.w.back()) && e1 < 1e-12, fmt("a wave met at %.3f rad/s, outside of the table, rising in 8 s: %.1e", we, e1));
    }
    auto b = std::make_shared<wave_field>(-1.0);
    b->add_component(0.03, 2.0, 2.0);
    check(throws([&] {hull_waves x(q.table(), b);}, "heading"), "a heading that is not there: an error");
    auto f = std::make_shared<wave_field>(-1.0);
    f->add_component(0.03, 9.0, 0.0);
    check(throws([&] {hull_waves x(q.table(), f);}, "overtakes"), "a wave that the ship overtakes: an error");
}

static void test_file()
{
    std::cout<<"file and restart"<<std::endl;
    const known q;
    const hull_wave_table t = q.table(4.0);
    const char *name = "coral_hull_waves_test.txt";
    t.write(name);
    const hull_wave_table r = hull_wave_table::read(name);
    double e = (r.centre - t.centre).norm() + (r.ref - t.ref).norm() + std::fabs(r.depth - 4.0) + std::fabs(r.speed - t.speed) + std::fabs(r.radius - t.radius) + std::fabs(r.beta[0] - t.beta[0]);
    for(size_t i = 0; i < t.x.size(); ++i) e = std::max(e, (r.x[i] - t.x[i]).norm());
    for(int k = 0; k < 3; ++k) e = std::max(e, (r.M[k] - t.M[k]).cwiseAbs().maxCoeff());
    for(size_t i = 0; i < t.w.size(); ++i) e = std::max({e, std::fabs(r.w[i] - t.w[i]), (r.T[i] - t.T[i]).cwiseAbs().maxCoeff()});
    check(r.w.size() == t.w.size() && e < 1e-8, fmt("written and read: %.1e", e));
    std::string all;
    {
        FILE *f = std::fopen(name, "r");
        char l[4096];
        while(std::fgets(l, sizeof(l), f)) all += l;
        std::fclose(f);
    }
    auto with = [&](const std::string &s) {FILE *f = std::fopen(name, "w"); std::fputs(s.c_str(), f); std::fclose(f); return throws([&] {hull_wave_table::read(name);}, name);};
    check(with(all.substr(0, all.size()/2)) && with(all + "1\n") && with("something else\n"), "half a file, one with more, another file: errors");
    std::remove(name);
    check(throws([&] {hull_wave_table::read(name);}, "cannot read"), "no file: an error");
    // a restart
    auto w = std::make_shared<wave_field>(4.0);
    w->add_component(0.05, 2.35, M_PI, 0.3);
    hull_waves a(t, w), b(t, w);
    auto go = [&](hull_waves &h, int i0, int i1)
    {
        for(int i = i0; i < i1; ++i) {const double x = 0.01*i; Vec6 xi = Vec6::Zero(), v = Vec6::Zero(); xi(4) = 0.1*std::sin(2.0*x); v(4) = 0.2*std::cos(2.0*x); h.move(x, xi, v, Vec3(x, 0.0, 0.0));}
    };
    go(a, 0, 900);
    std::vector<double> v = {7.0};
    a.save(v);
    size_t k = 1;
    const bool ok = b.load(v, k) && k == v.size();
    Vec3 u1, u2;
    double p1, p2;
    a.at(Vec3::Zero(), u1, p1); b.at(Vec3::Zero(), u2, p2);
    const bool same = (u1 - u2).norm() == 0.0 && p1 == p2;
    go(a, 900, 1500); go(b, 900, 1500);
    a.at(Vec3::Zero(), u1, p1); b.at(Vec3::Zero(), u2, p2);
    check(ok && same && (u1 - u2).norm() < 1e-13 && std::fabs(p1 - p2) < 1e-13 && u1.norm() > 1e-3, fmt("after a restart: as without it (%.1e)", (u1 - u2).norm()));
}

// ------------------------------------------------- the table of the Rankine solver, at the hull itself
static void test_hull()
{
    std::cout<<"Wigley hull at Fn 0.2, waves 30 deg off the bow"<<std::endl;
    const double L = 3.0, g = 9.81, U = 0.2*std::sqrt(g*L);
    panel_mesh m;
    m.append(panel_mesh::wigley(L, 0.3, 0.1875, 48, 10, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const int n = (int)m.p.size();
    const Vec3 W0(-U, 0.0, 0.0);
    for(double depth : {-1.0, 0.6})
    {
        rankine_options o;
        o.ref = Vec3(0.1, 0.0, -0.05);
        o.depth = depth; o.near_field = false; o.verbose = false; o.fs_per_wave = 8; o.solver = 0;
        // on every panel, and at three distances from some of them
        for(const panel &q : m.p) o.probes.push_back(q.c + 1e-5*q.size*q.n);
        const double off[3] = {0.4, 0.7, 1.0};
        struct patch {Vec3 c; std::vector<int> k; int first;};
        std::vector<patch> ps;
        for(double x : {-0.8, 0.0, 0.8})
        {
            patch a{Vec3(x, 0.15, -0.1), {}, (int)o.probes.size()};
            for(int i = 0; i < n; ++i) if((m.p[i].c - a.c).norm() < 0.2 && m.p[i].c(1) > 0.0 && m.p[i].c(2) > -0.15 && m.p[i].c(2) < -0.03) a.k.push_back(i);
            for(int i : a.k) for(double d : off) o.probes.push_back(m.p[i].c + d*m.p[i].size*m.p[i].n);
            ps.push_back(a);
        }
        rankine_seakeeping s(m, o);
        seakeeping_options so;
        so.U = U; so.beta = 150.0*M_PI/180.0; so.cog = o.ref; so.free = {};
        so.mass = o.rho*m.hydrostatics(0).volume;
        so.inertia = 0.06*L*L*so.mass*Mat3::Identity();
        so.w0 = {3.6, 4.4};
        const std::vector<seakeeping_result> r = s.solve(so);
        // the incident wave, exp(i w t)
        const double w = r[0].we, k = r[0].k0, b = so.beta, D = depth > 0.0 ? depth : 50.0;
        auto incident = [&](const Vec3 &x, Eigen::Vector3cd &u, cplx &p)
        {
            const double f = std::cosh(k*(x(2) + D))/std::cosh(k*D), fz = k*std::sinh(k*(x(2) + D))/std::cosh(k*D);
            const cplx e = std::polar(1.0, -k*(x(0)*std::cos(b) + x(1)*std::sin(b))), ph = I*g/r[0].w0*e;
            u = Eigen::Vector3cd(-I*k*std::cos(b)*f*ph, -I*k*std::sin(b)*f*ph, fz*ph);
            p = g*f*e;
        };
        auto moved = [&](int j, const Vec3 &x, Vec3 &d, Vec3 &a) {a = j < 3 ? Vec3(Vec3::Zero()) : Vec3(Vec3::Unit(j - 3)); d = j < 3 ? Vec3(Vec3::Unit(j)) : Vec3(a.cross(x - o.ref));};
        // no water through the hull that moves: n . u = n . (velocity of the hull) + n . (turn x W0), also for the limit of high frequency; from the three distances to the hull
        double e[6] = {}, size[6] = {}, l1 = 0.0, l0[6] = {}, sm[6] = {}, eD = 0.0, sD = 0.0;
        int np = 0;
        for(const patch &a : ps)
        {
            const hull_wave_table t = own_waves(s, o, {r}, {b}, U, a.c, 0.25);
            for(size_t i = 0; i < a.k.size(); ++i)
            {
                const panel &q = m.p[a.k[i]];
                auto at_hull = [&](auto f)
                {
                    cplx v[3];
                    for(int l = 0; l < 3; ++l)
                    {
                        const Vec3 x = q.c + off[l]*q.size*q.n;
                        size_t h = 0;
                        while(h < t.x.size() && (t.x[h] - x).norm() > 1e-9) ++h;
                        if(h == t.x.size()) throw std::runtime_error("a point that is not in the table");
                        v[l] = f((int)h, x);
                    }
                    cplx y = 0.0;
                    for(int l = 0; l < 3; ++l) {double c = 1.0; for(int h = 0; h < 3; ++h) if(h != l) c *= -off[h]/(off[l] - off[h]); y += c*v[l];}
                    return y;
                };
                for(int j = 0; j < 6; ++j)
                {
                    Vec3 d, c;
                    moved(j, q.c, d, c);
                    const double v = q.n.dot(d), c0 = q.n.dot(c.cross(W0));
                    const cplx got = at_hull([&](int h, const Vec3&) {return q.n.cast<cplx>().dot(t.T[0].block<3,1>(4*h, j));});
                    e[j] += std::norm(got - I*w*v - c0); size[j] += w*w*d.squaredNorm() + c.cross(W0).squaredNorm();
                    l1 = std::max(l1, std::abs(at_hull([&](int h, const Vec3&) {return cplx(q.n.dot(t.M[1].block<3,1>(4*h, j)));}) - v)/d.norm());
                    // the part with the displacement: over the change of the steady flow with the place and the turn
                    Mat3 G;
                    const Vec3 x = q.c + 0.4*q.size*q.n, W = U*s.steady_velocity(x);
                    for(int l = 0; l < 3; ++l) G.col(l) = U*(s.steady_velocity(x + 0.003*Vec3::Unit(l)) - s.steady_velocity(x - 0.003*Vec3::Unit(l)))/0.006;
                    l0[j] += std::norm(at_hull([&](int h, const Vec3&) {return cplx(q.n.dot(t.M[0].block<3,1>(4*h, j)));}) - c0);
                    sm[j] += std::pow(G.norm()*d.norm(), 2) + c.cross(W).squaredNorm();
                }
                eD += std::norm(at_hull([&](int h, const Vec3 &x) {Eigen::Vector3cd u; cplx p; incident(x, u, p); sD += u.squaredNorm()/3.0; return q.n.cast<cplx>().dot(u + t.T[0].block<3,1>(4*h, 6));}));
                ++np;
            }
        }
        double wr = 0.0, wm = 0.0;
        std::string where, part;
        for(int j = 0; j < 6; ++j)
        {
            wr = std::max(wr, std::sqrt(e[j]/size[j])); where += fmt(" %.1f", 100.0*std::sqrt(e[j]/size[j]));
            wm = std::max(wm, std::sqrt(l0[j]/sm[j])); part += fmt(" %.0f", 100.0*std::sqrt(l0[j]/sm[j]));
        }
        check(wr < 0.03 && std::sqrt(eD/sD) < 0.03, fmt("water through the hull at %.0f panels: by the motions %.1f %% of their speed, by the scattered and the incident wave %.1f %%;", np, 100.0*wr, 100.0*std::sqrt(eD/sD)) + where);
        check(l1 < 0.05 && wm < 0.2, fmt("the limit of high frequency: with the velocity %.1f %%, with the displacement %.0f %% of the change of the steady flow at the hull;", 100.0*l1, 100.0*wm) + part);
        // forces from the pressures on the hull: the steady pressure that changes with the place, W . (d . grad) W, is the solver's restoring; its Froude-Krylov part is that of the stream alone
        const double R = 2.0*L, h = 0.02*R;
        const hull_wave_table t = own_waves(s, o, {r}, {b}, U, Vec3::Zero(), R);
        Eigen::MatrixXcd F = Eigen::MatrixXcd::Zero(6, 7);
        MatX E[3];
        for(MatX &x : E) x = MatX::Zero(6, 6);
        for(int i = 0; i < n; ++i)
        {
            const panel &q = m.p[i];
            const Vec3 W = U*s.steady_velocity(t.x[i]);
            Mat3 G;
            for(int a = 0; a < 3; ++a) G.col(a) = U*(s.steady_velocity(t.x[i] + h*Vec3::Unit(a)) - s.steady_velocity(t.x[i] - h*Vec3::Unit(a)))/(2.0*h);
            Vec6 N;
            N << q.n, (q.c - o.ref).cross(q.n);
            Vec3 d, a;
            Eigen::Vector3cd u;
            cplx p;
            for(int j = 0; j < 6; ++j) {moved(j, t.x[i], d, a); F.col(j) += -o.rho*q.area*(t.T[0](4*i + 3, j) + W.dot(G*d))*N.cast<cplx>(); for(int l = 0; l < 3; ++l) E[l].col(j) += -o.rho*q.area*(t.M[l](4*i + 3, j) + (l ? 0.0 : W.dot(G*d)))*N;}
            incident(q.c, u, p);
            F.col(6) += -o.rho*q.area*(t.T[0](4*i + 3, 6) + p + (W - W0).cast<cplx>().dot(u))*N.cast<cplx>();
        }
        double wa = 0.0, wx = 0.0;
        for(int j = 1; j < 6; ++j)
        {
            for(int i = 1; i < 6; ++i) wa = std::max(wa, std::abs(F(i, j) - w*w*r[0].A(i, j) + I*w*r[0].B(i, j))/std::sqrt(std::abs(w*w*r[0].A(i, i) - I*w*r[0].B(i, i))*std::abs(w*w*r[0].A(j, j) - I*w*r[0].B(j, j))));
            wx = std::max(wx, std::abs(F(j, 6)/std::conj(r[0].X(j)) - 1.0));
        }
        check(wa < 1e-3 && wx < 1e-3, fmt("forces from these pressures against those of the solver: by the motions within %.1e, by the waves %.1e", wa, wx));
        const rankine_seakeeping::infinite_limit q = s.infinite_frequency(U);
        const double ea = (E[2] + q.A).norm()/q.A.norm(), eb = (E[1] + q.B).norm()/q.B.norm(), ec = (E[0] + q.C).norm()/q.C.norm();
        check(std::max({ea, eb, ec}) < 1e-3, fmt("in the limit of high frequency against its added mass %.1e, damping %.1e and restoring %.1e", ea, eb, ec));
    }
}

static void test_points()
{
    std::cout<<"the points around the place"<<std::endl;
    const double L = 3.0, g = 9.81, U = 0.2*std::sqrt(g*L);
    panel_mesh m;
    m.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const Vec3 c(-1.56, 0.03, -0.12);
    const std::vector<Vec3> x = own_wave_points(m, c, 0.08);
    // behind the stern all; amidships none
    const std::vector<Vec3> in = own_wave_points(m, Vec3(-1.45, 0.0, -0.12), 0.08);
    bool wet = true;
    for(const Vec3 &q : in) if(std::fabs(q(0)) < 1.5) {const double xi = 2.0*q(0)/L, z = q(2)/0.1875; wet = wet && std::fabs(q(1)) >= 0.97*0.15*(1.0 - xi*xi)*(1.0 + 0.2*xi*xi)*std::max(0.0, 1.0 - z*z);}
    check(x.size() == 150 && in.size() < 75 && in.size() > 30 && wet, fmt("75 points and their images behind the stern (%.0f); around the stern %.0f, those in the hull left out", (double)x.size(), (double)in.size()));
    check(throws([&] {own_wave_points(m, Vec3(0.0, 0.0, -0.09), 0.02);}, "inside") && throws([&] {own_wave_points(m, c, 0.13);}, "surface"), "a place inside the hull, one that reaches the surface: errors");
    // by the input line, two headings on both sides of the bow; the same by the functions
    rankine_options o;
    o.near_field = false; o.verbose = false; o.fs_per_wave = 8; o.solver = 0;
    o.probes = x;
    rankine_seakeeping s(m, o);
    seakeeping_options so;
    so.U = U; so.mass = 1000.0*m.hydrostatics(0).volume; so.inertia = 0.0625*L*L*so.mass*Mat3::Identity(); so.free = {2, 4};
    const std::vector<double> b = {150.0*M_PI/180.0, 210.0*M_PI/180.0}, we = {4.0, 6.0};
    std::vector<std::vector<double>> w0(2);
    for(int j = 0; j < 2; ++j) for(double w : we) w0[j].push_back(wave_field::own_frequency(w, U*std::cos(b[j]), -1.0, g));
    const auto r = s.solve_headings(so, b, w0);
    const hull_wave_table t = own_waves(s, o, r, b, U, c, 0.08);
    Eigen::MatrixXcd mir = r[0][1].probe;
    mirror_probes(x, mir);
    check((mir.col(6) - r[1][1].probe.col(6)).norm() < 1e-8*mir.col(6).norm() && (mir.col(6) - r[0][1].probe.col(6)).norm() > 0.01*mir.col(6).norm(), "the mirrored heading from the first one: as solved by itself");
    m.write_vtk("coral_hull_waves_test.vtk");
    std::remove("coral_hull_waves_test.vtk");
    // waves from ahead: what was not solved makes no waves, in the limit neither
    {
        so.beta = M_PI;
        so.w0 = {3.0, 4.0};
        const hull_wave_table a = own_waves(s, o, {s.solve(so)}, {M_PI}, U, c, 0.08);
        double odd = 0.0, even = 1e300;
        for(int j = 0; j < 6; ++j) {const double z = a.M[1].col(j).norm() + a.M[0].col(j).norm() + a.T[0].col(j).norm(); if(j%2) odd = std::max(odd, z); else even = std::min(even, z);}
        check(odd == 0.0 && even > 0.0, "waves from ahead: sway, roll and yaw are not in the table");
    }
    std::ostringstream msg;
    coral_case cs;
    cs.msg_out = &msg; cs.m.msg = &msg;
    char l[700];
    std::snprintf(l, sizeof(l), "rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nseakeeping w panel wigley 3 0.3 0.1875 30 6 a2 0.2 speeds %.17g headings 150 210 encounter 4 6 2 gyration 0.75 0.75 0.75 free 3 5 method rankine fs_per_wave 8 fs_points %d solver dense "
                  "save coral_hw.dat database coral_hw.db hull_waves coral_hw.txt -1.56 0.03 -0.12 0.08\n", U, o.fs_points);
    std::string why;
    try {cs.read_string(l, ".");} catch(const std::exception &e) {why = e.what();}
    if(!why.empty()) {check(false, "the line: " + why); return;}
    const hull_wave_table f = hull_wave_table::read("coral_hw.txt");
    double e = 0.0;
    for(int q = 0; q < 2; ++q) e = std::max(e, (f.T[q] - t.T[q]).norm()/t.T[q].norm());
    check(f.x.size() == t.x.size() && e < 1e-7 && f.beta.size() == 2, fmt("written by 'seakeeping ... hull_waves': %.1e", e));
    for(const char *q : {"coral_hw.dat", "coral_hw.db", "coral_hw.txt"}) std::remove(q);
}

// ------------------------------------------------- at the propeller
static void test_propeller()
{
    std::cout<<"at the propeller"<<std::endl;
    prop_geometry pg;
    std::string msg_;
    if(!pg.read(geo, msg_)) throw std::runtime_error(msg_);
    const double R = pg.tip_radius(), U = 1.9, n = 12.0, g = 9.81;
    // a ship on the course psi; her propeller, the table's place, 1.5 m behind her reference point
    const Vec3 C(-4.0, 0.0, -0.5), ref(-2.5, 0.0, -0.4);
    const double psi = 35.0*M_PI/180.0;
    // water that goes with the ship when she surges, sways, heaves; waves that cancel the incident ones
    hull_wave_table t;
    t.speed = U; t.ref = ref; t.centre = C; t.radius = R; t.x = rings(C, R); t.beta = {M_PI};
    const int N = (int)t.x.size();
    for(int k = 0; k < 3; ++k) t.M[k] = MatX::Zero(4*N, 6);
    for(int i = 0; i < N; ++i) for(int j = 0; j < 3; ++j) t.M[1](4*i + j, j) = 1.0;
    for(double w = 1.0; w < 12.0; w += 0.25)
    {
        t.w.push_back(w);
        Eigen::MatrixXcd T = I*w*t.M[1].cast<cplx>();
        T.conservativeResize(4*N, 7);
        const double w0 = wave_field::own_frequency(w, -U, -1.0, g), k = w0*w0/g;
        for(int i = 0; i < N; ++i)
        {
            const cplx z = std::exp(k*t.x[i](2))*std::polar(1.0, k*t.x[i](0));
            T.block<4,1>(4*i, 6) = -z*Eigen::Vector4cd(-w0, 0.0, I*w0, g);
        }
        t.T.push_back(T);
    }
    t.write("coral_hull_waves_prop.txt");
    std::ostringstream msg;
    const Vec3 ahead(std::cos(psi), std::sin(psi), 0.0), hub = Vec3(3.0, 2.0, 0.0) + Vec3(0.0, 0.0, C(2)), cog = hub + 1.1*ahead + Vec3(0.0, 0.0, 0.2);
    auto text = [&](const std::string &words, double speed, const char *more="")
    {
        char l[1500];
        std::snprintf(l, sizeof(l), "gravity 0 0 -9.81\nrho 1000\ntime dt %.17g end 1\n%sbody ship mass 1 inertia 1 1 1 cog %.17g %.17g %.17g\npropeller P body ship file %s hub %.17g %.17g %.17g downstream %.17g %.17g 0 "
                      "rps 12 speed %.17g steps 48 panels 8 6 4 wake_length 2 4 %s\n", 1.0/576.0, more, cog(0), cog(1), cog(2), geo, hub(0), hub(1), hub(2), -ahead(0), -ahead(1), speed, words.c_str());
        return std::string(l);
    };
    struct run {std::vector<double> T; prop_load *p = nullptr; coral_case c; double size = 0.0, mean = 0.0;};
    auto go = [&](run &r, const std::string &words, const char *more, double heave, double pitch, int from=0, const std::vector<double> *state=nullptr)
    {
        r.c.msg_out = &msg; r.c.m.msg = &msg;
        r.c.read_string(text(words, U, more), ".");
        for(const auto &x : r.c.m.load_list) if(auto *q = dynamic_cast<prop_load*>(x.get())) r.p = q;
        rigid_body &b = r.c.m.bodies[0];
        const Vec3 x0 = b.x, side(-ahead(1), ahead(0), 0.0);
        auto pose = [&](double time)
        {
            // after the first revolution, in which the waves come up
            const double w = 5.0, s = std::max(0.0, time - 1.0/12.0), on = time > 1.0/12.0 ? 1.0 : 0.0;
            // pitch about the hub: it stays where it is
            const Vec3 arm = x0 - hub, dir = Vec3(0.3*ahead + 0.5*side + Vec3::UnitZ());
            const Mat3 Q = exp_so3(pitch*std::sin(w*s)*side);
            b.R = Q;
            b.w = on*pitch*w*std::cos(w*s)*side;
            b.x = hub + Q*arm + heave*(1.0 - std::cos(w*s))*dir;
            b.v = heave*w*std::sin(w*s)*dir + b.w.cross(Q*arm);
        };
        pose(from/576.0);
        if(!state) r.p->initialize(r.c.m, 0.0);
        else {size_t k = 0; if(!r.p->load_state(*state, k) || k != state->size()) throw std::runtime_error("state");}
        for(int i = from; i < 144; ++i)
        {
            pose((i + 1)/576.0);
            r.p->commit(r.c.m, (i + 1)/576.0, 1.0/576.0);
            r.T.push_back(r.p->flow().KT());
        }
    };
    auto apart = [](const run &a, const run &b) {double d = 0.0; const size_t k = a.T.size() - b.T.size(); for(size_t i = 0; i < b.T.size(); ++i) d = std::max(d, std::fabs(a.T[i + k]/b.T[i] - 1.0)); return d;};
    char sea[200];
    std::snprintf(sea, sizeof(sea), "waves regular H 0.08 T 1.3 direction %.17g\n", 35.0 + 180.0);
    // the slipstream follows the speed of the ship, not that of the waves: left out here
    const std::string own = "in_waves follow 0 hull_waves coral_hull_waves_prop.txt";
    run still, with, without, moved, alone, both;
    go(still, "in_waves follow 0", "", 0.0, 0.0);
    go(without, "in_waves follow 0", sea, 0.0, 0.0);
    go(with, own, sea, 0.0, 0.0);
    double st = 0.0, sw = 0.0;
    for(double z : {-0.05, 0.0, 0.05}) {const Vec3 X(0.02, 0.03, z); st = std::max(st, std::fabs(with.p->static_pressure(X) - still.p->static_pressure(X))); sw = std::max(sw, std::fabs(without.p->static_pressure(X) - still.p->static_pressure(X)));}
    check(st < 0.01*sw && sw > 0.01, fmt("the static pressure too: %.1e of that of the incident wave left", st/sw));
    check(apart(still, with) < 2e-4 && apart(still, without) > 0.02, fmt("a scattered wave that cancels the incident one: thrust within %.1e of that in still water, without it %.1f %% off", apart(still, with), 100.0*apart(still, without)));
    go(moved, "in_waves follow 0", "", 0.02, 0.0);
    go(alone, own, "", 0.02, 0.0);
    check(apart(still, alone) < 1e-10 && apart(still, moved) > 0.01, fmt("water that goes with a ship that surges, sways and heaves: thrust within %.1e of that at rest, without it %.1f %% off", apart(still, alone), 100.0*apart(still, moved)));
    std::vector<double> v;
    alone.p->channel_values(alone.c.m, 0.25, v);
    // pitch about the hub: the reference point ahead of it goes up and down, and with it the water
    run nod, free;
    go(nod, own, "", 0.0, 0.03);
    go(free, "in_waves follow 0", "", 0.0, 0.03);
    {
        // at the end: the water of the table, pitch * w * cos * the distance, upwards; the difference of the water at a point of the blades
        const Vec3 X(0.01, 0.03, 0.04);
        const Vec3 d = nod.p->turned(nod.p->flow().water(X)) - free.p->turned(free.p->flow().water(X));
        const double a = 5.0*(0.25 - 1.0/12.0);
        const Vec3 side(-ahead(1), ahead(0), 0.0), want = 0.03*5.0*std::cos(a)*side.cross(exp_so3(0.03*std::sin(a)*side)*Vec3((ref - C)(0)*ahead + (ref - C)(2)*Vec3::UnitZ()));
        check((d - want).norm() < 1e-3*want.norm(), fmt("pitch about the hub: the water of the reference point, %.5f m/s, expected %.5f, apart %.1e", d(2), want(2), (d - want).norm()));
    }
    // restart, with a memory in the water
    run a, b;
    for(size_t k = 0; k < t.w.size(); ++k) {const cplx y = 3.0 + I*t.w[k]; for(int i = 0; i < N; ++i) for(int j = 0; j < 3; ++j) t.T[k](4*i + j, j) += I*t.w[k]*2.0*y/(y*y + 4.0);}
    t.write("coral_hull_waves_prop2.txt");
    const std::string slow = "in_waves follow 0 hull_waves coral_hull_waves_prop2.txt";
    go(a, slow, sea, 0.02, 0.02);
    {
        run h;
        h.c.msg_out = &msg;
        std::vector<double> state;
        // the same run, its state after 70 steps
        h.c.m.msg = &msg;
        h.c.read_string(text(slow, U, sea), ".");
        for(const auto &y : h.c.m.load_list) if(auto *q = dynamic_cast<prop_load*>(y.get())) h.p = q;
        rigid_body &bd = h.c.m.bodies[0];
        const Vec3 x0 = bd.x, side(-ahead(1), ahead(0), 0.0), arm = x0 - hub, dir = Vec3(0.3*ahead + 0.5*side + Vec3::UnitZ());
        auto pose = [&](double time) {const double s = std::max(0.0, time - 1.0/12.0), on = time > 1.0/12.0 ? 1.0 : 0.0; const Mat3 Q = exp_so3(0.02*std::sin(5.0*s)*side); bd.R = Q; bd.w = on*0.02*5.0*std::cos(5.0*s)*side; bd.x = hub + Q*arm + 0.02*(1.0 - std::cos(5.0*s))*dir; bd.v = 0.02*5.0*std::sin(5.0*s)*dir + bd.w.cross(Q*arm);};
        pose(0.0);
        h.p->initialize(h.c.m, 0.0);
        for(int i = 0; i < 70; ++i) {pose((i + 1)/576.0); h.p->commit(h.c.m, (i + 1)/576.0, 1.0/576.0);}
        h.p->save_state(state);
        go(b, slow, sea, 0.02, 0.02, 70, &state);
    }
    check(apart(a, b) < 1e-9, fmt("after a restart: as without it (%.1e)", apart(a, b)));
    // input
    auto read = [&](const std::string &s) {coral_case c; c.msg_out = &msg; c.m.msg = &msg; c.read_string(s, ".");};
    auto bad = [&](double speed, double z, double r, const std::string &words, const char *word)
    {
        hull_wave_table q = t;
        q.centre(2) = z; q.radius = r;
        q.write("coral_hull_waves_prop2.txt");
        const bool ok = throws([&] {read(text(words, speed));}, word);
        return ok;
    };
    const std::string two = "in_waves hull_waves coral_hull_waves_prop2.txt";
    check(bad(1.5, C(2), R, two, "speed") && bad(U, C(2) - 0.5*R, R, two, "below the surface") && bad(U, C(2), 3.0*R, two, "radius") && bad(U, C(2), R, two + " hull_length 4", "hull_length")
          && throws([&] {read(text("hull_waves coral_hull_waves_prop.txt", U));}, "in_waves") && throws([&] {read(text("in_waves hull_waves not_there.txt", U));}, "cannot read") && throws([&] {read(text(own, U, "waves depth 3\nwaves regular H 0.05 T 1.3 direction 215\n"));}),
          "another speed, depth, size, both ways at once, without in_waves, no file, waves of another depth: errors");
    std::remove("coral_hull_waves_prop.txt");
    std::remove("coral_hull_waves_prop2.txt");
    // the coefficients with the diameter, not with the outermost section
    std::vector<std::string> names;
    still.p->channel_names(names);
    still.p->channel_values(still.c.m, 0.25, v);
    const double D = pg.D;
    check(std::fabs(D/(2.0*R) - 1.0) > 1e-4 && std::fabs(v[2]*1000.0*n*n*D*D*D*D/v[0] - 1.0) < 1e-12 && std::fabs(v[3]*1000.0*n*n*std::pow(D, 5)/v[1] - 1.0) < 1e-12 && std::fabs(v[4]*n*D/U - 1.0) < 1e-6,
          fmt("KT, KQ and J with the diameter %.5f m; the last section is at %.4f of it", D, 2.0*R/D));
}

int main(int argc, char **argv)
{
    if(threads() < 2) set_threads(4);
    const std::vector<std::pair<std::string, void(*)()>> all = {{"time", test_time}, {"waves", test_waves}, {"file", test_file}, {"hull", test_hull}, {"points", test_points}, {"propeller", test_propeller}};
    // names of parts, or all of them
    for(const auto &t : all)
    {
        bool run = argc < 2;
        for(int i = 1; i < argc; ++i) run = run || t.first == argv[i];
        try {if(run) t.second();} catch(const std::exception &e) {check(false, t.first + ": " + e.what());}
    }
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
