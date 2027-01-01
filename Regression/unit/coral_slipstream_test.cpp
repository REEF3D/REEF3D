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
// REEF3D::CORAL unit test of a foil in the slipstream of a propeller (coral/io/coral_slipstream, coral/aero/coral_stream_edge, the openings in coral/aero/coral_lifting
// and coral/prop/coral_prop_load). The edge of a round stream: the conditions on both sides of it, nothing through a wall, a wide stream, a thin one, a small wing in
// a free jet (Glauert, Prandtl), a lifting system with it against the same solved here. The stream: its contraction against the flux of water by other points and
// against the momentum theory, the swirl; the mean over a blade passage; the sources of the thickness against the volume of the section, the force on them; the
// velocities at the propeller, its thrust in them. Left- against right-handed, another heading, one way, without the line, restart, errors of the input.
// Behind a ship: the force on the hull against that of the hull's sources on the vortices of the foil, integrated here; slower water; the limit of a hull that is far away. The
// force at the blade rate: a section against Sears, Theodorsen and Wagner, its points as a source of sound against dipoles under a free surface.
// Author: Ahmet Soydan
#include"coral/aero/coral_gust_lift.h"
#include"coral/aero/coral_lifting.h"
#include"coral/aero/coral_stream_edge.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_hull_propeller.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_slipstream.h"
#include"coral/prop/coral_prop_effective.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<memory>
#include<sstream>
#include<stdexcept>
#include<string>
#include<vector>

using namespace coral;

static int nfail = 0;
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
    try {f();} catch(const std::exception &e) {return word.empty() || std::string(e.what()).find(word) != std::string::npos;}
    return false;
}

// ---- the edge of a round stream along x, a wing along z across it

struct wing
{
    std::vector<double> z, m;                               // ends of the elements, control points (none: the middle)
    double U = 1.0, V = 1.0, Rc = 1.0, zc = 0.0, c = 0.1;
    int n = 20, na = 24, nx = 24;
    bool wall = false;                                      // at z = 0
    std::vector<stream_edge::horseshoe> h;
    std::vector<double> u;
    wing(double U_, double V_, double Rc_, double zc_, double c_, double z0, double z1, int n_, int na_, int nx_, bool wall_) : U(U_), V(V_), Rc(Rc_), zc(zc_), c(c_), n(n_), na(na_), nx(nx_), wall(wall_)
    {
        for(int i = 0; i <= n; ++i) z.push_back(wall ? z1*std::sin(0.5*M_PI*i/n) : z0 + (z1 - z0)*0.5*(1.0 - std::cos(M_PI*i/n)));
        for(double e : {zc - Rc, zc + Rc})                  // an end at the edge
            if(e > z0 && e < z1) {int k = 1; for(int i = 1; i < n; ++i) if(std::fabs(z[i] - e) < std::fabs(z[k] - e)) k = i; z[k] = e;}
        for(int i = 0; i < n; ++i)
        {
            h.push_back({Vec3(0, 0, z[i+1]), Vec3(0, 0, z[i]), Vec3::UnitX(), Vec3::UnitX()});
            u.push_back(std::fabs(0.5*(z[i] + z[i+1]) - zc) < Rc ? U : V);
        }
    }
    stream_edge edge() const
    {
        stream_edge::shape s;
        s.start = Vec3(-6.0*std::max(Rc, c), 0.0, zc);
        s.radius = Rc;
        s.at = -s.start.x();
        s.length = s.at + 15.0*std::max(Rc, c);
        s.scale = c;
        s.mirror = wall ? 1.0 : 0.0;
        return stream_edge(s, (U*U - V*V)/(U*U + V*V), na, nx);
    }
    Vec3 own(const Vec3 &p, int j) const
    {
        Vec3 v = horseshoe_velocity(p, h[j].a, h[j].b, h[j].ua, h[j].ub, 0.0);
        if(wall) {const Vec3 w = horseshoe_velocity(Vec3(p.x(), p.y(), -p.z()), h[j].a, h[j].b, h[j].ua, h[j].ub, 0.0); v += Vec3(w.x(), w.y(), -w.z());}
        return v;
    }
    // lift over rho V^2/2 c span and the angle, thin sections, condition at three quarters of the chord
    double slope(bool with, std::vector<double> *each=nullptr) const
    {
        std::vector<Vec3> q;
        for(int i = 0; i < n; ++i) q.push_back(Vec3(0.5*c, 0.0, m.empty() ? 0.5*(z[i] + z[i+1]) : m[i]));
        std::vector<Vec3> e((size_t)n*n, Vec3::Zero());
        if(with) e = edge().answer(h, q);
        MatX A(n, n);
        for(int i = 0; i < n; ++i) for(int j = 0; j < n; ++j) A(i, j) = (own(q[i], j) + e[i*n + j]).y()/(u[i]*u[i]);
        const VecX g = A.partialPivLu().solve(VecX::Ones(n));
        double L = 0.0;
        for(int i = 0; i < n; ++i) L += g(i)*(z[i+1] - z[i]);
        if(each) for(int i = 0; i < n; ++i) each->push_back(std::fabs(2.0*g(i)*(z[i+1] - z[i])/(c*(z[n] - z[0])*V*V)));
        return std::fabs(2.0*L/(c*(z[n] - z[0])*V*V));
    }
};

static void test_edge()
{
    std::cout<<"edge of a round stream"<<std::endl;
    {
        // both sides of the edge, away from the ends of the panels: s_n/U^2 and the velocities along it (s) go on; one vortex of the wing, wall or not
        for(bool wall : {false, true})
        {
            const wing w(1.7, 1.0, 0.35, 0.6, 0.3, 0.0, 1.0, 20, 48, 96, wall);
            const stream_edge E = w.edge();
            double worst = 0.0, along = 0.0, jump = 0.0, through = 0.0;
            const double d = 0.02;
            for(double x : {0.1, 0.4, 0.9}) for(int k : {3, 16, 29, 41})
            {
                const double t = 2.0*M_PI*(k + 0.5)/48;
                const Vec3 n(0.0, std::sin(t), std::cos(t)), c(x, 0.35*n.y(), 0.6 + 0.35*n.z());
                // from values at two distances on each side to the edge itself
                std::vector<Vec3> p;
                for(double s : {-2.0, -1.0, 1.0, 2.0}) p.push_back(c + s*d*n);
                const std::vector<Vec3> e = E.answer(w.h, p);
                Vec3 v[4];
                for(int i = 0; i < 4; ++i) {v[i] = Vec3::Zero(); for(int j = 9; j < 12; ++j) v[i] += w.own(p[i], j) + e[i*w.n + j];}
                const Vec3 in = 2.0*v[1] - v[0], out = 2.0*v[2] - v[3];
                worst = std::max(worst, std::fabs(in.dot(n)/(1.7*1.7) - out.dot(n))/std::max(in.norm(), out.norm()));
                along = std::max(along, ((in - in.dot(n)*n) - (out - out.dot(n)*n)).norm()/std::max(in.norm(), out.norm()));
                jump = std::max(jump, std::fabs(in.dot(n) - out.dot(n))/std::max(in.norm(), out.norm()));
            }
            if(wall) for(const Vec3 &p : {Vec3(0.2, 0.3, 0.0), Vec3(-0.4, 0.1, 0.0)})
            {
                const std::vector<Vec3> e = E.answer(w.h, {p});
                for(int j = 0; j < w.n; ++j) through = std::max(through, std::fabs((w.own(p, j) + e[j]).z())/(w.own(p, j) + e[j]).norm());
            }
            check(worst < 0.03 && along < 0.03 && jump > 0.2, fmt("across the edge %.3f and along it %.3f of the velocity off, jump across it %.2f", worst, along, jump) + (wall ? ", with a wall" : ""));
            if(wall) check(through < 1e-12, fmt("nothing through the wall (%.1e)", through));
        }
    }
    const double free = wing(1.0, 1.0, 1.0, 0.5, 0.667, 0.0, 1.0, 40, 24, 40, false).slope(false);
    const double wide = wing(1.7, 1.0, 20.0, 0.5, 0.667, 0.0, 1.0, 40, 24, 40, false).slope(true)/free, thin = wing(1.7, 1.0, 0.02, 0.5, 0.667, 0.0, 1.0, 40, 24, 40, false).slope(true)/free;
    check(std::fabs(wide/2.89 - 1.0) < 0.01, fmt("a wide stream: lift of its own speed (%.4f of it)", wide/2.89));
    check(std::fabs(thin - 1.0) < 0.01, fmt("a thin one: lift of the water outside (%.4f of it)", thin));
    // a small wing in a free jet: the turning 0.125 S/C CL, S area of the wing, C that of the jet
    double last = 0.0;
    for(int na : {16, 36})
    {
        const wing w(1.0, 1e-3, 1.0, 0.0, 0.05, -0.1, 0.1, 20, na, na, false);
        const double k = (1.0/w.slope(true) - 1.0/w.slope(false))*1e6;                     // slopes are over V^2, here over U^2
        last = k/(0.125*0.2*0.05/M_PI);
    }
    check(std::fabs(last - 1.0) < 0.07, fmt("a small wing in a free jet: turning %.3f of the theory", last));
    const double r = wing(1.7, 1.0, 0.35, 0.6, 0.667, 0.0, 1.0, 20, 24, 24, true).slope(true), f = wing(1.7, 1.0, 0.35, 0.6, 0.667, 0.0, 1.0, 20, 40, 40, true).slope(true),
                 o = wing(1.7, 1.0, 0.35, 0.6, 0.667, 0.0, 1.0, 20, 24, 24, true).slope(false);
    check(std::fabs(r/f - 1.0) < 0.01 && r/o > 0.6 && r/o < 0.8, fmt("a rudder: the edge leaves %.3f of the lift; 24 x 24 against 40 x 40 panels %.4f", r/o, r/f));
    check(stream_edge().answer({}, {Vec3::Zero()}).empty() && wing(1.0, 1.0, 0.35, 0.6, 0.3, 0.0, 1.0, 8, 16, 16, false).edge().answer(wing(1.0, 1.0, 0.35, 0.6, 0.3, 0.0, 1.0, 8, 16, 16, false).h, {Vec3(0.2, 0.0, 0.5)})[3].norm() < 1e-14,
          "the same speed on both sides: no answer");
}

// ---- cases

static const double Va = 1.0, rps = 11.0;                   // E779A at J 0.4
static const char *flat = "coral_slipstream_flat.txt";
static void sections()
{
    // thin sections without friction, all angles
    std::ofstream f(flat);
    f << "1 NumTabs\n1 Re\n73 NumAlf\n";
    for(int i = -36; i <= 36; ++i) {const double a = 5.0*i*M_PI/180.0; f << 5*i << " " << 2.0*M_PI*std::sin(a)*std::cos(a) << " 0\n";}
}
struct options
{
    double angle = 6.0, thickness = 0.2, turns = 1.0, speed = Va, x = -0.2, heading = 0.0;
    std::string more, geo = "coral_prop_e779a.txt";
    bool foil = true, prop = true, link = true, wall = false, quasi = false;
    int steps = 32, n = 12;
};
static std::string text(const options &o)
{
    std::ostringstream s;
    s.precision(15);
    const double c = std::cos(o.heading), d = std::sin(o.heading);
    s << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*o.steps) << " end " << o.turns/rps << "\n";
    s << "lift_plane water " << (o.wall ? "wall -0.15\n" : "none\n");
    if(o.foil) s << "lift_section flat polar " << flat << "\nfoil R body ground section flat root " << o.x*c << " " << o.x*d << " -0.15 tip " << o.x*c << " " << o.x*d << " 0.15 chord 0.15 elements " << o.n
                 << " angle " << o.angle + o.heading*180.0/M_PI << " current " << -o.speed*c << " " << -o.speed*d << " no_waves" << (o.quasi ? " quasi_steady" : "") << "\n";
    if(o.prop) s << "propeller P body ground file " << o.geo << " hub 0 0 0 rps " << rps << " nu 1.1e-6 speed " << o.speed << " steps " << o.steps << " panels 12 8 5 downstream " << -c << " " << -d << " 0\n";
    if(o.link) s << "slipstream R P" << (o.thickness > 0.0 ? " thickness " + std::to_string(o.thickness) : "") << " " << o.more << "\n";
    return s.str();
}
struct sim
{
    coral_case c;
    std::ostringstream msg;
    std::unique_ptr<timeint> ti;
    int k = 0;
    sim(const options &o, bool start=true) : sim(text(o), start) {}
    sim(const std::string &input, bool start)
    {
        c.msg_out = &msg;
        c.m.msg = &msg;
        c.read_string(input, ".");
        ti = std::make_unique<timeint>(c.run.ti);
        if(start) ti->initialize(c.m, 0.0);
    }
    void steps(int n) {for(int i = 0; i < n; ++i, ++k) ti->advance(c.m, k*c.run.dt, c.run.dt);}
    double value(const std::string &name)
    {
        for(const auto &l : c.m.load_list)
        {
            std::vector<std::string> n;
            std::vector<double> v;
            l->channel_names(n);
            l->channel_values(c.m, k*c.run.dt, v);
            for(size_t i = 0; i < n.size(); ++i) if(n[i] == name) return v[i];
        }
        throw std::runtime_error("no channel " + name);
    }
    template<class T> T &get() {for(const auto &l : c.m.load_list) if(auto *q = dynamic_cast<T*>(l.get())) return *q; throw std::runtime_error("not there");}
};

static void test_lifting()
{
    std::cout<<"foils in a stream"<<std::endl;
    options o;
    o.prop = o.link = false;
    o.quasi = true;                                         // turned at once below: without the lag of the circulation
    sim b(o);
    lifting_system &f = b.get<lifting_system>();
    lifting_system::result r0, r;
    f.solve(b.c.m, 0.0, r0);
    const int n = o.n;
    // the same velocity added everywhere
    slipstream_effect e;
    e.p.assign(n, Vec3(-0.5*Va, 0.0, 0.0));
    e.q = e.p;
    e.F.assign(n, Vec3(0.0, 0.0, 3.0));
    f.set_slipstream(0, e);
    f.solve(b.c.m, 0.0, r);
    double s = 0.0, w = 0.0;
    for(int i = 0; i < n; ++i) {s = std::max(s, (r.F[i] - e.F[i] - 2.25*r0.F[i]).norm()/r0.F[i].norm()); w += r.F[i].z() - 2.25*r0.F[i].z();}
    check(s < 1e-6 && std::fabs(w - 3.0*n) < 1e-6, fmt("1.5 times the speed: 2.25 times the lift (%.1e), a force added is in it", s));
    f.set_slipstream(0, slipstream_effect());
    f.solve(b.c.m, 0.0, r);
    s = 0.0;
    for(int i = 0; i < n; ++i) s = std::max(s, (r.F[i] - r0.F[i]).norm());
    check(s == 0.0, "taken away: as before");

    // a stream with an edge: against the linear solution of this test. Elements of the lifting system: which ends?
    const auto p = f.shape(b.c.m, 0);
    const double Rc = std::fabs(p.node[9].z()), U = 1.6*Va, q = (U*U - Va*Va)/(U*U + Va*Va);
    stream_edge::shape g;
    g.start = Vec3(1.0, 0.0, 0.0);
    g.axis = -Vec3::UnitX();
    g.radius = Rc;
    g.at = 1.2;
    g.scale = 0.15;
    g.length = 4.0;
    std::vector<stream_edge::horseshoe> h;
    std::vector<Vec3> x;
    for(int j = 0; j < n; ++j) {const auto &v = r0.v[j]; h.push_back({v.a, v.b, v.ua, v.ub}); x.push_back(r0.P[j]);}
    for(int j = 0; j < n; ++j) x.push_back(x[j] + 0.5*0.15*h[j].ua);
    const std::vector<Vec3> v = stream_edge(g, q).answer(h, x);
    e = slipstream_effect();
    for(int j = 0; j < n; ++j) {const bool in = std::fabs(r0.P[j].z()) < Rc; e.speed.push_back(in ? 1.6 : 1.0); e.p.push_back(Vec3(in ? Va - U : 0.0, 0.0, 0.0)); e.F.push_back(Vec3::Zero());}
    e.q = e.p;
    e.edge_p.assign(v.begin(), v.begin() + n*n);
    e.edge_q.assign(v.begin() + n*n, v.end());
    std::vector<double> d(n, 0.0);
    auto lift = [&](double angle)
    {
        f.set_control(0, angle*M_PI/180.0 - o.angle*M_PI/180.0);
        f.solve(b.c.m, 0.0, r);
        double L = 0.0;
        for(int i = 0; i < n; ++i) {L += r.F[i].y(); d[i] = r.F[i].y()/(0.5*1000.0*Va*Va*0.15*0.3) - d[i];}
        return L/(0.5*1000.0*Va*Va*0.15*0.3);
    };
    f.set_slipstream(0, e);
    // (the vortices of the lifting line trail along the water, those of the linear solution along the stream: a small angle)
    const double lp = lift(1.0), with = std::fabs(lp - lift(-1.0))/(2.0*M_PI/180.0);
    const std::vector<double> dw = d;
    f.set_slipstream(0, slipstream_effect());
    const double none = std::fabs(lift(1.0) - lift(-1.0))/(2.0*M_PI/180.0);
    wing k(U, Va, Rc, 0.0, 0.15, -0.15, 0.15, n, 24, 24, false);
    k.z.clear(); k.h.clear(); k.u.clear();
    for(int i = 0; i <= n; ++i) k.z.push_back(p.node[i].z());
    for(int i = 0; i < n; ++i) k.m.push_back(p.mid[i].z());
    if(k.z.front() > k.z.back()) {std::reverse(k.z.begin(), k.z.end()); std::reverse(k.m.begin(), k.m.end());}
    for(int i = 0; i < n; ++i) {k.h.push_back({Vec3(0, 0, k.z[i+1]), Vec3(0, 0, k.z[i]), Vec3::UnitX(), Vec3::UnitX()}); k.u.push_back(std::fabs(0.5*(k.z[i] + k.z[i+1])) < Rc ? U : Va);}
    std::vector<double> e1;
    const double l1 = k.slope(true, &e1);
    double off = 0.0;
    for(int i = 0; i < n; ++i) off = std::max(off, std::fabs(std::fabs(dw[i])/(2.0*M_PI/180.0) - e1[i])/(l1/n));
    check(off < 0.02, fmt("the lift of each element within %.4f of the mean of them", off));
    k.u.assign(n, Va);
    const double l0 = k.slope(false);
    check(std::fabs(none/l0 - 1.0) < 0.02 && std::fabs(with/l1 - 1.0) < 0.02 && l1 > 1.2*l0, fmt("across a stream of 1.6 times the speed: lift %.3f (linear theory %.3f), in no stream %.3f (%.3f)", with, l1, none, l0));
}

static void test_stream()
{
    std::cout<<"stream of the propeller"<<std::endl;
    options o;
    sim a(o);
    slipstream &s = a.get<slipstream>();
    prop_load &p = a.get<prop_load>();
    const double R = p.flow().geometry().tip_radius();
    // water through the contracted circle: the same at all distances, by other points than those of the contraction
    auto flux = [&](double x)
    {
        const double k = s.radius(x)*R;
        double q = 0.0;
        for(int i = 0; i < 20; ++i) for(int j = 0; j < 40; ++j)
        {
            const double r = k*std::sqrt((i + 0.5)/20.0), t = 2.0*M_PI*(j + 0.5)/40.0;
            q += (Va + s.stream(Vec3(x, r*std::sin(t), r*std::cos(t))).x())*M_PI*k*k/800.0;
        }
        return q/(M_PI*R*R*Va);
    };
    const double x1 = 0.08, x2 = 0.16, x3 = 0.27, f1 = flux(x1), f2 = flux(x2), f3 = flux(x3);
    check(std::max({f1, f2, f3})/std::min({f1, f2, f3}) < 1.03, fmt("water through the contracted stream at 0.7, 1.4, 2.4 R: %.3f %.3f %.3f of the undisturbed one", f1, f2, f3));
    const double kt = a.value("P_KT"), J = Va/(rps*p.flow().geometry().D), CT = 8.0*kt/(M_PI*J*J), far = std::sqrt(1.0 + CT), rc = std::sqrt(0.5*(1.0 + far)/far);
    check(s.radius(0.0) == 1.0 && s.radius(x1) > s.radius(x2) && s.radius(x2) > s.radius(x3) && std::fabs(s.radius(x3)/rc - 1.0) < 0.05,
          fmt("contraction at 0.7, 1.4, 2.4 R: %.3f %.3f %.3f, momentum theory far behind %.3f (CT %.2f)", s.radius(x1), s.radius(x2), s.radius(x3), rc, CT));
    check(std::fabs(s.speed(x3)/(Va*far) - 1.0) < 0.08, fmt("mean speed over the wide circle 2.4 R behind %.3f, momentum theory %.3f", s.speed(x3)/Va, far));
    // the moment of the swirl about the shaft stays, the other components are those of the wide stream
    {
        const Vec3 X(x2, 0.03, 0.05), w = s.stream(X), v = p.flow().velocity(Vec3(x2, 0.03/s.radius(x2), 0.05/s.radius(x2)), 0.1*R);
        auto m = [](const Vec3 &x, const Vec3 &u) {return x.y()*u.z() - x.z()*u.y();};
        check(std::fabs(m(X, w)/(m(X, v)/s.radius(x2)/s.radius(x2)*s.radius(x2)) - 1.0) < 1e-12 && std::fabs(w.x() - v.x()) < 1e-14 && std::fabs(X.dot(w) - X.dot(v)) < 1e-14 && std::fabs(m(X, v)) > 0.01,
              fmt("the swirl: R/Rc times (%.4f), the rest unchanged", m(X, w)/m(X, v)));
    }
    // one way: the propeller is steady, so is the mean over a blade passage, but not what one sees at a moment; at the start it is there already
    o.more = "one_way";
    sim b(o);
    slipstream &t = b.get<slipstream>();
    const double u0 = b.value("R_slip_u");
    double lo = u0, hi = u0, l1 = 1e9, h1 = -1e9;
    const Vec3 X = b.get<prop_load>().inside(Vec3(-0.18, 0.0, 0.08));
    for(int i = 0; i < 16; ++i)
    {
        b.steps(1);
        const double u = b.value("R_slip_u"), m = t.stream(X).x();
        lo = std::min(lo, u); hi = std::max(hi, u); l1 = std::min(l1, m); h1 = std::max(h1, m);
    }
    check((hi - lo)/u0 < 0.01 && (h1 - l1)/u0 > 0.05, fmt("over two blade passages the mean changes by %.4f, the velocity at a point by %.3f of it", (hi - lo)/u0, (h1 - l1)/u0));
    // the mean by turned blades and by hand: 16 positions of the blades over a passage
    {
        const slipstream_effect &e = t.effect();
        lifting_system::result r;
        b.get<lifting_system>().solve(b.c.m, 0.0, r);
        double worst = 0.0;
        for(int j = 0; j < o.n; ++j)
        {
            Vec3 u = Vec3::Zero();
            for(int i = 0; i < 16; ++i) u += t.stream(b.get<prop_load>().inside(r.P[j]), 2.0*M_PI/4.0*i/16.0)/16.0;
            worst = std::max(worst, (b.get<prop_load>().turned(u) - e.p[j]).norm()/Va);
        }
        check(worst < 0.005, fmt("the mean at all elements against 16 positions of the blades: %.4f of the speed off", worst));
    }
}

static void test_thickness()
{
    std::cout<<"thickness"<<std::endl;
    options o;
    o.angle = 0.0;
    o.more = "one_way";
    sim a(o);
    const slipstream &s = a.get<slipstream>();
    double sum = 0.0, all = 0.0, mx = 0.0, F = 0.0;
    for(const auto &q : s.sources()) {sum += q.m; all += std::fabs(q.m); mx += q.m*(q.x.x() + 0.2);}
    for(const Vec3 &q : s.effect().F) F += q.x();
    check(std::fabs(sum) < 1e-12*all, fmt("sources: their sum %.1e of all", std::fabs(sum)/all));
    // their moment is -U volume: section of the thickness 0.2: 0.2 c^2 0.6805 (closed at the end). The flow is faster in the stream: its mean from the speeds on the foil
    double S = 0.0, U = 0.0;
    lifting_system::result r;
    a.get<lifting_system>().solve(a.c.m, 0.0, r);
    const auto p = a.get<lifting_system>().shape(a.c.m, 0);
    for(int j = 0; j < o.n; ++j) {const double w = (p.node[j+1] - p.node[j]).norm()*r.cut[j]; S += w; U += w*(Va - 0.5*(s.effect().p[j] + s.effect().q[j]).x());}
    double area = 0.0;
    for(int i = 0; i < 1000; ++i) {const double x = (i + 0.5)/1000.0; area += 10.0*(0.2969*std::sqrt(x) + x*(-0.1260 + x*(-0.3516 + x*(0.2843 - 0.1036*x))))/1000.0;}
    const double vol = 0.2*area*0.15*0.15;
    check(std::fabs(mx/(U*vol) - 1.0) < 0.02, fmt("their moment %.4f of speed times volume", mx/(U*vol)));
    // force along the stream: -rho times the sum of m u, and that is the falling pressure on the volume, rho U du/dx
    double g = 0.0;
    const prop_load &w0 = a.get<prop_load>();
    for(int j = 0; j < o.n; ++j)
    {
        const int nx = 24, nt = 8;
        std::vector<double> u(nx + 1, 0.0);                 // speed added downstream along the chord
        for(int i = 0; i <= nx; ++i) for(int k = 0; k < nt; ++k) u[i] += s.stream(w0.inside(r.P[j] + Vec3((0.25 - (double)i/nx)*0.15, 0.0, 0.0)), 2.0*M_PI/4.0*k/nt).x()/nt;
        for(int i = 0; i < nx; ++i)
        {
            const double x = (i + 0.5)/nx, t = 0.2*0.15*10.0*(0.2969*std::sqrt(x) + x*(-0.1260 + x*(-0.3516 + x*(0.2843 - 0.1036*x))));
            g += 1000.0*(p.node[j+1] - p.node[j]).norm()*r.cut[j]*(Va + 0.5*(u[i] + u[i+1]))*t*(u[i+1] - u[i]);
        }
    }
    check(F < 0.0 && std::fabs(-F/g - 1.0) < 0.05 && std::fabs(a.value("R_slip_drag") + F) < 1e-9, fmt("force on them %.3f N downstream, the falling pressure on the section %.3f N", -F, g));
    o.thickness = 0.0;
    sim b(o);
    check(b.get<slipstream>().sources().empty() && b.value("R_slip_drag") == 0.0 && std::fabs((a.value("R_Fx") - b.value("R_Fx")) - F) < 1e-6*std::fabs(F), "in the force of the foil; without a thickness none");
    // the flow far ahead: slower than without the thickness, as of a body of this volume: U vol span/(2 pi r^3)
    const Vec3 far(2.8, 0.0, 0.0), v = a.get<slipstream>().from_foil(far) - b.get<slipstream>().from_foil(far);
    const double d = 3.0 - 0.0375 + 0.42*0.15;              // from the middle of the section's area
    check(std::fabs(v.x()/(U*vol/(2.0*M_PI*d*d*d)) - 1.0) < 0.04, fmt("3 m ahead of it the water is slower by %.3f of what a body of its volume does", v.x()/(U*vol/(2.0*M_PI*d*d*d))));
    // with a wall nothing goes through it
    options q;
    q.wall = true;
    sim w(q);
    const Vec3 y = w.get<slipstream>().from_foil(Vec3(0.02, 0.03, -0.15));
    check(std::fabs(y.z()) < 1e-12*y.norm() && y.norm() > 0.0, "nothing through the wall");
}

static void test_propeller()
{
    std::cout<<"the propeller"<<std::endl;
    options o;
    o.turns = 2.0;
    options alone = o, one = o, fast = o;
    alone.foil = alone.link = false;
    one.more = "one_way";
    fast.foil = fast.link = false;
    std::vector<std::unique_ptr<sim>> s;
    for(const options *q : {&o, &alone, &one, &fast}) s.push_back(std::make_unique<sim>(*q));
    // a steady velocity added everywhere: as other water; only the wake keeps its pitch
    prop_load &p = s[3]->get<prop_load>();
    const double back = 0.05;
    p.outside = [&](const Vec3&) {return Vec3(back, 0.0, 0.0);};
    const double k0 = s[1]->value("P_KT");
    for(auto &q : s) q->steps(64);
    check(s[1]->value("P_KT") == s[2]->value("P_KT") && s[1]->value("P_KQ") == s[2]->value("P_KQ"), "one way: thrust and torque as without the foil, to the last digit");
    options slow = alone;
    slow.speed = Va - back;
    sim a(slow);
    a.steps(64);
    const double d1 = s[3]->value("P_KT") - s[1]->value("P_KT"), d2 = a.value("P_KT") - s[1]->value("P_KT");
    check(d1 > 0.0 && std::fabs(d1/d2 - 1.0) < 0.3, fmt("water slower by 5 %%: thrust KT %.4f higher, in such water from the start %.4f", d1, d2));
    // the foil: slows the water, more thrust, by about what that slowing gives
    const double u = s[0]->value("R_slip_back"), d = s[0]->value("P_KT") - s[1]->value("P_KT");
    check(u < 0.0 && d > 0.0 && std::fabs(d/(d1*-u/back) - 1.0) < 0.35, fmt("the foil slows the water by %.4f of it, KT %.4f higher; an even slowing would give %.4f (start %.4f)", -u/Va, d, d1*-u/back, k0));
    // the velocity comes in over a revolution
    sim b(o);
    const double k1 = b.value("P_KT");
    b.steps(1);
    const double k2 = b.value("P_KT");
    b.steps(15);
    check(std::fabs(k2/k1 - 1.0) < 1e-3 && b.value("P_KT") > k1, fmt("it comes in smoothly: KT %.4f, after a step %.4f, half a turn %.4f", k1, k2, b.value("P_KT")));
}

static void test_sides()
{
    std::cout<<"sides and headings"<<std::endl;
    options o;
    o.turns = 1.0;
    options l = o, h = o;
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_slipstream_left.txt") << x;
    }
    l.geo = "coral_slipstream_left.txt";
    l.angle = -o.angle;
    sim a(o), b(l);
    a.steps(24);
    b.steps(24);
    const double L = a.value("R_CL"), M = b.value("R_CL");
    check(std::fabs(M + L) < 1e-7*std::fabs(L) && std::fabs(a.value("P_KT") - b.value("P_KT")) < 1e-9 && std::fabs(a.value("R_CD") - b.value("R_CD")) < 1e-7, fmt("left-handed with the other angle: CL %.6f and %.6f, the same thrust and drag", L, M));
    std::remove("coral_slipstream_left.txt");
    {
        options m = o;
        m.angle = 0.0;
        sim c(m);
        lifting_system::result r;
        c.get<lifting_system>().solve(c.c.m, 0.0, r);
        double up = 0.0, down = 0.0;
        for(int i = 0; i < m.n; ++i) (r.P[i].z() > 0.0 ? up : down) += r.F[i].y();
        const Vec3 w = c.get<prop_load>().turned(c.get<slipstream>().stream(c.get<prop_load>().inside(Vec3(-0.2, 0.0, 0.06))));
        const double turns = c.get<prop_load>().flow().geometry().right ? 1.0 : -1.0;
        // seen from behind a right-handed propeller goes with the clock: above the shaft to starboard (-y), and so does the water
        check(up*down < 0.0 && std::fabs(up + down) < 0.05*std::fabs(up) && up*w.y() > 0.0 && w.y()*turns < 0.0, fmt("no angle: upper half %.2f N, lower half %.2f N, along the swirl %.3f m/s", up, down, w.y()));
    }
    // the whole of it turned by 35 deg about z
    h.heading = 35.0*M_PI/180.0;
    sim t(h);
    t.steps(24);
    double worst = 0.0;
    for(const char *q : {"R_CL", "R_CD", "P_KT", "P_KQ", "R_slip_u", "R_slip_drag", "R_slip_back"}) worst = std::max(worst, std::fabs(t.value(q)/a.value(q) - 1.0));
    check(worst < 1e-6, fmt("everything turned by 35 deg: the same (%.1e)", worst));
    options n = o;
    n.more = "no_width";
    options c = o;
    c.more = "no_contraction";
    sim w(n), q(c);
    check(std::fabs(w.value("R_CL")) > 1.05*std::fabs(a.value("R_CL")) && w.get<slipstream>().effect().edge_p.empty() && !a.get<slipstream>().effect().edge_p.empty(), fmt("no_width: CL %.4f instead of %.4f", w.value("R_CL"), a.value("R_CL")));
    check(q.value("R_slip_radius") == 1.0 && a.value("R_slip_radius") < 0.95, fmt("no_contraction: radius %.3f instead of %.3f", q.value("R_slip_radius"), a.value("R_slip_radius")));
}

static void test_state()
{
    std::cout<<"restart"<<std::endl;
    options o;
    o.turns = 2.0;
    o.wall = true;
    sim a(o);
    a.steps(37);
    std::vector<double> v;
    a.ti->save_state(v);
    a.c.m.save_state(v);
    sim b(o);
    size_t k = 0;
    check(b.ti->load_state(b.c.m, v, k) && b.c.m.load_state(v, k) && k == v.size(), "a state is read, all of it");
    b.k = a.k;
    a.steps(30);
    b.steps(30);
    double worst = 0.0;
    for(const char *n : {"R_CL", "R_CD", "P_KT", "P_KQ", "R_slip_u", "R_slip_radius", "R_slip_drag", "R_slip_back"}) worst = std::max(worst, std::fabs(a.value(n)/b.value(n) - 1.0));
    check(worst == 0.0, fmt("30 steps after a restart: as without it (%.1e)", worst));
    v.resize(v.size() - 20);
    sim c(o);
    k = 0;
    check(!(c.ti->load_state(c.c.m, v, k) && c.c.m.load_state(v, k)), "a short state is refused");
}

// ---- behind a ship: a spheroid ahead of the propeller, all of it 0.3 m deep

static const char *hull = "coral_slipstream_hull.gdf", *layer = "coral_slipstream_wake.txt";
struct behind
{
    std::string words = "behind_hull", wake, at, geo = "coral_prop_e779a.txt", more;     // wake: file; at: words of the hull's line
    double angle = 8.0, speed = Va, plane = -0.15, body = 0.0, side = 0.0, x = 0.0;      // body: speed of the ship that carries both, 0: on the ground; side: y of the foil; x: of the propeller
    bool ship = true, foil = true;
    int steps = 40;
};
static std::string text(const behind &o)
{
    std::ostringstream s;
    s.precision(15);
    s << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*o.steps) << " end 1\nlift_plane water wall " << o.plane << "\nlift_section flat polar " << flat << "\n";
    if(o.body > 0.0) s << "body ship mass 1e9 inertia 1e9 1e9 1e9 cog 0.5 0 0 velocity " << o.body << " 0 0\n";
    const std::string b = o.body > 0.0 ? "ship" : "ground";
    const double u = o.body > 0.0 ? 0.0 : o.speed;
    if(o.foil) s << "foil R body " << b << " section flat root " << o.x - 0.2 << " " << o.side << " -0.15 tip " << o.x - 0.2 << " " << o.side << " -0.45 chord 0.15 elements 10 angle " << o.angle << " current " << -u << " 0 no_waves quasi_steady\n";
    s << "propeller P body " << b << " file " << o.geo << " hub " << o.x << " 0 -0.3 rps " << rps << " nu 1.1e-6 speed " << u << " steps " << o.steps << " panels 10 7 5" << (o.wake.empty() ? "" : " wake_field " + o.wake) << "\n";
    if(o.ship) s << "hull_propeller P hull " << hull << " " << o.at << "\n";
    if(o.foil) s << "slipstream R P " << o.words << "\n";
    return s.str() + o.more;
}
struct behind_sim : sim
{
    explicit behind_sim(const behind &b) : sim(text(b), true) {}
};
static void ship_files()
{
    const panel_mesh b = panel_mesh::sphere(1.0, -2.0, 16, 16);
    std::ofstream f(hull);
    f.precision(12);
    f << "a spheroid\n1.0 9.81\n0 0\n" << b.p.size() << "\n";
    for(const panel &q : b.p)
        for(int k = 0; k < 4; ++k) {const Vec3 &x = q.v[std::min(k, q.nv - 1)]; f << 0.95 + 0.8*(x.z() + 2.0) << " " << 0.14*x.x() << " " << -0.25 + 0.14*x.y() << "\n";}
    std::ofstream w(layer);
    for(int i = 1; i <= 10; ++i) for(int j = 0; j < 24; ++j) w << 0.2*i << " " << 15*j << " 0.7 0 0\n";
}
// a wake_field: f(r over R, angle from the top, clockwise seen from downstream) = (ux, ur, ut)
template<class F> static std::string wake_file(const std::string &name, F f)
{
    std::ofstream w(name);
    w.precision(12);
    for(int i = 1; i <= 20; ++i) for(int j = 0; j < 24; ++j) {const Vec3 u = f(0.1*i, j*M_PI/12.0); w << 0.1*i << " " << 15*j << " " << u.x() << " " << u.y() << " " << u.z() << "\n";}
    return name;
}
static void test_ship()
{
    std::cout<<"behind a ship"<<std::endl;
    ship_files();
    behind o;
    o.plane = 0.0;                                              // of the hull too: only so it is a force between two things
    o.x = 0.3;                                                  // the propeller not above or below the origin
    o.at = "at 0.3 0 0";
    {
        behind_sim a(o);
        const hull_propeller &h = a.get<hull_propeller>();
        slipstream &s = a.get<slipstream>();
        prop_load &p = a.get<prop_load>();
        const hull_potential &H = h.hull();
        lifting_system::result r;
        a.get<lifting_system>().solve(a.c.m, 0.0, r);
        const Mat3 A = h.axes();
        auto global = [&](const Vec3 &x) {return p.there(A.transpose()*(x - h.centre()));};
        auto mesh = [&](const Vec3 &x) -> Vec3 {return h.centre() + A*p.inside(x);};
        std::vector<Vec3> v(H.size());
        for(int i = 0; i < H.size(); ++i) v[i] = s.from_foil(global(H.at(i).c));
        const VecX sr = H.sources(v), all = h.sources() + sr;
        const std::vector<Vec3> on0 = H.on_hull(h.sources()), on1 = H.on_hull(sr);
        double through = 0.0, foil = 0.0;
        for(int i = 0; i < H.size(); ++i) {through = std::max(through, std::fabs((on0[i] + h.around()[i]).dot(H.at(i).n))); foil = std::max(foil, std::fabs((on1[i] + v[i]).dot(H.at(i).n)));}
        check(through < 1e-3*Va && foil < 1e-9*Va,       // the sum of the sources is taken to 0: 1e-4 of the speed on these panels
              fmt("no water through the hull: %.1e m/s before, %.1e of the foil's", through, foil));
        // the hull's sources on the vortices of the foil: rho Gamma int u x dl
        const Vec3 o0 = p.there(Vec3::Zero());
        double on = 0.0, yaw = 0.0, ahead = 0.0, L = 0.0;
        for(size_t j = 0; j < r.v.size(); ++j)
        {
            const auto &w = r.v[j];
            const Vec3 d = w.b - w.a;
            auto part = [&](const Vec3 &x0, const Vec3 &t, double len, int m, int pw)
            {
                Vec3 q = Vec3::Zero();                          // x: moment about the vertical through the propeller, y: force across, z: along
                for(int i = 0; i < m; ++i)
                {
                    const double a0 = std::pow((double)i/m, pw)*len, a1 = std::pow((i + 1.0)/m, pw)*len;
                    const Vec3 y = x0 + 0.5*(a0 + a1)*t, g = p.turned(A.transpose()*H.velocity(all, mesh(y))).cross(t)*(a1 - a0);
                    q += Vec3((y - o0).cross(g).z(), g.y(), g.x());
                }
                return q;
            };
            const Vec3 q = 1000.0*r.gamma(j)*(part(w.a, d.normalized(), d.norm(), 8, 1) + w.wb*part(w.b, w.ub, 40.0, 160, 3) - w.wa*part(w.a, w.ua, 40.0, 160, 3));
            on += q.y();
            yaw += q.x();
            ahead += q.z();
            L += r.F[j].y();
        }
        const double F = p.turned(s.on_hull()).y(), water = p.turned(A.transpose()*H.force(sr, h.around(), 1000.0).F).y();
        check(std::fabs((F - water + on)/on) < 0.002 && std::fabs(F/L) > 0.004, fmt("the hull and the vortices of the foil push each other as hard: %.4f N, to %.1e; %.4f N by the water and the propeller; foil %.3f N", F - water, (F - water + on)/on, water, L));
        const hull_potential::load by = H.force(sr, h.around(), 1000.0);
        const double turn = a.value("R_hull_yaw"), still = p.turned(A.transpose()*(by.M - h.centre().cross(by.F))).z();
        check(std::fabs((turn - still + yaw)/yaw) < 0.01, fmt("... and turn each other as hard about the propeller: %.5f and %.5f N m, %.5f N m by the water and the propeller", turn - still, yaw, still));
        const double Fx = p.turned(s.on_hull()).x(), still_x = p.turned(A.transpose()*by.F).x();
        check(std::fabs((Fx - still_x + ahead)/ahead) < 0.01, fmt("... and along the ship: %.5f and %.5f N, %.5f N by the water and the propeller", Fx - still_x, ahead, still_x));
        // ... and it goes to the body
        behind b = o;
        b.body = Va;
        behind_sim c(b);
        const model &m = c.c.m;
        VecX f = VecX::Zero(m.ndof());
        c.get<slipstream>().eval(m, 0.0, f);
        const Vec3 on_body = c.get<prop_load>().turned(c.get<slipstream>().on_hull()), arm = c.get<prop_load>().there(Vec3::Zero()) - Vec3(0.5, 0.0, 0.0);
        const double want = c.value("R_hull_yaw") + arm.cross(on_body).z();
        check(std::fabs(f(5) - want) < 1e-9*std::fabs(want), fmt("the moment on the body about its centre of gravity: %.5f N m", f(5)));
        check(std::fabs(on_body.y()/F - 1.0) < 1e-3 && (f.head<3>() - on_body).norm() < 1e-9*on_body.norm() + 1e-12 && f.norm() > on_body.norm(), fmt("a ship under way in water at rest: the same force %.4f N, on its body", on_body.y()));
        check(std::fabs(a.value("R_hull_side") + F) < 1e-12*std::fabs(F) + 1e-15 && a.value("R_hull_along") == s.on_hull().x(), "the channels: across, positive to starboard behind a ship that runs along x, and downstream");
    }
    o.plane = -0.15;
    o.at = "";
    o.x = 0.0;
    behind alone = o, far = o, slow = o, none = o;
    alone.words = "";
    alone.ship = false;
    far.at = "at 40 0 0 scale 0.1";
    slow.at = far.at;
    slow.wake = layer;
    slow.speed = 1.2*Va;
    none.words = "behind_hull no_answer";
    behind_sim a(alone), b(far), c(slow), d(none), e(o);
    check(std::fabs(b.value("R_CL")/a.value("R_CL") - 1.0) < 0.01 && std::fabs(b.value("R_water")/Va - 1.0) < 0.01, fmt("a small hull far ahead: CL %.4f, without the words %.4f; water %.4f (the propeller's image in the water plane)", b.value("R_CL"), a.value("R_CL"), b.value("R_water")));
    alone.speed = 0.7*slow.speed;
    behind_sim g(alone);
    check(std::fabs(c.value("R_water")/(0.7*slow.speed) - 1.0) < 0.02 && std::fabs(c.value("R_Fy")/g.value("R_Fy") - 1.0) < 0.015, fmt("a wake of 0.7 everywhere: water %.4f, side force %.4f N; foil and propeller at that speed %.4f N", c.value("R_water"), c.value("R_Fy"), g.value("R_Fy")));
    check(d.value("R_hull_side") == 0.0 && e.value("R_hull_side") != 0.0 && d.value("R_CL") != e.value("R_CL") && std::fabs(d.value("R_CL")/e.value("R_CL") - 1.0) < 0.1, fmt("no_answer: no force on the hull, CL %.4f for %.4f", d.value("R_CL"), e.value("R_CL")));
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_slipstream_left.txt") << x;
        behind l = o, r = o;
        l.geo = "coral_slipstream_left.txt";
        l.angle = -o.angle;
        l.words = r.words = "behind_hull blade_rate 16 thickness 0.15";
        r.wake = wake_file("coral_slipstream_r.txt", [](double q, double a) {return Vec3(0.75 + 0.1*q*std::sin(a), 0.0, 0.1*q);});
        l.wake = wake_file("coral_slipstream_l.txt", [](double q, double a) {return Vec3(0.75 - 0.1*q*std::sin(a), 0.0, -0.1*q);});
        r.side = 0.04;
        l.side = -0.04;
        behind_sim L(l), R(r);
        L.steps(45);
        R.steps(45);
        double worst = 0.0;
        for(const char *q : {"R_CL", "R_hull_side", "R_hull_yaw", "R_rate"}) worst = std::max(worst, std::fabs(L.value(q)/R.value(q) + 1.0));
        for(const char *q : {"R_CD", "R_hull_along", "R_water", "R_slip_u", "R_slip_drag", "P_KT", "P_t"}) worst = std::max(worst, std::fabs(L.value(q)/R.value(q) - 1.0));
        check(worst < 1e-6, fmt("left-handed with the other angle: the mirror image (%.1e)", worst));
        std::remove("coral_slipstream_left.txt");
        std::remove("coral_slipstream_l.txt");
        // restart in the middle of a revolution
        std::vector<double> v;
        R.ti->save_state(v);
        R.c.m.save_state(v);
        behind_sim S(r);
        size_t k = 0;
        check(S.ti->load_state(S.c.m, v, k) && S.c.m.load_state(v, k) && k == v.size(), "a state is read, all of it");
        S.k = R.k;
        R.steps(50);
        S.steps(50);
        worst = 0.0;
        for(const char *q : {"R_CL", "R_hull_side", "R_hull_yaw", "R_rate", "R_water", "P_KT"}) worst = std::max(worst, std::fabs(S.value(q)/R.value(q) - 1.0));
        check(worst == 0.0, fmt("50 steps after a restart: as without it (%.1e)", worst));
        std::remove("coral_slipstream_r.txt");
    }
    {
        // the wake at the foil: 40 mm to starboard, faster there; it turns like a solid body, at the top to starboard. The water came from farther out: the same area inside of the
        // stream, the same missing outside. ut dies out along the shaft as continuity asks for (coral_prop_inflow.h)
        behind w = o;
        w.at = far.at;
        w.side = -0.04;
        w.speed = 1.2*Va;
        w.wake = wake_file("coral_slipstream_w.txt", [](double q, double a) {return Vec3(0.8 + 0.1*q*std::sin(a), 0.0, 0.2*q);});
        behind_sim q(w);
        const slipstream &z = q.get<slipstream>();
        const double R = q.get<prop_load>().flow().geometry().tip_radius();
        double worst = 0.0, in = 0.0, out = 0.0;
        for(size_t i = 0; i < z.points().size(); ++i)
        {
            const Vec3 g = q.get<prop_load>().turned(z.points()[i]), v = q.get<prop_load>().turned(z.from_ship()[i]);     // global: x ahead, y to port
            const double r = std::hypot(g.y(), g.z())/R, c = z.radius(-g.x()), from = r < c ? r/c : std::sqrt(1.0 + r*r - c*c), k = from/r, s = 1.0/std::pow(std::cosh(-g.x()/(2.0*R)), 2.0);
            const Vec3 want(-w.speed*(-0.2 - 0.1*k*g.y()/R), -w.speed*0.2*s*k*g.z()/R, w.speed*0.2*s*k*g.y()/R);
            worst = std::max(worst, (v - want).norm());
            (r < c ? in : out) = std::max(r < c ? in : out, std::fabs(k - 1.0));
        }
        check(worst < 1e-3*w.speed && in > 0.03 && out > 0.01, fmt("the wake at the foil, drawn together by up to %.3f in the stream and %.3f beside it: %.1e m/s", in, out, worst));
        // with shear: what the contraction makes of it (coral_prop_effective.h) with the propeller's velocities
        w.side = 0.0;
        w.wake = wake_file("coral_slipstream_w.txt", [](double q, double) {return Vec3(0.5 + 0.2*q, 0.0, 0.0);});
        behind_sim e(w);
        const slipstream &y = e.get<slipstream>();
        double xm = 0.0;
        for(size_t i = 2; i < y.points().size(); i += 5) xm += 5.0*y.points()[i].x()/y.points().size();
        std::vector<double> ua(40, 0.0);
        for(int i = 0; i < 40; ++i) for(int a = 0; a < 13; ++a) {const double t = 2.0*M_PI*a/13; ua[i] += y.stream(Vec3(xm, 0.08*i*R*std::sin(t), 0.08*i*R*std::cos(t))).x()/13.0;}
        const prop_effective f([&](double r) {return w.speed*(0.5 + 0.2*std::min(r/R, 2.0));}, [&](double r) {const double h = std::min(r/(0.08*R), 38.999); const int i = (int)h; return ua[i] + (h - i)*(ua[i+1] - ua[i]);}, e.get<prop_load>().flow().geometry().root_radius(), 3.0*R);
        double off = 0.0, top = 0.0;
        for(size_t i = 0; i < y.points().size(); ++i)
        {
            const Vec3 &X = y.points()[i];
            const double r = std::hypot(X.y(), X.z()), add = y.from_ship()[i].x() - w.speed*(-0.5 + 0.2*r/R);
            if(r < 0.3*R) continue;
            off = std::max(off, std::fabs(add - f.added(r)));
            top = std::max(top, f.added(r));
        }
        check(off < 0.05*top && top > 0.01*w.speed, fmt("a wake with shear: up to %.4f m/s faster, to %.4f", top, off));
        std::remove("coral_slipstream_w.txt");
    }
    {
        // the end of the hub is part of the hull: a foil close behind it must not feel its single panels
        behind n = o;
        n.words = "behind_hull no_contraction";
        behind_sim q(n);
        const slipstream &z = q.get<slipstream>();
        const propeller &f = q.get<prop_load>().flow();
        const double core = 0.1*f.geometry().tip_radius();
        double off = 0.0, hub = 0.0;
        for(int k = 1; k < 8; ++k)
        {
            const Vec3 X(0.02*k, 0.0, 1.05*f.geometry().root_radius());
            off = std::max(off, (z.stream(X) - f.velocity(X, core, 0.0, false)).norm());
            hub = std::max(hub, (z.stream(X) - f.velocity(X, core, 0.0, true)).norm());
        }
        check(off < 1e-12 && hub > 0.02*Va, fmt("the stream without the hub (%.1e m/s); with it %.3f m/s of difference next to its surface", off, hub));
    }
    std::ostringstream msg;
    auto read = [&](const std::string &t) {coral_case c; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    behind i = o;
    i.ship = false;
    check(throws([&] {read(text(i));}, "hull_propeller P") && throws([&] {i.words = "no_answer"; read(text(i));}, "behind_hull") && throws([&] {i.words = "blade_rate 4"; read(text(i));}, "8 points"), "errors of the words");
    {
        coral_case c;
        c.msg_out = &msg;
        c.m.msg = &msg;
        i = o;
        i.words = "";
        i.more = "propeller Q body ground file coral_prop_e779a.txt hub 5 0 -0.3 rps 11 nu 1.1e-6 speed 1 steps 40 panels 10 7 5\n";
        c.read_string(text(i), ".");
        lifting_system *f = nullptr;
        prop_load *q = nullptr;
        hull_propeller *h = nullptr;
        for(const auto &l : c.m.load_list)
        {
            if(auto *z = dynamic_cast<lifting_system*>(l.get())) f = z;
            if(auto *z = dynamic_cast<hull_propeller*>(l.get())) h = z;
            if(auto *z = dynamic_cast<prop_load*>(l.get())) if(z->name() == "Q") q = z;
        }
        check(f && q && h && throws([&] {slipstream x(*f, 0, *q, 1000.0, slipstream_settings(), h);}, "another propeller"), "the hull of another propeller is refused");
    }
}

// ---- the force at the blade rate

static void test_rate()
{
    std::cout<<"force at the blade rate"<<std::endl;
    using cd = std::complex<double>;
    ship_files();
    auto lag = [](double k) {const cd a(j1(k), -y1(k)), b(j0(k), -y0(k)); return a/(a + cd(0.0, 1.0)*b);};
    const double c = 2.0, U = 3.0;
    // lift over pi c U: wave 1, a velocity that runs along with the water; 0: the same along the chord
    auto lift = [&](double k, double wave, int np, int per)
    {
        const double w = 2.0*k*U/c, dt = 2.0*M_PI/w/per;
        gust_lift g(1, np);
        cd A = 0.0;
        const int n = 200*per;
        for(int m = 0; m < n; ++m)
        {
            std::vector<double> u(np);
            for(int i = 0; i < np; ++i) u[i] = std::cos(w*(m*dt - wave*(g.at(i) - 0.5)*c/U));
            const double L = g.step(u, {U}, {c}, dt)[0];
            if(m >= n - per) A += 2.0/per*L*std::polar(1.0, -w*m*dt);
        }
        return A/(M_PI*c*U);
    };
    double sears = 0.0, plate = 0.0;
    for(double k : {0.5, 2.0, 5.0, 20.0})
    {
        const cd C = lag(k), S = cd(j0(k), -j1(k))*C + cd(0.0, 1.0)*j1(k), T = C + cd(0.0, 0.5*k);
        sears = std::max(sears, std::abs(lift(k, 1.0, 32, 24)/S - 1.0));
        plate = std::max(plate, std::abs(lift(k, 0.0, 16, 24)/T - 1.0));
    }
    check(sears < 0.01 && plate < 0.01, fmt("a wave of upwash against Sears %.4f, a plate that moves up and down against Theodorsen %.4f (omega c/2U 0.5 to 20)", sears, plate));
    {
        gust_lift g(2, 8);
        const std::vector<double> zero(16, 0.0), one(16, 1.0), V(2, U), ch(2, c);
        const double dt = 0.01*c/U;
        gust_lift steady(2, 8);
        const double start = steady.step(one, V, ch, dt)[0]/(M_PI*c*U);
        check(std::fabs(start - 1.0) < 1e-12, fmt("upwash from the start: as if it had always been there (%.6f)", start));
        g.step(zero, V, ch, dt);
        for(int i = 0; i < 6; ++i) g.step(one, V, ch, dt);      // the first ones hold the blow of the water that starts to move
        const double first = g.lift()[1]/(M_PI*c*U);
        std::vector<double> v;
        g.save_state(v);
        gust_lift h(2, 8), wrong(3, 8);
        size_t k = 0, q = 0;
        const bool read = h.load_state(v, k) && k == v.size() && !wrong.load_state(v, q);
        for(int i = 0; i < 20000; ++i) {g.step(one, V, ch, dt); h.step(one, V, ch, dt);}
        check(std::fabs(first - 0.52) < 0.01 && std::fabs(g.lift()[0]/(M_PI*c*U) - 1.0) < 1e-3, fmt("upwash that sets in: lift %.4f of the steady one, later %.4f", first, g.lift()[0]/(M_PI*c*U)));
        check(read && g.lift() == h.lift(), "its state: goes on as before; another size is refused");
        check(throws([] {gust_lift x(1, 4);}) && throws([&] {g.step(one, V, {c}, dt);}), "errors of its sizes");
    }
    // a rudder: points of force, their sum the channel, nothing on the mean; the propeller's sound does not change
    behind o;
    const std::string ear = "acoustics c0 150 surface from 0.2\nacoustic_observer A -5 4 -5\nacoustic_observer B 2 9 -1\n";
    o.words = "blade_rate";
    o.ship = false;
    o.more = ear;
    behind plain = o;
    plain.words = "";
    behind_sim a(o), b(plain);
    slipstream &s = a.get<slipstream>();
    std::vector<std::vector<prop_volume>> F;
    std::vector<double> t;
    const auto to_sound = s.listener;
    s.listener = [&](double x, const std::vector<prop_volume> &p) {t.push_back(x); F.push_back(p); to_sound(x, p);};
    std::vector<double> ch;
    const int per = 40, Z = a.get<prop_load>().flow().geometry().blades, turns = 4;
    for(int i = 0; i < turns*per; ++i) {a.steps(1); ch.push_back(a.value("R_rate"));}
    b.steps(turns*per);
    double sum = 0.0, top = 0.0, off = 0.0;
    for(int i = 0; i < per; ++i)
    {
        const size_t k = ch.size() - per + i;
        double f = 0.0;
        for(const prop_volume &p : F[F.size() - per + i]) f += p.F.y();
        sum += ch[k]/per;
        top = std::max(top, std::fabs(ch[k]));
        off = std::max(off, std::fabs(f - ch[k]));
    }
    lifting_system::result r;
    a.get<lifting_system>().solve(a.c.m, 0.0, r);
    double place = 0.0;
    for(size_t j = 0; j < r.P.size(); ++j) place = std::max(place, (F.back()[j].y - r.P[j]).norm());
    check(F.back().size() == r.P.size() && place < 1e-9, fmt("the points: at a quarter of the chord (%.1e m)", place));
    check(top > 0.05 && std::fabs(sum) < 0.02*top && off < 1e-12*top && F.back().size() == 10, fmt("a rudder: up to %.3f N, mean %.1e; the points are the opposite force (%.1e)", top, sum, off));
    check(a.value("P_KT") == b.value("P_KT") && a.value("R_CL") == b.value("R_CL"), "neither the rudder nor the propeller feels it");
    a.c.sound->write(".", a.k*a.c.run.dt);
    std::ifstream f("sound_tones.dat");
    std::string line;
    std::vector<std::pair<std::string, cd>> got;
    int own = 0;
    while(std::getline(f, line))
    {
        std::istringstream q(line);
        std::string who, src;
        int h;
        double x[7];
        if(line[0] == '#' || !(q >> who >> src >> h) || h != 1) continue;
        for(double &y : x) q >> y;
        if(src == "R") {got.push_back({who, std::polar(x[5], x[6]*M_PI/180.0)}); own += x[1] == 0.0 && x[3] == x[5];}
    }
    f.close();
    // dipoles in water that runs along - x, and their images with the other sign; sound at 150 m/s, so that the speed of the water counts
    const double w = 2.0*M_PI*rps*Z, M = Va/150.0;
    auto G = [&](const Vec3 &x, const Vec3 &y) {const Vec3 r = x - y; const double m = -M*r.x(), b2 = 1.0 - M*M, R = std::sqrt(m*m + b2*r.squaredNorm()); return std::polar(1.0/(4.0*M_PI*R), -w*(R - m)/(150.0*b2));};
    double worst = got.size() == 2 && own == 2 ? 0.0 : 1.0;
    for(const auto &[who, p] : got)
    {
        const Vec3 x = who == "A" ? Vec3(-5, 4, -5) : Vec3(2, 9, -1);
        cd q = 0.0;
        for(int j = 0; j < 10; ++j)
        {
            Eigen::Vector3cd A = Eigen::Vector3cd::Zero();
            for(int i = 0; i < 2*per; ++i) {const size_t k = F.size() - 2*per + i; A += 1.0/per*std::polar(1.0, -w*t[k])*F[k][j].F.cast<cd>();}
            for(int z : {1, -1}) for(int k = 0; k < 3; ++k)
            {
                const Vec3 e(x.x(), x.y(), z*x.z()), d = 0.01*Vec3::Unit(k);
                q -= (double)z*A(k)*(G(e + d, F.back()[j].y) - G(e - d, F.back()[j].y))/0.02;
            }
        }
        worst = std::max(worst, std::abs(p/q - 1.0));
    }
    check(worst < 0.01, fmt("its sound: loading only, that of dipoles below a free surface to %.4f", worst));
    std::remove("sound_tones.dat");
    std::remove("sound_A.dat");
    std::remove("sound_B.dat");
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    std::ostringstream msg;
    auto read = [&](const std::string &t, bool only) {coral_case c; c.check_only = only; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    options o;
    o.link = false;
    const std::string t = text(o);
    check(!throws([&] {read(t + "slipstream R P thickness 0.2 core 0.05 no_width no_contraction one_way\n", true);}) && !throws([&] {read(t + "slipstream R P\n", false);}), "the line is read");
    check(throws([&] {read(t + "slipstream R P thicknes 0.2\n", true);}, "thicknes") && throws([&] {read(t + "slipstream R\n", true);}) && throws([&] {read(t + "slipstream Q P\n", false);}, "no foil 'Q'")
          && throws([&] {read(t + "slipstream R Q\n", false);}, "Q") && throws([&] {read("slipstream R P\n" + t, false);}, "P") && throws([&] {read(t + "slipstream R P thickness 0.9\n", false);}, "thickness")
          && throws([&] {read(t + "slipstream R P core -1\n", false);}, "core") && throws([&] {read(t + "slipstream R P\nslipstream R P\n", false);}, "already"), "errors with their line");
    options f;
    f.x = 0.3;
    check(throws([&] {sim s(f);}, "ahead"), "a foil ahead of the propeller: an error at the start");
    // without the line nothing changes: a foil and a propeller that do not know each other
    sim a(o);
    options p = o, q = o;
    p.foil = false;
    q.prop = false;
    sim b(p), c(q);
    a.steps(5); b.steps(5); c.steps(5);
    check(a.value("P_KT") == b.value("P_KT") && a.value("R_CL") == c.value("R_CL"), "without the line: each as alone, to the last digit");
}

int main(int argc, char **argv)
{
    if(threads() < 2) set_threads(4);
    sections();
    const std::vector<std::pair<std::string, void(*)()>> all = {{"edge", test_edge}, {"lifting", test_lifting}, {"stream", test_stream}, {"thickness", test_thickness}, {"propeller", test_propeller},
                                                                {"sides", test_sides}, {"state", test_state}, {"ship", test_ship}, {"rate", test_rate}, {"input", test_input}};
    // names of parts, or all of them
    for(const auto &t : all)
    {
        bool run = argc < 2;
        for(int i = 1; i < argc; ++i) run = run || t.first == argv[i];
        try {if(run) t.second();} catch(const std::exception &e) {check(false, t.first + ": " + e.what());}
    }
    for(const char *f : {flat, hull, layer}) std::remove(f);
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
