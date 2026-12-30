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
// Author: Ahmet Soydan
#include"coral/aero/coral_lifting.h"
#include"coral/aero/coral_stream_edge.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_slipstream.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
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
    sim(const options &o, bool start=true)
    {
        c.msg_out = &msg;
        c.m.msg = &msg;
        c.read_string(text(o), ".");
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
    const double kt = a.value("P_KT"), J = Va/(rps*2.0*R), CT = 8.0*kt/(M_PI*J*J), far = std::sqrt(1.0 + CT), rc = std::sqrt(0.5*(1.0 + far)/far);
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
                                                                {"sides", test_sides}, {"state", test_state}, {"input", test_input}};
    // names of parts, or all of them
    for(const auto &t : all)
    {
        bool run = argc < 2;
        for(int i = 1; i < argc; ++i) run = run || t.first == argv[i];
        try {if(run) t.second();} catch(const std::exception &e) {check(false, t.first + ": " + e.what());}
    }
    std::remove(flat);
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
