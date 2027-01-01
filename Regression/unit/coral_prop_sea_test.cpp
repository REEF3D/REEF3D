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
// REEF3D::CORAL unit test of a propeller in waves (coral/prop/coral_prop_load: sea_settings; prop_settings::follow) and of its sound there (coral/io/coral_sound: sidebands, level against
// time). The slipstream that follows the speed of the water against one that was made at that speed; velocity and static pressure at the blades in waves, with a body that heaves, pitches
// and goes on, against exact expressions; the waves in a moving water; what the hull leaves of them (ITTC Specialist Committee on Manoeuvring in Waves, eq. 4); the cavity of a propeller
// that goes down against one that was there; the stop near the surface; sidebands of a source with a known modulation; left-handed, restart, errors of the input.
// Author: Ahmet Soydan
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_rotation.h"
#include"coral/hydro/coral_waves.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_sound.h"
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

static prop_geometry shape(bool right=true)
{
    prop_geometry g;
    std::string msg;
    if(!g.read(geo, msg)) throw std::runtime_error(msg);
    g.right = right;
    return g;
}

static prop_settings coarse()
{
    prop_settings s;
    s.nc = 8; s.ns = 6; s.nh = 4;
    s.steps = 48;
    s.revs = 2.0; s.far = 4.0;
    return s;
}

static void test_wake()
{
    std::cout<<"a slipstream that follows the speed"<<std::endl;
    const prop_geometry g = shape();
    const double n = 12.0;
    double U = 0.0;
    auto water = [&](const Vec3&) {return Vec3(U, 0.0, 0.0);};
    auto at = [&](double J, double follow) {prop_settings s = coarse(); s.follow = follow; U = J*n*g.D; auto p = std::make_unique<propeller>(g, s, true); p->start(water, n); return p;};
    auto turn = [&](propeller &p, int revs) {for(int i = 0; i < 48*revs; ++i) p.step();};
    auto a = at(0.7, 0.2), b = at(0.7, 0.0);
    turn(*a, 1); turn(*b, 1);
    check(std::fabs(a->KT()/b->KT() - 1.0) < 1e-12 && a->speed_ratio() == 1.0, "steady water: as without it");
    double wa = 0.0, wb = 0.0, wm = 0.0, ws = 0.0;
    // below, between two shapes, above, beyond
    for(double J : {0.56, 0.637, 0.84, 0.875})
    {
        U = J*n*g.D;
        turn(*a, 4); turn(*b, 4);
        auto c = at(J, 0.0);
        turn(*c, 1);
        wm = std::max({wm, std::fabs(a->speed_ratio() - J/0.7)});
        wa = std::max({wa, std::fabs(a->KT() - c->KT())/c->KT(), std::fabs(a->KQ() - c->KQ())/c->KQ()});
        wb = std::max({wb, std::fabs(b->KT() - c->KT())/c->KT(), std::fabs(b->KQ() - c->KQ())/c->KQ()});
        if(J == 0.56 || J == 0.84) ws = std::max({ws, std::fabs(a->KT() - c->KT())/c->KT(), std::fabs(a->KQ() - c->KQ())/c->KQ()});
    }
    check(ws < 0.0005, fmt("J 0.56 and 0.84, at the two other shapes themselves: within %.3f %%", 100.0*ws));
    check(wm < 1e-12 && wa < 0.005, fmt("J 0.56 to 0.875 after a start at 0.7: thrust and torque within %.2f %% of a start there; a slipstream that keeps its shape: %.1f %%", 100.0*wa, 100.0*wb));
}

// a propeller on a body that heaves, pitches and goes on at V, in still water or waves; in water with a speed
struct ride
{
    model m;
    prop_load *p = nullptr;
    wave_field w;
    double V = 0.0, heave = 0.0, pitch = 0.0, om = 2.0*M_PI/1.1, t = 0.0, z0 = -1.0;
    Vec3 arm = Vec3(-1.5, 0.0, 0.1);
    explicit ride(double depth=-1.0) : w(depth) {}
    void pose(double s)
    {
        rigid_body &b = m.bodies[0];
        b.x = Vec3(V*s, 0.0, z0 - arm(2) + heave*std::sin(om*s));
        b.v = Vec3(V, 0.0, heave*om*std::cos(om*s));
        b.R = exp_so3(Vec3(0.0, pitch*std::sin(om*s + 0.7), 0.0));
        b.w = Vec3(0.0, pitch*om*std::cos(om*s + 0.7), 0.0);
    }
    void start(double speed, bool waves, std::function<void(prop_load_settings&)> change=nullptr, bool right=true)
    {
        rigid_body b;
        b.name = "ship";
        b.mass = 1.0;
        m.gravity = Vec3(0.0, 0.0, -9.81);
        m.add_body(b);
        pose(0.0);
        prop_load_settings s;
        s.body = 0;
        s.hub = m.body(0).x + m.body(0).R*arm;
        s.downstream = m.body(0).R*Vec3(-1.0, 0.0, 0.0);
        s.n = 12.0;
        s.speed = speed;
        s.flow = coarse();
        prop_load_settings::sea_settings a;
        if(waves)
        {
            a.waves = [this](const Vec3 &x, double q, Vec3 &u, double &r) {Vec3 du; w.kinematics(x, q, u, du, r);};
            a.surface = [this](double x, double y, double q) {return w.elevation(x, y, q);};
        }
        s.sea = a;
        if(change) change(s);
        p = static_cast<prop_load*>(&m.add_load(std::make_unique<prop_load>(m, shape(right), s, "P")));
        p->initialize(m, 0.0);
    }
    void go(int steps) {for(int i = 0; i < steps; ++i) {t += p->dt(); pose(t); p->commit(m, t, p->dt());}}
};

static void test_water()
{
    std::cout<<"water at the blades"<<std::endl;
    for(bool right : {true, false})
    {
        ride a(3.0);
        a.heave = 0.05; a.pitch = 0.03; a.V = 1.2;
        a.w.add_regular(0.12, 1.3, M_PI, 0.4);
        a.w.add_component(0.02, 6.0, 2.0);
        a.start(0.9, true, nullptr, right);
        a.go(61);
        const rigid_body &b = a.m.body(0);
        const double R = a.p->flow().geometry().tip_radius(), t = a.t, g = 9.81;
        const Vec3 down = Vec3(-std::cos(0.03*std::sin(0.7)), 0.0, std::sin(0.03*std::sin(0.7))), U = 0.9*down, hub0 = Vec3(0.0, 0.0, -1.0 - 0.1) + exp_so3(Vec3(0.0, 0.03*std::sin(0.7), 0.0))*a.arm;
        double wu = 0.0, wp = 0.0;
        for(int i = 0; i < 24; ++i)
        {
            const Vec3 X(0.1*R*(i%5), 0.9*R*std::sin(0.7*i), 0.9*R*std::cos(1.1*i)), x = a.p->there(X), y = x - U*t;
            // the waves written out: one of 1.3 s, one of 6 rad/s, 3 m deep
            Vec3 u = Vec3::Zero();
            double q = 0.0;
            for(int c = 0; c < 2; ++c)
            {
                const double A = c ? 0.02 : 0.06, w = c ? 6.0 : 2.0*M_PI/1.3, be = c ? 2.0 : M_PI, ph = c ? 0.0 : 0.4, k = wave_field::wavenumber(w, 3.0, g);
                const double th = w*t - k*(y(0)*std::cos(be) + y(1)*std::sin(be)) + ph, s = std::sinh(3.0*k);
                u += A*w/s*Vec3(std::cosh(k*(y(2) + 3.0))*std::cos(th)*std::cos(be), std::cosh(k*(y(2) + 3.0))*std::cos(th)*std::sin(be), -std::sinh(k*(y(2) + 3.0))*std::sin(th));
                q += A*g*std::cosh(k*(y(2) + 3.0))/std::cosh(3.0*k)*std::cos(th);
            }
            const Vec3 e = U + u - b.v - (b.R*b.w).cross(x - b.x);
            const Vec3 got = a.p->turned(a.p->flow().water(X));
            wu = std::max(wu, (got - e).norm()/e.norm());
            wp = std::max(wp, std::fabs(a.p->static_pressure(X) - (q - g*(x - hub0)(2)))/(g*a.heave));
        }
        check(wu < 1e-9 && wp < 1e-9, fmt(right ? "two waves, 3 m deep, heave, pitch and a speed of the body and of the water: velocity %.1e, static pressure %.1e" : "left-handed: %.1e, %.1e", wu, wp));
        std::vector<std::string> names;
        std::vector<double> v;
        a.p->channel_names(names);
        a.p->channel_values(a.m, t, v);
        const Vec3 x = a.p->there(Vec3::Zero()), y = x - U*t;
        check(names.size() == v.size() && names.back() == "P_static" && std::fabs(v.back() - 1000.0*a.p->static_pressure(Vec3::Zero())) < 1e-9
              && std::fabs(v[v.size() - 2] - (a.w.elevation(y(0), y(1), t) - x(2))/R) < 1e-9 && std::fabs(v[4] - a.p->flow().water(Vec3::Zero())(0)/(12.0*a.p->flow().geometry().D)) < 1e-9, "channels: immersion, static pressure, J with the waves");
    }
    // a body that stays in water that flows, and one that goes through water at rest: the same
    ride a, b;
    for(ride *q : {&a, &b}) q->w.add_regular(0.1, 1.1, M_PI, 1.0);
    a.start(1.3, true);
    b.V = 1.3;
    b.start(0.0, true);
    double d = 0.0;
    for(int i = 0; i < 8; ++i) {a.go(11); b.go(11); d = std::max(d, std::fabs(a.p->flow().KT()/b.p->flow().KT() - 1.0));}
    check(d < 1e-9, fmt("a body at rest in a current, one that goes through water at rest: the same (%.1e)", d));
}

static void test_hull()
{
    std::cout<<"what the hull leaves of the waves"<<std::endl;
    wave_field w;
    w.add_regular(0.2, 2.0, 0.3);
    w.add_component(0.05, 2.0, 1.0, 0.5);
    wave_field v = w;
    v.scale([](const wave_component &c) {return c.beta == 0.3 ? 0.5 : 2.0;});
    Vec3 u1, u2, u, du, e1;
    double p, p1, p2;
    wave_field one, two;
    one.add_regular(0.1, 2.0, 0.3);
    two.add_component(0.1, 2.0, 1.0, 0.5);
    const Vec3 x(0.3, 0.2, -0.4);
    v.kinematics(x, 0.7, u, du, p); one.kinematics(x, 0.7, u1, du, p1); two.kinematics(x, 0.7, u2, du, p2);
    std::vector<Vec3> a(1), b(1);
    std::vector<double> q(1), eta(1);
    v.sample(nullptr, 0, &x, 1, 0.7, a.data(), b.data(), q.data(), eta.data());
    check((u - u1 - u2).norm() < 1e-14 && std::fabs(p - p1 - p2) < 1e-14 && (a[0] - u).norm() < 1e-12, "every amplitude times its own factor, also where many points are sampled at once");
    // by the input: 0.2 l + 0.5 below 2.5, l = lambda/(L |cos|)
    auto J = [&](const std::string &words, double T)
    {
        std::ostringstream msg;
        coral_case c;
        c.msg_out = &msg;
        c.m.msg = &msg;
        char l[700];
        std::snprintf(l, sizeof(l), "gravity 0 0 -9.81\nrho 1000\ntime dt %.12g end 1\nwaves regular H 0.04 T %g direction 150\npropeller P body ground file %s hub 0 0 -0.5 rps 12 speed 1.9 steps 48 panels 8 6 4 "
                      "wake_length 2 4 in_waves %s\n", 1.0/576.0, T, geo, words.c_str());
        c.read_string(l, ".");
        prop_load *q = nullptr;
        for(const auto &x : c.m.load_list) if(auto *y = dynamic_cast<prop_load*>(x.get())) q = y;
        q->initialize(c.m, 0.0);
        std::vector<double> s;
        for(int i = 0; i < 48; ++i) {q->commit(c.m, (i + 1)/576.0, 1.0/576.0);}
        q->channel_values(c.m, 48/576.0, s);
        return s[4]*12.0*shape().D - 1.9;
    };
    const double L = 4.0, T = 1.5, k = 4.0*M_PI*M_PI/(T*T*9.81), l = 2.0*M_PI/(k*L*std::cos(M_PI/6.0));
    const double full = J("", T), part = J("hull_length 4", T), half = J("wave_factor 0.5", T), longer = J("hull_length 0.5", T);
    check(l < 2.5 && std::fabs(part/full - (0.2*l + 0.5)) < 1e-6 && std::fabs(half/full - 0.5) < 1e-6 && std::fabs(longer/full - 1.0) < 1e-6,
          fmt("waves of 1.5 s on a hull of 4 m, 30 deg off the bow: factor %.4f, by the formula %.4f; long waves: %.4f", part/full, 0.2*l + 0.5, longer/full));
}

static void test_depth()
{
    std::cout<<"depth and cavity"<<std::endl;
    auto make = [&](ride &a, double pressure, double down)
    {
        a.z0 = -2.0;
        a.start(1.5, false, [&](prop_load_settings &s) {prop_settings::vapour_settings v; v.pressure = pressure; s.flow.vapour = v; s.flow.nc = 14; s.flow.ns = 8;});
        for(int i = 0; i < 48*6; ++i)
        {
            a.t += a.p->dt();
            const double T = 3.0/12.0, x = std::min(1.0, a.t/T);
            a.m.bodies[0].x(2) = -2.1 - down*x*x*(3.0 - 2.0*x);
            a.m.bodies[0].v(2) = x < 1.0 ? -down*6.0*x*(1.0 - x)/T : 0.0;
            a.p->commit(a.m, a.t, a.p->dt());
        }
        double A = 0.0;
        for(int k = 0; k < 4; ++k) A += a.p->flow().cavity_area(k);
        return A;
    };
    ride a, b, c;
    const double A = make(a, 5000.0, 0.1), B = make(b, 5000.0 + 1000.0*9.81*0.1, 0.0), C = make(c, 5000.0, 0.0);
    check(A > 0.0 && std::fabs(A/B - 1.0) < 0.003 && C/A > 1.1, fmt("0.1 m down in the first three revolutions: area of the cavity %.5f m2, of a propeller with that pressure from the start %.5f; not down: %.5f", A, B, C));
}

static void test_stop()
{
    std::cout<<"too close to the surface"<<std::endl;
    ride a;
    const double R = shape().tip_radius();
    a.z0 = -0.3;
    a.heave = 0.2;
    a.arm = Vec3::Zero();
    a.w.add_regular(0.06, 1.5, 0.0);
    a.start(1.9, true);
    // the time at which the centre is 1.2 R below the surface, on a fine scale; the water goes along -x
    double t = 0.0;
    for(;; t += 1e-7) if(a.w.elevation(1.9*t, 0.0, t) - (a.z0 + a.heave*std::sin(a.om*t)) < 1.2*R) break;
    std::string why;
    try {a.go(2000);} catch(const std::exception &e) {why = e.what();}
    check(why.find("surface") != std::string::npos && a.t >= t && a.t - t <= a.p->dt() + 1e-6, fmt("stops at %.5f s, its tip comes too close at %.5f s, steps of %.5f s", a.t, t, a.p->dt()));
    ride b;
    b.z0 = -1.1*R;
    check(throws([&] {b.start(1.9, false);}, "surface"), "at the start: too");
    ride c;
    c.z0 = -1.1*R;
    c.start(1.9, false, [](prop_load_settings &s) {s.sea->immersion = 1.05;});
    c.go(5);
    check(std::fabs(c.p->immersion() - 1.1) < 1e-9, "a smaller limit: it goes on");
}

static void test_sidebands()
{
    std::cout<<"sidebands"<<std::endl;
    // the propeller gives the rate alone: its surface is a point with a force that is modulated
    ride a;
    a.start(1.9, false, [](prop_load_settings &s) {s.flow.steps = 144;});
    const double f = 48.0, n = 12.0, fe = n/17.3, c0 = 1500.0, r = 40.0, A = 3.0, dt = 1.0/(n*144.0);
    sound_settings s;
    s.from = 0.3;
    s.encounter = 1.0/fe;
    s.level_time = true;
    sound_output o(s);
    o.add_observer("near", Vec3(r, 0.0, -1.0));
    o.add_propeller(*a.p);
    auto F = [&](double t) {return A*(1.0 + 0.1*std::cos(2.0*M_PI*fe*t + 0.3))*std::cos(2.0*M_PI*f*t) + 2.0*std::cos(2.0*M_PI*fe*t);};
    for(int i = 0; i*dt < 9.0; ++i)
    {
        prop_surface q;
        q.y = Vec3(0.0, 0.0, -1.0);
        q.v = Vec3::Zero();
        q.n = Vec3::UnitX();
        q.dS = 1.0;
        q.p = F(i*dt);
        a.p->listener(i*dt, std::vector<prop_surface>(1, q));
    }
    o.write(".", 9.0);
    // the source and the observer ahead of it go with the Mach number M through the water, always at the distance r. The force F along x gives
    // p = -d/dx [F(t - s/c0)/(4 pi (x - V t))], s = (x - V t)/(1 - M) the way of the sound
    const double M = 1.9/c0;
    auto exact = [&](double amp, double q) {return amp/(4.0*M_PI)*std::hypot(2.0*M_PI*q/(c0*r*(1.0 - M)), 1.0/(r*r));};
    std::ifstream in("sound_sidebands.dat");
    std::string l;
    // the phase: of the same expression, at the time of the file
    auto phase = [&](double q, double own) {const double w = 2.0*M_PI*q; return std::atan2(w/(c0*r*(1.0 - M)), 1.0/(r*r)) - w*r/((1.0 - M)*c0) + own;};
    double worst = 0.0, other = -300.0, turn = 0.0;
    int rows = 0;
    while(std::getline(in, l))
    {
        if(l[0] == '#') continue;
        std::istringstream q(l);
        std::string on, pn;
        int h, m, k;
        double fr, am, ph, L, over;
        q>>on>>pn>>h>>m>>fr>>am>>ph>>L>>over>>k;
        ++rows;
        const double amp = h == 1 ? (m == 0 ? A : std::abs(m) == 1 ? 0.05*A : 0.0) : h == 0 && m == 1 ? 2.0 : 0.0;
        if(amp > 0.0)
        {
            worst = std::max(worst, std::fabs(20.0*std::log10(am/exact(amp, h*f + m*fe))));
            turn = std::max(turn, std::fabs(180.0/M_PI*std::remainder(ph*M_PI/180.0 - phase(h*f + m*fe, h ? 0.3*m : 0.0), 2.0*M_PI)));
        }
        else other = std::max(other, 20.0*std::log10(am/exact(0.05*A, f)));
    }
    check(rows == 3 + 3*7 && worst < 0.01 && other < -50.0, fmt("force modulated by 10 %% at 1/17.3 of the revolutions: harmonic and sidebands within %.4f dB, what should not be there %.0f dB below them", worst, -other));
    check(turn < 0.1, fmt("their phases at the time of the run: within %.3f deg", turn));
    std::ifstream lt("sound_near_level.dat");
    double sum = 0.0;
    worst = 0.0;
    rows = 0;
    while(std::getline(lt, l))
    {
        if(l.empty() || l[0] == '#') continue;
        std::istringstream q(l);
        double t, all, one;
        q>>t>>all>>one;
        ++rows;
        const double ret = t - r/(1.0 - M)/c0, e = exact(A*(1.0 + 0.1*std::cos(2.0*M_PI*fe*ret + 0.3)), f);
        worst = std::max(worst, std::fabs(one - 20.0*std::log10(e/std::sqrt(2.0)/1e-6)));
        double ms = std::pow(10.0, 0.1*one), h;
        while(q>>h) ms += std::pow(10.0, 0.1*h);
        sum = std::max(sum, std::fabs(all - 10.0*std::log10(ms)));
    }
    check(rows > 300 && worst < 0.05 && sum < 0.01, fmt("level against time, %.0f windows: within %.3f dB, all harmonics together within %.3f dB", rows, worst, sum));
    for(const char *q : {"sound_sidebands.dat", "sound_near_level.dat", "sound_near.dat", "sound_tones.dat"}) std::remove(q);
}

static void test_state()
{
    std::cout<<"restart"<<std::endl;
    auto make = [](ride &a)
    {
        a.heave = 0.05; a.pitch = 0.02;
        a.w.add_regular(0.1, 1.2, M_PI);
        a.start(1.7, true, [](prop_load_settings &s) {s.flow.follow = 0.2;});
    };
    ride a, b;
    make(a);
    a.go(70);
    std::vector<double> v, x, y;
    a.p->save_state(v);
    make(b);
    size_t k = 0;
    b.t = a.t;
    b.pose(b.t);
    check(b.p->load_state(v, k) && k == v.size(), "a state is read, all of it");
    a.go(40);
    b.go(40);
    a.p->channel_values(a.m, a.t, x);
    b.p->channel_values(b.m, b.t, y);
    double d = 0.0;
    for(size_t i = 0; i < 9; ++i) if(i != 8) d = std::max(d, std::fabs(x[i] - y[i])/std::max(1e-3, std::fabs(x[i])));
    check(d < 1e-9 && x[x.size() - 1] == y[y.size() - 1], fmt("40 steps after a restart: as without it (%.1e)", d));
    // with a cavity, while the depth changes
    auto wet = [](ride &q)
    {
        q.z0 = -2.0;
        q.heave = 0.3;
        q.start(1.5, false, [](prop_load_settings &s) {prop_settings::vapour_settings p; p.pressure = 5000.0; s.flow.vapour = p; s.flow.nc = 14; s.flow.ns = 8;});
    };
    ride e, g;
    wet(e);
    e.go(60);
    v.clear();
    e.p->save_state(v);
    wet(g);
    k = 0;
    g.t = e.t;
    g.pose(g.t);
    const bool ok = g.p->load_state(v, k) && k == v.size();
    double A = 0.0, B = 0.0, was = 0.0;
    for(int i = 0; i < 4; ++i) was += e.p->flow().cavity_area(i);
    e.go(24);
    g.go(24);
    for(int i = 0; i < 4; ++i) {A += e.p->flow().cavity_area(i); B += g.p->flow().cavity_area(i);}
    check(ok && A > 0.0 && std::fabs(A/was - 1.0) > 0.02 && std::fabs(B/A - 1.0) < 1e-9, fmt("a cavity in heave: area %.5f m2 at the restart, 24 steps later %.5f, without a restart %.5f", was, B, A));
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    std::ostringstream msg;
    auto read = [&](const std::string &t, bool only) {coral_case c; c.check_only = only; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    const std::string h = "gravity 0 0 -9.81\nrho 1000\ntime dt 0.001 end 1\nwaves regular H 0.1 T 1.5 direction 180\n", p = std::string("propeller P body ground file ") + geo + " hub 0 0 -0.5 rps 12 speed 1.9 ";
    check(!throws([&] {read(h + p + "in_waves hull_length 4 immersion 1.1 follow 0.1\nacoustics sidebands 1.1 orders 2 level_time\nacoustic_observer a 0 0 -9\n", true);}) && !throws([&] {read(h + p + "in_waves\n", false);}), "the lines are read");
    check(throws([&] {read(h + p + "hull_length 4\n", true);}, "in_waves") && throws([&] {read(h + p + "in_waves immersion 0.9\n", true);}, "immersion") && throws([&] {read(h + p + "in_waves hull_length 4 wave_factor 1\n", true);}, "hull_length")
          && throws([&] {read(h + p + "in_waves follow 0.6\n", true);}, "follow") && throws([&] {read(h + "acoustics sidebands 0\n", true);}, "sidebands") && throws([&] {read(h + "acoustics orders 2\n", true);}, "orders")
          && throws([&] {read(h + p + "in_waves\nself_propulsion P resistance 20\n", false);}, "calm"), "errors with their line");
}

int main(int argc, char **argv)
{
    if(threads() < 2) set_threads(4);
    const std::vector<std::pair<std::string, void(*)()>> all = {{"wake", test_wake}, {"water", test_water}, {"hull", test_hull}, {"depth", test_depth}, {"stop", test_stop}, {"sidebands", test_sidebands}, {"state", test_state}, {"input", test_input}};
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
