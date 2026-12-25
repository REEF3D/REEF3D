// Unit test of a helicopter on a moving deck in REEF3D::CORAL (coral/heli: heli_rotor, oleo, deck_pilot).
//   hover: thrust and power against momentum and blade element theory; the thrust's overshoot after a collective step
//   ground effect: power ratio at constant thrust against measurements (Prewitt, University of Maryland: a model rotor at z/R 0.6 and 2)
//   jet: carries the weight, place of the largest pressure, a deck that ends under the rotor
//   deck that heaves under the rotor: more thrust when it comes up
//   oleo: a drop test against an independent integration of the two-mass equations of NACA Report 1154
//   oleo at its extension stop
//   air wake: interpolation, file, carried by the ship; the same inflow over the whole disc against a wind; an inflow that differs over
//   the disc against a blade that flaps, integrated on its own
//   blades: force and moment on a hub in any motion against the change of the momentum of the blades (no air); hover against the disc; the tilt
//   that the pilot asks for and its hub moment; an upwash that differs over the disc; the sideways flapping of a rotor in a wind tunnel (Harris
//   1972: 3.4 deg at an advance ratio of 0.08, 0.4 deg with a uniform inflow); step size; landing and restart
//   the pilot's stick on a deck that rolls: to neutral or level with the deck; restart
//   landing: the pilot on a heaving deck; the ship carries the weight before, during and after the touch-down; restart
// Build and run (from Regression/unit): ./coral_tests.sh, or this file against the CORAL objects
// Architect: Hans Bihs

#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/heli/coral_deck_pilot.h"
#include"coral/heli/coral_heli_rotor.h"
#include"coral/heli/coral_oleo.h"
#include"coral/io/coral_input.h"
#include"coral/wind/coral_air_wake.h"
#include<cmath>
#include<cstdio>
#include<functional>
#include<iostream>
#include<sstream>
#include<string>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[256];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static std::ostringstream quiet;
static void read(coral_case &c, const std::string &text)
{
    c.msg_out = &quiet;
    c.m.msg = &quiet;
    c.read_string(text);
}
template<class T> static T &part(coral_case &c, const std::string &name)
{
    for(auto &l : c.m.load_list)
        if(l->name() == name)
            if(T *p = dynamic_cast<T*>(l.get())) return *p;
    throw std::runtime_error("no load " + name);
}
static bool run(coral_case &c, timeint &ti, double t0, double t1, const std::function<void(double)> &f = [](double){})
{
    const long n = std::lround((t1 - t0)/c.run.dt);
    for(long i=0; i<n; ++i)
    {
        if(!ti.step(c.m, t0 + i*c.run.dt, c.run.dt)) return false;
        f(t0 + (i+1)*c.run.dt);
    }
    return true;
}
static std::string throws(const std::string &text)
{
    coral_case c;
    try {read(c, text);}
    catch(const std::exception &e) {return e.what();}
    return "";
}

// a rotor of ten tonnes held at the height h above a deck at z = 0
static heli_rotor_settings ten_tonnes(double h, double L=1000.0, double W=1000.0)
{
    heli_rotor_settings s;
    s.body = 0;
    s.hub = Vec3(0.0, 0.0, h);
    s.R = 8.18; s.chord = 0.527; s.omega = 258.0*M_PI/30.0; s.blades = 4; s.twist = -16.0*M_PI/180.0;
    s.mass = 9900.0;
    if(L > 0.0) {s.deck = true; s.deck_body = -1; s.deck_L = L; s.deck_W = W;}
    return s;
}
static void held(model &m, double h)
{
    rigid_body b;
    b.name = "heli"; b.mass = 9900.0; b.inertia = Vec3(9e3, 5.8e4, 5.5e4).asDiagonal(); b.x = Vec3(0.0, 0.0, h - 1.87);
    m.add_body(b);
}

static void test_hover()
{
    std::cout<<"hover out of ground effect"<<std::endl;
    model m; held(m, 100.0);
    heli_rotor r(m, ten_tonnes(100.0, -1.0), nullptr);
    r.initialize(m, 0.0);
    const auto q = r.state(m, 0.0);
    const double W = 9900.0*9.81, A = M_PI*8.18*8.18, vh = std::sqrt(W/(2.0*1.225*A));
    check(std::fabs(q.T/W - 1.0) < 1e-9, fmt("trimmed thrust holds the weight: %.1f N", q.T));
    check(std::fabs(q.vi/vh - 1.0) < 1e-9, fmt("induced velocity %.3f m/s, momentum theory %.3f", q.vi, vh));
    const double Vt = 8.18*258.0*M_PI/30.0, P = 1.15*W*vh + 1.225*A*Vt*Vt*Vt*4*0.527/(M_PI*8.18)*0.01/8.0;
    check(std::fabs(q.P/P - 1.0) < 1e-9, fmt("power %.0f kW, figure of merit %.3f", q.P/1e3, W*vh/q.P));
    // a step of the collective: first the thrust of the old inflow, then less
    heli_controls c = r.controls();
    const double T0 = q.T, dth = 2.0*M_PI/180.0;
    c.theta += dth;
    r.set_controls(c);
    const double T1 = r.state(m, 1e-9).T;
    double t = 0.0;
    for(int i=0; i<400; ++i) {t += 0.01; r.commit(m, t, 0.01);}
    const double T2 = r.state(m, t).T;
    const double A2 = r.dT_dtheta()*dth;
    check(std::fabs((T1 - T0)/A2 - 1.0) < 1e-6, fmt("the step of the thrust at the old inflow: %.0f N", T1 - T0));
    const double Tv = 1.225*A*Vt*4*0.527/(M_PI*8.18)*5.73*0.25*0.97*0.97, est = 1.0/(1.0 + Tv/(4.0*1.225*A*vh));
    check(std::fabs((T2 - T0)/A2 - est) < 0.02, fmt("after 4 s %.3f of it is left, linear theory %.3f", (T2 - T0)/A2, est));
}

static void test_ground()
{
    std::cout<<"ground effect: power at constant thrust against a model rotor (R 0.406 m, untwisted, C_T/sigma 0.08)"<<std::endl;
    const double R = 0.406, c = 0.0249, Om = 314.16, sigma = 2*c/(M_PI*R), A = M_PI*R*R, V = Om*R;
    const double T = 0.08*sigma*1.225*A*V*V;
    auto power = [&](double z)
    {
        model m;
        rigid_body b; b.name = "stand"; b.mass = T/9.81; b.inertia = Mat3::Identity(); b.x = Vec3(0, 0, z);
        m.add_body(b);
        heli_rotor_settings s;
        s.body = 0; s.hub = b.x; s.R = R; s.chord = c; s.omega = Om; s.blades = 2;
        s.cd0 = 0.013;                                  // blade Reynolds number 2.2e5
        s.deck = true; s.deck_L = s.deck_W = 100.0;
        heli_rotor r(m, s, nullptr);
        r.initialize(m, 0.0);
        return r.state(m, 0.0).P;
    };
    const double Pinf = power(100.0), a = power(0.6*R)/Pinf, b = power(2.0*R)/Pinf;
    check(std::fabs(a - 0.819) < 0.03, fmt("z/R 0.6: P/P_oge %.3f, measured 0.819", a));
    check(std::fabs(b - 0.977) < 0.02, fmt("z/R 2.0: P/P_oge %.3f, measured 0.977", b));
}

static void test_jet()
{
    std::cout<<"jet on the deck"<<std::endl;
    const double W = 9900.0*9.81;
    auto on = [&](double L, double B, double x)
    {
        model m; held(m, 8.0);
        rigid_body d; d.name = "ship"; d.mass = 1e6; d.inertia = Mat3::Identity()*1e8;
        m.add_body(d);
        heli_rotor_settings s = ten_tonnes(8.0, L, B);
        s.deck_body = 1; s.deck_p = Vec3(x, 0, 0);
        heli_rotor r(m, s, nullptr);
        r.initialize(m, 0.0);
        VecX f = VecX::Zero(m.ndof());
        r.eval(m, 0.0, f);
        return VecX(f.segment(6, 6));
    };
    const VecX a = on(1000.0, 1000.0, 0.0);
    check(std::fabs(a(2) + W) < 1e-6*W && std::fabs(a(4)) < 1e-6*W, fmt("a large deck carries the weight of the hovering helicopter: %.0f N of %.0f", -a(2), W));
    const VecX b = on(1000.0, 1000.0, 500.0);
    check(std::fabs(-b(2)/W - 0.5) < 0.02, fmt("half of it over the edge: %.3f", -b(2)/W));
    const VecX c = on(22.0, 13.0, 0.0);
    std::cout<<fmt("        a flight deck of 22 x 13 m: %.3f of the jet", -c(2)/W)<<std::endl;
    check(-c(2)/W > 0.7 && -c(2)/W < 1.0, "a flight deck does not carry all of it");
    // the profile: its integral, its peak
    model m; held(m, 8.0);
    heli_rotor r(m, ten_tonnes(8.0), nullptr);
    double I = 0.0, pm = 0.0, rm = 0.0;
    const double dr = 1e-3;
    for(double x=0.5*dr; x<40.0; x+=dr)
    {
        const double p = r.pressure(x, W);
        I += 2.0*M_PI*x*p*dr;
        if(p > pm) {pm = p; rm = x;}
    }
    check(std::fabs(I/W - 1.0) < 1e-6, "the pressure adds up to the force");
    check(std::fabs(rm/8.18 - 0.75) < 0.01, fmt("largest pressure %.0f Pa at r/R %.2f (measured 0.6 - 0.8)", pm, rm/8.18));
    check(r.pressure(1.75*8.18, W)/pm < 0.02, "nothing left at 1.75 R");
}

static void test_heaving_deck()
{
    std::cout<<"a deck that heaves under a rotor held in place"<<std::endl;
    auto range = [&](double z0, double amp, double period)
    {
        model m; held(m, z0);
        rigid_body d; d.name = "ship"; d.mass = 1e6; d.inertia = Mat3::Identity()*1e8;
        m.add_body(d);
        heli_rotor_settings s = ten_tonnes(z0, 22.0, 18.0);
        s.deck_body = 1;
        heli_rotor r(m, s, nullptr);
        r.initialize(m, 0.0);
        double lo = 1e30, hi = -1e30, up = 0.0, dn = 0.0;
        const double w = 2.0*M_PI/period;
        for(int i=1; i<=4000; ++i)
        {
            const double t = 0.01*i;
            m.bodies[1].x(2) = amp*std::sin(w*t);
            m.bodies[1].v(2) = amp*w*std::cos(w*t);
            r.commit(m, t, 0.01);
            const double T = r.state(m, t).T/(9900.0*9.81);
            if(t > 2.0*period) {lo = std::min(lo, T); hi = std::max(hi, T); if(m.bodies[1].v(2) > 0.95*amp*w) up = T; if(m.bodies[1].v(2) < -0.95*amp*w) dn = T;}
        }
        std::cout<<fmt("        hub %.1f m, heave %.1f m, %.0f s: ", z0, amp, period)<<fmt("thrust %.3f to %.3f of the weight", lo, hi)<<std::endl;
        return std::array<double,4>{lo, hi, up, dn};
    };
    const auto a = range(8.0, 1.0, 8.0);
    check(a[2] > a[3], fmt("more thrust with the deck coming up (%.3f) than going down (%.3f)", a[2], a[3]));
    check(a[1] - a[0] > 0.02 && a[1] - a[0] < 0.4, "a few per cent of the weight");
}

// NACA Report 1154: upper mass on an oleo strut, lower mass on a tyre; the weight held by a lift force
static void test_oleo()
{
    std::cout<<"oleo strut: the drop of a landing gear (the two-mass equations of NACA Report 1154)"<<std::endl;
    const double ft = 0.3048, lb = 4.4482216152605, slug = 14.59390294;
    const double g = 9.81, m1 = 2411.0/32.174*slug, m2 = 131.0/32.174*slug, v0 = 8.86*ft;
    const double Aa = 0.05761*ft*ft, pa0 = 6264.0*lb/(ft*ft), n = 1.12;
    const double Ah = 0.04708*ft*ft, An = 0.0005585*ft*ft, Cd = 0.9, rho = 870.0;
    const double C = rho*Ah*Ah*Ah/(2.0*Cd*Cd*An*An), F0 = pa0*Aa, H = 0.03545*ft*ft*ft/Aa;
    const double kt = 18.5e3*lb/ft, k_stop = 1000.0*F0, stroke = 0.9*H;
    // reference: x1, x2 downwards from the contact, strut locked by its stop until its force exceeds the preload
    auto strut = [&](double s, double sd)
    {
        double F = F0*(s > 0.0 ? std::pow(H/(H - s), n) : 1.0) + C*sd*std::fabs(sd);
        if(s < 0.0) F += k_stop*s*std::max(0.0, 1.0 - 1.5*sd);
        return F;
    };
    double y[4] = {0.0, v0, 0.0, v0};
    auto rhs = [&](const double *u, double *d)
    {
        const double s = u[0] - u[2], sd = u[1] - u[3], F = strut(s, sd), Ft = u[2] > 0.0 ? kt*u[2] : 0.0;
        d[0] = u[1]; d[1] = g - (F + (m1 + m2)*g)/m1;   // the lift on the upper mass holds the weight of both
        d[2] = u[3]; d[3] = g + (F - Ft)/m2;
    };
    const double h = 2.0e-6;
    std::vector<double> sref, Fref;                     // every 0.5 ms
    double Fm = 0.0, sm = 0.0, tF = 0.0;
    for(long i=0; i<=100000; ++i)
    {
        const double Ft = std::max(0.0, kt*y[2]);
        if(i%250 == 0) {sref.push_back(y[0] - y[2]); Fref.push_back(Ft);}
        if(Ft > Fm) {Fm = Ft; tF = i*h;}
        sm = std::max(sm, y[0] - y[2]);
        double k1[4], k2[4], k3[4], k4[4], q[4];
        rhs(y, k1);
        for(int j=0; j<4; ++j) q[j] = y[j] + 0.5*h*k1[j];
        rhs(q, k2);
        for(int j=0; j<4; ++j) q[j] = y[j] + 0.5*h*k2[j];
        rhs(q, k3);
        for(int j=0; j<4; ++j) q[j] = y[j] + h*k3[j];
        rhs(q, k4);
        for(int j=0; j<4; ++j) y[j] += h/6.0*(k1[j] + 2.0*k2[j] + 2.0*k3[j] + k4[j]);
    }
    std::ostringstream s;
    s.precision(12);
    s<<"time dt 0.0005 end 1\nbody top mass "<<m1<<" inertia 100 100 100 cog 0 0 1.5 velocity 0 0 "<<-v0<<"\n"
     <<"body axle mass "<<m2<<" inertia 1 1 1 cog 0 0 0.3 velocity 0 0 "<<-v0<<"\n"
     <<"joint slide prismatic ground top point 0 0 1.5 axis 0 0 1\njoint strut prismatic top axle point 0 0 0.3 axis 0 0 1\n"
     <<"force lift body top F 0 0 "<<(m1 + m2)*g<<"\n"
     <<"oleo leg a top 0 0 1.5 b axle 0 0 0.3 F0 "<<F0<<" gas "<<H<<" stroke "<<stroke<<" n "<<n<<" C "<<C<<"\n"
     <<"contact tyre a axle 0 0 0.3 b ground plane 0 0 0 normal 0 0 1 radius 0.3 k "<<kt<<"\n";
    coral_case c;
    read(c, s.str());
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    oleo &leg = part<oleo>(c, "leg");
    contact_load &tyre = part<contact_load>(c, "tyre");
    double es = 0.0, eF = 0.0, Fc = 0.0, sc = 0.0;
    size_t i = 0;
    const bool ok = run(c, ti, 0.0, 0.2, [&](double)
    {
        ++i;
        double q, qd;
        leg.compression(c.m, q, qd);
        const double F = tyre.normal_force(c.m);
        Fc = std::max(Fc, F); sc = std::max(sc, q);
        es = std::max(es, std::fabs(q - sref[i])); eF = std::max(eF, std::fabs(F - Fref[i]));
    });
    check(ok, "the drop runs through");
    std::cout<<fmt("        ground load %.0f N at %.3f s, stroke %.4f m of the independent integration", Fm, tF, sm)<<std::endl;
    check(std::fabs(Fc/Fm - 1.0) < 0.01, fmt("largest ground load %.0f N against %.0f N", Fc, Fm));
    check(std::fabs(sc/sm - 1.0) < 0.01, fmt("largest stroke %.4f m against %.4f m", sc, sm));
    check(es < 0.01*sm && eF < 0.03*Fm, fmt("all along: stroke within %.2f %%, load within %.2f %%", 100*es/sm, 100*eF/Fm));
}

// a strut that is let go from half its stroke comes to its extension stop
static void test_topping()
{
    std::cout<<"oleo strut: rebound to the extension stop"<<std::endl;
    coral_case c;
    read(c, "time dt 0.005 end 1\ngravity 0 0 0\nbody top mass 3000 inertia 100 100 100 cog 0 0 1.5\nbody axle mass 40 inertia 1 1 1 cog 0 0 0.5\n"
            "joint slide prismatic ground top point 0 0 1.5 axis 0 0 1\njoint strut prismatic top axle point 0 0 0.5 axis 0 0 1\n"
            "oleo leg a top 0 0 1.5 b axle 0 0 0.5 F0 1.2e4 gas 0.322 stroke 0.3 C 2.2e4 C_rebound 6e4 friction 500 L0 1.15\n");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    oleo &leg = part<oleo>(c, "leg");
    double lo = 1.0, s = 0.0, sd = 0.0;
    const bool ok = run(c, ti, 0.0, 2.0, [&](double) {leg.compression(c.m, s, sd); lo = std::min(lo, s);});
    check(ok, "every step converges");
    check(lo > -0.02 && lo < 0.0 && std::fabs(s + 0.001) < 5e-4, fmt("stopped %.1f mm beyond, at rest where the stop holds the preload: %.2f mm", -1e3*lo, -1e3*s));
}

static std::string landing(double amp, double period, const std::string &pilot, const std::string &extra="")
{
    std::ostringstream s;
    s<<"time dt 0.005 end 60\n"
     <<"body ship mass 3.6e6 inertia 8e7 2.4e9 2.4e9 cog 0 0 -5\njoint h prismatic ground ship point 0 0 -5 axis 0 0 1\n"
     <<"drive hv joint h sine "<<amp<<" "<<period<<" k 1e9 c 1e8\n"
     <<"body heli mass 9780 inertia 9000 58000 55000 cog 0 0 7.03\n";
    const char *n[3] = {"l", "r", "t"};
    const double x[3] = {1.35, 1.35, -3.48}, y[3] = {1.38, -1.38, 0.0};
    for(int i=0; i<3; ++i)
        s<<"body w"<<n[i]<<" mass 40 inertia 2 2 2 cog "<<x[i]<<" "<<y[i]<<" 5.33\njoint j"<<n[i]<<" prismatic heli w"<<n[i]<<" point "<<x[i]<<" "<<y[i]<<" 5.33 axis 0 0 1\n"
         <<"oleo o"<<n[i]<<" a heli "<<x[i]<<" "<<y[i]<<" 6.33 b w"<<n[i]<<" "<<x[i]<<" "<<y[i]<<" 5.33 F0 1.1e4 gas 0.33 stroke 0.3 C 2.2e4 C_rebound 6e4 friction 500\n"
         <<"contact t"<<n[i]<<" a w"<<n[i]<<" "<<x[i]<<" "<<y[i]<<" 5.33 b ship plane 0 0 0 normal 0 0 1 size 22 14 along 1 0 0 radius 0.33 k 7e5 exponent 1.1 chi 0.15 mu 0.6 kt 3e5\n";
    s<<"heli_rotor mr body heli hub 0 0 8.9 R 8.18 blades 4 chord 0.527 rpm 258 twist -16 mass 9900 hub_k 2.1e5 deck ship 0 0 0 size 22 14\n"
     <<"deck_pilot p rotor mr foot 0 0 5 spot 0 0 0 wheels tl tr tt "<<pilot<<"\n"<<extra;
    return s.str();
}

static void test_landing(bool blades=false)
{
    std::cout<<"a landing on a deck that heaves 1 m in 9 s"<<(blades ? ", rotor with blades" : "")<<std::endl;
    auto landing = [blades](double a, double T, const std::string &how)
    {
        std::string s = ::landing(a, T, how);
        if(blades)
        {
            const size_t i = s.find("hub_k"), j = s.find(' ', i + 6);
            s.replace(i, j - i, "flap_hinge 0.381 flap_inertia 2050 flap_moment 386 blade_mass 116");
        }
        return s;
    };
    const double W = 9900.0*9.81;
    coral_case c;
    read(c, landing(1.0, 9.0, "hover 5 sink 1 go 15 flat_pitch -2"));
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    deck_pilot &p = part<deck_pilot>(c, "p");
    heli_rotor &r = part<heli_rotor>(c, "mr");
    contact_load *t[3] = {&part<contact_load>(c, "tl"), &part<contact_load>(c, "tr"), &part<contact_load>(c, "tt")};
    double hov = 0.0, tilt = 0.0, end = 0.0;
    int nh = 0;
    std::vector<double> save;
    std::vector<double> x1;
    const bool ok = run(c, ti, 0.0, 40.0, [&](double tt)
    {
        const auto q = r.state(c.m, tt);
        if(tt > 5.0 && tt < 15.0) {hov += q.T; ++nh;}
        tilt = std::max(tilt, std::acos(std::min(1.0, c.m.body(1).R(2,2))));
        if(std::fabs(tt - 17.0) < 1e-6) {c.m.save_state(save); ti.save_state(save);}
        end = t[0]->normal_force(c.m) + t[1]->normal_force(c.m) + t[2]->normal_force(c.m) + r.state(c.m, tt).T;
    });
    check(ok, "runs through");
    check(p.phase() == 3 && p.touch_time() > 18.0 && p.touch_time() < 26.0, fmt("on the deck at %.2f s with %.2f m/s", p.touch_time(), p.touch_speed()));
    check(p.touch_speed() > 0.0 && p.touch_speed() < 2.2, "within the sink speed plus the deck's");
    check(std::fabs(hov/nh/W - 1.0) < 0.02, fmt("mean thrust in the hover %.3f of the weight", hov/nh/W));
    check(tilt < 0.1, fmt("largest tilt %.1f deg", tilt*180.0/M_PI));
    const double ad = std::pow(2.0*M_PI/9.0, 2);        // the deck's acceleration
    check(std::fabs(end/W - 1.0) < ad/9.81 + 0.02, fmt("at rest: wheels and rotor carry %.3f of the weight", end/W));
    check(p.largest_load() > W && p.largest_load() < 5.0*W, fmt("largest load of the wheels %.2f times the weight", p.largest_load()/W));
    x1.assign(c.m.body(1).x.data(), c.m.body(1).x.data() + 3);
    // the same from 17 s on
    coral_case d;
    read(d, landing(1.0, 9.0, "hover 5 sink 1 go 15 flat_pitch -2"));
    timeint tj(d.run.ti);
    tj.initialize(d.m, 0.0);
    size_t k = 0;
    const bool rd = d.m.load_state(save, k) && tj.load_state(d.m, save, k);
    bool ok2 = rd;
    for(int i=3400; ok2 && i<8000; ++i) ok2 = tj.step(d.m, i*d.run.dt, d.run.dt);
    double e = 0.0;
    for(int i=0; i<3; ++i) e = std::max(e, std::fabs(d.m.body(1).x(i) - x1[i]));
    check(ok2 && e == 0.0, fmt("restart in the descent: difference at the end %.1e m", e));
}

// a wake with du = c + G x (over U_f), the same at nt times but for the factor 1 + 0.1 i
static air_wake linear_wake(const Vec3 &c, const Mat3 &G, int nt=1)
{
    air_wake w("w");
    w.nx = 21; w.ny = 17; w.nz = 11; w.nt = nt;
    w.dx = 2.0; w.dy = 2.5; w.dz = 2.0; w.dt = 0.5; w.U_f = 10.0;
    w.x0 = -20.0; w.y0 = -20.0; w.z0 = 0.0;
    w.data.resize(size_t(3)*w.nx*w.ny*w.nz*nt);
    size_t j = 0;
    for(int l=0; l<nt; ++l)
        for(int k=0; k<w.nz; ++k)
            for(int i=0; i<w.ny; ++i)
                for(int h=0; h<w.nx; ++h)
                {
                    const Vec3 u = (1.0 + 0.1*l)*(c + G*Vec3(w.x0 + h*w.dx, w.y0 + i*w.dy, w.z0 + k*w.dz));
                    for(int d=0; d<3; ++d) w.data[j++] = float(u(d));
                }
    return w;
}

static void test_wake()
{
    std::cout<<"air wake of the ship"<<std::endl;
    const double U = 14.0, deg = M_PI/180.0;
    Mat3 G;
    G << 0.01, -0.004, 0.02, 0.003, 0.002, -0.006, -0.012, 0.008, 0.005;
    const Vec3 c0(-0.3, 0.1, -0.05);
    // file, place, interpolation: a ship that has moved and turned carries it along
    air_wake a = linear_wake(c0, G, 4);
    std::string msg;
    const std::string file = "/tmp/coral_heli_test.wake";
    air_wake w("w");
    const bool io = a.write(file, msg) && w.read(file, msg) && w.data == a.data && w.nt == 4 && w.U_f == 10.0;
    model m;
    rigid_body b;
    b.name = "ship"; b.mass = 1e6; b.inertia = Mat3::Identity();
    m.add_body(b);
    const Vec3 along(std::cos(0.5), std::sin(0.5), 0.0);
    w.place(m, 0, Vec3(1.0, 2.0, 3.0), along, Vec3::UnitZ(), U, 0.35, 0.0);
    Mat3 Q;
    Q.col(0) = along; Q.col(1) = Vec3::UnitZ().cross(along); Q.col(2) = Vec3::UnitZ();
    rigid_body &s = m.bodies[0];
    s.x = Vec3(5.0, -7.0, 1.0);
    s.R = (Eigen::AngleAxisd(0.4, Vec3::UnitZ())*Eigen::AngleAxisd(0.2, Vec3::UnitX())).toRotationMatrix();
    double e = 0.0;
    for(int i=0; i<200; ++i)
    {
        const Vec3 q(-19.9 + 0.199*i, 19.9 - 0.198*i, 0.05 + 0.099*i);
        const double t = 0.07*i, tau = std::fmod((t + 0.35)*U/10.0, 2.0)/0.5;
        const double f = tau < 3.0 ? 1.0 + 0.1*tau : 1.3 - 0.3*(tau - 3.0);        // the last level goes over into the first
        const Vec3 u = w.velocity(m, s.x + s.R*(Vec3(1.0, 2.0, 3.0) + Q*q), t), x = U*f*(s.R*Q*(c0 + G*q));
        e = std::max(e, (u - x).norm());
    }
    check(io && e < 2e-5, fmt("file read back; a linear field on a ship that has moved and turned: within %.1e m/s", e));
    w.place(m, 0, s.x, s.R.col(0), s.R.col(2), U, 0.0, 4.0);
    check(w.velocity(m, s.x + s.R*Vec3(20.1, 0, 5), 0.0).norm() == 0.0 && std::fabs(w.velocity(m, s.x + s.R*Vec3(18, 0, 10), 0.0).norm()/U/(c0 + G*Vec3(18, 0, 10)).norm() - 0.5) < 1e-6,
          "nothing beyond the grid, half of it 2 m inside with a taper of 4 m");

    // the rotor: the same velocity all over the disc, as a wind of that velocity
    struct breeze : wind_inflow
    {
        Vec3 u;
        Vec3 velocity(const Vec3&, double) const override {return u;}
        double hub_speed(double) const override {return u.norm();}
    };
    auto result = [&](const Vec3 &c, const Mat3 &g, std::shared_ptr<const wind_inflow> wind, bool with, double &Th)
    {
        model q; held(q, 10.0);
        rigid_body sh; sh.name = "ship"; sh.mass = 1e6; sh.inertia = Mat3::Identity();
        q.add_body(sh);
        air_wake f = linear_wake(c, g);
        f.place(q, 1, Vec3::Zero(), Vec3::UnitX(), Vec3::UnitZ(), U, 0.0, 0.0);
        heli_rotor_settings st = ten_tonnes(10.0, -1.0);
        st.hub_k = 2.1e5;
        if(with) st.wake = &f;
        heli_rotor r(q, st, wind);
        r.set_steady(q, 0.0, 10.0*deg);
        const auto o = r.state(q, 0.0);
        VecX F = VecX::Zero(6*(int)q.bodies.size());
        r.eval(q, 0.0, F);
        Th = F(4);                                  // moment about the y axis of the fuselage
        return o;
    };
    double M0, M1;
    auto br = std::make_shared<breeze>();
    br->u = Vec3(-8.0, 2.0, 0.6);
    const auto q0 = result(Vec3::Zero(), Mat3::Zero(), br, false, M0), q1 = result(br->u/U, Mat3::Zero(), nullptr, true, M1);
    check(std::fabs(q1.T/q0.T - 1.0) < 1e-6 && std::fabs(q1.tf) + std::fabs(q1.tl) < 1e-9, fmt("the same velocity all over the disc: thrust %.0f N, with a wind of it %.0f N", q1.T, q0.T));

    // upwash that rises ahead and to the left: against a hinged blade in the time domain,
    // beta'' + W^2 beta = n W int r (W r)(w - r beta')/(W R) dr: the forcing and the damping have the same weight over the radius
    Mat3 K = Mat3::Zero();
    K(2, 0) = 0.05; K(2, 1) = -0.03;                // [1/m] of U: 0.7 and -0.42 m/s per metre
    const auto q2 = result(Vec3::Zero(), K, nullptr, true, M1);
    const double W = 258.0*M_PI/30.0, n = 0.7*W, dt = 1e-5;
    double be = 0.0, bd = 0.0, sf = 0.0, sl = 0.0, tt = 0.0;
    const int N = int(std::lround(2.0*M_PI/W/dt)), rev = 40;
    for(int i=0; i<rev*N; ++i)
    {
        const double psi = W*tt;                    // from ahead, to the left
        const double slope = U*(0.05*std::cos(psi) - 0.03*std::sin(psi));
        bd += dt*(n*(slope - bd) - W*W*be);
        be += dt*bd;
        tt += dt;
        if(i >= (rev - 1)*N) {sf += -2.0*be*std::cos(W*tt)/N; sl += -2.0*be*std::sin(W*tt)/N;}   // the disc's tilt forward and to the left
    }
    check(std::hypot(q2.tf - sf, q2.tl - sl) < 0.01*std::hypot(sf, sl) && q2.tf < 0.0 && q2.tl < 0.0,
          fmt("upwash ahead and to the right: tilt forward %.3f, to the left %.3f deg; blade in the time domain %.3f, %.3f", q2.tf/deg, q2.tl/deg, sf/deg, sl/deg));
    // from the file of a case; it takes a rotor that comes after it
    coral_case d;
    const std::string bs = "body heli mass 9900 inertia 9000 58000 55000 cog 0 0 8.1\nbody ship mass 1e6 inertia 1e6 1e6 1e6\n";
    const std::string ro = "heli_rotor r body heli hub 0 0 10 R 8.18 blades 4 chord 0.527 rpm 258 wake w\n";
    a = linear_wake(Vec3(-0.5, 0.0, -0.1), Mat3::Zero());
    a.write(file, msg);
    read(d, bs + "air_wake w body ship file " + file + " at 0 0 0 U 10 taper 0\n" + ro);
    const Vec3 uw = part<heli_rotor>(d, "r").state(d.m, 0.0).uw;
    check((uw - Vec3(-5.0, 0.0, -1.0)).norm() < 1e-6, fmt("keyword air_wake: %.2f %.2f %.2f m/s over the disc", uw(0), uw(1), uw(2)));
    check(throws(bs + ro).find("no air_wake 'w'") != std::string::npos, "a rotor in a wake that is not there");
    check(throws(bs + "air_wake w body ship file /tmp/none.wake at 0 0 0 U 10\n").find("cannot open") != std::string::npos, "a file that is not there");
    std::remove(file.c_str());
}

static heli_blade_settings blade_data()
{
    heli_blade_settings s;
    s.N = 4; s.R = 8.18; s.chord = 0.527; s.omega = 258.0*M_PI/30.0; s.twist = -16.0*M_PI/180.0;
    s.e = 0.381; s.I = 2050.0; s.S = 386.0; s.m = 116.0;
    return s;
}

static void test_blades()
{
    std::cout<<"blades"<<std::endl;
    const double deg = M_PI/180.0;
    const heli_blades::air still = [](const Vec3&, double) {return Vec3(0.0, 0.0, 0.0);};
    // without air, a hub in any motion: force and moment against the momentum of the blades, by differences in time
    {
        heli_blade_settings s = blade_data();
        s.rho = 1.0e-12; s.k = 3.0e4;
        const heli_blades b(s);
        const Vec3 g(0.0, 0.0, -9.81);
        const Vec3 wb(0.3, -0.5, 0.2), ab(0.4, 0.7, -0.3);              // body frame: w = wb + ab t
        auto rot = [&](double t) {const Vec3 q = wb*t + 0.5*ab*t*t; return Mat3(Eigen::AngleAxisd(q.norm(), q.normalized()).toRotationMatrix());};
        // near t = 0.4 with the turning measured there, from differences of the rotation itself
        const double t0 = 0.4, h = 1.0e-4;
        auto pos = [&](double t) {return Vec3(1.0*std::sin(2.0*t), 0.7*std::cos(3.0*t), 2.0*t*t);};
        auto spin = [&](double t) {const Mat3 W = (rot(t + h) - rot(t - h))/(2.0*h)*rot(t).transpose(); return Vec3(W(2,1), W(0,2), W(1,0));};
        auto hub = [&](double t)
        {
            heli_hub k;
            k.p = pos(t); k.v = (pos(t + h) - pos(t - h))/(2.0*h); k.a = (pos(t + h) - 2.0*pos(t) + pos(t - h))/(h*h);
            k.w = spin(t); k.wd = (spin(t + h) - spin(t - h))/(2.0*h); k.g = g;
            const Mat3 R = rot(t);
            k.f = R.col(0); k.l = R.col(1); k.n = R.col(2);
            return k;
        };
        heli_blade_state q;
        q.t = t0; q.psi = 0.7;
        for(int j=0; j<4; ++j) {q.b[j] = 0.05*(j + 1)*(j%2 ? 1 : -1); q.bd[j] = 1.0 - 0.6*j;}
        const heli_blade_loads L = b.loads(q, hub(t0), 0.0, 0.0, 0.0, still);
        // the blades as two masses each with the same m, S, I about the hinge
        const double l = s.I/s.S, m1 = s.S/l;
        const double d = 1.0e-4;
        heli_blade_state q1 = b.advance(q, t0 + 1.0e-3*d, hub(t0), 0.0, 0.0, 0.0, still), q0 = q;
        // backwards: the flap angles from the acceleration
        for(int j=0; j<4; ++j)
        {
            const double dd = (q1.bd[j] - q.bd[j])/(1.0e-3*d);
            q0.b[j] = q.b[j] - d*q.bd[j] + 0.5*d*d*dd;
            q1.b[j] = q.b[j] + d*q.bd[j] + 0.5*d*d*dd;
        }
        q1.t = t0 + d; q0.t = t0 - d; q0.psi = q.psi - s.omega*d; q1.psi = q.psi + s.omega*d;
        auto place = [&](const heli_blade_state &x, int j, double r)
        {
            const Mat3 R = rot(x.t);
            const double p = x.psi + 0.5*M_PI*j;
            const Vec3 er = R*Vec3(std::cos(p), std::sin(p), 0.0);
            return Vec3(pos(x.t) + s.e*er + r*(std::cos(x.b[j])*er + std::sin(x.b[j])*R.col(2)));
        };
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();
        const Vec3 a = hub(t0).a;
        for(int j=0; j<4; ++j)
            for(int i=0; i<2; ++i)
            {
                const double r = i ? l : 0.0, mm = i ? m1 : s.m - m1;
                const Vec3 ap = (place(q1, j, r) - 2.0*place(q, j, r) + place(q0, j, r))/(d*d);
                F -= mm*(ap - a);
                M -= mm*(place(q, j, r) - pos(t0)).cross(ap - g);
            }
        const Vec3 n = rot(t0).col(2);
        M -= M.dot(n)*n;
        check((L.F - F).norm() < 1e-3*F.norm() && (L.M - M).norm() < 1e-3*M.norm(),
              fmt("no air, the hub in any motion: force %.0f N within %.1e, moment %.0f N m within %.1e of the change of momentum", F.norm(), (L.F - F).norm()/F.norm(), M.norm(), (L.M - M).norm()/M.norm()));
    }
    // hover: against the disc
    model m; held(m, 100.0);
    heli_rotor_settings s = ten_tonnes(100.0, -1.0);
    heli_rotor disc(m, s, nullptr);
    disc.initialize(m, 0.0);
    s.flap_e = 0.381; s.flap_I = 2050.0; s.flap_S = 386.0; s.flap_m = 116.0;
    heli_rotor r(m, s, nullptr);
    r.initialize(m, 0.0);
    const auto q = r.state(m, 0.0), p = disc.state(m, 0.0);
    check(std::fabs(q.T/p.T - 1.0) < 1e-5 && std::fabs(q.vi/p.vi - 1.0) < 1e-3 && std::fabs(q.P/p.P - 1.0) < 0.01 && std::fabs(r.controls().theta - disc.controls().theta) < 0.2*deg,
          fmt("hover: induced velocity %.2f m/s (disc %.2f), power %.0f kW (disc %.0f)", q.vi, p.vi, q.P/1e3, p.P/1e3));
    double co, a, b;
    r.blades()->disc(q.b, co, a, b);
    // coning: thrust at 0.75 R or so against the centrifugal force
    const double Om = s.omega, est = (9900.0*9.81/4.0*(0.73*8.18 - 0.381) - 386.0*9.81)/(2050.0*Om*Om*std::pow(r.blades()->flap_frequency(), 2));
    check(std::fabs(co/est - 1.0) < 0.05, fmt("coning %.2f deg, by hand %.2f; flap frequency %.4f per turn", co/deg, est/deg, r.blades()->flap_frequency()));
    // the pilot asks for 3 deg forward, 1 to the left
    heli_controls c = r.controls();
    c.fwd = 3.0*deg; c.left = 1.0*deg;
    r.command = c;
    double t = 0.0;
    for(int i=0; i<600; ++i) {t += 0.005; r.commit(m, t, 0.005);}
    const auto u = r.state(m, t);
    const double K = r.blades()->hub_stiffness();
    check(std::hypot(u.tf - c.fwd, u.tl - c.left) < 0.03*3.0*deg, fmt("tilt asked for 3 and 1 deg: %.2f and %.2f", u.tf/deg, u.tl/deg));
    check(std::fabs(u.M(1)/(K*u.tf) - 1.0) < 0.15 && std::fabs(u.F(0)/(u.T*u.tf) - 1.0) < 0.05,
          fmt("its hub moment %.0f N m (stiffness of the hinges %.0f), pull forward %.0f N (thrust times tilt %.0f)", u.M(1), K*u.tf, u.F(0), u.T*u.tf));
    // hinges at the shaft: an upwash with a slope over the disc tilts it by slope over rotor speed
    {
        heli_blade_settings bs = blade_data();
        bs.e = 0.0;
        const heli_blades bl(bs);
        heli_hub k;
        k.g = Vec3(0, 0, -9.81);
        const heli_blades::air up = [](const Vec3 &x, double) {return Vec3(0.0, 0.0, 0.7*x(0) - 0.42*x(1));};
        heli_blade_state x;
        x.v0 = 13.0;
        for(int i=0; i<2000; ++i) {k.vG = x.v0; x = bl.advance(x, x.t + 0.005, k, 11.0*deg, 0.0, 0.0, up);}
        bl.disc(x, co, a, b);
        const double f = -0.42/bs.omega, l = -0.7/bs.omega;
        check(std::hypot(a - f, b - l) < 0.02*std::hypot(f, l), fmt("an upwash that differs over the disc: tilt %.3f, %.3f deg, slope over rotor speed %.3f, %.3f", a/deg, b/deg, f/deg, l/deg));
        // one step of 24 deg against 24 of 1 deg
        heli_blade_state x1 = bl.advance(x, x.t + 24.0*deg/bs.omega, k, 13.0*deg, 0.02, 0.0, still), x2 = x;
        for(int i=0; i<24; ++i) x2 = bl.advance(x2, x2.t + deg/bs.omega, k, 13.0*deg, 0.02, 0.0, still);
        double e = 0.0;
        for(int j=0; j<4; ++j) e = std::max(e, std::fabs(x1.b[j] - x2.b[j]));
        check(e < 1e-5, fmt("steps of 6 deg against 1 deg: flap angles within %.1e deg", e/deg));
    }
    // a model rotor in a wind tunnel, no cyclic pitch, C_T/sigma 0.08, shaft 1 deg forward
    {
        heli_blade_settings h;
        h.N = 4; h.R = 0.8321; h.chord = 0.05822; h.omega = 1574.0*M_PI/30.0; h.twist = -9.14*deg;
        h.e = 0.01905; h.I = 0.03362; h.S = 0.0677; h.m = 0.25; h.cut = 0.192;
        const heli_blades bl(h);
        const double sg = 4*h.chord/(M_PI*h.R), A = M_PI*h.R*h.R, V = h.omega*h.R, T = 0.08*sg*h.rho*A*V*V;
        heli_hub k;
        k.g = Vec3(0, 0, -9.81);
        k.n = Vec3(std::sin(deg), 0.0, std::cos(deg)); k.f = Vec3(std::cos(deg), 0.0, -std::sin(deg));
        k.v = k.V = Vec3(0.08*V, 0.0, 0.0);
        double th = 8.0*deg, Tm = 0.0;
        heli_blade_state x;
        x.v0 = 6.0;
        const double turn = 2.0*M_PI/h.omega;
        for(int it=0; it<12; ++it)
        {
            for(int i=0; i<300; ++i) x = bl.advance(x, x.t + turn/20, k, th, 0.0, 0.0, still);
            Tm = a = b = 0.0;
            for(int i=0; i<40; ++i)
            {
                x = bl.advance(x, x.t + turn/40, k, th, 0.0, 0.0, still);
                double f, l;
                bl.disc(x, co, f, l);
                a += f/40; b += l/40;
                Tm += bl.loads(x, k, th, 0.0, 0.0, still).T/40;
            }
            th += (T - Tm)/(0.6*h.rho*A*V*V*sg*h.a/6.0);
        }
        check(std::fabs(Tm/T - 1.0) < 1e-3 && -b/deg > 2.0 && -b/deg < 3.4, fmt("wind tunnel, advance ratio 0.08: disc %.2f deg to the advancing side; measured 3.4, uniform inflow 0.4; back %.2f deg", -b/deg, -a/deg));
    }
    // input
    const std::string body = "body heli mass 9900 inertia 9000 58000 55000 cog 0 0 8.1\n";
    check(throws(body + "heli_rotor r body heli hub 0 0 10 R 8.18 blades 2 chord 0.527 rpm 258 flap_hinge 0.3 flap_inertia 2000\n").find("3 to 8 blades") != std::string::npos, "two blades are refused");
    check(throws(body + "heli_rotor r body heli hub 0 0 10 R 8.18 blades 4 chord 0.527 rpm 258 flap_hinge 0.3 flap_inertia 2000 hub_k 1e5\n").find("leave it out") != std::string::npos, "hub_k beside flap_hinge is refused");
}

// a landing with one wheel first: the deck leans to starboard and goes on leaning; the stick follows the deck or goes to neutral
static void test_level()
{
    std::cout<<"on a deck that rolls"<<std::endl;
    double lean[2], off[2], e = 0.0;
    std::vector<double> save;
    Vec3 x1 = Vec3::Zero();
    for(int l=0; l<2; ++l)
    {
        std::string s = landing(1.0, 9.0, std::string("hover 5 sink 1.8 go 15 flat_pitch 0") + (l ? " level 1" : ""));
        const std::string h = "joint h prismatic ground ship point 0 0 -5 axis 0 0 1\ndrive hv joint h sine 1 9 k 1e9 c 1e8\n";
        const size_t i = s.find(h);
        if(i == std::string::npos) {check(false, "the case"); return;}
        s.replace(i, h.size(), "joint h revolute ground ship point 0 0 -5 axis 1 0 0\ndrive hv joint h sine 0.14 8 k 1e12 c 1e11 rotational\n");
        const size_t a = s.find("hub_k"), b = s.find(' ', a + 6);
        s.replace(a, b - a, "flap_hinge 0.381 flap_inertia 2050 flap_moment 386 blade_mass 116");
        coral_case c;
        read(c, s);
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        deck_pilot &p = part<deck_pilot>(c, "p");
        lean[l] = off[l] = 0.0;
        const bool ok = run(c, ti, 0.0, 28.0, [&](double tt)
        {
            if(l && std::fabs(tt - 18.5) < 1e-6) {c.m.save_state(save); ti.save_state(save);}
            if(p.touch_time() < 0.0) return;
            // the shaft against the deck's normal
            lean[l] = std::max(lean[l], std::acos(std::min(1.0, c.m.body(1).R.col(2).dot(c.m.body(0).R.col(2)))));
            if(!(part<contact_load>(c, "tl").normal_force(c.m) > 0.0) || !(part<contact_load>(c, "tr").normal_force(c.m) > 0.0)) off[l] += c.run.dt;
        });
        check(ok && p.phase() == 3, fmt(l ? "stick follows the deck: largest angle to it %.1f deg, a main wheel off the deck for %.2f s; on the deck at %.2f s" :
                                            "stick to neutral: largest angle to the deck %.1f deg, a main wheel off the deck for %.2f s; on the deck at %.2f s", lean[l]*180.0/M_PI, off[l], p.touch_time()));
        if(!l) continue;
        x1 = c.m.body(1).x;
        coral_case d;
        read(d, s);
        timeint tj(d.run.ti);
        tj.initialize(d.m, 0.0);
        size_t k = 0;
        bool ok2 = d.m.load_state(save, k) && tj.load_state(d.m, save, k);
        for(int q=3700; ok2 && q<5600; ++q) ok2 = tj.step(d.m, q*d.run.dt, d.run.dt);
        e = ok2 ? (d.m.body(1).x - x1).norm() : 1.0;
    }
    check(lean[1] < lean[0] && off[1] < off[0], "the stick that follows keeps it closer to the deck");
    check(e == 0.0, fmt("restart: difference at the end %.1e m", e));
}

static void test_quiet()
{
    std::cout<<"waiting for a quiet deck"<<std::endl;
    // a beat of two heaves: 0.7 m at 8 s and 0.7 m at 10 s, quiet around 20 s
    coral_case c;
    read(c, landing(0.0, 9.0, "hover 5 sink 1 go 3 quiet 3 2 0.45 5 flat_pitch -2"));
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    deck_pilot &p = part<deck_pilot>(c, "p");
    run(c, ti, 0.0, 6.0);
    check(p.phase() == 2, "a deck at rest: down after the 5 s that have to be quiet");
    coral_case d;
    read(d, landing(1.0, 8.0, "hover 5 sink 1 go 3 quiet 3 2 0.45 5 flat_pitch -2"));
    timeint tj(d.run.ti);
    tj.initialize(d.m, 0.0);
    run(d, tj, 0.0, 25.0);
    check(part<deck_pilot>(d, "p").phase() == 1, "a deck at 0.79 m/s: still waits after 25 s");
}

static void test_input()
{
    std::cout<<"input errors"<<std::endl;
    const std::string b = "body heli mass 9900 inertia 1 1 1 cog 0 0 5\nbody ship mass 1e6 inertia 1 1 1\n";
    check(throws(b + "heli_rotor r body heli hub 0 0 7 R 8 blades 4 chord 0.5 rpm 258 deck ship 0 0 0\n").find("size") != std::string::npos, "deck without size");
    check(throws(b + "heli_rotor r body nobody hub 0 0 7 R 8 blades 4 chord 0.5 rpm 258\n").find("line 3") != std::string::npos, "unknown body, with its line");
    check(throws(b + "oleo o a heli 0 0 5 b ship 0 0 0 F0 1e4 gas 0.2 stroke 0.3 C 1\n").find("gas column") != std::string::npos, "gas column shorter than the stroke");
    check(throws(b + "deck_pilot p rotor r foot 0 0 1 spot 0 0 0 wheels w\n").find("no heli_rotor") != std::string::npos, "pilot without a rotor");
}

int main()
{
    std::cout<<"coral_heli_test"<<std::endl;
    test_hover();
    test_ground();
    test_jet();
    test_heaving_deck();
    test_oleo();
    test_topping();
    test_wake();
    test_blades();
    test_landing();
    test_landing(true);
    test_level();
    test_quiet();
    test_input();
    std::cout<<(nfail==0 ? "all passed" : "FAILED")<<std::endl;
    return nfail==0 ? 0 : 1;
}
