// Standalone tests of REEF3D::CORAL's lines that touch each other and lie in each other's wake
// (src/coral/mooring/coral_mooring_contact.cpp): no MPI, no REEF3D.
// Build and run: ./coral_tests.sh (or as described in coral_test.cpp, with all folders except reef3d/ and app/)
//
// Tests: two crossed strings pressed together, statically, against the force by hand; a line that lies along another one; two free pipes that
// collide, crosswise and side by side: momentum, energy, the speeds they exchange, none goes through the other; the force while the place of the
// contact moves over the nodes; friction; the velocity behind a line (Huse); two risers in a current: the static shape against an
// independent solution, the downstream one moves up to the other; the pull into the wake; restart; the input keywords.
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/io/coral_input.h"
#include"coral/mooring/coral_mooring.h"
#include<cmath>
#include<cstdio>
#include<iostream>
#include<sstream>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static mooring_end at(double x, double y, double z)
{
    mooring_end e;
    e.p = Vec3(x, y, z);
    return e;
}
static mooring_props string(double L, double d, double mass, double EA)
{
    // no water
    mooring_props p;
    p.L = L; p.d = d; p.mass = mass; p.EA = EA;
    p.Cdn = p.Cdt = p.Can = 0.0;
    p.kb = p.cb = 0.0;
    p.rho = 1.0e-6;
    return p;
}
static line_contact touch(int a, int b)
{
    line_contact c;
    c.name = "c";
    c.pairs = {{a, b}};
    return c;
}

// access to the state
struct lines : public mooring_system
{
    using mooring_system::mooring_system;
    void speed(int k, const Vec3 &v)
    {
        for(int i=0; i<=lines_[k].N; ++i) v_[lines_[k].off+i] = v;
        for(int e=0; e<2; ++e) if(lines_[k].pt[e] >= 0) v_[points_[lines_[k].pt[e]].idx] = v;
    }
    Vec3 momentum(int k) const
    {
        const line_t &L = lines_[k];
        Vec3 s = Vec3::Zero();
        for(int i=0; i<=L.N; ++i) s += (i==0 || i==L.N ? 0.5 : 1.0)*L.p.mass*L.l*v_[L.off+i];
        return s;
    }
    double energy(int k) const
    {
        const line_t &L = lines_[k];
        double s = 0.0;
        for(int i=0; i<=L.N; ++i) s += 0.5*(i==0 || i==L.N ? 0.5 : 1.0)*L.p.mass*L.l*v_[L.off+i].squaredNorm();
        for(int i=0; i<L.N; ++i) {const double e = (r_[L.off+i+1] - r_[L.off+i]).norm()/L.l - 1.0; if(e > 0.0) s += 0.5*L.p.EA*e*e*L.l;}
        return s;
    }
    Vec3 cf(int k) const {Vec3 s = Vec3::Zero(); for(const Vec3 &x : lines_[k].Cf) s += x; return s;}
};

static void test_static()
{
    std::cout<<"lines pressed together"<<std::endl;
    {
        // two strings across each other, their axes 0.05 m apart, 0.2 m thick, tension about 1e5 N; off the middle of a segment
        model m;
        m.gravity.setZero();
        lines s(m, nullptr, Vec3::Zero(), "s");
        const double T = 1.0e5, EA = 1.0e8, L = 20.0/(1.0 + T/EA);
        s.add_line(m, "a", at(-10, 0.3, 0), at(10, 0.3, 0), string(L, 0.2, 20.0, EA), 21);
        s.add_line(m, "b", at(0.13, -10, 0.05), at(0.13, 10, 0.05), string(L, 0.2, 20.0, EA), 20);
        line_contact c = touch(0, 1);
        c.k = 1.0e6;
        s.add_contact(c);
        check(s.equilibrium(m, 0.0), "static solution");
        s.initialize(m, 0.0);
        s.commit(m, 0.01, 0.01);
        const double g = s.contact(0).gap, F = s.contact(0).F;
        // F = k (-g)/(1 - (-g)/R); each string deflects by F x (L - x)/(T L), T of the converged lines
        const double Fc = 1.0e6*(-g)/(1.0 + g/0.2);
        const double Ta = s.line_tension(0, 0), Tb = s.line_tension(1, 0);
        // (a load between two nodes: the corner of the string is cut off, u (1 - u) l of the segment)
        const double la = 20.0/21.0, ua = 10.13/la - 10.0;
        const double open = F*((10.13*9.87/20.0 - ua*(1.0 - ua)*la)/Ta + (10.3*9.7/20.0 - 0.3*0.7)/Tb);
        check(std::fabs(F/Fc - 1.0) < 1e-6, fmt("force %.6g N of the gap %.4g m", F, g));
        check(std::fabs(open + (-g) - 0.15) < 1e-3, fmt("the strings give way by %.5f m of 0.15 - %.5f m", open, -g));
        check((s.cf(0) + s.cf(1)).norm() < 1e-9*F, "equal and opposite");
    }
    {
        // a heavy line on a light one, along each other, 2 m and 2.13 m segments: the lower line carries the weight of both
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        lines s(m, nullptr, Vec3::Zero(), "s");
        const double T = 2.0e5, EA = 1.0e8, L = 32.0/(1.0 + T/EA);
        s.add_line(m, "low", at(0, 0, 0), at(32, 0, 0), string(L, 0.1, 5.0, EA), 16);
        // the upper one slack, its ends above the other's
        mooring_props p = string(31.95, 0.1, 40.0, 1.0e8);
        s.add_line(m, "up", at(0.1, 0, 0.12), at(31.9, 0, 0.12), p, 15);
        s.add_contact(touch(0, 1));
        const bool ok = s.equilibrium(m, 0.0);
        s.initialize(m, 0.0);
        const Vec3 f0 = s.cf(0), f1 = s.cf(1);
        Vec3 Fa, Fb, Ga, Gb;
        s.line_end_forces(0, Fa, Fb);
        s.line_end_forces(1, Ga, Gb);
        const double W = (5.0*L + 40.0*31.95)*9.81;
        check(ok && std::fabs((Fa + Fb + Ga + Gb)(2)/W + 1.0) < 1e-6, fmt("a line along another one: the ends hold %.6g N of %.6g N", -(Fa + Fb + Ga + Gb)(2), W));
        check((f0 + f1).norm() < 1e-9*W && f1(2) > 0.5*40.0*31.95*9.81, fmt("the lower one carries %.4g N of the %.4g N of the upper one", f1(2), 40.0*31.95*9.81));
    }
}

static void test_collision()
{
    std::cout<<"lines that collide"<<std::endl;
    // free lines (their ends are points without mass); stretched a little so that they stay straight
    for(int k=0; k<3; ++k)
    {
        model m;
        m.gravity.setZero();
        lines s(m, nullptr, Vec3::Zero(), "s");
        s.set_static_start(false);
        const double v0 = k==2 ? 30.0 : 1.0;
        // 0: crosswise, 1: side by side, 2: side by side and fast
        const Vec3 A0(-5, 0, 0), A1(5, 0, 0), B0 = k==0 ? Vec3(0.2, -5, 0.15) : Vec3(-4.4, 0, 0.15), B1 = k==0 ? Vec3(0.2, 5, 0.15) : Vec3(5.6, 0, 0.15);
        mooring_end a0, a1, b0, b1;
        a0.point = s.add_point("a0", A0, mooring_point_props());
        a1.point = s.add_point("a1", A1, mooring_point_props());
        b0.point = s.add_point("b0", B0, mooring_point_props());
        b1.point = s.add_point("b1", B1, mooring_point_props());
        s.add_line(m, "a", a0, a1, string(10.0, 0.1, 10.0, 1.0e7), 10);
        s.add_line(m, "b", b0, b1, string(10.0, 0.1, 10.0, 1.0e7), 10);
        line_contact c = touch(0, 1);
        c.c = 0.0;
        if(k==2) c.k = 1.0e6;
        s.add_contact(c);
        s.speed(1, Vec3(0, 0, -v0));
        s.initialize(m, 0.0);
        const double E0 = s.energy(0) + s.energy(1);
        const Vec3 P0 = s.momentum(0) + s.momentum(1);
        double pen = 0.0;
        const double h = k==2 ? 5e-4 : 0.01, T = k==2 ? 0.05 : 0.6;
        const int n = (int)std::lround(T/h);
        for(int i=1; i<=n; ++i) {s.commit(m, i*h, h); pen = std::min(pen, s.contact(0).gap);}
        const Vec3 P1 = s.momentum(0) + s.momentum(1);
        const double E1 = s.energy(0) + s.energy(1);
        const char *w = k==0 ? "crosswise" : k==1 ? "side by side" : "at 30 m/s";
        check(s.contact(0).hits >= 1 && std::fabs(s.contact(0).v/v0 - 1.0) < (k==0 ? 0.4 : 0.01) && (P1 - P0).norm() < 1e-9*P0.norm(), std::string(w) + fmt(": they met at %.3g m/s, momentum off by %.1g of %.3g kg m/s", s.contact(0).v, (P1 - P0).norm(), P0.norm()));
        check(std::fabs(E1/E0 - 1.0) < 0.01, std::string(w) + fmt(": energy %.6g -> %.6g J, pressed in %.3g m", E0, E1, -pen));
        const double za = s.momentum(0)(2)/100.0, zb = s.momentum(1)(2)/100.0;
        if(k > 0) check(za < -0.85*v0 && std::fabs(zb) < 0.15*v0, std::string(w) + fmt(": they exchange their speeds: %.3f and %.3f m/s", za, zb));
        const auto A = s.line_nodes(0), B = s.line_nodes(1);
        bool above = true;
        for(int i=0; i<=10; ++i) above = above && (k==0 || B[i](2) > A[i](2));
        if(k==0) {const Vec3 a = 0.5*(A[5] + A[5]), b = B[5]; above = b(2) > a(2);}
        check(above, std::string(w) + ": none went through the other");
    }
}

static void test_slide()
{
    std::cout<<"a contact that moves over the nodes"<<std::endl;
    // a stiff line is drawn along above another one, 3 nodes further; its force stays (nearly) the same
    for(double ang : {90.0, 30.0})
    {
        model m;
        m.gravity.setZero();
        double Fl = 1e300, Fh = 0.0;
        for(int k=0; k<=60; ++k)
        {
            lines s(m, nullptr, Vec3::Zero(), "s");
            s.set_static_start(false);
            const double x = 0.05*k - 1.5, c = std::cos(ang*M_PI/180), q = std::sin(ang*M_PI/180);
            s.add_line(m, "a", at(-10, 0, 0), at(10, 0, 0), string(20.0, 0.2, 20.0, 1.0e8), 20);
            s.add_line(m, "b", at(x - 10*c, -10*q, 0.19), at(x + 10*c, 10*q, 0.19), string(20.0, 0.2, 20.0, 1.0e8), 20);
            line_contact l = touch(0, 1);
            l.k = 1.0e6;
            s.add_contact(l);
            s.initialize(m, 0.0);
            const double F = s.cf(0).norm();
            Fl = std::min(Fl, F);
            Fh = std::max(Fh, F);
        }
        const double F0 = 1.0e6*0.01/(1.0 - 0.05);
        check(std::fabs(Fl/F0 - 1.0) < 1e-6 && std::fabs(Fh/F0 - 1.0) < 1e-6, fmt("at %.0f deg: %.6g .. %.6g N, by hand %.6g N", ang, Fl, Fh, F0));
    }
    // from crossing to side by side: the force between that of one place and of all along
    model m;
    m.gravity.setZero();
    double last = 0.0, jump = 0.0;
    for(int k=0; k<=1200; ++k)
    {
        lines s(m, nullptr, Vec3::Zero(), "s");
        s.set_static_start(false);
        const double a = 0.0001*k, c = std::cos(a), q = std::sin(a);
        s.add_line(m, "a", at(-10, 0, 0), at(10, 0, 0), string(20.0, 0.2, 20.0, 1.0e8), 20);
        s.add_line(m, "b", at(0.3 - 10*c, -10*q, 0.19), at(0.3 + 10*c, 10*q, 0.19), string(20.0, 0.2, 20.0, 1.0e8), 20);
        line_contact l = touch(0, 1);
        l.k = 1.0e6;
        s.add_contact(l);
        s.initialize(m, 0.0);
        const double F = s.cf(0).norm();
        if(k) jump = std::max(jump, std::fabs(F - last));
        else check(F > 15.0*1.0e4, fmt("side by side: %.4g N", F));
        last = F;
    }
    check(jump < 0.025*2.0e5, fmt("turned from there across each other: at most %.3g N more or less per 0.006 deg", jump));
    // friction: the upper line is drawn across, the lower one is taken along by mu F
    {
        lines s(m, nullptr, Vec3::Zero(), "s");
        s.set_static_start(false);
        s.add_line(m, "a", at(-10, 0, 0), at(10, 0, 0), string(20.0, 0.2, 20.0, 1.0e8), 20);
        s.add_line(m, "b", at(0.3, -10, 0.19), at(0.3, 10, 0.19), string(20.0, 0.2, 20.0, 1.0e8), 20);
        line_contact l = touch(0, 1);
        l.k = 1.0e6; l.mu = 0.4; l.c = 0.0;
        s.add_contact(l);
        s.speed(1, Vec3(0.0, 0.5, 0.0));
        s.initialize(m, 0.0);
        const Vec3 F = s.cf(0);
        check(std::fabs(F(1)/F(2) + 0.4) < 1e-9, fmt("friction: %.4g N across, %.4g N pressed", F(1), F(2)));
    }
}

static void test_wake()
{
    std::cout<<"in the wake of another line"<<std::endl;
    const double L = 100.0, D = 0.3, Cd = 1.1, U = 1.0, T = 4.0e5, x0 = 4.0, rho = 1025.0;
    auto build = [&](model &m, lines &s, double y0, bool touching, double lift, double x0=4.0)
    {
        mooring_props p;
        p.EA = 2.0e7; p.L = L/(1.0 + T/p.EA); p.d = D; p.mass = rho*0.25*M_PI*D*D;     // neutral
        p.Cdn = Cd; p.Cdt = 0.0; p.kb = p.cb = 0.0;
        s.add_line(m, "up", at(0, 0, -L - 10), at(0, 0, -10), p, 40);
        s.add_line(m, "down", at(x0, y0, -L - 10), at(x0, y0, -10), p, 40);
        line_contact c = touch(0, 1);
        c.touch = touching;
        c.wake = true;
        c.lift = lift;
        s.add_contact(c);
    };
    // y'' = -f/T from an even grid, f = 1/2 rho Cd D (U - dU)^2 with the distance of the two
    auto deflection = [&](std::vector<double> &a, std::vector<double> &b)
    {
        const int n = 400;
        const double h = L/n, f0 = 0.5*rho*Cd*D*U*U, cd = Cd*D;
        a.assign(n+1, 0.0); b.assign(n+1, 0.0);
        for(int i=0; i<=n; ++i) a[i] = b[i] = f0*(i*h)*(L - i*h)/(2.0*T);
        for(int it=0; it<4000; ++it)
        {
            std::vector<double> f(n+1), c(n+1, 0.0), d(n+1, 0.0);
            for(int i=0; i<=n; ++i) {const double xs = std::max(x0 + b[i] - a[i], 0.0) + 4.0*D/Cd, u = U*(1.0 - std::sqrt(cd/xs)); f[i] = 0.5*rho*Cd*D*u*u;}
            // tridiagonal: b_(i-1) - 2 b_i + b_(i+1) = -f h^2/T
            for(int i=1; i<n; ++i) {const double w = -2.0 - c[i-1]; c[i] = 1.0/w; d[i] = (-f[i]*h*h/T - d[i-1])/w;}
            std::vector<double> z(n+1, 0.0);
            for(int i=n-1; i>=1; --i) z[i] = d[i] - c[i]*z[i+1];
            for(int i=0; i<=n; ++i) b[i] += 0.2*(z[i] - b[i]);
        }
    };
    {
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        lines s(m, nullptr, Vec3(U, 0, 0), "s");
        build(m, s, 0.0, false, 0.0);
        check(s.equilibrium(m, 0.0), "static solution");
        s.initialize(m, 0.0);
        std::vector<double> a, b;
        deflection(a, b);
        const auto A = s.line_nodes(0), B = s.line_nodes(1);
        double e = 0.0;
        for(int i=0; i<=40; ++i) e = std::max({e, std::fabs(A[i](0) - a[10*i]), std::fabs(B[i](0) - x0 - b[10*i])});
        check(e < 0.02, fmt("upstream %.4f m, downstream %.4f m in the middle, %.4f m apart; off the independent solution by %.2g m", A[20](0), B[20](0) - x0, B[20](0) - A[20](0), e));
        const double xs = B[20](0) - A[20](0) + 4.0*D/Cd;
        check(std::fabs(s.wake_deficit(1, 20)(0)/(U*std::sqrt(Cd*D/xs)) - 1.0) < 1e-3 && s.wake_deficit(0, 20).norm()==0.0, fmt("%.4f m/s less behind the line", s.wake_deficit(1, 20)(0)));
        double y = B[20](0);
        for(int i=1; i<=200; ++i) s.commit(m, 0.1*i, 0.1);
        check(std::fabs(s.line_nodes(1)[20](0) - y) < 1e-3, "it stays there");
    }
    {
        // off the middle of the wake: the profile, and the pull towards it
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        lines s(m, nullptr, Vec3(U, 0, 0), "s");
        build(m, s, 0.5, false, 1.0);
        s.initialize(m, 0.0);
        lines q(m, nullptr, Vec3(U, 0, 0), "q");
        build(m, q, 0.5, false, 0.0);
        q.initialize(m, 0.0);
        const Vec3 d = s.line_nodes(1)[20] - s.line_nodes(0)[20];
        const double xs = d(0) + 4.0*D/Cd, b = 0.25*std::sqrt(Cd*D*xs), w = U*std::sqrt(Cd*D/xs)*std::exp(-0.693*d(1)*d(1)/(b*b));
        check(std::fabs(s.wake_deficit(1, 20)(0)/w - 1.0) < 2e-3, fmt("%.3f m off the middle: %.4f m/s less (%.4f)", d(1), s.wake_deficit(1, 20)(0), w));
        check(d(1) < 0.5 && std::fabs(q.line_nodes(1)[20](1) - 0.5) < 1e-6, fmt("the pull moves it from 0.5 to %.4f m off the middle", d(1)));
    }
    {
        // a stronger current: it moves up to the other line, with contact it stays outside
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        lines s(m, nullptr, Vec3(2.5, 0, 0), "s");
        build(m, s, 0.0, true, 0.0, 1.5);
        s.initialize(m, 0.0);
        double g = 1e300, F = 0.0;
        for(int i=1; i<=1200; ++i) {s.commit(m, 0.05*i, 0.05); g = std::min(g, s.contact(0).gap); F = std::max(F, s.contact(0).F);}
        check(g > -0.1*D && F > 0.0, fmt("2.5 m/s: the risers touch, pressed in at most %.3g m, %.4g N, %.0f times", -g, F, (double)s.contact(0).hits));
    }
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    const std::string base = "gravity 0 0 -9.81\nbody f mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\njoint j fixed ground f point 0 0 0\n"
        "line_type r d 0.3 mass 90 EA 5e8 BA 5e6 Cdn 1.1\nline_type s d 0.4 mass 100 EA 5e8 BA 5e6 Cdn 1.1\n"
        "mooring r1 dynamic a ground 0 0 -200 b f 0 0 -10 type r L 189.9 nseg 40 current 1.5 0 0 no_seabed\n"
        "mooring r2 dynamic a ground 5 0 -200 b f 5 0 -10 section r 100 20 section s 89.9 20 current 1.5 0 0 no_seabed\n"
        "mooring m1 dynamic a ground 300 0 -200 b f 20 0 -10 type r L 380 nseg 20 current 1.5 0 0\n";
    const std::string end = "output dt 1 file x.dat\ntime dt 0.05 end 10\n";
    auto build = [&](coral_case &c, const std::string &l) -> std::string
    {
        std::ostringstream msg;
        c.msg_out = &msg;
        std::string e;
        try {c.read_string(base + l + end);}
        catch(const std::exception &x) {e = x.what();}
        c.msg_out = &std::cout;
        return e;
    };
    auto systems = [](coral_case &c)
    {
        std::vector<mooring_system*> s;
        for(const auto &l : c.m.load_list) if(auto *q = dynamic_cast<mooring_system*>(l.get())) s.push_back(q);
        return s;
    };
    {
        coral_case c;
        const std::string e = build(c, "line_contact k1 lines r* mu 0.2 wake\n");
        const auto s = systems(c);
        check(e.empty() && s.size()==2 && s[0]->nlines()==3 && s[0]->ncontacts()==1, "the two risers in one system, the mooring line for itself " + e);
        c.m.initialize(0.0);
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        auto run = [&](coral_case &q, timeint &t, double t0, double t1)
        {
            for(int i=0; i<(int)std::lround((t1 - t0)/0.05); ++i) if(!t.step(q.m, t0 + 0.05*i, 0.05)) return false;
            return true;
        };
        std::vector<double> v, w, x, y;
        bool ok = run(c, ti, 0.0, 10.0);
        for(const auto &l : c.m.load_list) l->save_state(v);
        ti.save_state(w);
        ok = ok && run(c, ti, 10.0, 20.0);
        coral_case d;
        build(d, "line_contact k1 lines r* mu 0.2 wake\n");
        size_t k = 0;
        for(const auto &l : d.m.load_list) ok = l->load_state(v, k) && ok;
        timeint tj(d.run.ti);
        k = 0;
        ok = tj.load_state(d.m, w, k) && ok && run(d, tj, 10.0, 20.0);
        for(const auto &l : c.m.load_list) l->channel_values(c.m, 20.0, x);
        for(const auto &l : d.m.load_list) l->channel_values(d.m, 20.0, y);
        std::vector<std::string> n;
        for(const auto &l : c.m.load_list) l->channel_names(n);
        bool same = x.size()==y.size() && n.size()==x.size();
        for(size_t i=0; same && i<x.size(); ++i) same = x[i]==y[i];
        check(ok && same, "restart: the same bits");
        check(std::find(n.begin(), n.end(), "k1_gap") != n.end(), "channels");
    }
    {
        coral_case c;
        const std::string e = build(c, "line_contact k1 lines r1 against r2 m1 k 1e5\n");
        const auto s = systems(c);
        check(e.empty() && s.size()==1 && s[0]->nlines()==4 && s[0]->contact_stiffness(0)==1.0e5, "against: all in one system " + e);
    }
    for(const char *l : {"line_contact k1 lines r1\n", "line_contact k1 lines r1 r2 no_contact\n", "line_contact k1 lines r1 r2 kk 5\n", "line_contact k1 lines r1 r2 k 0\n", "line_contact k1 lines r1 r2 lift 1\n", "line_contact k1 lines r1 x9\n", "line_contact k1 lines x8 x9\n"})
    {
        coral_case c;
        check(!build(c, l).empty(), std::string("refused: ") + std::string(l).substr(0, std::string(l).find('\n')));
    }
}

int main()
{
    test_static();
    test_collision();
    test_slide();
    test_wake();
    test_input();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
