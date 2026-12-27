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
// REEF3D::CORAL unit test of linear waves at breakwaters and in harbours (coral/panel/coral_section_waves, coral_plan_waves,
// keywords section_waves and plan_waves): the transmission of a thin barrier against Ursell's solution; energy, Haskind's
// relation and symmetry of added mass and damping of a pontoon with skirts, normal and oblique waves; a very heavy body
// moves as little as one held still; the pitch damping; diffraction at a half-infinite wall against Sommerfeld's solution;
// walls that let a part of the waves through and shores that reflect a part, along the grid and at an angle to it; a wall
// with losses; the components of a sea; the keywords.
// Architect: Hans Bihs
#include"coral/io/coral_input.h"
#include"coral/panel/coral_plan_waves.h"
#include"coral/panel/coral_section_waves.h"
#include<cmath>
#include<cstdio>
#include<fstream>
#include<iostream>
#include<sstream>
#include<string>

using namespace coral;
using cplx = std::complex<double>;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[320];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}

// modified Bessel functions I1, K1 from their integrals (std::cyl_bessel_* is missing in libc++)
static double bessel_i1(double x)
{
    double s = 0.0;
    const int n = 2000;
    for(int i=0; i<n; ++i) {const double t = M_PI*(i + 0.5)/n; s += std::exp(x*std::cos(t))*std::cos(t)/n;}
    return s;
}
static double bessel_k1(double x)
{
    double s = 0.0;
    const double dt = 1.0e-3;
    for(int i=0; i<12000; ++i) {const double t = (i + 0.5)*dt; s += std::exp(-x*std::cosh(t))*std::cosh(t)*dt;}
    return s;
}

static section_waves_options pontoon()
{
    section_waves_options o;
    o.box = {{-1.65, 1.65, -0.423}, {-1.65, -1.35, -1.35}, {1.35, 1.65, -1.35}};
    o.mass = 2000.0;
    o.gyration = 1.09;
    o.spring_x = 1000.0;
    return o;
}

static void test_section()
{
    std::cout<<"section_waves"<<std::endl;
    for(double kD : {0.3, 1.0})
    {
        section_waves_options o;
        o.box = {{-0.002, 0.002, -1.0}};
        o.gyration = 0.3;
        o.cog_z = -0.6;
        o.cell = 0.01;
        const auto r = section_waves(o).solve(2.0*M_PI/std::sqrt(9.81*kD), 0.0);
        const double I = bessel_i1(kD), K = bessel_k1(kD), e = K/std::sqrt(M_PI*M_PI*I*I + K*K);
        check(std::fabs(r.Kt_held - e) < 0.01, fmt("thin barrier, k D %.1f: transmission %.4f, Ursell %.4f", kD, r.Kt_held, e));
    }
    double energy = 0.0, haskind = 0.0, sym = 0.0;
    const section_waves s(pontoon());
    for(double beta : {0.0, 40.0*M_PI/180.0})
        for(double T : {2.4, 3.0, 4.0})
        {
            const auto r = s.solve(T, beta);
            energy = std::max({energy, std::fabs(r.Kt*r.Kt + r.Kr*r.Kr - 1.0), std::fabs(r.Kt_held*r.Kt_held + r.Kr_held*r.Kr_held - 1.0)});
            // B_jj = |X_j|^2/(2 rho g c_g cos beta), deep water
            const double cg = 0.25*9.81*T/M_PI;
            for(int m=0; m<3; ++m)
            {
                const double b = std::norm(r.X[m])/(2.0*1025.0*9.81*cg*std::cos(beta));
                haskind = std::max(haskind, std::fabs(b/r.B[m][m] - 1.0));
            }
            sym = std::max(sym, std::fabs(r.A[0][2]/r.A[2][0] - 1.0));
        }
    check(energy < 0.01, fmt("pontoon with skirts, energy within %.4f", energy));
    check(haskind < 0.02, fmt("its damping against Haskind's relation within %.4f", haskind));
    check(sym < 1.0e-8, fmt("added mass surge - pitch symmetric (%.1e)", sym));
    section_waves_options h = pontoon();
    h.spring_x = h.spring_z = 1.0e10;
    h.pitch_damping = 1.0e5;
    const auto r = section_waves(h).solve(3.0, 0.0);
    check(std::fabs(r.Kt - r.Kt_held) < 1.0e-3 && r.Kt_held < 0.4, fmt("stiff springs: %.4f, held still %.4f", r.Kt, r.Kt_held));
    section_waves_options d = pontoon();
    const double p0 = std::abs(section_waves(d).solve(3.2, 0.0).xi[2]);
    d.pitch_damping = 0.1;
    const double p1 = std::abs(section_waves(d).solve(3.2, 0.0).xi[2]);
    d.heave_damping = 0.1;
    const auto q0 = section_waves(pontoon()).solve(3.4, 0.0), q1 = section_waves(d).solve(3.4, 0.0);
    check(std::abs(q1.xi[1]) < 0.75*std::abs(q0.xi[1]) && std::fabs(q1.Kt_held - q0.Kt_held) < 1.0e-12,
          fmt("heave %.2f m/m, with a tenth of the critical damping %.2f; the body held still as before", std::abs(q0.xi[1]), std::abs(q1.xi[1])));
    check(p1 < 0.75*p0, fmt("pitch near its resonance %.2f, with a tenth of the critical damping %.2f rad/m", p0, p1));
}

static cplx sommerfeld(double s)
{
    double S = 0.0, C = 0.0;
    const int n = 20000;
    for(int i=0; i<n; ++i) {const double t = s*(i + 0.5)/n; S += std::sin(0.5*M_PI*t*t)*s/n; C += std::cos(0.5*M_PI*t*t)*s/n;}
    return 0.5*cplx(1.0 + C + S, S - C);
}

static void test_plan()
{
    std::cout<<"plan_waves"<<std::endl;
    const double T = 3.6, k = 4.0*M_PI*M_PI/(T*T*9.81), lambda = 2.0*M_PI/k;
    {
        plan_waves p(-300.0, 300.0, -200.0, 200.0, 1.25, 0.0);
        plan_wall w;
        w.p = {{-900.0, 0.0}, {0.0, 0.0}};
        w.T = {1.0};
        w.Kt = {0.0};
        p.add_wall(w);
        const auto f = p.solve(T, {-0.5*M_PI});
        double e = 0.0;
        for(double x : {-60.0, -30.0, -10.0, 0.0, 10.0, 30.0, 60.0})
        {
            const int i = (int)((x + 300.0)/1.25), j = (int)(140.0/1.25);
            const double X = p.x(i), Y = -p.y(j), r = std::hypot(X, Y);
            const cplx q = sommerfeld((X > 0.0 ? 1.0 : -1.0)*std::sqrt(4.0/lambda*(r - Y)))*std::exp(cplx(0.0, k*Y))
                           + sommerfeld(-std::sqrt(4.0/lambda*(r + Y)))*std::exp(cplx(0.0, -k*Y));
            e = std::max(e, std::fabs(std::abs(f(p.cell(i, j), 0)) - std::abs(q)));
        }
        check(e < 0.025, fmt("half-infinite wall: seven points 60 m behind it within %.3f of Sommerfeld's solution", e));
        check(p.residual() < 1.0e-9, fmt("residual %.1e", p.residual()));
    }
    // a line or shore through the middle at the angle a: mean height behind it, half the range of the height before it
    auto run = [&](double a, bool wall, double Kt, double Kr, double &behind, double &reflected)
    {
        plan_waves p(-150.0, 150.0, -150.0, 150.0, 1.25, 0.0);
        auto at = [&](double l, double d) {return std::array<double, 2>{l*std::cos(a) - d*std::sin(a), l*std::sin(a) + d*std::cos(a)};};
        if(wall)
        {
            plan_wall w;
            w.p = {at(-900.0, 0.0), at(900.0, 0.0)};
            w.T = {1.0};
            w.Kt = {Kt};
            if(Kr >= 0.0) w.Kr = {Kr};
            p.add_wall(w);
        }
        else p.add_land({{at(-900.0, 0.0), at(900.0, 0.0), at(900.0, -900.0), at(-900.0, -900.0)}, Kr});
        const auto f = p.solve(T, {a - 0.5*M_PI});
        double s = 0.0, hi = 0.0, lo = 9.0;
        int n = 0;
        for(int j=0; j<p.ny(); ++j)
            for(int i=0; i<p.nx(); ++i)
            {
                const double x = p.x(i), y = p.y(j), d = -x*std::sin(a) + y*std::cos(a), v = std::abs(f(p.cell(i, j), 0));
                if(std::fabs(x*std::cos(a) + y*std::sin(a)) > 30.0) continue;
                if(d < -30.0 && d > -60.0) {s += v; ++n;}
                if(d > 30.0 && d < 60.0) {hi = std::max(hi, v); lo = std::min(lo, v);}
            }
        behind = s/n;
        reflected = 0.5*(hi - lo);
    };
    double b, r;
    for(double a : {0.0, 10.0, 25.0, 45.0})
        for(double K : {0.3, 0.7})
        {
            run(a*M_PI/180.0, true, K, -1.0, b, r);
            check(std::fabs(b - K) < 0.05, fmt("wall at %.0f deg to the grid that lets %.1f through: %.3f", a, K, b));
        }
    run(0.0, true, 0.5, 0.6, b, r);
    check(std::fabs(b - 0.5) < 0.02 && std::fabs(r - 0.6) < 0.05, fmt("wall with losses, 0.5 through and 0.6 back: %.3f, %.3f", b, r));
    for(double a : {0.0, 25.0, 45.0})
        for(double R : {0.0, 0.3})
        {
            run(a*M_PI/180.0, false, 0.0, R, b, r);
            check(std::fabs(r - R) < 0.05, fmt("shore at %.0f deg that reflects %.1f: %.3f", a, R, r));
        }
    plan_sea s;
    s.Hs = 1.0;
    s.Tp = 3.7;
    s.spread = 10.0;
    double e = 0.0, m = 0.0, v = 0.0;
    for(const auto &c : plan_waves::frequencies(s, 0.0, 9.81)) e += c.energy;
    const auto d = plan_waves::directions(s);
    for(double q : d) {m += q/d.size(); v += q*q/d.size();}
    check(std::fabs(e - 1.0) < 1.0e-12 && std::fabs(m) < 1.0e-6, "shares of the components add up to one, directions about the main one");
    // variance of cos^s: about 1/(s+1); the middles of equal shares miss a part of the tails
    check(std::sqrt(v) > 0.24 && std::sqrt(v) < 0.31, fmt("cos^10: standard deviation %.3f rad", std::sqrt(v)));
}

static void test_keywords()
{
    std::cout<<"keywords"<<std::endl;
    {std::ofstream f("plan_test_wall.xy"); f<<"# x y\n-200 0\n200 0\n";}
    {std::ofstream f("plan_test_area.xy"); f<<"-20 -40\n20 -40\n20 -20\n-20 -20\n";}
    const std::string sec = "section_waves pon box -2 2 -1 periods 2 6 9 depth 20 save plan_test_section.dat\n";
    const std::string plan = "plan_waves m grid -100 100 -100 100 1.25 sea 1 4 direction -90 components 3 1 depth 20 wall plan_test_wall.xy ";
    auto read = [](const std::string &t)
    {
        try
        {
            std::ostringstream log;
            coral_case c;
            c.msg_out = &log;
            c.read_string(t + "time dt 1 end 0\n", ".");
            return std::string();
        }
        catch(const std::exception &e) {return std::string(e.what());}
    };
    auto value = [](const std::string &file)
    {
        std::ifstream f(file);
        std::string l, n;
        double h = -1.0, q = -1.0;
        while(std::getline(f, l)) if(!l.empty() && l[0] != '#') {std::istringstream s(l); s >> n >> h >> q;}
        return q;
    };
    std::string e = read(sec + plan + "section pon held area a plan_test_area.xy save plan_test_plan.dat\n");
    const double held = value("plan_test_plan.dat");
    check(e.empty() && held > 0.05 && held < 0.95, "section and plan with its transmission, held still: " + (e.empty() ? fmt("%.3f of the sea", held) : e));
    e = read(plan + "closed area a plan_test_area.xy save plan_test_plan.dat\n");
    check(e.empty() && value("plan_test_plan.dat") < 0.15, "closed wall: " + (e.empty() ? fmt("%.3f of the sea", value("plan_test_plan.dat")) : e));
    check(read(plan + "section none free\n").find("no section_waves line") != std::string::npos, "a section that is not there");
    check(read("section_waves q box -2 2 -1 periods 2 6 3 dept 20\n").find("unknown key 'dept'") != std::string::npos, "a word that is no key");
    check(read("section_waves q box -2 2 -30 periods 2 6 3 depth 20\n").find("reaches the bed") != std::string::npos, "a box down to the bed");
    for(const char *f : {"plan_test_wall.xy", "plan_test_area.xy", "plan_test_section.dat", "plan_test_plan.dat"}) std::remove(f);
}

int main()
{
    test_section();
    test_plan();
    test_keywords();
    std::cout<<(nfail == 0 ? "all passed" : std::to_string(nfail) + " failed")<<std::endl;
    return nfail == 0 ? 0 : 1;
}
