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
// REEF3D::CORAL unit test of the losses at the skirts of a long pontoon (coral/hydro/coral_skirt_loss, keyword skirt_loss): in
// still water the quadratic law; a pontoon that rides a long wave loses next to nothing, one held still in it does; the reaction
// on the water carries the same force, moment and power, straight and turned; strips; the keywords.
// Architect: Hans Bihs
#include"coral/io/coral_input.h"
#include"coral/hydro/coral_skirt_loss.h"
#include<cmath>
#include<cstdio>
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
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0)
{
    char s[320];
    std::snprintf(s, sizeof(s), f, a, b, c);
    return s;
}

static const double B = 4.0, L = 20.0, Q3 = 6000.0, Q5 = 9000.0;

// a pontoon turned by psi about z at (5, 7, 0), velocity v and rate of rotation w (global)
struct setup
{
    model m;
    std::unique_ptr<skirt_loss> s;
    Vec3 e, n;
    setup(double psi, int strips, std::shared_ptr<const wave_kinematics> k, const Vec3 &v, const Vec3 &w)
    {
        rigid_body b;
        b.name = "pon";
        b.mass = 1.0e5;
        b.x = Vec3(5.0, 7.0, 0.0);
        b.R = Eigen::AngleAxisd(psi, Vec3::UnitZ()).toRotationMatrix();
        b.v = v;
        b.w = b.R.transpose()*w;
        m.add_body(b);
        e = Vec3(std::cos(psi), std::sin(psi), 0.0);
        n = Vec3::UnitZ().cross(e);
        s = std::make_unique<skirt_loss>(m, 0, b.x - 0.5*L*e, b.x + 0.5*L*e, B, Q3, Q5, strips, 0.0, k, "s");
    }
    VecX force(double t) {VecX f = VecX::Zero(m.ndof()); s->eval(m, t, f); return f;}
};

static void test_law()
{
    std::cout<<"still water"<<std::endl;
    const double v = 0.7, w = 0.2;
    {
        setup q(0.0, 4, nullptr, Vec3(0.3, 0.0, v), Vec3::Zero());
        const VecX f = q.force(0.0);
        check(std::fabs(f(2) + Q3*L*v*v) < 1.0e-9*Q3*L && std::fabs(f(0)) + std::fabs(f(1)) + f.segment(3, 3).norm() < 1.0e-6,
              fmt("heave: %.1f N, -Q3 L w|w| = %.1f N, nothing else", f(2), -Q3*L*v*v));
    }
    for(double psi : {0.0, 0.6})
    {
        const Vec3 e(std::cos(psi), std::sin(psi), 0.0);
        setup q(psi, 4, nullptr, Vec3::Zero(), w*e);
        std::vector<double> c;
        q.s->channel_values(q.m, 0.0, c);
        const double M = c[1];
        check(std::fabs(M + Q5*L*w*w) < 1.0e-9*Q5*L && std::fabs(c[3] + Q5*L*w*w*w) < 1.0e-9*Q5*L, fmt("rotation about the length, turned by %.1f rad: %.2f N m, power %.3f W", psi, M, c[3]));
    }
    // rotation about the short axis: heave of the strips, sum |x|^2 x over the length -> Q3 w^2 L^4/32
    setup q(0.0, 400, nullptr, Vec3::Zero(), Vec3(0.0, w, 0.0));
    const VecX f = q.force(0.0);
    const double ref = Q3*w*w*std::pow(L, 4.0)/32.0;
    check(std::fabs(std::fabs(f(4)) - ref) < 1.0e-3*ref && f(4) < 0.0, fmt("rotation about the short axis from the strips: %.0f N m, exact %.0f N m", f(4), -ref));
}

static void test_waves()
{
    std::cout<<"in waves"<<std::endl;
    // waves along y, the pontoon along x
    for(double T : {12.0, 3.5})
    {
        auto k = std::make_shared<wave_field>(20.0);
        k->add_regular(0.6, T, M_PI/2.0);
        double held = 0.0, ride = 0.0;
        for(int i=0; i<40; ++i)
        {
            const double t = T*i/40.0, d = 1.0e-3;
            const Vec3 c(5.0, 7.0, 0.0);
            // a body that follows the surface: heave and slope at its middle
            auto eta = [&](double y, double s) {return k->elevation(c(0), y, s);};
            auto slope = [&](double s) {return (eta(c(1) + d, s) - eta(c(1) - d, s))/(2.0*d);};
            const double v = (eta(c(1), t + d) - eta(c(1), t - d))/(2.0*d), w = (slope(t + d) - slope(t - d))/(2.0*d);
            std::vector<double> a, b;
            setup h(0.0, 2, k, Vec3::Zero(), Vec3::Zero()), r(0.0, 2, k, Vec3(0.0, 0.0, v), Vec3(w, 0.0, 0.0));
            h.s->channel_values(h.m, t, a);
            r.s->channel_values(r.m, t, b);
            held -= a[3]/40.0;
            ride -= b[3]/40.0;
            if(a[3] > 0.0 || b[3] > 0.0) check(false, "the losses never give energy");
            if(std::fabs(a[2]) > 1.0e-9) check(false, "a body held still takes no power");
        }
        if(T > 10.0) check(held > 0.0 && ride < 1.0e-3*held, fmt("T %.1f s: held still loses %.1f W, riding the wave %.1e of it", T, held, ride/held));
        // a wave of 19 m, the bands 6 m apart: the mean of the two bands is not the water at the middle
        else check(ride < 0.6*held, fmt("T %.1f s: held still loses %.1f W, riding the wave %.3f of it", T, held, ride/held));
    }
}

static void test_reaction()
{
    std::cout<<"reaction on the water"<<std::endl;
    auto k = std::make_shared<wave_field>(20.0);
    k->add_regular(0.8, 3.6, 1.1);
    for(double psi : {0.0, 0.7})
    {
        const Vec3 e(std::cos(psi), std::sin(psi), 0.0);
        setup q(psi, 5, k, Vec3(0.0, 0.0, 0.4), 0.3*e + Vec3(0.0, 0.0, 0.1));
        const double t = 1.3;
        std::vector<surface_band> b;
        q.s->surface(q.m, t, b);
        const VecX f = q.force(t);
        std::vector<double> c;
        q.s->channel_values(q.m, t, c);
        double F = 0.0, P = 0.0;
        Vec3 M = Vec3::Zero();
        for(const surface_band &r : b)
        {
            const Vec3 R(0.0, 0.0, -r.p*r.L*r.w);
            F += R(2);
            M += (r.c - q.m.body(0).x).cross(R);
            Vec3 u, du;
            double pr;
            k->kinematics(r.c + Vec3(0.0, 0.0, 100.0), t, u, du, pr);
            P += R(2)*u(2);
        }
        const double s = std::fabs(f(2));
        check(b.size()==10 && std::fabs(F + f(2)) < 1.0e-9*s, fmt("turned by %.1f rad: force on body and water %.2f and %.2f N", psi, f(2), F));
        check(std::fabs(M.dot(e) + c[1]) < 1.0e-9*s*B, fmt("  moment about the length %.2f and %.2f N m", c[1], M.dot(e)));
        check(std::fabs(P + c[2] - c[3]) < 1.0e-9*std::fabs(c[3]) && c[3] < 0.0, fmt("  power of the body %.3f W, of the water %.3f W, together %.3f W", c[2], P, c[3]));
    }
}

static void test_keywords()
{
    std::cout<<"keywords"<<std::endl;
    const std::string body = "body pon mass 1e4 inertia 1e4 1e5 1e5 cog 0 0 0\ngravity 0 0 0\n", t = "time dt 0.01 end 0.02\n";
    std::string log;
    bool r = false;
    std::vector<double> q;
    // Fz and M of the first load at t = 0 for a pontoon that heaves with 0.5 m/s and turns with 0.2 rad/s
    auto read = [&](const std::string &l)
    {
        try
        {
            std::ostringstream o;
            coral_case c;
            c.msg_out = &o;
            c.read_string(body + l + t, ".");
            log = o.str();
            for(const auto &f : c.m.load_list)
                if(auto *k = dynamic_cast<skirt_loss*>(f.get()))
                {
                    r = k->reaction;
                    c.m.bodies[0].v = Vec3(0.0, 0.0, 0.5);
                    c.m.bodies[0].w = Vec3(0.2, 0.0, 0.0);
                    q.clear();
                    k->channel_values(c.m, 0.0, q);
                }
            return std::string();
        }
        catch(const std::exception &e) {return std::string(e.what());}
    };
    const std::string w = "waves regular H 0.5 T 4\n", s = "skirt_loss q body pon p1 -10 0 0 p2 10 0 0 breadth 4 ";
    std::string e = read(w + s + "Q 6000 9000 strips 3\n");
    check(e.empty() && !r && log.find("WARNING skirt_loss") == std::string::npos, "with waves " + e);
    e = read(s + "Q 6000 9000 reaction\n");
    check(e.empty() && r && log.find("the water is taken as still") != std::string::npos, "still water: a warning; reaction " + e);
    check(q.size()==4 && std::fabs(q[0] + 6000.0*20.0*0.25) < 1.0e-6 && std::fabs(q[1] + 9000.0*20.0*0.04) < 1.0e-6, "Q <Q3> <Q5>");
    e = read(s + "Cd 0.96 skirts 1.5 rho 1000\n");
    const double Q3c = 500.0*0.96*16.0/1.5, Q5c = 0.18*500.0*0.96*64.0*1.5;
    check(e.empty() && q.size()==4 && std::fabs(q[0] + Q3c*20.0*0.25) < 1.0e-6 && std::fabs(q[1] + Q5c*20.0*0.04) < 1.0e-6,
          fmt("Cd 0.96, breadth 4 m, skirts 1.5 m deep: Q %.0f and %.0f per metre ", Q3c, Q5c) + e);
    check(read(s + "\n").find("is required") != std::string::npos, "without coefficients");
    check(!read(s + "Cd 1\n").empty() && !read(s + "Cd 1 skirts 0\n").empty(), "Cd without the depth of the skirts");
    check(read("skirt_loss q body pon p1 0 0 0 p2 0 0 1 breadth 4 Q 1 1\n").find("above each other") != std::string::npos, "ends above each other");
    check(read("skirt_loss q body pon p1 0 0 0 p2 1 0 0 breadth 0 Q 1 1\n").find("breadth > 0") != std::string::npos, "no breadth");
}

int main()
{
    test_law();
    test_waves();
    test_reaction();
    test_keywords();
    std::cout<<(nfail == 0 ? "all passed" : std::to_string(nfail) + " failed")<<std::endl;
    return nfail == 0 ? 0 : 1;
}
