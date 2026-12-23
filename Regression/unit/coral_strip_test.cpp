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

// Unit test of coral/structure/coral_strip (the flexible strips of REEF3D::CFD, Z 10): the beam against theory, the fluid
// layer as added mass, the damping Z 12, and the coupling in the stages of the Runge-Kutta schemes of the fluid solver.

#include"coral/structure/coral_strip.h"
#include<cmath>
#include<cstdio>
#include<string>
#include<vector>

using namespace coral;

static int bad = 0;
static void check(const char *what, double x, double ref, double tol)
{
    const bool ok = std::fabs(x - ref) <= tol*std::max(std::fabs(ref), 1.0e-30);
    std::printf("%-78s %12.6g  ref %12.6g  %+7.2f %%  %s\n", what, x, ref, 100.0*(x/ref - 1.0), ok ? "ok" : "FAILED");
    if(!ok) ++bad;
}

static strip_spec blade(double E)
{
    strip_spec s;
    s.foot = Vec3(0.5, 0.3, 0.0);
    s.L = 0.4; s.W = 0.2; s.T = 0.02;
    s.rho = 1200.0; s.E = E; s.nu = 0.3;
    s.Ix = 5.0e-7; s.Iy = s.W*s.T*s.T*s.T/12.0; s.Iz = s.T*s.W*s.W*s.W/12.0;
    s.n = 10; s.h = 0.04;
    return s;
}

// a force per area p on the points, by the velocity of the fluid that gives it at rest
static void press(strip &b, const Vec3 &p, double dt)
{
    for(auto &q : b.points())
        q.u = q.v + dt/(b.spec().rho_f*b.spec().h)*p;
    b.stage(1.0, dt, true);
}

// top of a clamped inextensible beam under a uniform dead load q across it: EI th'' = -q (L - s) cos th
static void elastica(double q, double EI, double L, double &x, double &z)
{
    double lo = 0.0, hi = q*L*L/EI;
    const int n = 4000;
    const double h = L/n;
    for(int it=0; it<80; ++it)
    {
        const double k0 = 0.5*(lo + hi);
        double th = 0.0, k = k0;
        x = z = 0.0;
        for(int i=0; i<n; ++i)
        {
            const double km = k - 0.5*h*q*(L - (i + 0.25)*h)/EI*std::cos(th);
            const double tm = th + 0.5*h*k;
            x += h*std::sin(tm);
            z += h*std::cos(tm);
            k -= h*q*(L - (i + 0.5)*h)/EI*std::cos(tm);
            th += h*km;
        }
        (k > 0.0 ? hi : lo) = k0;
    }
}

int main()
{
    // 1. static deflection: small and large
    {
        for(double p : {2.0, 400.0})
        {
            strip_spec s = blade(1.0e7);
            s.gravity.setZero();
            s.damping.bend_y = 2.0;
            strip b(s, "strip");
            for(int i=0; i<4000; ++i) press(b, Vec3(p, 0.0, 0.0), 0.01);
            const double q = p*s.W, EI = s.E*s.Iy, GA = s.E/2.6*s.W*s.T;
            double x, z;
            elastica(q, EI, s.L, x, z);
            const Vec3 d = b.node(s.n) - s.foot;
            if(p < 10.0)
                check("static deflection of the top, small [m]", d(0), q*std::pow(s.L, 4)/(8.0*EI) + 0.5*q*s.L*s.L/GA, 0.01);
            else
            {
                check("static deflection of the top, large: across [m]", d(0), x, 0.01);
                check("                                     along  [m]", d(2), z, 0.01);
            }
            check("  force of the fluid [N]", b.force()(0), p*s.L*s.W, 1.0e-6);
        }
    }
    // 2. across the width, and torsion
    {
        strip_spec s = blade(1.0e7);
        s.gravity.setZero();
        s.damping.bend_z = 20.0; s.damping.torsion = 1.0;
        strip b(s, "strip");
        const double dt = 0.01, p = 200.0;
        for(int i=0; i<3000; ++i)
        {
            for(auto &q : b.points())
                q.u = q.v + dt/(s.rho_f*s.h)*Vec3(p*(q.x(1) - 0.3)/(0.5*s.W), 0.0, 0.0);
            b.stage(1.0, dt, true);
        }
        double t = 0.0;                          // moment per length
        for(const auto &q : b.points()) t += q.area*p*(q.ra(1))*(q.ra(1))/(0.5*s.W)/s.L;
        const Vec3 y = b.width_axis(s.n);
        check("twist of the top under a torque along the length [rad]", std::atan2(-y(0), y(1)), -t*s.L*s.L/2.0/(s.E/2.6*s.Ix), 0.01);
    }
    // 3. first frequency with the fluid layer as added mass, decay with the damping of the section
    for(double c : {0.0, 0.05})
    {
        strip_spec s = blade(1.0e7);
        s.gravity.setZero();
        s.damping.bend_y = c;
        strip b(s, "strip");
        const double EI = s.E*s.Iy, m = s.rho*s.W*s.T + s.rho_f*s.h*s.W;
        const double w = 3.51602*std::sqrt(EI/(m*std::pow(s.L, 4))), dt = 2.0*M_PI/w/200.0;
        for(int i=0; i<800; ++i) press(b, Vec3(2.0*std::min(1.0, i/400.0), 0.0, 0.0), dt);
        std::vector<double> t0, a;
        double x0 = b.node(s.n)(0) - 0.5, v0 = 0.0;
        for(int i=0; i<1600; ++i)
        {
            press(b, Vec3::Zero(), dt);
            const double x = b.node(s.n)(0) - 0.5, v = x - x0;
            if(v0 > 0.0 && v <= 0.0) {t0.push_back(b.time() - 0.5*dt - dt*(-v)/(v0 - v)*1.0); a.push_back(x0);}
            x0 = x; v0 = v;
        }
        const int k = (int)t0.size() - 1;
        check(c == 0.0 ? "first frequency with the water [rad/s]" : "  with damping", 2.0*M_PI*k/(t0[k] - t0[0]), w*std::sqrt(1.0 - std::pow(c*w/(2.0*EI), 2)), 0.005);
        const double ze = std::log(a[0]/a[k])/(2.0*M_PI*k);
        if(c == 0.0) check("  its damping (numerical) + 1", 1.0 + ze, 1.0, 1.0e-3);
        else check("  damping ratio c w/(2 EI)", ze, c*w/(2.0*EI), 0.03);
    }
    // 4. weight in the water: axial shortening
    {
        strip_spec s = blade(1.0e6);
        s.damping.axial = 200.0;
        strip b(s, "strip");
        for(int i=0; i<2000; ++i) press(b, Vec3::Zero(), 0.005);
        const double w = (s.rho - s.rho_f)*9.81*s.W*s.T;
        check("shortening under the weight in the water [m]", s.L - b.node(s.n)(2), 0.5*w*s.L*s.L/(s.E*s.W*s.T), 0.005);
    }
    // 5. the stages: every point in a mass of water of its own that a pressure gradient drives and that takes the impulse of
    //    the forcing: the same motion with one stage, with a low-storage and with the averaging Runge-Kutta schemes
    {
        auto run = [&](int scheme, double dt)
        {
            strip_spec s = blade(1.0e7);
            strip b(s, "strip");
            const size_t n = b.points().size();
            std::vector<Vec3> u(n, Vec3::Zero()), u0, w(n, Vec3::Zero());
            const double M = 4.0;                // the water of a point, in masses of its layer
            const int N = (int)std::lround(0.6/dt);
            for(int i=0; i<N; ++i)
            {
                u0 = u;
                const double t = i*dt;
                auto stage = [&](double al, double ts, bool last)
                {
                    for(size_t k=0; k<n; ++k)
                    {
                        u[k] += al*dt*Vec3(2.0*std::cos(5.0*ts), 0.0, 0.0);
                        b.points()[k].u = u[k];
                    }
                    b.stage(al, dt, last);
                    for(size_t k=0; k<n; ++k)
                        u[k] += (b.points()[k].v - u[k])/M;
                };
                auto mix = [&](double al) {for(size_t k=0; k<n; ++k) u[k] = (1.0 - al)*u0[k] + al*u[k];};
                if(scheme == 1) stage(1.0, t, true);
                if(scheme == 2) {stage(8.0/15.0, t, false); stage(2.0/15.0, t + 8.0/15.0*dt, false); stage(1.0/3.0, t + 2.0/3.0*dt, true);}
                if(scheme == 3) {stage(1.0, t, false); mix(0.25); stage(0.25, t + dt, false); mix(2.0/3.0); stage(2.0/3.0, t + 0.5*dt, true);}
                if(scheme == 4) {stage(1.0, t, false); mix(0.5); stage(0.5, t + dt, true);}
            }
            if(std::fabs(b.time() - 0.6) > 1.0e-9) {std::printf("time of the strip %g instead of 0.6 s: FAILED\n", b.time()); ++bad;}
            return Vec3(b.node(s.n));
        };
        const double ref = run(1, 0.0002)(0) - 0.5;
        const char *nm[] = {"one stage", "low storage, 3 stages", "averaging, 3 stages", "averaging, 2 stages"};
        for(int k=0; k<4; ++k)
            check((std::string(k ? "" : "top in a driven water, ") + nm[k] + " [m]").c_str(), run(k + 1, 0.00125)(0) - 0.5, ref, 0.01);
    }
    if(bad) std::printf("%d failed\n", bad);
    else std::printf("all passed\n");
    return bad ? 1 : 0;
}
