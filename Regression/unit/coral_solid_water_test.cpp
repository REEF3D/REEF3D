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

// Unit test of the water's pressure on an elastic solid (src/coral/solid/coral_solid_water): a block that floats (draft,
// stability, heave), wave force on a column against the closed form, added mass and drag against Morison's formula, hoop
// stress of a submerged tube against Lame, dry and flooded cavities.
// Exit status 0 if all tests pass.

#include"coral/core/coral_gravity.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_waves.h"
#include"coral/solid/coral_solid_mesh.h"
#include"coral/solid/coral_solid_part.h"
#include"coral/solid/coral_solid_water.h"
#include<array>
#include<cmath>
#include<cstdio>
#include<functional>
#include<iostream>
#include<memory>
#include<sstream>
#include<string>
#include<vector>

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

class point_load : public load
{
public:
    point_load(int b, const Vec3 &F, const Vec3 &M=Vec3::Zero()) : b_(b), F(F), M(M) {}
    std::string name() const override {return "point_load";}
    coupling_kind coupling() const override {return coupling_kind::local;}
    void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
    void eval(const model &m, double, VecX &f) const override {m.add_force(f, b_, m.body(b_).x, F); m.add_moment(f, b_, M);}
    int b_;
    Vec3 F, M;
};

// soft lines: hold a body in the plane and about the vertical axis
class soft_hold : public load
{
public:
    soft_hold(int b, double k) : b_(b), k_(k) {}
    std::string name() const override {return "hold";}
    coupling_kind coupling() const override {return coupling_kind::local;}
    void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
    void eval(const model &m, double, VecX &f) const override
    {
        const rigid_body &b = m.body(b_);
        m.add_force(f, b_, b.x, Vec3(-k_*b.x(0), -k_*b.x(1), 0));
        m.add_moment(f, b_, Vec3(0, 0, -k_*log_so3(b.R)(2)));
    }
    int b_;
    double k_;
};

static const double rhow = 1025.0, g = 9.81;

// n1 x n2 x n3 bricks, their corners at map(i/n1, j/n2, k/n3); ring: the second direction closes on itself
static solid_mesh bricks(int n1, int n2, int n3, bool ring, const std::function<Vec3(double,double,double)> &map, double rho, double E, double nu)
{
    const int m2 = ring ? n2 : n2 + 1;
    const auto id = [&](int i, int j, int k) {return 1 + i + (n1 + 1)*((j%m2) + m2*k);};
    std::ostringstream o;
    o.precision(16);
    o<<"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n"<<(n1 + 1)*m2*(n3 + 1)<<"\n";
    for(int k=0; k<=n3; ++k)
        for(int j=0; j<m2; ++j)
            for(int i=0; i<=n1; ++i) o<<id(i, j, k)<<" "<<map((double)i/n1, (double)j/n2, (double)k/n3).transpose()<<"\n";
    o<<"$EndNodes\n$Elements\n"<<n1*n2*n3<<"\n";
    int e = 0;
    for(int k=0; k<n3; ++k)
        for(int j=0; j<n2; ++j)
            for(int i=0; i<n1; ++i)
                o<<++e<<" 5 0 "<<id(i, j, k)<<" "<<id(i+1, j, k)<<" "<<id(i+1, j+1, k)<<" "<<id(i, j+1, k)<<" "
                 <<id(i, j, k+1)<<" "<<id(i+1, j, k+1)<<" "<<id(i+1, j+1, k+1)<<" "<<id(i, j+1, k+1)<<"\n";
    o<<"$EndElements\n";
    std::istringstream is(o.str());
    return solid_mesh::read_gmsh(is, {"m", rho, E, nu, 0.0});
}
static solid_mesh tube(double Ri, double Ro, double z0, double z1, int nr, int nt, int nz, double rho=2500.0, double E=3.0e10, double nu=0.2)
{
    // the polygon with the area of the circle
    const double c = std::sqrt(2.0*M_PI/nt/std::sin(2.0*M_PI/nt));
    return bricks(nr, nt, nz, true, [=](double a, double b, double h)
    {
        const double r = c*(Ri + a*(Ro - Ri)), t = 2.0*M_PI*b;
        return Vec3(r*std::cos(t), r*std::sin(t), z0 + h*(z1 - z0));
    }, rho, E, nu);
}
static int body(model &m, const std::string &name, const Vec3 &x)
{
    rigid_body b;
    b.name = name;
    b.mass = 0.0;
    b.x = x;
    return m.add_body(b);
}
static solid_interface at_z(int b, double z)
{
    solid_interface s;
    s.body = b;
    s.lo(2) = s.hi(2) = z;
    return s;
}

static void test_block()
{
    std::cout<<"a block that floats"<<std::endl;
    // 6 x 4 x 3 m, 600 kg/m3, held only by the water; the massless body at its top follows
    const double a = 6.0, b = 4.0, h = 3.0, rho = 600.0, T = h*rho/rhow, z0 = -1.5;
    const solid_mesh f = bricks(6, 4, 3, false, [=](double x, double y, double z) {return Vec3(a*(x - 0.5), b*(y - 0.5), z0 + h*z);}, rho, 3.0e9, 0.2);
    const auto make = [&](model &m, solid_part *&sp, solid_water *&sw)
    {
        m.gravity = Vec3(0, 0, -g);
        const int t = body(m, "top", Vec3(0, 0, z0 + h));
        auto s = std::make_unique<solid_part>(m, "block", f, std::vector<solid_interface>{at_z(t, z0 + h)}, 3, 0.0, 0.0, m.gravity);
        sp = s.get();
        solid_water_settings st;
        st.rho = rhow; st.g = g; st.strips = 3;
        auto w = std::make_unique<solid_water>("water", *sp, nullptr, st);
        sw = w.get();
        m.add_load(std::move(s));
        m.add_load(std::move(w));
        return t;
    };
    solid_part *sp;
    solid_water *sw;
    // the pressure on the block at rest in its first position
    {
        model m;
        const int t = make(m, sp, sw);
        Vec3 F, M;
        double A;
        sw->force(m, 0.0, Vec3(0, 0, 0), F, M, A);
        check(std::fabs(F(2)/(rhow*g*a*b*1.5) - 1.0) < 1e-6 && F.head<2>().norm() < 1e-6*F(2) && M.norm() < 1e-6*F(2), fmt("buoyancy at 1.5 m draft %.4f kN, rho g V %.4f kN", F(2)/1e3, rhow*g*a*b*1.5/1e3));
        check(std::fabs(A/(a*b + 2.0*(a + b)*1.5) - 1.0) < 1e-6, fmt("wet area %.4f m2, bottom and sides to the water %.4f m2", A, a*b + 2.0*(a + b)*1.5));
        // turned by 30 deg about the vertical axis and moved: the same
        m.bodies[t].R = exp_so3(Vec3(0, 0, 0.5));
        m.bodies[t].x += Vec3(20, 10, 0);
        Vec3 F2;
        sw->force(m, 0.0, m.body(t).x, F2, M, A);
        check((F2 - F).norm() < 1e-6*F(2), "the same after a turn about the vertical axis and a shift");
    }
    {
        model m;
        const int t = make(m, sp, sw);
        // starts 0.3 m too high
        m.bodies[t].x(2) += 0.3;
        timeint_settings ts;
        ts.rho_inf = 1.0;
        timeint ti(ts);
        m.initialize(0.0);
        ti.initialize(m, 0.0);
        // heave about the draft T: M z'' = - rho g A z
        const double Tn = 2.0*M_PI*std::sqrt(T/g), dt = Tn/200.0, zm = z0 + h - (T - 1.5);
        std::vector<double> up;
        double last = m.body(t).x(2) - zm;
        for(int i=0; i<900; ++i)
        {
            ti.step(m, i*dt, dt);
            const double z = m.body(t).x(2) - zm;
            if(last < 0.0 && z >= 0.0) up.push_back((i + 1 - z/(z - last))*dt);
            last = z;
        }
        const double Ts = up.size() > 2 ? (up.back() - up.front())/(up.size() - 1) : 0.0;
        check(std::fabs(Ts/Tn - 1.0) < 2.0e-3, fmt("heave period without added mass %.4f s, 2 pi sqrt(T/g) %.4f s", Ts, Tn));
    }
    {
        // heel under a moment about x: M = rho g V GM sin(phi)
        model m;
        const int t = make(m, sp, sw);
        const double V = a*b*T, GM = b*b/(12.0*T) + 0.5*T - 0.5*h, phi = 0.02, Mx = rhow*g*V*GM*phi;
        m.add_load(std::make_unique<point_load>(t, Vec3::Zero(), Vec3(Mx, 0, 0)));
        m.add_load(std::make_unique<soft_hold>(t, 1.0e3));
        const static_result r = static_solve(m, 0.0);
        const Vec3 q = log_so3(m.body(t).R);
        check(std::fabs(q(0)/phi - 1.0) < 0.01, fmt("heel %.5f rad under rho g V GM phi with phi %.5f (GM %.3f m)", q(0), phi, GM));
        check(r.converged && std::fabs(m.body(t).x(2) - (z0 + h - (T - 1.5))) < 2.0e-3, fmt("draft %.4f m, rho_s/rho_w h %.4f m", 1.5 - (m.body(t).x(2) - z0 - h), T));
    }
}

static void test_waves()
{
    std::cout<<"a column in waves"<<std::endl;
    const double R = 5.0, d = 40.0, zb = -30.0, H = 0.02;
    const solid_mesh f = tube(4.0, R, zb, 6.0, 1, 48, 36);
    for(double T : {8.0, 14.0})
    {
        model m;
        m.gravity = Vec3(0, 0, -g);
        const int t = body(m, "top", Vec3(0, 0, 6));
        solid_part s(m, "column", f, {at_z(-1, zb), at_z(t, 6.0)}, 4, 0.0, 0.0, Vec3::Zero());
        auto w = std::make_shared<wave_field>(d, g);
        w->add_regular(H, T);
        solid_water_settings st;
        st.rho = rhow; st.g = g; st.depth = d; st.strips = 0;
        solid_water sw("water", s, w, st);
        const double k = w->components()[0].k, om = 2.0*M_PI/T, a = 0.5*H;
        check(std::fabs(sw.wettable_area()/(2.0*M_PI*R*36.0) - 1.0) < 3e-3, fmt("the inside of the tube is dry: %.1f m2 can get wet (outside %.1f m2)", sw.wettable_area(), 2.0*M_PI*R*36.0));
        // Froude-Krylov: rho g a pi R^2 2 J1(kR)/(kR) int k cosh k(z+d)/cosh kd dz sin(wt)
        const double F0 = rhow*g*a*M_PI*R*R*2.0*std::cyl_bessel_j(1, k*R)/(k*R)*(std::sinh(k*d) - std::sinh(k*(zb + d)))/std::cosh(k*d);
        double ps = 0.0, pc = 0.0;
        const int n = 16;
        for(int i=0; i<n; ++i)
        {
            Vec3 F, M;
            double A;
            sw.force(m, i*T/n, Vec3::Zero(), F, M, A);
            ps += 2.0/n*F(0)*std::sin(om*i*T/n);
            pc += 2.0/n*F(0)*std::cos(om*i*T/n);
        }
        const double Fa = std::hypot(ps, pc);
        check(std::fabs(Fa/F0 - 1.0) < 0.01, fmt("T %.0f s: force of the undisturbed waves %.3f N per m of height, closed form %.3f (kR %.2f)", T, Fa/H, F0/H, k*R));
        // with Ca 1: Morison's 1 + Ca with the velocity at the axis for long waves
        st.Ca = 1.0; st.D = 2.0*R;
        solid_water s2("water2", s, w, st);
        double qs = 0.0, qc = 0.0;
        for(int i=0; i<n; ++i)
        {
            Vec3 F, M;
            double A;
            s2.force(m, i*T/n, Vec3::Zero(), F, M, A);
            qs += 2.0/n*F(0)*std::sin(om*i*T/n);
            qc += 2.0/n*F(0)*std::cos(om*i*T/n);
        }
        const double kr = k*R, q = std::hypot(qs, qc)/Fa;
        check(std::fabs(q/2.0 - 1.0) < 0.5*kr*kr, fmt("   with Ca 1: %.3f times that (2 for long waves)", q));
    }
}

static void test_morison()
{
    std::cout<<"a column that moves in still water"<<std::endl;
    const double R = 2.0, zb = -20.0, zt = -4.0, Lz = zt - zb;
    const solid_mesh f = tube(1.5, R, zb, zt, 1, 48, 8);
    model m;
    m.gravity = Vec3(0, 0, -g);
    const int b = body(m, "bottom", Vec3(0, 0, zb)), t = body(m, "top", Vec3(0, 0, zt));
    solid_part s(m, "column", f, {at_z(b, zb), at_z(t, zt)}, 4, 0.0, 0.0, Vec3::Zero());
    solid_water_settings st;
    st.rho = rhow; st.g = g; st.Ca = 0.9; st.Cd = 0.7; st.D = 2.0*R;
    solid_water sw("water", s, nullptr, st);
    Vec3 F, M;
    double A;
    for(auto &q : m.bodies) q.vd = Vec3(0.5, 0, 0.3);
    sw.force(m, 0.0, Vec3::Zero(), F, M, A);
    const double Fa = -rhow*0.9*M_PI*R*R*Lz*0.5;
    check(std::fabs(F(0)/Fa - 1.0) < 0.01 && std::fabs(F(2)) < 1e-6*std::fabs(Fa), fmt("added mass force %.2f kN, -rho Ca pi R^2 L a %.2f kN, none along the axis", F(0)/1e3, Fa/1e3));
    for(auto &q : m.bodies) {q.vd.setZero(); q.v = Vec3(1.2, 1.6, 0.5);}
    sw.force(m, 0.0, Vec3::Zero(), F, M, A);
    const double Fd = 0.5*rhow*0.7*2.0*R*Lz*4.0;
    check(std::fabs(F.norm()/Fd - 1.0) < 0.01 && std::fabs(F(0)/F(1) - 0.75) < 1e-3 && F(0) < 0.0, fmt("drag at 2 m/s %.2f kN against the motion, Cd rho D L v^2/2 %.2f kN", F.norm()/1e3, Fd/1e3));
}

static void test_hoop()
{
    std::cout<<"stresses of a submerged tube"<<std::endl;
    const double Ro = 5.0, Ri = 4.5, zb = -60.0, zt = -20.0, E = 3.0e10, nu = 0.2;
    const solid_mesh f = tube(Ri, Ro, zb, zt, 2, 48, 60);
    const double c = std::sqrt(2.0*M_PI/48/std::sin(2.0*M_PI/48));
    for(bool flooded : {false, true})
    {
        model m;
        m.gravity = Vec3(0, 0, -g);
        const int t = body(m, "top", Vec3(0, 0, zt));
        auto sp = std::make_unique<solid_part>(m, "tube", f, std::vector<solid_interface>{at_z(-1, zb), at_z(t, zt)}, 6, 0.0, 0.0, Vec3::Zero());
        const solid_part &s = *sp;
        solid_water_settings st;
        st.rho = rhow; st.g = g; st.flooded = flooded; st.strips = 16;
        auto sw = std::make_unique<solid_water>("water", *sp, nullptr, st);
        m.add_load(std::move(sp));
        m.add_load(std::move(sw));
        static_solve(m, 0.0);
        VecX q;
        m.forces(0.0, q);
        for(double z : {-30.0, -40.0, -45.0})
        {
            const double p = rhow*g*(-z);
            const auto at = [&](double r)
            {
                const int k = s.surface_node(Vec3(c*r, 0, z));
                return s.stress(m, k)(1);
            };
            const double si = at(Ri), so = at(Ro);
            if(!flooded)
            {
                // Lame, pressure outside only
                const double q2 = Ro*Ro - Ri*Ri, li = -2.0*p*Ro*Ro/q2, lo = -p*(Ro*Ro + Ri*Ri)/q2;
                check(std::fabs(si/li - 1.0) < 0.02 && std::fabs(so/lo - 1.0) < 0.02, fmt("%.0f m deep: hoop stress inside %.3f, outside %.3f MPa", -z, si/1e6, so/1e6) + fmt("; Lame %.3f, %.3f", li/1e6, lo/1e6));
            }
            else if(z==-40.0)
                check(std::fabs(si/p + 1.0) < 0.1 && std::fabs(so/p + 1.0) < 0.1, fmt("flooded, %.0f m: %.3f, %.3f MPa, the water's pressure all around %.3f", -z, si/1e6, so/1e6, -p/1e6));
        }
        // shortening of the radius outside at 40 m
        if(!flooded)
        {
            std::vector<Vec3> x, u;
            std::vector<double> vm;
            s.surface_state(m, x, u, vm);
            const int k = s.surface_node(Vec3(c*Ro, 0, -40));
            const double p = rhow*g*40.0, q2 = Ro*Ro - Ri*Ri, ur = -p*Ro/(E*q2)*((1.0 - nu)*Ro*Ro + (1.0 + nu)*Ri*Ri);
            check(std::fabs(u[k](0)/ur - 1.0) < 0.03, fmt("radius outside at 40 m %.4f mm, Lame %.4f mm", u[k](0)*1e3, ur*1e3));
        }
    }
}

int main()
{
    test_block();
    test_waves();
    test_morison();
    test_hoop();
    std::cout<<(nfail ? std::to_string(nfail) + " tests FAILED" : std::string("all tests passed"))<<std::endl;
    return nfail ? 1 : 0;
}
