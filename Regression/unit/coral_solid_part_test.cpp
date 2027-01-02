/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

// Unit test of the elastic solid in a CORAL model (src/coral/solid/coral_solid_part): stiffness and stresses of a bar and
// a tube against beam theory, vibration frequencies, rigid motions of any size, momentum and energy of a body that
// flies and turns, weight at any attitude, tangent, meshes from Gmsh, errors in the input.
// Exit status 0 if all tests pass.

#include"coral/core/coral_gravity.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/solid/coral_fem_solid.h"
#include"coral/solid/coral_solid_mesh.h"
#include"coral/solid/coral_solid_part.h"
#include<array>
#include<cmath>
#include<cstdio>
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

static const double E = 2.1e11, nu = 0.3, rho = 7850.0, G = E/(2.0*(1.0 + nu));

static std::unique_ptr<solid_mesh> mesh(const std::string &s, double poisson=nu)
{
    fem_solid f;
    std::istringstream is("material 1 elastic 7850 2.1e11 " + std::to_string(poisson) + "\n" + s);
    f.read(is);
    f.build();
    return std::make_unique<solid_mesh>(solid_mesh::from(f));
}
static int body(model &m, const std::string &name, const Vec3 &x, double mass=0.0)
{
    rigid_body b;
    b.name = name;
    b.mass = mass;
    b.inertia = Mat3::Identity()*mass;
    b.x = x;
    return m.add_body(b);
}
static solid_interface at_x(int b, double x)
{
    solid_interface s;
    s.body = b;
    s.lo(0) = s.hi(0) = x;
    return s;
}

// bar along x, L 10, b (y) 1, h (z) 0.5
static const double L = 10.0, B = 1.0, H = 0.5;
static std::string bar(double hx, double hy, double hz)
{
    std::ostringstream o;
    o<<"lattice "<<hx<<" "<<hy<<" "<<hz<<" 0 0 0\nbox 0 "<<L<<" 0 "<<B<<" 0 "<<H<<" 1\n";
    return o.str();
}
static const double I = B*H*H*H/12.0, A = B*H;

static void test_cantilever()
{
    std::cout<<"cantilever under a load at its end"<<std::endl;
    // beam theory holds for a section that is free to contract: without lateral contraction (nu 0) the solid has to give it;
    // with nu 0.3 the clamps hold the section, 1 to 2 % stiffer
    const double P = 1.0e5;
    for(int n : {1, 2, 4, -2})
    {
        const double p = n < 0 ? nu : 0.0, tol = n < 0 ? 0.02 : 0.002;
        const double w = P*L*L*L/(3.0*E*I) + P*L/(10.0*(1.0 + p)/(12.0 + 11.0*p)*E/(2.0*(1.0 + p))*A);
        n = std::abs(n);
        model m;
        m.gravity = Vec3::Zero();
        const int b = body(m, "tip", Vec3(L, 0.5*B, 0.5*H));
        const auto f = mesh(bar(0.5, 0.5, H/n), p);
        auto s = std::make_unique<solid_part>(m, "bar", *f, std::vector<solid_interface>{at_x(-1, 0.0), at_x(b, L)}, 6, 0.0, 0.0, Vec3::Zero());
        const solid_part *sp = s.get();
        m.add_load(std::move(s));
        m.add_load(std::make_unique<point_load>(b, Vec3(0, 0, -P)));
        static_solve(m, 0.0);
        const double u = -(m.body(b).x(2) - 0.5*H);
        // bending stress at the top, half way: M z/I
        const int k = sp->surface_node(Vec3(0.5*L, 0.5*B, H));
        const double sx = sp->stress(m, k)(0), sb = P*(L - sp->surface_reference(k)(0))*0.5*H/I;
        check(std::fabs(u/w - 1.0) < tol, fmt("%.0f element(s) over the height: deflection %.5f m, beam theory %.5f m (ratio %.4f)", n, u, w, u/w) + fmt(", nu %.1f", p));
        check(std::fabs(sx/sb - 1.0) < 0.002, fmt("   stress at the top, half way %.3f MPa, M z/I %.3f MPa (ratio %.4f)", sx/1e6, sb/1e6, sx/sb));
    }
}

static void test_tube()
{
    std::cout<<"hollow square section: axial, bending, torsion"<<std::endl;
    const double a = 1.0, t = 0.125, Lt = 8.0;
    model m;
    m.gravity = Vec3::Zero();
    const int b = body(m, "tip", Vec3(Lt, 0.0, 0.0));
    const auto f = mesh("lattice 0.125 0.0625 0.0625 0 -0.5 -0.5\nbox 0 8 -0.5 0.5 -0.5 0.5 1\nremove 0 8 -0.375 0.375 -0.375 0.375\n");
    solid_part s(m, "tube", *f, {at_x(-1, 0.0), at_x(b, Lt)}, 0, 0.0, 0.0, Vec3::Zero());
    const MatX K = s.reduced_stiffness().bottomRightCorner<6,6>();
    const MatX C = K.inverse();
    const double c = a - 2.0*t, As = a*a - c*c, Is = (a*a*a*a - c*c*c*c)/12.0, am = a - t, Jt = am*am*am*t;
    check(std::fabs(K(0,0)*Lt/(E*As) - 1.0) < 0.01, fmt("EA from the solid / section: %.4f", K(0,0)*Lt/(E*As)));
    check(std::fabs(Lt/(C(4,4)*E*Is) - 1.0) < 0.01, fmt("EI from the solid / section: %.4f", Lt/(C(4,4)*E*Is)));
    const double GJ = Lt/C(3,3);
    // Saint-Venant's torsion constant of this section (membrane analogy, finite differences extrapolated to a mesh of
    // size 0) is 1.077 times Bredt's thin-walled am^3 t
    check(std::fabs(GJ/(1.077*G*Jt) - 1.0) < 0.02, fmt("GJ from the solid / Saint-Venant: %.4f (Bredt's thin-walled value: %.4f)", GJ/(1.077*G*Jt), GJ/(G*Jt)));
}

static void test_modes()
{
    std::cout<<"vibration"<<std::endl;
    const double c = std::sqrt(E*I/(rho*A))/(2.0*M_PI*L*L);
    {
        // both ends held: bending about the weak axis 4.7300^2
        model m;
        const auto f = mesh(bar(0.25, 0.5, 0.25));
        solid_part s(m, "bar", *f, {at_x(-1, 0.0), at_x(body(m, "b", Vec3(L, 0.5*B, 0.5*H)), L)}, 6, 0.0, 0.0, Vec3::Zero());
        const double f1 = 22.3733*c;
        check(std::fabs(s.frequencies()(0)/f1 - 1.0) < 0.03, fmt("clamped at both ends: %.3f Hz, Euler-Bernoulli %.3f Hz (shear and rotary inertia lower it)", s.frequencies()(0), f1));
        check(std::fabs(s.mass()/(rho*A*L) - 1.0) < 1e-10, fmt("mass %.3f kg", s.mass()));
    }
    {
        // a free bar between two massless bodies, let go bent: 4.7300^2 as well, the interfaces move
        model m;
        m.gravity = Vec3::Zero();
        const int a = body(m, "a", Vec3(0, 0.5*B, 0.5*H)), b = body(m, "b", Vec3(L, 0.5*B, 0.5*H));
        const auto f = mesh(bar(0.25, 0.5, 0.25));
        solid_part s(m, "bar", *f, {at_x(a, 0.0), at_x(b, L)}, 8, 0.0, 0.0, Vec3::Zero());
        const int n = 12 + s.nmode();
        MatX K = MatX::Zero(n, n);
        K.topLeftCorner(12, 12) = s.reduced_stiffness();
        for(int k=0; k<s.nmode(); ++k) K(12+k, 12+k) = std::pow(2.0*M_PI*s.frequencies()(k), 2);
        Eigen::GeneralizedSelfAdjointEigenSolver<MatX> es(K, s.reduced_mass());
        const double fr = std::sqrt(std::max(0.0, es.eigenvalues()(6)))/(2.0*M_PI), f0 = std::sqrt(std::fabs(es.eigenvalues()(5)))/(2.0*M_PI), f1 = 22.3733*c;
        check(std::fabs(fr/f1 - 1.0) < 0.02 && f0 < 1.0e-3*f1, fmt("free bar: %.3f Hz, Euler-Bernoulli %.3f Hz; the sixth rigid motion at %.1e Hz", fr, f1, f0));
    }
}

// two bodies tied to the ends of the bar, moved and turned as one
static void rigid_move(model &m, const Vec3 &c, const Vec3 &dx, const Mat3 &R)
{
    for(auto &b : m.bodies)
    {
        b.x = c + dx + R*(b.x - c);
        b.R = R*b.R;
    }
}

static void test_rigid()
{
    std::cout<<"large motions"<<std::endl;
    model m;
    m.gravity = Vec3::Zero();
    const int a = body(m, "a", Vec3(0, 0.5*B, 0.5*H)), b = body(m, "b", Vec3(L, 0.5*B, 0.5*H));
    const auto f = mesh(bar(0.5, 0.5, 0.25));
    auto sp = std::make_unique<solid_part>(m, "bar", *f, std::vector<solid_interface>{at_x(a, 0.0), at_x(b, L)}, 6, 0.0, 0.0, Vec3::Zero());
    const solid_part &s = *sp;
    m.add_load(std::move(sp));
    m.initialize(0.0);
    const Mat3 R = exp_so3(Vec3(0.7, -1.9, 1.1));
    rigid_move(m, Vec3(1, 2, 3), Vec3(100, -20, 5), R);
    VecX q;
    m.forces(0.0, q);
    check(q.cwiseAbs().maxCoeff() < 1.0e-5*E*A/L*1.0e-6, fmt("turned by 2.3 rad and moved by 100 m: largest force %.1e N (EA/L %.1e N/m)", q.cwiseAbs().maxCoeff(), E*A/L));

    // the same deformation in the turned frame: the same stresses
    model m0;
    m0.gravity = Vec3::Zero();
    const int b0 = (body(m0, "a", Vec3(0, 0.5*B, 0.5*H)), body(m0, "b", Vec3(L, 0.5*B, 0.5*H)));
    solid_part s0(m0, "bar", *f, {at_x(0, 0.0), at_x(b0, L)}, 6, 0.0, 0.0, Vec3::Zero());
    const Vec3 du(0.001, 0.02, -0.03), dt(0.002, 0.004, -0.003);
    m0.bodies[b0].x += du;
    m0.bodies[b0].R = exp_so3(dt)*m0.bodies[b0].R;
    m.bodies[b].x += R*du;
    m.bodies[b].R = R*exp_so3(dt)*R.transpose()*m.bodies[b].R;
    int k0, k1;
    const double v0 = s0.max_von_mises(m0, &k0), v1 = s.max_von_mises(m, &k1);
    check(std::fabs(v1/v0 - 1.0) < 1.0e-8 && k0==k1, fmt("deformed by the same amount: largest stress %.4f MPa, at the start attitude %.4f MPa", v1/1e6, v0/1e6));
    // equilibrium of the elastic forces about any point
    m.forces(0.0, q);
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    for(int i : {a, b}) {const Vec3 Fi = q.segment<3>(6*i); F += Fi; M += m.body(i).x.cross(Fi) + m.body(i).R*q.segment<3>(6*i+3);}
    const double Fm = q.segment<3>(6*b).norm();
    check(F.norm() < 1e-9*Fm && M.norm() < 1e-7*Fm*100.0, fmt("the elastic forces balance: |F| %.1e N, |M| %.1e N m (force on an end %.1e N)", F.norm(), M.norm(), Fm));

    // tangent against differences, at this deformed and turned state with velocities
    for(int i : {a, b}) {m.bodies[i].v = Vec3(1, 2, -1) + 0.1*i*Vec3::Ones(); m.bodies[i].w = Vec3(0.4, -0.3, 0.9); m.bodies[i].vd = Vec3(0.2, 0.1, 3); m.bodies[i].wd = Vec3(0.1, 0.5, -0.2);}
    for(int k=0; k<m.ncoord(); ++k) {m.cq(k) = 0.01*(k+1); m.cv(k) = 0.02; m.ca(k) = -0.3;}
    const double cK = 1.0, cC = 100.0, cM = 1.0e4;
    std::vector<triplet> Tr;
    s.tangent(m, 0.0, cK, cC, cM, Tr);
    MatX J = MatX::Zero(m.ndof(), m.ndof()), D = J;
    for(const auto &t : Tr) J(t.row(), t.col()) += t.value();
    const double e = 1.0e-6;
    for(int j=0; j<m.ndof(); ++j)
    {
        VecX f2[2];
        for(int sg=0; sg<2; ++sg)
        {
            const auto c = m.save_config();
            const auto bs = m.bodies;
            const VecX cv = m.cv, ca = m.ca;
            const double h = sg==0 ? e : -e;
            VecX d = VecX::Zero(m.ndof());
            d(j) = h*cK;
            m.set_config(c, d);
            if(j < 12)
            {
                rigid_body &bb = m.bodies[j/6];
                if(j%6 < 3) {bb.v(j%6) += h*cC; bb.vd(j%6) += h*cM;} else {bb.w(j%6-3) += h*cC; bb.wd(j%6-3) += h*cM;}
            }
            else {m.cv(j-12) += h*cC; m.ca(j-12) += h*cM;}
            m.forces(0.0, f2[sg]);
            m.bodies = bs; m.cv = cv; m.ca = ca;
            m.set_config(c, VecX::Zero(m.ndof()));
        }
        D.col(j) = (f2[0] - f2[1])/(2.0*e);
    }
    double err = 0.0;
    for(int j=0; j<m.ndof(); ++j) err = std::max(err, (J.col(j) - D.col(j)).norm()/D.col(j).norm());
    check(err < 1.0e-4, fmt("tangent against differences: %.1e", err));
}

static void test_flight()
{
    std::cout<<"flight of a bar that turns"<<std::endl;
    model m;
    m.gravity = Vec3::Zero();
    const int a = body(m, "a", Vec3(0, 0.5*B, 0.5*H), 2.0e3), b = body(m, "b", Vec3(L, 0.5*B, 0.5*H), 5.0e3);
    const auto f = mesh(bar(0.5, 0.5, 0.25));
    auto sp = std::make_unique<solid_part>(m, "bar", *f, std::vector<solid_interface>{at_x(a, 0.0), at_x(b, L)}, 6, 0.0, 0.0, Vec3::Zero());
    const solid_part &s = *sp;
    m.add_load(std::move(sp));
    const double mt = s.mass() + 7.0e3;
    const Vec3 c = (s.mass()*s.cog() + 2.0e3*m.body(a).x + 5.0e3*m.body(b).x)/mt, w(0.3, 0.5, 0.8), v(1.0, -2.0, 0.5);
    for(auto &q : m.bodies) {q.v = v + w.cross(q.x - c); q.w = q.R.transpose()*w;}
    timeint_settings ts;
    ts.rho_inf = 1.0;
    timeint ti(ts);
    ti.initialize(m, 0.0);
    // momentum of the solid from its own reduced mass: S^T M S vt, force and moment of the interfaces about the origin
    const auto mom = [&](Vec3 &p, Vec3 &h)
    {
        p.setZero(); h.setZero();
        const Mat3 R = m.body(a).R;                     // reference orientation 1
        VecX vt(12 + m.ncoord());
        for(int i=0; i<2; ++i) {vt.segment<3>(6*i) = R.transpose()*m.body(i).v; vt.segment<3>(6*i+3) = R.transpose()*(m.body(i).R*m.body(i).w);}
        vt.tail(m.ncoord()) = m.cv;
        const VecX pt = s.reduced_mass()*vt;
        for(int i=0; i<2; ++i)
        {
            const Vec3 pi = R*pt.segment<3>(6*i), hi = R*pt.segment<3>(6*i+3);
            const rigid_body &q = m.body(i);
            p += pi + q.mass*q.v;
            h += q.x.cross(pi + q.mass*q.v) + hi + q.R*(q.inertia*q.w);
        }
        return 0.5*vt.dot(pt) + m.kinetic_energy() + s.potential(m);
    };
    Vec3 p0, h0, p1, h1;
    const double e0 = mom(p0, h0);
    const double T = 20.0, dt = 0.01;
    for(int i=0; i<(int)(T/dt + 0.5); ++i) ti.step(m, i*dt, dt);
    const double e1 = mom(p1, h1);
    check((p1 - p0).norm() < 1.0e-6*p0.norm(), fmt("20 s, 3 turns: momentum changes by %.1e", (p1 - p0).norm()/p0.norm()));
    check((h1 - h0).norm() < 2.0e-3*h0.norm(), fmt("   angular momentum by %.1e", (h1 - h0).norm()/h0.norm()));
    check(std::fabs(e1/e0 - 1.0) < 2.0e-3, fmt("   energy by %.1e", e1/e0 - 1.0));
}

static void test_weight()
{
    std::cout<<"weight, the part on a body at any attitude"<<std::endl;
    // held by the ground at one end: deflection of the free end under its own weight, all of it from the modes and the
    // static correction (no second interface)
    const double q = rho*A*9.81, w = q*L*L*L*L/(8.0*E*I) + q*L*L/(2.0*10.0/12.0*0.5*E*A);     // nu 0
    double sx0 = 0.0;
    for(int turned=0; turned<2; ++turned)
    {
        model m;
        const auto f = mesh(bar(0.25, 0.5, 0.25), 0.0);
        const int a = body(m, "a", Vec3(0, 0.5*B, 0.5*H));
        const Mat3 R = turned ? exp_so3(Vec3(0.4, 1.2, -0.8)) : Mat3(Mat3::Identity());
        // the weight turned with the part: the same deflection in its axes
        const Vec3 g = R*Vec3(0, 0, -9.81);
        auto sp = std::make_unique<solid_part>(m, "bar", *f, std::vector<solid_interface>{at_x(a, 0.0)}, 4, 0.0, 0.0, g);
        const solid_part &s = *sp;
        m.add_load(std::move(sp));
        rigid_move(m, Vec3::Zero(), Vec3(3, 4, 5), R);
        VecX fr;
        m.forces(0.0, fr);
        // modes to their static values
        for(int k=0; k<m.ncoord(); ++k) m.cq(k) = fr(m.coord_dof(k))/std::pow(2.0*M_PI*s.frequencies()(k), 2);
        m.forces(0.0, fr);
        const Vec3 F = fr.head<3>(), M = m.body(a).R*fr.segment<3>(3);
        const Vec3 Mb = (R*(s.cog() - Vec3(0, 0.5*B, 0.5*H))).cross(s.mass()*g);
        check((F - s.mass()*g).norm() < 1e-8*s.mass()*9.81 && (M - Mb).norm() < 1e-6*Mb.norm(),
              fmt("force on the body: weight (%.1e), moment: weight times arm (%.1e)", (F - s.mass()*g).norm()/(s.mass()*9.81), (M - Mb).norm()/Mb.norm()));
        std::vector<Vec3> x, u;
        std::vector<double> vm;
        s.surface_state(m, x, u, vm);
        const int k = s.surface_node(Vec3(L, 0.5*B, H));
        const Vec3 X = s.surface_reference(k);
        const double d = -(R.transpose()*(x[k] - m.body(a).x) - (X - Vec3(0, 0.5*B, 0.5*H)))(2);
        const int ks = s.surface_node(Vec3(0.3*L, 0.5*B, H));
        const double xs = s.surface_reference(ks)(0), sx = s.stress(m, ks)(0), sb = 0.5*q*(L - xs)*(L - xs)*0.5*H/I;
        check(std::fabs(d/w - 1.0) < 0.002, fmt("   sag of the free end %.5f m, beam theory %.5f m", d, w));
        check(std::fabs(sx/sb - 1.0) < 0.01 && (!turned || std::fabs(sx/sx0 - 1.0) < 1e-8), fmt("   bending stress at 0.3 L %.3f MPa, beam theory %.3f MPa", sx/1e6, sb/1e6));
        sx0 = sx;
    }
}

// the bar as a Gmsh file: nx x ny x nz bricks, whole (8 nodes) or cut into six tetrahedra with 10 nodes; format 2.2 or 4.1
static std::string gmsh_bar(int nx, int ny, int nz, bool tet, bool v4)
{
    // lattice of the corners and the middles between them
    const int mx = 2*nx + 1, my = 2*ny + 1, mz = 2*nz + 1;
    const auto id = [&](int i, int j, int k) {return 1 + i + mx*(j + my*k);};
    std::vector<std::vector<int>> el;
    for(int k=0; k<nz; ++k)
        for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i)
            {
                const auto at = [&](int a, int b, int c) {return std::array<int,3>{2*i + 2*a, 2*j + 2*b, 2*k + 2*c};};
                const auto num = [&](const std::array<int,3> &p) {return id(p[0], p[1], p[2]);};
                if(!tet)
                {
                    el.push_back({num(at(0,0,0)), num(at(1,0,0)), num(at(1,1,0)), num(at(0,1,0)), num(at(0,0,1)), num(at(1,0,1)), num(at(1,1,1)), num(at(0,1,1))});
                    continue;
                }
                static const int perm[6][3] = {{0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0}};
                for(const auto &p : perm)
                {
                    std::array<std::array<int,3>,4> c;
                    int o[3] = {0, 0, 0};
                    c[0] = at(0, 0, 0);
                    for(int q=0; q<3; ++q) {o[p[q]] = 1; c[q+1] = at(o[0], o[1], o[2]);}
                    std::vector<int> n;
                    for(const auto &x : c) n.push_back(num(x));
                    static const int e[6][2] = {{0,1}, {1,2}, {0,2}, {0,3}, {2,3}, {1,3}};       // the order of Gmsh
                    for(const auto &q : e) n.push_back(id((c[q[0]][0] + c[q[1]][0])/2, (c[q[0]][1] + c[q[1]][1])/2, (c[q[0]][2] + c[q[1]][2])/2));
                    el.push_back(n);
                }
            }
    const int nn = mx*my*mz, type = tet ? 11 : 5;
    std::ostringstream o;
    o<<"$MeshFormat\n"<<(v4 ? "4.1" : "2.2")<<" 0 8\n$EndMeshFormat\n$PhysicalNames\n1\n3 1 \"bar\"\n$EndPhysicalNames\n$Nodes\n";
    const auto xyz = [&](int q) {const int i = q%mx, j = (q/mx)%my, k = q/(mx*my); o<<i*0.5*L/nx<<" "<<j*0.5*B/ny<<" "<<k*0.5*H/nz<<"\n";};
    if(v4)
    {
        o<<"1 "<<nn<<" 1 "<<nn<<"\n3 1 0 "<<nn<<"\n";
        for(int q=0; q<nn; ++q) o<<q+1<<"\n";
        for(int q=0; q<nn; ++q) xyz(q);
        o<<"$EndNodes\n$Elements\n1 "<<el.size()<<" 1 "<<el.size()<<"\n3 1 "<<type<<" "<<el.size()<<"\n";
    }
    else
    {
        o<<nn<<"\n";
        for(int q=0; q<nn; ++q) {o<<q+1<<" "; xyz(q);}
        o<<"$EndNodes\n$Elements\n"<<el.size()<<"\n";
    }
    for(size_t e=0; e<el.size(); ++e)
    {
        o<<e+1;
        if(!v4) o<<" "<<type<<" 2 1 1";
        for(int n : el[e]) o<<" "<<n;
        o<<"\n";
    }
    o<<"$EndElements\n";
    return o.str();
}

static void test_gmsh()
{
    std::cout<<"meshes from Gmsh"<<std::endl;
    const double P = 1.0e5, w = P*L*L*L/(3.0*E*I) + P*L/(10.0/12.0*0.5*E*A);
    double u0 = 0.0;
    for(int c=0; c<4; ++c)
    {
        const bool tet = c < 2, v4 = c%2;
        std::istringstream is(tet ? gmsh_bar(20, 2, 2, true, v4) : gmsh_bar(20, 2, 2, false, v4));
        const solid_mesh f = solid_mesh::read_gmsh(is, {"steel", rho, E, 0.0, 3.55e8}, 1.0);
        model m;
        m.gravity = Vec3::Zero();
        const int b = body(m, "tip", Vec3(L, 0.5*B, 0.5*H));
        auto s = std::make_unique<solid_part>(m, "bar", f, std::vector<solid_interface>{at_x(-1, 0.0), at_x(b, L)}, 4, 0.0, 0.0, Vec3::Zero());
        const solid_part *sp = s.get();
        m.add_load(std::move(s));
        m.add_load(std::make_unique<point_load>(b, Vec3(0, 0, -P)));
        static_solve(m, 0.0);
        const double u = -(m.body(b).x(2) - 0.5*H);
        const int k = sp->surface_node(Vec3(0.5*L, 0.5*B, H));
        const double sx = sp->stress(m, k)(0), sb = P*(L - sp->surface_reference(k)(0))*0.5*H/I;
        check(std::fabs(u/w - 1.0) < 0.003 && std::fabs(sx/sb - 1.0) < 0.01 && std::fabs(sp->mass()/(rho*A*L) - 1.0) < 1.0e-5,
              std::string(tet ? "tetrahedra" : "hexahedra") + (v4 ? ", format 4.1" : ", format 2.2") + fmt(": deflection / beam theory %.4f, stress / M z/I %.4f, mass / rho A L %.6f", u/w, sx/sb, sp->mass()/(rho*A*L)));
        if(!v4) u0 = u;
        else check(std::fabs(u/u0 - 1.0) < 1.0e-10, "   the same from both formats");
        // the surface is closed: the area vectors of its faces add up to zero, its volume is that of the bar
        std::vector<Vec3> x, d;
        std::vector<double> vm;
        sp->surface_state(m, x, d, vm);
        Vec3 a = Vec3::Zero();
        double V = 0.0;
        for(const auto &q : sp->surface())
            for(int t=0; t<(q[3] < 0 ? 1 : 2); ++t)
            {
                const Vec3 &p0 = sp->surface_reference(q[0]), &p1 = sp->surface_reference(q[t+1]), &p2 = sp->surface_reference(q[t+2]);
                a += 0.5*(p1 - p0).cross(p2 - p0);
                V += p0.dot((p1 - p0).cross(p2 - p0))/6.0;
            }
        if(!v4) check(a.norm() < 1.0e-10 && std::fabs(V/(A*L) - 1.0) < 1.0e-10, fmt("   surface closed, normals outwards: volume / b h L %.10f", V/(A*L)));
    }
    const auto fails = [](const std::string &t, const std::string &what)
    {
        try {std::istringstream is(t); solid_mesh::read_gmsh(is, {"steel", rho, E, nu, 0.0});}
        catch(const std::exception &e) {return std::string(e.what()).find(what) != std::string::npos;}
        return false;
    };
    {
        // Gmsh 5 writes 4.2: the nodes and elements as in 4.1
        std::string t = gmsh_bar(4, 1, 1, true, true);
        t.replace(t.find("4.1"), 3, "4.2");
        std::istringstream is(t);
        check(solid_mesh::read_gmsh(is, {"steel", rho, E, 0.0, 0.0}).elements.size()==24, "format 4.2");
    }
    check(fails("$MeshFormat\n4.1 1 8\n", "binary"), "a binary file");
    check(fails("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n$EndNodes\n$Elements\n1\n1 4 0 1 2 3 4\n$EndElements\n", "first order"),
          "tetrahedra of first order");
}

static void test_errors()
{
    std::cout<<"errors"<<std::endl;
    const auto fails = [](const std::string &g, std::vector<double> xs, const std::string &what)
    {
        model m;
        try
        {
            const auto f = mesh(g);
            std::vector<solid_interface> v;
            for(double x : xs) v.push_back(at_x(body(m, "b" + std::to_string(m.nbody()), Vec3(x, 0, 0)), x));
            solid_part s(m, "p", *f, v, 4, 0.0, 0.0, Vec3::Zero());
        }
        catch(const std::exception &e) {return std::string(e.what()).find(what) != std::string::npos;}
        return false;
    };
    check(fails(bar(0.5, 0.5, 0.25), {}, "no interface"), "no interface");
    check(fails(bar(0.5, 0.5, 0.25), {5.2}, "0 nodes"), "an interface without nodes");
    check(fails(bar(0.5, 0.5, 0.25), {0.0, 0.0}, "share a node"), "two bodies on the same nodes");
    check(fails("lattice 0.5 0.5 0.5 0 0 0\nbox 0 2 0 1 0 1 1\nbox 4 6 0 1 0 1 1\n", {0.0}, "not connected"), "a piece without an interface");
}

int main()
{
    test_cantilever();
    test_tube();
    test_modes();
    test_rigid();
    test_flight();
    test_weight();
    test_gmsh();
    test_errors();
    std::cout<<(nfail ? std::to_string(nfail) + " tests FAILED" : std::string("all tests passed"))<<std::endl;
    return nfail ? 1 : 0;
}
