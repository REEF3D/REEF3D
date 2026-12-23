// Standalone tests of the REEF3D::CORAL shells and plates (src/coral/structure/coral_shell, coral_shell_mesh): no MPI, no
// REEF3D.
// Build:  see coral_tests.sh (links all CORAL objects)
// Run:    ./coral_shell_test
//
// Tests: the triangle (rigid motions free of stress, patch tests of membrane and bending on an irregular mesh, in-plane
// bending of a slender strip); large rigid rotations of a curved shell without strain; the tangent (stiffness and damping)
// against finite differences in a deformed state; a square plate under uniform pressure, simply supported and clamped,
// against Timoshenko's series; the Scordelis-Lo roof; the pinched cylinder with end diaphragms; roll-up of a strip into a
// circle under the end moment 2 pi D b/L; the frequencies of a free square plate; a shell on
// a rigid body; meshes (cylinder with a conical bottom, .obj, STL).
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_gravity.h"
#include"coral/structure/coral_shell.h"
#include"coral/structure/coral_shell_mesh.h"
#include"coral/linear/coral_modes.h"
#include<cmath>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<memory>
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

// dead forces and moments (global) on bodies
class loads : public load
{
public:
    std::string name() const override {return "loads";}
    coupling_kind coupling() const override {return coupling_kind::diagonal;}
    void eval(const model &m, double, VecX &f) const override
    {
        for(const auto &p : L)
        {
            f.segment<3>(6*p.b) += scale*p.F;
            f.segment<3>(6*p.b+3) += scale*(m.body(p.b).R.transpose()*p.M + p.Mb);
        }
    }
    struct item {int b; Vec3 F, M, Mb;};     // Mb: a moment that turns with the body
    std::vector<item> L;
    double scale = 1.0;
};
static loads &add_loads(model &m) {return static_cast<loads&>(m.add_load(std::make_unique<loads>()));}

static const double inf = 1.0e9;
static shell_box all(double x0=-inf, double x1=inf, double y0=-inf, double y1=inf, double z0=-inf, double z1=inf)
{
    return {Vec3(x0, y0, z0), Vec3(x1, y1, z1)};
}
// the nodes' areas times a pressure as forces along F
static void uniform(const model &, const shell &s, const shell_mesh &q, const Vec3 &F, loads &l)
{
    std::vector<double> A(q.x.size(), 0.0);
    for(const auto &c : q.cell)
    {
        const double a = c.size()==3 ? 0.5*(q.x[c[1]]-q.x[c[0]]).cross(q.x[c[2]]-q.x[c[0]]).norm()
                                     : 0.5*(q.x[c[2]]-q.x[c[0]]).cross(q.x[c[3]]-q.x[c[1]]).norm();
        for(int i : c) A[i] += a/c.size();
    }
    for(size_t i=0; i<A.size(); ++i)
        if(s.node(i).body >= 0)
            l.L.push_back({s.node(i).body, A[i]*F, Vec3::Zero(), Vec3::Zero()});
}
static int nearest(const model &, const shell &s, const Vec3 &p)
{
    int b = 0;
    for(int i=0; i<s.nnode(); ++i)
        if((s.position0(i) - p).norm() < (s.position0(b) - p).norm()) b = i;
    return b;
}

static void test_triangle()
{
    std::cout<<"triangle: rigid motions, patch tests, in-plane bending"<<std::endl;
    const shell_section s = shell_section::isotropic(1.0e7, 0.3, 0.1, 1000.0);
    const double x[3] = {0.1, 1.3, 0.4}, y[3] = {-0.2, 0.3, 1.1};
    shell::Mat9 Km, Kb;
    Eigen::Matrix<double,3,9> N, M;
    shell::membrane_stiffness(x, y, s, Km, N);
    shell::bending_stiffness(x, y, s, Kb, M);
    // rigid motions: u, v, rotation; w = 1, x, y
    Eigen::Matrix<double,9,3> Rm, Rb;
    Eigen::Matrix<double,9,3> Em, Eb;       // constant strains xx, yy, xy; constant curvatures w = -x^2/2, -y^2/2, -x y/2
    for(int a=0; a<3; ++a)
    {
        Rm.block<3,3>(3*a, 0) << 1, 0, -y[a], 0, 1, x[a], 0, 0, 1;
        Rb.block<3,3>(3*a, 0) << 1, x[a], y[a], 0, 0, 1, 0, -1, 0;
        Em.block<3,3>(3*a, 0) << x[a], 0, 0.5*y[a], 0, y[a], 0.5*x[a], 0, 0, 0;
        Eb.block<3,3>(3*a, 0) << -0.5*x[a]*x[a], -0.5*y[a]*y[a], -0.5*x[a]*y[a], 0, -y[a], -0.5*x[a], x[a], 0, 0.5*y[a];
    }
    check((Km*Rm).cwiseAbs().maxCoeff() < 1e-12*Km.cwiseAbs().maxCoeff()*10 && (Kb*Rb).cwiseAbs().maxCoeff() < 1e-12*Kb.cwiseAbs().maxCoeff()*10,
          "rigid motions free of forces");
    const double A = 0.5*((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]));
    Mat3 C = Mat3::Zero();
    C << 1, s.nu, 0, s.nu, 1, 0, 0, 0, 0.5*(1-s.nu);
    const Mat3 Um = Em.transpose()*Km*Em, Ub = Eb.transpose()*Kb*Eb;
    check((Um - A*s.Cm*C).cwiseAbs().maxCoeff() < 1e-10*A*s.Cm && (Ub - A*s.D*C).cwiseAbs().maxCoeff() < 1e-10*A*s.D,
          "energy of constant strains and curvatures exact");
    check((N*Em - s.Cm*C).cwiseAbs().maxCoeff() < 1e-10*s.Cm && (M*Eb - s.D*C).cwiseAbs().maxCoeff() < 1e-10*s.D,
          "resultants of constant strains and curvatures exact");
    Eigen::SelfAdjointEigenSolver<shell::Mat9> em(Km), eb(Kb);
    check(em.eigenvalues()(2) < 1e-9*em.eigenvalues()(8) && em.eigenvalues()(3) > 1e-6*em.eigenvalues()(8)
          && eb.eigenvalues()(2) < 1e-9*eb.eigenvalues()(8) && eb.eigenvalues()(3) > 1e-6*eb.eigenvalues()(8), "three zero-energy modes each");
    // slender strip in in-plane bending: cells of aspect ratio 1 and 8, tip moment: M L^2/(2 E I)
    for(int n : {16, 2})
    {
        model m;
        m.gravity.setZero();
        const double L = 16.0, H = 1.0, E = 1.0e7, t = 0.1, Mz = 1.0;
        shell_spec sp;
        sp.name = "s";
        sp.mesh = shell_mesh::plate(Vec3(0, 0, 0), Vec3(L, 0, 0), Vec3(0, H, 0), n, 1);
        sp.section = shell_section::isotropic(E, 0.0, t, 1000.0);
        sp.support = {{all(0, 0, H, H), {true, false, true}}, {all(0, 0, 0, 0), {true, true, true}}, {all(L, L), {false, false, true}}};
        const shell &s2 = add_shell(m, sp);
        loads &l = add_loads(m);
        for(int j=0; j<2; ++j)
            l.L.push_back({s2.node(j*(n+1) + n).body, Vec3(j ? -Mz/H : Mz/H, 0, 0), Vec3::Zero(), Vec3::Zero()});
        const static_result r = static_solve(m, 0.0);
        const double v = m.body(s2.node(n).body).x(1), vex = Mz*L*L/(2.0*E*t*H*H*H/12.0);
        check(r.converged && std::fabs(v/vex - 1.0) < 0.02, fmt("in-plane bending, cells of aspect %.0f: tip %.5e m against %.5e m", L/n/H, v, vex));
    }
}

static void test_rigid_and_tangent()
{
    std::cout<<"large rigid rotation, tangent"<<std::endl;
    model m;
    m.gravity.setZero();
    shell_spec sp;
    sp.name = "c";
    sp.mesh = shell_mesh::cylinder(0, 0, 1.0, 0.0, 1.0, 8, 2, 2, -0.5);
    sp.section = shell_section::isotropic(1.0e7, 0.3, 0.05, 1000.0);
    sp.beta = 0.01;
    const shell &s = add_shell(m, sp);
    std::vector<Vec3> x0;
    for(const auto &b : m.bodies) x0.push_back(b.x);
    const Mat3 R = exp_so3(Vec3(1.7, -0.9, 2.0));
    const Vec3 om(0.3, 1.1, -0.6);
    for(size_t i=0; i<m.bodies.size(); ++i)
    {
        rigid_body &b = m.bodies[i];
        b.x = R*x0[i] + Vec3(3, 4, 5);
        b.R = R;
        b.v = om.cross(R*x0[i]);
        b.w = R.transpose()*om;
    }
    VecX f = VecX::Zero(m.ndof());
    s.eval(m, 0.0, f);
    check(f.cwiseAbs().maxCoeff() < 1e-8*sp.section.Cm && s.potential(m) < 1e-12*sp.section.Cm, fmt("turned by 160 deg and spinning: largest force %.2e N", f.cwiseAbs().maxCoeff()));
    // deformed state: tangent against central differences of eval
    auto rnd = [](int k) {return std::sin(12.9898*k + 4.1)*std::cos(3.7*k);};
    int k = 0;
    for(auto &b : m.bodies)
    {
        for(int c=0; c<3; ++c) {b.x(c) += 0.03*rnd(++k); b.v(c) += 0.2*rnd(++k); b.w(c) += 0.3*rnd(++k);}
        b.R = b.R*exp_so3(0.15*Vec3(rnd(k+1), rnd(k+2), rnd(k+3)));
    }
    const int n = m.ndof();
    std::vector<triplet> T;
    s.tangent(m, 0.0, 1.0, 0.0, 0.0, T);
    MatX K = MatX::Zero(n, n), Kf = K, Cn = K, Cf = K;
    for(const auto &t : T) K(t.row(), t.col()) += t.value();
    T.clear();
    s.tangent(m, 0.0, 0.0, 1.0, 0.0, T);
    for(const auto &t : T) Cn(t.row(), t.col()) += t.value();
    const model::config c0 = m.save_config();
    for(int i=0; i<n; ++i)
    {
        VecX d = VecX::Zero(n), fp = VecX::Zero(n), fm = VecX::Zero(n);
        d(i) = 1e-5;
        m.set_config(c0, d); s.eval(m, 0.0, fp);
        m.set_config(c0, -d); s.eval(m, 0.0, fm);
        Kf.col(i) = (fp - fm)/2e-5;
        m.set_config(c0, VecX::Zero(n));
        rigid_body &b = m.bodies[i/6];
        double &q = i%6 < 3 ? b.v(i%6) : b.w(i%6-3);
        const double q0 = q;
        fp.setZero(); fm.setZero();
        q = q0 + 1e-3; s.eval(m, 0.0, fp);
        q = q0 - 1e-3; s.eval(m, 0.0, fm);
        q = q0;
        Cf.col(i) = (fp - fm)/2e-3;
    }
    check((K - Kf).norm() < 1e-6*Kf.norm() && (Cn - Cf).norm() < 1e-8*Cf.norm(), fmt("tangent against finite differences: stiffness %.1e, damping %.1e", (K-Kf).norm()/Kf.norm(), (Cn-Cf).norm()/Cf.norm()));
    // the force is the gradient of the potential (undamped)
    for(auto &b : m.bodies) {b.v.setZero(); b.w.setZero();}
    f.setZero();
    s.eval(m, 0.0, f);
    VecX g(n);
    for(int i=0; i<n; ++i)
    {
        VecX d = VecX::Zero(n);
        d(i) = 1e-5;
        m.set_config(c0, d); const double ep = s.potential(m);
        m.set_config(c0, -d); const double em = s.potential(m);
        g(i) = -(ep - em)/2e-5;
    }
    check((f - g).norm() < 1e-6*f.norm(), fmt("force = -gradient of the energy: %.1e", (f-g).norm()/f.norm()));
}

static void test_plates()
{
    std::cout<<"square plate under uniform pressure (nu 0.3)"<<std::endl;
    const double a = 1.0, p = 1.0;
    const shell_section sec = shell_section::isotropic(2.1e11, 0.3, 0.005, 7850.0);
    // Timoshenko & Woinowsky-Krieger: centre deflection 0.00406235 (simply supported), 0.00126532 (clamped) p a^4/D,
    // centre moment 0.0478864 and 0.0229051 p a^2
    for(int cl=0; cl<2; ++cl)
    {
        double e8 = 0.0;
        for(int n : {8, 16})
        {
            model m;
            m.gravity.setZero();
            shell_spec sp;
            sp.name = "p";
            sp.mesh = shell_mesh::plate(Vec3::Zero(), Vec3(a, 0, 0), Vec3(0, a, 0), n, n);
            sp.section = sec;
            for(const shell_box &b : {all(0, 0), all(a, a), all(-inf, inf, 0, 0), all(-inf, inf, a, a)})
            {
                if(cl) sp.clamp.push_back(b);
                else   sp.support.push_back({b, {false, false, true}});
            }
            if(!cl)
            {
                // the corner nodes lie on two edges: one support each
                sp.support = {{all(0, 0), {false, false, true}}, {all(a, a), {false, false, true}},
                              {all(1e-3, a-1e-3, 0, 0), {false, false, true}}, {all(1e-3, a-1e-3, a, a), {false, false, true}},
                              {all(a/2, a/2, a/2, a/2), {true, true, false}}, {all(0, 0, a/2, a/2), {false, true, false}}};
            }
            const shell &s = add_shell(m, sp);
            loads &l = add_loads(m);
            uniform(m, s, sp.mesh, Vec3(0, 0, p), l);
            const static_result r = static_solve(m, 0.0);
            const double w = s.position(m, nearest(m, s, Vec3(a/2, a/2, 0)))(2)*sec.D/p, wex = cl ? 0.00126532 : 0.00406235;
            const double e = w/wex - 1.0;
            const shell_resultants q = s.resultants(m)[n/2*n + n/2];
            if(n==8) e8 = e;
            else check(r.converged && std::fabs(e) < 0.012 && std::fabs(e) < 0.4*std::fabs(e8) && std::fabs(std::fabs(q.M(0))/(cl ? 0.0229051 : 0.0478864) - 1.0) < 0.04,
                       fmt(cl ? "clamped: centre %.6f p a^4/D, error %.2f %% (8 x 8: %.2f %%); moment beside the centre %.5f p a^2"
                              : "simply supported: centre %.6f p a^4/D, error %.2f %% (8 x 8: %.2f %%); moment beside the centre %.5f p a^2", w, 100*e, 100*e8, std::fabs(q.M(0))));
        }
    }
}

static void test_curved()
{
    std::cout<<"curved shells"<<std::endl;
    // Scordelis-Lo roof: R 25, L 50, 80 deg, t 0.25, E 4.32e8, nu 0, 90 per area; ends on diaphragms; the middle of the free edge: 0.3024
    // (the reference of the finite element literature), deep-shell value 0.3006
    double e[2];
    int k = 0;
    for(int n : {8, 16})
    {
        model m;
        m.gravity.setZero();
        shell_spec sp;
        sp.name = "r";
        sp.mesh = shell_mesh::plate(Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 1, 0), n, n);
        for(Vec3 &x : sp.mesh.x)
        {
            const double th = (x(0) - 0.5)*80.0*M_PI/180.0;
            x = Vec3(25.0*std::sin(th), 50.0*x(1), 25.0*std::cos(th));
        }
        sp.section = shell_section::isotropic(4.32e8, 0.0, 0.25, 1.0);
        sp.support = {{all(-inf, inf, 0, 0), {true, false, true}}, {all(-inf, inf, 50, 50), {true, false, true}},
                      {all(-1e-6, 1e-6, 25, 25), {false, true, false}}};
        const shell &s = add_shell(m, sp);
        loads &l = add_loads(m);
        uniform(m, s, sp.mesh, Vec3(0, 0, -90.0e-4), l);        // small: the reference is the linear solution
        const static_result r = static_solve(m, 0.0);
        const int i = nearest(m, s, Vec3(25.0*std::sin(40.0*M_PI/180.0), 25.0, 25.0*std::cos(40.0*M_PI/180.0)));
        const double w = -1.0e4*(s.position(m, i)(2) - s.position0(i)(2));
        e[k++] = w/0.3024 - 1.0;
        if(n==16) check(r.converged && std::fabs(e[1]) < 0.015, fmt("Scordelis-Lo roof 16 x 16: %.4f against 0.3024, %.2f %% (8 x 8: %.2f %%)", w, 100*e[1], 100*e[0]));
    }
    // pinched cylinder with rigid end diaphragms: R 300, L 600, t 3, E 3e6, nu 0.3, F 1: 1.8248e-5 under the load
    k = 0;
    for(int n : {8, 16})
    {
        model m;
        m.gravity.setZero();
        shell_spec sp;
        sp.name = "c";
        sp.mesh = shell_mesh::cylinder(0, 0, 300.0, -300.0, 300.0, 4*n, 2*n);
        sp.section = shell_section::isotropic(3.0e6, 0.3, 3.0, 1.0);
        sp.support = {{all(-inf, inf, -inf, inf, -300, -300), {true, true, false}}, {all(-inf, inf, -inf, inf, 300, 300), {true, true, false}},
                      {all(0, inf, -1e-6, 1e-6, 0, 0), {false, false, true}}};
        const shell &s = add_shell(m, sp);
        loads &l = add_loads(m);
        const int i = nearest(m, s, Vec3(300, 0, 0)), j = nearest(m, s, Vec3(-300, 0, 0));
        l.L.push_back({s.node(i).body, Vec3(-1, 0, 0), Vec3::Zero(), Vec3::Zero()});
        l.L.push_back({s.node(j).body, Vec3(1, 0, 0), Vec3::Zero(), Vec3::Zero()});
        const static_result r = static_solve(m, 0.0);
        const double w = 0.5*((s.position0(i) - s.position(m, i))(0) - (s.position0(j) - s.position(m, j))(0));
        e[k++] = w/1.8248e-5 - 1.0;
        if(n==16) check(r.converged && std::fabs(e[1]) < 0.08 && std::fabs(e[1]) < std::fabs(e[0]), fmt("pinched cylinder, 16 cells per quadrant: %.4e against 1.8248e-05, %.2f %% (8: %.2f %%)", w, 100*e[1], 100*e[0]));
    }
}

static void test_rollup()
{
    std::cout<<"roll-up of a strip into a circle"<<std::endl;
    model m;
    m.gravity.setZero();
    const double L = 12.0, b = 1.0;
    const int n = 24;
    shell_spec sp;
    sp.name = "s";
    sp.mesh = shell_mesh::plate(Vec3::Zero(), Vec3(L, 0, 0), Vec3(0, b, 0), n, 1);
    sp.section = shell_section::isotropic(1.2e6, 0.0, 0.1, 1.0);
    sp.clamp = {all(0, 0)};
    const shell &s = add_shell(m, sp);
    loads &l = add_loads(m);
    for(int j=0; j<2; ++j)
        l.L.push_back({s.node(j*(n+1) + n).body, Vec3::Zero(), Vec3(0, -M_PI*sp.section.D*b/L, 0), Vec3::Zero()});
    bool ok = true;
    for(int k=1; k<=20 && ok; ++k)
    {
        l.scale = 2.0*k/20.0*0.5*1.0;
        ok = static_solve(m, 0.0).converged;
    }
    const Vec3 tip = 0.5*(s.position(m, n) + s.position(m, 2*n+1));
    check(ok && (tip - Vec3(0, 0.5*b, 0)).norm() < 0.02*L, fmt("tip after one turn at (%.4f, %.4f, %.4f) m, L %.0f m", tip(0), tip(1), tip(2), L));
    const double kap = s.resultants(m)[n/2].M(0)/sp.section.D;
    check(std::fabs(std::fabs(kap)*L/(2.0*M_PI) - 1.0) < 0.02, fmt("curvature %.4f 1/m against %.4f", std::fabs(kap), 2.0*M_PI/L));
}

static void test_modes()
{
    std::cout<<"natural frequencies"<<std::endl;
    const shell_section sec = shell_section::isotropic(2.1e11, 0.3, 0.01, 7850.0);
    const double a = 1.0, w0 = std::sqrt(sec.D/(sec.m*a*a*a*a));
    // free plate, nu 0.3 (Leissa 1973)
    const double ref[3] = {13.489, 19.789, 24.432};
    double l[2][3], e = 0.0, e12 = 0.0, x[3];
    bool ok = true;
    for(int q=0; q<2; ++q)
    {
        model m;
        m.gravity.setZero();
        shell_spec sp;
        sp.name = "p";
        sp.mesh = shell_mesh::plate(Vec3::Zero(), Vec3(a, 0, 0), Vec3(0, a, 0), 6*(q+1), 6*(q+1));
        sp.section = sec;
        add_shell(m, sp);
        const mode_result r = modes(m, 0.0, 9);
        ok = ok && r.frequency(5) < 1e-3*r.frequency(6);
        for(int k=0; k<3; ++k) l[q][k] = 2.0*M_PI*r.frequency(6+k)/w0;
    }
    for(int k=0; k<3; ++k)
    {
        x[k] = (4.0*l[1][k] - l[0][k])/3.0;
        e = std::max(e, std::fabs(x[k]/ref[k] - 1.0));
        e12 = std::max(e12, std::fabs(l[1][k]/ref[k] - 1.0));
    }
    check(ok && e < 0.015 && e12 < 0.04, fmt("free plate: %.3f, %.3f, %.3f (Leissa 13.489, 19.789, 24.432), largest error %.2f %%", x[0], x[1], x[2], 100*e)
          + fmt(" extrapolated from 6 x 6 and 12 x 12 (12 x 12: %.2f %%)", 100*e12));
}

// a square membrane held at its edge under the pretension T0: the frequency and the sag of the linear theory of membranes
static void test_pretension()
{
    std::cout<<"pretension"<<std::endl;
    const double a = 1.0, T0 = 15.0, rho_a = 0.18;
    double e[2], z[2];
    for(int q=0; q<2; ++q)
    {
        model m;
        m.gravity.setZero();
        shell_spec sp;
        sp.name = "p";
        sp.mesh = shell_mesh::plate(Vec3::Zero(), Vec3(a, 0, 0), Vec3(0, a, 0), 8*(q+1), 8*(q+1));
        sp.section.Cm = 600.0;
        sp.section.D = 1.0e-4;
        sp.section.m = rho_a;
        sp.section.nu = 0.45;
        sp.section.fabric = true;
        sp.section.T0 = T0;
        shell_box edge[4];
        for(shell_box &b : edge) {b.lo.setConstant(-1e30); b.hi.setConstant(1e30);}
        edge[0].hi(0) = 1e-9; edge[1].lo(0) = a - 1e-9; edge[2].hi(1) = 1e-9; edge[3].lo(1) = a - 1e-9;
        for(const shell_box &b : edge) sp.clamp.push_back(b);
        shell &s = add_shell(m, sp);
        const std::vector<shell_resultants> r = s.resultants(m);
        double dT = 0.0;
        for(const auto &c : r) dT = std::max(dT, (c.N - Vec3(T0, T0, 0)).norm());
        check(dT < 1e-10*T0, fmt("uniform tension: difference %.1e N/m", dT));
        // the mode with the largest share of the mass moving up as one (the nodes also turn on their own, with little stiffness)
        const mode_result f = modes(m, 0.0, 60);
        double best = 0.0;
        for(int k=0; k<(int)f.frequency.size(); ++k)
        {
            double L = 0.0;
            for(int b=0; b<m.nbody(); ++b) L += m.body(b).mass*f.shape(6*b+2, k);
            if(L*L/f.mass(k) > best) {best = L*L/f.mass(k); e[q] = f.frequency(k)/(std::sqrt(2.0*T0/rho_a)/(2.0*a)) - 1.0;}
        }
        m.gravity = Vec3(0, 0, -0.1);
        m.add_load(std::make_unique<gravity_load>());
        const static_result sr = static_solve(m, 0.0);
        z[q] = 0.0;
        for(int i=0; i<s.nnode(); ++i) z[q] = std::max(z[q], -s.position(m, i)(2));
        z[q] = z[q]/(0.0736713*rho_a*0.1*a*a/T0) - 1.0;
        check(sr.converged, "sag: static equilibrium");
    }
    check(std::fabs(e[1]) < 0.01 && std::fabs(z[1]) < 0.02, fmt("frequency %.2f %% (8 x 8: %.2f %%), sag %.2f %%", 100*e[1], 100*e[0], 100*z[1])
          + fmt(" (8 x 8: %.2f %%) off the membrane theory", 100*z[0]));
}

static void test_attach()
{
    std::cout<<"a plate on a rigid body, free flight"<<std::endl;
    model m;
    m.gravity.setZero();
    rigid_body b;
    b.name = "hub";
    b.mass = 10.0;
    b.inertia = Mat3::Identity();
    b.x = Vec3(-0.5, 0.5, 0);
    m.add_body(b);
    shell_spec sp;
    sp.name = "p";
    sp.mesh = shell_mesh::plate(Vec3::Zero(), Vec3(2, 0, 0), Vec3(0, 1, 0), 4, 2);
    sp.section = shell_section::isotropic(1.0e8, 0.3, 0.02, 1000.0);
    sp.attach = {{all(0, 0), 0}};
    const shell &s = add_shell(m, sp);
    double M = 0.0;
    for(const auto &q : m.bodies) M += q.mass;
    for(const auto &q : m.point_masses) M += q.mass;
    check(std::fabs(M - 10.0 - 40.0) < 1e-10 && s.node(0).body==0, fmt("mass %.6f kg (hub 10, plate 40)", M));
    // spin the hub and let go: linear momentum and energy kept
    m.bodies[0].w = Vec3(0, 1.0, 0);
    timeint_settings ts;
    ts.rho_inf = 1.0;
    timeint ti(ts);
    ti.initialize(m, 0.0);
    auto mom = [&]()
    {
        Vec3 p = Vec3::Zero();
        for(const auto &q : m.bodies) p += q.mass*q.v;
        for(const auto &q : m.point_masses) p += q.mass*m.body(q.body).point_velocity(q.s);
        return p;
    };
    const Vec3 p0 = mom();
    const double e0 = m.kinetic_energy() + m.potential_energy();
    bool ok = true;
    for(int k=0; k<200 && ok; ++k) ok = ti.step(m, k*0.002, 0.002);
    const double e1 = m.kinetic_energy() + m.potential_energy();
    check(ok && (mom() - p0).norm() < 1e-4 && std::fabs(e1/e0 - 1.0) < 0.02, fmt("momentum change %.1e, energy change %.2f %%", (mom()-p0).norm(), 100*(e1/e0-1)));
}

static void test_mesh()
{
    std::cout<<"meshes"<<std::endl;
    const shell_mesh c = shell_mesh::cylinder(1, 2, 3.0, -4.0, 0.0, 64, 8, 6, -6.0);
    const double A = 2.0*M_PI*3.0*4.0 + M_PI*3.0*std::sqrt(9.0 + 4.0);
    // closed below: the area vectors sum to that of the open top, volume by the divergence theorem
    Vec3 S = Vec3::Zero();
    double V = 0.0;
    for(const auto &q : c.cell)
    {
        const Vec3 a = q.size()==3 ? 0.5*(c.x[q[1]]-c.x[q[0]]).cross(c.x[q[2]]-c.x[q[0]]) : 0.5*(c.x[q[2]]-c.x[q[0]]).cross(c.x[q[3]]-c.x[q[1]]);
        Vec3 x = Vec3::Zero();
        for(int i : q) x += c.x[i]/q.size();
        S += a;
        V += a.dot(x)/3.0;
    }
    check(std::fabs(c.area()/A - 1.0) < 3e-3 && std::hypot(S(0), S(1)) < 1e-9 && std::fabs(-S(2)/(9*M_PI) - 1.0) < 3e-3
          && std::fabs(V/(9*M_PI*(4.0 + 2.0/3.0)) - 1.0) < 6e-3, fmt("cylinder with a cone: area %.3f (%.3f) m2, volume %.3f (%.3f) m3", c.area(), A, V, 9*M_PI*(4+2.0/3)));
    const std::string f = "/tmp/coral_shell_test_mesh";
    {
        std::ofstream o(f + ".obj");
        o<<"# two cells\nv 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 2 0 0\nf 1/1 2/2 3/3 4/4\nf 2 5 3\n";
        std::ofstream t(f + ".stl");
        t<<"solid a\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 1 1 0\nendloop\nendfacet\n"
           "facet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1.00000000001 1 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid a\n";
    }
    const shell_mesh a = shell_mesh::read(f + ".obj"), b = shell_mesh::read(f + ".stl");
    check(a.x.size()==5 && a.cell.size()==2 && std::fabs(a.area() - 1.5) < 1e-12 && b.x.size()==4 && b.cell.size()==2 && std::fabs(b.area() - 1.0) < 1e-9, "obj and STL read, common corners merged");
    std::remove((f + ".obj").c_str());
    std::remove((f + ".stl").c_str());
}

int main()
{
    test_triangle();
    test_rigid_and_tangent();
    test_plates();
    test_curved();
    test_rollup();
    test_modes();
    test_pretension();
    test_attach();
    test_mesh();
    std::cout<<(nfail ? std::to_string(nfail) + " FAILED" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
