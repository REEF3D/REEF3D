// REEF3D::CORAL unit test of the lifting surfaces (coral/aero/coral_lifting: sails, rotor sails, keels, rudders) and of
// the calm-water loads of a hull (coral/hydro/coral_hull_calm): the horseshoe vortex; elliptic, rectangular and
// tapered wings against a vortex lattice, slender ones against Glauert's Fourier series; the wall as a mirror; two wings side by
// side, in tandem and staggered: the induced drag against the Trefftz plane; two dimensional tandem and side by side
// plates against the lumped-vortex solution; stall independent of the number of elements; sails turned through the
// whole circle; rotors (coefficients of the
// whole rotor, sense of rotation, shaft power); controls; damping of a rolling body; checkpoint; the hull's loads; the
// input keywords and their errors; the planform in the output shape; a sailing boat in steady equilibrium.
// Architect: Hans Bihs
#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_hull_calm.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_shape.h"
#include<Eigen/Dense>
#include<cmath>
#include<cstdio>
#include<fstream>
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
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static const double D2R = M_PI/180.0;

// a thin section: cl = 2 pi alpha, cd constant
static lifting_section thin(double cd=0.0)
{
    std::ostringstream o;
    o.precision(17);
    for(double a : {-40.0, 40.0}) o<<a<<" "<<2.0*M_PI*a*D2R<<" "<<cd<<"\n";
    lifting_section s;
    std::string msg;
    airfoil::read_string(o.str(), s.af, msg);
    return s;
}
static lifting_surface wing(const std::string &name, const Vec3 &root, const Vec3 &tip, double c, int n, const lifting_section &s, double angle)
{
    lifting_surface d;
    d.name = name;
    d.body = 0;
    d.root = root; d.tip = tip;
    d.eta = {0.0, 1.0}; d.chord = {c, c}; d.twist = {0.0, 0.0};
    d.n = n;
    d.section = s;
    d.control.value = angle;
    return d;
}
struct rig
{
    model m;
    std::shared_ptr<wind_inflow> w;
    rig(const Vec3 &U) {rigid_body b; b.name = "b"; b.mass = 1.0; b.inertia = Mat3::Identity(); m.add_body(b); w = std::make_shared<uniform_inflow>(U);}
};
static lifting_system::result run(rig &r, lifting_system &s)
{
    lifting_system::result q;
    s.initialize(r.m, 0.0);
    s.solve(r.m, 0.0, q);
    return q;
}

static void test_vortex()
{
    std::cout<<"horseshoe vortex"<<std::endl;
    const double b = 2.0;
    const Vec3 u = Vec3::UnitX(), hi(0, 0, 0.5*b), lo(0, 0, -0.5*b);
    const Vec3 v = horseshoe_velocity(Vec3(0, 0, 0), hi, lo, u, u, 0.0);
    // flow along +x, span along z, positive circulation lifts along z x x = +y: downwash along -y, 1/(pi b) from two legs
    check((v - Vec3(0, -1.0/(M_PI*b), 0)).norm() < 1e-14, fmt("downwash of the legs at mid-span %.6f (1/(pi b))", v.y()));
    const Vec3 far = horseshoe_velocity(Vec3(1.0e5, 0, 0), hi, lo, u, u, 0.0);
    check((far - Vec3(0, -2.0/(M_PI*b), 0)).norm() < 1e-8, "twice that far downstream");
    // the circulation about the bound part of a long filament: 1/(2 pi h)
    const Vec3 w = horseshoe_velocity(Vec3(1.0, 0, 0), Vec3(0, 0, 1e5), Vec3(0, 0, -1e5), u, u, 0.0);
    check(std::fabs(w.y() + 1.0/(2.0*M_PI)) < 1e-5 && std::fabs(w.x()) < 1e-12, "bound vortex 1/(2 pi h), down behind the wing");
    // divergence and curl free off the filament
    const Vec3 p(0.7, 0.4, 0.3);
    const double h = 1e-5;
    Mat3 g;
    for(int j=0; j<3; ++j)
    {
        Vec3 e = Vec3::Zero(); e(j) = h;
        g.col(j) = (horseshoe_velocity(p + e, hi, lo, u, u, 0.0) - horseshoe_velocity(p - e, hi, lo, u, u, 0.0))/(2.0*h);
    }
    check(std::fabs(g.trace()) < 1e-8 && (g - g.transpose()).norm() < 1e-7, "divergence and curl vanish");
}

// Glauert's series for a rectangular wing with cl = 2 pi alpha: CL and CDi
static void glauert(double AR, double alpha, double &CL, double &CDi)
{
    const int n = 200;
    MatX A(n, n); VecX b(n);
    const double mu = 2.0*M_PI/(4.0*AR);      // a0 c/(4 b)
    for(int i=0; i<n; ++i)
    {
        const double th = 0.5*M_PI*(i + 1.0)/n;
        for(int j=0; j<n; ++j) {const int k = 2*j + 1; A(i, j) = std::sin(k*th)*(k*mu + std::sin(th));}
        b(i) = mu*alpha*std::sin(th);
    }
    const VecX x = A.partialPivLu().solve(b);
    CL = M_PI*AR*x(0);
    CDi = 0.0;
    for(int j=0; j<n; ++j) CDi += (2*j + 1)*x(j)*x(j);
    CDi *= M_PI*AR;
}

static void test_wings()
{
    std::cout<<"single wings"<<std::endl;
    const double U = 10.0, rho = 1.2, al = 5.0*D2R;
    {
        // elliptic planform, AR = b/c_mean = 8
        rig r(Vec3(-U, 0, 0));                                    // from ahead
        lifting_system s(r.w, rho, image_plane::none, 0.0, "sails");
        lifting_surface d = wing("e", Vec3(0, 0, 0), Vec3(0, 0, 8.0), 1.0, 40, thin(), al);
        d.eta.clear(); d.chord.clear(); d.twist.clear();
        for(int i=0; i<=2000; ++i)
        {
            const double x = 0.5*(1.0 - std::cos(M_PI*i/2000.0));
            d.eta.push_back(i==2000 ? 1.0 : x); d.chord.push_back(4.0/M_PI*std::sqrt(std::max(0.0, 1.0 - (2*x - 1)*(2*x - 1)))); d.twist.push_back(0.0);
        }
        s.add(r.m, d);
        const auto q = run(r, s);
        // vortex lattice (60 x 8, cosine spacing both ways, converged to 1e-3): 4.801 per rad; Prandtl's lifting line: 5.027
        const double CL = std::fabs(q.s[0].CL), CDi = CL*CL/(M_PI*8.0);
        check(q.converged && std::fabs(CL/al/4.801 - 1.0) < 0.01, fmt("elliptic wing AR 8: CL/alpha %.4f, vortex lattice 4.801", CL/al));
        check(std::fabs(q.s[0].CD/CDi - 1.0) < 6e-3, fmt("induced drag %.6f, CL^2/(pi AR) %.6f", q.s[0].CD, CDi));
        check(q.s[0].F.y() > 0.0, "the force points to the side of the leading edge");
    }
    // the lift of short wings: the angle of attack half a chord behind the line. Vortex lattice (50 x 8, converged to 1e-4)
    for(const auto &[AR, ref] : std::vector<std::pair<double, double>>{{2.0, 2.4743}, {3.0, 3.1450}, {6.0, 4.2145}, {12.0, 5.0216}})
    {
        double c[2], cd = 0.0;
        for(int k=0; k<2; ++k)
        {
            rig r(Vec3(-U, 0, 0));
            lifting_system s(r.w, rho, image_plane::none, 0.0, "sails");
            s.add(r.m, wing("r", Vec3(0, 0, 0), Vec3(0, 0, AR), 1.0, k==0 ? 12 : 48, thin(), al));
            const auto q = run(r, s);
            c[k] = std::fabs(q.s[0].CL)/al;
            cd = q.s[0].CD;
        }
        check(std::fabs(c[1]/ref - 1.0) < 0.025 && std::fabs(c[0]/c[1] - 1.0) < 1e-3,
              fmt("rectangular wing AR %.0f: CL/alpha %.4f (vortex lattice %.4f)", AR, c[1], ref) + fmt(", 12 elements %.4f, CDi %.6f", c[0], cd));
    }
    {
        // a keel: taper 0.454, half span on the wall, effective aspect ratio 2, swept or not the same number of legs
        rig r(Vec3(-U, 0, 0));
        lifting_system s(r.w, rho, image_plane::wall, 0.0, "sails");
        lifting_surface d = wing("k", Vec3(0.05*1.3755, 0, 1e-6), Vec3(0.05*0.6245, 0, 1.0), 1.0, 24, thin(), al);
        d.chord = {1.3755, 0.6245};
        s.add(r.m, d);
        const auto q = run(r, s);
        check(std::fabs(std::fabs(q.s[0].CL)/al/2.5067 - 1.0) < 0.03, fmt("keel, effective AR 2: CL/alpha %.4f (vortex lattice 2.5067)", std::fabs(q.s[0].CL)/al));
    }
    {
        // slender: the classical lifting line; raked to one side the loading stays smooth
        rig r(Vec3(-U, 0, 0));
        lifting_system s(r.w, rho, image_plane::none, 0.0, "sails");
        s.add(r.m, wing("r", Vec3(0, 0, 0), Vec3(0, 0, 100.0), 1.0, 40, thin(), al));
        const auto q = run(r, s);
        double CL, CD;
        glauert(100.0, al, CL, CD);
        check(std::fabs(std::fabs(q.s[0].CL)/CL - 1.0) < 1.0e-2, fmt("rectangular wing AR 100: CL %.5f (Glauert %.5f)", std::fabs(q.s[0].CL), CL));
        rig r2(Vec3(-U, 0, 0));
        lifting_system s2(r2.w, rho, image_plane::none, 0.0, "sails");
        s2.add(r2.m, wing("r", Vec3(0, 0, 0), Vec3(-1.0, 0, 4.0), 1.0, 40, thin(), al));
        const auto q2 = run(r2, s2);
        int turn = 0;
        for(int i=1; i<39; ++i) if((q2.gamma(i) - q2.gamma(i-1))*(q2.gamma(i+1) - q2.gamma(i)) < 0.0) ++turn;
        check(q2.converged && turn==1, fmt("raked by 14 deg: smooth loading (%.0f maximum)", (double)turn));
    }
    {
        // the wall: a wing standing on it is half of a wing of twice the span
        rig r(Vec3(-U, 0, 0));
        lifting_system a(r.w, rho, image_plane::none, 0.0, "sails"), b(r.w, rho, image_plane::wall, 0.0, "sails");
        lifting_surface d = wing("w", Vec3(0, 0, 1e-6), Vec3(0, 0, 4.0), 1.0, 60, thin(), al);
        b.add(r.m, d);
        a.add(r.m, wing("f", Vec3(0, 0, -4.0), Vec3(0, 0, 4.0), 1.0, 120, thin(), al));
        const auto qa = run(r, a), qb = run(r, b);
        check(std::fabs(2.0*qb.s[0].F.y()/qa.s[0].F.y() - 1.0) < 2e-3 && std::fabs(2.0*qb.s[0].F.x()/qa.s[0].F.x() - 1.0) < 5e-3,
              fmt("on a wall: half the force of the doubled wing (%.5f, %.5f)", 2.0*qb.s[0].F.y()/qa.s[0].F.y(), 2.0*qb.s[0].F.x()/qa.s[0].F.x()));
    }
    {
        // root above or below the tip, and a wing at another heading: the same coefficients
        rig r(Vec3(-U, 0, 0));
        lifting_system a(r.w, rho, image_plane::none, 0.0, "sails"), b(r.w, rho, image_plane::none, 0.0, "sails");
        a.add(r.m, wing("u", Vec3(0, 0, 0), Vec3(0, 0, 4.0), 1.0, 20, thin(0.01), al));
        b.add(r.m, wing("d", Vec3(0, 0, 4.0), Vec3(0, 0, 0), 1.0, 20, thin(0.01), al));
        const auto qa = run(r, a), qb = run(r, b);
        check((qa.s[0].F - qb.s[0].F).norm() < 1e-9*qa.s[0].F.norm(), "a keel is a mast upside down: the same force for the same angle");
        r.m.bodies[0].R = matrix_from_euler(Vec3(0, 0, 0.7));
        const Mat3 R = r.m.bodies[0].R;
        lifting_system c(std::make_shared<uniform_inflow>(R*Vec3(-U, 0, 0)), rho, image_plane::none, 0.0, "sails");
        c.add(r.m, wing("h", Vec3(0, 0, 0), Vec3(0, 0, 4.0), 1.0, 20, thin(0.01), al));
        const auto qc = run(r, c);
        check((R.transpose()*qc.s[0].F - qa.s[0].F).norm() < 1e-9*qa.s[0].F.norm(), "turned with the wind: the force turns");
    }
}

static void test_interaction()
{
    std::cout<<"interaction"<<std::endl;
    const double U = 10.0, rho = 1.2;
    for(int cs=0; cs<4; ++cs)
    {
        // two wings: side by side, in tandem (the wake passes beside the second), staggered, a biplane of unequal incidence
        const Vec3 off[4] = {Vec3(0, 2.0, 0), Vec3(-3.0, 0.4, 0), Vec3(-2.0, 1.5, 0), Vec3(0, 1.0, 0)};
        const double a1[4] = {6, 6, 6, 8}, a2[4] = {6, 6, 6, 3};
        rig r(Vec3(-U, 0, 0));
        lifting_system s(r.w, rho, image_plane::none, 0.0, "sails");
        const int n = 40;
        s.add(r.m, wing("a", Vec3(0, 0, 0), Vec3(0, 0, 6.0), 1.0, n, thin(), a1[cs]*D2R));
        s.add(r.m, wing("b", off[cs], off[cs] + Vec3(0, 0, 6.0), 1.0, n, thin(), a2[cs]*D2R));
        const auto q = run(r, s);
        const double drag = -(q.s[0].F.x() + q.s[1].F.x());
        // Trefftz plane: rho/2 sum Gamma_i w_i dz with the velocity of the wake far downstream
        double T = 0.0;
        const Vec3 u(-1, 0, 0);
        auto node = [&](int k, int j) {return Vec3(-1.0e5, k ? off[cs].y() : 0.0, 6.0*0.5*(1.0 - std::cos(M_PI*j/n)));};
        for(int k=0; k<2; ++k)
            for(int j=0; j<n; ++j)
            {
                const Vec3 p(-1.0e5, k ? off[cs].y() : 0.0, 6.0*0.5*(1.0 - std::cos(M_PI*(j + 0.5)/n)));
                Vec3 w = Vec3::Zero();
                for(int l=0; l<2; ++l)
                    for(int i=0; i<n; ++i)
                    {
                        Vec3 a = node(l, i + 1), b = node(l, i);
                        a.x() = b.x() = 0.0;
                        w += q.gamma(l*n + i)*horseshoe_velocity(p, a, b, u, u, 0.0);
                    }
                // lift along s x V = -y for a positive circulation: downwash along +y
                T += 0.5*rho*q.gamma(k*n + j)*w.y()*(node(k, j + 1).z() - node(k, j).z());
            }
        check(q.converged && std::fabs(drag/T - 1.0) < (cs==1 ? 0.02 : 0.005), fmt("case %.0f: drag of the pair %.4f N, Trefftz plane %.4f N", cs + 1.0, drag, T));
    }
    {
        // two dimensional (span 4000 c): the lumped-vortex solution of two flat plates (vortex at c/4, no normal flow
        // at 3c/4) in tandem, gap one chord
        const double a = 5.0*D2R, L = 4000.0;
        rig r(Vec3(-U, 0, 0));
        lifting_system s(r.w, rho, image_plane::none, 0.0, "sails");
        s.add(r.m, wing("a", Vec3(0, 0, 0), Vec3(0, 0, L), 1.0, 41, thin(), a));
        s.add(r.m, wing("b", Vec3(-2.0, 0, 0), Vec3(-2.0, 0, L), 1.0, 41, thin(), a));
        const auto q = run(r, s);
        const double al1 = q.gamma(20)/(M_PI*U), al2 = q.gamma(41 + 20)/(M_PI*U);
        Eigen::Vector2d v[2] = {{0, 0}, {2, 0}}, c[2], nn(std::sin(a), std::cos(a));
        for(int i=0; i<2; ++i) c[i] = v[i] + 0.5*Eigen::Vector2d(std::cos(a), -std::sin(a));
        Eigen::Matrix2d A; Eigen::Vector2d b;
        for(int i=0; i<2; ++i)
        {
            for(int j=0; j<2; ++j)
            {
                const Eigen::Vector2d d = c[i] - v[j];
                A(i, j) = Eigen::Vector2d(d.y(), -d.x()).dot(nn)/(2.0*M_PI*d.squaredNorm());
            }
            b(i) = -U*nn.x();
        }
        const Eigen::Vector2d g = A.partialPivLu().solve(b);
        const double r1 = -al1/(g(0)/(M_PI*U)), r2 = -al2/(g(1)/(M_PI*U));
        check(std::fabs(std::fabs(r1) - 1.0) < 0.01 && std::fabs(std::fabs(r2) - 1.0) < 0.01,
              fmt("2D tandem plates: circulations %.4f and %.4f of the lumped-vortex solution (the first gains %.1f %%, the second loses %.1f %%)",
                  std::fabs(r1), std::fabs(r2), 100.0*(std::fabs(g(0))/(M_PI*U*std::sin(a)) - 1.0), 100.0*(1.0 - std::fabs(g(1))/(M_PI*U*std::sin(a)))));
    }
}

static void test_stall()
{
    std::cout<<"stall"<<std::endl;
    std::ostringstream o;
    for(int a=-30; a<=30; ++a)
    {
        const double x = std::fabs((double)a), cl = x <= 14 ? 0.1*x : std::max(0.7, 1.4 - 0.15*(x - 14));
        o<<a<<" "<<(a < 0 ? -cl : cl)<<" "<<0.01 + (x > 14 ? 0.03*(x - 14) : 0.0)<<"\n";
    }
    lifting_section sec; std::string msg;
    airfoil::read_string(o.str(), sec.af, msg);
    double F[3][3];
    bool ok = true;
    const int nn[3] = {20, 40, 80};
    const double aa[3] = {16.0, 19.0, 23.0};
    int saw = 0;
    for(int j=0; j<3; ++j)
        for(int i=0; i<3; ++i)
        {
            rig r(Vec3(-10, 0, 0));
            lifting_system s(r.w, 1.2, image_plane::none, 0.0, "sails");
            s.add(r.m, wing("s", Vec3(0, 0, 0), Vec3(0, 0, 5.0), 1.0, nn[i], sec, aa[j]*D2R));
            const auto q = run(r, s);
            ok = ok && q.converged;
            F[j][i] = std::fabs(q.s[0].CL);
            int turns = 0;                   // maxima and minima along the span: one, or three with a stalled middle
            for(int k=1; k<nn[i]-1; ++k)
                turns += (q.gamma(k) - q.gamma(k-1))*(q.gamma(k+1) - q.gamma(k)) < 0.0;
            saw = std::max(saw, turns);
        }
    check(ok, "converged behind stall (16, 19, 23 deg; 20, 40, 80 elements)");
    check(saw <= 7, fmt("no jumps along the span: at most %.0f maxima and minima with 20, 40, 80 elements", (double)saw));
    for(int j=0; j<3; ++j)
        check(std::fabs(F[j][1]/F[j][2] - 1.0) < 0.02, fmt("%.0f deg: CL %.4f, %.4f, %.4f with 20, 40, 80 elements", aa[j], F[j][0], F[j][1], F[j][2]));
}

// a section over the full circle: attached to 14 deg, then to a flat plate
static lifting_section plate()
{
    std::ostringstream o;
    for(int a=-180; a<=180; ++a)
    {
        const double x = a*D2R, m = std::fabs((double)a);
        const double cl = m <= 14 ? 0.1*a : (m >= 24 ? 1.1*std::sin(2.0*x) : std::copysign(1.4 + (m - 14)/10.0*(1.1*std::sin(48.0*D2R) - 1.4), (double)a));
        o<<a<<" "<<cl<<" "<<0.01 + 1.8*std::sin(x)*std::sin(x)<<"\n";
    }
    lifting_section s; std::string msg;
    airfoil::read_string(o.str(), s.af, msg);
    return s;
}

static void test_deep_stall()
{
    std::cout<<"deep stall"<<std::endl;
    // two sails swung through the whole circle on a wall, in time steps: the loads stay those of a plate
    rig r(Vec3(-8, 0, 0));
    lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "sails");
    lifting_surface d = wing("m", Vec3(0, 0, 1.7), Vec3(0, 0, 15.0), 4.0, 16, plate(), 0.0);
    d.chord = {4.2, 0.9};
    d.control.kind = lifting_control::table;
    d.control.t = {0.0, 60.0}; d.control.v = {0.0, 2.0*M_PI};
    s.add(r.m, d);
    d.name = "j"; d.root.x() = d.tip.x() = 3.2; d.chord = {3.6, 0.5};
    s.add(r.m, d);
    s.initialize(r.m, 0.0);
    double cmax = 0.0, c90 = 0.0, c90b = 0.0;
    bool ok = true;
    for(int i=1; i<=1200; ++i)
    {
        const double t = 0.05*i;
        lifting_system::result q;
        s.solve(r.m, t, q);
        s.commit(r.m, t, 0.05);
        ok = ok && q.converged;
        cmax = std::max({cmax, std::fabs(q.s[0].CL), std::fabs(q.s[1].CL)});
        if(i==300) {c90 = q.s[1].CD; c90b = q.s[0].CD;}
    }
    check(ok && s.failed()==0 && cmax < 1.8, fmt("two sails turned through 360 deg in 60 s: converged, largest |CL| %.3f", cmax));
    // no false solutions: a short root element on a long chord can hold itself across the flow by its own legs. Over many
    // set-ups no sail lifts more than its section, and the velocity at every element stays of the order of the wind
    double top = 0.0, G = 0.0;
    ok = true;
    for(int n : {12, 16, 24, 40})
        for(int a=2; a<=58; a+=2)
            for(double gap : {0.05, 1.7})
            {
                lifting_system f(r.w, 1.2, image_plane::wall, 0.0, "sails");
                lifting_surface e = wing("m", Vec3(0, 0, gap), Vec3(-0.2, 0, 15.0), 4.0, n, plate(), a*D2R);
                e.chord = {4.2, 0.9};
                f.add(r.m, e);
                e.name = "j"; e.root.x() = 3.2; e.tip.x() = 1.6; e.chord = {3.6, 0.5};
                f.add(r.m, e);
                const auto q = run(r, f);
                ok = ok && q.converged;
                top = std::max({top, std::fabs(q.s[0].CL), std::fabs(q.s[1].CL)});
                G = std::max(G, q.gamma.cwiseAbs().maxCoeff()/(0.5*8.0*4.2*1.4));
            }
    check(ok && top < 1.4 && G < 1.3, fmt("232 set-ups of two sails: largest CL %.3f (section 1.4), largest circulation %.3f of V c cl_max/2", top, G));
    check(std::fabs(c90 - 1.81) < 0.1, fmt("across the wind: CD %.3f (the plate's 1.81)", c90));
    check(c90b > 0.2*c90 && c90b < 0.5*c90, fmt("the sail in its wake, less than a chord behind: CD %.3f", c90b));
}

static void test_rotor()
{
    std::cout<<"rotor sail"<<std::endl;
    lifting_section s;
    s.rotor = true; s.whole = true;
    s.k = {0, 1, 2, 3, 4}; s.kl = {0, 2.0, 6.0, 8.5, 10.0}; s.kd = {0.6, 0.5, 1.4, 2.8, 4.0}; s.kp = {0, 0.02, 0.1, 0.35, 0.9};
    const double U = 10.0, rho = 1.2, D = 4.0, H = 24.0;
    rig r(Vec3(0, -U, 0));                                         // wind from port
    lifting_system q(r.w, rho, image_plane::wall, 0.0, "sails");
    lifting_surface d = wing("f", Vec3(0, 0, 5), Vec3(0, 0, 5 + H), D, 12, s, 0.0);
    d.control.kind = lifting_control::spin;
    d.control.value = 2.0;
    q.add(r.m, d);
    const auto a = run(r, q);
    const double qS = 0.5*rho*U*U*D*H;
    check(std::fabs(a.s[0].F.x()/(6.0*qS) - 1.0) < 1e-10 && std::fabs(a.s[0].F.y()/(-1.4*qS) - 1.0) < 1e-10,
          fmt("spin ratio 2: drive %.0f N, along the wind %.0f N as the table", a.s[0].F.x(), a.s[0].F.y()));
    // wind to starboard (-y), forward force: the forward side must move with the wind: clockwise from above (negative)
    check(q.control(0) < 0.0 && std::fabs(q.control(0) + 2.0*U/2.0) < 1e-12, fmt("turning %.3f rad/s (clockwise from above, wind from port)", q.control(0)));
    check(std::fabs(a.s[0].P/(0.1*qS*U) - 1.0) < 1e-10 && std::fabs(a.s[0].M.z() - a.s[0].P/10.0) < 1e-6*a.s[0].P,
          fmt("shaft power %.1f kW and its torque on the ship", a.s[0].P/1000.0));
    // a second rotor: they change each other
    lifting_surface d2 = d; d2.name = "g"; d2.root.x() -= 30.0; d2.tip.x() -= 30.0;
    q.add(r.m, d2);
    const auto b = run(r, q);
    check(b.converged && std::fabs(b.s[0].F.x()/a.s[0].F.x() - 1.0) > 1e-3 && std::fabs((b.s[0].F.x() + b.s[1].F.x())/(2.0*a.s[0].F.x()) - 1.0) < 0.15,
          fmt("two rotors 7.5 D apart across the wind: %.4f and %.4f of the drive of one", b.s[0].F.x()/a.s[0].F.x(), b.s[1].F.x()/a.s[0].F.x()));
    // one 3 D behind the other in the wind: its loads must not depend on the number of elements (the tip vortices of the first
    // one pass through its ends)
    double cd[2];
    for(int k=0; k<2; ++k)
    {
        rig r2(Vec3(0, -U, 0));
        lifting_system p(r2.w, rho, image_plane::wall, 0.0, "sails");
        lifting_surface e = d; e.n = k ? 48 : 12;
        p.add(r2.m, e);
        e.name = "h"; e.root.y() -= 3.0*D; e.tip.y() -= 3.0*D;
        p.add(r2.m, e);
        const auto c = run(r2, p);
        cd[k] = -c.s[1].F.y()/qS;
    }
    check(std::fabs(cd[0]/cd[1] - 1.0) < 0.01 && cd[1] > 1.3*1.4, fmt("in line 3 D behind another one: drag coefficient %.3f and %.3f with 12 and 48 elements (alone 1.4)", cd[0], cd[1]));

    // the viscous wake of a rotor that does not turn (cd 0.6, no lift): thin plates without loads across it feel the lost
    // momentum, int a (1 - a) dy = cd D/2; at spin ratio 2 nothing is left
    lifting_section o;
    o.rotor = true; o.whole = true; o.k = {0, 1}; o.kl = {0, 0}; o.kd = {0, 0}; o.kp = {0, 0};
    for(double k : {0.0, 2.0})
        for(double x : {5.0, 15.0})
        {
            double mom = 0.0, a0 = 0.0;
            for(int j=-60; j<=60; ++j)
            {
                rig r3(Vec3(0, -U, 0));
                lifting_system p(r3.w, rho, image_plane::wall, 0.0, "sails");
                lifting_surface e = wing("f", Vec3(0, 0, 0), Vec3(0, 0, 60), D, 8, s, 0.0);
                e.control.value = k*U/(0.5*D);
                if(k==0.0) {e.section.kl = {0, 0, 0, 0, 0}; e.section.kd = {0.6, 0.6, 0.6, 0.6, 0.6};}
                else e.section.kd = {0.6, 0.5, 6.0*6.0/(0.83*M_PI*2.0*15.0), 2.8, 4.0};
                p.add(r3.m, e);
                lifting_surface t = wing("t", Vec3(0.1*j*D, -x*D, 14.9), Vec3(0.1*j*D, -x*D, 15.1), 1e-3, 1, o, 0.0);
                p.add(r3.m, t);
                p.initialize(r3.m, 0.0);
                lifting_system::result q3;
                p.solve(r3.m, 0.0, q3, true);
                const double a = q3.slow[8].norm()/U;
                a0 = std::max(a0, a);
                mom += a*(1.0 - a)*0.1*D;
            }
            if(k==0.0) check(std::fabs(mom/(0.3*D) - 1.0) < 0.02, fmt("wake %.0f D behind: lost momentum %.4f of cd D/2, largest deficit %.3f", x, mom/(0.3*D), a0));
            else check(a0 < 1e-9, fmt("spin ratio 2, %.0f D behind: deficit %.1e", x, a0));
        }
    // a rotor straight in the wake of a stopped one; restart
    {
        rig r4(Vec3(0, -U, 0));
        lifting_system p(r4.w, rho, image_plane::wall, 0.0, "sails"), z(r4.w, rho, image_plane::wall, 0.0, "sails");
        lifting_surface e = d;
        e.control.kind = lifting_control::fixed; e.control.value = 0.0;
        lifting_surface g = e;
        g.name = "g"; g.root.y() -= 7.5*D; g.tip.y() -= 7.5*D;
        for(auto *q5 : {&p, &z}) {q5->add(r4.m, e); q5->add(r4.m, g);}
        p.initialize(r4.m, 0.0);
        z.initialize(r4.m, 0.0);
        lifting_system::result a5, b5;
        p.solve(r4.m, 0.0, a5);
        check(a5.s[1].CD < 0.75*a5.s[0].CD && a5.s[1].CD > 0.3*a5.s[0].CD, fmt("stopped rotors in line, 7.5 D: drag coefficient %.3f and %.3f", a5.s[0].CD, a5.s[1].CD));
        p.set_control(0, -5.0); p.set_control(1, -5.0);
        std::vector<double> st;
        size_t k5 = 0;
        for(int i=0; i<5; ++i) p.commit(r4.m, 0.1*i, 0.1);
        p.save_state(st);
        const bool ok = z.load_state(st, k5) && k5==st.size();
        p.solve(r4.m, 0.4, a5); z.solve(r4.m, 0.4, b5);
        check(ok && (a5.s[1].F - b5.s[1].F).norm()==0.0, fmt("restart: %.0f values, the same loads", (double)st.size()));
    }
}

static void test_controls()
{
    std::cout<<"controls, damping, checkpoint"<<std::endl;
    rig r(Vec3(-5, -8, 0));                                       // from ahead and port
    lifting_system s(r.w, 1.2, image_plane::none, 0.0, "sails");
    lifting_surface d = wing("s", Vec3(0, 0, 0), Vec3(0, 0, 10), 2.0, 16, thin(0.02), 0.0);
    d.control.kind = lifting_control::incidence;
    d.control.value = 8.0*D2R;
    s.add(r.m, d);
    auto q = run(r, s);
    check(std::fabs(std::fabs(q.s[0].alpha) - 8.0*D2R) < 1e-12 && q.s[0].F.x() > 0.0, fmt("trimmed to 8 deg on the driving side, drive %.1f N", q.s[0].F.x()));
    r.m.bodies[0].R = matrix_from_euler(Vec3(0, 0, M_PI/2.0 + 0.9));
    s.initialize(r.m, 0.0);
    s.solve(r.m, 0.0, q);
    check(q.s[0].F.dot(r.m.bodies[0].R.col(0)) > 0.0 && std::fabs(std::fabs(q.s[0].alpha) - 8.0*D2R) < 1e-12, "on the other tack too");
    r.m.bodies[0].R = Mat3::Identity();

    // the rate
    lifting_system t(r.w, 1.2, image_plane::none, 0.0, "sails");
    d.control.rate = 2.0*D2R;
    t.add(r.m, d);
    t.initialize(r.m, 0.0);
    const double u0 = t.control(0);
    t.set_control(0, u0 + 0.5);
    t.commit(r.m, 0.1, 0.1);
    check(std::fabs(t.control(0) - (u0 + 0.5 - 0.2*D2R)) < 1e-12, "trimmed no faster than its rate");

    // the helm: heading 10 deg to port of the course, the rudder behind the centre of gravity turns the boat back
    rig w(Vec3::Zero());
    lifting_system f(std::make_shared<uniform_inflow>(Vec3::Zero()), 1025.0, image_plane::none, 0.0, "foils");
    lifting_surface rd = wing("rudder", Vec3(-5, 0, -0.2), Vec3(-5, 0, -1.8), 0.5, 12, thin(0.01), 0.0);
    rd.control.kind = lifting_control::helm;
    rd.control.value = 0.0; rd.control.Kp = 1.0; rd.control.limit = 30.0*D2R;
    f.add(w.m, rd);
    w.m.bodies[0].R = matrix_from_euler(Vec3(0, 0, 10.0*D2R));
    w.m.bodies[0].v = 4.0*w.m.bodies[0].R.col(0);
    f.initialize(w.m, 0.0);
    lifting_system::result h;
    f.solve(w.m, 0.0, h);
    check(h.s[0].M.z() < 0.0 && std::fabs(f.control(0) - 10.0*D2R) < 1e-12, fmt("helm: rudder %.1f deg, yaw moment %.0f Nm back to the course", f.control(0)/D2R, h.s[0].M.z()));

    // a roll velocity is damped
    lifting_system g(r.w, 1.2, image_plane::none, 0.0, "sails");
    d.control = lifting_control(); d.control.value = 60.0*D2R;
    g.add(r.m, d);
    lifting_system::result g0, g1;
    g.initialize(r.m, 0.0);
    g.solve(r.m, 0.0, g0);
    r.m.bodies[0].w = Vec3(0.1, 0, 0);
    g.solve(r.m, 0.0, g1);
    r.m.bodies[0].w.setZero();
    check(g1.s[0].M.x() - g0.s[0].M.x() < 0.0, fmt("roll damping %.0f N m s", -(g1.s[0].M.x() - g0.s[0].M.x())/0.1));

    // checkpoint
    std::vector<double> st;
    t.save_state(st);
    lifting_system t2(r.w, 1.2, image_plane::none, 0.0, "sails");
    t2.add(r.m, d);
    size_t k = 0;
    lifting_system::result a, b;
    check(t2.load_state(st, k) && k==st.size() && t2.control(0)==t.control(0), "state saved and loaded");

    // the surface leaves its medium: a foil lifted out of the water has no load, half out about half
    rig z(Vec3(-4, 0, 0));
    lifting_system o(z.w, 1025.0, image_plane::wall, 0.0, "foils");
    o.add(z.m, wing("k", Vec3(0, 0, -0.5), Vec3(0, 0, -2.5), 0.8, 20, thin(0.01), 4.0*D2R));
    // a second one deep below keeps the system's side of the plane
    o.add(z.m, wing("deep", Vec3(100, 0, -50), Vec3(100, 0, -60), 0.8, 4, thin(0.01), 0.0));
    const double F0 = run(z, o).s[0].F.norm();
    z.m.bodies[0].x.z() = 1.5;
    const double F1 = run(z, o).s[0].F.norm();
    z.m.bodies[0].x.z() = 3.0;
    const double F2 = run(z, o).s[0].F.norm();
    check(F1 < 0.6*F0 && F1 > 0.2*F0 && F2==0.0, fmt("out of the water: %.0f N, half out %.0f N, out %.0f N", F0, F1, F2));
    // heeled and lifted through the surface in small steps: the load changes smoothly, the lifting line converges
    double jump = 0.0, last = 0.0, Fmax = 0.0;
    bool conv = true;
    z.m.bodies[0].R = matrix_from_euler(Vec3(25.0*D2R, 0, 0));
    for(int i=0; i<=1500; ++i)
    {
        z.m.bodies[0].x.z() = -0.2 + 0.002*i;
        const auto q = run(z, o);
        const double F = q.s[0].F.norm();
        conv = conv && q.converged;
        if(i > 0) jump = std::max(jump, std::fabs(F - last));
        Fmax = std::max(Fmax, F);
        last = F;
    }
    check(conv && jump < 0.02*Fmax && last==0.0, fmt("heeled 25 deg, lifted out by 2 mm steps: largest change per step %.2f %% of %.0f N", 100.0*jump/Fmax, Fmax));
}

static void test_hull()
{
    std::cout<<"calm-water loads of a hull"<<std::endl;
    rig r(Vec3::Zero());
    hull_calm_settings h;
    h.U = {1, 2, 4}; h.R = {10, 50, 400};
    h.Cd = 0.8; h.draught = 0.5; h.x0 = -5; h.x1 = 5; h.dm = 3000.0; h.rho = 1000.0;
    hull_calm c(r.m, 0, h);
    check(c.resistance(0.5)==2.5 && c.resistance(3.0)==225.0 && c.resistance(-8.0)==-1600.0, "resistance table, U^2 beyond its ends, odd");
    const double psi = 0.6;
    r.m.bodies[0].R = matrix_from_euler(Vec3(0.3, 0, psi));
    const Vec3 ex(std::cos(psi), std::sin(psi), 0), ey(-std::sin(psi), std::cos(psi), 0);
    r.m.bodies[0].v = 3.0*ex - 0.2*ey;
    const auto q = c.loads(r.m);
    check(std::fabs(q.u - 3.0) < 1e-12 && std::fabs(q.v + 0.2) < 1e-12 && std::fabs(q.X + 225.0) < 1e-9
          && std::fabs(q.Y - 0.5*1000*0.8*0.5*10*0.04) < 1e-9 && std::fabs(q.N - 3000.0*0.6) < 1e-9, "heading and heel: the loads in the horizontal axes");
    VecX f = VecX::Zero(r.m.ndof());
    c.eval(r.m, 0.0, f);
    check(std::fabs(f.head<3>().dot(ex) + 225.0) < 1e-9 && std::fabs(f(2)) < 1e-9, "the force on the body");
    // in waves: relative to the orbital motion; a long wave that moves with the hull leaves nothing, one that turns as she
    // does no cross-flow drag
    {
        hull_calm_settings a = h;
        const Vec3 V = r.m.bodies[0].v, P = r.m.bodies[0].x;
        a.water = [V](const Vec3&, double) -> Vec3 {return V;};
        const auto q1 = hull_calm(r.m, 0, a).loads(r.m);
        a.water = [&](const Vec3&, double) -> Vec3 {return 1.0*ex - 0.2*ey;};
        const auto q2 = hull_calm(r.m, 0, a).loads(r.m);
        r.m.bodies[0].w = r.m.bodies[0].R.transpose()*Vec3(0.0, 0.0, 0.3);
        a.water = [&](const Vec3 &p, double) -> Vec3 {return -0.2*ey + 0.3*Vec3(0, 0, 1).cross(p - P);};
        const auto q3 = hull_calm(r.m, 0, a).loads(r.m);
        r.m.bodies[0].w = Vec3::Zero();
        check(std::fabs(q1.X) + std::fabs(q1.Y) + std::fabs(q1.N) < 1e-9 && std::fabs(q2.X + 50.0) < 1e-9 && std::fabs(q2.N) < 1e-9
              && std::fabs(q3.Y) < 1e-9 && std::fabs(q3.N) < 1e-9 && std::fabs(q3.X + 225.0) < 1e-9, "in waves: the loads relative to the water's motion");
        // the waves along the hull are summed once per time, again when she has moved by more than a centimetre
        int calls = 0;
        a.water = [&](const Vec3 &p, double t) -> Vec3 {++calls; return (0.1*p.x() + t)*ey;};
        const hull_calm k(r.m, 0, a);
        const double y0 = k.loads(r.m, 1.0).v; const int c0 = calls;
        r.m.bodies[0].x.x() += 0.001;
        const double y1 = k.loads(r.m, 1.0).v; const int c1 = calls;
        r.m.bodies[0].x.x() += 1.0;
        const double y2 = k.loads(r.m, 1.0).v; const int c2 = calls;
        const double y3 = k.loads(r.m, 2.0).v; const int c3 = calls;
        r.m.bodies[0].x.x() -= 1.001;
        check(c0==20 && c1==20 && y1==y0 && c2==40 && std::fabs(y2 - y0 + 0.1001) < 1e-9 && c3==60 && std::fabs(y3 - y2 + 1.0) < 1e-9, "in waves: summed once per time and place");
    }
    // the hull as a slender wing at 3 m ahead of the point, and the wind on it
    hull_calm_settings g;
    g.rho = 1000.0; g.side_T = 0.5; g.side_x = 3.0; g.CdAx = 4.0; g.CdAy = 20.0; g.rho_air = 1.2;
    g.wind_point = r.m.bodies[0].x;
    g.wind = [&](const Vec3&, double) -> Vec3 {return 3.0*ex - 0.2*ey + 6.0*ey - 8.0*ex;};
    hull_calm e(r.m, 0, g);
    const auto y = e.loads(r.m);
    const double Y = 0.5*1000.0*M_PI*0.25*3.0*0.2;
    check(std::fabs(y.Y - Y) < 1e-9 && std::fabs(y.N - 3.0*Y) < 1e-9, fmt("side force of the hull as a slender wing %.1f N", y.Y));
    const Vec3 W = e.wind_force(r.m, 0.0);
    check(std::fabs(W.dot(ex) + 0.6*10*4*8) < 1e-9 && std::fabs(W.dot(ey) - 0.6*10*20*6) < 1e-9, "wind drag ahead and abeam");
}

static void write(const std::string &f, const std::string &s) {std::ofstream o(f); o<<s;}
static std::string error_of(const std::string &text)
{
    coral_case c;
    try {c.read_string(text, "/tmp");}
    catch(const std::exception &e) {return e.what();}
    return "";
}

static const char *boat = R"(
rho 1025
rho_air 1.225
wind steady U 6 z_ref 10 direction -90 log 0.0002
body boat mass 5000 inertia 20000 60000 60000 cog 0 0 -0.4 velocity 3 0 0
joint heave_pitch planar ground boat point 0 0 0 axis 0 0 1
lift_section wing polar /tmp/coral_lifting_naca.txt
lift_section cloth polar /tmp/coral_lifting_naca.txt flip
sail main body boat section cloth root 0.3 0 1.5 tip 0.3 0 14 chord 3.6 1.2 elements 16 incidence 9
sail jib body boat section cloth root 3.2 0 1.0 tip 1.2 0 11 chord 3.0 0.4 elements 16 incidence 9
foil keel body boat section wing root 0.2 0 -0.5 tip 0.2 0 -2.0 chord 1.6 1.0 elements 12
foil rudder body boat section wing root -4.5 0 -0.2 tip -4.5 0 -1.6 chord 0.5 0.35 elements 12 helm 0 1.5 1.0 limit 25 rate 20
hull_calm hull body boat resistance /tmp/coral_lifting_res.txt crossflow 0.7 0.4 -5 5
time dt 0.05 end 120
)";

// a wing in heave, w = V0 cos(omega t): amplitude and phase of the lift against an unsteady vortex lattice (12 x 16 rings and
// the shed wake; in two dimensions within 1 % and 1 deg of Theodorsen's function), over the steady lift of either
static void test_unsteady()
{
    std::cout<<"unsteady flow"<<std::endl;
    struct {double AR, k, ratio, phase;} ref[] = {{2, 0.1, 0.996, 3.6}, {2, 0.4, 1.007, 18.3}, {6, 0.2, 0.891, -0.5}, {6, 0.4, 0.820, 8.9}};
    for(const auto &q : ref)
    {
        rig r(Vec3(-1, 0, 0));
        lifting_system s(r.w, 1.0, image_plane::none, 0.0, "foils");
        s.add(r.m, wing("w", Vec3(0, 0, -0.5*q.AR), Vec3(0, 0, 0.5*q.AR), 1.0, 20, thin(), 0.0));
        const double w = 2.0*q.k, e = 0.01, h = 2.0*M_PI/w/80;
        rigid_body &b = r.m.bodies[0];
        lifting_system::result x;
        b.v = Vec3(0, -e, 0);
        s.initialize(r.m, 0.0);
        s.solve(r.m, 0.0, x);
        const double F0 = x.s[0].F.y();
        double c = 0.0, d = 0.0;
        for(int i=1; i<=320; ++i)
        {
            const double t = i*h;
            b.v = Vec3(0, -e*std::cos(w*t), 0);
            b.vd = Vec3(0, e*w*std::sin(w*t), 0);
            s.solve(r.m, t, x);
            s.commit(r.m, t, h);
            if(i > 240) {c += x.s[0].F.y()*std::cos(w*t)/40.0; d -= x.s[0].F.y()*std::sin(w*t)/40.0;}
        }
        const double a = std::hypot(c, d)/F0, ph = std::atan2(d, c)/D2R;
        check(std::fabs(a - q.ratio) < 0.04 && std::fabs(ph - q.phase) < 4.0,
              fmt("AR %.0f, omega c/(2 V) %.1f: lift %.3f of the steady one, phase %.1f deg", q.AR, q.k, a, ph) + fmt(" (vortex lattice %.3f, %.1f)", q.ratio, q.phase));
    }
    // at rest: the added mass alone, pi/4 rho c^2 b times AR/sqrt(1 + AR^2); quasi-steady: none
    for(int k=0; k<2; ++k)
    {
        rig r(Vec3::Zero());
        lifting_system s(r.w, 1000.0, image_plane::none, 0.0, "foils");
        lifting_surface d = wing("w", Vec3(0, 0, -1), Vec3(0, 0, 1), 1.0, 10, thin(), 0.0);
        d.unsteady = k==0;
        s.add(r.m, d);
        s.initialize(r.m, 0.0);
        r.m.bodies[0].vd = Vec3(0, 0.5, 0);
        lifting_system::result x;
        s.solve(r.m, 0.1, x);
        const double F = k==0 ? -0.25*M_PI*1000.0*2.0*2.0/std::sqrt(5.0)*0.5 : 0.0;
        check(std::fabs(x.s[0].F.y() - F) < 1e-6*std::fabs(F) + 1e-9, fmt("accelerated from rest: %.1f N", x.s[0].F.y()) + (k ? ", quasi-steady" : ""));
    }
    // the turn of the body about the span: half a chord behind the line, alpha + r c/(2 V)
    {
        rig r(Vec3(-10, 0, 0));
        lifting_system s(r.w, 1.0, image_plane::none, 0.0, "foils");
        s.add(r.m, wing("w", Vec3(0, 0, -50), Vec3(0, 0, 50), 1.0, 10, thin(), 0.0));
        lifting_system::result a, c;
        r.m.bodies[0].w = Vec3(0, 0, 0.4);
        s.initialize(r.m, 0.0);
        lifting_surface d = s.surface(0);
        s.static_mode(r.m, 0.0, true);
        s.solve(r.m, 0.0, a);
        r.m.bodies[0].w.setZero();
        r.m.bodies[0].R = matrix_from_euler(Vec3(0, 0, 0.02));
        s.initialize(r.m, 0.0);
        s.solve(r.m, 0.0, c);
        check(std::fabs(a.s[0].F.y()/c.s[0].F.y() - 1.0) < 0.01, fmt("turning: the lift of an incidence of r c/(2 V) (%.3f, %.3f N)", a.s[0].F.y(), c.s[0].F.y()));
    }
}

// the axis of a surface away from its quarter-chord line
static void test_pivot()
{
    std::cout<<"pivot"<<std::endl;
    const double c = 2.0, a = 12.0*D2R;
    auto one = [&](double x, double pivot)
    {
        rig r(Vec3(-10, 0, 0));
        lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "sails");
        lifting_surface d = wing("s", Vec3(x, 0, 0.5), Vec3(x, 0, 8.5), c, 12, thin(0.01), a);
        d.pivot = pivot;
        s.add(r.m, d);
        lifting_system::result q = run(r, s);
        const auto p = s.shape(r.m, 0);
        return std::make_pair(q.s[0], p.node.front());
    };
    const auto q = one(3.0, 0.25), h = one(3.0, 0.5);
    // the quarter-chord line a quarter chord ahead of the axis, along the turned chord
    const Vec3 dx = 0.25*c*Vec3(std::cos(a), std::sin(a), 0);
    check((h.second - q.second - dx).norm() < 1e-12, "square sail on its middle: the quarter-chord line moves with the angle");
    check((h.first.F - q.first.F).norm() < 1e-9*q.first.F.norm(), "the same force");
    check(std::fabs(h.first.M.z() - q.first.M.z() - (dx.x()*q.first.F.y() - dx.y()*q.first.F.x())) < 1e-9*q.first.F.norm(), "its moment about the mast");
    // a square sail with kinks in its planform and twist, on its middle: the quarter-chord line is a polygon; close to the same
    // sail turned about its quarter-chord line, and independent of the elements
    double CL[4];
    for(int k=0; k<4; ++k)
    {
        rig r(Vec3(-10, 0, 0));
        lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "sails");
        lifting_surface d = wing("s", Vec3(0, 0, 7.5), Vec3(-0.4, 0, 41), 1.0, k==3 ? 14 : 10 << k, thin(0.01), a);
        d.eta = {0, 0.24, 0.57, 1}; d.chord = {19.7, 19.7, 17.2, 10.7}; d.twist = {0, -2*D2R, -5*D2R, -8*D2R};
        d.pivot = k==3 ? 0.25 : 0.5;
        s.add(r.m, d);
        const lifting_system::result q = run(r, s);
        CL[k] = q.converged ? q.s[0].CL : -1.0e9;
    }
    check(std::fabs(CL[0]/CL[2] - 1.0) < 0.02 && std::fabs(CL[1]/CL[2] - 1.0) < 0.01 && std::fabs(CL[1]/CL[3] - 1.0) < 0.05,
          fmt("tapered and twisted: CL %.4f, %.4f, %.4f with 10, 20, 40 elements (about the quarter chord %.4f)", CL[0], CL[1], CL[2], CL[3]));
}

// sails in any state: knocked down, the wind along the mast, tumbling: the forces stay finite and of the size of the dynamic
// pressure, and almost all states converge
static void test_any_state()
{
    std::cout<<"any state"<<std::endl;
    std::ostringstream o;
    for(int a=-180; a<=180; a+=2)
        o<<a<<" "<<(std::fabs(a) <= 12 ? 0.1*a : 1.1*std::sin(2.0*a*D2R))<<" "<<(std::fabs(a) <= 12 ? 0.008 + 6e-5*a*a : 0.02 + 1.8*std::pow(std::sin(a*D2R), 2))<<"\n";
    lifting_section sec, rot;
    std::string msg;
    airfoil::read_string(o.str(), sec.af, msg);
    rot.rotor = true; rot.k = {0, 1, 2, 4}; rot.kl = {0, 3.2, 6, 9}; rot.kd = {0.5, 0.8, 2.5, 3.5}; rot.kp = {0, 0, 0, 0};
    unsigned x = 12345;
    auto U = [&](double a, double b) {x = 1664525u*x + 1013904223u; return a + (b - a)*(double)(x >> 8)/16777216.0;};
    for(int kind=0; kind<2; ++kind)
    {
        rig r(Vec3(-6, 0, 0));
        lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "sails");
        const double c = kind ? 3.0 : 2.5;
        s.add(r.m, wing("a", Vec3(0, 0, 1), Vec3(0, 0, 13), c, 14, kind ? rot : sec, kind ? 8.0 : 0.2));
        s.add(r.m, wing("b", Vec3(8, 0, 1), Vec3(7, 0, 12), c, 14, kind ? rot : sec, kind ? -8.0 : 0.2));
        rigid_body &b = r.m.bodies[0];
        int bad = 0, n = 0;
        double big = 0.0;
        bool finite = true;
        for(int i=0; i<400; ++i)
        {
            const bool start = i%20==0;
            const double t = 0.1*i;
            if(start)
            {
                b.R = matrix_from_euler(Vec3(U(-3.1, 3.1), U(-0.4, 0.4), U(-3.1, 3.1)));
                b.v = Vec3(U(-3, 3), U(-3, 3), U(-1, 1));
                b.w = Vec3(U(-0.4, 0.4), U(-0.2, 0.2), U(-0.3, 0.3));
                s.initialize(r.m, t);
            }
            else
            {
                b.R = b.R*exp_so3(0.1*b.w);
                b.v += Vec3(U(-0.3, 0.3), U(-0.3, 0.3), U(-0.2, 0.2));
                b.w += Vec3(U(-0.1, 0.1), U(-0.1, 0.1), U(-0.1, 0.1));
            }
            lifting_system::result q;
            s.solve(r.m, t, q);
            s.commit(r.m, t, 0.1);
            ++n;
            bad += !q.converged;
            for(const auto &y : q.s)
            {
                const double V = y.U.norm() + 13.0*b.w.norm();
                finite = finite && y.F.allFinite() && y.M.allFinite();
                big = std::max(big, y.F.norm()/(0.6*V*V*12.0*c));
            }
        }
        check(finite && big < (kind ? 30.0 : 4.0) && bad <= n/20, std::string(kind ? "two rotors" : "two sails") + fmt(": %.0f random states, not converged %.0f, largest force %.2f of the dynamic pressure", n, bad, big));
    }
    // the ends of a rotor: no dependence on the elements
    double CL[3];
    for(int i=0; i<3; ++i)
    {
        rig r(Vec3(-10, 0, 0));
        lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "sails");
        s.add(r.m, wing("a", Vec3(0, 0, 0.01), Vec3(0, 0, 20), 4.0, 10 << i, rot, -20.0));
        CL[i] = run(r, s).s[0].CL;
    }
    check(std::fabs(CL[0] - CL[2]) < 0.01*CL[2] && std::fabs(CL[1] - CL[2]) < 0.005*CL[2], fmt("rotor at a spin ratio of 4: CL %.3f, %.3f, %.3f with 10, 20, 40 elements", CL[0], CL[1], CL[2]));
}

static void test_input()
{
    std::cout<<"input, output shape, a sailing boat"<<std::endl;
    std::ostringstream p;
    for(int a=-180; a<=180; a+=2)
    {
        const double x = a*D2R, y = std::fabs(a) <= 12 ? 0.1*a : 1.1*std::sin(2.0*x);
        p<<a<<" "<<y<<" "<<(std::fabs(a) <= 12 ? 0.008 + 6e-5*a*a : 0.02 + 1.8*std::sin(x)*std::sin(x))<<"\n";
    }
    write("/tmp/coral_lifting_naca.txt", p.str());
    write("/tmp/coral_lifting_res.txt", "0 0\n1 25\n2 110\n3 330\n4 1200\n5 3500\n");
    write("/tmp/coral_lifting_rotor.txt", "# k cl cd cp\n0 0 0.6 0\n2 6 1.4 0.1\n4 10 4 0.9\n");
    coral_case c;
    c.msg_out = &std::cerr;
    c.read_string(boat, "/tmp");
    const lifting_system *sails = nullptr, *foils = nullptr;
    for(const auto &l : c.m.load_list)
        if(auto *s = dynamic_cast<lifting_system*>(l.get())) (s->name()=="sails" ? sails : foils) = s;
    check(sails && foils && sails->size()==2 && foils->size()==2, "two sails in one system, keel and rudder in another");
    shape_mesh sh;
    structure_shape(c.m, 0.0, sh);
    int blades = 0;
    for(int q : sh.part) blades += q==shape_mesh::blade;
    check(blades==2*(16 + 16 + 12 + 12), "their planforms in the output shape");

    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    double t = 0.0;
    bool ok = true;
    for(int i=0; i<2400 && ok; ++i, t+=0.05) ok = ti.step(c.m, t, 0.05);
    const rigid_body &b = c.m.bodies[0];
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), u = b.v.x()*std::cos(psi) + b.v.y()*std::sin(psi), v = -b.v.x()*std::sin(psi) + b.v.y()*std::cos(psi);
    check(ok && u > 2.0 && u < 5.0, fmt("beam reach at 6 m/s of wind: %.2f m/s, leeway %.2f deg, heading %.2f deg", u, std::atan2(v, u)/D2R, psi/D2R));
    check(v < 0.0 && std::fabs(b.vd.x()) < 1e-3 && std::fabs(b.wd.z()) < 1e-3, "steady, drifting to leeward (wind from port)");
    lifting_system::result a, w;
    sails->solve(c.m, t, a);
    foils->solve(c.m, t, w);
    const double side = a.s[0].F.y() + a.s[1].F.y(), kl = w.s[0].F.y() + w.s[1].F.y();
    check(side < 0.0 && kl > 0.0 && kl/-side > 0.85 && kl/-side < 1.02, fmt("side force of the sails %.0f N, of keel and rudder %.0f N (the hull the rest)", side, kl));

    const std::string base = "wind steady U 8 z_ref 10\nbody b mass 1 inertia 1 1 1\nlift_section w polar coral_lifting_naca.txt\nlift_section r rotor coral_lifting_rotor.txt whole\n";
    check(error_of(base + "sail s body b section w root 0 0 1 tip 0 0 9 chord 2 angle 5\nsail f body b section r root 5 0 1 tip 5 0 9 chord 2 spin 2 limit 200\n").empty(), "sail with a wing and a rotor");
    check(error_of(base + "sail s body b section q root 0 0 1 tip 0 0 9 chord 2\n").find("unknown lift_section")!=std::string::npos, "unknown section");
    check(error_of(base + "sail s body b section w root 0 0 1 tip 0 0 9 chord 2 spin 2\n").find("for rotors")!=std::string::npos, "spin on a wing");
    check(error_of(base + "sail s body b section r root 0 0 1 tip 0 0 9 chord 2 angle 2\n").find("takes rpm")!=std::string::npos, "angle on a rotor");
    check(error_of(base + "sail s body b section w root 0 0 1 tip 0 0 1 chord 2\n").find("same point")!=std::string::npos, "no span");
    check(error_of(base + "lift_plane air deck\nsail s body b section w root 0 0 1 tip 0 0 9 chord 2\n").find("wall|free_surface|none")!=std::string::npos, "wrong plane");
    check(error_of("body b mass 1 inertia 1 1 1\nlift_section w polar coral_lifting_naca.txt\nsail s body b section w root 0 0 1 tip 0 0 9 chord 2\n").find("wind inflow")!=std::string::npos, "sail without wind");
    check(error_of(base + "sail s body b section w root 0 0 1 tip 0 0 9 chord 2 elemnts 30\n").find("unknown word 'elemnts'")!=std::string::npos, "misspelt key");
    check(error_of(base + "sail s body b section w root 0 0 1 tip 0 0 9 chord 2 pivot 1.5\n").find("fraction of the chord")!=std::string::npos, "pivot off the chord");
    check(error_of("body b mass -1 inertia 1 1 1\n").find("must not be negative")!=std::string::npos, "negative mass");
    check(error_of(base + "hull_calm h body b side 0.5 0 munk 10\n").find("either side or munk")!=std::string::npos, "side force and Munk moment");
    // a short polar goes over to a flat plate
    lifting_section z = thin(0.01);
    const double e = z.complete();
    check(std::fabs(e - 40.0*D2R) < 1e-12 && std::fabs(z.coef(40.0*D2R, 0).cl - 2.0*M_PI*40.0*D2R) < 1e-9 && std::fabs(z.coef(M_PI/2, 0).cd - 2.0) < 0.05
          && std::fabs(z.coef(-M_PI/2, 0).cl) < 0.05, "a polar that ends at 40 deg: a flat plate across the flow");
    // a foil in waves: the orbital velocity at its place (a long wave from the side, at t = 0 its crest: u = a omega)
    for(int k=0; k<2; ++k)
    {
        coral_case q;
        q.read_string(std::string("rho 1000\nbody b mass 1 inertia 1 1 1 velocity 5 0 0\nwaves regular H 0.4 T 6 direction 90\nlift_section w polar coral_lifting_naca.txt\n")
                      + "foil f body b section w root 0 0 -0.5 tip 0 0 -2.5 chord 1 elements 8" + (k ? " no_waves\n" : "\n"), "/tmp");
        q.m.initialize(0.0);
        VecX f = VecX::Zero(q.m.ndof());
        for(const auto &l : q.m.load_list) l->eval(q.m, 0.0, f);
        const double u = 0.2*2.0*M_PI/6.0;
        if(k) check(std::fabs(f(1)) < 1e-9, "no_waves: none");
        else check(f(1) > 0.3*0.5*1000*25*2*0.1*u/5.0/D2R && f(1) < 0.45*0.5*1000*25*2*0.1*u/5.0/D2R, fmt("a keel in beam waves: %.0f N at the crest", f(1)));
    }
    // waves_with_current: a foil at rest in a current with the waves in it has the forces of the foil that moves through still
    // water, at any time; half the waves: half the side force
    {
        auto load = [&](double U, const std::string &more, double t)
        {
            coral_case q;
            q.read_string(fmt("rho 1000\nbody b mass 1 inertia 1 1 1 velocity %g 0 0\n", U) + "waves regular H 0.4 T 3 direction 120\nlift_section w polar coral_lifting_naca.txt\n"
                          "foil f body b section w root 0 0 -0.5 tip 0 0 -2.5 chord 1 elements 8 " + more, "/tmp");
            q.m.initialize(0.0);
            q.m.bodies[0].x.x() += U*t;
            VecX f = VecX::Zero(q.m.ndof());
            for(const auto &l : q.m.load_list) l->eval(q.m, t, f);
            return Vec3(f(0), f(1), f(5));
        };
        double e = 0.0, big = 0.0, other = 0.0;
        for(double t : {0.0, 0.4, 1.3, 2.2})
        {
            const Vec3 a = load(5.0, "", t), b = load(0.0, "current -5 0 waves_with_current", t), c = load(0.0, "current -5 0", t);
            e = std::max(e, std::max(std::fabs(a(1) - b(1)), std::fabs(a(0) - b(0))));
            big = std::max(big, std::fabs(a(1)));
            other = std::max(other, std::fabs(a(1) - c(1)));
        }
        const double half = load(0.0, "current -5 0 waves_with_current 0.5", 0.4)(1)/load(0.0, "current -5 0 waves_with_current", 0.4)(1);
        check(e < 1e-6*big && other > 0.3*big && std::fabs(half - 0.5) < 0.02, fmt("waves_with_current: as the foil under way (%.1e of the force; without the word %.2f off), half the waves %.3f", e/big, other/big, half));
        check(error_of(base + "foil f body b section w root 0 0 -0.5 tip 0 0 -2.5 chord 1 waves_with_current\n").find("needs 'waves'")!=std::string::npos, "waves_with_current without waves");
    }
    // a high wave carries the boat: the water's surface is at the crest, not at the still water level, for the boat on the
    // crest (at any draught) and for one that the trough leaves
    {
        auto load_at = [&](double z, double t)
        {
            coral_case q;
            q.read_string("rho 1000\nbody b mass 1 inertia 1 1 1 velocity 5 0 0\nwaves regular H 4 T 20 direction 90\nlift_section w polar coral_lifting_naca.txt\n"
                          "foil f body b section w root 0 0 -0.5 tip 0 0 -2.5 chord 1 elements 8", "/tmp");
            q.m.initialize(0.0);
            q.m.bodies[0].x.z() = z;
            VecX f = VecX::Zero(q.m.ndof());
            for(const auto &l : q.m.load_list) l->eval(q.m, t, f);
            return f(1);
        };
        const double u = 2.0*2.0*M_PI/20.0, F = 0.5*1000*25*2*0.1*u/5.0/D2R;
        const double c0 = load_at(2.0, 0.0), c1 = load_at(1.0, 0.0), c2 = load_at(4.0, 0.0), h0 = load_at(-2.0, 10.0), h1 = load_at(-0.5, 10.0), h2 = load_at(0.7, 10.0);
        check(c0 > 0.3*F && c0 < 0.45*F && c1 > 0.3*F && c1 < 0.5*F && c2 < 0.2*c0 && c2 > 0.0, fmt("a keel on a crest of 2 m: %.0f N, 1 m deeper %.0f N, 2 m higher %.0f N", c0, c1, c2));
        check(std::fabs(h0 + c0) < 0.1*c0 && h1 < 0.0 && h1 > 0.5*h0 && h2==0.0, fmt("in the trough: %.0f N, 1.5 m higher %.0f N, out of the water %.0f N", h0, h1, h2));
    }
}

int main()
{
    test_vortex();
    test_wings();
    test_interaction();
    test_stall();
    test_deep_stall();
    test_rotor();
    test_controls();
    test_unsteady();
    test_pivot();
    test_any_state();
    test_hull();
    test_input();
    std::cout<<(nfail ? "FAILED: " + std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
