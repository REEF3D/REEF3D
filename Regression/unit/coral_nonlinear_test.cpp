// Standalone tests of REEF3D::CORAL's nonlinear wave resistance (src/coral/panel/coral_panel_nonlinear): no MPI, no REEF3D.
// Build and run: ./coral_tests.sh (or as described in coral_test.cpp, with all folders except reef3d/ and app/)
//
// Tests: the Wigley hull at Fr 0.316 on a coarse grid: converged in a few iterations, no waves ahead of her, the bow wave and
// the resistance; a very thin hull, whose waves are small: Michell's resistance and Dawson's sinkage; free to sink and trim; the same result from another first step (nl_relax);
// a transom stern with its edge above and below the still water: dry, the surface behind begins at the edge; over a bed far below as in deep
// water, in a canal the sinkage of the theory of slender ships; the input keywords, the files, what is refused.
// Architect: Hans Bihs
#include"coral/io/coral_input.h"
#include"coral/panel/coral_panel_nonlinear.h"
#include<cmath>
#include<cstdio>
#include<fstream>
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

static resistance_options coarse(double Fr)
{
    resistance_options o;
    o.rho = 1000.0;
    o.U = {Fr*std::sqrt(9.81)};
    o.michell = false;
    o.nonlinear = true;
    o.fs_per_wave = 20.0; o.fs_growth = 1.15;
    o.fs_up = 0.5; o.fs_down = 1.0; o.fs_width = 0.5;
    o.verbose = false;
    return o;
}

// a hull of length 1, breadth 0.1, draught 0.0625: a parabolic waterline forward, aft the keel rising to a flat counter that ends in a
// transom at x = -0.5, its lower edge at z = ze
static panel_mesh transom_hull(double ze, int nx, int nz, int nc)
{
    const double T = 0.0625, F = 0.04, B = 0.1;
    auto pt = [&](double x, double u, double side)
    {
        const double a = 2.0*x, k = x > 0.0 ? 0.0 : std::pow(-a, 1.5), zk = -T + (ze + T)*k;
        const double b = 0.5*B*(x > 0.0 ? 1.0 - a*a : 1.0 - 0.3*a*a);
        return Vec3(x, side*b*(1.0 - std::pow(1.0 - u, 2.0 + 4.0*k)), zk + (F - zk)*u*u);
    };
    panel_mesh m;
    auto add = [&](const Vec3 &a, const Vec3 &b, const Vec3 &c, const Vec3 &d, double side)
    {
        if(side > 0.0) m.add({a, d, c, b}, 0);
        else m.add({a, b, c, d}, 0);
    };
    for(double side : {1.0, -1.0})
        for(int j=0; j<nz; ++j)
        {
            const double u0 = (double)j/nz, u1 = (double)(j + 1)/nz;
            for(int i=0; i<nx; ++i)
            {
                const double x0 = 0.5*std::cos(M_PI*i/nx), x1 = 0.5*std::cos(M_PI*(i + 1)/nx);
                add(pt(x0, u0, side), pt(x0, u1, side), pt(x1, u1, side), pt(x1, u0, side), side);
            }
            const Vec3 a = pt(-0.5, u0, side), b = pt(-0.5, u1, side);
            for(int k=0; k<nc; ++k)
            {
                const double f0 = (double)k/nc, f1 = (double)(k + 1)/nc;
                add(Vec3(a(0), a(1)*f0, a(2)), Vec3(a(0), a(1)*f1, a(2)), Vec3(b(0), b(1)*f1, b(2)), Vec3(b(0), b(1)*f0, b(2)), side);
            }
        }
    return m;
}

// the sinkage of a slender ship in the middle of a canal, linear theory for subcritical speeds (Tuck 1966, 1967): sources U S'(x)/h on the centre
// line between the walls give u(x) = U/(2 (1 - F^2) W h) int S'(xi) coth(pi (x - xi)/((1 - F^2)^(1/2) W)) dxi, the level -U u/g carries her
static double tuck_sinkage(double L, double B, double T, double h, double W, double U)
{
    const double F2 = U*U/(9.81*h), be = std::sqrt(1.0 - F2);
    const int n = 400;
    const double d = L/n;
    double z = 0.0, a = 0.0;
    for(int i=0; i<=n; ++i)
    {
        const double x = -0.5*L + i*d, b = B*(1.0 - 4.0*x*x/(L*L))*(i==0 || i==n ? 0.5 : 1.0);
        double u = 0.0;
        for(int j=0; j<n; ++j)
        {
            const double xi = -0.5*L + (j + 0.5)*d;
            u += -8.0*xi/(L*L)*B*T*2.0/3.0*d/std::tanh(M_PI*(x - xi)/(be*W));
        }
        z -= b*U*U*u/(2.0*be*be*W*h*9.81);
        a += b;
    }
    return z/a;
}

int main()
{
    const double L = 1.0, T = 0.0625, rho = 1000.0;
    std::cout<<"nonlinear wave resistance"<<std::endl;
    const panel_mesh w = panel_mesh::wigley(L, 0.1, T, 24, 5, 0.0, 0.03, 3);
    {
        resistance_options o = coarse(0.316);
        const resistance_result r = ship_resistance(w, o)[0];
        const double c = r.cw(r.nl_R, rho), cd = r.cw(r.dawson_p, rho);
        check(r.nl_converged && r.nl_iterations <= 12, fmt("Wigley, Fr 0.316: %.0f iterations, residuals %.1e, %.1e", r.nl_iterations, r.nl_kin, r.nl_dyn));
        check(c > 1.2e-3 && c < 2.2e-3 && c < cd && c > 0.7*cd, fmt("Cw %.3e, Dawson %.3e", c, cd));
        // the waves
        nonlinear_waves n(w, o, r.L, 9810.0*w.below_water().hydrostatics(0).volume, 0.0, 0.0);
        resistance_result q = r;
        n.solve(o.U[0], q);
        double up = 0.0, mx = 0.0, bow = 0.0;
        for(const Vec3 &p : n.surface) {mx = std::max(mx, std::fabs(p(2))); if(p(0) > 0.6) up = std::max(up, std::fabs(p(2)));}
        for(const auto &p : n.profile) bow = std::max(bow, p.second);
        check(up < 0.08*mx, fmt("ahead of the bow (> 0.1 L) at most %.3f of the highest wave", up/mx));
        const double h = bow*2.0*9.81/(o.U[0]*o.U[0]);
        check(h > 0.2 && h < 0.55, fmt("bow wave along the side: %.3f U^2/(2 g)", h));
        check(std::fabs(q.nl_R/r.nl_R - 1.0) < 1e-6, fmt("the same by the class itself: %.2e off, waterline %.4f", q.nl_R/r.nl_R - 1.0, r.L));
        o.nl_relax = 0.6;
        o.dawson = false;
        const resistance_result s = ship_resistance(w, o)[0];
        check(s.nl_converged && std::fabs(s.nl_R/r.nl_R - 1.0) < 5e-3 && s.nl_iterations > r.nl_iterations, fmt("in smaller steps (%.0f): %.2e off", s.nl_iterations, s.nl_R/r.nl_R - 1.0));
    }
    {
        // a thin hull with small waves: Michell's integral is then exact; the grid's error left: raised panels and upwind differences damp the waves
        resistance_options o = coarse(0.316);
        o.michell = true;
        double e[2], h[2];
        for(int k=0; k<2; ++k)
        {
            const double B = k ? 0.1 : 0.02;
            const resistance_result r = ship_resistance(panel_mesh::wigley(L, B, T, 24, 5, 0.0, 0.03, 3), o)[0];
            e[k] = r.nl_R/r.michell - 1.0;
            h[k] = r.nl_sinkage/r.sinkage - 1.0;
        }
        check(std::fabs(e[0]) < 0.15, fmt("B/L 0.02: resistance %.3f of Michell's (0.1: %.3f)", 1.0 + e[0], 1.0 + e[1]));
        check(std::fabs(h[0]) < 0.1, fmt("sinkage %.3f of Dawson's (0.1: %.3f)", 1.0 + h[0], 1.0 + h[1]));
    }
    {
        resistance_options o = coarse(0.3);
        o.dawson = false;
        o.running_trim = true;
        const resistance_result r = ship_resistance(w, o)[0];
        o.running_trim = false;
        const resistance_result f = ship_resistance(w, o)[0];
        check(r.nl_converged && r.nl_sinkage < 0.0 && std::fabs(r.nl_sinkage/f.nl_sinkage - 1.0) < 0.15,
              fmt("free to sink and trim: %.3e L and %.3f deg, estimated at the fixed position %.3e, %.3f", r.nl_sinkage, r.nl_trim, f.nl_sinkage, f.nl_trim));
        check(r.nl_R > f.nl_R, fmt("with more resistance: Cw %.3e, fixed %.3e", r.cw(r.nl_R, rho), f.cw(f.nl_R, rho)));
    }
    std::cout<<"transom stern"<<std::endl;
    for(double ze : {0.004, -0.01, -0.02})
    {
        const panel_mesh t = transom_hull(ze, 28, 8, 3);
        double cx = 0.0;
        for(const panel &q : t.p) cx += q.n(0)*q.area;
        resistance_options o = coarse(ze < -0.015 ? 0.5 : 0.35);
        o.dawson = false;
        const double h = 0.5*o.U[0]*o.U[0]/9.81;
        resistance_result r = ship_resistance(t, o)[0];
        check(std::fabs(cx) < 1e-12 && r.nl_converged && r.nl_transom > 0.0 && r.nl_transom < 0.0351 && r.nl_R > 0.0,
              fmt("edge at %+.3f L: %.0f iterations, Cw %.3e, dry over a half breadth of %.4f", ze, r.nl_iterations, r.cw(r.nl_R, rho), r.nl_transom));
        nonlinear_waves n(t, o, r.L, 9810.0*t.below_water().hydrostatics(0).volume, 0.0, 0.0);
        n.solve(o.U[0], r);
        // the first point behind the transom next to the centre plane, half a panel from the edge: near its height, the hollow filled further aft
        double xm = -1e300, z0 = 0.0, top = -1e300;
        for(const Vec3 &p : n.surface)
            if(p(1) < 0.5*r.nl_transom && p(0) < -0.5)
            {
                if(p(0) > xm + 1e-9) {xm = p(0); z0 = p(2);}
                top = std::max(top, p(2));
            }
        check(xm > -0.52 && std::fabs(z0 - ze) < 0.08*h, fmt("the surface %.4f L behind it at %+.4f L", -0.5 - xm, z0));
        check(top > z0 && top < h, fmt("behind it up to %.3f U^2/(2 g)", top/h));
        if(ze > 0.0)
        {
            o.nl_relax = 0.5;
            const resistance_result s = ship_resistance(t, o)[0];
            check(s.nl_converged && std::fabs(s.nl_R/r.nl_R - 1.0) < 1e-2 && s.nl_iterations > r.nl_iterations,
                  fmt("in smaller steps (%.0f): %.2e off", s.nl_iterations, s.nl_R/r.nl_R - 1.0));
        }
    }
    std::cout<<"a bed and walls"<<std::endl;
    {
        const double L = 1.0, B = 0.1, T = 0.0625;
        const panel_mesh w = panel_mesh::wigley(L, B, T, 24, 5, 0.0, 0.03, 3);
        resistance_options o = coarse(0.3);
        o.dawson = false;
        o.fs_per_wave = 14.0; o.fs_width = 2.0; o.fs_down = 0.6;     // (over a bed without tank_width the walls stand there)
        const resistance_result deep = ship_resistance(w, o)[0];
        o.depth = 3.0;
        const resistance_result bed = ship_resistance(w, o)[0];
        check(bed.nl_converged && std::fabs(bed.nl_R/deep.nl_R - 1.0) < 0.02 && std::fabs(bed.nl_sinkage/deep.nl_sinkage - 1.0) < 0.02,
              fmt("the bed 3 L below: Cw %.4e, deep water %.4e; sinkage %.3e, %.3e L", bed.cw(bed.nl_R, rho), deep.cw(deep.nl_R, rho), bed.nl_sinkage, deep.nl_sinkage));
        // shallow water, a canal: slow, against the theory of slender ships
        const double h = 0.125, W = 1.2;
        o.depth = h; o.tank = W;
        o.fs_per_wave = 9.0; o.fs_growth = 1.25;
        double s0 = 0.0;
        for(double F : {0.45, 0.65})
        {
            o.U = {F*std::sqrt(9.81*h)};
            const resistance_result c = ship_resistance(w, o)[0];
            const double t = tuck_sinkage(L, B, T, h, W, o.U[0]);
            if(F < 0.5) s0 = c.nl_sinkage/t;
            check(c.nl_converged && std::fabs(c.nl_sinkage/t - 1.0) < (F < 0.5 ? 0.12 : 0.30),
                  fmt("h/T 2, 12 B wide, depth Froude number %.2f: sinkage %.3e L, slender ship theory %.3e, %.0f iterations", F, c.nl_sinkage, t, c.nl_iterations));
            if(F > 0.5) check(c.nl_sinkage/t > s0, "the larger the speed, the more she sinks beyond the linear theory");
        }
        o.depth = 0.06;
        bool threw = false;
        try {ship_resistance(w, o);} catch(const std::exception&) {threw = true;}
        check(threw, "refused: a hull that reaches the bed");
    }
    std::cout<<"input"<<std::endl;
    {
        const std::string in = "rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nresistance w panel wigley 1 0.1 0.0625 20 4 freeboard 0.03 2 froude 0.35 fs_per_wave 12 fs_dx_max 0.06 fs_growth 1.2 fs_up 0.5 fs_down 0.8 fs_width 0.5 ";
        coral_case c;
        c.read_string(in + "method all free_surface coral_nl_fs save coral_nl.dat\n", "/tmp");
        std::ifstream f("/tmp/coral_nl.dat"), g("/tmp/coral_nl_fs_nl_00.dat"), s("/tmp/coral_nl_fs_side_00.dat");
        std::string l;
        std::vector<double> v;
        while(std::getline(f, l)) if(!l.empty() && l[0] != '#') {std::istringstream q(l); double x; while(q >> x) v.push_back(x);}
        // Cw = R/(rho/2 U^2 S), S from Dawson's
        check(v.size()==31 && v[22] > 0.0 && std::fabs(v[23]/v[22]*v[4]/v[5] - 1.0) < 1e-6 && v[28]==1.0, "method all: the columns of the nonlinear method behind the others");
        check(g.good() && s.good(), "the surface and the wave along the side");
        for(const char *n : {"coral_nl.dat", "coral_nl_fs_nl_00.dat", "coral_nl_fs_side_00.dat", "coral_nl_fs_00.dat"}) std::remove((std::string("/tmp/") + n).c_str());
        // both nonlinear ways at once (nonlinear <n>: from Dawson's solution on; the method of its own) over a bed: their columns one after
        // the other, the same resistance within 12 % on this coarse grid
        {
            coral_case q2;
            q2.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nresistance w panel wigley 3 0.3 0.1875 40 8 freeboard 0.1 4 froude 0.3 fs_points 3 fs_per_wave 20 fs_up 0.4 "
                           "fs_down 0.8 fs_width 0.4 method all nonlinear 15 nl_tol 0.001 depth 3 save coral_nl2.dat\n", "/tmp");
            std::ifstream f2("/tmp/coral_nl2.dat");
            std::vector<double> u;
            while(std::getline(f2, l)) if(!l.empty() && l[0] != '#') {std::istringstream q(l); double x; while(q >> x) u.push_back(x);}
            check(u.size()==38, fmt("method all with nonlinear <n>: %.0f columns", (double)u.size()));
            if(u.size()==38)
                check(u[23]==1.0 && u[35]==1.0 && std::fabs(u[25]/u[29] - 1.0) < 0.12 && u[25] < u[4] && u[29] < u[4],
                      fmt("two ways to the nonlinear waves, 3 m of water: %.4f and %.4f N, Dawson %.4f N", u[25], u[29], u[4]));
            std::remove("/tmp/coral_nl2.dat");
        }
        const std::string low = "rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nresistance w panel wigley 1 0.1 0.0625 10 3 froude 0.35 ";
        for(const std::string &x : {low + "method nonlinear\n", in + "method nonlinar\n", in + "method nonlinear nl_relax 2\n", in + "method nonlinear fs_raise 0\n", in + "method nonlinear depth -1\n",
                                    in + "method all tank_width 2\n", in + "method dawson tank_width 2\n", in + "method nonlinear nl_tol 0.01\n",
                                    in + "method nonlinear tank 2 tank_width 2\n"})
        {
            coral_case q;
            bool threw = false;
            try {q.read_string(x, "/tmp");}
            catch(const std::exception&) {threw = true;}
            check(threw, "refused: " + x.substr(x.find("method"), x.size() - x.find("method") - 1) + (x.find("freeboard")==std::string::npos ? " without a freeboard" : ""));
        }
    }
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
