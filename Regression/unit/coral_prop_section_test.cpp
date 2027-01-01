// REEF3D::CORAL unit test of the sections with boundary layers (coral/prop/coral_prop_section.cpp): the flow outside against the exact one of Joukowski's sections; sources for a
// displacement against a section that is really thicker; a thin plate against Blasius and a turbulent plate; the polars of XFOIL 6.90 for the Eppler 387; the same answer from
// another angle before it, and with more panels; what is refused.
// Author: Ahmet Soydan
#include<algorithm>
#include<array>
#include<cmath>
#include<complex>
#include<cstdio>
#include<functional>
#include<iostream>
#include<memory>
#include<stdexcept>
#include<string>
#include<vector>
#define private public
#include"coral/prop/coral_prop_section.h"
#undef private

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e);
    return s;
}
typedef std::vector<double> row;

static prop_section_flow naca(double t, int n, double camber=0.0)
{
    row px, py, x, y;
    for(int i = 0; i <= 200; ++i)
    {
        const double a = M_PI*(1.0 - i/100.0), q = 0.5*(1.0 - std::cos(a));
        px.push_back(q);
        py.push_back((i < 100 ? 1.0 : -1.0)*5.0*t*(0.2969*std::sqrt(q) - 0.126*q - 0.3516*q*q + 0.2843*q*q*q - 0.1036*q*q*q*q) + 4.0*camber*q*(1.0 - q));
    }
    section_nodes(px, py, n, x, y);
    return prop_section_flow(x, y);
}

static void test_outside()
{
    std::cout<<"the flow outside of the layers"<<std::endl;
    // z = zeta + 1/zeta, circle through zeta = 1 about m: cl = 8 pi R/c sin(alpha + beta), R exp(-i beta) = 1 - m. Its edge has no angle, the hardest case for the condition there
    const std::complex<double> m(-0.08, 0.06);
    const double R = std::abs(1.0 - m), beta = std::asin(m.imag()/R);
    auto place = [&](double a) {const std::complex<double> z = m + std::polar(R, a - beta); return z + 1.0/z;};
    double left = 2.0;
    for(int i = 0; i < 4000; ++i) left = std::min(left, place(2.0*M_PI*i/4000.0).real());
    const double c = 2.0 - left;
    double e[2];
    for(int k = 0; k < 2; ++k)
    {
        const int n = k ? 240 : 120;
        row x, y;
        for(int i = 0; i <= n; ++i) {const std::complex<double> z = place(2.0*M_PI*i/n); x.push_back((z.real() - left)/c); y.push_back(z.imag()/c);}
        x[n] = x[0];
        y[n] = y[0];
        prop_section_flow s(x, y);
        e[k] = 0.0;
        for(double a : {-0.05, 0.0, 0.1}) e[k] = std::max(e[k], std::fabs(s.potential(a) - 8.0*M_PI*R/c*std::sin(a + beta)));
    }
    check(e[0] < 0.01 && e[1] < 0.6*e[0], fmt("Joukowski's section, largest error of the lift at -3, 0, 6 degrees: %.4f, with twice the panels %.4f", e[0], e[1]));
    prop_section_flow p = naca(0.01, 160), b = naca(0.01, 160, 0.02);
    const double a = p.potential_angle(0.3), g = b.potential_angle(0.3);
    check(std::fabs(a/(0.3/(2.0*M_PI)) - 1.0) < 0.02 && std::fabs(p.potential(a) - 0.3) < 1e-10 && std::fabs(p.potential_moment(a)/0.15 - 0.75) < 0.01,
          fmt("a thin section: angle %.5f for cl 0.3 (2 pi: %.5f), its circulation at %.4f of the chord (a quarter)", a, 0.3/(2.0*M_PI), 1.0 - p.potential_moment(a)/0.15));
    // parabola of the height h: cl = 2 pi (alpha + 2 h), the part of the camber at half the chord
    const double at = (0.25*(0.3 - 4.0*M_PI*0.02) + 0.5*4.0*M_PI*0.02)/0.3;
    check(std::fabs(g - (0.3/(2.0*M_PI) - 0.04)) < 0.001 && std::fabs(1.0 - b.potential_moment(g)/0.15 - at) < 0.01, fmt("with a camber of 2 %%: angle %.5f (%.5f), circulation at %.4f (%.4f)", g, 0.3/(2.0*M_PI) - 0.04, 1.0 - b.potential_moment(g)/0.15, at));
}

static void test_displacement()
{
    std::cout<<"sources for a displacement"<<std::endl;
    // the change of the circulation by the sources of a small displacement, and by making the section thicker by it: on the back, near the trailing edge, on the face
    double most = 0.0, size = 1.0;
    for(int form = 0; form < 3; ++form)
    {
        prop_section_flow p = naca(0.12, 200, 0.02);
        const int n = p.n_;
        p.angle_ = 0.05;
        p.wake(0.05);
        VecX d = VecX::Zero(n + p.nw_);
        row X = p.x_, Y = p.y_;
        for(int i = 1; i < n - 1; ++i)
        {
            const bool back = i < n/2;
            const double q = p.x_[i], w = form == 0 && back ? std::pow(std::sin(M_PI*q), 2) : form == 1 && back && q > 0.7 ? std::pow(std::sin(M_PI*(q - 0.7)/0.3), 2) : form == 2 && !back ? std::pow(std::sin(M_PI*q), 2) : 0.0;
            const double tx = p.x_[i + 1] - p.x_[i - 1], ty = p.y_[i + 1] - p.y_[i - 1], L = std::hypot(tx, ty);
            d[i] = 1e-4*w;
            X[i] += d[i]*ty/L;
            Y[i] -= d[i]*tx/L;
        }
        prop_section_flow thick(X, Y);
        auto circulation = [n](const prop_section_flow &s, const VecX &g) {double G = 0.0; for(int i = 0; i < n - 1; ++i) G += (g[i] + g[i + 1])*(s.s_[i + 1] - s.s_[i]); return G;};
        const Eigen::Vector2d in(std::cos(0.05), std::sin(0.05));
        const VecX g0 = p.Ui_.head(n), g1 = (p.Ui_ + p.D_*p.Ui_.cwiseProduct(d)).head(n), g2 = thick.gamma_*in;
        // the speed outside of the layer is on the line d away from the wall: the same circulation around it
        const double a = circulation(p, g1) - circulation(p, g0), b = circulation(thick, g2) - circulation(p, g0);
        size = std::min(size, std::fabs(b));
        most = std::max(most, std::fabs(a/b - 1.0));
    }
    check(size > 1e-5 && most < 0.02, fmt("change of the circulation against that of a section made thicker: %.2f %%", 100.0*most));
}

static void test_plate()
{
    std::cout<<"a thin plate"<<std::endl;
    prop_section_flow p = naca(0.01, 160), l = naca(0.002, 160);
    const section_flow a = l.solve(0.0, 1.0e5, 20.0), b = p.solve(0.0, 3.0e6, 9.0, 0.01, 0.01);
    const double blasius = 2.0*1.328/std::sqrt(1.0e5), plate = 2.0*0.455/std::pow(std::log10(3.0e6), 2.58);
    check(a.found && std::fabs(a.cd_friction/blasius - 1.0) < 0.06 && std::fabs(a.cl) < 1e-6, fmt("laminar, Re 1e5: friction %.5f, Blasius %.5f; drag %.5f", a.cd_friction, blasius, a.cd));
    check(b.found && std::fabs(b.cd/plate - 1.0) < 0.06, fmt("turbulent, Re 3e6: drag %.5f, Schlichting's plate %.5f", b.cd, plate));
}

static void test_xfoil()
{
    std::cout<<"XFOIL 6.90, Eppler 387, Re 1e5"<<std::endl;
    // coordinates and polars that come with its source (runs/e387.dat, e387_09.100, e387_11.100): waves, angle, cl, cd, transition on the back
    const double xy[][2] = {
        {1.00000,0.00000},{0.99677,0.00043},{0.98729,0.00180},{0.97198,0.00423},{0.95128,0.00763},{0.92554,0.01184},{0.89510,0.01679},{0.86035,0.02242},{0.82183,0.02866},{0.78007,0.03540},{0.73567,0.04249},{0.68922,0.04975},{0.64136,0.05696},{0.59272,0.06390},{0.54394,0.07020},{0.49549,0.07546},{0.44767,0.07936},{0.40077,0.08173},{0.35505,0.08247},{0.31078,0.08156},{0.26813,0.07908},{0.22742,0.07529},{0.18906,0.07037},{0.15345,0.06448},{0.12094,0.05775},{0.09185,0.05033},{0.06643,0.04238},{0.04493,0.03408},{0.02748,0.02562},{0.01423,0.01726},{0.00519,0.00931},{0.00044,0.00234},{0.00091,-0.00286},{0.00717,-0.00682},{0.01890,-0.01017},{0.03596,-0.01265},{0.05827,-0.01425},{0.08569,-0.01500},{0.11800,-0.01502},{0.15490,-0.01441},{0.19599,-0.01329},{0.24083,-0.01177},{0.28892,-0.00998},{0.33968,-0.00804},{0.39252,-0.00605},{0.44679,-0.00410},{0.50182,-0.00228},{0.55694,-0.00065},{0.61147,0.00074},{0.66472,0.00186},{0.71602,0.00268},{0.76475,0.00320},{0.81027,0.00342},{0.85202,0.00337},{0.88944,0.00307},{0.92205,0.00258},{0.94942,0.00196},{0.97118,0.00132},{0.98705,0.00071},{0.99674,0.00021},{1.00000,0.00000}};
    const double polar[][5] = {
        {9, 0, 0.4222, 0.01538, 0.7998},
        {9, 2, 0.6382, 0.01784, 0.7416},
        {9, 4, 0.8514, 0.02053, 0.6820},
        {9, 6, 1.0560, 0.02107, 0.5873},
        {11, 0, 0.4466, 0.01777, 0.8458},
        {11, 2, 0.6570, 0.02137, 0.7846},
        {11, 4, 0.8591, 0.02546, 0.7172},
        {11, 6, 1.0598, 0.02484, 0.6194}};
    row px, py, x, y;
    for(const auto &q : xy) {px.push_back(q[0]); py.push_back(q[1]);}
    section_nodes(px, py, 160, x, y);
    prop_section_flow p(x, y);
    double cl = 0.0, cd = 0.0, tr = 0.0, outside = 0.0;
    bool found = true;
    for(const auto &q : polar)
    {
        const section_flow o = p.solve(q[1]*M_PI/180.0, 1.0e5, q[0]);
        found = found && o.found;
        cl = std::max(cl, std::fabs(o.cl - q[2]));
        cd = std::max(cd, std::fabs(o.cd/q[3] - 1.0));
        tr = std::max(tr, std::fabs(o.turbulent[1] - q[4]));
        outside = std::max(outside, std::fabs(o.cl_potential - q[2]));
    }
    check(found && cl < 0.04 && cd < 0.08 && tr < 0.02, fmt("0, 2, 4, 6 degrees with waves 9 and 11: largest difference of cl %.3f (without layers %.3f), of cd %.1f %%, of the transition %.3f of the chord", cl, outside, 100.0*cd, tr));
}

static void test_same()
{
    std::cout<<"one answer"<<std::endl;
    prop_section_flow p = naca(0.12, 120, 0.02), q = naca(0.12, 200, 0.02);
    const double a = 0.05;
    p.solve(-0.02, 5.0e5, 9.0, 0.05, 0.05);
    const section_flow warm = p.solve(a, 5.0e5, 9.0, 0.05, 0.05);
    p.forget();
    const section_flow cold = p.solve(a, 5.0e5, 9.0, 0.05, 0.05), fine = q.solve(a, 5.0e5, 9.0, 0.05, 0.05);
    check(warm.found && cold.found && std::fabs(warm.cl - cold.cl) < 1e-5 && std::fabs(warm.cd/cold.cd - 1.0) < 1e-5, fmt("from another angle and from the start: cl %.6f, difference %.1e", cold.cl, warm.cl - cold.cl));
    check(fine.found && std::fabs(fine.cl - cold.cl) < 0.01 && std::fabs(fine.cd/cold.cd - 1.0) < 0.03 && cold.cl < cold.cl_potential - 0.02, fmt("200 in place of 120 panels: cl %.4f, %.4f, without layers %.4f; cd %.5f, %.5f", fine.cl, cold.cl, cold.cl_potential, fine.cd, cold.cd));
    // turned upside down: the same with the other sign
    row x = p.x(), y = p.y();
    std::reverse(x.begin(), x.end());
    std::reverse(y.begin(), y.end());
    for(double &v : y) v = -v;
    prop_section_flow r(x, y);
    const section_flow o = r.solve(-a, 5.0e5, 9.0, 0.05, 0.05);
    check(o.found && std::fabs(o.cl + cold.cl) < 1e-5 && std::fabs(o.cd/cold.cd - 1.0) < 1e-5, fmt("upside down: cl %.6f", o.cl));
}

static void test_refused()
{
    std::cout<<"what is refused"<<std::endl;
    auto throws = [](const std::function<void()> &f) {try {f();} catch(const std::invalid_argument&) {return true;} return false;};
    prop_section_flow p = naca(0.1, 60);
    row x = p.x(), y = p.y(), a = x, b = y;
    std::reverse(a.begin(), a.end());
    std::reverse(b.begin(), b.end());
    row open = y;
    open[0] = 0.01;
    row two = x, twoy = y;
    two[5] = two[4];
    twoy[5] = twoy[4];
    check(throws([&] {prop_section_flow(a, b);}) && throws([&] {prop_section_flow(x, open);}) && throws([&] {prop_section_flow(two, twoy);}) && throws([&] {prop_section_flow(row(5, 0.0), row(5, 0.0));}),
          "the wrong way round, open, two nodes at one place, too few nodes");
}

int main()
{
    test_outside();
    test_displacement();
    test_plate();
    test_xfoil();
    test_same();
    test_refused();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
