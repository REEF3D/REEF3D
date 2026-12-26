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

#include"coral/panel/coral_panel_green.h"
#include<algorithm>
#include<Eigen/Eigenvalues>
#include<cmath>
#include<stdexcept>

namespace coral
{
namespace
{
    constexpr double pi = 3.14159265358979323846;
    constexpr double euler_gamma = 0.57721566490153286061;

    // 16-point Gauss-Legendre on [-1, 1] (abscissae > 0 and weights; symmetric)
    const double gl16_x[8] = {0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438,
                              0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499};
    const double gl16_w[8] = {0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
                              0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541};

    template<class F> double gl16(F f, double a, double b)
    {
        const double h = 0.5*(b - a), m = 0.5*(a + b);
        double s = 0.0;
        for(int i = 0; i < 8; ++i)
            s += gl16_w[i]*(f(m - h*gl16_x[i]) + f(m + h*gl16_x[i]));
        return h*s;
    }

    // power series for x <= 12: J0, J1 and the parts of Y0, Y1 without their singular terms,
    //   y0r = pi/2 Y0 - ln(x/2),   y1r = pi/2 Y1 + 1/x
    void bessel_series(double x, double &j0, double &j1, double &y0r, double &y1r)
    {
        const double q = 0.25*x*x;
        // J0 and Y0: terms (-q)^k/(k!)^2, H_k the harmonic numbers
        double t = 1.0, H = 0.0, sj0 = 1.0, sy0 = 0.0;
        // J1 and Y1: terms (-q)^k/(k!(k+1)!), psi(k+1) + psi(k+2) = 2 H_k + 1/(k+1) - 2 gamma
        double u = 1.0, sj1 = 1.0, sy1 = 1.0 - 2.0*euler_gamma;
        for(int k = 1; k < 80; ++k)
        {
            t *= -q/(double(k)*k);
            H += 1.0/k;
            sj0 += t;
            sy0 -= H*t;
            u *= -q/(double(k)*(k + 1));
            sj1 += u;
            sy1 += u*(2.0*H + 1.0/(k + 1) - 2.0*euler_gamma);
            if(std::fabs(t) < 1e-18 && std::fabs(u) < 1e-18 && k > 2)
                break;
        }
        const double lx = std::log(0.5*x);
        j0 = sj0;
        j1 = 0.5*x*sj1;
        // pi/2 Y0 = (ln(x/2) + gamma) J0 + sum (-1)^(k+1) H_k q^k/(k!)^2
        y0r = (x > 0.0 ? (j0 - 1.0)*lx : 0.0) + euler_gamma*j0 + sy0;
        // pi/2 Y1 = -1/x + ln(x/2) J1 - x/4 sum (psi(k+1) + psi(k+2)) (-q)^k/(k!(k+1)!)
        y1r = (x > 0.0 ? lx*j1 : 0.0) - 0.25*x*sy1;
    }

    // Hankel's asymptotic expansion (x > 12), order 0 or 1
    void bessel_asym(double x, int nu, double &J, double &Y)
    {
        const double mu = 4.0*nu*nu;
        double t = 1.0, P = 1.0, Q = 0.0, last = 1.0;
        for(int k = 1; k < 60; ++k)
        {
            const double tn = t*(mu - double(2*k - 1)*(2*k - 1))/(8.0*k*x);
            if(std::fabs(tn) > last)
                break;
            last = std::fabs(tn);
            t = tn;
            const int m = k % 4;    // k = 1: +Q, 2: -P, 3: -Q, 4: +P
            if(m == 1) Q += t;
            else if(m == 2) P -= t;
            else if(m == 3) Q -= t;
            else P += t;
            if(last < 1e-17)
                break;
        }
        const double chi = x - (0.5*nu + 0.25)*pi;
        const double a = std::sqrt(2.0/(pi*x));
        J = a*(P*std::cos(chi) - Q*std::sin(chi));
        Y = a*(P*std::sin(chi) + Q*std::cos(chi));
    }

    // H_nu - Y_nu asymptotically (x > 30): 1/pi sum_k Gamma(k + 1/2)/Gamma(nu + 1/2 - k) (x/2)^(nu - 2k - 1), stopped at the
    // smallest term
    double struve_hmy(double x, int nu)
    {
        double t = nu == 0 ? 2.0/(pi*x) : 2.0/pi, s = t, last = std::fabs(t);
        for(int k = 0; k < 60; ++k)
        {
            const double tn = t*(k + 0.5)*(nu - 0.5 - k)*4.0/(x*x);
            if(std::fabs(tn) > last)
                break;
            t = tn;
            last = std::fabs(t);
            s += t;
            if(last < 1e-17*std::fabs(s))
                break;
        }
        return s;
    }

    // Struve H0, H1 by their integrals, x <= 30 (96 points, 6 x 16); x <= 8 by their power series
    void struve_int(double x, double &h0, double &h1)
    {
        if(x <= 8.0)
        {
            // H0 = 2/pi sum (-1)^k x^(2k+1)/((2k+1)!!)^2, H1 = 2/pi sum (-1)^k x^(2k+2)/((2k+1)!!^2 (2k+3))
            double t = x, s0 = 0.0, s1 = 0.0;
            const double x2 = x*x;
            for(int k = 0; k < 60; ++k)
            {
                s0 += t;
                s1 += t*x/(2.0*k + 3.0);
                t *= -x2/((2.0*k + 3.0)*(2.0*k + 3.0));
                if(std::fabs(t) < 1e-17*std::fabs(s0) && k > 2) break;
            }
            h0 = 2.0/pi*s0;
            h1 = 2.0/pi*s1;
            return;
        }
        double s0 = 0.0, s1 = 0.0;
        for(int seg = 0; seg < 6; ++seg)
        {
            const double a = seg*pi/12.0, b = (seg + 1)*pi/12.0;
            const double h = 0.5*(b - a), m = 0.5*(a + b);
            for(int i = 0; i < 8; ++i)
                for(int sg = -1; sg <= 1; sg += 2)
                {
                    const double th = m + sg*h*gl16_x[i];
                    const double st = std::sin(x*std::sin(th)), c = std::cos(th);
                    s0 += h*gl16_w[i]*st;
                    s1 += h*gl16_w[i]*c*c*st;
                }
        }
        h0 = 2.0/pi*s0;
        h1 = 2.0*x/pi*s1;
    }
}

void bessel_j01(double x, double &j0, double &j1)
{
    double y0r, y1r, Y;
    if(x <= 12.0)
        bessel_series(x, j0, j1, y0r, y1r);
    else
    {
        bessel_asym(x, 0, j0, Y);
        bessel_asym(x, 1, j1, Y);
    }
}

double bessel_j0(double x)
{
    x = std::fabs(x);
    double J, Y;
    if(x <= 12.0)
    {
        double j1, y0r, y1r;
        bessel_series(x, J, j1, y0r, y1r);
        return J;
    }
    bessel_asym(x, 0, J, Y);
    return J;
}

double bessel_j1(double x)
{
    const double s = x < 0.0 ? -1.0 : 1.0;
    x = std::fabs(x);
    double J, Y;
    if(x <= 12.0)
    {
        double j0, y0r, y1r;
        bessel_series(x, j0, J, y0r, y1r);
        return s*J;
    }
    bessel_asym(x, 1, J, Y);
    return s*J;
}

double bessel_y0(double x)
{
    double J, Y;
    if(x <= 12.0)
    {
        double j1, y0r, y1r;
        bessel_series(x, J, j1, y0r, y1r);
        return 2.0/pi*(y0r + std::log(0.5*x));
    }
    bessel_asym(x, 0, J, Y);
    return Y;
}

double bessel_y1(double x)
{
    double J, Y;
    if(x <= 12.0)
    {
        double j0, y0r, y1r;
        bessel_series(x, j0, J, y0r, y1r);
        return 2.0/pi*(y1r - 1.0/x);
    }
    bessel_asym(x, 1, J, Y);
    return Y;
}

void bessel_jn(int nmax, double x, double *J)
{
    if(nmax < 0)
        return;
    x = std::fabs(x);
    if(x == 0.0)
    {
        J[0] = 1.0;
        for(int n = 1; n <= nmax; ++n) J[n] = 0.0;
        return;
    }
    double j0, j1;
    bessel_j01(x, j0, j1);
    J[0] = j0;
    if(nmax == 0)
        return;
    J[1] = j1;
    // forward recurrence, stable while the order stays below x
    const int nf = std::min(nmax, std::max(1, (int)x));
    for(int n = 1; n < nf; ++n) J[n + 1] = 2.0*n/x*J[n] - J[n - 1];
    if(nf >= nmax)
        return;
    // the orders above: Miller's backward recurrence from far enough above nmax, scaled to J[nf]
    const int ns = nmax + 20 + (int)std::sqrt(40.0*nmax) + (int)(4.0*std::cbrt(x));
    double jp = 0.0, jc = 1e-300, scale = 1.0;
    std::vector<double> t(nmax - nf + 1);
    for(int n = ns; n > nf; --n)
    {
        const double jm = 2.0*n/x*jc - jp;
        jp = jc; jc = jm;
        if(n - 1 <= nmax) t[n - 1 - nf] = jc;
        if(std::fabs(jc) > 1e250)
        {
            jc *= 1e-250; jp *= 1e-250;
            for(int k = n - 1; k <= nmax; ++k) if(k >= nf) t[k - nf] *= 1e-250;
        }
    }
    // t[0] ~ J_nf: normalise with the forward value; if J_nf is near a zero, use J_(nf-1) instead
    if(std::fabs(J[nf]) > 1e-3*std::fabs(J[nf - 1]) || nf == 0)
        scale = J[nf]/t[0];
    else
    {
        const double tm = 2.0*nf/x*t[0] - t[1];       // the backward value of J_(nf-1)
        scale = J[nf - 1]/tm;
    }
    for(int n = nf + 1; n <= nmax; ++n) J[n] = scale*t[n - nf];
}

void bessel_yn(int nmax, double x, double *Y)
{
    if(nmax < 0)
        return;
    Y[0] = bessel_y0(x);
    if(nmax == 0)
        return;
    Y[1] = bessel_y1(x);
    for(int n = 1; n < nmax; ++n)
    {
        Y[n + 1] = 2.0*n/x*Y[n] - Y[n - 1];
        if(!std::isfinite(Y[n + 1]))
        {
            for(int k = n + 1; k <= nmax; ++k) Y[k] = -HUGE_VAL;
            return;
        }
    }
}

double struve_h0(double x)
{
    if(x <= 30.0)
    {
        double h0, h1;
        struve_int(x, h0, h1);
        return h0;
    }
    return bessel_y0(x) + struve_hmy(x, 0);
}

double struve_h1(double x)
{
    if(x <= 30.0)
    {
        double h0, h1;
        struve_int(x, h0, h1);
        return h1;
    }
    return bessel_y1(x) + struve_hmy(x, 1);
}

void fs_inf_direct(double X, double Y, double &L, double &LX, double &LY)
{
    const double eY = std::exp(-Y);
    const double s1 = std::min(Y, 1.0);
    const double rho = std::sqrt(X*X + Y*Y);

    // H0 + Y0 and 2/pi - H1 - Y1 split as  A0 = pi/2 H0,  A1 = 1 - pi/2 H1,  the Y terms regularised with the s-integral
    double A0, A1, Y0c, Y1c;   // Y0c = pi/2 Y0 + U1 and Y1c = pi/2 Y1 + s1/(X rho1), rho1 = (X^2 + s1^2)^(1/2)
    const double rho1 = std::sqrt(X*X + s1*s1);
    if(X <= 12.0)
    {
        double j0, j1, y0r, y1r;
        bessel_series(X, j0, j1, y0r, y1r);
        // U1 = asinh(s1/X) = ln((s1 + rho1)/X);  pi/2 Y0 + U1 = y0r + ln((s1 + rho1)/2)
        Y0c = y0r + std::log(0.5*(s1 + rho1));
        // pi/2 Y1 + s1/(X rho1) = y1r - 1/X + s1/(X rho1) = y1r - X/(rho1 (s1 + rho1))
        Y1c = y1r - X/(rho1*(s1 + rho1));
    }
    else
    {
        double J, Yb;
        bessel_asym(X, 0, J, Yb);
        Y0c = 0.5*pi*Yb + std::asinh(s1/X);
        bessel_asym(X, 1, J, Yb);
        Y1c = 0.5*pi*Yb + s1/(X*rho1);
    }
    if(X <= 30.0)
    {
        double h0, h1;
        struve_int(X, h0, h1);
        A0 = 0.5*pi*h0;
        A1 = 1.0 - 0.5*pi*h1;
    }
    else
    {
        // H0 - Y0 and H1 - Y1 asymptotically; the Y parts added from the Bessel functions
        double J, Yb0, Yb1;
        bessel_asym(X, 0, J, Yb0);
        bessel_asym(X, 1, J, Yb1);
        A0 = 0.5*pi*(Yb0 + struve_hmy(X, 0));
        A1 = 1.0 - 0.5*pi*(Yb1 + struve_hmy(X, 1));
    }

    // the u-integrals on [0, U1]: int (exp(X sinh u) - 1) du and int (exp(X sinh u) - 1)/(X cosh^2 u) du
    double I0 = 0.0, I1 = 0.0;
    if(s1 > 0.0)
    {
        const double U1 = X > 0.0 ? std::asinh(s1/X) : 0.0;
        if(X < 1e-12)
        {
            // X -> 0: I0 = int_0^s1 (exp(s) - 1)/s ds, I1 = 1 - 1/cosh U1 + O(X ln X)
            I0 = gl16([](double s){return s > 1e-8 ? std::expm1(s)/s : 1.0 + 0.5*s;}, 0.0, s1);
            I1 = 1.0 - X/rho1;
        }
        else
        {
            const double a = std::max(0.0, U1 - 14.0);
            if(a > 0.0)
            {
                // exp(X sinh u) - 1 = X sinh u + (X sinh u)^2/2 + ..., X sinh a < e^-14
                const double sha = std::sinh(a), cha = std::cosh(a);
                I0 += X*(cha - 1.0) + 0.25*X*X*(sha*cha - a);
                I1 += (1.0 - 1.0/cha) + 0.5*X*(a - std::tanh(a));
            }
            auto f0 = [X](double u){return std::expm1(X*std::sinh(u));};
            auto f1 = [X](double u){const double c = std::cosh(u); return std::expm1(X*std::sinh(u))/(X*c*c);};
            const double h = 0.25*(U1 - a);
            for(int k = 0; k < 4; ++k)
            {
                I0 += gl16(f0, a + k*h, a + (k + 1)*h);
                I1 += gl16(f1, a + k*h, a + (k + 1)*h);
            }
        }
    }

    // the s-integrals on [s1, Y]: int exp(s - Y)/(X^2 + s^2)^(1/2) ds and X int exp(s - Y)/(X^2 + s^2)^(3/2) ds
    double J0s = 0.0, J1s = 0.0;
    if(Y > s1)
    {
        const double sa = std::max(s1, Y - 40.0);
        const int nseg = (int)std::ceil((Y - sa)/4.0);
        const double h = (Y - sa)/nseg;
        for(int k = 0; k < nseg; ++k)
        {
            const double a = sa + k*h, b = a + h;
            J0s += gl16([X, Y](double s){return std::exp(s - Y)/std::sqrt(X*X + s*s);}, a, b);
            J1s += gl16([X, Y](double s){const double r2 = X*X + s*s; return X*std::exp(s - Y)/(r2*std::sqrt(r2));}, a, b);
        }
    }

    // L = -pi/2 exp(-Y) (H0 + Y0) - exp(-Y) (U1 + I0) - J0s
    L = -eY*(A0 + Y0c + I0) - J0s;
    // LX = -exp(-Y) (1 - pi/2 H1) + exp(-Y) (pi/2 Y1 + s1/(X rho1) + I1) + J1s
    LX = -eY*A1 + eY*(Y1c + I1) + J1s;
    if(X == 0.0)
        LX = 0.0;
    LY = -L - 1.0/rho;
}

namespace
{
    // L and dL/dX on a grid (X <= 60, Y <= 30, spacing 0.05), cubic Lagrange interpolation in both directions; built once
    struct l_table
    {
        static constexpr double xmax = 60.0, ymax = 30.0;
        double h = 0.05;
        int nx = 0, ny = 0;
        std::vector<double> L, LX;
        l_table(double h_, double xm, double ym) : h(h_)
        {
            nx = (int)std::lround(xm/h) + 1;
            ny = (int)std::lround(ym/h) + 1;
            L.resize((size_t)nx*ny);
            LX.resize((size_t)nx*ny);
#pragma omp parallel for schedule(dynamic, 4)
            for(int i = 0; i < nx; ++i)
                for(int j = 0; j < ny; ++j)
                {
                    double l = 0.0, lx = 0.0, ly;
                    if(i > 0 || j > 0)
                        fs_inf_direct(i*h, j*h, l, lx, ly);
                    L[(size_t)i*ny + j] = l;
                    LX[(size_t)i*ny + j] = lx;
                }
        }
        static void w4(double t, double w[4])
        {
            // cubic Lagrange weights at nodes -1, 0, 1, 2 for t in [0, 1] (shifted at the edges)
            w[0] = -t*(t - 1.0)*(t - 2.0)/6.0;
            w[1] = (t + 1.0)*(t - 1.0)*(t - 2.0)/2.0;
            w[2] = -(t + 1.0)*t*(t - 2.0)/2.0;
            w[3] = (t + 1.0)*t*(t - 1.0)/6.0;
        }
        void eval(double X, double Y, double &l, double &lx) const
        {
            const double fx = X/h, fy = Y/h;
            const int i0 = std::clamp((int)fx - 1, 0, nx - 4), j0 = std::clamp((int)fy - 1, 0, ny - 4);
            double wx[4], wy[4];
            w4(fx - i0 - 1.0, wx);
            w4(fy - j0 - 1.0, wy);
            l = 0.0; lx = 0.0;
            for(int a = 0; a < 4; ++a)
            {
                const size_t row = (size_t)(i0 + a)*ny + j0;
                double sl = 0.0, sx = 0.0;
                for(int b = 0; b < 4; ++b) {sl += wy[b]*L[row + b]; sx += wy[b]*LX[row + b];}
                l += wx[a]*sl; lx += wx[a]*sx;
            }
        }
    };
    const l_table &table()
    {
        static const l_table t(0.05, l_table::xmax, l_table::ymax);
        return t;
    }
    // near the origin (0.15 <= rho < 1.5), spacing 0.005
    const l_table &table_near()
    {
        static const l_table t(0.005, 1.6, 1.6);
        return t;
    }
    // 24-point Gauss-Laguerre (Golub-Welsch), for Y >= 30
    struct laguerre
    {
        double x[24], w[24];
        laguerre()
        {
            const int n = 24;
            Eigen::MatrixXd J = Eigen::MatrixXd::Zero(n, n);
            for(int i = 0; i < n; ++i)
            {
                J(i, i) = 2.0*i + 1.0;
                if(i + 1 < n) J(i, i + 1) = J(i + 1, i) = i + 1.0;
            }
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(J);
            for(int i = 0; i < n; ++i)
            {
                x[i] = es.eigenvalues()(i);
                w[i] = es.eigenvectors()(0, i)*es.eigenvectors()(0, i);
            }
        }
    };
    const laguerre &lag()
    {
        static const laguerre g;
        return g;
    }
}

void fs_inf(double X, double Y, double &L, double &LX, double &LY)
{
    const double rho = std::sqrt(X*X + Y*Y);
    if(Y >= l_table::ymax)
    {
        // exp(-Y) < 1e-13: L = -int_0^inf exp(-t) (X^2 + (Y - t)^2)^(-1/2) dt, LX = X int exp(-t) (...)^(-3/2) dt
        const laguerre &g = lag();
        double a = 0.0, b = 0.0;
        for(int i = 0; i < 24; ++i)
        {
            const double r2 = X*X + (Y - g.x[i])*(Y - g.x[i]);
            const double r = std::sqrt(r2);
            a += g.w[i]/r;
            b += g.w[i]/(r2*r);
        }
        L = -a;
        LX = X*b;
        LY = -L - 1.0/rho;
        return;
    }
    if(rho < 0.15 || X > l_table::xmax - 0.1)
    {
        fs_inf_direct(X, Y, L, LX, LY);
        return;
    }
    if(rho < 1.5)
        table_near().eval(X, Y, L, LX);
    else
        table().eval(X, Y, L, LX);
    LY = -L - 1.0/rho;
}

void wave_inf(double K, const Vec3 &x, const Vec3 &xi, cplx &G, Eigen::Vector3cd &gG)
{
    const double dx = x(0) - xi(0), dy = x(1) - xi(1);
    const double R = std::sqrt(dx*dx + dy*dy);
    const double X = K*R, Y = std::max(0.0, -K*(x(2) + xi(2)));
    double L, LX, LY;
    fs_inf(X, Y, L, LX, LY);
    const double eY = std::exp(-Y);
    const double j0 = bessel_j0(X), j1 = bessel_j1(X);
    G = cplx(2.0*K*L, 2.0*pi*K*eY*j0);
    // d/dR: 2 K^2 LX + 2 pi i K^2 exp(-Y) (-J1);  d/dz: -2 K^2 LY + 2 pi i K^2 exp(-Y) J0
    const cplx dR(2.0*K*K*LX, -2.0*pi*K*K*eY*j1);
    const double ex = R > 0.0 ? dx/R : 0.0, ey = R > 0.0 ? dy/R : 0.0;
    gG(0) = dR*ex;
    gG(1) = dR*ey;
    gG(2) = cplx(-2.0*K*K*LY, 2.0*pi*K*K*eY*j0);
}

void rankine_panel(const panel &q, const Vec3 &P, bool self, double &S, Vec3 &gS)
{
    const Vec3 d = P - q.c;
    const double r = d.norm();
    if(!self && r > 6.0*q.size)
    {
        S = q.area/r;
        gS = -q.area*d/(r*r*r);
        return;
    }
    const double z = d.dot(q.n);
    S = 0.0;
    gS.setZero();
    for(int k = 0; k < q.nv; ++k)
    {
        const Vec3 &a = q.v[k], &b = q.v[(k + 1) % q.nv];
        const Vec3 e = b - a;
        const double len = e.norm();
        if(len <= 0.0)
            continue;
        const Vec3 nu = (e/len).cross(q.n);
        const double ra = (P - a).norm(), rb = (P - b).norm();
        const double den = std::max(ra + rb - len, 1e-14*(ra + rb + len));
        const double Lk = std::log((ra + rb + len)/den);
        S += nu.dot(a - P)*Lk;
        gS -= nu*Lk;
    }
    double Om;
    if(self)
        Om = 2.0*pi;
    else
    {
        // van Oosterom and Strackee over the triangles (v0, vk, vk+1)
        Om = 0.0;
        const Vec3 R1 = q.v[0] - P;
        const double r1 = R1.norm();
        for(int k = 1; k + 1 < q.nv; ++k)
        {
            const Vec3 R2 = q.v[k] - P, R3 = q.v[k + 1] - P;
            const double r2 = R2.norm(), r3 = R3.norm();
            const double num = R1.dot(R2.cross(R3));
            const double den = r1*r2*r3 + R1.dot(R2)*r3 + R1.dot(R3)*r2 + R2.dot(R3)*r1;
            Om -= 2.0*std::atan2(num, den);
        }
    }
    S -= z*Om;
    gS -= Om*q.n;
}

namespace
{
    // K0 and K1 on [1, 45] from a table (cubic interpolation of exp(x) K, spacing 0.02)
    struct k01_table
    {
        static constexpr double x0 = 1.0, x1 = 45.0, dx = 0.02;
        std::vector<double> k0, k1;
        k01_table()
        {
            const int n = (int)std::lround((x1 - x0)/dx) + 4;
            k0.resize(n); k1.resize(n);
            for(int i = 0; i < n; ++i)
            {
                const double x = x0 + (i - 1)*dx;
                k0[i] = std::exp(x)*bessel_k0(x);
                k1[i] = std::exp(x)*bessel_k1(x);
            }
        }
        void eval(double x, double &a, double &b) const
        {
            if(x >= x1) {a = b = 0.0; return;}
            const double s = (x - x0)/dx;
            const int i = (int)s;
            const double t = s - i;
            const double w[4] = {-t*(t - 1.0)*(t - 2.0)/6.0, (t + 1.0)*(t - 1.0)*(t - 2.0)/2.0, -(t + 1.0)*t*(t - 2.0)/2.0, (t + 1.0)*t*(t - 1.0)/6.0};
            a = b = 0.0;
            for(int k = 0; k < 4; ++k) {a += w[k]*k0[i + k]; b += w[k]*k1[i + k];}
            const double e = std::exp(-x);
            a *= e; b *= e;
        }
    };
    // sum over m >= 4 of 1/m^p and of (-1)^m/m^p
    double tail_sum(int p, bool alternating)
    {
        double s = 0.0;
        if(alternating)
        {
            // (the mean of two partial sums)
            for(int m = 200001; m >= 4; --m) s += (m % 2 ? -1.0 : 1.0)*(m == 200001 ? 0.5 : 1.0)/std::pow((double)m, p);
            return s;
        }
        const int M = 2000;
        for(int m = M; m >= 4; --m) s += 1.0/std::pow((double)m, p);
        return s + 1.0/((p - 1)*std::pow(M + 0.5, p - 1));
    }
}

void bed_images(double R, double u, double h, bool alternating, double &S, double &SR, double &Su)
{
    static const k01_table K;
    static const double c[2][4] = {{0.0, tail_sum(3, false), tail_sum(5, false), tail_sum(7, false)},
                                   {tail_sum(1, true), tail_sum(3, true), tail_sum(5, true), tail_sum(7, true)}};
    // in units of h
    const double X = R/h, v = u/h, X2 = X*X, v2 = v*v;
    double s = 0.0, sr = 0.0, sv = 0.0;
    auto point = [&](int m, double w)
    {
        const double d = v - 2.0*m, r2 = X2 + d*d, r = 1.0/std::sqrt(r2), r3 = w*r/r2;
        s += w*r; sr -= X*r3; sv -= d*r3;
    };
    if(X <= 1.5)
    {
        for(int m = 2; m <= 3; ++m) {const double w = alternating && m == 3 ? -1.0 : 1.0; point(m, w); point(-m, w);}
        if(!alternating) s -= 11.0/6.0;                       // the constant of the other branch: sum 1/(2|m|) of m = +-1 to +-3
        const double *a = c[alternating];
        // 2 sum a_l r^l P_l/2^(l + 1)
        const double b0 = a[0], b2 = a[1]/4.0, b4 = a[2]/16.0, b6 = a[3]/64.0;
        s += b0 + b2*(v2 - 0.5*X2) + b4*(v2*v2 - 3.0*v2*X2 + 0.375*X2*X2)
             + b6*(v2*v2*v2 - 7.5*v2*v2*X2 + 5.625*v2*X2*X2 - 0.3125*X2*X2*X2);
        sr += X*(-b2 + b4*(-6.0*v2 + 1.5*X2) + b6*(-15.0*v2*v2 + 22.5*v2*X2 - 1.875*X2*X2));
        sv += v*(2.0*b2 + b4*(4.0*v2 - 6.0*X2) + b6*(6.0*v2*v2 - 30.0*v2*X2 + 11.25*X2*X2));
    }
    else
    {
        if(!alternating) {s -= std::log(0.25*X) + euler_gamma; sr -= 1.0/X;}
        const double p = alternating ? 0.5*M_PI : M_PI;
        for(int n = 1; n*p*X < 24.0; n += alternating ? 2 : 1)
        {
            double k0, k1;
            K.eval(n*p*X, k0, k1);
            const double cs = std::cos(n*p*v), sn = std::sin(n*p*v);
            s += 2.0*k0*cs; sr -= 2.0*n*p*k1*cs; sv -= 2.0*n*p*k0*sn;
        }
        point(0, -1.0);
        point(1, alternating ? 1.0 : -1.0);
        point(-1, alternating ? 1.0 : -1.0);
    }
    S = s/h; SR = sr/(h*h); Su = sv/(h*h);
}


double bessel_k0(double x)
{
    if(x <= 2.0)
    {
        // K0 = -(ln(x/2) + gamma) I0 + sum H_k q^k/(k!)^2
        const double q = 0.25*x*x;
        double t = 1.0, H = 0.0, i0 = 1.0, s = 0.0;
        for(int k = 1; k < 40; ++k)
        {
            t *= q/(double(k)*k);
            H += 1.0/k;
            i0 += t;
            s += H*t;
            if(t < 1e-18) break;
        }
        return -(std::log(0.5*x) + euler_gamma)*i0 + s;
    }
    // int_0^T exp(-x cosh t) dt, x (cosh T - 1) = 40
    const double T = std::acosh(1.0 + 40.0/x);
    double s = 0.0;
    for(int k = 0; k < 4; ++k)
        s += gl16([x](double t){return std::exp(-x*std::cosh(t));}, k*T/4.0, (k + 1)*T/4.0);
    return s;
}

double bessel_k1(double x)
{
    if(x <= 2.0)
    {
        // K1 = 1/x + ln(x/2) I1 - x/4 sum (psi(k+1) + psi(k+2)) q^k/(k!(k+1)!)
        const double q = 0.25*x*x;
        double u = 1.0, H = 0.0, i1 = 1.0, s = 1.0 - 2.0*euler_gamma;
        for(int k = 1; k < 40; ++k)
        {
            u *= q/(double(k)*(k + 1));
            H += 1.0/k;
            i1 += u;
            s += u*(2.0*H + 1.0/(k + 1) - 2.0*euler_gamma);
            if(u < 1e-18) break;
        }
        return 1.0/x + std::log(0.5*x)*0.5*x*i1 - 0.25*x*s;
    }
    const double T = std::acosh(1.0 + 40.0/x);
    double s = 0.0;
    for(int k = 0; k < 4; ++k)
        s += gl16([x](double t){return std::exp(-x*std::cosh(t))*std::cosh(t);}, k*T/4.0, (k + 1)*T/4.0);
    return s;
}

fd_green::fd_green(double K_, double h_) : K(K_), h(h_)
{
    if(!(h > 0.0) || !(K > 0.0))
        throw std::runtime_error("coral::fd_green: K and h must be > 0");
    // k0: u tanh u = K h
    const double Kh = K*h;
    double u = Kh < 1.0 ? std::sqrt(Kh) : Kh;
    for(int it = 0; it < 100; ++it)
    {
        const double th = std::tanh(u), f = u*th - Kh, df = th + u*(1.0 - th*th);
        const double du = f/df;
        u -= du;
        if(std::fabs(du) < 1e-15*u) break;
    }
    k0 = u/h;
    // k0^2 - K^2 = k0^2/cosh^2(k0 h), without cancellation
    const double e2 = std::exp(-2.0*k0*h);
    const double dk2 = k0*k0*4.0*e2/((1.0 + e2)*(1.0 + e2));
    C0f = k0*k0/(dk2*h + K);
    // evanescent: (n pi - v) tan v = K h, v in (0, pi/2)
    for(int n = 1; n <= 80; ++n)
    {
        double lo = 0.0, hi = 0.5*pi, v = std::min(0.25*pi, Kh/(n*pi));
        for(int it = 0; it < 200; ++it)
        {
            const double f = (n*pi - v)*std::tan(v) - Kh;
            if(f > 0.0) hi = v; else lo = v;
            const double c = std::cos(v);
            const double df = -std::tan(v) + (n*pi - v)/(c*c);
            double vn = v - f/df;
            if(!(vn > lo && vn < hi)) vn = 0.5*(lo + hi);
            if(std::fabs(vn - v) < 1e-15) {v = vn; break;}
            v = vn;
        }
        const double k = (n*pi - v)/h;
        kn.push_back(k);
        an.push_back(4.0*(k*k + K*K)/((k*k + K*K)*h - K));
    }
    // quadrature of the remainder (analytic within about pi/(2h) of the real axis): pieces of 4/h to 2 max(k0, K) + 20/h;
    // in deep water (K h, k0 h > 20) only to 20/h, the remainder and its poles exp(-40) small
    deep = std::min(K, k0)*h > 20.0;
    const double kmax = deep ? 0.0 : 2.0*std::max(k0, K);
    B = kmax + 20.0/h;
    auto c = [this](double k)
    {
        const double e = std::exp(-2.0*k*h);
        const double E = (k - K) - (k + K)*e;
        return (k + K)*(k + K)*e/((k - K)*E);
    };
    auto add = [&](double a, double b)
    {
        const double hh = 0.5*(b - a), m = 0.5*(a + b);
        for(int i = 0; i < 8; ++i)
            for(int sg = -1; sg <= 1; sg += 2)
            {
                const double k = m + sg*hh*gl16_x[i];
                kq.push_back(k);
                wq.push_back(hh*gl16_w[i]);
                cq.push_back(c(k));
            }
    };
    const int n1 = std::max(5, (int)std::ceil(B*h/4.0));
    for(int i = 0; i < n1; ++i) add(B*i/n1, B*(i + 1)/n1);
    // residues of c: at K, N/E; at k0, N/((k0 - K) E'); k0 - K = k0 (1 - tanh k0 h)
    {
        const double e = std::exp(-2.0*K*h);
        rK = -2.0*K; (void)e;
    }
    {
        const double e = e2;
        const double Ep = 1.0 - e + 2.0*h*(k0 + K)*e;
        const double d0 = k0*2.0*e/(1.0 + e);
        r0 = (k0 + K)*(k0 + K)*e/(d0*Ep);
    }
    lK = deep ? 0.0 : std::log((B - K)/K);
    l0 = deep ? 0.0 : std::log((B - k0)/k0);
}

// the remainder integral of one kind of exponential: kind 0 exp(k u) (u = s), kind 1 exp(-k (u + 4h)) (u = s), kind 2
// exp(k (u - 2h)) + exp(-k (u + 2h)) (u = d); out: the integral of Rem J0(kR), its R- and u-derivatives
void fd_green::remainder(double R, double u, int kind, double out[3]) const
{
    auto E = [&](double k, double &Eu)
    {
        if(kind == 0) {const double e = std::exp(k*u); Eu = k*e; return e;}
        if(kind == 1) {const double e = std::exp(-k*(u + 4.0*h)); Eu = -k*e; return e;}
        const double e1 = std::exp(k*(u - 2.0*h)), e2 = std::exp(-k*(u + 2.0*h));
        Eu = k*(e1 - e2);
        return e1 + e2;
    };
    double EuK, Eu0;
    const double EK = E(K, EuK), E0 = E(k0, Eu0);
    double J0K, J1K, J00, J10;
    bessel_j01(K*R, J0K, J1K);
    bessel_j01(k0*R, J00, J10);
    const double g[3] = {EK*J0K, -K*EK*J1K, EuK*J0K}, g0[3] = {E0*J00, -k0*E0*J10, Eu0*J00};
    double I[3] = {0.0, 0.0, 0.0};
    for(size_t q = 0; q < kq.size(); ++q)
    {
        const double k = kq[q];
        double Eu;
        const double Ev = E(k, Eu);
        double j0, j1;
        bessel_j01(k*R, j0, j1);
        const double f[3] = {Ev*j0, -k*Ev*j1, Eu*j0};
        if(deep)
            for(int c = 0; c < 3; ++c)
                I[c] += wq[q]*cq[q]*f[c];
        else
        {
            const double iK = 1.0/(k - K), i0 = 1.0/(k - k0);
            for(int c = 0; c < 3; ++c)
                I[c] += wq[q]*(cq[q]*f[c] - rK*g[c]*iK - r0*g0[c]*i0);
        }
    }
    for(int c = 0; c < 3; ++c)
        out[c] = I[c] + (deep ? 0.0 : rK*g[c]*lK + r0*g0[c]*l0);
}

void fd_green::table2::eval(double x, double y, double out[3]) const
{
    const double fx = x/dx, fy = (y - y0)/dy;
    const int i0 = std::clamp((int)std::floor(fx) - 1, 0, nx - 4), j0 = std::clamp((int)std::floor(fy) - 1, 0, ny - 4);
    auto w4 = [](double t, double w[4])
    {
        w[0] = -t*(t - 1.0)*(t - 2.0)/6.0;
        w[1] = (t + 1.0)*(t - 1.0)*(t - 2.0)/2.0;
        w[2] = -(t + 1.0)*t*(t - 2.0)/2.0;
        w[3] = (t + 1.0)*t*(t - 1.0)/6.0;
    };
    double wx[4], wy[4];
    w4(fx - i0 - 1.0, wx);
    w4(fy - j0 - 1.0, wy);
    out[0] = out[1] = out[2] = 0.0;
    for(int a = 0; a < 4; ++a)
        for(int b = 0; b < 4; ++b)
        {
            const size_t k = 3*((size_t)(i0 + a)*ny + j0 + b);
            const double w = wx[a]*wy[b];
            out[0] += w*v[k]; out[1] += w*v[k + 1]; out[2] += w*v[k + 2];
        }
}

void fd_green::tabulate(double rmax)
{
    // R in [0, rtab], s in [-2h, 0], d in [-h, h]; spacing h/60, at most 0.15/k with the poles (their exp(k s), J0(k R));
    // rtab h/2 (John's series beyond), up to 4 h for many evaluations at larger R (control surface, free surface)
    rtab = std::max(0.5*h, std::min(rmax, 4.0*h));
    const double del = deep ? h/60.0 : std::min(h/60.0, 0.15/std::max(K, k0));
    const double y0s[3] = {-2.0*h, -2.0*h, -h}, y1s[3] = {0.0, 0.0, h};
    for(int t = 0; t < 3; ++t)
    {
        table2 &T = tables[t];
        T.dx = del;
        T.nx = (int)std::ceil(rtab/del) + 3;
        T.y0 = y0s[t] - 2.0*del;
        T.ny = (int)std::ceil((y1s[t] - y0s[t])/del) + 5;
        T.dy = del;
        T.v.assign((size_t)3*T.nx*T.ny, 0.0);
#pragma omp parallel for schedule(dynamic, 2)
        for(int i = 0; i < T.nx; ++i)
            for(int j = 0; j < T.ny; ++j)
            {
                double out[3];
                remainder(i*T.dx, T.y0 + j*T.dy, t, out);
                for(int c = 0; c < 3; ++c) T.v[3*((size_t)i*T.ny + j) + c] = out[c];
            }
    }
    tab = true;
}

void fd_green::eval(const Vec3 &x, const Vec3 &xi, cplx &G, Eigen::Vector3cd &gG, Eigen::Vector3cd *gGt) const
{
    const double dx = x(0) - xi(0), dy = x(1) - xi(1);
    const double R = std::sqrt(dx*dx + dy*dy);
    const double z = std::min(0.0, x(2)), zt = std::min(0.0, xi(2));
    const double s = z + zt, d = z - zt;
    // propagating mode, stable for large k0 h: C0 cosh a cosh b = C0f exp(a + b - 2 k0 h)(1 + e^-2a)(1 + e^-2b)/(1 + e^-2k0h)^2
    const double a = k0*(z + h), b = k0*(zt + h);
    const double e2h = std::exp(-2.0*k0*h);
    const double base = C0f*std::exp(a + b - 2.0*k0*h)/((1.0 + e2h)*(1.0 + e2h));
    const double ea = std::exp(-2.0*a), eb = std::exp(-2.0*b);
    const double P0 = 2.0*pi*base*(1.0 + ea)*(1.0 + eb);
    const double P0z = 2.0*pi*k0*base*(1.0 - ea)*(1.0 + eb), P0t = 2.0*pi*k0*base*(1.0 + ea)*(1.0 - eb);
    double re, reR, rez, ret;     // ret: d/dzeta
    const double J0v = bessel_j0(k0*R);
    const double im = P0*J0v, imR = -P0*k0*bessel_j1(k0*R), imz = P0z*J0v, imt = P0t*J0v;

    const bool john = branch == 2 || (branch == 0 && R > (tab ? rtab : 0.5*h));
    if(john)
    {
        const double Y0v = bessel_y0(k0*R);
        re = -P0*Y0v;
        reR = P0*k0*bessel_y1(k0*R);
        rez = -P0z*Y0v;
        ret = -P0t*Y0v;
        for(size_t n = 0; n < kn.size(); ++n)
        {
            const double kr = kn[n]*R;
            if(kr > 45.0) break;
            const double k0v = bessel_k0(kr), k1v = bessel_k1(kr);
            const double cz = std::cos(kn[n]*(z + h)), ct = std::cos(kn[n]*(zt + h));
            const double sz = std::sin(kn[n]*(z + h)), st = std::sin(kn[n]*(zt + h));
            re += an[n]*cz*ct*k0v;
            reR -= an[n]*cz*ct*kn[n]*k1v;
            rez -= an[n]*kn[n]*sz*ct*k0v;
            ret -= an[n]*kn[n]*cz*st*k0v;
        }
        // the Rankine parts 1/r + 1/r1 + 1/r2 taken out
        const double r = std::sqrt(R*R + d*d), r1 = std::sqrt(R*R + s*s), r2 = std::sqrt(R*R + (s + 2.0*h)*(s + 2.0*h));
        re -= 1.0/r + 1.0/r1 + 1.0/r2;
        reR += R*(1.0/(r*r*r) + 1.0/(r1*r1*r1) + 1.0/(r2*r2*r2));
        rez += d/(r*r*r) + s/(r1*r1*r1) + (s + 2.0*h)/(r2*r2*r2);
        ret += -d/(r*r*r) + s/(r1*r1*r1) + (s + 2.0*h)/(r2*r2*r2);
    }
    else
    {
        // the free-surface image without 1/r1, and three images with their 1/r
        double L, LX, LY;
        fs_inf(K*R, std::max(0.0, -K*s), L, LX, LY);
        re = 2.0*K*L;
        reR = 2.0*K*K*LX;
        rez = -2.0*K*K*LY;
        ret = rez;
        const double A[3] = {2.0*h - d, 2.0*h + d, 4.0*h + s}, dA[3] = {-1.0, 1.0, 1.0}, dAt[3] = {1.0, -1.0, 1.0};
        for(int m = 0; m < 3; ++m)
        {
            const double rm = std::sqrt(R*R + A[m]*A[m]);
            fs_inf(K*R, K*A[m], L, LX, LY);
            re += 1.0/rm + 2.0*K*L;
            reR += -R/(rm*rm*rm) + 2.0*K*K*LX;
            rez += (-A[m]/(rm*rm*rm) + 2.0*K*K*LY)*dA[m];
            ret += (-A[m]/(rm*rm*rm) + 2.0*K*K*LY)*dAt[m];
        }
        // the remainder, poles at K and k0 subtracted: from the tables, or integrated here
        double I[4];
        if(tab)
        {
            double a1[3], a3[3], bb[3];
            tables[0].eval(R, s, a1);
            tables[1].eval(R, s, a3);
            tables[2].eval(R, d, bb);
            I[0] = a1[0] + a3[0] + bb[0];
            I[1] = a1[1] + a3[1] + bb[1];
            I[2] = a1[2] + a3[2] + bb[2];
            I[3] = a1[2] + a3[2] - bb[2];
        }
        else
        {
            double a1[3], a3[3], bb[3];
            remainder(R, s, 0, a1);
            remainder(R, s, 1, a3);
            remainder(R, d, 2, bb);
            I[0] = a1[0] + a3[0] + bb[0];
            I[1] = a1[1] + a3[1] + bb[1];
            I[2] = a1[2] + a3[2] + bb[2];
            I[3] = a1[2] + a3[2] - bb[2];
        }
        re += I[0];
        reR += I[1];
        rez += I[2];
        ret += I[3];
    }
    G = cplx(re, im);
    const double ex = R > 0.0 ? dx/R : 0.0, ey = R > 0.0 ? dy/R : 0.0;
    gG(0) = cplx(reR, imR)*ex;
    gG(1) = cplx(reR, imR)*ey;
    gG(2) = cplx(rez, imz);
    if(gGt)
    {
        (*gGt)(0) = -gG(0);
        (*gGt)(1) = -gG(1);
        (*gGt)(2) = cplx(ret, imt);
    }
}

}
