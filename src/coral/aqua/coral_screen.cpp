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

#include"coral/aqua/coral_screen.h"
#include<algorithm>
#include<cmath>

namespace coral
{

double cylinder_drag(double Re)
{
    if(Re <= 32.0)
        return std::min(1.45 + 8.55*std::pow(std::max(Re, 1.0e-3), -0.9), 7.0);
    const double q = std::min(std::log10(Re), 4.0);
    return -78.46675 + q*(254.73873 + q*(-327.8864 + q*(223.64577 + q*(-87.92234 + q*(20.00769 + q*(-2.44894 + q*0.12479))))));
}

double square_mesh_solidity(double d, double l)
{
    const double r = d/l;
    return r*(2.0 - r);
}

double square_mesh_twine(double Sn, double l)
{
    return l*(1.0 - std::sqrt(std::max(0.0, 1.0 - Sn)));
}

double screen_cd0(const screen_props &s, double Sn, double U, double nu)
{
    const double p = 1.0 - Sn;
    const double cd = s.Cd_scale*cylinder_drag(s.d*U/(nu*p))*Sn*(2.0 - Sn)/(2.0*p*p);
    // held below cd_max: unchanged up to 0.8 cd_max, then it approaches cd_max
    const double c0 = 0.8*s.cd_max;
    return cd <= c0 ? cd : c0 + (s.cd_max - c0)*(1.0 - std::exp(-(cd - c0)/(s.cd_max - c0)));
}

void screen_coefficients(const screen_props &s, double Sn, double U, double nu, double c, double &cd, double &cl_s)
{
    constexpr double a3 = 0.01387, a5 = 0.01361;
    const bool kf = s.lift == screen_lift::kristiansen;
    const double b2 = kf ? 1.2291 : 1.45, b4 = kf ? 0.1116 : 0.05369, b6 = kf ? 0.0 : 0.000367;
    const double cd0 = screen_cd0(s, Sn, U, nu);
    const double q = std::min(std::fabs(c), 1.0), q2 = q*q;
    // cos 3t, cos 5t as polynomials of cos t
    cd = cd0*q*((1.0 - a3 - a5) + a3*(4.0*q2 - 3.0) + a5*(16.0*q2*q2 - 20.0*q2 + 5.0));
    // sin 2t, sin 4t, sin 6t over sin t: odd polynomials of c, so the force does not depend on the sign of the normal
    const double cn = 0.5*cd0, ct = 0.25*M_PI*4.0*cn/(8.0 + cn);
    const double cl45 = (0.5*cd0 - ct)/std::sqrt(2.0);
    const double e = std::max(-1.0, std::min(1.0, c)), e2 = e*e;
    cl_s = cl45*e*(b2*2.0 + b4*(8.0*e2 - 4.0) + b6*(32.0*e2*e2 - 32.0*e2 + 6.0));
}

Vec3 screen_force(const screen_props &s, double rho, double nu, const Vec3 &a, double A0, const Vec3 &u, bool induction, double *cdp)
{
    if(cdp) *cdp = 0.0;
    const double A = a.norm(), um = u.norm();
    if(A < 1.0e-12*std::max(A0, 1.0e-12) || um < 1.0e-12)
        return Vec3::Zero();
    const Vec3 n = a/A, eu = u/um;
    const double c = n.dot(eu);
    // the twine of the rest area on the present area
    const double Sn = std::min(s.Sn*A0/A, s.Sn_max);
    double cd, cl, U = um;
    screen_coefficients(s, Sn, U, nu, c, cd, cl);
    // the undisturbed velocity: a fixed number of iterations (the coefficients depend weakly on it), so that the force
    // stays a smooth function of u
    if(induction)
        for(int it=0; it<5; ++it)
        {
            U = 0.5*um*(std::sqrt(1.0 + cd) + 1.0);
            screen_coefficients(s, Sn, U, nu, c, cd, cl);
        }
    if(cdp) *cdp = cd;
    return 0.5*rho*A*U*U*(cd*eu + cl*(n - c*eu));
}

Vec3 screen_force(const screen_props &s, double rho, double nu, const Vec3 &a, double A0, const Vec3 &u, bool induction,
                  Mat3 &dFdu, Mat3 &dFda)
{
    const double hu = 1.0e-5*std::max(u.norm(), 1.0e-3), ha = 1.0e-5*std::max(a.norm(), 1.0e-3*A0);
    for(int k=0; k<3; ++k)
    {
        Vec3 p = u, m = u;
        p(k) += hu;
        m(k) -= hu;
        dFdu.col(k) = (screen_force(s, rho, nu, a, A0, p, induction) - screen_force(s, rho, nu, a, A0, m, induction))/(2.0*hu);
        p = a;
        m = a;
        p(k) += ha;
        m(k) -= ha;
        dFda.col(k) = (screen_force(s, rho, nu, p, A0, u, induction) - screen_force(s, rho, nu, m, A0, u, induction))/(2.0*ha);
    }
    return screen_force(s, rho, nu, a, A0, u, induction);
}

double wake_factor(double cd)
{
    return std::max(0.0, 1.0 - 0.46*cd);
}

}
