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
#include"coral/panel/coral_panel_images.h"
#include"coral/panel/coral_panel_green.h"
#include<cmath>
#include<complex>
#include<stdexcept>

namespace coral
{
namespace
{
    // the same between z = 0 and a sea bed at z = -h, both with their images (images() below, pz +1 or -1): the source's rows
    // zeta + 2 m h and -zeta + 2 m h, signs 1 and pz (pz -1: times (-1)^m). Three of each row over the panel, the others from the
    // centroid (bed_images). pz +1: s is of no use (the sum diverges by a constant), the gradient is
    Vec3 images_channel(const panel &q, const Vec3 &x, bool self, int py, int pz, double h, double &s)
    {
        s = 0.0;
        Vec3 t = Vec3::Zero(), g;
        double a;
        for(int my = 1; my >= (py ? -1 : 1); my -= 2)
        {
            const Vec3 xm(x(0), my*x(1), x(2));
            const double R = std::hypot(xm(0) - q.c(0), xm(1) - q.c(1));
            for(int row = 0; row < 2; ++row)
            {
                // u = z -+ zeta - 2 m0 h within +-h; near z = 0 the two rows are each other's mirror images (m0 = 0)
                const double sum = xm(2) + q.c(2);
                const int m0 = row == 1 && sum < -h ? -1 : 0;
                const double u = (row == 0 ? xm(2) - q.c(2) : sum) - 2.0*m0*h;
                const double w0 = (my > 0 ? 1.0 : (double)py)*(row == 0 ? 1.0 : (double)pz)*(pz < 0 && m0 != 0 ? -1.0 : 1.0);
                auto add = [&](double w, double v, const Vec3 &d) {s += w*v; t += w*Vec3(d(0), my*d(1), d(2));};
                for(int m = -1; m <= 1; ++m)
                {
                    const double z = xm(2) - 2.0*(m0 + m)*h, w = pz < 0 && m != 0 ? -w0 : w0;
                    rankine_panel(q, Vec3(xm(0), xm(1), row == 0 ? z : -z), self && my > 0 && row == 0 && m == 0, a, g);
                    if(row == 1) g(2) = -g(2);
                    add(w, a, g);
                }
                double sf, sr, su;
                bed_images(R, u, h, pz < 0, sf, sr, su);
                const double ir = R > 0.0 ? sr/R : 0.0;
                add(w0*q.area, sf, Vec3(ir*(xm(0) - q.c(0)), ir*(xm(1) - q.c(1)), su));
            }
        }
        return t;
    }

    // int dS/r of panel q and its gradient at x with the image about y = 0 of parity py (and about z = 0 of parity pz,
    // 0: none; py 0: no image about y = 0 either): the image's field at x is the panel's at the mirrored point with the mirrored gradient.
    // h > 0: over a sea bed at z = -h, dphi/dz = 0 there by the image about it (pz 0) or the images between the two planes
    Vec3 images(const panel &q, const Vec3 &x, bool self, int py, int pz, double &s, double h)
    {
        if(h > 0.0 && pz) return images_channel(q, x, self, py, pz, h, s);
        double a;
        Vec3 g, t;
        rankine_panel(q, x, self, s, t);
        if(py)
        {
            rankine_panel(q, Vec3(x(0), -x(1), x(2)), false, a, g);
            s += py*a; t += py*Vec3(g(0), -g(1), g(2));
        }
        if(pz)
        {
            rankine_panel(q, Vec3(x(0), x(1), -x(2)), false, a, g);
            s += pz*a; t += pz*Vec3(g(0), g(1), -g(2));
            if(py)
            {
                rankine_panel(q, Vec3(x(0), -x(1), -x(2)), false, a, g);
                s += py*pz*a; t += py*pz*Vec3(g(0), -g(1), -g(2));
            }
        }
        if(h > 0.0)
        {
            const double zb = -2.0*h - x(2);
            rankine_panel(q, Vec3(x(0), x(1), zb), false, a, g);
            s += a; t += Vec3(g(0), g(1), -g(2));
            if(py)
            {
                rankine_panel(q, Vec3(x(0), -x(1), zb), false, a, g);
                s += py*a; t += py*Vec3(g(0), -g(1), -g(2));
            }
        }
        return t;
    }

    // the source's two rows between z = 0 and the bed (images_channel) at one lateral place, the field at x; point: all of the
    // centroid
    void bed_rows(const panel &q, const Vec3 &x, bool self, bool point, int pz, double h, double &s, Vec3 &t)
    {
        const double dx = x(0) - q.c(0), dy = x(1) - q.c(1), R = std::hypot(dx, dy);
        double a;
        Vec3 g;
        for(int row = 0; row < 2; ++row)
        {
            const double sum = x(2) + q.c(2);
            const int m0 = row == 1 && sum < -h ? -1 : 0;
            const double u = (row == 0 ? x(2) - q.c(2) : sum) - 2.0*m0*h;
            const double w0 = (row == 0 ? 1.0 : (double)pz)*(pz < 0 && m0 != 0 ? -1.0 : 1.0);
            for(int m = -1; m <= 1; ++m)
            {
                const double w = pz < 0 && m != 0 ? -w0 : w0;
                if(point)
                {
                    const double d = u - 2.0*m*h, r2 = R*R + d*d, r = 1.0/std::sqrt(r2), r3 = r/r2;
                    s += w*q.area*r;
                    t -= w*q.area*r3*Vec3(dx, dy, d);
                    continue;
                }
                const double z = x(2) - 2.0*(m0 + m)*h;
                rankine_panel(q, Vec3(x(0), x(1), row == 0 ? z : -z), self && row == 0 && m == 0, a, g);
                if(row == 1) g(2) = -g(2);
                s += w*a; t += w*g;
            }
            double sf, sr, su;
            bed_images(R, u, h, pz < 0, sf, sr, su);
            const double ir = R > 0.0 ? sr/R : 0.0;
            s += w0*q.area*sf;
            t += w0*q.area*Vec3(ir*dx, ir*dy, su);
        }
    }

    // coth z - 1/z
    std::complex<double> coth_regular(const std::complex<double> &z)
    {
        if(std::abs(z) < 0.05)
        {
            const std::complex<double> z2 = z*z;
            return z*(1.0/3.0 - z2*(1.0/45.0 - z2*2.0/945.0));
        }
        return 1.0/std::tanh(z) - 1.0/z;
    }

    // between the walls y = +-W/2: the lateral images at +-y0 + j W, of sign (-1)^j for a field odd in y
    Vec3 images_tank(const panel &q, const Vec3 &x, bool self, int py, int pz, double &s, double h, double W)
    {
        if(py != 1 && py != -1) throw std::runtime_error("panel images: a tank's walls need the symmetry about y = 0");
        s = 0.0;
        Vec3 t = Vec3::Zero();
        const bool alt = py < 0, both = h > 0.0 && pz != 0;
        if(both && pz > 0 && alt) throw std::runtime_error("panel images: a double-body flow odd in y between tank walls");
        const double dx = x(0) - q.c(0);
        for(int my = 1; my >= -1; my -= 2)
        {
            const double ym = my*x(1);
            const int j0 = (int)std::lround((ym - q.c(1))/W);
            const double u = ym - q.c(1) - j0*W, wy = my > 0 ? 1.0 : (double)py;
            auto sign = [&](int j) {return alt && j % 2 ? -wy : wy;};
            double sm = 0.0;
            Vec3 tm = Vec3::Zero(), g;
            if(!both)
            {
                // the panel, and its image about z = 0 (deep water) or about the bed (pz 0): each a row along y
                const int nz = pz != 0 || h > 0.0 ? 2 : 1;
                for(int iz = 0; iz < nz; ++iz)
                {
                    const double z = iz == 0 ? x(2) : (pz != 0 ? -x(2) : -2.0*h - x(2)), fz = iz == 0 ? 1.0 : -1.0;
                    const double wz = iz == 0 || pz == 0 ? 1.0 : (double)pz;
                    double a;
                    for(int j = j0 - 1; j <= j0 + 1; ++j)
                    {
                        rankine_panel(q, Vec3(x(0), ym - j*W, z), self && my > 0 && iz == 0 && j == 0, a, g);
                        const double w = wz*sign(j);
                        sm += w*a; tm += w*Vec3(g(0), g(1), fz*g(2));
                    }
                    const double dz = z - q.c(2), R = std::hypot(dx, dz);
                    double sf, sr, su;
                    bed_images(R, u, 0.5*W, alt, sf, sr, su);
                    const double w = wz*sign(j0)*q.area, ir = R > 0.0 ? sr/R : 0.0;
                    sm += w*sf; tm += w*Vec3(ir*dx, su, fz*ir*dz);
                }
            }
            else
            {
                const double Rc = (pz > 0 ? 7.0 : 14.0)*h;          // exp(-22)
                const int nj = std::fabs(dx) < Rc ? (int)std::ceil(std::sqrt(Rc*Rc - dx*dx)/W + 0.5) : 0;
                for(int j = j0 - nj; j <= j0 + nj; ++j)
                {
                    const double dy = ym - q.c(1) - j*W, R2 = dx*dx + dy*dy;
                    if(R2 > Rc*Rc) continue;
                    double a = 0.0;
                    g.setZero();
                    bed_rows(q, Vec3(x(0), ym - j*W, x(2)), self && my > 0 && j == 0, R2 > std::max(16.0*q.size*q.size, 2.25*h*h), pz, h, a, g);
                    // less its line source, summed over all j below (that of j0 only its part without the pole)
                    if(pz > 0 && j != j0) g += 2.0*q.area/(h*R2)*Vec3(dx, dy, 0.0);
                    sm += sign(j)*a; tm += sign(j)*g;
                }
                if(pz > 0)
                {
                    const double k = M_PI/W;
                    const std::complex<double> c = k*coth_regular(k*std::complex<double>(dx, u));
                    // (beyond Rc no rows: the line source of j0 is the whole of its own)
                    const double R2 = dx*dx + u*u;
                    double cx = c.real(), cy = -c.imag();
                    if(R2 > Rc*Rc) {cx += dx/R2; cy += u/R2;}
                    tm -= 2.0*q.area/h*Vec3(cx, cy, 0.0);
                }
            }
            s += sm;
            t += Vec3(tm(0), my*tm(1), tm(2));
        }
        return t;
    }
}

Vec3 panel_images(const panel &q, const Vec3 &x, bool self, int py, int pz, double &s, double h, double tank)
{
    if(tank > 0.0) return images_tank(q, x, self, py, pz, s, h, tank);
    return images(q, x, self, py, pz, s, h);
}
}
