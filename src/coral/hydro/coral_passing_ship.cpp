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

#include"coral/hydro/coral_passing_ship.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

passing_ship_flow::passing_ship_flow(double depth, double g, std::shared_ptr<const wave_kinematics> background)
    : h_(depth), g_(g), bg_(std::move(background))
{
    if(!(h_ > 0.0) || !(g_ > 0.0))
        throw std::runtime_error("coral::passing_ship_flow: the water depth (and gravity) must be > 0");
}

void passing_ship_flow::add_ship(const passing_ship &s)
{
    const double F2 = s.speed*s.speed/(g_*h_);
    if(!(s.speed > 0.0) || F2 >= 0.95*0.95)
        throw std::runtime_error("coral::passing_ship " + s.name + ": the speed must be > 0 and below 0.95 sqrt(g h) = "
                                 + std::to_string(0.95*std::sqrt(g_*h_)) + " m/s (subcritical)");
    if(s.hull.size() < 2 || s.hull.draft >= h_)
        throw std::runtime_error("coral::passing_ship " + s.name + ": the hull needs sections and a draft below the water depth");
    hull H;
    H.s = s;
    H.beta = std::sqrt(1.0 - F2);
    // the centroid of the hull
    double V = 0.0, M = 0.0;
    for(int i=0; i<s.hull.size(); ++i)
    {
        V += s.hull.S[i];
        M += s.hull.S[i]*s.hull.z[i];
    }
    H.zs = M/V;
    // q = -V dS at the edges of the strips
    for(int i=0; i<=s.hull.size(); ++i)
    {
        const double a = i > 0 ? s.hull.S[i-1] : 0.0, b = i < s.hull.size() ? s.hull.S[i] : 0.0;
        if(a != b)
            H.q.push_back({s.hull.x[0] + (i - 0.5)*s.hull.dx, s.speed*(a - b)});
    }
    ships_.push_back(H);
}

void passing_ship_flow::add_wall(const flow_wall &w)
{
    flow_wall q = w;
    q.n(2) = 0.0;
    if(!(q.n.norm() > 0.0))
        throw std::runtime_error("coral::passing_ship_flow: a wall needs a horizontal normal");
    q.n.normalize();
    if(walls_.size() >= 2 || (walls_.size() == 1 && std::fabs(std::fabs(walls_[0].n.dot(q.n)) - 1.0) > 1.0e-9))
        throw std::runtime_error("coral::passing_ship_flow: one wall, or two parallel ones");
    walls_.push_back(q);
}

Vec3 passing_ship_flow::position(int i, double t) const
{
    const passing_ship &s = ships_[i].s;
    return s.p0 + s.speed*(t - s.t0)*Vec3(std::cos(s.heading), std::sin(s.heading), 0.0);
}

void passing_ship_flow::one(const hull &H, const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &us) const
{
    // in the ship's axes (s along the track, r across), the lateral distance shrunk by beta
    const passing_ship &S = H.s;
    const double c = std::cos(S.heading), sn = std::sin(S.heading);
    const Vec3 d = p - S.p0;
    const double xi = c*d(0) + sn*d(1) - S.speed*(t - S.t0), y = -sn*d(0) + c*d(1), Y = H.beta*y;
    const double z = std::min(0.0, std::max(-h_, p(2)));
    constexpr int N = 8;
    const double an = N + 0.5, B = 4.0*h_*h_;
    double ux = 0.0, uy = 0.0, uxx = 0.0, uyx = 0.0;
    for(const source &q : H.q)
    {
        const double X = xi - q.x, A = X*X + Y*Y + 1.0e-6*h_*h_;
        double k3 = 0.0, k5 = 0.0;          // sums of 1/r^3, 1/r^5 over the images
        for(int n=-N; n<=N; ++n)
            for(int m=0; m<2; ++m)
            {
                const double zz = z - (m ? -H.zs : H.zs) - 2.0*n*h_, r2 = A + zz*zz, r = std::sqrt(r2);
                k3 += 1.0/(r2*r);
                k5 += 1.0/(r2*r2*r);
            }
        // |n| > N as an integral over n, both sides and both rows of images
        // (1/b - an/w)/A and (2/b - an (3A + 2 B an^2)/w^3)/(3 A^2), w^2 = A + B an^2, without cancellation
        const double b = std::sqrt(B), w = std::sqrt(A + B*an*an), c0 = an*b/w, c1 = A/(w*w*(1.0 + c0));     // c1 = 1 - c0
        const double f3 = c1/b, f5 = c1*c1*(2.0 + c0)/b;
        k3 += 4.0*f3/A;
        k5 += 4.0*f5/(3.0*A*A);
        const double s = q.q/(4.0*M_PI);
        ux += s*X*k3;
        uy += s*Y*k3;
        uxx += s*(k3 - 3.0*X*X*k5);
        uyx += -3.0*s*X*Y*k5;
    }
    // d/dx carries 1/beta (the sources), d/dy = beta d/dY
    ux /= H.beta;
    uxx /= H.beta;
    us = ux;
    u = Vec3(c*ux - sn*uy, sn*ux + c*uy, 0.0);
    du = -S.speed*Vec3(c*uxx - sn*uyx, sn*uxx + c*uyx, 0.0);
}

void passing_ship_flow::kinematics(const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &p_rho) const
{
    u.setZero();
    du.setZero();
    double pt = 0.0;
    // the mirror image of the point's flow: the ship's image in the wall gives at p the mirrored velocity of the ship at
    // the mirrored point
    auto add = [&](const Vec3 &q, const Mat3 &M)
    {
        for(const hull &H : ships_)
        {
            Vec3 ui, di;
            double us;
            one(H, q, t, ui, di, us);
            u += M*ui;
            du += M*di;
            pt += H.s.speed*us;                 // -d phi/dt
        }
    };
    if(walls_.empty())
        add(p, Mat3::Identity());
    else
    {
        // the point and its mirror image in the first wall; with a second one, parallel at the distance D, both moved by
        // 2 k D (k = -1 of the image: the one in the second wall), |k| <= 3
        const Vec3 &n = walls_[0].n;
        const Mat3 M = Mat3::Identity() - 2.0*n*n.transpose();
        const double D = walls_.size() == 2 ? (walls_[1].p - walls_[0].p).dot(n) : 0.0;
        const int K = walls_.size() == 2 ? 3 : 0;
        for(int k=-K; k<=K; ++k)
        {
            const Vec3 q = p + 2.0*k*D*n;
            add(q, Mat3::Identity());
            add(q - 2.0*(q - walls_[0].p).dot(n)*n, M);
        }
    }
    p_rho = pt - 0.5*u.squaredNorm();
    if(bg_)
    {
        Vec3 ub, db;
        double pb;
        bg_->kinematics(p, t, ub, db, pb);
        u += ub;
        du += db;
        p_rho += g_*bg_->elevation(p(0), p(1), t);
    }
}

double passing_ship_flow::elevation(double x, double y, double t) const
{
    // Bernoulli at the water surface (the rigid lid)
    Vec3 u, du;
    double pr;
    kinematics(Vec3(x, y, 0.0), t, u, du, pr);
    return pr/g_;
}

}
