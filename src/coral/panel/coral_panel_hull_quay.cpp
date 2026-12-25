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

#include"coral/panel/coral_panel_hull_quay.h"
#include"coral/panel/coral_panel_green.h"
#include<Eigen/LU>
#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<string>

namespace coral
{

quay_weights hull_beside_quay(const panel_mesh &mesh, double h, double yq, const std::vector<double> &x, double dx)
{
    std::vector<panel> p;
    double side = 0.0, low = 0.0;
    for(const panel &q : mesh.p)
    {
        if(q.lid) continue;
        p.push_back(q);
        for(int k=0; k<q.nv; ++k)
        {
            side = std::max(side, (yq < 0.0 ? -1.0 : 1.0)*q.v[k](1));
            low = std::min(low, q.v[k](2));
        }
    }
    const int n = (int)p.size();
    if(n < 10)
        throw std::runtime_error("quay: the hull has no mesh");
    if(!(h > 0.0) || !(-low < h))
        throw std::runtime_error("quay: the water depth is not below the keel");
    if(!(side < std::fabs(yq)))
        throw std::runtime_error("quay: the quay is " + std::to_string(std::fabs(yq)) + " m from the centre line, inside of the ship");

    // a unit source on a panel: -1/(4 pi) int dS/r. The images in the surface and the bed (z = +-z + 2 m h) as they are up to
    // the horizontal distance 2.5 h, there |m| <= M; farther away their sum, the flow of a source in two dimensions,
    // A/(2 pi h) ln(r/(4 h (M + 1/2))). The image in the quay: the point mirrored
    constexpr int M = 12;
    const double c4 = -0.25/M_PI, far = 4.0*h*(M + 0.5);
    // the last row and column: no net source (the flow vanishes far away), its multiplier a small leak
    MatX G = MatX::Zero(n, n+1), D = MatX::Zero(n+1, n+1);      // the potential of panel j at i, its derivative along n_i
#pragma omp parallel for schedule(dynamic, 8)
    for(int i=0; i<n; ++i)
        for(int j=0; j<n; ++j)
        {
            double phi = 0.0;
            Vec3 g = Vec3::Zero();
            for(int im=0; im<2; ++im)
            {
                const double sy = im == 0 ? 1.0 : -1.0;
                const Vec3 P(p[i].c(0), im == 0 ? p[i].c(1) : 2.0*yq - p[i].c(1), p[i].c(2));
                const double rx = P(0) - p[j].c(0), ry = P(1) - p[j].c(1), r2 = rx*rx + ry*ry;
                if(r2 > 6.25*h*h)
                {
                    const double q = p[j].area/(2.0*M_PI*h);
                    phi += q*0.5*std::log(r2/(far*far));
                    g += Vec3(q*rx/r2, sy*q*ry/r2, 0.0);
                    continue;
                }
                for(int m=-M; m<=M; ++m)
                    for(int iz=0; iz<2; ++iz)
                    {
                        const double sz = iz == 0 ? 1.0 : -1.0;
                        double S;
                        Vec3 gS;
                        rankine_panel(p[j], Vec3(P(0), P(1), sz*P(2) - 2.0*m*h), i == j && im == 0 && m == 0 && iz == 0, S, gS);
                        phi += c4*S;
                        g += c4*Vec3(gS(0), sy*gS(1), sz*gS(2));
                    }
            }
            G(i,j) = phi;
            D(i,j) = g.dot(p[i].n);
        }

    MatX N = MatX::Zero(n+1, 3);
    for(int i=0; i<n; ++i)
    {
        N(i,0) = p[i].n(0);
        N(i,1) = p[i].n(1);
        N(i,2) = p[i].c(0)*p[i].n(1) - p[i].c(1)*p[i].n(0);
    }
    for(int i=0; i<n; ++i)
    {
        D(i,n) = 1.0;
        D(n,i) = p[i].area;
    }
    const MatX F = G*D.partialPivLu().solve(N);
    quay_weights w;
    const int ns = (int)x.size();
    for(int k=0; k<3; ++k)
    {
        w.u[k].assign(ns, 0.0);
        w.v[k].assign(ns, 0.0);
        for(int i=0; i<n; ++i)
            w.A[k] -= F(i,k)*N(i,k)*p[i].area;
        if(!std::isfinite(w.A[k]) || !(w.A[k] > 0.0))
            throw std::runtime_error("quay: the panels of the hull are degenerate");
    }
    for(int i=0; i<n; ++i)
    {
        // the panel over the strips it covers
        double a = p[i].v[0](0), b = a;
        for(int k=1; k<p[i].nv; ++k)
        {
            a = std::min(a, p[i].v[k](0));
            b = std::max(b, p[i].v[k](0));
        }
        const double x0 = x.front() - 0.5*dx;
        const int s0 = std::clamp((int)std::floor((a - x0)/dx), 0, ns-1), s1 = std::clamp((int)std::floor((b - x0)/dx), 0, ns-1);
        for(int s=s0; s<=s1; ++s)
        {
            const double lo = s == s0 ? a : x0 + s*dx, up = s == s1 ? b : x0 + (s + 1)*dx, share = s0 == s1 ? 1.0 : (up - lo)/(b - a);
            for(int k=0; k<3; ++k)
            {
                w.u[k][s] -= share*F(i,k)*p[i].n(0)*p[i].area;
                w.v[k][s] -= share*F(i,k)*p[i].n(1)*(1.0 - p[i].c(1)/yq)*p[i].area;
            }
        }
    }
    return w;
}

}
