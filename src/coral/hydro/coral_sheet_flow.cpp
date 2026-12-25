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
#include"coral/hydro/coral_sheet_flow.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<stdexcept>

namespace coral
{

MatX sheet_flow(const std::vector<std::vector<Eigen::Vector2d>> &corners, double depth, bool strip)
{
    using Vec2 = Eigen::Vector2d;
    const int n = (int)corners.size();
    MatX S(n, n);
    VecX A(n), x1(n), x2(n);
    std::vector<Vec2> c(n, Vec2::Zero());
    std::vector<std::vector<Vec2>> P(corners);
    for(int i=0; i<n; ++i)
    {
        auto &p = P[i];
        double a = 0.0;
        x1(i) = std::numeric_limits<double>::max();
        x2(i) = -x1(i);
        Vec2 s = Vec2::Zero();
        for(size_t k=0; k<p.size(); ++k)
        {
            const Vec2 &u = p[k], &v = p[(k+1)%p.size()];
            const double q = (u - p[0]).x()*(v - p[0]).y() - (u - p[0]).y()*(v - p[0]).x();
            a += 0.5*q;
            s += q/6.0*(u + v - 2.0*p[0]);
            x1(i) = std::min(x1(i), u.x());
            x2(i) = std::max(x2(i), u.x());
        }
        if(strip)
        {
            A(i) = x2(i) - x1(i);
            c[i] = Vec2(0.5*(x1(i) + x2(i)), 0.0);
        }
        else
        {
            c[i] = p[0] + s/a;
            if(a < 0.0)
                std::reverse(p.begin(), p.end());
            A(i) = std::fabs(a);
        }
        if(!(A(i) > 0.0))
            throw std::runtime_error("coral::sheet_flow: facet " + std::to_string(i+1) + " has no area on the water surface");
    }
    // images of the bed: sum of 2 (-1)^m K(2 m h), the last term halved (alternating series)
    const int nimg = depth > 0.0 ? 24 : 0;
    for(int j=0; j<n; ++j)
        for(int i=0; i<n; ++i)
        {
            double w = 0.0;
            if(strip)
            {
                w = -(1.0/(c[i].x() - x2(j)) - 1.0/(c[i].x() - x1(j)))/M_PI;
                for(int m=1; m<=nimg; ++m)
                {
                    // the integral of (Z^2 - x^2)/(Z^2 + x^2)^2 is x/(Z^2 + x^2)
                    const double Z = 2.0*m*depth, a = x1(j) - c[i].x(), b = x2(j) - c[i].x();
                    w += (m%2 ? -2.0 : 2.0)*(m==nimg ? 0.5 : 1.0)*(b/(Z*Z + b*b) - a/(Z*Z + a*a))/M_PI;
                }
            }
            else
            {
                const auto &p = P[j];
                double s = 0.0;
                for(size_t k=0; k<p.size(); ++k)
                {
                    const Vec2 u = p[k] - c[i], v = p[(k+1)%p.size()] - c[i], e = (v - u).normalized();
                    const double d = u.x()*e.y() - u.y()*e.x();         // distance of the point inside of the side
                    const double s1 = u.dot(e), s2 = v.dot(e);
                    if(std::fabs(d) > 1.0e-9*(v - u).norm())
                        s += (s2/v.norm() - s1/u.norm())/d;
                    else if(s1*s2 > 0.0)        // on the line of the side, outside of it: the limit d -> 0
                        s += 0.5*d*(s1 > 0.0 ? 1.0/(s1*s1) - 1.0/(s2*s2) : 1.0/(s2*s2) - 1.0/(s1*s1));
                }
                w = s/(2.0*M_PI);
                const double r2 = (c[i] - c[j]).squaredNorm();
                for(int m=1; m<=nimg; ++m)
                {
                    const double Z = 2.0*m*depth, q = Z*Z + r2;
                    w += (m%2 ? -2.0 : 2.0)*(m==nimg ? 0.5 : 1.0)*A(j)*(2.0*Z*Z - r2)/(2.0*M_PI*q*q*std::sqrt(q));
                }
            }
            S(i, j) = w;
        }
    // symmetric for equal areas; in general S = G A with G symmetric in the continuum: symmetrised
    MatX G = S*A.cwiseInverse().asDiagonal();
    G = 0.5*(G + G.transpose()).eval();
    return G*A.asDiagonal();
}

}
