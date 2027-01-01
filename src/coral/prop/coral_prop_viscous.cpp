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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: what a real fluid changes in the thrust and the torque of a propeller (coral_prop_flow.h), for performance: a vortex where the
// flow leaves the nose of a section, the friction by the boundary layers of the strips, and the wake that becomes narrower.
//
// The flow around a thin leading edge has the speed ua/sqrt(x) at the way x from it, normal to it; its suction is pi rho ua^2 per length of the
// edge. Near a nose of the radius rho it is the flow around a parabola at the angle a = ua sqrt(2/rho)/Un (Un: speed of the water towards the edge).
// A laminar layer there separates from a = 1.1556 on (M. J. Werle and R. T. Davis 1972; K. Stewartson, F. T. Smith and K. Kaups 1982). Up to
// it the nose holds its suction. What is beyond it is lost, and the vortex above the blade gives the same force normal to the blade instead
// (the suction analogy, E. C. Polhamus, NASA TN D-3767, 1966). Nothing in this is taken from propellers.

#include"coral/prop/coral_prop_flow.h"
#include<algorithm>
#include<cmath>

namespace coral
{

propeller::nose propeller::leading_edge(int j, int k, Vec3 *force, Vec3 *moment) const
{
    nose a;
    if(force) force->setZero();
    if(moment) moment->setZero();
    if(under(j, k, 0) || under(j, k, 1)) return a;
    const int nc = set_.nc, ns = set_.ns, c = std::min(k, (int)bem_.phi().cols() - 1);
    const Vec3 L0 = blade_.at(nc, j), L1 = blade_.at(nc, j + 1), X = 0.5*(L0 + L1), chord = 0.5*(blade_.at(0, j) + blade_.at(0, j + 1)) - X, e = chord.normalized(), le = L1 - L0;
    const double C = chord.norm(), len = le.norm(), cs = le.cross(e).norm()/len;           // cs: cosine of the sweep
    if(!(cs > 0.0)) return a;
    // the potential of the back is higher than that of the face by 4 ua sqrt(way), on a flat plate by c U alpha (t + sin t) at the angle t from the nose on
    auto strength = [&](int q)
    {
        const int u = (nc + q)*ns + j, l = (nc - 1 - q)*ns + j;
        const double t = M_PI*(q + 0.5)/nc;
        return (bem_.phi()(u, c) - bem_.phi()(l, c) + vin_[k][u].dot(bem_.panel()[u].c - bem_.panel()[l].c))/(std::sqrt(C)*(t + std::sin(t)));
    };
    const double ua = (9.0*strength(0) - strength(1))/8.0/std::sqrt(cs);                     // at the nose itself, its error goes with t^2; normal to the edge
    // in the plane of the strip: to the back, and ahead normal to the edge
    Vec3 up = e.cross(le).normalized();
    if(up.dot(bem_.panel()[(size_t)(nc + nc/2)*ns + j].n) < 0.0) up = -up;
    Vec3 ahead = le.cross(up).normalized();
    if(ahead.dot(e) > 0.0) ahead = -ahead;
    const double r = std::hypot(X(1), X(2)), t = 0.02, half = 0.5*(geo_.offset(r, t) - geo_.offset(r, -t))/t, rho = 2.0*half*half/geo_.section(r).chord;
    const double Un = std::fabs(0.5*(vin_[k][(size_t)nc*ns + j] + vin_[k][(size_t)(nc - 1)*ns + j]).dot(ahead)), S = M_PI*set_.rho*ua*ua*len;
    a.load = std::fabs(ua)*std::sqrt(2.0/std::max(rho, 1e-12*C))/std::max(Un, 1e-9*n_*geo_.D);
    a.held = set_.edge > 0.0 && a.load > set_.edge ? S*set_.edge*set_.edge/(a.load*a.load) : S;
    a.lost = S - a.held;
    const Vec3 f = a.lost*((ua > 0.0 ? 1.0 : -1.0)*up - ahead);
    if(force) *force = f;
    if(moment) *moment = X.cross(f);
    return a;
}

VecX propeller::far_speed() const
{
    VecX u(set_.ns);
    for(int j = 0; j < set_.ns; ++j)
    {
        // the work of the blades on the water that passes the strip, n Z circulation per mass, is in its speed far behind: u (V + u/2), without the swirl.
        // With half of u at the blades, the momentum of this wake is the thrust
        const double V = 0.5*(va_strip_[j] + va_strip_[j + 1]);
        u(j) = std::sqrt(std::max(0.25*V*V, V*V + 2.0*n_*geo_.blades*bem_.jump()(j, 0))) - V;
    }
    return u;
}

double propeller::wake_radius(int j, double a) const
{
    const prop_wake w = wake(60);
    const double q = std::min(a*60.0/(2.0*M_PI), w.near.ni - 1e-9);
    const int i = (int)q;
    auto r = [&](int i) {return std::hypot(w.near.at(i, j)(1), w.near.at(i, j)(2));};
    return ((1.0 - (q - i))*r(i) + (q - i)*r(i + 1))/r(0);
}

void propeller::layer_friction()
{
    const int nc = set_.nc, ns = set_.ns;
    for(int j = 0; j < ns; ++j)
    {
        // what the layers of both sides take out of the water in the end, by H. B. Squire and A. D. Young 1937, from 0.97 of the chord on
        const Vec3 V = 0.5*(vin_[0][(size_t)(nc/2)*ns + j] + vin_[0][(size_t)(nc + nc/2)*ns + j]), w = V.normalized();
        const double W = V.norm();
        double D = 0.0, way = 0.0, area = 0.0;
        bool found = true;
        for(int side = 0; side < 2 && found; ++side)
        {
            const prop_layer l = layer(j, 0, side, set_.trip);
            found = l.U > 0.0;
            if(found) D += W*W*l.theta*std::pow(l.U/W, 0.5*(l.H + 5.0));
        }
        if(!found) continue;                                    // no stagnation point near the nose: the line of ITTC stays
        const Vec3 &p = bem_.panel()[(size_t)nc*ns + j].c;
        const double r = std::hypot(p(1), p(2)), c = geo_.section(r).chord;
        if(set_.roughness > 0.0 && c > 10.0*set_.roughness) D = std::max(D, W*W*c*(1.0 + 2.0*geo_.thickness(r)/c)*std::pow(1.89 + 1.62*std::log10(c/set_.roughness), -2.5));
        for(int i = 0; i < 2*nc; ++i)
        {
            const Vec3 &v = bem_.velocity(i*ns + j, 0);
            const double S = bem_.panel()[(size_t)i*ns + j].S;
            way += 0.5*v.norm()*v.dot(w)*S;
            area += 0.5*S;
        }
        if(way > 0.0) cf_[j] = D*area/c/way;
    }
}

}
