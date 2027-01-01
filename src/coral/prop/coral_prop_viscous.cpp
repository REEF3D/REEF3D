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
#include"coral/core/coral_parallel.h"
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

Vec3 propeller::turned(int i, const Vec3 &v, double way) const
{
    if(i >= (int)turn_.size()) return v;
    const int row = i/set_.ns;
    const Vec3 &s = axis_[(size_t)(row < set_.nc ? set_.nc - 1 - row : row - set_.nc)*set_.ns + i%set_.ns];
    const double a = -way*turn_[i], c = std::cos(a);
    return c*v + std::sin(a)*s.cross(v) + (1.0 - c)*s.dot(v)*s;
}

void propeller::turn_inflow(std::vector<Vec3> &V, MatX &flux, int col) const
{
    for(int i = 0; i < (int)turn_.size(); ++i)
    {
        const Vec3 v = turned(i, V[i], 1.0);
        flux(i, col) += (v - V[i]).dot(bem_.panel()[i].a);
        V[i] = v;
    }
}

void propeller::set_axes()
{
    // the blade lies on cylinders: from the leading to the trailing edge of a wide one the span turns by 60 degrees and more. So at every station of the chord its own
    const int nc = set_.nc, ns = set_.ns;
    axis_.resize((size_t)nc*ns);
    for(int k = 0; k < nc; ++k) for(int j = 0; j < ns; ++j)
    {
        auto line = [&](int i, int m) {return Vec3(0.5*(blade_.at(nc + i, m) + blade_.at(nc - i, m)));};         // between back and face
        const Vec3 a = line(k, j), b = line(k, j + 1), c = line(k + 1, j), d = line(k + 1, j + 1), e = (c + d - a - b).normalized(), w = b + d - a - c, s = (w - e*e.dot(w)).normalized();
        const size_t back = (size_t)(nc + k)*ns + j, face = (size_t)(nc - 1 - k)*ns + j;
        axis_[(size_t)k*ns + j] = s.cross(e).dot(bem_.panel()[back].n - bem_.panel()[face].n) < 0.0 ? Vec3(-s) : s;                     // turns the chord towards the back
    }
}

// Between wide blades the flow is curved: a section in two dimensions with the same lift would carry it at another place of the chord, and its layers would be others. It gets a
// camber of a parabola more, such that its circulation has the same moment about the trailing edge as that of the strip
void propeller::make_sections()
{
    const int nc = set_.nc, ns = set_.ns;
    set_axes();
    sections_.assign(ns, std::nullopt);
    section_angle_.assign(ns, 1.0e9);
    bend_.assign(ns, 0.0);
    lost_.assign(ns, 0.0);
    turn_.assign((size_t)2*nc*ns, 0.0);
    parallel_for(ns, [&](int j)
    {
        const Vec3 X = 0.5*(blade_.at(nc, j) + blade_.at(nc, j + 1)), C = 0.5*(blade_.at(0, j) + blade_.at(0, j + 1)) - X;
        const Vec3 &p = bem_.panel()[(size_t)nc*ns + j].c;
        const double r = std::hypot(p(1), p(2)), c = geo_.section(r).chord, W = 0.5*(vin_[0][(size_t)(nc/2)*ns + j] + vin_[0][(size_t)(nc + nc/2)*ns + j]).norm();
        const double cl = 2.0*bem_.jump()(j, 0)/(W*c);
        double moment = 0.0, from = 0.0;
        for(int i = 0; i < nc; ++i)
        {
            const int u = (nc + i)*ns + j, l = (nc - 1 - i)*ns + j;
            const double to = i == nc - 1 ? 1.0 : (0.5*(blade_.at(nc + i + 1, j) + blade_.at(nc + i + 1, j + 1)) - X).dot(C)/C.squaredNorm();
            moment += (to - from)*(bem_.phi()(u, 0) - bem_.phi()(l, 0) + vin_[0][u].dot(bem_.panel()[u].c - bem_.panel()[l].c))/(W*c);
            from = to;
        }
        // the layers do not follow the edge that the potential flow needs ('sharp'): the thickness goes on there as before it, but is not
        // zero before the end, and what is left at the end is taken off along the chord
        auto thick = [&](double q) {const double t = std::acos(1.0 - 2.0*q); return (geo_.offset(r, t) - geo_.offset(r, -t))/c;};
        const double q1 = geo_.sharp - 0.02, q0 = q1 - 0.05, h1 = q0 > 0.5 ? thick(q1) : 0.0, h0 = q0 > 0.5 ? thick(q0) : 0.0;
        try
        {
            auto make = [&](double bend)
            {
                std::vector<double> px, py, x, y;
                for(int i = 0; i <= 120; ++i)
                {
                    const double t = M_PI*(1.0 - i/60.0), q = 0.5*(1.0 - std::cos(t));
                    double y = geo_.offset(r, t)/c;
                    if(q0 > 0.5 && q > q1)
                        y = 0.5*(y + geo_.offset(r, -t)/c) + (t > 0.0 ? 0.5 : -0.5)*std::max(h1*(1.0 - q)/(1.0 - q1), h1 + (h1 - h0)*(q - q1)/(q1 - q0));
                    px.push_back(q);
                    py.push_back(y + 4.0*bend*q*(1.0 - q));
                }
                section_nodes(px, py, 120, x, y);
                sections_[j].emplace(x, y);
                return sections_[j]->potential_moment(sections_[j]->potential_angle(cl)) - moment;
            };
            double b0 = 0.0, f0 = make(0.0), b1 = -0.01, f1 = make(b1);
            for(int k = 0; k < 6 && std::fabs(f1) > 1.0e-6 && f1 != f0; ++k)
            {
                const double b = std::min(0.1, std::max(-0.1, b1 - f1*(b1 - b0)/(f1 - f0)));
                b0 = b1;
                f0 = f1;
                f1 = make(b1 = b);
            }
            bend_[j] = b1;
        }
        catch(const std::exception&) {sections_[j].reset();}
    });
}

// Every strip as a section in two dimensions that has the same lift with its layers. The lift that it would have without them at that angle is what is lost. It is taken
// from the blade by a change of the camber, which grows towards the trailing edge as the layers do, in size such that a thin section loses just as much. (Not by the line in the
// middle between the displacement thicknesses of both sides: with a thick edge much of it lies in the last panel, which does not feel it)
double propeller::lift_loss(std::vector<double> &turn)
{
    const int nc = set_.nc, ns = set_.ns;
    const std::vector<double> before = lost_;
    turn.assign((size_t)2*nc*ns, 0.0);
    std::vector<char> found(ns, 0);
    parallel_for(ns, [&](int j)
    {
        if(set_.lift_given != 0.0)
        {
            found[j] = 1;
            lost_[j] = set_.lift_given;
            for(int i = 0; i < 2*nc; ++i) turn[(size_t)i*ns + j] = set_.lift_given;
            return;
        }
        const Vec3 &p = bem_.panel()[(size_t)nc*ns + j].c;
        const double r = std::hypot(p(1), p(2)), c = geo_.section(r).chord, W = 0.5*(vin_[0][(size_t)(nc/2)*ns + j] + vin_[0][(size_t)(nc + nc/2)*ns + j]).norm();
        const double cl = 2.0*bem_.jump()(j, 0)/(W*c), wire = set_.trip < 0.0 ? 1.0 : std::max(0.05, set_.trip);  // nearer to the nose no layer is turbulent
        if(!sections_[j]) return;
        try
        {
            prop_section_flow &s = *sections_[j];
            double a = section_angle_[j] < 1.0e8 ? section_angle_[j] : s.potential_angle(cl), b = 0.0, fb = 0.0;
            section_flow o;
            for(int k = 0; k < 10; ++k)
            {
                o = s.solve(a, W*c/set_.nu, 9.0, wire, wire);
                if(!o.found) break;
                const double f = o.cl - cl;
                if(std::fabs(f) < (k < 5 ? 1.0e-5 : 5.0e-4)) {found[j] = 1; break;}      // 5e-4: 0.005 degrees
                double slope = k ? (f - fb)/(a - b) : 5.6;
                if(!(slope > 2.0) || slope > 12.0) slope = 5.6;
                b = a;
                fb = f;
                a -= std::min(0.05, std::max(-0.05, f/slope));
            }
            if(!found[j])
            {
                // once more with the next circulation, then no more
                if(section_angle_[j] > 1.0e8) sections_[j].reset();
                else {section_angle_[j] = 1.0e9; s.forget();}
                return;
            }
            section_angle_[j] = a;
            const double slope = (s.potential(a + 0.01) - s.potential(a - 0.01))/0.02;
            lost_[j] = (o.cl_potential - cl)/slope;
            // x^3 along the chord: nothing at the nose
            const Vec3 X = 0.5*(blade_.at(nc, j) + blade_.at(nc, j + 1)), C = 0.5*(blade_.at(0, j) + blade_.at(0, j + 1)) - X;
            std::vector<double> m(nc);
            double all = 0.0, t0 = 0.0, x0 = 0.0;
            for(int i = 0; i < nc; ++i)
            {
                const double x1 = i == nc - 1 ? 1.0 : std::min(1.0, std::max(0.0, (0.5*(blade_.at(nc + i + 1, j) + blade_.at(nc + i + 1, j + 1)) - X).dot(C)/C.squaredNorm())), t1 = std::acos(1.0 - 2.0*x1);
                m[i] = std::pow(0.5*(x0 + x1), 3.0);
                all += m[i]*(t1 - std::sin(t1) - t0 + std::sin(t0))/M_PI;       // the angle that this camber is worth on a thin section
                t0 = t1;
                x0 = x1;
            }
            for(int i = 0; i < nc; ++i) turn[(size_t)(nc + i)*ns + j] = turn[(size_t)(nc - 1 - i)*ns + j] = lost_[j]/all*m[i];
        }
        catch(const std::exception&) {found[j] = 0;}
    });
    without_ = 0;
    for(int j = 0; j < ns; ++j)
    {
        if(found[j]) continue;
        ++without_;
        for(int k = 1; k < ns; ++k)
        {
            const int q = j - k >= 0 && found[j - k] ? j - k : j + k < ns && found[j + k] ? j + k : -1;
            if(q < 0) continue;
            lost_[j] = lost_[q];
            for(int i = 0; i < 2*nc; ++i) turn[(size_t)i*ns + j] = turn[(size_t)i*ns + q];
            break;
        }
    }
    double most = 0.0;
    for(int j = 0; j < ns; ++j) most = std::max(most, std::fabs(lost_[j] - before[j]));
    return most;
}

}
