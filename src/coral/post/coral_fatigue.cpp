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
// REEF3D::CORAL: cycle counting and fatigue, see coral_fatigue.h.

#include"coral/post/coral_fatigue.h"
#include<cmath>
#include<limits>
#include<stdexcept>

namespace coral
{

std::vector<load_cycle> rainflow(const std::vector<double> &x)
{
    std::vector<load_cycle> c;
    std::vector<double> s;          // the turning points not counted yet
    auto put = [&](double a, double b, double n) {if(a != b) c.push_back({std::fabs(b - a), 0.5*(a + b), n});};
    auto reversal = [&](double v)
    {
        s.push_back(v);
        while(s.size() >= 3)
        {
            const size_t n = s.size();
            const double X = std::fabs(s[n-1] - s[n-2]), Y = std::fabs(s[n-2] - s[n-3]);
            if(X < Y) break;
            if(n == 3)
            {
                // Y holds the start of the history: a half cycle
                put(s[0], s[1], 0.5);
                s.erase(s.begin());
            }
            else
            {
                put(s[n-3], s[n-2], 1.0);
                s.erase(s.end() - 3, s.end() - 1);
            }
        }
    };
    bool any = false;
    double last = 0.0;
    int dir = 0;
    for(double v : x)
    {
        if(!any) {reversal(v); last = v; any = true; continue;}
        if(v == last) continue;
        const int d = v > last ? 1 : -1;
        if(dir != 0 && d != dir) reversal(last);
        dir = d;
        last = v;
    }
    if(dir != 0) reversal(last);
    for(size_t i=1; i<s.size(); ++i) put(s[i-1], s[i], 0.5);
    return c;
}

double sn_curve::cycles(double range) const
{
    const double r = range/ref;
    if(!(r > 0.0)) return std::numeric_limits<double>::infinity();
    const double N = a*std::pow(r, -m);
    if(N_knee > 0.0 && m2 > 0.0 && N > N_knee)
        return N_knee*std::pow(r/std::pow(a/N_knee, 1.0/m), -m2);
    return N;
}

sn_curve sn_curve::named(const std::string &n, double size)
{
    if(!(size > 0.0)) throw std::runtime_error("fatigue curve " + n + ": its size (diameter in m, polyester: breaking load) is required");
    sn_curve c;
    const double A = 0.25*M_PI*size*size;
    if(n == "stud") {c.a = 1.2e11; c.m = 3.0; c.ref = 2.0*A*1.0e6;}
    else if(n == "studless") {c.a = 6.0e10; c.m = 3.0; c.ref = 2.0*A*1.0e6;}
    else if(n == "six_strand") {c.a = 3.4e14; c.m = 4.0; c.ref = 0.6*A*1.0e6;}
    else if(n == "spiral") {c.a = 1.7e17; c.m = 4.8; c.ref = 0.8*A*1.0e6;}
    else if(n == "polyester") {c.a = 0.259; c.m = 13.46; c.ref = size;}
    else throw std::runtime_error("unknown fatigue curve '" + n + "' (stud, studless, six_strand, spiral, polyester, or a <a> m <m>)");
    return c;
}

double fatigue_damage(const std::vector<load_cycle> &c, const sn_curve &s)
{
    double D = 0.0;
    for(const load_cycle &q : c) D += q.count/s.cycles(q.range);
    return D;
}

double equivalent_range(const std::vector<load_cycle> &c, double m, double n_eq)
{
    double s = 0.0;
    for(const load_cycle &q : c) s += q.count*std::pow(q.range, m);
    return n_eq > 0.0 ? std::pow(s/n_eq, 1.0/m) : 0.0;
}

}
