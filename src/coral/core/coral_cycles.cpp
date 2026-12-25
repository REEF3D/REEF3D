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
// REEF3D::CORAL: fatigue curves, see coral_cycles.h.

#include"coral/core/coral_cycles.h"
#include<limits>
#include<stdexcept>

namespace coral
{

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

}
