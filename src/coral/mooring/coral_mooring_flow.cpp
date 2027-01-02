/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
// REEF3D::CORAL: a flow inside of a line (a riser, a hose, a water intake), slugs in it.
//
// The contents of the mass m = rho A_i per length flow at the speed U along the pipe, whose points move with v. The momentum of
// the contents between the middles of the two segments at a node, what flows in and what flows out give the force on the node
// (t_1, t_2 the directions of the two segments, l their length):
//   F = m U^2 (t_1 - t_2)                                    the flow is turned: outwards in a bend, like a tension of - m U^2
//     - m U (v_(i+1) - v_(i-1))/2 - m U/2 (dt_1/dt + dt_2/dt) l      the pipe turns: together - 2 m U dv/ds l (Coriolis)
// The Coriolis forces do no work but at the ends. At an end on a body, on the ground or where the flow goes on in another line the
// contents come from rest and go to rest: the end holds m U^2 of the tension itself, and the body feels T - m U^2 (the tension
// that gives the line its shape). At a free end, or a point where no other line takes the flow, they leave along the pipe: a jet
// that pushes back (a cantilever pipe then flutters beyond a critical speed). A steady flow does not change the shape of a hanging
// line without bending stiffness, its tension is m U^2 larger. The pressure inside has no part in this: with T the effective tension
// (that of the wall plus p_o A_o - p_i A_i) it acts on the stretch alone, which is left out.
//
// Slugs: contents of another density that enter with the flow (mooring_props::slug_train) and travel at U; a node carries the mean density
// of its piece of line: weight, inertia, turning force and Coriolis force follow the slugs without jumps. The static start has
// none of them.

#include"coral/mooring/coral_mooring.h"

namespace coral
{

void mooring_system::update_open_ends()
{
    for(line_t &L : lines_)
        for(int e=0; e<2; ++e)
        {
            L.open[e] = false;
            if(L.p.mdot == 0.0 || L.pt[e] < 0) continue;
            bool on = false;
            for(const auto &q : points_[L.pt[e]].ends)
                on = on || (&lines_[q.first] != &L && lines_[q.first].p.mdot != 0.0);
            L.open[e] = !on;
        }
}

void mooring_system::flow_forces(const line_t &L, const state &s, double t) const
{
    const mooring_props &p = L.p;
    const int N = L.N, o = L.off;
    const double U = p.flow_speed(), l = L.l;
    L.Qf.assign(N + 1, Vec3::Zero());
    L.Qm.assign(N + 1, 0.0);
    // the slugs in the piece of line between s1 and s2 from end a
    const bool slugs = slugs_ && p.slug.on();
    auto slug_length = [&](double s1, double s2)
    {
        const double u = std::fabs(U);
        if(U < 0.0) {const double a = p.L - s2; s2 = p.L - s1; s1 = a;}
        return u*(p.slug.entered(t - p.slug.t_in - s1/u) - p.slug.entered(t - p.slug.t_in - s2/u));
    };
    Vec3 t1 = Vec3::Zero(), w1 = Vec3::Zero(), c1 = Vec3::Zero();          // of the segment before the node: direction, v_(j+1) - v_j, its part across
    for(int i=0; i<=N; ++i)
    {
        Vec3 t2 = Vec3::Zero(), w2 = Vec3::Zero(), c2 = Vec3::Zero();
        if(i < N)
        {
            t2 = s.r[o+i+1] - s.r[o+i];
            const double n = t2.norm();
            if(n > 0.0) t2 /= n;
            w2 = s.v[o+i+1] - s.v[o+i];
            c2 = w2 - w2.dot(t2)*t2;
        }
        const double sa = i > 0 ? (i - 0.5)*l : 0.0, sb = i < N ? (i + 0.5)*l : p.L, ll = sb - sa;
        double m = p.contents();
        if(slugs)
        {
            const double dm = (p.slug.rho - p.rho_c)*p.Ai*slug_length(sa, sb);
            L.Qm[i] = dm;
            L.Qf[i] += dm*g_;
            m += dm/ll;
        }
        // free ends: the contents leave along the pipe
        const Vec3 in = i > 0 ? t1 : (L.open[0] && U < 0.0 ? t2 : Vec3(Vec3::Zero()));
        const Vec3 out = i < N ? t2 : (L.open[1] && U > 0.0 ? t1 : Vec3(Vec3::Zero()));
        L.Qf[i] += m*U*U*(in - out) - 0.5*m*U*(w1 + w2 + c1 + c2);
        t1 = t2; w1 = w2; c1 = c2;
    }
}

}
