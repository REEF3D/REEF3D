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

// REEF3D::CORAL: stick and slip of the armour (and the other helical layers) of a cable or umbilical in bending. In its
// own file for the same reason as coral_mooring_friction.cpp.
//
// Bent a little, the wires of a helical layer stick to the layers below and above: the section stays plane and stiff,
// EI_stick. Bent more, the friction no longer holds them; they slide along their helix, first at the neutral axis, and
// the friction moment tends to a limit M_f, which grows with the tension (the wires press on the core) and the pressure
// of the sheath: M_f = M_slip + M_slip_T max(T, 0). On top acts the bending of the wires themselves with EI:
//
//     M = EI c + m(c, history),   |m| <= M_f
//
// The transition of a layer is known in closed form (the wire force grows with the angle from the neutral axis by
// friction, up to where a plane section would need less): with s = c / c_cr, cos V = 1/s and c_cr = pi/4 M_f / K the
// curvature of the first slip, K = EI_stick - EI,
//
//     m / M_f = pi/4 s (s <= 1),   int_0^V v sin v dv + int_V^pi/2 (V + s (sin v - sin V)) sin v dv (s > 1)
//
// Three springs with friction sliders in parallel take its place (stiffness w_j K, slip at the curvature s_j c_cr;
// within 1.6 % of M_f), which gives the loops of bending back and forth (Masing) and their damping, up to 4 M_f times
// the plastic curvature per cycle. The curvature and the moments are vectors across the line (bending in both planes,
// one friction limit), carried along with its tangent; the cable starts without friction moment in its static shape.

#include"coral/mooring/coral_mooring.h"
#include<cmath>

namespace coral
{

namespace
{
    // least squares fit of the closed form over s = 0 .. 12 with sum w = 1 and pi/4 sum w s = 1
    constexpr double wj[3] = {0.7684, 0.1945, 0.0371};
    constexpr double sj[3] = {1.0727, 1.6313, (4.0/M_PI - 0.7684*1.0727 - 0.1945*1.6313)/0.0371};
}

// the friction moment at a node: the vector m that works against the turn of the directions ta -> tb of the line before
// and after it over the length len (towards the centre of curvature); its state ac_ stays, upd: the sliders follow
Vec3 mooring_system::armour_moment(int i, const Vec3 &ta, const Vec3 &tb, double len, double K, double Mf, bool upd) const
{
    armour_t &A = *ac_;
    const Vec3 c = (tb - ta)/len;
    const double c_cr = 0.25*M_PI*Mf/K;
    if(upd)
    {
        const Vec3 t = (ta + tb).normalized();
        Vec3 &t0 = A.t[i];
        if(t0.isZero())
            for(std::vector<Vec3> &q : A.cp) q[i] = c;                  // the start: no friction moment
        else
        {
            // with the smallest rotation that turns the last tangent into this one
            const Vec3 w = t0.cross(t);
            const double f = 1.0/(1.0 + std::max(t0.dot(t), -0.5));
            for(std::vector<Vec3> &q : A.cp)
            {
                const Vec3 wq = w.cross(q[i]);
                q[i] += wq + f*w.cross(wq);
            }
        }
        t0 = t;
    }
    Vec3 m = Vec3::Zero();
    for(int j=0; j<3; ++j)
    {
        Vec3 e = c - A.cp[j][i];
        const double en = e.norm(), lim = sj[j]*c_cr;
        if(en > lim)
        {
            e *= lim/en;
            if(upd) A.cp[j][i] = c - e;
        }
        m += (wj[j]*K)*e;
    }
    if(upd) A.m[i] = m;
    return m;
}

// the friction moments of line L into its bending forces B and the moments on the clamping bodies
void mooring_system::armour_forces(const line_t &L, const state &s, bool upd) const
{
    const mooring_props &p = L.p;
    const int N = L.N, o = L.off;
    const double K = p.EI_stick - p.EI;
    std::vector<Vec3> &B = L.B;
    Vec3 a = s.r[o+1] - s.r[o];
    double la = a.norm();
    if(!(la > 0.0))
        return;
    a /= la;
    double Ta = la > L.l ? p.elastic(la/L.l - 1.0) : 0.0;
    auto force = [&](const Vec3 &t, const Vec3 &m, double l) {return Vec3((m - m.dot(t)*t)/l);};
    auto clamp = [&](int e, const Vec3 &t, double l, double T)
    {
        // t: from the clamped end into the line
        const int i0 = e==0 ? 0 : N, i1 = e==0 ? 1 : N-1;
        const Vec3 &d = L.cd[e];
        const Vec3 m = armour_moment(o + i0, d, t, 0.5*L.l, K, p.M_slip + p.M_slip_T*T, upd), f = force(t, m, l);
        B[i1] -= f;
        B[i0] += f;
        L.Mb[e] += d.cross(m);
    };
    if(L.clamp[0])
        clamp(0, a, la, Ta);
    for(int i=1; i<N; ++i)
    {
        Vec3 b = s.r[o+i+1] - s.r[o+i];
        const double lb = b.norm();
        if(!(lb > 0.0))
            return;
        b /= lb;
        const double Tb = lb > L.l ? p.elastic(lb/L.l - 1.0) : 0.0;
        const Vec3 m = armour_moment(o + i, a, b, L.l, K, p.M_slip + 0.5*p.M_slip_T*(Ta + Tb), upd);
        const Vec3 fa = force(a, m, la), fb = force(b, m, lb);
        B[i-1] -= fa;
        B[i] += fa + fb;
        B[i+1] -= fb;
        a = b;
        la = lb;
        Ta = Tb;
    }
    if(L.clamp[1])
        clamp(1, -a, la, Ta);
}

// the friction moment in a joint of two sections (both with it: the smaller limit, the stiffnesses of the half segments
// in series) between the directions t0 (out of A) and t1 (into B)
Vec3 mooring_system::armour_joint(const bend_joint &J, const Vec3 &t0, const Vec3 &t1, double l0, double l1, bool upd) const
{
    const line_t &A = lines_[J.k[0]], &B = lines_[J.k[1]];
    const mooring_props &p = A.p, &q = B.p;
    if(!ac_ || !(p.EI_stick > p.EI) || !(q.EI_stick > q.EI))
        return Vec3::Zero();
    const double len = 0.5*(A.l + B.l), K = len/(0.5*A.l/(p.EI_stick - p.EI) + 0.5*B.l/(q.EI_stick - q.EI));
    const double T = 0.5*((l0 > A.l ? p.elastic(l0/A.l - 1.0) : 0.0) + (l1 > B.l ? q.elastic(l1/B.l - 1.0) : 0.0));
    return armour_moment(A.off + (J.e[0]==0 ? 0 : A.N), t0, t1, len, K, std::min(p.M_slip + p.M_slip_T*T, q.M_slip + q.M_slip_T*T), upd);
}

void mooring_system::armour_resize(armour_t &A, size_t n) const
{
    A.t.resize(n, Vec3::Zero());
    A.m.resize(n, Vec3::Zero());
    for(std::vector<Vec3> &q : A.cp) q.resize(n, Vec3::Zero());
}

std::vector<Vec3> mooring_system::line_friction_moment(int k) const
{
    const line_t &L = lines_[k];
    std::vector<Vec3> m(L.N + 1, Vec3::Zero());
    if(!(L.p.EI_stick > L.p.EI) || ar_.m.size() < (size_t)(L.off + L.N + 1))
        return m;
    for(int i=0; i<=L.N; ++i)
        m[i] = ar_.m[L.off + i];
    // a joint keeps its moment at the end node of its first line
    for(const bend_joint &J : joints_)
        if(J.k[1]==k)
        {
            const line_t &A = lines_[J.k[0]];
            m[J.e[1]==0 ? 0 : L.N] = ar_.m[A.off + (J.e[0]==0 ? 0 : A.N)];
        }
    return m;
}

}
