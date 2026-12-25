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

// REEF3D::CORAL: cables among the dynamic mooring lines: bending through the points where the sections of one cable
// meet, bend stiffeners at clamped ends, the curvature. In its own file for the same reason as
// coral_mooring_friction.cpp.

#include"coral/mooring/coral_mooring.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

double mooring_system::line_EI(const line_t &L, double s) const
{
    double EI = L.p.EI;
    for(int e=0; e<2; ++e)
    {
        const bend_stiffener &b = L.bs[e];
        const double x = e==0 ? s : L.p.L - s;
        if(!(b.L > 0.0) || x >= b.L)
            continue;
        const double D = b.D0 + (b.D1 - b.D0)*x/b.L, d2 = L.p.d*L.p.d;
        EI += b.E*M_PI/64.0*std::max(0.0, D*D*D*D - d2*d2);
    }
    return EI;
}

// the integral of ds/EI over s0 .. s1 (Gauss, two points on 16 pieces: the tip of a stiffener may lie inside)
double mooring_system::bend_flexibility(const line_t &L, double s0, double s1) const
{
    const int n = 16;
    const double h = (s1 - s0)/n, g = 0.5/std::sqrt(3.0);
    double f = 0.0;
    for(int i=0; i<n; ++i)
    {
        const double sm = s0 + (i + 0.5)*h;
        f += 0.5*h*(1.0/line_EI(L, sm - g*h) + 1.0/line_EI(L, sm + g*h));
    }
    return f;
}

void mooring_system::update_bending(line_t &L)
{
    L.kn.clear();
    if(!(L.p.EI > 0.0) || !(L.bs[0].L > 0.0 || L.bs[1].L > 0.0))
        return;
    // the spring of a node: the flexibility of the half segments at it in series
    L.kn.resize(L.N + 1);
    for(int i=0; i<=L.N; ++i)
        L.kn[i] = 1.0/bend_flexibility(L, std::max(0.0, (i - 0.5)*L.l), std::min(L.p.L, (i + 0.5)*L.l));
}

void mooring_system::update_joints()
{
    for(bend_joint &J : joints_)
    {
        double f = 0.0;
        for(int q=0; q<2; ++q)
        {
            const line_t &L = lines_[J.k[q]];
            f += J.e[q]==0 ? bend_flexibility(L, 0.0, 0.5*L.l) : bend_flexibility(L, L.p.L - 0.5*L.l, L.p.L);
        }
        J.kj = 1.0/f;
    }
}

void mooring_system::set_bend_stiffener(int k, int e, const bend_stiffener &b)
{
    line_t &L = lines_[k];
    if(!L.clamp[e] && !L.joint[e])
        throw std::runtime_error("coral::mooring_system: line " + L.name + ": a bend stiffener needs its end clamped or its bending"
                                 " continuous through the point there");
    if(!(L.p.EI > 0.0))
        throw std::runtime_error("coral::mooring_system: line " + L.name + ": a bend stiffener needs the bending stiffness EI of the cable");
    if(!(b.L > 0.0) || b.L > L.p.L || !(b.E > 0.0) || b.D1 < L.p.d || b.D0 < b.D1)
        throw std::runtime_error("coral::mooring_system: line " + L.name + ": bend stiffener: 0 < length <= that of the line (section), "
                                 "root diameter >= tip diameter >= d, E > 0");
    L.bs[e] = b;
    update_bending(L);
    update_joints();
    L.dt = line_dt(L);
    update_dt();
    cvalid_ = false;
}

void mooring_system::set_bend_joint(int ka, int ea, int kb, int eb)
{
    line_t &A = lines_[ka], &B = lines_[kb];
    if(ka==kb || A.pt[ea] < 0 || A.pt[ea] != B.pt[eb])
        throw std::runtime_error("coral::mooring_system: bending joint: the ends of " + A.name + " and " + B.name + " do not meet in a point");
    if(!(A.p.EI > 0.0) || !(B.p.EI > 0.0))
        throw std::runtime_error("coral::mooring_system: bending joint of " + A.name + " and " + B.name + ": both need EI > 0");
    if(A.joint[ea] || B.joint[eb])
        throw std::runtime_error("coral::mooring_system: bending joint of " + A.name + " and " + B.name + ": an end has one already");
    A.joint[ea] = B.joint[eb] = true;
    joints_.push_back(bend_joint{{ka, kb}, {ea, eb}, 0.0});
    update_joints();
    cvalid_ = false;
}

// the joints' forces -d/dx [kj (1 - cos phi)] on the nodes next to the point (Jn) and, per line, on the point (Jp),
// taken into the lines' bending forces (line_accel)
void mooring_system::joint_forces(const state &s, bool upd) const
{
    for(const bend_joint &J : joints_)
    {
        const line_t &A = lines_[J.k[0]], &B = lines_[J.k[1]];
        const Vec3 &p = s.r[A.off + (J.e[0]==0 ? 0 : A.N)];
        const Vec3 a = p - s.r[A.off + (J.e[0]==0 ? 1 : A.N-1)], b = s.r[B.off + (J.e[1]==0 ? 1 : B.N-1)] - p;
        const double la = a.norm(), lb = b.norm();
        Vec3 fa = Vec3::Zero(), fb = Vec3::Zero();
        if(la > 0.0 && lb > 0.0)
        {
            const Vec3 ta = a/la, tb = b/lb;
            const double c = ta.dot(tb);
            fa = (-bfac_*J.kj/la)*(tb - c*ta);
            fb = (bfac_*J.kj/lb)*(ta - c*tb);
            if(ac_)
            {
                const Vec3 m = armour_joint(J, ta, tb, la, lb, upd);
                fa -= (m - m.dot(ta)*ta)/la;
                fb -= (m - m.dot(tb)*tb)/lb;
            }
        }
        A.Jn[J.e[0]] = fa;
        A.Jp[J.e[0]] = -fa;
        B.Jn[J.e[1]] = fb;
        B.Jp[J.e[1]] = -fb;
    }
}

std::vector<double> mooring_system::line_curvature(int k, std::vector<Vec3> *dir, std::vector<Vec3> *tan) const
{
    const line_t &L = lines_[k];
    std::vector<double> c(L.N + 1, 0.0);
    if(dir) dir->assign(L.N + 1, Vec3::Zero());
    if(tan) tan->assign(L.N + 1, Vec3::Zero());
    // the angle between the directions a and b before and after node i (both from end a to end b of the line)
    auto angle = [&](int i, const Vec3 &a, const Vec3 &b)
    {
        if(dir || tan)
        {
            const Vec3 an = a.normalized(), bn = b.normalized(), t = (an + bn).normalized();
            if(tan) (*tan)[i] = t;
            Vec3 n = bn - an;
            n -= t*t.dot(n);
            const double q = n.norm();
            if(dir && q > 1.0e-14) (*dir)[i] = n/q;
        }
        return std::atan2(a.cross(b).norm(), a.dot(b));
    };
    auto R = [&](int i) -> const Vec3& {return r_[L.off+i];};
    if(tan)
    {
        (*tan)[0] = (R(1) - R(0)).normalized();
        (*tan)[L.N] = (R(L.N) - R(L.N-1)).normalized();
    }
    for(int i=1; i<L.N; ++i)
        c[i] = angle(i, R(i) - R(i-1), R(i+1) - R(i))/L.l;
    if(L.clamp[0] && L.p.EI > 0.0)
        c[0] = angle(0, att_[L.att[0]].d, R(1) - R(0))/(0.5*L.l);
    if(L.clamp[1] && L.p.EI > 0.0)
        c[L.N] = angle(L.N, R(L.N) - R(L.N-1), -att_[L.att[1]].d)/(0.5*L.l);
    for(const bend_joint &J : joints_)
        for(int q=0; q<2; ++q)
            if(J.k[q]==k)
            {
                const line_t &A = lines_[J.k[0]], &B = lines_[J.k[1]];
                const Vec3 &p = r_[A.off + (J.e[0]==0 ? 0 : A.N)];
                const Vec3 g0 = p - r_[A.off + (J.e[0]==0 ? 1 : A.N-1)], g1 = r_[B.off + (J.e[1]==0 ? 1 : B.N-1)] - p;
                const int i = J.e[q]==0 ? 0 : L.N;
                // g0, g1 run out of A and into B: against line k where it starts (as A) or ends (as B) there
                const bool with = (q==0) == (J.e[q]==1);
                const double phi = with ? angle(i, g0, g1) : angle(i, -g1, -g0);
                c[i] = J.kj*std::sin(phi)/line_EI(L, J.e[q]==0 ? 0.0 : L.p.L);
            }
    return c;
}

}
