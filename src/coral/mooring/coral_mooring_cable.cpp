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
    if(!L.clamp[e])
        throw std::runtime_error("coral::mooring_system: line " + L.name + ": a bend stiffener needs its end clamped");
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
void mooring_system::joint_forces(const state &s) const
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
        }
        A.Jn[J.e[0]] = fa;
        A.Jp[J.e[0]] = -fa;
        B.Jn[J.e[1]] = fb;
        B.Jp[J.e[1]] = -fb;
    }
}

std::vector<double> mooring_system::line_curvature(int k) const
{
    const line_t &L = lines_[k];
    std::vector<double> c(L.N + 1, 0.0);
    auto angle = [](const Vec3 &a, const Vec3 &b) {return std::atan2(a.cross(b).norm(), a.dot(b));};
    auto R = [&](int i) -> const Vec3& {return r_[L.off+i];};
    for(int i=1; i<L.N; ++i)
        c[i] = angle(R(i) - R(i-1), R(i+1) - R(i))/L.l;
    for(int e=0; e<2; ++e)
        if(L.clamp[e] && L.p.EI > 0.0)
            c[e==0 ? 0 : L.N] = angle(att_[L.att[e]].d, e==0 ? Vec3(R(1) - R(0)) : Vec3(R(L.N-1) - R(L.N)))/(0.5*L.l);
    for(const bend_joint &J : joints_)
        for(int q=0; q<2; ++q)
            if(J.k[q]==k)
            {
                const line_t &A = lines_[J.k[0]], &B = lines_[J.k[1]];
                const Vec3 &p = r_[A.off + (J.e[0]==0 ? 0 : A.N)];
                const double phi = angle(p - r_[A.off + (J.e[0]==0 ? 1 : A.N-1)], r_[B.off + (J.e[1]==0 ? 1 : B.N-1)] - p);
                c[J.e[q]==0 ? 0 : L.N] = J.kj*std::sin(phi)/line_EI(L, J.e[q]==0 ? 0.0 : L.p.L);
            }
    return c;
}

}
