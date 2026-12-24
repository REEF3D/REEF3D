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
// Fabric of closed cages and lice skirts: constant-strain triangles with large displacements. The Green strain E of the
// triangle in its rest plane (plus beta dE/dt, the damping, inside the constitutive law, so that it never pushes) gives
// the membrane force per length by tension-field theory (wrinkling), from the principal strains e1 >= e2:
//   taut      e2 + nu e1 > 0:  S1 = Et/(1 - nu^2) (e1 + nu e2),  S2 = Et/(1 - nu^2) (e2 + nu e1)
//   wrinkled  e1 > 0 >= e2 + nu e1:  S1 = Et e1,  S2 = 0
//   slack     e1 <= 0:  nothing
// S is continuous and derives from an energy; its derivatives come from central differences of the element force.
// Drag on 1/2 rho A: Cdn |u_n| u_n along the normal, Cdt |u| u_t along the fabric. The pressure of enclosed water is in
// coral_net_bag.cpp.

#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_blocks.h"
#include<algorithm>
#include<cmath>

namespace coral
{

namespace
{
    using Mat2 = Eigen::Matrix2d;
    using Mat32 = Eigen::Matrix<double,3,2>;

    // second Piola-Kirchhoff force per length of the strain E; N1, N2: its principal values
    Mat2 tension_field(const Mat2 &E, double Et, double nu, double *N1=nullptr, double *N2=nullptr)
    {
        const double m = 0.5*(E(0,0) + E(1,1)), d = 0.5*(E(0,0) - E(1,1)), o = 0.5*(E(0,1) + E(1,0));
        const double r = std::sqrt(d*d + o*o), e1 = m + r, e2 = m - r;
        double s1 = 0.0, s2 = 0.0;
        if(e2 + nu*e1 > 0.0)
        {
            s1 = Et/(1.0 - nu*nu)*(e1 + nu*e2);
            s2 = Et/(1.0 - nu*nu)*(e2 + nu*e1);
        }
        else if(e1 > 0.0)
            s1 = Et*e1;
        if(N1) *N1 = s1;
        if(N2) *N2 = s2;
        // back to the axes of the triangle
        const double a = 0.5*(s1 + s2), b = r > 1.0e-300 ? 0.5*(s1 - s2)/r : 0.0;
        Mat2 S;
        S << a + b*d, b*o, b*o, a - b*d;
        return S;
    }

    // forces on the nodes 1 and 2 (columns) of a triangle with the edges D from node 0, their rates Dv
    Mat32 cloth_force(const net_system::cloth_t &c, const cloth_props &p, const Mat32 &D, const Mat32 &Dv)
    {
        const Mat32 F = D*c.Di, Fv = Dv*c.Di;
        Mat2 E = 0.5*(F.transpose()*F - Mat2::Identity());
        if(p.beta > 0.0)
        {
            const Mat2 G = F.transpose()*Fv;
            E += 0.5*p.beta*(G + G.transpose());
        }
        return -c.A0*F*tension_field(E, p.Et, p.nu)*c.Di.transpose();
    }

    Vec3 cloth_drag(const cloth_props &p, double rho, const Vec3 &a, const Vec3 &u)
    {
        const double A = a.norm(), um = u.norm();
        if(A < 1.0e-30 || um < 1.0e-30) return Vec3::Zero();
        const Vec3 n = a/A, un = u.dot(n)*n;
        return 0.5*rho*A*(p.Cdn*un.norm()*un + p.Cdt*um*(u - un));
    }
}

void net_system::cloth_strain(const cloth_t &c, double &N1, double &N2) const
{
    Mat32 D;
    D.col(0) = x_[c.n[1]] - x_[c.n[0]];
    D.col(1) = x_[c.n[2]] - x_[c.n[0]];
    const Mat32 F = D*c.Di;
    tension_field(0.5*(F.transpose()*F - Mat2::Identity()), cprop_[c.prop].Et, cprop_[c.prop].nu, &N1, &N2);
}

void net_system::cloth_forces(const water_t &w, net_blocks *K, net_blocks *C, bool react) const
{
    for(size_t k=0; k<cloth_.size(); ++k)
    {
        const cloth_t &c = cloth_[k];
        const cloth_props &p = cprop_[c.prop];
        const int *n = c.n;
        Mat32 D, Dv;
        D.col(0) = x_[n[1]] - x_[n[0]];
        D.col(1) = x_[n[2]] - x_[n[0]];
        Dv.col(0) = v_[n[1]] - v_[n[0]];
        Dv.col(1) = v_[n[2]] - v_[n[0]];
        const Mat32 H = cloth_force(c, p, D, Dv);
        F_[n[1]] += H.col(0);
        F_[n[2]] += H.col(1);
        F_[n[0]] -= H.col(0) + H.col(1);

        const Vec3 a = 0.5*D.col(0).cross(D.col(1));
        const Vec3 u = w.uc[k] - (v_[n[0]] + v_[n[1]] + v_[n[2]])/3.0;
        const double z = (x_[n[0]](2) + x_[n[1]](2) + x_[n[2]](2))/3.0;
        const double hz = std::max({x_[n[0]](2), x_[n[1]](2), x_[n[2]](2)}) - z;
        const double f = wet(w.ec[k], z, std::max(hz, 1.0e-3 + 0.05*std::sqrt(c.A0)));
        const Vec3 Fd = f*cloth_drag(p, rho_, a, u);
        for(int i=0; i<3; ++i) F_[n[i]] += Fd/3.0;
        if(react) react_[panel_.size() + rope_.size() + k] += Fd;
        if(!K && !C) continue;

        // elastic: central differences in the six components of the edges (and of their rates)
        const double h = 1.0e-6*std::sqrt(c.A0);
        for(int e=0; e<2; ++e)
        {
            Mat3 B1, B2, C1, C2;
            for(int q=0; q<3; ++q)
            {
                if(K)
                {
                    Mat32 Dp = D, Dm = D;
                    Dp(q,e) += h;
                    Dm(q,e) -= h;
                    const Mat32 G = (cloth_force(c, p, Dp, Dv) - cloth_force(c, p, Dm, Dv))/(2.0*h);
                    B1.col(q) = G.col(0);
                    B2.col(q) = G.col(1);
                }
                if(C && p.beta > 0.0)
                {
                    const double hv = h/p.beta;
                    Mat32 Dp = Dv, Dm = Dv;
                    Dp(q,e) += hv;
                    Dm(q,e) -= hv;
                    const Mat32 G = (cloth_force(c, p, D, Dp) - cloth_force(c, p, D, Dm))/(2.0*hv);
                    C1.col(q) = G.col(0);
                    C2.col(q) = G.col(1);
                }
            }
            auto put = [&](net_blocks *S, const Mat3 &A1, const Mat3 &A2)
            {
                // column edge e: dD.col(e) = dx_{e+1} - dx_0
                const int je = n[e+1], j0 = n[0];
                S->add(n[1], je, A1); S->add(n[1], j0, -A1);
                S->add(n[2], je, A2); S->add(n[2], j0, -A2);
                S->add(n[0], je, -(A1 + A2)); S->add(n[0], j0, A1 + A2);
            };
            if(K) put(K, B1, B2);
            if(C && p.beta > 0.0) put(C, C1, C2);
        }
        // drag
        Mat3 Fu, Fa;
        const double hu = 1.0e-5*std::max(u.norm(), 1.0e-3), ha = 1.0e-5*std::max(a.norm(), 1.0e-3*c.A0);
        for(int q=0; q<3; ++q)
        {
            Fu.col(q) = f*(cloth_drag(p, rho_, a, u + hu*Vec3::Unit(q)) - cloth_drag(p, rho_, a, u - hu*Vec3::Unit(q)))/(2.0*hu);
            Fa.col(q) = f*(cloth_drag(p, rho_, a + ha*Vec3::Unit(q), u) - cloth_drag(p, rho_, a - ha*Vec3::Unit(q), u))/(2.0*ha);
        }
        // a = 1/2 d1 x d2: da = 1/2 (-[d2] dd1 + [d1] dd2)
        const Mat3 A1 = -0.5*Fa*skew(D.col(1)), A2 = 0.5*Fa*skew(D.col(0));
        for(int i=0; i<3; ++i)
        {
            if(K)
            {
                K->add(n[i], n[1], A1/3.0);
                K->add(n[i], n[2], A2/3.0);
                K->add(n[i], n[0], -(A1 + A2)/3.0);
            }
            if(C) for(int j=0; j<3; ++j) C->add(n[i], n[j], -Fu/9.0);
        }
    }
}

}
