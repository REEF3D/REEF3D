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
// The water in a closed cage (without a fluid grid; in REEF3D::NHFLOW the water inside and outside is resolved).
//
// Pressure: on every triangle of the bag the head inside, h - z below the inner level h, minus the head outside: the
// free surface, or with linear waves the dynamic pressure of the waves below the still water level.
// Level: a generalized coordinate, held at V(x, h) = V_w by a stiff equation (V: the volume of the deformed bag below the
// level, cut exactly from the triangles; V_w: the water inside, which changes by pumping and leakage). A bag squeezed by
// the current so raises its level, and its water carries the load.
// Inertia: the water moves with the bag. Each node takes rho A (r . n) n n^T (r from the middle of the waterplane), the
// pressure of water accelerated as a body, scaled so that the bag as a whole carries its water in every direction.
// Sloshing: of the horizontal part the first mode moves as a mass on springs to the nodes,
//   m1/m = 2 R tanh(k H)/(H e (e^2 - 1)),  w1^2 = g k tanh(k H),  k = e/R,  e = 1.8412 (upright cylinder of the
// waterplane area and the volume of the bag).

#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_blocks.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<map>
#include<stdexcept>

namespace coral
{

void net_system::set_bag(int part, double head, double filling)
{
    if(part < 0 || part >= (int)part_.size() || part_[part].k != kind::cloth || !part_[part].closed)
        throw std::runtime_error("net " + name_ + ": enclosed water needs a closed cloth (with a floor)");
    if(!(filling > 0.0)) throw std::runtime_error("net " + name_ + ": the filling of a bag must be > 0");
    bag_t b;
    b.part = part;
    b.head0 = head;
    b.filling = filling;
    bags_.push_back(b);
}

void net_system::set_bag_flow(double Q, double t0, double t1, double leak)
{
    if(bags_.empty()) throw std::runtime_error("net " + name_ + ": pumping into a bag that is not there");
    bags_.back().Q = Q;
    bags_.back().t0 = t0;
    bags_.back().t1 = t1;
    bags_.back().leak = leak;
}

namespace
{
    // volume below the plane z = h under a triangle (divergence theorem about a point o on the plane), its wet area
    // projected on the plane
    void cut_volume(const Vec3 &a, const Vec3 &b, const Vec3 &c, double h, const Vec3 &o, double &V, double &Az)
    {
        const Vec3 p[3] = {a, b, c};
        Vec3 q[4];
        int n = 0;
        for(int i=0; i<3; ++i)
        {
            const Vec3 &s = p[i], &e = p[(i+1)%3];
            const bool ws = s(2) <= h, we = e(2) <= h;
            if(ws) q[n++] = s;
            if(ws != we) q[n++] = s + (h - s(2))/(e(2) - s(2))*(e - s);
        }
        for(int i=1; i+1<n; ++i)
        {
            const Vec3 A = 0.5*(q[i] - q[0]).cross(q[i+1] - q[0]);
            V += A.dot((q[0] + q[i] + q[i+1])/3.0 - o)/3.0;
            Az -= A(2);
        }
    }

    // max(d, 0) averaged over a height of +-w about it, and its derivative
    double head_mean(double d, double w, double &dd)
    {
        if(d <= -w) {dd = 0.0; return 0.0;}
        if(d >= w) {dd = 1.0; return d;}
        dd = 0.5*(d + w)/w;
        return 0.25*(d + w)*(d + w)/w;
    }
}

// volume of the bag below the level; Aw: the area of its waterplane
double net_system::bag_volume(int part, const std::vector<Vec3> &x, double level, double *Aw) const
{
    const part_t &p = part_[part];
    Vec3 o = Vec3::Zero();
    for(int i : p.top) o += x[i]/(double)p.top.size();
    o(2) = level;
    double V = 0.0, A = 0.0;
    for(int k=p.c0; k<p.c1; ++k) cut_volume(x[cloth_[k].n[0]], x[cloth_[k].n[1]], x[cloth_[k].n[2]], level, o, V, A);
    if(Aw) *Aw = A;
    return V;
}

void net_system::bag_init(model &m)
{
    for(bag_t &b : bags_)
    {
        const part_t &p = part_[b.part];
        b.z0 = b.head0;
        double zt = 1.0e300;
        for(int i : p.top) zt = std::min(zt, x_[i](2));
        if(b.z0 > zt) throw std::runtime_error("net " + p.name + ": the water level inside lies above the rim of the bag");
        const double V = bag_volume(b.part, x_, b.z0, &b.Aw);
        if(!(V > 0.0) || !(b.Aw > 0.0)) throw std::runtime_error("net " + p.name + ": the bag holds no water below its level (panels turned inwards?)");
        b.Vw = b.V0 = b.filling*V;
        // the equation of the level: rho g (V - V_w) on a mass so small that it follows within hundredths of a second
        const double om = 60.0;
        b.kh = rho_*g_;
        b.mh = b.kh*b.Aw/(om*om);
        b.ch = 2.0*om*b.mh;
        b.c = m.add_coordinates(1, name_ + "_level");
        // inertia of the water on the nodes
        Vec3 o = Vec3::Zero();
        for(int i : p.top) o += x_[i]/(double)p.top.size();
        o(2) = b.z0;
        b.rim = p.top;
        std::sort(b.rim.begin(), b.rim.end(), [&](int i, int j)
            {return std::atan2(x_[i](1) - o(1), x_[i](0) - o(0)) < std::atan2(x_[j](1) - o(1), x_[j](0) - o(0));});
        std::map<int, Mat3> M;
        for(int k=p.c0; k<p.c1; ++k)
        {
            const cloth_t &c = cloth_[k];
            const Vec3 mid = (x_[c.n[0]] + x_[c.n[1]] + x_[c.n[2]])/3.0;
            if(mid(2) > b.z0) continue;
            const Vec3 a = 0.5*(x_[c.n[1]] - x_[c.n[0]]).cross(x_[c.n[2]] - x_[c.n[0]]);
            const double A = a.norm();
            const Vec3 n = a/A;
            const Mat3 q = rho_*A*std::max(0.0, (mid - o).dot(n))*n*n.transpose()/3.0;
            for(int i : c.n)
            {
                auto it = M.find(i);
                if(it == M.end()) M[i] = q; else it->second += q;
            }
        }
        Mat3 S = Mat3::Zero();
        for(const auto &q : M) S += q.second;
        Vec3 f;
        for(int d=0; d<3; ++d) f(d) = S(d,d) > 0.0 ? std::sqrt(rho_*b.Vw/S(d,d)) : 1.0;
        const double R = std::sqrt(b.Aw/M_PI), H = b.Vw/b.Aw, e = 1.8412, kk = e/R;
        double r1 = 0.0;
        if(bag_slosh_)
        {
            r1 = std::min(0.9, 2.0*R*std::tanh(kk*H)/(H*e*(e*e - 1.0)));
            b.ws = std::sqrt(g_*kk*std::tanh(kk*H));
            b.ms = r1*rho_*b.Vw;
            b.s = m.add_coordinates(2, name_ + "_sloshing");
        }
        double ws = 0.0;
        for(auto &q : M)
        {
            const Vec3 fh(f(0)*std::sqrt(1.0 - r1), f(1)*std::sqrt(1.0 - r1), f(2));
            b.n.push_back(q.first);
            b.w.push_back(q.second(0,0) + q.second(1,1));
            ws += b.w.back();
            b.M.push_back(fh.asDiagonal()*q.second*fh.asDiagonal());
        }
        for(double &w : b.w) w /= ws;
    }
}

double net_system::bag_level(const model &m) const
{
    return bags_.empty() ? 0.0 : bags_[0].z0 + m.cq(bags_[0].c);
}

void net_system::bag_forces(const water_t &w, const model &m, net_blocks *K, net_blocks *C, net_blocks *M) const
{
    for(const bag_t &b : bags_)
    {
        const part_t &p = part_[b.part];
        const double h = b.z0 + m.cq(b.c);
        const double fw = b.Vw/b.V0;             // the inertia of the water that is left
        if(!(M && !K && !C))
        {
            for(int k=p.c0; k<p.c1; ++k)
            {
                const cloth_t &c = cloth_[k];
                const Vec3 &x0 = x_[c.n[0]], &x1 = x_[c.n[1]], &x2 = x_[c.n[2]];
                const Vec3 d1 = x1 - x0, d2 = x2 - x0, a = 0.5*d1.cross(d2);
                const double z = (x0(2) + x1(2) + x2(2))/3.0;
                const double hz = std::max(0.5*(std::max({x0(2), x1(2), x2(2)}) - std::min({x0(2), x1(2), x2(2)})), 1.0e-4);
                double di, dout;
                const double pr = rho_*g_*(head_mean(h - z, hz, di) - head_mean(w.pc[k] - z, hz, dout));
                for(int i : c.n) F_[i] += pr*a/3.0;
                if(!K) continue;
                const Mat3 A1 = -0.5*pr*skew(d2)/3.0, A2 = 0.5*pr*skew(d1)/3.0;
                Mat3 Z = Mat3::Zero();
                Z.col(2) = rho_*g_*(dout - di)*a/9.0;
                for(int i : c.n)
                {
                    K->add(i, c.n[1], A1 + Z);
                    K->add(i, c.n[2], A2 + Z);
                    K->add(i, c.n[0], Z - A1 - A2);
                    K->add_nc(i, b.c, rho_*g_*di*a/3.0);
                }
                // the volume of the bag grows by the displacement along the normal of the wet fabric
                for(int j : c.n) K->add_cn(b.c, j, -b.kh*di*a/3.0);
            }
            double Aw = 0.0;
            const double V = bag_volume(b.part, x_, h, &Aw);
            fcoord_[b.c] -= b.kh*(V - b.Vw) + b.ch*m.cv(b.c);
            if(K) K->add_cc(b.c, b.c, -b.kh*Aw);
            if(C) C->add_cc(b.c, b.c, -b.ch);
            if(b.s >= 0)
            {
                // 0.5 % damping of the sloshing
                const double ks = fw*b.ms*b.ws*b.ws, cs = 2.0*0.005*fw*b.ms*b.ws;
                for(size_t q=0; q<b.n.size(); ++q)
                {
                    const int i = b.n[q];
                    for(int d=0; d<2; ++d)
                    {
                        const double f = b.w[q]*(ks*(m.cq(b.s + d) - (x_[i](d) - node_[i].x0(d))) + cs*(m.cv(b.s + d) - v_[i](d)));
                        F_[i](d) += f;
                        fcoord_[b.s + d] -= f;
                        const Vec3 e = Vec3::Unit(d);
                        for(int s=0; s<2; ++s)
                        {
                            net_blocks *S = s==0 ? K : C;
                            if(!S) continue;
                            const double g = b.w[q]*(s==0 ? ks : cs);
                            S->add(i, i, -g*e*e.transpose());
                            S->add_nc(i, b.s + d, g*e);
                            S->add_cn(b.s + d, i, g*e);
                            S->add_cc(b.s + d, b.s + d, -g);
                        }
                    }
                }
            }
        }
        for(size_t q=0; q<b.n.size(); ++q)
        {
            F_[b.n[q]] -= fw*b.M[q]*a_[b.n[q]];
            if(M) M->add(b.n[q], b.n[q], -fw*b.M[q]);
        }
        fcoord_[b.c] -= b.mh*m.ca(b.c);
        if(M) M->add_cc(b.c, b.c, -b.mh);
        if(b.s >= 0)
            for(int d=0; d<2; ++d)
            {
                fcoord_[b.s + d] -= fw*b.ms*m.ca(b.s + d);
                if(M) M->add_cc(b.s + d, b.s + d, -fw*b.ms);
            }
    }
}

}
