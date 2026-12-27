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
// Crowding (coral_net.h): ropes that are hauled in, the water left in the pen and the fish in it.
//
// The fish are a mass M spread over the water V in the net. As long as their density M/V stays below the one at which they are
// packed (rho_lim) the net does not feel them. Above it they push on the net under water, outwards along its area, with
//   p = K (M/(V rho_lim) - 1)
// It follows the volume with a lag of one second, so that the volume, which depends on all nodes of the net, does not couple them in
// the solution of a step. V: between the net and the free surface (the net that lies above it holds no water).

#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_blocks.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

void net_system::haul_rope(int part, double v, double t0, double t1, double L_min)
{
    if(part_[part].k != kind::rope || !(t1 > t0) || !(L_min > 0.0))
        throw std::runtime_error("rope " + part_[part].name + ": hauling needs an end after its start and a smallest length > 0");
    part_[part].haul.push_back({v, t0, t1});
    part_[part].L_min = L_min;
}

void net_system::haul(double t, double dt)
{
    // the unstretched length for the next step: at its end, taken as long as this one
    for(size_t k=0; k<part_.size(); ++k)
    {
        const part_t &q = part_[k];
        if(q.haul.empty() && q.haul_live == 0.0) continue;
        double d = q.haul_live*dt;
        for(const auto &h : q.haul) d += h.v*std::max(0.0, std::min(t + dt, h.t1) - std::max(t, h.t0));
        if(d == 0.0) continue;
        const double L = rope_length((int)k);
        set_rope_length((int)k, std::max(L - d, std::min(L, q.L_min)));
    }
}

void net_system::set_crowd(int part, double M, double rho_lim, double K)
{
    if(!part_[part].closed) throw std::runtime_error("net " + part_[part].name + ": fish are crowded in a net with a bottom");
    if(!(M > 0.0) || !(rho_lim > 0.0) || K < 0.0) throw std::runtime_error("net " + part_[part].name + ": mass of the fish and their packed density > 0");
    part_[part].fish = M;
    part_[part].packed = rho_lim;
    part_[part].K = K;
}

double net_system::water_volume(int part, const std::vector<Vec3> &x) const
{
    // each panel stands under a column of water up to the free surface at its place: V = - int (eta - z) n_z dA over the wet
    // part of the net (outward normals: a floor counts positive, net that overhangs water above it negative)
    double V = 0.0;
    const bool e = w_.ep.size() == panel_.size();
    auto column = [&](const Vec3 *p, double h)
    {
        // a triangle cut at the height h
        Vec3 q[4];
        int n = 0;
        for(int i=0; i<3; ++i)
        {
            const Vec3 &a = p[i], &b = p[(i+1)%3];
            if(a(2) <= h) q[n++] = a;
            if((a(2) <= h) != (b(2) <= h)) q[n++] = a + (h - a(2))/(b(2) - a(2))*(b - a);
        }
        for(int i=2; i<n; ++i)
        {
            const double az = 0.5*((q[i-1] - q[0]).cross(q[i] - q[0]))(2);
            V -= az*(h - (q[0](2) + q[i-1](2) + q[i](2))/3.0);
        }
    };
    for(int k=part_[part].p0; k<part_[part].p1; ++k)
    {
        const panel_t &q = panel_[k];
        const double h = e ? w_.ep[k] : 0.0;
        const Vec3 a[3] = {x[q.n[0]], x[q.n[1]], x[q.n[2]]};
        column(a, h);
        if(q.np == 4)
        {
            const Vec3 b[3] = {x[q.n[0]], x[q.n[2]], x[q.n[3]]};
            column(b, h);
        }
    }
    return V;
}

double net_system::water_volume(const model &m, int part) const
{
    state(m);
    return water_volume(part, x_);
}

double net_system::crowd_density(const model &m, int part) const
{
    return part_[part].fish/std::max(water_volume(m, part), 1.0e-6);
}

void net_system::crowd_pressure(double dt)
{
    for(size_t k=0; k<part_.size(); ++k)
    {
        part_t &q = part_[k];
        if(q.fish <= 0.0) continue;
        const double r = q.fish/std::max(water_volume((int)k, xc_), 1.0e-3*q.fish/q.packed);
        q.p += (1.0 - std::exp(-dt))*(q.K*std::max(0.0, r/q.packed - 1.0) - q.p);
    }
}

void net_system::crowd_forces(const water_t &w, net_blocks *K) const
{
    for(const part_t &q : part_)
    {
        if(q.fish <= 0.0 || q.p <= 0.0) continue;
        for(int k=q.p0; k<q.p1; ++k)
        {
            const panel_t &p = panel_[k];
            const int n[4] = {p.n[0], p.n[1], p.n[2], p.np==4 ? p.n[3] : p.n[0]};
            const double wq = 1.0/p.np;
            const Vec3 d02 = x_[n[2]] - x_[n[0]], d13 = x_[n[3]] - x_[n[1]];
            double z = 0.0, z0 = 1.0e300, z1 = -1.0e300;
            for(int i=0; i<p.np; ++i)
            {
                const double y = x_[n[i]](2);
                z += wq*y;
                z0 = std::min(z0, y);
                z1 = std::max(z1, y);
            }
            const double f = q.p*wet(w.ep[k], z, std::max(0.5*(z1 - z0), 1.0e-3 + 0.05*std::sqrt(p.A0)));
            if(f <= 0.0) continue;
            for(int i=0; i<p.np; ++i) F_[n[i]] += (0.5*wq*f)*d02.cross(d13);
            if(!K) continue;
            const Mat3 A13 = 0.5*wq*f*skew(d13), A02 = 0.5*wq*f*skew(d02);
            for(int i=0; i<p.np; ++i)
            {
                K->add(n[i], n[0], A13);
                K->add(n[i], n[2], -A13);
                K->add(n[i], n[3], A02);
                K->add(n[i], n[1], -A02);
            }
        }
    }
}

}
