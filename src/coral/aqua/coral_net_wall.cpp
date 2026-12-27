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

// Fabric that is a wall of the resolved water (net_system::set_wall; NHFLOW, coral/reef3d/coral_cage_wall). The fluid
// solver gives the pressure on it as forces on its nodes over a step; the drag and added mass of the fabric's own model
// and the model of the enclosed water (coral_net_bag.cpp) drop out. For the coupling the force carries a part linear in
// the velocity of the node and a mass:
//     F = f - C (v - v0) - M a ,
// C the Robin matrix of the iteration (v0 the velocities the fluid had; it vanishes when both agree), M the mass of the
// water that the mesh of the fluid does not resolve.

#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_blocks.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

int net_system::set_wall(int part)
{
    if(part < 0 || part >= (int)part_.size() || part_[part].k != kind::cloth)
        throw std::runtime_error("net " + name_ + ": only fabric can be a wall of the resolved water");
    const part_t &p = part_[part];
    for(const bag_t &b : bags_)
        if(b.part == part) throw std::runtime_error("net " + p.name + ": the water inside is resolved by the fluid, no model of it");
    cloth_props q = cprop_[cloth_[p.c0].prop];
    q.Cdn = q.Cdt = q.Ca = 0.0;
    if(q.slack <= 0.0) q.slack = 1.0e-3;
    // slack fabric in still water would keep every motion the water does not see: the dampers of a tenth of the critical value
    // the membranes of X 330 have along their edges
    double A = 0.0;
    for(int k=p.c0; k<p.c1; ++k) A += cloth_[k].A0;
    if(q.eta <= 0.0) q.eta = 0.2*std::sqrt(q.Et*q.mass*2.0*A/std::max(1, p.c1 - p.c0));
    cprop_.push_back(q);
    wall_t w;
    w.part = part;
    std::vector<int> local(node_.size(), -1);
    for(int k=p.c0; k<p.c1; ++k)
    {
        cloth_[k].prop = (int)cprop_.size() - 1;
        std::array<int,3> t;
        for(int i=0; i<3; ++i)
        {
            int &l = local[cloth_[k].n[i]];
            if(l < 0)
            {
                l = (int)w.node.size();
                w.node.push_back(cloth_[k].n[i]);
            }
            t[i] = l;
        }
        w.tri.push_back(t);
    }
    walls_.push_back(w);
    return (int)walls_.size() - 1;
}

void net_system::set_wall_load(int wall, const wall_load &l)
{
    walls_[wall].load = l;
}

void net_system::wall_forces(net_blocks *C, net_blocks *M, bool inertia) const
{
    for(const wall_t &w : walls_)
    {
        const wall_load &l = w.load;
        if(l.f.empty()) continue;
        for(size_t q=0; q<w.node.size(); ++q)
        {
            const int i = w.node[q];
            F_[i] += l.f[q];
            if(!l.C.empty())
            {
                F_[i] -= l.C[q]*(v_[i] - l.v[q]);
                if(C) C->add(i, i, -l.C[q]);
            }
            if(!l.M.empty())
            {
                if(inertia) F_[i] -= l.M[q]*a_[i];
                if(M) M->add(i, i, -l.M[q]);
            }
        }
    }
}

}
