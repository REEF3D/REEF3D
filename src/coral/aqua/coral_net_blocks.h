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
// REEF3D::CORAL: the derivatives of the nodal forces of a net system as 3x3 blocks between nodes (and entries between
// nodes and scalar coordinates: the level and the sloshing mass of enclosed water), before they go to the generalized
// coordinates of the model. The contributions to the same pair of nodes are added up here; which one a contribution goes to is
// remembered from the last assembly, as they come in the same order every time (but for contacts). Internal to
// aqua/coral_net*.cpp.

#ifndef CORAL_NET_BLOCKS_H_
#define CORAL_NET_BLOCKS_H_

#include"coral/core/coral_rotation.h"      // skew()
#include"coral/core/coral_types.h"
#include<cstdint>
#include<unordered_map>
#include<vector>

namespace coral
{
    class net_blocks
    {
    public:
        struct nn {int i, j; Mat3 B;};           // dF_i/dx_j
        struct nc {int i, c; Vec3 b;};           // dF_i/dq_c
        struct cn {int c, j; Vec3 b;};           // dF_c/dx_j
        struct cc {int c, d; double b;};         // dF_c/dq_d
        std::vector<nn> node;
        std::vector<nc> node_coord;
        std::vector<cn> coord_node;
        std::vector<cc> coord;

        // a new assembly: the pairs stay, their blocks are zero
        void begin()
        {
            for(nn &b : node) b.B.setZero();
            node_coord.clear();
            coord_node.clear();
            coord.clear();
            n_ = 0;
        }
        void add(int i, int j, const Mat3 &B)
        {
            if(n_ < order_.size() && node[order_[n_]].i == i && node[order_[n_]].j == j)
            {
                node[order_[n_++]].B += B;
                return;
            }
            const auto r = place_.try_emplace(((std::int64_t)i << 32) | (std::uint32_t)j, (int)node.size());
            if(r.second) node.push_back({i, j, B});
            else node[r.first->second].B += B;
            if(n_ < order_.size()) order_[n_] = r.first->second;
            else order_.push_back(r.first->second);
            ++n_;
        }
        void add_nc(int i, int c, const Vec3 &b) {node_coord.push_back({i, c, b});}
        void add_cn(int c, int j, const Vec3 &b) {coord_node.push_back({c, j, b});}
        void add_cc(int c, int d, double b) {coord.push_back({c, d, b});}
        // a force F(xj - xi) on i and -F on j with dF/d(xj - xi) = B
        void add_pair(int i, int j, const Mat3 &B) {add(i, j, B); add(i, i, -B); add(j, j, -B); add(j, i, B);}

    private:
        std::vector<int> order_;                 // of the contributions: their places in node
        std::unordered_map<std::int64_t, int> place_;
        size_t n_ = 0;
    };
}

#endif
