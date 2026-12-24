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
// coordinates of the model. Internal to aqua/coral_net*.cpp.

#ifndef CORAL_NET_BLOCKS_H_
#define CORAL_NET_BLOCKS_H_

#include"coral/core/coral_rotation.h"      // skew()
#include"coral/core/coral_types.h"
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

        void add(int i, int j, const Mat3 &B) {node.push_back({i, j, B});}
        void add_nc(int i, int c, const Vec3 &b) {node_coord.push_back({i, c, b});}
        void add_cn(int c, int j, const Vec3 &b) {coord_node.push_back({c, j, b});}
        void add_cc(int c, int d, double b) {coord.push_back({c, d, b});}
        // a force F(xj - xi) on i and -F on j with dF/d(xj - xi) = B
        void add_pair(int i, int j, const Mat3 &B) {add(i, j, B); add(i, i, -B); add(j, j, -B); add(j, i, B);}
    };
}

#endif
