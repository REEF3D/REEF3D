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
// REEF3D::CORAL inside REEF3D: the net pens of coral.txt for the fish models of REEF3D (fish_cage.h).
// A point of a school (X 340, C 30) that lies inside a net named by the keyword fish, in its start configuration, is
// carried by the affine map that fits the present positions of the net's nodes best (least squares): it moves, turns,
// tilts and is squeezed with the pen. A fish with a brain (X 193) sees the panels of all nets.

#ifndef CORAL_CAGES_H_
#define CORAL_CAGES_H_

#include"coral/core/coral_types.h"
#include"fish_cage.h"
#include<vector>

namespace coral
{
    class coral_case;
    class net_system;
}

class coral_cages : public fish_cage
{
public:
    explicit coral_cages(coral::coral_case&);
    // the nets as they are now
    void update();

    bool carry(double *x) const override;
    long moves() const override {return moves_;}
    double see(const double *x, const double *e, double D) const override;

private:
    struct pen
    {
        const coral::net_system *s = nullptr;
        std::vector<int> n;                                     // its nodes
        std::vector<std::array<coral::Vec3,3>> tri;             // the start configuration, closed by a lid
        std::vector<coral::Vec3> x0;
        coral::Vec3 c0, c;
        coral::Mat3 G, A;
    };
    coral::coral_case &c_;
    std::vector<pen> pens_;
    long moves_ = 0;
};

#endif
