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
// REEF3D::CORAL: wakes between the panels of nets without a fluid grid: the current at a panel is reduced by every panel
// it has passed upstream, r = prod (1 - 0.46 cd) (Loland 1991), of its own net and of the other nets of the model that
// share the shield. The panels upstream are found along the direction of the current through the middle of the panel, on
// the deformed nets, at the end of each step. The orbital motion of waves is not reduced, but waves raise the mean drag, and with
// it the share of the current that the nets hold back (net_system::block_current in coral_net_shield.cpp). Behind the end
// of a net its wake fades as exp(-s/L), s from that end on: L = 4 times the width of the net across the current, or recovery if
// that is > 0. Inside a pen it stays.

#ifndef CORAL_NET_SHIELD_H_
#define CORAL_NET_SHIELD_H_

#include"coral/core/coral_types.h"
#include<functional>
#include<vector>

namespace coral
{
    class net_system;

    class net_shield
    {
    public:
        explicit net_shield(double recovery=0.0) : recovery_(recovery) {}
        void add(net_system*);
        void remove(net_system*);
        // the wake factors of the panels of s at the converged positions of all nets
        void update(net_system &s, double t) const;

    private:
        std::vector<net_system*> nets_;
        double recovery_;
    };

    // the share of the current that is left in a pen: the wake factor of the panels of its wall that the current meets from
    // outside, weighted with their frontal area. current: at the height z
    double pen_factor(const net_system&, int part, const std::function<Vec3(double z)> &current);
}

#endif
