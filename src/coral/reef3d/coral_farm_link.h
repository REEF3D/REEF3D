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
// REEF3D::CORAL inside REEF3D: the nets, ropes, fabric and fish of coral.txt in the water of CFD and NHFLOW.
// The mean force of each fluid step on the water, at points on the panels at most a cell apart, goes to the momentum of
// the next step (momentum_sink). In FNPF, and with fluid_coupling ... no_net_reaction, the water does not feel the nets:
// the panels then stand in each other's wake factors (coral/aqua/coral_net_shield.h) as in the standalone CORAL.
// The schools of fish of REEF3D (their forces X 340, their oxygen C 30) inside the nets named by the keyword fish of
// coral.txt move and deform with them, and a fish with a brain (X 193) sees all nets (fish_cage).
// The same on all ranks, as the model.

#ifndef CORAL_FARM_LINK_H_
#define CORAL_FARM_LINK_H_

#include<memory>
#include<ostream>
#include<vector>

class lexer;
class momentum_sink;
class coral_cages;

namespace coral
{
    class coral_case;
}

class coral_farm_link
{
public:
    // nullptr where coral.txt has nothing that acts on the water of this solver
    static std::unique_ptr<coral_farm_link> create(lexer*, coral::coral_case&, std::ostream &log);
    ~coral_farm_link();

    // after the CORAL steps of a fluid step
    void after_step();
    // the nets have been set to the state of a checkpoint
    void restarted();

    void ckpt_state(std::vector<double>&) const;
    bool restart(const std::vector<double>&, size_t &k);

private:
    explicit coral_farm_link(coral::coral_case&);
    coral::coral_case &c_;
    std::unique_ptr<momentum_sink> sink_;
    std::vector<double> x_, f_;
    std::unique_ptr<coral_cages> cages_;
    bool act_ = false;          // the water feels the nets
};

#endif
