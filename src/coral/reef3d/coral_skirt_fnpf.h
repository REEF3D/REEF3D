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
// REEF3D::CORAL inside REEF3D::FNPF: the reaction of the losses at the skirts (coral.txt skirt_loss ... reaction) on the water, a pressure
// on the free surface in a band beside each long side of the body (fdm_fnpf::lidp, dFi/dt = ... - p/rho), from the state at the
// start of the fluid step. Each band gives its whole force to the cells of the water it covers. Any number of
// ranks; not with the mesh refinement (G 1), the ice (A 380) or the device (N 60: the run stays on the CPU).

#ifndef CORAL_SKIRT_FNPF_H_
#define CORAL_SKIRT_FNPF_H_

#include"increment.h"
#include"coral/hydro/coral_skirt_loss.h"
#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;

namespace coral
{
    class coral_case;
}

class coral_skirt_fnpf : public increment
{
public:
    // the skirt_loss lines of the case with a reaction; none: any() is false
    coral_skirt_fnpf(lexer*, fdm_fnpf*, coral::coral_case&);
    bool any() const {return !loads_.empty();}
    void step(lexer*, ghostcell*, double t);

private:
    coral::coral_case &case_;
    std::vector<const coral::skirt_loss*> loads_;
    std::vector<double> lid_, zero_;                // pressure per column [Pa]
};

#endif
