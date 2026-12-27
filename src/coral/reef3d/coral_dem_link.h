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
// REEF3D::CORAL's lines on the stones of REEF3D::DEM in the resolved water (rocks <name> fluid in coral.txt, E 10 1 and dem.txt):
// the stones near the lines to CORAL before its steps of a fluid step, the forces of the lines back to the DEM after them. All ranks
// have the same model and get the same stones.
//
// Order in a fluid step from t to t + dt: the DEM moves the stones to t + dt (with the loads of the lines of the last step), the
// flow is solved with them in it, CORAL goes from t to t + dt: the stones move with the velocity they had in that time.

#ifndef CORAL_DEM_LINK_H_
#define CORAL_DEM_LINK_H_

#include<iosfwd>
#include<memory>
#include<vector>

class lexer;
class ghostcell;
class dem;

namespace coral
{
    class coral_case;
    class fluid_rocks;
}

class coral_dem_link
{
public:
    // nullptr: no rocks <name> fluid in the case; throws when the fluid has no DEM
    static std::unique_ptr<coral_dem_link> create(lexer*, ghostcell*, dem*, coral::coral_case&, std::ostream &log);
    // before the model is set up (the lines start on the stones)
    void ini();
    // before a step of CORAL: the stones, once per fluid step
    void before();
    // at the end of the fluid step
    void after();
    // checkpoints: the loads that the DEM has not taken yet
    void ckpt_state(std::vector<double>&) const;
    bool restart(const std::vector<double>&, size_t &k);

private:
    coral_dem_link() = default;
    lexer *p_ = nullptr;
    ghostcell *pgc_ = nullptr;
    dem *dem_ = nullptr;
    coral::coral_case *c_ = nullptr;
    coral::fluid_rocks *r_ = nullptr;
    double t0_ = -1.0e300;                  // the start of the fluid step the stones are from
    void send(const std::vector<double>&);
    std::vector<double> load_;              // id, F, T, c, cr of every stone
};

#endif
