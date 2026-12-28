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
// REEF3D::CORAL inside REEF3D::FNPF: shells on the free surface (fluid_sheet of coral.txt; floating mats, floating solar,
// very large floating structures), coupled two ways and strongly (coral/hydro/coral_sheet_fluid.h).
//
// The pressure of the shells goes into the dynamic free-surface condition, dFi/dt = ... - p/rho (fdm_fnpf::lidp, the slot
// of the wind and the ice), linear over the step; the free surface under them moves with the kinematic condition as
// anywhere else, and the shells follow it. A fluid step is repeated from its start (the surface and the potential of t^n
// are kept) with new pressures until the shells and the water are at the same height at its end.
//
// Facets and cells are matched by the area they share on the plane: the pressure of a cell is the sum of p A_shared over
// its area, the height under a facet the mean of its cells with the same weights, so that both sides see the same work. At
// the edges such a mean holds also water beside the shells: its difference to their draft at the start is kept.
// The match follows the shells when they drift. The facets have to be about 1.5 to 2 cells wide: when a facet lies over the
// halves of two cells of its own size, pressures of alternating sign cancel in the cells, the water does not see that motion
// of the shell and the passes cannot converge (a warning at the start and when it happens; passes that make no progress
// end the step). The draft should stay below half a cell, as the free surface goes down by it within a cell at the edges (a
// warning; strip of 80 kg/m2 in validation 65: 8 % off the linear theory at 0.4 cells, 19 % at 0.8).
//
// The start: the shells at their hydrostatic equilibrium ('static' in coral.txt), the free surface lowered by their
// draft; the density is that of the fluid (W 1). FNPF with A 310 3 or 4 on the CPU, 2D and 3D, any number of ranks; not with the mesh refinement (G 1), floating
// bodies (X 10), the ice (A 380) or the device (N 60: the run stays on the CPU).
// Every rank holds the shells; the heights are summed over the ranks once per pass.
// coral.txt 'output vtp <dt>': the shells in REEF3D_CORAL/coral_shell_<n>.vtp, in the frame of the fluid.

#ifndef CORAL_SHEET_FNPF_H_
#define CORAL_SHEET_FNPF_H_

#include"increment.h"
#include"slice4.h"
#include<Eigen/Dense>
#include<functional>
#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;

namespace coral
{
    class coral_case;
    class coupling;
}

class coral_sheet_fnpf : public increment
{
public:
    coral_sheet_fnpf(lexer*, fdm_fnpf*, ghostcell*, coral::coral_case&, coral::coupling&);

    // after the set-up of CORAL: the match, the pressures of the start; restart: the free surface as it is. Returns
    // true if the free surface was changed (the discretisation has to follow)
    bool ini(lexer*, fdm_fnpf*, ghostcell*, bool restart);
    // one step of the fluid (fluid: the call that advances it from simtime to simtime + dt) with the shells
    void step(lexer*, fdm_fnpf*, ghostcell*, const std::function<void()> &fluid);

private:
    void match(lexer*, ghostcell*);
    void heights(lexer*, fdm_fnpf*, ghostcell*, Eigen::VectorXd&);
    void pressures(const Eigen::VectorXd &a, const Eigen::VectorXd &b);
    void save(lexer*, fdm_fnpf*, bool back);
    void vtp(lexer*, double t);

    coral::coral_case &case_;
    coral::coupling &cp_;
    struct share {int ij, f; double A, w;};         // cell, facet, shared area, share of the cell
    std::vector<share> share_;
    std::vector<double> xm_;                        // the corners at the last match
    Eigen::VectorXd area_;                          // shared area of the facets, all ranks
    std::vector<double> lid_, lidq_;                // pressure per column [Pa] at the start of the step, its change over it
    slice4 w_;                                      // covered part per column, with ghost cells
    std::vector<std::vector<double>> keep_;
    std::vector<int> keepi_, keepl_;
    double vtp_next_ = 0.0;
    int vtp_n_ = 0;
    long steps_ = 0, passes_ = 0, open_ = 0;
    double seen_ = 1.0;                             // the least share of its own pressure a facet finds in its cells
};

#endif
