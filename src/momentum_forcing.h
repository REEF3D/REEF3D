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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef MOMENTUM_FORCING_H_
#define MOMENTUM_FORCING_H_

#include "increment.h"
#include <functional>
#include <vector>

class lexer;
class fdm;
class ghostcell;
class field;
class turbulence;
class sixdof;
class vrans;
class mooring;
class fsi;
class rodtree_coupling;
class fem_coupling;
class dem;
class sediment;

using namespace std;

class momentum_forcing : public increment
{
public:
    momentum_forcing(lexer *);
    virtual ~momentum_forcing();
    void momentum_forcing_start(fdm *, lexer *, ghostcell *, sixdof *, fsi *,
                                field &, field &, field &, field &, field &, field &, int, double, bool);

    // DEM coupling, set by the CFD driver (shared by all momentum schemes)
    inline static dem *pdem = nullptr;
    inline static sediment *psed = nullptr;
    // CPM on the CFD mesh refinement, two-way coupling (Q 50 1): the momentum source of the parcels on
    // every grid of the refinement (cfd_amr_cpm.cpp; psed is the sediment of one grid)
    inline static std::function<void(lexer *, fdm *, double, field &, field &, field &)> amr_psed;

    // the rod trees of level 0 (Z 20; nullptr before the first forcing), for the patches of the CFD
    // mesh refinement (cfd_amr::rod_sample, rod_forces)
    rodtree_coupling *rodtrees() const { return prodtree; }

private:
    double uplus, ks_plus, dist, ks, ustar;
    int ii, jj, kk;
    double value;
    int gcval_u, gcval_v, gcval_w;
    double starttime, endtime;

    // flexible rod trees (Z 20), created on first use
    rodtree_coupling *prodtree;

    // FEM solid structures (Z 30), created on first use
    fem_coupling *pfem;
};
#endif
