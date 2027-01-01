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

#include"increment.h"
#include<vector>
#include<functional>

class lexer;
class fdm;
class ghostcell;
class field;
class turbulence;
class sixdof;
class vrans;
class mooring;
class fsi;
class coral_rodtree_link;
class coral_fem_link;
class dem;
class sediment;

using namespace std;

class momentum_forcing : public increment
{
public:
	momentum_forcing(lexer*);
	virtual ~momentum_forcing();
	void momentum_forcing_start(fdm*,lexer*,ghostcell*, sixdof*, fsi*,
                                field&,field&,field&,field&,field&,field&,int,double,bool);

    // Nothing forces the velocities in this call and nothing of the forcing reads them: no body, mooring,
    // net or fish (momentum_sink), no structure, rod tree or FEM solid, no DEM and no particle sediment, and the solids and
    // the bed leave every cell alone (ghostcell::solid_forcing_idle). momentum_forcing_start then adds
    // no force: it leaves the velocities as they are and sets their ghost cells.
    static bool quiet(lexer*, fdm*, ghostcell*, sixdof*, fsi*);
    // 1: quiet; 2: nothing but solids and a bed that do not move, whose forcing is u -= w u in a list of cells
    // (solid_forcing_cells): velocities held on the device are forced there; 0: anything else
    // 3: one body that moves and nothing else (sixdof_cfd::boxed), whose forcing is u += w (ub - u) in a list of cells
    enum {FORCES=0, QUIET=1, STATIC=2, BODY=3};
    int forcing_state(lexer*, fdm*, ghostcell*, sixdof*, fsi*);
    // what forcing_state() gave a caller that asked just before momentum_forcing_start (the fields it compares are
    // not changed in between): taken by the next call in place of a second comparison; -1: not asked
    int quiet_pre = -1;

    // DEM coupling, set by the CFD driver (shared by all momentum schemes)
    inline static dem *pdem = nullptr;
    inline static sediment *psed = nullptr;
    // CPM on the CFD mesh refinement, two-way coupling (Q 50 1): the momentum source of the parcels on
    // every grid of the refinement (cfd_amr_cpm.cpp; psed is the sediment of one grid)
    inline static std::function<void(lexer*,fdm*,double,field&,field&,field&)> amr_psed;

    // the rod trees of level 0 (Z 20; nullptr before the first forcing), for the patches of the CFD
    // mesh refinement (cfd_amr::rod_sample, rod_forces)
    coral_rodtree_link* rodtrees() const {return prodtree;}

private:
    const std::vector<int> *scell[3] = {nullptr,nullptr,nullptr};     // the cells and weights of STATIC
    const double *sweight[3] = {nullptr,nullptr,nullptr};
    long sgen = 0;

	double uplus,ks_plus,dist,ks,ustar;
	int ii,jj,kk;
	double value;
	int gcval_u,gcval_v,gcval_w;
    double starttime, endtime;
    
    // flexible rod trees (Z 20), created on first use
    coral_rodtree_link *prodtree;

    // FEM solid structures (Z 30), created on first use
    coral_fem_link *pfem;
};
#endif
