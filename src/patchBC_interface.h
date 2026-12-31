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

#ifndef PATCHBC_INTERFACE_H_
#define PATCHBC_INTERFACE_H_

#include "increment.h"

class lexer;
class fdm;
class fdm2D;
class fdm_nhf;
class ghostcell;
class field;
class slice;

#include "patch_obj.h"

using namespace std;

class patchBC_interface
{
public:
    virtual ~patchBC_interface() = default;

    virtual void patchBC_ini(lexer *, ghostcell *) = 0;

    // BC update ::CFD
    virtual void patchBC_ioflow(lexer *, fdm *, ghostcell *, field &, field &, field &) = 0;
    virtual void patchBC_rkioflow(lexer *, fdm *, ghostcell *, field &, field &, field &) = 0;
    virtual void patchBC_discharge(lexer *, fdm *, ghostcell *) = 0;
    virtual void patchBC_pressure(lexer *, fdm *, ghostcell *, field &) = 0;
    virtual void patchBC_waterlevel(lexer *, fdm *, ghostcell *, field &) = 0;

    // BC update ::SFLOW
    virtual void patchBC_ioflow2D(lexer *, ghostcell *, slice &, slice &, slice &, slice &) = 0;
    virtual void patchBC_discharge2D(lexer *, fdm2D *, ghostcell *, slice &, slice &, slice &, slice &) = 0;
    virtual void patchBC_waterlevel2D(lexer *, fdm2D *, ghostcell *, slice &) = 0;

    // BC update ::NHFLOW semi-implicit (A 510 11/12/13): the hydrographs, the measured discharge, area and mean
    // velocity of the patches and the inlet velocity of a discharge (Uq); the ghost cells and the boundary faces are
    // set by nhflow_momentum_SI (patch_ghosts, bc_setup)
    virtual void patchBC_discharge_nhflow(lexer *, fdm_nhf *, ghostcell *) {}

    patch_obj **patch = nullptr;
    int obj_count = 0;
};

#endif
