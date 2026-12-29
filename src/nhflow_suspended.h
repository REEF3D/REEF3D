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

#ifndef NHFLOW_SUSPENDED_H_
#define NHFLOW_SUSPENDED_H_

class lexer;
class fdm_nhf;
class nhflow_scalar_convection;
class nhflow_diffusion;
class solver;
class ghostcell;
class ioflow;
class sediment_fdm;

#include<functional>

using namespace std;

class nhflow_suspended
{
public:

    virtual ~nhflow_suspended(){}
	virtual void start(lexer*, fdm_nhf*, ghostcell*, nhflow_scalar_convection*, nhflow_diffusion*, solver*, ioflow*, sediment_fdm*)=0;
    virtual void ctimesave(lexer*, fdm_nhf*)=0;
    // the step in parts for the blocks of a multi-block grid (nhflow_amr_susp.cpp): 0 up to the solver, 1 after it;
    // the terms of the sediment balance of the columns own(i,j) and its log line
    virtual void start_part(lexer*, fdm_nhf*, ghostcell*, nhflow_scalar_convection*, nhflow_diffusion*, solver*, ioflow*, sediment_fdm*, int part) {}
    virtual void balance_sum(lexer*, fdm_nhf*, sediment_fdm*, const std::function<bool(int,int)>&, double*) {}
    virtual void balance_print(lexer*, ghostcell*, const double*) {}

    // checkpoints (P 48, I 45): the depth of the stored concentration (slice layout) and its flag
    virtual double* ckpt_wln() {return nullptr;}
    virtual int* ckpt_wlini() {return nullptr;}
    // the flow time and the number of flow steps since the last bed update (2 values; on level 0 in the registry of the grid)
    virtual double* ckpt_acc() {return nullptr;}
    
    // the exchange with the bed of the flow steps since the last bed update (S 62 1): with more than one flow step
    // its mean rate goes to the Exner equation (s->edrate), bed_done resets it after the bed update
    virtual void bed_rate(lexer*, ghostcell*, sediment_fdm*) {}
    virtual void bed_done(lexer*, sediment_fdm*) {}
};

#endif
