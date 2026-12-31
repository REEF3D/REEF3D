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

#ifndef NHFLOW_MOMENTUM_H_
#define NHFLOW_MOMENTUM_H_

class lexer;
class fdm_nhf;
class ghostcell;
class nhflow_signal_speed;
class nhflow_convection;
class nhflow_reconstruct;
class nhflow_fsf_reconstruct;
class nhflow_diffusion;
class nhflow_pressure;
class turbulence;
class solver;
class ioflow;
class nhflow;
class nhflow_fsf;
class nhflow_turbulence;
class vrans_nhflow;
class sixdof;
class nhflow_forcing;
class nhflow_stage_runner;
class nhflow_breaking;

#include<functional>

using namespace std;

class nhflow_momentum
{
public:

	virtual void start(lexer*, fdm_nhf*, ghostcell*, ioflow*, nhflow_signal_speed*, nhflow_reconstruct*, nhflow_convection*, 
                        nhflow_diffusion*, nhflow_pressure*, solver*, solver*, nhflow*, nhflow_fsf*, nhflow_turbulence*, vrans_nhflow*)=0;
    virtual void inidisc(lexer*, fdm_nhf*, ghostcell*, nhflow_fsf*)=0;
    
    // mesh refinement (nhflow_amr): the stages of all grids are run by the AMR module
    virtual void attach_runner(nhflow_stage_runner*) {}

    // NHFLOW on a device (N 60): true if the device takes the step of the turbulence model (the time loop does not
    // run nhflow_turbulence::start); the check mode starts the device step here, before the CPU's turbulence step
    virtual bool device_turb(lexer*, fdm_nhf*, ghostcell*, solver*, solver*) {return false;}

    // checkpoints (P 48, I 45): the arrays of the object that carry over to the next step (the
    // initial guesses of the implicit diffusion, the stage arrays with their ghost cells)
    virtual void ckpt_fields(const std::function<void(const char*, char, double*)>&,
                             const std::function<void(const char*, char, int*)>&) {}
    // after a restart from a checkpoint (the state of a step: the start-up of the first step is done)
    virtual void ckpt_restored() {}
    // the breaking model (A 550) of the object: its events and crest tracking in the checkpoints
    virtual nhflow_breaking* breaker() {return nullptr;}

};

#endif
