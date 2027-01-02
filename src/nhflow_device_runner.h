/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef NHFLOW_DEVICE_RUNNER_H_
#define NHFLOW_DEVICE_RUNNER_H_

#include"nhflow_momentum_func.h"
#include"nhflow_timestep.h"

class nhflow_device;
class regression_dump;
class nhflow_turbulence;
class nhflow_device_mb;
class nhflow_amr;

//  NHFLOW on a device (N 60, nhflow_device.h) in the time loop of NHFLOW: the device takes the time step of the
//  momentum object (nhflow_stage_runner, as the mesh refinement does) and the time step control
//  (nhflow_timestep_device).  The CPU step is not touched; without N 60 nothing of this exists.
//
//  After a step the host waits for the maxima of the state (the time step) and takes the level of the cells (wave
//  gauges, the free surface lines); the other fields come from the device when an output of the fields is due
//  (fields_due), at the end of the run and every step of a regression dump.
//
//  REEF3D_NHFLOW_DEVICE_CHECK=1: every step the device and the CPU step start from the same state (the CPU's), the
//  largest differences of the fields are printed and the run goes on with the CPU state.

class nhflow_device_runner : public nhflow_stage_runner, public nhflow_timestep_device
{
public:
    //  the runner of N 60, attached to the momentum object and the time step control; nullptr (the CPU step) if the
    //  case is not supported or the device is not available, with a message
    static bool wanted(lexer*);
    static nhflow_device_runner* create(lexer*,fdm_nhf*,ghostcell*,nhflow_momentum*,nhflow_timestep*,ioflow*,regression_dump*,
                                       nhflow_turbulence*,nhflow_amr *amr=nullptr);

    void step(lexer*,fdm_nhf*,ghostcell*,nhflow_momentum_func*,nhflow_stage_obj&) override;
    //  a turbulence model (A 560): the device takes its step at the start of step(); the check mode runs the device step
    //  here, from the state before the CPU's turbulence step
    bool turb_step(lexer*,fdm_nhf*,ghostcell*,solver*,solver*) override;
    void dt_device(lexer*,fdm_nhf*,ghostcell*) override;
    void state_host(lexer*,fdm_nhf*,ghostcell*) override;
    void points_host(lexer*,fdm_nhf*,ghostcell*,const std::vector<double> &xyz) override;

private:
    nhflow_device_runner() = default;

    static nhflow_device_runner* create_mb(lexer*,fdm_nhf*,ghostcell*,nhflow_momentum_func*,nhflow_timestep*,ioflow*,
                                          regression_dump*,nhflow_amr*);
    bool fields_due(lexer*) const;
    //  the adaptive refinement (G 1 with G 2 > 0) after the step of the device: the regrid on the host, with new patches new
    //  devices of all grids
    void follow(lexer*,fdm_nhf*,ghostcell*);
    void check_step(lexer*,fdm_nhf*,ghostcell*,nhflow_momentum_func*,nhflow_stage_obj&);
    void summary(lexer*);

    nhflow_device *dev = nullptr;
    nhflow_device_mb *mb = nullptr;   // the multi-block grid (G 50 1): the devices of all grids (dev: the native grid)
    nhflow_amr *amr = nullptr;        // ... and their refined patches
    ioflow *pflow = nullptr;
    nhflow_momentum_func *pmom = nullptr;
    nhflow_timestep *ptime = nullptr;
    regression_dump *preg = nullptr;
    int check = 0;
    bool turb = false;           // the device steps the turbulence model
    bool predone = false;        // the check mode: the device step of this step is done (turb_step)
    long steps = 0;
    long fulls = 0;
    double tstep = 0.0, twait = 0.0, tpull = 0.0;
    double tpoint = 0.0, tnet = 0.0;    // CORAL: the water at its points, the forces of its nets
    double tstart = 0.0;
    long regrids = 0;            // the regrids with new patches, the time of all of them: the fields, the patches, the devices
    double trg = 0.0, trg1 = 0.0, trg2 = 0.0;
    bool done = false;
};

#endif
