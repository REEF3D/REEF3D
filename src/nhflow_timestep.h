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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef NHFLOW_TIMESTEP_H_
#define NHFLOW_TIMESTEP_H_

#include<vector>
#include"timestep.h"
#include"increment.h"

class fdm_nhf;
class lexer;
class ghostcell;

using namespace std;

// mesh refinement (nhflow_amr): the refined patches take part in the time step
class nhflow_timestep_hook
{
public:
    // maximum over the patch cells on this rank: 0 WL, 1 |U|, 2 |V|, 3 |W|, 4 |omega|
    virtual double dt_local_max(int)=0;
    // smallest horizontal cell size (and dz*WL) of the patch cells on this rank (1: wet cells only)
    virtual void dt_cell_size(int, double&, double&)=0;
    // A 510 11/12/13: the smallest cell time scale of the semi-implicit step (advection, horizontal diffusion;
    // nhflow_timestep_SI) and the largest water depth over the patch cells on this rank
    virtual void dt_si_cmin(double cfl, double &cmin, double &hmax) {}
};

// NHFLOW on a device (N 60, nhflow_device_runner.cpp): the time step from the state of the device instead of the
// fields of fdm_nhf, which hold the state of the last output
class nhflow_timestep_device
{
public:
    virtual void dt_device(lexer*,fdm_nhf*,ghostcell*)=0;
    // the state of the device to the host at the end of a step, for a checkpoint (P 48, driver_ckpt.cpp)
    virtual void state_host(lexer*,fdm_nhf*,ghostcell*)=0;
    // the level and the velocities of the device around points (x, y, z each) to fdm_nhf, for REEF3D::CORAL (Z 40)
    virtual void points_host(lexer*,fdm_nhf*,ghostcell*,const std::vector<double> &xyz)=0;
};

class nhflow_timestep : public increment
{
public:
	nhflow_timestep(lexer*);
	virtual ~nhflow_timestep();
	virtual void start(lexer*,fdm_nhf*,ghostcell*);
	virtual void ini(lexer*,fdm_nhf*,ghostcell*);
    // the time step of the first step, once all initial fields are set (driver_ini_nhflow)
	virtual void ini_end(lexer*,fdm_nhf*,ghostcell*) {}
    
    // explicit RK steps in 3D: the limit of the time step from both horizontal directions together, a, b the largest
    // speeds |u| + c, |v| + c, dx, dy the smallest cell widths (nhflow_timestep.cpp)
    static double limit_xy(lexer*, double a, double b, double dx, double dy);
    
    nhflow_timestep_hook *phook = nullptr;
    nhflow_timestep_device *pdev = nullptr;


private:
	double wallu,wallv,wallw;
	double cu,cv,cw,co;
	const double epsi;
	double isor,jsor,ksor;
	double irsm,jrsm,krsm;
    const double maxtimestep, c0_orig;
    double dx,dz;
    bool xy_note;

};

#endif
