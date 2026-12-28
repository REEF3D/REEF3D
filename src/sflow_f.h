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

#ifndef SFLOW_F_H_
#define SFLOW_F_H_

#include"sflow.h"
#include"increment.h"
#include<iostream>
#include<fstream>
#include<vector>
#include<string>

class lexer;
class fdm2D;
class fdm;
class ghostcell;
class sflow_timestep;
class sflow_momentum;
class sflow_potential;
class sflow_pressure;
class solver2D;
class ioflow;
class sflow_fsf;
class sflow_release;
class sflow_vtp_fsf;
class sflow_vtp_bed;
class sflow_HLL;
class sflow_signal_speed;
class sflow_reconstruct;
class sflow_diffusion;
class sflow_turbulence;
class sflow_forcing;
class hydro_couple;
class sediment;
class patchBC_interface;
class sixdof;
class sflow_amr;
class reefrun_ckpt;
class sflow_device;
class regression_dump;
class coral_reef3d;

using namespace std;

class sflow_f final : public sflow, public increment
{
public:
	sflow_f(lexer*, fdm2D*,ghostcell*,patchBC_interface*);
	virtual ~sflow_f();
	
	void start(lexer*, fdm2D*, ghostcell*) override final;
	
private:
	void logic(lexer*, fdm2D*, ghostcell*);
	void ini(lexer*, fdm2D*, ghostcell*);
	void loop(lexer*, fdm2D*, ghostcell*);
    
    void ini_fsf(lexer*, fdm2D*, ghostcell*);
    void ini_fsf_2(lexer*, fdm2D*, ghostcell*);
    void ini_wl(lexer*, fdm2D*, ghostcell*);
    void ini_river(lexer*, fdm2D*, ghostcell*, int);   // F 65: river free surface along i (sflow_f_ini_river.cpp)
	
	void maxcoor(lexer*, fdm2D*, ghostcell*);
	
	// main loop: screen output, breaking cells, timers, emergency stop (sflow_f.cpp)
	void screen_step(lexer*);
	void breaking_count(lexer*, fdm2D*, ghostcell*);
	void screen_timing(lexer*, ghostcell*, double);
	void emergency_stop(lexer*, fdm2D*, ghostcell*);
    
    // checkpoints (P 48, I 45) and the rebalance (G 46): the hooks of SFLOW (sflow_f_ckpt.cpp) for
    // the run part (reefrun_ckpt.h)
    std::string ckpt_unsupported(lexer*);
    reefrun_ckpt& ckpt(lexer*, fdm2D*, ghostcell*);
    reefrun_ckpt *rck = nullptr;

    // SFLOW on a device (N 60, sflow_device.h): set-up, the time step of the main loop, the fields of fdm2D
    // from the device when the host reads them (sflow_f_device.cpp)
    void device_ini(lexer*, fdm2D*, ghostcell*);
    void device_step(lexer*, fdm2D*, ghostcell*, regression_dump&);
    bool device_fields_due(lexer*, regression_dump&);
    void device_pull(lexer*, fdm2D*, ghostcell*);
    void device_gauges(lexer*, fdm2D*, ghostcell*);     // the cells around the wave gauges (P 51) in a step without device_pull
    void device_edges(lexer*, fdm2D*, ghostcell*);
    void device_fields(lexer*, fdm2D*, ghostcell*, bool stag);   // ... the ghost cells and diagnostics of pulled fields
    void device_walls(lexer*, fdm2D*, ghostcell*);
    void device_turb(lexer*, fdm2D*, ghostcell*, bool set);      // ... k, epsilon, the eddy viscosity (A 260)
    // sediment transport (S 10, sflow_f_device_sed.cpp): the bed update of the step on the host
    void device_sediment(lexer*, fdm2D*, ghostcell*);
    void device_sediment_set(lexer*, fdm2D*, ghostcell*);        // ... its place in the step, if one is due
    void device_mb_sed_pull(lexer*, fdm2D*, ghostcell*);         // ... the blocks of a multi-block grid
    void device_mb_sed_set(ghostcell*);
    void device_mb_walls(lexer*, fdm2D*, ghostcell*, class sflow_device*);
    int device_sed_n = 0;
    double device_sed_t = 0.0;
    void device_ship(lexer*, fdm2D*, ghostcell*);       // X 10 3: the body to the end of the step, its pressure to the device
    void device_press(lexer*, fdm2D*);
    void device_windows(lexer*, fdm2D*);                // ... the water in the windows around the hulls to the host
    void device_loads(lexer*, fdm2D*, ghostcell*);      // ... the loads at the end of the step
    // ... X 402 2/3: the rigid hull and the cross flow below it (sflow_device_hull.cpp)
    struct device_hull;
    device_hull *pdhull = nullptr;
    void device_hull_ini(lexer*, fdm2D*, ghostcell*);
    void device_hull_head(lexer*, fdm2D*, ghostcell*);
    void device_hull_stage(lexer*, fdm2D*, ghostcell*, int, int, double, bool);
    void device_hull_level(lexer*, fdm2D*, bool);
    bool device_probes_local(lexer*);                   // the depth-averaged probes (P 63) away from the edges of the grid
    void device_max(lexer*, fdm2D*, bool);              // the maxima of the run (P 112, P 115) on the device
    int dmax = -1;                                      // device_max: -1 not decided, 0 on the host, 1 on the device
    bool dmax_started = false;                          // the window of the maxima on the device has started
    void device_probes(lexer*, fdm2D*, ghostcell*);     // ... their cells and staggered diagnostics in a step without device_pull
    void device_end(lexer*);
    // ... on a multi-block grid (G 50 1, sflow_f_device_mb.cpp): the blocks 1.. on devices of their own
    struct device_mb;
    device_mb *pdmb = nullptr;
    void device_mb_ini(lexer*, fdm2D*, ghostcell*);
    bool device_mb_fill(bool last=false);
    void device_mb_step(lexer*);
    bool device_mb_timestep(lexer*, ghostcell*);
    void device_mb_pull(lexer*, fdm2D*, ghostcell*);
    void device_mb_end(lexer*);
    bool device_mb_fill_arrays(const std::vector<int>&, const std::vector<int>&);
    void device_mb_si_step(lexer*, ghostcell*);
    void device_mb_si_solve();
    void device_mb_si_solve_gpu();
    bool device_mb_si_guess(const std::vector<class sflow_device*>&);
    bool device_mb_si_timestep(lexer*, ghostcell*);
    bool device_mb_outputs(lexer*, fdm2D*, ghostcell*);
    void device_mb_mass();
    bool device_mb_max_active() const;                  // the maxima of the run on the devices of the blocks
    void device_waves(lexer*, fdm2D*, ghostcell*);      // REEF3D::SEASTATE (A 750): the wave step or exchange when due
    int device_waves_n = -1;                            // ... the wave fields the devices hold (seastate_coupling::updates)
    void device_mb_waves_set(lexer*, ghostcell*);       // ... to the devices of the blocks, their force of the step
    void device_mb_waves_step(lexer*, double ramp);
    void device_mb_met(lexer*, ghostcell*);             // W 200 on the devices of the blocks
    void device_mb_max_step(lexer*, bool);
    void device_mb_max_pull();
    void device_mb_ts_launch();
    bool device_mb_gauges_full() const;
    sflow_device *pdev = nullptr;
    int device_pulled = -1;     // the step the fields of fdm2D are from
    double device_step_t = 0.0; // the time at the start of that step (F 64: the level at the outflow in it)
    void device_waterlevel(lexer*, fdm2D*, ghostcell*);
    std::vector<double> device_ckpt;   // the state of the device from the checkpoint of a restart (I 45), for device_ini

    void log_ini(lexer*);
    void mainlog(lexer*);
	
	sflow_timestep *ptime;
	sflow_momentum *pmom;
	sflow_pressure *ppress;
    sflow_forcing *psfdf;
	solver2D *psolv;
	solver2D *ppoissonsolv;
	ioflow *pflow;
	sflow_fsf *pfsf;
	sflow_vtp_fsf *pprint;
	sflow_vtp_bed *pprintbed;
	sflow_HLL *phll;
    sflow_signal_speed *pss;
    sflow_reconstruct *precon;
	sflow_diffusion *pdiff;
    sflow_turbulence *pturb;
    sediment *psed;
    sflow_potential *potflow;

    patchBC_interface *pBC;
    
    sixdof *p6dof;
    sflow_amr *pamr = nullptr;
    sflow_release *prelease = nullptr;     // F 74: staged release of the material of F 73
    coral_reef3d *pcoral = nullptr;    // REEF3D::CORAL (Z 40 1), sflow_f_coral.cpp
    std::vector<double> coral_ckpt;    // its state from the checkpoint of a restart (I 45)
    void coral_ini(lexer*, fdm2D*, ghostcell*);
    void device_points(lexer*, fdm2D*, ghostcell*, const std::vector<double>&);   // the cells around CORAL's points
    hydro_couple *pcpl = nullptr;      // REEF3D::HYDRO catchment model coupled (R 100 2)
	
	double starttime, endtime;
    
    ofstream mainlogout;
};

#endif
