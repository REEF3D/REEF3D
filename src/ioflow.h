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

#ifndef IOFLOW_H_
#define IOFLOW_H_

class lexer;
class fdm;
class ghostcell;
class field;
class vec;
class convection;
class reini;
class vrans;
class vrans_nhflow;
class slice;
class fdm2D;
class fdm_fnpf;
class fdm_nhf;
class turbulence;
class patchBC_interface;
struct nhflow_device_waves;
struct fnpf_device_waves;

#include<vector>
#include<string>

using namespace std;

class idiff2_FS_device;

class ioflow
{
public:
    virtual ~ioflow() = default;

    // cfd
    virtual void gcio_update(lexer*,fdm*,ghostcell*)=0;
    virtual void gcio_update_nhflow(lexer*,fdm_nhf*,ghostcell*)=0;
	virtual void inflow_walldist(lexer*,fdm*,ghostcell*,convection*,reini*,ioflow*)=0;
	virtual void discharge(lexer*,fdm*,ghostcell*)=0;
	virtual void inflow(lexer*,fdm*,ghostcell*,field&,field&,field&)=0;
	virtual void rkinflow(lexer*,fdm*,ghostcell*,field&,field&,field&)=0;
	virtual void fsfinflow(lexer*,fdm*,ghostcell*)=0;
    void fsfoutflow_open(lexer*,fdm*,ghostcell*);   // CFD, B 77 5: what the level gives way for the long waves, before fsfoutflow
    void fsfoutflow(lexer*,field&);     // CFD: the water level at the outflow (F 62, F 64) at the time of the step (ioflow_waterlevel.cpp)
	virtual void fsfrkin(lexer*,fdm*,ghostcell*,field&)=0;
	virtual void fsfrkout(lexer*,fdm*,ghostcell*,field&)=0;
    virtual void isource(lexer*,fdm*,ghostcell*,vrans*)=0;
    virtual void jsource(lexer*,fdm*,ghostcell*,vrans*)=0;
    virtual void ksource(lexer*,fdm*,ghostcell*,vrans*)=0;
    virtual void pressure_io(lexer*,fdm*,ghostcell*)=0;
    virtual void veltimesave(lexer*,fdm*,ghostcell*,vrans*)=0;
    
    virtual void flowfile(lexer*,fdm*,ghostcell*,turbulence*)=0;
    
    
    virtual void wavegen_precalc(lexer*,ghostcell*)=0;
    virtual void u_relax(lexer*,fdm*,ghostcell*,field&)=0;
    // u_relax, v_relax and w_relax in one, on velocities the diffusion holds on the device (idiff2_FS_device::hold);
    // false: nothing is changed, the caller relaxes on the host
    virtual bool vel_relax_device(lexer*,fdm*,ghostcell*,idiff2_FS_device*) {return false;}
    virtual bool vel_relax_start_device(lexer*,fdm*,ghostcell*) {return false;}
    virtual bool vel_relax_none(lexer*) {return false;}     // u_relax, v_relax, w_relax change nothing
    virtual void v_relax(lexer*,fdm*,ghostcell*,field&)=0;
    virtual void w_relax(lexer*,fdm*,ghostcell*,field&)=0;
    virtual void p_relax(lexer*,fdm*,ghostcell*,field&)=0;
	virtual void phi_relax(lexer*,ghostcell*,field&)=0;
    virtual void vof_relax(lexer*,fdm*,ghostcell*,field&)=0;
    virtual void turb_relax(lexer*,fdm*,ghostcell*,field&)=0;
    virtual void U_relax(lexer*,ghostcell*,double*,double*)=0;
    virtual void V_relax(lexer*,ghostcell*,double*,double*)=0;
    virtual void W_relax(lexer*,ghostcell*,double*,double*)=0;
    virtual void P_relax(lexer*,ghostcell*,double*)=0;
    virtual void WL_relax(lexer*,ghostcell*,slice&,slice&)=0;
    // (x,y) inside a relaxation (generation or beach) zone
    virtual bool relax_zone(double, double) {return false;}
    // B 98 2, 3, 4 in a closed flume: the wave generation keeps the water of the flume (iowave_balance.cpp). In: the surplus of water
    // over that of the start and the area of the water surface, once per step; the first call switches it on
    virtual void water_balance(lexer*,ghostcell*,double,double) {}
    // its state (the same on all ranks) for a checkpoint, and back
    virtual void water_balance_state(std::vector<double>&,bool) {}
    // the zones relax towards low-passed states (B 98 6, B 99 6): their targets depend on the state and carry filters
    virtual bool relax_lowpass() const {return false;}
    // the side y- (3) or y+ (4) is the open side of a coast (iowave_nhflow_lateral.cpp)
    virtual bool open_coast(int) const {return false;}
    virtual void fifsf_relax(lexer*, ghostcell*, slice&)=0;
    virtual void eta_relax(lexer*,ghostcell*,slice&)=0;
    // SFLOW: um/vm/wm_relax(U,UH,WL) at the cell centres
    virtual void um_relax(lexer*,ghostcell*,slice&,slice&,slice&)=0;
    virtual void vm_relax(lexer*,ghostcell*,slice&,slice&,slice&)=0;
	virtual void wm_relax(lexer*,ghostcell*,slice&,slice&,slice&)=0;
	virtual void pm_relax(lexer*,ghostcell*,slice&)=0;
    
    virtual void wavegen_2D_precalc(lexer*,fdm2D*,ghostcell*)=0;
    // SFLOW on a device (N 60, sflow_device.h): what of the boundary set-up the device does not have (empty: all
    // of it is in); the background (tide, B 510) at p->simtime without a sweep over the grid; the level the ghost
    // cells of an open edge (1: x-, 2: x+, 3: y-, 4: y+) hold over the step behind cell (i,j), false: the level of
    // the cell
    virtual std::string device_unsupported(lexer*) {return "";}
    // the numerical beach of SFLOW applies (sflow_momentum_SI::relax with eta_relax, um_relax ...): the device relaxes
    virtual bool device_beach(lexer*) {return false;}
    // ... the semi-implicit step (sflow_momentum_SI::beach_factor): the beach relaxes f times in one application (weight^f)
    virtual void beach_step(lexer*, double f) {}
    // the semi-implicit NHFLOW step: the weight r the zones give the velocities of a column (u = r u + (1-r) target; 1 outside), for
    // the face discharges. false: the zones carry filters (relax_lowpass) or there are none
    virtual bool relax_weight(lexer*, slice &r) {return false;}
    //  SFLOW on a device: the relaxation wave generation (B 98 2), its cells, weights and switches; the targets of a step
    virtual bool device_gen(lexer*,std::vector<int>&,std::vector<int>&,std::vector<double>&,int&) {return false;}
    virtual double device_gen_targets(lexer*,std::vector<double>&) {return 0.0;}
    //  ... the wave as its components, for the device to evaluate the targets itself (sflow_device_waves.h): false if it
    //  is not a plain first-order irregular wave; and the ramp of a step
    virtual bool device_gen_waves(lexer*,struct sflow_device_waves&) {return false;}
    virtual double device_gen_ramp(lexer*) {return 0.0;}
    virtual void device_background(lexer*) {}
    virtual bool device_edge_level(lexer*,int,int,int,double&) {return false;}
    // B 95: relaxation targets at the time of the stage output, relaxation factor for the step (iowave only)
    virtual void wavegen_2D_stage(lexer*,fdm2D*,ghostcell*,double) {}
    
    virtual void discharge2D(lexer*,fdm2D*,ghostcell*)=0;
    virtual void waterlevel2D(lexer*,fdm2D*,ghostcell*,slice&)=0;
    virtual void Qin2D(lexer*,fdm2D*,ghostcell*)=0;
	virtual void Qout2D(lexer*,fdm2D*,ghostcell*)=0;
    virtual void inflow2D(lexer*,fdm2D*,ghostcell*,slice&,slice&,slice&,slice&)=0;
	virtual void isource2D(lexer*,fdm2D*,ghostcell*)=0;
    virtual void jsource2D(lexer*,fdm2D*,ghostcell*)=0;
    
    virtual void ini(lexer*,fdm*,ghostcell*)=0;
    
    virtual void waterlevel_update(lexer*,fdm*,ghostcell*)=0;
    
    
    // fnpf
    virtual void wavegen_precalc_fnpf(lexer*,fdm_fnpf*,ghostcell*)=0;
    virtual void ini_fnpf(lexer*,fdm_fnpf*,ghostcell*)=0;
    virtual void inflow_fnpf(lexer*,fdm_fnpf*,ghostcell*,double*,double*,slice&,slice&)=0;
    //  ... reads eta away from the faces too (the gauges of B 98 8, B 99 8)
    virtual bool fnpf_edge_gauges() const {return false;}
    
    
    // nhflow
    virtual void wavegen_precalc_nhflow(lexer*,fdm_nhf*,ghostcell*)=0;
    virtual void wavegen_stage_nhflow(lexer*,fdm_nhf*,ghostcell*,double) {}
    // FNPF RK3/RK4: zone factors of the stage (weight w) and, with B 95, the relaxation targets at time t (iowave_stage.cpp)
    virtual void wavegen_stage_fnpf(lexer*,fdm_fnpf*,ghostcell*,double,double) {}
    virtual void ini_nhflow(lexer*,fdm_nhf*,ghostcell*)=0;
    virtual void discharge_nhflow(lexer*,fdm_nhf*,ghostcell*)=0;
    virtual void inflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&)=0;
    virtual void rkinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&)=0;
    virtual void rkinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*)=0;
    virtual void isource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&)=0;
    virtual void jsource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&)=0;
    virtual void ksource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&)=0;
    virtual void fsfinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,slice&)=0;
    virtual void fsfinflow_flux_nhflow(lexer*,fdm_nhf*,ghostcell*){}  // optional: impose inflow mass flux FEx at the boundary face
    virtual void turb_relax_nhflow(lexer*,fdm_nhf*,ghostcell*,double*)=0;

    // the NHFLOW device (N 60, nhflow_device): the relaxation zones and their wave as the device runs them
    // (nhflow_device_waves.h); returns why it cannot, empty if it can (no zones: nothing to fill). w may be nullptr
    virtual std::string nhflow_device_zones(lexer*,nhflow_device_waves *w) {return std::string();}
    // ... the time of the targets of the step: the phase - omega t + phase0 in [0, 2 pi), the ramp (B 101), on: the
    // wave is inside its time window (wts, wte)
    virtual void nhflow_device_zones_time(lexer*,double t,double &phase,double &ramp,int &on) {phase=0.0; ramp=0.0; on=0;}
    // ... the device computes the targets: the host skips nhflow_precalc_relax
    virtual void nhflow_device_targets(bool) {}

    // the FNPF device (N 60, fnpf_device): the wave theory of the generation zone as the device evaluates it
    // (fnpf_device_waves.h); returns why it cannot, empty if it can. w may be nullptr
    virtual std::string fnpf_device_waves(lexer*,ghostcell*,fnpf_device_waves *w) {return std::string("no wave generation");}
    // ... the targets of the generation zone set to v (for the factor of the target in eta_relax and fifsf_relax)
    virtual void fnpf_device_probe(lexer*,ghostcell*,double) {}
    // ... the ramp of the targets (B 101) at the time of the step
    virtual double fnpf_device_ramp(lexer*) {return 1.0;}
    // ... the device computes the targets: the host skips fnpf_precalc_relax
    virtual void fnpf_device_targets(bool) {}

    // the open edges (B 520 methods 3-6) as the device runs them (nhflow_device_waves.h: em .. es); returns why it
    // cannot, empty if it can (no open edge: nothing to fill). w may be nullptr
    virtual std::string nhflow_device_edges(lexer*,fdm_nhf*,nhflow_device_waves *w) {return std::string();}

    // every step: the background of the zones and of the open edges at simtime (nhflow_device_waves.h: zbe, zbu, ebg,
    // ebf, eqr), after nhflow_bg_update
    virtual void nhflow_device_bg(lexer*,fdm_nhf*,nhflow_device_waves*) {}

    // the open sides of a coast (iowave_nhflow_lateral.cpp) on the device: the host relaxes their columns and sets the
    // ghost cells of their edges. The columns (zc: zone, with those the host only reads: ci, cj), the start of the step
    // (waves, mean flow of the strips, ghost cells of U .. WH; eh: h of the ghost cells per edge cell (nhflow_device_waves.h:
    // ei, ej, es), 0: not such an edge), the level and the velocities of a stage
    virtual int nhflow_device_lateral(lexer*,std::vector<int>&,std::vector<int>&,std::vector<unsigned char>&) {return 0;}
    virtual void nhflow_device_lateral_start(lexer*,fdm_nhf*,ghostcell*,const nhflow_device_waves&,std::vector<double>&) {}
    virtual void nhflow_device_lateral_level(lexer*,fdm_nhf*) {}
    virtual void nhflow_device_lateral_vel(lexer*,fdm_nhf*) {}


    virtual void ini2D(lexer*,fdm2D*,ghostcell*)=0;

    // checkpoints (P 48, I 45): the state of the boundary conditions that carries over to the next
    // step, local to the rank (filters and edge values per column), restored on the same decomposition
    virtual void ckpt_state(lexer*, std::vector<double>&) {}
    virtual void ckpt_restore(lexer*, const std::vector<double>&) {}

    // the zones in which the in- and outflow relaxes the solution (wave generation, numerical beach), as
    // boxes xs,xe,ys,ye appended to b: a mesh refinement whose patches run without it keeps them unrefined
    virtual void relax_boxes(lexer*, std::vector<double> &b) const {}

    virtual double wave_fsf(lexer*,ghostcell*,double)=0;
    virtual double wave_xvel(lexer*,ghostcell*,double,double,double)=0;
    virtual double wave_yvel(lexer*,ghostcell*,double,double,double)=0;
    virtual double wave_zvel(lexer*,ghostcell*,double,double,double)=0;
	
    
    virtual void vrans_sed_update(lexer*,fdm*,ghostcell*,vrans*)=0;
	
};

#endif
