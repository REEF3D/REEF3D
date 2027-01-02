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

#ifndef IOFLOW_GRAVITY_H_
#define IOFLOW_GRAVITY_H_

#include"ioflow.h"
#include"increment.h"
#include<vector>

class fdm_fnpf;

using namespace std;


class ioflow_gravity final : public ioflow, public increment
{

public:

	ioflow_gravity(lexer*,ghostcell*,patchBC_interface*);
	virtual ~ioflow_gravity();
	void gcio_update(lexer*,fdm*,ghostcell*) override final;
    void gcio_update_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
	void inflow_walldist(lexer*,fdm*,ghostcell*,convection*,reini*,ioflow*) override final;
	void discharge(lexer*,fdm*,ghostcell*) override final;
	void inflow(lexer*,fdm*,ghostcell*,field&,field&,field&) override final;
	void rkinflow(lexer*,fdm*,ghostcell*,field&,field&,field&) override final;
	void fsfinflow(lexer*,fdm*,ghostcell*) override final;
	void fsfrkin(lexer*,fdm*,ghostcell*,field&) override final;
	void fsfrkout(lexer*,fdm*,ghostcell*,field&) override final;
    void isource(lexer*,fdm*,ghostcell*,vrans*) override final;
    void jsource(lexer*,fdm*,ghostcell*,vrans*) override final;
    void ksource(lexer*,fdm*,ghostcell*,vrans*) override final;
    void pressure_io(lexer*,fdm*,ghostcell*) override final;
    void veltimesave(lexer*,fdm*,ghostcell*,vrans*) override final;
    void flowfile(lexer*,fdm*,ghostcell*,turbulence*) override final;
    
    void wavegen_precalc(lexer*,ghostcell*) override final;
    // no relaxation zones: the velocities the diffusion holds on the device (N 60) stay there
    bool vel_relax_device(lexer*,fdm*,ghostcell*,idiff2_FS_device *hd) override final {return hd!=nullptr;}
    bool vel_relax_none(lexer*) override final {return true;}
    void u_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void v_relax(lexer*,fdm*, ghostcell*,field&) override final;
    void w_relax(lexer*,fdm*, ghostcell*,field&) override final;
    void p_relax(lexer*,fdm*,ghostcell*,field&) override final;
	void phi_relax(lexer*,ghostcell*,field&) override final;
    void vof_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void turb_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void U_relax(lexer*,ghostcell*,double*,double*) override final;
    void V_relax(lexer*,ghostcell*,double*,double*) override final;
    void W_relax(lexer*,ghostcell*,double*,double*) override final;
    void P_relax(lexer*,ghostcell*,double*) override final;
    void WL_relax(lexer*,ghostcell*,slice&,slice&) override final;
    void fifsf_relax(lexer*, ghostcell*, slice&) override final;
    void eta_relax(lexer*,ghostcell*,slice&) override final;
    void um_relax(lexer*,ghostcell*,slice&,slice&,slice&) override final;
    void vm_relax(lexer*,ghostcell*,slice&,slice&,slice&) override final;
	void wm_relax(lexer*,ghostcell*,slice&,slice&,slice&) override final;
	void pm_relax(lexer*,ghostcell*,slice&) override final;
    
    void wavegen_2D_precalc(lexer*,fdm2D*,ghostcell*) override final;
    
    void discharge2D(lexer*,fdm2D*,ghostcell*) override final;
    void waterlevel2D(lexer*,fdm2D*,ghostcell*,slice&) override final;
    void Qin2D(lexer*,fdm2D*,ghostcell*) override final;
	void Qout2D(lexer*,fdm2D*,ghostcell*) override final;
    void inflow2D(lexer*,fdm2D*,ghostcell*,slice&,slice&,slice&,slice&) override final;
	void isource2D(lexer*,fdm2D*,ghostcell*) override final;
    void jsource2D(lexer*,fdm2D*,ghostcell*) override final;
    
    double wave_fsf(lexer*,ghostcell*,double) override final;
    double wave_xvel(lexer*,ghostcell*,double,double,double) override final;
    double wave_yvel(lexer*,ghostcell*,double,double,double) override final;
    double wave_zvel(lexer*,ghostcell*,double,double,double) override final;
    
    
    void ini(lexer*,fdm*,ghostcell*) override final;
    
    void waterlevel_update(lexer*,fdm*,ghostcell*) override final {};
    
    
    // fnpf
    void wavegen_precalc_fnpf(lexer*,fdm_fnpf*,ghostcell*) override final {};
    void ini_fnpf(lexer*,fdm_fnpf*,ghostcell*) override final;
    void inflow_fnpf(lexer*,fdm_fnpf*,ghostcell*,double*,double*,slice&,slice&) override final;
    void ini2D(lexer*,fdm2D*,ghostcell*) override final;
    
    // nhflow
    void wavegen_precalc_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void ini_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void discharge_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void inflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&) override final;
    void rkinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&) override final;
    void rkinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*) override final {};
    void isource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&) override final;
    void jsource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&) override final;
    void ksource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&) override final;
    void fsfinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,slice&) override final;
    void turb_relax_nhflow(lexer*,fdm_nhf*,ghostcell*,double*) override final {};
    
    void vrans_sed_update(lexer*,fdm*,ghostcell*,vrans*) override final;
	
	
private:
    // B 191, B 192: the angle of the tank, its velocity and acceleration (p->tank_rot) at p->simtime
    void rotation(lexer*);
    void read_roll(lexer*,ghostcell*);
    double translation(lexer*,int,double,double,double);
    // the acceleration of a point of the water in the rotating tank, seen from the tank, without gravity: s the distance
    // from the axis along the first axis (x, y), z above it, vs and vz the velocity of the water in the tank
    double rot_s(const double *r, double s, double z, double vz) const {return  r[2]*z + r[1]*r[1]*s + 2.0*r[1]*vz;}
    double rot_z(const double *r, double s, double z, double vs) const {return -r[2]*s + r[1]*r[1]*z - 2.0*r[1]*vs;}

    // the measured roll, tank_motion.dat: time, angle [rad], second derivative of the cubic spline
    std::vector<double> rt,ra,rm;

	double omega_x,omega_y;
	double theta_x,theta_y;
	double dist_x,dist_y,dist_z;
    
    patchBC_interface *pBC;
};

#endif

