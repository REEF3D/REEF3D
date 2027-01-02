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

#ifndef SFLOW_MOMENTUM_FUNC_H_
#define SFLOW_MOMENTUM_FUNC_H_

#include"sflow_momentum.h"
#include"increment.h"
#include"slice4.h"

class slice;
class ioflow;
class solver2D;
class sixdof;
class sflow_HLL;
class sflow_fsf;
class sflow_signal_speed;
class sflow_reconstruct;
class sflow_diffusion;
class sflow_pressure;
class sflow_forcing;
class sflow_roughness;
class sflow_rheology;
class sflow_boussinesq;
class sflow_amr;
class met_forcing;

using namespace std;

// shared functions of the SFLOW HLL time integrators
// prognostic: WL, UH, VH, WH (cell centres)
// diagnostic: U, V, W (cell centres), P, Q (face velocities), ws, hx, hy, hp
//
// SSP Runge-Kutta stage:  q_out = a*q_n + (1-a)*(q_s + dt*L(q_s)),  alpha = 1-a

class sflow_momentum_func : public sflow_momentum, public increment
{
public:
	sflow_momentum_func(lexer*, fdm2D*, ghostcell*, sflow_HLL*, sflow_signal_speed*, sflow_reconstruct*, 
                        sflow_diffusion*, sflow_pressure*, solver2D*, solver2D*, ioflow*, sflow_fsf*, sflow_forcing*, sixdof*);
	virtual ~sflow_momentum_func();
    static void io_faces(lexer*, fdm2D*);     // P, Q of the in- and outflow faces (Qin2D, Qout2D)
    
    void ini(lexer*, fdm2D*, ghostcell*) override final;
    void device_fields(lexer*, fdm2D*, ghostcell*) override final;
    void stage(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&, slice&, slice&, slice&, slice&, double, int, bool);
    
    // second part of a stage, after the non-hydrostatic pressure: velocities, relaxation zones
    void stage_finish(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&);
    void stage_rest(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&, double, int, bool);
    void bous_prepare(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&);
    
    // mesh refinement: the stage of a patch stops before the non-hydrostatic pressure, which
    // is solved on all grids together; the arguments of that call are kept here
    bool nh_defer = false;
    slice *nhUH=nullptr, *nhVH=nullptr, *nhWH=nullptr, *nhWL=nullptr, *nhUn=nullptr, *nhVn=nullptr;
    double nh_alpha = 0.0;
    
    // Boussinesq (A 220 4) on a refined patch: the stage stops after the rows of the u_a line
    // systems (bous_prepare); sflow_amr::bous_solve solves u_a on the leaf cells of all levels
    // when the level-0 stage has its rows, and continues the patch stages with bous_resume.
    // The pointers above hold the stage output.
    bool bous_defer = false;
    sflow_amr *bous_amr = nullptr;      // level 0 with mesh refinement: the composite u_a solve
    void bous_resume(lexer*, fdm2D*, ghostcell*);
    sflow_boussinesq *boussinesq() {return pbous;}
    
    void reconstruct(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&);
    void velcalc(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&, int);
    void ghostcells(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&, slice&);
    void face_velocities(lexer*, fdm2D*, ghostcell*, slice&);
    void inflow(lexer*, fdm2D*, ghostcell*, ioflow*);
    
	void irhs(lexer*, fdm2D*);
	void jrhs(lexer*, fdm2D*);
	void krhs(lexer*, fdm2D*);
    void clearrhs(lexer*, fdm2D*);
    
	int gcval_u, gcval_v, gcval_w;
    int gcval_uh, gcval_vh, gcval_wh;
    int gcval_eta;
    int inflow_flag, outflow_flag;
    int nhp;     // non-hydrostatic pressure (A 220 1-3)
    int bous;    // Boussinesq equations (A 220 4)
    double starttime;
    
protected:
    sflow_HLL *phll;
    sflow_signal_speed *pss;
    sflow_reconstruct *precon;
	sflow_diffusion *pdiff;
	sflow_pressure *ppress;
	solver2D *psolv;
    solver2D *ppoissonsolv;
	ioflow *pflow;
	sflow_fsf *pfsf;
    sflow_forcing *psfdf;
    sixdof *p6dof;
    sflow_roughness *prough;
    sflow_rheology *prheo;
    sflow_boussinesq *pbous;
    met_forcing *pmet = nullptr;     // atmospheric forcing (W 200)
    
    slice4 UHDIFF,VHDIFF,WHDIFF;
    slice4 Un,Vn,etaS;
    slice4 zeta;
    
    // bed friction factor of the stage (A 218 1), 1/(1 + dt gamma)
    slice4 fric;
    
protected:
    // S 98 (sflow_momentum_SI::stage_rhs as well)
    void spiral_source(lexer*, fdm2D*, ghostcell*, slice&, int);   // S 98: dispersion of the main-flow momentum by the spiral flow
    void spiral_intensity(lexer*, fdm2D*, ghostcell*, slice&);     // S 98 on a fixed bed: the intensity with adaptation
    std::vector<double> spm;                           // S 98: the dispersion tensor of the cells (xx, xy, yy)
    std::vector<double> spie, spcx, spcy;              // S 98 fixed bed: the equilibrium intensity, the upwind coefficients

    // the velocities of the boundary ghost cells from the cells (vel_bc; SFLOW on a device: sflow_momentum_SI::device_edges)
    void ghost_velocities(lexer*, fdm2D*, ghostcell*);

public:
    bool spiral_lag = true;                            // S 98 fixed bed: the adaptation of the intensity (refined patches: off)
protected:

private:
    int q;
    int gd = 3;     // ghost depth of the current boundary entry: the solid depth, column [2] of gcbsl4 (gcb_seed)
    int ghost_depth(lexer*, int);
    int df_iter = 0;
    bool df_finalize = false;
    bool bous_solved = false;
    
    void mpi4(lexer*, ghostcell*, slice&);
    void vel_bc(lexer*, fdm2D*, ghostcell*, slice&, slice&, slice&);
    
    void mirror(lexer*, slice&, int, double);
    void wall_bc(lexer*, slice&, slice&, slice&, int);   // free-slip wall of boundary cell (i,j), side cs
    void neumann(lexer*, slice&, int);
    void outflow_clip(lexer*, slice&, slice&, int);    // outflow ghost cells of boundary cell (i,j), side cs: no backflow
    void film_edge(lexer*, fdm2D*, slice&, slice&, slice&);     // ghost velocities of a cell at the film beside a patch with a water level
};

#endif
