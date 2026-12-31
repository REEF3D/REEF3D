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

#ifndef DRIVER_H_
#define DRIVER_H_

#include<functional>
#include"increment.h"

class field;
class sound_cfd;
class rheology_cfd_3phase;
class printer;
class initialize;
class diffusion;
class fdm;
class fdm2D;
class fdm_fnpf;
class fdm_nhf;
class lexer;
class momentum;
class ioflow;
class pressure;
class poisson;
class convection;
class turbulence;
class solver;
class ghostcell;
class timestep;
class freesurface;
class reini;
class sediment;
class bedload;
class reinitopo;
class potential;
class heat;
class benchmark;
class sixdof;
class dem;
class human_coupling;
class fsi;
class vrans;
class expdata;
class concentration;
class fnpf;
class fnpf_ice;
class fnpf_amr;
class nhflow_amr;
class nhflow_longrun;
class cfd_amr;
class fnpf_iwave;
class nhflow_fsf;
class nhflow_convection;
class nhflow_scalar_convection;
class nhflow_signal_speed;
class nhflow_reconstruct;
class nhflow_fsf_reconstruct;
class nhflow_turbulence;
class reefrun_ckpt;
class nhflow_pressure;
class nhflow_diffusion;
class nhflow_forcing;
class nhflow_potential;
class vrans_nhflow;
class sflow;
class seastate;
class fnpf_timestep;
class nhflow_timestep;
class patchBC_interface;
class nhflow;
class multiphase;
class nhflow_momentum;
class nhflow_particle;
class pic;
class particle_base;
class coral_reef3d;
class surfer_coupling;
class soil_stress;

#include<iostream>
#include<fstream>
#include<iomanip>
#include<vector>
#include<string>

using namespace std;

class regression_dump;

class driver : public increment
{
public:

	driver(int&,char**);
	virtual ~driver();
    
    
    void cfd_driver();
    void nhflow_driver();
    void fnpf_driver();
    void sflow_driver();
    void coral_ini();
    void seastate_driver();
    
	void loop_cfd(fdm*);
    void loop_nhflow();
    void loop_fnpf();
    
	void logic_cfd();
    void logic_fnpf();
    void logic_nhflow();
    
    void patchBC_logic();
    
	void driver_ini_cfd();
    void driver_ini_nhflow();
    void driver_ini_fnpf();
    // checkpoints of FNPF and NHFLOW on any decomposition (P 48, I 45) and the rebalance (G 46):
    // the hooks of the modules (driver_ckpt.cpp) for the run part (reefrun_ckpt.h)
    void ckpt_read();
    std::string ckpt_unsupported();
    // thin walls in the water of NHFLOW (membranes X 330, walls of coral.txt): their fields on the grid, written or read
    void ckpt_walls(const std::function<void(const char*,char,double*)>&, bool restore);
    reefrun_ckpt& ckpt();
    reefrun_ckpt *rck = nullptr;
    
	void log_ini();
	void mainlog(lexer*);
	void maxlog(lexer*);
    void volumelog(lexer*);
	void solverlog(lexer*);
    
	void makegrid(lexer*,ghostcell*);
	void makegrid_cds();
    void makegrid2D(lexer*,ghostcell*);
    void makegrid2D_basic(lexer*,ghostcell*);
    void makegrid2D_cds(lexer*,ghostcell*,fdm2D*);
    void makegrid_sigma(lexer*,ghostcell*);
    void makegrid_sigma_cds(lexer*,ghostcell*);  
    
    void stop(lexer*,fdm*,ghostcell*);

	printer* pprint;
    regression_dump* preg;
	initialize* pini;
    cfd_amr* pcfdamr = nullptr;     // CFD mesh refinement (G 1 > 0, G 15)
	diffusion* pdiff;
	diffusion* pturbdiff;
	diffusion* pconcdiff;
	diffusion* psuspdiff;
	fdm* a;
    fdm2D* b;
    fdm_fnpf *c;
    fdm_nhf *d = nullptr;     // built after the check of the checkpoints (P 48) in the constructor
	lexer* p;
	momentum* pmom;
	ioflow* pflow;
	pressure* ppress;
	poisson* ppois;
	convection* pconvec;
	convection* pturbdisc;
	convection* pfsfdisc;
    convection* pmpconvec;
	convection* pconcdisc;
    convection* pheatdisc;
	turbulence* pturb;
	solver* psolv;
	solver* ppoissonsolv;
    solver* plapsolv;
	ghostcell* pgc;
	timestep* ptstep;
	freesurface* pfsf;
	reini* preini;
	sediment* psed;
	reinitopo* preto;
    reinitopo* preso;
	heat* pheat;
	potential* potflow;
	benchmark* pbench;
	fsi* pfsi;
	vrans* pvrans;
	expdata *pdata;
	concentration *pconc;
    fnpf *ppfsg;
    fnpf_ice *pfice = nullptr;
    fnpf_amr *pfamr = nullptr;
    coral_reef3d *pcoral = nullptr;   // REEF3D::CORAL structural solver (Z 40)
    surfer_coupling *psurf = nullptr;   // surfers on the waves of NHFLOW (Z 60)
    soil_stress *psoil = nullptr;     // REEF3D::CFD soil stress model (S 200)
    rheology_cfd_3phase *p3ph = nullptr;   // REEF3D::CFD three-phase slide model (W 140)
    sound_cfd *psound = nullptr;           // REEF3D::CFD underwater sound (W 60)
    std::vector<double> coral_ckpt;   // its state from the checkpoint (I 45 1), until coral_ini
    nhflow_amr *pnhfamr = nullptr;
    nhflow_longrun *plongrun = nullptr;
    fnpf_iwave *piw = nullptr;
    nhflow_fsf *pnhfsf;
    sflow *psflow;
    seastate *pseastate = nullptr;
    fnpf_timestep *pftstep;
    patchBC_interface *pBC;
    nhflow *pnhf;
    nhflow_convection *pnhfconvec;
    nhflow_scalar_convection *pnhfscalarconvec;
    nhflow_signal_speed *pss;
    nhflow_reconstruct *precon;
    nhflow_pressure *pnhpress;
    nhflow_turbulence *pnhfturb;
    nhflow_diffusion *pnhfdiff,*pnhfturbdiff; 
    nhflow_potential *pnhfpot;
    multiphase *pmp;
    nhflow_timestep *pnhfstep;
    nhflow_momentum *pnhfmom;
    nhflow_particle *pnhfpart;
    nhflow_forcing *pnhfdf;
    vrans_nhflow *pnhfvrans;
    sixdof *p6dof;
    dem *pdem;
    human_coupling *phuman = nullptr;
    pic *ppic = nullptr;   // PIC particles of the CFD free surface flow (F 81)
    turbulence *pturbcfd;

private:
    double starttime, endtime;
    ofstream mainlogout;
    ofstream versionlogout;
    ofstream maxlogout;
    ofstream vollogout;
    ofstream solvlogout;
	
	double nom,val;
    char version[100];
};

#endif
