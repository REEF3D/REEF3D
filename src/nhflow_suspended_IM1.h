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

#ifndef NHFLOW_SUSPENDED_IM1_H_
#define NHFLOW_SUSPENDED_IM1_H_

#include"nhflow_suspended.h"
#include"increment.h"
#include"slice4.h"

using namespace std;

class nhflow_suspended_IM1 final : public nhflow_suspended, public increment
{
public:
	nhflow_suspended_IM1(lexer *);
	virtual ~nhflow_suspended_IM1();
	void start(lexer*, fdm_nhf*, ghostcell*, nhflow_scalar_convection*, nhflow_diffusion*, solver*, ioflow*, sediment_fdm*) override final;
    void start_part(lexer*, fdm_nhf*, ghostcell*, nhflow_scalar_convection*, nhflow_diffusion*, solver*, ioflow*, sediment_fdm*, int) override final;
    void balance_sum(lexer*, fdm_nhf*, sediment_fdm*, const std::function<bool(int,int)>&, double*) override final;
    void balance_print(lexer*, ghostcell*, const double*) override final;
	void ctimesave(lexer*, fdm_nhf*) override final;
    double* ckpt_wln() override final {return WLN;}
    int* ckpt_wlini() override final {return &wl_ini;}
    double* ckpt_acc() override final {return acc;}
    
    void suspsource(lexer*,fdm_nhf*,double*,sediment_fdm*);
    void bcsusp_start(lexer*,fdm_nhf*,ghostcell*,sediment_fdm*,double*);
	void clearrhs(lexer*,fdm_nhf*);
    void fillconc(lexer*,fdm_nhf*,ghostcell*,sediment_fdm*);
    void inflow_conc(lexer*,fdm_nhf*,sediment_fdm*);
    int cin_on = 0;
    
    void bed_rate(lexer*, ghostcell*, sediment_fdm*) override final;
    void bed_done(lexer*, sediment_fdm*) override final;

	int gcval_susp;

private:
    void timesource(lexer*, fdm_nhf*, double*);
    void drysave(lexer*, fdm_nhf*, sediment_fdm*);
    double starttime;
    void fill_wvel(lexer*,fdm_nhf*,ghostcell*,sediment_fdm*);
    void settling_fit(lexer*,fdm_nhf*,sediment_fdm*); 
    void diffusion(lexer*,fdm_nhf*);
    double *WVEL;

    // phase-averaged waves (S 110): the fluxes of the suspended load, Eulerian current and asymmetry velocity
    bool wave_flux(lexer*, fdm_nhf*, sediment_fdm*);
    void bed_flux(lexer*, fdm_nhf*, ghostcell*, sediment_fdm*, bool);
    double *FXS=nullptr,*FYS=nullptr;
    slice4 DIVMS;
    double *WLN;    // water depth belonging to the stored concentration (end of the last solve)
    int *WETS;      // columns of the solve: wet and deeper than the film (wet_columns)
    void wet_columns(lexer*, fdm_nhf*);
    int wl_ini;
    
    // exchange with the bed since the last bed update: ED = sum ws (cbe - c_0) dt [m], its mean rate RT,
    // acc[0] the flow time, acc[1] the number of flow steps (checkpoints: raw entry of the grid)
    void exchange_sum(lexer*, fdm_nhf*, sediment_fdm*);
    slice4 ED,RT;
    double acc[2];
    unsigned long long ckid;
    
    // S 147: wave-related mixing of the suspended load (van Rijn 2007), from running statistics of each column:
    // mean and variance of eta and of the near-bed velocity (exponential average over S 148 wave periods);
    // EWB the mixing near the bed (z < delta_s), EWX in the upper half of the column, EWD delta_s
    // phase-averaged waves (S 110): from the wave parameters of the cells, without S 147
    void wavemix(lexer*, fdm_nhf*, ghostcell*, sediment_fdm*);
    void wavemix_mean(lexer*, fdm_nhf*, ghostcell*, sediment_fdm*);
    double wmf;     // factor of eps_w: S 147, 1 with S 110
    double esed(lexer*, fdm_nhf*, int, int, int, double);
    slice4 WEM,WEV,WUM,WUV,WVM,WVV,EWB,EWX,EWD;
    int wm_ini;

    // pick-up under waves that the flow resolves, with the breaking energy in k (A 543): running means of each column
    void breaking_stir(lexer*, fdm_nhf*, sediment_fdm*);
    slice4 BSM,BUM,BUV,BVM,BVV;
    int bs_ini;
    
    int count;
};

#endif
