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

#ifndef NHFLOW_PJM_CORR_H_
#define NHFLOW_PJM_CORR_H_

#include<vector>
#include"nhflow_pressure.h"
#include"increment.h"

class density;
class solver;
class nhflow_poisson_pcorr;
class patchBC_interface;

using namespace std;

class nhflow_pjm_corr final : public nhflow_pressure, public increment
{

public:

	nhflow_pjm_corr(lexer*, fdm_nhf*, ghostcell*,patchBC_interface*);
	virtual ~nhflow_pjm_corr();

	void start(lexer*,fdm_nhf*,solver*,ghostcell*,ioflow*,slice&,double*,double*,double*,double) override final;
    double* amr_prepare(lexer*,fdm_nhf*,ghostcell*,double) override final;
    void amr_finish(lexer*,fdm_nhf*,ghostcell*,slice&,double*,double*,double*,double) override final;
	void ucorr(lexer*p,fdm_nhf*,slice&,double*,double*,double) override final;
	void vcorr(lexer*p,fdm_nhf*,slice&,double*,double*,double) override final;
	void wcorr(lexer*p,fdm_nhf*,slice&,double*,double*,double) override final;
	void upgrad(lexer*,fdm_nhf*,slice&) override final;
	void vpgrad(lexer*,fdm_nhf*,slice&) override final;
    void wpgrad(lexer*,fdm_nhf*,slice&) override final;
    
    void presscorr(lexer*p,fdm_nhf*,ghostcell*,slice&,double*,double*,double);
    void held_pressure(lexer*,fdm_nhf*,ghostcell*,slice&,double*,double*);     // NHF_SRC_PHELD=2
    
    void rhs(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double);

private:
    void cut_pressure(lexer*, fdm_nhf*, ghostcell*);
    
	double starttime,endtime;
    int check;
	int count, gcval_press;
    bool heldsum=false;                 // NHF_SRC_PHELD=2, set in rhs
    std::vector<int> hnode;             // 1: node between held cells only
    std::vector<double> hpress;
	int gcval_u, gcval_v, gcval_w;
    double val, denom;
    double gamma;
    double *PCORR;
    double *PB;                 // cut faces (X 15 10): the pressure before the increment (cut_pressure)
    
    double dPdx,dPdy,dPdz;
    double dfdx_plus,dfdx_min;
    double dfdy_plus,dfdy_min;
    double PM1,P0,PP1;

    density *pd;
    nhflow_poisson_pcorr *ppois;
    patchBC_interface *pBC;

};

#endif

