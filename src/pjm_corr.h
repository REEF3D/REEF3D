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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef PJM_CORR_H_
#define PJM_CORR_H_

#include"pressure.h"
#include"pressure_reference.h"
#include"field4.h"
#include<vector>

class heat;
class concentration;
class density;
class face_density;
class pjm_corr_device;

using namespace std;

class pjm_corr final : public pressure, public pressure_reference
{

public:

	pjm_corr(lexer*, fdm*, ghostcell*, heat*&, concentration*&);
	virtual ~pjm_corr();

	void start(fdm*,lexer* p, poisson*, solver*, ghostcell*, ioflow*, field&, field&, field&,double) override final;
    void ini(lexer*,fdm*,ghostcell*) override final;
    void amr_prepare(lexer*,fdm*,poisson*,ghostcell*,field&,field&,field&,double);
    void amr_finish(lexer*,fdm*,ghostcell*,field&,field&,field&,double);
	void rhs(lexer*,fdm*,ghostcell*,field&,field&,field&,double);
	void vel_setup(lexer*,fdm*,ghostcell*,field&,field&,field&,double);
    void presscorr(lexer*p,fdm *a,field&,field&,field&,field&, double);
	void ucorr(lexer*p,fdm*,field&,double) override final;
	void vcorr(lexer*p,fdm*,field&,double) override final;
	void wcorr(lexer*p,fdm*,field&,double) override final;
	void upgrad(lexer*,fdm*,slice&,slice&) override final;
    bool pgrad_arrays(lexer*,fdm*,const double*&,const double*&,const double*&) override final;
    bool pgrad_level_set(lexer*) override final;
    bool device_projection(lexer*) override final;
	void vpgrad(lexer*,fdm*,slice&,slice&) override final;
    void wpgrad(lexer*,fdm*,slice&,slice&) override final;

    field4 pcorr;
    field4 pn;
    std::vector<double> comp_k;    // W 32: the compressibility kappa of every row of the last assembly (0: incompressible; cfd_amr, the synchronisation of G 7 1)

private:
    void comp_ini(lexer*);
    void comp_terms(lexer*,fdm*,field&,field&,field&,double);
    double comp_weight(double);

	double starttime,endtime;
    double comp_a,comp_r,comp_W,epsi,hn;
    double cstage,fac_t,fac_c,wt,pabs,kappa,uc,vc,wc,ugradp;
	int count, gcval_press;
	int gcval_u, gcval_v, gcval_w;
	
    
    density *pd;

    // the face densities of this grid, for its projection and its pressure gradient (face_density.h)
    face_density &facedens;

    // by columns (pjm_corr_rows.cpp)
    bool gradient_rows(lexer*,fdm*,int c,field&);
    bool correct_rows(lexer*,fdm*,int c,field&,double);
    void divergence_rows(lexer*,fdm*,field&,field&,field&,double);
    std::vector<double> drow;

    // N 60: the projection on the device (pjm_corr_device.h); false: the projection of the host
    bool device_start(fdm*,lexer*,poisson*,ghostcell*,field&,field&,field&,double);
    pjm_corr_device *pdev = nullptr;
    bool pdevoff = false;
};



#endif

