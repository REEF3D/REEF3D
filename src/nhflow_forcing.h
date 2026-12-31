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

#ifndef NHFLOW_FORCING_H_
#define NHFLOW_FORCING_H_

#include"nhflow_geometry.h"
#include"slice4.h"
#include"vtp3D.h"
#include<memory>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;
class sixdof;
class mooring;
class fsi;
class dem;
class human_coupling;
class coral_rodtree_link;
class coral_fem_link;
class nhflow_pressure;
class solver;
class ioflow;
class nhflow_momentum_func;

using namespace std;

class nhflow_forcing : public nhflow_geometry, private vtp3D
{
public:
	nhflow_forcing(lexer*, fdm_nhf*, ghostcell*);
	virtual ~nhflow_forcing();
    
    void forcing(lexer*, fdm_nhf*, ghostcell*, sixdof *p6dof, 
                 int, double, double*, double*, double*, slice&, bool);
                 
    void reforcing(lexer*, fdm_nhf*, ghostcell*, sixdof *p6dof, 
                 int, double, double*, double*, double*, slice&, bool);
    
    // pressure projection of a RK stage, repeated for strongly coupled membranes (nhflow_momentum_func::phase_P)
    void projection(lexer*, fdm_nhf*, ghostcell*, sixdof*, nhflow_pressure*, solver*, ioflow*, nhflow_momentum_func*,
                 int, double, double*, double*, double*, slice&);
    
    void solid_forcing(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    void forcing_ini(lexer*, fdm_nhf*, ghostcell*);
    // FEM strong coupling (Z 30, coupling option 'strong'): around the momentum step of the
    // driver; fem_step_redo true: the momentum step is to be repeated
    void fem_step_begin(lexer*, fdm_nhf*, ghostcell*);
    bool fem_step_redo(lexer*, fdm_nhf*, ghostcell*);
        
    void reset(lexer*, fdm_nhf*, ghostcell*);
    
    double Hsolidface(lexer*, fdm_nhf*, int, int, int);

    // DEM coupling, set by the NHFLOW driver
    dem *pdem = nullptr;

    // people in the flood (Z 50), set by the NHFLOW driver
    human_coupling *phuman = nullptr;
    
    // DLM
    void dlm_forcing(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    void dlm_forcecalc(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    void dlm_forcing_ini(lexer*, ghostcell*);
    double kernel(const double&);
    
private:
    // the open cell faces of the fixed solids in the explicit schemes (nhflow_forcing_open.cpp, d->openfix)
    void open_faces_ini(lexer*, fdm_nhf*, ghostcell*);
    void open_faces_forcing(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*);
    bool open_faces_solid(lexer*, int, int);
    bool openlate = false;
    std::shared_ptr<slice4> openS, openB;       // distance of the columns to the solid, open part of the columns
    
    double *FX,*FY,*FZ;
    double *CUH=nullptr,*CVH,*CWH,*CU,*CV,*CW,*CP;     // projection: predicted state for the coupling iterations
    slice4 fe;
    double starttime;
    
    double H,Ht, uf, vf, wf, ef;
    double efc;
	double nx, ny, nz,norm ;
	double phival_sf;
    double dirac;
    
    // DLM
    double *EL_L,*EL_dx;
    double **EL_X,**EL_Y,**EL_Z,**EL_V;
    double **EL_FX,**EL_FY,**EL_FZ;
    int **EL_f;
    
    int Ne,Np;
    int ii,jj,kk;
    int gcval_eta;
    double dx,dy,dz;
    double D,dist;
    
    int gcval_u, gcval_v, gcval_w;
    int gcval_uh, gcval_vh, gcval_wh;
    
    // flexible rod trees (Z 20)
    coral_rodtree_link *prodtree;

    // FEM solid structures (Z 30)
    coral_fem_link *pfem;
};

#endif
