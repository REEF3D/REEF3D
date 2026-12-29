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

#ifndef FDM2D_H_
#define FDM2D_H_

#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"slice5.h"
#include"sliceint1.h"
#include"sliceint2.h"
#include"sliceint4.h"
#include"sliceint5.h"
#include"increment.h"
#include"vec2D.h"
#include"matrix2D.h"
#include"looping.h"
#include<iostream>
#include<memory>
#include<vector>

class lexer;
class seastate_sflow;
class met_forcing;
class hydro_sflow;
class slide2D;
class sflow_ice;
class sflow_subgrid;
class sflow_structures;
class sflow_vegetation;
class sflow_transport;

using namespace std;

class fdm2D : public increment
{
public:

    fdm2D(lexer*);

	double gi,gj,gk;
    
    slice4 U,V,W,UH,VH,WH;
    slice4 UA,VA,MX,MY;
    
    slice1 Fx,Fs,Fn,FEx;
    slice2 Fy,Fe,Fw,FEy;
    
    slice1 Ss,Sn;
    slice2 Se,Sw;
    // face states: Vn..Uw, Wn..Ww, WHn..WHw and QUn..QVw only with the options that read them (sflow_memory.h)
    
    slice1 Un,Us;
    slice2 Ue,Uw;
    
    slice1 Vn,Vs;
    slice2 Ve,Vw;
    
    slice1 Wn,Ws;
    slice2 We,Ww;
    
    slice1 UHn,UHs;
    slice2 UHe,UHw;
    
    slice1 VHn,VHs;
    slice2 VHe,VHw;
    
    slice1 WHn,WHs;
    slice2 WHe,WHw;   
    
    // Boussinesq (A 220 4): reconstructed conserved momentum V for the HLL dissipation
    slice1 QUn,QUs;
    slice2 QUe,QUw;
    slice1 QVn,QVs;
    slice2 QVe,QVw;
    

    slice1 ETAs,ETAn;
    slice2 ETAe,ETAw;
    slice1 Ds,Dn;
    slice2 De,Dw;
    slice1 dfx;
    slice2 dfy;
    
    slice4 WL;
    
    
    
    // ---------------------
    slice4 eta,eta_n;
    slice1 P,F;
    slice2 Q,G;
    slice4 H,L;
    slice4 Fext,Gext,Hext;
    slice4 ws;
    slice4 press;
    slice4 eddyv,kin;
	slice1 hx;
	slice2 hy;
	slice4 hp;
    slice4 test;
    slice4 pbh;     // body pressure head press/(rho g) [m] of the X 10 3 pressure patch (<= 0), of the ice floes (A 380)
    std::unique_ptr<slice4> lid;    // X 402 2: the stiffness of the hull on the water, a depth [m] (sixdof_sflow::sflow_hull_rigid); empty: none
    int pbhon = 0;  // 1: pbh in the hydrostatic flux (X 10 3 with X 402 1, A 380)
    slice4 Hs,fs;
    slice1 fx;
    slice2 fy;
    slice4 fz;
    
    slice4 bed,bed0,depth;
    slice4 solidbed,topobed;
    slice5 bednode;
    sliceint5 nodeval;
    sliceint4 breaking; 
    slice4 breaking_print;
    slice4 vb;          // breaking eddy viscosity (A 246 4, sflow_breaking_kb), m2/s
    slice4 cl;          // linear drag of internal waves at a sill (HYDRO R 50 2/3, drag.asc), m/s
    
    sliceint1 wet1,deep1;
    sliceint2 wet2,deep2;
    
    slice4 ks;
    slice4 spiral;      // S 98: the intensity I of the spiral flow from the sediment (S 95), m/s
	
	vec2D xvec,rhsvec;

    // REEF3D::SEASTATE coupling (A 750 1), nullptr otherwise
    seastate_sflow *wave = nullptr;
    
    // depth-averaged suspended load (S 120 > 0, sediment_susp2D): the mass flux of the continuity of the time step,
    // RK-weighted over the stages (sflow_eta::update), and the step it belongs to
    slice1 *FEacc_x = nullptr;
    slice2 *FEacc_y = nullptr;
    int FEacc_step = -1;

    // REEF3D atmospheric forcing (W 200) of this grid, owned by the momentum class (output)
    met_forcing *met = nullptr;

    // REEF3D::HYDRO (R 10, R 20, R 30, R 40, R 50) of level 0, nullptr otherwise
    hydro_sflow *hydro = nullptr;

    // two-layer landslide (W 150): the slide layer under the water, nullptr otherwise
    slide2D *slide = nullptr;

    // ice floes (A 380, sflow_ice.h), nullptr otherwise
    sflow_ice *ice = nullptr;

    // mesh refinement (sflow_amr): the offset of the water surface of the cells below a finer patch at a shoreline from their
    // mean water level plus mean bed (the dry children reach above the water), NaN elsewhere; nullptr without patches
    const double *shore = nullptr;

    // mesh refinement with one time step for all levels (G 7 0): the faces next to finer patches (array index of the cell at
    // their low side; x- and y-faces), whose mass flux is that of the patches after their positivity limiter
    std::vector<int> edgefx, edgefy;

    // the grids of finer patches: the water level of the coarse cell a cell around the patch lies in (pwl, NaN for a copy) and
    // the index of these cells; pwlf: the share of a step in the step of the coarser grid (G 7 1)
    const double *pwl = nullptr;
    std::vector<int> pwlq;
    double pwlf = 1.0;
    // G 7 1: the cells next to finer patches (indices) and the part of their water level that came through the faces next to the
    // patches in the step so far (sflow_amr::mass_hook): the refluxing at its end replaces it with the flux of the patches
    std::vector<int> subq;
    std::vector<double> subi;

    // semi-implicit step: the still water depth of that coarse cell (its bed the mean of its children), NaN elsewhere
    std::vector<double> pdep;

    // subgrid bathymetry (A 237 1, sflow_subgrid.h) and hydraulic structures (A 238 1, sflow_structures.h), nullptr otherwise
    sflow_subgrid *sg = nullptr;
    sflow_structures *struc = nullptr;

    // the discharge of the last step over the outflow side (gcslout) out of the domain, this rank [m3/s], from the
    // continuity (sflow_eta::update, sflow_momentum_SI::eta_update), for the log (ioflow_f::Qout2D); qoset: it is set
    double qoface = 0.0;
    bool qoset = false;

    // vegetation (A 239 1, sflow_vegetation.h) and the transport of substances (A 245 1, sflow_transport.h), nullptr otherwise
    sflow_vegetation *veg = nullptr;
    sflow_transport *trans = nullptr;

    // cells along the open edges whose water level at the edge is above their bed: the water that wets them comes from outside
    // the grid (sflow_eta::wetdry)
    std::vector<int> edgewet;

	matrix2D M;

    double maxF,maxG,maxH,maxK,maxE;
	double inverse,sigT,Ui,Ua,Uo;
	const double cmu;
	
	double t1,t2,t3,t4,t5;
    
};

#endif
