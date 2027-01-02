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


#ifndef SEDIMENT_FDM_H_
#define SEDIMENT_FDM_H_

#include"sliceint4.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"field4a.h"
#include<vector>

using namespace std;

class sediment_mixture;
class sediment_waves;
class sediment_inflow;

class sediment_fdm
{
public:
    sediment_fdm(lexer*);
	virtual ~sediment_fdm();
    
    // the sediment transport has started (S 41: S 43 flow steps, S 45 seconds or S 47 wave periods): the bed takes
    // the exchange with the suspended load from here on (sediment_exner::susp_ED, nhflow_suspended_IM1::exchange_sum)
    // the bed is at the rigid surface (solids, S 134) when it is less than this above it [m] (round-off)
    static constexpr double rigid_tol = 1.0e-9;

    // the rigid surface below the sediment of the column: the solids of the grid (SFLOW, NHFLOW with S 134 1), the bottom
    // of the grid (CFD); -1.0e10: none
    static double rigid_level(lexer*, int, int);

    static bool started(lexer*);
    
    slice1 P;
    slice2 Q;
    
    slice4 bedzh,bedzh0,bedch,bedsole;
    slice4 vz,dh,reduce;
    slice4 ks,ks_eff;
    slice4 rum,rvm,ru2,rtm; // NHFLOW, ripples (S 28 2, waves resolved): running means of the near-bed velocity and of its square, time they cover
    slice4 rst;             // NHFLOW, ripples: their steepness height/length, 0 without ripples
    slice4 ks_bed,skin;     // NHFLOW: total roughness of the bed and skin friction share of the bed shear stress (S 28 2; else ks_eff, 1)
    slice4 qmean,qlog;      // NHFLOW S 16 10: log law stress over the turbulence term (at most 1) and over tau_eff (else 1)
    slice4 ro;
    
    slice4 tau_eff,tau_crit;
    slice4 shearvel_eff,shearvel_crit;
    slice4 shields_eff, shields_crit;
    
    slice4 alpha,teta,gamma,beta,phi;
    sliceint4 active;
    
    
    sliceint4 bedk;
    slice4 slide_fh;
    
    slice4 qb,qbe,qbs;
    slice4 cbe,cb,cbn,conc;
    // NHFLOW suspended load: rbe, the ratio of the equilibrium concentration of the bottom cell (cbe, cell mean)
    // to the reference concentration c_a at z = a (bedconc_VR); wsx, the exchange velocity of the last
    // suspended solve, E - D = wsx (cbe - c_0), wsx = ws/rbe (hindered with S 127 1)
    // rbf, rbz: the bottom cell seen from the cell above, a node at the height rbz = max(cell centre, a) that
    // carries rbf times the cell mean (the Rouse profile at rbz over its mean), for the flux between the two cells
    // rbu: mean of velocity times concentration over the bottom cell, relative to the product of the two cell means
    slice4 rbe,wsx,rbf,rbz,rbu;
    slice4 ub,vb;   // curvilinear grid (G 50): near-bed velocity of the cells (Cartesian components, sediment_curv)
    // ... the vectors of its faces and cells while they are stored (sediment_curv::store): u, v of the i-faces, the j-faces
    // and the cells, with one layer of cells around the grid
    std::vector<double> cvf[6];
    bool cvon = false;
    slice4 dryd;    // NHFLOW: suspended sediment volume per area of columns that fell dry, deposited at the next bed update
    
    slice4 waterlevel;
    slice4 frx,fry;     // Froude number of the depth-averaged flow, vector (U,V)/sqrt(g h) (SFLOW, NHFLOW; CFD 0)
    slice4 guard;
    slice4 MOB,tau_i;
    slice4 kbr,wvs;   // NHFLOW, waves resolved by the flow: stress of the breaking turbulence at the bed [Pa], share of the waves in the near-bed velocity squared (nhflow_suspended_IM1)
    slice4 tau_x,tau_y;   // signed components of tau_eff (output only, NHFLOW)
    
    double ws;
    
    // grain diameter used by the bedload formulas; S20 for single-fraction runs,
    // set to d_k by sediment_mixture while the bedload of fraction k is evaluated
    double dk;
    
    // multi-fraction bed model (S51>0), nullptr otherwise
    sediment_mixture *pmix;
    
    // SFLOW, NHFLOW: waves in the sediment transport (S 110 > 0), nullptr otherwise
    sediment_waves *pwave = nullptr;
    
    // sediment supply at the inflow (S 129, S 124, sediment_inflow.h)
    sediment_inflow *pinflow = nullptr;
    
    // SFLOW: mean exchange rate E - D of the depth-averaged suspended load since the last bed update
    // (S 120 > 0, sediment_susp2D), nullptr otherwise
    slice4 *edrate = nullptr;
    // NHFLOW: the flow time of the suspended solves since the last bed update (nhflow_suspended_IM1::bed_rate), 0 none:
    // the time the bed takes their exchange over (S 15 4, the morphological factor of the dry deposit). The differences
    // of simtime were those of the previous step: with a variable time step the bed took dt(n-1)/dt(n) of the exchange
    // (S 15 4) and of the sediment of columns that fell dry, and one step only at the first update (S 44 > 1)
    double edtime = 0.0;

};

#endif
