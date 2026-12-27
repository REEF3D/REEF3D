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

#ifndef SEDIMENT_BEDSHEAR_H_
#define SEDIMENT_BEDSHEAR_H_

#include"norm_vec.h"
#include"slice4.h"

class lexer;
class fdm;
class fdm_nhf;
class ghostcell;
class sediment_fdm;
class turbulence;
class sliceint;

using namespace std;

class bedshear :  public norm_vec
{
public:
    bedshear(lexer*,turbulence*);
    virtual ~bedshear();

    // checkpoints (P 48, I 45): the scalars of the wave-averaged bed shear (S 16 9)
    double* ckpt_tw_old() {return &tw_old;}
    double* ckpt_tw_dt() {return &tw_dt;}
    int* ckpt_tw_count() {return &tw_count;}

	void taubed(lexer*, fdm*,ghostcell*,sediment_fdm*);
	void taucritbed(lexer*, fdm*,ghostcell*,sediment_fdm*);
    
    void taubed(lexer*, fdm_nhf*, ghostcell*, sediment_fdm*);
    void taucritbed(lexer*, fdm_nhf*, ghostcell*, sediment_fdm*);
    
    void taubed(lexer*, fdm2D*,ghostcell*,sediment_fdm*);
    void taucritbed(lexer*, fdm2D*,ghostcell*,sediment_fdm*);

	const double kappa;
    
    // bed shear stress of the bed column (i,j) from the flow above the bed level set, shared by the Eulerian
    // bed shear stress (S 16 10) and the CPM bedload layer (Q 58): log law at the first cell centre at least
    // half a cell above the bed, or href cells above the bed (href > 0); kmode 0: log law, 1: max(log law, 0.3 rho k),
    // 2: two velocity scales sqrt(log law * 0.3 rho k) (rough-wall Launder-Spalding wall function), with k at
    // 3.5 d50 above the wall of the fluid at the bed (the reference cell where the first fluid cell centre lies higher); returns
    // false if the column has no fluid cell above the bed.
    // wall 1: the distance of the log law is measured from the face under the first fluid cell (topo >= 0 at its
    // centre), the wall of the k-omega wall law of the fluid at the direct-forcing bed; wall 0: from the bed level set
    // kref 1: k of the k term at the reference height href, linear as the velocity (the CPM grid of the mesh
    // refinement where its fluid is interpolated from a coarser grid: the first cell of that grid), else at 3.5 d50
    static bool column_tau(lexer*, fdm*, turbulence*, int i, int j, double zbed, double ks, double href, int kmode,
                           double rho, double &tx, double &ty, double &hcell, bool &rest, int wall=0, int kref=0);

    // the same for the NHFLOW sigma grid (S 16 10): the first cell centre is half a cell above the bed, href > 0
    // takes the log law href cells of the first cell above the bed (at most half the water depth)
    static bool column_tau(lexer*, fdm_nhf*, int i, int j, double ks, double href, int kmode,
                           double rho, double &tx, double &ty);

    // the closure of column_tau: rho (u / u+)^2 with u+ = ln(30 z_r/k_s)/kappa at the reference height z_r,
    // kmode 0: log law, 1: max(log law, 0.3 rho k), 2: sqrt(log law * 0.3 rho k)
    static double tau_logk(double um, double zr, double ks, double kin, int kmode, double rho);
    
    // rough-wall log law u/u* = ln(30 z/ks)/kappa, with z0 = ks/30 clamped so that u+ >= 1/kappa
    // (as the NHFLOW wall drag): no singular shear stress when z approaches ks/30 in thin water
    double waterdepth(lexer*, fdm*, sediment_fdm*);
    double uplus(double z, double ks) const
    {
    double r = 30.0*z/(ks>1.0e-12?ks:1.0e-12);
    return (1.0/kappa)*log(r>2.718281828459045?r:2.718281828459045);
    }
    
    // S 28 2 (NHFLOW): the flow has the total roughness ks_f of the bed (B 50, B 58: grains and bedforms), the sediment
    // the grain roughness ks_g (S 21 d50). The grains feel the share mu = (C/C')^2 of the total bed shear stress, with
    // C = 18 log10(12 h/ks_f) and C' = 18 log10(12 h/ks_g) of the local depth (van Rijn 1984, 1993); 1 where the flow
    // is not rougher than the grains
    static double skin_share(double h, double ksf, double ksg)
    {
    if(!(ksf>ksg) || !(ksg>0.0))
    return 1.0;

    // log >= 1 in thin water, as uplus
    const double cf = log(MAX(12.0*h/ksf,2.718281828459045));
    const double cg = log(MAX(12.0*h/ksg,2.718281828459045));

    return MIN((cf*cf)/(cg*cg),1.0);
    }

    // S 16 9: wave friction bed shear stress 0.5 rho fw |u|^2 of the near-bed velocity sample (u,v)
    double tau_wave(lexer*, double, double, double, double);
    void tau_wave_step(lexer*);
    
    // S 16 9 with S 59 1: wave and current bed shear stress after Soulsby (1997, DATA13), from the same sample
    // (u,v) at the height zs above the bed: current from its running mean (log law at zs), waves from tau_wave
    double tau_wave_current(lexer*, double, double, double, double, double);


private:
    turbulence *pturb;
    double tau,tauc;
    double u_abs,u_plus,dist;
    double nx,ny,nz,norm;
    double xip,yip,zip;
    double uvel,vvel,wvel;
	double kinval;
    double scale;
    
    // S 16 9: running mean of the sample (current part), oscillatory part of the previous call and its
    // amplitude, for A = Uhat T/2pi
    slice4 uw_mean,vw_mean,uw_old,vw_old,uw_hat;
    double tw_old,tw_dt;
    int tw_count;
    
    // S 59: time derivative of the oscillatory part (phase lead) and fw of the last tau_wave call
    slice4 uw_dt,vw_dt;
    double tw_fw;
    
    // S 37 1 (NHFLOW): acceleration of the bottom-layer velocity between two calls (bed_acceleration)
    void bed_acceleration(lexer*, fdm_nhf*);
    slice4 ua_old,va_old,ua_dt,va_dt;
    double ta_old;
    int ta_count;
};

#endif
