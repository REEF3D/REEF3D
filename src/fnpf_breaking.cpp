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

#include"fnpf_breaking.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"breaking_crest3d.h"

fnpf_breaking::fnpf_breaking(lexer *p, fdm_fnpf *c, ghostcell *pgc) : bx(p), by(p), eta_t(p), t_break(p), B_coeff(p),
                 S_local(p), b_strength(p), c_phase(p), k_local(p), L_break(p), B_ramp(p), brk_flag(p),k_smooth(p),vb_brk(p),
                 wdband(p), bt_us(p), bt_vs(p), bt_pa(p), bt_et(p), bt_zone(p)

{
    count_n = 0;        // step of the last reset of the breaking flags (breaking_baquet_wd)
    
    // Default parameter values
    eta_I    = 0.65;    // onset threshold coefficient
    eta_F    = 0.15;    // cessation threshold coefficient
    delta_b  = 1.2;     // mixing length coefficient
    T_star   = 5.0;     // ramp-up time coefficient
    alpha_eta = 0.0;    // KFSBC dissipation (0 = off)
    
    
    // Default parameters
    a_coeff       = 0.5;
    S0            = 0.08;
    alpha_L       = 0.35;
    T_star        = 3.0;
    alpha_eta     = 0.0;
    vb_max      = 10.0;
    eta_t_thresh  = 0.0;
    steep_method   = 2;
    cspeed_method  = 1;
    
    SLICELOOP4
    {
        c->vb(i,j)       = 0.0;
        S_local(i,j)    = 0.0;
        b_strength(i,j) = 0.0;
        c_phase(i,j)    = 1.0;
        k_local(i,j)    = 0.01;
        L_break(i,j)    = 1.0;
        B_ramp(i,j)     = 0.0;
        t_break(i,j)    = -1.0e20;
        eta_t(i,j)      = 0.0;
        brk_flag(i,j)   = 0;
        vb_brk(i,j)     = 0.0;
    }

    pgc->gcsl_start4(p, c->vb, 1);
    pgc->gcsl_start4(p, S_local, 1);
    pgc->gcsl_start4(p, c_phase, 1);
    pgc->gcsl_start4(p, k_local, 1);


    ini_done = 0;
    
    
    
    dist3=0.0;
    
    if(p->A341>0.0 && p->j_dir==0)
    dist3=p->A341*(p->DXD);
    
    if(p->A341>0.0 && p->j_dir==1)
    dist3=p->A341*0.5*(p->DXD+p->DYD);
    
    if(p->A342>0.0)
    dist3=p->A342;
}

fnpf_breaking::~fnpf_breaking()
{
    delete bt;
    delete bt_sv;
    delete sv_pa;
    delete sv_tb;
    delete sv_br;
    delete hj;
}

// A hull that slams into the water (the flared bow of a ship that pitches down) throws up a jet at the waterline. It
// breaks up into spray; the potential flow has it in the one column next to the hull, where the term w^2/2 of the dynamic
// condition feeds it: the faster the water rises, the more potential, a value that goes to infinity in a finite time
// (21 m yacht, 0.3 m cells: w = 10, 17, 31 m/s in three steps, then 8 m of water and a matrix without a diagonal).
// The vertical velocity at the surface of a column next to a body column is limited to
//     w_1 = max( sqrt(2 g 4 dx), 2 |w| three cells away ),
// a jet that rises by four cells above the surface around it, or a run-up that the grid resolves, and to
//     w_2 = 2.8 C
// around the vertical velocity of the water ahead where that is more than the first term of w_1: the jet of a hull that
// enters the water, or of a wave that rises against it. C is the speed of its waterline over the water ahead
// (fnpf_6DOF::waterline_speed). The root of the spray runs 1.4 times faster than that (similarity solution of a wedge of
// 30 deg, Zhao & Faltinsen 1993), and the water leaves the root with twice its speed. w_1 alone took half of the load of
// such a slam. The water three cells away does not count then: the jet would feed itself through it
void fnpf_breaking::hull_jet(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(p->X10<=0 || c->FBF==nullptr)
    return;
    
    if(hj==nullptr)
    hj = new slice4(p);
    
    slice4 &w = *hj;
    
    SLICELOOP4
    w(i,j) = c->Fz(i,j);
    
    pgc->gcsl_start4(p,w,1);
    
    auto hull = [&](int ii, int jj) {return c->FBF[(ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + p->knoz-p->kmin]>0.5;};
    const int nj = p->j_dir==1 ? 1 : 0;
    
    SLICELOOP4
    if(p->wet[IJ]==1 && !hull(i,j))
    {
        const double dx = nj==1 ? MAX(p->DXN[IP],p->DYN[JP]) : p->DXN[IP];
        double wmax = sqrt(8.0*fabs(p->W22)*dx);
        
        if(fabs(w(i,j))<=wmax)
        continue;
        
        bool next=false;
        for(int m=-1; m<=1; ++m)
        for(int n=-nj; n<=nj; ++n)
        next = next || hull(i+m,j+n);
        
        if(!next)
        continue;
        
        // the hull within two columns (it may cut the next one above the last whole cell)
        double q=0.0, s=0.0, u=0.0;
        if(c->hullq)
        for(int m=-2; m<=2; ++m)
        for(int n=-2*nj; n<=2*nj; ++n)
        {
            q += (*c->hullq)(i+m,j+n);
            s += (*c->hulls)(i+m,j+n);
            u += (*c->hullw)(i+m,j+n);
        }
        
        if(2.8*q>wmax*s)
        {
        c->Fz(i,j) = MAX(MIN(w(i,j),(u+2.8*q)/s),(u-2.8*q)/s);
        continue;
        }
        
        for(int m=-3; m<=3; ++m)
        for(int n=-3*nj; n<=3*nj; ++n)
        if((abs(m)==3 || abs(n)==3) && p->flagslice4[(i+m-p->imin)*p->jmax + (j+n-p->jmin)]>0 && !hull(i+m,j+n))
        wmax = MAX(wmax,2.0*fabs(w(i+m,j+n)));
        
        c->Fz(i,j) = MAX(MIN(w(i,j),wmax),-wmax);
    }
}

void fnpf_breaking::breaking(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &eta_n, slice &Fifsf, double alpha)
{
    if(p->A350==1)
    breaking_baquet_wd(p, c, pgc, eta, eta_n, Fifsf, alpha);
    
    if(p->A350==2)
    breaking_kennedy(p, c, pgc, eta, eta_n, Fifsf, alpha);
    
    if(p->A350==3)
    breaking_romero(p, c, pgc, eta, eta_n, Fifsf, alpha);
    
    if(p->A350==4 || p->A350==5)
    breaking_barthelemy(p, c, pgc, eta, eta_n, Fifsf, alpha);
}

