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

#include"nhflow_suspended_IM1.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"sediment_inflow.h"
#include"nhflow_scalar_convection.h"
#include"nhflow_diffusion.h"
#include"ioflow.h"
#include"solver.h"
#include"sediment_fdm.h"
#include"sediment_waves.h"
#include"seastate_nhflow.h"
#include"ckpt_registry.h"
#include"nhflow_breaking_profile.h"
#include"nhflow_curv.h"
#include<utility>

nhflow_suspended_IM1::nhflow_suspended_IM1(lexer* p) : ED(p),RT(p),WEM(p),WEV(p),WUM(p),WUV(p),WVM(p),WVV(p),EWB(p),EWX(p),EWD(p),BSM(p),BUM(p),BUV(p),BVM(p),BVV(p),DIVMS(p)
{
	gcval_susp=60;

    p->Darray(WVEL,p->imax*p->jmax*(p->kmax+2));
    p->Darray(WLN,p->imax*p->jmax);
    p->Iarray(WETS,p->imax*p->jmax);
    wl_ini=0;
    
    SLICEBASELOOP
    ED(i,j)=RT(i,j)=0.0;
    
    SLICEBASELOOP
    WEM(i,j)=WEV(i,j)=WUM(i,j)=WUV(i,j)=WVM(i,j)=WVV(i,j)=EWB(i,j)=EWX(i,j)=EWD(i,j)=0.0;
    wm_ini=0;
    wmf=p->S147;

    SLICEBASELOOP
    BSM(i,j)=BUM(i,j)=BUV(i,j)=BVM(i,j)=BVV(i,j)=0.0;
    
    acc[0]=acc[1]=0.0;
    ckid = ckpt_registry::add_raw(p,acc,2,false);
}

nhflow_suspended_IM1::~nhflow_suspended_IM1()
{
    ckpt_registry::remove(ckid);
}

void nhflow_suspended_IM1::start(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_scalar_convection *pconvec, nhflow_diffusion *pdiff, solver *psolv, ioflow *pflow, sediment_fdm *s)
{
    start_part(p,d,pgc,pconvec,pdiff,psolv,pflow,s,0);
    start_part(p,d,pgc,pconvec,pdiff,psolv,pflow,s,1);

    // sediment balance (every P 12 steps)
    if(p->count%p->P12==0)
    {
    double v[4]={0.0,0.0,0.0,0.0};
    balance_sum(p,d,s,nullptr,v);
    balance_print(p,pgc,v);
    }
}

// the step in parts, for the blocks of a multi-block grid (nhflow_amr_susp.cpp): 0 the system of the grid up to the
// call of the solver, 1 the rest of the step with the solution in d->CONC
void nhflow_suspended_IM1::start_part(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_scalar_convection *pconvec, nhflow_diffusion *pdiff, solver *psolv, ioflow *pflow, sediment_fdm *s, int part)
{
    if(part==0)
    {
    starttime=pgc->timer();
    wet_columns(p,d);
    pconvec->wet_mask(WETS);
    drysave(p,d,s);
    clearrhs(p,d);
    wavemix(p,d,pgc,s);
    breaking_stir(p,d,s);
    fill_wvel(p,d,pgc,s);
    inflow_conc(p,d,s);

    // the horizontal fluxes of the sediment differ from those of the water: phase-averaged waves (S 110) and the
    // profiles in the bottom cell
    bed_flux(p,d,pgc,s,wave_flux(p,d,s));

    std::swap(d->FEx,FXS);
    std::swap(d->FEy,FYS);

    pconvec->start(p,d,d->CONC,4,d->U,d->V,WVEL);

    std::swap(d->FEx,FXS);
    std::swap(d->FEy,FYS);
    
    // diffusion: conservative for D*C, on curvilinear grids (G 50) with the face vectors of the grid
    // the mixed terms read the cells across the corners of the partitions
    if(p->geo_curv==1)
    pgc->start4V_edges(p,d->CONC);

    diffusion(p,d);
    settling_fit(p,d,s);
	suspsource(p,d,d->CONC,s);
	timesource(p,d,d->CONC);
    bcsusp_start(p,d,pgc,s,d->CONC);
    
    // stopping criterion of the solve: N 43 (1e-5) is an absolute residual in 1/s per cell, far above the
    // concentrations of a suspended load (1e-5 to 1e-2); with it the solve stops after one iteration and leaves
    // an error of 1e-4 of the suspended volume per 100 steps in the sediment balance (thin water: more)
    {
    const double n43 = p->N43;
    p->N43 = MIN(n43, 1.0e-12);
    
    psolv->startV(p,pgc,d->CONC,d->rhsvec,d->M,4);
    
    p->N43 = n43;
    }

    return;
    }

	pgc->start60V(p,d->CONC,gcval_susp);
    fillconc(p,d,pgc,s);
    
    // the exchange with the bed of this solve, for the bed update (S 62 1)
    exchange_sum(p,d,s);
    
    // depth belonging to the new concentration, for the D^n/D^(n+1) ratio of the next time step
    SLICELOOP4
    WLN[IJ] = d->WL(i,j);
    wl_ini=1;
    
	p->susptime=pgc->timer()-starttime;
	p->suspiter=p->solveriter;
	if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"suspiter: "<<p->suspiter<<"  susptime: "<<setprecision(3)<<p->susptime<<endl;
}

// sediment balance: suspended volume, bed change (solids) since the start, the sediment
// of dried columns not yet deposited and the exchange since the last bed update, which the bed takes in the
// next sediment step (S 62 1); closed domains: the sum stays constant when the sediment time step is the flow
// time since the last bed update (S 15 4, or S 15 3 with S 42 1, S 44 1) and S 17 1, S 35 1
// own: the columns of the grid that count (multi-block grids: not the cells around a block), nullptr all;
// v: volume, bed, dry, pending exchange, added to
void nhflow_suspended_IM1::balance_sum(lexer *p, fdm_nhf *d, sediment_fdm *s, const std::function<bool(int,int)> &own, double *v)
{
    // the plan area of a column: on a curvilinear grid (G 50) AREA2D (DXN, DYN are the spacings of the index grid)
    auto area = [&](int a, int b) { const int q = (a-p->imin)*p->jmax + (b-p->jmin); return p->geo_curv==1 ? p->AREA2D[q] : p->DXN[a+marge]*p->DYN[b+marge]; };
    
    SLICELOOP4
    if(!own || own(i,j))
    v[3] += ED(i,j)*area(i,j);
    
    LOOP
    if(p->DF[IJK]>0 && WETS[IJ]==1)
    if(!own || own(i,j))
    v[0] += MAX(d->CONC[IJK],0.0)*p->DZN[KP]*MAX(d->WL(i,j),0.0)*area(i,j);
    
    SEDSLICELOOP
    if(!own || own(i,j))
    {
    v[1] += (1.0-p->S24)*(s->bedzh(i,j)-s->bedzh0(i,j))*area(i,j);
    v[2] += s->dryd(i,j)*area(i,j);
    }
}

void nhflow_suspended_IM1::balance_print(lexer *p, ghostcell *pgc, const double *v)
{
    const double vol = pgc->globalsum(v[0]);
    const double bed = pgc->globalsum(v[1]);
    const double dry = pgc->globalsum(v[2]);
    const double pend = pgc->globalsum(v[3]);
    
    if(p->mpirank==0)
    cout<<"suspended load (S 12): volume "<<setprecision(8)<<vol<<" m^3, bed change "<<bed<<" m^3, dried columns "<<dry
        <<" m^3, pending exchange "<<-pend<<" m^3, balance "<<vol+bed+dry-pend<<" m^3"<<endl;
}

/*--------------------------------------------------------------------
The columns of the solve. The explicit momentum (A 510 2, 3) holds its dry columns at the film A 544 and a wet column
is deeper than that: the wet columns, as before. The semi-implicit momentum (A 510 11, 12, 13) keeps the volume of
every column: a column can be flagged wet (a wet neighbour stands higher) with a water depth of zero or of a fraction
of the film. With a depth of zero the bed exchange ws c/dz and the coefficients of the conservative form (1/D) were
inf and NaN; the linear solver then left the concentration of the whole domain as it was (NaN residual, one
iteration, no message), while the exchange of the step was booked and taken by the bed.
Columns not deeper than the film are dry for the suspended load: no fluxes through their faces, their sediment goes
to the bed (drysave), as for the dry columns of the explicit momentum.
--------------------------------------------------------------------*/
void nhflow_suspended_IM1::wet_columns(lexer *p, fdm_nhf *d)
{
    const double hmin = p->A534==1 ? p->A544 : 0.0;
    
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    WETS[IJ] = (p->wet[IJ]==1 && d->WL(i,j)>hmin) ? 1 : 0;
}

void nhflow_suspended_IM1::timesource(lexer* p, fdm_nhf *d, double *FN)
{
    // conservative form for D*C with the transport coefficients divided by D^(n+1):
    //   (D^(n+1) C^(n+1) - D^n C^n)/(D^(n+1) dt) = C^(n+1)/dt - (D^n/D^(n+1)) C^n/dt
    // D^n: depth at the end of the last solve (includes bed changes and the flow step since then)
    int count=0;
    double hn,ho;

    LOOP
    {
        hn = MAX(d->WL(i,j),1.0e-20);
        ho = wl_ini==1?MAX(WLN[IJ],0.0):hn;
        
        d->M.p[count]+= 1.0/p->dt;

        d->rhsvec.V[count] += d->L[IJK] + (ho/hn)*d->CONC[IJK]/p->dt;

	++count;
    }
}

void nhflow_suspended_IM1::ctimesave(lexer *p, fdm_nhf *d)
{
}

void nhflow_suspended_IM1::drysave(lexer *p, fdm_nhf *d, sediment_fdm *s)
{
    // columns that fell dry since the last solve: the solve sets their concentration to zero,
    // so the sediment they still hold (D^n C^n) is handed to the bed (deposited by the Exner step)
    if(wl_ini==0)
    return;
    
    SLICELOOP4
    if(WETS[IJ]==0)
    {
        KLOOP
        PCHECK
        s->dryd(i,j) += MAX(d->CONC[IJK],0.0)*p->DZN[KP]*MAX(WLN[IJ],0.0);
    }
}

void nhflow_suspended_IM1::fill_wvel(lexer *p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s)
{
    // WVEL: vertical volume flux across the sigma faces for the conservative (form=2) ifou scheme:
    // omegaF is the face volume flux D*dsigma/dt [m/s],
    // settling across a sigma face is -ws (D*dsigma/dt of -ws = -ws).
    // Face k lies between cells k-1 and k; bed (k=0) and surface (k=knoz) faces stay closed,
    // bed exchange is handled by suspsource().
    // S 127 1: hindered settling (Richardson-Zaki), in the bed exchange as well (suspsource); S 127 0: ws
    double ws_eff,nval,Re_p,cface;

    Re_p = s->ws*p->S20/p->W2;
    nval = (4.7 + 0.41*pow(Re_p,0.75))/(1 + 0.175*pow(Re_p,0.75));

    FLOOP
    {
    WVEL[FIJK] = 0.0;

        if(k>0 && k<p->knoz && p->DF[IJK]>0 && WETS[IJ]==1)
        {
        cface = 0.5*(d->CONC[IJK] + d->CONC[IJKm1]);
        ws_eff = s->ws;
        
        if(p->S127==1)
        ws_eff *= pow(MAX(1.0 - cface/0.635, 0.0), nval);
        WVEL[FIJK] = d->omegaF[FIJK] - ws_eff;
        }
    }
}

/*--------------------------------------------------------------------
Diffusion of the suspended load, conservative for D*C. With J = D, s_x = dsigma/dx, s_y = dsigma/dy, s_z = 1/D the
Laplacian in sigma coordinates is the divergence of fluxes through the faces of the sigma cells,

    (1/D) d/dx [ D eps (C_x + s_x C_sigma) ] + (1/D) d/dy [ D eps (C_y + s_y C_sigma) ]
          + d/dsigma [ eps (s_x C_x + s_y C_y + (s_x^2 + s_y^2 + s_z^2) C_sigma) ]

and every flux is evaluated once per face, so that the sum over the cells of D dx dy dsigma times the equation
leaves the fluxes through the open faces only. The chain-rule form of nhflow_idiff::diff_scalar,
C_xx + 2 s_x C_x,sigma + (s_x^2 + s_z^2) C_sigma,sigma + s_xx C_sigma, is the same operator but no divergence: the
horizontal part without the depths of the faces, s_x^2 of the cell on both of its sigma faces, the s_xx and the mixed
term as sources. On a sloping bed with waves it changed the suspended volume by 0.3 to 1 % of its peak in 10 to
20 s (closed flume with a 1:12 beach, k-epsilon and laminar), in thin water the most (s_x = slope/D).

implicit: the horizontal fluxes D eps C_x with the mean depth of the face (the off-diagonals of closed faces are
          folded into the diagonal by bcsusp_start: no flux), the vertical flux with s^2 of the sigma face
explicit: the mixed terms, D eps s_x C_sigma through the vertical faces of the cell and eps s_x C_x through its sigma
          faces; zero through closed faces (bed, free surface, walls, dry and solid neighbours). D s_x is the slope
          of the sigma surface: bounded in thin water, where the chain-rule source 2 eps s_x C_x,sigma grew with 1/D.

curvilinear grid (G 50): the same fluxes through the faces with the face vectors S = (SX1,SY1), (SX2,SY2) over the plan
          area A of the column. S.grad C with the compact part L/dn (implicit, nhflow_curv::lapcoef) and the
          non-orthogonal part (explicit, nhflow_curv::kvec); C_x, C_y by the chain rule in the plane (nhflow_curv::grad5),
          a cell outside the solve replaced by the linear continuation of the opposite side
--------------------------------------------------------------------*/
void nhflow_suspended_IM1::diffusion(lexer *p, fdm_nhf *d)
{
    const bool ydir = p->j_dir==1;
    const double *C = d->CONC;
    
    auto c3 = [&](int a, int b, int c) { return (a-p->imin)*p->jmax*p->kmax + (b-p->jmin)*p->kmax + c-p->kmin; };
    auto f3 = [&](int a, int b, int c) { return (a-p->imin)*p->jmax*p->kmaxF + (b-p->jmin)*p->kmaxF + c-p->kmin; };
    auto c2 = [&](int a, int b) { return (a-p->imin)*p->jmax + (b-p->jmin); };
    
    // a cell of the solve
    auto act = [&](int a, int b, int c)
    {
        if(c<0 || c>=p->knoz)
        return false;
        
        const int q = c3(a,b,c);
        return p->flag4[q]>0 && p->DF[q]>0 && WETS[c2(a,b)]==1;
    };
    
    auto eps = [&](int a, int b, int c) { const int q = c3(a,b,c); return esed(p,d,a,b,c,d->VISC[q] + d->EV0[q]); };
    
    // S 135: the breaking viscosity vb (A 550) in the sediment diffusivity: along the layers (horizontal faces) in full,
    // on the sigma faces (vertical diffusion) with the share S 135; the mixed terms and the sigx, sigy parts of the
    // sigma faces keep eps (as the momentum with A 556 < 1, nhflow_vbsig). The momentum takes vb on the sigma faces
    // with A 556, the sediment with S 135: the vertical mixing of the sediment by the breaking turbulence does not
    // depend on how much of it the momentum (which has the k-omega viscosity as well) needs
    const double fb = (p->S135>0.0 && p->A550>0) ? p->S135 : 0.0;
    auto vbl = [&](int a, int b, int c) { return (fb>0.0 && c>=0 && c<p->knoz) ? nhflow_vb_layer(p,d,a,b,c) : 0.0; };
    // S 137: the turbulence of the plunging jet, sqrt(k) 0.1 H_b with k = k_p exp(-d/(S 139 H_b)), d the depth of the
    // cell below the surface (nhflow_breaking::plunge), in all directions; S 144 its share in the sediment diffusivity
    // (the bed shear of bedshear_nhflow keeps the impact in full): with S 139 3 and S 142 20 it is estimated at 0.05-0.1 m^2/s
    // over the whole column, mixes the sand lifted at the impact up to the surface and lets the undertow carry it
    // offshore of the breakpoint
    auto epl = [&](int a, int b, int c)
    {
        if(p->S137<=0.0 || p->S144<=0.0 || c<0 || c>=p->knoz || d->plk(a,b)<=0.0 || d->plh(a,b)<=0.0)
        return 0.0;
        
        const double ds = (1.0-p->ZP[c+marge])*MAX(d->WL(a,b),0.0);
        
        return p->S144*0.1*d->plh(a,b)*sqrt(d->plk(a,b)*exp(-ds/(MAX(p->S139,1.0e-6)*d->plh(a,b))));
    };
    auto epsh = [&](int a, int b, int c) { return eps(a,b,c) + vbl(a,b,c) + epl(a,b,c); };
    auto epsv = [&](int a, int b, int c) { return eps(a,b,c) + fb*vbl(a,b,c) + epl(a,b,c); };
    auto wl  = [&](int a, int b) { return MAX(d->WL(a,b),1.0e-20); };
    
    // sigma slopes at the cell centre
    auto sxc = [&](int a, int b, int c) { return 0.5*(p->sigx[f3(a,b,c)] + p->sigx[f3(a,b,c+1)]); };
    auto syc = [&](int a, int b, int c) { return 0.5*(p->sigy[f3(a,b,c)] + p->sigy[f3(a,b,c+1)]); };
    
    // gradients at the cell centre: central, one-sided next to cells outside the solve
    auto dcds = [&](int a, int b, int c)
    {
        const bool up = act(a,b,c+1), dn = act(a,b,c-1);
        
        if(up && dn)
        return (C[c3(a,b,c+1)] - C[c3(a,b,c-1)])/(p->DZP[c+marge] + p->DZP[c-1+marge]);
        
        if(up)
        return (C[c3(a,b,c+1)] - C[c3(a,b,c)])/p->DZP[c+marge];
        
        if(dn)
        return (C[c3(a,b,c)] - C[c3(a,b,c-1)])/p->DZP[c-1+marge];
        
        return 0.0;
    };
    
    auto dcdx = [&](int a, int b, int c)
    {
        const bool e = act(a+1,b,c), w = act(a-1,b,c);
        
        if(e && w)
        return (C[c3(a+1,b,c)] - C[c3(a-1,b,c)])/(p->DXP[a+marge] + p->DXP[a-1+marge]);
        
        if(e)
        return (C[c3(a+1,b,c)] - C[c3(a,b,c)])/p->DXP[a+marge];
        
        if(w)
        return (C[c3(a,b,c)] - C[c3(a-1,b,c)])/p->DXP[a-1+marge];
        
        return 0.0;
    };
    
    auto dcdy = [&](int a, int b, int c)
    {
        const bool e = act(a,b+1,c), w = act(a,b-1,c);
        
        if(e && w)
        return (C[c3(a,b+1,c)] - C[c3(a,b-1,c)])/(p->DYP[b+marge] + p->DYP[b-1+marge]);
        
        if(e)
        return (C[c3(a,b+1,c)] - C[c3(a,b,c)])/p->DYP[b+marge];
        
        if(w)
        return (C[c3(a,b,c)] - C[c3(a,b-1,c)])/p->DYP[b-1+marge];
        
        return 0.0;
    };
    
    // curvilinear grid: the horizontal gradient along the layer at the cell centre
    const bool curv = p->geo_curv==1;

    auto grad = [&](int a, int b, int c, double &gx, double &gy)
    {
        const double c0 = C[c3(a,b,c)];
        const bool e = act(a+1,b,c), w = act(a-1,b,c), n = act(a,b+1,c), t = act(a,b-1,c);
        const double ce = e ? C[c3(a+1,b,c)] : 0.0, cw = w ? C[c3(a-1,b,c)] : 0.0;
        const double cn = n ? C[c3(a,b+1,c)] : 0.0, ct = t ? C[c3(a,b-1,c)] : 0.0;

        nhflow_curv::grad5(p, a, b, e ? ce : (w ? 2.0*c0-cw : c0), w ? cw : (e ? 2.0*c0-ce : c0),
                                    n ? cn : (t ? 2.0*c0-ct : c0), t ? ct : (n ? 2.0*c0-cn : c0), gx, gy);
    };

    // curvilinear grid: the explicit flux through the face dir (1: to (a+1,b), 2: to (a,b+1)) times its length: the
    // non-orthogonal part of S.grad C and the mixed term
    auto fcurv = [&](int dir, int a, int b, int c)
    {
        const int a1 = dir==1 ? a+1 : a, b1 = dir==1 ? b : b+1;

        if(!act(a,b,c) || !act(a1,b1,c))
        return 0.0;

        const int q = c2(a,b);
        const double S1 = dir==1 ? p->SX1[q] : p->SX2[q];
        const double S2 = dir==1 ? p->SY1[q] : p->SY2[q];
        double kx,ky,gx,gy,hx,hy;

        nhflow_curv::kvec(p,dir,a,b,kx,ky);
        grad(a,b,c,gx,gy);
        grad(a1,b1,c,hx,hy);

        return 0.5*(wl(a,b) + wl(a1,b1))
             * (0.5*(epsh(a,b,c) + epsh(a1,b1,c)) * 0.5*((gx + hx)*kx + (gy + hy)*ky)
              + 0.5*(eps(a,b,c) + eps(a1,b1,c)) * 0.5*((sxc(a,b,c) + sxc(a1,b1,c))*S1 + (syc(a,b,c) + syc(a1,b1,c))*S2)
              * 0.5*(dcds(a,b,c) + dcds(a1,b1,c)));
    };

    // mixed fluxes: the face between (a,b,c) and (a+1,b,c), (a,b+1,c), (a,b,c+1)
    auto fx = [&](int a, int b, int c)
    {
        if(!act(a,b,c) || !act(a+1,b,c))
        return 0.0;
        
        return 0.5*(wl(a,b) + wl(a+1,b)) * 0.5*(eps(a,b,c) + eps(a+1,b,c))
             * 0.5*(sxc(a,b,c) + sxc(a+1,b,c)) * 0.5*(dcds(a,b,c) + dcds(a+1,b,c));
    };
    
    auto fy = [&](int a, int b, int c)
    {
        if(!act(a,b,c) || !act(a,b+1,c))
        return 0.0;
        
        return 0.5*(wl(a,b) + wl(a,b+1)) * 0.5*(eps(a,b,c) + eps(a,b+1,c))
             * 0.5*(syc(a,b,c) + syc(a,b+1,c)) * 0.5*(dcds(a,b,c) + dcds(a,b+1,c));
    };
    
    auto fz = [&](int a, int b, int c)
    {
        if(!act(a,b,c) || !act(a,b,c+1))
        return 0.0;
        
        if(curv)
        {
        double gx,gy,hx,hy;
        grad(a,b,c,gx,gy);
        grad(a,b,c+1,hx,hy);
        return 0.5*(eps(a,b,c) + eps(a,b,c+1))*0.5*(p->sigx[f3(a,b,c+1)]*(gx + hx) + p->sigy[f3(a,b,c+1)]*(gy + hy));
        }

        double v = p->sigx[f3(a,b,c+1)]*0.5*(dcdx(a,b,c) + dcdx(a,b,c+1));
        
        if(ydir)
        v += p->sigy[f3(a,b,c+1)]*0.5*(dcdy(a,b,c) + dcdy(a,b,c+1));
        
        return 0.5*(eps(a,b,c) + eps(a,b,c+1))*v;
    };
    
    n=0;
    LOOP
    {
        if(act(i,j,k))
        {
        const double hp = wl(i,j);
        const double ep = eps(i,j,k);
        const double eh = epsh(i,j,k);
        const double ev = epsv(i,j,k);
        const double sz2 = p->sigz[IJ]*p->sigz[IJ];
        
        // horizontal
        if(curv)
        {
        const double Ap = hp*p->AREA2D[IJ];
        double cE,cW,cN,cS;
        nhflow_curv::lapcoef(p,i,j,cE,cW,cN,cS);

        cE *= 0.5*(eh + epsh(i+1,j,k))*(act(i+1,j,k) ? 0.5*(hp + wl(i+1,j)) : hp)/hp;
        cW *= 0.5*(eh + epsh(i-1,j,k))*(act(i-1,j,k) ? 0.5*(hp + wl(i-1,j)) : hp)/hp;
        cN *= 0.5*(eh + epsh(i,j+1,k))*(act(i,j+1,k) ? 0.5*(hp + wl(i,j+1)) : hp)/hp;
        cS *= 0.5*(eh + epsh(i,j-1,k))*(act(i,j-1,k) ? 0.5*(hp + wl(i,j-1)) : hp)/hp;

        d->M.p[n] += cE + cW + cN + cS;
        d->M.n[n] -= cE;
        d->M.s[n] -= cW;
        d->M.w[n] -= cN;
        d->M.e[n] -= cS;

        d->rhsvec.V[n] += (fcurv(1,i,j,k) - fcurv(1,i-1,j,k) + fcurv(2,i,j,k) - fcurv(2,i,j-1,k))/Ap;
        }

        else
        {
        const double aE = 0.5*(eh + epsh(i+1,j,k))*(act(i+1,j,k) ? 0.5*(hp + wl(i+1,j)) : hp)/(hp*p->DXN[IP]*p->DXP[IP]);
        const double aW = 0.5*(eh + epsh(i-1,j,k))*(act(i-1,j,k) ? 0.5*(hp + wl(i-1,j)) : hp)/(hp*p->DXN[IP]*p->DXP[IM1]);
        
        d->M.p[n] += aE + aW;
        d->M.n[n] -= aE;
        d->M.s[n] -= aW;
        
        d->rhsvec.V[n] += (fx(i,j,k) - fx(i-1,j,k))/(hp*p->DXN[IP]);
        
            if(ydir)
            {
            const double aN = 0.5*(eh + epsh(i,j+1,k))*(act(i,j+1,k) ? 0.5*(hp + wl(i,j+1)) : hp)/(hp*p->DYN[JP]*p->DYP[JP]);
            const double aS = 0.5*(eh + epsh(i,j-1,k))*(act(i,j-1,k) ? 0.5*(hp + wl(i,j-1)) : hp)/(hp*p->DYN[JP]*p->DYP[JM1]);
            
            d->M.p[n] += aN + aS;
            d->M.w[n] -= aN;
            d->M.e[n] -= aS;
            
            d->rhsvec.V[n] += (fy(i,j,k) - fy(i,j-1,k))/(hp*p->DYN[JP]);
            }
        }
        
        // vertical: s^2 of the sigma faces (the links through the bed and the free surface are folded by bcsusp_start)
        const double gT = pow(p->sigx[FIJKp1],2.0) + pow(p->sigy[FIJKp1],2.0) + sz2;
        const double gB = pow(p->sigx[FIJK],2.0) + pow(p->sigy[FIJK],2.0) + sz2;
        
        const double aT = (0.5*(ep + eps(i,j,k+1))*(gT - sz2) + 0.5*(ev + epsv(i,j,k+1))*sz2)/(p->DZN[KP]*p->DZP[KP]);
        const double aB = (0.5*(ep + eps(i,j,k-1))*(gB - sz2) + 0.5*(ev + epsv(i,j,k-1))*sz2)/(p->DZN[KP]*p->DZP[KM1]);
        
        d->M.p[n] += aT + aB;
        d->M.t[n] -= aT;
        d->M.b[n] -= aB;
        
        d->rhsvec.V[n] += (fz(i,j,k) - fz(i,j,k-1))/p->DZN[KP];
        }
    ++n;
    }
}

void nhflow_suspended_IM1::settling_fit(lexer *p, fdm_nhf *d, sediment_fdm *s)
{
    // Vertical settling and diffusion as one exponentially fitted flux (Allen & Southwell 1955, Il'in 1969; the
    // exponential scheme of Patankar). The first-order upwind flux of WVEL carries the numerical diffusivity
    // |w| dz/2; near the bed that is as large as the eddy diffusivity kappa u* z itself (ws dz/2 against
    // kappa u* dz/2 in the bottom cell), and the profile above the bed came out several times fuller than the
    // Rouse profile on every practical grid. The diffusivity of each face between two cells is reduced by
    //     eps (1 + x - x coth x),   x = |w| dz/(2 eps),
    // so that upwind plus diffusion is the exact flux of the steady settling-diffusion balance with eps and w of
    // the face: eps - |w| dz/2 for x << 1 (second order), no diffusion left for x >> 1 (upwind). The reduced
    // diffusivity is never negative: the matrix stays an M-matrix. Bed and free surface faces are closed.
    //
    // The face between the bottom cell and the cell above: the bottom cell carries the mean of the near-bed
    // profile (bedconc_VR), which is well above the profile at its centre (a factor 2 for a Rouse number of 1.8
    // and a cell of five reference heights). Taken as the value at the centre it fed the cells above with that
    // factor. The flux of this face sees the bottom cell as a node at rbz = max(centre, a) with the value
    // rbf c_0, the Rouse profile at rbz: a (c_1 - rbf c_0), with a over the distance from rbz to the centre
    // above. The same flux leaves the bottom cell and enters the cell above (conservative).
    auto fit = [](double eps, double wd)
    {
        if(eps<=1.0e-20 || wd<=0.0)
        return 0.0;
        
        const double x = 0.5*wd/eps;
        
        if(x>30.0)
        return -eps;
        
        if(x<1.0e-4)
        return -eps*x;
        
        const double e = exp(-2.0*x);
        
        return eps*(x*(1.0+e)/(1.0-e) - 1.0 - x);
    };
    
    // the reference level z = a above the bottom cell (bedforms S 28 2, thin layers): the water below a carries c_a (van Rijn; in
    // Delft3D the layers under the reference layer), the settling-diffusion balance acts from a to the centre above
    // only. Without it the profile started in the bottom cell, and thin layers lost suspended load: flume of van Rijn,
    // a = 0.025 m, 20 layers of 0.02 m: 20 % less. The exchange between the layers below a is limited to 50 ws (the
    // concentration changes by 2 % per layer): it does not make the implicit solve stiff
    auto dist = [&](double eps, double zdn, double zup, double aref, double dzp, double wl)
    {
        const double dmin = MIN(dzp, 0.02*eps/MAX(s->ws*wl,1.0e-20));

        return MAX(zup - MAX(zdn,aref), dmin);
    };

    auto below = [&](double eps, double w, double zdn, double zup, double aref, double dzp, double wl)
    {
        const double dzn = dist(eps,zdn,zup,aref,dzp,wl);

        return (eps + fit(eps, w*dzn*wl))/dzn - eps/dzp;
    };

    double eps,c;
    
    // S 135: the share of the breaking viscosity on the sigma faces (as diffusion())
    const double fb = (p->S135>0.0 && p->A550>0) ? p->S135 : 0.0;
    // S 137: the plunging jet with the share S 144 (as diffusion())
    auto epl2 = [&](int kk)
    {
        if(p->S137<=0.0 || p->S144<=0.0 || kk<0 || kk>=p->knoz || d->plk(i,j)<=0.0 || d->plh(i,j)<=0.0)
        return 0.0;
        
        const double ds = (1.0-p->ZP[kk+marge])*MAX(d->WL(i,j),0.0);
        
        return p->S144*0.1*d->plh(i,j)*sqrt(d->plk(i,j)*exp(-ds/(MAX(p->S139,1.0e-6)*d->plh(i,j))));
    };
    auto vbv2 = [&](int kk1, int kk2) { return (fb>0.0 ? fb*0.5*(nhflow_vb_layer(p,d,i,j,kk1) + nhflow_vb_layer(p,d,i,j,kk2)) : 0.0) + 0.5*(epl2(kk1) + epl2(kk2)); };
    
    n=0;
    LOOP
    {
        if(p->DF[IJK]>0 && WETS[IJ]==1)
        {
        const double epsP = esed(p,d,i,j,k,d->VISC[IJK] + d->EV0[IJK]);
        const double sz2 = p->sigz[IJ]*p->sigz[IJ];
        const bool bedcell = p->DFBED[IJ]>0 && p->knoz>1;
        // the reference level z = a above the bottom cell (bedconc_VR: rbz = a, else at most the top of the bottom cell),
        // sigma units; 0: a in the bottom cell
        const double aref = (bedcell && s->rbz(i,j)>1.0000001*p->DZN[marge]*d->WL(i,j)) ? s->rbz(i,j)/MAX(d->WL(i,j),1.0e-20) : 0.0;
        
            // the face between the bottom cell and the cell above, seen from either cell
            if(bedcell && (k==0 || k==1) && p->DF[k==0 ? IJKp1 : IJKm1]>0)
            {
            const int kb = k;
            k=0;
            const double zc = p->ZP[KP]*d->WL(i,j);
            const double dzs = p->DZP[KP];
            const double wface = fabs(WVEL[FIJKp1]);
            eps = 0.5*(esed(p,d,i,j,k,d->VISC[IJK] + d->EV0[IJK]) + esed(p,d,i,j,k+1,d->VISC[IJKp1] + d->EV0[IJKp1]));
            // s^2 of this sigma face, the coefficient of diffusion(): the same from both cells (the cell value sxyz2
            // differs between them where the depth changes along x)
            const double sface2 = pow(p->sigx[FIJKp1],2.0) + pow(p->sigy[FIJKp1],2.0) + sz2;
            k=kb;
            
            // sigma distance from the node of the bottom cell to the centre above
            const double phi = s->rbf(i,j);
            
            const double epv = eps + vbv2(0,1);
            const double dzn = aref>0.0 ? dist(epv, p->ZP[marge], p->ZP[marge+1], aref, dzs, d->WL(i,j))
                                        : MAX(dzs - MAX(s->rbz(i,j)-zc,0.0)/MAX(d->WL(i,j),1.0e-20), 0.25*dzs);
            const double a_old = (eps*(sface2 - sz2) + epv*sz2)/(dzs*p->DZN[KP]);
            const double a_new = (eps*(sface2 - sz2) + epv*sz2 + fit(epv, wface*dzn*d->WL(i,j))*sz2)/(dzn*p->DZN[KP]);
            
                if(k==0)
                {
                d->M.t[n] -= a_new - a_old;
                d->M.p[n] += a_new*phi - a_old;
                }
                
                if(k==1)
                {
                d->M.b[n] -= a_new*phi - a_old;
                d->M.p[n] += a_new - a_old;
                }
            }
        
            // face above
            if(k<p->knoz-1 && p->DF[IJKp1]>0 && !(bedcell && k==0))
            {
            eps = 0.5*(epsP + esed(p,d,i,j,k+1,d->VISC[IJKp1] + d->EV0[IJKp1])) + vbv2(k,k+1);
            c = fit(eps, fabs(WVEL[FIJKp1])*p->DZP[KP]*d->WL(i,j))*sz2/(p->DZP[KP]*p->DZN[KP]);
            
            if(aref>p->ZP[KP])
            c = below(eps, fabs(WVEL[FIJKp1]), p->ZP[KP], p->ZP[KP1], aref, p->DZP[KP], d->WL(i,j))*sz2/p->DZN[KP];

            d->M.t[n] -= c;
            d->M.p[n] += c;
            }
            
            // face below
            if(k>0 && p->DF[IJKm1]>0 && !(bedcell && k==1))
            {
            eps = 0.5*(epsP + esed(p,d,i,j,k-1,d->VISC[IJKm1] + d->EV0[IJKm1])) + vbv2(k,k-1);
            c = fit(eps, fabs(WVEL[FIJK])*p->DZP[KM1]*d->WL(i,j))*sz2/(p->DZP[KM1]*p->DZN[KP]);
            
            if(aref>p->ZP[KM1])
            c = below(eps, fabs(WVEL[FIJK]), p->ZP[KM1], p->ZP[KP], aref, p->DZP[KM1], d->WL(i,j))*sz2/p->DZN[KP];

            d->M.b[n] -= c;
            d->M.p[n] += c;
            }
        }
    ++n;
    }
}

void nhflow_suspended_IM1::wavemix(lexer *p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s)
{
    // phase-averaged waves (S 110): the flow does not contain them, their mixing comes from the wave parameters
    if(s->pwave!=nullptr)
    {
    wavemix_mean(p,d,pgc,s);
    return;
    }

    // S 147: wave-related mixing of the suspended load after van Rijn (2007, J. Hydraul. Eng. 133(6), 668-689):
    // below delta_s the near-bed value, above 0.5 h the upper value, linear in between,
    //     eps_bed = 0.018 gamma_br delta_s U_d,   eps_max = 0.035 gamma_br h H/T,
    //     delta_s = 2 gamma_br delta_w (0.05 to 0.2 m),   delta_w = 0.36 A_d (A_d/k_s)^-0.25,   A_d = U_d T/(2 pi),
    //     gamma_br = 1 + sqrt(H/h - 0.4) for H/h > 0.4, else 1,
    // added to the k-omega (and breaking) diffusivity e0 as sqrt(e0^2 + (S 147 eps_w)^2) (van Rijn's combination of
    // current- and wave-related mixing). The sigma grid resolves neither the wave boundary layer nor the wave-related
    // mixing seaward of the breakpoint: there the k-omega diffusivity is ~1e-4 m^2/s at the bed and ~0 above (Baldock
    // M_E, T32), the sand lifted at the bar settles within a metre, and the flux under the crests carries much of it back
    // onshore. H = 2 sqrt(2) sigma_eta (the height of regular waves, H_rms of a spectrum) and U_d = sqrt(2) sigma_u of
    // the bottom cell, running averages over S 148 wave periods T (B 93); k_s = S 21 d50. Sediment only: the momentum
    // keeps its viscosity. The averages are in the checkpoint and go on after a restart (wl_ini: started).
    if(p->S147<=0.0)
    return;
    
    const double T = p->B93_2;
    
    if(T<=0.0)
    {
        if(p->mpirank==0 && wm_ini==0)
        cout<<"S 147 (v2): no wave period (B 93), the wave-related mixing is off"<<endl;
        
        wm_ini=1;
        return;
    }
    
    const double w = MIN(p->dt/(MAX(p->S148,0.1)*T), 1.0);
    const double ks = MAX(p->S21*p->S20, 1.0e-6);
    const double hmin = MAX(p->A544, 1.0e-3);
    
    // exponential running mean m and variance v of x
    auto ema = [&](double &m, double &v, double x)
    {
        const double dx = x - m;
        m += w*dx;
        v = (1.0-w)*(v + w*dx*dx);
    };
    
    SLICELOOP4
    {
        k=0;
        const double ub = d->U[IJK];
        const double vb = d->V[IJK];
        
        if(wl_ini==0)
        {
        WEM(i,j) = d->eta(i,j);
        WUM(i,j) = ub;
        WVM(i,j) = vb;
        WEV(i,j) = WUV(i,j) = WVV(i,j) = 0.0;
        }
        
        ema(WEM(i,j),WEV(i,j),d->eta(i,j));
        ema(WUM(i,j),WUV(i,j),ub);
        ema(WVM(i,j),WVV(i,j),vb);
        
        const double h = d->WL(i,j);
        
        if(p->wet[IJ]!=1 || h<=hmin)
        {
        EWB(i,j) = EWX(i,j) = EWD(i,j) = 0.0;
        continue;
        }
        
        const double H = 2.0*sqrt(2.0*MAX(WEV(i,j),0.0));
        const double Ud = sqrt(2.0*MAX(WUV(i,j) + WVV(i,j),0.0));
        // gamma_br with H/h up to 1 (1.77): in the swash H of the running average (wet and dry) is several times
        // h, and gamma_br of 10-20 with delta_s >= 0.05 m in a few mm of water made the implicit suspended-load solve
        // take 50-150 iterations (T40: 5 without S 147); delta_s at most h/2, so eps_w goes to 0 with h
        const double gbr = H/h>0.4 ? 1.0 + sqrt(MIN(H/h,1.0) - 0.4) : 1.0;
        const double Ad = Ud*T/(2.0*PI);
        const double dw = Ad>1.0e-6 ? 0.36*Ad*pow(Ad/ks,-0.25) : 0.0;
        const double dls = MIN(MIN(MAX(2.0*gbr*dw, 0.05), 0.2), 0.5*h);
        
        EWB(i,j) = 0.018*gbr*dls*Ud;
        EWX(i,j) = 0.035*gbr*h*H/T;
        EWD(i,j) = dls;
    }
    
    wm_ini=1;
    
    pgc->gcsl_start4(p,EWB,1);
    pgc->gcsl_start4(p,EWX,1);
    pgc->gcsl_start4(p,EWD,1);
}

/*--------------------------------------------------------------------
Phase-averaged waves (S 110 1 SEASTATE, S 110 2 prescribed): the wave-related mixing of van Rijn (2007), the formulas of
wavemix() with H = H_s and T = T_p of the cell and U_d = 2 U_rms, the peak orbital velocity of H_s. k_s is the roughness
of the bedforms (S 28 2: ks_bed), else the bed roughness. Without it the sand lifted by the waves is mixed by the current
only: flume tests of van Rijn et al. (1993), currents of 0.1 to 0.45 m/s with waves.
--------------------------------------------------------------------*/
void nhflow_suspended_IM1::wavemix_mean(lexer *p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s)
{
    sediment_waves *w = s->pwave;
    const double hmin = MAX(p->A544, 1.0e-3);

    wmf = p->S147>0.0 ? p->S147 : 1.0;

    SLICELOOP4
    {
        const double h = d->WL(i,j);
        const double H = w->Hs(i,j);
        const double T = w->Tp(i,j)>0.0 ? w->Tp(i,j) : w->Tw(i,j);

        EWB(i,j) = EWX(i,j) = EWD(i,j) = 0.0;

        if(p->wet[IJ]!=1 || h<=hmin || !(H>0.0) || !(T>0.0))
        continue;

        const double Ud = 2.0*w->Ure(i,j);
        const double ks = MAX(s->skin(i,j)<1.0 ? s->ks_bed(i,j) : s->ks_eff(i,j), 1.0e-6);
        const double gbr = H/h>0.4 ? 1.0 + sqrt(MIN(H/h,1.0) - 0.4) : 1.0;
        const double Ad = Ud*T/(2.0*PI);
        const double dw = Ad>1.0e-6 ? 0.36*Ad*pow(Ad/ks,-0.25) : 0.0;
        const double dls = MIN(MIN(MAX(2.0*gbr*dw, 0.05), 0.2), 0.5*h);

        EWB(i,j) = 0.018*gbr*dls*Ud;
        EWX(i,j) = 0.035*gbr*h*H/T;
        EWD(i,j) = dls;
    }

    pgc->gcsl_start4(p,EWB,1);
    pgc->gcsl_start4(p,EWX,1);
    pgc->gcsl_start4(p,EWD,1);
}

/*--------------------------------------------------------------------
Pick-up of sand under waves that the flow resolves, with the energy of the breaking waves in k (A 543 > 0). Read by
bedconc_VR, running means over S 148 wave periods (B 93), no exchange with the momentum.

kbr: the turbulence of the breaking waves at the bed. Measured in the 0.85 m waves of a large flume (van der Zanden et al.
2017, Coast. Eng. 125): the sand at the bed follows k, not the velocity, and there is most of it behind the bar. The stress
is 0.1 of 0.3 rho k at 0.3 h, as its mean over the waves, less the part of k that the bed makes itself (the log law of the
first cell, linear to zero at the surface): 0 where the waves do not break. Not k of the first cells: the wall function
takes most of the k that comes from above, and what is left depends on the thickness of the cell.
In deep water less of it reaches the bed: times 5/(exp(h/H) - 1), 1 below h = 1.8 H, the decay of Roelvink and Stive (1989)
with H = H_rms of the incoming waves (B 93), the size of the breakers. Not the local wave height: behind a bar the waves are
small, but the turbulence comes from the large ones that broke there. The turbulence model does not see the decay, it brings
0.4 of k at the surface to 0.3 h in any depth: where the waves of LIP 11D test 1B begin to break, h = 2.6 H, they lifted
three times the measured sand.
wvs: the share of the waves in the near-bed velocity squared. Of the wave part of the skin friction 0.3 is used for the
pick-up (van Rijn's efficiency of the waves, there about 0.1 to 0.35), of the current all.
The factors 0.1 and 0.3 are set with that flume (offshore of the bar 0.1 to 1 kg/m3, over it more than 1, behind it 1 to
10 kg/m3 in the lower half of the depth). Over ripples (S 28 2) the wave part counts in full (bedconc_VR): with 0.3 the 0.6 m
waves of LIP 11D test 1C lifted less than a third of the measured sand.
The means are in the checkpoint and go on after a restart, as those of S 147 (wl_ini: started).
--------------------------------------------------------------------*/
void nhflow_suspended_IM1::breaking_stir(lexer *p, fdm_nhf *d, sediment_fdm *s)
{
    const double T = p->B93_2;

    // S 16 2, 10, 11: the bed shear stress takes 0.3 rho k of the bed cell with A 543 already (bedshear_nhflow)
    if(p->S16==2 || p->S16==10 || p->S16==11)
    return;

    if(s->pwave!=nullptr || p->A543<=0.0 || p->A550<=0 || (p->A560!=1 && p->A560!=2 && p->A560!=21 && p->A560!=22) || d->KIN==nullptr || T<=0.0 || p->knoz<2)
    return;

    const double w = MIN(p->dt/(MAX(p->S148,0.1)*T), 1.0);
    const double hmin = MAX(p->A544, 1.0e-3);
    const double sk = 0.3;
    const double al = 0.1;
    const double Hin = p->wHs>0.0 ? p->wHs/sqrt(2.0) : p->wH;

    auto ema = [&](double &m, double &v, double x)
    {
        const double dx = x - m;
        m += w*dx;
        v = (1.0-w)*(v + w*dx*dx);
    };

    SLICELOOP4
    {
        const double h = d->WL(i,j);

        if(p->wet[IJ]!=1 || h<=hmin)
        {
        BSM(i,j) = BUV(i,j) = BVV(i,j) = 0.0;
        s->kbr(i,j) = s->wvs(i,j) = 0.0;
        continue;
        }

        k=0;
        const double ub = d->U[IJK];
        const double vb = d->V[IJK];

        if(wl_ini==0)
        {
        BUM(i,j) = ub;
        BVM(i,j) = vb;
        }

        ema(BUM(i,j),BUV(i,j),ub);
        ema(BVM(i,j),BVV(i,j),vb);

        // log law of the first cell with the roughness of the flow
        const double ks = MAX(d->ks(i,j),1.0e-6);
        const double dist = MAX(0.5*p->DZN[KP]*h, ks/30.0);
        const double up = MAX(log(30.0*dist/ks),1.0)/0.4;
        const double tb = p->W1*(ub*ub + vb*vb)/(up*up);

        // k at 0.3 h, linear between the cell centres
        while(k+2<p->knoz && p->ZP[KP1]<sk)
        ++k;

        const double f = MAX(MIN((sk-p->ZP[KP])/(p->ZP[KP1]-p->ZP[KP]),1.0),0.0);
        const double kb = MAX((1.0-f)*d->KIN[IJK] + f*d->KIN[IJKp1],0.0);

        BSM(i,j) += w*(0.3*p->W1*kb - (1.0-sk)*tb - BSM(i,j));

        const double uw = BUV(i,j) + BVV(i,j);
        const double u2 = uw + BUM(i,j)*BUM(i,j) + BVM(i,j)*BVM(i,j);

        // share that reaches the bed in deep water
        const double br = Hin>0.0 ? MIN(5.0/(exp(MIN(h/Hin,50.0))-1.0),1.0) : 1.0;

        s->kbr(i,j) = al*br*MAX(BSM(i,j),0.0);
        s->wvs(i,j) = u2>1.0e-12 ? uw/u2 : 0.0;
    }
}

double nhflow_suspended_IM1::esed(lexer *p, fdm_nhf *d, int a, int b, int c, double e0)
{
    // the sediment diffusivity of a cell with the wave-related mixing of S 147: sqrt(e0^2 + (S 147 eps_w)^2)
    // (phase-averaged waves, S 110: factor 1)
    if(wmf<=0.0)
    return e0;
    
    const double eb = EWB(a,b);
    const double ex = EWX(a,b);
    
    if(eb<=0.0 && ex<=0.0)
    return e0;
    
    const double h = MAX(d->WL(a,b),0.0);
    const double z = MAX(p->ZP[c+marge],0.0)*h;
    const double ds = EWD(a,b);
    const double zh = 0.5*h;
    
    double ew;
    
    if(z<=ds || zh<=ds)
    ew = eb;
    
    else
    if(z>=zh)
    ew = ex;
    
    else
    ew = eb + (ex - eb)*(z - ds)/(zh - ds);
    
    ew *= wmf;
    
    return sqrt(e0*e0 + ew*ew);
}

void nhflow_suspended_IM1::suspsource(lexer* p, fdm_nhf *d, double *CONC, sediment_fdm *s)
{    
    double zdist,wsb;
    
    const double Re_p = s->ws*p->S20/p->W2;
    const double nval = (4.7 + 0.41*pow(Re_p,0.75))/(1 + 0.175*pow(Re_p,0.75));
    
    // no exchange velocity where the water column has no exchange with the bed in this solve (dry columns, columns
    // not deeper than the film, solids): the Exner step takes wsx (cbn - cb) (sediment_exner::susp_ED)
    SLICELOOP4
    s->wsx(i,j) = 0.0;
    
    count=0;
    LOOP
    {   
        // exchange with the bed only where the Exner equation applies it (erodible region S71-S72, active region S77,
        // DFBED>0),
        // otherwise erosion from or deposition onto a fixed bed creates or deletes sediment
        // E - D = ws (c_a - c_0/rbe) = wsx (cbe - c_0), wsx = ws/rbe: pick-up ws c_a at the reference level z = a
        // and deposition with the near-bed concentration c_0/rbe of the Rouse profile in the bottom cell
        // (bedconc_VR: cbe = rbe c_a is the cell mean). The equilibrium c_0 = cbe is that of ws (cbe - c_0); away
        // from it the exchange does not slow down with the thickness of the bottom cell (rbe << 1 in a thick
        // cell). S 127 1: the fall velocity hindered with the concentration of the cell, as at the faces above.
        if(k==0 && p->DF[IJK]>0 && WETS[IJ]==1 && p->DFBED[IJ]>0 && p->XP[IP]>=p->S71 && p->XP[IP]<=p->S72 && p->XP[IP]>p->S77_xs && p->XP[IP]<p->S77_xe)
        {
        zdist = p->DZN[KP]*d->WL(i,j);
        
        wsb = s->ws;
        
        if(p->S127==1)
        wsb *= pow(MAX(1.0 - MAX(d->CONC[IJK],0.0)/0.635, 0.0), nval);
        
        s->wsx(i,j) = wsb/MAX(s->rbe(i,j),1.0e-8);
        
        d->rhsvec.V[count]  += s->wsx(i,j)*s->cbe(i,j)/zdist;
        d->M.p[count] += s->wsx(i,j)/zdist;
        }
        
	++count;
    }
}

void nhflow_suspended_IM1::inflow_conc(lexer *p, fdm_nhf *d, sediment_fdm *s)
{
    // prescribed inflow concentration (S 124 >= 0, or the time series of S 129 2): the inflow ghost columns (IO 1)
    // at the x- edge carry the depth-averaged concentration C_in with the profile of the first column (uniform
    // while that column is clear); bcsusp_start takes them as the upwind (Dirichlet) value of the inflow face.
    // C_in < 0: zero gradient (the face coefficient is folded into the diagonal). All four edges of the domain.
    cin_on = 0;
    
    const double cin = (s->pinflow!=nullptr) ? s->pinflow->conc(p) : p->S124;
    
    if(cin<0.0)
    return;
    
    cin_on = 1;
    
    double cm;
    
    // multi-block grid: the inflow faces of the blocks (G 54 type 1, 3), the cells of gcin next to the ghost cells
    // with IO 1 (nhflow_amr::open_lists)
    if(p->geo_mb>0 || p->amr_own_io==1)
    {
        for(int q=0; q<p->gcin_count; ++q)
        if(p->gcin[q][3]==1 && p->gcin[q][2]==0)
        {
        i=p->gcin[q][0];
        j=p->gcin[q][1];
        cm=0.0;

            for(k=0; k<p->knoz; ++k)
            cm += MAX(d->CONC[IJK],0.0)*p->DZN[KP];

            for(k=0; k<p->knoz; ++k)
            if(p->IO[Im1JK]==1)
            d->CONC[Im1JK] = d->CONC[Im2JK] = d->CONC[Im3JK] = (cm>1.0e-12) ? cin*MAX(d->CONC[IJK],0.0)/cm : cin;
        }

        return;
    }

    // x-
    if(p->origin_i==0)
    for(j=0; j<p->knoy; ++j)
    {
    i=0;
    cm=0.0;
    
        for(k=0; k<p->knoz; ++k)
        cm += MAX(d->CONC[IJK],0.0)*p->DZN[KP];
    
        for(k=0; k<p->knoz; ++k)
        if(p->IO[Im1JK]==1)
        d->CONC[Im1JK] = d->CONC[Im2JK] = d->CONC[Im3JK] = (cm>1.0e-12) ? cin*MAX(d->CONC[IJK],0.0)/cm : cin;
    }
    
    // x+
    if(p->origin_i+p->knox==p->gknox)
    for(j=0; j<p->knoy; ++j)
    {
    i=p->knox-1;
    cm=0.0;
    
        for(k=0; k<p->knoz; ++k)
        cm += MAX(d->CONC[IJK],0.0)*p->DZN[KP];
    
        for(k=0; k<p->knoz; ++k)
        if(p->IO[Ip1JK]==1)
        d->CONC[Ip1JK] = d->CONC[Ip2JK] = d->CONC[Ip3JK] = (cm>1.0e-12) ? cin*MAX(d->CONC[IJK],0.0)/cm : cin;
    }
    
    // y-
    if(p->j_dir==1 && p->origin_j==0)
    for(i=0; i<p->knox; ++i)
    {
    j=0;
    cm=0.0;
    
        for(k=0; k<p->knoz; ++k)
        cm += MAX(d->CONC[IJK],0.0)*p->DZN[KP];
    
        for(k=0; k<p->knoz; ++k)
        if(p->IO[IJm1K]==1)
        d->CONC[IJm1K] = d->CONC[IJm2K] = d->CONC[IJm3K] = (cm>1.0e-12) ? cin*MAX(d->CONC[IJK],0.0)/cm : cin;
    }
    
    // y+
    if(p->j_dir==1 && p->origin_j+p->knoy==p->gknoy)
    for(i=0; i<p->knox; ++i)
    {
    j=p->knoy-1;
    cm=0.0;
    
        for(k=0; k<p->knoz; ++k)
        cm += MAX(d->CONC[IJK],0.0)*p->DZN[KP];
    
        for(k=0; k<p->knoz; ++k)
        if(p->IO[IJp1K]==1)
        d->CONC[IJp1K] = d->CONC[IJp2K] = d->CONC[IJp3K] = (cm>1.0e-12) ? cin*MAX(d->CONC[IJK],0.0)/cm : cin;
    }
}

void nhflow_suspended_IM1::bcsusp_start(lexer *p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s, double *CONC)
{
        n=0;
        LOOP
        {
            if(p->DF[IJK]>0 && WETS[IJ]==1)
            {
            // closed faces (walls, domain edges, solid and dry neighbours, bed, free surface):
            // implicit zero gradient, the off-diagonal is folded into the diagonal, so the
            // diffusive flux through the face is exactly zero (explicit C^n left a flux ~ C^(n+1)-C^n);
            // at inflow edges the inflow concentration is the cell value
            if(cin_on==1 && (i+p->origin_i==0 || p->geo_mb>0 || p->amr_own_io==1) && p->IO[Im1JK]==1 && p->DF[Im1JK]>0)
            {
            d->rhsvec.V[n] -= d->M.s[n]*CONC[Im1JK];
            d->M.s[n] = 0.0;
            }
            
            if(cin_on==1 && i+p->origin_i==p->gknox-1 && p->IO[Ip1JK]==1 && p->DF[Ip1JK]>0)
            {
            d->rhsvec.V[n] -= d->M.n[n]*CONC[Ip1JK];
            d->M.n[n] = 0.0;
            }
            
            if(cin_on==1 && p->j_dir==1 && j+p->origin_j==0 && p->IO[IJm1K]==1 && p->DF[IJm1K]>0)
            {
            d->rhsvec.V[n] -= d->M.e[n]*CONC[IJm1K];
            d->M.e[n] = 0.0;
            }
            
            if(cin_on==1 && p->j_dir==1 && j+p->origin_j==p->gknoy-1 && p->IO[IJp1K]==1 && p->DF[IJp1K]>0)
            {
            d->rhsvec.V[n] -= d->M.w[n]*CONC[IJp1K];
            d->M.w[n] = 0.0;
            }
            
            if(p->flag4[Im1JK]<0 || p->DF[Im1JK]<0 || WETS[Im1J]==0)
            {
            d->M.p[n] += d->M.s[n];
            d->M.s[n] = 0.0;
            }
            
            if(p->flag4[Ip1JK]<0 || p->DF[Ip1JK]<0 || WETS[Ip1J]==0)
            {
            d->M.p[n] += d->M.n[n];
            d->M.n[n] = 0.0;
            }
            
            if(p->j_dir==1)
            if(p->flag4[IJm1K]<0 || p->DF[IJm1K]<0 || WETS[IJm1]==0)
            {
            d->M.p[n] += d->M.e[n];
            d->M.e[n] = 0.0;
            }
            
            if(p->j_dir==1)
            if(p->flag4[IJp1K]<0 || p->DF[IJp1K]<0 || WETS[IJp1]==0)
            {
            d->M.p[n] += d->M.w[n];
            d->M.w[n] = 0.0;
            }
            
            // bed: no diffusive flux, the exchange with the bed is in suspsource (implicit zero gradient)
            if(k==0)
            {
            d->M.p[n] += d->M.b[n];
            d->M.b[n] = 0.0;
            }
            
            if((p->flag4[IJKm1]<0 || p->DF[IJKm1]<0) && k>0)
            {
            d->M.p[n] += d->M.b[n];
            d->M.b[n] = 0.0;
            }
            
            if((p->flag4[IJKp1]<0 || p->DF[IJKp1]<0) && k<p->knoz-1)
            {
            d->M.p[n] += d->M.t[n];
            d->M.t[n] = 0.0;
            }
            
            // free surface: impermeable, implicit zero gradient (no diffusive loss)
            if(k==p->knoz-1)
            {
            d->M.p[n] += d->M.t[n];
            d->M.t[n] = 0.0;
            }
            }

        ++n;
        }
        
        
    // turn off inside direct forcing body
        n=0;
        LOOP
        {
            if(p->DF[IJK]<0 || WETS[IJ]==0)
            {
            d->M.p[n] = 1.0;

            d->M.n[n] = 0.0;
            d->M.s[n] = 0.0;

            d->M.w[n] = 0.0;
            d->M.e[n] = 0.0;

            d->M.t[n] = 0.0;
            d->M.b[n] = 0.0;
            
            d->rhsvec.V[n] = 0.0;
            }
        ++n;
        }
}

void nhflow_suspended_IM1::fillconc(lexer* p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s)
{
    k=0;
    SLICELOOP4
    {
    if(p->DF[IJK]<0 || WETS[IJ]==0)
    s->cb(i,j) = 0.0;
    
        if(p->DF[IJK]>0 && WETS[IJ]==1)
        {
            // cell value at the level of cbe (bedconc_VR gives cbe at the first cell centre); no upper
            // cap, the bed exchange in suspsource() uses the unclipped concentration
            s->cb(i,j) = MAX(d->CONC[IJK],0.0);
        }
    }    
    pgc->gcsl_start4(p,s->cb,1);
    
    
    double Uh;
    
    SEDSLICELOOP
    s->qbs(i,j) = 0.0;
    
    SEDSLICELOOP
    KLOOP
    {
        Uh = sqrt(d->U[IJK]*d->U[IJK] + d->V[IJK]*d->V[IJK]);
        
        s->qbs(i,j) += Uh*d->CONC[IJK]*p->DZN[KP]*d->WL(i,j);
    }
    
    pgc->gcsl_start4(p,s->qbs,1);
}

void nhflow_suspended_IM1::clearrhs(lexer* p, fdm_nhf *d)
{
    n=0;
    LOOP
    {    
    d->rhsvec.V[n]=0.0;
    d->L[IJK]=0.0;
    
    
            d->M.p[n] = 0.0;

            d->M.n[n] = 0.0;
            d->M.s[n] = 0.0;

            d->M.w[n] = 0.0;
            d->M.e[n] = 0.0;

            d->M.t[n] = 0.0;
            d->M.b[n] = 0.0;
	++n;
    }
}

void nhflow_suspended_IM1::exchange_sum(lexer *p, fdm_nhf *d, sediment_fdm *s)
{
    // the implicit exchange of the solve, wsx (cbe - c_0) on the cells of suspsource; the bed takes it from the
    // start of the sediment transport on (susp_ED: sediment_fdm::started)
    if(p->S62!=1 || !sediment_fdm::started(p))
    return;
    
    k=0;
    SLICELOOP4
    if(p->DF[IJK]>0 && WETS[IJ]==1 && p->DFBED[IJ]>0 && p->XP[IP]>=p->S71 && p->XP[IP]<=p->S72 && p->XP[IP]>p->S77_xs && p->XP[IP]<p->S77_xe)
    ED(i,j) += s->wsx(i,j)*(s->cbe(i,j) - d->CONC[IJK])*p->dt;
    
    acc[0] += p->dt;
    acc[1] += 1.0;
}

void nhflow_suspended_IM1::bed_rate(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    // one flow step since the last bed update: the bed takes ws (cbn - cb) of that step (susp_ED);
    // several flow steps (S 44 > 1, S 42 2, 3): the mean rate of all of them, so that with S 15 4 the bed takes
    // exactly the exchange of the water column
    s->edrate = nullptr;
    s->edtime = acc[0];
    
    if(acc[1]<1.5 || acc[0]<=0.0)
    return;
    
    SLICELOOP4
    RT(i,j) = ED(i,j)/acc[0];
    
    pgc->gcsl_start4(p,RT,1);
    
    s->edrate = &RT;
}

void nhflow_suspended_IM1::bed_done(lexer *p, sediment_fdm *s)
{
    SLICEBASELOOP
    ED(i,j) = 0.0;
    
    acc[0] = acc[1] = 0.0;
    s->edrate = nullptr;
    s->edtime = 0.0;
}

/*--------------------------------------------------------------------
The horizontal flux of the suspended load in the bottom cell. The sand of the bottom cell lies near the bed, where the
velocity is well below the cell mean: the product of the two cell means moves too much sand, the more the thicker the
bottom cell. The flux of the water of the bottom layer times rbu of the upstream column (bedconc_VR: logarithmic velocity
and Rouse profile over the cell): 1 for a uniform concentration and for a bottom cell below the reference level z = a.
FXS, FYS: the fluxes of the sediment, set by wave_flux with phase-averaged waves (wf), otherwise those of the water
--------------------------------------------------------------------*/
void nhflow_suspended_IM1::bed_flux(lexer *p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s, bool wf)
{
    if(!wf)
    {
    const int n = p->imax*p->jmax*(p->kmax+2);

        if(FXS==nullptr)
        {
        p->Darray(FXS,n);
        p->Darray(FYS,n);
        }

        for(int q=0; q<n; ++q)
        {
        FXS[q] = d->FEx[q];
        FYS[q] = d->FEy[q];
        }
    }

    pgc->gcsl_start4(p,s->rbu,1);

    k=0;

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    FXS[IJK] *= FXS[IJK]>0.0 ? s->rbu(i,j) : s->rbu(i+1,j);

    if(p->j_dir==1)
    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    FYS[IJK] *= FYS[IJK]>0.0 ? s->rbu(i,j) : s->rbu(i,j+1);
}

/*--------------------------------------------------------------------
Phase-averaged waves (S 110): the horizontal fluxes of the suspended load, as in SFLOW (sediment_susp2D)

current   the suspended load moves with the Eulerian current (S 119 0). With the radiation stress (A 751 1) the fluxes of
          NHFLOW are Lagrangian, their depth sum in a closed flume zero: the Stokes transport M of the faces is taken out
          of every layer, and the return flow (undertow) carries the sand seawards. Before, it carried almost nothing.
          With the vortex force (A 751 2) the fluxes are Eulerian; S 119 1 takes the Lagrangian current.
          The Stokes transport leaves through the surface: the vertical fluxes get sigma div(M), no sand crosses the surface
waves     the asymmetry transport velocity ua of S 117 in the direction of the waves, in every layer
--------------------------------------------------------------------*/
bool nhflow_suspended_IM1::wave_flux(lexer *p, fdm_nhf *d, sediment_fdm *s)
{
    if(s->pwave==nullptr || p->geo_curv==1)
    return false;

    const int n = p->imax*p->jmax*(p->kmax+2);

    if(FXS==nullptr)
    {
    p->Darray(FXS,n);
    p->Darray(FYS,n);
    }

    sediment_waves *w = s->pwave;
    seastate_coupling *st = d->wave;

    double sgn = 0.0;

    if(st!=nullptr)
    sgn = p->A751==2 ? (p->S119==1 ? 1.0 : 0.0) : (p->S119==1 ? 0.0 : -1.0);

    const double r = st!=nullptr ? sgn*st->stokes_ramp(p) : 0.0;

    // flux through the face between (a,b) and (a+ia,b+ja) that the sediment has in addition, per layer: ms the Stokes
    // transport, the return value with the asymmetry velocity
    auto face = [&](int a, int b, int ia, int ja, double &ms)
    {
        const int q = (a-p->imin)*p->jmax + (b-p->jmin);
        const int qp = (a+ia-p->imin)*p->jmax + (b+ja-p->jmin);
        const bool e1 = ia==1 ? a+p->origin_i==-1 : b+p->origin_j==-1;
        const bool e2 = ia==1 ? a+p->origin_i==p->gknox-1 : b+p->origin_j==p->gknoy-1;

        ms = 0.0;

        // walls and solids are closed, the domain edges as in the flow
        if((!e1 && (p->flagslice4[q]<0 || p->wet[q]==0)) || (!e2 && (p->flagslice4[qp]<0 || p->wet[qp]==0)))
        return 0.0;

        double f = 0.0;

        if(r!=0.0 && st->wave_active(a,b)==1 && st->wave_active(a+ia,b+ja)==1)
        {
        slice4 &M = ia==1 ? st->stokes_x() : st->stokes_y();
        ms = r*0.5*(M(a,b) + M(a+ia,b+ja));
        }

        if(!e1 && !e2)
        {
        slice4 &ed = ia==1 ? w->ex : w->ey;
        f = 0.5*(w->ua(a,b)*ed(a,b)*d->WL(a,b) + w->ua(a+ia,b+ja)*ed(a+ia,b+ja)*d->WL(a+ia,b+ja));
        }

        return f + ms;
    };

    auto closed = [&](double *F)
    {
        KLOOP
        if(fabs(F[IJK])>1.0e-14)
        return false;

        return true;
    };

    for(int q=0; q<n; ++q)
    {
    FXS[q] = d->FEx[q];
    FYS[q] = d->FEy[q];
    }

    slice4 &dm = DIVMS;

    SLICELOOP4
    dm(i,j) = 0.0;

    double ms;

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        const double f = face(i,j,1,0,ms);
        const bool edge = i+p->origin_i==-1 || i+p->origin_i==p->gknox-1;

        if((f==0.0 && ms==0.0) || (edge && closed(d->FEx)))
        continue;

        KLOOP
        FXS[IJK] += f;

        if(i>=0)
        dm(i,j) += ms/p->DXN[IP];

        if(i+1<p->knox)
        dm(i+1,j) -= ms/p->DXN[IP1];
    }

    if(p->j_dir==1)
    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    {
        const double f = face(i,j,0,1,ms);
        const bool edge = j+p->origin_j==-1 || j+p->origin_j==p->gknoy-1;

        if((f==0.0 && ms==0.0) || (edge && closed(d->FEy)))
        continue;

        KLOOP
        FYS[IJK] += f;

        if(j>=0)
        dm(i,j) += ms/p->DYN[JP];

        if(j+1<p->knoy)
        dm(i,j+1) -= ms/p->DYN[JP1];
    }

    // continuity of the layers with the fluxes changed: the water between the bed and sigma leaves through the sigma face
    FLOOP
    if(k>0 && k<p->knoz && p->DF[IJK]>0 && WETS[IJ]==1)
    WVEL[FIJK] -= p->ZN[KP]*dm(i,j);

    return true;
}
