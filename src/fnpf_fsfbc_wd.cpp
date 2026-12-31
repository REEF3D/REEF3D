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

#include"fnpf_fsfbc_terms.h"
#include "fnpf_fsfbc_wd.h"
#include "fnpf_fx_mean.h"
#include "lexer.h"
#include "fdm_fnpf.h"
#include "ghostcell.h"
#include "field4.h"
#include "convection.h"
#include "ioflow.h"
#include "solver.h"
#include "reini.h"
#include "fnpf_coastline.h"
#include "sflow_bicgstab.h"
#include "wind_f.h"
#include "fnpf_ice.h"
#include "wind_v.h"

fnpf_fsfbc_wd::fnpf_fsfbc_wd(lexer *p, fdm_fnpf *c, ghostcell *pgc) : fnpf_breaking(p,c,pgc),wetcoast(p),
                                                                      ef(p),df(p),wetage(p),wdfront(p),wd_dvol(p),wd_nwet(p),eta_ref(p),fi_ref(p),
                                                                      wdconn(p),wdref(p),wdL(p),wdS(p),
                                                                      pconvec(std::in_place_type<fnpf_voiddisc>, p),
                                                                      pdx(std::in_place_type<fnpf_hires>),
                                                                      pddx(std::in_place_type<fnpf_ddx_cds2>)
{
    if(p->A311==1)
        pconvec.emplace<fnpf_cds2_wd>(p,c);
    else if(p->A311==2)
        pconvec.emplace<fnpf_cds4_wd>(p);
    else if(p->A311==3)
        pconvec.emplace<fnpf_weno3>(p);
    else if(p->A311==4  || p->A311==5)
    {
        pconvec.emplace<fnpf_weno5_wd>(p);
        pconeta.emplace(p);
        dqF.emplace(p);
        dqE.emplace(p);
    }
    else if(p->A311==6)
        pconvec.emplace<fnpf_cds6_wd>(p);

    if(p->A312==3)
    {
        pdx.emplace<fnpf_cds4>(p);
        pddx.emplace<fnpf_ddx_cds4>();
    }

    pcoast = new fnpf_coastline(p);

    // the global BiCGStab of the damping (11 vectors of the 2D grid) only when its Jacobi does not
    // converge (damping_local): made then
    psolv = nullptr;

    // wind forcing
    if(p->A370>0)
        pwind = new wind_f(p);
    else // p->A370==0
        pwind = new wind_v(p);

    coastline_count = 0;
    wd_flagcount = -1;

    c->wd_criterion=p->A344;

    dist3=0.0;

    if(p->A341>0.0 && p->j_dir==0)
        dist3=p->A341*(p->DXD);
    else if(p->A341>0.0 && p->j_dir==1)
        dist3=p->A341*0.5*(p->DXD+p->DYD);

    if(p->A342>0.0)
        dist3=p->A342;

    dist4=1.0*dist3;

    dist5=3.0*dist4;

    expinverse = 1.0/(exp(1.0)-1.0);

    count_n=0;

    p->Iarray(temp,p->imax*p->jmax);

    // 3D
    if(p->j_dir)
    {
        gcval_eta = 55;
        gcval_fifsf = 60;
    }
    // 2D
    else
    {
        gcval_eta = 155;
        gcval_fifsf = 160;
    }
}

fnpf_fsfbc_wd::~fnpf_fsfbc_wd()
{
}

void fnpf_fsfbc_wd::fsfdisc(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    SLICELOOP4
    c->WL(i,j) = MAX(c->wd_criterion, eta(i,j) + p->wd - c->bed(i,j));

    pgc->gcsl_start4(p,c->WL,50);

    // Ex,Ey upwinded by the sign of Fx,Fy (zero gradient at zero speed): the transport term -Fx Ex - Fy Ey of the
    // kinematic FSBC, the sigma metrics, breaking. Exu,Eyu symmetric (mean of both biases): the slope in
    // Fz(1+|grad eta|^2) and 0.5 Fz^2 (1+|grad eta|^2) (see fnpf_fsfbc::fsfdisc).
    // Fx,Fy: Godunov gradient of Fifsf (fnpf_godunov_grad, see fnpf_fsfbc::fsfdisc) where both WENO5 stencils
    // are wet, else as before. Ex,Ey upwinded by the sign of this Fx,Fy; where it is 0, by the sign of the
    // central difference of Fifsf.
    // A316==1: WENO5 Fx,Fy fall back to a first-order gradient from wet neighbours where the
    //          stencil is not fully wet (A316==0: zero).
    // bed curvature Bxx,Byy updated together with Bx,By.
    const int zerosym = 0;
    const int fallback = (p->A316==0) ? 0 : 1;

    // With shells on the water (REEF3D::CORAL, fluid_sheet) a step is repeated until the water and the shells agree, so eta after
    // the step has to be a smooth, falling function of their pressure. At the edge of a shell Fifsf and eta have a kink and the
    // change of the upwind side at zero speed is a jump of deta/dt (kinematic FSBC): the passes went back and forth over it and
    // what was left became noise of the pressure. There the two sides (m: from the left, p: from the right) are blended over
    // speeds of the size of that jump, so that its slope stays below that of the pressure itself (both ~1/dx); where the flow is
    // smooth the jump and with it the width vanish and the gradients are the upwinded ones.
    const bool lid = c->lidp!=nullptr;
    // A 318 3: Fx, Fy the mean of both sides where the whole stencil is wet (fnpf_fx_mean.h)
    const bool fxm = p->A318==3;
    auto blend = [&](double vel, double dx, double w, double Fm, double Fp, double Em, double Ep, double &F, double &E)
    {
        const double e = 1.0e-4*sqrt(fabs(p->W22)*dx) + fabs(Fp*Ep - Fm*Em - w*(Ep*Ep - Em*Em));
        const double s = vel/sqrt(vel*vel + e*e);
        F = 0.5*((1.0 + s)*Fm + (1.0 - s)*Fp);
        E = 0.5*((1.0 + s)*Em + (1.0 - s)*Ep);
    };

    std::visit([&](auto &conv, auto &ddx, auto &dx)
    {
        // WENO5: Fifsf through the wet-dry aware fnpf_weno5_wd, eta through fnpf_weno5,
        // both on face divided differences computed once per direction
        if constexpr(std::is_same_v<std::decay_t<decltype(conv)>, fnpf_weno5_wd>)
        {
            conv.dsdiffx(Fifsf,*dqF);
            pconeta->dsdiffx(eta,*dqE);

            SLICELOOP4
            WETDRY
            {
                const double uvel = (Fifsf(i+1,j) - Fifsf(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);

                if(lid)
                {
                    blend(uvel,p->DXP[IP],c->Fz(i,j),conv.dswenox_dq_wd(*dqF,1.0,zerosym,fallback),conv.dswenox_dq_wd(*dqF,-1.0,zerosym,fallback),
                          pconeta->dswenox_dq(*dqE,1.0),pconeta->dswenox_dq(*dqE,-1.0),c->Fx(i,j),c->Ex(i,j));
                    c->Exu(i,j) = c->Ex(i,j);
                }
                else
                {
                    c->Fx(i,j) = conv.dswenox_dq_wd_god(*dqF,uvel,zerosym,fallback);
                    c->Ex(i,j) = pconeta->dswenox_dq(*dqE,c->Fx(i,j)!=0.0 ? c->Fx(i,j) : uvel);
                    c->Exu(i,j) = pconeta->dswenox_dq_sym(*dqE);
                }

                if(fxm && p->wet[Im3J]>0 && p->wet[Im2J]>0 && p->wet[Im1J]>0 && p->wet[Ip1J]>0 && p->wet[Ip2J]>0 && p->wet[Ip3J]>0)
                    c->Fx(i,j) = fnpf_fx_mean(c->Fx(i,j),conv.dswenox_dq_wd(*dqF,1.0,zerosym,fallback),conv.dswenox_dq_wd(*dqF,-1.0,zerosym,fallback),
                                              fnpf_front_x(eta,c->WL,i,j));

                c->Exx(i,j) = ddx.sxx(p,eta);

                c->Bx(i,j) = dx.sx(p,c->depth,1.0);

                c->Bxx(i,j) = ddx.sxx(p,c->depth);
            }

            // 3D
            if(p->j_dir)
            {
                conv.dsdiffy(Fifsf,*dqF);
                pconeta->dsdiffy(eta,*dqE);

                SLICELOOP4
                WETDRY
                {
                    const double vvel = (Fifsf(i,j+1) - Fifsf(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);

                    if(lid)
                    {
                        blend(vvel,p->DYP[JP],c->Fz(i,j),conv.dswenoy_dq_wd(*dqF,1.0,zerosym,fallback),conv.dswenoy_dq_wd(*dqF,-1.0,zerosym,fallback),
                              pconeta->dswenoy_dq(*dqE,1.0),pconeta->dswenoy_dq(*dqE,-1.0),c->Fy(i,j),c->Ey(i,j));
                        c->Eyu(i,j) = c->Ey(i,j);
                    }
                    else
                    {
                        c->Fy(i,j) = conv.dswenoy_dq_wd_god(*dqF,vvel,zerosym,fallback);
                        c->Ey(i,j) = pconeta->dswenoy_dq(*dqE,c->Fy(i,j)!=0.0 ? c->Fy(i,j) : vvel);
                        c->Eyu(i,j) = pconeta->dswenoy_dq_sym(*dqE);
                    }

                    if(fxm && p->wet[IJm3]>0 && p->wet[IJm2]>0 && p->wet[IJm1]>0 && p->wet[IJp1]>0 && p->wet[IJp2]>0 && p->wet[IJp3]>0)
                        c->Fy(i,j) = fnpf_fx_mean(c->Fy(i,j),conv.dswenoy_dq_wd(*dqF,1.0,zerosym,fallback),conv.dswenoy_dq_wd(*dqF,-1.0,zerosym,fallback),
                                                  fnpf_front_y(eta,c->WL,i,j));

                    c->Eyy(i,j) = ddx.syy(p,eta);

                    c->By(i,j) = dx.sy(p,c->depth,1.0);

                    c->Byy(i,j) = ddx.syy(p,c->depth);
                }
            }
        }
        else
        {
            // symmetric gradient: identical to sx/sy for the central schemes, mean of both biases for WENO3
            auto sxs = [&](slice &f) {return 0.5*(conv.sx(p,f,1.0) + conv.sx(p,f,-1.0));};
            auto sys = [&](slice &f) {return 0.5*(conv.sy(p,f,1.0) + conv.sy(p,f,-1.0));};
            auto sxu = [&](slice &f, double vel) {return vel!=0.0 ? conv.sx(p,f,vel) : sxs(f);};
            auto syu = [&](slice &f, double vel) {return vel!=0.0 ? conv.sy(p,f,vel) : sys(f);};

            SLICELOOP4
            WETDRY
            {
                ivel = (Fifsf(i+1,j) - Fifsf(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);

                if(lid)
                {
                    blend(ivel,p->DXP[IP],c->Fz(i,j),conv.sx(p,Fifsf,1.0),conv.sx(p,Fifsf,-1.0),
                          conv.sx(p,eta,1.0),conv.sx(p,eta,-1.0),c->Fx(i,j),c->Ex(i,j));
                    c->Exu(i,j) = c->Ex(i,j);
                }
                else
                {
                    c->Fx(i,j) = fnpf_godunov_grad(conv.sx(p,Fifsf,1.0),conv.sx(p,Fifsf,-1.0));
                    c->Ex(i,j) = conv.sx(p,eta,c->Fx(i,j)!=0.0 ? c->Fx(i,j) : ivel);
                    c->Exu(i,j) = sxs(eta);
                }

                c->Exx(i,j) = ddx.sxx(p,eta);

                c->Bx(i,j) = dx.sx(p,c->depth,1.0);

                c->Bxx(i,j) = ddx.sxx(p,c->depth);

                // 3D
                if(p->j_dir)
                {
                    jvel = (Fifsf(i,j+1) - Fifsf(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);

                    if(lid)
                    {
                        blend(jvel,p->DYP[JP],c->Fz(i,j),conv.sy(p,Fifsf,1.0),conv.sy(p,Fifsf,-1.0),
                              conv.sy(p,eta,1.0),conv.sy(p,eta,-1.0),c->Fy(i,j),c->Ey(i,j));
                        c->Eyu(i,j) = c->Ey(i,j);
                    }
                    else
                    {
                        c->Fy(i,j) = fnpf_godunov_grad(conv.sy(p,Fifsf,1.0),conv.sy(p,Fifsf,-1.0));
                        c->Ey(i,j) = conv.sy(p,eta,c->Fy(i,j)!=0.0 ? c->Fy(i,j) : jvel);
                        c->Eyu(i,j) = sys(eta);
                    }

                    c->Eyy(i,j) = ddx.syy(p,eta);

                    c->By(i,j) = dx.sy(p,c->depth,1.0);

                    c->Byy(i,j) = ddx.syy(p,c->depth);
                }
            }
        }
    }, pconvec, pddx, pdx);

    // The bed slope and curvature of a wet cell at the coast, from the wet side only: the dry cell next
    // to it is a wall for the Laplace equation (fnpf_laplace_cds2), and its bed is not the bed of the water
    // column. Across a steep shore (quay wall, breakwater, cliff) the curvature over the dry cell is the
    // height of the shore over dx^2 and the slope of the 4th-order stencil (A 312 3) a part of it over dx:
    // through the sigma metrics the column at the wall then takes up and gives off water.
    // Bxx = Byy = 0 there (as Exx, Eyy at the front, A 336); A 312 3: the slope as A 312 2 (the limited
    // one-sided slopes, which is the wet-side slope or zero at a cliff).
    {
        const bool wide = (p->A312==3);
        
        auto limited = [](double v1, double v2)
        {
            double denom = fabs(v1) + fabs(v2);
            denom = fabs(denom)>1.0e-10?denom:1.0e10;
            return (v1*fabs(v2) + fabs(v1)*v2)/denom;
        };
        
        SLICELOOP4
        if(p->wet[IJ]==1)
        {
            if(p->wet[Im1J]==0 || p->wet[Ip1J]==0 || (wide && (p->wet[Im2J]==0 || p->wet[Ip2J]==0)))
            {
                c->Bxx(i,j) = 0.0;
                
                if(wide)
                c->Bx(i,j) = limited((c->depth(i+1,j)-c->depth(i,j))/p->DXP[IP], (c->depth(i,j)-c->depth(i-1,j))/p->DXP[IM1]);
            }
            
            if(p->j_dir==1)
            if(p->wet[IJm1]==0 || p->wet[IJp1]==0 || (wide && (p->wet[IJm2]==0 || p->wet[IJp2]==0)))
            {
                c->Byy(i,j) = 0.0;
                
                if(wide)
                c->By(i,j) = limited((c->depth(i,j+1)-c->depth(i,j))/p->DYP[JP], (c->depth(i,j)-c->depth(i,j-1))/p->DYP[JM1]);
            }
        }
    }

    // A343 2/3, A336 1: at the wet-dry front (dry cell inside the +-3 stencil)
    // the eta gradients are taken from wet cells only and Exx=Eyy=0. The eta WENO has no
    // wet-dry check and would otherwise read the film level of dry cells
    // (bed + A344, i.e. the land slope for A343 2), which enters Fz*(1+Ex^2+Ey^2),
    // the sigma metrics and the steepness breaking criterion. Same rule as the
    // A316 Fifsf fallback: upwind wet face, else the other wet face, else 0.
    if(p->A336==1 && (p->A343>=2 || (p->A343==1 && p->A337>=1)))
    {
        auto onesided = [](bool bw, bool fw, double gb, double gf, double vel)
        {
            if(vel>0.0 && bw) return gb;
            if(vel<0.0 && fw) return gf;
            if(bw && fw)      return 0.5*(gb+gf);
            if(bw)            return gb;
            if(fw)            return gf;
            return 0.0;
        };

        SLICELOOP4
        if(p->wet[IJ]==1 && wdfront(i,j)==1)
        {
            // x
            const bool bw = (p->wet[Im1J]==1);
            const bool fw = (p->wet[Ip1J]==1);
            const double gb = bw ? (eta(i,j)-eta(i-1,j))/p->DXP[IM1] : 0.0;
            const double gf = fw ? (eta(i+1,j)-eta(i,j))/p->DXP[IP] : 0.0;

            c->Ex(i,j) = onesided(bw,fw,gb,gf, c->Fx(i,j));
            c->Exu(i,j) = onesided(bw,fw,gb,gf, 0.0);   // symmetric: mean of the wet sides
            
            // no surface curvature in the sigma metrics at the front: the film
            // depth W jumps between columns there and Exx/W (sigxx) turned 2dx
            // noise of a few-mm film into a Laplace blow-up
            c->Exx(i,j) = 0.0;

            // y
            if(p->j_dir==1)
            {
                const bool bs = (p->wet[IJm1]==1);
                const bool fs = (p->wet[IJp1]==1);
                const double hb = bs ? (eta(i,j)-eta(i,j-1))/p->DYP[JM1] : 0.0;
                const double hf = fs ? (eta(i,j+1)-eta(i,j))/p->DYP[JP] : 0.0;

                c->Ey(i,j) = onesided(bs,fs,hb,hf, c->Fy(i,j));
                c->Eyu(i,j) = onesided(bs,fs,hb,hf, 0.0);
                
                c->Eyy(i,j) = 0.0;
            }
        }
    }
}

void fnpf_fsfbc_wd::fsfdisc_ini(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    SLICELOOP4
    {
        c->Ex(i,j) = 0.0;
        c->Ey(i,j) = 0.0;

        c->Exu(i,j) = 0.0;
        c->Eyu(i,j) = 0.0;

        c->Fx(i,j) = 0.0;
        c->Fy(i,j) = 0.0;

        c->K(i,j) = 0.0;
    }

    // Bx from the same symmetric operator as in fsfdisc, Bxx from the depth
    slice &bdd = c->depth;

    std::visit([&](auto &conv, auto &ddx, auto &dx)
    {
        auto bsx = [&](slice &f) {return dx.sx(p,f,1.0);};
        auto bsy = [&](slice &f) {return dx.sy(p,f,1.0);};

        // 3D
        if(p->j_dir)
        {
            SLICELOOP4
            {
                c->Bx(i,j) = bsx(c->depth);
                c->By(i,j) = bsy(c->depth);

                c->Bxx(i,j) = ddx.sxx(p,bdd);
                c->Byy(i,j) = ddx.syy(p,bdd);
            }
        }
        // 2D
        else
        {
            SLICELOOP4
            {
                c->Bx(i,j) = bsx(c->depth);
                c->Bxx(i,j) = ddx.sxx(p,bdd);
            }
        }
    }, pconvec, pddx, pdx);

    pgc->gcsl_start4(p,c->Bx,1);
    pgc->gcsl_start4(p,c->By,1);

    SLICELOOP4
    p->wet[IJ]=1;

    pgc->gcsl_start4Vint(p,p->wet,50);

}

void fnpf_fsfbc_wd::fsfwvel(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    // fi
    std::visit([&](auto &conv)
    {
        FFILOOP4
        {
            if(p->wet[IJ]==1)
                c->Fz(i,j) = p->sigz[IJ]*conv.sz(p,c->Fi);
            else if(p->wet[IJ]==0)
                c->Fz(i,j) = 0.0;
        }
    }, pconvec);

    if(p->count>0)
        coastline_Fz(p,c,pgc,c->Fz);

    hull_jet(p,c,pgc);
}

void fnpf_fsfbc_wd::kfsfbc(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(p->A314==1)
    {
        SLICELOOP4
        {
            if(p->wet[IJ]==1)
                c->K(i,j) =  c->Fz(i,j);
            else if(p->wet[IJ]==0)
                c->K(i,j) = 0.0;
        }
    }
    else if(p->A314==2)
    {
        SLICELOOP4
        {
            if(p->wet[IJ]==1)
                // transport with the upwind Ex,Ey; |grad eta|^2 with the symmetric Exu,Eyu
                c->K(i,j) = fnpf_kfsfbc_term(c->Fx(i,j),c->Fy(i,j),c->Fz(i,j),c->Ex(i,j),c->Ey(i,j),c->Exu(i,j),c->Eyu(i,j));
            else if(p->wet[IJ]==0)
                c->K(i,j) = 0.0;
        }
    }
}

void fnpf_fsfbc_wd::dfsfbc(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta)
{
    // ice floes: c->K still holds the kinematic tendency deta/dt of this stage
    if(c->ice!=nullptr)
    c->ice->store_etat(p,c,c->K);
    
    if(p->A314==1)
    {
        SLICELOOP4
        {
            if(p->wet[IJ]==1)
                c->K(i,j) = - fabs(p->W22)*eta(i,j);

            else if(p->wet[IJ]==0)
                c->K(i,j) = 0.0;
        }
    }
    else if(p->A314==2)
    {
        SLICELOOP4
        {
            if(p->wet[IJ]==1)
                c->K(i,j) = fnpf_dfsfbc_term(c->Fx(i,j),c->Fy(i,j),c->Fz(i,j),c->Exu(i,j),c->Eyu(i,j),fabs(p->W22),eta(i,j));
            else if(p->wet[IJ]==0)
                c->K(i,j) = 0.0;
        }
    }

    pwind->wind_forcing_fnpf(p,c,pgc,c->K,eta);
    
    // Ice floes: compliant-lid pressure, dFi/dt = ... - p_ice/rho_w
    if(c->ice!=nullptr)
    c->ice->lid_forcing(p,c,c->K,eta);

    // shells on the water (REEF3D::CORAL): their pressure, dFi/dt = ... - p/rho_w
    if(c->lidp!=nullptr)
    SLICELOOP4
    if(p->wet[IJ]==1)
    c->K(i,j) -= (c->lidp[IJ] + c->lidt*c->lidq[IJ])/p->W1;
}

