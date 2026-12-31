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
#include "fnpf_fsfbc.h"
#include "fnpf_fx_mean.h"
#include "lexer.h"
#include "fdm_fnpf.h"
#include "ghostcell.h"
#include "field4.h"
#include "convection.h"
#include "ioflow.h"
#include "solver.h"
#include "reini.h"

#include "sflow_bicgstab.h"

#include "wind_f.h"
#include "fnpf_ice.h"
#include "wind_v.h"

using namespace std;

fnpf_fsfbc::fnpf_fsfbc(lexer *p, fdm_fnpf *c, ghostcell *pgc) : fnpf_breaking(p,c,pgc), ef(p), df(p), pconvec(std::in_place_type<fnpf_voiddisc>, p),
                                                                                                            pddx(std::in_place_type<fnpf_ddx_cds2>)
{
    if(p->A311==1)
        pconvec.emplace<fnpf_cds2>(p);
    else if(p->A311==2)
        pconvec.emplace<fnpf_cds4>(p);
    else if(p->A311==3)
        pconvec.emplace<fnpf_weno3>(p);
    else if(p->A311==4 || p->A311==5)
    {
        pconvec.emplace<fnpf_weno5>(p);
        dqF.emplace(p);
        dqE.emplace(p);
    }
    else if(p->A311==6)
        pconvec.emplace<fnpf_cds6>(p);

    if(p->A312==3)
        pddx.emplace<fnpf_ddx_cds4>();

    if(p->A350>0)
    psolv = new sflow_bicgstab(p,pgc);

    // wind forcing
    if(p->A370>0)
    pwind = new wind_f(p);
    else //p->A370==0
    pwind = new wind_v(p);

    c->wd_criterion=p->A344;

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

fnpf_fsfbc::~fnpf_fsfbc()
{
}

void fnpf_fsfbc::fsfdisc(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    SLICELOOP4
    c->WL(i,j) = MAX(0.0, eta(i,j) + p->wd - c->bed(i,j));

    pgc->gcsl_start4(p,c->WL,50);

    // Ex,Ey upwinded by the sign of Fx,Fy (zero gradient at zero speed): the transport term -Fx Ex - Fy Ey of the
    // kinematic FSBC, the sigma metrics, breaking. Exu,Eyu symmetric (mean of both biases): the slope in
    // Fz(1+|grad eta|^2) and 0.5 Fz^2 (1+|grad eta|^2). An upwind slope there takes the steep flank of a crest,
    // |grad eta|^2 > 0 at every crest, and Fz|grad eta|^2 lifts the crest further (OC5 heave plate, 2026-12-19).
    // Fx,Fy: Godunov gradient of Fifsf from both biases (fnpf_godunov_grad): the upwind gradient where Fifsf is
    // monotone, 0 at a Fifsf dip. Ex,Ey upwinded by the sign of this Fx,Fy; where it is 0, by the sign of the
    // central difference of Fifsf as before.
    // With shells on the water (REEF3D::CORAL, fluid_sheet) a step is repeated until the water and the shells agree, so eta after
    // the step has to be a smooth, falling function of their pressure. At the edge of a shell Fifsf and eta have a kink and the
    // change of the upwind side at zero speed is a jump of deta/dt (kinematic FSBC): the passes went back and forth over it and
    // what was left became noise of the pressure. There the two sides (m: from the left, p: from the right) are blended over
    // speeds of the size of that jump, so that its slope stays below that of the pressure itself (both ~1/dx); where the flow is
    // smooth the jump and with it the width vanish and the gradients are the upwinded ones.
    const bool lid = c->lidp!=nullptr;
    // A 318 3: Fx, Fy the mean of both sides (fnpf_fx_mean.h)
    const bool fxm = p->A318==3;
    auto blend = [&](double vel, double dx, double w, double Fm, double Fp, double Em, double Ep, double &F, double &E)
    {
        const double e = 1.0e-4*sqrt(fabs(p->W22)*dx) + fabs(Fp*Ep - Fm*Em - w*(Ep*Ep - Em*Em));
        const double s = vel/sqrt(vel*vel + e*e);
        F = 0.5*((1.0 + s)*Fm + (1.0 - s)*Fp);
        E = 0.5*((1.0 + s)*Em + (1.0 - s)*Ep);
    };

    std::visit([&](auto &conv, auto &ddx)
    {
        // WENO5: face divided differences once per field and direction, inlined stencils
        if constexpr(std::is_same_v<std::decay_t<decltype(conv)>, fnpf_weno5>)
        {
            conv.dsdiffx(Fifsf,*dqF);
            conv.dsdiffx(eta,*dqE);

            SLICELOOP4
            {
                const double uvel = (Fifsf(i+1,j) - Fifsf(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);

                if(lid)
                {
                    blend(uvel,p->DXP[IP],c->Fz(i,j),conv.dswenox_dq(*dqF,1.0),conv.dswenox_dq(*dqF,-1.0),
                          conv.dswenox_dq(*dqE,1.0),conv.dswenox_dq(*dqE,-1.0),c->Fx(i,j),c->Ex(i,j));
                    c->Exu(i,j) = c->Ex(i,j);
                }
                else
                {
                    c->Fx(i,j) = fnpf_godunov_grad(conv.dswenox_dq(*dqF,1.0),conv.dswenox_dq(*dqF,-1.0));
                    c->Ex(i,j) = conv.dswenox_dq(*dqE,c->Fx(i,j)!=0.0 ? c->Fx(i,j) : uvel);
                    c->Exu(i,j) = conv.dswenox_dq_sym(*dqE);
                }

                if(fxm)
                    c->Fx(i,j) = fnpf_fx_mean(c->Fx(i,j),conv.dswenox_dq(*dqF,1.0),conv.dswenox_dq(*dqF,-1.0),fnpf_front_x(eta,c->WL,i,j));

                c->Exx(i,j) = ddx.sxx(p,eta);
            }

            // 3D
            if(p->j_dir)
            {
                conv.dsdiffy(Fifsf,*dqF);
                conv.dsdiffy(eta,*dqE);

                SLICELOOP4
                {
                    const double vvel = (Fifsf(i,j+1) - Fifsf(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);

                    if(lid)
                    {
                        blend(vvel,p->DYP[JP],c->Fz(i,j),conv.dswenoy_dq(*dqF,1.0),conv.dswenoy_dq(*dqF,-1.0),
                              conv.dswenoy_dq(*dqE,1.0),conv.dswenoy_dq(*dqE,-1.0),c->Fy(i,j),c->Ey(i,j));
                        c->Eyu(i,j) = c->Ey(i,j);
                    }
                    else
                    {
                        c->Fy(i,j) = fnpf_godunov_grad(conv.dswenoy_dq(*dqF,1.0),conv.dswenoy_dq(*dqF,-1.0));
                        c->Ey(i,j) = conv.dswenoy_dq(*dqE,c->Fy(i,j)!=0.0 ? c->Fy(i,j) : vvel);
                        c->Eyu(i,j) = conv.dswenoy_dq_sym(*dqE);
                    }

                    if(fxm)
                        c->Fy(i,j) = fnpf_fx_mean(c->Fy(i,j),conv.dswenoy_dq(*dqF,1.0),conv.dswenoy_dq(*dqF,-1.0),fnpf_front_y(eta,c->WL,i,j));

                    c->Eyy(i,j) = ddx.syy(p,eta);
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
                }
            }
        }
    }, pconvec, pddx);

    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);
}

void fnpf_fsfbc::fsfdisc_ini(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    // symmetric Bx, Bxx from the depth
    slice &bdd = c->depth;

    std::visit([&](auto &conv, auto &ddx)
    {
        auto bsx = [&](slice &f) {return 0.5*(conv.sx(p,f,1.0) + conv.sx(p,f,-1.0));};
        auto bsy = [&](slice &f) {return 0.5*(conv.sy(p,f,1.0) + conv.sy(p,f,-1.0));};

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
    }, pconvec, pddx);

    pgc->gcsl_start4(p,c->Bx,1);
    pgc->gcsl_start4(p,c->By,1);

    SLICELOOP4
    p->wet[IJ]=1;

    pgc->gcsl_start4Vint(p,p->wet,50);
}

void fnpf_fsfbc::fsfwvel(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    // fi
    std::visit([&](auto &conv)
    {
        FFILOOP4
        {
            c->Fz(i,j) = p->sigz[IJ]*conv.sz(p,c->Fi);

            if(p->wet[IJ]==0)
            c->Fz(i,j) = 0.0;
        }
    }, pconvec);

    hull_jet(p,c,pgc);
}

void fnpf_fsfbc::kfsfbc(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(p->A314==1)
    {
        SLICELOOP4
        c->K(i,j) =  c->Fz(i,j);
    }
    else if(p->A314==2)
    {
        // transport with the upwind Ex,Ey; |grad eta|^2 with the symmetric Exu,Eyu
        SLICELOOP4
        c->K(i,j) = fnpf_kfsfbc_term(c->Fx(i,j),c->Fy(i,j),c->Fz(i,j),c->Ex(i,j),c->Ey(i,j),c->Exu(i,j),c->Eyu(i,j));
    }
}

void fnpf_fsfbc::dfsfbc(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta)
{
    // ice floes: c->K still holds the kinematic tendency deta/dt of this stage
    if(c->ice!=nullptr)
    c->ice->store_etat(p,c,c->K);
    
    if(p->A314==1)
    {
        SLICELOOP4
        c->K(i,j) =   - fabs(p->W22)*eta(i,j);
    }
    else if(p->A314==2)
    {
        SLICELOOP4
        c->K(i,j) = fnpf_dfsfbc_term(c->Fx(i,j),c->Fy(i,j),c->Fz(i,j),c->Exu(i,j),c->Eyu(i,j),fabs(p->W22),eta(i,j));
    }

    // Wind
    pwind->wind_forcing_fnpf(p,c,pgc,c->K,eta);
    
    // Ice floes: compliant-lid pressure, dFi/dt = ... - p_ice/rho_w
    if(c->ice!=nullptr)
    c->ice->lid_forcing(p,c,c->K,eta);

    // shells on the water (REEF3D::CORAL): their pressure, dFi/dt = ... - p/rho_w
    if(c->lidp!=nullptr)
    SLICELOOP4
    c->K(i,j) -= (c->lidp[IJ] + c->lidt*c->lidq[IJ])/p->W1;
}

void fnpf_fsfbc::wetdry(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf)
{
    SLICELOOP4
    p->wet[IJ]=1;

    pgc->gcsl_start4Vint(p,p->wet,50);
}
