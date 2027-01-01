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

#include"nhflow_momentum_func.h"
#include"nhflow_solid_map.h"
#include"nhflow_bodyflux.h"
#include"6DOF.h"
#include"nhflow_forcing.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_bcmom.h"
#include"nhflow_curv.h"
#include"nhflow_reconstruct.h"
#include"nhflow_convection.h"
#include"nhflow_signal_speed.h"
#include"nhflow_diffusion.h"
#include"nhflow_pressure.h"
#include"ioflow.h"
#include"turbulence.h"
#include"solver.h"
#include"nhflow_fsf.h"
#include"vrans.h"
#include"nhflow_fsf_body.h"
#include"nhflow_fsf_hull.h"
#include"nhflow_lock.h"

// the velocity of a column at the dry level A 544 is 0 (UH/1e20). The bound is A 544 + 1e-6, the bound of
// nhflow_fsf_f::wetdry (eps): a dry column that wets again keeps WL = A 544 up to round-off, and with the bound A 544
// the round-off decided between U = 0 and U = UH/A 544 (0.25 m/s in a cell of nhflow_3d_wetdry_island, the water level
// 1e-18 m above A 544 or not); in single precision on the device the round-off of eta + depth is 1e-7 m and more
#define WLVL (fabs(WL(i,j))>(p->A544+1.0e-6)?WL(i,j):1.0e20)

nhflow_momentum_func::nhflow_momentum_func(lexer *p, fdm_nhf *d, ghostcell *pgc)
                                                    : nhflow_bcmom(p), nhflow_sigma(p)
{
	gcval_u=10;
	gcval_v=11;
	gcval_w=12;
    
    gcval_uh=14;
	gcval_vh=15;
	gcval_wh=16;
    
    pfsfbody = new nhflow_fsf_body(p);
    
    phull = new nhflow_fsf_hull(p);
    
    if(phull->active())
    d->hull = phull;
}

nhflow_momentum_func::~nhflow_momentum_func()
{
    delete pfsfbody;
    delete phull;
}

void nhflow_momentum_func::reconstruct(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_fsf *pfsf, nhflow_signal_speed *pss, 
                                     nhflow_reconstruct *precon, slice &WL, double *U, double *V, double *W, double *UH, double *VH, double *WH)
{
    starttime=pgc->timer();
    
    // reconstruct eta (X 13 2: the level of the hydrostatic terms, d->zeta)
    slice4 &E = d->zeta!=nullptr ? *d->zeta : d->eta;
    
    // X 15 11: the level is part of the pressure in the Rhie-Chow velocities (nhflow_bodyflux::rc_gravity)
    if(nhflow_bodyflux::on(p,d))
    nhflow_bodyflux::rc_level(p,d,E);
    
    precon->reconstruct_2D_x(p, pgc, d, E, d->ETAs, d->ETAn);
    precon->reconstruct_2D_y(p, pgc, d, E, d->ETAe, d->ETAw);
    precon->reconstruct_2D_WL(p, pgc, d);

    // reconstruct U 
    // Vs,Vn,Ws,Wn,Ue,Uw,We,Ww are only read by the HLLC flux (wave-speed scaling);
    // HLL (A511=1) never uses them -> skip 4 of 12 horizontal reconstructions
    // curvilinear grid (G 50): both components on both face directions (normal velocity)
    const bool hllc = p->A511==2 || p->geo_curv==1;

    precon->reconstruct_3D_x(p, pgc, d, U, d->Us, d->Un);
    if(hllc)
    precon->reconstruct_3D_y(p, pgc, d, U, d->Ue, d->Uw);
    precon->reconstruct_3D_z(p, pgc, d, U, d->Ub, d->Ut);
    
    // reconstruct  V
    if(hllc)
    precon->reconstruct_3D_x(p, pgc, d, V, d->Vs, d->Vn);
    precon->reconstruct_3D_y(p, pgc, d, V, d->Ve, d->Vw);
    precon->reconstruct_3D_z(p, pgc, d, V, d->Vb, d->Vt);
    
    // reconstruct  W
    if(hllc)
    {
    precon->reconstruct_3D_x(p, pgc, d, W, d->Ws, d->Wn);
    precon->reconstruct_3D_y(p, pgc, d, W, d->We, d->Ww);
    }
    precon->reconstruct_3D_z(p, pgc, d, W, d->Wb, d->Wt);
    
    // reconstruct UH
    precon->reconstruct_3D_x(p, pgc, d, UH, d->UHs, d->UHn);
    precon->reconstruct_3D_y(p, pgc, d, UH, d->UHe, d->UHw);
    
    // reconstruct  VH
    precon->reconstruct_3D_x(p, pgc, d, VH, d->VHs, d->VHn);
    precon->reconstruct_3D_y(p, pgc, d, VH, d->VHe, d->VHw);
    
    // reconstruct  WH
    precon->reconstruct_3D_x(p, pgc, d, WH, d->WHs, d->WHn);
    precon->reconstruct_3D_y(p, pgc, d, WH, d->WHe, d->WHw);
    
    // wetdry
    pfsf->wetdry_fluxes(p,d,pgc,WL,U,V,W,UH,VH,WH);
    
    // ship lock (lock.txt): the edges of the gates under water
    if(d->lock!=nullptr)
    d->lock->faces(p,d,pgc,E,U,V,W);
    
    // curvilinear grid: Us/Un, Ve/Vw become the face-normal velocities
    if(p->geo_curv==1)
    nhflow_curv::normal_velocities(p,d);
    
    pss->signal_speed_update(p, pgc, d, d->Us, d->Un, d->Ve, d->Vw, d->Ds, d->Dn, d->De, d->Dw);
    
    p->recontime+=pgc->timer()-starttime;
}

void nhflow_momentum_func::velcalc(lexer *p, fdm_nhf *d, ghostcell *pgc, double *UH, double *VH, double *WH, slice &WL, double alpha)
{
    // Froude-number limiters + U=UH/WL, fused into one sweep.
    // Every operation is per cell, so the result is identical to the former
    // sequence of separate loops (limiter A532, limiter B60, U, dry).
    LOOP
    {
        // the horizontal transport as a vector: its magnitude is limited, the direction stays. Limited per component, a
        // flow at an angle to the grid lines kept up to sqrt(2) times the limit and turned towards the diagonal, and a
        // grid turned against the flow gave another result (run-down on a beach, curvilinear grid turned by 30 deg:
        // 6 mm in eta at the shoreline). With one component zero the result is that of the limit per component
        // This is the Froude limiter A 531 / A 532, a safety limit of the films
        auto limit = [&](const double lim)
        {
            const double m2 = UH[IJK]*UH[IJK] + VH[IJK]*VH[IJK];

            if(m2>lim*lim)
            {
                if(VH[IJK]==0.0)
                UH[IJK] = UH[IJK]>0.0 ? lim : -lim;

                else
                if(UH[IJK]==0.0)
                VH[IJK] = VH[IJK]>0.0 ? lim : -lim;

                else
                {
                const double fac = lim/sqrt(m2);
                UH[IJK] *= fac;
                VH[IJK] *= fac;
                }
            }

            WH[IJK] = MAX(MIN(WH[IJK], lim), -lim);
        };

        if(p->wet[IJ]==1 && (p->A532==1 || (p->A532==2 && p->deep[IJ]==0)))
        limit(p->A531*WL(i,j)*sqrt(9.81*WL(i,j)));
        
        // B 60 1: the limit next to dry cells and in shallow cells stays per component. It acts in ordinary flow along
        // banks and solids (Froude number 0.1 A 531), where the vector form is up to 29 % tighter for a flow at an angle
        // to the grid lines and changed validated cases (nhflow_3d_si_abutments_naot_rodi: V by 0.12 of 0.43 m/s)
        // (dry land, not the solids inside the grid: a pier is a wall as the edge of the domain, and the limit held the flow
        // beside it at the Froude number 1, also where it is supercritical, over a dam)
        auto land = [&](const int q) { return p->wet[q]==0 && !nhflow_solid_map::at(p,q); };
        
        if(p->B60==1)
        if(land(Ip1J) || land(Im1J) || land(IJp1) || land(IJm1) || p->deep[IJ]==0)
        {
        const double lim = 0.1*p->A531*WL(i,j)*sqrt(9.81*WL(i,j));
        UH[IJK] = MAX(MIN(UH[IJK], lim), -lim);
        VH[IJK] = MAX(MIN(VH[IJK], lim), -lim);
        WH[IJK] = MAX(MIN(WH[IJK], lim), -lim);
        }
        
        if(p->wet[IJ]==1)
        {
        const double wl = WLVL;
        
        d->U[IJK] = UH[IJK]/wl;
        d->V[IJK] = VH[IJK]/wl;
        d->W[IJK] = WH[IJK]/wl;
        }
        
        else
        if(p->wet[IJ]==0)
        {
        d->U[IJK] = 0.0;
        d->V[IJK] = 0.0;
        d->W[IJK] = 0.0;
        }
    }
    
    pgc->start4V(p,d->U,gcval_u);
    // the semi-implicit step with one row of cells: V stays 0, its ghost cells too (nhflow_momentum_SI)
    if(p->j_dir==1 || p->A534!=1)
    pgc->start4V(p,d->V,gcval_v);
    pgc->start4V(p,d->W,gcval_w);
}

void nhflow_momentum_func::irhs(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // no external sources (nhflow_memory.h: nhflow_ext_fields)
    if(d->Fext==nullptr)
    return;

	LOOP
	{
	d->F[IJK] = (d->F[IJK] + d->Fext[IJK]);
	d->Fext[IJK]=0.0;
	}
}

void nhflow_momentum_func::jrhs(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(d->Gext==nullptr)
    return;

    LOOP
	{
	d->G[IJK] = (d->G[IJK] + d->Gext[IJK]);
	d->Gext[IJK]=0.0;
	}
}

void nhflow_momentum_func::krhs(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(d->Hext==nullptr)
    return;

    LOOP
	{
	d->H[IJK] = (d->H[IJK] + d->Hext[IJK]);
	d->Hext[IJK]=0.0;
	}
}

void nhflow_momentum_func::clearrhs(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
	n=0;
	LOOP
	{
	d->rhsvec.V[n]=0.0;
	++n;
	}
}

// stage s: velocities, forcing, pressure projection
void nhflow_momentum_func::phase_P(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S, int s)
{
    phase_P1(p,d,pgc,S,s);
    
    // strongly coupled flexible membranes: the projection is repeated until membrane and fluid agree
    if(pmfrc!=nullptr && (d->wall!=nullptr || (p->X330>0 && pm6dof!=nullptr && pm6dof->membrane_iterated())))
    pmfrc->projection(p,d,pgc,pm6dof,S.ppress,S.ppoissonsolv,S.pflow,this,s,stage_alpha(s),
                      stage_UH(d,s,0),stage_UH(d,s,1),stage_UH(d,s,2),stage_WL(d,s));
    
    else
	S.ppress->start(p,d,S.ppoissonsolv,pgc,S.pflow,stage_WL(d,s),stage_UH(d,s,0),stage_UH(d,s,1),stage_UH(d,s,2),stage_alpha(s));
    
    // direct forcing with the body in the projection (X 15 11): the added mass of the hull with the matrix of the stage
    if(pm6dof!=nullptr && p->X15==11 && p->X10==1 && p->A520>0)
    pm6dof->added_mass_nhflow(p,d,pgc,S.ppoissonsolv,stage_WL(d,s),s);
    
    phase_P2(p,d,pgc,S,s);
}

void nhflow_momentum_func::inidisc(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_fsf *pfsf)
{
    pfsf->wetdry(p,d,pgc,d->U,d->V,d->W,d->WL);
    sigma_update(p,d,pgc,d->WL);
    pfsf->kinematic_fsf(p,d,d->U,d->V,d->W,d->eta);
    pfsf->kinematic_bed(p,d,d->U,d->V,d->W);
    velcalc(p,d,pgc,d->UH,d->VH,d->WH,d->WL,1.0);
}

// checkpoints (P 48, I 45): the arrays of the water level in the pierced columns (X 13)
void nhflow_momentum_func::fsfbody_ckpt_fields(const std::function<void(const char*, char, double*)> &fd)
{
    if(pfsfbody!=nullptr)
    pfsfbody->ckpt_fields(fd);
}
