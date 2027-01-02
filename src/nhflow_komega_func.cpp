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

#include"nhflow_komega_func.h"
#include"ghostcell.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"nhflow_curv.h"
#include"vrans.h"
#include"vrans_nhflow.h"

nhflow_komega_func::nhflow_komega_func(lexer* p, fdm_nhf *d, ghostcell *pgc) : nhflow_rans_io(p,d), nhflow_komega_bc(p)
{
    walls = &wcell;
    sst_a1 = 0.31;
}

nhflow_komega_func::~nhflow_komega_func()
{
}

// curvilinear grid (G 50): horizontal derivative along the sigma layer by the chain rule
static inline double curv_kx(lexer *p, double *f, int i, int j, int k, int comp)
{
    double fx,fy;
    nhflow_curv::grad5(p,i,j,f[Ip1JK],f[Im1JK],f[IJp1K],f[IJm1K],fx,fy);
    return comp==1 ? fx : fy;
}

void nhflow_komega_func::isource(lexer *p, fdm_nhf *d)
{
    if(p->T33==0)
	LOOP
	d->F[IJK]=0.0;
    
    // momentum is solved for UH: source is -(2/3) D dk/dx|z, with dk/dx|z = dk/dx|s + sigx dk/ds
    if(p->T33==1)
    LOOP
	d->F[IJK] = -(2.0/3.0)*d->WL(i,j)*((p->geo_curv==1 ? curv_kx(p,KIN,i,j,k,1) : (KIN[Ip1JK]-KIN[Im1JK])/(p->DXP[IP]+p->DXP[IM1]))
              + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(KIN[IJKp1]-KIN[IJKm1])/(p->DZP[KP]+p->DZP[KM1]));
    
    // QCR extra stress (A 563)
    // QCR (A 563) or EARSM (A 559) extra stress
    if(TQ11!=nullptr)
    LOOP
    d->F[IJK] += qcr_fx(p,d);
}

void nhflow_komega_func::jsource(lexer *p, fdm_nhf *d)
{
    if(p->T33==0)
	LOOP
	d->G[IJK]=0.0;
    
    if(p->T33==1)
    LOOP
	d->G[IJK] = -(2.0/3.0)*d->WL(i,j)*((p->geo_curv==1 ? curv_kx(p,KIN,i,j,k,2) : (KIN[IJp1K]-KIN[IJm1K])/(p->DYP[JP]+p->DYP[JM1]))
              + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*(KIN[IJKp1]-KIN[IJKm1])/(p->DZP[KP]+p->DZP[KM1]))*p->y_dir;
    
    // QCR (A 563) or EARSM (A 559) extra stress
    if(TQ11!=nullptr)
    LOOP
    d->G[IJK] += qcr_fy(p,d)*p->y_dir;
}

void nhflow_komega_func::ksource(lexer *p, fdm_nhf *d)
{
    if(p->T33==0)
	LOOP
	d->H[IJK]=0.0;
    
    // D * sigz * dk/ds = dk/ds
    if(p->T33==1)
    LOOP
	d->H[IJK] = -(2.0/3.0)*(KIN[IJKp1]-KIN[IJKm1])/(p->DZP[KP]+p->DZP[KM1]);
    
    // QCR (A 563) or EARSM (A 559) extra stress
    if(TQ11!=nullptr)
    LOOP
    d->H[IJK] += qcr_fz(p,d);
}

void nhflow_komega_func::eddyvisc(lexer* p, fdm_nhf *d, ghostcell* pgc, vrans_nhflow* pvrans)
{
    // RANS (A560 2) and URANS (A560 22)
    // A564 0: nu_t = k/omega
    // A564 1: + realizability,  nu_t <= T31 k/S
    // A564 2: + SST/Bradshaw,   nu_t <= a1 k/(F2 S)
    // SST: distance to the side walls with a wall function for F2 (computed once, nhflow_rans_io::walldist_h)
    // EARSM (A 559): nu_t = -beta1 k tau/2 and the extra anisotropy, instead of the limiters below
    if(p->A559>0)
    earsm_update(p,d,pgc,KIN,EPS);
    
    // the strain and rotation of Pk_update (the velocities of the same step)
    if(p->A559==0)
    strain_fields(p,d);

    if(p->A564==2 && p->A559==0)
    walldist_h(p,d,pgc);

    if((p->A560==2 || p->A560==22) && p->A559==0)
    LOOP
    WETDRY
    {
        const double kval = MAX(KIN[IJK],0.0);
        // HLES split (A 561 1): the limiters with the vertical shear, as the production (Pk_update)
        const double Sval = (p->A561==1) ? strainterm_v(p,d) : sqrt(SF[IJK]);

        double ev = EPS[IJK]>1.0e-20 ? kval/EPS[IJK] : 0.0;

        if(p->A564==1)
        ev = MIN(ev, p->T31*kval/(Sval>1.0e-20?Sval:1.0e-20));

        if(p->A564==2 && EPS[IJK]>1.0e-20)
        {
            const double wval = EPS[IJK];

            double den = sst_a1*wval;
            const double sLim = sst_F2(p,d,kval,wval)*Sval;   // Bradshaw, blended
            const double rLim = (sst_a1/p->T31)*Sval;         // realizability, unblended
            if(sLim>den) den = sLim;
            if(rLim>den) den = rLim;

            ev = sst_a1*kval/(den>1.0e-20?den:1.0e-20);
        }

        // URANS filter
        if(p->A560==22)
        {
            if(p->j_dir==0)
            dxm = pow(p->DXN[IP]*p->DZN[KP]*d->WL(i,j), (1.0/2.0));

            if(p->j_dir==1)
            dxm = pow((p->geo_curv==1 ? p->AREA2D[IJ] : p->DXN[IP]*p->DYN[JP])*p->DZN[KP]*d->WL(i,j), (1.0/3.0));

            f = MIN(1.0, dxm*p->A568*p->cmu*EPS[IJK]/pow((KIN[IJK]>(1.0e-20)?(KIN[IJK]):(1.0e20)),0.5));

            ev *= f;
        }

        d->EV0[IJK] = MAX(ev, 0.0001*d->VISC[IJK]);
    }

    // stabilization (Larsen & Fuhrman 2018): nu_t <= k/omega * beta* alpha Omega^2/(lambda2 beta S^2)
    if(p->A565==0 && p->A559==0)
    LOOP
    WETDRY
    d->EV[IJK] = d->EV0[IJK];

    if(p->A565==1 && p->A559==0)
    LOOP
    WETDRY
    {
    const double Sr = sqrt(SF[IJK]), Qr = sqrt(RF[IJK]);
    const double Sij2_val = Sr*Sr;

	if(Sij2_val>1.0e-20)
    d->EV[IJK] = MIN(d->EV0[IJK], MAX(KIN[IJK]/((EPS[IJK])>(1.0e-20)?(EPS[IJK]):(1.0e20)),0.0)
                     *(p->cmu*kw_alpha*(Qr*Qr))/(p->T42*kw_beta*Sij2_val));

    else
    d->EV[IJK] = d->EV0[IJK];
    }

    sf_on = false;      // new velocities in the next step

    // VRANS: eddy viscosity treatment inside porous structures (B 295 2)
    pvrans->eddyv_func(p,d);

    // no eddy viscosity in a solid and in a dry column: there k and omega (epsilon) are what the solver leaves of zero
    // (1e-20), their quotient was up to 1e18 m2/s, and the momentum took it in the step in which the column got wet
    LOOP
    if(p->DF[IJK]<0 || p->wet[IJ]==0)
    {
    d->EV[IJK] = 0.0;
    d->EV0[IJK] = 0.0;
    }
}

void nhflow_komega_func::kinsource(lexer *p, fdm_nhf *d, vrans_nhflow* pvrans)
{	
    int count=0;

    NHFLOW_WETROWS(count)
    {
        if(WALLF[IJK]==0)
        {
        d->M.p[count] += p->cmu * MAX(EPS[IJK],0.0);

        d->rhsvec.V[count] += PK[IJK];
        }
	++count;
    }
    
    count=0;
    // buoyancy (A 566 1), G_b = -PK_b: a sink is taken implicitly as (-G_b/k) k (Patankar), a source explicitly
    if(p->A566==1)
    LOOP
    {
        const double gb = -PK_b[IJK];
        
        if(gb<0.0)
        d->M.p[count] += -gb/MAX(KIN[IJK],1.0e-10);
        
        if(gb>0.0)
        d->rhsvec.V[count] += gb;
        
	++count;
    }
    
    // stratification (A 623): G_b = -(nu_t/sigma_t) N^2, a sink implicitly, a source explicitly
    if(GBS!=nullptr)
    {
    count=0;
    LOOP
    {
        const double gb = GBS[IJK];

        if(WALLF[IJK]==0)
        {
        if(gb<0.0)
        d->M.p[count] += -gb/MAX(KIN[IJK],1.0e-10);

        if(gb>0.0)
        d->rhsvec.V[count] += gb;
        }

    ++count;
    }
    }

    // VRANS turbulence source (B 295 1)
    pvrans->kw_source(p,d,KIN,EPS);
}

void nhflow_komega_func::epssource(lexer *p, fdm_nhf *d, vrans_nhflow* pvrans)
{
    count=0;

        NHFLOW_WETROWS(count)
        {
		d->M.p[count] += kw_beta * MAX(EPS[IJK],0.0);

        // alpha omega/k P(nu_t0) = alpha S^2 for nu_t0 = k/omega; bounded by alpha S^2 where the
        // 1e-4 nu floor makes nu_t0 > k/omega (same treatment as CFD komega_func::epssource)
        const double ratio = MAX(EPS[IJK],0.0)/(KIN[IJK]>(1.0e-10)?(fabs(KIN[IJK])):(1.0e20));

        if(ratio*d->EV0[IJK]<=1.0 || d->EV0[IJK]<=1.0e-20)
        d->rhsvec.V[count] +=  kw_alpha * ratio * PK0[IJK];
        
        else
        d->rhsvec.V[count] +=  kw_alpha * PK0[IJK]/d->EV0[IJK];
        ++count;
        }

    
    // stratification (A 623): c3w omega/k G_b, G_b of nu_t0 with the bound of the production (omega/k nu_t0 <= 1).
    // Unstable (G_b > 0): c3w = alpha, as the shear production. Stable: the c3w that gives the steady state of
    // homogeneous stratified shear the flux Richardson number of the k-epsilon model with A 624,
    //   Rf = (c2e - c1e)/(c2e - c1e c3e) = 0.25 for c3e = 0,  c3w = beta/beta* - (beta/beta* - alpha)/Rf = -0.28
    // (from alpha P + c3w G_b = beta/beta* eps and P + G_b = eps). A negative c3w raises omega: a source; a positive
    // one is a sink, taken implicitly
    if(GBS0!=nullptr)
    {
    const double bb = kw_beta/p->cmu;
    const double rf = (ke_c_2e - ke_c_1e)/(ke_c_2e - ke_c_1e*p->A624);
    const double c3s = bb - (bb - kw_alpha)/rf;

    count=0;
    LOOP
    {
        const double gb = GBS0[IJK];
        const double c3 = gb>0.0 ? kw_alpha : c3s;
        const double ratio = MAX(EPS[IJK],0.0)/(KIN[IJK]>(1.0e-10)?(fabs(KIN[IJK])):(1.0e20));
        double src;

        if(ratio*d->EV0[IJK]<=1.0 || d->EV0[IJK]<=1.0e-20)
        src = c3*ratio*gb;

        else
        src = c3*gb/d->EV0[IJK];

        if(src>0.0)
        d->rhsvec.V[count] += src;

        if(src<0.0)
        d->M.p[count] += -src/MAX(EPS[IJK],1.0e-20);

    ++count;
    }
    }

    // VRANS turbulence source (B 295 1)
    pvrans->omega_source(p,d,KIN,EPS,kw_beta);
}

void nhflow_komega_func::epsfsf(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // free-surface value in the top sigma layer (A 567 > 0), turbulence length scale y' (Celik & Rodi 1984):
    //   A567 1: y' = T37 (legacy k-omega meaning),  2: y' = T37,  3: y' = T37 h (h local water depth)
    //   (2 and 3 mean the same in k-eps and k-omega, as T 36 1 and 3 in CFD)
    //   A567 4: in every layer with y = T37 + the distance of the cell centre below the surface, (1 - sigma) h: the
    //           length scale near the surface is bounded by kappa y over a depth that does not depend on the layers
    //           (A567 1-3 act on the top layer only, whose thickness changes with the number of layers)
    //   A567 5: Naot & Rodi (1982), Eq. 31, in the top layer: omega_s = cmu^-1/4 k^1/2/kappa (1/y' + 1/y*), y' = T37 h (0.07 h,
    //           Hossain), y* the horizontal distance to the nearest side wall (wall boundaries, solids, dry land above the
    //           water, whatever A 519; walldist_s): where the surface meets a side wall, the value goes over into
    //           that of the wall
    // applied as a lower bound, so the free-surface value only ever lowers nu_t (as CFD T 36)
    if(p->A567==5)
    {
    walldist_s(p,d,pgc);
    
    k=p->knoz-1;
    
	SLICELOOP4
	if(p->DF[IJK]>0)
	{
    const double ly = p->T37*d->WL(i,j);
    const double inv = (ly>1.0e-20 ? 1.0/ly : 1.0e20) + (WDS[IJK]<1.0e19 ? 1.0/MAX(WDS[IJK],1.0e-20) : 0.0);
    
	EPS[IJK] = MAX(EPS[IJK], 2.5*pow(p->cmu,-0.25)*pow(fabs(KIN[IJK]),0.5)*inv);
	}
    return;
    }
    
    if(p->A567==4)
    {
    LOOP
    if(p->DF[IJK]>0)
    {
    const double y = p->T37 + (1.0-p->ZP[KP])*MAX(d->WL(i,j),0.0);
    
	EPS[IJK] = MAX(EPS[IJK], 2.5*pow(p->cmu,-0.25)*pow(fabs(KIN[IJK]),0.5)/(y>1.0e-20?y:1.0e-20));
    }
    return;
    }
    
    k=p->knoz-1;
    
	if(p->A567>=1 && p->A567<=3)
	SLICELOOP4
	if(p->DF[IJK]>0)
	{
    double ly = (p->A567==1) ? p->T37 : ((p->A567==2) ? p->T37 : p->T37*d->WL(i,j));
    
	EPS[IJK] = MAX(EPS[IJK], 2.5*pow(p->cmu,-0.25)*pow(fabs(KIN[IJK]),0.5)/(ly>1.0e-20?ly:1.0e-20));
	}
}
