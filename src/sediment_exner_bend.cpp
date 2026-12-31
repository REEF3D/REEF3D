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

#include"sediment_exner.h"
#include"sediment_curv.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"ghostcell.h"
#include"sediment_fdm.h"

// Bend morphology: two corrections of the bed-load direction (both off by default).
//
// S 86 1, transverse bed slope effect: gravity turns the bed load down the bed slope,
//     q = qb ( s - grad(z)/f(theta) ),  f(theta) = A_sh theta^B_sh (d/h)^C_sh   (S 87, S 88, S 89;
//     Talmon, van Mierlo & Struiksma 1995: 9, 0.5, 0.3). The part -qb/f dz/dn is a face flux of its own
//     (central, the mean of qb/f of the two cells, dz/dn between the cell centres): conservative,
//     diffusive, the same on both sides of a face (the faces between grids of the mesh refinement and
//     between blocks see one value).
// S 95 1, spiral-flow correction (depth-averaged SFLOW): the helical flow of a bend turns the near-bed
//     flow towards the centre of curvature of the streamlines by delta,
//     tan(delta) = alpha_I h / R_s,  alpha_I = E_spir 2/kappa^2 (1 - sqrt(g)/(kappa C))   (S 96 E_spir;
//     Engelund 1974, Struiksma et al. 1985), 1/R_s the signed curvature of the streamlines of the
//     depth-averaged velocity (positive turning left), C = sqrt(g)|U|/u* from the bed shear. The
//     transport direction of every face is turned by delta (the mean of its two cells).
// NHFLOW resolves the secondary flow itself (the bed velocity of the lowest layer): S 95 is refused there.

// the cell fields of the bend terms in the sediment cells, the ghost cells exchanged; on the mesh refinement
// and the multi-block grids the cells around a grid take them from their sources (amr_field) as qb, so that
// the two grids of a face compute the same flux
void sediment_exner::bend_prep(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    // the cells whose bed is held and the Froude number of the flow (fast_flux)
    if(p->S86>0 || p->S32==1)
    {
        sed_rows(p,[&](int i0, int i1)
        {
        BASEROWS
        bg(i,j) = fr1(i,j) = fr2(i,j) = 0.0;
        });

        sed_rows(p,[&](int i0, int i1)
        {
        SLICEROWS4
        {
        bg(i,j) = (s->guard(i,j)>0.0) ? 1.0 : 0.0;
        fr1(i,j) = s->frx(i,j);
        fr2(i,j) = s->fry(i,j);
        }
        });

        pgc->gcsl_start4(p,bg,1);
        pgc->gcsl_start4(p,fr1,1);
        pgc->gcsl_start4(p,fr2,1);
    }

    if(p->S86>0)
    {
        // the bed of the slope flux and the cells whose bed is held (the inflow guard S 78): the cells around
        // a grid of the mesh refinement take them from their source (their flow bed can lag behind after a
        // regrid, their own guard does not apply)
        sed_rows(p,[&](int i0, int i1)
        {
        BASEROWS
        bK(i,j) = bz(i,j) = 0.0;
        });

        sed_rows(p,[&](int i0, int i1)
        {
        SLICEROWS4
        bz(i,j) = s->bedzh(i,j);
        });

        bend_K(p,pgc,s);

        pgc->gcsl_start4(p,bz,1);
    }

    if(p->S95>0)
    {
        const double kappa = 0.4;
        const double g = fabs(p->W22);
        double u,v;

        sed_rows(p,[&](int i0, int i1)
        {
        BASEROWS
        {
            if(p->geo_curv==1)
            sediment_curv::cellvel(p,s,i,j,u,v);
            else
            {
            u = 0.5*(s->P(i,j)+s->P(i-1,j));
            v = 0.5*(s->Q(i,j)+s->Q(i,j-1));
            }
        bu(i,j) = u;
        bv(i,j) = v;
        btd(i,j) = 0.0;
        }
        });

        pgc->gcsl_start4(p,bu,1);
        pgc->gcsl_start4(p,bv,1);

        // gradients: curvilinear the chain rule of sediment_curv::bedgrad, Cartesian central (one-sided
        // next to cells without a bed)
        auto grad = [&](slice &f, double &fx, double &fy)
        {
            if(p->geo_curv==1)
            {
            sediment_curv::bedgrad(p,f,i,j,0,fx,fy);
            return;
            }

            fx = (f(i+1,j)-f(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);
            if(p->DFBED[Im1J]<0)
            fx = (f(i+1,j)-f(i,j))/p->DXP[IP];
            if(p->DFBED[Ip1J]<0)
            fx = (f(i,j)-f(i-1,j))/p->DXP[IM1];
            if(p->DFBED[Im1J]<0 && p->DFBED[Ip1J]<0)
            fx = 0.0;

            fy = 0.0;
            if(p->j_dir==1)
            {
            fy = (f(i,j+1)-f(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);
            if(p->DFBED[IJm1]<0)
            fy = (f(i,j+1)-f(i,j))/p->DYP[JP];
            if(p->DFBED[IJp1]<0)
            fy = (f(i,j)-f(i,j-1))/p->DYP[JM1];
            if(p->DFBED[IJm1]<0 && p->DFBED[IJp1]<0)
            fy = 0.0;
            }
        };

        double ux,uy,vx,vy;

        if(p->S95==1 && p->S98>0.0)
        SLICEBASELOOP
        Ie(i,j) = 0.0;

        SEDSLICELOOP
        {
            u = bu(i,j);
            v = bv(i,j);
            const double U = sqrt(u*u + v*v);

            if(U<1.0e-4)
            continue;

            grad(bu,ux,uy);
            grad(bv,vx,vy);

            // signed curvature of the streamlines: u x (u.grad u)/|u|^3
            const double curv = (u*u*vx + u*v*vy - u*v*ux - v*v*uy)/(U*U*U);

            const double ustar = s->shearvel_eff(i,j);
            const double C = (ustar>1.0e-10) ? sqrt(g)*U/ustar : 1.0e10;
            const double alpha = MAX(0.0, p->S96*2.0/(kappa*kappa)*(1.0 - sqrt(g)/(kappa*C)));
            const double h = MAX(s->waterlevel(i,j),0.0);

            // S 95 2: the equilibrium intensity, relaxed below (sediment_exner_lag.cpp)
            if(p->S95==2)
            Ie(i,j) = h*U*curv;
            else
            btd(i,j) = MAX(-1.0, MIN(1.0, alpha*h*curv));

            // S 98: the intensity for the dispersion of the main-flow momentum (sflow_momentum_func::spiral_source)
            if(p->S95==1 && p->S98>0.0)
            Ie(i,j) = h*U*curv;
        }

        if(p->S95==2)
        {
        SEDSLICELOOP
        if(sqrt(bu(i,j)*bu(i,j) + bv(i,j)*bv(i,j))<1.0e-4)
        Ie(i,j) = 0.0;
        spiral_lag(p,pgc,s);
        }

        pgc->gcsl_start4(p,btd,1);

    }

    slope_rate(p,s);
}

// S 86: qb/f(theta) of the slope flux; again after the lags of the suspended load moved qb (lag_refresh)
void sediment_exner::bend_K(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    const double d = (s->pmix!=nullptr) ? s->dk : p->S20;

    sed_rows(p,[&](int i0, int i1)
    {
    SEDROWS
    {
        // theta of the total bed shear stress (Talmon et al.; S 28 2 NHFLOW: shields_eff is its skin friction share)
        const double theta = MAX(s->shields_eff(i,j)/s->skin(i,j),1.0e-6);
        const double h = MAX(s->waterlevel(i,j),1.0e-4);
        const double f = p->S87*pow(theta,p->S88)*pow(d/h,p->S89);
        bK(i,j) = (f>1.0e-10) ? s->qb(i,j)/f : 0.0;
    }
    });

    pgc->gcsl_start4(p,bK,1);
}

// the largest rate of the explicit bed diffusion of the slope terms, sum of K/dx^2 (times S35/(1-n) in timestep()):
// S 86 with K = qb/f(theta), and the slope factor of the bed load S 85 1, qb (1 - 1.3 dz/ds) (bedload_direction_f), with
// K = 1.3 qb along the flow. Explicit diffusion is stable for dtsed S35/(1-n) K/dx^2 < 0.5 only, less with the upwind
// bed load on top of it; the default time step (S 15 0, S 13 10 s) is beyond that on grids of centimetres (flume, 1 m/s,
// 0.3 mm sand, qb 4e-5 m^2/s, cells of 2.5 cm: 1.3) and the bed turned into waves of two to three cells. timestep()
// takes 0.4 for S 86 and 0.25 for S 85 1 (hence the factor 1.6 = 0.4/0.25 below); the flume case is smooth at 0.27 and
// has waves again at 0.4.
void sediment_exner::slope_rate(lexer *p, sediment_fdm *s)
{
    bend_rate = 0.0;

    if(p->S86==0 && p->S85!=1)
    return;

    bend_rate = sed_rows_max(p,0.0,[&](int i0, int i1)
    {
    double m=0.0;

    SEDROWS
    if(sed_x(p,i,j)>=p->S71 && sed_x(p,i,j)<=p->S72 && s->guard(i,j)>0.0)
    {
        const bool ydir = (p->j_dir==1 && p->gknoy>1);
        const double w1 = (p->geo_curv==1) ? sediment_curv::width(p,1,i,j) : p->DXN[IP];
        const double w2 = (p->geo_curv==1) ? sediment_curv::width(p,2,i,j) : p->DYN[JP];
        double r = 0.0;

        if(p->S86>0)
        r += bK(i,j)*(1.0/(w1*w1) + (ydir ? 1.0/(w2*w2) : 0.0));

        if(p->S85==1)
        {
            double u,v;
            if(p->geo_curv==1)
            {
            // the direction in the frame of the i-faces
            double nx,ny,len;
            sediment_curv::cellvel(p,s,i,j,u,v);
            sediment_curv::normal(p,1,i,j,nx,ny,len);
            const double un = u*nx + v*ny;
            v = v*nx - u*ny;
            u = un;
            }
            else
            {
            u = 0.5*(s->P(i,j)+s->P(i-1,j));
            v = 0.5*(s->Q(i,j)+s->Q(i,j-1));
            }
            const double uu = u*u + v*v;

            if(uu>1.0e-20)
            r += 1.6*1.3*fabs(s->qb(i,j))*(u*u/(w1*w1) + (ydir ? v*v/(w2*w2) : 0.0))/uu;
        }

        m = MAX(m,r);
    }

    return m;
    });
}

// the transport direction un/|u| of a face turned to the left by delta (tan(delta) = td), ut the component
// along the face (to the left of the normal)
double sediment_exner::bend_turn(double un, double ut, double mag, double td)
{
    if(fabs(mag)<=1.0e-10)
    return 0.0;

    if(td==0.0)
    return un/fabs(mag);

    return (un - td*ut)/(sqrt(1.0 + td*td)*fabs(mag));
}

// a cell with an erodible bed inside the domain (the cells around a patch or block: from the flags of their
// source, outside the domain closed)
bool sediment_exner::bend_open(lexer *p, int a, int b)
{
    const int c = (a-p->imin)*p->jmax + (b-p->jmin);
    return a+p->origin_i>=0 && a+p->origin_i<p->gknox && b+p->origin_j>=0 && b+p->origin_j<p->gknoy
        && p->flagslice4[c]>0 && p->DFBED[c]>0;
}

// tan(delta) of the face i+1/2 (dir 1) or j+1/2 (dir 2) of cell (ii,jj): the mean of its two cells; 0 at
// closed faces (walls, the domain edge), where the turn would open the face, and where the two cells cancel
// to round-off (a symmetry line: the upwind side of S 31 2 / S 32 1 must not follow the sign of round-off)
double sediment_exner::bend_td(lexer *p, int dir, int ii, int jj)
{
    if(p_S95==0)
    return 0.0;

    const int ia = ii + (dir==1?1:0);
    const int ja = jj + (dir==2?1:0);

    if(!bend_open(p,ii,jj) || !bend_open(p,ia,ja))
    return 0.0;

    const double a = btd(ii,jj), b = btd(ia,ja);
    const double t = 0.5*(a + b);

    return (fabs(t) > 1.0e-12*(fabs(a) + fabs(b))) ? t : 0.0;
}

// the slope flux per unit lengththrough the face i+1/2 (dir 1) or j+1/2 (dir 2) of cell (ii,jj), positive
// towards +i / +j: -(qb/f)_face dz/dn; closed to cells without an erodible bed and at the domain edges
double sediment_exner::bend_flux(lexer *p, sediment_fdm *s, int dir, int ii, int jj)
{
    if(p->S86==0)
    return 0.0;

    const int ia = ii + (dir==1?1:0);
    const int ja = jj + (dir==2?1:0);

    if(dir==2 && !(p->j_dir==1 && p->gknoy>1))
    return 0.0;

    // closed also to the cells whose bed is held (the inflow guard S 78: no bed change there)
    if(!bend_open(p,ii,jj) || !bend_open(p,ia,ja) || bg(ii,jj)<0.5 || bg(ia,ja)<0.5)
    return 0.0;

    double dn;

    if(p->geo_curv==1)
    {
        double nx,ny,len;
        sediment_curv::normal(p,dir,ii,jj,nx,ny,len);
        const int c0 = sediment_curv::q(p,ii,jj), c1 = sediment_curv::q(p,ia,ja);
        dn = (p->XC2D[c1]-p->XC2D[c0])*nx + (p->YC2D[c1]-p->YC2D[c0])*ny;
    }
    else
    dn = (dir==1) ? p->DXP[ii+marge] : p->DYP[jj+marge];

    if(fabs(dn)<1.0e-12)
    return 0.0;

    return -0.5*(bK(ii,jj) + bK(ia,ja))*(bz(ia,ja) - bz(ii,jj))/dn;
}

// Supercritical flow and the upwind fluxes (S 32 1). A bed wave runs with c = S35/(1-n) dqb/dz: over a hump
// subcritical flow accelerates and the bed runs downstream, supercritical flow decelerates and the bed runs
// upstream (antidunes). S 32 1 takes the bed load of a face from the cell the flow comes from, which is the
// downwind side of the bed where the flow is supercritical: the scheme amplifies there, a hump of 4 mm on a bed
// slope of 3 % (Froude number 1.5, S 85 0) became waves of +-40 mm with the length of a few cells. Where the
// Froude number of the flow normal to the face is above 1 in both cells, the face takes the bed load of the
// downstream cell:
//     F = F_upwind + w (|q_R| - |q_L|),  q the bed load of a cell normal to the face, w = 0 at Fr <= 1, 1 at 1.1
// The flux of a face is one value for its two cells: conservative. Not where one of the cells has no bed load (dry,
// at rest, on the rigid bed: a cell gives only what its own bed load carries), not at a held bed (S 78) and not at
// the edges of the domain. The central and WENO fluxes (S 32 2, 4) need no change.
double sediment_exner::fast_flux(lexer *p, sediment_fdm *s, int dir, int ii, int jj)
{
    if(p->S32!=1)
    return 0.0;

    const int ia = ii + (dir==1?1:0);
    const int ja = jj + (dir==2?1:0);

    if(dir==2 && !(p->j_dir==1 && p->gknoy>1))
    return 0.0;

    const double qL = s->qb(ii,jj), qR = s->qb(ia,ja);

    if(qL<=0.0 || qR<=0.0)
    return 0.0;

    double nx = (dir==1) ? 1.0 : 0.0, ny = (dir==2) ? 1.0 : 0.0, len;

    if(p->geo_curv==1)
    sediment_curv::normal(p,dir,ii,jj,nx,ny,len);

    const double fL = fr1(ii,jj)*nx + fr2(ii,jj)*ny;
    const double fR = fr1(ia,ja)*nx + fr2(ia,ja)*ny;

    if(fL*fR<=0.0 || MIN(fabs(fL),fabs(fR))<=1.0)
    return 0.0;

    if(!bend_open(p,ii,jj) || !bend_open(p,ia,ja) || bg(ii,jj)<0.5 || bg(ia,ja)<0.5)
    return 0.0;

    const double w = MIN(10.0*(MIN(fabs(fL),fabs(fR))-1.0),1.0);

    return w*(qR*fabs(fR)/sqrt(fr1(ia,ja)*fr1(ia,ja) + fr2(ia,ja)*fr2(ia,ja))
            - qL*fabs(fL)/sqrt(fr1(ii,jj)*fr1(ii,jj) + fr2(ii,jj)*fr2(ii,jj)));
}

// the divergence of the slope fluxes and the fluxes of supercritical flow of cell (ii,jj)
double sediment_exner::bend_div(lexer *p, sediment_fdm *s, int ii, int jj)
{
    if(p->S86==0 && p->S32!=1)
    return 0.0;

    const double fx2 = bend_flux(p,s,1,ii,jj) + fast_flux(p,s,1,ii,jj), fx1 = bend_flux(p,s,1,ii-1,jj) + fast_flux(p,s,1,ii-1,jj);
    const double fy2 = bend_flux(p,s,2,ii,jj) + fast_flux(p,s,2,ii,jj), fy1 = bend_flux(p,s,2,ii,jj-1) + fast_flux(p,s,2,ii,jj-1);

    if(p->geo_curv==1)
    {
        const int c = sediment_curv::q(p,ii,jj);
        return (fx2*p->LEN1[c] - fx1*p->LEN1[sediment_curv::q(p,ii-1,jj)]
              + fy2*p->LEN2[c] - fy1*p->LEN2[sediment_curv::q(p,ii,jj-1)])/p->AREA2D[c];
    }

    return (fx2-fx1)/p->DXN[ii+marge] + (fy2-fy1)/p->DYN[jj+marge];
}

// S 98: the intensity of the spiral flow (S 95 1: the equilibrium h |U| K_c, S 95 2: the lagged one), m/s
double sediment_exner::spiral_I(lexer *p, int ii, int jj)
{
    return (p->S95==2) ? Isp(ii,jj) : Ie(ii,jj);
}
