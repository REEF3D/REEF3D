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

#include"kepsilon_bc.h"
#include"fdm.h"
#include"lexer.h"
#include"bc_noflux.h"

// k-epsilon wall and boundary treatment, the same as komega_bc (direct-forcing bodies, VRANS walls,
// T 44 sampling height with sediment, zero-gradient matrix boundaries, solid forcing); only the wall value
// differs: eps = cmu^3/4 k^3/2/(kappa y)

kepsilon_bc::kepsilon_bc(lexer* p):roughness(p),kappa(0.4)
{
}

kepsilon_bc::~kepsilon_bc()
{
}

void kepsilon_bc::bckeps_start(fdm* a,lexer* p,field& kin,field& eps,int gcval)
{
	int q;

	if(gcval==20)
	{
		QGC4LOOP
		if((p->gcb4[q][4]==5 || p->gcb4[q][4]==21 || p->gcb4[q][4]==22 || p->gcb4[q][4]==41 || p->gcb4[q][4]==42 || p->gcb4[q][4]==43) && !bc_periodic_face(p,p->gcb4[q][0],p->gcb4[q][1],p->gcb4[q][2],p->gcb4[q][3]))
		wall_law_kin(a,p,kin,eps,p->gcb4[q][0], p->gcb4[q][1], p->gcb4[q][2], p->gcb4[q][3], p->gcb4[q][4], p->gcb4[q][5],  p->gcd4[q]);
        
        QGCDF4LOOP
		wall_law_kin(a,p,kin,eps,p->gcdf4[q][0], p->gcdf4[q][1], p->gcdf4[q][2], p->gcdf4[q][3], p->gcdf4[q][4], p->gcdf4[q][5],  0.5*p->DXM,true);
        
        if(p->S10==2 || p->B200==1 || p->B200==2)
        vrans_wall_law_kin(p,a,kin,eps);
	}

// ----------------- 
	if(gcval==30)
	{
		QGC4LOOP
		if((p->gcb4[q][4]==5 || p->gcb4[q][4]==21 || p->gcb4[q][4]==22 || p->gcb4[q][4]==41 || p->gcb4[q][4]==42 || p->gcb4[q][4]==43  || (p->gcb4[q][4]==3 && p->gcb4[q][3]==6)) && !bc_periodic_face(p,p->gcb4[q][0],p->gcb4[q][1],p->gcb4[q][2],p->gcb4[q][3]))
		wall_law_eps(a,p,kin,eps,p->gcb4[q][0], p->gcb4[q][1], p->gcb4[q][2], p->gcb4[q][3], p->gcb4[q][4], p->gcb4[q][5],  p->gcd4[q]);
        
        QGCDF4LOOP
		wall_law_eps(a,p,kin,eps,p->gcdf4[q][0], p->gcdf4[q][1], p->gcdf4[q][2], p->gcdf4[q][3], p->gcdf4[q][4], p->gcdf4[q][5],  0.5*p->DXM);
        
        if(p->S10==2 || p->B200==1 || p->B200==2)
        vrans_wall_law_eps(p,a,kin,eps);
	}
}

// body: a direct-forcing face. At the faces of a 6DOF body (X 10) the wall law acts on the velocity relative to
// the body, as the momentum wall law does (bcmom::body_vel): the body velocity is that of the cell on the other
// side of the face, which the direct forcing holds at the body velocity. With the absolute velocity a body moving
// through still water produced k as a wall in a stream of its own speed, and a body moving with the flow too.
void kepsilon_bc::wall_law_kin(fdm* a,lexer* p,field& kin,field& eps,int ii,int jj,int kk,int cs,int bc, int id, double dist, bool body)
{
    double uvel,vvel,wvel;
    double zval;
    
	i=ii;
	j=jj;
	k=kk;
    
    if(cs==1 || cs==4)
    dist = 0.5*p->DXN[IP];
    
    if(cs==2 || cs==3)
    dist = 0.5*p->DYN[JP];
    
    if(cs==5 || cs==6)
    dist = 0.5*p->DZN[KP];
    
	ks=ks_val(p,a,ii,jj,kk,cs,bc);

        uvel=0.5*(a->u(i,j,k)+a->u(i-1,j,k));
        vvel=0.5*(a->v(i,j,k)+a->v(i,j-1,k));
        wvel=0.5*(a->w(i,j,k)+a->w(i,j,k-1));
        
        // velocity of a 6DOF body behind the face
        double ub=0.0, vb=0.0, wb=0.0;
        
        if(body && p->X10>0)
        {
        const int ib = i - (cs==1) + (cs==4);
        const int jb = j - (cs==3) + (cs==2);
        const int kb = k - (cs==5) + (cs==6);
        
            if(a->fb(ib,jb,kb)<0.0)
            {
            ub=0.5*(a->u(ib,jb,kb)+a->u(ib-1,jb,kb));
            vb=0.5*(a->v(ib,jb,kb)+a->v(ib,jb-1,kb));
            wb=0.5*(a->w(ib,jb,kb)+a->w(ib,jb,kb-1));
            }
        }
        
        uvel-=ub;
        vvel-=vb;
        wvel-=wb;
        
        u_abs = sqrt(uvel*uvel + vvel*vvel + wvel*wvel);   // cell velocity relative to the wall: production tau u/y

		if(30.0*dist<ks)
		dist=ks/30.0;
		
        uplus = (1.0/kappa)*MAX(1.0,log(30.0*(dist/ks)));
        
        // bed shear: with sediment (S 10 > 0) the velocity is sampled at T 44 cells above the bed, and the log
        // law is evaluated at that height (it used the cell distance with the sampled velocity)
        double u_tau = u_abs;
        double uplus_tau = uplus;
        
        if((bc==5 || (a->topo(i-1,j,k)<0.0 || a->topo(i+1,j,k)<0.0 || a->topo(i,j-1,k)<0.0 || a->topo(i,j+1,k)<0.0 || a->topo(i,j,k-1)<0.0)) && p->S10>0)
        {
        zval = a->bed(i,j) + p->T44*p->DZN[KP];
        
            uvel=p->ccipol1(a->u,p->XP[IP],p->YP[JP],zval);
            vvel=p->ccipol2(a->v,p->XP[IP],p->YP[JP],zval);
            wvel=p->ccipol3(a->w,p->XP[IP],p->YP[JP],zval);
            
        u_tau = sqrt(uvel*uvel + vvel*vvel + wvel*wvel);
        uplus_tau = (1.0/kappa)*MAX(1.0,log(30.0*MAX(p->T44*p->DZN[KP],ks/30.0)/ks));
        }

	tau = (u_tau*u_tau)/(uplus_tau*uplus_tau);
	
	a->M.p[id] += (pow(p->cmu,0.75)*pow(fabs(kin(i,j,k)),0.5)*uplus)/dist;
	a->rhsvec.V[id] += (tau*u_abs)/dist;
}

void kepsilon_bc::wall_law_eps(fdm* a,lexer* p,field& kin,field& eps,int ii,int jj,int kk,int cs, int bc, int id, double dist)
{    
    i=ii;
	j=jj;
	k=kk;
	
    if(cs==1 || cs==4)
    dist = 0.5*p->DXN[IP];
    
    if(cs==2 || cs==3)
    dist = 0.5*p->DYN[JP];
    
    if(cs==5 || cs==6)
    dist = 0.5*p->DZN[KP];
    
    // y >= ks/30, as in wall_law_kin
    ks=ks_val(p,a,ii,jj,kk,cs,bc);
    
    if(30.0*dist<ks)
    dist=ks/30.0;

	eps_star = pow(p->cmu, 0.75)*pow((kin(i,j,k)>(0.0)?(kin(i,j,k)):(0.0)),1.5) / (0.4*dist);
    
    a->M.p[id] += 1.0e20;
    a->rhsvec.V[id] += eps_star*1.0e20;
}

void kepsilon_bc::bckin_matrix(fdm* a,lexer* p,field& kin,field& eps)
{
    bc_matrix(a,p,kin);
}

void kepsilon_bc::bceps_matrix(fdm* a,lexer* p,field& kin,field& eps)
{
    bc_matrix(a,p,eps);
}

void kepsilon_bc::bc_matrix(fdm* a,lexer* p,field& f)
{
    // zero normal gradient at walls, solid-forcing boundaries and outflow/open boundaries, taken implicitly (M.p += M.x);
    // discharge inflow (B 60 >= 1, IO 1 at the i-1 face) takes the ghost value set by rans_io::inflow_turb as
    // Dirichlet data; serial periodic faces keep the coupling (the solver couples them)
    const bool per_im = p->periodic1==1;
    const bool per_jm = p->periodic2==1;
    const bool per_km = p->periodic3==1;

        n=0;
        LOOP
        {
            if((p->flag4(i-1,j,k)<0 && !(per_im && i+p->origin_i==0)) || (p->flagsf4[IJK]>0 && p->flagsf4[Im1JK]<0))
            {
            if(p->IO[Im1JK]==1 && p->B60>=1)
            a->rhsvec.V[n] -= a->M.s[n]*f(i-1,j,k);
            
            else
            a->M.p[n] += a->M.s[n];
            
            a->M.s[n] = 0.0;
            }

            if((p->flag4(i+1,j,k)<0 && !(per_im && i+p->origin_i==p->gknox-1)) || (p->flagsf4[IJK]>0 && p->flagsf4[Ip1JK]<0))
            {
            a->M.p[n] += a->M.n[n];
            a->M.n[n] = 0.0;
            }

            if(((p->flag4(i,j-1,k)<0 && !(per_jm && j+p->origin_j==0)) || (p->flagsf4[IJK]>0 && p->flagsf4[IJm1K]<0)) && p->j_dir==1)
            {
            a->M.p[n] += a->M.e[n];
            a->M.e[n] = 0.0;
            }

            if(((p->flag4(i,j+1,k)<0 && !(per_jm && j+p->origin_j==p->gknoy-1)) || (p->flagsf4[IJK]>0 && p->flagsf4[IJp1K]<0)) && p->j_dir==1)
            {
            a->M.p[n] += a->M.w[n];
            a->M.w[n] = 0.0;
            }

            if(((p->flag4(i,j,k-1)<0 && !(per_km && k+p->origin_k==0)) || (p->flagsf4[IJK]>0 && p->flagsf4[IJKm1]<0)))
            {
            a->M.p[n] += a->M.b[n];
            a->M.b[n] = 0.0;
            }

            if(((p->flag4(i,j,k+1)<0 && !(per_km && k+p->origin_k==p->gknoz-1)) || (p->flagsf4[IJK]>0 && p->flagsf4[IJKp1]<0)))
            {
            a->M.p[n] += a->M.t[n];
            a->M.t[n] = 0.0;
            }

        ++n;
        }

    // turn off inside direct forcing body
        n=0;
        LOOP
        {
            if(p->flagsf4[IJK]<0)
            {
            a->M.p[n]  =   1.0;

            a->M.n[n] = 0.0;
            a->M.s[n] = 0.0;

            a->M.w[n] = 0.0;
            a->M.e[n] = 0.0;

            a->M.t[n] = 0.0;
            a->M.b[n] = 0.0;

            a->rhsvec.V[n] = 0.0;
            }
        ++n;
        }
}

void kepsilon_bc::vrans_wall_law_kin(lexer *p,fdm *a,field &kin,field &eps)
{
    double uvel,vvel,wvel;
    double fac = 3.0;
    
    n=0;
    LOOP
    {
        // y-neighbours only in 3D: in 2D the porosity y-ghosts are never set (start4a skips cs 2/3), they are 0
        if(a->porosity(i,j,k)>=0.99 &&  (a->porosity(i-1,j,k)<0.99 || a->porosity(i+1,j,k)<0.99 
                                        || (p->j_dir==1 && (a->porosity(i,j-1,k)<0.99 || a->porosity(i,j+1,k)<0.99))
                                        || a->porosity(i,j,k-1)<0.99 || a->porosity(i,j,k+1)<0.99))
        {
        if(p->j_dir==0)
        dist = (1.0/4.0)*(p->DXN[IP] + p->DZN[KP]);
        
        if(p->j_dir==1)
        dist = (1.0/6.0)*(p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);
        
        if(a->porosity(i-1,j,k)<0.99)
        ks=fac*a->porpart(i-1,j,k);
        
        if(a->porosity(i+1,j,k)<0.99)
        ks=fac*a->porpart(i+1,j,k);
        
        if(a->porosity(i,j-1,k)<0.99 && p->j_dir==1)
        ks=fac*a->porpart(i,j-1,k);
        
        if(a->porosity(i,j+1,k)<0.99 && p->j_dir==1)
        ks=fac*a->porpart(i,j+1,k);
        
        if(a->porosity(i,j,k-1)<0.99)
        ks=fac*a->porpart(i,j,k-1);
        
        if(a->porosity(i,j,k+1)<0.99)
        ks=fac*a->porpart(i,j,k+1);

            uvel=0.5*(a->u(i,j,k)+a->u(i-1,j,k));
            vvel=0.5*(a->v(i,j,k)+a->v(i,j-1,k));
            wvel=0.5*(a->w(i,j,k)+a->w(i,j,k-1));
            
            u_abs = sqrt(uvel*uvel + vvel*vvel + wvel*wvel);

            if(30.0*dist<ks)
            dist=ks/30.0;
            
            uplus = (1.0/kappa)*MAX(1.0,log(30.0*(dist/ks)));

        tau=(u_abs*u_abs)/pow((uplus>0.0?uplus:(1.0e20)),2.0);
        
        a->M.p[n] += (pow(p->cmu,0.75)*pow(fabs(kin(i,j,k)),0.5)*uplus)/dist;
        a->rhsvec.V[n] += (tau*u_abs)/dist;
        }
    ++n;
    }
    
}

void kepsilon_bc::vrans_wall_law_eps(lexer *p,fdm *a,field &kin,field &eps)
{
    double uvel,vvel,wvel;
    double fac = 3.0;
    
    n=0;
    LOOP
    {
        // y-neighbours only in 3D: in 2D the porosity y-ghosts are never set (start4a skips cs 2/3), they are 0
        if(a->porosity(i,j,k)>=0.99 &&  (a->porosity(i-1,j,k)<0.99 || a->porosity(i+1,j,k)<0.99 
                                        || (p->j_dir==1 && (a->porosity(i,j-1,k)<0.99 || a->porosity(i,j+1,k)<0.99))
                                        || a->porosity(i,j,k-1)<0.99 || a->porosity(i,j,k+1)<0.99))
        {
        if(p->j_dir==0)
        dist=(1.0/4.0)*(p->DXN[IP] + p->DZN[KP]);
        
        if(p->j_dir==1)
        dist=(1.0/6.0)*(p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);

        eps_star = pow(p->cmu, 0.75)*pow((kin(i,j,k)>(0.0)?(kin(i,j,k)):(0.0)),1.5) / (0.4*dist);
        
        a->M.p[n] += 1.0e20;
        a->rhsvec.V[n] += eps_star*1.0e20;
        }
    ++n;
    }
    
}