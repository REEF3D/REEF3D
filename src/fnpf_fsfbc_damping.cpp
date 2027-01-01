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

#include"fnpf_fsfbc.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"solver2D.h"
#include"fnpf_fsf_rows.h"

void fnpf_fsfbc::damping(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f, int gcval, double alpha)
{
    double starttime=pgc->timer();
    
    int check=0;
    double alpha_eta=1.0;
    
    // Fifsf damping
    if((gcval==60 || gcval==160) && (p->A357==1 || p->A357==2))
    {
    check=1;
    alpha_eta=1.0;
    }
    
    // eta damping
    if((gcval==55 || gcval==155) && (p->A357==1 || p->A357==3))
    {
    check=1;
    alpha_eta=p->A366;
    }
    
    // RK3 with fnpf_laplace_planes: only the cells with a viscosity are solved for
    if(c->rows!=nullptr && p->j_dir==1)
    {
        if(p->A350>0 && check==1)
        c->rows->diffusion(p,c,pgc,f,gcval,alpha_eta,alpha*p->dt);
        
        return;
    }
    
    // With vb==0 everywhere the implicit damping system is diagonal with
    // solution f, so the global 2D BiCGStab solve is skipped. This is the
    // normal state whenever no cell is breaking.
    if(p->A350>0 && check==1)
    {
        double vbmax=0.0;
        SLICELOOP4
        vbmax = MAX(vbmax,fabs(c->vb(i,j)));
        
        vbmax = pgc->globalmax(vbmax);
        
        if(vbmax<=0.0)
        check=0;
    }
    
    if(p->A350>0 && check==1)
    {
        n=0;
        SLICELOOP4
        {
         visc = alpha_eta*c->vb(i,j);
            
         c->N.p[n] =   visc/(p->DXP[IM1]*p->DXN[IP])*p->x_dir
                     + visc/(p->DXP[IP]*p->DXN[IP])*p->x_dir
                     + visc/(p->DYP[JM1]*p->DYN[JP])*p->y_dir
                     + visc/(p->DYP[JP]*p->DYN[JP])*p->y_dir
                       
                       + 1.0/(alpha*p->dt);
        
         c->rvec.V[n] =   f(i,j)/(alpha*p->dt);
         
         c->N.s[n] = -visc/(p->DXP[IM1]*p->DXN[IP])*p->x_dir;
         c->N.n[n] = -visc/(p->DXP[IP]*p->DXN[IP])*p->x_dir;
         
         c->N.e[n] = -visc/(p->DYP[JM1]*p->DYN[JP])*p->y_dir;
         c->N.w[n] = -visc/(p->DYP[JP]*p->DYN[JP])*p->y_dir;
     
         ++n;
        }
        
        
        n=0;
        SLICELOOP4
        {
            if(p->flagslice4[Im1J]<0)
            {
            c->rvec.V[n] -= c->N.s[n]*f(i-1,j);
            c->N.s[n] = 0.0;
            }
            
            if(p->flagslice4[Ip1J]<0)
            {
            c->rvec.V[n] -= c->N.n[n]*f(i+1,j);
            c->N.n[n] = 0.0;
            }
            
            if(p->flagslice4[IJm1]<0)
            {
            c->rvec.V[n] -= c->N.e[n]*f(i,j-1);
            c->N.e[n] = 0.0;
            }
            
            if(p->flagslice4[IJp1]<0)
            {
            c->rvec.V[n] -= c->N.w[n]*f(i,j+1);
            c->N.w[n] = 0.0;
            }
     
        ++n;
        }
        
        pgc->gcsl_start4(p,f,gcval);
        
        psolv->start(p,pgc,f,c->N,c->xvec,c->rvec,4);
        

        double time=pgc->timer()-starttime;
        
        if(p->mpirank==0 && p->count%p->P12==0 && p->D21==1)
        cout<<"fsfbc_damping: "<<p->solveriter<<"  fsfbc_damping_time: "<<setprecision(3)<<time<<endl;
    }
}
