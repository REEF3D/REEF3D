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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"gage_discharge_x.h"
#include"reefckpt.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include<sys/stat.h>
#include<sys/types.h>

gage_discharge_x::gage_discharge_x(lexer *p, fdm* a, ghostcell *pgc)
{
	p->Iarray(iloc,p->P167);
	p->Iarray(flag,p->P167);
	p->Darray(q,p->P167);
	
	// Create Folder
	if(p->mpirank==0)
	mkdir("./REEF3D_Log",0777);
	
    if(p->mpirank==0 && p->P167>0)
    {
    // open file
	const bool head = reefckpt_open(qout,"./REEF3D_Log/REEF3D-discharge_x.dat",p->I45);   // I 45: continued

    if(head)
    {
    qout<<"number of x-discharge gages:  "<<p->P167<<endl<<endl;
    qout<<"x_coord  "<<endl;
    for(n=0;n<p->P167;++n)
    qout<<n+1<<"\t "<<p->P167_x[n]<<endl;

    qout<<endl<<endl;

    qout<<"iter";
    for(n=0;n<p->P167;++n)
    qout<<"\t P"<<n+1;

    qout<<endl<<endl;
    }
    }
	
	ini_location(p,a,pgc);
}

gage_discharge_x::~gage_discharge_x()
{
    qout.close();
}

void gage_discharge_x::start(lexer *p, fdm *a, ghostcell *pgc)
{

    // wet area of the cells from phi (the distance to the free surface) only with a free surface (level set
    // F 30 > 0 or VOF F 80 > 0); in single phase (F 30 0, F 80 0) phi is no distance (1.0 everywhere): full cells
    const bool fsf = (p->F30>0 || p->F80>0);

    for(n=0;n<p->P167;++n)
    q[n]=0.0;

	
    for(n=0;n<p->P167;++n)
    {
	area=0.0;
	Ai=0.0;

    i=iloc[n];
		
        
        if(flag[n]==1)
        JLOOP
        KLOOP
        PCHECK
        {
			area=0.0;
            if((!fsf || a->phi(i,j,k)>-0.5*p->DZN[KP]-1.0e-20) && a->topo(i,j,k)>0.0)
			{
            if(!fsf || a->phi(i,j,k)>=0.5*p->DZN[KP])
            area=p->DYN[JP]*p->DZN[KP];

            if(fsf && a->phi(i,j,k)<0.5*p->DZN[KP] && a->phi(i,j,k)>0.0)
            area=p->DYN[JP]*(p->DZN[KP]*0.5 + a->phi(i,j,k));
			
			if(fsf && a->phi(i,j,k)>=-0.5*p->DZN[KP]-1.0e-20 && a->phi(i,j,k)<=0.0*p->DZN[KP])
            area=p->DYN[JP]*(p->DZN[KP]*0.5 - fabs(a->phi(i,j,k)));

            q[n]+=area*0.5*(a->u(i,j,k) + a->u(i-1,j,k));
			}
        }
	
    }
	
	
    for(n=0;n<p->P167;++n)
    q[n]=pgc->globalsum(q[n]);
	
	if(p->mpirank==0 && p->P166==1)
	for(n=0;n<p->P167;++n)
	cout<<n+1<<setprecision(6)<<" Qi: "<<q[n]<<endl;  

    // write to file
    if(p->mpirank==0)
    {
    qout<<setprecision(9)<<p->count<<"\t";
    for(n=0;n<p->P167;++n)
    qout<<setprecision(6)<<q[n]<<"  \t  ";
    qout<<endl;
    }
}

void gage_discharge_x::ini_location(lexer *p, fdm *a, ghostcell *pgc)
{
	
	for(n=0;n<p->P167;++n)
	flag[n]=0;

    for(n=0;n<p->P167;++n)
    {
    iloc[n] = p->posc_i(p->P167_x[n]);
	
	if(iloc[n]>=0 && iloc[n]<p->knox)
	flag[n]=1;
	}
}

