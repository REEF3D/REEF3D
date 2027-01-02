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

#include"outflow_level.h"
#include"ioflow_f.h"
#include"lexer.h"
#include"cfd_ghost_device.h"
#include"fdm.h"
#include"ghostcell.h"
#include"patchBC_interface.h"

void ioflow_f::fsfinflow(lexer *p, fdm *a, ghostcell *pgc)
{
    p->phimean=p->F56;

    if(p->F60>-1.0e20)
    {
    p->phimean=p->F60;
    p->phiout=p->F60;
    }

    if(p->F62>-1.0e20)
    p->phiout=p->F62;

    if(p->F61>-1.0e20)
    p->phiin=p->F61;

    count=0;
    zval=0.0;
    for(n=0;n<p->gcin_count;++n)
    if(p->gcin[n][3]>0)
    {
    i=p->gcin[n][0];
    j=p->gcin[n][1];
    k=p->gcin[n][2];

        if(a->phi(i-1,j,k)>=0.0 && a->phi(i-1,j,k+1)<0.0)
        {
        zval+=-(a->phi(i-1,j,k)*p->DZP[KP])/(a->phi(i-1,j,k+1)-a->phi(i-1,j,k)) + p->pos_z();
        ++count;
        }
    }

    count=pgc->globalisum(count);
    zval=pgc->globalsum(zval);

    if(count>0)
    {
    p->phimean=zval/double(count);

        if(p->F50==2 || p->F50==4)
        for(n=0;n<p->gcin_count;++n)
        {
        i=p->gcin[n][0];
        j=p->gcin[n][1];
        k=p->gcin[n][2];

        a->phi(i-1,j,k)=p->phimean-p->pos_z();
        a->phi(i-2,j,k)=p->phimean-p->pos_z();
        a->phi(i-3,j,k)=p->phimean-p->pos_z();
        }
    p->phimean=pgc->globalmax(p->phimean);
    }

    // Outflow Water Level
    count=0;
    zval=0.0;
    for(n=0;n<p->gcout_count;++n)
    if(p->gcout[n][3]>0)
    {
    i=p->gcout[n][0];
    j=p->gcout[n][1];
    k=p->gcout[n][2];

        if(a->phi(i,j,k)>=0.0 && a->phi(i,j,k+1)<0.0)
        {
        zval+= -(a->phi(i,j,k)*p->DZP[KP])/(a->phi(i,j,k+1)-a->phi(i,j,k)) + p->pos_z();
        ++count;
        }
    }

    count=pgc->globalisum(count);
    zval=pgc->globalsum(zval);

    if(count>0)
    {
    p->phiout=zval/double(count);
    p->phiout=pgc->globalmax(p->phiout);
    }
    
    fsfoutflow(p,a->phi);
    
    pBC->patchBC_waterlevel(p,a,pgc,a->phi);
}

// B 77 5: the level at the outflow for which the long waves leave the domain (outflow_level.h), as the difference to the given
// one. Once per step, from the water columns next to the outflow: their surface, the area in the water and the discharge
void ioflow::fsfoutflow_open(lexer *p, fdm *a, ghostcell *pgc)
{
    if(!outflow_open(p))
    return;

    int &i = increment::i, &j = increment::j, &k = increment::k;
    const int marge = increment::marge;     // (JP, KP)
    outflow_section S;
    double Zs = 0.0;            // width times surface level

    for(int n=0;n<p->gcout_count;++n)
    if(p->gcout[n][3]>0)
    {
        i=p->gcout[n][0];
        j=p->gcout[n][1];
        k=p->gcout[n][2];

        const double phi = a->phi(i,j,k), phit = a->phi(i,j,k+1);
        const double dy = p->DYN[JP];

        if(a->topo(i,j,k)<=0.0)
        continue;

        // the surface of the column
        if(phi>=0.0 && phit<0.0)
        {
        S.B += dy;
        Zs  += dy*(p->pos_z() - phi*p->DZP[KP]/(phit-phi));
        }

        const double area = dy*p->DZN[KP]*MIN(MAX(0.5 + phi/p->DZN[KP],0.0),1.0);
        S.A += area;
        S.Q += area*0.5*(a->u(i,j,k) + a->u(i-1,j,k));
    }

    S.sum(pgc);
    S.Az = pgc->globalsum(Zs) - S.A;

    const double level = outflow_level(p,p->F62);
    p->fsfopen = S.open_level(p,level,0.1*p->DXM) - level;
}

// the water level at the outflow: F 62, from F 60 to it over the first F 64 seconds (outflow_level.h). p->fsfout is the level
// the outflow pressure (B 77 1 to 4, outflow_pressure.h) and the reinitialisation (fsfrkout) use; B 77 2: the ghost cells
// of the level set f at that level. Once per step (driver::loop_cfd) and for every stage of the level set
// (momentum_rk::levelset_finish), for all flows. With waves (B 90) only the ramp: a beach at the outflow (B 99) sets its
// own level
void ioflow::fsfoutflow(lexer *p, field &f)
{
    if(p->F62<=-1.0e19 || (p->B90>0 && (p->F64<=0.0 || p->B99>0)))
    return;

    p->fsfout = outflow_level(p,p->F62) + p->fsfopen;

    if(p->B77!=2)
    return;

    int &i = increment::i, &j = increment::j, &k = increment::k;    // (p->pos_z)

    for(int n=0;n<p->gcout_count;++n)
    {
        i=p->gcout[n][0];
        j=p->gcout[n][1];
        k=p->gcout[n][2];

        const double phi = p->fsfout-p->pos_z();
        f(i+1,j,k)=phi;
        f(i+2,j,k)=phi;
        f(i+3,j,k)=phi;
    }
}

void ioflow_f::fsfrkout(lexer *p, fdm *a, ghostcell *pgc, field& f)
{
        if(p->F62<-1.0e19 || p->B77!=2)
        for(n=0;n<p->gcout_count;++n)
        {
        i=p->gcout[n][0];
        j=p->gcout[n][1];
        k=p->gcout[n][2];

        f(i+1,j,k)=a->phi(i+1,j,k);
        f(i+2,j,k)=a->phi(i+2,j,k);
        f(i+3,j,k)=a->phi(i+3,j,k);
        }
        
        if(p->F62>-1.0e20 && p->B77==2)
        for(n=0;n<p->gcout_count;++n)
        {
        i=p->gcout[n][0];
        j=p->gcout[n][1];
        k=p->gcout[n][2];

        f(i+1,j,k)=p->fsfout-p->pos_z();
        f(i+2,j,k)=p->fsfout-p->pos_z();
        f(i+3,j,k)=p->fsfout-p->pos_z();
        }
}

void ioflow_f::fsfrkin(lexer *p, fdm *a, ghostcell *pgc, field& f)
{
        for(n=0;n<p->gcin_count;++n)
        {
        i=p->gcin[n][0];
        j=p->gcin[n][1];
        k=p->gcin[n][2];

        f(i-1,j,k)=a->phi(i-1,j,k);
        f(i-2,j,k)=a->phi(i-2,j,k);
        f(i-3,j,k)=a->phi(i-3,j,k);
        }
}

double ioflow_f::wave_fsf(lexer *p, ghostcell *pgc, double x)
{
    double val=0.0;

    return val;
}

double ioflow_f::wave_xvel(lexer *p, ghostcell *pgc, double x, double y, double z)
{
    double val=0.0;

    return val;
}

double ioflow_f::wave_yvel(lexer *p, ghostcell *pgc, double x, double y, double z)
{
    double val=0.0;

    return val;
}

double ioflow_f::wave_zvel(lexer *p, ghostcell *pgc, double x, double y, double z)
{
    double val=0.0;

    return val;
}

void ioflow_f::waterlevel_update(lexer *p,fdm *a,ghostcell *pgc)
{
    double zval;

    if(p->G502==0)
    {
    cfd_waterlevel(p,a);
    return;
    }
    
	ILOOP
    JLOOP
	{
    zval=-1e20;
	
        KLOOP
        PCHECK
        {
            if(a->phi(i,j,k)>=0.0 && a->phi(i,j,k+1)<0.0)
            zval=MAX(zval,-(a->phi(i,j,k)*p->DZP[KP])/(a->phi(i,j,k+1)-a->phi(i,j,k)) + p->pos_z());
        }
    
    a->WL(i,j) = zval - a->bed(i,j);
    
    a->WL(i,j) = MAX(0.0001,a->WL(i,j));
    }
}
