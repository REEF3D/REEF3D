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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"gage_discharge_section.h"
#include"probe_core.h"
#include"lexer.h"
#include"ghostcell.h"
#include"runlog.h"
#include"reefckpt.h"
#include"output_folder.h"
#include<string>
#include<cmath>

bool gage_discharge_section::available(lexer *p)
{
    return p->geo_curv==0 && p->geo_mb==0 && p->G1==0;
}

gage_discharge_section::gage_discharge_section(lexer *p, ghostcell *pgc, const char *solver) : num(p->P167)
{
    p->Iarray(iloc,num);
    p->Darray(q,num);

    double *xf = nullptr;
    p->Darray(xf,num);

    // the inner face closest to the gauge, the smaller x of two at the same distance; every rank with cells at this x
    // has its part of the section
    const int ie = p->knox - p->ulast;

    for(int n=0;n<num;++n)
    {
    const double tol = 1.0e-9*(1.0 + fabs(p->P167_x[n]));
    double dmin = 1.0e20;
    double xs = 1.0e20;

    for(i=0;i<ie;++i)
    dmin = MIN(dmin,fabs(p->XN[IP1] - p->P167_x[n]));

    dmin = pgc->globalmin(dmin);

    for(i=0;i<ie;++i)
    if(fabs(p->XN[IP1] - p->P167_x[n])<=dmin+tol)
    xs = MIN(xs,p->XN[IP1]);

    xf[n] = pgc->globalmin(xs);
    iloc[n] = -1;

    for(i=0;i<ie;++i)
    if(fabs(p->XN[IP1]-xf[n])<=tol)
    iloc[n] = i;
    }

    if(p->mpirank==0)
    {
    const string s = solver;
    const string name = "./REEF3D_"+s+"_WSF/REEF3D-"+s+"-discharge_x.dat";

    output_folder_of(name.c_str());
    const bool head = reefckpt_open(qout,name.c_str(),p->I45);   // I 45: continued

    if(p->plog)
    p->plog->table_file(p,"discharge","gauges",name.c_str());

        if(head)
        {
        qout<<"number of x-discharge gauges:  "<<num<<endl<<endl;
        qout<<"x_coord     x_face"<<endl;
        for(int n=0;n<num;++n)
        qout<<n+1<<"\t "<<p->P167_x[n]<<"\t "<<xf[n]<<endl;

        qout<<endl<<endl;

        qout<<"time";
        for(int n=0;n<num;++n)
        qout<<"\t Q"<<n+1;

        qout<<endl<<endl;
        }
    }

    p->del_Darray(xf,num);
}

gage_discharge_section::~gage_discharge_section()
{
    qout.close();
}

void gage_discharge_section::start(lexer *p, ghostcell *pgc, const function<double(int,int)> &qface)
{
    for(int n=0;n<num;++n)
    {
    q[n] = 0.0;
    i = iloc[n];

        if(i>=0)
        for(j=0;j<p->knoy;++j)
        if(p->flagslice1[IJ]>0)
        q[n] += p->DYN[JP]*qface(i,j);
    }

    pgc->globalsum(q,num);

    if(p->mpirank==0 && p->P166==1)
    for(int n=0;n<num;++n)
    cout<<"Q gauge "<<n+1<<":  "<<setprecision(6)<<q[n]<<endl;

    gauge_row(p,qout,q,num,100);
}
