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

//  SFLOW on a device: REEF3D::HYDRO (R 10 - R 50, R 100 2; hydro_sflow.h).  The rain and the sources are in the continuity of
//  every stage (sfl_eta, sis_rhs, sis_eta, sgs_eta: the uniform rain in the parameters, the rest per cell in SFA_HSR), the
//  losses after the step (sfl_hsink), with the cumulative infiltration, evaporation and abstraction of the cells in two
//  numbers.  The treatment of thin sheet flow (hydro_sflow::wetting) is in the kernels of the step (P.sht).  The host forms
//  the sources (hydro_sflow::device_prepare), the budget and the exchange with the catchment model; it reads the arrays of
//  the device only when the budget is due.

#include"sflow_device.h"
#include"sflow_device_kernels.h"
#include"sflow_device_si_kernels.h"
#include"hydro_sflow.h"
#include"hydro_sflow_sewer.h"
#include"host_threads.h"
#include"lexer.h"
#include"fdm2D.h"
#include<algorithm>
#include<cmath>

std::string sflow_device::hydro_unsupported(lexer *p,fdm2D *b)
{
    if(b->hydro==nullptr)
    return "";

    if(p->geo_mb>0)
    return "REEF3D::HYDRO on multi-block grids (G 50 1)";
    if(b->hydro->sewer!=nullptr && b->hydro->sewer->leaves!=nullptr)
    return "the leaves on the ground of REEF3D::HYDRO (hydro_sewer_inlets.dat: leaves, tree)";
    if(p->R130>0)
    return "the groundwater of REEF3D::HYDRO (R 130)";
    if(p->R50>1)
    return "the linear drag of REEF3D::HYDRO (R 50 2, 3)";

    return "";
}

//  before the arrays are allocated
void sflow_device::hydro_begin(lexer *p,fdm2D *b)
{
    P.sht=(b->hydro!=nullptr && hydro_sflow::wetting(p)) ? 1 : 0;
    P.hyd=(b->hydro!=nullptr && (p->R10>0 || p->R40>0 || p->R100==2)) ? 1 : 0;
    P.inf=b->hydro!=nullptr ? p->R30 : 0;
    P.hop=P.sht!=0 ? p->A244*(1.0 + 1.0e-6) : p->A244;     // (sflow_momentum_SI::face_depth)
    P.hev=b->hydro!=nullptr ? std::max(p->R20,0.0)/8.64e7 : 0.0;

    //  (an abstraction: a source with a negative discharge, or one that can become negative)
    hloss=b->hydro!=nullptr && (P.hev>0.0 || P.inf>0 || p->R40>0);
    hyd=b->hydro!=nullptr;
    nhx=(b->hydro!=nullptr && b->hydro->sewer!=nullptr) ? b->hydro->sewer->exchange_cells() : 0;
    P.hsg=sgh!=nullptr ? (hloss ? 2 : 1) : 0;
}

long sflow_device::hydro_bytes(int a,long w) const
{
    if(a==SFA_HSR)
    return hyd ? 2L*N*w : w;

    if(a==SFA_HXC)
    return 4L*std::max(nhx,1)*w;

    return hloss ? 11L*N*w : w;
}

void sflow_device::hydro_ini(lexer *p,fdm2D *b)
{
    if(!hyd)
    return;

    const hydro_sflow &H=*b->hydro;
    const unsigned char *fl=(const unsigned char*)(base+off[SFA_FL]);
    har.assign((size_t)N,0.0);

    for(long q=0;q<N;++q)
    {
        const int i=int(q/nj)-3, j=int(q%nj)-3;

        set(SFA_HSR,2*q,fl[q]==1 ? 1.0 : 0.0);
        set(SFA_HSR,2*q+1,0.0);

        if(fl[q]==1)
        har[q]=p->cellarea(i,j);

        if(!hloss)
        continue;

        for(int k=0;k<11;++k)
        set(SFA_HYP,11*q+k,0.0);

        if(fl[q]==1)
        {
            set(SFA_HYP,11*q,H.fc.V[q+qo]);
            set(SFA_HYP,11*q+1,H.Pc.V[q+qo]);
            set(SFA_HYP,11*q+2,H.sc.V[q+qo]);
            set(SFA_HYP,11*q+3,H.F.V[q+qo]);
            set(SFA_HYP,11*q+4,H.F.V[q+qo] - get(SFA_HYP,11*q+3));
        }
    }
}

void sflow_device::hydro_sink(int E,int L)
{
    if(!hloss)
    return;

    const bool sg=sgh!=nullptr;
    const int a[17]={E,L,SFA_DEP,SFA_HSR,SFA_HYP,sg ? SIA_SGW : SFA_FC,sg ? SIA_SGD : SFA_FC,sg ? SIA_SGCI : SFA_FC,sg ? SIA_SGCV : SFA_FC,
                     sg ? SIA_SGM : SFA_FC,SFA_WET0+wc,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_UH2,SFA_VH2};
    launch(SFK_HSINK,a,17,ny,nx);
}

//  the pipe network (hydro_sflow::device_exchange): the device stops after the losses of the step, before the wetting and drying
//  sweep; flip: the semi-implicit step, the level of the end of the step is not the current one yet
void sflow_device::hydro_here(bool flip)
{
    if(!hydro_step)
    return;

    wait();

    if(flip)
    le=1-le;

    hydro_step();

    if(flip)
    le=1-le;
}

void sflow_device::hydro_add(const std::vector<std::array<double,4>> &c)
{
    if(c.empty())
    return;

    for(size_t m=0;m<c.size();++m)
    for(int k=0;k<4;++k)
    set(SFA_HXC,4*(long)m+k,c[m][k]);

    const int E=SFA_ETA0+(si ? le : 0), L=SFA_EL0+(si ? le : 0);
    const bool sg=sgh!=nullptr;
    const int a[14]={SFA_HXC,E,L,SFA_UH0,SFA_VH0,(nh || xnh) ? NHA_WH : SFA_UH0,sg ? SIA_SGW : SFA_FC,sg ? SIA_SGD : SFA_FC,sg ? SIA_SGCI : SFA_FC,
                     sg ? SIA_SGCV : SFA_FC,sg ? SIA_SGM : SFA_FC,SFA_WET0+wc,SFA_U,SFA_V};
    P.pass=(nh || xnh) ? 1 : 0;
    launch(SFK_HADD,a,14,(int)c.size(),1);
    P.pass=0;
}

//  ------------------------------------------------- the host (the device has been waited for)
void sflow_device::hydro_get(int i,int j,double *v) const
{
    const long q=(long)(i+3)*nj + j+3;
    v[0]=hydro_depth(i,j);
    v[1]=get(SFA_UH0,q);
    v[2]=get(SFA_VH0,q);
    v[3]=(nh || xnh) ? get(NHA_WH,q) : 0.0;
}

//  the rates of the cells beside the uniform rain: S all sources but the points, R the rain (layout of the lexer)
void sflow_device::hydro_field(const double *S,const double *R)
{
    host_range(N,[&](long q0,long q1)
    {
    for(long q=q0;q<q1;++q)
    if(har[q]>0.0)
    {
        set(SFA_HSR,2*q+1,S[q+qo]);

        if(hloss)
        set(SFA_HYP,11*q+10,R[q+qo]);
    }
    });
}

//  ... of a cell with point sources, its abstraction
void sflow_device::hydro_point(int i,int j,double s,double a)
{
    const long q=(long)(i+3)*nj + j+3;
    set(SFA_HSR,2*q+1,s);
    set(SFA_HYP,11*q+7,a);
}

double sflow_device::hydro_depth(int i,int j) const
{
    const long q=(long)(i+3)*nj + j+3;
    const int E=SFA_ETA0+(si ? le : 0), L=SFA_EL0+(si ? le : 0);
    return sgh!=nullptr ? get(SIA_SGW,q) : std::max((get(E,q) + get(SFA_DEP,q)) + get(L,q),0.0);
}

//  the water of the cells deeper than film, the cumulative losses [m3], the wet cells
void sflow_device::hydro_sum(double film,double *v)
{
    wait();

    const int E=SFA_ETA0+(si ? le : 0), L=SFA_EL0+(si ? le : 0);
    const unsigned char *wet=(const unsigned char*)(base+off[SFA_WET0+wc]);
    std::vector<double> row(5*(size_t)nx,0.0);

    //  (the sums by rows, the same on any number of threads)
    host_par_if(nx,5*N,[&](int i0,int i1)
    {
    for(long i=i0;i<i1;++i)
    for(int j=0;j<ny;++j)
    {
        const long q=(i+3)*nj + j+3;
        const double A=har[q];
        double *r=&row[5*i];

        if(A<=0.0)
        continue;

        const double h=sgh!=nullptr ? get(SIA_SGW,q) + get(SIA_SGO,q) : std::max((get(E,q) + get(SFA_DEP,q)) + get(L,q),0.0);

        if(h>film)
        r[0]+=h*A;

        if(hloss)
        {
            const long o=11*q;
            r[1]+=(get(SFA_HYP,o+5) + get(SFA_HYP,o+6))*A;
            r[2]+=(1.0 - get(SFA_HYP,o+2))*(get(SFA_HYP,o+3) + get(SFA_HYP,o+4))*A;
            r[3]+=(get(SFA_HYP,o+8) + get(SFA_HYP,o+9))*A;
        }

        r[4]+=wet[q]==1 ? 1.0 : 0.0;
    }
    });

    for(int k=0;k<5;++k)
    {
        v[k]=0.0;
        for(int i=0;i<nx;++i)
        v[k]+=row[5*(size_t)i+k];
    }
}

//  the cumulative infiltration of the soil (layout of the lexer)
void sflow_device::hydro_pull(double *F)
{
    if(!hloss)
    return;

    wait();

    host_range(N,[&](long q0,long q1)
    {
    for(long q=q0;q<q1;++q)
    if(har[q]>0.0)
    F[q+qo]=get(SFA_HYP,11*q+3) + get(SFA_HYP,11*q+4);
    });
}
