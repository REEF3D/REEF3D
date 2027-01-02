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

#include"sflow_device.h"
#include"sflow_device_si_kernels.h"
#include"lexer.h"
#include"fdm2D.h"
#include<cmath>
#include<cstring>
#include<algorithm>

//  Wave breaking on the device (A 246 1/2, A 248; the CPU: sflow_eta::breaking, breaking_persist, sflow_f::breaking_count).
//  The explicit step (A 210 2/3): a cell the level of which rises faster than A 247 sqrt(g h) in a stage, or is steeper than
//  A 355 (A 246 2), is hydrostatic from this stage to the end of the step (sfx_act). The semi-implicit step keeps the
//  pressure in the breaking cells as the CPU does (sflow_momentum_SI::nh_active): the flags are of the output and the screen,
//  with A 246 2 and the implicit diffusion A 212 2 also of the viscosity A 250. A 248 1: a flag stays as long as the level
//  rises faster than A 249 sqrt(g h) over the step, and passes to the cells next to it that do (the front of the bore).  The crest tracking of A 246 4 stays on the CPU.

void sflow_device::brk_ini(lexer *p,fdm2D *b)
{
    P.a246=brk;
    P.a248=(p->A248==1) ? 1 : 0;
    P.a247=p->A247;
    P.a249=p->A249;
    P.a355=p->A355;
    P.dxm=p->DXM;
    P.bg=9.81;           // as sflow_eta::breaking
    P.nub=(brk==2 && p->A212!=0) ? p->A250 : 0.0;
    P.nux=(p->A212==1) ? 1 : 0;
    P.bn=0;
    P.brl=1;

    std::memset(base+off[XNA_BRK],0,(size_t)N);
    std::memset(base+off[XNA_BPR],0,(size_t)N);
    std::memset(base+off[XNA_BSH],0,(size_t)N);
    std::memset(base+off[XNA_SBK],0,(size_t)N);

    if(!xnh)
    gs_ini(p);
}

//  the state of the CPU: the flags, the level at the end of the last step before its sweep (eta_n), the cells under a ship
void sflow_device::brk_push(lexer *p,fdm2D *b)
{
    unsigned char *f=(unsigned char*)(base+off[XNA_BRK]), *o=(unsigned char*)(base+off[XNA_BPR]);
    const bool two=(P.mode&2)!=0;

    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        f[q]=b->breaking.V[q+qo]>0 ? 1 : 0;
        o[q]=b->breaking_print.V[q+qo]>0.5 ? 1 : 0;
    }

    P.bn=0;
    if(!si && P.a248==1)
    for(long q=0;q<N;++q)
    {
        const double e=b->eta_n.V[q+qo];
        set(XNA_BE0,q,e);
        set(XNA_BL0,q,two ? e - get(XNA_BE0,q) : 0.0);
    }

    if(p->X10==3)
    breaking_ship(p,b,0,nx,0,ny);
}

void sflow_device::brk_flag(int E,int L,int Eo,int Lo)
{
    // A 248 1: 1 the cells that broke at the end of the last step, 2, 3, ... those of the stages of this one
    P.brl=(P.a248==1) ? P.brl+1 : 1;

    const int a[9]={E,L,SFA_DEP,Eo,Lo,SFA_FL,XNA_GS,XNA_BSH,XNA_BRK};
    launch(XK_BRK,a,9,ny,nx);
}

void sflow_device::brk_end(int E,int L,int Eo,int Lo)
{
    const int a[7]={E,L,SFA_DEP,Eo,Lo,XNA_BRK,XNA_BPR};
    launch(XK_BRKEND,a,7,ny,nx);
    P.brl=1;
}

//  the explicit step: after its last stage, before the wetting and drying sweep (sflow_momentum_RK2/RK3::rk_finish)
void sflow_device::brk_step_end()
{
    if(P.a248==0)
    {
        brk_end(SFA_ETA0,SFA_EL0,SFA_ETA0,SFA_EL0);
        return;
    }

    brk_end(SFA_ETA0,SFA_EL0,XNA_BE0+P.bn,XNA_BL0+P.bn);
    P.bn=1-P.bn;
    {const int a[2]={SFA_ETA0,XNA_BE0+P.bn}; launch(XK_COPY,a,2,nj,ni);}
    {const int a[2]={SFA_EL0,XNA_BL0+P.bn}; launch(XK_COPY,a,2,nj,ni);}
}

//  X 10 3: the cells under the hull (its level set below X 41 dx) and those next to them (sflow_eta::breaking), in the window
//  the ship computed
void sflow_device::breaking_ship(lexer *p,fdm2D *b,int i0,int i1,int j0,int j1)
{
    if(brk==0)
    return;

    unsigned char *m=(unsigned char*)(base+off[XNA_BSH]);
    const unsigned char *fl=(const unsigned char*)(base+off[SFA_FL]);

    const double lim=p->X41*p->DXM;

    for(int i=i0;i<i1;++i)
    for(int j=j0;j<j1;++j)
    {
        const long q=(long)(i+3)*nj + j+3;

        if(fl[q]==0 || !(b->fs.V[q+qo]<lim))
        continue;

        m[q]=1;
        m[q-nj]=1;
        m[q+nj]=1;
        m[q-1]=1;
        m[q+1]=1;
    }

    for(int v : {i0-1,i1+1,j0-1,j1+1})
    bsb.push_back(v);
}

//  the cells of the positions before
void sflow_device::breaking_ships_off()
{
    if(brk==0)
    return;

    unsigned char *m=(unsigned char*)(base+off[XNA_BSH]);

    for(size_t k=0;k+4<=bsb.size();k+=4)
    for(int i=bsb[k];i<bsb[k+1];++i)
    std::memset(m + (long)(i+3)*nj + bsb[k+2]+3,0,(size_t)std::max(bsb[k+3]-bsb[k+2],0));

    bsb.clear();
}

//  the cells the screen counts: those of the step, with A 248 1 those that persist (the device waited for)
long sflow_device::breaking_cells() const
{
    const unsigned char *f=(const unsigned char*)(base+off[P.a248==1 ? XNA_BRK : XNA_BPR]);
    const unsigned char *fl=(const unsigned char*)(base+off[SFA_FL]);
    long n=0;

    for(int i=0;i<nx;++i)
    {
        const unsigned char *a=f + (long)(i+3)*nj + 3, *c=fl + (long)(i+3)*nj + 3;
        int m=0;
        for(int j=0;j<ny;++j)
        m+=a[j]&c[j];
        n+=m;
    }

    return n;
}

void sflow_device::breaking_pull(fdm2D *b) const
{
    if(brk==0)
    return;

    const unsigned char *f=(const unsigned char*)(base+off[XNA_BRK]), *o=(const unsigned char*)(base+off[XNA_BPR]);

    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        b->breaking.V[q+qo]=f[q];
        b->breaking_print.V[q+qo]=o[q];
    }
}
