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

//  Hydraulic structures on a device (A 238 1, sflow_structures.h): weirs, gates, bridges, breaches, culverts and pumps.
//  A structure is a few faces and cells, its laws are of the host, and the device holds everything else.  So the code of
//  the CPU step (sflow_structures) runs as it is, in double, on the cells next to the structures, in the memory the host
//  shares with the device:
//    struc_begin   the device idle at the start of the step: the levels of t^n of these cells, gates, breaches and pumps
//                  of the step, the closed faces, the pier loss of the open bridges
//    struc_faces   ... on the device, after the faces and cells of t^n (sis_struc_f, sis_struc_c)
//    struc_solve   the eta system with the structures, linearised around the last iterate (sflow_momentum_SI::eta_iterate):
//                  the rows of these cells changed by the host between two solves of the device
//    struc_log     the discharges and levels after the step
//  The one-step predictor takes the momentum over a closed face with sis_struc_u, the level the discharges as sources
//  (SIA_STQ), the faces keep them for the advection of the next step (sis_struc_q).
//
//  The device solves for the increment d of the level and scales a row with the area of its cell.  sflow_structures::add
//  gives rows for the level itself, per area: with eta = eta^n + d, its part of a row r - b eta - a/dx (eta - eta_nb)
//  becomes the residual at eta^n, formed in double here, and the coefficients of d.

#include"sflow_device.h"
#include"sflow_device_kernels.h"
#include"sflow_device_si_kernels.h"
#include"sflow_structures.h"
#include"sflow_subgrid.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include<algorithm>
#include<cmath>
#include<cstring>
#include<map>

struct sflow_device::struc_host
{
    struct face {int dir, i, j; long q; int c1, c2; bool open;};    // c1, c2: its two cells in the list
    struct cell {int i, j; long q; double en, r1, rr, bd; int side;};
    std::vector<face> fc;
    std::vector<cell> cl;

    lexer *p=nullptr;
    fdm2D *b=nullptr;
    ghostcell *pgc=nullptr;

    //  the arguments of sflow_structures, set in the cells of the list only
    struct fields
    {
        fields(lexer *p) : qx(p), hx(p), ax(p), qy(p), hy(p), ay(p), e(p), bd(p), r(p) {}
        slice1 qx, hx, ax;
        slice2 qy, hy, ay;
        slice4 e, bd, r;
    };
    std::unique_ptr<fields> f;
};

//  the lists, before the arrays of the device are allocated
void sflow_device::struc_lists(lexer *p,fdm2D *b)
{
    sth=std::make_shared<struc_host>();
    struc_host &s=*sth;
    std::map<long,int> id;

    auto cell=[&](int i,int j)
    {
        const long q=(long)(i+3)*nj + j+3;
        const auto it=id.find(q);

        if(it!=id.end())
        return it->second;

        s.cl.push_back({i,j,q,0.0,0.0,0.0,0.0,0});
        return id[q]=(int)s.cl.size()-1;
    };

    b->struc->each_face([&](int dir,int i,int j,bool)
    {
        const int c1=cell(i,j), c2=cell(dir==1 ? i+1 : i,dir==1 ? j : j+1);
        s.fc.push_back({dir,i,j,s.cl[c1].q,c1,c2,false});
    });
    b->struc->each_cell([&](int i,int j){cell(i,j);});

    s.p=p;
    s.b=b;
    //  (at least one: culverts and pumps alone have no faces)
    P.nst=std::max((int)s.fc.size(),1);
}

long sflow_device::struc_bytes(int w) const
{
    return 4L*std::max((long)sth->cl.size(),1L)*w;
}

void sflow_device::struc_ini(lexer *p,fdm2D*,ghostcell *pgc)
{
    struc_host &s=*sth;
    s.pgc=pgc;
    s.f=std::make_unique<struc_host::fields>(p);
    if(bits==32)
    s.b->struc->noise=1.0e-6;

    for(long q=0;q<N;++q)
    set(SIA_STQ,q,0.0);

    std::memset(base+off[SIA_STS],0,(size_t)N);
    std::memset(base+off[SIA_STF],0,(size_t)(5L*P.nst*(bits/8)));
    std::memset(base+off[SIA_STV],0,(size_t)((long)P.nst*(bits/8)));
    std::memset(base+off[SIA_STC],0,(size_t)struc_bytes(bits/8));
}

void sflow_device::struc_begin()
{
    struc_host &s=*sth;
    struc_host::fields &f=*s.f;
    sflow_structures &st=*s.b->struc;
    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    const unsigned char *wet=(const unsigned char*)(base+off[SFA_WET0+wc]);

    for(struc_host::cell &c : s.cl)
    {
        c.en=get(E,c.q) + get(L,c.q);
        c.side=0;
        s.b->eta(c.i,c.j)=c.en;
        f.bd(c.i,c.j)=1.0;      // here the friction factor of the cell
    }

    st.begin(s.p,s.b,s.pgc,s.p->simtime);

    //  the faces, those of open bridges with the depth of sis_face_a (before the mean of two deep cells: the CPU step has
    //  the pier loss from it)
    {
        size_t k=0;
        st.each_face([&](int,int,int,bool open){s.fc[k++].open=open;});
    }

    for(size_t k=0;k<s.fc.size();++k)
    {
        struc_host::face &a=s.fc[k];
        slice &qf=a.dir==1 ? (slice&)f.qx : (slice&)f.qy, &hf=a.dir==1 ? (slice&)f.hx : (slice&)f.hy;
        slice &al=a.dir==1 ? (slice&)f.ax : (slice&)f.ay;
        struc_host::cell &c1=s.cl[a.c1], &c2=s.cl[a.c2];

        qf(a.i,a.j)=0.0;
        hf(a.i,a.j)=0.0;
        al(a.i,a.j)=1.0;

        if(!a.open)
        {
            c1.side|=a.dir==1 ? 2 : 8;
            c2.side|=a.dir==1 ? 1 : 4;
            continue;
        }

        const int M=a.dir==1 ? SFA_UH0 : SFA_VH0;
        const double d1=get(SFA_DEP,c1.q), d2=get(SFA_DEP,c2.q);
        //  (the sheets of REEF3D::HYDRO: the higher bed on every face)
        const double df=(P.sht==0 && wet[c1.q]==1 && wet[c2.q]==1) ? 0.5*(d1 + d2) : std::min(d1,d2);
        const double qs=P.sht!=0 ? 1.0e-12 : 1.0e-3*P.a244*sqrt(P.g*P.a244), qo=get(a.dir==1 ? SIA_QX : SIA_QY,a.q);
        const bool up=(!sfirst && fabs(qo)>qs) ? qo>0.0 : c1.en>=c2.en;
        const double h=(up ? c1.en : c2.en) + df, hc=up ? c1.en + d1 : c2.en + d2;

        //  subgrid bathymetry (A 237 1): the flow area of the face (sflow_momentum_SI::face_depth_sub)
        if(sgh!=nullptr)
        {
            const bool su=(!sfirst && fabs(qo)>P.sgq) ? qo>0.0 : c1.en>=c2.en;
            const double eu=su ? c1.en : c2.en, lu=su ? sgh->low(c1.i,c1.j) : sgh->low(c2.i,c2.j), zf=sgh->face_bot(a.dir,a.i,a.j);

            if(eu-zf>P.a244 && eu-lu>1.01*P.a244)
            {
                hf(a.i,a.j)=sgh->area(a.dir,a.i,a.j,std::min(c1.en,c2.en)>zf ? 0.5*(c1.en + c2.en) : eu);
                qf(a.i,a.j)=sfirst ? 0.5*(get(M,c1.q) + get(M,c2.q)) : qo;
            }
        }

        else
        if(h>P.hop && (P.sht!=0 || hc>1.01*P.a244))
        {
            hf(a.i,a.j)=h;
            qf(a.i,a.j)=sfirst ? 0.5*(get(M,c1.q) + get(M,c2.q)) : qo;
        }
    }

    //  with friction factors of 1 before it the factor after it is 1/(1 + dt gamma)
    st.friction(s.p,s.b,f.qx,f.qy,f.hx,f.hy,f.ax,f.ay,f.bd);

    for(size_t k=0;k<s.fc.size();++k)
    {
        const struc_host::face &a=s.fc[k];
        const double al=a.dir==1 ? f.ax(a.i,a.j) : f.ay(a.i,a.j);

        set(SIA_STF,5*k,a.i);
        set(SIA_STF,5*k+1,a.j);
        set(SIA_STF,5*k+2,a.dir-1);
        set(SIA_STF,5*k+3,a.open ? 0.0 : 1.0);
        set(SIA_STF,5*k+4,1.0/al - 1.0);
    }

    unsigned char *sd=(unsigned char*)(base+off[SIA_STS]);

    for(size_t k=0;k<s.cl.size();++k)
    {
        const struc_host::cell &c=s.cl[k];

        set(SIA_STC,4*k,c.i);
        set(SIA_STC,4*k+1,c.j);
        set(SIA_STC,4*k+2,1.0/f.bd(c.i,c.j) - 1.0);
        set(SIA_STC,4*k+3,c.side>0 ? 1.0 : 0.0);
        sd[c.q]=(unsigned char)c.side;
    }
}

void sflow_device::struc_faces()
{
    if(!sth->fc.empty())
    {const int a[17]={SIA_STF,SIA_HX,SIA_HXO,SIA_ALX,SIA_MFX,SIA_QXN,SIA_QX,SIA_QXO,SIA_QXA,SIA_HY,SIA_HYO,SIA_ALY,SIA_MFY,SIA_QYN,SIA_QY,SIA_QYO,SIA_QYA};
     launch(SIK_STRUC_F,a,17,P.nst,1);}
    {const int a[3]={SIA_STC,SFA_KL,SIA_HOC}; launch(SIK_STRUC_C,a,3,(int)sth->cl.size(),1);}
}

void sflow_device::struc_solve()
{
    struc_host &s=*sth;
    struc_host::fields &f=*s.f;
    sflow_structures &st=*s.b->struc;
    lexer *p=s.p;
    const int mg=increment::marge;

    auto len=[&](int dir,int i,int j){return dir==1 ? p->DYN[j+mg] : p->DXN[i+mg];};   // the length of a face
    auto wid=[&](int dir,int i,int j){return dir==1 ? p->DXN[i+mg] : p->DYN[j+mg];};   // the width of a cell across it

    //  the rows without the structures
    wait();

    for(struc_host::cell &c : s.cl)
    {
        c.r1=get(SIA_R1,c.q);
        c.rr=get(SIA_RR1,c.q);
        c.bd=get(SIA_BD,c.q);
        f.e(c.i,c.j)=c.en + get(SIA_D,c.q);
    }

    const bool gs=sguse;
    const int sp=spred;
    int it=1, iter=0, wdit=0, first=sp;

    for(;;)
    {
        for(const struc_host::cell &c : s.cl)
        f.bd(c.i,c.j)=f.r(c.i,c.j)=0.0;

        for(const struc_host::face &a : s.fc)
        (a.dir==1 ? (slice&)f.ax : (slice&)f.ay)(a.i,a.j)=0.0;

        st.iterations=it-1;
        st.add(p,s.pgc,f.e,f.ax,f.ay,f.bd,f.r);

        //  to the increment of the level
        for(const struc_host::cell &c : s.cl)
        f.r(c.i,c.j)-=f.bd(c.i,c.j)*c.en;

        for(const struc_host::face &a : s.fc)
        if(!a.open)
        {
            const struc_host::cell &c1=s.cl[a.c1], &c2=s.cl[a.c2];
            const double ax=a.dir==1 ? f.ax(a.i,a.j) : f.ay(a.i,a.j);

            f.r(c1.i,c1.j)-=ax/wid(a.dir,c1.i,c1.j)*(c1.en - c2.en);
            f.r(c2.i,c2.j)+=ax/wid(a.dir,c2.i,c2.j)*(c1.en - c2.en);
            set(a.dir==1 ? SIA_AXS : SIA_AYS,a.q,ax*len(a.dir,a.i,a.j));
        }

        for(const struc_host::cell &c : s.cl)
        {
            const double area=p->DXN[c.i+mg]*p->DYN[c.j+mg];

            set(SIA_R1,c.q,c.r1 + area*f.r(c.i,c.j));
            set(SIA_RR1,c.q,c.rr + area*f.bd(c.i,c.j));
            set(SIA_BD,c.q,c.bd + area*f.bd(c.i,c.j));
        }

        //  the solves after the first one start from its level, their number of iterations is predicted on its own
        if(it==2)
        {
            sguse=true;
            spred=stpred>0 ? stpred : sp;
        }

        //  a small change of a discharge lies below the tolerance of the solve, which is relative to the residual of the
        //  whole step: without at least two iterations the levels do not answer to it, and the secant of the culverts and
        //  pumps (sflow_structures::converged) is lost
        smin=it>1 ? 2 : 0;
        si_solve();
        wait();
        iter+=siter;
        wdit+=swd;

        if(it==1)
        first=spred;

        for(const struc_host::cell &c : s.cl)
        f.e(c.i,c.j)=c.en + get(SIA_D,c.q);

        st.iterations=it;

        if(st.converged(p,s.pgc,f.e) || it>=sflow_structures::ITMAX || !fail.empty())
        break;

        ++it;
    }

    if(it>1)
    {
        stpred=spred;
        spred=first;
    }

    sguse=gs;
    siter=iter;
    swd=wdit;

    //  the rows as they were (X 402 2/3: they are solved again), the discharges: sources of the cells, on the faces
    for(const struc_host::cell &c : s.cl)
    {
        set(SIA_R1,c.q,c.r1);
        set(SIA_RR1,c.q,c.rr);
        set(SIA_BD,c.q,c.bd);
    }

    st.sources(p);
    st.faces(p,f.qx,f.qy);

    for(const struc_host::cell &c : s.cl)
    set(SIA_STQ,c.q,st.source(c.i,c.j));

    for(size_t k=0;k<s.fc.size();++k)
    if(!s.fc[k].open)
    {
        const struc_host::face &a=s.fc[k];
        set(SIA_STV,k,a.dir==1 ? f.qx(a.i,a.j) : f.qy(a.i,a.j));
        set(a.dir==1 ? SIA_AXS : SIA_AYS,a.q,0.0);
    }
}

void sflow_device::struc_log(lexer *p,ghostcell *pgc,double t)
{
    struc_host &s=*sth;
    struc_host::fields &f=*s.f;

    for(const struc_host::cell &c : s.cl)
    f.e(c.i,c.j)=get(SFA_ETA0+le,c.q) + get(SFA_EL0+le,c.q);

    for(const struc_host::face &a : s.fc)
    (a.dir==1 ? (slice&)f.qx : (slice&)f.qy)(a.i,a.j)=get(a.dir==1 ? SIA_QX : SIA_QY,a.q);

    s.b->struc->log(p,pgc,f.e,f.qx,f.qy,t);
}
