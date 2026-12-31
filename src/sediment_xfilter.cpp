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

#include"sediment_xfilter.h"
#include"sediment_curv.h"
#include"sediment_fdm.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"ghostcell.h"

sediment_xfilter::sediment_xfilter(lexer *p) : own(p), m(p), h(p), dh(p), a(p), b(p), wxm(p), wxp(p), wym(p), wyp(p)
{
    beta = 0.25*(1.0-MAX(0.0,MIN(1.0,p->S102)));
    ydir = (p->j_dir==1 && p->gknoy>1)?1:0;
}

// the bed of the cell may change in both directions: not held (S 78 inflow guard, S 76 fixed-bed zones), inside the
// window S 71 - S 72 of the Exner step, erodible (not S 74, not at the surface of a rigid bed), and with a layer of
// sediment on a rigid bed that is thicker than the bed change of about three steps (vz of the cell and its neighbours; the
// filter would take sediment out of cells that are running empty). The filter carried bed change into all these cells: the
// held bed moved, the no-erosion zones and the solids were eroded.  vz: before the filter
bool sediment_xfilter::free_bed(lexer *p, sediment_fdm *s, int ii, int jj)
{
    const double x = (p->geo_curv==1) ? p->XC2D[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->XP[ii+marge];

    if(s->guard(ii,jj)<=0.0 || s->active(ii,jj)<=0 || x<p->S71 || x>p->S72)
    return false;

    const double level = sediment_fdm::rigid_level(p,ii,jj);

    if(level<-1.0e9)
    return true;

    double vm = 0.0;
    for(int a=-1; a<=1; ++a)
    for(int b=-1; b<=1; ++b)
    vm = MAX(vm,fabs(s->vz(ii+a,jj+b)));

    return s->bedzh(ii,jj)-level > 3.0*p->dtsed*vm;
}

void sediment_xfilter::mask(lexer *p, sediment_fdm *s, slice *amr)
{
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    own(i,j) = 0.0;
    });

    sed_rows(p,[&](int i0, int i1)
    {
    SEDROWS
    if(sed_x(p,i,j)>p->S77_xs && sed_x(p,i,j)<p->S77_xe && free_bed(p,s,i,j))
    own(i,j) = 1.0;
    });

    if(amr!=nullptr)
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    if((*amr)(i,j)<0.5)
    own(i,j) = 0.0;
    });

    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    m(i,j) = own(i,j);
    });
}

void sediment_xfilter::weights(lexer *p)
{
    auto area = [&](int ii, int jj)
    {
        if(p->geo_curv==1)
        return sediment_curv::area(p,ii,jj);
        return p->DXN[ii+marge]*p->DYN[jj+marge];
    };

    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    {
    wxm(i,j)=wxp(i,j)=wym(i,j)=wyp(i,j)=0.0;

        if(own(i,j)>0.5)
        {
        const double Ai = area(i,j);

        if(i+p->origin_i>0 && m(i-1,j)>0.5)
        wxm(i,j) = beta*MIN(Ai,area(i-1,j))/Ai;

        if(i+p->origin_i<p->gknox-1 && m(i+1,j)>0.5)
        wxp(i,j) = beta*MIN(Ai,area(i+1,j))/Ai;

            if(ydir==1)
            {
            if(j+p->origin_j>0 && m(i,j-1)>0.5)
            wym(i,j) = beta*MIN(Ai,area(i,j-1))/Ai;

            if(j+p->origin_j<p->gknoy-1 && m(i,j+1)>0.5)
            wyp(i,j) = beta*MIN(Ai,area(i,j+1))/Ai;
            }
        }
    }
    });
}

void sediment_xfilter::copy(lexer *p, slice &f, int what)
{
    if(what==0)
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    h(i,j) = f(i,j);
    });

    if(what==1)
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    dh(i,j) = h(i,j) - f(i,j);
    });
}

void sediment_xfilter::sweep1(lexer *p, int src)
{
    slice4 &in = (src==1) ? h : dh;

    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    {
    a(i,j) = in(i,j) + wxm(i,j)*(in(i-1,j)-in(i,j)) + wxp(i,j)*(in(i+1,j)-in(i,j));
    b(i,j) = in(i,j) + wym(i,j)*(in(i,j-1)-in(i,j)) + wyp(i,j)*(in(i,j+1)-in(i,j));
    }
    });
}

void sediment_xfilter::sweep2(lexer *p, slice &f, int set)
{
    sed_rows(p,[&](int i0, int i1)
    {
        double out;

    BASEROWS
    if(own(i,j)>0.5)
    {
        if(ydir==1)
        out = 0.5*(a(i,j) + wym(i,j)*(a(i,j-1)-a(i,j)) + wyp(i,j)*(a(i,j+1)-a(i,j))
                 + b(i,j) + wxm(i,j)*(b(i-1,j)-b(i,j)) + wxp(i,j)*(b(i+1,j)-b(i,j)));
        else
        out = a(i,j);

        if(set==1)
        f(i,j) = out;
        else
        f(i,j) += out;
    }
    });
}

void sediment_xfilter::run(lexer *p, ghostcell *pgc, sediment_fdm *s, slice &f, int outer_iter, int inner_iter)
{
    mask(p,s,nullptr);
    pgc->gcsl_start4(p,m,1);
    weights(p);

    for(int qn=0; qn<outer_iter; ++qn)
    {
        copy(p,f,0);
        pgc->gcsl_start4(p,h,1);
        sweep1(p,1);
        pgc->gcsl_start4(p,a,1);
        pgc->gcsl_start4(p,b,1);
        sweep2(p,f,1);

        for(int qqn=0; qqn<inner_iter; ++qqn)
        {
            copy(p,f,1);
            pgc->gcsl_start4(p,dh,1);
            sweep1(p,2);
            pgc->gcsl_start4(p,a,1);
            pgc->gcsl_start4(p,b,1);
            sweep2(p,f,0);
        }
    }
}
