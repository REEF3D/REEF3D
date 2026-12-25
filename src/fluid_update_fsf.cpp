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

#include"interface_width.h"
#include"cfd_rowloop.h"
#include"fluid_update_fsf.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"heaviside.h"
#include"cfd_device.h"

fluid_update_fsf::fluid_update_fsf(lexer *p, fdm* a, ghostcell* pgc) : visc_air(p->W4),visc_water(p->W2),
                                                                      ro_air(p->W3),ro_water(p->W1)
{
    gcval_ro=1;
	gcval_visc=1;
}

fluid_update_fsf::~fluid_update_fsf()
{
}

void fluid_update_fsf::start(lexer *p, fdm* a, ghostcell* pgc, field &u, field &v, field &w)
{
	p->volume1=0.0;
	p->volume2=0.0;
    
    if(p->count>iter)
    iocheck=0;
	iter=p->count;
    
    const bool tm = cfd_device_clock::on();
    const double t0 = tm ? cfd_device_clock::now() : 0.0;

    // the cells of BASELOOP, by columns; the width of the interface only in the cells near it (heaviside_cell)
    const cfd_rows R(p,3);
    double vol1=0.0, vol2=0.0;

    R.columns([&](int ic, int jc, long q)
    {
        const int *fl = p->flag4 + q;
        const int *sf = p->flagsf4 + q;
        const double *por = a->porosity.V + q;
        const double *dzn = p->DZN + marge;
        const double dxn = p->DXN[ic+marge], dyn = p->DYN[jc+marge];
        double *ro = a->ro.V + q;
        double *visc = a->visc.V + q;

        for(int kc=0; kc<R.nk; ++kc)
        if(fl[kc]>OBJ_FLAG)
        {
            const double H = heaviside_cell(p,a->phi,ic,jc,kc);

            ro[kc]   = ro_water*H +   ro_air*(1.0-H);
            visc[kc] = visc_water*H + visc_air*(1.0-H);

            if(sf[kc]>0)
            {
            vol1 += dxn*dyn*dzn[kc]*H*por[kc];
            vol2 += dxn*dyn*dzn[kc]*(1.0-H)*por[kc];
            }
        }
    });

    p->volume1 = vol1;
    p->volume2 = vol2;
    

    const double t1 = tm ? cfd_device_clock::now() : 0.0;

	p->volume1 = pgc->globalsum(p->volume1);
	p->volume2 = pgc->globalsum(p->volume2);
    
    if(p->mpirank==0 && iocheck==0 && (p->count%p->P12==0))
    {
	cout<<"Volume 1: "<<p->volume1<<endl;
	cout<<"Volume 2: "<<p->volume2<<endl;
    }
    ++iocheck;
    
    const double t2 = tm ? cfd_device_clock::now() : 0.0;
    
    pgc->start4(p,a->ro,gcval_ro);
	pgc->start4(p,a->visc,gcval_visc);

    if(tm)
    {
    tloop += t1-t0;
    tsum += t2-t1;
    tgc += cfd_device_clock::now()-t2;
    }
}

int fluid_update_fsf::iocheck;
int fluid_update_fsf::iter;
double fluid_update_fsf::tloop = 0.0;
double fluid_update_fsf::tsum = 0.0;
double fluid_update_fsf::tgc = 0.0;
