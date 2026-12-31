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
#include"cfd_share.h"
#include"fdm.h"
#include"ghostcell.h"
#include"heaviside.h"
#include"cfd_device.h"
#include"cfd_ghost_device.h"
#include<cmath>
#include<vector>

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
    cfd_share::drop(cfd_share::VISC);

	p->volume1=0.0;
	p->volume2=0.0;
    
    if(p->count>iter)
    iocheck=0;
	iter=p->count;
    
    const bool tm = cfd_device_clock::on();
    const double t0 = tm ? cfd_device_clock::now() : 0.0;

    // the cells of BASELOOP, by columns; the width of the interface only in the cells near it
    const cfd_rows R(p,3);
    double vol1=0.0, vol2=0.0;

    // the columns i0 .. i1-1 in i, their volumes added to v1, v2
    auto part = [&](int i0, int i1, double &v1, double &v2)
    {
    std::vector<double> step(size_t(R.nk)), band(size_t(R.nk));
    std::vector<int> nearby(size_t(R.nk));

    for(int ic=i0; ic<i1; ++ic)
    for(int jc=0; jc<R.nj; ++jc)
    {
        const long q = R.q0 + ic*R.si + jc*R.sj;
        const int *fl = p->flag4 + q;
        const int *sf = p->flagsf4 + q;
        const double *por = a->porosity.V + q;
        const double *dzn = p->DZN + marge;
        const double dxn = p->DXN[ic+marge], dyn = p->DYN[jc+marge];
        double *ro = a->ro.V + q;
        double *visc = a->visc.V + q;
        const double *phi = a->phi.V + q;
        double *h = step.data(), *b = band.data();
        int *nb = nearby.data();
        const int nk = R.nk;
        int any = 0;

        // heaviside_cell for the whole column: 0 or 1 where the level set is beyond the widest band a cell can
        // have, the width only in the cells within it
        const double hmin = (p->j_dir==1) ? std::max(dxn,dyn) : dxn;
        const bool one = (p->psi_rho>0.0);
        const double hrho = one ? p->psi_rho/p->F45 : 0.0;
        const double f45 = p->F45;

        for(int kc=0; kc<nk; ++kc)
        {
        const double hc = one ? hrho : (hmin>dzn[kc] ? hmin : dzn[kc]);
        b[kc] = f45*hc*(1.0+1.0e-9);
        }

        for(int kc=0; kc<nk; ++kc)
        {
        h[kc] = phi[kc]>0.0 ? 1.0 : 0.0;
        nb[kc] = !(std::fabs(phi[kc])>b[kc]);
        any |= nb[kc];
        }

        for(int kc=0; kc<nk; ++kc)
        {
        const double r = h[kc]>0.0 ? ro_water : ro_air;
        const double v = h[kc]>0.0 ? visc_water : visc_air;
        ro[kc]   = fl[kc]>OBJ_FLAG ? r : ro[kc];
        visc[kc] = fl[kc]>OBJ_FLAG ? v : visc[kc];
        }

        if(any)
        for(int kc=0; kc<nk; ++kc)
        if(nb[kc] && fl[kc]>OBJ_FLAG)
        {
        const double H = heaviside(phi[kc],interface_width(p,a->phi,ic,jc,kc));

        ro[kc]   = ro_water*H +   ro_air*(1.0-H);
        visc[kc] = visc_water*H + visc_air*(1.0-H);
        h[kc] = H;
        }

        for(int kc=0; kc<nk; ++kc)
        if(fl[kc]>OBJ_FLAG && sf[kc]>0)
        {
        const double H = h[kc];

        // a part that is 0 adds nothing
        if(H>0.0)
        v1 += dxn*dyn*dzn[kc]*H*por[kc];
        if(H<1.0)
        v2 += dxn*dyn*dzn[kc]*(1.0-H)*por[kc];
        }
    }
    };

    // in threads (N 60 on one rank): the volumes by slices in i, so that they do not depend on the threads
    if(host_par_on() && long(R.ni)*R.nj*R.nk>=131072)
    {
        std::vector<double> v1(size_t(R.ni),0.0), v2(size_t(R.ni),0.0);

        host_par(R.ni,[&](int i0, int i1)
        {
            for(int ic=i0; ic<i1; ++ic)
            part(ic,ic+1,v1[size_t(ic)],v2[size_t(ic)]);
        });

        for(int ic=0; ic<R.ni; ++ic)
        {
        vol1 += v1[size_t(ic)];
        vol2 += v2[size_t(ic)];
        }
    }
    else
    part(0,R.ni,vol1,vol2);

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
    
    cfd_host_start4(p,pgc,a->ro,gcval_ro);
    cfd_host_start4(p,pgc,a->visc,gcval_visc);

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
