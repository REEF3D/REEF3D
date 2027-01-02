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

#include"ietimestep.h"
#include"cfd_gravitywave_dt.h"
#include"cfd_airband_dt.h"
#include"cfd_rowloop.h"
#include"kepsilon_void.h"
#include"rans_io.h"
#include<iomanip>
#include<vector>
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"turbulence.h"

ietimestep::ietimestep(lexer* p):epsi(1.0e-19),c0_orig(p->N47)
{
}

ietimestep::~ietimestep()
{
}

void ietimestep::start(fdm *a, lexer *p, ghostcell *pgc, turbulence *pturb)
{
    p->umax=p->vmax=p->wmax=p->viscmax=irsm=jrsm=krsm=0.0;
    p->epsmax=p->kinmax=p->pressmax=0.0;
	p->pressmin=1.0e9;
    p->dt_old=p->dt;

	p->umax=p->vmax=p->wmax=p->viscmax=0.0;
    
    p->umax=MAX(p->W11_u,p->umax);
    p->umax=MAX(p->W12_u,p->umax);
    p->umax=MAX(p->W13_u,p->umax);
    p->umax=MAX(p->W14_u,p->umax);
    p->umax=MAX(p->W15_u,p->umax);
    p->umax=MAX(p->W16_u,p->umax);
    
    p->vmax=MAX(p->W11_v,p->vmax);
    p->vmax=MAX(p->W12_v,p->vmax);
    p->vmax=MAX(p->W13_v,p->vmax);
    p->vmax=MAX(p->W14_v,p->vmax);
    p->vmax=MAX(p->W15_v,p->vmax);
    p->vmax=MAX(p->W16_v,p->vmax);
    
    p->wmax=MAX(p->W11_w,p->wmax);
    p->wmax=MAX(p->W12_w,p->wmax);
    p->wmax=MAX(p->W13_w,p->wmax);
    p->wmax=MAX(p->W14_w,p->wmax);
    p->wmax=MAX(p->W15_w,p->wmax);
    p->wmax=MAX(p->W16_w,p->wmax);
    
	sqd=1.0/(p->DXM*p->DXM);
	
// maximum values: local first, then one reduction over all ranks
// by columns (cfd_rowloop.h)
    const cfd_rows R4(p,3);
    
    // the smallest cell sizes in y and z of each slice in i (1e30: it has no cell), for the limits below
    std::vector<double> sy(size_t(R4.ni),1.0e30), sz(size_t(R4.ni),1.0e30);
    
    {
    const double *u=a->u.V, *v=a->v.V, *w=a->w.V, *vi=a->visc.V, *ev=a->eddyv.V, *pr=a->press.V;
    
    p->umax = cfd_rows(p,0).largest(p->umax,[&](long q, int kk){return fabs(u[q+kk]);});
    p->vmax = cfd_rows(p,1).largest(p->vmax,[&](long q, int kk){return fabs(v[q+kk]);});
    p->wmax = cfd_rows(p,2).largest(p->wmax,[&](long q, int kk){return fabs(w[q+kk]);});
    
    // the cells in one pass: the viscosity, the largest and the smallest pressure and the smallest cell sizes of
    // each slice in i (1e30: it has no cell)
    std::mutex m0;
    double vism=p->viscmax, prmax=p->pressmax, prmin=-p->pressmin;
    
    host_par_if(R4.ni,long(R4.ni)*R4.nj*R4.nk,[&](int i0, int i1)
    {
        constexpr int L = 8;
        const double *__restrict dzn = p->DZN + marge;
        double rv[L], rx[L], rn[L];
        
        for(int l=0; l<L; ++l)
        {
        rv[l] = p->viscmax;
        rx[l] = p->pressmax;
        rn[l] = -p->pressmin;
        }
        
        for(int ic=i0; ic<i1; ++ic)
        {
        double ys=1.0e30, zs=1.0e30;
        
        for(int jc=0; jc<R4.nj; ++jc)
        {
        const long q = R4.q0 + ic*R4.si + jc*R4.sj;
        const int *__restrict fl = R4.flag + q;
        const double *__restrict vq = vi + q, *__restrict eq = ev + q, *__restrict pq = pr + q;
        double r[L];
        
        for(int l=0; l<L; ++l)
        r[l] = 1.0e30;
        
        auto cells = [&](int kc, int n)
        {
            for(int l=0; l<n; ++l)
            {
            const bool in = fl[kc+l]>0;
            const double xv = in ? vq[kc+l]+eq[kc+l] : rv[l];
            const double xx = in ? pq[kc+l] : rx[l];
            const double xn = in ? -pq[kc+l] : rn[l];
            const double xs = in ? dzn[kc+l] : 1.0e30;
            rv[l] = rv[l]>xv ? rv[l] : xv;
            rx[l] = rx[l]>xx ? rx[l] : xx;
            rn[l] = rn[l]>xn ? rn[l] : xn;
            r[l] = r[l]<xs ? r[l] : xs;
            }
        };
        
        int kc = 0;
        
        for(; kc+L<=R4.nk; kc+=L)
        cells(kc,L);
        
        if(kc<R4.nk)
        cells(kc,R4.nk-kc);
        
        double dzc = r[0];
        
        for(int l=1; l<L; ++l)
        dzc = MIN(dzc,r[l]);
        
        if(dzc<1.0e30)
        {
        ys = MIN(ys,p->DYN[jc+marge]);
        zs = MIN(zs,dzc);
        }
        }
        
        sy[size_t(ic)] = ys;
        sz[size_t(ic)] = zs;
        }
        
        std::lock_guard<std::mutex> lock(m0);
        
        for(int l=0; l<L; ++l)
        {
        vism = MAX(vism,rv[l]);
        prmax = MAX(prmax,rx[l]);
        prmin = MAX(prmin,rn[l]);
        }
    });
    
    p->viscmax = vism;
    p->pressmax = prmax;
    p->pressmin = -prmin;
    }
    
    // no turbulence model: its values are 0 in every cell
    if(rans_io *pr = dynamic_cast<rans_io*>(pturb))
    {
    // (k and epsilon, omega of the RANS models: their fields)
    const double *kv=pr->kin.V, *ev=pr->eps.V;

    p->kinmax = R4.largest(p->kinmax,[&](long q, int kk){return kv[q+kk];});
    p->epsmax = R4.largest(p->epsmax,[&](long q, int kk){return ev[q+kk];});
    }

    else if(dynamic_cast<kepsilon_void*>(pturb)==nullptr)
    {
	LOOP
	p->kinmax=MAX(p->kinmax,pturb->kinval(i,j,k));

    LOOP
	p->epsmax=MAX(p->epsmax,pturb->epsval(i,j,k));
    }

    {
    double gmax[12] = {p->umax, p->vmax, p->wmax, a->maxF, a->maxG, a->maxH, p->fbmax,
                       p->viscmax, p->kinmax, p->epsmax, p->pressmax, -p->pressmin};

    pgc->globalmax(gmax,12);

    p->umax=gmax[0];
    p->vmax=gmax[1];
    p->wmax=gmax[2];
    a->maxF=gmax[3];
    a->maxG=gmax[4];
    a->maxH=gmax[5];
    p->fbmax=gmax[6];
    p->viscmax=gmax[7];
    p->kinmax=gmax[8];
    p->epsmax=gmax[9];
    p->pressmax=gmax[10];
    p->pressmin=-gmax[11];
    }

    // with the mesh refinement (G 1) cfd_amr::timestep prints them, over the finest grids
    if(p->mpirank==0 && (p->count%p->P12==0) && p->amr_cfd==0)
    {
	cout<<"umax: "<<setprecision(3)<<p->umax<<" \t utime: "<<p->utime<<endl;
	cout<<"vmax: "<<setprecision(3)<<p->vmax<<" \t vtime: "<<p->vtime<<endl;
	cout<<"wmax: "<<setprecision(3)<<p->wmax<<" \t wtime: "<<p->wtime<<endl;
    }
	
	p->umax=MAX(p->umax,p->ufbmax);
	p->vmax=MAX(p->vmax,p->vfbmax);
	p->wmax=MAX(p->wmax,p->wfbmax);

    velmax=max(p->umax,p->vmax,p->wmax);

    if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"viscmax: "<<p->viscmax<<endl;

    if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"kinmax: "<<p->kinmax<<endl;

    if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"epsmax: "<<p->epsmax<<endl;


// maximum reynolds stress source term
	visccrit=p->viscmax*(6.0/pow(p->DXM,2.0));
	
    
    // N 57 (with the level set): the criterion of the time step with the velocities of the water and of
    // a band of N 57 cells into the air; the air beyond the band gets its stability limit below
    // (cfd_airband_dt.h). The global maxima are restored for the logs after the time step.
    const bool airband = (p->N57>0.0 && p->F30>0);
    const double umax_all=p->umax, vmax_all=p->vmax, wmax_all=p->wmax;
    cfd_airband ab;

    if(airband)
    {
    ab = cfd_airband_dt().compute(p,a,pgc);
    p->umax = MAX(ab.uw, p->ufbmax);
    p->vmax = MAX(ab.vw, p->vfbmax);
    p->wmax = MAX(ab.ww, p->wfbmax);

        for(double wi : {p->W11_u,p->W12_u,p->W13_u,p->W14_u,p->W15_u,p->W16_u})
        p->umax = MAX(p->umax,wi);

        for(double wi : {p->W11_v,p->W12_v,p->W13_v,p->W14_v,p->W15_v,p->W16_v})
        p->vmax = MAX(p->vmax,wi);

        for(double wi : {p->W11_w,p->W12_w,p->W13_w,p->W14_w,p->W15_w,p->W16_w})
        p->wmax = MAX(p->wmax,wi);
    }

    cu=1.0e10;
    cv=1.0e10;
    cw=1.0e10;
    cb=1.0e10;
    
    // the limits below grow with the size of the cell: the smallest of all cells is that of the smallest size
    // among the cells of the grid (1e30: the rank has none)
    double dxs=1.0e30, dys=1.0e30, dzs=1.0e30, dms=1.0e30;
    
    for(int ic=0; ic<R4.ni; ++ic)
    if(sz[size_t(ic)]<1.0e30)
    {
    dxs = MIN(dxs,p->DXN[ic+marge]);
    dys = MIN(dys,sy[size_t(ic)]);
    dzs = MIN(dzs,sz[size_t(ic)]);
    }
    
    dms = MIN3(dxs,dys,dzs);
    
    if(dms<1.0e30)
    {
    if(p->N50==1)
	cu = MIN(cu, 2.0/((sqrt(p->umax*p->umax + p->vmax*p->vmax + p->wmax*p->wmax))/dms
    
            + sqrt((4.0*fabs(MAX3(a->maxF,a->maxG,a->maxH)))/dms)));
    
    if(p->N50==2)
    {
	cu = MIN(cu, 2.0/((sqrt(p->umax*p->umax))/dxs
    
            + sqrt((4.0*fabs(a->maxF))/dxs)));
            
    cv = MIN(cv, 2.0/((sqrt(p->vmax*p->vmax))/dys
    
            + sqrt((4.0*fabs(a->maxG))/dys)));
            
    cw = MIN(cw, 2.0/((sqrt(p->wmax*p->wmax))/dzs
    
            + sqrt((4.0*fabs(a->maxH))/dzs)));
    }
    
    // fbdt
	cb = MIN(cb, 2.0/sqrt((4.0*fabs(p->fbmax))/dms));
    }
    
    cu = MIN3(cu,cv,cw);
    
    // minimum over all ranks
    {
    double gmax[2] = {-cu,-cb};
    pgc->globalmax(gmax,2);
    cu=-gmax[0];
    cb=-gmax[1];
    }
    
	p->dt=p->N47*cu;
    p->fbdt=p->N47*cb;

    // N 54: the gravity-wave limit (the acceleration term is without gravity then)
    if(p->N54>0.0)
    {
    double dxg = MIN(1.0e10, (p->j_dir==1) ? dms : MIN(dxs,dzs));
    dxg = pgc->globalmin(dxg);
    p->dt = MIN(p->dt, cfd_gravitywave_dt(p->N54,p->W20,p->W21,p->W22,dxg));
    }

    // N 57: the air beyond the band, dt <= N 58 / max(|u|/dx + |v|/dy + |w|/dz)
    if(airband)
    {
        const double dtw = p->dt;
        p->dt = MIN(p->dt, ab.dta);

        if(p->mpirank==0 && (p->count%p->P12==0))
        cout<<"N 57 dt: water and band "<<setprecision(4)<<dtw<<"  air beyond the band "<<ab.dta
            <<" (largest air speed "<<setprecision(3)<<ab.ua<<", in the band "<<MAX3(ab.uw,ab.vw,ab.ww)<<")"
            <<((ab.dta<dtw) ? "  -> air" : "  -> water and band")<<endl;

    p->umax=umax_all;
    p->vmax=vmax_all;
    p->wmax=wmax_all;
    }

	a->maxF=0.0;
	a->maxG=0.0;
	a->maxH=0.0;
    
}

void ietimestep::ini(fdm* a, lexer* p,ghostcell* pgc)
{  
    dx = p->DXM;
    
	p->umax=p->vmax=p->wmax=p->viscmax=-1e19;
    
    p->viscmax = MAX(p->W2,p->W4);

	p->umax=MAX(p->W10,p->umax);
    
    p->umax=MAX(p->W11_u,p->umax);
    p->umax=MAX(p->W12_u,p->umax);
    p->umax=MAX(p->W13_u,p->umax);
    p->umax=MAX(p->W14_u,p->umax);
    p->umax=MAX(p->W15_u,p->umax);
    p->umax=MAX(p->W16_u,p->umax);
    
    p->vmax=MAX(p->W11_v,p->vmax);
    p->vmax=MAX(p->W12_v,p->vmax);
    p->vmax=MAX(p->W13_v,p->vmax);
    p->vmax=MAX(p->W14_v,p->vmax);
    p->vmax=MAX(p->W15_v,p->vmax);
    p->vmax=MAX(p->W16_v,p->vmax);
    
    p->wmax=MAX(p->W11_w,p->wmax);
    p->wmax=MAX(p->W12_w,p->wmax);
    p->wmax=MAX(p->W13_w,p->wmax);
    p->wmax=MAX(p->W14_w,p->wmax);
    p->wmax=MAX(p->W15_w,p->wmax);
    p->wmax=MAX(p->W16_w,p->wmax);
    
    ULOOP
	p->umax=MAX(p->umax,fabs(a->u(i,j,k)));

	p->umax=pgc->globalmax(p->umax);


	VLOOP
	p->vmax=MAX(p->vmax,fabs(a->v(i,j,k)));

	p->vmax=pgc->globalmax(p->vmax);


	WLOOP
	p->wmax=MAX(p->wmax,fabs(a->w(i,j,k)));

	p->wmax=pgc->globalmax(p->wmax);

	p->umax=MAX(p->umax,2.0*p->ufbmax);
	p->umax=MAX(p->umax,2.0*p->vfbmax);
	p->umax=MAX(p->umax,2.0*p->wfbmax);
    
    p->umax=MAX(p->umax,2.0*p->X210_u);
	p->umax=MAX(p->umax,2.0*p->X210_v);
	p->umax=MAX(p->umax,2.0*p->X210_w);
    
    p->umax=MAX(p->umax,2.0);
    
    
    cu=1.0e10;
    cv=1.0e10;
    cw=1.0e10;
    
    if(p->N50==1)
    LOOP
    {
    dx = MIN3(p->DXN[IP],p->DYN[JP],p->DZN[KP]);

	cu = MIN(cu, 2.0/((sqrt(p->umax*p->umax + p->vmax*p->vmax + p->wmax*p->wmax))/dx
    
            + sqrt((4.0*fabs(MAX3(a->maxF,a->maxG,a->maxH)))/dx)));
    }
    
    if(p->N50==2)
    LOOP
    {
	cu = MIN(cu, 2.0/((sqrt(p->umax*p->umax))/p->DXN[IP]
    
            + sqrt((4.0*fabs(a->maxF))/p->DXN[IP])));
            
    cv = MIN(cv, 2.0/((sqrt(p->vmax*p->vmax))/p->DYN[JP]
    
            + sqrt((4.0*fabs(a->maxG))/p->DYN[JP])));
            
    cw = MIN(cw, 2.0/((sqrt(p->wmax*p->wmax))/p->DZN[KP]
    
            + sqrt((4.0*fabs(a->maxH))/p->DZN[KP])));
    }
    
    cu = MIN3(cu,cv,cw);
    
    cu = pgc->globalmin(cu);
    
	p->dt=p->N47*cu*0.25;
    p->dt = MAX(p->dt,1.0e-6);
	p->dt_old=p->dt;
    
    // the accelerations of the first step: gravity and the pressure gradient W 29 (from rest without gravity
    // the criterion saw no force at all, and the first step diverged)
    a->maxF = fabs(a->gi + p->W29_x);
    a->maxG = fabs(a->gj + p->W29_y);
    a->maxH = fabs(a->gk + p->W29_z);
    
}

double ietimestep::max(double val1,double val2,double val3)
{
	double maxi;

	maxi=val1;

	if(maxi<val2)
	maxi=val2;

	if(maxi<val3)
	maxi=val3;

	if(maxi<0.0)
	maxi=0.0;

	return maxi;
}

