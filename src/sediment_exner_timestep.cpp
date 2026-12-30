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

#include"sediment_exner.h"
#include"sediment_curv.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include<cmath>

// a bed change rate that is not a number: the MAX of the time step passes over it (NaN > x is false), dtsed looks normal
// and the NaN goes from the bed into the flow. The run stops at the end of the time step (driver::stop, sflow_f), the first
// cell and what the rate is made of are printed.
void sediment_exner::rate_check(lexer* p, ghostcell *pgc, sediment_fdm *s)
{
    int count=0;
    double v[7] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0};

    const double bad = sed_rows_max(p,0.0,[&](int i0, int i1)
    {
        double m=0.0;
        SEDROWS
        if(!std::isfinite(s->vz(i,j)))
        m=1.0;
        return m;
    });

    if(bad>0.0)
    SEDSLICELOOP
    if(!std::isfinite(s->vz(i,j)))
    {
        if(count==0)
        {
        v[0]=p->pos_x(); v[1]=p->pos_y(); v[2]=s->bedzh(i,j); v[3]=s->qb(i,j);
        v[4]=s->tau_eff(i,j); v[5]=s->P(i,j); v[6]=s->Q(i,j);
        }
    ++count;
    }

    const int sum = pgc->globalisum(count);

    if(sum==0)
    return;

    if(count>0)
    cout<<"!!! Exner: bed change rate is not a number in "<<count<<" cells of rank "<<p->mpirank<<", first at x "<<v[0]<<" y "<<v[1]
        <<": bed "<<v[2]<<" qb "<<v[3]<<" tau "<<v[4]<<" P "<<v[5]<<" Q "<<v[6]<<" !!!"<<endl;

    p->solver_error = MAX(p->solver_error,1);
}

void sediment_exner::timestep(lexer* p, ghostcell *pgc, sediment_fdm *s)
{
    rate_check(p,pgc,s);

    // curvilinear grid (G 50): sediment_curv.h
    if(p->geo_curv==1)
    {
    timestep_curv(p,pgc,s);
    return;
    }

    double dx=1.0e8;
	maxvz=maxdh=0.0;
    
    
    SEDSLICELOOP
    {
        if(p->j_dir==1 && p->knoy>1)
        {
        dx = MIN(dx,p->DXN[IP]);
        dx = MIN(dx,p->DYN[JP]);
        }
        
        if(p->j_dir==0 || p->knoy==1)
        dx = MIN(dx,p->DXN[IP]);
    }
    
	maxvz = sed_rows_max(p,maxvz,[&](int i0, int i1)
	{
	double m=0.0;
	SEDROWS
	m = MAX(fabs(s->vz(i,j)),m);
	return m;
	});

	maxvz=pgc->globalmax(maxvz);
    
    // mesh refinement, multi-block grids: the other grids (sediment_exner_amr.cpp)
    if(amr_maxvz>0.0)
    maxvz = MAX(maxvz,amr_maxvz);
    if(amr_mindx>0.0)
    dx = MIN(dx,amr_mindx);
    
    // multi-fraction bed: fastest single fraction (set in start_mixture, 0 otherwise)
    maxvz = MAX(maxvz,maxvz_k);
    maxvz_k = 0.0;
	
    // 
    if(p->S29==0)
    {
	if(p->S15==0)
    p->dtsed=p->S17*MIN(p->S13, (p->S14*dx)/(fabs(maxvz)>1.0e-15?maxvz:1.0e-15));

    if(p->S15==1)
    p->dtsed=MIN(p->S17*p->dt, (p->S14*dx)/(fabs(maxvz)>1.0e-15?maxvz:1.0e-15));
    
    if(p->S15==2)
    p->dtsed=p->S17*p->S13;
    
    if(p->S15==3)
    p->dtsed=p->S17*p->dt;
    }
    
    // ramp up
    if(p->S29==1)
    {
    p->dtsed = (p->S14*dx)/(fabs(maxvz)>1.0e-15?maxvz:1.0e-15);
    
    p->dtsed = MIN(p->dtsed,ramp_dt(p));
    }

    // flow time since the previous bed update (S 44 steps, S 46 seconds, ...), up to the end of this flow step: the
    // sediment step comes before simtime += dt. With simtime itself it was the length of the previous flow step, and
    // the bed did not take the exchange with the suspended load of this step where the time step varied
    const double tflow = p->simtime + p->dt;
    double dtflow = (simtime_last>=0.0 && tflow>simtime_last) ? tflow-simtime_last : p->dt;
    simtime_last = tflow;

    // suspended load of NHFLOW (S 12, S 62 1): the time of its solves since then, the current step included
    if(s->edtime>0.0)
    dtflow = s->edtime;

    dtflow = pgc->timesync(dtflow);
    
    // S 15 4: morphological factor S 17 on the flow time since the last bed update
    // (S 15 3 uses the current flow step only: with S 44 > 1 the factor is S 17/S 44)
    if(p->S29==0 && p->S15==4)
    p->dtsed = p->S17*dtflow;
    
    // bed celerity (Roe-type estimate across each sediment face, only where |dz| > d50 so that
    // transport gradients over a flat bed do not produce spurious celerities)
    // Exner: dz/dt + S35/(1-n) * dqb/dx = 0  ->  celerity c = S35/(1-n) * dqb/dz
    // and the near-bed flow speed U = |(P,Q)|
    double cmax=0.0, cdx=0.0, umax=0.0;
    const double cfac = p->S35/(1.0-p->S24);
    celerity(p,s,nullptr,cmax,cdx,umax);

    // mesh refinement, multi-block grids: the other grids (amr_celerity, sflow_amr_sed.cpp, nhflow_amr_sed.cpp), so
    // that S 103 and S 104 give one dtsed for the whole hierarchy (before P9 only the grid of level 0 counted)
    cmax = MAX(cmax,amr_cmax);
    cdx = MAX(cdx,amr_cdx);
    umax = MAX(umax,amr_umax);

    cmax = pgc->globalmax(cmax);
    cdx = pgc->globalmax(cdx);
    umax = pgc->globalmax(umax);
    
    // bed celerity limit (S103>0): dtsed <= S103 * dx/c
    if(p->S103>0.0 && cdx>1.0e-20)
    p->dtsed = MIN(p->dtsed, p->S103/cdx);
    
    // morphological acceleration limit (S104>0): the bed forms move relative to the flow at most
    // at S104 times the near-bed flow speed, c*dtsed/dtflow <= S104*U; the error of the
    // morphological acceleration is of the order of this ratio (validation case 02)
    if(p->S104>0.0 && cmax>1.0e-20 && umax>1.0e-20)
    p->dtsed = MIN(p->dtsed, p->S104*umax*dtflow/cmax);

    // the slope terms are an explicit diffusion of the bed (slope_rate): S 86, -qb/f dz/dn, and S 85 1, -1.3 qb dz/ds:
    // dtsed <= 0.4/(S35/(1-n) max(K/dx^2)), K = qb/f(theta) and 1.6*1.3 qb (0.25 for S 85 1)
    if(p->S86>0 || p->S85==1)
    {
    const double rate = pgc->globalmax(MAX(bend_rate,amr_bendrate));
    if(rate>1.0e-20)
    p->dtsed = MIN(p->dtsed, 0.4/(cfac*rate));
    }
    
    // S 105: ramp of the morphological factor over S 105 seconds of flow time after the sediment start, so that the
    // bed responds gradually instead of switching on at the full factor under fully developed waves
    if(p->S105>0.0)
    p->dtsed *= ramp_morph(p);
    
    p->dtsed=pgc->timesync(p->dtsed);
    
    // effective morphological factor and bed celerity / flow speed
    morfac = p->S35*p->dtsed/MAX(dtflow,1.0e-20);
    c_U = umax>1.0e-20 ? cmax*p->dtsed/(MAX(dtflow,1.0e-20)*umax) : 0.0;
    c_dx = cdx*p->dtsed;
    cu_warn(p);
    
    maxdh=p->dtsed*maxvz;
	
	if(p->mpirank==0)
	cout<<p->mpirank<<" max_vz: "<<setprecision(4)<<maxvz<<" max_dh: "<<setprecision(4)<<maxdh<<" dtsed: "<<setprecision(4)<<p->dtsed
        <<" morph. factor: "<<setprecision(4)<<morfac<<" c/U: "<<setprecision(3)<<c_U<<" bed CFL: "<<c_dx<<endl;
}

double sediment_exner::ramp_dt(lexer *p)
{
    double f=1.0;
    double dt=p->S13;

    if(p->sedtime>=p->S29_ts && p->sedtime<p->S29_te)
    {
    f = (p->sedtime-p->S29_ts)/(p->S29_te-p->S29_ts);
    
    dt = (1.0-f)*p->S29_dts + f*p->S29_dte;
    }

    if(p->sedtime<p->S29_ts)
    dt=p->S29_dts;
    
    if(p->sedtime>p->S29_te)
    dt=p->S29_dte;

    return dt;
}

// S 105: factor sin^2(pi/2 min(1, (t - t0)/S105)) on dtsed, i.e. on the morphological factor; t0 is the start of the
// sediment transport: S 45 (S 41 2), S 47 wave periods (S 41 3), 0 otherwise (S 41 1 starts after S 43 steps)
double sediment_exner::ramp_morph(lexer *p)
{
    double t0 = 0.0;
    
    if(p->S41==2)
    t0 = p->S45;
    
    if(p->S41==3)
    t0 = p->S47*p->wT;
    
    double f = (p->simtime-t0)/p->S105;
    f = MAX(0.0,MIN(1.0,f));
    
    return pow(sin(0.5*PI*f),2.0);
}

// ---- curvilinear grid (G 50): the functions above with the geometry of sediment_curv.h

void sediment_exner::timestep_curv(lexer* p, ghostcell *pgc, sediment_fdm *s)
{
    double dx=1.0e8;
	maxvz=maxdh=0.0;
    
    
    dx = -sed_rows_max(p,-dx,[&](int i0, int i1)
    {
    double dx=1.0e8;
    SEDROWS
    {
        if(p->geo_curv==1)
        {
        dx = MIN(dx,sediment_curv::width(p,1,i,j));
        dx = MIN(dx,sediment_curv::width(p,2,i,j));
        }
        else
        if(p->j_dir==1 && p->knoy>1)
        {
        dx = MIN(dx,p->DXN[IP]);
        dx = MIN(dx,p->DYN[JP]);
        }
        
        if(p->j_dir==0 || p->knoy==1)
        dx = MIN(dx,p->DXN[IP]);
    }
    return -dx;
    });
    
	maxvz = sed_rows_max(p,maxvz,[&](int i0, int i1)
	{
	double m=0.0;
	SEDROWS
	m = MAX(fabs(s->vz(i,j)),m);
	return m;
	});

	maxvz=pgc->globalmax(maxvz);
    
    // mesh refinement, multi-block grids: the other grids (sediment_exner_amr.cpp)
    if(amr_maxvz>0.0)
    maxvz = MAX(maxvz,amr_maxvz);
    if(amr_mindx>0.0)
    dx = MIN(dx,amr_mindx);
    
    // multi-fraction bed: fastest single fraction (set in start_mixture, 0 otherwise)
    maxvz = MAX(maxvz,maxvz_k);
    maxvz_k = 0.0;
	
    // 
    if(p->S29==0)
    {
	if(p->S15==0)
    p->dtsed=p->S17*MIN(p->S13, (p->S14*dx)/(fabs(maxvz)>1.0e-15?maxvz:1.0e-15));

    if(p->S15==1)
    p->dtsed=MIN(p->S17*p->dt, (p->S14*dx)/(fabs(maxvz)>1.0e-15?maxvz:1.0e-15));
    
    if(p->S15==2)
    p->dtsed=p->S17*p->S13;
    
    if(p->S15==3)
    p->dtsed=p->S17*p->dt;
    }
    
    // ramp up
    if(p->S29==1)
    {
    p->dtsed = (p->S14*dx)/(fabs(maxvz)>1.0e-15?maxvz:1.0e-15);
    
    p->dtsed = MIN(p->dtsed,ramp_dt(p));
    }

    // flow time since the previous bed update (S 44 steps, S 46 seconds, ...), up to the end of this flow step: the
    // sediment step comes before simtime += dt. With simtime itself it was the length of the previous flow step, and
    // the bed did not take the exchange with the suspended load of this step where the time step varied
    const double tflow = p->simtime + p->dt;
    double dtflow = (simtime_last>=0.0 && tflow>simtime_last) ? tflow-simtime_last : p->dt;
    simtime_last = tflow;

    // suspended load of NHFLOW (S 12, S 62 1): the time of its solves since then, the current step included
    if(s->edtime>0.0)
    dtflow = s->edtime;

    dtflow = pgc->timesync(dtflow);
    
    // S 15 4: morphological factor S 17 on the flow time since the last bed update
    // (S 15 3 uses the current flow step only: with S 44 > 1 the factor is S 17/S 44)
    if(p->S29==0 && p->S15==4)
    p->dtsed = p->S17*dtflow;
    
    // bed celerity (Roe-type estimate across each sediment face, only where |dz| > d50 so that
    // transport gradients over a flat bed do not produce spurious celerities)
    // Exner: dz/dt + S35/(1-n) * dqb/dx = 0  ->  celerity c = S35/(1-n) * dqb/dz
    // and the near-bed flow speed U = |(P,Q)|
    double cmax=0.0, cdx=0.0, umax=0.0;
    const double cfac = p->S35/(1.0-p->S24);
    celerity(p,s,nullptr,cmax,cdx,umax);

    // mesh refinement, multi-block grids: the other grids (amr_celerity, sflow_amr_sed.cpp, nhflow_amr_sed.cpp), so
    // that S 103 and S 104 give one dtsed for the whole hierarchy (before P9 only the grid of level 0 counted)
    cmax = MAX(cmax,amr_cmax);
    cdx = MAX(cdx,amr_cdx);
    umax = MAX(umax,amr_umax);

    cmax = pgc->globalmax(cmax);
    cdx = pgc->globalmax(cdx);
    umax = pgc->globalmax(umax);
    
    // bed celerity limit (S103>0): dtsed <= S103 * dx/c
    if(p->S103>0.0 && cdx>1.0e-20)
    p->dtsed = MIN(p->dtsed, p->S103/cdx);
    
    // morphological acceleration limit (S104>0): the bed forms move relative to the flow at most
    // at S104 times the near-bed flow speed, c*dtsed/dtflow <= S104*U; the error of the
    // morphological acceleration is of the order of this ratio (validation case 02)
    if(p->S104>0.0 && cmax>1.0e-20 && umax>1.0e-20)
    p->dtsed = MIN(p->dtsed, p->S104*umax*dtflow/cmax);

    // the slope terms are an explicit diffusion of the bed (slope_rate): S 86, -qb/f dz/dn, and S 85 1, -1.3 qb dz/ds:
    // dtsed <= 0.4/(S35/(1-n) max(K/dx^2)), K = qb/f(theta) and 1.6*1.3 qb (0.25 for S 85 1)
    if(p->S86>0 || p->S85==1)
    {
    const double rate = pgc->globalmax(MAX(bend_rate,amr_bendrate));
    if(rate>1.0e-20)
    p->dtsed = MIN(p->dtsed, 0.4/(cfac*rate));
    }
    
    // S 105: ramp of the morphological factor over S 105 seconds of flow time after the sediment start, so that the
    // bed responds gradually instead of switching on at the full factor under fully developed waves
    if(p->S105>0.0)
    p->dtsed *= ramp_morph(p);
    
    p->dtsed=pgc->timesync(p->dtsed);
    
    // effective morphological factor and bed celerity / flow speed
    morfac = p->S35*p->dtsed/MAX(dtflow,1.0e-20);
    c_U = umax>1.0e-20 ? cmax*p->dtsed/(MAX(dtflow,1.0e-20)*umax) : 0.0;
    c_dx = cdx*p->dtsed;
    cu_warn(p);
    
    maxdh=p->dtsed*maxvz;
	
	if(p->mpirank==0)
	cout<<p->mpirank<<" max_vz: "<<setprecision(4)<<maxvz<<" max_dh: "<<setprecision(4)<<maxdh<<" dtsed: "<<setprecision(4)<<p->dtsed
        <<" morph. factor: "<<setprecision(4)<<morfac<<" c/U: "<<setprecision(3)<<c_U<<" bed CFL: "<<c_dx<<endl;
}

// the bed celerity of the grid (rank-local maxima; Roe-type estimate across each face of two sediment cells, only where
// |dz| > d50 so that transport gradients over a flat bed give no celerity): c = S35/(1-n) |dqb|/|dz|, c/dx, and the
// near-bed flow speed |(P,Q)|.  Every face of an own cell to an erodible cell of the domain (bend_open: the cells around a
// patch or block from the flags of their source, outside the domain closed), from both sides, so that the faces of the
// interfaces of a multi-block grid count as in one block; mask (mesh refinement): the cells with mask > 0.5 only
void sediment_exner::celerity(lexer *p, sediment_fdm *s, slice *mask, double &cmax, double &cdx, double &umax)
{
    const double dzmin = MAX(p->S20,1.0e-10);
    const double cfac = p->S35/(1.0-p->S24);
    const bool ydir = (p->j_dir==1 && p->gknoy>1);

    std::mutex mt;

    sed_rows(p,[&](int i0, int i1)
    {
    double c=0.0, cd=0.0, um=0.0;

    auto face = [&](int i, int j, int a, int b, double dl)
    {
        if(!bend_open(p,a,b) || (mask!=nullptr && (*mask)(a,b)<0.5))
        return;
        const double dz = fabs(s->bedzh(a,b)-s->bedzh(i,j));
        const double dq = fabs(s->qb(a,b)-s->qb(i,j));
        if(dz>dzmin)
        {
        c = MAX(c, cfac*dq/dz);
        cd = MAX(cd, cfac*dq/(dz*dl));
        }
    };

    SEDROWS
    if(mask==nullptr || (*mask)(i,j)>0.5)
    {
        face(i,j,i+1,j,p->geo_curv==1 ? sediment_curv::dist(p,i,j,1,0) : p->DXP[IP]);
        face(i,j,i-1,j,p->geo_curv==1 ? sediment_curv::dist(p,i-1,j,1,0) : p->DXP[IM1]);

        if(ydir)
        {
        face(i,j,i,j+1,p->geo_curv==1 ? sediment_curv::dist(p,i,j,0,1) : p->DYP[JP]);
        face(i,j,i,j-1,p->geo_curv==1 ? sediment_curv::dist(p,i,j-1,0,1) : p->DYP[JM1]);
        }

        um = MAX(um, sqrt(s->P(i,j)*s->P(i,j) + s->Q(i,j)*s->Q(i,j)));
    }

    std::lock_guard<std::mutex> l(mt);
    cmax = MAX(cmax,c);
    cdx = MAX(cdx,cd);
    umax = MAX(umax,um);
    });
}

// the morphological acceleration beyond its range: the bed moves faster than the flow (c/U > 2, c the bed celerity times
// the morphological factor), once per run and only without the limits S 103 / S 104.  In the LFM bend (t9) MF 100 gives
// c/U 3 - 38 and bed waves that run upstream through the inflow reach in every variant (S 95 1, S 95 2, S 64); MF 10
// c/U 0.15.  The log only, the results stay the same.  From c/U 0.2 or a bed Courant number c dtsed/dx of 0.5 on a
// first warning: short waves of the bed grow long before c/U = 2.  In a flume of 1 m/s with 2.5 cm cells, 0.3 mm sand and
// S 85 0 the bed was smooth with dtsed 0.5 s (c dtsed/dx 0.03) and in waves of 5 mm with 2 s and 5 s (0.1, 0.25), the flow
// has no time to follow the bed; the default S 13 of 10 s is a morphological factor of 100 - 2000 there.
void sediment_exner::cu_warn(lexer *p)
{
    if(p->S103>0.0 || p->S104>0.0)
    return;

    if(cu_warned==0 && (c_U>0.2 || c_dx>0.5))
    {
    cu_warned = 1;
    if(p->mpirank==0)
    cout<<"!!! sediment time step: bed celerity / flow speed c/U = "<<setprecision(3)<<c_U<<", bed Courant number = "<<c_dx
        <<": short waves of the bed can grow; lower S 13, S 17 or S 35, or limit dtsed with S 103 (0.1) and S 104 (0.05) !!!"<<endl;
    }

    if(cu_warned<2 && c_U>2.0)
    {
    cu_warned = 2;
    if(p->mpirank==0)
    cout<<"!!! S 35: the bed moves faster than the flow (bed celerity x morphological factor / flow speed c/U = "
        <<setprecision(3)<<c_U<<" > 2): the morphological acceleration is beyond its range; lower S 35 or limit dtsed with "
        <<"S 104 (e.g. 0.05) or S 103 !!!"<<endl;
    }
}
