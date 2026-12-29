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

#include "fnpf_fsfbc_wd.h"
#include "lexer.h"
#include "fdm_fnpf.h"
#include "ghostcell.h"
#include "fnpf_coastline.h"

void fnpf_fsfbc_wd::coast_cache(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    cz3.clear(); cz4.clear(); cz5.clear(); czdry.clear();
    
    // fac = 1 here (only used when !(I30>=1 && count==0)), so the bands and
    // factors are exactly those of the loops below
    SLICELOOP4
    {
        const double cl = c->coastline(i,j);
        
        if(cl>=0.0)
        {
            if(cl<dist3) cz3.push_back({i,j,rb3(p,cl)});
            if(cl<dist4) cz4.push_back({i,j,rb4(p,cl)});
            if(cl<dist5) cz5.push_back({i,j,rb5(p,cl)});
        }
        
        if(cl<0.0)
        czdry.push_back({i,j,0.0});
    }
    
    if(coast_absorbs(p))
    coast_absorb_ini(p,c,pgc);
    else if(p->A418_Hs>0.0 && p->mpirank==0)
    cout<<"!!! A 418 is ignored: it needs a linear run (A 314 1) with A 310 3 or 4, A 343 1, A 347 1, a coast band (A 342) and no G 1 !!!"<<endl;
    
    cz_built=true;
}

// The absorbing shore of a linear run (A 314 1, static coastline, band A 341 or A 342; RK3 and RK4 without mesh
// refinement). The factors rb3, rb4 act once per stage, whatever the time step, and with one or two cells in the band they
// go from 1 to 0 within a cell: eta = Fi = 0 there is a wall that reflects. Here eta and Fi decay at the same rate gam(x),
// d(eta,Fi)/dt = ... - gam (eta,Fi): with equal rates a long wave enters the band without reflection. The rate falls
// linearly from the shore to the edge of the band of the width D, with the local long-wave speed,
//    gam = 2 B sqrt(g h)/D (1 - x/D),  B = integral gam/sqrt(g h) dx = 2:
// a wave that runs up to the shore and back keeps exp(-2 B) = 2 % of its height.
// A grid carries a wave only down to the depth hc = (omega dx/2)^2/g, where it turns back, and the band has to take it before
// that: x counts from there, x = cl - xc with xc = cl hc/h, the distance of hc from the shore on a plane slope (cl: the
// distance of the cell). omega is the middle of the range of the run. The band ends A 341 or A 342 from the shore, but at
// least four cells from the shore and three from hc; not wider, since it also takes the waves that pass an island.
// Validation SEASTATE/validation/102: plane slopes and a conical island.
//
// A 418 Hs Tp: the shore reflects a part of the waves. Reflected over incoming height after Battjes (1974),
//    Kr = min(1, 0.1 xi^2),  xi = tan(beta)/sqrt(Hs/L0),  L0 = g Tp^2/(2 pi).
// The band leaves exp(-2 B) of the height, so B = -ln(Kr)/2, at most 2: a flat shore absorbs as without the key, a steep one on
// which the waves do not break reflects as without a band. tan(beta) is the mean slope from the cell to the nearest dry cell, of
// the height zd, so that cliffs and quays in the bed reflect by themselves. One Kr for all frequencies of the run. Validation 104.
bool fnpf_fsfbc_wd::coast_absorbs(lexer *p) const
{
    return p->A314==1 && p->A343==1 && p->A347==1 && p->A326<=0.0 && dist3>0.0 && (p->A310==3 || p->A310==4)
        && p->G1==0 && p->amr_patch==0;
}

void fnpf_fsfbc_wd::coast_absorb_ini(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    const bool part = p->A418_Hs>0.0 && p->A418_Tp>0.0;
    double kr=0.0, num=0.0;
    const double g = fabs(p->W22);
    const double dx = p->j_dir==0 ? p->DXD : 0.5*(p->DXD+p->DYD);
    // the depth below which the grid does not carry the waves
    const double om = p->ww_e>0.0 ? 0.5*(p->ww_s + p->ww_e) : p->ww;
    const double hc = pow(0.5*om*dx,2.0)/g;

    czabs.clear();

    // the bed of the nearest dry cell over the still water, handed on from cell to cell through the band
    slice4 zd(p),zn(p);

    if(part)
    {
        const double none = -1.0e10;

        SLICELOOP4
        zd(i,j) = c->coastline(i,j)<0.0 ? c->bed(i,j) - p->wd : none;

        pgc->gcsl_start4(p,zd,50);

        for(int qn=0; qn<int(MAX(dist3,8.0*dx)/dx)+2; ++qn)
        {
            SLICELOOP4
            {
                zn(i,j) = zd(i,j);
                double cm = 1.0e10;

                if(zd(i,j)<=none)
                for(int n=0; n<4; ++n)
                {
                    const int ii = i + (n==0) - (n==1);
                    const int jj = j + ((n==2) - (n==3))*p->j_dir;

                    if(zd(ii,jj)>none && c->coastline(ii,jj)<cm)
                    {
                        cm = c->coastline(ii,jj);
                        zn(i,j) = zd(ii,jj);
                    }
                }
            }

            SLICELOOP4
            zd(i,j) = zn(i,j);

            pgc->gcsl_start4(p,zd,50);
        }
    }

    SLICELOOP4
    {
        const double cl = c->coastline(i,j);
        const double h = MAX(p->wd - c->bed(i,j),c->wd_criterion);
        const double xc = cl*MIN(hc/h,1.0);
        const double x = cl - xc;
        const double D = MAX(MAX(dist3,4.0*dx) - xc,3.0*dx);

        if(cl<0.0 || x>=D)
        continue;

        double B = 2.0;

        if(part)
        {
            // cl ends at the face between the wet and the dry cell
            const double tanb = (h + MAX(zd(i,j),0.0))/(MAX(cl,0.5*dx) + 0.5*dx);
            const double xi = tanb*sqrt(0.5*g/PI/p->A418_Hs)*p->A418_Tp;
            const double Kr = MIN(0.1*xi*xi,1.0);
            // the cells inside of hc take from the wave as well: the integral over all of the band is B (1 + xc/D)^2
            B = MIN(-0.5*log(MAX(Kr,1.0e-6))/pow(1.0 + xc/D,2.0),2.0);

            if(cl<1.01*dx)
            {
                kr += Kr;
                num += 1.0;
            }
        }

        czabs.push_back({i,j,2.0*B*sqrt(g*h)/D*(1.0 - x/D)});
    }

    if(part)
    {
        kr = pgc->globalsum(kr);
        num = MAX(pgc->globalsum(num),1.0);
    }

    if(p->mpirank==0)
    cout<<"FNPF linear run: absorbing shore, band "<<MAX(dist3,4.0*dx)<<" m, at least "<<3.0*dx<<" m from the depth of "<<hc<<" m"<<endl;

    if(p->mpirank==0 && part)
    cout<<"FNPF linear run: the shore reflects by its slope (A 418, Hs "<<p->A418_Hs<<" m, Tp "<<p->A418_Tp<<" s): on average "<<kr/num<<" of the height"<<endl;
}

void fnpf_fsfbc_wd::coastline_eta(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f)
{
    // A343 2 (full runup/rundown): no coastline damping. Dry cells are held
    // by wetdry_dynamic, dry columns get Fi=0 from the Laplace solve, Fz=0
    // from fsfwvel and U=V=W=0 from velcalc_sig
    if(p->A343==2)
    return;
    
    double fac=1.0;

    if((p->A347==1 || p->A347==2) && coast_cached(p))
    {
        if(!cz_built) coast_cache(p,c,pgc);
        
        coast_ref_update(p,c);
        
        if(coast_absorbs(p))
        {
            for(const coast_cell &q : czabs)
            f(q.i,q.j) /= 1.0 + coast_alpha*p->dt*q.r;

            return;
        }
        
        for(const coast_cell &q : cz3)
        {
            i=q.i; j=q.j;
            
            // A343 3: temporarily dry cells are held by wetdry, not relaxed
            if(p->A343==3 && p->wet[IJ]==0)
            continue;
            
            if(p->A326>0.0)
            f(i,j) = q.r*f(i,j) + (1.0-q.r)*eta_ref(i,j);
            else
            f(i,j) = q.r*f(i,j);
        }
        
        return;
    }

    if(p->A347==1 || p->A347==2)
    SLICELOOP4
    {
        if(p->I30>=1 && p->count==0)
            fac=p->A349;

        if(c->coastline(i,j)>=0.0)
        {
            db = c->coastline(i,j);

            if(db<fac*dist3)
            {
                f(i,j) = rb3(p,db)*f(i,j);
            }
        }
    }
}

void fnpf_fsfbc_wd::coastline_fi(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f)
{
    // A343 2 (full runup/rundown): no coastline damping. Dry cells are held
    // by wetdry_dynamic, dry columns get Fi=0 from the Laplace solve, Fz=0
    // from fsfwvel and U=V=W=0 from velcalc_sig
    if(p->A343==2)
    return;
    
    double fac=1.0;

    if((p->A347==1 || p->A347==3) && coast_cached(p))
    {
        if(!cz_built) coast_cache(p,c,pgc);
        
        coast_ref_update(p,c);
        
        if(coast_absorbs(p))
        {
            for(const coast_cell &q : czabs)
            f(q.i,q.j) /= 1.0 + coast_alpha*p->dt*q.r;

            for(const coast_cell &q : czdry)
            f(q.i,q.j) = 0.0;

            return;
        }
        
        for(const coast_cell &q : cz4)
        {
            i=q.i; j=q.j;
            
            if(p->A343==3 && p->wet[IJ]==0)
            continue;
            
            if(p->A326>0.0)
            f(i,j) = q.r*f(i,j) + (1.0-q.r)*fi_ref(i,j);
            else
            f(i,j) = q.r*f(i,j);
        }
        
        if(p->A343>=1)
        for(const coast_cell &q : czdry)
        f(q.i,q.j) = 0.0;
        
        return;
    }

    if(p->A347==1 || p->A347==3 || (p->I30>=1 && p->count==0))
    SLICELOOP4
    {
        if(p->I30>=1 && p->count==0)
        fac=p->A349;

        if(c->coastline(i,j)>=0.0)
        {
            db = c->coastline(i,j);

            if(db<fac*dist4)
            {
                f(i,j) = rb4(p,db)*f(i,j);
            }
        }

        if(c->coastline(i,j)<0.0 && p->A343>=1)
            f(i,j)=0.0;
    }
}

void fnpf_fsfbc_wd::coastline_vel(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *F)
{
    // A343 2 (full runup/rundown): no coastline damping. Dry cells are held
    // by wetdry_dynamic, dry columns get Fi=0 from the Laplace solve, Fz=0
    // from fsfwvel and U=V=W=0 from velcalc_sig
    if(p->A343==2)
    return;
    
    double fac=1.0;

    if(coast_cached(p))
    {
        if(!cz_built) coast_cache(p,c,pgc);
        
        for(const coast_cell &q : cz5)
        {
            i=q.i; j=q.j;
            FKLOOP
            F[FIJK] = q.r*F[FIJK];
        }
        
        if(p->A343>=1)
        for(const coast_cell &q : czdry)
        {
            i=q.i; j=q.j;
            FKLOOP
            F[FIJK]=0.0;
        }
        
        return;
    }

    SLICELOOP4
    {
        if(p->I30>=1 && p->count==0)
        fac=p->A349;

        if(c->coastline(i,j)>=0.0)
        {
            db = c->coastline(i,j);

            if(db<fac*dist5)
            FKLOOP
            F[FIJK] = rb5(p,db)*F[FIJK];
        }

        if(c->coastline(i,j)<0.0 && p->A343>=1)
        FKLOOP
        F[FIJK]=0.0;
    }
}

// coastline_vel at the surface node only (the surface velocities Us, Vs, Ws): the same factors
void fnpf_fsfbc_wd::coastline_vel_sl(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &F)
{
    if(p->A343==2)
    return;
    
    double fac=1.0;
    
    if(coast_cached(p))
    {
        if(!cz_built) coast_cache(p,c,pgc);
        
        for(const coast_cell &q : cz5)
        {
            i=q.i; j=q.j;
            F(i,j) = q.r*F(i,j);
        }
        
        if(p->A343>=1)
        for(const coast_cell &q : czdry)
        {
            i=q.i; j=q.j;
            F(i,j)=0.0;
        }
        
        return;
    }
    
    SLICELOOP4
    {
        if(p->I30>=1 && p->count==0)
        fac=p->A349;
        
        if(c->coastline(i,j)>=0.0)
        {
            db = c->coastline(i,j);
            
            if(db<fac*dist5)
            F(i,j) = rb5(p,db)*F(i,j);
        }
        
        if(c->coastline(i,j)<0.0 && p->A343>=1)
        F(i,j)=0.0;
    }
}

void fnpf_fsfbc_wd::coastline_fi_ini(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f)
{
    // A343 2 (full runup/rundown): no coastline damping. Dry cells are held
    // by wetdry_dynamic, dry columns get Fi=0 from the Laplace solve, Fz=0
    // from fsfwvel and U=V=W=0 from velcalc_sig
    if(p->A343==2)
    return;
    
    double fac=1.0;

    if(p->A347==1 || p->A347==3 || (p->I30>=1 && p->count==0))
    FLOOP
    {
        if(p->I30>=1 && p->count==0)
        fac=p->A349;

        if(c->coastline(i,j)>=0.0)
        {
            db = c->coastline(i,j);

            if(db<fac*dist4)
            {
                c->Fi[FIJK] = rb4(p,db)*c->Fi[FIJK];
            }
        }

        if(c->coastline(i,j)<0.0 && p->A343>=1)
        c->Fi[FIJK]=0.0;
    }
}

void fnpf_fsfbc_wd::coastline_Fz(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &f)
{
    // A343 2 (full runup/rundown): no coastline damping. Dry cells are held
    // by wetdry_dynamic, dry columns get Fi=0 from the Laplace solve, Fz=0
    // from fsfwvel and U=V=W=0 from velcalc_sig
    if(p->A343==2)
    return;
    
    double fac=1.0;

    if(coast_cached(p))
    {
        if(!cz_built) coast_cache(p,c,pgc);
        
        // A 418: the waves run up to the shore with their own speed, without the factor on the vertical velocity
        if(!(p->A418_Hs>0.0 && coast_absorbs(p)))
        for(const coast_cell &q : cz5)
        f(q.i,q.j) = q.r*f(q.i,q.j);
        
        if(p->A343>=1)
        for(const coast_cell &q : czdry)
        f(q.i,q.j) = 0.0;
        
        return;
    }

    SLICELOOP4
    {
        if(p->I30>=1 && p->count==0)
        fac=p->A349;

        if(c->coastline(i,j)>=0.0)
        {
            db = c->coastline(i,j);

            if(db<fac*dist5)
            {
                f(i,j) = rb5(p,db)*f(i,j);
            }
        }

        if(c->coastline(i,j)<0.0 && p->A343>=1)
        f(i,j)=0.0;
    }
}

double fnpf_fsfbc_wd::rb3(lexer *p, double x)
{
    double r=0.0;
    double fac=1.0;

    if(p->I30>=1 && p->count==0)
    fac=p->A349;

    x=(fac*dist3-fabs(x))/(fac*dist3);
    x=MAX(x,0.0);

    r = 1.0 - (exp(pow(x,3.5))-1.0)/(EE-1.0);

    return r;
}

double fnpf_fsfbc_wd::rb4(lexer *p, double x)
{
    double r=0.0;
    double fac=1.0;

    if(p->I30>=1 && p->count==0)
    fac=p->A349;

    x=(fac*dist4-fabs(x))/(fac*dist4);
    x=MAX(x,0.0);

    r = 1.0 - (exp(pow(x,3.5))-1.0)/(EE-1.0);

    return r;
}

double fnpf_fsfbc_wd::rb5(lexer *p, double x)
{
    double r=0.0;
    double fac=1.0;

    if(p->I30>=1 && p->count==0)
    fac=p->A349;

    x=(fac*dist5-fabs(x))/(fac*dist5);
    x=MAX(x,0.0);

    r = 1.0 - (exp(pow(x,1.5))-1.0)/(EE-1.0);

    return r;
}

// A326 > 0: the coastline relaxation (A341/A342) relaxes eta and Fifsf to
// their running means over the time scale A326 instead of to 0. The waves are
// still absorbed, but the slow part is left alone: the Bernoulli drift of Fi
// under wave set-up (dFi/dt ~ -g*mean(eta)) and the set-up itself. Relaxing to
// 0 against that drift builds a Fi gradient across the band that grows
// linearly in time. Updated once per time step from the base state.
void fnpf_fsfbc_wd::coast_ref_update(lexer *p, fdm_fnpf *c)
{
    if(p->A326<=0.0 || p->count==ref_count)
    return;

    ref_count = p->count;

    const double w = MIN(1.0, p->dt/p->A326);

    for(const coast_cell &q : cz3)
    eta_ref(q.i,q.j) += w*(c->eta(q.i,q.j) - eta_ref(q.i,q.j));

    for(const coast_cell &q : cz4)
    fi_ref(q.i,q.j) += w*(c->Fifsf(q.i,q.j) - fi_ref(q.i,q.j));
}
