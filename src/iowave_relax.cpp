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

#include"iowave.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"host_threads.h"

void iowave::u_relax(lexer *p, fdm *a, ghostcell *pgc, field& uvel)
{
    starttime=pgc->timer();
    
    if(!velpre_valid)
    wavegen_precalc_relax_vel(p,pgc);
    
    count=0;
    
    if(!zc_built) zonecol_build(p);
    ZULOOP
    {
        dg = distgen(p);    
        db = distbeach(p);
        
        phival = 0.5*(a->phi(i,j,k)+a->phi(i+1,j,k));

        if(phival>=-psi)
		{
		H=1.0;
		G=1.0;
		}

		if(phival<-epsi)
		{
		H=0.0;
		G=0.0;
		}

		if(phival>=-epsi && phival<-psi)
		{
		H=0.5*(1.0 + phival/epsi + (1.0/PI)*sin((PI*phival)/epsi));
		G=H;
		}
        

            if(phival>=0.0)
            {
                if(p->pos_z()<=p->phimean)
                z=-(fabs(p->phimean-p->pos_z()));
		
                if(p->pos_z()>p->phimean)
                z=(fabs(p->phimean-p->pos_z()));
            }
        
            if(phival<0.0)
                z = 0.5*(eta(i,j)+eta(i+1,j));
        
        
        //PLIC version
		
		// Wave Generation
		if(p->B98==2 && u_switch==1)
        {
            // Zone 1
            if(dg<1.0e20)
            {
            uvel(i,j,k) = (1.0-relax1_wg(i,j))*ramp(p)*uval[count] * H + relax1_wg(i,j)*H*uvel(i,j,k) + (1.0-G)*uvel(i,j,k);
            uvel(i,j,k) += (1.0-relax1_wg(i,j))*ramp(p)*p->W50*(1.0-H) + relax1_wg(i,j)*(1.0-H) *p->W50;
            ++count;
            }
		}
		
		// Numerical Beach
        if(p->B99==1||p->B99==2||beach_relax==1)
		{
            // Zone 2; B 97 1: waves on a current, the water relaxed to the inflow current Ui instead of to rest
            if(db<1.0e19)
            {
            if(p->B97==1)
            uvel(i,j,k) = relax1_nb(i,j)*uvel(i,j,k) + (1.0-relax1_nb(i,j))*ramp(p)*p->Ui*H;
            else
            uvel(i,j,k) = relax1_nb(i,j)*uvel(i,j,k);
            }
        }
    
    }
    p->wavecalctime+=pgc->timer()-starttime;
}

void iowave::v_relax(lexer *p, fdm *a, ghostcell *pgc, field& vvel)
{
    starttime=pgc->timer();
    
    if(!velpre_valid)
    wavegen_precalc_relax_vel(p,pgc);
    
    count=0;
    if(!zc_built) zonecol_build(p);
    ZVLOOP
    {
        dg = distgen(p);    
        db = distbeach(p);
        
        phival = 0.5*(a->phi(i,j,k)+a->phi(i,j+1,k));

        if(phival>=-psi)
		{
		H=1.0;
		G=1.0;
		}

		if(phival<-epsi)
		{
		H=0.0;
		G=0.0;
		}

		if(phival>=-epsi && phival<-psi)
		{
		H=0.5*(1.0 + phival/epsi + (1.0/PI)*sin((PI*phival)/epsi));
		G=H;
		}


            if(phival>=0.0)
            {
                if(p->pos_z()<=p->phimean)
                z=-(fabs(p->phimean-p->pos_z()));
		
                if(p->pos_z()>p->phimean)
                z=(fabs(p->phimean-p->pos_z()));
            }
        
            if(phival<0.0)
                z = 0.5*(eta(i,j)+eta(i,j+1));
        
		// Wave Generation
		if(p->B98==2 && v_switch==1)
        {
            // Zone 1
            if(dg<1.0e20)
            {
            vvel(i,j,k) = (1.0-relax2_wg(i,j))*ramp(p)*vval[count] * H + relax2_wg(i,j)*H*vvel(i,j,k) + (1.0-G)*vvel(i,j,k);
            ++count;
            }
		}
		
		// Numerical Beach
		if(p->B99==1||p->B99==2||beach_relax==1)
		{	
            // Zone 2
            if(db<1.0e20)
            vvel(i,j,k) = relax2_nb(i,j)*vvel(i,j,k);
        }
    
    }
    p->wavecalctime+=pgc->timer()-starttime;
}

void iowave::w_relax(lexer *p, fdm *a, ghostcell *pgc, field& wvel)
{
    starttime=pgc->timer();
    
    if(!velpre_valid)
    wavegen_precalc_relax_vel(p,pgc);
    
    count=0;
    if(!zc_built) zonecol_build(p);
    ZWLOOP
    {
        dg = distgen(p);    
        db = distbeach(p);
        

        phival = 0.5*(a->phi(i,j,k)+a->phi(i,j,k+1));

        if(phival>=-psi)
		{
		H=1.0;
		G=1.0;
		}

		if(phival<-epsi)
		{
		H=0.0;
		G=0.0;
		}
		

		if(phival>=-epsi && phival<-psi)
		{
		H=0.5*(1.0 + phival/epsi + (1.0/PI)*sin((PI*phival)/epsi));
		G=H;
		}
		
        if(phival>=0.0)

		
            if(phival>=0.0)
            {
                if(p->pos_z()<=p->phimean)
                z=-(fabs(p->phimean-p->pos3_z()));
		
                if(p->pos_z()>p->phimean)
                z=(fabs(p->phimean-p->pos3_z()));
            }
        
            if(phival<0.0)
            z = eta(i,j);
        

		// Wave Generation
		if(p->B98==2 && w_switch==1)
        {
            // Zone 1
            if(dg<1.0e20)
            {
            wvel(i,j,k) = (1.0-relax4_wg(i,j)) * ramp(p)* wval[count] * H + relax4_wg(i,j)*H*wvel(i,j,k) + (1.0-G)*wvel(i,j,k);
            ++count;
            }

		}
		
		// Numerical Beach
        if(p->B99==1||p->B99==2||beach_relax==1)
		{
            // Zone 2
            if(db<1.0e20)
            wvel(i,j,k) = relax4_nb(i,j)*wvel(i,j,k);
        }
    
    }
    p->wavecalctime+=pgc->timer()-starttime;
}


void iowave::p_relax(lexer *p, fdm *a, ghostcell *pgc, field& press)
{
    starttime=pgc->timer();
    
    if(!zc_built) zonecol_build(p);
    
    // Numerical Beach, Zone 2: by columns, the distance and the factor are those of the column
    if(p->B99==1||p->B99==2||beach_relax==1)
    {
        const bool curv = (p->G502!=0);     // z of the point is not that of its layer
        const double g = fabs(p->W22);
        const double *zp = p->ZP + marge;
        
        // the caches of the distances
        if(dbcache==nullptr)
        dist_cache_build(p);
        
        auto part = [&](int n0, int n1)
        {
            for(int n=n0; n<n1; ++n)
            {
                const int ic = zc_i[size_t(n)], jc = zc_j[size_t(n)];
                const long ij = long(ic-p->imin)*p->jmax + (jc-p->jmin);
                
                if(!(dbcache[ij]<1.0e20))
                continue;
                
                const long q = ij*p->kmax - p->kmin;
                const double rn = relax4_nb.V[ij];
                double *pr = press.V + q;
                const double *ro = a->ro.V + q;
                const int *fl = p->flag4 + q;
                
                for(int kc=0; kc<p->knoz; ++kc)
                if(fl[kc]>0)
                {
                const double zc = curv ? (i=ic, j=jc, k=kc, p->pos_z()) : zp[kc];
                pr[kc] = (1.0-rn)*((p->phimean - zc)*ro[kc]*g) + rn*pr[kc];
                }
            }
        };
        
        // in threads (N 60 on one rank); with G 50 2 pos_z() goes by i, j, k
        if(curv)
        part(0,int(zc_i.size()));
        
        else
        host_par_if(int(zc_i.size()),long(zc_i.size())*p->knoz,part);
    }
    
p->wavecalctime+=pgc->timer()-starttime;		
}

void iowave::phi_relax(lexer *p, ghostcell *pgc, field& f)
{
    starttime=pgc->timer();
    
    if(!zc_built) zonecol_build(p);
    const double rmp = ramp(p);
    const bool curv = (p->G502!=0);     // z of the point is not that of its layer
    const double *zp = p->ZP + marge;
    
    // the level of the wave by columns (wavegen_precalc_relax), or the value of every cell (lsval)
    const bool bycol = (zc_level.size()==zc_i.size());
    
    // the caches of the distances
    if(dgcache==nullptr || dbcache==nullptr)
    dist_cache_build(p);
    
    count=0;
    
    // by columns: the distances and the factors are those of the column
    auto part = [&](int n0, int n1)
    {
        for(int n=n0; n<n1; ++n)
        {
            const int ic = zc_i[size_t(n)], jc = zc_j[size_t(n)];
            const long ij = long(ic-p->imin)*p->jmax + (jc-p->jmin);
            
            const bool gen = (p->B98==2 && h_switch==1 && dgcache[ij]<1.0e20);
            // every beach zone (B 99 1 / 2, B 107, B 520 method 2), as the velocities
            const bool beach = ((p->B99==1||p->B99==2||beach_relax==1) && dbcache[ij]<1.0e20);
            
            if(!gen && !beach)
            continue;
            
            const long q = ij*p->kmax - p->kmin;
            const double rw = relax4_wg.V[ij];
            const double rn = relax4_nb.V[ij];
            const double et = eta.V[ij];
            const double level = (gen && bycol) ? zc_level[size_t(n)] : 0.0;
            double *fc = f.V + q;
            const int *fl = p->flag4 + q;
            
            for(int kc=0; kc<p->knoz; ++kc)
            if(fl[kc]>0)
            {
                const double zc = curv ? (i=ic, j=jc, k=kc, p->pos_z()) : zp[kc];
                
                // Wave Generation, Zone 1
                // the ramp (B 101) acts on the wave elevation only: lsval = eta + phimean - z
                if(gen)
                {
                const double lsv = bycol ? level-zc : lsval[count++];
                fc[kc] = (1.0-rw)*(lsv - (1.0-rmp)*et) + rw*fc[kc];
                }
                
                // Numerical Beach, Zone 2
                if(beach)
                fc[kc] = (1.0-rn) * (p->phimean-zc) + rn*fc[kc];
            }
        }
    };
    
    // in threads (N 60 on one rank) where no column needs what the one before it counted
    if(curv || !bycol)
    part(0,int(zc_i.size()));
    
    else
    host_par_if(int(zc_i.size()),long(zc_i.size())*p->knoz,part);
    
    p->wavecalctime+=pgc->timer()-starttime;
}

void iowave::vof_relax(lexer *p, fdm* a, ghostcell *pgc, field& f)
{
    
    starttime=pgc->timer();
    
    // free surface height of each column, absolute z (as eta + phimean): the top face of the
    // highest fluid cell minus the air of the fluid cells below it. Before, sum(f dz) from k = 0
    // was the water depth above the bottom of the domain, wrong with z_min != 0 and when solid
    // cells (bed, structure) below the surface held vof. Solid cells are skipped; air above a
    // solid (a deck in the zone) is not expected. Local to the rank: a rank below the surface
    // gets its top face, one above it its bottom face, both give f = 1 / 0 there as they should.
    SLICELOOP4
    {
        double ztop=-1.0e20, air=0.0;
        genheight(i,j)=0.0;
        KLOOP
        PCHECK
        {
            ztop = MAX(ztop, p->pos_z()+0.5*p->DZN[KP]);
            air += (1.0-f(i,j,k))*p->DZN[KP];
        }
        vofheight(i,j) = ztop>-1.0e19 ? ztop-air : p->phimean;
    }
    count=0;
    
    SLICELOOP4
    {
    dg = distgen(p);
    db = distbeach(p);
    
    if(dg<1.0e20)
    genheight(i,j) = (1.0-relax4_wg(i,j))*(ramp(p)*eta(i,j) + p->phimean) + relax4_wg(i,j)*vofheight(i,j);
    
    else if (db<1.0e20)
    genheight(i,j) = (1.0-relax4_nb(i,j))*p->phimean + relax4_nb(i,j)*vofheight(i,j);
    
    else
    genheight(i,j)=vofheight(i,j);
    }
    
    pgc->gcsl_start4(p,genheight,1);
    
    if(!zc_built) zonecol_build(p);
    ZLOOP
    {
        dg = distgen(p);
        db = distbeach(p);

        // Wave Generation
        if(p->B98==2 && h_switch==1)
        {
            // Zone 1
            if(dg<1.0e20)
            {
            if(p->pos_z()+0.5*p->DZN[KP]<=genheight(i,j))
            f(i,j,k)=1.0;
            
            else if(p->pos_z()-0.5*p->DZN[KP]>=genheight(i,j))
            f(i,j,k)=0.0;
            
            else
            {
                    f(i,j,k)=(genheight(i,j)-(p->pos_z()-0.5*p->DZN[KP]))/p->DZN[KP];
            }
            
            ++count;
            }
        }
            
    }
    
    // Numerical Beach
    // The column keeps its water as it is (a broken wave: jet, splash-up, entrained air) and only the
    // difference to the relaxed height is added or taken away: added from the bed upwards into the
    // cells with room, taken away from the top downwards. Writing the whole column anew from its height
    // moved the water of a broken wave within one time step at the start of the beach, where the
    // relaxation factor is 1. Every beach zone (B 99 1 / 2, B 107, B 520 method 2), as the velocities.
    if(p->B99==1||p->B99==2||beach_relax==1)
    SLICELOOP4
    {
        db = distbeach(p);
        
        if(db<1.0e20)
        {
        double dh = genheight(i,j) - vofheight(i,j);
        
            if(dh>0.0)
            for(k=0; k<p->knoz && dh>0.0; ++k)
            PCHECK
            {
            const double add = MIN((1.0-f(i,j,k))*p->DZN[KP],dh);
            
                if(add>0.0)
                {
                f(i,j,k) += add/p->DZN[KP];
                dh -= add;
                }
            }
            
            if(dh<0.0)
            {
            dh = -dh;
            
            for(k=p->knoz-1; k>=0 && dh>0.0; --k)
            PCHECK
            {
            const double rem = MIN(f(i,j,k)*p->DZN[KP],dh);
            
                if(rem>0.0)
                {
                f(i,j,k) -= rem/p->DZN[KP];
                dh -= rem;
                }
            }
            }
        }
    }
    
    p->wavecalctime+=pgc->timer()-starttime;

}

void iowave::turb_relax(lexer *p, fdm *a, ghostcell *pgc, field &f)
{
    starttime=pgc->timer();
    
    if(!zc_built) zonecol_build(p);
    ZLOOP
    {
        dg = distgen(p);    
        db = distbeach(p);

        phival = -a->phi(i,j,k);

        if(phival>=-psi)
		 H=1.0;
         
		if(phival<-epsi)
		H=0.0;

		if(phival>=-epsi && phival<-psi)
		H=0.5*(1.0 + phival/epsi + (1.0/PI)*sin((PI*phival)/epsi));        

		// Wave Generation
		if(p->B98==2 && u_switch==1)
        {
            // Zone 1
            if(dg<1.0e20)
            f(i,j,k) = relax4_wg(i,j)*f(i,j,k);// + (1.0-H)*f(i,j,k);
		}
    }
    
    p->wavecalctime+=pgc->timer()-starttime;
}

