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
#include"ckpt_pack.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"topo_relax.h"
#include"sediment_fou.h"
#include"sediment_cds.h"
#include"sediment_cds_hj.h"
#include"sediment_wenoflux.h"
#include"sediment_weno_hj.h"
#include"sflow_bicgstab.h"
#include"sediment_mixture.h"
#include"sediment_inflow.h"
#include<math.h>

sediment_exner::sediment_exner(lexer* p, ghostcell* pgc) : q0(p),xvec(p),rhsvec(p),M(p),qbx(p),qby(p),qbn(p),cxn(p),cyn(p),bK(p),btd(p),bu(p),bv(p),bz(p),bg(p),fr1(p),fr2(p),lagfix(p),lagval(p),Ie(p),Isp(p),qse(p),qsn(p),qbb(p),lss(p),lsa(p)
{
    p_S95 = p->S95;
    noneq_ini=0;
    
    SLICEBASELOOP
    {
    Isp(i,j) = qsn(i,j) = Ie(i,j) = qse(i,j) = qbb(i,j) = lss(i,j) = lsa(i,j) = lagfix(i,j) = lagval(i,j) = 0.0;
    }

	if(p->S50==1)
	gcval_topo=151;

	if(p->S50==2)
	gcval_topo=152;

	if(p->S50==3)
	gcval_topo=153;
	
	if(p->S50==4)
	gcval_topo=154;
    
    
    rhosed=p->S22;
    rhowat=p->W1;
    g=9.81;
    d50=p->S20;
    
    Ls = p->S20;
    
    frac_k = -1;
    
    prelax = new topo_relax(p);
    
    if(p->S32==1)
    pdx = new sediment_fou(p);
    
    if(p->S32==2)
    pdx = new sediment_cds(p);
    
    if(p->S32==3)
    pdx = new sediment_cds_hj(p);
    
    if(p->S32==4)
    pdx = new sediment_wenoflux(p);
    
    if(p->S32==5)
    pdx = new sediment_weno_hj(p);
    
    psolv = new sflow_bicgstab(p,pgc);
}

sediment_exner::~sediment_exner()
{
    delete prelax;
    delete pdx;
    delete static_cast<sflow_bicgstab*>(psolv);
}

void sediment_exner::start(lexer* p, ghostcell* pgc, sediment_fdm *s)
{   
    // multi-fraction bed
    if(s->pmix!=nullptr)
    {
    start_mixture(p,pgc,s);
    return;
    }
    
    // eq.
    if(p->S33==0)
    sed_rows(p,[&](int i0, int i1)
    {
    SEDROWS
    s->qb(i,j)=s->qbe(i,j);
    });
    
    // non-eq.
    if(p->S33>0)
    non_equillibrium_solve(p,pgc,s); 
    
    // S 64: the suspended part, relaxed (sediment_exner_lag.cpp)
    susp_split(p,pgc,s);
    
    qb_clear(p,s);
    
    pgc->gcsl_start4(p,s->qb,1);
    
    // bed load supply at the inflow (S 129)
    qb_inflow(p,s,-1);
    
    // suspended qs
    if(p->S62==2)
    susp_qs(p,pgc,s);
    
    // Exner
    if(p->S31==1)
    topovel1(p,pgc,s);
    
    if(p->S31==2)
    topovel2(p,pgc,s);
    
    if(p->S31==3)
    topovel3(p,pgc,s);
    
    if(p->S100>0)
	filter(p,pgc,s,s->vz,p->S100,p->S101);

	
    // Bedch
    timestep(p,pgc,s);
    

    sed_rows(p,[&](int i0, int i1)
    {
    SEDROWS
    s->dh(i,j) = p->dtsed*s->vz(i,j);
    });
    
    // NHFLOW: deposit the suspended sediment of columns that fell dry
    dry_deposit(p,s);

	
    sed_rows(p,[&](int i0, int i1)
    {
	SEDROWS
    s->bedzh(i,j) += s->dh(i,j);
    });

	pgc->gcsl_start4(p,s->bedzh,1);
}


void sediment_exner::start_RK(lexer* p, ghostcell* pgc, sediment_fdm *s)
{   
    // eq.
    if(p->S33==0)
    SEDSLICELOOP
    s->qb(i,j)=s->qbe(i,j);
    
    // non-eq.
    if(p->S33>0)
    non_equillibrium_solve(p,pgc,s); 
    
    // S 64: the suspended part, relaxed (sediment_exner_lag.cpp)
    susp_split(p,pgc,s);
    
    qb_clear(p,s);
    
    pgc->gcsl_start4(p,s->qb,1);
    
    // bed load supply at the inflow (S 129)
    qb_inflow(p,s,-1);
    
    // suspended qs
    if(p->S62==2)
    susp_qs(p,pgc,s);
    
    // Exner
    if(p->S31==1)
    topovel1(p,pgc,s);
    
    if(p->S31==2)
    topovel2(p,pgc,s);
    
    if(p->S31==3)
    topovel3(p,pgc,s);
    
    if(p->S100>0)
	filter(p,pgc,s,s->vz,p->S100,p->S101);

	
    // Bedch
    timestep(p,pgc,s);

    //SEDSLICELOOP
}
















void sediment_exner::start_mixture(lexer* p, ghostcell* pgc, sediment_fdm *s)
{
    sediment_mixture *m = s->pmix;
    
    m->exner_begin(p,pgc,s);
    
    // the bed diffusion of the slope terms (time step): the sum over the fractions, bend_prep sets that of one fraction
    double rate_sum=0.0;

    for(int q=0;q<m->nf;++q)
    {
        // qbe, shields parameters and grain size of fraction q
        m->load_fraction(p,pgc,s,q);
        
        // fraction of the suspended load exchange (distributed with the active layer composition) and of the
        // bed load supply at the inflow
        frac_k = q;
        
        SLICELOOP4
        s->qbe(i,j) = (*m->qbe_k[q])(i,j)*m->fac(i,j);
        
        pgc->gcsl_start4(p,s->qbe,1);
        
        // eq.
        if(p->S33==0)
        SEDSLICELOOP
        s->qb(i,j)=s->qbe(i,j);
        
        // non-eq., relaxation state per fraction
        if(p->S33>0)
        {
            SLICELOOP4
            qbn(i,j) = (*m->qbn_k[q])(i,j);
            
            noneq_ini = m->noneq_ini_k[q];
            
            non_equillibrium_solve(p,pgc,s);
            
            SLICELOOP4
            (*m->qbn_k[q])(i,j) = qbn(i,j);
            
            m->noneq_ini_k[q] = noneq_ini;
        }
        
        qb_clear(p,s);
        
        pgc->gcsl_start4(p,s->qb,1);
        
        // bed load supply at the inflow (S 129), fraction q of S 51
        qb_inflow(p,s,q);
        
        if(p->S62==2)
        susp_qs(p,pgc,s);
        
        SLICELOOP4
        s->vz(i,j) = 0.0;
        
        // Exner
        if(p->S31==1)
        topovel1(p,pgc,s);
        
        if(p->S31==2)
        topovel2(p,pgc,s);
        
        if(p->S31==3)
        topovel3(p,pgc,s);
        
        if(p->S100>0)
        filter(p,pgc,s,s->vz,p->S100,p->S101);
        
        SLICELOOP4
        {
        (*m->vz_k[q])(i,j) = s->vz(i,j);
        (*m->qb_k[q])(i,j) = s->qb(i,j);
        }

        rate_sum += bend_rate;
    }
    
    frac_k = -1;
    bend_rate = rate_sum;
    
    m->exner_end(p,pgc,s);
    
    // total
    SLICELOOP4
    {
    s->vz(i,j) = 0.0;
    s->qb(i,j) = 0.0;
    
        for(int q=0;q<m->nf;++q)
        {
        s->vz(i,j) += (*m->vz_k[q])(i,j);
        s->qb(i,j) += (*m->qb_k[q])(i,j);
        }
    }
    
    pgc->gcsl_start4(p,s->vz,1);
    pgc->gcsl_start4(p,s->qb,1);
    
    // time step: in sorting zones the total vz ~ 0 while the fractions change fast
    maxvz_k=0.0;
    SEDSLICELOOP
    for(int q=0;q<m->nf;++q)
    maxvz_k = MAX(maxvz_k,fabs((*m->vz_k[q])(i,j)));
    
    maxvz_k = pgc->globalmax(maxvz_k);
    
    // Bedch
    timestep(p,pgc,s);
    
    SEDSLICELOOP
    s->dh(i,j) = p->dtsed*s->vz(i,j);
    
    // sorting: active layer and substrate
    for(int q=0;q<m->nf;++q)
    SLICELOOP4
    (*m->dh_k[q])(i,j) = p->dtsed*(*m->vz_k[q])(i,j);
    
    // NHFLOW: suspended sediment of columns that fell dry, distributed with the active layer
    // composition like the suspended exchange (susp_ED)
    if(p->A10==5 && p->S12>0)
    SEDSLICELOOP
    for(int q=0;q<m->nf;++q)
    (*m->dh_k[q])(i,j) += (*m->F[q])(i,j)*morfac*s->dryd(i,j)/(1.0-p->S24);
    
    dry_deposit(p,s);
    
    SEDSLICELOOP
    s->bedzh(i,j) += s->dh(i,j);
    
	pgc->gcsl_start4(p,s->bedzh,1);
    
    m->bedchange(p,pgc,s,m->dh_k);
}

void sediment_exner::qb_clear(lexer *p, sediment_fdm *s)
{
    // no bedload outside the sediment cells: s->qb is only written on SEDSLICELOOP, stale values
    // in cells that stopped being sediment cells were read as upwind neighbours (and, with a
    // multi-fraction bed, summed nf times per step)
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    if(p->flagslice4[IJ]<0 || p->DFBED[IJ]<0)
    s->qb(i,j) = 0.0;
    });
}

void sediment_exner::qb_inflow(lexer *p, sediment_fdm *s, int frac)
{
    qb_inflow(p,s,frac,s->qb);
}

// the same for the bed load of the non-equilibrium solve (qbn): the supply is its upwind value at the inflow
void sediment_exner::qb_inflow(lexer *p, sediment_fdm *s, int frac, slice4 &qf)
{
    // S 129 1, 2: the bed load of the inflow ghost cells, the import of the first cells through the faces where the
    // flow enters the domain (the Exner fluxes take the upwind value); qb < 0 or S 129 0: zero gradient as before
    if(s->pinflow==nullptr || !s->pinflow->bedload_on())
    return;
    
    double qin = s->pinflow->qb(p);
    
    if(qin<0.0)
    return;
    
    // graded bed: the fractions F_a,k of S 51
    if(frac>=0)
    {
    double sum=0.0;
    for(int q=0; q<p->S51; ++q)
    sum += MAX(p->S51_fa[q],0.0);
    
    qin *= (sum>0.0) ? MAX(p->S51_fa[frac],0.0)/sum : 0.0;
    }
    
    if(p->origin_i==0)
    for(j=0; j<p->knoy; ++j)
    if(p->flagslice4[(0-p->imin)*p->jmax + (j-p->jmin)]>0 && s->P(-1,j)>0.0)
    qf(-1,j) = qf(-2,j) = qf(-3,j) = qin;
    
    if(p->origin_i+p->knox==p->gknox)
    for(j=0; j<p->knoy; ++j)
    if(p->flagslice4[(p->knox-1-p->imin)*p->jmax + (j-p->jmin)]>0 && s->P(p->knox-1,j)<0.0)
    qf(p->knox,j) = qf(p->knox+1,j) = qf(p->knox+2,j) = qin;
    
    if(p->j_dir==1 && p->origin_j==0)
    for(i=0; i<p->knox; ++i)
    if(p->flagslice4[(i-p->imin)*p->jmax + (0-p->jmin)]>0 && s->Q(i,-1)>0.0)
    qf(i,-1) = qf(i,-2) = qf(i,-3) = qin;
    
    if(p->j_dir==1 && p->origin_j+p->knoy==p->gknoy)
    for(i=0; i<p->knox; ++i)
    if(p->flagslice4[(i-p->imin)*p->jmax + (p->knoy-1-p->jmin)]>0 && s->Q(i,p->knoy-1)<0.0)
    qf(i,p->knoy) = qf(i,p->knoy+1) = qf(i,p->knoy+2) = qin;
}

// S 31 2: the Exner fluxes are taken from the flux vector qbx, qby of the cells, whose inflow ghost cells
// held the vector of the first cell (zero gradient): the supply of S 129 set in s->qb (qb_inflow) never
// entered the domain. The supply enters normal to the edge.
void sediment_exner::qb_inflow_vec(lexer *p, sediment_fdm *s)
{
    if(s->pinflow==nullptr || !s->pinflow->bedload_on() || s->pinflow->qb(p)<0.0)
    return;
    
    if(p->origin_i==0)
    for(j=0; j<p->knoy; ++j)
    if(p->flagslice4[(0-p->imin)*p->jmax + (j-p->jmin)]>0 && s->P(-1,j)>0.0)
    for(int q=1; q<=3; ++q)
    {
    qbx(-q,j) = s->qb(-1,j);
    qby(-q,j) = 0.0;
    }
    
    if(p->origin_i+p->knox==p->gknox)
    for(j=0; j<p->knoy; ++j)
    if(p->flagslice4[(p->knox-1-p->imin)*p->jmax + (j-p->jmin)]>0 && s->P(p->knox-1,j)<0.0)
    for(int q=0; q<3; ++q)
    {
    qbx(p->knox+q,j) = -s->qb(p->knox,j);
    qby(p->knox+q,j) = 0.0;
    }
    
    if(p->j_dir==1 && p->origin_j==0)
    for(i=0; i<p->knox; ++i)
    if(p->flagslice4[(i-p->imin)*p->jmax + (0-p->jmin)]>0 && s->Q(i,-1)>0.0)
    for(int q=1; q<=3; ++q)
    {
    qbx(i,-q) = 0.0;
    qby(i,-q) = s->qb(i,-1);
    }
    
    if(p->j_dir==1 && p->origin_j+p->knoy==p->gknoy)
    for(i=0; i<p->knox; ++i)
    if(p->flagslice4[(i-p->imin)*p->jmax + (p->knoy-1-p->jmin)]>0 && s->Q(i,p->knoy-1)<0.0)
    for(int q=0; q<3; ++q)
    {
    qbx(i,p->knoy+q) = 0.0;
    qby(i,p->knoy+q) = -s->qb(i,p->knoy);
    }
}

void sediment_exner::dry_deposit(lexer *p, sediment_fdm *s)
{
    // NHFLOW: the suspended sediment of columns that fell dry since the last bed update
    // (nhflow_suspended_IM1::drysave) is deposited as bed change dh. Columns without an
    // erodible bed (DFBED<0, solids) never exchange with the bed, their dryd is discarded
    // instead of growing without limit.
    // The deposit takes the morphological factor of this bed update (S 35, S 17, S 105; timestep()), as the pick-up
    // and the settling of the wet columns do: without it the bed lost the share 1 - 1/factor of the sediment of
    // every column that fell dry (swash zone).
    if(p->A10!=5 || p->S12==0)
    return;
    
    SEDSLICELOOP
    {
    s->dh(i,j) += morfac*s->dryd(i,j)/(1.0-p->S24);
    s->dryd(i,j) = 0.0;
    }
    
    SLICEBASELOOP
    if(p->flagslice4[IJ]<0 || p->DFBED[IJ]<0)
    s->dryd(i,j) = 0.0;
}

// checkpoints (P 48, I 45): the scalars of the bed update kept over the steps (the slices are in the
// registry of the grid, ckpt_registry.h)
void sediment_exner::ckpt_state(std::vector<double> &v) const
{
    ckpt_put w{v};
    w.i(noneq_ini); w.i(spiral_ini); w.i(susp_ini); w.i(lag_print);
    for(double x : {lag_d0,lag_f0,lag_d[0],lag_d[1],lag_d[2],lag_f[0],lag_f[1],lag_f[2],
                    dtsed0,maxvz_k,simtime_last,morfac,c_U,bend_rate,amr_bendrate})
    w.d(x);
}

void sediment_exner::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    ckpt_get r{v};
    r.k = k;
    r.i(noneq_ini); r.i(spiral_ini); r.i(susp_ini); r.i(lag_print);
    for(double *x : {&lag_d0,&lag_f0,&lag_d[0],&lag_d[1],&lag_d[2],&lag_f[0],&lag_f[1],&lag_f[2],
                     &dtsed0,&maxvz_k,&simtime_last,&morfac,&c_U,&bend_rate,&amr_bendrate})
    r.d(*x);
    k = r.k;
}
