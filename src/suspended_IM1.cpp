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

#include"suspended_IM1.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"convection.h"
#include"diffusion.h"
#include"ioflow.h"
#include"solver.h"
#include"sediment_fdm.h"
#include"ckpt_registry.h"

suspended_IM1::suspended_IM1(lexer* p) : concn(p),wvel(p),uvel(p),vvel(p),ED(p),RT(p)
{
	gcval_susp=60;

    SLICEBASELOOP
    ED(i,j)=RT(i,j)=0.0;

    acc[0]=0.0;
    ckid = ckpt_registry::add_raw(p,acc,1,false);
}

suspended_IM1::~suspended_IM1()
{
    ckpt_registry::remove(ckid);
}

void suspended_IM1::start(fdm* a, lexer* p, convection* pconvec, diffusion* pdiff, solver* psolv, ghostcell* pgc, ioflow* pflow, sediment_fdm *s)
{
    starttime=pgc->timer();
    clearrhs(p,a);
    fill_wvel(p,a,pgc,s);
    fill_facevel(p,a);
    pconvec->start(p,a,a->conc,4,uvel,vvel,wvel);
	pdiff->idiff_scalar(p,a,pgc,psolv,a->conc,a->eddyv,1.0,1.0);
	suspsource(p,a,a->conc,s);
	timesource(p,a,a->conc);
    bcsusp_start(p,a,pgc,s,a->conc);
	psolv->start(p,a,pgc,a->conc,a->rhsvec,4);
	sedfsf(p,a,a->conc);
	pgc->start4(p,a->conc,gcval_susp);
    fillconc(p,a,pgc,s);
    exchange_sum(p,a,s);
	p->susptime=pgc->timer()-starttime;
	p->suspiter=p->solveriter;
	if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"suspiter: "<<p->suspiter<<"  susptime: "<<setprecision(3)<<p->susptime<<endl;
}

void suspended_IM1::timesource(lexer* p, fdm* a, field& fn)
{
    int count=0;

    LOOP
    {
        a->M.p[count]+= 1.0/p->dt;

        a->rhsvec.V[count] += a->L(i,j,k) + a->conc(i,j,k)/p->dt;

	++count;
    }
}

void suspended_IM1::ctimesave(lexer *p, fdm* a)
{
    LOOP
    concn(i,j,k)=a->conc(i,j,k);
}

void suspended_IM1::fill_wvel(lexer *p, fdm* a, ghostcell *pgc, sediment_fdm *s)
{
    double ws_eff,nval,Re_p;
    
    Re_p = s->ws*p->S20/p->W2;
    nval = (4.7 + 0.41*pow(Re_p,0.75))/(1 + 0.175*pow(Re_p,0.75));
    
    WLOOP
    {
    
    ws_eff = s->ws * pow(MAX(1.0 - a->conc(i,j,k)/0.635, 0.0), nval);
    wvel(i,j,k) = a->w(i,j,k) - ws_eff;
    }
    
    pgc->start3(p,wvel,12);
}

// a face of a flow cell to the cell (ii,jj,kk) is closed for the concentration
bool suspended_IM1::closed(lexer *p, fdm *a, int ii, int jj, int kk)
{
    // walls at the bottom, top and the y sides of the domain (in- and outflow in x stay open)
    if((kk<0 && p->nb5<0 && p->periodic3==0) || (kk>=p->knoz && p->nb6<0 && p->periodic3==0))
    return true;
    
    if(p->j_dir==1 && ((jj<0 && p->nb3<0 && p->periodic2==0) || (jj>=p->knoy && p->nb2<0 && p->periodic2==0)))
    return true;
    
    // bed, solid bodies, air above the free surface
    return a->topo(ii,jj,kk)<0.0 || (p->solidread>0 && a->solid(ii,jj,kk)<0.0) || a->phi(ii,jj,kk)<0.0;
}

// face velocities of the convection: a->u, a->v and w - w_s (fill_wvel), zero at the closed faces.
// The convection then has no flux through a closed face, whatever its face flux is: the 3D face flux
// D 11 2 (flux_face_CDS2) has no vertical flux next to a solid or the bed, the 2D one and D 11 1 have.
// bcsusp_start took the settling flux of the bed face out of the diagonal as if it were always there:
// in 3D with D 11 2 it was taken out twice, the deposition w_s c_1 of the first cell above the bed
// stayed in the water while the bed received it (Exner, CPM hybrid Q 58 3 and 4), and sediment was made.
void suspended_IM1::fill_facevel(lexer *p, fdm *a)
{
    const long long N = (long long)p->imax*p->jmax*p->kmax;
    
    for(long long m=0;m<N;++m)
    {
        uvel.V[m] = a->u.V[m];
        vvel.V[m] = a->v.V[m];
    }
    
    LOOP
    {
        if(closed(p,a,i-1,j,k))
        uvel(i-1,j,k) = 0.0;
        
        if(closed(p,a,i+1,j,k))
        uvel(i,j,k) = 0.0;
        
        if(p->j_dir==1 && closed(p,a,i,j-1,k))
        vvel(i,j-1,k) = 0.0;
        
        if(p->j_dir==1 && closed(p,a,i,j+1,k))
        vvel(i,j,k) = 0.0;
        
        if(closed(p,a,i,j,k-1))
        wvel(i,j,k-1) = 0.0;
        
        if(closed(p,a,i,j,k+1))
        wvel(i,j,k) = 0.0;
    }
}

void suspended_IM1::suspsource(lexer* p,fdm* a,field& conc, sediment_fdm *s)
{    
    double zdist;
    
    count=0;
    LOOP
    {
        // exchange with the bed only where the Exner equation applies it (DFBED>0, erodible window
        // S 71 - S 72) and in water: erosion into an air cell is deleted by sedfsf()
        if(p->DF[IJK]>0 && p->DFBED[IJ]>0 && p->XP[IP]>=p->S71 && p->XP[IP]<=p->S72 && a->phi(i,j,k)>=0.0)
        if(a->topo(i,j,k)>0.0 && a->topo(i,j,k-1)<0.0)
        {
        zdist = p->DZN[KP];
        
        a->rhsvec.V[count]  += (-s->ws)*(-s->cbe(i,j))/zdist;
        a->M.p[count] += (s->ws)/zdist;
        }
	++count;
    }
}

void suspended_IM1::bcsusp_start(lexer* p, fdm* a,ghostcell *pgc, sediment_fdm *s, field& conc)
{
    
    // The bed exchanges with the concentration only through suspsource (erosion w_s c_be, deposition
    // w_s c_1), which the Exner equation (susp_ED) and the CPM hybrid (Q 58 3, 4) apply to the bed.
    // The faces to the cells of the bed (topo < 0), of solid bodies, to the air and to the walls of the
    // domain are closed: no settling, convective or diffusive flux; in- and outflow boundaries stay open.
    // With the bed face open, the deposition left the water a second time by settling through the face,
    // and the bed never received it: most of the sand eroded into suspension was lost (pipeline scour:
    // 73-91 %). Above a fixed, non-erodible bed (no exchange) the sand stays in suspension.
    // The convection has no flux through a closed face (fill_facevel: zero face velocity), here the
    // diffusion term of the face is taken out of the diagonal.
    
        n=0;
        LOOP
        {
            if(closed(p,a,i-1,j,k))
            {
            a->M.p[n] += a->M.s[n];
            a->M.s[n] = 0.0;
            }
            
            if(closed(p,a,i+1,j,k))
            {
            a->M.p[n] += a->M.n[n];
            a->M.n[n] = 0.0;
            }
            
            if(p->j_dir==1 && closed(p,a,i,j-1,k))
            {
            a->M.p[n] += a->M.e[n];
            a->M.e[n] = 0.0;
            }
            
            if(p->j_dir==1 && closed(p,a,i,j+1,k))
            {
            a->M.p[n] += a->M.w[n];
            a->M.w[n] = 0.0;
            }
            
            if(closed(p,a,i,j,k-1))
            {
            a->M.p[n] += a->M.b[n];
            a->M.b[n] = 0.0;
            }
            
            if(closed(p,a,i,j,k+1))
            {
            a->M.p[n] += a->M.t[n];
            a->M.t[n] = 0.0;
            }
            
            if(p->flag4[Im1JK]<0 || (p->flagsf4[IJK]>0 && p->flagsf4[Im1JK]<0))
            {
            a->rhsvec.V[n] -= a->M.s[n]*conc(i-1,j,k);
            a->M.s[n] = 0.0;
            }
            
            if(p->flag4[Ip1JK]<0 || (p->flagsf4[IJK]>0 && p->flagsf4[Ip1JK]<0))
            {
            a->rhsvec.V[n] -= a->M.n[n]*conc(i+1,j,k);
            a->M.n[n] = 0.0;
            }
            
            if((p->flag4[IJm1K]<0 || (p->flagsf4[IJK]>0 && p->flagsf4[IJm1K]<0)) && p->j_dir==1)
            {
            a->rhsvec.V[n] -= a->M.e[n]*conc(i,j-1,k);
            a->M.e[n] = 0.0;
            }
            
            if((p->flag4[IJp1K]<0 || (p->flagsf4[IJK]>0 && p->flagsf4[IJp1K]<0)) && p->j_dir==1)
            {
            a->rhsvec.V[n] -= a->M.w[n]*conc(i,j+1,k);
            a->M.w[n] = 0.0;
            }
            
            if(p->flag4[IJKm1]<0 || (p->flagsf4[IJK]>0 && p->flagsf4[IJKm1]<0))
            {
            a->rhsvec.V[n] -= a->M.b[n]*conc(i,j,k-1);
            a->M.b[n] = 0.0;
            }
            
            if(p->flag4[IJKp1]<0 || (p->flagsf4[IJK]>0 && p->flagsf4[IJKp1]<0))
            {
            a->rhsvec.V[n] -= a->M.t[n]*conc(i,j,k+1);
            a->M.t[n] = 0.0;
            }

        ++n;
        }
        
        
        n=0;
        BASELOOP
        {
            if(p->flagsf4[IJK]<0)
            {
            a->M.p[n] = 1.0;

            a->M.n[n] = 0.0;
            a->M.s[n] = 0.0;

            a->M.w[n] = 0.0;
            a->M.e[n] = 0.0;

            a->M.t[n] = 0.0;
            a->M.b[n] = 0.0;
            
            a->rhsvec.V[n] = 0.0;
            }
        ++n;
        }
}

void suspended_IM1::fillconc(lexer* p, fdm* a, ghostcell *pgc, sediment_fdm *s)
{
    // near-bed concentration of the first fluid cell above the bed (s->bedk), the cell of the
    // bed exchange in suspsource(). (The loop over the solid-forcing cells gcdf4 kept the last
    // entry of each column: next to structures and walls a cell high up the structure.)
    // The reference concentration cbe is given at the same cell centre (bedconc_VR), so cb is the
    // cell value; S 61 2 (Rouse transfer to z = 2 d50) would compare two different levels.
    SLICELOOP4
    {
    s->cb(i,j) = 0.0;
    
    k = s->bedk(i,j);
    
    if(k>=0 && k<p->knoz)
    if(a->phi(i,j,k)>=0.0)
    s->cb(i,j) = MAX(a->conc(i,j,k),0.0);
    }
    
    pgc->gcsl_start4(p,s->cb,1);
}

void suspended_IM1::sedfsf(lexer* p,fdm* a,field& conc)
{
    LOOP
    if(a->phi(i,j,k)<0.0)
    conc(i,j,k)=0.0;
}

void suspended_IM1::clearrhs(lexer* p, fdm* a)
{
    n=0;
    LOOP
    {
    a->M.p[n] = 0.0;

    a->M.n[n] = 0.0;
    a->M.s[n] = 0.0;

    a->M.w[n] = 0.0;
    a->M.e[n] = 0.0;

    a->M.t[n] = 0.0;
    a->M.b[n] = 0.0;
            
    a->rhsvec.V[n] = 0.0;
    a->L(i,j,k)=0.0;
    
	++n;
    }
}

// The water exchanges with the bed in every flow step (suspsource), the bed is updated every S 44 steps (default 10),
// S 46 seconds or S 48 wave periods. The Exner equation took the rate of the moment of the bed update, with the reference
// concentration of the new sediment step, for the whole interval: the bed and the suspended load drifted apart (7 % of the
// suspended volume with S 44 10, 38 % with S 46 0.1 in a closed tank). As in NHFLOW and SFLOW the bed now takes the sum of
// what the water exchanged: with S 15 4 (or S 15 3, S 44 1), S 17 1 and S 35 1 the sediment is conserved.
void suspended_IM1::exchange_sum(lexer *p, fdm *a, sediment_fdm *s)
{
    if(p->S62!=1 || !sediment_fdm::started(p))
    return;

    // the cells of suspsource
    LOOP
    if(p->DF[IJK]>0 && p->DFBED[IJ]>0 && p->XP[IP]>=p->S71 && p->XP[IP]<=p->S72 && a->phi(i,j,k)>=0.0)
    if(a->topo(i,j,k)>0.0 && a->topo(i,j,k-1)<0.0)
    ED(i,j) += s->ws*(s->cbe(i,j) - a->conc(i,j,k))*p->dt;

    acc[0] += p->dt;
}

void suspended_IM1::bed_rate(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    s->edrate = nullptr;

    if(acc[0]<=0.0)
    return;

    SLICELOOP4
    RT(i,j) = ED(i,j)/acc[0];

    pgc->gcsl_start4(p,RT,1);

    s->edrate = &RT;
}

void suspended_IM1::bed_done(lexer *p, sediment_fdm *s)
{
    SLICEBASELOOP
    ED(i,j) = 0.0;

    acc[0] = 0.0;
    s->edrate = nullptr;
}
