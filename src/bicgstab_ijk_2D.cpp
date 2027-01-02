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

#include"bicgstab_ijk_2D.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ckpt_registry.h"

bicgstab_ijk_2D::bicgstab_ijk_2D(lexer* p, fdm *a, ghostcell *pgc):epsi(1e-19)
{

    // calloc (Darray_lazy: no memory while a run does not call the solver), as bicgstab_ijk
    p->Darray_lazy(sj,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(rj,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(r0,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(vj,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(tj,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(pj,p->imax*p->jmax*p->kmax); 
    p->Darray_lazy(ph,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(sh,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(aii,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(lo,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(up,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(x,p->imax*p->jmax*p->kmax);
    p->Darray_lazy(rhs,p->imax*p->jmax*p->kmax);

    // checkpoints (P 48, I 45): the ghost cells of the work arrays carry over from one solve to the next
    for(double *w : {sj,rj,r0,vj,tj,pj,ph,sh,aii,x,rhs})
    ckids.push_back(ckpt_registry::add(p,'C',false,w,true));

}

bicgstab_ijk_2D::~bicgstab_ijk_2D()
{
    // the solver of a mesh-refinement patch is deleted with the patch (on level 0 it lives
    // for the whole run), as bicgstab_ijk
    for(auto id : ckids)
    ckpt_registry::remove(id);
    free(sj); free(rj); free(r0); free(vj); free(tj); free(pj);
    free(ph); free(sh); free(aii); free(x); free(rhs);
    free(lo); free(up);
}

void bicgstab_ijk_2D::start(lexer* p,fdm* a, ghostcell* pgc, field &f, vec& rhsvec, int var)
{
	p->preconiter=0;
    
	
	if(var==1)
    {
    flag = p->flag1;
    ulast=p->ulast;
    vlast=0;
    wlast=0;
    stop_crit=p->N43;
    }
	
	if(var==2)
    {
    flag = p->flag2;
    ulast=0;
    vlast=p->vlast;
    wlast=0;
    stop_crit=p->N43;
    }
	
	if(var==3)
    {
    flag = p->flag3;
    ulast=0;
    vlast=0;
    wlast=p->wlast;
    stop_crit=p->N43;
    }
	
	if(var==4||var==5)
    {
    flag = p->flag4;
    ulast=0;
    vlast=0;
    wlast=0;
    stop_crit=p->N44;
    }
    
    fillxvec(p,a,f,rhsvec);
	solve(p,pgc,rhsvec,a->M,var,p->solveriter,p->N46,stop_crit);
	
	finalize(p,a,f);
}

void bicgstab_ijk_2D::startf(lexer* p, ghostcell* pgc, field &f, vec& rhs, matrix_diag &M, int var)
{
    
}

void bicgstab_ijk_2D::startM(lexer* p, ghostcell* pgc, double *x, double *rhs, double *M, int var)
{
}

void bicgstab_ijk_2D::startF(lexer* p, ghostcell* pgc, double *f, vec& rhsvec, matrix_diag &M, int var)
{
    p->preconiter=0;
    
    flag = p->flag4;
    ulast=0;
    vlast=0;
    wlast=0;
    stop_crit=p->N43;
    
    fillxvecV(p,f,rhsvec);
	solve(p,pgc,rhsvec,M,var,p->solveriter,p->N46,stop_crit);
	
	finalizeV(p,f); 
}

void bicgstab_ijk_2D::startV(lexer* p, ghostcell* pgc, double *f, vec& rhsvec, matrix_diag &M, int var)
{
    p->preconiter=0;
    
    flag = p->flag4;
    ulast=0;
    vlast=0;
    wlast=0;
    stop_crit=p->N43;
    
    fillxvecV(p,f,rhsvec);
    line = (var==4);     // the columns as preconditioner (solver_rows.h)
	solve(p,pgc,rhsvec,M,var,p->solveriter,p->N46,stop_crit);
    line = false;
	
	finalizeV(p,f);    
}
	
void bicgstab_ijk_2D::solve(lexer* p, ghostcell* pgc, vec& rhsvec, matrix_diag &M, int var, int &solveriter, int maxiter, double stop_crit)
{
	solveriter=0;
	residual = 1.0e9;

	rows_make(p,M);

    if(line)
    solver_line_scale(rows,M,rhs,false);

	// -----------------
	precon_setup(p,pgc,M);
	// -----------------

 restart:
    r_j=norm_r0=0.0;	
	pgc->gcparaxijk_single(p,x,var);
        pgc->gc_periodic_ijk(p,x);
	
	matvec_axb(p,x,rj,M);
	
	ROWLOOP
	{
		r0[q]=pj[q]=rj[q];
		r_j += rj[q]*r0[q];
    }

    r_j=pgc->globalsum(r_j);
    norm_r0=sqrt(r_j);

    // N 43 is a residual per cell, for k, epsilon, omega and the concentration it can be met before anything is
    // solved.  The systems with the columns as preconditioner go on until the residual (here in the unit of the
    // solution, solver_line_scale) has also fallen to 1e-8 of the one at the start, or to the round-off of the
    // right-hand side: two or three iterations
    if(line && solveriter==0)
    {
    double norm_rhs=0.0;
    
	ROWLOOP
    norm_rhs += rhs[q]*rhs[q];
    
    norm_rhs = sqrt(pgc->globalsum(norm_rhs));
    
    stop_crit = MIN(stop_crit, MAX3(1.0e-8*norm_r0, 1.0e-14*norm_rhs, 1.0e-290)/double(p->cellnumtot));
    }

    if((residual>=stop_crit) && (solveriter<maxiter))
	{

	do{
	    sigma=0.0;
	    norm_vj=0.0;
	    norm_rj=0.0;
		
		// -------------------------
		precon_solve(p,pgc,ph,pj,M);
		pgc->gcparaxijk_single(p,ph,var);
        pgc->gc_periodic_ijk(p,ph);				
		// -------------------------
		
		matvec_std(p,ph,vj,M);
		
        {
        double sm[3] = {0.0,0.0,0.0};
        solver_run_sums<3>(rows,sm,[&](long q, double *s)
        {
			s[0] += vj[q]*r0[q];
			s[1] += vj[q]*vj[q];
			s[2] += rj[q]*rj[q];
        });

        pgc->globalsum(sm,3);
        sigma = sm[0];
        norm_vj = sqrt(sm[1]);
        norm_rj = sqrt(sm[2]);
        }

	    alpha=r_j/sigma;

	if(fabs(sigma) <= (1.0e-12*(norm_vj*norm_r0)))
	{	
		residual=res_calc(p,pgc,x,M);
		++solveriter;

		goto restart;
	}

    if((fabs(alpha)*norm_vj/(norm_rj==0?1.0e-15:norm_rj))<=0.08)
	{
		residual=res_calc(p,pgc,x,M);
		++solveriter;

		goto restart;
	}

		norm_sj=0.0;
		
        solver_run_sums<1>(rows,&norm_sj,[&](long q, double *s)
        {
		const double v = rj[q] - alpha*vj[q];
		sj[q] = v;
		s[0] += v*v;
        });

	    norm_sj=sqrt(pgc->globalsum(norm_sj));

    if(norm_sj>stop_crit)
	{
		// -------------------------
		precon_solve(p,pgc,sh,sj,M);
        pgc->gcparaxijk_single(p,sh,var);
        pgc->gc_periodic_ijk(p,sh);		
		// -------------------------

		matvec_std(p,sh,tj,M);
		
        {
        double sm[2] = {0.0,0.0};
        solver_run_sums<2>(rows,sm,[&](long q, double *s)
        {
		    s[0] += tj[q]*sj[q];
		    s[1] += tj[q]*tj[q];
        });

        pgc->globalsum(sm,2);
        w1 = sm[0];
        w2 = sm[1];
        }

		w=w1/(w2==0?1.0e-15:w2);

		r_j1=0.0;
		
        {
        double sm[2] = {0.0,0.0};
        solver_run_sums<2>(rows,sm,[&](long q, double *s)
        {
		x[q] += alpha*ph[q] + w*sh[q];
		const double r = sj[q]-w*tj[q];
		rj[q] = r;
		s[0] += r*r0[q];
		s[1] += r*r;
        });

        pgc->globalsum(sm,2);
        r_j1 = sm[0];
        residual = sm[1];
        }

		beta=alpha*r_j1/(w*r_j==0?1.0e-15:(w*r_j));
		
		ROWLOOP
		pj[q] = rj[q] + beta*(pj[q]-w*vj[q]);
	}


	if(norm_sj<=stop_crit)
	{
        double sm[2] = {0.0,0.0};
        solver_run_sums<2>(rows,sm,[&](long q, double *s)
        {
		x[q] += alpha*ph[q];
		const double r = sj[q];
		rj[q] = r;
		s[0] += r*r0[q];
		s[1] += r*r;
        });

        pgc->globalsum(sm,2);
        r_j1 = sm[0];
        residual = sm[1];
	}

	    r_j = r_j1 ;

	    residual = sqrt(residual)/double(p->cellnumtot);
		
	    ++solveriter;

	}while((residual>=stop_crit) && (solveriter<maxiter));

    } 

    // a residual that is not a number (non-finite entries of the matrix or of the right-hand side) ends the loop
    // above at once and the solution is returned as it was: say so (three times per solver object)
    if(residual!=residual && nan_warn<3)
    {
    ++nan_warn;
    
    if(p->mpirank==0)
    cout<<"!!! bicgstab (variable "<<var<<"): the residual is not a number, the matrix or the right-hand side has "
        <<"non-finite entries; the solution of this solve is left unchanged !!!"<<endl;
    }
		
	LOOP
	{
	ph[IJK]=0.0;
	sh[IJK]=0.0;
	}

}

// the rows of this solve (solver_rows.h), without those that are solved and have no neighbours
void bicgstab_ijk_2D::rows_make(lexer *p, matrix_diag &M)
{
    rows.clear();
    n=0;
    FLEXLOOP
    {
        const long q = IJK;
        const bool done = M.n[n]==0.0 && M.s[n]==0.0 && M.t[n]==0.0 && M.b[n]==0.0 && rhs[q]-M.p[n]*x[q]==0.0;

        if(!done)
        rows.add(q,n);

        ++n;
    }
}

void bicgstab_ijk_2D::matvec_axb(lexer *p, double *x, double *y, matrix_diag &M)
{
    const long si = (long)p->jmax*p->kmax;
	ROWLOOP
	{
	y[q]  = rhs[q]

			-(M.p[m]*x[q]
			+ M.n[m]*x[q+si] 
			+ M.s[m]*x[q-si]
			+ M.t[m]*x[q+1]
			+ M.b[m]*x[q-1]);
	}
}

void bicgstab_ijk_2D::matvec_std(lexer *p, double *x, double *y, matrix_diag &M)
{
    const long si = (long)p->jmax*p->kmax;

    for(const solver_run &rr : rows.r)
    {
        const int L = rr.len;
        const double *__restrict v = x+rr.q;
        const double *__restrict mp = M.p.data()+rr.n, *__restrict mn = M.n.data()+rr.n, *__restrict ms = M.s.data()+rr.n;
        const double *__restrict mt = M.t.data()+rr.n, *__restrict mb = M.b.data()+rr.n;
        double *__restrict o = y+rr.q;

        for(int q=0; q<L; ++q)
        o[q] = mp[q]*v[q] + mn[q]*v[q+si] + ms[q]*v[q-si] + mt[q]*v[q+1] + mb[q]*v[q-1];
    }
}

double bicgstab_ijk_2D::res_calc(lexer *p, ghostcell *pgc, double *x, matrix_diag &M)
{
    const long si = (long)p->jmax*p->kmax;
	double y;
	double resi=0.0;

	ROWLOOP
	{	
	y  = rhs[q]

		-(M.p[m]*x[q]
		+ M.n[m]*x[q+si] 
		+ M.s[m]*x[q-si]
		+ M.t[m]*x[q+1]
		+ M.b[m]*x[q-1]);

	resi+=y*y;
	}

	resi=sqrt(pgc->globalsum(resi));

	return resi/double(p->cellnumtot);	
}

void bicgstab_ijk_2D::precon_setup(lexer* p, ghostcell* pgc, matrix_diag &M)
{
    if(line)
    {
    solver_line_setup(rows,M,aii,lo,up);
    return;
    }

	ROWLOOP
    {
	aii[q]=-1.0/(M.p[m]+epsi);
    }
}

void bicgstab_ijk_2D::precon_solve(lexer* p, ghostcell* pgc, double *f, double *b, matrix_diag &M)
{
    if(line)
    {
    solver_line_solve(rows,f,b,aii,lo,up);
    return;
    }

	ROWLOOP
	f[q]=b[q]*aii[q];
}

void bicgstab_ijk_2D::fillxvec(lexer* p, fdm* a, field& f, vec &rhsvec)
{
    n=0;
	FLEXLOOP
	{
	x[IJK] = f(i,j,k);
        
    rhs[IJK] = rhsvec.V[n];

    ++n;
    }
}


void bicgstab_ijk_2D::finalize(lexer *p, fdm *a, field &f)
{  
        FLEXLOOP
        f(i,j,k)=x[IJK];
}

void bicgstab_ijk_2D::fillxvecV(lexer* p, double *f, vec &rhsvec)
{
    n=0;
	FLEXLOOP
	{
	x[IJK] = f[IJK];
    
    rhs[IJK] = rhsvec.V[n];

    ++n;
    }
}

void bicgstab_ijk_2D::finalizeV(lexer *p, double *f)
{  
    FLEXLOOP
    f[IJK]=x[IJK];
}

