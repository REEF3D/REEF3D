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

#include"nhflow_force.h"
#include"gradient.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"coral/reef3d/coral_rodtree_link.h"
#include<sys/stat.h>
#include<sys/types.h>

nhflow_force::nhflow_force(lexer* p, fdm_nhf *d, ghostcell *pgc, int qn, bool out) : interfac(1.6),zero(0.0),ID(qn)
{
	// Create Folder
	if(p->mpirank==0 && out)
	mkdir("./REEF3D_NHFLOW_SOLID",0777);
	
    forceprintcount=0;
    
    Fx=Fy=Fz=Fxv=Fyv=Fzv=0.0;
    Fxr=Fyr=Fzr=0.0;
    nroot=0;
    rodmsg=false;
    
    p->Darray(eta,p->imax*p->jmax*(p->kmax+2));
    p->Iarray(vertice,p->imax*p->jmax*(p->kmax+2));
    p->Iarray(nodeflag,p->imax*p->jmax*(p->kmax+2));
    
    // open files (not for the force objects of a patch of the mesh refinement)
    if(out)
    print_ini(p,d,pgc);
    
    is = p->posc_i(p->P81_xs[ID]);
    ie = p->posc_i(p->P81_xe[ID]);
    
    js = p->posc_j(p->P81_ys[ID]);
    je = p->posc_j(p->P81_ye[ID]);
    
    ks = p->posc_k(p->P81_zs[ID]);
    ke = p->posc_k(p->P81_ze[ID]);
	
	xs = p->P81_xs[ID];
	xe = p->P81_xe[ID];
	
	ys = p->P81_ys[ID];
	ye = p->P81_ye[ID];
	
	zs = p->P81_zs[ID];
	ze = p->P81_ze[ID];
	
	xm = xs + (xe-xs)*0.5;
	ym = ys + (ye-ys)*0.5;
	zm = zs + (ze-zs)*0.5;
	
    gcval_press=40;  
}

nhflow_force::~nhflow_force()
{
    delete [] eta;
    delete [] vertice;
    delete [] nodeflag;
}

void nhflow_force::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    triangulation(p,d,pgc);
	reconstruct(p,d);
	print_vtp(p,d,pgc);
} 

void nhflow_force::start(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
	// forcecalc
    columns_fill(p,d,pgc);
    triangulation(p,d,pgc);
	reconstruct(p,d);
    force_calc(p,d,pgc);
    columns_restore(p,d);
    rod_force(p);

        if(p->mpirank==0)
        {
        if(p->count==2)
        cout<<"Atot_solid: "<<A_tot<<endl;  
        
        print_force(p,d,pgc);
        }
        
    deallocate(p,d,pgc);
}

// mesh refinement: the part of a patch (amr_attach) in the box, its pieces in the interior of the
// patch that no finer patch covers
void nhflow_force::patch_sum(lexer *p, fdm_nhf *d, ghostcell *pgc, double *F)
{
    triangulation(p,d,pgc);
	reconstruct(p,d);
    force_local(p,d,pgc);
    
    F[0] += Fx;
    F[1] += Fy;
    F[2] += Fz;
    F[3] += Ax;
    F[4] += Ay;
    F[5] += Az;
    F[6] += A_tot;
    F[7] += Fxv;
    F[8] += Fyv;
    F[9] += Fzv;
    
    deallocate(p,d,pgc);
}

// The semi-implicit step (A 510 11-13, inside A 534 1) takes the solid columns over the whole depth out of the solution
// (nhflow_momentum_SI::df_columns): eta, WL and P stay there as they were at the start.  The force interpolates the
// pressure and the level on the surface from the columns on both sides and takes the height of the surface from the
// sigma levels, so half of the wave pressure was missing (pile in waves: inline force 0.53 of the measured one).
// For the force these columns take the mean of the water columns next to them (dp/dn = 0 at the wall), two columns
// deep; the arrays are given back afterwards, the solution does not change.  The step also leaves the halo of P to
// the neighbouring ranks as it is: exchanged here.
void nhflow_force::columns_fill(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    filled = false;
    
    // (the open cell faces of the explicit schemes leave them out as well: nhflow_forcing_open.cpp)
    if((p->A534!=1 && !d->openfix) || p->G1>0)
    return;
    
    const size_t N2 = size_t(p->imax)*p->jmax;
    const size_t N4 = N2*(p->kmax);
    const size_t N7 = N2*(p->kmaxF);
    
    sv_eta.assign(d->eta.V,d->eta.V+N2);
    sv_WL.assign(d->WL.V,d->WL.V+N2);
    sv_P.assign(d->P,d->P+N7);
    sv_ZSN.assign(p->ZSN,p->ZSN+N7);
    sv_ZSP.assign(p->ZSP,p->ZSP+N4);
    filled = true;
    
    pgc->start7P(p,d->P,540);
    
    // 1: solid over the whole depth or outside of the domain, 0: water or filled. Between the ranks a plain exchange:
    // gcsl_start4 also writes into the outer solid columns (gcsldf)
    slice4 cs(p);
    auto exch = [&](slice &f)
    {
        if(p->mpi_size>1)
        {
        pgc->gcslparax(p,f,4);
        pgc->gcslparacox(p,f,14);
        }
    };
    
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    cs(ii,jj) = 1.0;
    
    int nc=0;
    
    SLICELOOP4
    {
        bool all = p->knoz>0;
        
        for(k=0; k<p->knoz; ++k)
        if(p->DF[IJK]>=0)
        all = false;
        
        cs(i,j) = all ? 1.0 : 0.0;
        nc += all ? 1 : 0;
    }
    
    if(pgc->globalisum(nc)==0)
    return;
    
    exch(cs);
    
    const int di[8] = {-1,1,0,0,-1,-1,1,1};
    const int dj[8] = {0,0,-1,1,-1,1,-1,1};
    std::vector<int> ci,cj;
    std::vector<double> val;
    
    for(int sweep=0; sweep<2; ++sweep)
    {
        ci.clear();
        cj.clear();
        val.clear();
        
        SLICELOOP4
        if(cs(i,j)>0.5)
        {
            // the columns with a common face, without one those across the corners
            for(int s=0; s<2; ++s)
            {
                int m=0;
                double e=0.0, w=0.0;
                std::vector<double> pr(p->knoz+1,0.0);
                
                for(int q=4*s; q<4*s+4; ++q)
                {
                    const int ii = i+di[q], jj = j+dj[q];
                    
                    if((p->j_dir==0 && dj[q]!=0) || cs(ii,jj)>0.5)
                    continue;
                    
                    ++m;
                    e += d->eta(ii,jj);
                    w += d->WL(ii,jj) + d->bed(ii,jj);
                    
                    for(int kk=0; kk<=p->knoz; ++kk)
                    pr[kk] += d->P[size_t(ii-p->imin)*p->jmax*p->kmaxF + size_t(jj-p->jmin)*p->kmaxF + kk-p->kmin];
                }
                
                if(m==0)
                continue;
                
                ci.push_back(i);
                cj.push_back(j);
                val.push_back(e/double(m));
                val.push_back(w/double(m) - d->bed(i,j));
                
                for(double x : pr)
                val.push_back(x/double(m));
                
                break;
            }
        }
        
        const size_t nv = p->knoz+3;
        
        for(size_t q=0; q<ci.size(); ++q)
        {
            i = ci[q];
            j = cj[q];
            d->eta(i,j) = val[q*nv];
            d->WL(i,j) = val[q*nv+1];
            cs(i,j) = 0.0;
            
            for(k=0; k<=p->knoz; ++k)
            d->P[FIJK] = val[q*nv+2+k];
        }
        
        exch(cs);
        exch(d->eta);
        exch(d->WL);
        pgc->start7P(p,d->P,540);
    }
    
    // the sigma levels, as nhflow_sigma::sigma_update
    FLOOP
    p->ZSN[FIJK] = p->ZN[KP]*d->WL(i,j) + d->bed(i,j);
    
    LOOP
    p->ZSP[IJK] = p->ZP[KP]*d->WL(i,j) + d->bed(i,j);
    
    pgc->start7S(p,p->ZSN,1);
    pgc->start5V(p,p->ZSP,1);
    
    SLICELOOP4
    for(int kk=1; kk<=3; ++kk)
    {
        k = -kk;
        if(k>=p->kmin)
        {
        p->ZSN[FIJK] = p->ZN[KP]*d->WL(i,j) + d->bed(i,j);
        p->ZSP[IJK] = p->ZP[KP]*d->WL(i,j) + d->bed(i,j);
        }
        
        k = p->knoz+kk;
        if(k<p->kmin+p->kmaxF)
        p->ZSN[FIJK] = p->ZN[KP]*d->WL(i,j) + d->bed(i,j);
        
        k = p->knoz-1+kk;
        if(k<p->kmin+p->kmax)
        p->ZSP[IJK] = p->ZP[KP]*d->WL(i,j) + d->bed(i,j);
    }
}

void nhflow_force::columns_restore(lexer *p, fdm_nhf *d)
{
    if(!filled)
    return;
    
    std::copy(sv_eta.begin(),sv_eta.end(),d->eta.V);
    std::copy(sv_WL.begin(),sv_WL.end(),d->WL.V);
    std::copy(sv_P.begin(),sv_P.end(),d->P);
    std::copy(sv_ZSN.begin(),sv_ZSN.end(),p->ZSN);
    std::copy(sv_ZSP.begin(),sv_ZSP.end(),p->ZSP);
    filled = false;
}

// rod trees (Z 20): the loads of the colonies whose roots lie in the box, e.g. marine growth on a pile.
// They reach the pile through the root joints, not through the pressure on its surface.
void nhflow_force::rod_force(lexer *p)
{
    Fxr=Fyr=Fzr=0.0;
    nroot=0;
    
    const coral_rodtree_link *rc = coral_rodtree_link::active();
    
    if(p->Z20==0 || rc==nullptr)
    return;
    
    double F[3];
    nroot = rc->root_force_box(xs,xe,ys,ye,zs,ze,F);
    
    Fxr = F[0];
    Fyr = F[1];
    Fzr = F[2];
    
    if(p->mpirank==0 && !rodmsg)
    {
    cout<<"P 81 "<<ID+1<<": "<<nroot<<" rod-tree root(s) in the force box"<<endl;
    rodmsg=true;
    }
}
