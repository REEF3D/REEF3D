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
#include"topo_relax.h"
#include"sediment_fdm.h"

void sediment_exner::topovel_curv(lexer* p, ghostcell *pgc, sediment_fdm *s, int form)
{
    // Exner on a curvilinear grid: (sum of the face fluxes times the face lengths)/area
    //   S 31 1: face flux qb_face * sg, sg = u.n/|u| the transport direction of the face
    //   S 31 2: face flux (qbx,qby)_face . n of the cell flux vector qb*u/|u|, closed faces none
    //   S 32 1: upwind (S 31 1 the upwind cell by sg, S 31 2 flux splitting), S 32 2: the mean of the two cells
    // On Cartesian nodes this is topovel1/topovel2 with sediment_fou/sediment_cds.
    bend_prep(p,pgc,s);

    if(form==2)
    {
        sed_rows(p,[&](int i0, int i1)
        {
        BASEROWS
        {
        qbx(i,j) = 0.0;
        qby(i,j) = 0.0;
        }
        });
        
        sed_rows(p,[&](int i0, int i1)
        {
            double u,v,umag;

        SEDROWS
        {
        sediment_curv::cellvel(p,s,i,j,u,v);
        if(btd(i,j)!=0.0)
        {
        const double t = btd(i,j), c = 1.0/sqrt(1.0 + t*t), uu = u;
        u = (uu - t*v)*c;
        v = (v + t*uu)*c;
        }
        umag = sqrt(u*u + v*v);
        qbx(i,j) = (fabs(umag)>1.0e-10?u/fabs(umag):0.0)*s->qb(i,j);
        qby(i,j) = (fabs(umag)>1.0e-10?v/fabs(umag):0.0)*s->qb(i,j);
        }
        });
        
        pgc->gcsl_start4(p,qbx,1);
        pgc->gcsl_start4(p,qby,1);
    }
    
    // a cell inside the window S 71 - S 72
    auto needed = [&](int ii, int jj)
    {
        const double x = sed_x(p,ii,jj);
        return x>=p->S71 && x<=p->S72;
    };
    
    // flux through face (dir, ii,jj) between cell (ii,jj) and its +dir neighbour (ia,ja), sg its direction
    auto face_flux = [&](int dir, int ii, int jj, double sg) -> double
    {
        double nx,ny,len;
        sediment_curv::normal(p,dir,ii,jj,nx,ny,len);
        
        const int ia = ii + (dir==1?1:0);
        const int ja = jj + (dir==2?1:0);
        
        if(form==1)
        {
            double f;
            
            if(p->S32==2)
            f = 0.5*(s->qb(ii,jj) + s->qb(ia,ja));
            else
            f = (sg>=0.0) ? s->qb(ii,jj) : s->qb(ia,ja);
            
            return f*sg*len;
        }
        
        double fx,fy;
        
        if(p->S32==2)
        {
        fx = 0.5*(qbx(ii,jj) + qbx(ia,ja));
        fy = 0.5*(qby(ii,jj) + qby(ia,ja));
        }
        
        // upwind: flux splitting of the normal flux of the two cells (sediment_fou)
        else
        return (MAX(qbx(ii,jj)*nx + qby(ii,jj)*ny,0.0) + MIN(qbx(ia,ja)*nx + qby(ia,ja)*ny,0.0))*(sg!=0.0?1.0:0.0)*len;
        
        return (fx*nx + fy*ny)*(sg!=0.0?1.0:0.0)*len;
    };
    
    // the transport direction of every face once (it was taken twice, from the cells on its two sides)
    for(std::vector<double> &f : fsg)
    f.resize(size_t(p->imax*p->jmax));
    
    host_par_if(p->knox+1,16L*p->knox*p->knoy,[&](int i0, int i1)
    {
    for(int i=i0-1; i<i1-1; ++i)
    for(int j=-1; j<p->knoy; ++j)
    {
        if(j>=0)
        fsg[0][IJ] = (needed(i,j) || needed(i+1,j)) ? sediment_curv::face_sign(p,s,1,i,j,bend_td(p,1,i,j)) : 0.0;
        
        if(i>=0)
        fsg[1][IJ] = (needed(i,j) || needed(i,j+1)) ? sediment_curv::face_sign(p,s,2,i,j,bend_td(p,2,i,j)) : 0.0;
    }
    });
    
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    s->vz(i,j) = 0.0;   // outside S 71 - S 72, see topovel1
    });

    rate_rows(p,[&](int i0, int i1)
    {
    double sgx1,sgx2,sgy1,sgy2;
    
    SEDROWS
	if(needed(i,j))
	{
        sgx1 = fsg[0][Im1J];
        sgx2 = fsg[0][IJ];
        sgy1 = fsg[1][IJm1];
        sgy2 = fsg[1][IJ];
        
        face_closure(p,i,j,sgx1,sgx2,sgy1,sgy2);
        
        const double div = (face_flux(1,i,j,sgx2) - face_flux(1,i-1,j,sgx1)
                          + face_flux(2,i,j,sgy2) - face_flux(2,i,j-1,sgy1))/p->AREA2D[IJ] + bend_div(p,s,i,j);
        
        s->vz(i,j) =  -p->S35*s->guard(i,j)*rate_factor(p,pgc,i,j)*(1.0/(1.0-p->S24))*(div + rate_ED(p,pgc,s,i,j));

        if(p->DFBED[IJ]<0)
        s->vz(i,j) = 0.0;
	}
    });
    
    pgc->gcsl_start4(p,s->vz,1);
}
