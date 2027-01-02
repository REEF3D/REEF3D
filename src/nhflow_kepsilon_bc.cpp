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

#include"nhflow_kepsilon_bc.h"
#include"nhflow_wall.h"
#include"fdm_nhf.h"
#include"lexer.h"

#include"nhflow_turb_rows.h"
 
nhflow_kepsilon_bc::nhflow_kepsilon_bc(lexer *p) : roughness(p)
{
    kappa=0.4;
}

nhflow_kepsilon_bc::~nhflow_kepsilon_bc()
{
}

void nhflow_kepsilon_bc::bckepsilon_start(lexer *p, fdm_nhf *d, double *KIN, double *EPS, int gcval)
{
	if(gcval==20)
    wall_law_kin(p,d,KIN,EPS);
        
	if(gcval==30)
	wall_law_epsilon(p,d,KIN,EPS);
}

void nhflow_kepsilon_bc::wall_law_kin(lexer *p, fdm_nhf *d, double *KIN, double *EPS)
{
    // wall function for k at the nearest wall that has one (nhflow_wall.h): production tau*u/y and
    // dissipation cmu^3/4 k^1/2 u+/y (implicit, wall_law_kin_diss); y >= ks/30
    for(const nhflow_wallcell &w : *walls)
    {
        tau = (w.ut*w.ut)/(w.up*w.up);

        d->rhsvec.V[w.n] += (tau*w.ut)/w.dk;   // the dissipation: wall_law_kin_diss, at the end of bckin_matrix
    }
}

void nhflow_kepsilon_bc::wall_law_epsilon(lexer *p, fdm_nhf *d, double *KIN, double *EPS)
{
    // wall value at the nearest wall that has a wall function (nhflow_wall.h)
    const int q0 = -((p->imin*p->jmax + p->jmin)*p->kmax + p->kmin);

    const double cm = pow(p->cmu, 0.75);

    for(const nhflow_wallcell &w : *walls)
    {
        // dist > 0: the semi-implicit momentum (A 510 11-13) keeps the volume of every column, a column can hold
        // no water at all (dry, or flagged wet with a depth of zero): dist = DZN*WL/2 = 0 gave inf (k > 0) or 0/0
        // (k = 0) here, and bicgstab left k and epsilon of the whole domain as they were. Such a cell keeps the
        // row of bcepsilon_matrix (identity in a dry column). The explicit momentum holds every column at the film
        // A 544 or deeper: dist > 0 there.
        if(w.dist>0.0)
        {
        const int q = q0 + (w.i*p->jmax + w.j)*p->kmax + w.k;
        eps_star = (cm*pow(MAX(KIN[q],0.0),1.5)) / (kappa*w.dist);

        d->M.p[w.n] += 1.0e20;
        d->rhsvec.V[w.n] += eps_star*1.0e20;
        }
    }
}

void nhflow_kepsilon_bc::bckin_matrix(lexer *p, fdm_nhf *d, double *KIN, double *EPS)
{
    // sharp thin bodies (X 330 'mobility sharp'): zero gradient across the body (the wall function, nhflow_wall.h)
    if(d->thinbody!=nullptr)
    d->thinbody->matrix_walls(p,d,KIN);

    nhflow_turb_matrix_bc(p,d,KIN);

    wall_law_kin_diss(p,d,KIN);
}

void nhflow_kepsilon_bc::wall_law_kin_diss(lexer *p, fdm_nhf *d, double *KIN)
{
    // the implicit dissipation of wall_law_kin, cmu^3/4 k*^1/2 u+/y, with k* from the cell's own equation as the
    // solver gets it (nhflow_wall_kstar); not in a dry column or a solid cell (identity rows of bckin_matrix)
    const double cm = pow(p->cmu,0.75);

    for(const nhflow_wallcell &w : *walls)
    {
        i=w.i;
        j=w.j;
        k=w.k;

        if(p->DF[IJK]>0 && p->wet[IJ]==1)
        {
        const double cw = cm*w.up/w.dk;
        const double kstar = nhflow_wall_kstar(p,d,KIN,w.n,i,j,k,cw);

        d->M.p[w.n] += cw*sqrt(kstar);
        }
    }
}

void nhflow_kepsilon_bc::bcepsilon_matrix(lexer *p, fdm_nhf *d, double *KIN, double *EPS)
{
    // sharp thin bodies (X 330 'mobility sharp'): zero gradient across the body (the wall function, nhflow_wall.h)
    if(d->thinbody!=nullptr)
    d->thinbody->matrix_walls(p,d,EPS);

    nhflow_turb_matrix_bc(p,d,EPS);
}
