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

#include"fnpf_bed_update.h"
#include"fnpf_fsf.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"fnpf_cds2.h"
#include"fnpf_cds4.h"
#include"fnpf_sigma_col.h"

fnpf_bed_update::fnpf_bed_update(lexer *p) 
{    
    if(p->A313==2)
    pconvec = new fnpf_cds2(p);
    
    if(p->A313==3)
    pconvec = new fnpf_cds4(p);
}

fnpf_bed_update::~fnpf_bed_update()
{
}

void fnpf_bed_update::bedbc_sig(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *Fi, fnpf_fsf *pf)
{
    // Calculate gradients
    
    double bcval,denom;
    k=0;
    SLICELOOP4
    {
    // only the columns around the point outputs (fdm_fnpf::vel3D_local)
    if(c->colmask!=nullptr && c->colmask[IJ]>6)
    continue;

    // tangential gradient of the potential the ghost cells are set for (the body potentials of
    // fnpf_6DOF are passed as Fi)
    // a dry column next to a wet one is a wall (fnpf_laplace_cds2): the mirror value, the potential of
    // this column, and not the potential of the dry column (0 on land, the value of the last wet step
    // after drying)
    if(p->wet[IJ]==1)
    bcval =   (c->Bx(i,j)*((p->wet[Ip1J]==1 ? Fi[FIp1JK] : Fi[FIJK]) - (p->wet[Im1J]==1 ? Fi[FIm1JK] : Fi[FIJK]))/(p->DXP[IP] + p->DXP[IM1])
    
            +  c->By(i,j)*((p->wet[IJp1]==1 ? Fi[FIJp1K] : Fi[FIJK]) - (p->wet[IJm1]==1 ? Fi[FIJm1K] : Fi[FIJK]))/(p->DYP[JP] + p->DYP[JM1]));
    else
    bcval =   (c->Bx(i,j)*(Fi[FIp1JK]-Fi[FIm1JK])/(p->DXP[IP] + p->DXP[IM1])
    
            +  c->By(i,j)*(Fi[FIJp1K]-Fi[FIJm1K])/(p->DYP[JP] + p->DYP[JM1]));
            
    // sigx, sigy at the bed node (k=0) without the 3D arrays: fnpf_sigma_col.h
    double sgx, sgy;
    
    if(p->sigx!=nullptr)
    {
    sgx = p->sigx[FIJK];
    sgy = p->sigy[FIJK];
    }
    else
    {
    fnpf_sigma_col col;
    col.set(p,c,i,j);
    sgx = col.sx(p->ZN[KP]);
    sgy = col.sy(p->ZN[KP]);
    }
    
    denom =  p->sigz[IJ] + c->Bx(i,j)*sgx + c->By(i,j)*sgy;
    
    Fi[FIJKm1] = (bcval/denom)*(1.0*p->DZN[KP]) + Fi[FIJK];
    Fi[FIJKm2] = (bcval/denom)*(2.0*p->DZN[KP]) + Fi[FIJK];
    Fi[FIJKm3] = (bcval/denom)*(3.0*p->DZN[KP]) + Fi[FIJK];
    }
}
