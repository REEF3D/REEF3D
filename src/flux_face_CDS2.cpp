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

#include"flux_face_CDS2.h"
#include"lexer.h"
#include"fdm.h"

flux_face_CDS2::flux_face_CDS2(lexer *pp)
{
p=pp;
}

flux_face_CDS2::~flux_face_CDS2()
{
}

void flux_face_CDS2::u_flux(fdm* a,int ipol, field& uvel, double &uflux1, double &uflux2)
{
	if(ipol==1)
	{
	uflux1= 0.5*(uvel(i,j,k)+uvel(i-1,j,k));
	uflux2= 0.5*(uvel(i,j,k)+uvel(i+1,j,k));
	}

	if(ipol==2)
	{
	uflux1= 0.5*(uvel(i-1,j,k)+uvel(i-1,j+1,k));
	uflux2= 0.5*(uvel(i,j,k)+uvel(i,j+1,k));
	}

	if(ipol==3)
	{
	uflux1= 0.5*(uvel(i-1,j,k)+uvel(i-1,j,k+1));
	uflux2= 0.5*(uvel(i,j,k)+uvel(i,j,k+1));
	}

	if(ipol==4)
	{
	uflux1= uvel(i-1,j,k);
	uflux2= uvel(i,j,k);
	}
}

void flux_face_CDS2::v_flux(fdm* a, int ipol, field& vvel, double &vflux1, double &vflux2)
{
	if(ipol==1)
	{
	vflux1= 0.5*(vvel(i,j-1,k)+vvel(i+1,j-1,k));
	vflux2= 0.5*(vvel(i,j,k)+vvel(i+1,j,k));
	}

	if(ipol==2)
	{
	vflux1= 0.5*(vvel(i,j,k)+vvel(i,j-1,k));
	vflux2= 0.5*(vvel(i,j,k)+vvel(i,j+1,k));
	}

	if(ipol==3)
	{
	vflux1= 0.5*(vvel(i,j-1,k)+vvel(i,j-1,k+1));
	vflux2= 0.5*(vvel(i,j,k)+vvel(i,j,k+1));
	}

	if(ipol==4)
	{
	vflux1= vvel(i,j-1,k);
	vflux2= vvel(i,j,k);
	}
}

void flux_face_CDS2::w_flux(fdm* a, int ipol, field& wvel, double &wflux1, double &wflux2)
{

	if(ipol==1)
	{
	wflux1= 0.5*(wvel(i,j,k-1)+wvel(i+1,j,k-1));
	wflux2= 0.5*(wvel(i,j,k)+wvel(i+1,j,k));
	}

	if(ipol==2)
	{
	wflux1= 0.5*(wvel(i,j,k-1)+wvel(i,j+1,k-1));
	wflux2= 0.5*(wvel(i,j,k)+wvel(i,j+1,k));
	}

	if(ipol==3)
	{
	wflux1= 0.5*(wvel(i,j,k)+wvel(i,j,k-1));
	wflux2= 0.5*(wvel(i,j,k)+wvel(i,j,k+1));
	}

	if(ipol==4)
	{
	wflux1= wvel(i,j,k-1);
	wflux2= wvel(i,j,k);
	}
    
    // no vertical flux next to a solid or the topography (static geometry).  Not next to a
    // floating body (flagsf4 < 0 in fb < 0 too): the x and y fluxes are not cut there, and a body
    // moving in z (a propeller turning about x) then builds up a spurious jet in w at its surface
    // u and v (ipol 1, 2) lie between two columns, each half of the flux is cut by the cell of its own
    // column: with the column i,j alone the two sides of a symmetric structure differed
    // D 1 2: a cell with its centre in the solid can be open in part, the water flows through it. Only a
    // closed face is a wall: with the flux cut at an open one the momentum that came into the control volume
    // of w did not leave it, and w grew without limit (a jet along the edge of a box)
    const bool c1 = p->flagsf4[IJKm1]<0 && static_geometry(a,i,j,k-1) && closed(a,i,j,k-1,k-1);
    const bool c2 = p->flagsf4[IJKp1]<0 && static_geometry(a,i,j,k+1) && closed(a,i,j,k,k+1);

    if(ipol==1 || ipol==2)
    {
    const int ii = i + (ipol==1), jj = j + (ipol==2);
    const long n = (ipol==1) ? long(p->jmax)*p->kmax : long(p->kmax);

    const bool d1 = p->flagsf4[IJKm1+n]<0 && static_geometry(a,ii,jj,k-1) && closed(a,ii,jj,k-1,k-1);
    const bool d2 = p->flagsf4[IJKp1+n]<0 && static_geometry(a,ii,jj,k+1) && closed(a,ii,jj,k,k+1);

    if(c1 || d1)
    wflux1 = 0.5*((c1 ? 0.0 : wvel(i,j,k-1)) + (d1 ? 0.0 : wvel(ii,jj,k-1)));

    if(c2 || d2)
    wflux2 = 0.5*((c2 ? 0.0 : wvel(i,j,k)) + (d2 ? 0.0 : wvel(ii,jj,k)));

    return;
    }

    if(c1)
    wflux1=0.0;

    if(c2)
    wflux2=0.0;
}

bool flux_face_CDS2::static_geometry(fdm *a, int ii, int jj, int kk)
{
    if(p->X10!=1)
    return true;
    
    return (p->solidread==1 && a->solid(ii,jj,kk)<0.0) || (p->toporead==1 && a->topo(ii,jj,kk)<0.0);
}

// D 1 2: the horizontal face kf at the cell kk of a solid or the bed has no open part. Without D 1 2 every
// face at such a cell is a wall
bool flux_face_CDS2::closed(fdm *a, int ii, int jj, int kf, int kk)
{
    if(p->D1!=2 || a->apz.V==nullptr)
    return true;

    const bool in = (p->solidread>0 && a->solid(ii,jj,kk)<0.0) || (p->topoforcing>0 && a->topo(ii,jj,kk)<0.0);

    return !in || a->apz(ii,jj,kf)<1.0e-9;
}
