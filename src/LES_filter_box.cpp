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

#include"LES_filter_box.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"strain.h"
#include<algorithm>

LES_filter_box::LES_filter_box(lexer* p, fdm* a) : strain(p)
{

}

LES_filter_box::~LES_filter_box()
{
}

// a patch of the mesh refinement (cfd_amr): the cells around it, which the refinement has filled in f
void LES_filter_box::around(lexer *p, field &f, field &fprime)
{
    if(p->amr_patch==0)
    return;

    std::copy(f.V,f.V+p->imax*p->jmax*p->kmax,fprime.V);
}

void LES_filter_box::start(lexer *p, fdm *a, ghostcell *pgc, field &uprime, field &vprime, field &wprime, int gcval)
{
	if(gcval==10)
	{
        
        ULOOP
        uprime(i,j,k) = a->u(i,j,k);
        
        around(p,a->u,uprime);
        pgc->start1(p,uprime,gcval);

        
	}

	if(gcval==11)
	{

        VLOOP
        vprime(i,j,k) = a->v(i,j,k);
        
        around(p,a->v,vprime);
        pgc->start2(p,vprime,gcval);

        
	}

	if(gcval==12)
	{

        WLOOP
        wprime(i,j,k) = a->w(i,j,k);
        
        around(p,a->w,wprime);
        pgc->start3(p,wprime,gcval);


	}
 
}




