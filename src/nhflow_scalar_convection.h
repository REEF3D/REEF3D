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

#ifndef NHFLOW_SCALAR_CONVECTION_H_
#define NHFLOW_SCALAR_CONVECTION_H_

class lexer;
class fdm_nhf;

using namespace std;

class nhflow_scalar_convection
{
public:
    virtual ~nhflow_scalar_convection() = default;

	virtual void start(lexer*,fdm_nhf*,double*,int,double*,double*,double*)=0;
    
    // columns of the scalar (conservative form of nhflow_scalar_ifou): 1 in the columns that carry the scalar, on the
    // layout of p->wet; without it the wet columns p->wet (nhflow_suspended_IM1: wet columns deeper than the film)
    virtual void wet_mask(const int*){}
    
};

#endif
