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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef SFLOW_VEGETATION_H_
#define SFLOW_VEGETATION_H_

#include"increment.h"
#include"slice4.h"
#include"vegetation_law.h"
#include<iostream>

class lexer;
class fdm2D;
class ghostcell;

/*--------------------------------------------------------------------
SFLOW: vegetation (A 239 1), rigid plants below and above the water level

The drag of the plants and the friction of the bed as one resistance c |U| U (vegetation_law.h), implicit in the momentum
like the Manning friction (A 218 1, needed): explicit scheme sflow_rough_manning, semi-implicit scheme
sflow_momentum_SI::friction, there with the subgrid bathymetry too (A 237 1: the height of the plants against the mean
depth of the wet part of the cell or face). A face takes the mean K of its two cells.
Input vegetation.dat (vegetation_map.h). Sediment (S 10) and mud (A 245) see the bed shear stress below the plants.
On the device (N 60): sfl_veg_cell, sfl_veg_face (sflow_device_kernels.h). Not with mesh refinement and multi-block grids
--------------------------------------------------------------------*/

class sflow_vegetation : public increment
{
public:
    sflow_vegetation(lexer*, fdm2D*, ghostcell*);
    static bool on(const lexer*);

    // the resistance c of a cell or of the face between two cells, depth h, bed resistance cb
    double cell(int ii, int jj, double cb, double h) {return vegetation_law::resistance(cb,h,K(ii,jj),hv(ii,jj),pl(ii,jj)>0.5);}

    double face(int a, int c, int a2, int c2, double cb, double h)
    {
        const double k1 = K(a,c), k2 = K(a2,c2), k = k1+k2;

        if(k<=0.0)
        return cb;

        return vegetation_law::resistance(cb,h,0.5*k,(k1*hv(a,c) + k2*hv(a2,c2))/k,k1*pl(a,c) + k2*pl(a2,c2)>0.5*k);
    }

    double bed_share(int ii, int jj, double cb, double h) {return vegetation_law::bed_share(cb,h,K(ii,jj),hv(ii,jj),pl(ii,jj)>0.5);}

    slice4 K, hv, pl;       // 1/2 C_D m D [1/m], height [m], 1: depth mean speed at the plants (waves)
};

#endif
