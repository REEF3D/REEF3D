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

#ifndef SFLOW_RECONSTRUCT_H_
#define SFLOW_RECONSTRUCT_H_

#include"increment.h"
#include"slice4.h"

class lexer;
class ghostcell;
class fdm2D;
class slice;
class patchBC_interface;

using namespace std;

class sflow_reconstruct
{
public:
    virtual ~sflow_reconstruct() = default;    // deleted through the base pointer (AMR patches)

    virtual void reconstruct_x(lexer*,ghostcell*,fdm2D*,slice&,slice&,slice&)=0;
    virtual void reconstruct_y(lexer*,ghostcell*,fdm2D*,slice&,slice&,slice&)=0;
    virtual void reconstruct_WL(lexer*,ghostcell*,fdm2D*)=0;
    
    // once per stage, before the reconstructions: the wet and dry cells of the stage (WENO: dry_stencils)
    virtual void prepare(lexer*, fdm2D*, ghostcell*, slice&) {}
    
    // explicit step, once per stage, before the reconstructions: the fronts of the water level (WENO, A 213 3)
    virtual void fronts(lexer*,ghostcell*,fdm2D*,slice&) {}
    

};

#endif
