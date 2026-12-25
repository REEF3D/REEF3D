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

#ifndef PRESSURE_H_
#define PRESSURE_H_

class lexer;
class fdm;
class ghostcell;
class ioflow;
class poisson;
class solver;
class field;
class slice;

using namespace std;

class pressure
{
public:
    virtual ~pressure() = default;


	virtual void start(fdm*,lexer*, poisson*, solver*, ghostcell*,ioflow*,field&,field&,field&,double)=0;
    virtual void ini(lexer*,fdm*,ghostcell*)=0;
	virtual void upgrad(lexer*,fdm*,slice&,slice&)=0;
	virtual void vpgrad(lexer*,fdm*,slice&,slice&)=0;
	virtual void wpgrad(lexer*,fdm*,slice&,slice&)=0;
    // N 60: the densities of the faces to x+, y+, z+ of the cells with which upgrad, vpgrad and wpgrad
    // divide, for the level set a->phi holds now (arrays over all cells of the rank, valid for the
    // cells of the loop), if the gradient is the plain one over these densities: the device then
    // makes the gradient. false: only upgrad, vpgrad, wpgrad make it
    virtual bool pgrad_arrays(lexer*,fdm*,const double*&,const double*&,const double*&) {return false;}
    // the face densities of upgrad, vpgrad, wpgrad are those of density_f::roface for the level set (a kernel can
    // work them out, cfk_pfr): the case of pgrad_arrays, without making the arrays
    virtual bool pgrad_level_set(lexer*) {return false;}
    // the next start() makes the projection on the device (pjm_corr_device) and takes velocities the
    // diffusion holds there (idiff2_FS_device::held)
    virtual bool device_projection(lexer*) {return false;}
    virtual void ucorr(lexer*p,fdm*,field&,double)=0;
	virtual void vcorr(lexer*p,fdm*,field&,double)=0;
	virtual void wcorr(lexer*p,fdm*,field&,double)=0;
};

#endif
