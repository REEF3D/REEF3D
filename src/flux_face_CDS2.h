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

#ifndef FLUX_FACE_CDS2_H_
#define FLUX_FACE_CDS2_H_

#include"flux.h"
#include"increment.h"

using namespace std;

class flux_face_CDS2 final : public flux, public increment
{
public:

	flux_face_CDS2 (lexer *p);
	virtual ~flux_face_CDS2();

	void u_flux(fdm* a,int,field&,double&,double&) override final;
	void v_flux(fdm* a,int,field&,double&,double&) override final;
	void w_flux(fdm* a,int,field&,double&,double&) override final;

    
private:
    bool static_geometry(fdm*,int,int,int);   // cell inside a solid or the topography
    bool closed(fdm*,int,int,int,int);        // D 1 2: a face without an open part
    lexer *p;

};

#endif
