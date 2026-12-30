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

#ifndef SEDIMENT_WENOFLUX_H_
#define SEDIMENT_WENOFLUX_H_

#include"sediment_exnerdisc.h"
#include"increment.h"
#include"weno_nug_func.h"

using namespace std;

class sediment_wenoflux final : public sediment_exnerdisc, public weno_nug_func
{
public:
    using sediment_exnerdisc::sx;
    using sediment_exnerdisc::sy;

	sediment_wenoflux(lexer*);
	virtual ~sediment_wenoflux();

    double sx(lexer*, slice&, double, double) override final;
	double sy(lexer*, slice&, double, double) override final;


private:
    double ffx(lexer *p, slice &f, double advec);
    double ffy(lexer *p, slice &f, double advec);
    double face_x(lexer *p, slice &f, double advec);
    double face_y(lexer *p, slice &f, double advec);
    double upwind(lexer *p, double fl, double fr, double advec);
    double bound(double rec, double fc);

    
    void iqmin(lexer*, slice&);
	void jqmin(lexer*, slice&);
	void iqmax(lexer*, slice&);
	void jqmax(lexer*, slice&);
    
    
    double **ckz;
    double grad;
    
    double fu1,fu2,fv1,fv2;

};

#endif
