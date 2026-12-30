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

#ifndef SEDIMENT_EXNERDISC_H_
#define SEDIMENT_EXNERDISC_H_

#include"increment.h"

class lexer;
class slice;


using namespace std;

class sediment_exnerdisc : public increment
{
public:
    virtual ~sediment_exnerdisc(){}
    virtual double sx(lexer*, slice&, double, double)=0;
	virtual double sy(lexer*, slice&, double, double)=0;

    // of the cell (ii,jj); rows(): without the static i, j, for the threads of the host (sediment_rows.h)
    virtual double sx(lexer *p, slice &f, double v1, double v2, int ii, int jj) {i=ii; j=jj; return sx(p,f,v1,v2);}
    virtual double sy(lexer *p, slice &f, double v1, double v2, int ii, int jj) {i=ii; j=jj; return sy(p,f,v1,v2);}
    virtual bool rows() const {return false;}
};

#endif
