/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef SEDIMENT_FOU_H_
#define SEDIMENT_FOU_H_

#include"sediment_exnerdisc.h"
#include"increment.h"
#include"weno_nug_func.h"

using namespace std;

class sediment_fou final : public sediment_exnerdisc
{
public:
	sediment_fou(lexer*);
	virtual ~sediment_fou();

    double sx(lexer *p, slice &f, double v1, double v2) override final {return sx(p,f,v1,v2,i,j);}
	double sy(lexer *p, slice &f, double v1, double v2) override final {return sy(p,f,v1,v2,i,j);}
    double sx(lexer*, slice&, double, double, int, int) override final;
	double sy(lexer*, slice&, double, double, int, int) override final;
    bool rows() const override final {return true;}
};

#endif
