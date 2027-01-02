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

#ifndef SEDIMENT_CDS_HJ_H_
#define SEDIMENT_CDS_HJ_H_

#include"sediment_exnerdisc.h"
#include"increment.h"
#include"weno_nug_func.h"

using namespace std;

class sediment_cds_hj final : public sediment_exnerdisc
{
public:
    using sediment_exnerdisc::sx;
    using sediment_exnerdisc::sy;

	sediment_cds_hj(lexer*);
	virtual ~sediment_cds_hj();

    double sx(lexer*, slice&, double, double) override final;
	double sy(lexer*, slice&, double, double) override final;

private:

    double grad;
};

#endif
