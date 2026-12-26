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

#ifndef BEDLOAD_STOCHASTIC_H_
#define BEDLOAD_STOCHASTIC_H_

#include"bedload.h"
#include"increment.h"

class lexer;
class ghostcell;
class sediment_fdm;

// S 16 10, 11: bedload of the formula S 11 as its mean over a normal distribution of the instantaneous
// bed shear stress, tau ~ N(tau_eff, (c tau_eff)^2), c = 0.4
class bedload_stochastic : public bedload, public increment
{
public:

    bedload_stochastic(lexer*, bedload*);
    virtual ~bedload_stochastic();

    virtual void start(lexer*, ghostcell*, sediment_fdm*);

private:
    bedload *pinner;
    double csig;
    int nq;
    double *xq, *wq;
    double *Tsave, *Usave, *Qsum;
    int nsave;
};

#endif
