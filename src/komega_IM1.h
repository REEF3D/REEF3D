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

#ifndef KOMEGA_IM1_H_
#define KOMEGA_IM1_H_

#include<vector>
#include"komega_func.h"
#include"field4.h"

class komega_device;

using namespace std;

class komega_IM1 : public komega_func
{
public:
	komega_IM1(lexer *, fdm*, ghostcell*);
	virtual ~komega_IM1();
	void start(fdm*, lexer*, convection*, diffusion*, solver*, ghostcell*, ioflow*, vrans*) override;
	void ktimesave(lexer*, fdm*, ghostcell*) override final;
	void etimesave(lexer*, fdm*, ghostcell*) override final;
	void timesource(lexer*,fdm*,field&);
	void clearrhs(lexer*,fdm*);
    field4 kn,en;
    
private:
    komega_device *pdev = nullptr;      // N 60: k, omega and the eddy viscosity on the device (komega_device.h)
    bool saved = true;                  // kn, en are k and omega of the last step
    std::vector<unsigned char> airm;    // the cells of the air (F 41, air_skip.h)
    int gcval_kin, gcval_eps;
    int count,q;
    double aii;
};

#endif

