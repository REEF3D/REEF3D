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

#ifndef SUSPENDED_IM1_H_
#define SUSPENDED_IM1_H_

#include"suspended.h"
#include"increment.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4.h"
#include"slice4.h"

using namespace std;

class suspended_IM1 final : public suspended, public increment
{
public:
	suspended_IM1(lexer*);
	virtual ~suspended_IM1();
	void start(fdm*, lexer*, convection*, diffusion*, solver*, ghostcell*, ioflow*, sediment_fdm*) override final;
	void ctimesave(lexer*, fdm*) override final;
    void bed_rate(lexer*, ghostcell*, sediment_fdm*) override final;
    void bed_done(lexer*, sediment_fdm*) override final;
    
    void suspsource(lexer*,fdm*,field&,sediment_fdm*);
    void bcsusp_start(lexer*,fdm*,ghostcell*,sediment_fdm*,field&);
	void sedfsf(lexer*,fdm*,field&);
	void clearrhs(lexer*,fdm*);
    void fillconc(lexer*,fdm*,ghostcell*,sediment_fdm*);

	int gcval_susp;

	field4 concn;

private:
    
    void timesource(lexer* p, fdm* a, field& fn);
    double starttime;
    void fill_wvel(lexer*,fdm*,ghostcell*,sediment_fdm*); 
    field3 wvel;
    
    // closed faces of the concentration (bed, solid bodies, air, walls): the face velocities of the convection
    // (a->u, a->v, w - w_s) with zero at these faces
    bool closed(lexer*,fdm*,int,int,int);
    void fill_facevel(lexer*,fdm*);
    field1 uvel;
    field2 vvel;
    
    // exchange with the bed since the last bed update: ED = sum ws (cbe - c_1) dt [m], its mean rate RT,
    // acc[0] the flow time (checkpoints: raw entry of the grid)
    void exchange_sum(lexer*,fdm*,sediment_fdm*);
    slice4 ED,RT;
    double acc[1];
    unsigned long long ckid;

    int count;

};

#endif
