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

#ifndef NHFLOW_KEPSILON_BC_H_
#define NHFLOW_KEPSILON_BC_H_

#include"increment.h"
#include"roughness.h"
#include<vector>
class fdm_nhf;
class lexer;
struct nhflow_wallcell;

using namespace std;

class nhflow_kepsilon_bc : public roughness
{
public:
	nhflow_kepsilon_bc(lexer*);
	virtual ~nhflow_kepsilon_bc();
	void bckepsilon_start(lexer*,fdm_nhf*,double*,double*, int);
    void bckin_matrix(lexer*,fdm_nhf*,double*,double*);
    void bcepsilon_matrix(lexer*,fdm_nhf*,double*,double*);
	void wall_law_kin(lexer*,fdm_nhf*,double*,double*);
    void wall_law_kin_diss(lexer*,fdm_nhf*,double*);
	void wall_law_epsilon(lexer*,fdm_nhf*,double*,double*);

    const std::vector<nhflow_wallcell> *walls = nullptr;     // the cells with a wall function of this step (wallf_update)

private:
	double uplus,ks_plus,dist,ks,ustar,u_abs,eps_star,tau;
	int ii,jj,kk;
	int count,q;
	double fac,value;
	double kappa;

};
#endif

