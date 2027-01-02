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

#ifndef IDIFF2_FS_H_
#define IDIFF2_FS_H_

#include"increment.h"
#include"diffusion.h"
#include<vector>

class diff_wallghost;
class diff_walllaw;
class diff_dynamic;
class diff_forced;

using namespace std;


class idiff2_FS final : public diffusion, public increment
{

public:

	idiff2_FS(lexer*);
	virtual ~idiff2_FS();

	void diff_scalar(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, double, double) override final;
	void diff_scalar(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, double, double) override final;
    void idiff_scalar(lexer*, fdm*, ghostcell*, solver*, field&, field&, double, double) override final;
	
    void diff_u(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, field&, double) override final;
	void diff_v(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, field&, double) override final;
	void diff_w(lexer*, fdm*, ghostcell*, solver*, field&, field&, field&, field&, field&, double) override final;
	
    bool apply_available() override final {return true;}
    void apply_u(lexer*, fdm*, ghostcell*, field&, field&, field&, field&) override final;
    void apply_v(lexer*, fdm*, ghostcell*, field&, field&, field&, field&) override final;
    void apply_w(lexer*, fdm*, ghostcell*, field&, field&, field&, field&) override final;

private:
    void assemble_u(lexer*, fdm*, ghostcell*, field&, field&, field&, field&, double);
    void assemble_v(lexer*, fdm*, ghostcell*, field&, field&, field&, field&, double);
    void assemble_w(lexer*, fdm*, ghostcell*, field&, field&, field&, field&, double);

    // by columns (idiff2_FS_rows.cpp)
    bool assemble_rows(lexer*, fdm*, int c, field &in, field&, field&, field&, double);
    void wall_rows(lexer*, fdm*, int c, field&);
    void apply_rows(lexer*, fdm*, int c, field &D, field&);
    std::vector<double> drow;
   
	double D;
	double time,starttime,endtime;
	int count,q;
	int gcval_u,gcval_v,gcval_w;
	double b_ijk,ev_ijk,visc_ijk;
	double b_im_j_k, b_ip_j_k, b_i_jm_k, b_i_jp_k, b_i_j_km, b_i_j_kp;
	double ev_im_j_k, ev_ip_j_k, ev_i_jm_k, ev_i_jp_k, ev_i_j_km, ev_i_j_kp;
	double visc_im_j_k, visc_ip_j_k, visc_i_jm_k, visc_i_jp_k, visc_i_j_km, visc_i_j_kp;
	std::vector<int> noflux;
	diff_wallghost *pwall;
	diff_walllaw *pwl;
	diff_dynamic *pdyn;    // D 24: dynamic form of the momentum diffusion
    diff_forced *pforced;    // the solids of the direct forcing in the diffusion
	
};
#endif

