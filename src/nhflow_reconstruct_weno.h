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

#ifndef NHFLOW_RECONSTRUCT_WENO_H_
#define NHFLOW_RECONSTRUCT_WENO_H_

#include"nhflow_reconstruct.h"
#include"weno_nug_func.h"
#include"slice4.h"

class lexer;
class ghostcell;
class fdm_nhf;
class slice;
class patchBC_interface;

using namespace std;

class nhflow_reconstruct_weno final : public nhflow_reconstruct, public weno_nug_func
{
public:
	nhflow_reconstruct_weno(lexer*,patchBC_interface*);
	virtual ~nhflow_reconstruct_weno();

    void reconstruct_2D_x(lexer*,ghostcell*,fdm_nhf*,slice&,slice&,slice&) override final;
    void reconstruct_2D_y(lexer*,ghostcell*,fdm_nhf*,slice&,slice&,slice&) override final;
    void reconstruct_2D_WL(lexer*,ghostcell*,fdm_nhf*) override final;
    
    void reconstruct_3D_x(lexer*,ghostcell*,fdm_nhf*,double*,double*,double*) override final;
    void reconstruct_3D_y(lexer*,ghostcell*,fdm_nhf*,double*,double*,double*) override final;
    void reconstruct_3D_z(lexer*,ghostcell*,fdm_nhf*,double*,double*,double*) override final;
    
    slice4 dfdx,dfdy;

private:
    inline void iqmin(lexer*, double*);
	inline void jqmin(lexer*, double*);
	inline void kqmin(lexer*, double*);
	inline void iqmax(lexer*, double*);
	inline void jqmax(lexer*, double*);
	inline void kqmax(lexer*, double*);
    
    inline void iqmin_sl(lexer*, slice&);
    inline void iqmax_sl(lexer*, slice&);
    inline void jqmin_sl(lexer*, slice&);
    inline void jqmax_sl(lexer*, slice&);
    
    inline double limiter(double, double);

    // wetting and drying: the face states of eta whose stencil holds a dry cell (nhflow_reconstruct_hires)
    void wetdry_x(lexer*, slice&, slice&, slice&);
    void wetdry_y(lexer*, slice&, slice&, slice&);
    double slope_wd(lexer*, double, double, double, double, double, int, int);

    // A 527 3: TENO5, limited (van Leer) at fronts. share: part of the limited value in a column, 0 to 1
    void front_share(lexer*, ghostcell*, fdm_nhf*, slice&);
    bool blend = false;
    slice4 share, share_n;

    double val;
    double dfdz_min, dfdz_plus;
    double r, phi;
    
    double *DFDX;
    
    patchBC_interface *pBC;
};

#endif
