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
Authors: Hans Bihs, Tobias Martin
--------------------------------------------------------------------*/

#ifndef SIXDOF_OBJ_2D_H_
#define SIXDOF_OBJ_2D_H_

#include"6DOF_obj.h"
#include<functional>

//  6DOF body on a horizontal (2D) grid: level set of the waterline section and the pressure
//  patch of the hull (ship waves, X 400) for SFLOW and the NHFLOW ship-wave mode (X 10 3).

class sixdof_obj_2D : public sixdof_obj
{
public:
    
    sixdof_obj_2D(lexer*, ghostcell*, int);
	virtual ~sixdof_obj_2D();
    
    void initialize_shipwave(lexer*,ghostcell*,slice&,slice&);
    void update_position_2D(lexer*, ghostcell*,slice&);
    double Hsolidface_2D(lexer*, int,int);
    void updateForcing_box(lexer*, ghostcell*, slice&);
    void updateForcing_stl(lexer*, ghostcell*, slice&, slice&);
    void updateForcing_oned(lexer*, ghostcell*, slice&);
    void update_forcing_sflow(lexer*, ghostcell*, slice&, slice&, slice&, slice&, slice&, slice&, int);
    void solve_eqmotion_sflow(lexer*,ghostcell*,int,bool);
    void solve_eqmotion_oneway_sflow(lexer*,ghostcell*,int,bool);
    slice& amr_fs() {return fs;}
    // checkpoints (P 48, I 45): the slices of the body on the grid (level set of the waterline
    // section, draft, pressure patch, their stage values), name with the prefix
    void ckpt_2D_fields(const char*, const std::function<void(const char*,char,double*)>&, const std::function<void(const char*,char,int*)>&);

protected:
    
    void geometry_parameters_2D(lexer*, ghostcell*);
    void update_trimesh_2D(lexer*, ghostcell*);
    void ray_cast_2D(lexer*, ghostcell*);
    void draft_extension(lexer*, ghostcell*);   // X 411 1
    void ray_cast_2D_io_x(lexer*, ghostcell*,int,int);
    void ray_cast_2D_io_ycorr(lexer*, ghostcell*,int,int);
    void ray_cast_2D_x(lexer*, ghostcell*,int,int);
    void ray_cast_2D_y(lexer*, ghostcell*,int,int);
    void ray_cast_2D_z(lexer*, ghostcell*,int,int);
    void reini_2D(lexer*,ghostcell*,slice&);
    void ray_cast_2D_curv(lexer*, ghostcell*);   // curvilinear grid (G 50): waterline segments, exact distance
    double curv_dsm = 0.0;
    void disc_2D(lexer*,ghostcell*,slice&);
    void time_preproc_2D(lexer*);
    
    slice4 press,lrk1,lrk2,K,dts,fs,Ls,Bs,Rxmin,Rxmax,Rymin,Rymax,draft;
    sliceint4 cl,cr,fsio;

public:
    // SFLOW on a device (A 270) with the ship pressure (X 10 3, X 400 10): the level set, the draft and the pressure
    // only in a window of cells around the hull (ship_window); off (the default): the whole grid, as before
    void window_on(bool on) {wfirst = wfirst || (on && !wwin); wwin = on;}
    void window(int &i0, int &i1, int &j0, int &j1) const {i0 = wi0; i1 = wi1; j0 = wj0; j1 = wj1;}
protected:
    void ship_window(lexer*);
    bool wwin = false;
    bool wfirst = false;        // the window has just been switched on: the cells outside it far from the hull
    bool wcopy = false;         // ... and the level set of the whole grid to the copy of the SFLOW grid (fsglobal)
    int wi0 = 0, wi1 = 0, wj0 = 0, wj1 = 0;
};

// the cells of the window in the order of SLICELOOP4 (the whole grid without the window)
#define WSLICELOOP4 for(i=wi0; i<wi1; ++i) for(j=wj0; j<wj1; ++j) PSLICECHECK4

#endif
