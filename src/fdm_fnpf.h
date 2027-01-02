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

#ifndef FDM_FNPF_H_
#define FDM_FNPF_H_

#include"field5.h"
#include"fieldint5.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"sliceint4.h"
#include"sliceint5.h"
#include"increment.h"
#include"vec.h"
#include"vec2D.h"
#include"matrix_diag.h"
#include"matrix2D.h"
#include<functional>
#include<memory>
#include<vector>

class fnpf_fsf_rows;
class lexer;
class ghostcell;
class fnpf_ice;

using namespace std;

class fdm_fnpf : public increment
{
public:

    fdm_fnpf(lexer*);
   
    field5 test;    // allocated with P 23 1 only (printed)
    fieldint5 nodeval;
    
    slice4 eta,eta_n,WL;
    slice4 bed,depth;
    slice4 Fifsf,Fz;
    slice4 K;
    sliceint4 etaloc,wet_n,breaking,breaklog,bc;
    
    slice4 Fx,Fy;
    slice4 Ex,Ey;
    slice4 Exu,Eyu;  // eta gradient for the kinematic FSBC, equal to Ex,Ey
    slice4 Exx,Eyy;
    slice4 Bx,By;
    slice4 Bxx,Byy;
    slice4 coastline;
    slice4 vb;
    slice4 test2D;
    slice4 Hs;
    
    sliceint5 nodeval2D;
    slice4 breaking_print;
    
    // U, V, W of the surface node when the 3D velocities are not stored (fnpf_memory.h): the time
    // step and the free-surface output read only these
    slice4 Us,Vs,Ws;
	
    //  Rows the Laplace assembly writes, and rows the 2D damping system
    //  writes.  Declared before rhsvec/M and xvec/rvec/N so they are
    //  initialised first and can size them.
    const int laprows;
    const int slicerows;

    vec rhsvec;
    vec2D xvec,rvec;
    double *Fi,*Uin,*U,*V,*W;
    
    // resolved 6DOF bodies (X 10 > 0): body id per sigma node (0: fluid, < 0: fluid, a part of the faces of the
    // cell closed by the hull), the Neumann data of the hull at these nodes, see fnpf_6DOF
    double *FBF=nullptr,*FBu=nullptr,*FBv=nullptr,*FBw=nullptr;
    // the part of the face between a node and the next one in x, y and sigma that the hull closes (0 .. 1),
    // sixdof_obj_fnpf::face_cuts_fnpf
    double *FBx=nullptr,*FBy=nullptr,*FBz=nullptr;
    long bodygeo = 0;       // counts the geometries of the bodies (fnpf_6DOF::geometry)
    // the hull next to the surface, per column: its flux |V.S| and the area |(S_x,S_y)| seen from the side; the ratio is
    // the speed of its waterline over the water ahead (fnpf_6DOF::waterline_speed), read by fnpf_breaking::hull_jet
    // hullw: the area times the vertical speed of the water ahead
    std::unique_ptr<slice4> hullq, hulls, hullw;

    matrix2D N;
	matrix_diag M;    
    
    double gi,gj,gk;
    double wd_criterion;
    
    // FNPF ice floes (A 380), nullptr when off; read by the dynamic FSBC
    fnpf_ice *ice = nullptr;

    // RK3 with fnpf_laplace_planes and without wetting and drying: the loops of the free surface over whole rows
    // (fnpf_fsf_rows.h); nullptr otherwise
    fnpf_fsf_rows *rows = nullptr;
    
    // pressure on the free surface per column [Pa] ([IJ] as the slices), lidp + lidt*lidq, nullptr when off; read by the
    // dynamic FSBC: the shells of REEF3D::CORAL on the water (coral.txt fluid_sheet, coral/reef3d/coral_sheet_fnpf.h),
    // the losses at the skirts of pontoons (skirt_loss ... reaction, coral/reef3d/coral_skirt_fnpf.h; without lidw).
    // lidt: the time of the stage in the step, 0 .. 1 (fnpf_rk::stage_tendency)
    double *lidp = nullptr, *lidq = nullptr;
    double lidt = 0.0;
    // the covered part of each column, with ghost cells (fnpf_rk::lid_short)
    slice4 *lidw = nullptr;
    
    // the 3D velocities for an output (volume, regression dump) when they are not stored: made from
    // Fi as the last velocity update made them (vel_state 0 none: zero, 1 velcalc_sig, 2 velcalc_sig
    // and the coastline damping of the RK step); vel3D_fill is set by the RK scheme
    int vel_state = 0;
    std::function<void(lexer*,ghostcell*)> vel3D_fill;

    // while a device holds the state (fnpf_device, N 60) the slices of the host are filled on demand:
    // state_fill(p,pgc,1) eta, (p,pgc,2) the slices of the state with sigma as the CPU step leaves them;
    // step_max: umax, vmax, wmax, viscmax of the step for the time step (false: not from a device)
    std::function<void(lexer*,ghostcell*,int)> state_fill;
    // step_cells: i, j, WL of the cells that decide on the step of the cut-off mode (false: not from a device)
    std::function<bool(lexer*,double*)> step_max;
    std::function<bool(lexer*,std::vector<double>&)> step_cells;

    // while a device holds the state: the slices, the potential and the 3D velocities only in the columns around
    // the points of the point outputs (P 65, P 85, P 88, P 140); false when it cannot (the printer then fills all).
    // colmask: while set, the column loops of sigma_update, fsfbc_sig, bedbc_sig and velcalc_sig skip the columns
    // farther than their radius from those points (the Chebyshev distance in columns, 127 for far)
    std::function<bool(lexer*,ghostcell*)> vel3D_local;
    // while a device holds the state: the slices, the potential and the 3D velocities around points (x, y, z
    // triples) before a sampler reads them (CORAL's sampled kinematics, coral_sampler_fnpf); unset on the CPU
    std::function<void(lexer*,ghostcell*,const std::vector<double>&)> points_fill;
    const signed char *colmask = nullptr;
    // resolved bodies on the CPU (fnpf_6DOF::window): 0 in the columns around the hulls, outside of which FBF, FBx, FBy and
    // FBz are 0 (ghost columns too, IJ); nullptr: not known
    const signed char *hullmask = nullptr;
    // FNPF on a device with resolved bodies (fnpf_RK3_device.cpp): the columns of colmask at most 1 (i, j pairs in the
    // order of ILOOP JLOOP), ncolband of them; the assembly of the body columns (fnpf_laplace_cds2, assemble_only)
    // visits only these while colmask is set
    const int *colband = nullptr;
    int ncolband = 0;
    bool vel3D_make(lexer*,ghostcell*);
    void vel3D_free(lexer*);
};

#endif
