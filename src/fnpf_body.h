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

#ifndef FNPF_BODY_H_
#define FNPF_BODY_H_

class lexer;
class fdm_fnpf;
class ghostcell;
class solver;
class fnpf_laplace;
class fnpf_fsf;
class slice;
class fnpf_amr;
class sixdof_obj;

#include<vector>
#include<functional>

// Interface between the FNPF time stepping and resolved bodies.
// The base class is the "no body" case: every hook is a no-op and the Laplace solver
// is returned unchanged, so fnpf_RK3/fnpf_RK4 call the hooks unconditionally and
// contain no body logic. create() returns fnpf_6DOF for X 10 > 0.
//
// initialize() is called once at t = 0 (inidisc_step2, after the sigma grid is set up),
// so the body output starts together with the initial fluid output.
// Per RK stage the scheme calls
//   stage()   with the tendencies deta/dt, dFifsf/dt of the current state, before the
//             stage value is formed (body loads and body RK stage),
//   surface() after the stage values eta/Fifsf are formed, before fsfdisc/sigma_update,
//   velocity() after the velocities of the end of the step are computed.
// Geometry and body-band extrapolation around the Laplace solve are hidden behind the
// solver returned by laplace().

class fnpf_body
{
public:
    static fnpf_body* create(lexer*, fdm_fnpf*, ghostcell*);
    
    // FNPF on a device (fnpf_RK3_device.cpp): the host keeps the state of the bodies within band_r columns of the
    // columns with a body node (fdm_fnpf::colmask)
    static const int band_r = 8;
    
    virtual ~fnpf_body(){}
    
    // once at t = 0 after the initial sigma grid, before the initial output
    virtual void initialize(lexer*, fdm_fnpf*, ghostcell*){}
    
    virtual void stage(lexer*, fdm_fnpf*, ghostcell*, solver*, fnpf_fsf*, slice&, slice&, int){}
    virtual void surface(lexer*, fdm_fnpf*, ghostcell*, slice&, slice&, int, int){}
    virtual fnpf_laplace* laplace(fnpf_laplace *plap){return plap;}
    // FNPF on a device (N 60 1, 2): the psi solves of the loads by the device instead of the Laplace solver (f the
    // start value and the solution, D the free-surface value; the face data of the solve set). data: 0 D of the host,
    // 1 D was made on the device (psi_data), 2 D is 0 (the unit modes)
    typedef std::function<void(lexer*,fdm_fnpf*,ghostcell*,double*,slice&,int data)> psi_solver;
    // ... and the free-surface value of psi_0 (stage iter): the device makes it on the whole free surface, from the
    // velocity of the body, its rotation rate and its centre v (nullptr: without V . grad phi); the host's D is that of
    // the columns within band_v, the rest of the band takes that of the device
    typedef std::function<void(lexer*,slice&,const double *v,int iter)> psi_data;
    static const int band_v = 4;
    // ... the columns whose velocities the loads read besides those at the hull (marked in col, i*knoy+j)
    virtual void load_columns(lexer*, ghostcell*, std::vector<unsigned char>&){}
    virtual void set_psi_solver(const psi_solver&, const psi_data&){}
    // theta-Robin (A 310 5, fnpf_theta), which assembles and solves its Robin system itself instead of
    // calling the Laplace solver: the body geometry on the current sigma grid before the assembly, the
    // body-band extrapolation of Fi after the solve, and the footprint columns (foot > 0.5: the free-surface
    // node inside the body), whose surface node is a Dirichlet node with the extended Fifsf, not a Robin row
    virtual void solve_pre(lexer*, fdm_fnpf*, ghostcell*){}
    virtual void solve_post(lexer*, fdm_fnpf*, ghostcell*, double*){}
    virtual slice* footprint_mask() {return nullptr;}
    // the last stage of the body integration in a time step: RK3 2, RK4 3, theta-Robin (Heun) 1
    static int last_stage(lexer*);
    // after velcalc_sig of the end of a time step (output, time step): velocities at the
    // body nodes
    virtual void velocity(lexer*, fdm_fnpf*, ghostcell*){}
    
    // mesh refinement (fnpf_amr, G 1): the body is represented on every grid of the
    // hierarchy; fnpf_amr calls these around its composite phi solve and after each patch
    // stage value; the psi solves of the loads run on all grids as well
    virtual bool present() const {return false;}
    virtual void amr_attach(fnpf_amr*){}
    virtual void amr_grids(lexer*, ghostcell*){}
    virtual void amr_geometry(lexer*, fdm_fnpf*, ghostcell*){}
    virtual void amr_post_solve(lexer*, fdm_fnpf*, ghostcell*, double*){}
    virtual void amr_surface(lexer*, ghostcell*, int, slice&, slice&, int){}
    virtual void amr_bodies(std::vector<sixdof_obj*>&){}

    // checkpoints (P 48, I 45): the state of the bodies (the same on all ranks) as a blob, the arrays
    // of the body on level 0 (ckpt_fields) and on a patch of the mesh refinement (amr_ckpt_fields,
    // the patch with lexer pp; the same list with nullptr when the patch has no body grid).  On a
    // restart amr_ckpt_grids makes the body grids of the patches of the checkpoint before their
    // arrays are read; ckpt_restore sets the bodies and sets up the grids without arrays.
    typedef std::function<void(const char*,char,double*)> ckpt_fd;
    typedef std::function<void(const char*,char,int*)> ckpt_fi;
    virtual void ckpt_state(lexer*, std::vector<double>&){}
    virtual bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&){return true;}
    // the state kept by every rank for its own columns (a rank blob); restore: the blob of this rank
    // (same decomposition) or those of all ranks of the checkpoint
    virtual void ckpt_rank_state(std::vector<double>&){}
    virtual void ckpt_rank_restore(const std::vector<std::vector<double>>&){}
    virtual void ckpt_fields(const ckpt_fd&, const ckpt_fi&){}
    virtual void amr_ckpt_fields(lexer*, const ckpt_fd&, const ckpt_fi&){}
    virtual void amr_ckpt_grids(lexer*, ghostcell*){}
};

#endif
