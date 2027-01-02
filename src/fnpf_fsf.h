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

#ifndef FNPF_FSF_H_
#define FNPF_FSF_H_

class lexer;
class ghostcell;
class fdm_fnpf;
class slice;

using namespace std;

class ioflow;

class fnpf_fsf 
{
public:
    // deleted through fnpf_fsf* (fnpf_amr): without a virtual destructor the derived destructors (fnpf_breaking: the
    // crest tracking) did not run
    virtual ~fnpf_fsf() {}
   
    virtual void fsfdisc(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&)=0;
    virtual void fsfdisc_ini(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&)=0;
    virtual void kfsfbc(lexer*,fdm_fnpf*,ghostcell*)=0;
    virtual void dfsfbc(lexer*,fdm_fnpf*,ghostcell*,slice&)=0;
    virtual void fsfwvel(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&)=0;
    virtual void wetdry(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&)=0;
    virtual void breaking(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double)=0;
    // the relaxation zones for the breaking models (A 350 4), once
    virtual void breaking_zones(lexer*,ioflow*) {}
    // A 350 5: absorbing surface pressure of the breaking crests in the dynamic FSBC tendency fk (ek: eta_t)
    virtual void absorb(lexer*,fdm_fnpf*,slice&,slice&) {}
    // the state of the breaking model before a time step that may be repeated (A 310 5, A 406), and back to it
    virtual void breaking_save(lexer*,fdm_fnpf*) {}
    virtual void breaking_restore(lexer*,fdm_fnpf*,ghostcell*) {}
    // FNPF on a device (fnpf_device): the coefficients of the absorbing pressure of A 350 5 (absorb), per cell of the
    // slice; nullptr without
    virtual const double* absorb_pa() {return nullptr;}
    // ... the least viscosity vb of the coastline (A 358 1) for the present wet flags, without the thin film of A 337 2, 3
    virtual void coast_floor(lexer*,fdm_fnpf*,ghostcell*,slice&) {}
    // the part of the time step the next coastline_eta and _fi stand for (fnpf_rk::stage_surface), for the absorbing shore
    // of linear runs (fnpf_fsfbc_wd)
    double coast_alpha = 1.0;
    virtual void coastline_eta(lexer*,fdm_fnpf*,ghostcell*,slice&)=0;
    virtual void coastline_fi(lexer*,fdm_fnpf*,ghostcell*,slice&)=0;
    virtual void coastline_fi_ini(lexer*,fdm_fnpf*,ghostcell*,slice&)=0;
    virtual void coastline_vel(lexer*,fdm_fnpf*,ghostcell*,double*)=0;
    // the same on the surface velocities (no 3D U, V, W, fnpf_memory.h)
    virtual void coastline_vel_sl(lexer*,fdm_fnpf*,ghostcell*,slice&) {}
    virtual void damping(lexer*,fdm_fnpf*,ghostcell*,slice&,int,double)=0;

    // FNPF on a device (fnpf_device), dynamic wetting and drying (A 343 2): the flag update of the first stage of a
    // step on the host (all: with the rest of wetdry), from the stage values eta, Fifsf after their relaxation (the
    // base state in c->eta, c->Fifsf); the number of cells whose flag changed, -1 without a flag update. The cells
    // that may wet and dry (wetcoast).
    virtual int wd_flags(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,bool) {return -1;}
    // ... the flag update of a step in which the device found no cell whose flag can change: its bookkeeping alone
    // (the ages of the wet cells, the flags of the start of the step), -1 without a flag update
    virtual int wd_flags_quiet(lexer*,fdm_fnpf*,ghostcell*) {return -1;}
    virtual int wd_runup(lexer*,int,int) {return 0;}
    // ... the bed curvature of fsfdisc without the coast rule (Bxx, Byy = 0 next to a dry cell), every cell
    virtual void wd_bed(lexer*,fdm_fnpf*,slice&,slice&) {}
    // ... the limit of the jet at a resolved hull (X 10) on c->Fz, part of fsfwvel on the CPU
    virtual void hull_jet(lexer*,fdm_fnpf*,ghostcell*) {}
    
};

#endif
