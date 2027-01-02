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
Architect: Hans Bihs
--------------------------------------------------------------------*/


#ifndef WENO_HJ_DF_DEVICE_H_
#define WENO_HJ_DF_DEVICE_H_

#include"convection.h"
#include"cfd_device.h"
#include"weno_nug_func.h"
#include<vector>

class lexer;
class fdm;
class field;
class cfd_device;
class weno_hj_df_nug;
class ghostcell;
struct cfd_host_par;

using namespace std;

// The level set convection of F 35 5 (weno_hj_df_nug with the plain divided differences, X 45 0) with
// its loop over the cells as the kernel cfk_lshj on a device (N 60 2: the reference device in single
// precision, N 60 3: in double), for the level set of the one-step schemes moved with the scheme of
// F 35 (N 40 5, 6 with N 63 1-3). The host hands over the level set of the stage and the velocities
// with their ghost cells, the device works out -u phi_x - v phi_y - w phi_z with the upwind WENO5
// derivatives, and the host adds it to L as weno_hj_df_nug does; the narrow band of F 48 is a mask.
// The operations and their order are those of weno_hj_df_nug::aij: in double the result is its.
//
// As godunov_device, this checks the kernel against the CPU code; the fields are converted in and
// out at every call.
//
// Everything else stays with weno_hj_df_nug (held here): other variables than the level set (ipol
// 1, 2, 3, 5), and, with the reason printed by use(), the WENO-Z and TENO weights (F 37), X 45 1-6,
// the fluxes of a porous medium (B 200, S 10 2), the mesh refinement (G 1).
class weno_hj_df_device final : public convection, public weno_nug_func
{
public:
	weno_hj_df_device(lexer*);
	virtual ~weno_hj_df_device();

	void start(lexer*,fdm*,field&,int,field&,field&,field&) override final;

    // the SSP-RK stages of the level set with the level set kept on the device (convection.h): the
    // velocities and the level set go to the device once, the stages (cfk_lshj, cfk_lscomb) run there,
    // and between two stages only the cells next to the ghost cells come back and the ghost cells the
    // host then sets (ghostcell::start4) go out; the level set comes back once at the end
    bool ls_stages(lexer*,fdm*,ghostcell*,field&,field&,field&,field&,int,int) override final;

    // N 60 asks for the device and the run is one the kernel covers; if not, the reason once on rank 0
    static bool use(lexer*);

private:
    void build(lexer*);
    void shells(lexer*);
    void par(lexer*,cfd_host_par&,bool band);

    weno_hj_df_nug *cpu = nullptr;
    cfd_device *dev = nullptr;
    bool failed = false;
    long ncell = 0;
    std::vector<double> buf;

    long oF=0, oU=0, oV=0, oW=0, oOUT=0, oRK=0;

    // the cells the host needs for the ghost cells (fluid cells next to a cell that is none) and the
    // cells it sets (no fluid cell, next to one), for the flags they were made from
    std::vector<int> pull, push;
    std::vector<unsigned char> shellflag, cur;

    // the ghost cells of the level set by a kernel (cfd_ghost_device.h), one rank
    bool ghosts(lexer*,ghostcell*,int gcv);
    long flaggen = -1;                  // cfd_flags_same
    std::vector<int> kflag;             // the flags the bytes and lists are made from
    long kgen = 0, ggen = -1, capg = 0, bG = 0, oG = 0, ng = 0;
    int ggcv = -1, gcount = -1;
    bool gok = false;

    cfd_device_clock clock;
    long oXP[3]={}, oQ[3]={}, oC[3]={}, oI[3]={};
};

#endif
