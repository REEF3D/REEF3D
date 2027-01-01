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
Architect: Hans Bihs
--------------------------------------------------------------------*/


#ifndef KOMEGA_DEVICE_H_
#define KOMEGA_DEVICE_H_

#include"cfd_device.h"
#include"weno_nug_func.h"
#include<vector>

class lexer;
class fdm;
class ghostcell;
class ioflow;
class field;
class komega_IM1;
struct cfd_host_par;

using namespace std;

// The k-omega model of the one-step scheme on a device (N 60, one rank): komega_IM1::start with k, omega and the
// eddy viscosities resident there. Per step the velocities, the viscosity (and the level set with T 36) go out; the
// rows of k and of omega are made by kernels (cfk_krow: the convection of T 12 5, the diffusion, the sources;
// cfk_kwall: the wall laws), solved with Jacobi sweeps, and k, omega and the eddy viscosity come back for the
// time step, the output and the diffusion of the momentum.
//
// What depends on the boundary conditions is taken from the host once and again when the flags change: the ghost
// cells (cfd_ghost_map of start4 with gcv 20, 30 and 24), the values inside solids (solid_forcing_lsm on the
// numbers of the cells), the zone factor of the wave generation (turb_relax on a field of ones), the wall
// laws (compared with komega_bc on random numbers). What is not such a map stays on the host.
//
// The inflow: no gradient in the ghost cells, or with a discharge inflow (B 60) the profiles of
// rans_io::inflow_turb, made on the host and sent in every step, as fixed values beyond the face; with them the
// eddy viscosity of the first four cells, which ioflow_f::inflow limits in the air.
class komega_device : public weno_nug_func
{
public:
    komega_device(lexer*);
    virtual ~komega_device();

    // N 60 asks for a device and the run is one the kernels cover; if not, the reason once on rank 0
    static bool use(lexer*);

    // the step of komega_IM1::start; false: nothing changed on the host, which takes the model from here on
    bool start(lexer*,fdm*,ghostcell*,ioflow*,komega_IM1*);

    // for a checkpoint: what the host does not have after each step (the unlimited eddy viscosity, k and omega of
    // the last step) to its fields; the next step is that of a restart
    static void host();
    // the inflow has limited the eddy viscosity in the columns next to it: these cells to the device, where the
    // diffusion reads it (cfd_share)
    static void eddy_inflow(lexer*, fdm*);

private:
    enum {PLAN=60};

    void build(lexer*,fdm*,komega_IM1*);
    bool lists(lexer*,fdm*,ghostcell*,ioflow*,komega_IM1*);
    bool walls(lexer*,fdm*,ghostcell*,komega_IM1*);
    void par(lexer*,cfd_host_par&) const;
    bool sweeps(lexer*,cfd_host_par,int eq,double small,long x);
    void ghosts(lexer*,int m,long at);
    void copies(lexer*,long at);
    bool stop(lexer*,const std::string&);

    cfd_device *dev = nullptr;
    bool made = false, failed = false, there = false;
    long ncell = 0;

    // k and omega, the field the sweeps go through, nu_t0, nu_t with the zone factor
    long oA[2]={}, oX=0, oE0=0, oE=0;
    long oU=0, oV=0, oW=0, oVI=0, oPH=0, oWD=0, oRO=0, oRW=0, oOUT=0, oRS=0, oFC=0, oDP=0;
    long oDN[3]={}, oDX[3]={}, oQ[3]={}, oC[3]={}, oI[3]={};

    // the bytes of the cells, the ghost cells (k, omega, nu_t, the inflow), the copies into the solids, the walls (those of
    // omega come after those of both)
    long capg = 0, capc = 0, capw = 0;
    long bG[4]={}, oG[4]={}, nG[4]={}, bC=0, nC=0, bW=0, oWL=0, nW=0;

    std::vector<int> kflag, ksolid;
    std::vector<int> edge, slab;        // the entries beyond two sides or more; the columns next to an inflow
    long kgen = -1;                     // cfd_flags_same
    long lU = 0, lV = 0, lW = 0, lVI = 0;   // where the kernels read the velocities and the viscosity
    int kcount[3] = {-1,-1,-1};
    std::vector<unsigned char> take[3];     // the cells of k, omega and nu_t that come back
    std::vector<unsigned char> cells;       // the cells of the loop
    double big[2] = {-1.0,-1.0};            // the largest k and omega in them (-1: not known)

    // the pairs of sweeps of the last step (k, omega); from the start again with each checkpoint, as in a restart
    int plan[2] = {2,2};
    std::vector<int> inq, inc;              // the ghost cells at the inflow, the first four cells behind it

    komega_IM1 *mod = nullptr;              // the model of the host
    static komega_device *holder;

    cfd_device_clock clock;
};

#endif
