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

#ifndef NHFLOW_DEVICE_MB_H_
#define NHFLOW_DEVICE_MB_H_

#include<string>
#include"reefamr.h"
#include<vector>
#include<utility>

class lexer;
class fdm_nhf;
class ghostcell;
class nhflow_amr;
class ioflow;
class nhflow_device;
class nhflow_momentum_SI;
class nhflow_device_backend;
struct nhf_arena;
struct nhflow_stage_obj;

//  NHFLOW on a device (N 60) on the multi-block grid (G 50 1 with the blocks of DIVEMesh R 20 1): the hydrostatic
//  semi-implicit step (A 510 12/13) of nhflow_amr::si_step on one rank, without patches.  Every grid (the native grid and
//  the blocks 1..) has its own nhflow_device, all in one memory (nhf_arena), so that the cells around the blocks and the
//  ring of the native grid take the values of the cells they stand for on the device (nhk_mbfill).  The parts of the step
//  run on every grid in the order of nhflow_amr::si_step; the eta system of all grids is one, solved by the host
//  (nhflow_amr::si_solve with the rows of the devices).
class nhflow_device_mb
{
public:
    //  why the device cannot run this multi-block case; empty if it can
    static std::string unsupported(lexer*,nhflow_amr*);

    //  the devices of all grids; nullptr and err if they cannot be made
    static nhflow_device_mb* create(lexer*,fdm_nhf*,ghostcell*,ioflow*,nhflow_amr*,std::string &err);
    ~nhflow_device_mb();

    void step(lexer*,ghostcell*);
    void push(lexer*);                      // the state of all grids from the CPU (and the objects of the step: si_push)
    void pull(lexer*,bool all);             // the state of all grids to the CPU (all: every field, else the level)
    bool reduce(double *mx,bool &dry,double &wlmin);
    void maxima(double &um,double &vm,double &wm,double &hm,double &cadv,double &cvis);
    void check(lexer*,std::vector<std::pair<std::string,double>>&);
    void cpu_step(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&);   // the check mode: the CPU step of all grids

    int grids() const {return int(dev.size());}
    nhflow_device* grid(int n) {return dev[n];}
    long cells() const;
    long memory_bytes() const;
    std::string name() const;
    std::string info() const;
    double dxmin() const {return dxm;}
    bool vcycles_on() const {return vdev;}
    std::string failure() const;

private:
    nhflow_device_mb() {}

    nhflow_amr *amr=nullptr;
    nhflow_device_backend *be=nullptr;
    nhf_arena *ar=nullptr;
    std::vector<nhflow_device*> dev;        // 0 the native grid, then the blocks of lev[0]
    std::vector<int> gid;                   // their grid ids of nhflow_amr (-1 the native grid)
    std::vector<lexer*> lx;
    std::vector<fdm_nhf*> fd;
    std::vector<nhflow_momentum_SI*> sm;
    double dxm = 1.0e20;

    // the fills (nhk_mbfill)
    enum {S_E0, S_WL, S_U, S_V, S_W, S_UH, S_VH, S_WH, S_P, S_OMF, S_SUD, S_SVD, S_WET, S_DEEP,
          S_TC0, S_TC1, S_TX0, S_TX1, S_N};
    long nfill=0, offL=0, offT=0;
    bool hasP=false;                        // the pressure array (the projection)
    //  the tracers (A 600) and the density (A 620) of all grids in lockstep, as nhflow_amr::si_tracer: the substeps of
    //  the largest ratio of all grids, the cells around the blocks and the ring filled before the flushed layers, before
    //  the update and at the end; the log over the own cells of all grids, the gauges in the grid of their nearest cell
    int tnt = 0;
    int tnsub = 1;
    double trmax = 0.0;
    std::vector<int> tgown;                 // the gauges: the grid of each (-1: none)
    std::vector<double> tgdist;
    void tr_setup();
    void tr_fill(bool flushed);
    void tr_run(lexer*,int phase);
    void tr_log(lexer*);
    void fill(std::initializer_list<int> slots);
    void fill_state();                      // nhflow_amr::fill_level0 with bc_patch, and si_fillF
    void solve(lexer*,ghostcell*);          // the eta system of all grids (the host)
    //  single precision (N 60 1, 2): the V-cycles of the preconditioner of the eta system (reefamr::rsi_ras) on the
    //  REEFMG device of every grid (nhflow_device::srmg), the Krylov iteration of all grids on the host
    bool vdev = false;
    bool vcycles(std::vector<reefamr::rsi_vjob>&);
    long nvc = 0, nvcrows = 0;
    double tvc = 0.0;

    // the blocks with open faces (G 54, B 522: ioflow_amr_block): their boundary values from the host (nhflow_device::hbc)
    struct hostbc
    {
        int n = 0;                          // the grid
        std::vector<int> cols;              // the columns the boundary routines read or write (the edge cells, the ghost cells)
        std::vector<int> ghost;             // ... of them the ghost cells (the stage arrays, rkinflow_nhflow)
        std::vector<double> te;             // eta kept (fsfinflow_nhflow)
    };
    std::vector<hostbc> hb;
    void host_bc(hostbc&,int);
    long nhbc = 0;
    double thbc = 0.0;

    long ssolves=0;
    double ssolve_t=0.0;
    ghostcell *pgc=nullptr;
};

#endif
