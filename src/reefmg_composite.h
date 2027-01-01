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


#ifndef REEFMG_COMPOSITE_H_
#define REEFMG_COMPOSITE_H_

#include"reefmg_core.h"
#include"reefmg_device.h"
#include<mpi.h>
#include<string>
#include<vector>

//  The composite Laplace solve of a refined grid (G 1, fnpf_amr) on a device: N 16 with mesh refinement.
//
//  One device hierarchy per refinement level: level 0 is that of the REEFMG core of the whole grid (reefmg_core with the
//  Krylov vectors on the device), every refined level one more hierarchy that holds all its patches.  The patches lie
//  at their true places in the box around them where they fill enough of it (siblings that touch are then coupled in
//  the V-cycle), else packed next to each other.  All devices queue their work into one order (reefmg_device::join).
//
//  solve() is the inner solve of a defect correction in single precision: BiCGStab over the leaf unknowns of all
//  levels, preconditioned by one multiplicative FAC sweep (V-cycle of level 0 on the residual restricted into the
//  covered columns; level by level the correction interpolated into the patches, the columns around them filled, a
//  V-cycle on the residual), as fnpf_amr::lap_prec.  The caller holds the exact operator, the residual and the
//  convergence test in double, so the solution does not depend on the device: the interpolation weights here are those
//  away from solids and dry cells.
//
//  All ranks of the communicator are on one node: they write the rows, the leaf flags and the right-hand side of their
//  patches into shared memory and read the correction there; rank 0 runs the device.

struct rmc_patch
{
    int lev;            // 1, 2, ...
    int I0,I1,J0,J1;    // cells of the level, inclusive, counted over the whole grid
};

class reefmg_composite
{
public:
    reefmg_composite();
    ~reefmg_composite();

    //  core0: the core of level 0, its device with the Krylov vectors; patches: all patches of all ranks, the same list
    //  on every rank (called again for every new layout).  false: err (collective)
    bool setup(reefmg_core *core0,int nz,const std::vector<rmc_patch> &patches,std::string &err);

    //  the memory of level l (0: level 0) for this rank: array a (rmg_array), the leaf flags, the place of cell (i,j) of
    //  patch n (level 0: cell (i,j) of this rank, n -1) in layer 0 and the stride of a layer
    float* array(int l,int a) const;
    unsigned char* activity(int l) const;
    unsigned char* leaf(int l) const;
    int place(int n,int i,int j) const;
    int stride(int l) const {return (int)L[l].lay->sk;}

    //  the rows, activities and leaf flags of all levels are written: the coarse operators.  changed: an activity or a
    //  leaf flag of this rank has changed since the last call, or the device was used by the core of level 0 meanwhile
    //  (the vectors are cleared then)
    void coarsen(bool changed);

    //  A e = f (RMG_F of all levels, 0 at the unknowns that are no leaves) to the reduction tol; e in RMG_U.  The
    //  iterations; rel: the reduction reached (single precision).  kind 0, 1: of two kinds of solve with their own
    //  number of iterations queued at once.  Collective
    int solve(double tol,int maxit,double &rel,int kind=0);

    int levels() const {return (int)L.size();}
    std::string info() const;
    long sweeps() const {return nsweep;}         // rank 0: the FAC sweeps and solves so far
    long solves() const {return nsolve;}
    double device_time() const {return tdev;}    // rank 0: the time in solve()
    double busy_time() const;                    // rank 0: the time the device was busy (Metal)
    std::string profile() const;                 // rank 0: by kernel, with REEFMG_DEVICE_PROFILE=1 (Metal)

private:
    struct level
    {
        int nx=0,ny=0;                  // the grid of the hierarchy
        int X0=0,Y0=0;                  // true places: the first cell
        bool packed=false;
        int nlev=1;
        const rmg_layout *lay=nullptr;
        char *mem=nullptr;              // level 0 of the hierarchy, shared
        unsigned char *lf=nullptr;      // the leaf flags, shared
        bool copy=false;                // rank 0: the device could not take the shared memory
        reefmg_device *dev=nullptr;     // rank 0
        int nfill=0,nsib=0,nres=0,npro=0,mfill=1;
    };

    struct list
    {
        std::vector<int> dst;
        std::vector<std::vector<std::pair<int,float> > > src;
    };

    void release();
    void lists(int l);
    int upload(int l,int il,const list &G);
    int find(int l,int I,int J) const;       // the patch of level l that holds the cell, -1 none
    int cell(int l,int I,int J) const;       // the place of a cell of level l (patch cells, filled cells), -1 none
    void weights(int l,int I,int J,bool cubic,std::vector<std::pair<int,float> > &w) const;

    void fill(int x);
    void ghosts(int l,int x);
    void apply(int x,int y);
    void prec(int r,int z);
    void vcycle(int l,int f,int u);
    void gate(int g);
    void axpyk(int w,int a,int b,int ks);
    void axpyk_dot(int w,int a,int b,int h,int ks);
    void dot2(int a,int b,int c,int d);
    void reduce(int op,int first,float tol,float maxit,bool begin);

    enum {AX_LEAF=0,AX_FILL=1,AX_SIB=3,AX_RES=5,AX_PRO=7};   // aux memory of a device; AX_RES: on the coarser level

    reefmg_core *core;
    MPI_Comm comm;
    int rank,nz;
    std::vector<level> L;
    std::vector<rmc_patch> P;
    std::vector<int> px,py;                  // the place of the first cell of a patch in the grid of its level
    std::vector<std::vector<int> > owner;    // rank 0: patch of every place of a level's true box
    std::vector<std::vector<int> > ghost;    // rank 0: place of the filled cells, by the same box grown by GR
    std::vector<int> bx0,by0,bnx,bny;
    MPI_Win win;
    double tdev;
    long nsweep=0, nsolve=0;
    int batch[2]={1,1};
};

#endif
