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
//  solve_outer() does the defect correction itself (outer() on): x, the right-hand side and the exact rows of the leaf
//  unknowns lie in the memory of the device as pairs of single-precision numbers (double-float, about 48 bits), the device
//  fills the covered columns and those around the patches, forms the residual, solves for the correction and adds it until
//  |r| <= tol |b|.  The ranks write x and b before it and read x after it.  The caller checks the first solve of a layout
//  against its own residual.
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
    //  want_outer: with the memory for solve_outer where the device allows it
    bool setup(reefmg_core *core0,int nz,const std::vector<rmc_patch> &patches,std::string &err,bool want_outer=false);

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
    //  numbers: the couplings of the regular columns from their numbers in the memory of the outer iteration, 1 those that
    //  change in time, 2 all (a column has become regular); 0: the ranks have written them; 3: none, the kernels take the
    //  regular columns (act 2, the others with plane 4 of dx_mc 0) from their numbers (reefmg_device::set_columns)
    void coarsen(bool changed,int numbers=0);
    //  the device of level 0 goes back to the core's own solves (reefmg_core)
    void leave();

    //  A e = f (RMG_F of all levels, 0 at the unknowns that are no leaves) to the reduction tol; e in RMG_U.  The
    //  iterations; rel: the reduction reached (single precision).  kind 0, 1: of two kinds of solve with their own
    //  number of iterations queued at once.  Collective
    int solve(double tol,int maxit,double &rel,int kind=0);

    //  the outer iteration on the device: whether its memory is there; that of level l (rmg_dxlay): x and b, two floats per
    //  node (the value and its low part), the numbers of the regular columns (RMG_MCN planes) and their low parts, the factors
    //  of the layers, the class of a column (rmg_kern::rmg_dx_resid)
    bool outer() const {return dxon;}
    float* dx_x(int l) const {return (float*)(L[l].dxm+L[l].dx.x);}
    float* dx_b(int l) const {return (float*)(L[l].dxm+L[l].dx.b);}
    float* dx_mc(int l) const {return (float*)(L[l].dxm+L[l].dx.mc);}
    float* dx_mcl(int l) const {return (float*)(L[l].dxm+L[l].dx.mcl);}
    float* dx_ml(int l) const {return (float*)(L[l].dxm+L[l].dx.ml);}
    float* dx_mll(int l) const {return (float*)(L[l].dxm+L[l].dx.mll);}
    unsigned char* dx_cls(int l) const {return (unsigned char*)(L[l].dxm+L[l].dx.cls);}

    //  the rows of the unknowns that are not in a regular column: this rank has n[l] of them on level l with up to w
    //  couplings (collective, before they are written).  Entry t of this rank: place li[at+t], the places of the couplings
    //  li[(m+1) cap + at + t], m < the w of rowmem (-1 none), the coefficients cf[2 (m cap + at + t)] with the low part behind
    struct rowmem {int *li; float *cf; int at, cap, w;};
    void rows(const std::vector<int> &n,int w);
    rowmem row(int l) const;

    //  x (dx_x) such that |b - A x| <= tol |b| (tol < 0: -tol times the residual of the start), sc = 1/|b|; the iterations,
    //  -1 if it was not reached.  rn, r0: the last and the first residual over |b|.  kind as in solve().  Collective
    int solve_outer(double tol,int maxit,double sc,int kind,double &rn,double &r0);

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
        int nfill=0,nsib=0,nres=0,npro=0,mfill=1,mres=1;
        rmg_dxlay dx;                   // solve_outer: its memory, shared
        char *dxm=nullptr;
        int rn=0,rat=0,rcap=0;          // the list of rows: all entries, the first one of this rank, the room
        long ri=0,rc=0,ro=0;            // its offsets in rowm: places, coefficients, the block of the level
    };

    struct list
    {
        std::vector<int> dst;
        std::vector<std::vector<std::pair<int,float> > > src;
    };

    void release();
    char* shared(long n,MPI_Win &w);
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
    void iterate(int first,int n,int maxit);
    void dx_residual(float sc);

    // aux memory of a device; AX_RES, AX_XRES: on the coarser level
    enum {AX_LEAF=0,AX_FILL=1,AX_SIB=3,AX_RES=5,AX_PRO=7,AX_XRES=9,AX_DX=11,AX_ROWS=12};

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
    bool dxon=false;
    MPI_Win dxwin=MPI_WIN_NULL,rowwin=MPI_WIN_NULL;
    char *rowm=nullptr;
    int roww=7;
    int nout[2]={2,2},batcho[2][4]={{2,2,1,1},{2,2,1,1}};    // solve_outer: the steps of the last solve, their iterations
};

#endif
