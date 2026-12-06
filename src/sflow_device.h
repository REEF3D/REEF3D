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

#ifndef SFLOW_DEVICE_H_
#define SFLOW_DEVICE_H_

#include <string>
#include <vector>

class lexer;
class fdm2D;
class ghostcell;
class ioflow;
struct sfl_launch;

//  SFLOW on a device (A 270): the explicit hydrostatic step with wetting
//  and drying in a closed basin, in single precision.
//
//  The device holds the whole state - level, discharges, velocities, wet
//  flags - in its own arrays and runs every stage of the step on them with
//  the kernels of sflow_device_kernels.h.  Between two outputs nothing comes
//  back to the host but four numbers per 64 cells for the time step, and
//  the cells along the open edges, from which the host sets their ghost
//  cells once per step: the fields of fdm2D are filled by pull() when an
//  output is due.
//
//    A 270 1  Metal - the GPU of an Apple Silicon Mac (sflow_device_metal.cpp,
//             in every macOS build)
//    A 270 2  reference - the same kernels in loops on the CPU, single
//             precision; for testing the device path on any machine
//    A 270 3  reference in double - the same scheme as the CPU path to
//             round-off; tells a difference of the scheme from one of the
//             precision
//
//  One rank, one Cartesian grid; edges closed or open (B 520 methods 3-6:
//  Riemann, Flather, clamped level, clamped discharge, with the tide
//  backgrounds B 510), Coriolis force.  unsupported() names what is not in
//  yet.

//  arrays of the device, in one block of memory
enum sfl_array {SFA_ETA0=0, SFA_ETA1, SFA_ETA2,     // level of the three stage states ...
                SFA_EL0, SFA_EL1, SFA_EL2,          // ... and the round-off carried with it
                SFA_UH0, SFA_UH1, SFA_UH2, SFA_VH0, SFA_VH1, SFA_VH2,
                SFA_U, SFA_V,
                SFA_DEP,                            // still water depth
                SFA_KS2,                            // g n^2 (Manning)
                SFA_FEX, SFA_FUX, SFA_FVX, SFA_FEY, SFA_FUY, SFA_FVY,
                SFA_KL,                             // factor of the positivity limiter
                SFA_FC,                             // Coriolis parameter (W 211)
                SFA_EDX, SFA_EDY,                   // state of the ghost cells of open edges, 5 numbers per cell of an edge
                SFA_CX, SFA_CY,                     // WENO coefficients of the faces, 36 arrays each
                SFA_RDX, SFA_RDY,                   // 1/dx, 1/dy of the cells
                SFA_RED,                            // results of sfl_reduce
                SFA_WET0, SFA_WET1, SFA_TMP,        // wet flags (stage, after wetdry), one byte per cell
                SFA_N};

//  parameters of a launch, in double; a backend converts them to its precision
struct sfl_host_par
{
    int nx, ny, nj, mode, a243, fric, rb, cor, oxm, oxp, oym, oyp, pass;
    double g, dt, a, a244, a531, psi, wdc, eps;
};

//  A backend runs the kernels on the arrays.  Launches are queued in order
//  and completed at sync(); the arrays are visible to the host (unified
//  memory on Apple Silicon) and may be used by it only between sync() and
//  the next launch.
class sflow_device_backend
{
public:
    virtual ~sflow_device_backend(){}

    //  "Metal GPU Apple M3 Max", "reference (CPU, single precision)"
    virtual std::string name() const=0;

    //  32 or 64: the size of a number in the arrays
    virtual int bits() const=0;

    //  one block of zeroed memory for all arrays; null with a message
    virtual char* alloc(long bytes,std::string &err)=0;

    //  queue a kernel; off: the byte offsets of the arrays in the block
    virtual void launch(const sfl_host_par &P,const sfl_launch &L,const long *off)=0;

    //  wait for everything queued; false with a message if the device failed
    virtual bool sync(std::string &err)=0;

    //  seconds the device was busy (Metal: GPU start to end of every command
    //  buffer); 0 where not measured
    virtual double busy() const {return 0.0;}
};

//  The Metal backend (sflow_device_metal.cpp) is part of every macOS build;
//  -DREEF3D_NO_METAL leaves it out.
#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
#define REEF3D_SFLOW_METAL 1
sflow_device_backend* sflow_device_metal_create(std::string &err);
#else
#define REEF3D_SFLOW_METAL 0
#endif

class sflow_device
{
public:
    //  why A 270 cannot run this case; empty if it can.  After the
    //  initialisation of SFLOW (the objects of the coupled models exist)
    static std::string unsupported(lexer*,fdm2D*,ioflow*);

    //  the backend of A 270; err if it is not available
    sflow_device(lexer*,fdm2D*,std::string &err);
    ~sflow_device();

    bool ok() const {return be!=nullptr;}
    std::string name() const;

    //  the state of fdm2D to the device (start of the run)
    void push(lexer*,fdm2D*);

    //  one time step p->dt (queued)
    void step(lexer*);

    //  Open edges (B 520 methods 3-6), side 1: x-, 2: x+, 3: y-, 4: y+.  Before a step, with the device waited
    //  for: the cells along an edge (edge_get: level, depth, velocities, wet flag of cell n), from which the
    //  host sets the ghost cells of the step (sflow_f::device_edges), and that state to the device (edge_set:
    //  own = the level eg is held over the step, otherwise the ghost cells take the level of the cell)
    bool edge_open(int side) const;
    int edge_cells(int side) const {return side<=2 ? ny : nx;}
    void edge_get(int side,int n,double &eta,double &wl,double &u,double &v,int &wet) const;
    void edge_set(int side,int n,bool own,double eg,double ug,double vg);

    //  waits for the device; the time step of the next step from the state
    //  (sflow_etimestep): p->dt, p->dt_old, p->umax, p->vmax.  False if the
    //  device failed or the state is not finite (p->umax is then NaN)
    bool timestep(lexer*,ghostcell*);

    //  the state of the device to fdm2D: eta, WL, hp, UH, VH, U, V and the
    //  wet flags of the cells (the caller sets ghost cells and diagnostics)
    void pull(lexer*,fdm2D*);

    //  seconds: the device busy, the host waiting in timestep() and pull()
    double busy_time() const;
    double wait_time() const {return twait;}
    long memory_bytes() const {return off[SFA_N];}

private:
    void launch(int k,const int *a,int na);
    void stage(int in,int out,double a);
    void edges(int lv,int pass);
    long edge_q(int side,int n) const;
    double get(int a,long q) const;
    void set(int a,long q,double v);

    sflow_device_backend *be=nullptr;
    char *base=nullptr;
    long off[SFA_N+1];
    sfl_host_par P;
    int nx=0, ny=0, ni=0, nj=0, nb=0;
    long N=0;
    int bits=32;
    int rk=3;        // stages
    int wc=0;        // the array of the current wet flags
    bool anyopen=false;
    double twait=0.0;
    std::string fail;
};

#endif
