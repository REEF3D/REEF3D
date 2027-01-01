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


#ifndef CFD_DEVICE_H_
#define CFD_DEVICE_H_

#include <string>

struct cfd_host_par;

//  REEF3D::CFD on a device (N 60): the backend that holds arrays and runs the
//  kernels of cfd_device_kernels.h on them.
//
//    N 60 2  reference - the kernels in loops on the CPU, single precision;
//            for testing the device path on any machine
//    N 60 3  reference in double - the numbers of the CPU code; tells a
//            difference of the scheme from one of the precision
//    N 60 1  Metal, the GPU of an Apple Silicon Mac (cfd_device_metal.cpp): the
//            kernels in single precision on the GPU.  Only the two transport
//            parts of the step are on the device; the fields of the rest of
//            the step still cross once per step (convection::hold, ls_stages).
//
//  One device per rank, with the layout of the fields of the rank.  The
//  arrays are one block of numbers (single or double precision) and one block
//  of bytes; a kernel takes the offsets of its arrays in its parameters.

class cfd_device
{
public:
    virtual ~cfd_device(){}

    //  N 60 1, 2 and 3; nullptr with a message for a kind that is not available
    static cfd_device* create(int kind,std::string &err);

    //  The device of the rank for all schemes: a view of one device of this kind, made at the first call.
    //  build() of a view adds its two blocks to that device and the view counts its entries from there, so
    //  a scheme is written as for a device of its own; view_base() gives where its blocks start, for a
    //  kernel that reads the arrays of another scheme. REEF3D_CFD_DEVICE_SHARED=0: a device of its own
    //  as create() makes it.
    static cfd_device* shared(int kind,std::string &err);
    //  The kernels of a step queue on the device of the rank without a wait until the host reads a
    //  result (the Godunov convection kept for the predictor, the predictor, the change from one
    //  scheme to the next). REEF3D_CFD_DEVICE_NOWAIT=0: a wait after the kernels of each scheme, as
    //  before; REEF3D_CFD_DEVICE_TIME=2 does the same for its timers
    static bool nowait();
    virtual long view_base() const {return 0;}
    virtual cfd_device* root() {return this;}
    virtual long view_bytes() const {return 0;}

    //  for the views: two more blocks at the end of those there are (the entries so far keep their
    //  numbers and values), a kernel on the blocks from rbase, bbase for the view owner, and the GPU
    //  seconds of the kernels of this view
    virtual bool grow(long,long,long&,long&) {return false;}
    virtual void launch_at(int kernel,const cfd_host_par &H,long,long,int) {launch(kernel,H);}
    virtual double gpu_time_of(int) const {return gpu_time();}

    //  A block of bytes of its own that stays where it is (page aligned, zeroed; the blocks of build() and
    //  grow() move when a scheme adds its arrays): memory that another device works on as well, level 0 of
    //  the REEFMG device hierarchy of the projection, and the bytes of the kernels that write there. One
    //  per device of the rank, made at the first call (a later call gives the same block if it is large
    //  enough, else nullptr); nullptr if the device cannot make it.
    virtual unsigned char* fixed(long) {return nullptr;}
    //  a kernel with the fixed block in place of the block of bytes (its B), on the numbers of the view
    virtual void launch_fixed(int kernel,const cfd_host_par &H) {launch_fixed_at(kernel,H,0,0);}
    virtual void launch_fixed_at(int,const cfd_host_par&,long,int) {}

    //  "reference (CPU, single precision)"
    virtual std::string name() const=0;

    //  1: single precision, 2: double
    virtual int precision() const=0;

    //  the two blocks, zeroed; the entries of the block of numbers, the bytes
    virtual void build(long nreal,long nbyte)=0;

    //  n numbers from the host to the entries off .. off+n-1 of the block, and back
    virtual void put(long off,const double *src,long n)=0;
    virtual void get(long off,double *dst,long n)=0;

    //  the block of bytes, host-visible
    //  the cells of a list only (a shell of ghost cells, the cells next to it): base[idx[m]] <-> number off + idx[m]
    virtual void put_list(long off,const int *idx,long n,const double *base)=0;
    virtual void get_list(long off,const int *idx,long n,double *base)=0;

    //  the entries off .. off+n-1 into base where in is not 0 (the cells of a loop), in one pass
    virtual void get_where(long off,const unsigned char *in,long n,double *base)=0;

    //  the largest of 0 and the entries off .. off+n-1 where in is not 0 (as get_where: after everything launched)
    virtual double largest_where(long off,const unsigned char *in,long n)=0;

    //  the sum of n numbers from off, in double
    virtual double sum(long off,long n)=0;

    virtual unsigned char* bytes()=0;

    //  the block of numbers, host-visible: float with precision() 1, double with 2 (after a sync; not kept over a build)
    virtual void* numbers() {return nullptr;}

    //  a kernel of cfk_kernel on all its work items
    virtual void launch(int kernel,const cfd_host_par &H)=0;

    //  wait for everything launched; false with a message if the device failed
    virtual bool sync(std::string &err)=0;

    //  the seconds the GPU worked since the device was made (0 on the reference devices)
    virtual double gpu_time() const {return 0.0;}
};

//  The cells that go back and forth while a field stays on the device and the host sets its ghost
//  cells (boundary conditions, the exchange between the ranks, periodic copies): in is 1 for the
//  cells of the loop of the field. pull: those with a cell that is none within rin cells, push: the
//  cells that are none with one of the loop within rout. nx, ny, nz the size of the arrays of the
//  rank, j0 >= 0: 2D, the plane j0 only.
#include<vector>
void cfd_shell_lists(const std::vector<unsigned char> &in,long nx,long ny,long nz,long j0,int rin,int rout,
                     std::vector<int> &pull,std::vector<int> &push);

//  REEF3D_CFD_DEVICE_TIME=1: the time of a scheme on a device, on rank 0 at the steps the log is
//  written (P 12): per step the seconds of sending the fields, of the kernels (with the wait for
//  them), of reading the result back, and of the ghost cells set on the host in between; the GPU
//  seconds of the kernels on Metal. Kernels that are launched without a wait (the Godunov convection
//  kept for the predictor) show their launch only, and the wait is in the time of the scheme that
//  reads next; the GPU seconds are then those of the scheme that opened the command buffer.
class lexer;

struct cfd_device_clock
{
    double put=0.0, run=0.0, get=0.0, gc=0.0, gpu0=0.0;
    double wait=0.0;    // in a sum over all ranks: the rank waits for the devices of the others
    long n=0;

    static bool on();
    //  REEF3D_CFD_DEVICE_TIME=2: the timers, and the kernels of each scheme in a command buffer of their
    //  own with a wait after them, so that the GPU seconds and the kernel times are those of the scheme
    //  (more waits than a run without the timers has; 1 leaves the waits as they are)
    static bool split();
    static double now();

    //  one more step done; prints and starts again at the steps of P 12
    void step(lexer *p,const char *what,const cfd_device *dev);
};

//  REEF3D_CFD_DEVICE_TIME=1: where the time of a step of REEF3D::CFD goes, on rank 0 at the steps of
//  P 12 (driver_loop_cfd.cpp, momentum_rk::step_ssp with the one-step scheme)
struct cfd_step_clock
{
    enum {WAVEGEN, LSSOLVER, TURB, TRANSPORT, RELAX, FLUID, PARTICLES, BEGIN, MOMENTUM, PROJECTION, LSTRANSPORT, LSFINISH,
          STAGEEND, MOMOTHER, SAVE, TIMESTEP, OUTPUT, REINI, N};

    static void start();
    static void lap(int k);
    static void step(lexer *p);
};

#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
//  cfd_device_metal.cpp
cfd_device* cfd_device_metal_create(std::string &err);
#endif

#endif
