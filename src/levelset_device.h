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

#ifndef LEVELSET_DEVICE_H_
#define LEVELSET_DEVICE_H_

#include <string>

namespace lsd_kern {
struct lsd_gp;
}

//  The level set on a device (F 49).
//
//  A device holds the level set of the WHOLE grid of all ranks in single
//  precision, in the layout of levelset_device_kernels.h, and runs the
//  reinitialisation of reini_RK3 on it: all pseudo-time steps and their
//  stages without the host in between.  The state stays in double on the
//  CPU ranks: they write their blocks of phi into the device's memory (an
//  MPI shared-memory window on one node, see reini_RK3_device.cpp) and add
//  the increment of the device to their double field.
//
//  Work is queued in order and completed at sync(); the memory of base() is
//  host-visible (unified memory on Apple Silicon) and may be used by the
//  host only between sync() and the next queued kernel.
//
//  Devices (levelset_device_create):
//    1  Metal - the GPU of an Apple Silicon Mac (levelset_device_metal.cpp,
//       in every macOS build, as the REEFMG device)
//    2  reference - the same kernels in plain loops on the CPU, single
//       threaded; for testing the device path on any machine

//  arrays of the device: the level set and its two stage fields, the mask of
//  the narrow band (one byte per cell), the tables of the three directions
enum lsd_array { LSD_F = 0,
                 LSD_F1,
                 LSD_F2,
                 LSD_MASK,
                 LSD_TX,
                 LSD_TY,
                 LSD_TZ,
                 LSD_NARRAY };

//  Byte offsets of the arrays in one block of memory, each aligned to 256
//  bytes.  The host computes the same layout for the memory it shares with
//  the device.
struct lsd_layout
{
    int nx = 0, ny = 0, nz = 0;  // cells of the whole grid
    int hy = 0;                  // halo in y: 3, or 0 on a 2D grid
    int twod = 0;
    long sj = 0, si = 0;  // strides of j and i (k: 1)
    long n = 0;           // entries of a field
    long off[LSD_NARRAY] = {};
    long bytes = 0;

    lsd_layout() {}
    lsd_layout(int nx_, int ny_, int nz_, bool twod_)
    {
        nx = nx_;
        ny = ny_;
        nz = nz_;
        twod = twod_ ? 1 : 0;
        hy = twod_ ? 0 : 3;
        sj = nz + 6;
        si = (long)(ny + 2 * hy) * sj;
        n = (long)(nx + 6) * si;
        long o = 0;
        for(int a = 0; a < LSD_NARRAY; ++a)
        {
            off[a] = o;
            long b = n * 4;
            if(a == LSD_MASK)
                b = n;
            if(a == LSD_TX)
                b = (long)(nx + 6) * tw() * 4;
            if(a == LSD_TY)
                b = (long)(ny + 6) * tw() * 4;
            if(a == LSD_TZ)
                b = (long)(nz + 6) * tw() * 4;
            o += (b + 255) / 256 * 256;
        }
        bytes = o;
    }

    static int tw();  // LSD_TW of levelset_device_kernels.h

    //  entry of cell (i,j,k) of the whole grid; -3 .. n+2 in a direction with a halo
    long q(int i, int j, int k) const { return (long)(i + 3) * si + (long)(j + hy) * sj + (k + 3); }
};

class levelset_device
{
public:
    virtual ~levelset_device() {}

    //  "Metal GPU Apple M3 Max", "reference (CPU, single threaded)"
    virtual std::string name() const = 0;

    //  The memory of the layout.  ext: if not null, it lives in this host
    //  memory (L.bytes, aligned to the VM page size), shared with the
    //  caller; returns false with a message if the device cannot use it (the
    //  caller retries with ext = null and copies).
    virtual bool build(const lsd_layout &L, void *ext, std::string &err) = 0;

    //  start of the memory of the layout, host-visible
    virtual void *base() = 0;
    void *arr(int a) { return (char *)base() + lay.off[a]; }

    //  iters pseudo-time steps of the reinitialisation on LSD_F, three stages
    //  each (queued).  G: the grid, the sides, the band and cfl, psi, dfac;
    //  the coefficients of the stages are set here.
    void reinit(const lsd_kern::lsd_gp &G, int iters);

    //  wait for everything queued; false with a message if the device failed
    virtual bool sync(std::string &err) = 0;

    //  bytes held by the device (without external memory)
    virtual long memory_bytes() const = 0;

    //  seconds the device was busy since the last reset; 0 where not measured
    virtual double gpu_time() const { return 0.0; }
    virtual void reset_gpu_time() {}

    const lsd_layout &layout() const { return lay; }

protected:
    //  one stage on every cell (queued): fo = a f0 + b fs + c dt L(fs), arrays of lsd_array
    virtual void k_reini_stage(const lsd_kern::lsd_gp &P, int f0, int fs, int fo) = 0;

    lsd_layout lay;
};

//  kind 1 Metal, 2 reference.  Returns 0 with a message in err if the kind
//  is not available (not built in, no GPU).
levelset_device *levelset_device_create(int kind, std::string &err);

//  The Metal device (levelset_device_metal.cpp) is part of every macOS build;
//  -DREEF3D_NO_METAL leaves it out.
#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
levelset_device *levelset_device_metal_create(std::string &err);
#endif

#endif
