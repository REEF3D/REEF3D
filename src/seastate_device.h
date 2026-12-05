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

#ifndef SEASTATE_DEVICE_H_
#define SEASTATE_DEVICE_H_

#include<string>
#include<vector>

class seastate_grid;

/*--------------------------------------------------------------------
REEF3D::SEASTATE - the DIA quadruplets of all cells on a device (A 759)

The quadruplets are the largest part of a wind-sea run and are computed
per cell from its own spectrum. With the source terms once per iteration
(A 767 1) the spectra they are computed from are those at the start of
the iteration, so the DIA of all cells can be computed at the same time,
before the sweeps (seastate_implicit::device_fill). A device does that:

  A 759 1   the GPU of an Apple Silicon Mac (Metal; seastate_device_metal)
  A 759 2   the reference device: the same kernels in loops on the
            threads of the CPU (every platform; development, regression)

in single precision (Apple GPUs have no double precision); the kernels
are seastate_device_kernels.h. The CPU path (A 759 0, the default) is
not touched. Results with a device differ from the CPU in the last
digits of single precision (the transfers agree within about 2e-6 of
the largest transfer of a cell).

One device for the grid of one rank, with arrays for all its cells. The
caller writes the spectra N, the wave numbers k and the depths of the n
cells to evaluate into the first n places of the arrays of the device
(the settled cells of A 782 are left out; shared memory on the Mac: no
copy to the GPU), calls evaluate(n) and reads the results of these n:

  A 733 1 with the limiters (A 769 0, 1), mp = false:
     a() = S, the transfers dN/dt, b() = L, their diagonal derivative
     dS/dN (seastate_source::dia), to be split into P and D with the
     other terms (seastate_source::compute with external_dia)
  A 769 2, mp = true (the conservative DIA, seastate_source::dia_mp):
     a() = G, the gains with ratios 1, b() = L, the loss rates;
     then the caller writes the ratios N_new/N of the bins into ratio()
     and calls gains(n): a() = the gains with these ratios

No lexer or MPI dependency (unit test Regression/unit/
seastate_device_test.cpp).
--------------------------------------------------------------------*/

class seastate_device
{
public:
    virtual ~seastate_device() {}

    // type 1: Metal, 2: the reference device with nthreads threads; nullptr and the reason in err
    static seastate_device *create(int type, int nthreads, std::string &err);

    virtual const char *name() const = 0;

    // the spectral grid, the most cells of an evaluation and the kind of DIA; allocates the arrays. false: err
    virtual bool setup(const seastate_grid &g, int ncell, bool mp, std::string &err) = 0;

    // input per cell: N (nbin), k (nsig), depth
    float *N() {return pN;}
    float *k() {return pk;}
    float *depth() {return pd;}
    // A 769 2: the ratios N_new/N per cell and bin for gains()
    float *ratio() {return pR;}
    // results per cell and bin
    const float *a() const {return pA;}
    const float *b() const {return pB;}

    // the DIA of the first n cells from N, k, depth; false: err (the results are not valid)
    virtual bool evaluate(int n, std::string &err) = 0;
    // A 769 2: the gains of the first n cells with ratio() into a(); after evaluate(n) of the same N
    virtual bool gains(int n, std::string &err) = 0;

    // DIA on a device: uniform directions, the offsets of the interactions within the directions of a periodic grid
    static bool supported(const seastate_grid &g, std::string &why);

    int cells() const {return nslot;}
    double megabytes() const {return bytes/1048576.0;}
    // time in evaluate() and gains() [s] and their calls
    double seconds = 0.0;
    long calls = 0;

    // the constants of the kernels for a grid (seastate_source's constructor, SWAN FAC4WW): K is a sdk_kern::sdk_par
    static void tables(const seastate_grid &g, void *K, std::vector<float> &fr);
    // cells per dispatch: the scratch array of the interactions (nf floats per centre) below about 1 GB
    static int batch(int nrow, int ndir, int nf, int ncell);

protected:
    float *pN = nullptr, *pk = nullptr, *pd = nullptr, *pR = nullptr, *pA = nullptr, *pB = nullptr;
    int nslot = 0;
    bool mp = false;
    double bytes = 0.0;
};

// seastate_device_metal.cpp; nullptr where Metal is not built in (not macOS, -DREEF3D_NO_METAL) or not available
seastate_device *seastate_device_metal_create(std::string &err);

#endif
