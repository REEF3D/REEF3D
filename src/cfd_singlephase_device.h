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

#ifndef CFD_SINGLEPHASE_DEVICE_H_
#define CFD_SINGLEPHASE_DEVICE_H_

#include"cfd_device.h"
#include<vector>

class lexer;
class fdm;
class idiff2_FS_device;
struct cfd_host_par;

// The velocity into the air of the single-phase level set (cfd_singlephase::air_velocity) by kernels (cfk_smark to
// cfk_sstate), on the velocities the diffusion holds on the device after the projection (idiff2_FS_device::hold), before
// they come to the host (momentum_rk::amr_project_after). The scheme is that of the host: three layers of the mean
// of the known neighbours, and with F 67 the band free of divergence, with its red-black iteration to the same tolerance
// (1e-7 of the largest velocity in the band; in single precision 1e-6, what the numbers can hold).
//
// The iterations are queued without a wait, some more than the step before took; every kernel does nothing once
// the solution is there. One wait at the end shows whether it is, else more are queued.
//
// One rank, no periodic sides. REEF3D_CFD_DEVICE_AIR=0: the host.
class cfd_singlephase_device
{
public:
    // wl: the level set from which a cell is water (pic_gfm_wet41_level). false: nothing is changed, the host does it
    bool air_velocity(lexer*, fdm*, idiff2_FS_device*, double wl);

private:
    bool open(lexer*);
    bool cells(lexer*, idiff2_FS_device*);
    void reduce(cfd_host_par&, int stage);

    enum {STATE=16, ITMAX=400};

    cfd_device *dev = nullptr;
    bool failed = false;
    bool fluid_ok = false;
    long ncell = 0;
    long gen = -1;
    long oQ=0, oLO=0, oHI=0, oS=0, oR=0, oST=0, oN[3]={0,0,0}, oP[3]={0,0,0};
    std::vector<int> outside[3];    // the cells of the grid that are none of the loop of a component (inside solids)
    int planc = 4, plani = 40;      // the passes and iterations to queue

    // REEF3D_CFD_DEVICE_TIME=1: line 'N 60 time velocity into the air'
    double tlaunch=0.0, twait=0.0;
    long nt=0, nits=0;
};

#endif
