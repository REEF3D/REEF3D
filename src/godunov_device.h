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


#ifndef GODUNOV_DEVICE_H_
#define GODUNOV_DEVICE_H_

#include"increment.h"
#include"convection.h"
#include<vector>
#include<string>

class lexer;
class fdm;
class field;
class cfd_device;
class godunov;

using namespace std;

// The Godunov convection of the one-step schemes (godunov, N 40 5 and 6) with its two loops as
// kernels on a device (N 68 2: the reference device in single precision, N 68 3: in double), the
// first part of REEF3D::CFD on a device. The host hands over the transported field, the advecting
// velocities and the level set with their ghost cells, the device works out the slopes and
// transverse terms of the control volumes of the extended range (cfk_gslope) and the convection
// term (cfk_gterm, cfd_device_kernels.h), and the host adds the term to F, G, H or L as godunov
// does. The operations and their order are those of godunov::start: in double the result is the
// one of godunov.
//
// This is the harness that checks the kernels against the CPU code, not the fast path: the fields
// are converted in and out at every call. The time is won when the step stays on the device.
//
// Not on the device (use() says no, with the reason; godunov is taken): N 59 (the momentum with
// the mass flux), N 65 (the semi-Lagrangian air), the mesh refinement (G 1), N 68 1 (Metal).
class godunov_device final : public convection, public increment
{
public:
	godunov_device(lexer*);
	virtual ~godunov_device();

	void start(lexer*,fdm*,field&,int,field&,field&,field&) override final;

    // N 68 asks for the device and the run is one it covers; if not, the reason once on rank 0
    static bool use(lexer*);

private:
    void build(lexer*);

    cfd_device *dev = nullptr;
    godunov *cpu = nullptr;     // taken when the device cannot be built or fails
    bool failed = false;
    long ncell = 0;
    std::vector<double> buf;

    // offsets in the block of numbers
    long oF=0, oU=0, oV=0, oW=0, oPHI=0, oS=0, oOUT=0;
    long oD[3][2]={}, oWd[3][2]={};

    // the flags of the four loops as bytes
    long bF[4]={};
};

#endif
