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


#ifndef GODUNOV_DEVICE_H_
#define GODUNOV_DEVICE_H_

#include"increment.h"
#include"convection.h"
#include"cfd_device.h"
#include<vector>
#include<string>

class lexer;
class fdm;
class field;
class cfd_device;
class godunov;

using namespace std;

// The Godunov convection of the one-step schemes (godunov, N 40 5 and 6) with its two loops as
// kernels on a device (N 60 2: the reference device in single precision, N 60 3: in double), the
// first part of REEF3D::CFD on a device. The host hands over the transported field, the advecting
// velocities and the level set with their ghost cells, the device works out the slopes and
// transverse terms of the control volumes of the extended range (cfk_gslope) and the convection
// term (cfk_gterm, cfd_device_kernels.h), and the host adds the term to F, G, H or L as godunov
// does. The operations and their order are those of godunov::start: in double the result is the
// one of godunov.
//
// The velocities and the level sets go to the device once for the three components of a step
// (hold), the result comes back per component; the rest of the step is on the CPU.
//
// N 59 1, 2 (the momentum carried with the mass flux): the density of the control volumes
// (cfk_grho), its slopes (cfk_grslope) and the update with the mass flux (cfk_gtermc); N 59 2 with
// the density of the level set at the half step of its transport on the faces, as godunov.
//
// Not on the device (use() says no, with the reason; godunov is taken): N 59 3, N 65 (the
// semi-Lagrangian air), the mesh refinement (G 1).
class godunov_device final : public convection, public increment
{
public:
	godunov_device(lexer*);
	virtual ~godunov_device();

	void start(lexer*,fdm*,field&,int,field&,field&,field&) override final;

    // N 60 asks for the device and the run is one it covers; if not, the reason once on rank 0
    static bool use(lexer*);

    // the result of the next calls stays on the device (no read back, nothing added to F, G, H):
    // result_kept() says whether the last call kept it, arrays() where it lies with the transported
    // velocity of component c and the flags of its loop, fetch() reads it back and adds it as start().
    // A kept result is not waited for: its kernels stay in the queue of the device for the kernel that
    // reads it (the predictor) and the first wait after that; a device that failed is seen there, or
    // by fetch(), which then lets the CPU scheme make the term
    void keep_result(bool k) {keepres = k;}
    bool result_kept() const {return kept && !failed && dev!=nullptr;}
    bool arrays(int c, cfd_device *&view, long &oun, long &oconv, long &bflag) const;
    void fetch(lexer*, fdm*, int ipol);

    // PIC (F 81 1): no convection on the grid. The velocities and the flags of the loop go to the device as in start() and
    // the result is 0 there, for the predictor. Nothing without keep_result
    void still(lexer*, field&, int, field&, field&, field&);

    // the advecting velocities held on the device for the components of this step (hold): where they
    // lie, if they are the fields u, v, w - for a kernel of another scheme that reads the same
    // velocities (the cross terms of the diffusion)
    bool velocities(const double *u, const double *v, const double *w, cfd_device *&view, long &ou, long &ov, long &ow) const;

    // N 59: as godunov
    // kept here for the kernels and handed on to the CPU scheme, which takes over if the device fails
    void consistent_set(field *phi, double dtu, bool mid=false) override;
    bool consistent() const override {return true;}
    void lost_to(double *l) override;

    // the fields of the calls in between are sent once
    void hold(bool on) override;

private:
    void build(lexer*);

    cfd_device *dev = nullptr;
    godunov *cpu = nullptr;     // taken when the device cannot be built or fails
    bool failed = false;
    long ncell = 0;
    std::vector<double> buf;

    // offsets in the block of numbers
    long oF=0, oU=0, oV=0, oW=0, oPHI=0, oS=0, oOUT=0, oCPH=0, oR=0;
    long oD[3][2]={}, oWd[3][2]={};
    long oN[3]={}, oP[3]={};        // the cell sizes DXN and the sums DXP(i) + DXP(i-1) of interface_width.h

    cfd_device_clock clock;
    lexer *plex = nullptr;
    bool holding = false, held = false;
    bool keepres = false, kept = false;
    bool nil = false;               // the result on the device is 0 (still)
    void loop_bytes(lexer*, int ipol);
    const double *hU = nullptr, *hV = nullptr, *hW = nullptr;

    field *cphi = nullptr;          // N 59: consistent_set
    double cdt = 0.0;
    bool cmid = false;
    double *lost = nullptr;         // N 70: lost_to (the CPU scheme)

    // the flags of the four loops as bytes, and the flags they were made from: written again only when
    // these change (writing the bytes waits for the kernels in the queue)
    long bF[4]={};
    std::vector<int> sfl[4];
    long lPHI = 0, lCPH = 0;                      // where the kernels read the level set
    long sfgen[4] = {-1,-1,-1,-1};      // cfd_flags_same

    // the call whose result was kept without a wait: for the CPU scheme if the device turns out to
    // have failed when the result is fetched
    field *kf = nullptr, *kU = nullptr, *kV = nullptr, *kW = nullptr;
};

#endif
