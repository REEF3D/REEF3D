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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef FNPF_RK3_H_
#define FNPF_RK3_H_

#include"fnpf_rk.h"
#include<vector>
#include<functional>

class fnpf_device;

using namespace std;

// FNPF time step with the third-order TVD Runge-Kutta scheme (Shu-Osher), A 310 3
class fnpf_RK3 final : public fnpf_rk
{
public:
	fnpf_RK3(lexer*, fdm_fnpf*, ghostcell*);
	virtual ~fnpf_RK3();

    void start(lexer*, fdm_fnpf*, ghostcell*, solver*, convection*, ioflow*, reini*) override final;
    void ini_wetdry(lexer*, fdm_fnpf*, ghostcell*) override final;
    void attach_amr(fnpf_amr*) override final;

private:
    slice4 erk1,erk2;
    slice4 frk1,frk2;
    slice4 ek,fk;   // stage tendencies deta/dt, dFifsf/dt

    // FNPF on a device (N 60, fnpf_RK3_device.cpp): the time step on the device (false: the CPU step), the fields of
    // fdm_fnpf the slices of a step do not hold, the summary at the end of the run
    bool device_step(lexer*, fdm_fnpf*, ghostcell*, solver*, ioflow*);
    void device_fields(lexer*, fdm_fnpf*, ghostcell*);
    void device_summary(lexer*);

    fnpf_device *pdev = nullptr;
    bool dev_off = false;        // the case stays on the CPU step
    bool dev_fi = false;         // the potential of this step is on the host
    bool dev_st = false;         // ... the slices of the state
    bool dev_eta = false;        // ... eta
    long dev_states = 0;
    void device_state(lexer*,fdm_fnpf*,ghostcell*,int level);
    bool dev_done = false;
    long dev_steps = 0, dev_fulls = 0;

    // the columns around the point outputs (fdm_fnpf::vel3D_local): the mask (distance in columns), 0 not built,
    // 1 built, -1 not used (a point next to the edge of the grid, REEF3D_FNPF_LOCAL_FILL=0)
    std::vector<signed char> dev_mask;
    // X 10 with the solve on the device: the distance in columns from the columns with a body node (the host state of
    // the bodies is kept within bod_r of them), body_band from c->FBF
    std::vector<signed char> bod_mask;
    static const int bod_r = 8;
    // the mask is exact up to bod_far (beyond: 127); the columns of mask at most 1 (fdm_fnpf::colband)
    static const int bod_far = bod_r+2;
    std::vector<int> bod_list, bod_dist;
    std::vector<unsigned char> bod_col;
    std::vector<unsigned char> bod_load;
    void body_band(lexer*,fdm_fnpf*,ghostcell*);
    // the limit of the jet at the hull (fnpf_breaking::hull_jet) on Fz of the device
    void device_jet(lexer*,fdm_fnpf*,ghostcell*);
    int dev_mask_state = 0;
    bool dev_loc = false;        // the columns of the point outputs are filled in this step
    long dev_locals = 0;
    bool device_local(lexer*,fdm_fnpf*,ghostcell*,const std::function<void(lexer*,ghostcell*)>&);
    // CORAL's sampled kinematics (fdm_fnpf::points_fill): the columns around its points, every call
    void device_points(lexer*,fdm_fnpf*,ghostcell*,const std::function<void(lexer*,ghostcell*)>&,const std::vector<double>&);
    std::vector<signed char> pts_mask;
    long dev_points = 0, dev_points_full = 0;
    double dev_tstep = 0.0, dev_tpull = 0.0, dev_t0 = 0.0;
    // X 10 with the solve on the device: the time of the host's parts of the bodies [s] (device_summary)
    enum {BT_VEL, BT_STAGE, BT_PSIA, BT_PSID, BT_SURF, BT_PHIH, BT_GEO, BT_ASM, BT_SOLVE, BT_POST, BT_END, BT_N};
    double bod_t[BT_N] = {};
};

#endif
