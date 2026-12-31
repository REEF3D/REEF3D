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

#ifndef NHFLOW_KEPSILON_IM1_H_
#define NHFLOW_KEPSILON_IM1_H_

#include "nhflow_kepsilon_func.h"

using namespace std;

class nhflow_kepsilon_IM1 final : public nhflow_kepsilon_func
{
public:
    nhflow_kepsilon_IM1(lexer *, fdm_nhf *, ghostcell *);
    virtual ~nhflow_kepsilon_IM1();
    void start(lexer *, fdm_nhf *, ghostcell *, nhflow_scalar_convection *, nhflow_diffusion *, solver *, ioflow *, vrans_nhflow *) override final;
    void start_part(lexer *, fdm_nhf *, ghostcell *, nhflow_scalar_convection *, nhflow_diffusion *, solver *, ioflow *, vrans_nhflow *, int) override final;
    void ktimesave(lexer *, fdm_nhf *, ghostcell *) override final;
    void etimesave(lexer *, fdm_nhf *, ghostcell *) override final;
    void timesource(lexer *, fdm_nhf *, double *);
    void kinupdate(lexer *, fdm_nhf *, ghostcell *);
    void clearrhs(lexer *, fdm_nhf *);

    double *KN, *EN;
    // checkpoints: the arrays of rans_io and the values of the last step
    void ckpt_fields(const std::function<void(const char *, char, double *)> &fd, const std::function<void(const char *, char, int *)> &fi) override
    {
        nhflow_rans_io::ckpt_fields(fd, fi);
        fd("turb_KN", 'C', KN);
        fd("turb_EN", 'C', EN);
    }

    void device_arrays(double **kin, double **eps, double **kn, double **en, int **wetn, double **tq) override
    {
        nhflow_rans_io::device_arrays(kin, eps, kn, en, wetn, tq);
        *kn = KN;
        *en = EN;
    }

private:
    int gcval_kin, gcval_eps;
    int count;
};

#endif

