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

#ifndef SFLOW_TURB_IO_H_
#define SFLOW_TURB_IO_H_

#include "increment.h"
#include "sflow_turbulence.h"
#include "slice4.h"
#include <fstream>

class fdm2D;
class lexer;
class ghostcell;

using namespace std;

class sflow_turb_io : public sflow_turbulence, public increment
{

public:
    void ckpt_fields(const std::function<void(const char *, char, double *)> &fd, const std::function<void(const char *, char, int *)> &fi) override
    {
        fd("turb_io_kin", 'S', kin.V);
        fd("turb_io_eps", 'S', eps.V);
    }
    sflow_turb_io(lexer *);
    virtual ~sflow_turb_io();

    void print_2D(lexer *, fdm2D *, ghostcell *, std::ostream &) override final;

    void kinget(int, int, double) override final;
    void epsget(int, int, double) override final;

    double kinval(int, int) override final;
    double epsval(int, int) override final;

    void name_pvtp(lexer *, fdm2D *, ghostcell *, ofstream &) override final;
    void name_vtp(lexer *, fdm2D *, ghostcell *, std::ostream &, int *, int &) override final;

    void offset_ParaView_2D(lexer *, int *, int &) override final;

    slice4 kin, eps;

    int gcval_eps, gcval_kin;

protected:
    // rows of the implicit k-epsilon / k-omega equations (sflow_turb_ke_IM1, sflow_turb_kw_IM1)
    void timesource(lexer *, fdm2D *, slice &);  // 1/dt, the explicit terms L and f^n/dt
    void wall_bc(lexer *, fdm2D *, slice &);     // no flux through walls and to dry cells, f = 0 in dry cells

    // curvilinear grid (G 50): the rows of the convection (implicit first-order upwind in advective form, as
    // sflow_ifou) and of the diffusion (compact Laplacian of sflow_curv::lapcoef, as sflow_idiff::diff_scalar) on
    // the faces of the logical grid, and the velocity gradients of the production (sflow_curv::grad5)
    void curv_convection(lexer *, fdm2D *);
    void curv_diffusion(lexer *, fdm2D *, double);
    void curv_velgrad(lexer *, fdm2D *, int, int, double &, double &, double &, double &);

private:
    double val;
    float ffn;
    int iin;
};

#endif
