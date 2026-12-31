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

#ifndef SFLOW_IDIFF_H_
#define SFLOW_IDIFF_H_

#include "increment.h"
#include "sflow_diffusion.h"
#include "slice4.h"
#include <vector>

class lexer;
class fdm2D;
class ghostcell;
class solver2D;
class slice;
class sliceint;

using namespace std;

class sflow_idiff final : public sflow_diffusion, public increment
{
public:
    void ckpt_fields(const std::function<void(const char *, char, double *)> &fd, const std::function<void(const char *, char, int *)> &fi) override
    {
        fd("idiff_f", 'S', f.V);
    }
    sflow_idiff(lexer *);
    virtual ~sflow_idiff();

    // a refined patch or a block of the mesh refinement (sflow_amr): its own solver (the cells around the patch as
    // Dirichlet values, sflow_amr::turb_solver), owned here, with local reductions
    solver2D *own_solver = nullptr;

    void diff_u(lexer *, fdm2D *, ghostcell *, solver2D *, slice &, slice &, slice &, slice &, slice &, double) override final;
    void diff_v(lexer *, fdm2D *, ghostcell *, solver2D *, slice &, slice &, slice &, slice &, slice &, double) override final;
    void diff_w(lexer *, fdm2D *, ghostcell *, solver2D *, slice &, slice &, slice &, slice &, slice &, slice &, double) override final;
    void diff_scalar(lexer *, fdm2D *, ghostcell *, solver2D *, slice &, double, double) override final;

private:
    void bc(lexer *, fdm2D *, slice &);
    void solve(lexer *, ghostcell *, solver2D *, fdm2D *, slice &);
    void curv_diff(lexer *, fdm2D *, ghostcell *, solver2D *, slice &, slice &, slice &, slice &, slice &, double, int);

    slice4 f;
    int count;
    int gcval_u, gcval_v;
    double starttime, time;

    double ev_ij, visc_ij, sqd;

    std::vector<double> gux, guy, gvx, gvy;  // curv_diff: cell gradients of U and V
};

#endif
