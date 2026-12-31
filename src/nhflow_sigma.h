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

#ifndef NHFLOW_SIGMA_H_
#define NHFLOW_SIGMA_H_

#include "fnpf.h"
#include "nhflow_filter.h"
#include "nhflow_gradient.h"
#include "slice4.h"

class lexer;
class fdm_nhf;
class ghostcell;
class nhflow_sigma_data;
class slice;

using namespace std;

class nhflow_sigma : public nhflow_gradient, public nhflow_filter
{
public:
    nhflow_sigma(lexer *);
    virtual ~nhflow_sigma();

    void sigma_ini(lexer *, fdm_nhf *, ghostcell *, slice &);
    void sigma_update(lexer *, fdm_nhf *, ghostcell *, slice &);

    void omega_update(lexer *, fdm_nhf *, ghostcell *, slice &, double *, double *, double *);

    // mesh refinement patch (nhflow_amr): the cells beyond the computed range of the grid hold the filled eta and depth
    // up to this many cells (the margin), the filter slices take them (0: a single grid, the ghost cells from the
    // boundary conditions and the partition exchange)
    void sigma_margin(int m) { sgext = m; }

private:
    int sgext = 0;

    slice4 ef, df;

    // the filtered depth (df) of the last call and the depth slice it came from (with its ghost cells) and the number
    // of bed forcing cells: the filter again only when one of them changed
    std::vector<double> dprev, dfilt;
    int dprev_bed = -1;

    void disc_bed(lexer *, fdm_nhf *, ghostcell *);
    void disc_eta(lexer *, fdm_nhf *, ghostcell *);

    double sig;
};

#endif
