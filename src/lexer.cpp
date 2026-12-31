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

#include "lexer.h"

lexer::lexer() : cmu(0.09), position(this), interpolation(this), coordinates(this)
{
    sigT = 0.9;
    // runtime state set only by the features that use it (the grids of a mesh refinement copy it:
    // lexer_amr.cpp)
    fsfinval = fsfoutval = 0.0;
    wts = wte = 0.0;
    sedsimtime = sedwavetime = 0.0;
    deltax = 0.0;
    veclength = 0;
    vec2Dlength = 0;

    control::ini_default();

    solveriter = 0;
    mpirank = 0;

    simtime = 0.0;
    poissontime = 0.0;
    pressval = 0;
    alpha = 0.0;
    solidread = toporead = porousread = topoforcing = 0;
    gridgeo = nullptr;
    geobed = nullptr;
    net_count = 0;
    mooring_count = 0;
    for(int n = 0; n < 8; ++n)
        gcbl_count[n] = -2;

    // iowave Riemann / Flather edges: set by iowave on the base grid only (AMR patch grids have none)
    open_xm = open_xp = open_ym = open_yp = 0;
    paddle_xm = paddle_xp = 0;

    // in- and outflow (set by the discharge of ioflow, used before it by the wave generation),
    // irregular wave parameters (set for irregular waves only, B 526-528 default to wTp otherwise),
    // coordinate transformation flag
    Ui = Ua = Uo = 0.0;
    Hi = Ho = 0.0;
    Qi = Qo = 0.0;
    wT = wV = wH = wA = wL = wd = ww = wk = wC = 0.0;
    wHs = wAs = wwp = ww_s = ww_e = wTp = wLp = 0.0;
    wN = 0;
    cms_flag = 0;

    // free-surface levels at the in- and outflow: set by ini_phi (F 60-62), read by the outflow
    // pressure (B 77 1) also without a free surface
    fsfin = fsfout = 0.0;
    psi_rho = 0.0;  // G 28, set by logic_cfd
    printcount = printcount_sixdof = 0;
    maxlength = 0.0;  // largest domain extent: set by initialize (CFD), makegrid_sigma (NHFLOW, FNPF), sflow_maxcoor

    // extra ghost cells per side: never set, read by vecsize (gcbextra) and reduced over the ranks
    gcextra1 = gcextra2 = gcextra3 = gcextra4 = gcextra4a = gcextra6 = 0;

    // direct-forcing slice ghost cells: allocated by gridini (CFD, NHFLOW) or gcsldf_update, not for SFLOW
    gcsldfeta4_count = gcsldfbed4_count = 0;
    gcsldfeta4 = gcsldfbed4 = nullptr;
}

lexer::lexer(const lexer &b, int) : control(b), position(this), interpolation(this), coordinates(this), cmu(0.09)
{
    sigT = 0.9;
    veclength = 0;
    vec2Dlength = 0;

    solveriter = 0;
    mpirank = b.mpirank;
    mpi_size = 1;

    pressval = 0;
    solidread = toporead = porousread = topoforcing = 0;
    gridgeo = nullptr;
    geobed = nullptr;
    net_count = 0;
    mooring_count = 0;
    wenofunc = nullptr;
    for(int n = 0; n < 8; ++n)
        gcbl_count[n] = -2;

    // iowave Riemann / Flather edges: set by iowave on the base grid only (AMR patch grids have none)
    open_xm = open_xp = open_ym = open_yp = 0;
    paddle_xm = paddle_xp = 0;

    // the runtime state of the base grid: time, in- and outflow, wave parameters, free-surface
    // levels, extent of the domain, ...; the grid's own counters and maxima reset (lexer_amr.cpp:
    // the groups of the contract between level 0 and the grids of a mesh refinement)
    amr_inherit(b);
    cms_flag = 0;  // coordinate transformation: set by the patch builder (reefamr3d)

    // extra ghost cells per side: never set, read by vecsize (gcbextra) and reduced over the ranks
    gcextra1 = gcextra2 = gcextra3 = gcextra4 = gcextra4a = gcextra6 = 0;

    // direct-forcing slice ghost cells: allocated by gridini (CFD, NHFLOW) or gcsldf_update, not for SFLOW
    gcsldfeta4_count = gcsldfbed4_count = 0;
    gcsldfeta4 = gcsldfbed4 = nullptr;
}

lexer::~lexer()
{
    curv_logical_free();
}
