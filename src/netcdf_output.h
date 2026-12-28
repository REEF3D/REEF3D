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

#ifndef NETCDF_OUTPUT_H_
#define NETCDF_OUTPUT_H_

#include"netcdf_file.h"
#include<functional>
#include<string>
#include<vector>

class lexer;
class ghostcell;
class fdm2D;
class fdm_nhf;

/*--------------------------------------------------------------------
NetCDF output of SFLOW and NHFLOW (P 17 dt: every dt seconds, 0 off): one file for the run, REEF3D_SFLOW.nc or
REEF3D_NHFLOW.nc, written by rank 0 (no library needed: netcdf_file.h). CF-1.8 conventions, read by QGIS, Panoply, xarray,
ncview, MATLAB, CDO, Delft3D and TELEMAC tools

  x(x), y(y)            cell centres in world coordinates; on a rotated or curvilinear grid x(y,x), y(y,x) with the indices
                        as dimensions
  time                  seconds since 2000-01-01 (the runs have no calendar)
  bed_level, water_level, water_depth, u, v          SFLOW: depth mean velocity along x and y of the world
  layers (NHFLOW)       sigma layers: u, v, w, salinity, temperature (time, layer, y, x); u_mean, v_mean depth mean
  and the substances and the mud bed (A 245), rain (R 10), eddy viscosity (A 260)
Dry cells: _FillValue except for the water depth (0). Mesh refinement: the coarsest grid. Not with multi-block grids
A run that continues (I 45) goes on in the file of the run before
--------------------------------------------------------------------*/

class netcdf_output
{
public:
    netcdf_output(lexer*, ghostcell*, const std::string &model);
    static bool on(const lexer*);
    static bool pending(const lexer*);                      // P 17 writes at this time (the device solvers: fields to the host)

    void start(lexer*, fdm2D*, ghostcell*);
    void start(lexer*, fdm_nhf*, ghostcell*);

private:
    typedef std::function<double(int,int,int)> value;       // (i,j,k)

    struct field {int id; bool layers; value f;};

    bool due(lexer*);
    void define(lexer*, ghostcell*);
    int add(const std::string &name, const std::string &unit, const std::string &standard, const std::string &text, bool layers, value f);
    void open(lexer*, ghostcell*, const value &bed);
    void write(lexer*, ghostcell*);
    void gather(lexer*, ghostcell*, const value &f, int nk);

    std::string file;
    netcdf_file nc;
    std::vector<field> fl;
    int dt = -1, dx = -1, dy = -1, dz = -1, vt = -1, vx = -1, vy = -1, vz = -1, vb = -1;
    int rec = 0;
    double ca = 1.0, sa = 0.0;                              // direction of the grid
    static inline double tnext = 0.0;                       // time of the next record (one output per run)
    bool twoD = false, ready = false;
    std::vector<int> bx;                                    // origin and size of the piece of every rank
    std::vector<float> all;
};

#endif
