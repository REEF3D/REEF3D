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

#ifndef VEGETATION_MAP_H_
#define VEGETATION_MAP_H_

#include"hydro_raster.h"
#include<string>
#include<vector>

class lexer;
class ghostcell;

/*--------------------------------------------------------------------
Vegetation (A 239 1) of SFLOW and NHFLOW: where which plants stand

Input: vegetation.dat in the case folder, world coordinates, # comment. One block per patch, from "patch NAME" to "end":

  patch NAME
      polygon x1 y1 x2 y2 x3 y3 ...     the area, or
      box x1 x2 y1 y2                   ... a rectangle, or
      raster file.asc                   ... stems per m2 on an ESRI ASCII grid (nodata, 0: no plants)
      height h                          [m]
      diameter D                        [m] of a stem (width of a blade)
      density m                         stems per m2 (with a raster: factor on it, 1)
      cd C                              drag coefficient, 1
      waves                             the plants see the depth mean speed (SFLOW, see vegetation_law.h)
  end

Of patches that overlap the last one counts. A cell at the edge of a patch takes the part of its area that lies in it
(8 x 8 points; curvilinear grids: its centre)
--------------------------------------------------------------------*/

class vegetation_map
{
public:
    vegetation_map(lexer*, ghostcell*);

    // cell (i,j) of the grid: K = 1/2 C_D m D [1/m] of the cell, height and law of the plants; false: none
    bool cell(lexer*, int ii, int jj, double &K, double &hv, bool &plain) const;

private:
    struct patch
    {
        std::string name;
        std::vector<double> x, y;       // polygon, world coordinates
        bool box = false, ras = false, waves = false;
        double h = -1.0, D = -1.0, m = -1.0, cd = 1.0;
        hydro_raster r;
    };

    const patch* at(double x, double y, double &m) const;
    std::vector<patch> pt;
};

#endif
