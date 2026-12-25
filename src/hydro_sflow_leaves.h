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

#ifndef HYDRO_SFLOW_LEAVES_H_
#define HYDRO_SFLOW_LEAVES_H_

#include"increment.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"hydro_raster.h"
#include<string>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;

/*--------------------------------------------------------------------
REEF3D::HYDRO: leaves and litter on the streets, washed to the gullies by
SFLOW (R 120 1). Active when hydro_sewer_inlets.dat has a line `leaves` or
`tree`; see hydro_sflow_sewer.h for the lines and the grates

Amount    leaf area per area of ground [m2/m2] (the cover one sees; layers
          count): G at rest, M moving with the water. No weight, no species
Lifted    in a cell where the water is deeper than 5 mm and faster than
          0.05 m/s (line lift): de Brouwer et al. (2017), Ecohydrology 10, e1883, found
          0.037 to 0.050 m/s near the bed for leaves in a stream; the 5 mm
          are an assumption. Slower or shallower: the leaves settle again
Moving    as the water: the discharges of the continuity of the step
          (fdm2D::FEacc), upwind, implicit, so no limit on the time step; no
          leaf is lost, none is made. Upper bound of the speed: a leaf that
          rubs on the pavement is slower
Gullies   the leaves of a gully cell go down with the share of its water that
          goes down (hydro_sflow_sewer)
Out       with the water over the open boundaries, not back in
Not in it: wind, the time wet leaves stick to the pavement, leaves on roofs
Cartesian grids
--------------------------------------------------------------------*/

class hydro_sflow_leaves : public increment
{
public:
    hydro_sflow_leaves(lexer*);

    struct tree
    {
        double x, y, R, c;                      // crown, cover under it
    };

    // the leaves at the start: cover c0 everywhere or of the raster, more under the trees (world coordinates)
    void ini(lexer*, fdm2D*, ghostcell*, double c0, const hydro_raster *map, const std::vector<tree>&);

    // move the leaves with the water of the step, then lift and settle. drawn: cells whose water went down a gully in the
    // last step, leaves in them stay in motion
    void step(lexer*, fdm2D*, ghostcell*, const std::vector<char> &drawn);

    double total(lexer*, ghostcell*, slice4 &f);    // leaf area [m2]

    slice4 G,M;
    double ulift = 0.05, hlift = 0.005;         // [m/s], [m]
    double Lout = 0.0;                          // leaf area that left over the boundaries [m2]

private:
    slice4 c,h;
    slice1 qx;
    slice2 qy;
};

#endif
