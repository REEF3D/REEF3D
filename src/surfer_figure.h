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

#ifndef SURFER_FIGURE_H_
#define SURFER_FIGURE_H_

#include"surfer_brain.h"
#include<vector>

// The figure of a surfer and its board for the output: triangles around a few tubes, posed from the state of the ride

struct surfer_figure
{
    std::vector<float> xyz;             // points
    std::vector<int> tri;               // triangles
    std::vector<int> part;              // per point: 0 board, 1 fins, 2 skin, 3 shorts, 4 shirt, 5 hair

    struct state
    {
        double x = 0.0, y = 0.0, z = 0.0;       // on the water, below the feet
        double hx = 1.0, hy = 0.0;              // heading
        double sx = 0.0, sy = 0.0;              // slope of the water
        double lean = 0.0, trim = 0.0;          // [rad], lean > 0: to the left
        double load = 1.0;                      // load / weight
        double stand = 0.0;                     // 0 lying .. 1 standing
        double t = 0.0;                         // for the strokes of the arms
        int mode = 0;                           // 0 sitting on the board, 1 paddling, 2 standing up or riding
        double Lb = 1.9;
    };
    void add(const state &s);
};

// the pose of a surfer on the newest frame of the wave
surfer_figure::state surfer_pose(const surfer_brain &b, const surfer_wave &W, double t);

#endif
