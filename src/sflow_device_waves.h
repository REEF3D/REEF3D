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

#ifndef SFLOW_DEVICE_WAVES_H_
#define SFLOW_DEVICE_WAVES_H_

#include <vector>

//  The wave theory of the generation zone of SFLOW (B 98 2, iowave::wavegen_2D_precalc: the level and the depth-averaged
//  velocities of its columns) as the device (N 60, sflow_device) evaluates it itself: a first-order irregular wave
//  (wave_lib_irregular_1st) as its components.  ioflow::device_gen_waves fills it.

struct sflow_device_waves
{
    //  the components; the levels of the mean over the depth (B 160: levels + 1 values); the still water depth
    int M=0;
    int levels=5;
    double wd=0.0;

    //  per component k, exp(-2 k d + k wd), 1/(1 - exp(-2 k d)), A, and w A cos(beta), w A sin(beta), w A over the number
    //  of values of the mean (as wave_lib_irregular_1st::wave_cache_points forms them); w, e
    std::vector<double> comp;           // 7 per component
    std::vector<double> we;             // 2 per component

    //  per column of the zone (the order of ioflow::device_gen) and component cos and sin of k (cos(beta) xgen +
    //  sin(beta) ygen), rounded to float as the CPU keeps them: column g, component m at 2 (g M + m)
    std::vector<float> ph;

    //  the wave is on in this time window (B 80)
    double ts=0.0, te=1.0e20;
};

#endif
