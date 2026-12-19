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

#ifndef FNPF_DEVICE_WAVES_H_
#define FNPF_DEVICE_WAVES_H_

#include <vector>

//  The wave theory of the generation zone of FNPF (B 98 2, iowave::fnpf_precalc_relax: eta and Fifsf at eta of the
//  columns of the zone) as the device (A 300, fnpf_device) evaluates it itself: a first-order irregular wave
//  (wave_lib_irregular_1st) as its components.  ioflow::fnpf_device_waves fills it.

struct fnpf_device_waves
{
    //  the columns of the generation zone that are cells, in the order of the targets of fnpf_precalc_relax: the
    //  index of the slice (IJ)
    std::vector<int> cq;

    //  the components: per component k, exp(-2 k d), 1/(1 - exp(-2 k d)), A, w A / k (the amplitudes of eta and of
    //  the potential as wave_cache_points forms them); w, e
    int M=0;
    std::vector<double> comp;           // 5 per component
    std::vector<double> we;             // 2 per component

    //  per column and component cos and sin of k (cos(beta) xgen + sin(beta) ygen), rounded to float as the CPU
    //  keeps them (cS, sS): column g, component m at g M + m
    std::vector<float> cs, ss;

    //  the potential is that of z = eta, not below -wD (wave_interface::wave_fi_c)
    double wD=0.0;
};

#endif
