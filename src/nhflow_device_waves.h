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

#ifndef NHFLOW_DEVICE_WAVES_H_
#define NHFLOW_DEVICE_WAVES_H_

#include <vector>

//  The relaxation zones of NHFLOW (iowave: WL_relax, U_relax, V_relax, W_relax with the targets of
//  nhflow_precalc_relax, B 98 2 and the beach B 99 1/2) as the device (A 500, nhflow_device) runs them:
//  the columns of the zones with their relaxation factors and the wave theory as harmonics (wave_harm), which the
//  device evaluates itself at the start of every step.  ioflow::nhflow_device_zones fills it.

struct nhflow_device_waves
{
    //  the columns of the zones (iowave zonecol_build, the order of ZCOLLOOP)
    std::vector<int> ci, cj;

    //  per column: bit 0 generation zone (B 98 2), bit 1 beach of the level (WL_relax), bit 2 beach of the
    //  velocities (U_relax, V_relax, W_relax)
    std::vector<unsigned char> flag;

    //  relax4_wg and relax4_nb of the column
    std::vector<double> rg, rb;

    //  k x of the column (the cached coordinate of the wave, iowave::xgen) in [0, 2 pi)
    std::vector<double> kx;

    //  the switches of the targets (iowave u_switch .. h_switch)
    int us=1, vs=1, ws=1, hs=1;

    //  the wave: harmonics, the level of the theory (phimean: z = ZSP - phimean) and the depth below which the
    //  velocities are those of its level (wave_interface: z >= -wD)
    int nh=0;
    double k=0.0, omega=0.0, phase0=0.0, depth=0.0, cosg=1.0, sing=0.0;
    double E[5]={0.0,0.0,0.0,0.0,0.0}, A[5]={0.0,0.0,0.0,0.0,0.0};
    double phimean=0.0, wD=0.0;

    //  or a first-order irregular wave (wave_lib_irregular_1st, irr 1) as its M components: per component k,
    //  exp(-2 k d), 1/(1 - exp(-2 k d)), A, w A cos(beta), w A sin(beta), w A (as wave_cache_points forms them), w, e;
    //  per column of the zones and component cos and sin of k (cos(beta) xgen + sin(beta) ygen), rounded to float as
    //  the CPU keeps them (cS, sS; 0 outside the generation zone); mu, mv: the factors of u and v
    int irr=0, M=0;
    double mu=1.0, mv=1.0;
    std::vector<double> comp;           // 9 per component
    std::vector<double> cs, ss;         // column z, component m: z M + m
};

#endif
