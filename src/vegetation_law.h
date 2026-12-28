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

#ifndef VEGETATION_LAW_H_
#define VEGETATION_LAW_H_

#include<cmath>

/*--------------------------------------------------------------------
Drag of rigid vegetation (A 239 1: SFLOW sflow_vegetation.h, NHFLOW vrans_nhflow_source_vel.cpp). No lexer, no MPI: unit
test Regression/unit/vegetation_law_test.cpp

K = 1/2 C_D m D [1/m]: drag coefficient, stems per m2, stem diameter; hv: height of the plants
Force of the plants on the water per volume and density: K |u| u (Morison, without the inertia part)

Depth-averaged flow, resistance tau/rho = c |U| U with the bed c_b (Manning: g n^2/h^(1/3)):
  water below the tops     c = c_b + K h
  water above the tops     Baptist et al. (2007), J. Hydraul. Res. 45(4): the flow between the plants has one speed, above
                           them a logarithmic profile starts:
                             1/sqrt(c) = 1/sqrt(c_b + K hv) + ln(h/hv)/kappa
                           (their C_r = sqrt(1/(1/C_b^2 + C_D m D hv/(2g))) + sqrt(g)/kappa ln(h/hv), C_r = sqrt(g/c))
  plain                    c = c_b + K min(h,hv): the depth mean speed also between the plants, for waves, where no shear
                           layer develops above the plants within a period (Mendez and Losada 2004)
The bed below the plants feels their slower flow: tau_b/rho = c_b u_v^2, u_v^2 = U^2 c/(c_b + K hv)
--------------------------------------------------------------------*/

namespace vegetation_law
{
    inline double resistance(double cb, double h, double K, double hv, bool plain)
    {
        if(K<=0.0 || hv<=0.0 || h<=0.0)
        return cb;

        if(h<=hv || plain)
        return cb + K*(h<hv ? h : hv);

        const double r = 1.0/std::sqrt(cb + K*hv) + std::log(h/hv)/0.4;
        const double c = 1.0/(r*r);

        // sparse, low plants: never smoother than the bed alone
        return c>cb ? c : cb;
    }

    // tau_b/rho over c_b U^2: the share of the bed shear stress that is left below the plants
    inline double bed_share(double cb, double h, double K, double hv, bool plain)
    {
        if(K<=0.0 || hv<=0.0 || h<=hv || plain)
        return 1.0;

        const double s = resistance(cb,h,K,hv,false)/(cb + K*hv);
        return s<1.0 ? s : 1.0;
    }

    // the part of the layer z1..z2 above the bed that the plants fill
    inline double layer_share(double z1, double z2, double hv)
    {
        if(hv<=z1 || z2<=z1)
        return 0.0;

        return hv>=z2 ? 1.0 : (hv-z1)/(z2-z1);
    }
}

#endif
