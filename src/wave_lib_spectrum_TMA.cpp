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

#include "ghostcell.h"
#include "lexer.h"
#include "wave_lib_spectrum.h"

//  The TMA spectrum: the JONSWAP spectrum times the depth factor of Kitaigorodskii (Bouws et al. 1985).
//  Both the JONSWAP factor (1 - 0.287 ln gamma), an approximation for gamma up to about 7, and the depth
//  factor remove energy, so the unscaled spectrum has a smaller Hs than the input (for gamma = 20 at
//  kh = 1.3, 1.5 cm instead of 2.54 cm). The spectrum is therefore scaled once so that its zeroth
//  moment gives the input Hs, m0 = Hs^2/16, as for the measured TMA spectra of laboratory waves.
double wave_lib_spectrum::TMA(lexer *p, double w)
{
    if(tma_scale < 0.0)
    {
        const int N = 20000;
        const double w0 = 0.05 * p->wwp;
        const double w1 = 10.0 * p->wwp;
        const double dww = (w1 - w0) / double(N);

        double m0 = 0.0;
        for(int n = 0; n <= N; ++n)
            m0 += (n == 0 || n == N ? 0.5 : 1.0) * TMA_shape(p, w0 + double(n) * dww) * dww;

        tma_scale = (m0 > 0.0) ? p->wHs * p->wHs / (16.0 * m0) : 1.0;

        if(p->mpirank == 0)
            cout << "TMA spectrum (B 85 22): scaled by " << tma_scale << " to Hs = " << p->wHs << " m (m0 = Hs^2/16)" << endl;
    }

    return tma_scale * TMA_shape(p, w);
}

//  unscaled TMA spectrum
double wave_lib_spectrum::TMA_shape(lexer *p, double w)
{
    const double sig = (w <= p->wwp) ? 0.07 : 0.09;

    // PM
    double St = (5.0 / 16.0) * pow(p->wHs, 2.0) * pow(p->wwp, 4.0) * pow(w, -5.0) * exp(-(5.0 / 4.0) * pow(w / p->wwp, -4.0));

    // JONSWAP
    St *= (1.0 - 0.287 * log(p->B88)) * pow(p->B88, exp(-0.5 * pow(((w - p->wwp) / (sig * p->wwp)), 2.0)));

    // TMA
    // the depth of the wave theory (phimean or B 94, as the other spectra; F 60 was -1e20 when the water level was
    // given by other keys, and sqrt of it left phi_tma unset)
    const double wdt_tma = wD;

    double phi_tma = 1.0;
    if(w * sqrt(wdt_tma / 9.81) < 1)
        phi_tma = 0.5 * pow(w * sqrt(wdt_tma / 9.81), 2);

    if(w * sqrt(wdt_tma / 9.81) >= 1 && w * sqrt(wdt_tma / 9.81) < 2)
        phi_tma = (1 - 0.5 * pow(2 - w * sqrt(wdt_tma / 9.81), 2));

    if(w * sqrt(wdt_tma / 9.81) >= 2)
        phi_tma = 1.0;

    St *= phi_tma;

    return St;
}
