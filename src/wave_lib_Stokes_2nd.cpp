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

#include "wave_lib_Stokes_2nd.h"
#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"

wave_lib_Stokes_2nd::wave_lib_Stokes_2nd(lexer *p, ghostcell *pgc) : wave_lib_parameters(p, pgc)
{
    parameters(p, pgc);

    if(p->mpirank == 0)
    {
        cout << "Wave_Lib: 2nd-order Stokes waves " << endl;
        cout << "k: " << wk << " w: " << ww << " f: " << wf << " T: " << wT << " L: " << wL << " d: " << wdt << " kd: " << wdt * wk << " c: " << p->wC << endl;
        cout << "d/gT^2: " << wdt / (fabs(p->W22) * wT * wT) << " H/gT^2: " << wH / (fabs(p->W22) * wT * wT) << endl;
    }

    singamma = sin((p->B105_1) * (PI / 180.0));
    cosgamma = cos((p->B105_1) * (PI / 180.0));
}

wave_lib_Stokes_2nd::~wave_lib_Stokes_2nd()
{
}

double wave_lib_Stokes_2nd::wave_u(lexer *p, double x, double y, double z)
{
    double vel;

    vel = wave_horzvel(p, x, y, z);

    return cosgamma * vel;
}

double wave_lib_Stokes_2nd::wave_v(lexer *p, double x, double y, double z)
{
    double vel;

    vel = wave_horzvel(p, x, y, z);

    return singamma * vel;
}

double wave_lib_Stokes_2nd::wave_w(lexer *p, double x, double y, double z)
{
    double vel;

    teta = wk * x - ww * (p->wavetime) + pshift;

    vel = ww * wa * (sinh(wk * (wdt + z)) / sinh(wk * (wdt))) * sin(teta) + 0.75 * wk * ww * wa * wa * (sinh(2.0 * wk * (wdt + z)) / pow(sinh(wk * (wdt)), 4.0)) * sin(2.0 * teta);

    return vel;
}

double wave_lib_Stokes_2nd::wave_horzvel(lexer *p, double x, double y, double z)
{
    double vel;

    teta = wk * x - ww * (p->wavetime) + pshift;

    vel = ww * wa * (cosh(wk * (wdt + z)) / sinh(wk * (wdt))) * cos(teta) + 0.75 * wk * ww * wa * wa * (cosh(2.0 * wk * (wdt + z)) / pow(sinh(wk * (wdt)), 4.0)) * cos(2.0 * teta);

    return vel;
}

double wave_lib_Stokes_2nd::wave_eta(lexer *p, double x, double y)
{
    double eta;

    teta = wk * x - ww * (p->wavetime) + pshift;

    eta = wa * cos(teta) + 0.25 * wk * wa * wa * (cosh(wk * wdt) / pow(sinh(wk * wdt), 3.0)) * (2.0 + cosh(2.0 * wk * wdt)) * cos(2.0 * teta);

    return eta;
}

double wave_lib_Stokes_2nd::wave_fi(lexer *p, double x, double y, double z)
{
    double fi;

    teta = wk * x - ww * (p->wavetime) + pshift;

    fi = ((ww * wa) / wk) * (cosh(wk * (wdt + z)) / sinh(wk * (wdt))) * sin(teta)

         + (3.0 / 8.0) * ww * wa * wa * (cosh(2.0 * wk * (wdt + z)) / pow(sinh(wk * (wdt)), 4.0)) * sin(2.0 * teta);

    return fi;
}

void wave_lib_Stokes_2nd::parameters(lexer *p, ghostcell *pgc)
{
}

void wave_lib_Stokes_2nd::wave_prestep(lexer *p, ghostcell *pgc)
{
}

// B 533: mean mass flux of the wave, linear theory g a^2 k / (2 omega)
bool wave_lib_Stokes_2nd::wave_mass_flux(lexer *p, double &Mx, double &My)
{
    const double M = ww > 0.0 ? 9.81 * wa * wa * wk / (2.0 * ww) : 0.0;
    Mx = cosgamma * M;
    My = singamma * M;
    return true;
}

// the wave as harmonics (wave_lib.h, wave_harm): the two harmonics of wave_eta, wave_horzvel and wave_w
bool wave_lib_Stokes_2nd::wave_harmonics(wave_harm &h) const
{
    h.nh = 2;
    h.k = wk;
    h.omega = ww;
    h.phase0 = pshift;
    h.depth = wdt;
    h.cosg = cosgamma;
    h.sing = singamma;
    h.E[0] = wa;
    h.E[1] = 0.25 * wk * wa * wa * (cosh(wk * wdt) / pow(sinh(wk * wdt), 3.0)) * (2.0 + cosh(2.0 * wk * wdt));
    h.A[0] = ww * wa * cosh(wk * wdt) / sinh(wk * wdt);
    h.A[1] = 0.75 * wk * ww * wa * wa * cosh(2.0 * wk * wdt) / pow(sinh(wk * wdt), 4.0);
    return true;
}
