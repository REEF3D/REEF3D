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

#include "wave_lib_linear.h"
#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"

wave_lib_linear::wave_lib_linear(lexer *p, ghostcell *pgc) : wave_lib_parameters(p, pgc)
{
    parameters(p, pgc);

    // waves on a background (B 530): sigma and depth of the orbital velocities, as constructed
    wsig = ww;
    wdk = wdt;
    wa0 = wa;
    waf = 1.0;

    if(p->mpirank == 0)
    {
        cout << "Wave_Lib: linear waves " << endl;
        cout << "k: " << wk << " w: " << ww << " f: " << wf << " T: " << wT << " L: " << wL << " d: " << wdt << " kd: " << wdt * wk << " c: " << p->wC << endl;
        cout << "d/gT^2: " << wdt / (fabs(p->W22) * wT * wT) << " H/gT^2: " << wH / (fabs(p->W22) * wT * wT) << endl;
    }

    singamma = sin((p->B105_1) * (PI / 180.0));
    cosgamma = cos((p->B105_1) * (PI / 180.0));
}

wave_lib_linear::~wave_lib_linear()
{
}

double wave_lib_linear::wave_u(lexer *p, double x, double y, double z)
{
    double vel;

    vel = wave_horzvel(p, x, y, z);

    return cosgamma * vel;
}

double wave_lib_linear::wave_v(lexer *p, double x, double y, double z)
{
    double vel;

    vel = wave_horzvel(p, x, y, z);

    return singamma * vel;
}

double wave_lib_linear::wave_horzvel(lexer *p, double x, double y, double z)
{
    double vel = 0.0;

    teta = wk * x - ww * (p->wavetime) + pshift;

    vel = wsig * wa * (cosh(wk * (wdt + z)) / sinhkd()) * cos(teta);

    return vel;
}

double wave_lib_linear::wave_w(lexer *p, double x, double y, double z)
{
    double vel = 0.0;

    teta = wk * x - ww * (p->wavetime) + pshift;

    vel = wsig * wa * (sinh(wk * (wdt + z)) / sinhkd()) * sin(teta);

    return vel;
}

double wave_lib_linear::wave_eta(lexer *p, double x, double y)
{
    double eta = 0.0;

    teta = wk * x - ww * (p->wavetime) + pshift;

    eta = wa * cos(teta);

    return eta;
}

double wave_lib_linear::wave_fi(lexer *p, double x, double y, double z)
{
    double fi;

    teta = wk * x - ww * (p->wavetime) + pshift;

    fi = ((wsig * 0.5 * wH) / (wk)) * (cosh(wk * (wdt + z)) / sinhkd()) * sin(teta);

    return fi;
}

void wave_lib_linear::wave_uvw_c(lexer *p, int q, double z, double &u, double &v, double &w)
{
    const double vel = wave_horzvel(p, cache_x[q], cache_y[q], z);

    u = cosgamma * vel;
    v = singamma * vel;
    w = wave_w(p, cache_x[q], cache_y[q], z);
}

void wave_lib_linear::parameters(lexer *p, ghostcell *pgc)
{
}

void wave_lib_linear::wave_prestep(lexer *p, ghostcell *pgc)
{
}

void wave_lib_linear::wave_comp(int n, double &k, double &omega, double &sigma, double &beta, double &af) const
{
    k = wk;
    omega = ww;
    sigma = wsig;
    beta = 0.0;
    af = waf;
}

void wave_lib_linear::wave_comp_set(int n, double k, double sigma, double af)
{
    wk = k;
    wsig = sigma;
    waf = af;
    wa = wa0 * af;
}

// B 533: mean mass flux of the wave, g a^2 k / (2 sigma)
bool wave_lib_linear::wave_mass_flux(lexer *p, double &Mx, double &My)
{
    const double M = wsig > 0.0 ? 9.81 * wa * wa * wk / (2.0 * wsig) : 0.0;
    Mx = cosgamma * M;
    My = singamma * M;
    return true;
}

// the wave as harmonics (wave_lib.h, wave_harm): one harmonic, the orbital velocities of wave_horzvel and wave_w
bool wave_lib_linear::wave_harmonics(wave_harm &h) const
{
    h.nh = 1;
    h.k = wk;
    h.omega = ww;
    h.phase0 = pshift;
    h.depth = wdt;
    h.cosg = cosgamma;
    h.sing = singamma;
    h.E[0] = wa;
    h.A[0] = wsig * wa * cosh(wk * wdt) / sinh(wk * wdk);
    return true;
}
