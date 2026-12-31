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

#include "fdm.h"
#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"

double iowave::rb1_ext(lexer *p, int var)
{
    double x0, y0;

    if(var == 1)
    {
        x0 = p->pos1_x();
        y0 = p->pos1_y();
    }

    if(var == 2)
    {
        x0 = p->pos2_x();
        y0 = p->pos2_y();
    }

    if(var == 3 || var == 4)
    {
        x0 = p->pos_x();
        y0 = p->pos_y();
    }

    return zones.relax_weight(x0, y0);
}

int iowave::rb1_flag(lexer *p, int var)
{
    double x0, y0;

    if(var == 1)
    {
        x0 = p->pos1_x();
        y0 = p->pos1_y();
    }

    if(var == 2)
    {
        x0 = p->pos2_x();
        y0 = p->pos2_y();
    }

    if(var == 3 || var == 4)
    {
        x0 = p->pos_x();
        y0 = p->pos_y();
    }

    return zones.relax_flag(x0, y0);
}

double iowave::rb3_ext(lexer *p, int var)
{
    double x0, y0;

    if(var == 1)
    {
        x0 = p->pos1_x();
        y0 = p->pos1_y();
    }

    if(var == 2)
    {
        x0 = p->pos2_x();
        y0 = p->pos2_y();
    }

    if(var == 3 || var == 4)
    {
        x0 = p->pos_x();
        y0 = p->pos_y();
    }

    return zones.beach_weight(x0, y0);
}

double iowave::ramp(lexer *p)
{
    double f = 1.0;

    // B 95: at the time of the targets (the stage output)
    const double tr = (p->B95 != 0.0) ? p->wavetime : p->simtime;

    if(p->B101 == 1 && tr < p->B102 * p->wT)
    {
        f = tr / (p->B102 * p->wT) - (1.0 / PI) * sin(PI * (tr / (p->B102 * p->wT)));
    }

    if(p->B101 == 2 && tr < p->B102)
    {
        f = tr / (p->B102) - (1.0 / PI) * sin(PI * (tr / (p->B102)));
    }

    return f;
}

double iowave::ramp_beach(lexer *p, double xb)
{
    if(b532_cg < 0.0)
    {
        const double g = 9.81, h = p->wd;
        b532_T = p->B528 > 0.0 ? p->B528 : (p->wTp > 0.0 ? p->wTp : p->wT);
        const double w = b532_T > 0.0 ? 2.0 * PI / b532_T : 0.0;

        double k = w / sqrt(g * h);
        for(int q = 0; q < 50 && w > 0.0; ++q)
        {
            const double th = tanh(k * h);
            k -= (g * k * th - w * w) / (g * th + g * k * h * (1.0 - th * th));
        }

        b532_cg = (w > 0.0 && k > 0.0) ? 0.5 * (w / k) * (1.0 + (2.0 * k * h < 700.0 ? 2.0 * k * h / sinh(2.0 * k * h) : 0.0)) : sqrt(g * h);

        if(p->mpirank == 0)
            cout << "iowave: B 532 1: the wave theory at the beach from t = x / " << b532_cg << " s (c_g of T " << b532_T << " s)" << endl;
    }

    const double tr = ((p->B95 != 0.0) ? p->wavetime : p->simtime) - MAX(xb, 0.0) / b532_cg;

    if(tr <= 0.0)
        return 0.0;

    const double D = p->B101 == 1 ? p->B102 * p->wT : (p->B101 == 2 ? p->B102 : 2.0 * b532_T);

    if(D > 0.0 && tr < D)
        return tr / D - (1.0 / PI) * sin(PI * tr / D);

    return 1.0;
}
