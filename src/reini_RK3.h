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

#ifndef REINI_RK3_H_
#define REINI_RK3_H_

#include "field4.h"
#include "increment.h"
#include "reini.h"
#include <vector>

class reinidisc;
class picard;

using namespace std;

class reini_RK3 final : public reini, public increment
{
public:
    reini_RK3(lexer *p, int);
    virtual ~reini_RK3();
    void start(fdm *, lexer *, field &, ghostcell *, ioflow *) override final;

    int *sizeM;
    field4 frk1, frk2, dt;

private:
    picard *ppicard;
    reinidisc *prdisc;
    class reinidisc_f *prdisc_band;  // prdisc, for the narrow band (F 48)
    std::vector<unsigned char> band, bandt;

    // the reinitialisation on a device (F 49), reini_RK3_device.cpp
    struct reini_device_host *dh;
    int devtried;
    void device_setup(lexer *, fdm *, ghostcell *);
    bool device_start(lexer *, fdm *, ghostcell *, field &, const unsigned char *);
    void device_release();

    void step(lexer *, fdm *);
    void time_preproc(lexer *);

    double starttime, endtime;

    int gcval_phi, gcval_ro, gcval_iniphi, reiniter, n, gcval;
};

#endif
