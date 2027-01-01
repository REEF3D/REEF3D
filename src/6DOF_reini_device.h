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

#ifndef SIXDOF_REINI_DEVICE_H_
#define SIXDOF_REINI_DEVICE_H_

#include<vector>

class lexer;
class reinidisc_f;
class cfd_device;

// The reinitialisation of the level set of a floating body in its box of cells (sixdof_obj_cfd::reini_box) on the device of
// N 60: the five pseudo-time steps of the list of cells, without the host in between (cfk_breini). The device holds the box
// with three cells around it, counted from a corner of its own; the sides of the grid are zero gradient. The host keeps the
// level set in double: it adds the change that the device has made.
// REEF3D_CFD_DEVICE_REINI=0: on the host as before
class sixdof_reini_device
{
public:
    sixdof_reini_device() {}
    ~sixdof_reini_device();
    sixdof_reini_device(const sixdof_reini_device&) = delete;
    sixdof_reini_device& operator=(const sixdof_reini_device&) = delete;

    // steps pseudo-time steps (RK2) of the cells of the list (their numbers in the field fb) in the box is, ie, js, je,
    // ks, ke; false: not on the device, fb as it was
    bool run(lexer*, const reinidisc_f*, double *fb, const int *box, const std::vector<int> &cell, int steps);

private:
    bool start(lexer*, const reinidisc_f*);

    cfd_device *dev = nullptr;
    int state = 0;                  // 0 not asked yet, 1 there, -1 not
    long capn = 0, capl = 0;        // cells of the box and of the list there is room for
    long tab[3] = {0,0,0}, f0 = 0, f1 = 0;
    std::vector<double> T;
    std::vector<int> num;
    std::vector<float> was;
};

#endif
