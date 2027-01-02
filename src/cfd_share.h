/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef CFD_SHARE_H_
#define CFD_SHARE_H_

#include<vector>
#include<cstddef>

class lexer;
class cfd_device;

// What the schemes of REEF3D::CFD on a device (N 60) know together, so that each does not find it out again in
// every step.
//
// The flags of the cells (flag1 to flag4, flagsf4, DF): the schemes keep lists made from them and compared the
// arrays with a copy of their own, some 25 times per step. The functions that write flags count here
// (cfd_flags_touched), and the arrays are compared only after such a call. The same for the level sets of the solids
// and of the bed, which are fixed after the first steps where nothing in the run moves them (cfd_geometry_fixed).
//
// The fields a scheme has on the device of the rank (give): the others read them there (take) in place of a copy of
// their own. drop: the host has changed the field.
//
// REEF3D_CFD_DEVICE_SHARE=0: every scheme compares and sends by itself, as before. =2: compared all the same, and a
// message where a flag, a solid or a field is not what was taken for granted (for the tests).
int  cfd_share_mode();

void cfd_flags_touched();

// kept holds the array flag as it was at the last call that found it changed (the caller copies it then); gen: a
// number of the caller for each group of arrays, -1 at first. The arrays of a group are asked in one go, last with
// the last one
bool cfd_flags_same(const std::vector<int> &kept, const int *flag, size_t n, long &gen, bool last=true);

// nothing in the run moves a solid, the bed or a body, and the first steps are done
bool cfd_geometry_fixed(lexer*);
// a comparison left out because of it was wrong (mode 2)
void cfd_share_complain(const char *what);

// One floating body that moves in a grid without solids and bed (N 60 on one rank, sixdof_obj_cfd::box_on): its level
// set fb, the shares fbh1-5, fbw1-3 and the flags made from them differ from those of the step before in the cells
// b = is, ie, js, je, ks, ke only (the hull before and now with the band of the forcing).
//   moved: the body wrote the fields of these cells; done: the flags of the grid are those of the fields (from the first
//   call on, after an update of the whole grid, the boxes are good); drop: the whole grid again
//   changed: the cells written since the last done(); hull: the cells of the body now. false: the whole grid
struct cfd_body_box
{
    static void moved(const double *fb, const int *cells, const int *now);
    static void done();
    static void drop();
    static bool changed(const double *fb, int *b);
    static bool hull(const double *fb, int *b);
};

struct cfd_share
{
    // PHIN: the level set before its last transport (momentum_rk::frk1 with N 40 5)
    enum {PHI, PRESS, VISC, EDDY, PHIN, N};

    // the field V of the host is at the entry off of the view dev, ghost cells too; step: the step it is good for
    // (-1: until it is dropped)
    static void give(int what, const double *V, cfd_device *dev, long off, int step=-1);
    static void drop(int what);
    // the host has changed the entries of a list only: these to the device
    static void patch(int what, const std::vector<int> &list);

    // the entry, counted from the start of the view dev (it may lie before it); false: not there, or the numbers of
    // the view do not reach. n: the entries of the field
    static bool take(int what, const double *V, cfd_device *dev, long n, int step, long &off);

    // mode 2: the field V of the host against the n entries of the device root from at
    static void compare(const char *name, const double *V, cfd_device *root, long at, long n, int step);
};

#endif
