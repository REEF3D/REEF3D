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

#ifndef CFD_GHOST_DEVICE_H_
#define CFD_GHOST_DEVICE_H_

#include<vector>

class lexer;
class fdm;
class ghostcell;

// Lists of boundary faces for the kernels cfk_gface and cfk_gwall (N 60, one rank).
//
// The ghost cells of a velocity component (c 0, 1, 2: ghostcell::start1, 2, 3 with one gcv) or of the level set (c 3: start4) are a linear map of the cells
// next to the face: up to three ghost cells beyond the face from up to three cells before it. The map is taken
// from the routine of the host: every face of gcb1, 2, 3 is probed with unit values in its cells, in the order of
// the host, so that a ghost cell that two faces set takes the value of the second one here too. The whole map
// is then compared once with start1, 2, 3 (without the edges of Y 40, dgcpol) on a field of random numbers in all cells: anything it does not
// hold (an outflow that depends on time, periodic sides, image points, a constant at the wall) shows there,
// build() returns false and the ghost cells stay with the host.
//
// An entry: the cell before the face (four bytes) and the number of its type (two bytes). A type: the stride to
// the next cell beyond the face, the ghost cells that are set (bits 0, 1, 2), nine weights.
struct cfd_ghost_map
{
    enum {TYPE=16, TMAX=2048};

    std::vector<unsigned char> item;    // six bytes per face
    std::vector<double> table;          // TYPE numbers per type
    std::vector<int> set;               // the ghost cells the map sets
    long n = 0;                         // the faces

    bool build(lexer*, ghostcell*, int c, int gcv);
};

// The wall law of the momentum (bcmom::wall_laws) for a component: the cell of a face, u+^2 times the size of the
// cell across the wall, the other component along the wall (0, 1, 2; -1 none, 2D), and the side of the face (1 to 6)
// where the speed is that relative to the point behind the face, which lies in a floating body (else 0). A cell with several walls is once in each pass: the faces of a pass can be worked on at once.
struct cfd_wall_list
{
    enum {TYPE=3, TMAX=2048};

    std::vector<unsigned char> item;
    std::vector<double> table;          // TYPE numbers per type
    std::vector<long> pass;             // where the passes start, and the end
    long n = 0;

    bool add(long cell, double den, int other, int side=0);
    bool finish(long ncell);

private:
    std::vector<long> cells;
    std::vector<int> types;
};

// ghostcell::start4 for a field of the host next to a device (N 60 on one rank, host_threads.h): the faces of a
// cfd_ghost_map in the threads of the machine. Only for a grid whose solids do not move; else, and wherever the
// map does not cover the boundary conditions, start4 itself.
class field;
void cfd_host_start4(lexer *p, ghostcell *pgc, field &f, int gcv);

// the same for ghostcell::start1, 2, 3 (c 0, 1, 2) and start4 (c 3). mark: the field has changed since the last call only in
// the cells with mark what
void cfd_host_start(lexer *p, ghostcell *pgc, field &f, int gcv, int c, const char *mark=nullptr, char what=0);

// a->WL of ioflow_f and iowave::waterlevel_update from the level set, by columns (in the same threads)
void cfd_waterlevel(lexer*, fdm*);

#endif
