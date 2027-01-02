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

#ifndef DIFF_FORCED_H_
#define DIFF_FORCED_H_

#include"increment.h"
#include<vector>

class lexer;
class fdm;
class matrix_diag;

/*--------------------------------------------------------------------
The solids and the bed (D 1 1 direct forcing, D 1 2 cut cells) in the implicit diffusion (D 20 2) with no-slip walls
(D 22 other than 1).

The forcing takes the faces in the solid to the velocity 0 after the diffusion.  The diffusion did not know:
over one step the fluid pulled the faces in the solid along, and they were stopped only afterwards.  The wall
slipped, the more the larger nu dt/dx2, in a steady flow as well.  And the wall was at the first velocity node
in the solid, half a cell too deep in the mean.

Here, for the level set phi of the solids at the velocity nodes:
  phi < 0    the velocity is 0 in the diffusion too, and on the faces of the cells with their centre in the solid
  phi > 0    a neighbour in the solid: the velocity is 0 at the surface, the part phi/(phi - phi_nb) of the
             distance away, not at the node of the neighbour (at least a tenth of the distance)
The matrix has the terms of the walls already; a link without gradient (the wall law, B 10) stays without.

D 1 2 (cut cells, no forcing): the closed faces are 0, an open face with its centre in the solid lies at the wall.

Not for the bed of the parcels of CPM (S 10 1, Q 10), which moves.
--------------------------------------------------------------------*/

// The tolerance of the host solver (N 43) in a laminar flow with no-slip walls: 1e-10 where ctrl.txt has the default.
// The criterion is the norm of the residual over the number of cells, not relative to the velocities. With 1e-5
// the solver stopped before the first iteration in slow flow: the walls took no momentum, and the residual was a
// steady force on still water.  With D 22 1 a uniform velocity solves the system exactly
struct diff_tolerance
{
    lexer *p;
    const double tol;

    diff_tolerance(lexer*);
    ~diff_tolerance();
    diff_tolerance(const diff_tolerance&) = delete;
    diff_tolerance& operator=(const diff_tolerance&) = delete;
};

class diff_forced : public increment
{
public:
    // c = 0, 1, 2 (u, v, w): the rows of the matrix in the order of ULOOP, VLOOP, WLOOP, and a->rhsvec
    void rows(lexer*, fdm*, matrix_diag&, int c);

    static bool active(lexer*);

    // for the kernels of the device (idiff2_FS_device): phi at the velocity nodes of component c with one layer around
    // the cells of the rank, in the layout of the fields; and whether the row of cell (i,j,k) is the velocity 0
    void nodes(lexer*, fdm*, int c, double *ph);
    bool closed(lexer*, fdm*, int c, int ii, int jj, int kk);

private:
    double phi(lexer*, fdm*, int c, int di, int dj, int dk) const;
    void link(double &m, double &diag, double phi0, double phin) const;
    void row(lexer*, fdm*, matrix_diag&, int n, int c);
    void columns(lexer*, fdm*, matrix_diag&, int c);

    std::vector<double> win;    // columns: the level set at the velocity nodes of three slices
    std::vector<int> near;
};

#endif
