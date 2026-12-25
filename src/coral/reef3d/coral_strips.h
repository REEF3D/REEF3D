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

// The flexible strips of CFD (Z 10 1, Z 11, Z 12) on CORAL's beams: coral/structure/coral_strip holds the structure, its
// surface points and the coupling in the stages of the momentum steps; here the points meet the grid. Velocities are
// interpolated to the points and the forces spread from them with the three-point kernel of Roma et al. (1999) at the
// staggered positions, over 3 cells in each direction and scaled with the cell of the point.
//
// Every rank advances the same strips: the velocities of all points are summed over the ranks once per stage. Each rank
// adds the forces to its own cells only.
//
// Keys:
//   Z 11 x y z L W T rho E Ix Iy Iz nu N    foot, length, width (along y), thickness, material, moments of area, elements
//   Z 12 cx cy cz kx ky kz                  viscous damping of the strains and of the curvatures (stress 2 c rate)
//   Y 2 1                                   the fluid gives no moments
//   T 10 2                                  k-omega: omega of the strips' walls in the cells of the kernel
//   X 19                                    REEF3D_CFD_Beam: position of the nodes, force of the fluid
//   P 20, P 30                              REEF3D_CFD_Beam_STL: surface (.stl), points with the fluid velocities (.csv)

#ifndef CORAL_STRIPS_H_
#define CORAL_STRIPS_H_

#include"fsi_interface.h"
#include"increment.h"
#include"field4.h"
#include<fstream>
#include<memory>
#include<vector>

namespace coral
{
    class strip;
}

class coral_strips final : public fsi, public increment
{
public:
    coral_strips(lexer*, ghostcell*);
    ~coral_strips();

    void initialize(lexer*, fdm*, ghostcell*, turbulence*) override;
    void forcing(lexer*, fdm*, ghostcell*, double alpha, field&, field&, field&, field&, field&, field&, bool last) override;

private:
    // the kernel of one point: cell, cell size, weights of the cells ic-2 .. ic+2 at the faces (f) and the centres (c)
    struct axis {int ic; double d; double f[5], c[5];};
    static bool locate(const double *N, int n, double x, int &ic);
    static bool weigh(const double *N, const double *P, int n, bool flat, double x, axis&);
    bool stencil(lexer*, const double *x, axis &ax, axis &ay, axis &az) const;

    double cell_size(lexer*, ghostcell*, const double *x) const;
    void sample(lexer*, ghostcell*, field&, field&, field&);
    void spread(lexer*, double adt, field&, field&, field&);
    void wall_omega(lexer*, ghostcell*);
    void log(lexer*);
    void print(lexer*);

    struct output {std::ofstream position, force;};

    int n_ = 0;
    std::vector<std::unique_ptr<coral::strip>> strip_;
    std::vector<output> out_;
    std::vector<double> buf_;
    std::unique_ptr<field4> omega_;
    turbulence *turb_ = nullptr;
    double printtime_ = 0.0;
    int printcount_ = 0;
};

#endif
