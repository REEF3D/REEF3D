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

#ifndef MOMENTUM_SINK_H_
#define MOMENTUM_SINK_H_

#include"increment.h"
#include<functional>
#include<utility>
#include<vector>

class lexer;
class fdm;
class fdm_nhf;
class ghostcell;

//  Forces of structures and animals on the water, given at points, as a source of the momentum of CFD and NHFLOW:
//  the nets, ropes and cages of REEF3D::CORAL (coral/reef3d), the fish of X 340 (fish_forcing).
//
//  A set holds points and forces [N], the same on all ranks. Several sets can be there at a time; each registers itself.
//  The force of a point goes to the faces (CFD) or cells (NHFLOW) around it with the cosine kernel of two cells width, as
//  an acceleration in Fext, Gext, Hext, which the momentum of the next stage takes and clears. What is new against the
//  separate routines of the old nets:
//  * the weights are those of the water only: faces in the air, in a solid or in the bed and cells of dry columns take
//    nothing, and their part goes to the water around the point. The sum over all ranks normalizes them, so that the
//    water takes the force to the last digit, also at the surface, at the bed, at walls and on stretched grids
//  * one routine for the grid of level 0 and the patches of the mesh refinement
//  The missing part is made up for down to a quarter of the kernel in the water; with less the force fades out with it,
//  so that a point leaving the water does not push a last cell.
//  Architect: Hans Bihs

class momentum_sink : public increment
{
public:
    momentum_sink();
    virtual ~momentum_sink();
    momentum_sink(const momentum_sink&) = delete;
    momentum_sink &operator=(const momentum_sink&) = delete;

    // 3 values per point: position and force on the water [N]
    void set(std::vector<double> x, std::vector<double> f);
    int points() const {return int(x_.size()/3);}

    // some set is there (it may have no points yet)
    static bool any();
    // all sets into Fext, Gext, Hext. Collective on level 0
    static void cfd(lexer*, fdm*, ghostcell*);
    static void nhflow(lexer*, fdm_nhf*, ghostcell*);
    // NHFLOW on a device (N 60): the points of all sets (3 values each) to xyz, the cells that the last nhflow() gave a part
    // to: first cell and number, as often as a point gave it
    static void nhflow_points(std::vector<double> &xyz);
    static void nhflow_cells(std::vector<std::pair<int,int>> &c);
    // onto the grid of a CFD patch (cfd_amr): the forces that cfd() put on level 0 last: width: the
    // cells of the kernel in cells of the patch per direction at a point, fmax the widest
    static void cfd_patch(lexer*, fdm*, int fmax, const std::function<void(const double*,int*)> &width);

private:
    // the kernel of every point on the grid: with sum the share in the water per component is added up, else the forces go
    // to Fext, Gext, Hext
    void spread(lexer*, fdm*, const std::vector<double> &x, const std::vector<double> &f, int fmax, const std::function<void(const double*,int*)> *width, std::vector<double> *sum);
    // NHFLOW: a water column that takes a part of the force of point q: the n cells from at on, their kernel values from wz_[w] on
    struct column
    {
        int q, at, n;
        size_t w;
        double wh, WL, vol;
    };
    void weights(lexer*, fdm_nhf*, std::vector<double> &sum);
    void normalize(ghostcell*, std::vector<double> &sum);

    static std::vector<momentum_sink*> &sets();

    std::vector<double> x_, f_;
    std::vector<double> xs_, fs_;   // as level 0 took them last (cfd), for the patches
    std::vector<column> cols_;
    std::vector<double> wz_;
    std::vector<double> scale_;     // CFD: per point and component, 1/(share of the kernel in the water), at most 4
};

#endif
