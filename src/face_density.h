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

#ifndef FACE_DENSITY_H_
#define FACE_DENSITY_H_

#include"increment.h"
#include"density.h"
#include"density_f.h"
#include"lexer.h"
#include"fdm.h"
#include<vector>

// The density at the faces of the cells for one projection, worked out once. The matrix of the
// pressure correction (poisson_pcorr::start) took it for all six faces of a cell, every face from
// both of its cells, and the velocity correction (pjm_corr::ucorr, vcorr, wcorr) for the same faces
// once more: nine calls of density::roface per cell, each with the level set at the face and, in the
// interface band, the interface width and the smoothed step. Here rx, ry, rz hold the density of
// the face to x+, y+, z+ of every cell of the loop, three calls per cell.
//
// Only without the mesh refinement (G 1 0) and for density_f (the two-phase density from the level set): its roface is the same from both
// cells of a face to the last bit (the mean of the two level sets, the larger of the spacings, the
// mean of the two interface widths), so the values are those of the calls they replace. Any other
// density: not filled, the calls stay.
//
// pjm_corr fills it before the matrix and drops it after the velocity correction; the level set
// does not change in between. current: the one of the projection that is running, for poisson_pcorr.
class face_density : public increment
{
public:
    std::vector<double> rx, ry, rz;
    bool valid = false;
    const fdm *owner = nullptr;      // the grid the arrays belong to

    static const face_density *current;

    void fill(lexer *p, fdm *a, density *pd)
    {
        valid = false;
        owner = nullptr;

        // the mesh refinement prepares several grids before it solves: the calls stay
        if(dynamic_cast<density_f*>(pd)==nullptr || p->G1>0)
        return;

        const size_t nc = size_t(p->imax)*size_t(p->jmax)*size_t(p->kmax);
        rx.resize(nc);
        ry.resize(nc);
        rz.resize(nc);

        const bool ydir = (p->y_dir!=0.0);

        LOOP
        {
        rx[IJK] = pd->roface(p,a,1,0,0);
        rz[IJK] = pd->roface(p,a,0,0,1);
        if(ydir)
        ry[IJK] = pd->roface(p,a,0,1,0);
        }

        valid = true;
        owner = a;
    }

    // filled for this grid
    bool ok(const fdm *a) const {return valid && owner==a;}

    void drop() {valid = false; owner = nullptr;}

    // the cell (ii,jj,kk) of the rank is a cell of the loop: its faces are in the arrays
    static bool has(lexer *p, int ii, int jj, int kk)
    {
        return ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && kk>=0 && kk<p->knoz
            && p->flag4[(ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin]>0;
    }

    static size_t at(lexer *p, int ii, int jj, int kk)
    {
        return size_t((ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin);
    }
};

#endif
