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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: a sheet cavity on the blades of a propeller (or a wing) that follows from the pressure, on the solution of
// coral_prop_bem.h in time. Per strip up to two cavities on the back (a sheet divides where it becomes thin in the middle), each from a
// cell to an end between the edges of a cell (cells: the panels of the back from the leading edge on; the last two before the trailing
// edge stay without). Unknown: the sources q on the cells, the ends and the jumps of phi in the wake, of all strips and blades together
// by Newton's method, until none of the three changes (the jumps as well when there is no cavity: pressures that are equal at the trailing
// edge are not linear in them). The matrix is built and solved with the threads of the library, the same to the last digit for any number.
//   on a cavity    p = pv at the edges of the cells, as the speed along the strip that belongs to it (forwards: the square of it alone
//                  also has a solution with the flow reversed). With dphi/dt and the flow across the strips; dphi/dt of the sources with
//                  two levels in time (with three, the end of a cavity gives suction a step later). Linear in the thickness: the condition is
//                  set on the blade, q^2 is left out
//   thickness h    dh/dt + div(h V) = q, V the velocity on the cavity, through the edges of the cells, also to the next strips where
//                  there is a cavity, too; implicit, first order in time. The sum of q dS is dV/dt to the tolerance of the solution
//   its end        h = 0. In the last cell a part s is cavity: 0.3 s (p = pv) + (1 - s)(q - q0) = 0, q0 = -h_old/dt closes what was
//                  there before; so the length is no number of cells. Near the trailing edge pressures that are equal there have no
//                  solution: from 0.6 of the cells on the condition for the jump goes over to Morino's
//   open           where no end has h = 0 the cavity goes to the last cell and what it holds leaves with the flow (open()). It is not
//                  followed into the wake
//   its begin      where p falls below pv; moves so that h >= 0 behind it and p >= pv ahead of it. Smaller cavities than a cell: none.
//                  With start (smooth blades, propeller::hold_vapour): not before the layer on the blade is turbulent or has separated. A cavity
//                  does not hold on to a laminar layer that follows the wall: J.P. Franc and J.M. Michel, J. Fluid Mech. 154, 1985; G. Kuiper,
//                  Cavitation inception on ship propeller models, Delft, 1981
// Not in it: cavities on the face, the cavity of the tip vortex (tip: strips without a cavity), clouds that separate, bubbles, the effect of viscosity.

#ifndef CORAL_PROP_VAPOUR_H_
#define CORAL_PROP_VAPOUR_H_

#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_bem.h"
#include"coral/prop/coral_prop_cavity.h"
#include<algorithm>
#include<vector>

namespace coral
{
    class prop_vapour
    {
    public:
        // after set_body and set_wake (unsteady)
        explicit prop_vapour(const prop_bem&);

        // pv/rho at the cells x sectors, with the same zero as prop_bem::pressure: set before every step
        MatX limit;

        int cells() const {return ne_*ns_;}                     // of a sector: cell = row*strips + strip
        int first() const {return first_;}                      // the panel of cell 0
        const Vec3 &centre(int cell) const {return x_[(size_t)cell];}
        double size(int cell) const {return S_[(size_t)cell];}
        double source(int cell, int sector) const {return q_(cell, sector);}
        double volume(int cell, int sector) const {return S_[(size_t)cell]*hb_(cell, sector);}
        double volume(int sector) const;
        double rate(int sector) const;                          // by the sources
        // flow out of the last cell of a strip [m^3/s]: 0, or the cavity is longer than the cells
        double open(int sector, int strip) const {return flow_(strip, sector);}
        double open(int sector) const {return flow_.col(sector).sum();}
        double area(int sector) const;                          // on the blade
        double covered(int cell, int sector) const;             // part of a cell with a cavity
        // a cavity anywhere on a strip (one alone is the first of its two). On the last ones, that never have one, as on the strip beside them: a
        // sheet goes on into the tip vortex
        bool on(int strip, int sector) const {return from_(std::min(strip, ns_ - 1 - tip), sector) >= 0.0;}
        prop_volume lump(int sector, int strip) const;          // the cavity over a strip at its centre, in the axes of the sector
        const Vec3 &velocity(int cell, int sector) const {return v_[(size_t)sector*cells() + cell];}
        int newton_steps() const {return steps_;}
        double residual() const {return res_;}
        bool converged() const {return ok_;}
        double tol = 1.0e-7;
        int limit_steps = 200;
        int tip = 0;                                            // the last strips never have a cavity
        bool none = false;                                      // no new cavities in the next step
        // strips x sectors: the first cell a cavity may begin with, set before a step (0: anywhere). For blades with a laminar layer: a
        // cavity needs a layer that is turbulent or has separated
        MatX start;

        void save(state_out&) const;                            // the state of a run
        bool load(state_in&);

    private:
        friend class prop_bem;
        // old: dphi/dt = cdt phi - old, changed to hold with the share of the sources
        void solve(prop_bem&, const std::vector<std::vector<Vec3>> &Vin, const MatX &base0, double cdt, MatX &old);
        int part(int cell, int sector) const;                   // the cavity with this cell, -1: none
        int row(int e, int j) const {return e < nc_ ? first_ + e*ns_ + j : N_ + (e - nc_)*ns_ + j;}     // of phi, e = -1: across the leading edge

        int N_ = 0, Z_ = 1, first_ = 0, nc_ = 0, ne_ = 0, ns_ = 0;
        struct cell {Vec3 ta, tb, ga, gb, n; double b[3], ds; int kb[3];};
        std::vector<cell> g_;                                   // rows -1 .. ne-1
        const cell &at(int e, int j) const {return g_[(size_t)(e + 1)*ns_ + j];}
        std::vector<Vec3> x_;
        std::vector<double> S_;
        std::vector<Vec3> mi_, mj_;                             // edges times normals: node e of strip j; cell row e, between j-1 and j
        std::vector<MatX> G_;                                   // response of phi (panels, then cells of the wake) to the jumps
        typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matrix_rows;
        std::vector<matrix_rows> C_, H_;                        // to the sources; H_: G_ by rows
        static constexpr int ROWS = 64;                         // of phi at a time on a thread
        std::vector<char> need_;                                // of these pieces: wanted before the end of a step

        MatX phi1_, phi2_;                                      // the potential of the sources one and two steps ago
        MatX q_, hb_;                                           // cells x sectors: sources, thickness
        MatX from_, end_, open_, flow_;                         // two per strip (s, s + strips) x sectors: first cell (-1: none), end in
                                                                // cells, open; strips x sectors: flow out of it
        std::vector<Vec3> v_;
        double dt_ = 0.0, res_ = 0.0;
        int steps_ = 0;
        bool ok_ = true;
    };
}

#endif
