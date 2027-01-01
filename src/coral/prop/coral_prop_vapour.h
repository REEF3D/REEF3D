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
// coral_prop_bem.h in time. Per strip up to two cavities (a sheet divides where it becomes thin in the middle), on the back or on the face, not
// on both at a time: on the side with the lower pressure. Each goes from a cell to an end between the edges of a cell (cells: the panels of one
// side from the leading edge on; the last two before the trailing edge stay without). Unknown: the sources q on the cells, the ends and the jumps
// of phi in the wake, of all strips and blades together by Newton's method, until none of the three changes (the jumps as well when there is no
// cavity: pressures that are equal at the trailing edge are not linear in them). The matrix is built and solved with the threads of the library, the same to the last digit for any number.
//   on a cavity    p = pv at the edges of the cells, as the speed along the strip that belongs to it (forwards: the square of it alone
//                  also has a solution with the flow reversed). With dphi/dt and the flow across the strips; dphi/dt of the sources with
//                  two levels in time (with three, the end of a cavity gives suction a step later).
//                  surface (default): p = pv on the surface of the cavity, not on the blade below it. The blade stays the surface of the
//                  solution; the speed on it is that on the surface times a factor g, from a series in the thickness over the length of the waves:
//                      ln g = ln cos(a) + h (k - a' cos 2a), a = atan h' the slope of the surface, k the curvature of the blade
//                  a' is the curvature of the surface: without it sheets on sections are 3 to 27 % too long, with p = pv on the blade 15 to 57 %.
//                  Kept below g = exp(0.6) by tanh, and back to 1 over the last fifth of a cavity, at least three cells, where it closes in one
//                  cell and has no slope. Not in it: dphi/dt is that on the blade, slopes and curvature along the strips only.
//                  Measured: src/coral/prop/README.md
//   thickness h    dh/dt + div(h V) = q, V the velocity on the cavity, through the edges of the cells, also to the next strips where
//                  there is a cavity, too; implicit, first order in time. The sum of q dS is dV/dt to the tolerance of the solution
//   its end        h = 0. In the last cell a part s is cavity: 0.3 s (p = pv) + (1 - s)(q - q0) = 0, q0 = -h_old/dt closes what was
//                  there before; so the length is no number of cells. Near the trailing edge pressures that are equal there have no
//                  solution: from 0.6 of the cells on the condition for the jump goes over to Morino's, also in the step in which the cavity
//                  leaves (the blow of its collapse has no solution on the strip beside it)
//   open           where no end has h = 0 the cavity goes to the last cell and what it holds leaves with the flow (open()). It is not
//                  followed into the wake
//   its begin      where p falls below pv; moves so that h >= 0 behind it and p >= pv ahead of it. Smaller cavities than a cell: none.
//                  Not where it would leave the blade steeper than 45 degrees (q above the speed): in a small cell at the nose there is
//                  a second solution, a jet, whose momentum rho q^2 is a false thrust (KT 0.29 from 0.16). It begins a cell later then
//                  With start (smooth blades, propeller::hold_vapour): not before the layer on the blade is turbulent or has separated. A cavity
//                  does not hold on to a laminar layer that follows the wall: J.P. Franc and J.M. Michel, J. Fluid Mech. 154, 1985; G. Kuiper,
//                  Cavitation inception on ship propeller models, Delft, 1981
//   the steps      of Newton's method: a step after which the next one, with the same matrix, would not be smaller is halved (P. Deuflhard,
//                  Newton Methods for Nonlinear Problems, Springer, 2004). Without a solution after 50 the step begins again with p = pv on the
//                  blade and goes from there to the surface in four parts. The last part with a solution is the
//                  result, converged() is false then and residual() small; with none at all residual() is large and prop_load stops
// Not in it: the cavity of the tip vortex (tip: strips without a cavity), clouds that separate, bubbles, foam at the root, the effect of viscosity.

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
        // after set_body and set_wake (unsteady). face: also on the face, as more strips behind those of the back
        explicit prop_vapour(const prop_bem&, bool face=false);

        // pv/rho at the cells x sectors, with the same zero as prop_bem::pressure: set before every step
        MatX limit;

        int cells() const {return ne_*ns_;}                     // of a sector: cell = row*strips() + strip
        int strips() const {return ns_;}                        // 0 .. those of the blade - 1: the back; with 'face' as many more: the face
        int rows() const {return ne_;}                          // along the chord, from the leading edge
        int panel(int cell) const {return row(cell/ns_, cell%ns_);}
        int cell(int panel) const                               // -1: none
        {
            const int i = panel/nb_, j = panel%nb_, e = i >= nc_ ? i - nc_ : nc_ - 1 - i;
            return panel >= 2*nc_*nb_ || e >= ne_ || (i < nc_ && ns_ == nb_) ? -1 : e*ns_ + (i < nc_ ? nb_ : 0) + j;
        }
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
        bool on(int strip, int sector) const {return from_(strip - std::max(0, strip%nb_ - (nb_ - 1 - tip)), sector) >= 0.0;}
        prop_volume lump(int sector, int strip) const;          // the cavity over a strip at its centre, in the axes of the sector
        const Vec3 &velocity(int cell, int sector) const {return v_[(size_t)sector*cells() + cell];}
        int newton_steps() const {return steps_;}
        double residual() const {return res_;}
        bool converged() const {return ok_;}
        double tol = 1.0e-7;
        int limit_steps = 200;
        int tip = 0;                                            // the last strips never have a cavity
        bool surface = true;                                    // p = pv on the surface of the cavity; false: on the blade below it
        bool none = false;                                      // no new cavities in the next step
        // strips x sectors: the first cell a cavity may begin with, set before a step (0: anywhere). For blades with a laminar layer: a
        // cavity needs a layer that is turbulent or has separated
        MatX start;

        void save(state_out&) const;                            // the state of a run
        bool load(state_in&);

    private:
        friend class prop_bem;
        // old: dphi/dt = cdt phi - old, changed to hold with the share of the sources
        void answer(const std::vector<MatX> &G);                  // of the blades and their wake in its present shape
        void solve(prop_bem&, const std::vector<std::vector<Vec3>> &Vin, const MatX &base0, double cdt, MatX &old);
        int part(int cell, int sector) const;                   // the cavity with this cell, -1: none
        int row(int e, int j) const {return j < nb_ ? (nc_ + e)*nb_ + j : (nc_ - 1 - e)*nb_ + j - nb_;}    // the panel; e = -1: across the
                                                                // leading edge

        int N_ = 0, Z_ = 1, nc_ = 0, ne_ = 0, nb_ = 0, ns_ = 0; // nb: strips of the blade, ns: of the cavities
        // length: across the strip; way: along the strip from the leading edge; bend: of the blade at the edge ahead of it, 1/m, > 0 as at the
        // leading edge
        struct geometry {Vec3 ta, tb, ga, gb, n; double b[3], ds, length, way, bend; int kb[3];};
        std::vector<geometry> g_;                               // rows -1 .. ne-1
        const geometry &at(int e, int j) const {return g_[(size_t)(e + 1)*ns_ + j];}
        std::vector<Vec3> x_;
        std::vector<double> S_;
        std::vector<Vec3> mi_, mj_;                             // edges times normals: node e of strip j; cell row e, between j-1 and j
        std::vector<MatX> G_;                                   // response of phi (panels, then cells of the wake) to the jumps
        typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matrix_rows;
        std::vector<matrix_rows> C_, H_;                        // to the sources; H_: G_ by rows
        void by_phi(matrix_rows &J, const std::vector<std::vector<int>> &on, const std::vector<int> &o1, const std::vector<MatX> &w) const;
        static constexpr int ROWS = 64;                         // of phi at a time on a thread
        std::vector<char> need_;                                // of these pieces: wanted before the end of a step

        MatX phi1_, phi2_;                                      // the potential of the sources one and two steps ago
        MatX q_, hb_;                                           // cells x sectors: sources, thickness
        MatX from_, end_, open_, flow_;                         // two per strip (s, s + strips) x sectors: first cell (-1: none), end in
                                                                // cells, open; strips x sectors: flow out of it
        MatX nose_;                                             // strips x sectors: a cavity may not begin before this cell, there it was a jet
        std::vector<Vec3> v_;
        double dt_ = 0.0, res_ = 0.0;
        int steps_ = 0;
        bool ok_ = true;
    };
}

#endif
