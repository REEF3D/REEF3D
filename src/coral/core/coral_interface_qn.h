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
// REEF3D::CORAL: interface quasi-Newton (IQN-ILS, Degroote et al. 2009) for a partitioned fixed point x = H(x) whose
// residual is measured apart from x: here the pressures x of a sheet on the water, H(x) those CORAL returns, and the
// residual r the distance between the surface of the fluid and the sheet (a residual in the pressures would weigh the
// shortest waves of the mesh most).
//   V = [r_k - r_(k-1), ...],  W = [H(x_k) - H(x_(k-1)), ...],  c = argmin |V c + r_k|,  x_(k+1) = H(x_k) + W c
// The columns of the last steps are kept (reuse) and scaled with the time step (dH/dr ~ 1/h^2); columns that nearly
// depend on newer ones are dropped. Without columns x_(k+1) = H(x_k). When a pass ends more than three times as far away as the
// best one of the step, the columns are dropped and the next x is that of the best pass without them.

#ifndef CORAL_INTERFACE_QN_H_
#define CORAL_INTERFACE_QN_H_

#include"coral/core/coral_types.h"
#include<deque>
#include<vector>

namespace coral
{
    class interface_qn
    {
    public:
        explicit interface_qn(int reuse=4, int maxcol=40, double eps=0.05) : reuse_(reuse), maxcol_(maxcol), eps_(eps) {}

        void begin(double h);                               // a new step of size h
        VecX next(const VecX &Hx, const VecX &r);           // the next x from H(x) and the residual of x
        void end();                                         // the step is accepted: keep its columns
        void clear() {old_.clear();}
        // the columns kept (restart from a checkpoint)
        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);
        int columns() const {return used_;}

    private:
        struct step {double h; std::vector<VecX> V, W;};
        std::deque<step> old_;
        step now_;
        VecX H0_, r0_, Hbest_;
        double rbest_ = 0.0;                                // the least residual of the step and its H
        bool first_ = true;
        int reuse_, maxcol_, used_ = 0;
        double eps_;
    };
}

#endif
