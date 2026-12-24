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
// REEF3D::CORAL: extremes of a load history.
//
// peaks          the largest value between two upcrossings of the mean (the global maxima of a wave-driven load)
// gumbel         the Gumbel distribution F(x) = exp(-exp(-(x - u)/b)) of maxima (one per seed, or per block of a long
//                series), fitted by probability-weighted moments (Landwehr et al. 1979), which few samples suffice for
//   quantile(p)  the value not exceeded with probability p; of n blocks: quantile(p^(1/n)); the most probable largest of n
//                blocks is u + b ln n
// block_maxima   the maxima of n equal blocks of a series

#ifndef CORAL_EXTREMES_H_
#define CORAL_EXTREMES_H_

#include<vector>

namespace coral
{
    std::vector<double> peaks(const std::vector<double> &x);
    std::vector<double> block_maxima(const std::vector<double> &x, int n);

    struct gumbel
    {
        double u = 0.0, b = 0.0;
        static gumbel fit(std::vector<double> maxima);
        double quantile(double p) const;
        double most_probable(double n) const;
        double mean() const {return u + 0.5772156649015329*b;}
    };
}

#endif
