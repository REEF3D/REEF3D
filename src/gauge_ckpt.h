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

#ifndef GAUGE_CKPT_H_
#define GAUGE_CKPT_H_

#include"ghostcell.h"
#include<initializer_list>
#include<vector>

// Checkpoints (P 48, I 45): what a gauge keeps from the last step (velocities of its column, water level) for the accelerations
// of the next one, in the state of the printer. One rank has the column (here), all ranks call gauge_ckpt_put. Without it the first
// row after a restart had the acceleration of a start from rest: a force of -17 kN where the run had -3.8 kN.

struct gauge_ckpt_part {double *a; int n;};

inline void gauge_ckpt_put(std::vector<double> &v, ghostcell *pgc, bool here, std::initializer_list<gauge_ckpt_part> parts)
{
    std::vector<double> s;
    
    for(const auto &q : parts)
    for(int k=0; k<q.n; ++k)
    s.push_back(here ? q.a[k] : 0.0);
    
    pgc->globalsum(s.data(),(int)s.size());
    
    v.push_back(double(s.size()));
    v.insert(v.end(),s.begin(),s.end());
}

// k: the place in v. Another number of values (layers), or a checkpoint without them: false, the gauge starts from rest
inline bool gauge_ckpt_get(const std::vector<double> &v, size_t &k, bool here, std::initializer_list<gauge_ckpt_part> parts)
{
    size_t n=0;
    
    for(const auto &q : parts)
    n += q.n;
    
    if(k>=v.size() || v[k]!=double(n) || k+1+n>v.size())
    return false;
    
    ++k;
    
    for(const auto &q : parts)
    for(int m=0; m<q.n; ++m, ++k)
    if(here)
    q.a[m] = v[k];

    return true;
}

#endif
