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
#include"coral/core/coral_interface_qn.h"
#include"coral/core/coral_state.h"
#include<algorithm>

namespace coral
{

void interface_qn::begin(double h)
{
    now_ = step();
    now_.h = h;
    first_ = true;
}

VecX interface_qn::next(const VecX &Hx, const VecX &r)
{
    // a pass that went much further away than the best one of the step: the columns do not describe the fluid here (an event
    // in it since they were made). On from the best pass, without them
    const double rn = r.norm();
    if(first_ || rn < rbest_)
    {
        rbest_ = rn;
        Hbest_ = Hx;
    }
    else if(rn > 3.0*rbest_)
    {
        old_.clear();
        now_.V.clear();
        now_.W.clear();
        used_ = 0;
        first_ = true;
        return Hbest_;
    }
    if(!first_)
    {
        now_.V.push_back(r - r0_);
        now_.W.push_back(Hx - H0_);
    }
    first_ = false;
    H0_ = Hx;
    r0_ = r;
    // columns from the newest to the oldest, orthogonalised twice (modified Gram-Schmidt)
    std::vector<VecX> Q, W;
    std::vector<VecX> R;                // R[j]: the coefficients of column j
    const int cmax = std::min<int>(maxcol_, (int)r.size());
    auto add = [&](const step &s)
    {
        const double f = s.h*s.h/(now_.h*now_.h);
        for(int k=(int)s.V.size()-1; k>=0 && (int)Q.size()<cmax; --k)
        {
            VecX v = s.V[k];
            const double n0 = v.norm();
            if(!(n0 > 0.0))
                continue;
            VecX c = VecX::Zero(Q.size() + 1);
            for(int pass=0; pass<2; ++pass)
                for(size_t j=0; j<Q.size(); ++j)
                {
                    const double a = Q[j].dot(v);
                    c(j) += a;
                    v -= a*Q[j];
                }
            const double n = v.norm();
            if(n < eps_*n0)
                continue;
            c(Q.size()) = n;
            Q.push_back(v/n);
            R.push_back(c);
            W.push_back(f*s.W[k]);
        }
    };
    add(now_);
    for(const step &s : old_)
        add(s);
    used_ = (int)Q.size();
    VecX x = Hx;
    if(used_)
    {
        VecX b(used_);
        for(int j=0; j<used_; ++j)
            b(j) = -Q[j].dot(r);
        for(int j=used_-1; j>=0; --j)
        {
            double s = b(j);
            for(int k=j+1; k<used_; ++k)
                s -= R[k](j)*b(k);
            b(j) = s/R[j](j);
        }
        for(int j=0; j<used_; ++j)
            x += b(j)*W[j];
    }
    return x;
}

void interface_qn::end()
{
    if(!now_.V.empty())
        old_.push_front(now_);
    while((int)old_.size() > reuse_)
        old_.pop_back();
    now_ = step();
    first_ = true;
}

void interface_qn::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.list(old_, [&](const step &s)
    {
        o.d(s.h);
        o.list(s.V, [&](const VecX &x){o.m(x);});
        o.list(s.W, [&](const VecX &x){o.m(x);});
    });
}

bool interface_qn::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.list(old_, [&](step &s)
    {
        in.d(s.h);
        in.list(s.V, [&](VecX &x){in.m(x);});
        in.list(s.W, [&](VecX &x){in.m(x);});
    });
    k = in.k;
    return in.ok;
}

}
