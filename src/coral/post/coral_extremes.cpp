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
// REEF3D::CORAL: extremes, see coral_extremes.h.

#include"coral/post/coral_extremes.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

std::vector<double> peaks(const std::vector<double> &x)
{
    std::vector<double> p;
    if(x.size() < 3) return p;
    double m = 0.0;
    for(double v : x) m += v/(double)x.size();
    bool in = false;
    double top = 0.0;
    for(size_t i=1; i<x.size(); ++i)
    {
        if(x[i-1] <= m && x[i] > m)
        {
            if(in) p.push_back(top);
            in = true;
            top = x[i];
        }
        if(in) top = std::max(top, x[i]);
    }
    return p;
}

std::vector<double> block_maxima(const std::vector<double> &x, int n)
{
    if(n < 1 || (int)x.size() < n) throw std::runtime_error("block maxima: more blocks than samples");
    std::vector<double> m(n);
    for(int k=0; k<n; ++k)
        m[k] = *std::max_element(x.begin() + (long)x.size()*k/n, x.begin() + (long)x.size()*(k+1)/n);
    return m;
}

gumbel gumbel::fit(std::vector<double> x)
{
    if(x.empty()) throw std::runtime_error("Gumbel fit: no maxima");
    std::sort(x.begin(), x.end());
    const double n = (double)x.size();
    double b0 = 0.0, b1 = 0.0;
    for(size_t i=0; i<x.size(); ++i)
    {
        b0 += x[i]/n;
        if(n > 1.0) b1 += x[i]*(double)i/(n - 1.0)/n;
    }
    gumbel g;
    g.b = n > 1.0 ? std::max(0.0, (2.0*b1 - b0)/std::log(2.0)) : 0.0;
    g.u = b0 - 0.5772156649015329*g.b;
    return g;
}

double gumbel::quantile(double p) const {return u - b*std::log(-std::log(p));}
double gumbel::most_probable(double n) const {return u + b*std::log(n);}

}
