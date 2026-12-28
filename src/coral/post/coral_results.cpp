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
// REEF3D::CORAL: reading time series, see coral_results.h.

#include"coral/post/coral_results.h"
#include"coral/io/coral_output.h"
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{

result_series result_series::read(const std::string &file)
{
    std::ifstream in(file);
    if(!in) throw std::runtime_error(file + " not found");
    result_series r;
    std::string line;
    while(std::getline(in, line))
    {
        if(line.empty()) continue;
        std::istringstream s(line);
        if(line[0] == '#')
        {
            s.get();
            std::vector<std::string> w;
            for(std::string q; s>>q; ) w.push_back(q);
            if(!w.empty() && w[0] == "t") {r.names = w; r.col.assign(w.size(), {});}
            continue;
        }
        if(r.names.empty()) throw std::runtime_error(file + ": no line with the names of the columns");
        std::vector<double> v;
        for(double q; s>>q; ) v.push_back(q);
        if(v.size() != r.names.size()) continue;        // a line cut off at the end of a stopped run
        for(size_t i=0; i<v.size(); ++i) r.col[i].push_back(v[i]);
    }
    if(r.names.empty()) throw std::runtime_error(file + ": no time series");
    return r;
}

int result_series::find(const std::string &n) const
{
    for(size_t i=0; i<names.size(); ++i) if(names[i] == n) return (int)i;
    return -1;
}

std::vector<int> result_series::match(const std::string &pattern) const
{
    std::vector<int> k;
    for(size_t i=1; i<names.size(); ++i) if(names[i] == pattern || column_selected(names[i], {pattern})) k.push_back((int)i);
    return k;
}

std::vector<double> result_series::from(int k, double t0) const
{
    std::vector<double> v;
    for(size_t i=0; i<col[0].size(); ++i) if(col[0][i] >= t0) v.push_back(col[k][i]);
    return v;
}

}
