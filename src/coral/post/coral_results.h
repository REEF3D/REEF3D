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
// REEF3D::CORAL: a file of time series as CORAL writes it (coral_results.dat; "#" lines, the last one with the names of the
// columns, t first).

#ifndef CORAL_RESULTS_H_
#define CORAL_RESULTS_H_

#include<string>
#include<vector>

namespace coral
{
    struct result_series
    {
        std::vector<std::string> names;                 // t is names[0]
        std::vector<std::vector<double>> col;
        static result_series read(const std::string &file);
        int find(const std::string &name) const;        // -1: none
        // the columns that match a name with * and ?
        std::vector<int> match(const std::string &pattern) const;
        // column k from the time t0 on
        std::vector<double> from(int k, double t0) const;
    };
}

#endif
