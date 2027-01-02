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
Architect: Hans Bihs
--------------------------------------------------------------------*/
// REEF3D::CORAL: checkpoints of the standalone program (checkpoint, restart): the state of the model, of the integrator and of what the
// run writes (statistics, cable fatigue, number of the next VTP) in one binary file, doubles of this machine. The names of the loads and the numbers of
// bodies and coordinates are in it: a restart needs the same model; times, steps, output, waves and the constants of the
// loads may be others.

#ifndef CORAL_CHECKPOINT_H_
#define CORAL_CHECKPOINT_H_

#include<string>
#include<vector>

namespace coral
{
    class model;
    class timeint;

    // extra: what the program adds; written beside the old file first, so that there is always a whole one
    void write_checkpoint(const std::string &file, const model&, const timeint&, double t, const std::vector<double> &extra);
    // into a model that has just been read and an integrator that has been initialized (model::restarting); returns the time
    double read_checkpoint(const std::string &file, model&, timeint&, std::vector<double> &extra);
    // the time alone
    double checkpoint_time(const std::string &file);
    // a file of results as it was at time t: lines after it taken off; false: there is no such file (or other columns)
    bool cut_results(const std::string &file, double t, size_t columns);
}

#endif
