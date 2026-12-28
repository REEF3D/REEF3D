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

// REEF3D::CORAL: a few threads for the work of one time step (the nets of a farm, the elimination of its matrix). The
// standalone CORAL and its FMU set their number (keyword 'threads'); inside REEF3D it stays 1, as every rank runs on its own
// core. The work is cut into the same pieces for any number of threads: so are the results.

#ifndef CORAL_PARALLEL_H_
#define CORAL_PARALLEL_H_

#include<functional>

namespace coral
{
    void set_threads(int n);
    int threads();
    // f(0) .. f(n-1), on the threads when there are several; returns when all are done. Not to be nested; f must not throw
    void parallel_for(int n, const std::function<void(int)> &f);
}

#endif
