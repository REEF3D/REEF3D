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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef HOST_THREADS_H_
#define HOST_THREADS_H_

#include<functional>

// Work of the host next to a device (N 60, one rank) in the threads of the machine: host_par(n,f) calls f(i0,i1) for
// parts of 0 .. n-1 and returns when all are done. The parts must write disjoint data and use no static index (i, j, k of
// increment: local ones of the same name); the result is then the same for any number of threads.
// Threads: REEF3D_HOST_THREADS, else the cores of the machine up to 8 (Linux: those the process may run on).

int host_threads();
void host_par(int n, const std::function<void(int,int)> &f);

#endif
