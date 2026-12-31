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

#include<algorithm>
#include<cstddef>
#include<functional>
#include<mutex>

// Work of the host next to a device (N 60, one rank) in the threads of the machine: host_par(n,f) calls f(i0,i1) for
// parts of 0 .. n-1 and returns when all are done. The parts must write disjoint data and use no static index (i, j, k of
// increment: local ones of the same name); the result is then the same for any number of threads.
// Threads: REEF3D_HOST_THREADS, else the cores of the machine up to 8 (Linux: those the process may run on).

int host_threads();
void host_par(int n, const std::function<void(int,int)> &f);

// The same for loops that also run without a device (REEF3D::CFD): in threads only after host_par_use(true), which the
// one-step schemes call with N 60 on one rank; else f(0,n) at once, the loop as it is. host_range: n entries of an array
// in parts of about grain entries; host_same: memcmp()==0.
void host_par_use(bool);
bool host_par_on();

// n slices with work entries in all: a small field stays on one core
template<class F> inline void host_par_if(int n, long work, F &&f)
{
    if(host_par_on() && work>=131072)
    host_par(n,f);
    else
    f(0,n);
}

template<class F> inline void host_range(long n, F &&f)
{
    const long grain = 4096;

    if(!host_par_on() || n<32*grain)
    {
    f(0L,n);
    return;
    }

    const int parts = int((n+grain-1)/grain);
    host_par(parts,[&](int q0, int q1){f(long(q0)*grain,std::min(n,long(q1)*grain));});
}

bool host_same(const void *a, const void *b, size_t nbyte);

// the largest of 0 and the s[m] with in[m] not 0
template<class T> inline double cfd_host_largest(const T *s, const unsigned char *in, long n)
{
    constexpr int L = 16;
    T v = T(0);
    std::mutex m0;

    host_range(n,[&](long a, long b)
    {
        T r[L];

        for(int l=0; l<L; ++l)
        r[l] = T(0);

        long m = a;

        for(; m+L<=b; m+=L)
        for(int l=0; l<L; ++l)
        {
        const T x = in[m+l] ? s[m+l] : T(0);
        r[l] = r[l]>x ? r[l] : x;
        }

        for(; m<b; ++m)
        {
        const T x = in[m] ? s[m] : T(0);
        r[0] = r[0]>x ? r[0] : x;
        }

        for(int l=1; l<L; ++l)
        r[0] = r[0]>r[l] ? r[0] : r[l];

        std::lock_guard<std::mutex> lock(m0);
        v = v>r[0] ? v : r[0];
    });

    return double(v);
}

#endif
