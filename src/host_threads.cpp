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


#include"host_threads.h"
#include<algorithm>
#include<atomic>
#include<condition_variable>
#include<cstdlib>
#include<memory>
#include<mutex>
#include<thread>
#include<vector>
#ifdef __linux__
#include<sched.h>
#endif

namespace
{
inline void ht_relax()
{
#if defined(__aarch64__) || defined(__arm64__)
    __asm__ __volatile__("yield");
#elif defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#endif
}

// the threads wait between the calls: spinning at first, then asleep (as the pool of reefamr_si.cpp)
struct ht_pool
{
    std::vector<std::thread> th;
    std::mutex m;
    std::condition_variable go;
    std::atomic<long> gen{0};
    std::atomic<int> busy{0}, next{0};
    std::atomic<bool> stop{false};
    int n = 0, np = 0;
    const std::function<void(int,int)> *f = nullptr;

    explicit ht_pool(int nt)
    {
        for(int q=0; q<nt; ++q)
        th.emplace_back([this](){ work(); });
    }

    ~ht_pool()
    {
        stop.store(true);
        {
        std::lock_guard<std::mutex> l(m);
        }
        go.notify_all();
        for(std::thread &t : th)
        t.join();
    }

    void take()
    {
        for(int q=next.fetch_add(1); q<np; q=next.fetch_add(1))
        (*f)(int(long(n)*q/np),int(long(n)*(q+1)/np));
    }

    void work()
    {
        long seen = 0;
        for(;;)
        {
            int spins = 0;
            while(gen.load(std::memory_order_acquire)==seen && !stop.load())
            {
                if(++spins<20000)
                {
                ht_relax();
                continue;
                }

                std::unique_lock<std::mutex> l(m);
                go.wait(l,[&](){ return stop.load() || gen.load()!=seen; });
            }

            if(stop.load())
            return;

            seen = gen.load(std::memory_order_acquire);
            take();
            busy.fetch_sub(1,std::memory_order_acq_rel);
        }
    }

    void run(int nn, const std::function<void(int,int)> &ff)
    {
        f = &ff;
        n = nn;
        np = std::min(nn,4*(int(th.size())+1));
        next.store(0);
        busy.store(int(th.size()));
        gen.fetch_add(1,std::memory_order_acq_rel);
        {
        std::lock_guard<std::mutex> l(m);
        }
        go.notify_all();

        take();

        while(busy.load(std::memory_order_acquire)>0)
        ht_relax();
    }
};

std::unique_ptr<ht_pool> ht;
}

int host_threads()
{
    static const int nt = []()
    {
        const char *e = getenv("REEF3D_HOST_THREADS");
        if(e!=nullptr)
        return std::max(atoi(e),1);

        int n = std::max(int(std::thread::hardware_concurrency()),1);
#ifdef __linux__
        cpu_set_t cs;
        CPU_ZERO(&cs);
        if(sched_getaffinity(0,sizeof(cs),&cs)==0)
        n = std::max(CPU_COUNT(&cs),1);
#endif
        return std::min(n,8);
    }();

    return nt;
}

void host_par(int n, const std::function<void(int,int)> &f)
{
    if(n<=0)
    return;

    if(host_threads()<2 || n<32)
    {
    f(0,n);
    return;
    }

    if(ht==nullptr)
    ht.reset(new ht_pool(host_threads()-1));

    ht->run(n,f);
}
