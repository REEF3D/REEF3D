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
Author: Hans Bihs
--------------------------------------------------------------------*/


#include"host_threads.h"
#include<algorithm>
#include<atomic>
#include<condition_variable>
#include<cstring>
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

// one call of host_par: the parts are taken one after the other by whoever is there
struct ht_job
{
    const std::function<void(int,int)> *f = nullptr;
    int n = 0, np = 0;
    std::atomic<int> next{0}, done{0};

    void take()
    {
        for(int q=next.fetch_add(1); q<np; q=next.fetch_add(1))
        {
        (*f)(int(long(n)*q/np),int(long(n)*(q+1)/np));
        done.fetch_add(1,std::memory_order_acq_rel);
        }
    }
};

// the threads wait between the calls: spinning at first, then asleep (as the pool of reefamr_si.cpp). The caller
// waits for the parts, not for the threads: one that comes late (a machine with other work, more threads than cores)
// finds no part left and holds up nobody; the job stays alive until it has let go of it
struct ht_pool
{
    std::vector<std::thread> th;
    std::mutex m;
    std::condition_variable go;
    std::atomic<long> gen{0};
    std::atomic<bool> stop{false};
    std::shared_ptr<ht_job> job;    // of the last call, behind m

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

            std::shared_ptr<ht_job> j;
            {
            std::lock_guard<std::mutex> l(m);
            seen = gen.load(std::memory_order_acquire);
            j = job;
            }

            if(j!=nullptr)
            j->take();
        }
    }

    void run(int nn, const std::function<void(int,int)> &ff)
    {
        std::shared_ptr<ht_job> j = std::make_shared<ht_job>();
        j->f = &ff;
        j->n = nn;
        j->np = std::min(nn,4*(int(th.size())+1));

        {
        std::lock_guard<std::mutex> l(m);
        job = j;
        gen.fetch_add(1,std::memory_order_acq_rel);
        }
        go.notify_all();

        j->take();

        // the parts still at work in other threads
        for(int spins=0; j->done.load(std::memory_order_acquire)<j->np;)
        {
            if(++spins<20000)
            ht_relax();
            else
            std::this_thread::yield();
        }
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

namespace
{
bool ht_use = false;
}

void host_par_use(bool on)
{
    ht_use = on && host_threads()>1;
}

bool host_par_on()
{
    return ht_use;
}

bool host_same(const void *a, const void *b, size_t nbyte)
{
    const char *x = static_cast<const char*>(a);
    const char *y = static_cast<const char*>(b);
    std::atomic<bool> same{true};

    host_range(long(nbyte/8),[&](long q0, long q1)
    {
        if(same.load(std::memory_order_relaxed) && memcmp(x+8*q0,y+8*q0,size_t(8*(q1-q0)))!=0)
        same.store(false,std::memory_order_relaxed);
    });

    const size_t r = 8*(nbyte/8);

    return same.load() && memcmp(x+r,y+r,nbyte-r)==0;
}
