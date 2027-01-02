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
--------------------------------------------------------------------*/

//  Filler launches for the Apple Silicon GPU: short launches without a result in the gaps between the launches of a model.
//
//  About 20 s into a run macOS takes the GPU to its lowest clock if it stands idle for a good part of the time, because
//  the host works between the solves; the same launches then take up to twice the time (Metal GPU/FNPF_device/validation
//  46, 49). With the gaps filled the clock stays up, for about 3.5 W.
//
//  - enable(): the driver, in the one process that launches the work of the models (rank 0). Without it the rest does nothing.
//  - launched(cb): behind the commit of every command buffer. From the first one on a thread waits for the last command
//    buffer and then keeps two launches of about 0.15 ms of one threadgroup on their way, on a queue of its own, until the
//    model launches again. 2 s without a launch of the model: the thread sleeps until the next one.
//  - The thread neither reads nor writes memory of a model: no influence on the results.
//  - REEF3D_GPU_FILL=0 in the environment: off; 2: the launches and their GPU time at the end of the run.
//
//  Header only, as the unit tests compile the device files alone. Active where REEF3D_METAL is (reefmg_device.h).

#ifndef GPU_FILLER_H_
#define GPU_FILLER_H_

#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)

#include <dlfcn.h>
#include <unistd.h>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <thread>

class gpu_filler
{
public:
    static void enable() {me().on = (me().mode>0);}

    static void launched(void *cb)
    {
        gpu_filler &f = me();
        if(f.on)
        f.commit(cb);
    }

private:
    typedef void* obj;
    typedef void* sel;
    typedef unsigned long nsuint;
    struct mtl_size {nsuint w,h,d;};
    typedef std::chrono::steady_clock clk;

    bool on=false;
    int mode=1;
    void (*send)()=nullptr;
    sel (*reg)(const char*)=nullptr;
    obj (*cls)(const char*)=nullptr;
    void* (*push)()=nullptr;
    void (*pop)(void*)=nullptr;

    sel s_retain, s_release, s_status, s_wait, s_buffer, s_encoder, s_state, s_bytes, s_set, s_group, s_end, s_commit, s_t0, s_t1;

    std::mutex mx;
    std::condition_variable cv;
    obj last=nullptr;                   // the last command buffer of the model
    clk::time_point tlast;
    bool stop=false;
    std::thread th;
    obj queue=nullptr, ps=nullptr, buf=nullptr;
    long nl=0;
    double tg=0.0;

    static gpu_filler& me()
    {
        static gpu_filler f;
        return f;
    }

    gpu_filler()
    {
        const char *e = getenv("REEF3D_GPU_FILL");
        mode = (e!=nullptr) ? atoi(e) : 1;
    }

    ~gpu_filler()
    {
        {
            std::lock_guard<std::mutex> g(mx);
            stop = true;
        }
        cv.notify_all();
        if(th.joinable())
        th.join();
        if(mode==2 && nl>0)
        std::printf("GPU filler: %ld launches, %.1f s on the GPU\n",nl,tg);
    }

    gpu_filler(const gpu_filler&)=delete;

    template<class R,class... A> R msg(obj o,sel s,A... a) const
    {
        typedef R (*fn)(obj,sel,A...);
        return ((fn)send)(o,s,a...);
    }

    bool runtime()
    {
        void *h = dlopen("/usr/lib/libobjc.A.dylib",RTLD_NOW|RTLD_GLOBAL);
        if(h==nullptr)
        return false;
        send = (void(*)())dlsym(h,"objc_msgSend");
        reg  = (sel(*)(const char*))dlsym(h,"sel_registerName");
        cls  = (obj(*)(const char*))dlsym(h,"objc_getClass");
        push = (void*(*)())dlsym(h,"objc_autoreleasePoolPush");
        pop  = (void(*)(void*))dlsym(h,"objc_autoreleasePoolPop");
        if(!send || !reg || !cls || !push || !pop)
        return false;
        s_retain = reg("retain");
        s_release = reg("release");
        s_status = reg("status");
        s_wait = reg("waitUntilCompleted");
        s_buffer = reg("commandBuffer");
        s_encoder = reg("computeCommandEncoder");
        s_state = reg("setComputePipelineState:");
        s_bytes = reg("setBytes:length:atIndex:");
        s_set = reg("setBuffer:offset:atIndex:");
        s_group = reg("dispatchThreadgroups:threadsPerThreadgroup:");
        s_end = reg("endEncoding");
        s_commit = reg("commit");
        s_t0 = reg("GPUStartTime");
        s_t1 = reg("GPUEndTime");
        return true;
    }

    void release(obj o) const {if(o) msg<void>(o,s_release);}
    bool done(obj o) const {return msg<long>(o,s_status)>=4;}         // MTLCommandBufferStatusCompleted, 5 an error

    void commit(obj cb)
    {
        if(!th.joinable())
        {
            if(!runtime())
            {
                on = false;
                return;
            }
            last = msg<obj>(cb,s_retain);
            tlast = clk::now();
            th = std::thread([this]{loop();});
            return;
        }
        obj old = nullptr;
        {
            std::lock_guard<std::mutex> g(mx);
            old = last;
            last = msg<obj>(cb,s_retain);
            tlast = clk::now();
        }
        cv.notify_one();
        release(old);
    }

    //  the kernel: n rounds of one threadgroup, the write that keeps the compiler from dropping them never happens
    bool kernel(obj cb)
    {
        void *p = push();
        const char *src =
            "#include <metal_stdlib>\n"
            "using namespace metal;\n"
            "kernel void k_fill(constant int &n [[buffer(0)]], device float *b [[buffer(1)]], uint g [[thread_position_in_grid]])\n"
            "{\n"
            "    float x = 0.3f + 1.0e-6f*float(g);\n"
            "    for(int i=0; i<n; ++i) x = 3.7f*x*(1.0f-x);\n"
            "    if(x>2.0f) b[g] = x;\n"
            "}\n";
        obj dev = msg<obj>(cb,reg("device")), e = nullptr;
        obj str = msg<obj>(cls("NSString"),reg("stringWithUTF8String:"),src);
        obj lib = msg<obj>(dev,reg("newLibraryWithSource:options:error:"),str,(obj)nullptr,&e);
        if(lib)
        {
            obj fn = msg<obj>(lib,reg("newFunctionWithName:"),msg<obj>(cls("NSString"),reg("stringWithUTF8String:"),"k_fill"));
            if(fn)
            ps = msg<obj>(dev,reg("newComputePipelineStateWithFunction:error:"),fn,&e);
            release(fn);
            release(lib);
        }
        if(ps)
        {
            buf = msg<obj>(dev,reg("newBufferWithLength:options:"),(nsuint)256,(nsuint)0);
            queue = msg<obj>(dev,reg("newCommandQueue"));
        }
        pop(p);
        return queue!=nullptr && buf!=nullptr;
    }

    obj launch(int n) const
    {
        obj cb = msg<obj>(msg<obj>(queue,s_buffer),s_retain);
        obj e = msg<obj>(cb,s_encoder);
        msg<void>(e,s_state,ps);
        msg<void>(e,s_bytes,(const void*)&n,(nsuint)sizeof(n),(nsuint)0);
        msg<void>(e,s_set,buf,(nsuint)0,(nsuint)1);
        const mtl_size one={1,1,1}, group={32,1,1};
        msg<void>(e,s_group,one,group);
        msg<void>(e,s_end);
        msg<void>(cb,s_commit);
        return cb;
    }

    //  waits for the launches of the model; true: the GPU stands idle since a moment. The mutex is free meanwhile
    bool idle()
    {
        obj c = nullptr;
        {
            std::lock_guard<std::mutex> g(mx);
            c = msg<obj>(last,s_retain);
        }
        const bool was = done(c);
        if(!was)
        {
            msg<void>(c,s_wait);
            usleep(50);
        }
        release(c);
        return was;
    }

    void loop()
    {
        obj c0 = nullptr;
        {
            std::lock_guard<std::mutex> g(mx);
            c0 = msg<obj>(last,s_retain);
        }
        const bool ok = kernel(c0);
        release(c0);
        if(!ok)
        return;

        int n = 1000;
        obj q[2] = {nullptr,nullptr};

        while(true)
        {
            bool sleeps;
            {
                std::unique_lock<std::mutex> g(mx);
                if(stop)
                break;
                sleeps = (clk::now()-tlast>std::chrono::seconds(2));
                if(sleeps && !q[0] && !q[1])
                {
                    cv.wait(g,[this]{return stop || clk::now()-tlast<std::chrono::seconds(2);});
                    continue;
                }
            }

            void *p = push();
            const bool fill = !sleeps && idle();

            //  two launches on their way: no gap between them
            if(q[0])
            {
                msg<void>(q[0],s_wait);
                const double d = msg<double>(q[0],s_t1)-msg<double>(q[0],s_t0);
                ++nl;
                tg += d;
                double f = (d>0.0) ? 1.5e-4/d : 1.0;
                f = (f<0.7) ? 0.7 : ((f>1.5) ? 1.5 : f);
                n = int(n*f);
                n = (n<200) ? 200 : ((n>2000000) ? 2000000 : n);
                release(q[0]);
            }
            q[0] = q[1];
            q[1] = nullptr;
            if(fill)
            {
                q[1] = launch(n);
                if(!q[0])
                {
                    q[0] = q[1];
                    q[1] = launch(n);
                }
            }
            pop(p);
        }

        for(obj c : q)
        if(c)
        {
            msg<void>(c,s_wait);
            release(c);
        }
    }
};

#else

class gpu_filler
{
public:
    static void enable() {}
    static void launched(void*) {}
};

#endif

#endif
