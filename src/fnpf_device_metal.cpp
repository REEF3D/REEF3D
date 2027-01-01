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

//  FNPF device for the Apple Silicon GPU (N 60 1), in plain C++.
//
//  Compiled into every build; active on macOS (fnpf_device.h: REEF3D_FNPF_METAL, off with -DREEF3D_NO_METAL),
//  elsewhere this file is empty.  The way of nhflow_device_metal.cpp: the Objective-C runtime and the Metal framework
//  are opened with dlopen() when N 60 1 asks for the GPU, Metal is driven through objc_msgSend, and the kernels are
//  the text of fnpf_device_kernels.h plus the entry points made here from the list of the kernels, compiled at run
//  time.
//
//  - The three blocks (numbers, bytes, integers) are MTLBuffers in shared storage: the host reads and writes them
//    without a copy between sync() and the next launch.
//  - Every kernel has the same entry: the parameters (setBytes), the three blocks, the index of the work item; the
//    arrays of a launch are offsets in the parameters.  Launches are queued into one compute encoder of serial
//    dispatch type; flush() commits it without waiting, sync() waits.
//  - sync() polls the status of the last command buffer before it waits (REEF3D_FNPF_DEVICE_SPIN=0: it sleeps in
//    waitUntilCompleted at once): an idle host woke late (SFLOW, patch 0034).
//  - Fast math is off (REEF3D_FNPF_DEVICE_FASTMATH=1: on, for timing only).
//  - REEF3D_FNPF_DEVICE_PROFILE=1: every launch is committed and timed on its own, the GPU time per kernel in the
//    summary (slow, for analysis only).

#include "fnpf_device.h"

#if REEF3D_FNPF_METAL

#include "gpu_filler.h"
#include "fnpf_device_kernels.h"

#include <dlfcn.h>
#include <unistd.h>
#include <sys/mman.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <chrono>

namespace
{
    //  the names fnpf_device_kernels.h leaves to the MSL side
    const char *fnk_metal_prelude = R"MSL(
#define FNK_INL inline
#define FNK_TW 40
typedef float sfr;
typedef uchar fnk_u8;
inline float fnk_fma(float a, float b, float c){return fma(a,b,c);}
inline float fnk_exp(float a){return exp(a);}
inline float fnk_log(float a){return log(a);}
inline float fnk_sqrt(float a){return sqrt(a);}
)MSL";

    //  the entry of a kernel: the work item g of the launch
    std::string fnk_metal_entry(const char *name)
    {
        std::string s = "kernel void k_";
        s += name;
        s += "(constant fnk_par &P [[buffer(0)]], device float *F [[buffer(1)]], device uchar *B [[buffer(2)]],\n"
             "      device int *I [[buffer(3)]], uint g [[thread_position_in_grid]])\n{\n    fnk_";
        s += name;
        s += "(P,int(g),F,B,I);\n}\n";
        return s;
    }

    const char *fnk_kernel_names[FNK_N] = {
#define FNK_NAME(name,kind) #name,
FNK_KERNELS(FNK_NAME)
#undef FNK_NAME
    };

    //  ------------------------------------------- Objective-C runtime, by hand
    typedef void* obj;                 // id
    typedef void* sel;                 // SEL
    typedef unsigned long nsuint;      // NSUInteger
    struct mtl_size {nsuint w, h, d;}; // MTLSize

    const nsuint MTL_STORAGE_SHARED=0;     // MTLResourceStorageModeShared
    const long   MTL_CB_STATUS_COMPLETED=4;// MTLCommandBufferStatusCompleted
    const long   MTL_CB_STATUS_ERROR=5;    // MTLCommandBufferStatusError

    struct objc_rt
    {
        bool ok=false;
        std::string err;
        obj (*get_class)(const char*)=nullptr;
        sel (*sel_reg)(const char*)=nullptr;
        void (*msg_send)()=nullptr;
        void* (*pool_push)()=nullptr;
        void (*pool_pop)(void*)=nullptr;
        obj (*create_device)()=nullptr;
    };

    objc_rt& rt()
    {
        static objc_rt r;
        static bool init=false;
        if(init) return r;
        init=true;

        void *ho=dlopen("/usr/lib/libobjc.A.dylib",RTLD_NOW|RTLD_GLOBAL);
        void *hf=dlopen("/System/Library/Frameworks/Foundation.framework/Foundation",RTLD_NOW|RTLD_GLOBAL);
        void *hm=dlopen("/System/Library/Frameworks/Metal.framework/Metal",RTLD_NOW|RTLD_GLOBAL);
        if(!ho || !hf || !hm)
        {
            r.err=std::string("cannot load ")+(!ho? "libobjc" : (!hf? "Foundation" : "Metal"))+": "+(dlerror()? dlerror() : "");
            return r;
        }
        r.get_class=(obj(*)(const char*))dlsym(ho,"objc_getClass");
        r.sel_reg=(sel(*)(const char*))dlsym(ho,"sel_registerName");
        r.msg_send=(void(*)())dlsym(ho,"objc_msgSend");
        r.pool_push=(void*(*)())dlsym(ho,"objc_autoreleasePoolPush");
        r.pool_pop=(void(*)(void*))dlsym(ho,"objc_autoreleasePoolPop");
        r.create_device=(obj(*)())dlsym(hm,"MTLCreateSystemDefaultDevice");
        r.ok=(r.get_class && r.sel_reg && r.msg_send && r.pool_push && r.pool_pop && r.create_device);
        if(!r.ok) r.err="Objective-C runtime or Metal entry points not found";
        return r;
    }

    //  [o name:args...] - objc_msgSend called through a pointer of the exact type of the method, as the arm64 calling
    //  convention requires
    template<class R,class... A>
    R msg(obj o,sel s,A... a)
    {
        typedef R (*fn)(obj,sel,A...);
        return ((fn)rt().msg_send)(o,s,a...);
    }

    #define FNK_SEL(name) ([]{ static sel s_=rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,FNK_SEL("release"));}
    obj  retain(obj o){return o? msg<obj>(o,FNK_SEL("retain")) : o;}

    obj nsstring(const char *s)
    {
        return msg<obj>(rt().get_class("NSString"),FNK_SEL("stringWithUTF8String:"),s);
    }

    std::string cstr(obj nsstr)
    {
        if(!nsstr) return std::string();
        const char *c=msg<const char*>(nsstr,FNK_SEL("UTF8String"));
        return c? std::string(c) : std::string();
    }

    std::string describe(obj nserror)
    {
        return nserror? cstr(msg<obj>(nserror,FNK_SEL("localizedDescription"))) : std::string("unknown error");
    }

    struct pool
    {
        void *p;
        pool() : p(rt().pool_push()) {}
        ~pool(){rt().pool_pop(p);}
    };

    //  ------------------------------------------------------------ backend
    class fnpf_device_metal final : public fnpf_device_backend
    {
    public:

        //  ok() false with error() if there is no GPU or the kernels do not compile
        fnpf_device_metal()
        {
            objc_rt &r=rt();
            if(!r.ok)
            {
                err=r.err;
                return;
            }

            pool p;
            dev=r.create_device();
            if(!dev)
            {
                err="no Metal GPU found";
                return;
            }
            queue=msg<obj>(dev,FNK_SEL("newCommandQueue"));

            std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
            src+=fnk_metal_prelude;
            src+="\n";
            src+=fnk_kernel_source;
            src+="\n";

            for(int k=0;k<FNK_N;++k)
            src+=fnk_metal_entry(fnk_kernel_names[k]);

            obj opts=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),FNK_SEL("alloc")),FNK_SEL("init"));
            const char *fm=getenv("REEF3D_FNPF_DEVICE_FASTMATH");
            fast=(fm && fm[0]=='1');
            msg<void>(opts,FNK_SEL("setFastMathEnabled:"),(bool)fast);
            //  macOS 15: MTLMathModeSafe (0) as well, where the option exists (reefmg_device_metal.cpp). Without it
            //  the compiler reassociates the sums of the double-float arithmetic and the low parts of the state are
            //  lost (fnpf_device checks that at the start)
            if(!fast && msg<bool>(opts,FNK_SEL("respondsToSelector:"),FNK_SEL("setMathMode:")))
            msg<void>(opts,FNK_SEL("setMathMode:"),(long)0);
            obj e=nullptr;
            obj lib=msg<obj>(dev,FNK_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
            release(opts);
            if(!lib)
            {
                err="Metal kernel compilation failed: "+describe(e);
                return;
            }

            good=true;
            for(int k=0;k<FNK_N && good;++k)
            {
                const std::string fname=std::string("k_")+fnk_kernel_names[k];
                obj fn=msg<obj>(lib,FNK_SEL("newFunctionWithName:"),nsstring(fname.c_str()));
                if(!fn)
                {
                    err="Metal kernel "+fname+" not found";
                    good=false;
                    break;
                }
                obj pe=nullptr;
                ps[k]=msg<obj>(dev,FNK_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
                release(fn);
                if(!ps[k])
                {
                    err="Metal pipeline "+fname+": "+describe(pe);
                    good=false;
                }
            }
            release(lib);

            const char *sp=getenv("REEF3D_FNPF_DEVICE_SPIN");
            spin=!(sp && sp[0]=='0');

            const char *pr=getenv("REEF3D_FNPF_DEVICE_PROFILE");
            profile=(pr && pr[0]=='1');
        }

        ~fnpf_device_metal() override
        {
            std::string e;
            if(good) sync(e);
            release(bf);
            release(bb);
            if(bmap!=nullptr) munmap(bmap,bmaplen);
            release(bi);
        }

        bool ok() const {return good;}
        const std::string& error() const {return err;}

        std::string name() const override
        {
            pool p;
            return "Metal GPU "+cstr(msg<obj>(dev,FNK_SEL("name")))+(fast? " (fast math)" : "");
        }

        int bits() const override {return 32;}

        bool alloc(long nf,long nb,long ni,void *&F,unsigned char *&B,int *&I,std::string &e) override
        {
            sync(e);

            auto one=[&](long bytes,obj &buf)->void*
            {
                release(buf);
                buf=msg<obj>(dev,FNK_SEL("newBufferWithLength:options:"),(nsuint)(bytes>0?bytes:16),MTL_STORAGE_SHARED);
                if(!buf)
                return nullptr;
                void *c=msg<void*>(buf,FNK_SEL("contents"));
                std::memset(c,0,(size_t)(bytes>0?bytes:16));
                return c;
            };

            F=one(4*nf,bf);

            // the bytes in page-aligned memory of our own, wrapped without a copy: the REEFMG device of the solve of
            // the projection wraps its level 0, which lies in it, the same way (reefmg_device::build with ext0)
            {
            release(bb);
            if(bmap!=nullptr) munmap(bmap,bmaplen);
            bmap=nullptr;
            const long page=sysconf(_SC_PAGESIZE)>0? sysconf(_SC_PAGESIZE) : 16384;
            bmaplen=(size_t)(((nb>0?nb:16)+page-1)/page*page);
            void *m=mmap(nullptr,bmaplen,PROT_READ|PROT_WRITE,MAP_ANON|MAP_PRIVATE,-1,0);
            if(m!=MAP_FAILED)
            {
            bmap=m;
            bb=msg<obj>(dev,FNK_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),bmap,(nsuint)bmaplen,
                        MTL_STORAGE_SHARED,(void*)nullptr);
            }
            B=bb ? (unsigned char*)bmap : (unsigned char*)one(nb,bb);
            }

            I=(int*)one(4*ni,bi);

            if(!F || !B || !I)
            {
                e="Metal buffer allocation of "+std::to_string(4*nf+nb+4*ni)+" bytes failed";
                return false;
            }
            return true;
        }

        void launch(int kernel,const fnk_host_par &H) override
        {
            fnk32::fnk_par Q;
            fnk_par_from<fnk32::fnk_par,float>(Q,H);

            if(!enc)
            {
                pool p;
                cb=retain(msg<obj>(queue,FNK_SEL("commandBuffer")));
                enc=retain(msg<obj>(cb,FNK_SEL("computeCommandEncoder")));
                msg<void>(enc,FNK_SEL("setBuffer:offset:atIndex:"),bf,(nsuint)0,(nsuint)1);
                msg<void>(enc,FNK_SEL("setBuffer:offset:atIndex:"),bb,(nsuint)0,(nsuint)2);
                msg<void>(enc,FNK_SEL("setBuffer:offset:atIndex:"),bi,(nsuint)0,(nsuint)3);
            }
            msg<void>(enc,FNK_SEL("setComputePipelineState:"),ps[kernel]);
            msg<void>(enc,FNK_SEL("setBytes:length:atIndex:"),(const void*)&Q,(nsuint)sizeof(Q),(nsuint)0);

            const long n=fnk_items(kernel,H);
            nsuint w=msg<nsuint>(ps[kernel],FNK_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w=256;
            if((long)w>n) w=(nsuint)n;
            const mtl_size grid={(nsuint)n,1,1}, group={w,1,1};
            msg<void>(enc,FNK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);

            //  REEF3D_FNPF_DEVICE_PROFILE=1: this launch alone, timed on the GPU
            if(profile)
            {
                pool p;
                msg<void>(enc,FNK_SEL("endEncoding"));
                msg<void>(cb,FNK_SEL("commit"));
                msg<void>(cb,FNK_SEL("waitUntilCompleted"));
                const double t=msg<double>(cb,FNK_SEL("GPUEndTime"))-msg<double>(cb,FNK_SEL("GPUStartTime"));
                gpu+=t;
                prof[kernel]+=t;
                ++profn[kernel];
                if(msg<long>(cb,FNK_SEL("status"))==MTL_CB_STATUS_ERROR && !failed)
                {
                    fail="command buffer failed: "+describe(msg<obj>(cb,FNK_SEL("error")));
                    failed=true;
                }
                release(enc);
                release(cb);
                enc=nullptr;
                cb=nullptr;
            }
        }

        std::string profile_report(double steps) const override
        {
            if(!profile)
            return "";

            double tot=0.0;
            for(int k=0; k<FNK_N; ++k)
            tot+=prof[k];

            std::string r;
            char b[200];
            for(int k=0; k<FNK_N; ++k)
            if(profn[k]>0)
            {
                snprintf(b,sizeof(b),"    %-10s %8.2f launches per step %9.3f ms per step  %5.1f %%\n",fnk_kernel_names[k],
                         double(profn[k])/steps,1.0e3*prof[k]/steps,tot>0.0 ? 100.0*prof[k]/tot : 0.0);
                r+=b;
            }
            snprintf(b,sizeof(b),"    all        %9.3f ms per step\n",1.0e3*tot/steps);
            r+=b;
            return r;
        }

        //  the command buffer so far is committed without waiting; the next launch starts a new one (the queue runs
        //  them in order)
        void flush() override
        {
            if(enc)
            {
                pool p;
                msg<void>(enc,FNK_SEL("endEncoding"));
                msg<void>(cb,FNK_SEL("commit"));
                gpu_filler::launched(cb);
                release(enc);
                done.push_back(cb);
                enc=nullptr;
                cb=nullptr;
            }
        }

        bool sync(std::string &e) override
        {
            flush();

            if(!done.empty())
            {
                pool p;

                //  poll the last command buffer for up to 0.2 s before sleeping in waitUntilCompleted
                if(spin)
                {
                    const auto t0=std::chrono::steady_clock::now();
                    while(msg<long>(done.back(),FNK_SEL("status"))<MTL_CB_STATUS_COMPLETED)
                    if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>0.2)
                    break;
                }

                for(obj c : done)
                {
                    msg<void>(c,FNK_SEL("waitUntilCompleted"));
                    gpu+=msg<double>(c,FNK_SEL("GPUEndTime"))-msg<double>(c,FNK_SEL("GPUStartTime"));
                    if(msg<long>(c,FNK_SEL("status"))==MTL_CB_STATUS_ERROR && !failed)
                    {
                        fail="command buffer failed: "+describe(msg<obj>(c,FNK_SEL("error")));
                        failed=true;
                    }
                    release(c);
                }

                done.clear();
            }
            if(failed)
            {
                e=fail;
                return false;
            }
            return true;
        }

        double busy() const override {return gpu;}

    private:
        obj dev=nullptr, queue=nullptr, bf=nullptr, bb=nullptr, bi=nullptr, cb=nullptr, enc=nullptr;
        void *bmap=nullptr;          // the memory of bb (mmap)
        size_t bmaplen=0;
        std::vector<obj> done;      //  committed command buffers not waited for yet (flush)
        obj ps[FNK_N]={};
        bool good=false, fast=false, failed=false, spin=true, profile=false;
        double prof[FNK_N]={};
        long profn[FNK_N]={};
        std::string err, fail;
        double gpu=0.0;
    };

    #undef FNK_SEL
}

fnpf_device_backend* fnpf_device_metal_create(std::string &err)
{
    fnpf_device_metal *d=new fnpf_device_metal();
    if(!d->ok())
    {
        err=d->error();
        delete d;
        return nullptr;
    }
    return d;
}

#endif
