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

//  The level set device for the Apple Silicon GPU (F 49 1), in plain C++, as
//  reefmg_device_metal.cpp.
//
//  Compiled into every build; active on macOS (off with -DREEF3D_NO_METAL),
//  elsewhere this file is empty.  The Objective-C runtime and the Metal
//  framework are opened with dlopen() when F 49 1 asks for the GPU, and Metal
//  is driven through objc_msgSend.  The kernels are the text of
//  levelset_device_kernels.h plus the entry point below, compiled at run time
//  (newLibraryWithSource), once per process.
//
//  All arrays are one MTLBuffer in shared storage, at the offsets of
//  lsd_layout; it can be the caller's memory (the MPI shared window of
//  reini_RK3_device.cpp), wrapped without a copy.  Kernels are queued into
//  one compute encoder of serial dispatch type and committed at sync(): one
//  reinitialisation, all its stages, is one command buffer and one wait.

#include "levelset_device.h"

#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)

#include "gpu_filler.h"
#include "levelset_device_kernels.h"

#include <dlfcn.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace
{
    //  the name levelset_device_kernels.h leaves to the MSL side
    const char *lsd_metal_prelude = R"MSL(

inline float lsd_sqrt(float x){return sqrt(x);}

)MSL";

    const char *lsd_metal_entries = R"MSL(

kernel void k_reini_stage(constant lsd_gp &P [[buffer(0)]],
                          const device float *f0 [[buffer(1)]], const device float *fs [[buffer(2)]],
                          device float *fo [[buffer(3)]], const device unsigned char *mk [[buffer(4)]],
                          const device float *tx [[buffer(5)]], const device float *ty [[buffer(6)]],
                          const device float *tz [[buffer(7)]],
                          uint3 g [[thread_position_in_grid]])
{
    lsd_reini_stage(P,int(g.z),int(g.y),int(g.x),f0,fs,fo,mk,tx,ty,tz);
}

)MSL";

    enum {PS_REINI=0, PS_N};
    const char *ps_names[PS_N]={"k_reini_stage"};

    //  ------------------------------------------- Objective-C runtime, by hand
    typedef void* obj;                 // id
    typedef void* sel;                 // SEL
    typedef unsigned long nsuint;      // NSUInteger
    struct mtl_size {nsuint w, h, d;}; // MTLSize

    const nsuint MTL_STORAGE_SHARED=0;     // MTLResourceStorageModeShared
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

    //  [o name:args...] - objc_msgSend called through a pointer of the exact
    //  type of the method, as the arm64 calling convention requires
    template<class R,class... A>
    R msg(obj o,sel s,A... a)
    {
        typedef R (*fn)(obj,sel,A...);
        return ((fn)rt().msg_send)(o,s,a...);
    }

    //  selector, registered once per call site
    #define LSD_SEL(name) ([]{ static sel s_=rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,LSD_SEL("release"));}
    obj  retain(obj o){return o? msg<obj>(o,LSD_SEL("retain")) : o;}

    //  autoreleased NSString
    obj nsstring(const char *s)
    {
        return msg<obj>(rt().get_class("NSString"),LSD_SEL("stringWithUTF8String:"),s);
    }

    std::string cstr(obj nsstr)
    {
        if(!nsstr) return std::string();
        const char *c=msg<const char*>(nsstr,LSD_SEL("UTF8String"));
        return c? std::string(c) : std::string();
    }

    std::string describe(obj nserror)
    {
        return nserror? cstr(msg<obj>(nserror,LSD_SEL("localizedDescription"))) : std::string("unknown error");
    }

    struct pool
    {
        void *p;
        pool() : p(rt().pool_push()) {}
        ~pool(){rt().pool_pop(p);}
    };

    //  ------------------------------------------------------------ context
    struct metal_ctx
    {
        obj device=nullptr;
        obj queue=nullptr;
        obj ps[PS_N]={};
        std::string err;
        bool ok=false;
    };

    //  device, queue and kernels: once per process
    metal_ctx& context()
    {
        static metal_ctx c;
        static bool init=false;
        if(init) return c;
        init=true;

        objc_rt &r=rt();
        if(!r.ok)
        {
            c.err=r.err;
            return c;
        }

        pool p;
        c.device=r.create_device();
        if(!c.device)
        {
            c.err="no Metal GPU found";
            return c;
        }
        c.queue=msg<obj>(c.device,LSD_SEL("newCommandQueue"));

        std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
        src+=lsd_metal_prelude;
        src+="\n";
        src+=lsd_kernel_source;
        src+="\n";
        src+=lsd_metal_entries;

        obj opts=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),LSD_SEL("alloc")),LSD_SEL("init"));
        obj e=nullptr;
        obj lib=msg<obj>(c.device,LSD_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
        release(opts);
        if(!lib)
        {
            c.err="Metal kernel compilation failed: "+describe(e);
            return c;
        }

        c.ok=true;
        for(int k=0;k<PS_N && c.ok;++k)
        {
            obj fn=msg<obj>(lib,LSD_SEL("newFunctionWithName:"),nsstring(ps_names[k]));
            if(!fn)
            {
                c.err=std::string("Metal kernel ")+ps_names[k]+" not found";
                c.ok=false;
                break;
            }
            obj pe=nullptr;
            c.ps[k]=msg<obj>(c.device,LSD_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
            release(fn);
            if(!c.ps[k])
            {
                c.err=std::string("Metal pipeline ")+ps_names[k]+": "+describe(pe);
                c.ok=false;
            }
        }
        release(lib);
        return c;
    }

    //  -------------------------------------------------------------- device
    class levelset_device_metal final : public levelset_device
    {
    public:

        explicit levelset_device_metal(metal_ctx &c) : ctx(c) {}

        ~levelset_device_metal() override
        {
            std::string e;
            sync(e);
            release(buf);
        }

        std::string name() const override
        {
            pool p;
            return "Metal GPU "+cstr(msg<obj>(ctx.device,LSD_SEL("name")));
        }

        bool build(const lsd_layout &L,void *ext,std::string &err) override
        {
            release(buf);
            buf=nullptr;
            bytes=0;
            lay=L;
            if(L.n>=2147483647L)
            {
                err="grid too large for 32-bit indexing";
                return false;
            }

            if(ext)
            {
                const long page=sysconf(_SC_PAGESIZE)>0? sysconf(_SC_PAGESIZE) : 16384;
                const long wlen=(L.bytes+page-1)/page*page;
                buf=msg<obj>(ctx.device,LSD_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),
                             ext,(nsuint)wlen,MTL_STORAGE_SHARED,(void*)nullptr);
                if(!buf)
                {
                    err="Metal cannot use the shared memory without a copy";
                    return false;
                }
                return true;
            }

            buf=msg<obj>(ctx.device,LSD_SEL("newBufferWithLength:options:"),(nsuint)L.bytes,MTL_STORAGE_SHARED);
            if(!buf)
            {
                err="Metal buffer allocation of "+std::to_string(L.bytes)+" bytes failed";
                return false;
            }
            std::memset(msg<void*>(buf,LSD_SEL("contents")),0,(size_t)L.bytes);
            bytes=L.bytes;
            return true;
        }

        void* base() override
        {
            return msg<void*>(buf,LSD_SEL("contents"));
        }

        bool sync(std::string &err) override
        {
            if(failed)
            {
                err=fail;
                return false;
            }
            if(!enc) return true;

            commit_and_wait();

            if(failed)
            {
                err=fail;
                return false;
            }
            return true;
        }

        long memory_bytes() const override {return bytes;}

        double gpu_time() const override {return gpu;}
        void reset_gpu_time() override {gpu=0.0;}

    protected:

        void k_reini_stage(const lsd_kern::lsd_gp &P,int f0,int fs,int fo) override
        {
            if(!enc)
            {
                pool p;
                cb=retain(msg<obj>(ctx.queue,LSD_SEL("commandBuffer")));
                enc=retain(msg<obj>(cb,LSD_SEL("computeCommandEncoder")));
            }
            obj e=enc;
            msg<void>(e,LSD_SEL("setComputePipelineState:"),ctx.ps[PS_REINI]);
            msg<void>(e,LSD_SEL("setBytes:length:atIndex:"),(const void*)&P,(nsuint)sizeof(P),(nsuint)0);
            const int a[7]={f0,fs,fo,LSD_MASK,LSD_TX,LSD_TY,LSD_TZ};
            for(int m=0;m<7;++m)
            msg<void>(e,LSD_SEL("setBuffer:offset:atIndex:"),buf,(nsuint)lay.off[a[m]],(nsuint)(1+m));

            //  work items (k, j, i): k is contiguous in memory; groups of up
            //  to 64 along it and 256 work items in all
            nsuint w=msg<nsuint>(ctx.ps[PS_REINI],LSD_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w=256;
            nsuint tx=(nsuint)(P.nz<64? P.nz : 64);
            nsuint ty=w/tx; if(ty<1) ty=1; if(ty>(nsuint)P.ny) ty=(nsuint)P.ny;
            nsuint tz=w/(tx*ty); if(tz<1) tz=1; if(tz>(nsuint)P.nx) tz=(nsuint)P.nx;
            const mtl_size grid={(nsuint)P.nz,(nsuint)P.ny,(nsuint)P.nx}, group={tx,ty,tz};
            msg<void>(e,LSD_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
        }

    private:

        //  end the encoder, commit, wait; the GPU time and an error of the buffer
        void commit_and_wait()
        {
            pool p;
            msg<void>(enc,LSD_SEL("endEncoding"));
            msg<void>(cb,LSD_SEL("commit"));
            gpu_filler::launched(cb);
            msg<void>(cb,LSD_SEL("waitUntilCompleted"));
            gpu+=msg<double>(cb,LSD_SEL("GPUEndTime"))-msg<double>(cb,LSD_SEL("GPUStartTime"));

            if(msg<long>(cb,LSD_SEL("status"))==MTL_CB_STATUS_ERROR)
            {
                fail="command buffer failed: "+describe(msg<obj>(cb,LSD_SEL("error")));
                failed=true;
            }
            release(enc);
            release(cb);
            enc=nullptr;
            cb=nullptr;
        }

        metal_ctx &ctx;
        obj buf=nullptr;
        obj cb=nullptr;
        obj enc=nullptr;
        long bytes=0;
        bool failed=false;
        std::string fail;
        double gpu=0.0;
    };

    #undef LSD_SEL
}

levelset_device* levelset_device_metal_create(std::string &err)
{
    metal_ctx &c=context();
    if(!c.ok)
    {
        err=c.err;
        return 0;
    }
    return new levelset_device_metal(c);
}

#endif
