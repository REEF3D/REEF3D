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

//  The device of REEF3D::CFD for the Apple Silicon GPU (N 60 1), in plain C++,
//  as nhflow_device_metal.cpp and levelset_device_metal.cpp.
//
//  Compiled into every build; active on macOS (off with -DREEF3D_NO_METAL),
//  elsewhere this file is empty.  The Objective-C runtime and the Metal
//  framework are opened with dlopen() when N 60 1 asks for the GPU, and Metal
//  is driven through objc_msgSend.  The kernels are the text of
//  cfd_device_kernels.h plus one entry point per kernel, compiled at run time
//  (newLibraryWithSource), once per process, without fast math
//  (REEF3D_CFD_DEVICE_FASTMATH=1 turns it on).
//
//  The arrays are two MTLBuffers in shared storage, the block of numbers in
//  single precision and the block of bytes.  Kernels are queued into one
//  compute encoder of serial dispatch type and committed at sync(), or before
//  the host reads or writes the block of numbers.  A wait polls the status of
//  the command buffer for up to 0.2 s before it sleeps in waitUntilCompleted
//  (REEF3D_CFD_DEVICE_SPIN=0: it sleeps at once): a host that sleeps wakes
//  late (SFLOW patch 0034, REEFMG).

#include "cfd_device.h"
#include "host_threads.h"

#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)

#include "gpu_filler.h"
#include "cfd_device_kernels.h"

#include <dlfcn.h>
#include <sys/mman.h>
#include <unistd.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace
{
    //  the names cfd_device_kernels.h leaves to the MSL side
    const char *cfk_metal_prelude = R"MSL(
#define CFK_INL inline
#define CFK_TP constant cfk_par &
typedef float sfr;
typedef uchar cfk_u8;
inline float cfk_sqrt(float x){return sqrt(x);}
inline float cfk_sin(float x){return precise::sin(x);}
inline float cfk_cos(float x){return precise::cos(x);}
inline float cfk_exp(float x){return precise::exp(x);}
)MSL";

    //  the entry of a kernel: the work item g of the launch
    std::string cfk_metal_entry(const char *name)
    {
        std::string s = "kernel void k_";
        s += name;
        s += "(constant cfk_par &P [[buffer(0)]], device float *F [[buffer(1)]], device uchar *B [[buffer(2)]],\n"
             "      uint g [[thread_position_in_grid]])\n{\n    cfk_";
        s += name;
        s += "(P,int(g),F,B);\n}\n";
        return s;
    }

    const char *cfk_kernel_names[CFK_N] = {
#define CFK_NAME(name) #name,
CFK_KERNELS(CFK_NAME)
#undef CFK_NAME
    };

    //  ------------------------------------------- Objective-C runtime, by hand
    typedef void* obj;                 // id
    typedef void* sel;                 // SEL
    typedef unsigned long nsuint;      // NSUInteger
    struct mtl_size {nsuint w, h, d;}; // MTLSize

    const nsuint MTL_STORAGE_SHARED=0;     // MTLResourceStorageModeShared
    const long   MTL_CB_STATUS_COMPLETED=4; // MTLCommandBufferStatusCompleted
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
    #define CFK_SEL(name) ([]{ static sel s_=rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,CFK_SEL("release"));}
    obj  retain(obj o){return o? msg<obj>(o,CFK_SEL("retain")) : o;}

    //  autoreleased NSString
    obj nsstring(const char *s)
    {
        return msg<obj>(rt().get_class("NSString"),CFK_SEL("stringWithUTF8String:"),s);
    }

    std::string cstr(obj nsstr)
    {
        if(!nsstr) return std::string();
        const char *c=msg<const char*>(nsstr,CFK_SEL("UTF8String"));
        return c? std::string(c) : std::string();
    }

    std::string describe(obj nserror)
    {
        return nserror? cstr(msg<obj>(nserror,CFK_SEL("localizedDescription"))) : std::string("unknown error");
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
        obj ps[CFK_N]={};
        std::string err;
        bool ok=false;
        bool fast=false;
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
        c.queue=msg<obj>(c.device,CFK_SEL("newCommandQueue"));

        std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
        src+=cfk_metal_prelude;
        src+="\n";
        src+=cfd_kernel_source;
        src+="\n";
        for(int k=0;k<CFK_N;++k)
        src+=cfk_metal_entry(cfk_kernel_names[k]);

        //  REEF3D_CFD_DEVICE_SOURCE=<file>: the text handed to the Metal compiler
        if(const char *dump=getenv("REEF3D_CFD_DEVICE_SOURCE"))
        if(FILE *fp=fopen(dump,"w"))
        {
            fputs(src.c_str(),fp);
            fclose(fp);
        }

        obj opts=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),CFK_SEL("alloc")),CFK_SEL("init"));
        const char *fm=getenv("REEF3D_CFD_DEVICE_FASTMATH");
        c.fast=(fm && fm[0]=='1');
        msg<void>(opts,CFK_SEL("setFastMathEnabled:"),(bool)c.fast);
        obj e=nullptr;
        obj lib=msg<obj>(c.device,CFK_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
        release(opts);
        if(!lib)
        {
            c.err="Metal kernel compilation failed: "+describe(e);
            return c;
        }

        c.ok=true;
        for(int k=0;k<CFK_N && c.ok;++k)
        {
            const std::string fname=std::string("k_")+cfk_kernel_names[k];
            obj fn=msg<obj>(lib,CFK_SEL("newFunctionWithName:"),nsstring(fname.c_str()));
            if(!fn)
            {
                c.err="Metal kernel "+fname+" not found";
                c.ok=false;
                break;
            }
            obj pe=nullptr;
            c.ps[k]=msg<obj>(c.device,CFK_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
            release(fn);
            if(!c.ps[k])
            {
                c.err="Metal pipeline "+fname+": "+describe(pe);
                c.ok=false;
            }
        }
        release(lib);
        return c;
    }

    //  -------------------------------------------------------------- device
    class cfd_device_metal final : public cfd_device
    {
    public:

        explicit cfd_device_metal(metal_ctx &c) : ctx(c) {}

        ~cfd_device_metal() override
        {
            if(enc)
            commit_and_wait();
            release(bf);
            release(bb);
            release(bx);
            if(fmap!=nullptr)
            munmap(fmap,fmaplen);
        }

        std::string name() const override
        {
            pool p;
            return "Metal GPU "+cstr(msg<obj>(ctx.device,CFK_SEL("name")))+" (single precision"+(ctx.fast? ", fast math)" : ")");
        }

        int precision() const override {return 1;}

        void build(long nreal,long nbyte) override
        {
            release(bf);
            release(bb);
            const long nf=nreal>0? nreal : 1;
            const long nb=nbyte>0? nbyte : 1;
            bf=msg<obj>(ctx.device,CFK_SEL("newBufferWithLength:options:"),(nsuint)(4*nf),MTL_STORAGE_SHARED);
            bb=msg<obj>(ctx.device,CFK_SEL("newBufferWithLength:options:"),(nsuint)nb,MTL_STORAGE_SHARED);
            if(!bf || !bb)
            {
                fail="Metal buffer allocation of "+std::to_string(4*nf+nb)+" bytes failed";
                failed=true;
                F=nullptr;
                hostb.assign((size_t)nb,0);
                B=hostb.data();
                return;
            }
            F=(float*)msg<void*>(bf,CFK_SEL("contents"));
            B=(unsigned char*)msg<void*>(bb,CFK_SEL("contents"));
            std::memset(F,0,(size_t)(4*nf));
            std::memset(B,0,(size_t)nb);
            nfu=nreal>0? nreal : 0;
            nbu=nbyte>0? nbyte : 0;
        }

        void put(long off,const double *src,long n) override
        {
            if(enc)
            commit_and_wait();
            if(!F)
            return;
            float *d=F+off;
            host_range(n,[=](long m0,long m1)
            {
                for(long m=m0;m<m1;++m)
                d[m]=float(src[m]);
            });
        }

        void get(long off,double *dst,long n) override
        {
            if(enc)
            commit_and_wait();
            if(!F)
            return;
            const float *s=F+off;
            host_range(n,[=](long m0,long m1)
            {
                for(long m=m0;m<m1;++m)
                dst[m]=double(s[m]);
            });
        }

        void put_list(long off,const int *idx,long n,const double *base) override
        {
            if(enc)
            commit_and_wait();
            if(!F)
            return;
            float *d=F+off;
            host_range(n,[=](long m0,long m1)
            {
                for(long m=m0;m<m1;++m)
                d[idx[m]]=float(base[idx[m]]);
            });
        }

        void get_list(long off,const int *idx,long n,double *base) override
        {
            if(enc)
            commit_and_wait();
            if(!F)
            return;
            const float *s=F+off;
            host_range(n,[=](long m0,long m1)
            {
                for(long m=m0;m<m1;++m)
                base[idx[m]]=double(s[idx[m]]);
            });
        }

        void get_where(long off,const unsigned char *in,long n,double *base) override
        {
            if(enc)
            commit_and_wait();
            if(!F)
            return;
            const float *s=F+off;
            host_range(n,[=](long m0,long m1)
            {
                for(long m=m0;m<m1;++m)
                if(in[m])
                base[m]=double(s[m]);
            });
        }

        double largest_where(long off,const unsigned char *in,long n) override
        {
            if(enc)
            commit_and_wait();
            return F ? cfd_host_largest(F+off,in,n) : 0.0;
        }

        double sum(long off,long n) override
        {
            if(enc)
            commit_and_wait();
            if(!F)
            return 0.0;
            const float *s=F+off;
            double v=0.0;
            for(long m=0;m<n;++m)
            v+=double(s[m]);
            return v;
        }

        //  written by the host between a sync() and the next launch()
        unsigned char* bytes() override
        {
            if(enc)
            commit_and_wait();
            return B;
        }

        //  the block of numbers, written by the host as the bytes; nullptr without memory
        void* numbers() override
        {
            if(enc)
            commit_and_wait();
            return F;
        }

        //  two more blocks behind those there are: new buffers with the old entries copied. The blocks of
        //  bytes start at multiples of 256 (the offset of a buffer binding)
        bool grow(long nreal,long nbyte,long &rbase,long &bbase) override
        {
            if(enc)
            commit_and_wait();

            rbase=nfu;
            bbase=((nbu+255)/256)*256;
            const long nf=rbase+(nreal>0? nreal : 1);
            const long nb=bbase+(nbyte>0? nbyte : 1);

            if(failed)
            {
                hostb.resize((size_t)nb,0);
                B=hostb.data();
                nfu=nf; nbu=nb;
                return false;
            }

            obj nbf=msg<obj>(ctx.device,CFK_SEL("newBufferWithLength:options:"),(nsuint)(4*nf),MTL_STORAGE_SHARED);
            obj nbb=msg<obj>(ctx.device,CFK_SEL("newBufferWithLength:options:"),(nsuint)nb,MTL_STORAGE_SHARED);
            if(!nbf || !nbb)
            {
                release(nbf);
                release(nbb);
                fail="Metal buffer allocation of "+std::to_string(4*nf+nb)+" bytes failed";
                failed=true;
                hostb.assign((size_t)nb,0);
                if(B && nbu>0)
                std::memcpy(hostb.data(),B,(size_t)nbu);
                release(bf);
                release(bb);
                bf=bb=nullptr;
                F=nullptr;
                B=hostb.data();
                nfu=nf; nbu=nb;
                return false;
            }
            float *F2=(float*)msg<void*>(nbf,CFK_SEL("contents"));
            unsigned char *B2=(unsigned char*)msg<void*>(nbb,CFK_SEL("contents"));
            std::memset(F2,0,(size_t)(4*nf));
            std::memset(B2,0,(size_t)nb);
            if(F && nfu>0)
            std::memcpy(F2,F,(size_t)(4*nfu));
            if(B && nbu>0)
            std::memcpy(B2,B,(size_t)nbu);
            release(bf);
            release(bb);
            bf=nbf; bb=nbb;
            F=F2; B=B2;
            nfu=nf; nbu=nb;
            return true;
        }

        double gpu_time_of(int owner) const override
        {
            return (owner>=0 && owner<(int)gpuby.size())? gpuby[(size_t)owner] : 0.0;
        }

        void launch(int kernel,const cfd_host_par &H) override
        {
            launch_at(kernel,H,0,0,0);
        }

        //  The kernels of all views queue in one command buffer until the host waits or reads: a change
        //  of the view is no wait. REEF3D_CFD_DEVICE_NOWAIT=0 or REEF3D_CFD_DEVICE_TIME=2: the kernels of
        //  one view in a command buffer and another view starts a new one, so that the GPU seconds are
        //  those of the view
        void launch_at(int kernel,const cfd_host_par &H,long rbase,long bbase,int owner) override
        {
            enqueue(kernel,H,rbase,bb,bbase,owner);
        }

        //  The fixed block: page-aligned memory of our own, wrapped without a copy. The REEFMG device of
        //  the projection wraps its level 0, which lies at the start of it, the same way
        //  (reefmg_device::build with ext0; as the bytes of nhflow_device_metal.cpp)
        unsigned char* fixed(long nbyte) override
        {
            if(fmap!=nullptr)
            return nbyte<=(long)fmaplen ? (unsigned char*)fmap : nullptr;

            if(failed)
            return nullptr;

            const long page=sysconf(_SC_PAGESIZE)>0? sysconf(_SC_PAGESIZE) : 16384;
            const size_t len=(size_t)(((nbyte>0? nbyte : 16)+page-1)/page*page);
            void *m=mmap(nullptr,len,PROT_READ|PROT_WRITE,MAP_ANON|MAP_PRIVATE,-1,0);
            if(m==MAP_FAILED)
            return nullptr;

            bx=msg<obj>(ctx.device,CFK_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),m,(nsuint)len,
                        MTL_STORAGE_SHARED,(void*)nullptr);
            if(!bx)
            {
                munmap(m,len);
                return nullptr;
            }
            fmap=m;
            fmaplen=len;
            return (unsigned char*)fmap;
        }

        void launch_fixed_at(int kernel,const cfd_host_par &H,long rbase,int owner) override
        {
            if(bx)
            enqueue(kernel,H,rbase,bx,0,owner);
        }

        //  a kernel on the numbers from rbase and the bytes of buffer bytebuf from bbase
        void enqueue(int kernel,const cfd_host_par &H,long rbase,obj bytebuf,long bbase,int owner)
        {
            if(failed)
            return;

            if(enc && owner!=encowner && !cfd_device::nowait())
            commit_and_wait();

            if(failed)
            return;

            cfk32::cfk_par Q;
            cfk_par_from<cfk32::cfk_par,float>(Q,H);

            const long n=cfk_items(kernel,H);
            if(n<=0)
            return;

            if(!enc)
            {
                pool p;
                cb=retain(msg<obj>(ctx.queue,CFK_SEL("commandBuffer")));
                enc=retain(msg<obj>(cb,CFK_SEL("computeCommandEncoder")));
                encowner=owner;
            }
            msg<void>(enc,CFK_SEL("setBuffer:offset:atIndex:"),bf,(nsuint)(4*rbase),(nsuint)1);
            msg<void>(enc,CFK_SEL("setBuffer:offset:atIndex:"),bytebuf,(nsuint)bbase,(nsuint)2);
            msg<void>(enc,CFK_SEL("setComputePipelineState:"),ctx.ps[kernel]);
            msg<void>(enc,CFK_SEL("setBytes:length:atIndex:"),(const void*)&Q,(nsuint)sizeof(Q),(nsuint)0);

            nsuint w=msg<nsuint>(ctx.ps[kernel],CFK_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w=256;
            if((long)w>n) w=(nsuint)n;
            const mtl_size grid={(nsuint)n,1,1}, group={w,1,1};
            msg<void>(enc,CFK_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
        }

        bool sync(std::string &err) override
        {
            if(enc && !failed)
            commit_and_wait();

            if(failed)
            {
                err=fail;
                return false;
            }
            return true;
        }

        double gpu_time() const override {return gpu;}

    private:

        //  end the encoder, commit, wait; the GPU time and an error of the buffer
        void commit_and_wait()
        {
            pool p;
            msg<void>(enc,CFK_SEL("endEncoding"));
            msg<void>(cb,CFK_SEL("commit"));
            gpu_filler::launched(cb);
            //  poll the status for up to 0.2 s before sleeping in waitUntilCompleted
            static const bool spin=!(getenv("REEF3D_CFD_DEVICE_SPIN") && getenv("REEF3D_CFD_DEVICE_SPIN")[0]=='0');
            if(spin)
            {
                const auto t0=std::chrono::steady_clock::now();
                while(msg<long>(cb,CFK_SEL("status"))<MTL_CB_STATUS_COMPLETED)
                if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>0.2)
                break;
            }
            msg<void>(cb,CFK_SEL("waitUntilCompleted"));
            const double g=msg<double>(cb,CFK_SEL("GPUEndTime"))-msg<double>(cb,CFK_SEL("GPUStartTime"));
            gpu+=g;
            if(encowner>=0)
            {
                if((int)gpuby.size()<=encowner)
                gpuby.resize((size_t)encowner+1,0.0);
                gpuby[(size_t)encowner]+=g;
            }

            if(msg<long>(cb,CFK_SEL("status"))==MTL_CB_STATUS_ERROR)
            {
                fail="command buffer failed: "+describe(msg<obj>(cb,CFK_SEL("error")));
                failed=true;
            }
            release(enc);
            release(cb);
            enc=nullptr;
            cb=nullptr;
        }

        metal_ctx &ctx;
        obj bf=nullptr, bb=nullptr;
        obj bx=nullptr;                       // the fixed block (fixed())
        void *fmap=nullptr;                   // its memory (mmap)
        size_t fmaplen=0;
        obj cb=nullptr, enc=nullptr;
        float *F=nullptr;
        std::vector<unsigned char> hostb;     // the bytes of the host if the buffers could not be made
        unsigned char *B=nullptr;
        bool failed=false;
        std::string fail;
        double gpu=0.0;
        std::vector<double> gpuby;            // the GPU seconds by view
        int encowner=0;                       // the view of the open command buffer
        long nfu=0, nbu=0;                    // the entries and bytes in use
    };

    #undef CFK_SEL
}

cfd_device* cfd_device_metal_create(std::string &err)
{
    metal_ctx &c=context();
    if(!c.ok)
    {
        err=c.err;
        return nullptr;
    }
    return new cfd_device_metal(c);
}

#endif
