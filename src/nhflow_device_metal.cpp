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

//  NHFLOW device for the Apple Silicon GPU (N 60 1), in plain C++.
//
//  Compiled into every build; active on macOS (nhflow_device.h: REEF3D_NHFLOW_METAL, off with -DREEF3D_NO_METAL),
//  elsewhere this file is empty.  The way of sflow_device_metal.cpp: the Objective-C runtime and the Metal framework
//  are opened with dlopen() when N 60 1 asks for the GPU, Metal is driven through objc_msgSend, and the kernels are
//  the text of nhflow_device_kernels.h plus the entry points made here from the list of the kernels, compiled at run
//  time.
//
//  - The three blocks (numbers, bytes, integers) are MTLBuffers in shared storage: the host reads and writes them
//    without a copy between sync() and the next launch.
//  - Every kernel has the same entry: the parameters (setBytes), the three blocks, the index of the work item; the
//    arrays of a launch are offsets in the parameters.  Launches are queued into one compute encoder of serial
//    dispatch type; flush() commits it without waiting, sync() waits.
//  - sync() polls the status of the last command buffer before it waits (REEF3D_NHFLOW_DEVICE_SPIN=0: it sleeps in
//    waitUntilCompleted at once): an idle host woke late (SFLOW, patch 0034).
//  - Fast math is off (REEF3D_NHFLOW_DEVICE_FASTMATH=1: on, for timing only).
//  - REEF3D_NHFLOW_DEVICE_PROFILE=1: every launch is committed and timed on its own, the GPU time per kernel in the
//    summary (slow, for analysis only).

#include "nhflow_device.h"

#if REEF3D_NHFLOW_METAL

#include "gpu_filler.h"
#include "nhflow_device_kernels.h"
#include "reefmg_device.h"

#include <dlfcn.h>
#include <unistd.h>
#include <sys/mman.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <chrono>
#include <algorithm>

namespace
{
    //  the names nhflow_device_kernels.h leaves to the MSL side
    const char *nhf_metal_prelude = R"MSL(
#define NHF_INL inline
#define NHF_RED 8
#define NHF_TP constant nhf_par &
#ifndef NHF_KB
#define NHF_KB (P.knoz+1)
#endif
#define NHF_NS (NHF_KB>1 ? 4*NHF_KB-4 : 1)
typedef float sfr;
typedef uchar nhf_u8;
typedef half nhf_h;
inline float nhf_hf(nhf_h h){return float(h);}
inline nhf_h nhf_toh(float x){return nhf_h(x);}
inline float nhf_sqrt(float x){return sqrt(x);}
inline float nhf_cos(float x){return precise::cos(x);}
inline float nhf_sin(float x){return precise::sin(x);}
inline float nhf_exp(float x){return precise::exp(x);}
inline float nhf_log(float x){return precise::log(x);}
inline float nhf_pow(float x, float y){return precise::pow(x,y);}
inline float nhf_tanh(float x){return precise::tanh(x);}
inline float nhf_cbrt(float x){return copysign(precise::pow(fabs(x),1.0f/3.0f),x);}
inline float nhf_acos(float x){return precise::acos(x);}
)MSL";

    //  the entry of a kernel: the work item g of the launch
    std::string nhf_metal_entry(const char *name)
    {
        std::string s = "kernel void k_";
        s += name;
        s += "(constant nhf_par &P [[buffer(0)]], device float *F [[buffer(1)]], device uchar *B [[buffer(2)]],\n"
             "      device int *I [[buffer(3)]], uint g [[thread_position_in_grid]])\n{\n    nhk_";
        s += name;
        s += "(P,int(g),F,B,I);\n}\n";
        return s;
    }

    //  the entry of a batch (nhflow_device_backend::launch_batch): the launches m of several grids in one dispatch, launch m
    //  with the parameters P[m] and the work items st[m] .. st[m+1]-1
    std::string nhf_metal_entry_batch(const char *name)
    {
        std::string s = "kernel void kb_";
        s += name;
        s += "(constant nhf_par *P [[buffer(0)]], device float *F [[buffer(1)]], device uchar *B [[buffer(2)]],\n"
             "      device int *I [[buffer(3)]], constant int *st [[buffer(4)]], uint g [[thread_position_in_grid]])\n{\n"
             "    const int G = int(g);\n    int m = 0;\n    while(G>=st[m+1]) ++m;\n    nhk_";
        s += name;
        s += "(P[m],G-st[m],F,B,I);\n}\n";
        return s;
    }

    const char *nhf_kernel_names[NHK_N] = {
#define NHF_NAME(name,kind) #name,
NHF_KERNELS(NHF_NAME)
#undef NHF_NAME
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

    #define NHF_SEL(name) ([]{ static sel s_=rt().sel_reg(name); return s_; }())

    void release(obj o){if(o) msg<void>(o,NHF_SEL("release"));}
    obj  retain(obj o){return o? msg<obj>(o,NHF_SEL("retain")) : o;}

    obj nsstring(const char *s)
    {
        return msg<obj>(rt().get_class("NSString"),NHF_SEL("stringWithUTF8String:"),s);
    }

    std::string cstr(obj nsstr)
    {
        if(!nsstr) return std::string();
        const char *c=msg<const char*>(nsstr,NHF_SEL("UTF8String"));
        return c? std::string(c) : std::string();
    }

    std::string describe(obj nserror)
    {
        return nserror? cstr(msg<obj>(nserror,NHF_SEL("localizedDescription"))) : std::string("unknown error");
    }

    struct pool
    {
        void *p;
        pool() : p(rt().pool_push()) {}
        ~pool(){rt().pool_pop(p);}
    };

    //  ------------------------------------------------------------ backend
    class nhflow_device_metal final : public nhflow_device_backend
    {
    public:

        //  the library of the kernels k0 .. k1, NHF_KB a constant nb of it (0: from the parameters); nullptr and err
        obj library(int nb,int k0,int k1)
        {
            objc_rt &r=rt();
            std::string src="#include <metal_stdlib>\nusing namespace metal;\n";
            if(nb>0)
            src+="#define NHF_KB "+std::to_string(nb)+"\n";
            src+=nhf_metal_prelude;
            src+="\n";
            src+=nhf_kernel_source;
            src+="\n";
            src+=nhf_kernel_source_turb;
            src+="\n";
            src+=nhf_kernel_source_edge;
            src+="\n";
            src+=nhf_kernel_source_si;
            src+="\n";
            src+=nhf_kernel_source_tr;
            src+="\n";
            src+=nhf_kernel_source_mb;
            src+="\n";
            src+=nhf_kernel_source_brk;
            src+="\n";
            src+=nhf_kernel_source_nh;
            src+="\n";

            for(int k=k0;k<=k1;++k)
            src+=nhf_metal_entry(nhf_kernel_names[k]);

            for(int k=k0;k<=k1;++k)
            src+=nhf_metal_entry_batch(nhf_kernel_names[k]);

            obj opts=msg<obj>(msg<obj>(r.get_class("MTLCompileOptions"),NHF_SEL("alloc")),NHF_SEL("init"));
            const char *fm=getenv("REEF3D_NHFLOW_DEVICE_FASTMATH");
            fast=(fm && fm[0]=='1');
            msg<void>(opts,NHF_SEL("setFastMathEnabled:"),(bool)fast);
            obj e=nullptr;
            obj lib=msg<obj>(dev,NHF_SEL("newLibraryWithSource:options:error:"),nsstring(src.c_str()),opts,&e);
            release(opts);
            if(!lib)
            err="Metal kernel compilation failed: "+describe(e);
            return lib;
        }

        //  the pipeline of an entry of a library; nullptr: none (need: with err)
        obj pipeline(obj lib,const std::string &fname,bool need)
        {
            obj fn=msg<obj>(lib,NHF_SEL("newFunctionWithName:"),nsstring(fname.c_str()));
            if(!fn)
            {
                if(need)
                err="Metal kernel "+fname+" not found";
                return nullptr;
            }
            obj pe=nullptr;
            obj s=msg<obj>(dev,NHF_SEL("newComputePipelineStateWithFunction:error:"),fn,&pe);
            release(fn);
            if(!s && need)
            err="Metal pipeline "+fname+": "+describe(pe);
            return s;
        }

        //  ok() false with error() if there is no GPU or the kernels do not compile
        explicit nhflow_device_metal(int knoz)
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
            queue=msg<obj>(dev,NHF_SEL("newCommandQueue"));

            obj lib=library(knoz>0? knoz+1 : 0,0,NHK_N-1);
            if(!lib)
            return;

            good=true;
            for(int k=0;k<NHK_N && good;++k)
            {
                ps[k]=pipeline(lib,std::string("k_")+nhf_kernel_names[k],true);
                good=ps[k]!=nullptr;
            }

            //  the batch entries (launch_batch); a missing one: one dispatch per launch
            for(int k=0;k<NHK_N && good;++k)
            psb[k]=pipeline(lib,std::string("kb_")+nhf_kernel_names[k],false);
            release(lib);

            const char *sp=getenv("REEF3D_NHFLOW_DEVICE_SPIN");
            spin=!(sp && sp[0]=='0');

            const char *pr=getenv("REEF3D_NHFLOW_DEVICE_PROFILE");
            profile=(pr && pr[0]=='1');
        }

        ~nhflow_device_metal() override
        {
            std::string e;
            if(good) waitall(e);
            release(pb);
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
            return "Metal GPU "+cstr(msg<obj>(dev,NHF_SEL("name")))+(fast? " (fast math)" : "");
        }

        int bits() const override {return 32;}
        int half_div() const override {return 2;}

        //  the solver of the coupled system with NHF_KB 1: the pipelines of the launches with knoz 0
        bool scalar_kernels(std::string &e) override
        {
            if(ps1[NHK_csmo])
            return true;

            pool p;
            obj lib=library(1,NHK_csmo,NHK_clrst);
            bool is=lib!=nullptr;
            for(int k=NHK_csmo;k<=NHK_clrst && is;++k)
            {
                ps1[k]=pipeline(lib,std::string("k_")+nhf_kernel_names[k],true);
                is=ps1[k]!=nullptr;
                if(is)
                psb1[k]=pipeline(lib,std::string("kb_")+nhf_kernel_names[k],false);
            }
            if(lib)
            release(lib);
            if(!is)
            {
                e=err;
                ps1[NHK_csmo]=nullptr;
            }
            return is;
        }

        bool alloc(long nf,long nb,long ni,void *&F,unsigned char *&B,int *&I,std::string &e) override
        {
            sync(e);

            auto one=[&](long bytes,obj &buf)->void*
            {
                release(buf);
                buf=msg<obj>(dev,NHF_SEL("newBufferWithLength:options:"),(nsuint)(bytes>0?bytes:16),MTL_STORAGE_SHARED);
                if(!buf)
                return nullptr;
                void *c=msg<void*>(buf,NHF_SEL("contents"));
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
            bb=msg<obj>(dev,NHF_SEL("newBufferWithBytesNoCopy:length:options:deallocator:"),bmap,(nsuint)bmaplen,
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

        void launch(int kernel,const nhf_host_par &H) override
        {
            nhk32::nhf_par Q;
            nhf_par_from<nhk32::nhf_par,float>(Q,H);

            if(!enc)
            {
                pool p;
                cb=retain(msg<obj>(queue,NHF_SEL("commandBuffer")));
                enc=retain(msg<obj>(cb,NHF_SEL("computeCommandEncoder")));
                msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),bf,(nsuint)0,(nsuint)1);
                msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),bb,(nsuint)0,(nsuint)2);
                msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),bi,(nsuint)0,(nsuint)3);
            }
            const obj pl=(H.knoz==0 && ps1[kernel])? ps1[kernel] : ps[kernel];
            msg<void>(enc,NHF_SEL("setComputePipelineState:"),pl);
            msg<void>(enc,NHF_SEL("setBytes:length:atIndex:"),(const void*)&Q,(nsuint)sizeof(Q),(nsuint)0);

            const long n=nhf_items(kernel,H);
            nsuint w=msg<nsuint>(pl,NHF_SEL("maxTotalThreadsPerThreadgroup"));
            if(w>256) w=256;
            if((long)w>n) w=(nsuint)n;
            const mtl_size grid={(nsuint)n,1,1}, group={w,1,1};
            msg<void>(enc,NHF_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
            ++ndisp;

            //  REEF3D_NHFLOW_DEVICE_PROFILE=1: this launch alone, timed on the GPU
            if(profile)
            {
                pool p;
                msg<void>(enc,NHF_SEL("endEncoding"));
                msg<void>(cb,NHF_SEL("commit"));
                msg<void>(cb,NHF_SEL("waitUntilCompleted"));
                const double t=msg<double>(cb,NHF_SEL("GPUEndTime"))-msg<double>(cb,NHF_SEL("GPUStartTime"));
                gpu+=t;
                prof[kernel]+=t;
                ++profn[kernel];
                if(msg<long>(cb,NHF_SEL("status"))==MTL_CB_STATUS_ERROR && !failed)
                {
                    fail="command buffer failed: "+describe(msg<obj>(cb,NHF_SEL("error")));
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
            for(int k=0; k<NHK_N; ++k)
            tot+=prof[k];

            std::string r;
            char b[200];
            for(int k=0; k<NHK_N; ++k)
            if(profn[k]>0)
            {
                snprintf(b,sizeof(b),"    %-10s %8.2f launches per step %9.3f ms per step  %5.1f %%\n",nhf_kernel_names[k],
                         double(profn[k])/steps,1.0e3*prof[k]/steps,tot>0.0 ? 100.0*prof[k]/tot : 0.0);
                r+=b;
            }
            snprintf(b,sizeof(b),"    all        %9.3f ms per step\n",1.0e3*tot/steps);
            r+=b;
            return r;
        }

        //  several launches of one kernel in one dispatch (kb_ entries): their parameters in the ring pb (a part is used
        //  again only after a sync: then the device has run every dispatch that reads it), their first work items in st;
        //  up to 16 launches per dispatch
        void launch_batch(int kernel,const nhf_host_par *const *H,int n) override
        {
            //  (the launches of a batch are of one solver: all with knoz 0 or none)
            const bool one=n>0 && H[0]->knoz==0 && ps1[kernel]!=nullptr;
            const obj pl=one? psb1[kernel] : psb[kernel];

            if(n<=1 || profile || pl==nullptr)
            {
                for(int m=0;m<n;++m)
                launch(kernel,*H[m]);
                return;
            }

            const size_t qs=sizeof(nhk32::nhf_par);

            for(int m0=0;m0<n;m0+=16)
            {
                const int nn=n-m0<16? n-m0 : 16;
                size_t off=(pof+255)/256*256;

                if(!pb || off+qs*nn>pcap)
                {
                    std::string e;
                    waitall(e);
                    off=0;
                    if(!pb)
                    {
                        pool p;
                        pcap=size_t(8)<<20;
                        pb=msg<obj>(dev,NHF_SEL("newBufferWithLength:options:"),(nsuint)pcap,MTL_STORAGE_SHARED);
                        pmem=pb? msg<void*>(pb,NHF_SEL("contents")) : nullptr;
                    }
                    if(!pb || !pmem)
                    {
                        for(int m=m0;m<n;++m)
                        launch(kernel,*H[m]);
                        return;
                    }
                }

                nhk32::nhf_par *Q=(nhk32::nhf_par*)((char*)pmem+off);
                int st[17];
                st[0]=0;
                for(int m=0;m<nn;++m)
                {
                    nhf_par_from<nhk32::nhf_par,float>(Q[m],*H[m0+m]);
                    st[m+1]=st[m]+int(nhf_items(kernel,*H[m0+m]));
                }
                pof=off+qs*nn;

                if(!enc)
                {
                    pool p;
                    cb=retain(msg<obj>(queue,NHF_SEL("commandBuffer")));
                    enc=retain(msg<obj>(cb,NHF_SEL("computeCommandEncoder")));
                    msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),bf,(nsuint)0,(nsuint)1);
                    msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),bb,(nsuint)0,(nsuint)2);
                    msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),bi,(nsuint)0,(nsuint)3);
                }
                msg<void>(enc,NHF_SEL("setComputePipelineState:"),pl);
                msg<void>(enc,NHF_SEL("setBuffer:offset:atIndex:"),pb,(nsuint)off,(nsuint)0);
                msg<void>(enc,NHF_SEL("setBytes:length:atIndex:"),(const void*)st,(nsuint)(4*(nn+1)),(nsuint)4);

                const long tot=st[nn];
                nsuint w=msg<nsuint>(pl,NHF_SEL("maxTotalThreadsPerThreadgroup"));
                if(w>256) w=256;
                if((long)w>tot) w=(nsuint)tot;
                const mtl_size grid={(nsuint)tot,1,1}, group={w,1,1};
                msg<void>(enc,NHF_SEL("dispatchThreads:threadsPerThreadgroup:"),grid,group);
                ++ndisp;
            }
        }

        //  the command buffer so far is committed without waiting; the next launch starts a new one (the queue runs
        //  them in order)
        void flush() override
        {
            if(pre)
            pre();
            commit();
        }

        void commit()
        {
            if(enc)
            {
                pool p;
                msg<void>(enc,NHF_SEL("endEncoding"));
                msg<void>(cb,NHF_SEL("commit"));
                gpu_filler::launched(cb);
                release(enc);
                done.push_back(cb);
                enc=nullptr;
                cb=nullptr;
            }
        }

        //  a wait for the command buffers committed before mark() alone; the later ones go on
        long mark() override
        {
            flush();
            return nrel+long(done.size());
        }

        bool wait(long m, std::string &e) override
        {
            const long n=std::min(m-nrel,long(done.size()));

            if(n>0)
            {
                pool p;

                if(spin)
                {
                    const auto t0=std::chrono::steady_clock::now();
                    while(msg<long>(done[n-1],NHF_SEL("status"))<MTL_CB_STATUS_COMPLETED)
                    if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>0.2)
                    break;
                }

                finish(n);
            }

            if(failed)
            e=fail;
            return !failed;
        }

        //  the first n committed command buffers waited for and released
        void finish(long n)
        {
            for(long q=0; q<n; ++q)
            {
                obj c=done[q];
                msg<void>(c,NHF_SEL("waitUntilCompleted"));
                gpu+=msg<double>(c,NHF_SEL("GPUEndTime"))-msg<double>(c,NHF_SEL("GPUStartTime"));
                if(msg<long>(c,NHF_SEL("status"))==MTL_CB_STATUS_ERROR && !failed)
                {
                    fail="command buffer failed: "+describe(msg<obj>(c,NHF_SEL("error")));
                    failed=true;
                }
                release(c);
            }

            done.erase(done.begin(),done.begin()+n);
            nrel+=n;
        }

        bool sync(std::string &e) override
        {
            if(pre)
            pre();
            return waitall(e);
        }

        //  every committed command buffer done (sync without the launches held back by nhf_rec)
        bool waitall(std::string &e)
        {
            commit();

            if(!done.empty())
            {
                pool p;

                //  poll the last command buffer for up to 0.2 s before sleeping in waitUntilCompleted
                if(spin)
                {
                    const auto t0=std::chrono::steady_clock::now();
                    while(msg<long>(done.back(),NHF_SEL("status"))<MTL_CB_STATUS_COMPLETED)
                    if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>0.2)
                    break;
                }

                finish(long(done.size()));
            }
            pof=0;
            if(failed)
            {
                e=fail;
                return false;
            }
            return true;
        }

        double busy() const override {return gpu;}

        void* bytes_buffer() override {return bb;}

        //  the queue of the REEFMG devices in place of the own one, if both are on the same MTLDevice: the command
        //  buffers of the step and of a solve then run in the order of their commits
        bool share_queue() override
        {
            void *d=nullptr, *q=nullptr;
            if(!reefmg_device_metal_shared(d,q) || d!=dev || q==queue)
            return q!=nullptr && q==queue;

            std::string e;
            waitall(e);
            release(queue);
            queue=retain(q);
            return true;
        }

    private:
        obj dev=nullptr, queue=nullptr, bf=nullptr, bb=nullptr, bi=nullptr, cb=nullptr, enc=nullptr;
        void *bmap=nullptr;          // the memory of bb (mmap)
        size_t bmaplen=0;
        std::vector<obj> done;      //  committed command buffers not waited for yet (flush)
        long nrel=0;                //  those waited for so far (mark, wait)
        obj ps[NHK_N]={};
        obj psb[NHK_N]={};           //  the batch entries kb_ (launch_batch)
        obj ps1[NHK_N]={};           //  the kernels with one unknown per column (scalar_kernels), their batch entries
        obj psb1[NHK_N]={};
        obj pb=nullptr;              //  the ring of the parameters of the batches
        void *pmem=nullptr;
        size_t pcap=0, pof=0;
        bool good=false, fast=false, failed=false, spin=true, profile=false;
        double prof[NHK_N]={};
        long profn[NHK_N]={};
        std::string err, fail;
        double gpu=0.0;
    };

    #undef NHF_SEL
}

nhflow_device_backend* nhflow_device_metal_create(std::string &err,int knoz)
{
    nhflow_device_metal *d=new nhflow_device_metal(knoz);
    if(!d->ok())
    {
        err=d->error();
        delete d;
        return nullptr;
    }
    return d;
}

#endif
