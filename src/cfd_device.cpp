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


#include"cfd_device.h"
#include"host_threads.h"
#include"cfd_device_kernels.h"
#include <vector>
#include <cstdlib>
#include <cstring>
#include <unistd.h>

//  The reference devices of REEF3D::CFD on a device (N 60 2, 3): the kernels of
//  cfd_device_kernels.h in loops on the CPU, on arrays of the precision of the
//  device.

namespace
{

template<class REAL,class PAR> class cfd_device_ref final : public cfd_device
{
public:
    typedef void (*runner)(int,const PAR&,REAL*,unsigned char*,long,long);

    explicit cfd_device_ref(runner r) : run(r) {}

    std::string name() const override
    {
        return sizeof(REAL)==4 ? "reference (CPU, single precision)" : "reference (CPU, double precision)";
    }

    int precision() const override {return sizeof(REAL)==4 ? 1 : 2;}

    void build(long nreal,long nbyte) override
    {
        F.assign(size_t(nreal),REAL(0));
        B.assign(size_t(nbyte),0);
    }

    bool grow(long nreal,long nbyte,long &rbase,long &bbase) override
    {
        rbase = long(F.size());
        bbase = long(B.size());
        F.resize(F.size()+size_t(nreal>0 ? nreal : 0),REAL(0));
        B.resize(B.size()+size_t(nbyte>0 ? nbyte : 0),0);
        return true;
    }

    void launch_at(int kernel,const cfd_host_par &H,long rbase,long bbase,int) override
    {
        PAR P;
        cfk_par_from<PAR,REAL>(P,H);
        run(kernel,P,F.data()+rbase,B.data()+bbase,0,cfk_items(kernel,H));
    }

    ~cfd_device_ref() override
    {
        std::free(fx);
    }

    unsigned char* fixed(long nbyte) override
    {
        if(fx!=nullptr)
        return nbyte<=fxn ? fx : nullptr;

        const long page = sysconf(_SC_PAGESIZE)>0 ? sysconf(_SC_PAGESIZE) : 16384;
        const long len = ((nbyte>0 ? nbyte : 16)+page-1)/page*page;
        void *m = nullptr;
        if(posix_memalign(&m,size_t(page),size_t(len))!=0)
        return nullptr;
        fx = static_cast<unsigned char*>(m);
        fxn = len;
        std::memset(fx,0,size_t(len));
        return fx;
    }

    void launch_fixed_at(int kernel,const cfd_host_par &H,long rbase,int) override
    {
        if(fx==nullptr)
        return;
        PAR P;
        cfk_par_from<PAR,REAL>(P,H);
        run(kernel,P,F.data()+rbase,fx,0,cfk_items(kernel,H));
    }

    void put(long off,const double *src,long n) override
    {
        REAL *d = F.data()+off;
        host_range(n,[=](long m0,long m1)
        {
            for(long m=m0;m<m1;++m)
            d[m] = REAL(src[m]);
        });
    }

    void get(long off,double *dst,long n) override
    {
        const REAL *s = F.data()+off;
        host_range(n,[=](long m0,long m1)
        {
            for(long m=m0;m<m1;++m)
            dst[m] = double(s[m]);
        });
    }

    void put_list(long off,const int *idx,long n,const double *base) override
    {
        REAL *d = F.data()+off;
        host_range(n,[=](long m0,long m1)
        {
            for(long m=m0;m<m1;++m)
            d[idx[m]] = REAL(base[idx[m]]);
        });
    }

    void get_list(long off,const int *idx,long n,double *base) override
    {
        const REAL *s = F.data()+off;
        host_range(n,[=](long m0,long m1)
        {
            for(long m=m0;m<m1;++m)
            base[idx[m]] = double(s[idx[m]]);
        });
    }

    void get_where(long off,const unsigned char *in,long n,double *base) override
    {
        const REAL *s = F.data()+off;
        host_range(n,[=](long m0,long m1)
        {
            for(long m=m0;m<m1;++m)
            if(in[m])
            base[m] = double(s[m]);
        });
    }
    double largest_where(long off,const unsigned char *in,long n) override {return cfd_host_largest(F.data()+off,in,n);}
    double sum(long off,long n) override
    {
        const REAL *s = F.data()+off;
        double v = 0.0;
        for(long m=0;m<n;++m)
        v += double(s[m]);
        return v;
    }

    unsigned char* bytes() override {return B.data();}
    void* numbers() override {return F.data();}

    void launch(int kernel,const cfd_host_par &H) override
    {
        PAR P;
        cfk_par_from<PAR,REAL>(P,H);
        run(kernel,P,F.data(),B.data(),0,cfk_items(kernel,H));
    }

    bool sync(std::string&) override {return true;}

private:
    runner run;
    std::vector<REAL> F;
    std::vector<unsigned char> B;
    unsigned char *fx = nullptr;      // the fixed block
    long fxn = 0;
};

}

//  a view of the device of the rank: the entries of a scheme from where its blocks start
namespace
{
class cfd_device_view final : public cfd_device
{
public:
    cfd_device_view(cfd_device *r,int n) : root_(r), id(n) {}

    std::string name() const override {return root_->name();}
    int precision() const override {return root_->precision();}

    void build(long nreal,long nbyte) override {root_->grow(nreal,nbyte,rb,bbs);}

    void put(long off,const double *src,long n) override {root_->put(rb+off,src,n);}
    void get(long off,double *dst,long n) override {root_->get(rb+off,dst,n);}
    void put_list(long off,const int *idx,long n,const double *base) override {root_->put_list(rb+off,idx,n,base);}
    void get_list(long off,const int *idx,long n,double *base) override {root_->get_list(rb+off,idx,n,base);}
    void get_where(long off,const unsigned char *in,long n,double *base) override {root_->get_where(rb+off,in,n,base);}
    double largest_where(long off,const unsigned char *in,long n) override {return root_->largest_where(rb+off,in,n);}
    double sum(long off,long n) override {return root_->sum(rb+off,n);}
    unsigned char* bytes() override {return root_->bytes()+bbs;}

    void launch(int kernel,const cfd_host_par &H) override {root_->launch_at(kernel,H,rb,bbs,id);}
    bool sync(std::string &err) override {return root_->sync(err);}
    double gpu_time() const override {return root_->gpu_time_of(id);}

    long view_base() const override {return rb;}
    cfd_device* root() override {return root_;}
    long view_bytes() const override {return bbs;}
    unsigned char* fixed(long nbyte) override {return root_->fixed(nbyte);}
    void launch_fixed(int kernel,const cfd_host_par &H) override {root_->launch_fixed_at(kernel,H,rb,id);}

private:
    cfd_device *root_;
    int id;
    long rb=0, bbs=0;
};
}

bool cfd_device::nowait()
{
    static const bool v = [](){const char *e=getenv("REEF3D_CFD_DEVICE_NOWAIT"); return !(e!=nullptr && e[0]=='0');}();
    return v && !cfd_device_clock::split();
}

cfd_device* cfd_device::shared(int kind,std::string &err)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_SHARED"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || kind<1 || kind>3)
    return create(kind,err);

    // one device per kind for the life of the process; the views count from 1
    static cfd_device *root[4] = {nullptr,nullptr,nullptr,nullptr};
    static int views = 0;

    if(root[kind]==nullptr)
    {
        root[kind] = create(kind,err);

        if(root[kind]==nullptr)
        return nullptr;

        root[kind]->build(0,0);
    }

    return new cfd_device_view(root[kind],++views);
}

cfd_device* cfd_device::create(int kind,std::string &err)
{
    if(kind==2)
    return new cfd_device_ref<float,cfk32::cfk_par>(&cfk32::cfk_run);

    if(kind==3)
    return new cfd_device_ref<double,cfk64::cfk_par>(&cfk64::cfk_run);

    if(kind==1)
    {
#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
    return cfd_device_metal_create(err);
#else
    err = "the Metal GPU needs a build on macOS (N 60 2 and 3: the reference device)";
    return nullptr;
#endif
    }
    else
    err = "no such device";

    return nullptr;
}

#include"lexer.h"
#include<chrono>
#include<cstdlib>
#include<iostream>

bool cfd_device_clock::on()
{
    static const bool v = [](){const char *e=getenv("REEF3D_CFD_DEVICE_TIME"); return e!=nullptr && (e[0]=='1' || e[0]=='2');}();
    return v;
}

bool cfd_device_clock::split()
{
    static const bool v = [](){const char *e=getenv("REEF3D_CFD_DEVICE_TIME"); return e!=nullptr && e[0]=='2';}();
    return v;
}

double cfd_device_clock::now()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

void cfd_device_clock::step(lexer *p,const char *what,const cfd_device *dev)
{
    ++n;

    if(p->mpirank!=0 || p->P12<=0 || p->count%p->P12!=0)
    return;

    const double g = (dev!=nullptr) ? dev->gpu_time() : 0.0;

    std::cout<<"N 60 time "<<what<<": per step "<<(put+run+get+gc+wait)/double(n)<<" s = send "<<put/double(n)
             <<" + kernels "<<run/double(n)<<" + read "<<get/double(n)<<" + ghost cells "<<gc/double(n)
             <<"  (GPU "<<(g-gpu0)/double(n)<<" s)";
    if(wait>0.0)
    std::cout<<" + sums over the ranks "<<wait/double(n);
    std::cout<<std::endl;

    put = run = get = gc = wait = 0.0;
    gpu0 = g;
    n = 0;
}

namespace
{
    const char *stepname[cfd_step_clock::N] = {"wave generation", "level set solver", "turbulence", "heat, concentration, sediment",
        "relaxation zones", "density and viscosity", "particles and air pockets", "step begin", "momentum", "projection",
        "level set transport", "level set finish", "stage end", "momentum step of another scheme", "time saves", "time step",
        "output", "reinitialisation"};
    double stept[cfd_step_clock::N] = {};
    double stept0 = 0.0;
    long stepn = 0;
}

void cfd_step_clock::start()
{
    if(cfd_device_clock::on())
    stept0 = cfd_device_clock::now();
}

void cfd_step_clock::lap(int k)
{
    if(!cfd_device_clock::on())
    return;

    const double t = cfd_device_clock::now();
    stept[k] += t-stept0;
    stept0 = t;
}

void cfd_step_clock::step(lexer *p)
{
    if(!cfd_device_clock::on())
    return;

    ++stepn;

    if(p->mpirank!=0 || p->P12<=0 || p->count%p->P12!=0)
    return;

    double sum = 0.0;
    for(int k=0;k<N;++k)
    sum += stept[k];

    std::cout<<"N 60 time step: per step "<<sum/double(stepn)<<" s =";
    bool first = true;
    for(int k=0;k<N;++k)
    if(stept[k]/double(stepn)>=1.0e-5)
    {
    std::cout<<(first ? " " : " + ")<<stepname[k]<<" "<<stept[k]/double(stepn);
    first = false;
    }
    std::cout<<std::endl;

    for(int k=0;k<N;++k)
    stept[k] = 0.0;
    stepn = 0;
}

void cfd_shell_lists(const std::vector<unsigned char> &in,long nx,long ny,long nz,long j0,int rin,int rout,
                     std::vector<int> &pull,std::vector<int> &push)
{
    const long ncell = nx*ny*nz;
    const long st[3] = {ny*nz, nz, 1};
    const long nn[3] = {nx, ny, nz};

    // the spread of a mask by r cells in every direction of the grid, direction by direction
    auto spread = [&](const std::vector<unsigned char> &src,int r)
    {
        std::vector<unsigned char> m = src, t;

        for(int d=0;d<3;++d)
        {
            if(d==1 && j0>=0)
            continue;

            t = m;
            for(long n=0;n<ncell;++n)
            if(m[n])
            {
                const long c = (n/st[d])%nn[d];

                for(int q=-r;q<=r;++q)
                if(c+q>=0 && c+q<nn[d])
                t[n+q*st[d]] = 1;
            }
            m.swap(t);
        }

        return m;
    };

    std::vector<unsigned char> out(size_t(ncell),0);
    for(long n=0;n<ncell;++n)
    out[n] = in[n] ? 0 : 1;

    const std::vector<unsigned char> nearin = spread(in,rout);
    const std::vector<unsigned char> nearout = spread(out,rin);

    pull.clear();
    push.clear();

    for(long n=0;n<ncell;++n)
    {
        if(j0>=0 && (n/nz)%ny!=j0)
        continue;

        if(in[n] && nearout[n])
        pull.push_back(int(n));

        if(!in[n] && nearin[n])
        push.push_back(int(n));
    }
}
