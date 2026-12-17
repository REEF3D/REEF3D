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


#include"cfd_device.h"
#include"cfd_device_kernels.h"
#include <vector>

//  The reference devices of REEF3D::CFD on a device (N 68 2, 3): the kernels of
//  cfd_device_kernels.h in loops on the CPU, on arrays of the precision of the
//  device.

namespace
{

template<class REAL,class PAR> class cfd_device_ref final : public cfd_device
{
public:
    typedef void (*runner)(int,const PAR&,REAL*,const unsigned char*,long,long);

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

    void put(long off,const double *src,long n) override
    {
        REAL *d = F.data()+off;
        for(long m=0;m<n;++m)
        d[m] = REAL(src[m]);
    }

    void get(long off,double *dst,long n) override
    {
        const REAL *s = F.data()+off;
        for(long m=0;m<n;++m)
        dst[m] = double(s[m]);
    }

    unsigned char* bytes() override {return B.data();}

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
};

}

cfd_device* cfd_device::create(int kind,std::string &err)
{
    if(kind==2)
    return new cfd_device_ref<float,cfk32::cfk_par>(&cfk32::cfk_run);

    if(kind==3)
    return new cfd_device_ref<double,cfk64::cfk_par>(&cfk64::cfk_run);

    if(kind==1)
    err = "the Metal GPU is not built for REEF3D::CFD yet (N 68 2 and 3: the reference device)";
    else
    err = "no such device";

    return nullptr;
}
