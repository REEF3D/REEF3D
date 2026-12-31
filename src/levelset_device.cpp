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

//  The level set on a device (F 49): the queueing common to all devices and
//  the reference device, which runs the kernels of
//  levelset_device_kernels.h in plain loops on the CPU.

#include "levelset_device.h"
#include "levelset_device_kernels.h"

#include <cstdlib>
#include <cstring>
#include <vector>

int lsd_layout::tw() { return LSD_TW; }

void levelset_device::reinit(const lsd_kern::lsd_gp &G, int iters)
{
    //  reini_RK3: frk1 = f + dt L(f),  frk2 = 3/4 f + 1/4 frk1 + 1/4 dt L(frk1),
    //  f = 1/3 f + 2/3 frk2 + 2/3 dt L(frk2)
    const float ca[3] = {0.0f, 0.75f, (float)(1.0 / 3.0)};
    const float cb[3] = {1.0f, 0.25f, (float)(2.0 / 3.0)};
    const int fs[3] = {LSD_F, LSD_F1, LSD_F2};
    const int fo[3] = {LSD_F1, LSD_F2, LSD_F};

    for(int it = 0; it < iters; ++it)
        for(int s = 0; s < 3; ++s)
        {
            lsd_kern::lsd_gp P = G;
            P.a = ca[s];
            P.b = cb[s];
            P.c = cb[s];
            k_reini_stage(P, LSD_F, fs[s], fo[s]);
        }
}

namespace {
class levelset_device_reference final : public levelset_device
{
public:
    ~levelset_device_reference() override
    {
        std::free(own);
    }

    std::string name() const override { return "reference (CPU, single threaded)"; }

    bool build(const lsd_layout &L, void *ext, std::string &err) override
    {
        std::free(own);
        own = nullptr;
        lay = L;
        if(L.n >= 2147483647L)
        {
            err = "grid too large for 32-bit indexing";
            return false;
        }
        if(ext)
        {
            mem = (char *)ext;
            return true;
        }
        own = (char *)std::calloc((size_t)L.bytes, 1);
        if(!own)
        {
            err = "allocation of " + std::to_string(L.bytes) + " bytes failed";
            return false;
        }
        mem = own;
        return true;
    }

    void *base() override { return mem; }

    bool sync(std::string &) override { return true; }

    long memory_bytes() const override { return own ? lay.bytes : 0; }

protected:
    void k_reini_stage(const lsd_kern::lsd_gp &P, int f0, int fs, int fo) override
    {
        const float *F0 = (const float *)arr(f0), *FS = (const float *)arr(fs);
        float *FO = (float *)arr(fo);
        const unsigned char *MK = (const unsigned char *)arr(LSD_MASK);
        const float *TX = (const float *)arr(LSD_TX), *TY = (const float *)arr(LSD_TY), *TZ = (const float *)arr(LSD_TZ);

        for(int i = 0; i < P.nx; ++i)
            for(int j = 0; j < P.ny; ++j)
                for(int k = 0; k < P.nz; ++k)
                    lsd_kern::lsd_reini_stage(P, i, j, k, F0, FS, FO, MK, TX, TY, TZ);
    }

private:
    char *mem = nullptr, *own = nullptr;
};
}  // namespace

levelset_device *levelset_device_create(int kind, std::string &err)
{
    if(kind == 2)
        return new levelset_device_reference();

    if(kind == 1)
    {
#if defined(__APPLE__) && !defined(REEF3D_NO_METAL)
        return levelset_device_metal_create(err);
#else
        err = "the Metal GPU needs macOS";
        return 0;
#endif
    }

    err = "unknown device";
    return 0;
}
