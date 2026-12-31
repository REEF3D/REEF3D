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

#include "seastate_device.h"
#include "seastate_device_kernels.h"
#include "seastate_dispersion.h"
#include "seastate_grid.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <thread>

namespace {
const double pi = 3.14159265358979323846;
const double grav = seastate_gravity;
const double dia_lambda = 0.25, dia_C = 3.0e7;  // as seastate_source.cpp
const double tail_p = 4.0;

// the reference device (A 759 2): the kernels in loops, the cells shared out to threads
class seastate_device_reference final : public seastate_device
{
public:
    explicit seastate_device_reference(int nt_) : nt(std::max(nt_, 1)) {}

    const char *name() const override { return "reference device (CPU)"; }

    bool setup(const seastate_grid &g, int ns, bool mp_, std::string &err) override
    {
        if(!supported(g, err))
            return false;

        nslot = ns;
        mp = mp_;
        tables(g, &K, fr);
        K.ncell = ns;

        const size_t nb = size_t(ns) * g.nbin;
        vN.assign(nb, 0.0f);
        vk.assign(size_t(ns) * g.nsig, 0.0f);
        vd.assign(ns, 0.0f);
        vc.assign(ns, 0.0f);
        vA.assign(nb, 0.0f);
        vB.assign(nb, 0.0f);
        if(mp)
        {
            vR.assign(nb, 1.0f);
            vSA.assign(nb, 0.0f);
            vSB.assign(nb, 1.0f);
            vNS.assign(nb, -1.0f);
            vSlot.assign(ns, -1);
        }
        W.assign(nt, std::vector<float>(size_t(K.nrow) * K.ndir * (mp ? 6 : 8), 0.0f));

        pN = vN.data();
        pk = vk.data();
        pd = vd.data();
        pA = vA.data();
        pB = vB.data();
        pSA = mp ? vSA.data() : nullptr;
        pSB = mp ? vSB.data() : nullptr;
        pNS = mp ? vNS.data() : nullptr;
        pSlot = mp ? vSlot.data() : nullptr;
        bytes = 4.0 * (double(nb) * (mp ? 7.0 : 3.0) + double(ns) * (g.nsig + 3) + double(nt) * double(W[0].size()));
        return true;
    }

    bool evaluate(int n, std::string &) override
    {
        run(std::min(n, nslot), mp ? 3 : 0);
        ++calls;
        return true;
    }

    bool start(int n, std::string &) override
    {
        if(mp)
            run(std::min(n, nslot), 1);
        return true;
    }

    bool finish(int n, std::string &) override
    {
        if(mp)
        {
            run(std::min(n, nslot), 2);
            ++calls;
        }
        return true;
    }

private:
    // the moments and the DIA of every cell (part 0). A 769 2: the gains and loss rates with ratios 1 (part 1),
    // the ratios and the gains with them (part 2), or both (part 3)
    void run(int n, int part)
    {
        using namespace sdk_kern;
        const auto t0 = std::chrono::steady_clock::now();
        std::atomic<int> next(0);

        auto work = [&](int t)
        {
            sdk_par Kc = K;
            float *w = W[t].data();

            for(;;)
            {
                const int c0 = next.fetch_add(8, std::memory_order_relaxed);
                if(c0 >= n)
                    break;
                const int c1 = std::min(c0 + 8, n);

                for(int c = c0; c < c1; ++c)
                {
                    Kc.cell0 = c;  // a batch of one cell, the scratch array of the thread

                    if(part != 2)
                        sdk_moments(K, c, pN, fr.data(), pk, pd, vc.data());

                    if(!mp)
                    {
                        for(int l = 0; l < K.nrow; ++l)
                            for(int m = 0; m < K.ndir; ++m)
                                sdk_sa_all(Kc, m, l, 0, pN, fr.data(), vc.data(), w);

                        for(int l = 0; l < K.nsig; ++l)
                            for(int m = 0; m < K.ndir; ++m)
                                sdk_gather(Kc, m, l, 0, fr.data(), w, vA.data(), vB.data());
                    }
                    else
                    {
                        for(int l = 0; l < K.nrow; ++l)
                            for(int m = 0; m < K.ndir; ++m)
                                sdk_mp_all(Kc, m, l, 0, pN, fr.data(), vc.data(), w);

                        if(part != 2)
                        {
                            Kc.gonly = 0;
                            for(int l = 0; l < K.nsig; ++l)
                                for(int m = 0; m < K.ndir; ++m)
                                    sdk_mp_gather(Kc, m, l, 0, pN, fr.data(), w, vR.data(), vA.data(), vB.data());
                        }

                        if(part != 1)
                        {
                            for(int l = 0; l < K.nsig; ++l)
                                for(int m = 0; m < K.ndir; ++m)
                                    sdk_mp_ratio(Kc, m, l, 0, pN, vSA.data(), vSB.data(), vA.data(), vB.data(), vSlot.data(), vNS.data(), vR.data());

                            Kc.gonly = 1;
                            for(int l = 0; l < K.nsig; ++l)
                                for(int m = 0; m < K.ndir; ++m)
                                    sdk_mp_gather(Kc, m, l, 0, pN, fr.data(), w, vR.data(), vA.data(), vB.data());
                        }
                    }
                }
            }
        };

        std::vector<std::thread> th;
        for(int t = 1; t < nt && t < n; ++t)
            th.emplace_back(work, t);
        work(0);
        for(auto &x : th)
            x.join();

        seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }

    int nt;
    sdk_kern::sdk_par K;
    std::vector<float> fr, vN, vk, vd, vc, vA, vB, vR, vSA, vSB, vNS;
    std::vector<int> vSlot;
    std::vector<std::vector<float>> W;
};
}  // namespace

seastate_device *seastate_device::create(int type, int nthreads, std::string &err)
{
    if(type == 1)
        return seastate_device_metal_create(err);

    if(type == 2)
        return new seastate_device_reference(nthreads);

    err = "unknown device";
    return nullptr;
}

bool seastate_device::supported(const seastate_grid &g, std::string &why)
{
    if(g.nsig < 2)
    {
        why = "one frequency (no quadruplets)";
        return false;
    }

    if(!g.uniform)
    {
        why = "the directions are not uniform (A 715, A 716)";
        return false;
    }

    sdk_kern::sdk_par K;
    std::vector<float> fr;
    tables(g, &K, fr);

    // periodic directions: an interaction reaches 2 max(idp1, idm1) directions from a bin, wrapped around once
    if(g.periodic && 2 * std::max(K.idp1, K.idm1) > g.ndir)
    {
        why = "too few directions for the offsets of the DIA";
        return false;
    }

    return true;
}

int seastate_device::batch(int nrow, int ndir, int nf, int nslot, double budget)
{
    const double per = double(nrow) * ndir * double(nf) * 4.0;
    return std::max(1, int(std::min(double(nslot), budget / per)));
}

// the interpolation indices and weights of the DIA and the tables per frequency, as the constructor of
// seastate_source (SWAN FAC4WW) and the row constants of seastate_source::dia_mp
void seastate_device::tables(const seastate_grid &g, void *Kv, std::vector<float> &fr)
{
    sdk_kern::sdk_par &K = *static_cast<sdk_kern::sdk_par *>(Kv);
    const double lam = dia_lambda;
    const double lnr = std::log(g.ratio), xis = g.ratio;
    const double lamm2 = (1.0 - lam) * (1.0 - lam), lamp2 = (1.0 + lam) * (1.0 + lam);
    const double delth3 = std::acos((lamm2 * lamm2 + 4.0 - lamp2 * lamp2) / (4.0 * lamm2));
    const double delth4 = std::asin(-std::sin(delth3) * lamm2 / lamp2);

    std::memset(&K, 0, sizeof(K));
    K.nsig = g.nsig;
    K.ndir = g.ndir;
    K.nbin = g.nbin;
    K.per = g.periodic ? 1 : 0;
    K.dal1 = float(1.0 / std::pow(1.0 + lam, 4.0));
    K.dal2 = float(1.0 / std::pow(1.0 - lam, 4.0));
    K.dal3 = float(2.0 / std::pow(1.0 + lam, 4.0) / std::pow(1.0 - lam, 4.0));

    const double cidp = std::fabs(delth4 / g.dtheta);
    K.idp = int(cidp);
    K.idp1 = K.idp + 1;
    const double widp = cidp - double(K.idp), widp1 = 1.0 - widp;

    const double cidm = std::fabs(delth3 / g.dtheta);
    K.idm = int(cidm);
    K.idm1 = K.idm + 1;
    const double widm = cidm - double(K.idm), widm1 = 1.0 - widm;

    K.isp = int(std::log(1.0 + lam) / lnr);
    K.isp1 = K.isp + 1;
    const double wisp = (1.0 + lam - std::pow(xis, K.isp)) / (std::pow(xis, K.isp1) - std::pow(xis, K.isp)), wisp1 = 1.0 - wisp;

    K.ism = int(std::log(1.0 - lam) / lnr);
    K.ism1 = K.ism - 1;
    const double wism = (std::pow(xis, K.ism) - (1.0 - lam)) / (std::pow(xis, K.ism) - std::pow(xis, K.ism1)), wism1 = 1.0 - wism;

    const double awg[8] = {widp * wisp, widp1 * wisp, widp * wisp1, widp1 * wisp1, widm * wism, widm1 * wism, widm * wism1, widm1 * wism1};
    for(int n = 0; n < 8; ++n)
    {
        K.awg[n] = float(awg[n]);
        K.swg[n] = float(awg[n] * awg[n]);
    }

    K.nrow = g.nsig - K.ism1;
    const int lhi = g.nsig - 1 - K.ism1 + K.isp1;
    K.otps = g.nsig;
    K.ors = K.otps + lhi + 1;
    K.oaf = K.ors + g.nsig;
    K.omp = K.oaf + K.nrow;
    fr.assign(size_t(K.omp + 16 * K.nrow), 0.0f);

    const double smax = g.sig[g.nsig - 1], se = smax * std::sqrt(g.ratio);
    const double fachfr = std::pow(g.ratio, -tail_p);

    for(int l = 0; l < g.nsig; ++l)
    {
        fr[l] = float(g.sig[l] * g.dtheta * g.dsig[l]);
        fr[K.ors + l] = float(1.0 / (2.0 * pi * g.sig[l]));
    }

    for(int l = 0; l <= lhi; ++l)
        fr[K.otps + l] = float(l < g.nsig ? 2.0 * pi * g.sig[l] : 2.0 * pi * smax * std::pow(fachfr, double(l - g.nsig + 1)));

    for(int l = 0; l < K.nrow; ++l)
        fr[K.oaf + l] = float(std::pow(g.fmin * std::pow(xis, double(l)), 11.0) * dia_C);

    // A 769 2: the row constants of seastate_source::dia_mp
    const int lr[8] = {K.isp1, K.isp1, K.isp, K.isp, K.ism1, K.ism1, K.ism, K.ism};
    for(int l = 0; l < K.nrow; ++l)
    {
        const bool top = (l >= g.nsig);
        const double wc = top ? 0.0 : g.dsig[l] * g.dtheta;
        const double rsc = top ? 0.0 : 1.0 / (2.0 * pi * g.sig[l]);
        double c[8], h[8], sw = 0.0;

        for(int k = 0; k < 8; ++k)
        {
            const int ls = l + lr[k];
            const bool ok = (ls >= 0 && ls < g.nsig);
            const double rs = ok ? 1.0 / (2.0 * pi * g.sig[ls]) : 0.0;
            c[k] = ok ? awg[k] * rs : 0.0;
            sw += ok ? c[k] * g.dsig[ls] * g.dtheta : 0.0;
            h[k] = (ok && !top) ? rs * g.dsig[ls] * g.dtheta / wc : 0.0;
        }

        const double cg2 = (sw > 0.0 && !top) ? 2.0 * rsc * wc / sw : 0.0;

        for(int k = 0; k < 8; ++k)
        {
            fr[K.omp + 16 * l + k] = float(cg2 * c[k]);
            fr[K.omp + 16 * l + 8 + k] = float(h[k]);
        }
    }

    // the tail of the moments, as factors of el dsig of the last frequency (seastate_source::moments)
    const double wl = g.dsig[g.nsig - 1];
    K.tail_e = float(std::pow(smax, tail_p) * std::pow(se, 1.0 - tail_p) / (tail_p - 1.0) / wl);
    K.tail_k = float(std::pow(smax, tail_p) * smax * std::pow(se, -tail_p) / tail_p / wl);
    K.grav4inv = float(1.0 / (grav * grav * grav * grav));
    K.cs1 = 5.5f;
    K.cs2 = 0.833f;
    K.cs3 = -1.25f;
}
