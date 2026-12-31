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
--------------------------------------------------------------------
Parts of this file are C++ translations of routines of SWAN 41.51:
FAC4WW and SWSNL1 (DIA quadruplets), FAC3WW and SWLTA (LTA triads), SWIND5
(Yan wind input) and SWCAP with IWCAP 7 (van der Westhuysen whitecapping),
SSURF (Newton linearisation of the Battjes-Janssen dissipation),
SINTGRL (maximum energy with Battjes-Janssen breaking) and SVEG
(vegetation, one layer).

  SWAN (Simulating WAves Nearshore); a third generation wave model
  Copyright (C) 1993-2024  Delft University of Technology

  SWAN is free software: you can redistribute it and/or modify it
  under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.
--------------------------------------------------------------------*/

#include "seastate_source.h"
#include "met_drag.h"
#include "seastate_dispersion.h"
#include "seastate_grid.h"
#include <algorithm>
#include <cmath>

namespace {
const double pi = 3.14159265358979323846;
const double tail_p = 4.0;               // spectral tail E ~ sig^-4 (SWAN PWTAIL(1))
const double rho_ratio = 1.28 / 1025.0;  // rho_air/rho_water (SWAN PWIND(9))
const double dia_lambda = 0.25, dia_C = 3.0e7;
const double dia_cs1 = 5.5, dia_cs2 = 0.833, dia_cs3 = -1.25;
const double wc_cds = 2.36e-5, wc_stpm = 3.02e-3;
}  // namespace

seastate_source::seastate_source(const seastate_grid &grid, const seastate_source_param &p) : g(grid), prm(p)
{
    nsig = g.nsig;
    ndir = g.ndir;
    nbin = g.nbin;
    lnr = std::log(g.ratio);

    S.assign(nbin, 0.0);
    L.assign(nbin, 0.0);
    rsg.resize(nsig);
    for(int l = 0; l < nsig; ++l)
        rsg[l] = 1.0 / (2.0 * pi * g.sig[l]);
    // A 769 2 with A 732 1, 2 (flmax): FLMAX = (alpha/pi)/((2 pi)^4/g^2 f^5) of F(f,theta), as N = F/(2 pi sig), as
    // seastate_st4
    nmaxk.assign(nsig, 0.0);
    if(prm.flmax > 0.0)
        for(int l = 0; l < nsig; ++l)
            nmaxk[l] = (prm.flmax / pi) / (std::pow(2.0 * pi, 4.0) / (seastate_gravity * seastate_gravity) * std::pow(g.f[l], 5.0)) / (2.0 * pi * g.sig[l]);
    dNmax.assign(nsig, 0.0);
    EL.assign(nsig, 0.0);
    VE.assign(nsig, 0.0);
    VS.assign(nsig, 0.0);
    VQ.assign(nsig, 0.0);
    TQ.assign(nsig, 0.0);
    row.assign(nsig, 0.0);

    if(prm.st4)
        st4s.init(g, prm.st4p, seastate_gravity);

    // powers of the spectral tail (moments, cap, DIA), once
    {
        const double smax = g.sig[nsig - 1];
        const double se = smax * std::sqrt(g.ratio);
        pw_smax = std::pow(smax, tail_p);
        pw_se0 = std::pow(se, -tail_p);
        pw_se1 = std::pow(se, 1.0 - tail_p);
        pw_se2 = std::pow(se, 2.0 - tail_p);
        pw_fachfr = std::pow(g.ratio, -tail_p);
    }

    // single-frequency grid (surfbeat): no DIA and no triads, so no frequency interpolation
    if(nsig < 2)
        return;

    // DIA interpolation (SWAN FAC4WW)
    const double lamm2 = (1.0 - dia_lambda) * (1.0 - dia_lambda);
    const double lamp2 = (1.0 + dia_lambda) * (1.0 + dia_lambda);
    const double delth3 = std::acos((lamm2 * lamm2 + 4.0 - lamp2 * lamp2) / (4.0 * lamm2));
    const double delth4 = std::asin(-std::sin(delth3) * lamm2 / lamp2);

    dal1 = 1.0 / std::pow(1.0 + dia_lambda, 4.0);
    dal2 = 1.0 / std::pow(1.0 - dia_lambda, 4.0);
    dal3 = 2.0 * dal1 * dal2;

    const double cidp = std::fabs(delth4 / g.dtheta);
    idp = int(cidp);
    idp1 = idp + 1;
    const double widp = cidp - double(idp), widp1 = 1.0 - widp;

    const double cidm = std::fabs(delth3 / g.dtheta);
    idm = int(cidm);
    idm1 = idm + 1;
    const double widm = cidm - double(idm), widm1 = 1.0 - widm;

    const double xis = g.ratio;

    isp = int(std::log(1.0 + dia_lambda) / lnr);
    isp1 = isp + 1;
    const double wisp = (1.0 + dia_lambda - std::pow(xis, isp)) / (std::pow(xis, isp1) - std::pow(xis, isp)), wisp1 = 1.0 - wisp;

    ism = int(std::log(1.0 - dia_lambda) / lnr);
    ism1 = ism - 1;
    const double wism = (std::pow(xis, ism) - (1.0 - dia_lambda)) / (std::pow(xis, ism) - std::pow(xis, ism1)), wism1 = 1.0 - wism;

    awg[0] = widp * wisp;
    awg[1] = widp1 * wisp;
    awg[2] = widp * wisp1;
    awg[3] = widp1 * wisp1;
    awg[4] = widm * wism;
    awg[5] = widm1 * wism;
    awg[6] = widm * wism1;
    awg[7] = widm1 * wism1;

    // E(f,theta) for l = ism1 .. nsig-1-ism1+isp1 (zero below the grid, sig^-4 tail above)
    // (directions continued periodically: UE by 2 dpad, SA1/SA2 by dpad on both sides)
    dpad = std::max(idp1, idm1);
    uw = ndir + 4 * dpad;
    sw = ndir + 2 * dpad;
    uoff = -ism1;
    ulen = nsig - 1 - ism1 + isp1 + uoff + 1;
    UE.assign(size_t(ulen) * uw, 0.0);

    // SA1, SA2 for l = -isp1 .. nsig-1-ism1 (zero for l < 0)
    soff = isp1;
    slen = nsig - 1 - ism1 + soff + 1;
    SA1.assign(size_t(slen) * sw, 0.0);
    SA2.assign(size_t(slen) * sw, 0.0);
    DA1C = DA1P = DA1M = DA2C = DA2P = DA2M = SA1;

    af11.assign(nsig - ism1, 0.0);
    for(int l = 0; l < nsig - ism1; ++l)
        af11[l] = std::pow(g.fmin * std::pow(xis, double(l)), 11.0);

    // LTA interpolation at sig/2 (tsm, tsm1) and 2 sig (tsp, tsp1) (SWAN FAC3WW)
    tsm = int(std::log(0.5) / lnr);
    tsm1 = tsm - 1;
    twm = (std::pow(xis, tsm) - 0.5) / (std::pow(xis, tsm) - std::pow(xis, tsm1));
    twm1 = 1.0 - twm;

    tsp = int(std::log(2.0) / lnr);
    tsp1 = tsp + 1;
    twp = (2.0 - std::pow(xis, tsp)) / (std::pow(xis, tsp1) - std::pow(xis, tsp));
    twp1 = 1.0 - twp;

    SAL.assign(nsig + tsp1 + 1, 0.0);
}

double seastate_source::ustar_wu(double U10)
{
    const double cd = (U10 > 7.5) ? (0.8 + 0.065 * U10) * 1.0e-3 : 1.2875e-3;
    return std::sqrt(cd) * U10;
}

double seastate_source::ustar_of(double U10) const
{
    if(prm.drag == 0)
        return ustar_wu(U10);

    return std::sqrt(met_drag(prm.drag, U10, prm.drag_cap, prm.drag_floor)) * U10;
}

double seastate_source::Qb_bj(double Hrms, double Hm)
{
    const double b = (Hm > 0.0 && Hrms >= 0.0) ? Hrms / Hm : 0.0;

    if(b <= 0.2)
        return 0.0;

    if(b >= 1.0)
        return 1.0;

    const double q0 = (b <= 0.5) ? 0.0 : (2.0 * b - 1.0) * (2.0 * b - 1.0);
    const double b2 = b * b;
    const double z = std::exp((q0 - 1.0) / b2);

    return q0 - b2 * (q0 - z) / (b2 - z);
}

void seastate_source::moments(const float *N, double depth, const float *k)
{
    double etot = 0.0, actot = 0.0, etot1 = 0.0, edrk = 0.0, emax = 0.0;

    // row sums: from cap() on the same spectrum, else here
    if(!rows_ready)
        rows(N);
    rows_ready = false;

    for(int l = 0; l < nsig; ++l)
    {
        double el = row[l];

        el *= g.sig[l] * g.dtheta;  // E(sig) [m^2 s/rad]

        const double ds = g.dsig[l];
        etot += el * ds;
        actot += el / g.sig[l] * ds;
        etot1 += el * g.sig[l] * ds;
        edrk += el / std::sqrt(std::max(double(k[l]), 1.0e-12)) * ds;

        if(l == nsig - 1)
            emax = el;
    }

    // tail E = emax (sig/sigmax)^-4 above the upper edge of the last bin (not for a single-frequency grid)
    if(nsig > 1)
    {
        const double smax = g.sig[nsig - 1];
        const double se = smax * std::sqrt(g.ratio);
        const double a = emax * pw_smax;
        const double kmax = std::max(double(k[nsig - 1]), 1.0e-12);

        etot += a * pw_se1 / (tail_p - 1.0);
        actot += a * pw_se0 / tail_p;
        etot1 += a * pw_se2 / (tail_p - 2.0);
        edrk += a * smax / std::sqrt(kmax) * pw_se0 / tail_p;
    }

    Etot = etot;
    Hs = 0.0;
    sigm01 = sigm_10 = km_wam = ursell = Qb = 0.0;

    if(etot <= 0.0)
        return;

    Hs = 4.0 * std::sqrt(etot);
    sigm01 = etot1 / etot;
    sigm_10 = etot / actot;
    km_wam = (etot / edrk) * (etot / edrk);

    if(depth > 0.0)
        ursell = seastate_gravity * Hs / (2.0 * std::sqrt(2.0) * sigm01 * sigm01 * depth * depth);
}

// sum of n values, eight partial sums (vectorised)
static inline double rowsum(const float *v, int n)
{
    double s[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int m = 0;

    for(; m + 8 <= n; m += 8)
        for(int k = 0; k < 8; ++k)
            s[k] += double(v[m + k]);

    for(; m < n; ++m)
        s[0] += double(v[m]);

    return ((s[0] + s[1]) + (s[2] + s[3])) + ((s[4] + s[5]) + (s[6] + s[7]));
}

// sums over the directions per frequency of N (rows), kept for the next moments() of the same spectrum
void seastate_source::rows(const float *N) const
{
    if(g.uniform)
        for(int l = 0; l < nsig; ++l)
            row[l] = rowsum(N + g.bin(l, 0), ndir);
    else
        for(int l = 0; l < nsig; ++l)
        {
            // fine direction sector (A 715): N dth/dtheta
            const float *Nl = N + g.bin(l, 0);
            double s = 0.0;
            for(int m = 0; m < ndir; ++m)
                s += double(Nl[m]) * g.wth[m];
            row[l] = s;
        }
    rows_ready = true;
}

bool seastate_source::cap(float *N, double depth) const
{
    if(!prm.emax || !prm.breaking || prm.breaking_model != 1 || !(depth > 0.0))
        return false;

    // total energy with the sig^-4 tail, as moments
    double etot = 0.0, elast = 0.0;

    if(!rows_ready)
        rows(N);

    for(int l = 0; l < nsig; ++l)
    {
        double el = row[l];

        el *= g.sig[l] * g.dtheta;
        etot += el * g.dsig[l];

        if(l == nsig - 1)
            elast = el;
    }

    if(nsig > 1)
    {
        const double smax = g.sig[nsig - 1];
        const double se = smax * std::sqrt(g.ratio);
        etot += elast * pw_smax * pw_se1 / (tail_p - 1.0);
    }

    const double hm = prm.gamma * depth;
    const double emax = 0.25 * hm * hm;

    if(!(etot > emax))
        return false;

    const float f = float(emax / etot);

    for(int b = 0; b < nbin; ++b)
        N[b] *= f;

    for(int l = 0; l < nsig; ++l)
        row[l] *= double(f);

    return true;
}

// the test of cap() alone, with the same sums
bool seastate_source::cap_needed(const float *N, double depth) const
{
    if(!prm.emax || !prm.breaking || prm.breaking_model != 1 || !(depth > 0.0))
        return false;

    double etot = 0.0, elast = 0.0;

    if(!rows_ready)
        rows(N);

    for(int l = 0; l < nsig; ++l)
    {
        double el = row[l];

        el *= g.sig[l] * g.dtheta;
        etot += el * g.dsig[l];

        if(l == nsig - 1)
            elast = el;
    }

    if(nsig > 1)
    {
        const double smax = g.sig[nsig - 1];
        const double se = smax * std::sqrt(g.ratio);
        etot += elast * pw_smax * pw_se1 / (tail_p - 1.0);
    }

    const double hm = prm.gamma * depth;
    const double emax = 0.25 * hm * hm;

    return etot > emax;
}

void seastate_source::limits(const float *k, const float *cg)
{
    // as in compute: gamma alpha_PM/(2 sig k^3 c_g); A 769 1 from u* f_ref of the kept evaluation (take_hj)
    if(prm.komen && prm.limiter > 0.0 && prm.limiter_type == 1)
        hj_limits(0, nsig - 1);
    else if(prm.komen && prm.limiter > 0.0)
        for(int l = 0; l < nsig; ++l)
        {
            const double kl = std::max(double(k[l]), 1.0e-12);
            dNmax[l] = prm.limiter * 0.0081 / (2.0 * g.sig[l] * kl * kl * kl * std::max(double(cg[l]), 1.0e-12));
        }
}

// A 769 1: Hersbach and Janssen (1999), as ecWAM: |dF| <= 5e-7 g f^-4 u* f_ref dt, F = 2 pi sig N (hjs = u* f_ref)
void seastate_source::hj_limits(int la, int lb)
{
    const double grav = seastate_gravity, zpi = 2.0 * 3.14159265358979323846;
    for(int l = la; l <= lb; ++l)
    {
        const double f = g.sig[l] / zpi;
        dNmax[l] = 5.0e-7 * grav / (f * f * f * f) * hjs * prm.limiter_dt / (zpi * g.sig[l]);
    }
}

void seastate_source::compute(const float *N, double depth, const float *k, const float *cg, double *P, double *D, int ma, int mb, int la, int lb)
{
    if(prm.st4)
        st4s.untake();

    moments(N, depth, k);

    wa = ma;
    wb = (mb < 0) ? ndir - 1 : mb;
    fa = la;
    fb = (lb < 0) ? nsig - 1 : lb;

    for(int l = fa; l <= fb; ++l)
        for(int m = wa; m <= wb; ++m)
        {
            const int b = g.bin(l, m);
            P[b] = D[b] = S[b] = L[b] = 0.0;
        }

    const double grav = seastate_gravity;

    // action density limiter: gamma alpha_PM/(2 sig k^3 c_g) (A 769 1: at the end, from u*)
    hjs = 0.0;
    if(prm.komen && prm.limiter > 0.0 && prm.limiter_type == 0)
        for(int l = fa; l <= fb; ++l)
        {
            const double kl = std::max(double(k[l]), 1.0e-12);
            dNmax[l] = prm.limiter * 0.0081 / (2.0 * g.sig[l] * kl * kl * kl * std::max(double(cg[l]), 1.0e-12));
        }

    // wind input
    ustar = 0.0;

    if(prm.wind && prm.U10 > 0.0)
    {
        // ST4: u* from the stress balance with the wave stress of the spectrum (the fixed point), else the drag law of the wind (ustar_of)
        if(prm.st4)
        {
            st4s.wind(N, row.data(), k, cg, prm.U10, prm.wdir, frozen);
            ustar = st4s.ust;
            st4s.add(N, k, cg, fa, fb, wa, wb, P, D);
        }
        else
            ustar = ustar_of(prm.U10);

        const double cw = std::cos(prm.wdir), sw = std::sin(prm.wdir);
        const double spm = grav / (28.0 * ustar);
        const double ta = prm.Alin / (grav * grav * 2.0 * pi);

        for(int l = fa; l <= fb; ++l)
        {
            const double sig = g.sig[l];
            const double argu = std::min(2.0, spm / sig);
            const double filter = std::exp(-argu * argu * argu * argu);
            const double freq = sig / (2.0 * pi);
            const double reduc = (freq > 1.0) ? 1.0 / (freq * freq * freq) : 1.0;
            const double cinv = double(k[l]) / sig;

            for(int m = wa; m <= wb; ++m)
            {
                const int b = g.bin(l, m);
                const double cosdif = g.costh[m] * cw + g.sinth[m] * sw;

                // linear growth
                if(prm.Alin > 0.0 && cosdif > 0.0 && sig >= 0.7 * spm)
                {
                    const double t = ustar * cosdif;
                    P[b] += reduc * ta / sig * t * t * t * t * filter;
                }

                // exponential growth: Snyder et al. (1981) as Komen et al. (1984), or Yan (1987) as adapted by
                // van der Westhuysen et al. (2007) (SWAN SWIND5 with IWCAP 7)
                if(prm.komen && !prm.westh && !prm.st4)
                    P[b] += std::max(0.0, 0.25 * rho_ratio * (28.0 * ustar * cinv * cosdif - 1.0)) * sig * double(N[b]);
                if(prm.westh)
                {
                    const double us = ustar * cinv;
                    const double yan = (0.04 * us * us + 0.00552 * us + 0.000052) * cosdif - 0.000302;
                    P[b] += std::max(0.0, yan * sig) * double(N[b]);
                }
            }
        }
    }

    if(Etot > 0.0)
    {
        // whitecapping (van der Westhuysen et al. 2007, SWAN SWCAP with IWCAP 7): saturation-based breaking
        // dissipation weighted with f_br, the rest non-breaking (Komen type, Cds 3.0e-5, delta 0)
        if(prm.westh && km_wam > 0.0)
        {
            const double stp = km_wam * std::sqrt(Etot) / std::sqrt(3.02e-3);
            const double ck = 3.0e-5 * stp * stp * stp * stp;

            for(int l = fa; l <= fb; ++l)
            {
                const double sig = g.sig[l], kl = double(k[l]);
                const double El = row[l] * sig * g.dtheta;           // E(sig) [m^2 s/rad]
                const double B = double(cg[l]) * kl * kl * kl * El;  // saturation spectrum
                const double fbr = 0.5 * (1.0 + std::tanh(10.0 * (std::sqrt(B / prm.br) - 1.0)));
                const double pp = 3.0 + std::tanh(25.76 * (ustar * kl / sig - 0.1));
                const double fac1 = std::pow(B / prm.br, 0.5 * pp), fac2 = std::sqrt(seastate_gravity * kl);
                const double wb_ = fbr * prm.cds2 * fac1 * std::pow(fac2 / sig, 0.5 * pp - 1.0) * fac2, wn = (1.0 - fbr) * ck * sigm_10 * (kl / km_wam);
                const double w = wb_ + wn;

                // Phase 25 (wc_newton): the derivative of w N along N of the row, w + dw/dlnN: the breaking part of degree
                // 1 + pp/2 in N (B ~ N) with the switch f_br (its derivative B dfbr/dB), the non-breaking part of degree 3
                // (ck ~ E^2) less the switch; wq = dw/dlnN >= 0
                double wq = 0.0;
                if(prm.wc_newton)
                {
                    const double th = std::tanh(10.0 * (std::sqrt(B / prm.br) - 1.0));
                    const double bdf = 2.5 * (1.0 - th * th) * std::sqrt(B / prm.br);
                    const double base = (fbr > 0.0) ? wb_ / fbr : 0.0;  // fbr cds2 (B/Br)^(pp/2) ... / fbr
                    wq = std::max(0.0, 0.5 * pp * wb_ + bdf * base + 2.0 * wn - ((1.0 - fbr) > 0.0 ? bdf * wn / (1.0 - fbr) : 0.0));
                }
                for(int m = wa; m <= wb; ++m)
                {
                    const int b = g.bin(l, m);
                    D[b] += w + wq;
                    P[b] += wq * double(N[b]);
                }
            }
        }

        // whitecapping (Komen)
        if(prm.komen && !prm.westh && !prm.st4 && km_wam > 0.0)
        {
            const double stp = km_wam * std::sqrt(Etot) / std::sqrt(wc_stpm);
            const double ck = wc_cds * stp * stp * stp * stp;

            for(int l = fa; l <= fb; ++l)
            {
                const double r = double(k[l]) / km_wam;
                const double w = ck * r * sigm_10 * r;

                // Phase 25 (wc_newton): S = -w N is of degree 3 in N (w ~ E^2); the diagonal of its derivative for the
                // spectrum scaled as a whole, -3 w, in D, the difference to -w N in P (the same S at N)
                if(prm.wc_newton)
                    for(int m = wa; m <= wb; ++m)
                    {
                        const int b = g.bin(l, m);
                        D[b] += 3.0 * w;
                        P[b] += 2.0 * w * double(N[b]);
                    }
                else
                    for(int m = wa; m <= wb; ++m)
                        D[g.bin(l, m)] += w;
            }
        }

        // depth-induced breaking, Roelvink (1993) for the wave groups of the surfbeat mode (XBeach 'roelvink2'):
        // Qb = 1 - exp(-(H/(gamma h))^n), D/E = 2 alpha f_rep Qb H/h, H = sqrt(8 E) of the instantaneous group
        brk_rate = 0.0;

        if(prm.breaking && prm.breaking_model == 2 && depth > 0.0)
        {
            const double H = std::sqrt(8.0 * Etot);
            const double arg = std::pow(H / (prm.gamma * depth), prm.nroel);

            Qb = std::min(1.0, 1.0 - std::exp(-std::min(arg, 100.0)));
            brk_rate = 2.0 * prm.alpha * g.f[0] * Qb * H / depth;

            for(int l = fa; l <= fb; ++l)
                for(int m = wa; m <= wb; ++m)
                    D[g.bin(l, m)] += brk_rate;
        }

        // depth-induced breaking (Battjes-Janssen)
        if(prm.breaking && prm.breaking_model == 1 && depth > 0.0)
        {
            const double Hm = prm.gamma * depth;
            const double bb = 8.0 * Etot / (Hm * Hm);

            Qb = Qb_bj(std::sqrt(8.0 * Etot), Hm);

            const double ws = (bb < 1.0) ? prm.alpha / pi * Qb * sigm01 / bb : prm.alpha / pi * sigm01;

            // Newton linearisation of -ws(E) N around the latest spectrum (SWAN SSURF, SbrD):
            // P += sbrd N, D += ws + sbrd with sbrd = ws (1 - Qb)/(bb - Qb) >= 0
            const double sbrd = (bb < 1.0 && bb - Qb > 1.0e-12) ? ws * (1.0 - Qb) / (bb - Qb) : 0.0;

            for(int l = fa; l <= fb; ++l)
                for(int m = wa; m <= wb; ++m)
                {
                    const int b = g.bin(l, m);
                    D[b] += ws + sbrd;
                    P[b] += sbrd * double(N[b]);
                }
        }

        // A 759: the quadruplets of the cell from the device (their transfers and diagonal derivative), else here
        if(prm.dia && xdia)
        {
            if(xS != nullptr)
                for(int l = fa; l <= fb; ++l)
                    for(int m = wa; m <= wb; ++m)
                    {
                        const int b = g.bin(l, m);
                        S[b] += double(xS[b]);
                        L[b] += double(xL[b]);
                    }
        }
        else if(prm.dia)
            dia(N, depth);

        if(prm.triads)
            lta(N, depth, k, cg);
    }

    // bottom friction (JONSWAP)
    if(prm.friction && depth > 0.0)
        for(int l = fa; l <= fb; ++l)
        {
            const double kd = std::min(30.0, double(k[l]) * depth);
            const double s = g.sig[l] / std::sinh(kd);
            const double w = prm.Cb / (grav * grav) * s * s;

            for(int m = wa; m <= wb; ++m)
                D[g.bin(l, m)] += w;
        }

    // vegetation (SWAN SVEG, one layer)
    if(prm.vegetation > 0 && depth > 0.0 && prm.vn > 0.0 && prm.vh > 0.0 && Etot > 0.0)
        vegetation(N, depth, k, D);

    split(N, P, D);

    // ST4 without wind (or calm): the whitecapping alone
    if(prm.st4 && !(prm.wind && prm.U10 > 0.0) && Etot > 0.0)
    {
        st4s.calm();
        st4s.add(N, k, cg, fa, fb, wa, wb, P, D);
    }

    // A 769 1: the limiter of Hersbach and Janssen from u* and the reference frequency of this compute
    if(prm.komen && prm.limiter > 0.0 && prm.limiter_type == 1)
    {
        const double zpi = 2.0 * 3.14159265358979323846;
        const double fref = prm.st4 ? std::max(st4s.fm, st4s.fmws) : sigm_10 / zpi;
        hjs = (ustar > 0.0 && fref > 0.0) ? ustar * fref : 0.0;
        hj_limits(fa, fb);
    }

    if(prm.st4)
        st4s.unlag();
}

void seastate_source::project(float *N, const float *k, const float *cg, int ma, int mb) const
{
    if(prm.st4 && prm.wind && prm.U10 > 0.0)
        st4s.project(N, k, cg, ma, mb);
}

void seastate_source::vegetation(const float *N, double depth, const float *k, double *D)
{
    const double grav = seastate_gravity;
    const double cdn = prm.vcd * prm.vd * prm.vn;

    // Dalrymple et al. (1984), Suzuki et al. (2011): IVEG 1
    if(prm.vegetation == 1)
    {
        if(!(km_wam > 0.0) || !(sigm01 > 0.0))
            return;

        const double kd = km_wam * depth;
        if(kd > 10.0)
            return;

        const double ch = std::cosh(kd);
        const double c = 3.0 * km_wam * ch * ch * ch;
        const double kos = km_wam / sigm01;
        const double sv1 = std::sqrt(2.0 / pi) * grav * grav * kos * kos * kos * std::sqrt(Etot) / c;
        const double sh = std::sinh(km_wam * std::min(prm.vh, depth));
        const double sv = sv1 * cdn * (sh * sh * sh + 3.0 * sh);

        for(int l = fa; l <= fb; ++l)
            for(int m = wa; m <= wb; ++m)
                D[g.bin(l, m)] += sv;

        return;
    }

    // Jacobsen et al. (2019): IVEG 2, Simpson over the height of the canopy (20 intervals)
    const int nip = 20;
    const double sv1 = std::sqrt(2.0 / pi) / grav * cdn;
    const double dz = std::min(prm.vh, depth) / double(nip);

    // energy per frequency E(sig) dsig
    for(int l = 0; l < nsig; ++l)
    {
        double s = 0.0;
        const float *Nl = N + g.bin(l, 0);
        for(int m = 0; m < ndir; ++m)
            s += double(Nl[m]) * g.wth[m];
        VE[l] = s * g.sig[l] * g.dsig[l] * g.dtheta;
    }

    std::vector<double> &sv = VS;
    std::fill(sv.begin(), sv.end(), 0.0);

    for(int ik = 0; ik <= nip; ++ik)
    {
        const double zh = dz * double(ik);
        double mu = 0.0;

        for(int l = 0; l < nsig; ++l)
        {
            const double kl = double(k[l]), kd = kl * depth;
            const double fdd = (kd < 20.0) ? g.sig[l] * std::cosh(kl * zh) / std::sinh(kd) : g.sig[l] * std::exp(kl * (zh - depth));
            VQ[l] = fdd * fdd;
            mu += VQ[l] * VE[l];
        }

        const double w = (ik == 0 || ik == nip) ? 1.0 / 3.0 : ((ik % 2 == 0) ? 2.0 / 3.0 : 4.0 / 3.0);
        const double smu = std::sqrt(mu);

        for(int l = 0; l < nsig; ++l)
            sv[l] += w * VQ[l] * smu;
    }

    for(int l = fa; l <= fb; ++l)
    {
        const double v = sv1 * sv[l] * dz;
        for(int m = wa; m <= wb; ++m)
            D[g.bin(l, m)] += v;
    }
}

void seastate_source::split(const float *N, double *P, double *D)
{
    for(int l = fa; l <= fb; ++l)
    {
        const int b0 = g.bin(l, wa), nw = wb - wa + 1;
        const float *Nl = N + b0;
        const double *Sl = S.data() + b0, *Ll = L.data() + b0;
        double *Pl = P + b0, *Dl = D + b0;

#pragma GCC ivdep
        for(int n = 0; n < nw; ++n)
        {
            const double s = Sl[n], lv = Ll[n], v = double(Nl[n]);
            const double neg = (s < 0.0 && v > 0.0) ? -s / (v > 0.0 ? v : 1.0) : 0.0;
            const double ln = lv < 0.0 ? lv : 0.0;

            Pl[n] += (s > 0.0 ? s : 0.0) - ln * v;
            Dl[n] += neg - ln;
        }
    }
}

void seastate_source::quadruplets(const float *N, double depth, const float *k, double *Sout, double *dSdN)
{
    moments(N, depth, k);
    wa = 0;
    wb = ndir - 1;
    fa = 0;
    fb = nsig - 1;
    std::fill(S.begin(), S.end(), 0.0);
    std::fill(L.begin(), L.end(), 0.0);

    if(Etot > 0.0)
        dia(N, depth);

    std::copy(S.begin(), S.end(), Sout);

    if(dSdN != nullptr)
        std::copy(L.begin(), L.end(), dSdN);
}

void seastate_source::triads(const float *N, double depth, const float *k, const float *cg, double *Sout)
{
    moments(N, depth, k);
    wa = 0;
    wb = ndir - 1;
    fa = 0;
    fb = nsig - 1;
    std::fill(S.begin(), S.end(), 0.0);

    if(Etot > 0.0)
        lta(N, depth, k, cg);

    std::copy(S.begin(), S.end(), Sout);
}

// DIA (SWAN SWSNL1): S(f,theta) for E(f,theta) = 2 pi sig N, converted to dN/dt
//
// Only what the transfers into the window wa..wb, fa..fb need is computed: the interaction terms SA1,
// SA2 and their derivatives for the directions wa-dpad .. wb+dpad and the frequencies fa-isp1 .. fb-ism1.
// The directions are continued periodically in UE and SA (no index wrapping), so the loops are
// contiguous and vectorised. Every value is computed with the same operations as before: the results are
// bitwise those of the full computation.
void seastate_source::dia(const float *N, double depth)
{
    const double grav = seastate_gravity;
    const double fachfr = pw_fachfr;
    const int lhi = nsig - 1 - ism1 + isp1;  // last row of UE
    const int shi = nsig - 1 - ism1;         // last row of SA

    // rows and directions of SA needed by the transfers of the window
    const int l0 = std::max(0, fa - isp1), l1 = std::min(shi, fb - ism1);
    const int m0 = wa - dpad, m1 = wb + dpad;

    // E for the rows and directions that these SA read (Phase 15: before, every row and direction of the spectrum in
    // every call; the same values): rows l0+ism1 .. l1+isp1, directions m0-dpad .. m1+dpad, continued periodically or
    // (compact sector, A 717) zero beyond the ends; above the grid the sig^-4 tail of the row below
    const int ua = std::max(ism1, l0 + ism1), ub = std::min(lhi, l1 + isp1);
    const bool per = g.periodic;
    // Phase 21b: on a compact sector (A 717, not periodic) E and SA beyond the ends of the sector are zero: they keep the
    // zeros of the allocation and are neither filled nor computed (the same values)
    const int ma = per ? std::max(m0 - dpad, -2 * dpad) : std::max(m0 - dpad, 0);
    const int mb = per ? std::min(m1 + dpad, ndir + 2 * dpad - 1) : std::min(m1 + dpad, ndir - 1);
    const int s0 = per ? m0 : std::max(m0, 0), s1 = per ? m1 : std::min(m1, ndir - 1), ns = s1 - s0 + 1;

    for(int l = ua; l <= ub; ++l)
    {
        double *u = &ue(l, 0);

        if(l < 0)
        {
            for(int m = ma; m <= mb; ++m)
                u[m] = 0.0;
        }
        else if(l < nsig)
        {
            const double tps = 2.0 * pi * g.sig[l];
            const float *Nl = N + g.bin(l, 0);
            for(int m = ma; m <= mb; ++m)
            {
                const int mm = per ? dw(m) : m;
                u[m] = (mm >= 0 && mm < ndir) ? tps * double(Nl[mm]) : 0.0;
            }
        }
        else
        {
            const double *ul = &ue(l - 1, 0);
            for(int m = ma; m <= mb; ++m)
                u[m] = ul[m] * fachfr;
        }
    }

    const double x = std::max(0.75 * depth * km_wam, 0.5);
    const double cons = 1.0 / (grav * grav * grav * grav) * (1.0 + dia_cs1 / x * (1.0 - dia_cs2 * x) * std::exp(std::max(-1.0e15, dia_cs3 * x)));
    const double C = dia_C;

    for(int l = l0; l <= l1; ++l)
    {
        const double ca = cons * af11[l];
        const double *__restrict u00 = &ue(l, s0);
        const double *__restrict up1 = &ue(l + isp1, s0), *__restrict up0 = &ue(l + isp, s0);
        const double *__restrict um1 = &ue(l + ism1, s0), *__restrict um0 = &ue(l + ism, s0);
        double *__restrict s1 = &sa1(l, s0), *__restrict s2 = &sa2(l, s0);
        const size_t x0 = sx(l, s0);
        double *__restrict d1c = &DA1C[x0], *__restrict d1p = &DA1P[x0], *__restrict d1m = &DA1M[x0];
        double *__restrict d2c = &DA2C[x0], *__restrict d2p = &DA2P[x0], *__restrict d2m = &DA2M[x0];

#pragma GCC ivdep
        for(int n = 0; n < ns; ++n)
        {
            const double e00 = u00[n];

            const double ep1 = awg[0] * up1[n + idp1] + awg[1] * up1[n + idp] + awg[2] * up0[n + idp1] + awg[3] * up0[n + idp];
            const double em1 = awg[4] * um1[n - idm1] + awg[5] * um1[n - idm] + awg[6] * um0[n - idm1] + awg[7] * um0[n - idm];
            const double ep2 = awg[0] * up1[n - idp1] + awg[1] * up1[n - idp] + awg[2] * up0[n - idp1] + awg[3] * up0[n - idp];
            const double em2 = awg[4] * um1[n + idm1] + awg[5] * um1[n + idm] + awg[6] * um0[n + idm1] + awg[7] * um0[n + idm];

            const double factor = ca * e00;
            const double sa1a = e00 * (ep1 * dal1 + em1 * dal2) * C;
            const double sa1b = sa1a - ep1 * em1 * dal3 * C;
            const double sa2a = e00 * (ep2 * dal1 + em2 * dal2) * C;
            const double sa2b = sa2a - ep2 * em2 * dal3 * C;

            // derivatives with respect to E00, E+ and E- (SWAN DA1C, DA1P, DA1M, ...); zero where E00 = 0
            const bool on = e00 > 0.0;
            s1[n] = on ? factor * sa1b : 0.0;
            s2[n] = on ? factor * sa2b : 0.0;
            d1c[n] = on ? ca * (sa1a + sa1b) : 0.0;
            d1p[n] = on ? factor * (dal1 * e00 - dal3 * em1) * C : 0.0;
            d1m[n] = on ? factor * (dal2 * e00 - dal3 * ep1) * C : 0.0;
            d2c[n] = on ? ca * (sa2a + sa2b) : 0.0;
            d2p[n] = on ? factor * (dal1 * e00 - dal3 * em2) * C : 0.0;
            d2m[n] = on ? factor * (dal2 * e00 - dal3 * ep2) * C : 0.0;
        }
    }

    double swg[8];
    for(int n = 0; n < 8; ++n)
        swg[n] = awg[n] * awg[n];

    // A 769 2: the centres of this compute for dia_mp(); the transfers go there, not into S and L
    mp_l0 = l0;
    mp_l1 = l1;
    mp_m0 = s0;
    mp_m1 = s1;
    mp_pok = false;
    if(prm.dia_mp)
        return;

    // the transfers into the bins of the window of this compute (the quadrant of the sweep)
    const int nw = wb - wa + 1;

    for(int l = fa; l <= fb; ++l)
    {
        const double rsigpi = 1.0 / (2.0 * pi * g.sig[l]);

        const double *__restrict a1 = &sa1(l, wa), *__restrict a2 = &sa2(l, wa);
        const double *__restrict a1p1 = &sa1(l - isp1, wa), *__restrict a2p1 = &sa2(l - isp1, wa);
        const double *__restrict a1p0 = &sa1(l - isp, wa), *__restrict a2p0 = &sa2(l - isp, wa);
        const double *__restrict a1m1 = &sa1(l - ism1, wa), *__restrict a2m1 = &sa2(l - ism1, wa);
        const double *__restrict a1m0 = &sa1(l - ism, wa), *__restrict a2m0 = &sa2(l - ism, wa);

        const double *__restrict c1 = &DA1C[sx(l, wa)], *__restrict c2 = &DA2C[sx(l, wa)];
        const double *__restrict p1p1 = &DA1P[sx(l - isp1, wa)], *__restrict p2p1 = &DA2P[sx(l - isp1, wa)];
        const double *__restrict p1p0 = &DA1P[sx(l - isp, wa)], *__restrict p2p0 = &DA2P[sx(l - isp, wa)];
        const double *__restrict m1m1 = &DA1M[sx(l - ism1, wa)], *__restrict m2m1 = &DA2M[sx(l - ism1, wa)];
        const double *__restrict m1m0 = &DA1M[sx(l - ism, wa)], *__restrict m2m0 = &DA2M[sx(l - ism, wa)];

        double *__restrict Sl = &S[g.bin(l, wa)], *__restrict Ll = &L[g.bin(l, wa)];

#pragma GCC ivdep
        for(int n = 0; n < nw; ++n)
        {
            const double sfnl = -2.0 * (a1[n] + a2[n]) + awg[0] * (a1p1[n - idp1] + a2p1[n + idp1]) + awg[1] * (a1p1[n - idp] + a2p1[n + idp]) + awg[2] * (a1p0[n - idp1] + a2p0[n + idp1]) + awg[3] * (a1p0[n - idp] + a2p0[n + idp]) + awg[4] * (a1m1[n + idm1] + a2m1[n - idm1]) + awg[5] * (a1m1[n + idm] + a2m1[n - idm]) + awg[6] * (a1m0[n + idm1] + a2m0[n - idm1]) + awg[7] * (a1m0[n + idm] + a2m0[n - idm]);

            Sl[n] += sfnl * rsigpi;

            // diagonal derivative dS/dN = d sfnl/dE(f,theta) (SWAN DSNL)
            const double dsnl = -2.0 * (c1[n] + c2[n]) + swg[0] * (p1p1[n - idp1] + p2p1[n + idp1]) + swg[1] * (p1p1[n - idp] + p2p1[n + idp]) + swg[2] * (p1p0[n - idp1] + p2p0[n + idp1]) + swg[3] * (p1p0[n - idp] + p2p0[n + idp]) + swg[4] * (m1m1[n + idm1] + m2m1[n - idm1]) + swg[5] * (m1m1[n + idm] + m2m1[n - idm]) + swg[6] * (m1m0[n + idm1] + m2m0[n - idm1]) + swg[7] * (m1m0[n + idm] + m2m0[n - idm]);

            Ll[n] += dsnl;
        }
    }
}

// A 769 2 (Phase 25): the DIA of the last compute as a production-destruction system per interaction, conservative in
// action (modified Patankar, Burchard et al. 2003). For the transfer d = SA of the interaction centred at (l, m):
//   d > 0: the centre gives 2 d (in E), its loss rate 2 d / E_c on the diagonal; the eight side bins take the action
//          the centre loses, times the ratio r = N_new/N of the centre, shared as the weights of the standard DIA
//          (awg / (2 pi sig) per bin, times the bin width);
//   d < 0: each side gives |d| from its four bins in proportion to their weight of the interpolated energy E_side, the
//          loss rate |d| / E_side for the four on the diagonal; the centre takes the action they lose, times their r.
// A centre above the grid (the tail rows of SA) is not a bin: with d > 0 nothing, with d < 0 its sides lose |d| (to
// the tail beyond the grid, as in the standard DIA, where the tail takes it). The centres
// are those of the last dia() (the rows and directions of its window, each direction once); the gains and losses
// of the bins of that window are complete. With r = 1, G - Lr N is the DIA with the gains of each interaction scaled
// to its loss (the action of the standard discrete DIA differs from it by its interpolation on the logarithmic grid).
void seastate_source::dia_mp(const float *N, const double *r, double *G, double *Lr, bool gains_only) const
{
    (void)N;  // E from UE of the last dia() (the spectrum N of that compute)
    std::fill(G, G + nbin, 0.0);
    if(!gains_only)
        std::fill(Lr, Lr + nbin, 0.0);
    if(!(mp_l1 >= mp_l0))
        return;

    // the interactions centred at the rows mp_l0..mp_l1 and the directions c0..c1 (unwrapped, each direction once) of
    // the last dia(); E = 2 pi sig N from its padded rows UE (E+ and E- of an interaction are those of dia()); the gains
    // and the losses into padded rows (directions -2 dpad .. ndir-1+2 dpad), folded onto the bins at the end
    const int c0 = mp_m0, c1 = (mp_m1 - mp_m0 + 1 >= ndir) ? mp_m0 + ndir - 1 : mp_m1, nc = c1 - c0 + 1;
    const int pw = ndir + 4 * dpad, po = 2 * dpad;
    const double dth = g.dtheta;
    const int lr[8] = {isp1, isp1, isp, isp, ism1, ism1, ism, ism};
    const int dr[8] = {idp1, idp, idp1, idp, -idm1, -idm, -idm1, -idm};
    auto uep = [&](int l, int m)
    { return &UE[size_t(l + uoff) * uw + size_t(m + 2 * dpad)]; };

    // the bin of each padded direction (periodic, or -1 beyond a compact sector)
    if(int(mpW.size()) != pw)
    {
        mpW.resize(pw);
        for(int m = -po; m < ndir + po; ++m)
        {
            const int mm = g.periodic ? dw(m) : m;
            mpW[m + po] = (mm >= 0 && mm < ndir) ? mm : -1;
        }
    }
    const int *__restrict wi = mpW.data();

    // Phase 29: the rates |d|/E+ and |d|/E- of every row and side, from the first pass of this dia() if there was one
    const size_t npr = size_t(mp_l1 - mp_l0 + 1) * 4 * size_t(nc);
    const bool kept = gains_only && mp_pok && mpP.size() == npr;
    if(!kept)
    {
        mpP.resize(npr);
        mp_pok = !gains_only;
    }

    // the ratios of the bins with the padding of the directions (0 beyond a compact sector)
    mpR.assign(size_t(nsig) * pw, 0.0);
    mpG.assign(size_t(nsig) * pw, 0.0);
    if(!gains_only)
        mpL.assign(size_t(nsig) * pw, 0.0);
    for(int l = 0; l < nsig; ++l)
    {
        const double *rl = r + g.bin(l, 0);
        double *ql = &mpR[size_t(l) * pw];
        for(int x = 0; x < pw; ++x)
            ql[x] = (wi[x] >= 0) ? rl[wi[x]] : 0.0;
    }

    for(int l = mp_l0; l <= mp_l1; ++l)
    {
        const bool top = (l >= nsig);
        const double wc = top ? 0.0 : g.dsig[l] * dth;
        const double rsc = top ? 0.0 : rsg[l];

        // the row constants of the eight sides: the share of the gain of a side bin (action, as the weights of the standard
        // DIA, awg/(2 pi sig) times the bin width) and h = the action of a side bin per E over the width of the centre
        bool ok[8];
        double c[8], h[8], sw = 0.0;
        for(int k = 0; k < 8; ++k)
        {
            const int ls = l + lr[k];
            ok[k] = (ls >= 0 && ls < nsig);
            c[k] = ok[k] ? awg[k] * rsg[ls] : 0.0;
            sw += ok[k] ? c[k] * g.dsig[ls] * dth : 0.0;
            h[k] = (ok[k] && !top) ? rsg[ls] * g.dsig[ls] * dth / wc : 0.0;
        }
        const double cg2 = (sw > 0.0 && !top) ? 2.0 * rsc * wc / sw : 0.0;

        for(int q = 0; q < 2; ++q)
        {
            const double *sa = &((q == 0) ? SA1 : SA2)[sx(l, c0)];
            const int sg = (q == 0) ? 1 : -1;
            const double *ec = top ? nullptr : uep(l, c0);
            const double *rc = top ? nullptr : &mpR[size_t(l) * pw + c0 + po];
            const double *es[8];
            const double *rs[8];
            double *gs[8], *ls_[8];
            for(int k = 0; k < 8; ++k)
            {
                const int ls = l + lr[k];
                es[k] = uep(ls, c0 + sg * dr[k]);
                rs[k] = ok[k] ? &mpR[size_t(ls) * pw + c0 + sg * dr[k] + po] : nullptr;
                gs[k] = ok[k] ? &mpG[size_t(ls) * pw + c0 + sg * dr[k] + po] : nullptr;
                ls_[k] = (ok[k] && !gains_only) ? &mpL[size_t(ls) * pw + c0 + sg * dr[k] + po] : nullptr;
            }
            double *gc = top ? nullptr : &mpG[size_t(l) * pw + c0 + po];
            double *lc = (top || gains_only) ? nullptr : &mpL[size_t(l) * pw + c0 + po];

            mpA.resize(size_t(nc));
            double *__restrict dq = mpA.data();
            double *__restrict ap = &mpP[(size_t(l - mp_l0) * 2 + q) * 2 * nc], *__restrict am = ap + nc;

            // d > 0: the centre gives, the sides take (d r of the centre first)
            if(!top)
            {
#pragma GCC ivdep
                for(int n = 0; n < nc; ++n)
                    dq[n] = (sa[n] > 0.0 && ec[n] > 0.0) ? sa[n] * rc[n] : 0.0;

                for(int k = 0; k < 8; ++k)
                    if(ok[k])
                    {
                        const double f = cg2 * c[k];
                        double *__restrict gk = gs[k];
#pragma GCC ivdep
                        for(int n = 0; n < nc; ++n)
                            gk[n] += f * dq[n];
                    }

                if(lc != nullptr)
#pragma GCC ivdep
                    for(int n = 0; n < nc; ++n)
                        lc[n] += (sa[n] > 0.0 && ec[n] > 0.0) ? 2.0 * sa[n] / ec[n] : 0.0;
            }

            // d < 0: the sides give in proportion to their weight of E+ (E-), the centre takes their action (vectorised over
            // the directions: the rates |d|/E+ and |d|/E- first)
            if(!kept)
#pragma GCC ivdep
                for(int n = 0; n < nc; ++n)
                {
                    const double dm = (sa[n] < 0.0) ? -sa[n] : 0.0;
                    const double ep = awg[0] * es[0][n] + awg[1] * es[1][n] + awg[2] * es[2][n] + awg[3] * es[3][n];
                    const double em = awg[4] * es[4][n] + awg[5] * es[5][n] + awg[6] * es[6][n] + awg[7] * es[7][n];
                    ap[n] = (ep > 0.0) ? dm / ep : 0.0;
                    am[n] = (em > 0.0) ? dm / em : 0.0;
                }
            for(int k = 0; k < 8; ++k)
                if(ok[k])
                {
                    const double *__restrict ak = (k < 4) ? ap : am;
                    const double *__restrict ek = es[k], *__restrict rk = rs[k];
                    if(ls_[k] != nullptr)
                    {
                        double *__restrict lk = ls_[k];
#pragma GCC ivdep
                        for(int n = 0; n < nc; ++n)
                            lk[n] += ak[n];
                    }
                    if(gc != nullptr)
                    {
                        const double hk = h[k];
#pragma GCC ivdep
                        for(int n = 0; n < nc; ++n)
                            gc[n] += ak[n] * hk * ek[n] * rk[n];
                    }
                }
        }
    }

    // fold the padding onto the bins
    for(int l = 0; l < nsig; ++l)
    {
        const double *gp = &mpG[size_t(l) * pw], *lp = gains_only ? nullptr : &mpL[size_t(l) * pw];
        double *Gl = G + g.bin(l, 0), *Ll = Lr + g.bin(l, 0);
        for(int x = 0; x < pw; ++x)
            if(wi[x] >= 0)
            {
                Gl[wi[x]] += gp[x];
                if(lp != nullptr)
                    Ll[wi[x]] += lp[x];
            }
    }
}

// LTA (original SWAN LTA, SWLTA with ITRIAD 11): self-self sum interactions
void seastate_source::lta(const float *N, double depth, const float *k, const float *cg)
{
    if(!(ursell >= prm.urslim) || depth <= 0.0 || sigm01 <= 0.0)
        return;

    const double grav = seastate_gravity;
    const double biph = 0.5 * pi * (std::tanh(prm.urcrit / ursell) - 1.0);
    const double sinbph = std::sin(-biph);

    // last sum frequency below cutfr sig_01
    int ismax = -1;
    for(int l = 0; l < nsig; ++l)
        if(g.sig[l] < prm.cutfr * sigm01)
            ismax = l;

    if(ismax < 0)
        return;

    // interaction coefficient alpha c cg J^2 (Madsen and Sorensen 1993)
    std::vector<double> &q = TQ;
    std::fill(q.begin(), q.end(), 0.0);

    const double d2 = depth * depth, d3 = d2 * depth;

    for(int l = 0; l <= ismax; ++l)
        if(l + tsm1 >= 0)
        {
            const double w0 = g.sig[l];
            const double wn0 = double(k[l]);
            const double c0 = w0 / wn0;
            const double wm = twm * g.sig[l + tsm1] + twm1 * g.sig[l + tsm];
            const double wnm = twm * double(k[l + tsm1]) + twm1 * double(k[l + tsm]);

            if(wnm <= 0.0 || wn0 <= 0.0)
                continue;

            const double R = (0.5 + wm * wm / (grav * depth * wnm * wnm)) * (2.0 * wnm) * (2.0 * wnm);
            const double Sd = (-2.0 / grav) * (grav * depth * wn0 + 2.0 / 15.0 * grav * d3 * wn0 * wn0 * wn0 - 2.0 / 5.0 * d2 * wn0 * w0 * w0);

            if(Sd == 0.0)
                continue;

            const double J = R / Sd;
            q[l] = prm.alphaEB * double(cg[l]) * c0 * J * J * sinbph;
        }

    for(int m = wa; m <= wb; ++m)
    {
        for(int l = 0; l < nsig; ++l)
            EL[l] = 2.0 * pi * g.sig[l] * double(N[g.bin(l, m)]);

        std::fill(SAL.begin(), SAL.end(), 0.0);

        for(int l = 0; l <= ismax; ++l)
            if(l + tsm1 >= 0)
            {
                const double e0 = EL[l];
                const double em = twm * EL[l + tsm1] + twm1 * EL[l + tsm];

                SAL[l] = std::max(0.0, q[l] * (em * (em - e0) - e0 * em));
            }

        for(int l = fa; l <= fb; ++l)
        {
            const double stri = SAL[l] - 2.0 * (twp * SAL[l + tsp1] + twp1 * SAL[l + tsp]);

            S[g.bin(l, m)] += stri / (2.0 * pi * g.sig[l]);
        }
    }
}
