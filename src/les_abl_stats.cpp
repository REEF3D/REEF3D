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

#include "les_abl_stats.h"
#include "definitions.h"
#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"
#include "output_folder.h"
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>

namespace {
const int NQ = 13;  // z U V W uu vv ww uw vw uv tau13 tau23 nut
const char *qname[NQ] = {"z", "U", "V", "W", "uu", "vv", "ww", "uw", "vw", "uv", "tau13_sgs", "tau23_sgs", "nu_t"};
}  // namespace

les_abl_stats::les_abl_stats(lexer *p, fdm *a, ghostcell *pgc) : nz(p->gknoz), nq(NQ), nsample_avg(0), nwrite(0), t_avg_first(-1.0),
                                                                 ustar(0.0), tauwx(0.0), tauwy(0.0), ustar_sum(0.0), nh(0), kh_set(false), nspec_avg(0)
{
    prof.assign(nq * nz, 0.0);
    prof_sum.assign(nq * nz, 0.0);

    next_sample = p->simtime;
    next_write = p->simtime + p->P170_3;

    const double zin[4] = {p->P171_1, p->P171_2, p->P171_3, p->P171_4};
    for(int h = 0; h < 4; ++h)
        if(zin[h] > 0.0)
        {
            zh[nh] = zin[h];
            kh[nh] = -1;
            ++nh;
        }

    lx = p->global_xmax - p->global_xmin;
    espec_sum.assign(nh * 3 * (p->gknox / 2 + 1), 0.0);

    if(p->mpirank == 0)
    {
        cout << "P 170: ABL statistics every " << p->P170_1 << " s, time averages from " << p->P170_2 << " s, written every " << p->P170_3 << " s";
        if(nh > 0)
            cout << ", spectra at " << nh << " heights";
        cout << endl;

        char name[200];
        sprintf(name, "./REEF3D_CFD_ABL/REEF3D-CFD-ABL-Timeseries.dat");
        output_folder_of(name);
        tout.open(name);
        tout << "t \t ustar_wall \t tauw_x \t tauw_y \t U_bulk \t TKE_res_bulk" << endl;
    }
}

les_abl_stats::~les_abl_stats()
{
    if(tout.is_open())
        tout.close();
}

void les_abl_stats::start(lexer *p, fdm *a, ghostcell *pgc)
{
    if(p->simtime >= next_sample - 1.0e-10)
    {
        sample(p, a, pgc);
        next_sample += p->P170_1;

        if(next_sample <= p->simtime)
            next_sample = p->simtime + p->P170_1;
    }

    if(p->simtime >= next_write - 1.0e-10)
    {
        write(p);
        next_write += p->P170_3;

        if(next_write <= p->simtime)
            next_write = p->simtime + p->P170_3;
    }
}

// cell-centred velocities
#define UC(ii, jj, kk) (0.5 * (a->u((ii) - 1, jj, kk) + a->u(ii, jj, kk)))
#define VC(ii, jj, kk) (p->j_dir == 1 ? 0.5 * (a->v(ii, (jj) - 1, kk) + a->v(ii, jj, kk)) : 0.0)
#define WC(ii, jj, kk) (0.5 * (a->w(ii, jj, (kk) - 1) + a->w(ii, jj, kk)))

void les_abl_stats::sample(lexer *p, fdm *a, ghostcell *pgc)
{
    // first pass: plane means; per level area, z, U, V, W, nu_t, dz (all times area)
    const int n1 = 7;
    vector<double> s1(n1 * nz, 0.0);

    LOOP
    {
        const int gk = k + p->origin_k;
        const double A = p->DXN[IP] * (p->j_dir == 1 ? p->DYN[JP] : 1.0);

        s1[n1 * gk + 0] += A;
        s1[n1 * gk + 1] += A * p->ZP[KP];
        s1[n1 * gk + 2] += A * UC(i, j, k);
        s1[n1 * gk + 3] += A * VC(i, j, k);
        s1[n1 * gk + 4] += A * WC(i, j, k);
        s1[n1 * gk + 5] += A * a->eddyv(i, j, k);
        s1[n1 * gk + 6] += A * p->DZN[KP];
    }

    pgc->globalsum(s1.data(), n1 * nz);

    vector<double> dz(nz, 0.0);

    for(int q = 0; q < nz; ++q)
    {
        const double A = s1[n1 * q];
        const double r = A > 0.0 ? 1.0 / A : 0.0;
        prof[nq * q + 0] = s1[n1 * q + 1] * r;
        prof[nq * q + 1] = s1[n1 * q + 2] * r;
        prof[nq * q + 2] = s1[n1 * q + 3] * r;
        prof[nq * q + 3] = s1[n1 * q + 4] * r;
        prof[nq * q + 12] = s1[n1 * q + 5] * r;
        dz[q] = s1[n1 * q + 6] * r;
    }

    // second pass: resolved and subgrid stresses per level, wall stress at the bottom
    const int n2 = 8;
    vector<double> s2(n2 * nz + 3, 0.0);
    const double kappa = 0.4;
    double ks = p->B50;
    if(ks <= 0.0)
        ks = 0.0001;

    LOOP
    {
        const int gk = k + p->origin_k;
        const double A = p->DXN[IP] * (p->j_dir == 1 ? p->DYN[JP] : 1.0);

        const double uf = UC(i, j, k) - prof[nq * gk + 1];
        const double vf = VC(i, j, k) - prof[nq * gk + 2];
        const double wf = WC(i, j, k) - prof[nq * gk + 3];

        s2[n2 * gk + 0] += A * uf * uf;
        s2[n2 * gk + 1] += A * vf * vf;
        s2[n2 * gk + 2] += A * wf * wf;
        s2[n2 * gk + 3] += A * uf * wf;
        s2[n2 * gk + 4] += A * vf * wf;
        s2[n2 * gk + 5] += A * uf * vf;

        // subgrid stresses with central differences (not in the first level: there the wall law carries the stress)
        if(gk > 0)
        {
            const double nut = a->eddyv(i, j, k);
            const double dudz = (UC(i, j, k + 1) - UC(i, j, k - 1)) / (p->ZP[KP1] - p->ZP[KM1]);
            const double dwdx = (WC(i + 1, j, k) - WC(i - 1, j, k)) / (p->XP[IP1] - p->XP[IM1]);
            double dvdz = 0.0, dwdy = 0.0;

            if(p->j_dir == 1)
            {
                dvdz = (VC(i, j, k + 1) - VC(i, j, k - 1)) / (p->ZP[KP1] - p->ZP[KM1]);
                dwdy = (WC(i, j + 1, k) - WC(i, j - 1, k)) / (p->YP[JP1] - p->YP[JM1]);
            }

            s2[n2 * gk + 6] -= A * nut * (dudz + dwdx);
            s2[n2 * gk + 7] -= A * nut * (dvdz + dwdy);
        }

        // wall law of bcmom (B 10) at the bottom of the domain: tau = |u| u / uplus^2 in the first cell
        if(gk == 0 && p->B10 != 0)
        {
            double z0 = 0.5 * p->DZN[KP];
            if(30.0 * z0 < ks)
                z0 = ks / 30.0;
            const double uplus = (1.0 / kappa) * MAX(1.0, log(30.0 * (z0 / ks)));
            const double uc = UC(i, j, k);
            const double vc = VC(i, j, k);
            s2[n2 * nz + 0] += A * fabs(uc) * uc / (uplus * uplus);
            s2[n2 * nz + 1] += A * fabs(vc) * vc / (uplus * uplus);
            s2[n2 * nz + 2] += A;
        }
    }

    pgc->globalsum(s2.data(), n2 * nz + 3);

    for(int q = 0; q < nz; ++q)
    {
        const double A = s1[n1 * q];
        const double r = A > 0.0 ? 1.0 / A : 0.0;
        for(int c = 0; c < n2; ++c)
            prof[nq * q + 4 + c] = s2[n2 * q + c] * r;
    }

    const double Aw = s2[n2 * nz + 2];
    tauwx = Aw > 0.0 ? s2[n2 * nz + 0] / Aw : 0.0;
    tauwy = Aw > 0.0 ? s2[n2 * nz + 1] / Aw : 0.0;
    ustar = sqrt(sqrt(tauwx * tauwx + tauwy * tauwy));

    const bool avg = p->simtime >= p->P170_2 - 1.0e-10;

    if(avg)
    {
        if(nsample_avg == 0)
            t_avg_first = p->simtime;

        for(int n = 0; n < nq * nz; ++n)
            prof_sum[n] += prof[n];

        ustar_sum += ustar;
        ++nsample_avg;
    }

    if(nh > 0)
        spectra(p, a, pgc, avg);

    if(p->mpirank == 0)
    {
        double H = 0.0, Ub = 0.0, tke = 0.0;
        for(int q = 0; q < nz; ++q)
        {
            H += dz[q];
            Ub += dz[q] * prof[nq * q + 1];
            tke += dz[q] * 0.5 * (prof[nq * q + 4] + prof[nq * q + 5] + prof[nq * q + 6]);
        }
        if(H > 0.0)
        {
            Ub /= H;
            tke /= H;
        }
        tout << setprecision(8) << p->simtime << " \t " << ustar << " \t " << tauwx << " \t " << tauwy << " \t " << Ub << " \t " << tke << endl;
    }
}

void les_abl_stats::spectra(lexer *p, fdm *a, ghostcell *pgc, bool avg)
{
    if(!kh_set)
    {
        for(int h = 0; h < nh; ++h)
        {
            double dmin = 1.0e20;
            for(int q = 0; q < nz; ++q)
                if(fabs(prof[nq * q] - zh[h]) < dmin)
                {
                    dmin = fabs(prof[nq * q] - zh[h]);
                    kh[h] = q;
                }
        }
        kh_set = true;

        if(p->mpirank == 0)
            for(int h = 0; h < nh; ++h)
                cout << "P 171: spectra at z = " << prof[nq * kh[h]] << " m (level " << kh[h] << ", asked " << zh[h] << " m)" << endl;
    }

    if(!avg)
        return;

    const int nx = p->gknox;
    const int ny = p->gknoy;
    const int nm = nx / 2 + 1;
    const double dk = 2.0 * PI / lx;
    vector<double> buf(3 * nx * ny);
    vector<complex<double>> line(nx);

    for(int h = 0; h < nh; ++h)
    {
        std::fill(buf.begin(), buf.end(), 0.0);
        const int gk = kh[h];
        const int lk = gk - p->origin_k;

        if(lk >= 0 && lk < p->knoz)
        {
            k = lk;
            for(i = 0; i < p->knox; ++i)
                for(j = 0; j < p->knoy; ++j)
                    if(p->flag4[IJK] > 0)
                    {
                        const int gi = i + p->origin_i;
                        const int gj = j + p->origin_j;
                        const int n = 3 * (gj * nx + gi);
                        // u at its own face (x + dx/2): the average to the cell centre would filter out the shortest wave in x
                        buf[n + 0] = a->u(i, j, k) - prof[nq * gk + 1];
                        buf[n + 1] = VC(i, j, k) - prof[nq * gk + 2];
                        buf[n + 2] = WC(i, j, k) - prof[nq * gk + 3];
                    }
        }

        if(p->mpirank == 0)
            MPI_Reduce(MPI_IN_PLACE, buf.data(), 3 * nx * ny, MPI_DOUBLE, MPI_SUM, 0, pgc->mpi_comm);
        else
            MPI_Reduce(buf.data(), nullptr, 3 * nx * ny, MPI_DOUBLE, MPI_SUM, 0, pgc->mpi_comm);

        if(p->mpirank == 0)
            for(int c = 0; c < 3; ++c)
                for(int gj = 0; gj < ny; ++gj)
                {
                    for(int gi = 0; gi < nx; ++gi)
                        line[gi] = complex<double>(buf[3 * (gj * nx + gi) + c], 0.0);

                    fft(line);

                    for(int m = 1; m < nm; ++m)
                    {
                        const double fac = (2 * m == nx) ? 1.0 : 2.0;
                        espec_sum[(h * 3 + c) * nm + m] += fac * norm(line[m]) / (double(nx) * double(nx) * dk);
                    }
                }
    }

    ++nspec_avg;
}

// in-place DFT X_m = sum_n x_n exp(-2 pi i m n / N): radix 2 when N is a power of 2, otherwise the direct sum
void les_abl_stats::fft(vector<complex<double>> &x)
{
    const int N = int(x.size());

    if(N < 2)
        return;

    if((N & (N - 1)) != 0)
    {
        vector<complex<double>> X(N);
        for(int m = 0; m < N; ++m)
        {
            complex<double> s(0.0, 0.0);
            for(int n = 0; n < N; ++n)
                s += x[n] * std::polar(1.0, -2.0 * PI * double((long long)m * n % N) / double(N));
            X[m] = s;
        }
        x = X;
        return;
    }

    for(int i1 = 1, j1 = 0; i1 < N; ++i1)
    {
        int bit = N >> 1;
        for(; j1 & bit; bit >>= 1)
            j1 ^= bit;
        j1 ^= bit;
        if(i1 < j1)
            std::swap(x[i1], x[j1]);
    }

    for(int len = 2; len <= N; len <<= 1)
    {
        const complex<double> wl = std::polar(1.0, -2.0 * PI / double(len));
        for(int s = 0; s < N; s += len)
        {
            complex<double> w(1.0, 0.0);
            for(int q = 0; q < len / 2; ++q)
            {
                const complex<double> u0 = x[s + q];
                const complex<double> v0 = x[s + q + len / 2] * w;
                x[s + q] = u0 + v0;
                x[s + q + len / 2] = u0 - v0;
                w *= wl;
            }
        }
    }
}

void les_abl_stats::write(lexer *p)
{
    if(p->mpirank != 0)
        return;

    char name[200];
    ++nwrite;

    // instantaneous profile
    sprintf(name, "./REEF3D_CFD_ABL/REEF3D-CFD-ABL-Profile-%06i.dat", nwrite);
    output_folder_of(name);
    ofstream out(name);
    out << "# t = " << setprecision(8) << p->simtime << " s, ustar_wall = " << ustar << " m/s (plane averages over x and y)" << endl;
    out << "#";
    for(int c = 0; c < nq; ++c)
        out << " " << qname[c];
    out << endl;
    for(int q = 0; q < nz; ++q)
    {
        for(int c = 0; c < nq; ++c)
            out << setprecision(8) << prof[nq * q + c] << (c < nq - 1 ? " \t " : "");
        out << endl;
    }
    out.close();

    if(nsample_avg == 0)
        return;

    // time average
    const double r = 1.0 / double(nsample_avg);
    sprintf(name, "./REEF3D_CFD_ABL/REEF3D-CFD-ABL-Profile-Mean.dat");
    ofstream mout(name);
    mout << "# time average of the plane averages from t = " << setprecision(8) << t_avg_first << " s to " << p->simtime << " s, " << nsample_avg << " samples, ustar_wall = " << ustar_sum * r << " m/s" << endl;
    mout << "#";
    for(int c = 0; c < nq; ++c)
        mout << " " << qname[c];
    mout << endl;
    for(int q = 0; q < nz; ++q)
    {
        for(int c = 0; c < nq; ++c)
            mout << setprecision(8) << prof_sum[nq * q + c] * r << (c < nq - 1 ? " \t " : "");
        mout << endl;
    }
    mout.close();

    // spectra
    if(nspec_avg == 0)
        return;

    const int nm = p->gknox / 2 + 1;
    const double dk = 2.0 * PI / lx;
    const double rs = 1.0 / double(nspec_avg * p->gknoy);

    for(int h = 0; h < nh; ++h)
    {
        sprintf(name, "./REEF3D_CFD_ABL/REEF3D-CFD-ABL-Spectrum-Mean-%i.dat", h + 1);
        ofstream sout(name);
        sout << "# streamwise spectra at z = " << setprecision(8) << prof_sum[nq * kh[h]] * r << " m (level " << kh[h] << "), mean over y and " << nspec_avg << " samples to t = " << p->simtime << " s; sum E dk = variance" << endl;
        sout << "# kx \t E_uu \t E_vv \t E_ww" << endl;
        for(int m = 1; m < nm; ++m)
            sout << setprecision(8) << m * dk << " \t " << espec_sum[(h * 3 + 0) * nm + m] * rs << " \t " << espec_sum[(h * 3 + 1) * nm + m] * rs << " \t " << espec_sum[(h * 3 + 2) * nm + m] * rs << endl;
        sout.close();
    }
}
