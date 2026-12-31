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

//  The reinitialisation of the level set on a device (F 49): the host side.
//
//  The level set of the whole grid lives in single precision in an MPI
//  shared-memory window, in the layout of levelset_device_kernels.h (all
//  ranks on one node).  At every call each rank converts its block of phi
//  into the window, rank 0 lets the device run all pseudo-time steps
//  (levelset_device::reinit), and each rank adds the increment of the device
//  to its field in double:
//
//      phi += f_device - float(phi)
//
//  so the state keeps its digits where the reinitialisation changes nothing.
//  The exchange of ghost cells between the ranks during the pseudo-time
//  steps is gone: the device works on the whole grid.  The ghost cells of
//  the sides of the grid are reproduced there: zero gradient (ghostcell::
//  neumann) by clamping the index, the values kept at the inflow and the
//  outflow (ioflow::fsfrkin, fsfrkout) in the halo of the device.
//
//  First version: one box of fluid cells.  Solids and bodies of the direct
//  forcing leave the cells fluid and are in: the reinitialisation runs
//  through them as on the CPU.  Refused, with the reason printed once, and
//  done on the CPU: mesh refinement and multi-block grids, cells that are
//  not fluid (flagged solids, topography), periodic sides, sides with mixed
//  boundary conditions, the WENO weights F 37 1 and 2, ranks on several
//  nodes.

#include "fdm.h"
#include "ghostcell.h"
#include "ioflow.h"
#include "levelset_device.h"
#include "levelset_device_kernels.h"
#include "lexer.h"
#include "reini_RK3.h"
#include "reinidisc_f.h"
#include <climits>
#include <cstring>
#include <mpi.h>
#include <string>
#include <unistd.h>

struct reini_device_host
{
    int on = 0;
    levelset_device *dev = nullptr;  // rank 0
    MPI_Comm comm = MPI_COMM_NULL;
    MPI_Win win = MPI_WIN_NULL;
    char *mem = nullptr;  // the shared memory of the layout, on every rank
    char *own = nullptr;  // rank 0: the device's own memory if it cannot use the shared one
    lsd_layout lay;
    lsd_kern::lsd_gp G;
    int fixed[2] = {0, 0};  // x low, x high: ghost values kept in the halo
    long calls = 0;
    double tdev = 0.0;
};

namespace {
long page_size()
{
    const long ps = sysconf(_SC_PAGESIZE);
    return ps > 0 ? ps : 16384;
}
}  // namespace

void reini_RK3::device_release()
{
    if(dh == nullptr)
        return;

    delete dh->dev;
    if(dh->win != MPI_WIN_NULL)
        MPI_Win_free(&dh->win);
    delete dh;
    dh = nullptr;
}

//  Sets the device up at the first call.  Every rank comes to the same answer.
void reini_RK3::device_setup(lexer *p, fdm *a, ghostcell *pgc)
{
    devtried = 1;

    // F 49 1, the default: the Metal GPU of an Apple Silicon Mac, for a grid large enough to gain from
    // it (the call of the device costs about a millisecond).  On other machines and for small grids the
    // CPU, without a word.  F 49 3: the Metal GPU whatever the size, F 49 2: the reference device.
    if(p->F49 == 1)
    {
#if defined(__APPLE__) && (defined(__arm64__) || defined(__aarch64__)) && !defined(REEF3D_NO_METAL)
        if((long)p->gknox * p->gknoy * p->gknoz < 100000)
            return;
#else
        return;
#endif
    }

    const int kind = (p->F49 == 2) ? 2 : 1;
    const char *kindname = p->F49 == 1 ? "F 49 1" : (p->F49 == 2 ? "F 49 2" : "F 49 3");
    std::string err;
    MPI_Comm comm = pgc->mpi_comm;
    const bool twod = (p->j_dir == 0);

    // ---- what the first version cannot do
    //  0 fine; the largest code of all ranks is reported
    int code = 0;

    if(p->F49 < 1 || p->F49 > 3)
        code = 1;

    if(p->F37 != 0)
        code = 2;

    if(p->amr_cfd != 0 || p->amr_patch != 0 || p->amr_block != 0)
        code = 3;

    if(p->periodic1 != 0 || p->periodic2 != 0 || p->periodic3 != 0)
        code = 4;

    //  one box of fluid cells: no flagged solid, no topography (the solids and bodies of the direct
    //  forcing leave the cells fluid)
    {
        long nf = 0;
        LOOP++ nf;
        if(nf != (long)p->knox * p->knoy * p->knoz)
            code = MAX(code, 5);
    }

    //  the sides of the grid: x low, x high, y low, y high, z low, z high.  Every boundary cell has to
    //  lie on a side, and a side has one treatment: zero gradient (4), or the ghost values are kept (0),
    //  which the device does at the inflow and the outflow in x only
    const int side_of_cs[7] = {-1, 0, 3, 2, 1, 4, 5};
    long cnt[6] = {0, 0, 0, 0, 0, 0};
    int lmin[6], lmax[6];
    for(int s = 0; s < 6; ++s)
    {
        lmin[s] = INT_MAX;
        lmax[s] = -INT_MAX;
    }

    for(int qq = 0; qq < p->gcb4_count; ++qq)
        if(p->gcb4[qq][3] > 0)
        {
            const int cs = p->gcb4[qq][3];
            if(cs < 1 || cs > 6)
            {
                code = MAX(code, 6);
                continue;
            }
            if(twod && (cs == 2 || cs == 3))
                continue;

            const int gi = p->gcb4[qq][0] + p->origin_i, gj = p->gcb4[qq][1] + p->origin_j, gk = p->gcb4[qq][2] + p->origin_k;
            const bool onside = (cs == 1 && gi == 0) || (cs == 4 && gi == p->gknox - 1) || (cs == 3 && gj == 0) || (cs == 2 && gj == p->gknoy - 1) || (cs == 5 && gk == 0) || (cs == 6 && gk == p->gknoz - 1);
            if(!onside)
            {
                code = MAX(code, 6);
                continue;
            }
            const int s = side_of_cs[cs];
            const int label = pgc->gceval4(p, gcval_phi, p->gcb4[qq][4], cs);
            ++cnt[s];
            lmin[s] = MIN(lmin[s], label);
            lmax[s] = MAX(lmax[s], label);
        }

    long gcnt[6], gio[2], io[2] = {p->gcin_count, p->gcout_count};
    int glmin[6], glmax[6];
    MPI_Allreduce(cnt, gcnt, 6, MPI_LONG, MPI_SUM, comm);
    MPI_Allreduce(lmin, glmin, 6, MPI_INT, MPI_MIN, comm);
    MPI_Allreduce(lmax, glmax, 6, MPI_INT, MPI_MAX, comm);
    MPI_Allreduce(io, gio, 2, MPI_LONG, MPI_SUM, comm);

    int fixed[2] = {0, 0};
    {
        const long gx = p->gknox, gy = p->gknoy, gz = p->gknoz;
        const long face[6] = {gy * gz, gy * gz, gx * gz, gx * gz, gx * gy, gx * gy};
        for(int s = 0; s < 6; ++s)
        {
            if(twod && (s == 2 || s == 3))
                continue;

            if(gcnt[s] != face[s] || glmin[s] != glmax[s] || (glmin[s] != 4 && glmin[s] != 0))
                code = MAX(code, 6);

            if(glmin[s] == 0)
            {
                //  kept ghost values: the inflow in x low or the outflow in x high, all of the side
                if(s > 1 || gio[s] != face[s])
                    code = MAX(code, 6);
                else
                    fixed[s] = 1;
            }
        }

        if((gx + 6) * ((twod ? gy : gy + 6) * (gz + 6)) >= 2147483647L)
            code = MAX(code, 7);
    }

    //  all ranks in one shared memory
    int nprocs = 1;
    MPI_Comm_size(comm, &nprocs);
    {
        MPI_Comm shm;
        MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, p->mpirank, MPI_INFO_NULL, &shm);
        int ns = 0;
        MPI_Comm_size(shm, &ns);
        MPI_Comm_free(&shm);
        if(ns != nprocs)
            code = MAX(code, 8);
    }

    {
        int gcode = 0;
        MPI_Allreduce(&code, &gcode, 1, MPI_INT, MPI_MAX, comm);
        code = gcode;
    }

    const char *why[9] = {"",
                          "F 49 is 0 (CPU), 1 (Metal GPU where it pays), 2 (reference device) or 3 (Metal GPU)",
                          "the WENO weights F 37 1 and 2 are not on the device",
                          "mesh refinement and multi-block grids are not on the device",
                          "periodic sides are not on the device",
                          "the grid has cells that are not fluid (flagged solids, topography), which are not on the device",
                          "a boundary inside the grid, or a side of the grid with mixed or other boundary conditions of the level set than zero gradient, inflow in x and outflow in x",
                          "the grid is too large for the 32-bit indices of the device",
                          "the ranks are not all on one node (the device shares memory with them)"};

    // ---- the device, on rank 0
    int ok = (code == 0) ? 1 : 0;
    if(!ok)
        err = why[code];

    levelset_device *dev = nullptr;
    if(p->mpirank == 0 && ok)
    {
        dev = levelset_device_create(kind, err);
        if(dev == nullptr)
            ok = 0;
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, comm);
    if(!ok)
    {
        if(p->mpirank == 0)
            cout << kindname << ": " << err << " - the reinitialisation of the level set runs on the CPU" << endl;
        return;
    }

    dh = new reini_device_host;
    dh->dev = dev;
    dh->comm = comm;
    dh->fixed[0] = fixed[0];
    dh->fixed[1] = fixed[1];
    dh->lay = lsd_layout(p->gknox, p->gknoy, p->gknoz, twod);
    const lsd_layout &lay = dh->lay;

    // ---- the shared memory, page aligned on every rank: the mapping starts on a page boundary in
    //      every process, so one offset fits all (as reefmg_core::device_setup)
    const long page = page_size();
    {
        char *mine = nullptr;
        const MPI_Aint want = (p->mpirank == 0) ? (MPI_Aint)(lay.bytes + 2 * page) : 0;
        MPI_Win_allocate_shared(want, 1, MPI_INFO_NULL, comm, &mine, &dh->win);

        MPI_Aint qs = 0;
        int du = 0;
        char *b0 = nullptr;
        MPI_Win_shared_query(dh->win, 0, &qs, &du, &b0);

        long off = 0;
        if(p->mpirank == 0)
        {
            off = (long)((page - ((unsigned long)b0) % (unsigned long)page) % (unsigned long)page);
            std::memset(b0 + off, 0, (size_t)lay.bytes);
        }
        MPI_Bcast(&off, 1, MPI_LONG, 0, comm);
        dh->mem = b0 + off;
    }

    //  rank 0 builds the device on the shared memory if it can use it, else with memory of its own
    //  (copied in and out at every call)
    int copied = 0;
    if(p->mpirank == 0)
    {
        if(!dev->build(lay, dh->mem, err))
        {
            delete dev;
            dev = dh->dev = levelset_device_create(kind, err);
            copied = 1;
            ok = (dev != nullptr && dev->build(lay, nullptr, err)) ? 1 : 0;
            if(ok)
                dh->own = (char *)dev->base();
        }
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, comm);
    if(!ok)
    {
        if(p->mpirank == 0)
            cout << kindname << ": " << err << " - the reinitialisation of the level set runs on the CPU" << endl;
        device_release();
        return;
    }

    // ---- the tables of the three directions: the WENO coefficients of the grid (weno_nug_func) and
    //      the spacings, rows -3 .. n+2.  A row is written by the rank at the origin of the two other
    //      directions; the rows outside the grid by the ranks at its ends
    {
        float *T[3] = {(float *)(dh->mem + lay.off[LSD_TX]), (float *)(dh->mem + lay.off[LSD_TY]), (float *)(dh->mem + lay.off[LSD_TZ])};
        const int org[3] = {p->origin_i, p->origin_j, p->origin_k};
        const int kn[3] = {p->knox, p->knoy, p->knoz};
        const int gn[3] = {p->gknox, p->gknoy, p->gknoz};
        double ****qf[3] = {prdisc_band->qfx, prdisc_band->qfy, prdisc_band->qfz};
        double ***cf[3] = {prdisc_band->cfx, prdisc_band->cfy, prdisc_band->cfz};
        double ****isf[3] = {prdisc_band->isfx, prdisc_band->isfy, prdisc_band->isfz};
        const double *DP[3] = {p->DXP, p->DYP, p->DZP};
        const double *DN[3] = {p->DXN, p->DYN, p->DZN};

        for(int d = 0; d < 3; ++d)
        {
            const int d1 = (d + 1) % 3, d2 = (d + 2) % 3;
            if(org[d1] != 0 || org[d2] != 0)
                continue;

            const int m0 = (org[d] == 0) ? -3 : 0;
            const int m1 = (org[d] + kn[d] == gn[d]) ? kn[d] + 3 : kn[d];
            for(int m = m0; m < m1; ++m)
            {
                float *t = T[d] + (long)(org[d] + m + 3) * LSD_TW;
                const int M = m + marge;
                if(m >= 0 && m < kn[d])
                    for(int r = 0; r < 6; ++r)
                    {
                        t[2 * r] = (float)qf[d][M][0][r][0];
                        t[2 * r + 1] = (float)qf[d][M][0][r][1];
                        t[12 + r] = (float)cf[d][M][0][r];
                        for(int c = 0; c < 3; ++c)
                            t[18 + 3 * r + c] = (float)isf[d][M][0][r][c];
                    }
                t[36] = (float)(1.0 / DP[d][M]);
                t[37] = (float)DN[d][M];
                t[38] = (float)DP[d][M];
            }
        }
    }

    // ---- the parameters of the kernels that do not change
    lsd_kern::lsd_gp &G = dh->G;
    G.nx = lay.nx;
    G.ny = lay.ny;
    G.nz = lay.nz;
    G.si = (int)lay.si;
    G.sj = (int)lay.sj;
    G.hy = lay.hy;
    G.twod = lay.twod;
    G.band = 0;
    G.nxlo = (glmin[0] == 4);
    G.nxhi = (glmin[1] == 4);
    G.nylo = (twod || glmin[2] == 4);
    G.nyhi = (twod || glmin[3] == 4);
    G.nzlo = (glmin[4] == 4);
    G.nzhi = (glmin[5] == 4);
    G.a = G.b = G.c = 0.0f;
    G.cfl = (float)p->F43;
    G.psi = (float)prdisc_band->psi;
    G.dfac = (float)(twod ? 1.0 / 2.0 : 1.0 / 3.0);

    MPI_Barrier(comm);
    if(p->mpirank == 0 && copied)
        std::memcpy(dh->own, dh->mem, (size_t)lay.bytes);

    dh->on = 1;

    if(p->mpirank == 0)
        cout << kindname << ": the reinitialisation of the level set on the device: " << dev->name() << " - the whole "
             << lay.nx << " x " << lay.ny << " x " << lay.nz << " grid for " << nprocs << " rank" << (nprocs > 1 ? "s" : "")
             << ", single precision, the state in double on the CPU" << (copied ? " (memory copied)" : "") << endl;
}

//  One reinitialisation of f on the device; false: not on the device, the caller does it on the CPU.
//  frk1 and frk2 hold the ghost values of the inflow and the outflow (fsfrkin, fsfrkout); band: the
//  mask of the narrow band (F 48) or nullptr.
bool reini_RK3::device_start(lexer *p, fdm *a, ghostcell *pgc, field &f, const unsigned char *bandmask)
{
    if(devtried == 0)
        device_setup(p, a, pgc);

    if(dh == nullptr || dh->on == 0)
        return false;

    const lsd_layout &lay = dh->lay;
    float *F = (float *)(dh->mem + lay.off[LSD_F]);
    float *F1 = (float *)(dh->mem + lay.off[LSD_F1]);
    float *F2 = (float *)(dh->mem + lay.off[LSD_F2]);
    unsigned char *MK = (unsigned char *)(dh->mem + lay.off[LSD_MASK]);
    const int ox = p->origin_i, oy = p->origin_j, oz = p->origin_k;
    const int nz = p->knoz;

    // ---- this rank's block of phi into the device, a column at a time (k contiguous on both sides)
    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            k = 0;
            const double *src = f.V + (IJK);
            float *dst = F + lay.q(ox + i, oy + j, oz);
            for(int n = 0; n < nz; ++n)
                dst[n] = (float)src[n];

            if(bandmask != nullptr)
                std::memcpy(MK + lay.q(ox + i, oy + j, oz), bandmask + (IJK), (size_t)nz);
        }

    //  the ghost values kept at the inflow and the outflow: those of f, and of the stage fields
    for(int s = 0; s < 2; ++s)
        if(dh->fixed[s] == 1 && ((s == 0 && ox == 0) || (s == 1 && ox + p->knox == p->gknox)))
            for(int m = 1; m <= 3; ++m)
            {
                i = (s == 0) ? -m : p->knox - 1 + m;
                for(j = 0; j < p->knoy; ++j)
                {
                    k = 0;
                    const long q = lay.q(ox + i, oy + j, oz), c = IJK;
                    for(int n = 0; n < nz; ++n)
                    {
                        F[q + n] = (float)f.V[c + n];
                        F1[q + n] = (float)frk1.V[c + n];
                        F2[q + n] = (float)frk2.V[c + n];
                    }
                }
            }

    // ---- all pseudo-time steps on the device
    MPI_Barrier(dh->comm);

    int ok = 1;
    std::string err;
    if(p->mpirank == 0)
    {
        levelset_device *dev = dh->dev;
        const double t0 = pgc->timer();

        if(dh->own != nullptr)
        {
            const long nb = lay.n * 4;
            std::memcpy(dh->own + lay.off[LSD_F], dh->mem + lay.off[LSD_F], (size_t)nb);
            std::memcpy(dh->own + lay.off[LSD_F1], dh->mem + lay.off[LSD_F1], (size_t)nb);
            std::memcpy(dh->own + lay.off[LSD_F2], dh->mem + lay.off[LSD_F2], (size_t)nb);
            std::memcpy(dh->own + lay.off[LSD_MASK], dh->mem + lay.off[LSD_MASK], (size_t)lay.n);
        }

        lsd_kern::lsd_gp G = dh->G;
        G.band = (bandmask != nullptr) ? 1 : 0;
        dev->reinit(G, reiniter);
        ok = dev->sync(err) ? 1 : 0;

        if(ok && dh->own != nullptr)
            std::memcpy(dh->mem + lay.off[LSD_F], dh->own + lay.off[LSD_F], (size_t)(lay.n * 4));

        dh->tdev += pgc->timer() - t0;
        ++dh->calls;
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, dh->comm);

    if(!ok)
    {
        if(p->mpirank == 0)
            cout << "F 49: " << err << " - the reinitialisation of the level set runs on the CPU from here on" << endl;
        device_release();
        return false;
    }

    // ---- the increment of the device into the field in double
    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            k = 0;
            double *dst = f.V + (IJK);
            const float *src = F + lay.q(ox + i, oy + j, oz);
            for(int n = 0; n < nz; ++n)
                dst[n] += (double)src[n] - (double)(float)dst[n];
        }

    pgc->start4(p, f, gcval);

    return true;
}
