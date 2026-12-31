// REEFMG coarse-grid agglomeration (N 15 1) on many ranks, with a real MPI.
// Architect: Hans Bihs
//
// Build and run (any MPI; --oversubscribe where there are fewer cores than ranks):
//   mpicxx -O2 -std=c++20 -I../../src reefmg_agglomeration_test.cpp ../../src/reefmg_core.cpp
//          ../../src/reefmg_device.cpp ../../src/reefmg_device_metal.cpp -o reefmg_agglomeration_test
//   for n in 1 2 3 4 6 8 12 16 24 32; do mpirun --oversubscribe -np $n ./reefmg_agglomeration_test || break; done
// (on macOS add -framework Metal -framework Foundation as for REEF3D, or leave out reefmg_device_metal.cpp
// where the build has no Metal)
//
// The problem is the one the agglomeration is there for, the CFD pressure: Neumann at every face but
// the top of the last four columns in x (the outflow, Dirichlet), a stretched grid in x, a solid block
// of inactive cells and a bottom step, eight layers.  It is solved with BiCGStab to 1e-10 on the
// MPI_Dims_create decomposition of the ranks and on np x 1, each with N 15 0 and N 15 1, and on one
// rank (rank 0 alone) as the reference.  Checks, for each decomposition:
//   - both converge, and N 15 1 gives the solution of one rank to 1e-7 of its maximum
//   - N 15 1 needs at most two iterations more than one rank (N 15 0: the count grows with the ranks)
//   - the stages end on one rank; with one group (up to 3 x 3 ranks, up to 7 in a row) the leader holds
//     the coarsest grid, otherwise the largest block gathered on one rank is bounded whatever the
//     number of ranks (patch REEFMG/0020: before it every rank held all of the coarsest grid, 146 k
//     cells on 124 ranks in a 1.84 M-cell CFD run)
//   - the solve, run twice, is bitwise the same (the stages are deterministic)
// The log line has the stages, the largest gathered block, the iterations and the solve time (with
// oversubscribed ranks the time says little).
// ./reefmg_agglomeration_test bench GX GY NZ: the same on a grid of your choice, no checks.

#include "reefmg_core.h"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <string>
#include <vector>

namespace {
int nfail = 0, myid = 0;

void check(bool ok, const std::string &what)
{
    if(myid == 0)
        std::printf("%s  %s\n", ok ? "  PASS" : "  FAIL", what.c_str());
    if(!ok)
        ++nfail;
}

std::string sfmt(const char *f, ...)
{
    char b[600];
    va_list ap;
    va_start(ap, f);
    std::vsnprintf(b, sizeof(b), f, ap);
    va_end(ap);
    return b;
}

// ------------------------------------------------------------ the problem
struct grid
{
    int gx, gy, nz;
};

double width_x(const grid &g, int i)
{
    i = std::max(0, std::min(g.gx - 1, i));
    return 1.0 + 0.6 * std::sin(0.07 * i) * std::sin(0.07 * i);
}
double width_y(const grid &g, int j)
{
    (void)g;
    (void)j;
    return 1.0;
}
double height(const grid &g, int k) { return 0.5 * std::pow(1.08, k) * 8.0 / g.nz; }

bool active(const grid &g, int i, int j, int k)
{
    if(i < 0 || i >= g.gx || j < 0 || j >= g.gy || k < 0 || k >= g.nz)
        return false;
    if(i >= g.gx / 3 && i < g.gx / 3 + g.gx / 10 + 1 && j >= g.gy / 3 && j < g.gy / 3 + g.gy / 5 + 1)
        return false;  // solid block
    if(g.nz > 2 && i >= g.gx / 2 && i < g.gx / 2 + g.gx / 8 && k < g.nz / 4)
        return false;  // bottom step
    return true;
}

struct block
{
    int ox, oy, nx, ny, nz;
    std::vector<double> dxn, dyn, P, N, S, W, E, T, B, F;
    std::vector<char> act;
    long idx(int i, int j, int k) const { return ((long)(i + 1) * (ny + 2) + (j + 1)) * nz + k; }
    long size() const { return (long)(nx + 2) * (ny + 2) * nz; }
};

block make_block(const grid &g, int ox, int oy, int bnx, int bny)
{
    block b;
    b.ox = ox;
    b.oy = oy;
    b.nx = bnx;
    b.ny = bny;
    b.nz = g.nz;
    b.dxn.resize(bnx + 2);
    b.dyn.resize(bny + 2);
    for(int i = -1; i <= bnx; ++i)
        b.dxn[i + 1] = width_x(g, ox + i);
    for(int j = -1; j <= bny; ++j)
        b.dyn[j + 1] = width_y(g, oy + j);
    const long n = b.size();
    b.P.assign(n, 0.0);
    b.N.assign(n, 0.0);
    b.S.assign(n, 0.0);
    b.W.assign(n, 0.0);
    b.E.assign(n, 0.0);
    b.T.assign(n, 0.0);
    b.B.assign(n, 0.0);
    b.F.assign(n, 0.0);
    b.act.assign(n, 0);

    for(int i = 0; i < bnx; ++i)
        for(int j = 0; j < bny; ++j)
            for(int k = 0; k < g.nz; ++k)
            {
                const int I = ox + i, J = oy + j;
                const long q = b.idx(i, j, k);
                if(!active(g, I, J, k))
                {
                    b.P[q] = 1.0;
                    continue;
                }
                b.act[q] = 1;

                const double hx = width_x(g, I), hy = width_y(g, J), h = height(g, k);
                double n_ = 0, s = 0, w = 0, e = 0, t = 0, bb = 0, dir = 0;
                if(active(g, I + 1, J, k))
                    n_ = -1.0 / (0.5 * (hx + width_x(g, I + 1)) * hx);
                if(active(g, I - 1, J, k))
                    s = -1.0 / (0.5 * (hx + width_x(g, I - 1)) * hx);
                if(active(g, I, J + 1, k))
                    w = -1.0 / (0.5 * (hy + width_y(g, J + 1)) * hy);
                if(active(g, I, J - 1, k))
                    e = -1.0 / (0.5 * (hy + width_y(g, J - 1)) * hy);
                if(active(g, I, J, k + 1))
                    t = -1.0 / (0.5 * (h + height(g, k + 1)) * h);
                if(active(g, I, J, k - 1))
                    bb = -1.0 / (0.5 * (h + height(g, k - 1)) * h);
                if(k == g.nz - 1 && I >= g.gx - 4)
                    dir = 2.0 / (h * h);  // the outflow: Dirichlet 0 at the top
                b.N[q] = n_;
                b.S[q] = s;
                b.W[q] = w;
                b.E[q] = e;
                b.T[q] = t;
                b.B[q] = bb;
                b.P[q] = -(n_ + s + w + e + t + bb) + dir;
                b.F[q] = std::sin(0.11 * I) * std::cos(0.09 * J) * (1.0 + 0.1 * k) + 0.2 * std::sin(1.7 * I + 2.3 * J + 0.7 * k);
            }
    return b;
}

struct result
{
    int it = 0;
    double relres = 0.0, time = 0.0;
    bool agg = false;
    std::string info;
    long coarse = 0;
    std::vector<double> u;  // global interior solution, (i,j,k) k fastest, rank 0 only
};

// solve on the ranks of comm (a Cartesian npx x npy decomposition is made of them)
result solve(MPI_Comm world, const grid &g, int npx, int npy, int n15)
{
    int rank = 0, np = 1;
    MPI_Comm_rank(world, &rank);
    MPI_Comm_size(world, &np);

    int dims[2] = {npx, npy}, per[2] = {0, 0};
    MPI_Comm cart;
    MPI_Cart_create(world, 2, dims, per, 0, &cart);
    int crd[2];
    MPI_Cart_coords(cart, rank, 2, crd);

    // blocks as DIVEMesh cuts them: the first (n % np) blocks one cell wider
    std::vector<int> ox(npx + 1, 0), oy(npy + 1, 0);
    for(int c = 0; c < npx; ++c)
        ox[c + 1] = ox[c] + g.gx / npx + (c < g.gx % npx ? 1 : 0);
    for(int c = 0; c < npy; ++c)
        oy[c + 1] = oy[c] + g.gy / npy + (c < g.gy % npy ? 1 : 0);
    const block b = make_block(g, ox[crd[0]], oy[crd[1]], ox[crd[0] + 1] - ox[crd[0]], oy[crd[1] + 1] - oy[crd[1]]);

    result out;
    {
        reefmg_core mg;
        mg.set_precision(64);
        mg.set_agglomeration(n15);
        if(!mg.setup(cart, b.nx, b.ny, b.nz, g.gx, g.gy, 0, b.dxn.data(), b.dyn.data()))
        {
            std::fprintf(stderr, "setup failed: %s\n", mg.err());
            MPI_Abort(world, 2);
        }

        sc_level &L = mg.fine();
        for(long q = 0; q < L.size(); ++q)
        {
            L.p[q] = b.P[q];
            L.n[q] = b.N[q];
            L.s[q] = b.S[q];
            L.w[q] = b.W[q];
            L.e[q] = b.E[q];
            L.t[q] = b.T[q];
            L.b[q] = b.B[q];
            L.act[q] = b.act[q];
            L.f[q] = b.F[q];
            L.u[q] = 0.0;
        }

        MPI_Barrier(cart);
        const double t0 = MPI_Wtime();
        mg.coarsen();
        out.it = mg.solve_auto(1.0e-10, 300, out.relres, 1, 1, 1);
        MPI_Barrier(cart);
        out.time = MPI_Wtime() - t0;
        out.agg = mg.agglomerated();
        out.info = mg.agglomeration_info();
        out.coarse = mg.agglomerated_cells();

        // the solution, gathered onto rank 0 in global order
        std::vector<double> mine((long)b.nx * b.ny * b.nz);
        long m = 0;
        for(int i = 0; i < b.nx; ++i)
            for(int j = 0; j < b.ny; ++j)
                for(int k = 0; k < b.nz; ++k)
                    mine[m++] = L.u[L.idx(i, j, k)];
        int cnt = (int)mine.size();
        std::vector<int> cnts(np), disp(np, 0), meta(4 * np);
        int me4[4] = {b.ox, b.oy, b.nx, b.ny};
        MPI_Gather(&cnt, 1, MPI_INT, cnts.data(), 1, MPI_INT, 0, cart);
        MPI_Gather(me4, 4, MPI_INT, meta.data(), 4, MPI_INT, 0, cart);
        for(int r = 1; r < np; ++r)
            disp[r] = disp[r - 1] + cnts[r - 1];
        std::vector<double> all(rank == 0 ? (long)g.gx * g.gy * g.nz : 1);
        MPI_Gatherv(mine.data(), cnt, MPI_DOUBLE, all.data(), cnts.data(), disp.data(), MPI_DOUBLE, 0, cart);
        if(rank == 0)
        {
            out.u.assign((long)g.gx * g.gy * g.nz, 0.0);
            for(int r = 0; r < np; ++r)
            {
                const int rox = meta[4 * r], roy = meta[4 * r + 1], rnx = meta[4 * r + 2], rny = meta[4 * r + 3];
                long mm = disp[r];
                for(int i = 0; i < rnx; ++i)
                    for(int j = 0; j < rny; ++j)
                        for(int k = 0; k < g.nz; ++k)
                            out.u[(((long)(rox + i)) * g.gy + (roy + j)) * g.nz + k] = all[mm++];
            }
        }
    }
    MPI_Comm_free(&cart);
    return out;
}

double maxrel(const std::vector<double> &a, const std::vector<double> &b)
{
    double d = 0.0, m = 0.0;
    for(size_t q = 0; q < a.size(); ++q)
    {
        d = std::max(d, std::fabs(a[q] - b[q]));
        m = std::max(m, std::fabs(a[q]));
    }
    return m > 0.0 ? d / m : d;
}

// FNV-1a of the bits of the solution: bitwise comparisons across builds (validation A/B)
unsigned long long hash(const std::vector<double> &u)
{
    unsigned long long h = 1469598103934665603ull;
    const unsigned char *c = (const unsigned char *)u.data();
    for(size_t q = 0; q < u.size() * sizeof(double); ++q)
    {
        h ^= c[q];
        h *= 1099511628211ull;
    }
    return h;
}
}  // namespace

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int np = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    MPI_Comm_size(MPI_COMM_WORLD, &np);

    const bool bench = (argc > 1 && std::strcmp(argv[1], "bench") == 0);
    grid g{96, 64, 8};
    if(bench && argc > 4)
    {
        g.gx = std::atoi(argv[2]);
        g.gy = std::atoi(argv[3]);
        g.nz = std::atoi(argv[4]);
    }

    // the reference: rank 0 alone
    result ref;
    {
        MPI_Comm self;
        MPI_Comm_split(MPI_COMM_WORLD, myid == 0 ? 0 : MPI_UNDEFINED, 0, &self);
        if(myid == 0)
        {
            ref = solve(self, g, 1, 1, 0);
            MPI_Comm_free(&self);
        }
        MPI_Bcast(&ref.it, 1, MPI_INT, 0, MPI_COMM_WORLD);
    }

    if(myid == 0)
        std::printf("REEFMG agglomeration on %d ranks, grid %d x %d x %d; one rank: %d iterations, %.3f s\n",
                    np, g.gx, g.gy, g.nz, ref.it, ref.time);

    int d2[2] = {0, 0};
    MPI_Dims_create(np, 2, d2);
    std::vector<std::pair<int, int>> decomp = {{d2[0], d2[1]}};
    if(np > 1 && d2[1] != 1)
        decomp.push_back({np, 1});

    for(const auto &d : decomp)
    {
        const result off = solve(MPI_COMM_WORLD, g, d.first, d.second, 0);
        const result on = solve(MPI_COMM_WORLD, g, d.first, d.second, 1);
        const std::string tag = sfmt("%d x %d", d.first, d.second);

        if(myid == 0)
            std::printf("  %-8s N 15 0: %3d it %.3f s | N 15 1: %3d it %.3f s, %s, coarsest grid %ld cells, hash %016llx\n",
                        tag.c_str(), off.it, off.time, on.it, on.time,
                        on.agg ? on.info.c_str() : "not agglomerated", on.coarse, myid == 0 ? hash(on.u) : 0ull);

        if(bench)
            continue;

        //  the checks read rank 0's results (the solution, the stages)
        if(myid == 0)
        {
            check(off.relres <= 1.0e-10 && on.relres <= 1.0e-10,
                  tag + sfmt(": both converge (relres %.1e, %.1e)", off.relres, on.relres));
            check(maxrel(ref.u, on.u) < 1.0e-7, tag + sfmt(": N 15 1 = one rank to %.1e", maxrel(ref.u, on.u)));
            check(on.it <= ref.it + 2, tag + sfmt(": N 15 1 needs %d iterations, one rank %d", on.it, ref.it));
            if(np > 1)
            {
                check(on.agg, tag + ": agglomerated");
                const std::string &s = on.info;
                check(s.find("-> 1 ranks") != std::string::npos, tag + ": the stages end on one rank");
                long blk = 0;
                const size_t a = s.find("at most ");
                if(a != std::string::npos)
                    blk = std::atol(s.c_str() + a + 8);
                //  a stage gathers at most 3 x 3 (7 in a row) blocks of fewer than 8 x 8 columns
                //  (a direction that cannot coarsen aside), whatever the number of ranks
                const long bound = (long)9 * 49 * g.nz;
                const bool onegroup = (d.first > 1 && d.second > 1) ? (d.first < 4 && d.second < 4) : (np < 8);
                if(onegroup)
                    check(blk == on.coarse, tag + ": one group, the leader holds the coarsest grid");
                check(blk <= std::max(bound, on.coarse <= bound ? on.coarse : 0L),
                      tag + sfmt(": the largest gathered block, %.0f cells, is bounded (%.0f; the coarsest grid %.0f)",
                                 (double)blk, (double)bound, (double)on.coarse));
            }
        }
        const result again = solve(MPI_COMM_WORLD, g, d.first, d.second, 1);
        if(myid == 0)
            check(hash(again.u) == hash(on.u) && again.it == on.it, tag + ": the same solve again, bitwise");
    }

    int tf = 0;
    MPI_Allreduce(&nfail, &tf, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(myid == 0)
        std::printf(tf ? "%d FAILED\n" : "all passed\n", tf);
    MPI_Finalize();
    return tf ? 1 : 0;
}
