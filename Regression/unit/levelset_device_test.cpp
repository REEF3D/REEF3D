// Standalone test of the level set device (F 49): the reinitialisation kernel of
// src/levelset_device_kernels.h on the reference device (F 49 2, any machine) and on the
// Apple Silicon GPU (F 49 1, on macOS).
// Architect: Hans Bihs
//
// No MPI and no REEF3D grid: the test fills the layout of the device itself, with the
// WENO5 coefficients of a uniform grid in the form of weno_nug_func.  The device path
// against the CPU reinitialisation of REEF3D is covered by the regression cases *_f49_2.
//
// Build (any machine; on macOS the Metal GPU is tested as well):
//   c++ -O2 -std=c++20 -I../../src levelset_device_test.cpp ../../src/levelset_device.cpp
//       ../../src/levelset_device_metal.cpp -o levelset_device_test
// Run:
//   ./levelset_device_test                         checks (exit code 1 on a failure)
//   ./levelset_device_test bench NX NY NZ [ITER]   timing of one reinitialisation (NY 1: 2D)
//
// Checks, on the reference device and (if built) on Metal:
//   1. a plane, an exact signed distance, is not moved (1e-5 cells), with zero gradient
//      sides and with kept ghost values in x
//   2. a distorted wavy surface: the gradient in the band goes to 1 and the zero level
//      stays where it was (0.2 cells: the field is far from a distance)
//   3. the narrow band: a cell outside the mask keeps its bits, a cell inside is the
//      result without a mask where its stencils stay inside
//   4. 2D (one cell in y, no halo there) is the 3D result of a field uniform in y (1e-5 cells)
//   5. Metal = the reference device within 3 cells of the surface (1e-3 cells)

#include "levelset_device.h"
#include "levelset_device_kernels.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {
int fails = 0, checks = 0;

void check(bool ok, const char *what, double val, double lim)
{
    ++checks;
    if(!ok)
        ++fails;
    printf("  %s  %-64s %10.3e  (limit %.1e)\n", ok ? "ok  " : "FAIL", what, val, lim);
}

double now()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// the table of a uniform direction: WENO5-HJ of Jiang & Peng in the form of weno_nug_func
void table(float *T, int n, double h)
{
    const double qf[6][2] = {{1.0 / 3.0, 1.0 / 6.0}, {1.0 / 3.0, 1.0 / 6.0}, {1.0 / 3.0, 11.0 / 6.0}, {11.0 / 6.0, 1.0 / 3.0}, {1.0 / 3.0, 1.0 / 6.0}, {1.0 / 3.0, 1.0 / 6.0}};
    const double cf[6] = {0.3, 0.6, 0.1, 0.1, 0.6, 0.3};
    const double isf[3][3] = {{4.0 / 3.0, 11.0 / 3.0, 10.0 / 3.0}, {4.0 / 3.0, 5.0 / 3.0, 4.0 / 3.0}, {4.0 / 3.0, 11.0 / 3.0, 10.0 / 3.0}};
    for(int i = 0; i < n + 6; ++i)
    {
        float *t = T + (long)i * LSD_TW;
        for(int r = 0; r < 6; ++r)
        {
            t[2 * r] = (float)qf[r][0];
            t[2 * r + 1] = (float)qf[r][1];
            t[12 + r] = (float)cf[r];
            for(int m = 0; m < 3; ++m)
                t[18 + 3 * r + m] = (float)isf[r % 3][m];
        }
        t[36] = (float)(1.0 / h);
        t[37] = (float)h;
        t[38] = (float)h;
    }
}

struct problem
{
    lsd_layout lay;
    double h = 0.0;
    levelset_device *dev = nullptr;
    lsd_kern::lsd_gp G;

    ~problem() { delete dev; }

    bool make(int kind, int nx, int ny, int nz, std::string &err)
    {
        const bool twod = (ny == 1);
        lay = lsd_layout(nx, ny, nz, twod);
        h = 1.0 / nz;
        dev = levelset_device_create(kind, err);
        if(!dev)
            return false;
        if(!dev->build(lay, nullptr, err))
            return false;
        table((float *)dev->arr(LSD_TX), nx, h);
        table((float *)dev->arr(LSD_TY), ny, h);
        table((float *)dev->arr(LSD_TZ), nz, h);
        G.nx = nx;
        G.ny = ny;
        G.nz = nz;
        G.si = (int)lay.si;
        G.sj = (int)lay.sj;
        G.hy = lay.hy;
        G.twod = lay.twod;
        G.band = 0;
        G.nxlo = G.nxhi = G.nylo = G.nyhi = G.nzlo = G.nzhi = 1;
        G.a = G.b = G.c = 0.0f;
        G.cfl = 0.55f;
        G.psi = 1.0e-6f;
        G.dfac = (float)(twod ? 0.5 : 1.0 / 3.0);
        return true;
    }

    float *f() { return (float *)dev->arr(LSD_F); }

    // phi(x,y,z) on the cells and, for kept ghost values, on the halo in x of all three fields
    template<class FN>
    void set(FN phi, bool halo_x)
    {
        float *F = f(), *F1 = (float *)dev->arr(LSD_F1), *F2 = (float *)dev->arr(LSD_F2);
        for(int i = (halo_x ? -3 : 0); i < lay.nx + (halo_x ? 3 : 0); ++i)
            for(int j = 0; j < lay.ny; ++j)
                for(int k = 0; k < lay.nz; ++k)
                {
                    const float v = (float)phi((i + 0.5) * h, (j + 0.5) * h, (k + 0.5) * h);
                    const long q = lay.q(i, j, k);
                    F[q] = v;
                    if(i < 0 || i >= lay.nx)
                    {
                        F1[q] = v;
                        F2[q] = v;
                    }
                }
    }

    bool run(int iters, std::string &err)
    {
        dev->reinit(G, iters);
        return dev->sync(err);
    }
};

const double pi = 3.14159265358979323846;

double wavy(double x, double y, double z, double Lx, double Ly)
{
    const double eta = 0.5 + 0.06 * std::sin(2.0 * pi * 2.0 * x / Lx + 0.3) * std::cos(2.0 * pi * y / Ly + 0.2);
    const double s = 1.0 + 0.4 * std::sin(2.0 * pi * 3.0 * x / Lx + 1.0) * std::cos(2.0 * pi * 2.0 * z + 0.4);
    return (eta - z) * s;
}

// largest | |grad phi| - 1 | by central differences in the cells with |phi| < 2 h
double grad_error(problem &P)
{
    const lsd_layout &L = P.lay;
    const float *F = P.f();
    double e = 0.0;
    for(int i = 1; i < L.nx - 1; ++i)
        for(int j = (L.twod ? 0 : 1); j < (L.twod ? 1 : L.ny - 1); ++j)
            for(int k = 1; k < L.nz - 1; ++k)
            {
                const long q = L.q(i, j, k);
                if(std::fabs(F[q]) >= 2.0 * P.h)
                    continue;
                const double gx = (F[q + L.si] - F[q - L.si]) / (2.0 * P.h);
                const double gy = L.twod ? 0.0 : (F[q + L.sj] - F[q - L.sj]) / (2.0 * P.h);
                const double gz = (F[q + 1] - F[q - 1]) / (2.0 * P.h);
                e = std::max(e, std::fabs(std::sqrt(gx * gx + gy * gy + gz * gz) - 1.0));
            }
    return e;
}

// height of the zero level in the column (i,j), in cells; -1 if none
double zero_level(problem &P, int i, int j)
{
    const lsd_layout &L = P.lay;
    const float *F = P.f();
    for(int k = 0; k < L.nz - 1; ++k)
    {
        const double a = F[L.q(i, j, k)], b = F[L.q(i, j, k + 1)];
        if(a > 0.0 && b <= 0.0)
            return k + a / (a - b);
    }
    return -1.0;
}

std::vector<float> interior(problem &P)
{
    const lsd_layout &L = P.lay;
    std::vector<float> v;
    for(int i = 0; i < L.nx; ++i)
        for(int j = 0; j < L.ny; ++j)
            for(int k = 0; k < L.nz; ++k)
                v.push_back(P.f()[L.q(i, j, k)]);
    return v;
}

double maxdiff(const std::vector<float> &a, const std::vector<float> &b)
{
    double d = 0.0;
    for(size_t n = 0; n < a.size() && n < b.size(); ++n)
        d = std::max(d, (double)std::fabs(a[n] - b[n]));
    return a.size() == b.size() ? d : 1.0e30;
}

// the checks on one device; the results of check 2 (3D) for the comparison of the devices
bool run_checks(int kind, std::vector<float> &res3d)
{
    std::string err;
    {
        problem P;
        if(!P.make(kind, 40, 24, 32, err))
        {
            printf("  device %d: %s\n", kind, err.c_str());
            return false;
        }
        printf("device: %s\n", P.dev->name().c_str());

        // 1. a plane: distance to z = 0.47 + 0.2 (x - 0.5), tilted in x and y
        const double nx = 0.2, ny = 0.1, nn = std::sqrt(1.0 + nx * nx + ny * ny);
        auto plane = [&](double x, double y, double z)
        { return (0.47 + nx * (x - 0.5) + ny * (y - 0.3) - z) / nn; };
        P.G.nxlo = P.G.nxhi = 0;
        P.set(plane, true);
        const std::vector<float> p0 = interior(P);
        if(!P.run(3, err))
        {
            printf("  %s\n", err.c_str());
            return false;
        }
        // away from the zero gradient sides in y and z, where a tilted plane has a kink in its ghost cells
        {
            const lsd_layout &L = P.lay;
            double d = 0.0;
            long n = 0;
            for(int i = 0; i < L.nx; ++i)
                for(int j = 0; j < L.ny; ++j)
                    for(int k = 0; k < L.nz; ++k, ++n)
                        if(j >= 6 && j < L.ny - 6 && k >= 6 && k < L.nz - 6)
                            d = std::max(d, (double)std::fabs(P.f()[L.q(i, j, k)] - p0[n]));
            check(d / P.h < 1.0e-5, "1. plane with kept ghost values in x: not moved (cells)", d / P.h, 1.0e-5);
        }
    }
    {
        // 2. distorted wavy surface, zero gradient on all sides
        problem P;
        if(!P.make(kind, 48, 24, 40, err))
            return false;
        const double Lx = 48 * P.h, Ly = 24 * P.h;
        P.set([&](double x, double y, double z)
              { return wavy(x, y, z, Lx, Ly); }, false);
        const double e0 = grad_error(P);
        std::vector<double> z0;
        for(int i = 0; i < 48; ++i)
            for(int j = 0; j < 24; ++j)
                z0.push_back(zero_level(P, i, j));
        if(!P.run(12, err))
        {
            printf("  %s\n", err.c_str());
            return false;
        }
        const double e1 = grad_error(P);
        double dz = 0.0;
        {
            size_t n = 0;
            for(int i = 0; i < 48; ++i)
                for(int j = 0; j < 24; ++j, ++n)
                    dz = std::max(dz, std::fabs(zero_level(P, i, j) - z0[n]));
        }
        printf("      | |grad phi| - 1 | in the band: %.3f before, %.3f after 12 iterations\n", e0, e1);
        check(e1 < 0.12 && e1 < 0.4 * e0, "2. wavy surface: gradient error in the band after", e1, 0.12);
        check(dz < 0.2, "2. wavy surface: the zero level moved (cells)", dz, 0.2);
        res3d = interior(P);

        // 3. the narrow band
        problem B;
        if(!B.make(kind, 48, 24, 40, err))
            return false;
        B.set([&](double x, double y, double z)
              { return wavy(x, y, z, Lx, Ly); }, false);
        const std::vector<float> b0 = interior(B);
        unsigned char *MK = (unsigned char *)B.dev->arr(LSD_MASK);
        const lsd_layout &L = B.lay;
        const double bw = 10.0 * B.h;
        for(int i = 0; i < L.nx; ++i)
            for(int j = 0; j < L.ny; ++j)
                for(int k = 0; k < L.nz; ++k)
                    MK[L.q(i, j, k)] = (std::fabs(B.f()[L.q(i, j, k)]) < bw) ? 1 : 0;
        B.G.band = 1;
        if(!B.run(1, err))
        {
            printf("  %s\n", err.c_str());
            return false;
        }
        const std::vector<float> b1 = interior(B);
        P.set([&](double x, double y, double z)
              { return wavy(x, y, z, Lx, Ly); }, false);
        if(!P.run(1, err))
            return false;
        const std::vector<float> f1 = interior(P);
        long nout = 0, nchanged = 0;
        double din = 0.0;
        {
            size_t n = 0;
            for(int i = 0; i < L.nx; ++i)
                for(int j = 0; j < L.ny; ++j)
                    for(int k = 0; k < L.nz; ++k, ++n)
                    {
                        if(std::fabs(b0[n]) >= bw)
                        {
                            ++nout;
                            if(std::memcmp(&b0[n], &b1[n], 4) != 0)
                                ++nchanged;
                        }
                        else if(std::fabs(b0[n]) < 2.0 * B.h)
                            din = std::max(din, (double)std::fabs(b1[n] - f1[n]));
                    }
        }
        printf("      %ld cells outside the band\n", nout);
        check(nout > 0 && nchanged == 0, "3. narrow band: cells outside that changed", (double)nchanged, 0.0);
        check(din / B.h < 1.0e-6, "3. narrow band: near the surface = without the mask (cells)", din / B.h, 1.0e-6);
    }
    {
        // 4. 2D against 3D uniform in y
        problem A, B;
        if(!A.make(kind, 64, 1, 40, err) || !B.make(kind, 64, 8, 40, err))
            return false;
        const double Lx = 64 * A.h;
        auto phi = [&](double x, double, double z)
        { return wavy(x, 0.0, z, Lx, 1.0); };
        A.set(phi, false);
        B.set(phi, false);
        if(!A.run(4, err) || !B.run(4, err))
            return false;
        double d = 0.0;
        for(int i = 0; i < 64; ++i)
            for(int k = 0; k < 40; ++k)
                d = std::max(d, (double)std::fabs(A.f()[A.lay.q(i, 0, k)] - B.f()[B.lay.q(i, 3, k)]));
        check(d / A.h < 1.0e-5, "4. 2D = 3D uniform in y (cells)", d / A.h, 1.0e-5);
    }
    return true;
}

int bench(int nx, int ny, int nz, int iters)
{
    printf("reinitialisation on the device: %d x %d x %d = %.2f M cells, %d iterations x 3 stages\n",
           nx, ny, nz, 1.0e-6 * nx * ny * nz, iters);
    const double work = (double)nx * ny * nz * iters * 3;
    std::vector<float> ref;
    for(int kind = 2; kind >= 1; --kind)
    {
        std::string err;
        problem P;
        if(!P.make(kind, nx, ny, nz, err))
        {
            printf("  device %d: %s\n", kind, err.c_str());
            continue;
        }
        const double Lx = nx * P.h, Ly = ny * P.h;
        double t = 1.0e30, tg = 1.0e30;
        const int reps = (kind == 2) ? 1 : 5;
        for(int r = 0; r < reps + (kind == 1 ? 1 : 0); ++r)
        {
            P.set([&](double x, double y, double z)
                  { return wavy(x, y, z, Lx, Ly); }, false);
            P.dev->reset_gpu_time();
            const double t0 = now();
            if(!P.run(iters, err))
            {
                printf("  %s\n", err.c_str());
                return 1;
            }
            const double dt = now() - t0;
            if(r > 0 || reps == 1)
            {
                t = std::min(t, dt);
                tg = std::min(tg, P.dev->gpu_time());
            }
        }
        printf("  %-40s %9.2f ms  %7.3f ns per cell and stage", P.dev->name().c_str(), 1.0e3 * t, 1.0e9 * t / work);
        if(kind == 1)
            printf("   (GPU time %.2f ms)", 1.0e3 * tg);
        printf("\n");
        const std::vector<float> v = interior(P);
        if(kind == 2)
            ref = v;
        else if(!ref.empty())
            printf("  Metal against the reference device: %.2e cells\n", maxdiff(v, ref) / P.h);
    }
    return 0;
}
}  // namespace

int main(int argc, char **argv)
{
    if(argc >= 5 && std::strcmp(argv[1], "bench") == 0)
        return bench(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), argc > 5 ? atoi(argv[5]) : 3);

    std::vector<float> ref, met;
    if(!run_checks(2, ref))
        ++fails;

    std::string err;
    levelset_device *m = levelset_device_create(1, err);
    if(m)
    {
        delete m;
        if(!run_checks(1, met))
            ++fails;
        //  near the surface; away from it the rough field of check 2 has kinks, where round-off decides the
        //  upwind side and the two devices can differ by 1e-3 cells
        double db = 0.0, da = 0.0;
        for(size_t n = 0; n < ref.size() && n < met.size(); ++n)
        {
            const double e = std::fabs(ref[n] - met[n]) * 40.0;
            da = std::max(da, e);
            if(std::fabs(ref[n]) * 40.0 < 3.0)
                db = std::max(db, e);
        }
        if(ref.size() != met.size())
            db = 1.0e30;
        printf("      Metal against the reference device in all cells: %.3e cells\n", da);
        check(db < 1.0e-3, "5. Metal = the reference device where |phi| < 3 cells (cells)", db, 1.0e-3);
    }
    else
        printf("Metal: %s (not tested)\n", err.c_str());

    printf("%d checks, %d failed: %s\n", checks, fails, fails == 0 ? "PASSED" : "FAILED");
    return fails == 0 ? 0 : 1;
}
