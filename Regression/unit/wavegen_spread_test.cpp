// Standalone test of the spread of the relaxation-zone wave theory over the ranks (src/wavegen_spread.h,
// NHFLOW Wave Generation Spread patches 0002-0004) and of the rank tags of the cached-point groups
// (src/wave_lib_zgroup.h).
// Architect: Hans Bihs
//
// Build and run (an MPI library; 1 to 8 ranks):
//   mpicxx -O2 -std=c++20 -I../../src wavegen_spread_test.cpp ../../src/wavegen_spread.cpp -o wavegen_spread_test
//   mpirun -np 4 ./wavegen_spread_test
//
// Checks (exit code 1 on a failure):
//   1. the zone on the first ranks only (a wave tank): every point gets exactly one evaluator, the units
//      stay whole, the parts are contiguous in the order of the ranks and their points, the largest
//      share at most the mean plus the largest unit
//   2. exchange there and back with a variable number of values per point: every owner gets back, in the
//      order it sent, the values of its points
//   3. one unit holding all points of a rank (a group across all columns): on one evaluator
//   4. no point on any rank: build returns false
//   5. wave_lib_zgroup::build with tags: points with the same phases and different tags in different
//      groups, without tags in one; the groups of one tag those of the tag's points alone

#include "wave_lib_zgroup.h"
#include "wavegen_spread.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <vector>

static int fails = 0;
static int me = 0, P = 1;

static void check(bool c, const char *what)
{
    int ok = c ? 1 : 0, all = 0;
    MPI_Allreduce(&ok, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(me == 0)
        std::printf("%s %s\n", all ? "ok  " : "FAIL", what);
    if(!all)
        ++fails;
}

// points of this rank: n, unit of point q = q / usize (usize points per unit), weight 1 + q % 3
static void setup(int n, int usize, std::vector<int> &unit, std::vector<double> &w)
{
    unit.resize(n);
    w.resize(n);
    for(int q = 0; q < n; ++q)
    {
        unit[q] = q / usize;
        w[q] = 1.0 + double(q % 3);
    }
}

static void test_spread(int n, int usize, const char *name)
{
    std::vector<int> unit;
    std::vector<double> w;
    setup(n, usize, unit, w);

    wavegen_spread s;
    const bool on = s.build(MPI_COMM_WORLD, unit, w);

    char t[256];
    std::snprintf(t, sizeof(t), "%s: build", name);
    check(on, t);
    if(!on)
        return;

    // 1. every point once, units whole on one evaluator
    bool ok = int(s.send.size()) == n && int(s.pos.size()) == n;
    std::vector<int> evq(n, -1);
    size_t m = 0;
    for(int e = 0; e < P; ++e)
        for(int c = 0; c < s.send_cnt[e]; ++c, ++m)
            evq[s.send[m]] = e;
    for(int q = 0; q < n; ++q)
    {
        ok = ok && evq[q] >= 0 && s.send[s.pos[q]] == q;
        if(q > 0 && unit[q] == unit[q - 1])
            ok = ok && evq[q] == evq[q - 1];
        if(q > 0)
            ok = ok && evq[q] >= evq[q - 1];  // contiguous: my points to non-decreasing evaluators
    }
    std::snprintf(t, sizeof(t), "%s: every point one evaluator, units whole, in order", name);
    check(ok, t);

    // contiguity over the ranks: the first evaluator of rank r+1 >= the last of rank r
    int first = n > 0 ? evq[0] : P, last = n > 0 ? evq[n - 1] : -1;
    std::vector<int> F(P), L(P);
    MPI_Allgather(&first, 1, MPI_INT, F.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(&last, 1, MPI_INT, L.data(), 1, MPI_INT, MPI_COMM_WORLD);
    int mx = -1;
    ok = true;
    for(int r = 0; r < P; ++r)
    {
        if(F[r] < P)
            ok = ok && F[r] >= mx;
        mx = std::max(mx, L[r]);
    }
    std::snprintf(t, sizeof(t), "%s: parts contiguous over the ranks", name);
    check(ok, t);

    std::snprintf(t, sizeof(t), "%s: largest share %.2f <= mean %.2f + largest unit %.2f", name, s.wmax, s.wmean, s.wunit);
    check(s.wmax <= s.wmean + s.wunit + 1.0e-9, t);

    // 2. there and back: point q of rank r sends (q % 4) + 1 values, r*1e6 + q*10 + v; the evaluator returns
    //    for each point twice as many values, each value x2 + 1
    std::vector<double> sb, rb, bb, back;
    std::vector<int> sc(P, 0), rc, bc(P, 0), brc;
    m = 0;
    for(int e = 0; e < P; ++e)
        for(int c = 0; c < s.send_cnt[e]; ++c, ++m)
        {
            const int q = s.send[m];
            const int nv = q % 4 + 1;
            sb.push_back(double(nv));
            for(int v = 0; v < nv; ++v)
                sb.push_back(1.0e6 * me + 10.0 * q + v);
            sc[e] += nv + 1;
        }
    s.exchange(sb, sc, rb, rc);

    size_t k = 0;
    int np = 0;
    for(int r = 0; r < P; ++r)
    {
        size_t end = k + size_t(rc[r]);
        while(k < end)
        {
            const int nv = int(rb[k++]);
            for(int v = 0; v < nv; ++v)
            {
                const double x = rb[k++];
                bb.push_back(2.0 * x + 1.0);
                bb.push_back(2.0 * x + 1.0);
            }
            bc[r] += 2 * nv;
            ++np;
        }
    }
    ok = np == int(s.ev_owner.size());
    s.exchange(bb, bc, back, brc);

    // back in the order sent
    k = 0;
    m = 0;
    for(int e = 0; e < P; ++e)
        for(int c = 0; c < s.send_cnt[e]; ++c, ++m)
        {
            const int q = s.send[m];
            for(int v = 0; v < q % 4 + 1; ++v)
            {
                const double x = 2.0 * (1.0e6 * me + 10.0 * q + v) + 1.0;
                ok = ok && back[k] == x && back[k + 1] == x;
                k += 2;
            }
        }
    ok = ok && k == back.size();
    std::snprintf(t, sizeof(t), "%s: exchange there and back, variable sizes", name);
    check(ok, t);
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    if(me == 0)
        std::printf("wavegen_spread_test on %d ranks\n", P);

    // 1, 2: the zone on rank 0 only (a tank), then on the first half of the ranks (a basin), single points
    // and units of 7 points (rows of a long-crested sea)
    test_spread(me == 0 ? 1000 : 0, 1, "tank, single points");
    test_spread(me == 0 ? 1000 : 0, 7, "tank, units of 7");
    test_spread(2 * me < P || P == 1 ? 300 + 17 * me : 0, 1, "basin, single points");
    test_spread(2 * me < P || P == 1 ? 300 + 17 * me : 0, 12, "basin, units of 12");
    test_spread(5 + me, 1, "all ranks, few points");

    // 3. one unit per rank
    {
        std::vector<int> unit(me < 2 ? 500 : 0, 0);
        std::vector<double> w(unit.size(), 1.0);
        wavegen_spread s;
        const bool on = s.build(MPI_COMM_WORLD, unit, w);
        bool ok = on;
        int ne = 0;
        for(int e = 0; e < P; ++e)
            if(s.send_cnt[e] > 0)
                ++ne;
        ok = ok && (unit.empty() ? ne == 0 : ne == 1);
        check(ok, "one unit per rank: all its points on one evaluator");
    }

    // 4. no points
    {
        std::vector<int> unit;
        std::vector<double> w;
        wavegen_spread s;
        check(!s.build(MPI_COMM_WORLD, unit, w), "no point on any rank: off");
    }

    // 5. zgroup with tags: one direction (along x): the points of a column x share the phases
    if(me == 0)
    {
        const double cb[2] = {1.0, 1.0}, sb[2] = {0.0, 0.0};
        std::vector<double> x, y;
        std::vector<int> tag;
        for(int a = 0; a < 4; ++a)
            for(int b = 0; b < 6; ++b)
            {
                x.push_back(1.5 * a);
                y.push_back(0.5 * b);
                tag.push_back(b < 3 ? 0 : 1);
            }

        wave_lib_zgroup z0, z1, za;
        z0.build(x, y, 2, cb, sb, 1.0, 10.0);
        z1.build(x, y, 2, cb, sb, 1.0, 10.0, &tag);

        bool ok = z0.G.size() == 4 && z1.G.size() == 8;
        for(size_t q = 0; q < x.size(); ++q)
            for(size_t r = 0; r < x.size(); ++r)
            {
                ok = ok && ((z0.gq[q] == z0.gq[r]) == (x[q] == x[r]));
                ok = ok && ((z1.gq[q] == z1.gq[r]) == (x[q] == x[r] && tag[q] == tag[r]));
            }

        // the points of tag 0 alone: the same partition as tag 0 within z1
        std::vector<double> xa, ya;
        std::vector<int> ia;
        for(size_t q = 0; q < x.size(); ++q)
            if(tag[q] == 0)
            {
                xa.push_back(x[q]);
                ya.push_back(y[q]);
                ia.push_back(int(q));
            }
        za.build(xa, ya, 2, cb, sb, 1.0, 10.0);
        for(size_t q = 0; q < xa.size(); ++q)
            for(size_t r = 0; r < xa.size(); ++r)
                ok = ok && ((za.gq[q] == za.gq[r]) == (z1.gq[ia[q]] == z1.gq[ia[r]]));

        std::printf("%s zgroup: tags split the groups of the ranks, without tags as before\n", ok ? "ok  " : "FAIL");
        if(!ok)
            ++fails;
    }
    MPI_Bcast(&fails, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if(me == 0)
        std::printf("%s\n", fails == 0 ? "all checks passed" : "FAILED");

    MPI_Finalize();
    return fails == 0 ? 0 : 1;
}
