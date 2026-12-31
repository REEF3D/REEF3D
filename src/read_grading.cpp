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

#include "control.h"
#include "lexer.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <vector>

/*--------------------------------------------------------------------
S 68: sediment fractions from a grading curve

The file grading.dat in the case folder holds the sieve curve, one point per line:

    d [mm]    finer [%]

(lines that do not start with a number are comments; the points in any order; finer as a share 0..1
is taken as such when no value is above 1). The curve is linear in log d between the points. Sediment
finer than the first point is put at the first point, sediment coarser than the last point at the last.

S 68 N, N >= 2 : N fractions of equal width in log d between the first and the last point of the curve
                 (the first point with 100 %), each with the grain size at the geometric mean of its
                 limits and the share of the curve between them
S 68 1         : the sieve intervals of the file are the fractions

The fractions take the place of the S 51 lines (d fa fs, with fs = fa), for the Eulerian mixture and for
the parcels of CPM. S 20 is set to the d50 of the curve.
--------------------------------------------------------------------*/

namespace {
std::vector<double> gr_d, gr_f;  // fractions: grain size [m], share
double gr_d50 = 0.0;

// percent finer at d, linear in log d
double finer(const std::vector<double> &d, const std::vector<double> &P, double x)
{
    if(x <= d.front())
        return P.front();

    if(x >= d.back())
        return P.back();

    size_t m = std::upper_bound(d.begin(), d.end(), x) - d.begin();

    return P[m - 1] + (P[m] - P[m - 1]) * (log(x) - log(d[m - 1])) / (log(d[m]) - log(d[m - 1]));
}

// grain size at the percent finer val
double size_at(const std::vector<double> &d, const std::vector<double> &P, double val)
{
    if(val <= P.front())
        return d.front();

    for(size_t m = 1; m < d.size(); ++m)
        if(val <= P[m])
            return P[m] > P[m - 1] ? exp(log(d[m - 1]) + (val - P[m - 1]) / (P[m] - P[m - 1]) * (log(d[m]) - log(d[m - 1]))) : d[m];

    return d.back();
}
}  // namespace

int control::grading_classes(lexer *p)
{
    gr_d.clear();
    gr_f.clear();

    std::ifstream in("grading.dat");

    if(!in)
    {
        if(p->mpirank == 0)
            cout << endl
                 << "!!! S 68: no 'grading.dat' file found (d [mm], percent finer per line) !!!" << endl
                 << endl;
        exit(1);
    }

    std::vector<std::pair<double, double>> pts;
    std::string line;

    while(std::getline(in, line))
    {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::replace(line.begin(), line.end(), ';', ' ');

        std::istringstream ls(line);
        double dv, pv;

        if(ls >> dv >> pv && dv > 0.0)
            pts.push_back({dv, pv});
    }

    std::sort(pts.begin(), pts.end());

    std::vector<double> d, P;
    double pmax = 0.0;

    for(auto &q : pts)
    {
        // one value per grain size, a curve that does not fall
        if(!d.empty() && q.first <= d.back() * (1.0 + 1.0e-12))
        {
            P.back() = MAX(P.back(), q.second);
            continue;
        }

        d.push_back(1.0e-3 * q.first);
        P.push_back(d.size() > 1 ? MAX(q.second, P.back()) : q.second);
        pmax = MAX(pmax, P.back());
    }

    if(d.size() < 2 || pmax <= 0.0)
    {
        if(p->mpirank == 0)
            cout << endl
                 << "!!! S 68: grading.dat needs at least two points d [mm], percent finer !!!" << endl
                 << endl;
        exit(1);
    }

    // shares 0..1 or percent; the coarsest point is 100 %
    const double scale = pmax <= 1.0 ? 1.0 : 100.0;

    for(auto &v : P)
        v = MIN(MAX(v / scale, 0.0), 1.0);

    P.back() = 1.0;

    // the first point with 100 % ends the curve
    size_t ne = d.size();

    for(size_t m = 0; m < d.size(); ++m)
        if(P[m] >= 1.0)
        {
            ne = m + 1;
            break;
        }

    d.resize(ne);
    P.resize(ne);

    gr_d50 = size_at(d, P, 0.5);

    if(S68 == 1)
    {
        // the sieve intervals; sediment finer than the first point goes into the first interval
        for(size_t m = 1; m < d.size(); ++m)
        {
            double f = P[m] - P[m - 1] + (m == 1 ? P[0] : 0.0);

            if(f > 0.0)
            {
                gr_d.push_back(sqrt(d[m - 1] * d[m]));
                gr_f.push_back(f);
            }
        }
    }

    else
    {
        const int N = S68;
        const double l0 = log(d.front()), l1 = log(d.back());

        for(int q = 0; q < N; ++q)
        {
            const double da = exp(l0 + (l1 - l0) * double(q) / double(N));
            const double db = exp(l0 + (l1 - l0) * double(q + 1) / double(N));
            double f = finer(d, P, db) - finer(d, P, da) + (q == 0 ? P[0] : 0.0);

            // the last fraction takes the rest (round-off of the limits)
            if(q == N - 1)
                f = 1.0 - finer(d, P, da) + (q == 0 ? P[0] : 0.0);

            if(f > 0.0)
            {
                gr_d.push_back(sqrt(da * db));
                gr_f.push_back(f);
            }
        }
    }

    static bool shown = false;

    if(p->mpirank == 0 && !shown)
    {
        shown = true;
        cout << "S 68: grading curve grading.dat with " << d.size() << " points, " << 1.0e3 * d.front() << " to " << 1.0e3 * d.back() << " mm, d50 = " << 1.0e3 * gr_d50 << " mm" << endl;

        for(size_t q = 0; q < gr_d.size(); ++q)
            cout << "  fraction " << q + 1 << "  d = " << 1.0e3 * gr_d[q] << " mm   share = " << gr_f[q] << endl;
    }

    return int(gr_d.size());
}

// the fractions of the curve as S 51 d fa fs, S 20 the d50 of the curve
void control::read_grading(lexer *p)
{
    S51 = int(gr_d.size());

    for(int q = 0; q < S51; ++q)
    {
        S51_d[q] = gr_d[q];
        S51_fa[q] = gr_f[q];
        S51_fs[q] = gr_f[q];
    }

    if(p->mpirank == 0 && fabs(S20 - gr_d50) > 1.0e-12)
        cout << "S 68: S 20 set to the d50 of the grading curve, " << gr_d50 << " m (was " << S20 << " m)" << endl;

    S20 = gr_d50;
}
