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

#include "coral/hydro/coral_hydro_db.h"
#include "coral/hydro/coral_waves.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace coral {

void hydro_db::resize(int N, int n, int m, int nm)
{
    const int nd = 6 * N + nm;
    body.assign(N, body_info());
    mode.assign(nm, mode_info());
    C = MatX::Zero(nd, nd);
    w.assign(n, 0.0);
    beta.assign(m, 0.0);
    A.assign(n, MatX::Zero(nd, nd));
    B.assign(n, MatX::Zero(nd, nd));
    Ainf = MatX::Zero(nd, nd);
    has_ainf = false;
    speed = 0.0;
    Binf.resize(0, 0);
    Cspeed.resize(0, 0);
    X.assign(n, std::vector<VecXc>(m, VecXc::Zero(nd)));
    D.assign(n, std::vector<VecX>(m, VecX::Zero(nd)));
    has_drift = false;
    Q = qtf_store();
    Qs = qtf_store();
    has_qtf = has_qtf_sum = false;
}

void hydro_db::resize_qtf_sum()
{
    Qs.reset(nfreq(), nheading(), ndof());
    Qs.all();
}

void hydro_db::clear_qtf_sum()
{
    Qs.reset(nfreq(), nheading(), ndof());
}

void hydro_db::resize_qtf()
{
    Q.reset(nfreq(), nheading(), ndof());
    Q.all();
}

void hydro_db::clear_qtf(int band)
{
    Q.reset(nfreq(), nheading(), ndof(), band);
}

void hydro_db::check() const
{
    const int nd = ndof(), n = nfreq(), m = nheading();
    if(nbody() < 1)
        throw std::runtime_error("coral::hydro_db: no bodies");
    for(const mode_info &q : mode)
        if(q.body < 0 || q.body >= nbody())
            throw std::runtime_error("coral::hydro_db: a generalized mode on a body that is not there");
    // (the mean drift of a forward-speed database, the added resistance, may stand beside generalized modes)
    if(((has_drift && !has_speed()) || has_qtf || has_qtf_sum) && nmode() > 0)
        throw std::runtime_error("coral::hydro_db: drift forces and QTFs with generalized modes are not supported");
    if(C.rows() != nd || C.cols() != nd)
        throw std::runtime_error("coral::hydro_db: hydrostatics has the wrong size");
    if((int)A.size() != n || (int)B.size() != n || (int)X.size() != n)
        throw std::runtime_error("coral::hydro_db: arrays and frequencies do not match");
    for(int k = 0; k < n; ++k)
    {
        if(k > 0 && !(w[k] > w[k - 1]))
            throw std::runtime_error("coral::hydro_db: frequencies must be ascending");
        if(A[k].rows() != nd || B[k].rows() != nd || (int)X[k].size() != m)
            throw std::runtime_error("coral::hydro_db: wrong size at a frequency");
        if(has_drift && ((int)D.size() != n || (int)D[k].size() != m))
            throw std::runtime_error("coral::hydro_db: drift forces have the wrong size");
    }
    if(has_speed() && (Binf.rows() != nd || Binf.cols() != nd || Cspeed.rows() != nd || Cspeed.cols() != nd || !has_ainf))
        throw std::runtime_error("coral::hydro_db: a forward-speed database needs added_mass_inf, damping_inf and restoring_speed");
    if(has_qtf_sum && (Qs.n != n || Qs.m != m || Qs.zero.size() != nd))
        throw std::runtime_error("coral::hydro_db: the sum-frequency QTF has the wrong size");
    if(has_qtf && (Q.n != n || Q.m != m || Q.zero.size() != nd))
        throw std::runtime_error("coral::hydro_db: the QTF has the wrong size");
}

// linear interpolation in w: index k and weight f (value = (1-f) v[k] + f v[k+1]); -1 below, n-1 above
static void bracket(const std::vector<double> &w, double om, int &k, double &f)
{
    const int n = (int)w.size();
    if(n == 0 || om < w.front())
    {
        k = -1;
        f = 0.0;
        return;
    }
    if(om >= w.back())
    {
        k = n - 1;
        f = 0.0;
        return;
    }
    k = (int)(std::upper_bound(w.begin(), w.end(), om) - w.begin()) - 1;
    f = (om - w[k]) / (w[k + 1] - w[k]);
}

// heading: the two headings j, j2 and the weight fb of j2 (value = (1-fb) v[j] + fb v[j2]). Linear between the
// headings, nearest outside; headings around the full circle (the gap from the last to the first + 360 deg no larger
// than the largest gap between them) periodically, also across the last and the first
static void heading_bracket(const std::vector<double> &beta, double hd, int &j, int &j2, double &fb)
{
    const int m = (int)beta.size();
    j = j2 = 0;
    fb = 0.0;
    if(m < 2)
        return;
    double gap = 0.0;
    for(int i = 0; i + 1 < m; ++i)
        gap = std::max(gap, beta[i + 1] - beta[i]);
    const double wrap = beta.front() + 2.0 * M_PI - beta.back();
    if(m >= 3 && wrap > 0.0 && wrap <= gap * (1.0 + 1e-9) + 1e-12)
    {
        double h = std::fmod(hd - beta.front(), 2.0 * M_PI);
        if(h < 0.0)
            h += 2.0 * M_PI;
        h += beta.front();
        if(h >= beta.back())
        {
            j = m - 1;
            j2 = 0;
            fb = (h - beta.back()) / wrap;
            return;
        }
        j = (int)(std::upper_bound(beta.begin(), beta.end(), h) - beta.begin()) - 1;
        j2 = j + 1;
        fb = (h - beta[j]) / (beta[j + 1] - beta[j]);
        return;
    }
    // a sector of headings: the heading taken into [front, front + 360 deg) first (with the far end nearer to the back)
    {
        double h = std::fmod(hd - beta.front(), 2.0 * M_PI);
        if(h < 0.0)
            h += 2.0 * M_PI;
        if(h - (beta.back() - beta.front()) > 2.0 * M_PI - h)
            h -= 2.0 * M_PI;
        hd = beta.front() + h;
    }
    if(hd <= beta.front())
    {
        j = j2 = 0;
        return;
    }
    if(hd >= beta.back())
    {
        j = j2 = m - 1;
        return;
    }
    j = (int)(std::upper_bound(beta.begin(), beta.end(), hd) - beta.begin()) - 1;
    j2 = j + 1;
    fb = (hd - beta[j]) / (beta[j + 1] - beta[j]);
}

MatX hydro_db::added_mass(double om) const
{
    int k;
    double f;
    bracket(w, om, k, f);
    if(k < 0)
        return A.front();
    if(k >= nfreq() - 1)
        return A.back();
    return (1.0 - f) * A[k] + f * A[k + 1];
}

MatX hydro_db::damping(double om) const
{
    int k;
    double f;
    bracket(w, om, k, f);
    if(k < 0 || (k >= nfreq() - 1 && om > w.back()))
        return MatX::Zero(ndof(), ndof());
    if(k >= nfreq() - 1)
        return B.back();
    return (1.0 - f) * B[k] + f * B[k + 1];
}

std::complex<double> hydro_db::ref_phase(int b, double om, double hd) const
{
    const Vec3 &r = body[b].ref;
    if(r(0) == 0.0 && r(1) == 0.0)
        return 1.0;
    const double k = wave_field::wavenumber(has_speed() ? omega0(om, hd) : om, depth, g);
    return std::exp(std::complex<double>(0.0, -k * (r(0) * std::cos(hd) + r(1) * std::sin(hd))));
}

double hydro_db::omega0(double we, double hd) const
{
    if(!has_speed())
        return we;
    // c w0^2 + w0 - we = 0, c = -U cos(heading)/g; the root continuous at c = 0
    const double c = -speed * std::cos(hd) / g, disc = 1.0 + 4.0 * c * we;
    if(disc < 0.0)
        return std::nan("");
    return 2.0 * we / (1.0 + std::sqrt(disc));
}

VecXc hydro_db::excitation(double om, double hd) const
{
    const int nd = ndof();
    if(nfreq() == 0 || nheading() == 0)
        return VecXc::Zero(nd);
    // heading: linear between the given headings (periodic around the full circle), nearest outside
    int j, j2;
    double fb;
    heading_bracket(beta, hd, j, j2, fb);
    // without the incident wave's phase at each body's reference point
    auto xt = [&](int kk, int jj)
    {
        VecXc v = X[kk][jj];
        for(int b = 0; b < nbody(); ++b)
            v.segment(6 * b, 6) *= std::conj(ref_phase(b, w[kk], beta[jj]));
        for(int q = 0; q < nmode(); ++q)
            v(6 * nbody() + q) *= std::conj(ref_phase(mode[q].body, w[kk], beta[jj]));
        return v;
    };
    auto at = [&](int kk)
    {
        if(fb == 0.0)
            return xt(kk, j);
        return VecXc((1.0 - fb) * xt(kk, j) + fb * xt(kk, j2));
    };
    int k;
    double f;
    bracket(w, om, k, f);
    if(k < 0 || (k >= nfreq() - 1 && om > w.back()))
        return VecXc::Zero(nd);
    VecXc v = (k >= nfreq() - 1) ? at(k) : VecXc((1.0 - f) * at(k) + f * at(k + 1));
    for(int b = 0; b < nbody(); ++b)
        v.segment(6 * b, 6) *= ref_phase(b, om, hd);
    for(int q = 0; q < nmode(); ++q)
        v(6 * nbody() + q) *= ref_phase(mode[q].body, om, hd);
    return v;
}

VecX hydro_db::drift(double om, double hd) const
{
    const int nd = ndof();
    if(!has_drift || nfreq() == 0 || nheading() == 0)
        return VecX::Zero(nd);
    int j, j2;
    double fb;
    heading_bracket(beta, hd, j, j2, fb);
    auto at = [&](int kk)
    {
        if(fb == 0.0)
            return D[kk][j];
        return VecX((1.0 - fb) * D[kk][j] + fb * D[kk][j2]);
    };
    int k;
    double f;
    bracket(w, om, k, f);
    if(k < 0 || (k >= nfreq() - 1 && om > w.back()))
        return VecX::Zero(nd);
    if(k >= nfreq() - 1)
        return at(k);
    return (1.0 - f) * at(k) + f * at(k + 1);
}

VecXc hydro_db::qtf(double w1, double w2, double h1, double h2) const
{
    const int nd = ndof(), n = nfreq();
    if(!has_qtf || n < 2)
        return VecXc::Zero(nd);
    auto nearest = [&](double hd)
    {
        int j = 0;
        for(int jj = 1; jj < nheading(); ++jj)
            if(std::fabs(std::remainder(beta[jj] - hd, 2.0 * M_PI)) < std::fabs(std::remainder(beta[j] - hd, 2.0 * M_PI)))
                j = jj;
        return j;
    };
    const int j1 = nearest(h1), j2 = nearest(h2);
    int k, l;
    double f, e;
    bracket(w, w1, k, f);
    bracket(w, w2, l, e);
    if(k < 0 || l < 0 || (k >= n - 1 && w1 > w.back()) || (l >= n - 1 && w2 > w.back()))
        return VecXc::Zero(nd);
    const int k1 = std::min(k + 1, n - 1), l1 = std::min(l + 1, n - 1);
    // without the incident waves' phase at each body's reference point: T ~ ref_phase(w_k, b_j1) conj ref_phase(w_l, b_j2)
    auto tt = [&](int kk, int ll)
    {
        VecXc v = qtf_at(kk, ll, j1, j2);
        for(int b = 0; b < nbody(); ++b)
            v.segment(6 * b, 6) *= std::conj(ref_phase(b, w[kk], beta[j1])) * ref_phase(b, w[ll], beta[j2]);
        return v;
    };
    VecXc v = (1.0 - f) * (1.0 - e) * tt(k, l) + f * (1.0 - e) * tt(k1, l) + (1.0 - f) * e * tt(k, l1) + f * e * tt(k1, l1);
    for(int b = 0; b < nbody(); ++b)
        v.segment(6 * b, 6) *= ref_phase(b, w1, h1) * std::conj(ref_phase(b, w2, h2));
    return v;
}

VecXc hydro_db::qtf_sum(double w1, double w2, double h1, double h2) const
{
    const int nd = ndof(), n = nfreq();
    if(!has_qtf_sum || n < 2)
        return VecXc::Zero(nd);
    auto nearest = [&](double hd)
    {
        int j = 0;
        for(int jj = 1; jj < nheading(); ++jj)
            if(std::fabs(std::remainder(beta[jj] - hd, 2.0 * M_PI)) < std::fabs(std::remainder(beta[j] - hd, 2.0 * M_PI)))
                j = jj;
        return j;
    };
    const int j1 = nearest(h1), j2 = nearest(h2);
    int k, l;
    double f, e;
    bracket(w, w1, k, f);
    bracket(w, w2, l, e);
    if(k < 0 || l < 0 || (k >= n - 1 && w1 > w.back()) || (l >= n - 1 && w2 > w.back()))
        return VecXc::Zero(nd);
    const int k1 = std::min(k + 1, n - 1), l1 = std::min(l + 1, n - 1);
    // without the incident waves' phase at each body's reference point: T+ ~ ref_phase(w_k, b_j1) ref_phase(w_l, b_j2)
    auto tt = [&](int kk, int ll)
    {
        VecXc v = qtfs_at(kk, ll, j1, j2);
        for(int b = 0; b < nbody(); ++b)
            v.segment(6 * b, 6) *= std::conj(ref_phase(b, w[kk], beta[j1]) * ref_phase(b, w[ll], beta[j2]));
        return v;
    };
    VecXc v = (1.0 - f) * (1.0 - e) * tt(k, l) + f * (1.0 - e) * tt(k1, l) + (1.0 - f) * e * tt(k, l1) + f * e * tt(k1, l1);
    for(int b = 0; b < nbody(); ++b)
        v.segment(6 * b, 6) *= ref_phase(b, w1, h1) * ref_phase(b, w2, h2);
    return v;
}

// ---------------------------------------------------------------- placement

hydro_db hydro_db::placed(const Vec3 &at, double psi) const
{
    using cplx = std::complex<double>;
    const int N = nbody(), nd = ndof(), n = nfreq(), m = nheading();
    const double c = std::cos(psi), s = std::sin(psi);
    Mat3 R;
    R << c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0;
    MatX T = MatX::Zero(nd, nd);
    for(int b = 0; b < N; ++b)
    {
        T.block<3, 3>(6 * b, 6 * b) = R;
        T.block<3, 3>(6 * b + 3, 6 * b + 3) = R;
    }
    for(int q = 6 * N; q < nd; ++q)
        T(q, q) = 1.0;  // generalized modes: scalars
    hydro_db r = *this;
    for(int b = 0; b < N; ++b)
    {
        r.body[b].ref = R * body[b].ref + at;
        r.body[b].cob = R * body[b].cob + at;
    }
    if(C.rows() == nd)
        r.C = T * C * T.transpose();
    for(int k = 0; k < n; ++k)
    {
        r.A[k] = T * A[k] * T.transpose();
        r.B[k] = T * B[k] * T.transpose();
    }
    if(has_ainf)
        r.Ainf = T * Ainf * T.transpose();
    if(has_speed() && std::fabs(psi) > 1.0e-12)
        throw std::runtime_error("coral::hydro_db: a forward-speed database (a ship advancing along x) cannot be turned");
    // the headings shifted by psi, in [-pi, pi), sorted: new heading i is old heading perm[i]
    std::vector<double> nb(m);
    for(int j = 0; j < m; ++j)
    {
        double v = std::fmod(beta[j] + psi + M_PI, 2.0 * M_PI);
        if(v < 0.0)
            v += 2.0 * M_PI;
        nb[j] = v - M_PI;
    }
    std::vector<int> perm(m), inv(m);
    for(int j = 0; j < m; ++j)
        perm[j] = j;
    std::stable_sort(perm.begin(), perm.end(), [&nb](int a, int b)
                     { return nb[a] < nb[b]; });
    for(int i = 0; i < m; ++i)
    {
        r.beta[i] = nb[perm[i]];
        inv[perm[i]] = i;
    }
    std::vector<double> kw(n);
    for(int k = 0; k < n; ++k)
        kw[k] = wave_field::wavenumber(w[k], depth, g);
    // the incident wave's phase at the new place, relative to the database's origin
    auto ph = [&](int k, double be)
    { return std::exp(cplx(0.0, -kw[k] * (at(0) * std::cos(be) + at(1) * std::sin(be)))); };
    const Eigen::MatrixXcd Tc = T.cast<cplx>();
    for(int k = 0; k < n; ++k)
        for(int i = 0; i < m; ++i)
        {
            r.X[k][i] = Tc * X[k][perm[i]] * ph(k, r.beta[i]);
            if(has_drift)
                r.D[k][i] = T * D[k][perm[i]];
        }
    auto move = [&](const qtf_store &q, qtf_store &o, bool sum)
    {
        o.reset(q.n, q.m, nd, q.band);
        for(int j1 = 0; j1 < m; ++j1)
            for(int j2 = 0; j2 < m; ++j2)
            {
                if(!q.has(j1, j2))
                    continue;
                const int i1 = inv[j1], i2 = inv[j2];
                o.add(i1 * m + i2);
                for(int k = 0; k < n; ++k)
                    for(int l = 0; l < n; ++l)
                    {
                        if(q.idx(k, l) < 0)
                            continue;
                        const cplx p = sum ? ph(k, r.beta[i1]) * ph(l, r.beta[i2]) : ph(k, r.beta[i1]) * std::conj(ph(l, r.beta[i2]));
                        o.at(k, l, i1, i2) = Tc * q.at(k, l, j1, j2) * p;
                    }
            }
    };
    if(has_qtf)
        move(Q, r.Q, false);
    if(has_qtf_sum)
        move(Qs, r.Qs, true);
    return r;
}

// ---------------------------------------------------------------- CORAL format

static std::vector<std::string> tokens(const std::string &file)
{
    std::ifstream in(file);
    if(!in)
        throw std::runtime_error("coral::hydro_db: cannot open " + file);
    std::vector<std::string> t;
    std::string line;
    while(std::getline(in, line))
    {
        const size_t c = line.find('#');
        if(c != std::string::npos)
            line = line.substr(0, c);
        std::istringstream s(line);
        std::string x;
        while(s >> x)
            t.push_back(x);
    }
    return t;
}

void hydro_db::read(const std::string &file)
{
    const std::vector<std::string> t = tokens(file);
    size_t p = 0;
    auto need = [&](size_t n)
    {if(p + n > t.size()) throw std::runtime_error("coral::hydro_db: " + file + " ends early"); };
    auto str = [&]()
    {need(1); return t[p++]; };
    auto num = [&]()
    {need(1); return std::stod(t[p++]); };
    auto mat = [&](MatX &M)
    {const int nd = ndof(); M.resize(nd, nd); for(int i=0; i<nd; ++i) for(int j=0; j<nd; ++j) M(i,j) = num(); };

    if(str() != "coral_hydro_db")
        throw std::runtime_error("coral::hydro_db: " + file + " is not a CORAL hydrodynamic database");
    num();  // version
    int N = -1, nf = -1, nh = -1, qband = -1, nm = 0;
    std::vector<mode_info> mi;
    std::vector<double> wl, bl;
    std::vector<body_info> bi;
    int k = -1;
    while(p < t.size())
    {
        const std::string key = str();
        if(key == "rho")
            rho = num();
        else if(key == "g")
            g = num();
        else if(key == "depth")
            depth = num();
        else if(key == "bodies")
        {
            N = (int)num();
            resize(N, 0, 0);
            bi.assign(N, body_info());
        }
        else if(key == "body")
        {
            const int i = (int)num() - 1;
            if(i < 0 || i >= N)
                throw std::runtime_error("coral::hydro_db: body index out of range");
            while(p < t.size())
            {
                const std::string k2 = t[p];
                if(k2 == "name")
                {
                    ++p;
                    bi[i].name = str();
                }
                else if(k2 == "ref")
                {
                    ++p;
                    bi[i].ref(0) = num();
                    bi[i].ref(1) = num();
                    bi[i].ref(2) = num();
                }
                else if(k2 == "volume")
                {
                    ++p;
                    bi[i].volume = num();
                }
                else if(k2 == "cob")
                {
                    ++p;
                    bi[i].cob(0) = num();
                    bi[i].cob(1) = num();
                    bi[i].cob(2) = num();
                    bi[i].has_cob = true;
                }
                else
                    break;
            }
        }
        else if(key == "modes")
        {
            if(N < 1)
                throw std::runtime_error("coral::hydro_db: bodies before modes");
            nm = (int)num();
            if(nm < 0)
                throw std::runtime_error("coral::hydro_db: modes < 0");
            resize(N, 0, 0, nm);
            mi.assign(nm, mode_info());
            for(int q = 0; q < nm; ++q)
                mi[q].name = "mode" + std::to_string(q + 1);
        }
        else if(key == "mode")
        {
            const int i = (int)num() - 1;
            if(i < 0 || i >= nm)
                throw std::runtime_error("coral::hydro_db: mode index out of range");
            while(p < t.size())
            {
                const std::string k2 = t[p];
                if(k2 == "name")
                {
                    ++p;
                    mi[i].name = str();
                }
                else if(k2 == "body")
                {
                    ++p;
                    mi[i].body = (int)num() - 1;
                }
                else if(k2 == "frequency")
                {
                    ++p;
                    mi[i].frequency = num();
                }
                else if(k2 == "mass")
                {
                    ++p;
                    mi[i].mass = num();
                }
                else
                    break;
            }
        }
        else if(key == "hydrostatics")
        {
            if(N < 1)
                throw std::runtime_error("coral::hydro_db: bodies first");
            mat(C);
        }
        else if(key == "frequencies")
        {
            nf = (int)num();
            wl.resize(nf);
            for(auto &x : wl)
                x = num();
        }
        else if(key == "headings")
        {
            nh = (int)num();
            bl.resize(nh);
            for(auto &x : bl)
                x = num() * M_PI / 180.0;
        }
        else if(key == "added_mass_inf")
        {
            mat(Ainf);
            has_ainf = true;
        }
        else if(key == "speed")
            speed = num();
        else if(key == "damping_inf")
            mat(Binf);
        else if(key == "restoring_speed")
            mat(Cspeed);
        else if(key == "frequency")
        {
            if(nf < 0 || nh < 0 || N < 1)
                throw std::runtime_error("coral::hydro_db: bodies, frequencies and headings before the first frequency");
            if(A.size() != (size_t)nf)
            {
                const MatX Cs = C, Ai = Ainf, Bi = Binf, Cv = Cspeed;
                const bool ha = has_ainf;
                const double sp = speed;
                resize(N, nf, nh, nm);
                C = Cs;
                Ainf = Ai;
                has_ainf = ha;
                Binf = Bi;
                Cspeed = Cv;
                speed = sp;
                w = wl;
                beta = bl;
            }
            k = (int)num() - 1;
            if(k < 0 || k >= nf)
                throw std::runtime_error("coral::hydro_db: frequency index out of range");
        }
        else if(key == "added_mass")
        {
            if(k < 0)
                throw std::runtime_error("coral::hydro_db: added_mass before frequency");
            mat(A[k]);
        }
        else if(key == "damping")
        {
            if(k < 0)
                throw std::runtime_error("coral::hydro_db: damping before frequency");
            mat(B[k]);
        }
        else if(key == "excitation")
        {
            if(k < 0)
                throw std::runtime_error("coral::hydro_db: excitation before frequency");
            const int j = (int)num() - 1;
            if(j < 0 || j >= nh)
                throw std::runtime_error("coral::hydro_db: heading index out of range");
            for(int i = 0; i < ndof(); ++i)
            {
                const double re = num(), im = num();
                X[k][j](i) = std::complex<double>(re, im);
            }
        }
        else if(key == "qtf_band")
            qband = (int)num();  // the stored frequency band of the QTF (before its entries)
        else if(key == "qtf")
        {
            if(nf < 0 || nh < 0 || N < 0)
                throw std::runtime_error("coral::hydro_db: qtf before frequencies and headings");
            if(!has_qtf)
            {
                clear_qtf(qband);
                has_qtf = true;
            }
            const int a = (int)num() - 1, b = (int)num() - 1, j = (int)num() - 1;
            if(a < 0 || b < 0 || a >= nf || b >= nf || j < 0 || j >= nh)
                throw std::runtime_error("coral::hydro_db: qtf index out of range");
            VecXc v(ndof());
            for(int i = 0; i < ndof(); ++i)
            {
                const double re = num();
                v(i) = std::complex<double>(re, num());
            }
            qtf_at(a, b, j) = v;
            qtf_at(b, a, j) = v.conjugate();
        }
        else if(key == "qtf2")
        {
            if(nf < 0 || nh < 0 || N < 0)
                throw std::runtime_error("coral::hydro_db: qtf2 before frequencies and headings");
            if(!has_qtf)
            {
                clear_qtf(qband);
                has_qtf = true;
            }
            const int a = (int)num() - 1, b = (int)num() - 1, j1 = (int)num() - 1, j2 = (int)num() - 1;
            if(a < 0 || b < 0 || a >= nf || b >= nf || j1 < 0 || j1 >= nh || j2 < 0 || j2 >= nh)
                throw std::runtime_error("coral::hydro_db: qtf2 index out of range");
            VecXc v(ndof());
            for(int i = 0; i < ndof(); ++i)
            {
                const double re = num();
                v(i) = std::complex<double>(re, num());
            }
            qtf_at(a, b, j1, j2) = v;
            qtf_at(b, a, j2, j1) = v.conjugate();
        }
        else if(key == "qtfs")
        {
            if(nf < 0 || nh < 0 || N < 0)
                throw std::runtime_error("coral::hydro_db: qtfs before frequencies and headings");
            if(!has_qtf_sum)
            {
                clear_qtf_sum();
                has_qtf_sum = true;
            }
            const int a = (int)num() - 1, b = (int)num() - 1, j1 = (int)num() - 1, j2 = (int)num() - 1;
            if(a < 0 || b < 0 || a >= nf || b >= nf || j1 < 0 || j1 >= nh || j2 < 0 || j2 >= nh)
                throw std::runtime_error("coral::hydro_db: qtfs index out of range");
            VecXc v(ndof());
            for(int i = 0; i < ndof(); ++i)
            {
                const double re = num();
                v(i) = std::complex<double>(re, num());
            }
            qtfs_at(a, b, j1, j2) = v;
            qtfs_at(b, a, j2, j1) = v;
        }
        else if(key == "drift")
        {
            if(k < 0)
                throw std::runtime_error("coral::hydro_db: drift before frequency");
            const int j = (int)num() - 1;
            if(j < 0 || j >= nh)
                throw std::runtime_error("coral::hydro_db: heading index out of range");
            for(int i = 0; i < ndof(); ++i)
                D[k][j](i) = num();
            has_drift = true;
        }
        else
            throw std::runtime_error("coral::hydro_db: unknown keyword " + key + " in " + file);
    }
    body = bi;
    mode = mi;
    if(A.size() != (size_t)std::max(nf, 0))
    {
        const MatX Cs = C, Ai = Ainf, Bi = Binf, Cv = Cspeed;
        const bool ha = has_ainf;
        const double sp = speed;
        // (no frequency blocks: no drift either)
        resize(N, std::max(nf, 0), std::max(nh, 0), nm);
        C = Cs;
        Ainf = Ai;
        has_ainf = ha;
        Binf = Bi;
        Cspeed = Cv;
        speed = sp;
        w = wl;
        beta = bl;
        body = bi;
        mode = mi;
    }
    check();
}

void hydro_db::write(const std::string &file) const
{
    check();
    std::ofstream out(file);
    if(!out)
        throw std::runtime_error("coral::hydro_db: cannot write " + file);
    out << std::setprecision(17);
    const int nd = ndof();
    auto mat = [&](const MatX &M)
    {for(int i=0; i<nd; ++i) {for(int j=0; j<nd; ++j) out<<(j?" ":"")<<M(i,j); out<<"\n";} };
    out << "# CORAL hydrodynamic database (REEF3D::CORAL)\ncoral_hydro_db 1\n";
    out << "rho " << rho << "\ng " << g << "\ndepth " << depth << "\nbodies " << nbody() << "\n";
    for(int i = 0; i < nbody(); ++i)
    {
        const body_info &b = body[i];
        out << "body " << i + 1 << " name " << (b.name.empty() ? "body" + std::to_string(i + 1) : b.name)
            << " ref " << b.ref(0) << " " << b.ref(1) << " " << b.ref(2);
        if(b.volume >= 0.0)
            out << " volume " << b.volume;
        if(b.has_cob)
            out << " cob " << b.cob(0) << " " << b.cob(1) << " " << b.cob(2);
        out << "\n";
    }
    if(nmode() > 0)
        out << "modes " << nmode() << "\n";
    for(int q = 0; q < nmode(); ++q)
    {
        out << "mode " << q + 1 << " name " << (mode[q].name.empty() ? "mode" + std::to_string(q + 1) : mode[q].name) << " body " << mode[q].body + 1;
        if(mode[q].frequency > 0.0)
            out << " frequency " << mode[q].frequency;
        if(mode[q].mass > 0.0)
            out << " mass " << mode[q].mass;
        out << "\n";
    }
    out << "hydrostatics\n";
    mat(C);
    out << "frequencies " << nfreq() << "\n";
    for(int k = 0; k < nfreq(); ++k)
        out << (k ? " " : "") << w[k];
    out << "\nheadings " << nheading() << "\n";
    for(int j = 0; j < nheading(); ++j)
        out << (j ? " " : "") << beta[j] * 180.0 / M_PI;
    out << "\n";
    if(has_ainf)
    {
        out << "added_mass_inf\n";
        mat(Ainf);
    }
    if(has_speed())
    {
        out << "speed " << speed << "   # forward speed along x: the frequencies are encounter frequencies\n";
        out << "damping_inf\n";
        mat(Binf);
        out << "restoring_speed\n";
        mat(Cspeed);
    }
    for(int k = 0; k < nfreq(); ++k)
    {
        out << "frequency " << k + 1 << "   # w = " << w[k] << " rad/s\nadded_mass\n";
        mat(A[k]);
        out << "damping\n";
        mat(B[k]);
        for(int j = 0; j < nheading(); ++j)
        {
            out << "excitation " << j + 1 << "\n";
            for(int i = 0; i < nd; ++i)
                out << X[k][j](i).real() << " " << X[k][j](i).imag() << "\n";
        }
        if(has_drift)
            for(int j = 0; j < nheading(); ++j)
            {
                out << "drift " << j + 1 << "\n";
                for(int i = 0; i < nd; ++i)
                    out << (i ? " " : "") << D[k][j](i);
                out << "\n";
            }
    }
    // the sum-frequency QTF, l <= k (the rest by symmetry), the nonzero entries
    if(has_qtf_sum)
        for(int k = 0; k < nfreq(); ++k)
            for(int l = 0; l <= k; ++l)
                for(int j1 = 0; j1 < nheading(); ++j1)
                    for(int j2 = 0; j2 < nheading(); ++j2)
                    {
                        if(!Qs.has(j1, j2))
                            continue;
                        const VecXc &v = qtfs_at(k, l, j1, j2);
                        if(v.cwiseAbs().maxCoeff() == 0.0)
                            continue;
                        out << "qtfs " << k + 1 << " " << l + 1 << " " << j1 + 1 << " " << j2 + 1;
                        for(int i = 0; i < nd; ++i)
                            out << " " << v(i).real() << " " << v(i).imag();
                        out << "\n";
                    }
    // the QTF, l <= k (the rest is Hermitian); a banded store keeps its band
    if(has_qtf && Q.band >= 0)
        out << "qtf_band " << Q.band << "\n";
    if(has_qtf)
        for(int k = 0; k < nfreq(); ++k)
            for(int l = std::max(0, Q.band < 0 ? 0 : k - Q.band); l <= k; ++l)
                for(int j1 = 0; j1 < nheading(); ++j1)
                    for(int j2 = 0; j2 < nheading(); ++j2)
                    {
                        if(!Q.has(j1, j2))
                            continue;
                        const VecXc &v = qtf_at(k, l, j1, j2);
                        if(k != l && v.cwiseAbs().maxCoeff() == 0.0)
                            continue;  // pairs left out (qtf_band): zero
                        if(j1 == j2)
                            out << "qtf " << k + 1 << " " << l + 1 << " " << j1 + 1;
                        else if(v.cwiseAbs().maxCoeff() == 0.0)
                            continue;
                        else
                            out << "qtf2 " << k + 1 << " " << l + 1 << " " << j1 + 1 << " " << j2 + 1;
                        for(int i = 0; i < nd; ++i)
                            out << " " << v(i).real() << " " << v(i).imag();
                        out << "\n";
                    }
}

// ---------------------------------------------------------------- WAMIT

static int rot(int i) { return ((i - 1) % 6) >= 3 ? 1 : 0; }

void hydro_db::read_wamit(const std::string &root, int N, double ulen, double rho_, double g_, double depth_)
{
    rho = rho_;
    g = g_;
    depth = depth_;
    const int nd = 6 * N;
    const double L = ulen;

    // .1: added mass and damping
    std::ifstream f1(root + ".1");
    if(!f1)
        throw std::runtime_error("coral::hydro_db: cannot open " + root + ".1");
    std::map<double, std::pair<MatX, MatX>> per;  // keyed by omega
    MatX Ai = MatX::Zero(nd, nd);
    bool hai = false;
    std::string line;
    while(std::getline(f1, line))
    {
        std::istringstream s(line);
        double P;
        int i, j;
        double a, b = 0.0;
        if(!(s >> P >> i >> j >> a))
            continue;
        const bool hb = (bool)(s >> b);
        if(i < 1 || j < 1 || i > nd || j > nd)
            continue;
        const int kk = 3 + rot(i) + rot(j);
        const double Ad = a * rho * std::pow(L, kk);
        // WAMIT: PER = 0 is the zero period (infinite frequency), PER < 0 the infinite period (zero frequency)
        if(P == 0.0)
        {
            Ai(i - 1, j - 1) = Ad;
            hai = true;
            continue;
        }
        if(P < 0.0)
            continue;
        const double om = 2.0 * M_PI / P;
        auto &e = per[om];
        if(e.first.size() == 0)
        {
            e.first = MatX::Zero(nd, nd);
            e.second = MatX::Zero(nd, nd);
        }
        e.first(i - 1, j - 1) = Ad;
        if(hb)
            e.second(i - 1, j - 1) = b * rho * om * std::pow(L, kk);
    }
    // .3: excitation (diffraction + Froude-Krylov)
    std::map<double, std::map<double, VecXc>> exc;
    std::ifstream f3(root + ".3");
    if(f3)
    {
        while(std::getline(f3, line))
        {
            std::istringstream s(line);
            double P, bdeg, mod, pha, re, im;
            int i;
            if(!(s >> P >> bdeg >> i >> mod >> pha >> re >> im))
                continue;
            if(P <= 0.0 || i < 1 || i > nd)
                continue;
            const double om = 2.0 * M_PI / P;
            auto &v = exc[om][bdeg];
            if(v.size() == 0)
                v = VecXc::Zero(nd);
            v(i - 1) = std::complex<double>(re, im) * rho * g * std::pow(L, 2 + rot(i));
        }
    }
    std::vector<double> bl;
    if(!exc.empty())
        for(const auto &e : exc.begin()->second)
            bl.push_back(e.first);
    if(bl.empty())
        bl.push_back(0.0);

    resize(N, (int)per.size(), (int)bl.size());
    int k = 0;
    for(const auto &e : per)
    {
        w[k] = e.first;
        A[k] = e.second.first;
        B[k] = e.second.second;
        auto it = exc.find(e.first);
        for(int j = 0; j < (int)bl.size(); ++j)
        {
            X[k][j] = VecXc::Zero(nd);
            if(it != exc.end())
            {
                auto jt = it->second.find(bl[j]);
                if(jt != it->second.end())
                    X[k][j] = jt->second;
            }
        }
        ++k;
    }
    for(int j = 0; j < (int)bl.size(); ++j)
        beta[j] = bl[j] * M_PI / 180.0;
    Ainf = Ai;
    has_ainf = hai;

    // .12d: the difference-frequency QTF for the pairs of headings (BETA1, BETA2), each pair of periods once; its
    // diagonal (equal periods and headings) the mean drift (real). Interpolated in (w1, w2) onto the frequencies of .1
    // (zero outside the range of .12d), headings matched to those of .3
    auto read_qtf = [&](const std::string &ext, bool sum)
    {
        std::ifstream f12(root + ext);
        if(f12)
        {
            using key2 = std::pair<double, double>;
            std::map<key2, std::map<key2, VecXc>> dq;  // [(heading 1, heading 2) deg][(w1, w2)]
            std::map<key2, std::set<double>> wset;
            auto put = [&](double b1, double b2, double w1, double w2, int i, std::complex<double> v)
            {
                auto &x = dq[{b1, b2}][{w1, w2}];
                if(x.size() == 0)
                    x = VecXc::Zero(nd);
                x(i - 1) = v;
                wset[{b1, b2}].insert(w1);
                wset[{b1, b2}].insert(w2);
            };
            while(std::getline(f12, line))
            {
                std::istringstream s(line);
                double P1, P2, b1, b2, mod, pha, re, im;
                int i;
                if(!(s >> P1 >> P2 >> b1 >> b2 >> i >> mod >> pha >> re >> im))
                    continue;
                if(P1 <= 0.0 || P2 <= 0.0 || i < 1 || i > nd)
                    continue;
                const double w1 = 2.0 * M_PI / P1, w2 = 2.0 * M_PI / P2, sc = rho * g * std::pow(L, 1 + rot(i));
                put(b1, b2, w1, w2, i, std::complex<double>(re, im) * sc);
                put(b2, b1, w2, w1, i, std::complex<double>(re, sum ? im : -im) * sc);
            }
            bool any = false;
            const int n = nfreq(), m = (int)bl.size();
            for(int j1 = 0; j1 < m; ++j1)
                for(int j2 = 0; j2 < m; ++j2)
                {
                    const std::map<key2, VecXc> *tab = nullptr;
                    const std::set<double> *ws = nullptr;
                    for(const auto &e : dq)
                        if(std::fabs(e.first.first - bl[j1]) < 1e-3 && std::fabs(e.first.second - bl[j2]) < 1e-3)
                        {
                            tab = &e.second;
                            ws = &wset[e.first];
                        }
                    if(!tab || ws->size() < 2)
                        continue;
                    if(!any)
                    {
                        if(sum)
                            clear_qtf_sum();
                        else
                            clear_qtf();
                        any = true;
                    }
                    const std::vector<double> wq(ws->begin(), ws->end());
                    auto get = [&](int a, int b)
                    {
                        auto it = tab->find({wq[a], wq[b]});
                        return it == tab->end() ? VecXc(VecXc::Zero(nd)) : it->second;
                    };
                    auto br = [&](double om, int &u, double &f)
                    {
                        if(om < wq.front() || om > wq.back())
                            return false;
                        u = std::max(1, std::min((int)(std::upper_bound(wq.begin(), wq.end(), om) - wq.begin()), (int)wq.size() - 1));
                        f = (om - wq[u - 1]) / (wq[u] - wq[u - 1]);
                        return true;
                    };
                    for(int k = 0; k < n; ++k)
                        for(int l = 0; l < n; ++l)
                        {
                            int u, v;
                            double f, e;
                            if(!br(w[k], u, f) || !br(w[l], v, e))
                                continue;
                            (sum ? qtfs_at(k, l, j1, j2) : qtf_at(k, l, j1, j2)) = (1.0 - f) * (1.0 - e) * get(u - 1, v - 1) + f * (1.0 - e) * get(u, v - 1) + (1.0 - f) * e * get(u - 1, v) + f * e * get(u, v);
                        }
                    if(j1 != j2 || sum)
                        continue;
                    // the diagonal along the diagonal (the mean drift needs only those entries)
                    for(int k = 0; k < n; ++k)
                    {
                        int u;
                        double f;
                        if(!br(w[k], u, f))
                            continue;
                        D[k][j1] = ((1.0 - f) * get(u - 1, u - 1) + f * get(u, u)).real();
                        qtf_at(k, k, j1, j1) = D[k][j1].cast<std::complex<double>>();
                    }
                }
            if(sum)
                has_qtf_sum = any;
            else
                has_drift = has_qtf = any;
        }
    };
    read_qtf(".12d", false);
    read_qtf(".12s", true);

    // .hst: hydrostatics
    std::ifstream fh(root + ".hst");
    if(fh)
    {
        while(std::getline(fh, line))
        {
            std::istringstream s(line);
            int i, j;
            double c;
            if(!(s >> i >> j >> c))
                continue;
            if(i < 1 || j < 1 || i > nd || j > nd)
                continue;
            C(i - 1, j - 1) = c * rho * g * std::pow(L, 2 + rot(i) + rot(j));
        }
    }
    for(int i = 0; i < N; ++i)
        body[i].name = "body" + std::to_string(i + 1);
    check();
}

}  // namespace coral
