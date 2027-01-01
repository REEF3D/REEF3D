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
Author: Ahmet Soydan
--------------------------------------------------------------------*/

#include"coral/hydro/coral_hull_waves.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{
namespace
{
    typedef std::complex<double> cplx;
    [[noreturn]] void fail(const std::string &s) {throw std::runtime_error("waves of the hull: " + s);}
}

// ---------------------------------------------------------------- table and file

void hull_wave_table::check() const
{
    const int n = 4*(int)x.size(), m = 6 + (int)beta.size();
    if(x.size() < 12 || w.size() < 2 || beta.empty() || !(radius > 0.0) || !(speed >= 0.0) || !(g > 0.0)) fail("12 points, 2 frequencies, a heading, a radius at least");
    for(const MatX &q : M) if(q.rows() != n || q.cols() != 6 || !q.allFinite()) fail("the limit of high frequency has the wrong size");
    if(T.size() != w.size()) fail("a block for each frequency");
    for(const auto &q : T) if(q.rows() != n || q.cols() != m || !q.allFinite()) fail("a frequency has the wrong size");
    for(size_t i = 0; i < w.size(); ++i) if(!(w[i] > (i ? w[i - 1] : 0.0))) fail("frequencies above 0, ascending");
    for(size_t i = 1; i < beta.size(); ++i) if(!(beta[i] > beta[i - 1])) fail("headings ascending");
}

void hull_wave_table::write(const std::string &file) const
{
    check();
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) fail("cannot write " + file);
    std::fprintf(f, "# REEF3D::CORAL: the waves that a ship makes herself around one place, at points that move with her: velocity [m/s] and pressure over rho [m^2/s^2] (coral/hydro/coral_hull_waves.h)\n"
                    "# axes of the hull's mesh; per unit motion [m, rad] about ref, and the scattered wave per unit amplitude of the incident one; exp(i w t), w the encounter frequency\n"
                    "coral_hull_waves 1\ng %.17g depth %.17g speed %.17g\nref %.17g %.17g %.17g\ncentre %.17g %.17g %.17g radius %.17g\npoints %d\n", g, depth, speed, ref(0), ref(1), ref(2), centre(0), centre(1),
                 centre(2), radius, (int)x.size());
    for(const Vec3 &q : x) std::fprintf(f, "%.17g %.17g %.17g\n", q(0), q(1), q(2));
    const char *what[3] = {"displacement", "velocity", "acceleration"};
    for(int k = 0; k < 3; ++k)
    {
        std::fprintf(f, "limit %s\n", what[k]);
        for(int i = 0; i < M[k].rows(); ++i) for(int j = 0; j < 6; ++j) std::fprintf(f, "%.10g%c", M[k](i, j), j == 5 ? '\n' : ' ');
    }
    std::fprintf(f, "headings %d\n", (int)beta.size());
    for(double b : beta) std::fprintf(f, "%.17g\n", b*180.0/M_PI);
    std::fprintf(f, "frequencies %d\n", (int)w.size());
    for(size_t q = 0; q < w.size(); ++q)
    {
        std::fprintf(f, "w %.17g\n", w[q]);
        const int m = (int)T[q].cols();
        for(int i = 0; i < T[q].rows(); ++i) for(int j = 0; j < m; ++j) std::fprintf(f, "%.10g %.10g%c", T[q](i, j).real(), T[q](i, j).imag(), j == m - 1 ? '\n' : ' ');
    }
    if(std::ferror(f) | std::fclose(f)) fail("cannot write " + file);
}

hull_wave_table hull_wave_table::read(const std::string &file)
{
    std::ifstream in(file);
    if(!in) fail("cannot read " + file);
    std::stringstream s;
    for(std::string l; std::getline(in, l);) s << l.substr(0, l.find('#')) << '\n';
    auto word = [&](const char *q) {std::string a; if(!(s >> a) || a != q) fail(file + ": '" + q + "' expected, '" + a + "' found");};
    auto num = [&]() {double a; if(!(s >> a)) fail(file + ": a number expected"); return a;};
    auto count = [&](const char *q, int lo) {word(q); const double a = num(); if(!(a >= lo && a < 1e6) || a != std::floor(a)) fail(file + ": number of " + q); return (int)a;};
    hull_wave_table t;
    word("coral_hull_waves");
    if(num() != 1.0) fail(file + ": unknown version");
    word("g"); t.g = num(); word("depth"); t.depth = num(); word("speed"); t.speed = num();
    word("ref"); for(int k = 0; k < 3; ++k) t.ref(k) = num();
    word("centre"); for(int k = 0; k < 3; ++k) t.centre(k) = num();
    word("radius"); t.radius = num();
    t.x.resize(count("points", 1));
    for(Vec3 &q : t.x) for(int k = 0; k < 3; ++k) q(k) = num();
    const int n = 4*(int)t.x.size();
    const char *what[3] = {"displacement", "velocity", "acceleration"};
    for(int k = 0; k < 3; ++k)
    {
        word("limit"); word(what[k]);
        t.M[k].resize(n, 6);
        for(int i = 0; i < n; ++i) for(int j = 0; j < 6; ++j) t.M[k](i, j) = num();
    }
    t.beta.resize(count("headings", 1));
    for(double &b : t.beta) b = num()*M_PI/180.0;
    t.w.resize(count("frequencies", 1));
    for(double &w : t.w)
    {
        word("w"); w = num();
        t.T.emplace_back(n, 6 + (int)t.beta.size());
        for(int i = 0; i < n; ++i) for(int j = 0; j < t.T.back().cols(); ++j) {const double a = num(); t.T.back()(i, j) = cplx(a, num());}
    }
    std::string more;
    if(s >> more) fail(file + ": '" + more + "' after the last frequency");
    t.check();
    return t;
}

// ---------------------------------------------------------------- in time

void hull_waves::basis(const Vec3 &d, double *f, Vec3 *g)
{
    const double x = d(0), y = d(1), z = d(2);
    int k = 0;
    auto put = [&](double v, double a, double b, double c) {f[k] = v; g[k++] = Vec3(a, b, c);};
    put(x, 1, 0, 0); put(y, 0, 1, 0); put(z, 0, 0, 1);
    put(x*x - z*z, 2*x, 0, -2*z); put(y*y - z*z, 0, 2*y, -2*z); put(x*y, y, x, 0); put(x*z, z, 0, x); put(y*z, 0, z, y);
    put(x*x*x - 3*x*z*z, 3*x*x - 3*z*z, 0, -6*x*z); put(x*(y*y - z*z), y*y - z*z, 2*x*y, -2*x*z);
    put(y*y*y - 3*y*z*z, 0, 3*y*y - 3*z*z, -6*y*z); put(y*(x*x - z*z), 2*x*y, x*x - z*z, -2*y*z);
    put(z*z*z - 3*z*x*x, -6*x*z, 0, 3*z*z - 3*x*x); put(z*(y*y - x*x), -2*x*z, 2*y*z, y*y - x*x); put(x*y*z, y*z, x*z, x*y);
}

hull_waves::hull_waves(const hull_wave_table &t, std::shared_ptr<const wave_field> waves, double turn) : t_(t), waves_(std::move(waves))
{
    t_.check();
    const int n = (int)t_.x.size(), nw = (int)t_.w.size(), nc = nu + np;
    // the coefficients of a column by least squares
    MatX U(3*n, nu), P(n, np);
    for(int i = 0; i < n; ++i)
    {
        double f[nu];
        Vec3 g[nu];
        basis((t_.x[i] - t_.centre)/t_.radius, f, g);
        P(i, 0) = 1.0;
        for(int k = 0; k < nu; ++k) {U.block<3,1>(3*i, k) = g[k]; P(i, k + 1) = f[k];}
    }
    const Eigen::ColPivHouseholderQR<MatX> qu(U), qp(P);
    if(qu.rank() < nu || qp.rank() < np) fail("the points do not span the field around the centre");
    auto part = [&](const MatX &q, MatX &a, MatX &b)
    {
        a.resize(3*n, q.cols()); b.resize(n, q.cols());
        for(int i = 0; i < n; ++i) {a.middleRows(3*i, 3) = q.middleRows(4*i, 3); b.row(i) = q.row(4*i + 3);}
    };
    auto fit = [&](const MatX &q)
    {
        MatX a, b, c(nc, q.cols());
        part(q, a, b);
        c.topRows(nu) = qu.solve(a); c.bottomRows(np) = qp.solve(b);
        return c;
    };
    for(int k = 0; k < 3; ++k) C_[k] = fit(t_.M[k]);
    std::vector<Eigen::MatrixXcd> c(nw);
    // error of the velocity at the points over its size there: the three translations together, the three rotations, each scattered wave; where that size matters (2 % of a motion of 1 m or 1 rad, of the
    // wave of 1 m)
    const double wm = t_.w[nw/2], arm = (t_.centre - t_.ref).norm();
    for(int q = 0; q < nw; ++q)
    {
        const MatX re = t_.T[q].real(), im = t_.T[q].imag();
        c[q] = fit(re).cast<cplx>() + cplx(0.0, 1.0)*fit(im).cast<cplx>();
        for(int j = 0, m = 3; j < re.cols(); j += m)
        {
            m = j < 6 ? 3 : 1;
            double e = 0.0, s = 0.0;
            for(const MatX *z : {&re, &im})
            {
                MatX a, b;
                part(z->middleCols(j, m), a, b);
                s += a.squaredNorm();
                e += (a - U*qu.solve(a)).squaredNorm();
            }
            if(std::sqrt(s/n) > 0.02*t_.w[q]*(j == 3 ? arm : 1.0)) field_ = std::max(field_, std::sqrt(e/s));
        }
    }
    // the memory
    dk_ = 0.25/t_.w.back();
    const int nk = std::min(4000, (int)std::ceil(16.0*M_PI/t_.w.front()/dk_)) + 1;      // eight periods of the longest wave
    {
        std::vector<double> w = {0.0};
        std::vector<MatX> R = {MatX()};
        for(int q = 0; q < nw; ++q)
        {
            w.push_back(t_.w[q]);
            R.push_back(c[q].leftCols(6).imag()/t_.w[q] - C_[1]);
        }
        R[0] = R[1];
        w.push_back(2.0*t_.w.back());
        R.push_back(MatX::Zero(nc, 6));
        K_.assign(nk, MatX::Zero(nc, 6));
        for(int m = 0; m < nk; ++m)
        {
            const double s = m*dk_;
            for(size_t q = 0; q + 1 < w.size(); ++q)
            {
                const double a = w[q], b = w[q + 1];
                const MatX sl = (R[q + 1] - R[q])/(b - a);
                if(s*(b - a) < 1e-4) K_[m] += 0.5*(b - a)*(R[q]*std::cos(a*s) + R[q + 1]*std::cos(b*s));
                else K_[m] += (R[q + 1]*std::sin(b*s) - R[q]*std::sin(a*s))/s + sl*(std::cos(b*s) - std::cos(a*s))/(s*s);
            }
            K_[m] *= 2.0/M_PI;
        }
    }
    {
        // T - what the time domain has = d0 - w^2 d2
        double s0 = 0.0, s2 = 0.0, s4 = 0.0;
        MatX y0 = MatX::Zero(nc, 6), y2 = y0;
        std::vector<Eigen::MatrixXcd> now(nw);
        auto has = [&](int q)
        {
            const double w = t_.w[q];
            Eigen::MatrixXcd k = Eigen::MatrixXcd::Zero(nc, 6);
            for(int m = 0; m < nk; ++m) k += (m == 0 || m == nk - 1 ? 0.5 : 1.0)*dk_*std::polar(1.0, -w*m*dk_)*K_[m].cast<cplx>();
            return Eigen::MatrixXcd(cplx(0.0, w)*(k + C_[1].cast<cplx>()) + (C_[0] - w*w*C_[2]).cast<cplx>());
        };
        for(int q = 0; q < nw; ++q)
        {
            now[q] = has(q);
            const MatX e = (c[q].leftCols(6) - now[q]).real();
            const double x = -t_.w[q]*t_.w[q];
            s0 += 1.0; s2 += x; s4 += x*x; y0 += e; y2 += x*e;
        }
        const double det = s0*s4 - s2*s2;
        const MatX d0 = (s4*y0 - s2*y2)/det, d2 = (s0*y2 - s2*y0)/det;
        C_[0] += d0; C_[2] += d2;
        for(int j = 0; j < 6; j += 3)
        {
            double e = 0.0, s = 0.0;
            for(int q = 0; q < nw; ++q)
            {
                const Eigen::MatrixXcd v = now[q].middleCols(j, 3) + (d0.middleCols(j, 3) - t_.w[q]*t_.w[q]*d2.middleCols(j, 3)).cast<cplx>();
                e = std::max(e, (U.cast<cplx>()*(v - c[q].middleCols(j, 3)).topRows(nu)).norm());
                s = std::max(s, (U.cast<cplx>()*c[q].middleCols(j, 3).topRows(nu)).norm());
            }
            if(s/std::sqrt((double)n) > 0.02*wm*(j ? arm : 1.0)) memory_ = std::max(memory_, e/s);
        }
    }
    if(!waves_) return;
    double all = 0.0, out = 0.0;
    for(const wave_component &q : waves_->components())
    {
        // the encounter frequency of this wave at the speed of the table, its heading
        const double b = std::remainder(q.beta - turn, 2.0*M_PI), we = q.w - q.k*t_.speed*std::cos(b);
        all += q.a*q.a;
        if(q.a == 0.0) continue;
        if(!(we > 0.0)) fail("a wave that the ship overtakes");
        int j = 0;
        double fb = 0.0;
        {
            // heading modulo a turn
            bool found = false;
            for(int r = -1; r <= 1 && !found; ++r)
                for(size_t i = 0; i < t_.beta.size() && !found; ++i)
                {
                    const double a = b + 2.0*M_PI*r, lo = t_.beta[i], hi = i + 1 < t_.beta.size() ? t_.beta[i + 1] : lo;
                    if(std::fabs(a - lo) < 1e-3) {j = (int)i; fb = 0.0; found = true;}
                    else if(a > lo && a < hi) {j = (int)i; fb = (a - lo)/(hi - lo); found = true;}
                }
            if(!found) fail("the table has no heading " + std::to_string(b*180.0/M_PI) + " deg");
        }
        // with the phase to the incident wave at the centre, linear in frequency and heading
        auto one = [&](int f, int h)
        {
            const double k = wave_field::wavenumber(wave_field::own_frequency(t_.w[f], t_.speed*std::cos(t_.beta[h]), t_.depth, t_.g), t_.depth, t_.g);
            return Eigen::VectorXcd(c[f].col(6 + h)*std::polar(1.0, k*(t_.centre(0)*std::cos(t_.beta[h]) + t_.centre(1)*std::sin(t_.beta[h]))));
        };
        auto of = [&](int h) -> Eigen::VectorXcd
        {
            if(we <= t_.w.front()) return we/t_.w.front()*one(0, h);
            if(we >= t_.w.back()) return one(nw - 1, h);
            const int f = (int)(std::upper_bound(t_.w.begin(), t_.w.end(), we) - t_.w.begin()) - 1;
            const double s = (we - t_.w[f])/(t_.w[f + 1] - t_.w[f]);
            return (1.0 - s)*one(f, h) + s*one(f + 1, h);
        };
        if(we > t_.w.back()*(1.0 + 1e-9)) out += q.a*q.a;
        scattered s{q.a, q.w, q.k*std::cos(q.beta), q.k*std::sin(q.beta), q.phase, fb > 0.0 ? Eigen::VectorXcd((1.0 - fb)*of(j) + fb*of(j + 1)) : of(j)};
        sc_.push_back(s);
    }
    beyond_ = all > 0.0 ? out/all : 0.0;
}

void hull_waves::move(double t, const Eigen::Matrix<double,6,1> &xi, const Eigen::Matrix<double,6,1> &rate, const Vec3 &at)
{
    typedef Eigen::Matrix<double,6,1> vec6;
    vec6 acc = vec6::Zero();
    if(!h_.empty() && t > h_.back().t) acc = (rate - h_.back().v)/(t - h_.back().t);
    h_.push_back({t, rate});
    const double T = memory();
    while(h0_ + 2 < h_.size() && h_[h0_ + 1].t < t - T) ++h0_;
    if(h0_ > 4096 && 2*h0_ > h_.size()) {h_.erase(h_.begin(), h_.begin() + (long)h0_); h0_ = 0;}
    c_ = C_[0]*xi + C_[1]*rate + C_[2]*acc;
    // the memory: the trapezoidal rule on its own steps, the velocity in between linear, before the start 0
    size_t i = h_.size() - 1;
    for(size_t m = 0; m < K_.size(); ++m)
    {
        const double s = t - (double)m*dk_;
        while(i > h0_ && h_[i - 1].t >= s) --i;
        vec6 v;
        if(i == 0 || h_[i].t <= s)
        {
            if(h_[i].t > s + 1e-12*std::fabs(s)) break;
            v = h_[i].v;
        }
        else
        {
            const past &a = h_[i - 1], &b = h_[i];
            const double f = (s - a.t)/(b.t - a.t);
            v = (1.0 - f)*a.v + f*b.v;
        }
        c_ += (m == 0 || m + 1 == K_.size() ? 0.5 : 1.0)*dk_*(K_[m]*v);
    }
    if(sc_.empty()) return;
    const double r = waves_->ramp(t);
    for(const scattered &q : sc_) c_ += (q.a*r)*(q.c*std::polar(1.0, q.w*t - q.kx*at(0) - q.ky*at(1) + q.phase)).real();
}

void hull_waves::at(const Vec3 &d, Vec3 &u, double &p) const
{
    Vec3 x = d/t_.radius;
    if(x.norm() > 1.5) x *= 1.5/x.norm();
    double f[nu];
    Vec3 g[nu];
    basis(x, f, g);
    u.setZero();
    p = c_(nu);
    for(int k = 0; k < nu; ++k) {u += c_(k)*g[k]; p += c_(nu + 1 + k)*f[k];}
}

Eigen::Vector4cd hull_waves::field(const Eigen::VectorXcd &c, const Vec3 &d) const
{
    double f[nu];
    Vec3 g[nu];
    basis(d/t_.radius, f, g);
    Eigen::Vector4cd r = Eigen::Vector4cd::Zero();
    r(3) = c(nu);
    for(int k = 0; k < nu; ++k) {r.head<3>() += c(k)*g[k].cast<cplx>(); r(3) += c(nu + 1 + k)*f[k];}
    return r;
}

Eigen::Vector4cd hull_waves::answer(int j, double w, const Vec3 &d) const
{
    Eigen::VectorXcd k = Eigen::VectorXcd::Zero(nu + np);
    for(size_t m = 0; m < K_.size(); ++m) k += (m == 0 || m + 1 == K_.size() ? 0.5 : 1.0)*dk_*std::polar(1.0, -w*(double)m*dk_)*K_[m].col(j).cast<cplx>();
    return field(cplx(0.0, w)*(k + C_[1].col(j).cast<cplx>()) + (C_[0].col(j) - w*w*C_[2].col(j)).cast<cplx>(), d);
}

void hull_waves::save(std::vector<double> &v) const
{
    state_out o{v};
    o.m(c_);
    o.i((long)(h_.size() - h0_));
    for(size_t i = h0_; i < h_.size(); ++i) {o.d(h_[i].t); for(int k = 0; k < 6; ++k) o.d(h_[i].v(k));}
}

bool hull_waves::load(const std::vector<double> &v, size_t &k)
{
    state_in o{v, k};
    Eigen::VectorXd c;
    long n = 0;
    o.m(c); o.i(n);
    if(!o.ok || c.size() != c_.size() || n < 0 || !o.has(7*(size_t)n)) return false;
    c_ = c;
    h_.assign((size_t)n, past());
    h0_ = 0;
    for(past &q : h_) {o.d(q.t); for(int i = 0; i < 6; ++i) o.d(q.v(i));}
    k = o.k;
    return o.ok;
}

}
