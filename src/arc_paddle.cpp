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

#include "arc_paddle.h"
#include "lexer.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace {
const double g_ = 9.81;
const double pi_ = 3.14159265358979323846;
typedef std::complex<double> cplx;

double kdisp(double w, double h)
{
    if(w <= 0.0)
        return 0.0;
    double k = std::max(w / sqrt(g_ * h), w * w / g_);
    for(int q = 0; q < 80; ++q)
    {
        const double th = tanh(std::min(k * h, 30.0));
        const double dk = (g_ * k * th - w * w) / (g_ * th + g_ * k * h * (1.0 - th * th));
        k -= dk;
        if(fabs(dk) < 1.0e-13 * k)
            break;
    }
    return k;
}

// n-th evanescent wave number: w^2 = -g kn tan(kn h), kn h in ((n-1/2) pi, n pi)
double kev(double w, double h, int n)
{
    double a = (n - 0.5) * pi_ / h, b = n * pi_ / h;
    for(int q = 0; q < 60; ++q)
    {
        const double m = 0.5 * (a + b);
        if(w * w + g_ * m * tan(m * h) > 0.0)
            b = m;
        else
            a = m;
    }
    return 0.5 * (a + b);
}

// Cholesky solve of the symmetric positive definite system A x = b (A overwritten), false if not positive definite
bool chol_solve(std::vector<double> &A, std::vector<double> &b, int n)
{
    for(int j = 0; j < n; ++j)
    {
        double s = A[j * n + j];
        for(int q = 0; q < j; ++q)
            s -= A[j * n + q] * A[j * n + q];
        if(s <= 0.0)
            return false;
        const double d = sqrt(s);
        A[j * n + j] = d;
        for(int i = j + 1; i < n; ++i)
        {
            double t = A[i * n + j];
            for(int q = 0; q < j; ++q)
                t -= A[i * n + q] * A[j * n + q];
            A[i * n + j] = t / d;
        }
    }
    for(int i = 0; i < n; ++i)
    {
        double t = b[i];
        for(int q = 0; q < i; ++q)
            t -= A[i * n + q] * b[q];
        b[i] = t / A[i * n + i];
    }
    for(int i = n - 1; i >= 0; --i)
    {
        double t = b[i];
        for(int q = i + 1; q < n; ++q)
            t -= A[q * n + i] * b[q];
        b[i] = t / A[i * n + i];
    }
    return true;
}
}  // namespace

// linear piston wavemaker: elevation at the paddle face per paddle velocity, G = P + iQ (time factor exp(i w t)),
// P progressive (Biesel), Q evanescent modes
void arc_paddle::transfer(double f, double &P, double &Q) const
{
    P = Q = 0.0;
    if(f <= 0.0)
        return;

    const double w = 2.0 * pi_ * f;
    const double h = hd;
    const double k = kdisp(w, h);
    const double kh = k * h;
    P = (w / g_) * 2.0 / (k * (1.0 + (kh < 300.0 ? 2.0 * kh / sinh(2.0 * kh) : 0.0)));

    for(int n = 1; n <= 100; ++n)
    {
        const double kn = kev(w, h, n);
        const double s2 = sin(2.0 * kn * h);
        Q += (w / g_) * 2.0 * s2 / (kn * (s2 + 2.0 * kn * h));
    }
}

void arc_paddle::ini(lexer *p, int side_, double h, double flow_, double fhigh_, double tf_, double amp_)
{
    side = side_;
    hd = h;
    flow = flow_;
    fhigh = fhigh_;
    amp = amp_;
    dtf = 1.0 / (16.0 * fhigh);

    // filter length: six periods of flow by default, at most 1500 taps
    tf = tf_ > 0.0 ? tf_ : 6.0 / flow;
    L = int(ceil(tf / dtf));
    if(L > 1500)
    {
        if(p->mpirank == 0)
            std::cout << "arc_paddle: filter length " << tf << " s needs " << L << " taps at " << dtf << " s; cut to 1500 taps" << std::endl;
        L = 1500;
    }
    L = std::max(L, 8);
    tf = L * dtf;

    // frequency grid up to the Nyquist frequency of the filter
    const int Nq = 4 * L;
    const double fN = 0.5 / dtf;
    const double fc = 0.2 * flow;  // corner of the roll-off below the band
    const double lam = 0.05;       // weight of the transition above the band (fhigh - 1.5 fhigh); above it the response is held at 0
    const double mu = 1.0e3;       // weight of the passivity constraints

    std::vector<double> fq(Nq + 1), W(Nq + 1, 0.0), Tr(Nq + 1, 0.0), Ti(Nq + 1, 0.0);

    for(int q = 1; q <= Nq; ++q)
    {
        const double f = q * fN / Nq;
        fq[q] = f;
        double P, Q;
        transfer(f, P, Q);
        const double g2 = P * P + Q * Q;  // 1/|H_i|^2: relative error

        if(f <= fhigh)
        {
            // amp H_i / (1 - i fc/f)
            const cplx T = amp / (cplx(-P, Q) * cplx(1.0, -fc / f));
            Tr[q] = T.real();
            Ti[q] = T.imag();
            W[q] = g2;
        }
        else
        {
            // above the band: the ideal response tapered to 0 at 1.5 fhigh (a real taper stays passive), the weight
            // falling to lam
            const double sw = f < 1.5 * fhigh ? 0.5 * (1.0 + cos(pi_ * (f - fhigh) / (0.5 * fhigh))) : 0.0;
            const cplx T = amp * sw / cplx(-P, Q);
            Tr[q] = T.real();
            Ti[q] = T.imag();
            W[q] = (f < 1.5 * fhigh ? lam + (1.0 - lam) * sw : 1.0) * g2;
        }
    }
    fq[0] = 0.0;
    W[0] = 1.0e3 * L * W[1];  // no response at 0 Hz: no drift

    // normal equations: Toeplitz r(j-l) + right-hand side
    std::vector<double> r(L, 0.0), rhs(L, 0.0), ra(2 * L, 0.0);
    for(int m = 0; m < L; ++m)
        for(int q = 0; q <= Nq; ++q)
        {
            const double ph = 2.0 * pi_ * fq[q] * m * dtf;
            const double c = cos(ph), s = sin(ph);
            r[m] += W[q] * c;
            rhs[m] += W[q] * (Tr[q] * c - Ti[q] * s);
        }

    std::vector<char> act(Nq + 1, 0);
    std::vector<double> h1(L, 0.0), A;
    int nact = 0, it = 0;

    for(it = 0; it < 30; ++it)
    {
        A.assign(size_t(L) * L, 0.0);
        for(int j = 0; j < L; ++j)
            for(int l = 0; l < L; ++l)
                A[size_t(j) * L + l] = r[abs(j - l)] + 0.5 * ra[abs(j - l)] + 0.5 * ra[j + l];

        for(int j = 0; j < L; ++j)
            A[size_t(j) * L + j] *= 1.0 + 1.0e-10;

        h1 = rhs;
        if(!chol_solve(A, h1, L))
        {
            if(p->mpirank == 0)
                std::cout << "arc_paddle: the filter design failed (matrix not positive definite); absorption off" << std::endl;
            on = false;
            return;
        }

        // passivity: Re(H) <= 0 (paddle at x-), H = sum h_j exp(-i w j dtf)
        int nnew = 0;
        for(int q = 1; q <= Nq; ++q)
            if(!act[q])
            {
                double reH = 0.0;
                for(int j = 0; j < L; ++j)
                    reH += h1[j] * cos(2.0 * pi_ * fq[q] * j * dtf);

                if(reH > 0.0)
                {
                    act[q] = 1;
                    ++nnew;
                    for(int m = 0; m < 2 * L; ++m)
                        ra[m] += mu * W[q] * cos(2.0 * pi_ * fq[q] * m * dtf);
                }
            }
        nact += nnew;

        if(nnew == 0)
            break;
    }

    // remaining violations between the constraints: a small parallel damper at the first tap
    double remax = 0.0;
    for(int q = 1; q <= 8 * Nq; ++q)
    {
        const double f = q * fN / (8 * Nq);
        double reH = 0.0;
        for(int j = 0; j < L; ++j)
            reH += h1[j] * cos(2.0 * pi_ * f * j * dtf);
        remax = std::max(remax, reH);
    }
    h1[0] -= 1.01 * remax;

    // taps along +x: the paddle at x+ moves the other way
    hx.assign(L, 0.0);
    for(int j = 0; j < L; ++j)
        hx[j] = side < 0 ? h1[j] : -h1[j];

    buf.assign(L, 0.0);
    head = 0;
    nsample = 0;
    tnext = 0.0;
    tprev = -1.0;
    eprev = 0.0;
    ycur = yprev = 0.0;
    tcur = -1.0;
    count_last = -1;
    on = true;

    if(p->mpirank == 0)
    {
        std::cout << "arc_paddle: " << (side < 0 ? "x- (B 98 9)" : "x+ (B 99 9)") << " piston paddle absorption, h = " << h << " m, band " << flow << " - " << fhigh
                  << " Hz, filter " << L << " taps at " << dtf << " s (" << tf << " s), amplification " << amp << ", " << nact << " passivity constraints, damper " << remax << std::endl;

        std::cout << "arc_paddle: theoretical reflection";
        const double ff[] = {0.25 * flow, 0.5 * flow, flow, sqrt(flow * fhigh), fhigh, 1.5 * fhigh};
        for(double f : ff)
            std::cout << "  " << std::setprecision(3) << f << " Hz: " << reflection(f);
        std::cout << std::setprecision(6) << std::endl;
    }
}

void arc_paddle::update(lexer *p, double e, double t)
{
    if(!on || p->count == count_last)
        return;
    count_last = p->count;

    if(tprev < 0.0)
    {
        tprev = t;
        tnext = t;
        eprev = e;
    }

    while(tnext <= t)
    {
        const double fac = t > tprev ? (tnext - tprev) / (t - tprev) : 1.0;

        head = (head + L - 1) % L;  // ring buffer, newest sample at head
        buf[head] = eprev + fac * (e - eprev);
        ++nsample;

        const int nj = std::min(nsample, L);
        double y = 0.0;
        for(int j = 0; j < nj; ++j)
            y += hx[j] * buf[(head + j) % L];

        yprev = ycur;
        ycur = y;
        tcur = tnext;
        tnext += dtf;
    }

    tprev = t;
    eprev = e;
}

double arc_paddle::velocity(double t) const
{
    if(!on || tcur < 0.0)
        return 0.0;

    const double fac = std::min(1.0, std::max(0.0, (t - tcur) / dtf));
    return ycur + fac * (ycur - yprev);
}

// the moving face: first-order low-pass of the second-order discharge U eta of the paddle
void arc_paddle::face(lexer *p, double q, double dt)
{
    if(tface <= 0.0 || p->count == count_face)
        return;

    count_face = p->count;
    qlp += std::min(dt / tface, 1.0) * (q - qlp);
}

// incoming wave of amplitude 1 at the paddle face: e = 2 + G U, U = H e (paddle at x- orientation),
// outgoing 1 + P U
double arc_paddle::reflection(double f) const
{
    if(!on || f <= 0.0)
        return 1.0;

    double P, Q;
    transfer(f, P, Q);

    cplx H(0.0, 0.0);
    for(int j = 0; j < L; ++j)
        H += (side < 0 ? hx[j] : -hx[j]) * std::exp(cplx(0.0, -2.0 * pi_ * f * j * dtf));

    const cplx G(P, Q);
    return std::abs(1.0 + 2.0 * P * H / (1.0 - H * G));
}

void arc_paddle::write(lexer *p, const std::string &file) const
{
    if(!on || p->mpirank != 0)
        return;

    std::ofstream out(file.c_str());
    out << "# REEF3D NHFLOW piston paddle absorption " << (side < 0 ? "x- (B 98 9)" : "x+ (B 99 9)") << ", h = " << hd << " m, band " << flow << " - " << fhigh
        << " Hz, filter length " << tf << " s (" << L << " taps at " << dtf << " s), amplification " << amp << std::endl;
    out << "# f [Hz]  T [s]  reflection coefficient  |H| [1/s]  arg H [deg]  |H_ideal| [1/s]  arg H_ideal [deg]  (H: paddle velocity per surface deviation, paddle at x-)" << std::endl;

    const double f0 = 0.02 * flow, f1 = std::min(4.0 * fhigh, 0.5 / dtf);
    const int n = 400;
    for(int q = 0; q <= n; ++q)
    {
        const double f = f0 * pow(f1 / f0, double(q) / n);
        double P, Q;
        transfer(f, P, Q);
        cplx H(0.0, 0.0);
        for(int j = 0; j < L; ++j)
            H += (side < 0 ? hx[j] : -hx[j]) * std::exp(cplx(0.0, -2.0 * pi_ * f * j * dtf));
        const cplx Hi = 1.0 / cplx(-P, Q);
        out << f << " " << 1.0 / f << " " << reflection(f) << " " << std::abs(H) << " " << std::arg(H) * 180.0 / pi_ << " " << std::abs(Hi) << " " << std::arg(Hi) * 180.0 / pi_ << std::endl;
    }
}

void arc_paddle::ckpt_state(std::vector<double> &v) const
{
    v.push_back(double(count_last));
    v.push_back(double(head));
    v.push_back(double(nsample));
    v.push_back(tnext);
    v.push_back(tprev);
    v.push_back(eprev);
    v.push_back(ycur);
    v.push_back(yprev);
    v.push_back(tcur);
    v.push_back(double(buf.size()));
    v.insert(v.end(), buf.begin(), buf.end());
}

void arc_paddle::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    if(k + 10 > v.size())
    {
        k = v.size();
        return;
    }
    count_last = int(v[k++]);
    head = int(v[k++]);
    nsample = int(v[k++]);
    tnext = v[k++];
    tprev = v[k++];
    eprev = v[k++];
    ycur = v[k++];
    yprev = v[k++];
    tcur = v[k++];
    const size_t n = size_t(v[k++]);
    if(k + n > v.size())
    {
        k = v.size();
        return;
    }
    if(n == buf.size())
        buf.assign(v.begin() + k, v.begin() + k + n);
    k += n;
}

void arc_paddle::ckpt_face_state(std::vector<double> &v) const
{
    v.push_back(double(count_face));
    v.push_back(qlp);
}

void arc_paddle::ckpt_face_restore(const std::vector<double> &v, size_t &k)
{
    if(k + 2 > v.size())
    {
        k = v.size();
        return;
    }
    count_face = int(v[k++]);
    qlp = v[k++];
}
