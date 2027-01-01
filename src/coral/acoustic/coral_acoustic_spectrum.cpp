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

#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_types.h"
#include<unsupported/Eigen/FFT>
#include<algorithm>
#include<cmath>
#include<complex>
#include<fstream>
#include<stdexcept>

namespace coral
{

double sound_mean_square(const std::vector<double> &p)
{
    if(p.empty()) return 0.0;
    double m = 0.0, s = 0.0;
    for(double q : p) m += q;
    m /= (double)p.size();
    for(double q : p) s += (q - m)*(q - m);
    return s/(double)p.size();
}

double sound_level(double ms, double pref)
{
    return 10.0*std::log10(ms/(pref*pref));
}

double sound_tone::amplitude() const {return std::hypot(a, b);}
double sound_tone::phase() const {return std::atan2(-b, a);}

namespace
{
    // least squares for nc coefficients over the last n values. row(x, A, i): line i of A at the time x
    template<class F> VecX least_squares(const std::vector<double> &p, int n, int nc, double t0, double dt, const F &row)
    {
        const size_t i0 = p.size() - (size_t)n;
        // the normal equations in blocks of values: a long signal needs no large matrix
        const int nb = 2048;
        MatX N = MatX::Zero(nc, nc), A;
        VecX r = VecX::Zero(nc), b;
        for(int k0 = 0; k0 < n; k0 += nb)
        {
            const int k1 = std::min(n, k0 + nb);
            A.resize(k1 - k0, nc);
            b.resize(k1 - k0);
            for(int i = k0; i < k1; ++i)
            {
                row(t0 + (double)(i0 + i)*dt, A, i - k0);
                b(i - k0) = p[i0 + i];
            }
            N.noalias() += A.transpose()*A;
            r.noalias() += A.transpose()*b;
        }
        return N.ldlt().solve(r);
    }
}

std::vector<sound_tone> sound_tones(const std::vector<double> &p, double t0, double dt, const std::vector<double> &f)
{
    const int m = (int)f.size(), nc = 2*m + 1;
    if(!(dt > 0.0) || (int)p.size() < nc) throw std::runtime_error("sound_tones: fewer values than tones");
    for(double q : f) if(!(q > 0.0) || !(q*dt < 0.5)) throw std::runtime_error("sound_tones: a frequency that is not between 0 and half the sampling rate");
    const VecX c = least_squares(p, (int)p.size(), nc, t0, dt, [&](double t, MatX &A, int i)
    {
        A(i, 0) = 1.0;
        for(int k = 0; k < m; ++k) {const double x = 2.0*M_PI*f[k]*t; A(i, 2*k + 1) = std::cos(x); A(i, 2*k + 2) = std::sin(x);}
    });
    std::vector<sound_tone> t(m + 1);
    t[0].a = c(0);
    for(int k = 0; k < m; ++k) {t[k + 1].f = f[k]; t[k + 1].a = c(2*k + 1); t[k + 1].b = c(2*k + 2);}
    return t;
}

std::vector<sound_tone> sound_tones(const std::vector<double> &p, double t0, double dt, double f1, int nh)
{
    if(!(dt > 0.0) || !(f1 > 0.0) || nh < 1) throw std::runtime_error("sound_tones: dt, f1 and the number of tones must be > 0");
    if(!(nh*f1*dt < 0.5)) throw std::runtime_error("sound_tones: a tone above half the sampling rate");
    const double per = 1.0/(f1*dt);
    const double np = std::floor((double)p.size()/per*(1.0 + 1e-12));
    if(np < 1.0) throw std::runtime_error("sound_tones: the signal is shorter than a period");
    const int n = std::min((int)p.size(), (int)std::lround(np*per)), nc = 2*nh + 1;
    if(n < nc) throw std::runtime_error("sound_tones: fewer values than tones");
    // the last periods: a transient at the start stays out
    const VecX c = least_squares(p, n, nc, t0, dt, [&](double t, MatX &A, int i)
    {
        const double x = 2.0*M_PI*f1*t;
        A(i, 0) = 1.0;
        for(int m = 1; m <= nh; ++m) {A(i, 2*m - 1) = std::cos(m*x); A(i, 2*m) = std::sin(m*x);}
    });
    std::vector<sound_tone> t(nh + 1);
    t[0].a = c(0);
    for(int m = 1; m <= nh; ++m) {t[m].f = m*f1; t[m].a = c(2*m - 1); t[m].b = c(2*m);}
    return t;
}

double sound_density::mean_square() const
{
    double s = 0.0;
    for(double q : S) s += q;
    return s*df;
}

sound_density sound_power_density(const std::vector<double> &p, double dt, int nseg)
{
    if(!(dt > 0.0) || nseg < 8) throw std::runtime_error("sound_power_density: dt must be > 0 and a segment have 8 values or more");
    if((int)p.size() < nseg) throw std::runtime_error("sound_power_density: the signal is shorter than a segment");
    double mean = 0.0;
    for(double q : p) mean += q;
    mean /= (double)p.size();
    std::vector<double> w(nseg), x(nseg);
    double sw = 0.0;
    for(int i = 0; i < nseg; ++i)
    {
        w[i] = 0.5*(1.0 - std::cos(2.0*M_PI*i/nseg));
        sw += w[i]*w[i];
    }
    sound_density r;
    r.df = 1.0/(nseg*dt);
    r.S.assign(nseg/2 + 1, 0.0);
    Eigen::FFT<double> fft;
    std::vector<std::complex<double>> X;
    for(size_t i0 = 0; i0 + nseg <= p.size(); i0 += std::max(1, nseg/2))
    {
        for(int i = 0; i < nseg; ++i) x[i] = w[i]*(p[i0 + i] - mean);
        fft.fwd(X, x);
        for(int m = 0; m <= nseg/2; ++m)
            r.S[m] += (m == 0 || 2*m == nseg ? 1.0 : 2.0)*std::norm(X[m]);
        ++r.segments;
    }
    for(double &q : r.S) q *= dt/(sw*r.segments);
    return r;
}

namespace
{
    sound_band third_octave(int k)
    {
        const double half = std::pow(10.0, 0.05);
        sound_band b;
        b.fc = 1000.0*std::pow(10.0, 0.1*k);
        b.f0 = b.fc/half;
        b.f1 = b.fc*half;
        return b;
    }
}

std::vector<sound_band> sound_third_octaves(double from, double to)
{
    if(!(from > 0.0) || !(to > from)) throw std::runtime_error("third octaves: 0 < from < to");
    std::vector<sound_band> r;
    for(int k = (int)std::lround(10.0*std::log10(from/1000.0)); k <= (int)std::lround(10.0*std::log10(to/1000.0)); ++k) r.push_back(third_octave(k));
    return r;
}

double sound_mean_square(const sound_density &d, double f0, double f1)
{
    double q = 0.0;
    for(int m = std::max(0, (int)std::floor(f0/d.df - 0.5)); m < (int)d.S.size() && (m - 0.5)*d.df < f1; ++m)
        q += d.S[m]*std::max(0.0, std::min(f1, (m + 0.5)*d.df) - std::max(f0, (m - 0.5)*d.df));
    return q;
}

std::vector<sound_band> sound_third_octaves(const sound_density &d, double fmax)
{
    std::vector<sound_band> r;
    if(d.S.size() < 2) return r;
    const double top = std::min(fmax, ((double)d.S.size() - 0.5)*d.df);
    for(int k = -40; k <= 40; ++k)
    {
        sound_band b = third_octave(k);
        if(b.f1 - b.f0 < 2.0*d.df || b.f1 > top) continue;
        b.mean_square = sound_mean_square(d, b.f0, b.f1);
        r.push_back(b);
    }
    return r;
}

namespace
{
    std::ofstream open_out(const std::string &file)
    {
        std::ofstream o(file);
        if(!o) throw std::runtime_error("cannot write " + file);
        o.precision(9);
        return o;
    }
    void done(std::ofstream &o, const std::string &file)
    {
        o.flush();
        if(!o) throw std::runtime_error("cannot write " + file);
    }
}

void write_sound_signals(const std::string &file, double t0, double dt, const std::vector<std::string> &names, const std::vector<std::vector<double>> &p)
{
    if(names.size() != p.size()) throw std::runtime_error("write_sound_signals: a name per signal");
    size_t n = 0;
    for(const auto &q : p) n = std::max(n, q.size());
    std::ofstream o = open_out(file);
    o<<"# t [s]";
    for(const std::string &s : names) o<<" "<<s<<" [Pa]";
    o<<"\n";
    for(size_t i = 0; i < n; ++i)
    {
        o.precision(12);
        o<<t0 + (double)i*dt;
        o.precision(9);
        for(const auto &q : p) o<<" "<<(i < q.size() ? q[i] : 0.0);
        o<<"\n";
    }
    done(o, file);
}

void write_sound_tones(const std::string &file, const std::vector<sound_tone> &t)
{
    std::ofstream o = open_out(file);
    o<<"# f [Hz], amplitude (peak) [Pa], phase [rad] (p = amplitude cos(2 pi f t + phase)), level [dB re 1 uPa, rms]\n";
    for(const sound_tone &q : t)
        if(q.f > 0.0) o<<q.f<<" "<<q.amplitude()<<" "<<q.phase()<<" "<<sound_level(q.mean_square())<<"\n";
    done(o, file);
}

void write_sound_density(const std::string &file, const sound_density &d, double fmax)
{
    std::ofstream o = open_out(file);
    o<<"# f [Hz], power density [Pa^2/Hz] (one-sided, Hann window, "<<d.segments<<" segments, df "<<d.df<<" Hz), level [dB re 1 uPa^2/Hz]\n";
    for(size_t m = 1; m < d.S.size() && (double)m*d.df <= fmax; ++m)
        o<<(double)m*d.df<<" "<<d.S[m]<<" "<<sound_level(d.S[m])<<"\n";
    done(o, file);
}

void write_sound_bands(const std::string &file, const std::vector<sound_band> &b)
{
    std::ofstream o = open_out(file);
    o<<"# third octaves (base ten): centre, lower, upper edge [Hz], mean square [Pa^2], level [dB re 1 uPa]\n";
    for(const sound_band &q : b)
        o<<q.fc<<" "<<q.f0<<" "<<q.f1<<" "<<q.mean_square<<" "<<sound_level(q.mean_square)<<"\n";
    done(o, file);
}

}
