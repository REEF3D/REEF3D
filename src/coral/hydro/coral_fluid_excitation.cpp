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

#include"coral/hydro/coral_fluid_excitation.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<sstream>
#include<stdexcept>

namespace coral
{

namespace
{
    using cplx = std::complex<double>;
    const cplx I(0.0, 1.0);
}

fluid_excitation::fluid_excitation(const hydro_db &db, const fluid_excitation_settings &s) : s_(s)
{
    N_ = db.nbody();
    const int n = db.nfreq(), m = db.nheading();
    if(n < 2)
        throw std::runtime_error("coral::fluid_excitation: the database needs at least two frequencies");
    if(s_.harmonics < 0 || s_.harmonics > 2)
        throw std::runtime_error("coral::fluid_excitation: harmonics 0 (one heading), 1 or 2");
    if(!(s_.dt > 0.0) || !(s_.spacing > 0.0) || s_.z_sample > 0.0)
        throw std::runtime_error("coral::fluid_excitation: dt and spacing > 0, the sampling depth <= 0");
    const double h = db.depth, g = db.g;
    if(h > 0.0 && s_.z_sample <= -h)
        throw std::runtime_error("coral::fluid_excitation: the sampling depth must be above the bed");
    const bool line = s_.line > 0;
    if(line && (s_.line < 3 || s_.line%2 == 0 || !(s_.line_length > 0.0)))
        throw std::runtime_error("coral::fluid_excitation: line needs a length > 0 and an odd number of points >= 3");
    if(line && db.has_speed())
        throw std::runtime_error("coral::fluid_excitation: line not with a forward-speed database");
    if(line) s_.harmonics = 1;                  // the channels of every point: eta, u, v
    nch_ = s_.harmonics == 2 ? 5 : (s_.harmonics == 1 ? 3 : 1);
    npt_ = s_.harmonics == 2 ? 5 : 1;
    if(line) {nch_ = 3*s_.line; npt_ = s_.line;}
    if(s_.drift && !db.has_drift)
        throw std::runtime_error("coral::fluid_excitation: the slow drift needs the database's mean drift forces");
    // rows per body: the excitation (6); with drift per DOF z-, H[z-], z+, H[z+] (6 each): the channels other than eta
    // carry only the first 18 (z+ needs eta alone)
    nrow_ = s_.drift ? 30 : 6;
    // forward speed (the database at encounter frequencies) with harmonics: a fit over the database's headings (any
    // sector) instead of the Fourier series, see the header
    const bool fit = db.has_speed() && s_.harmonics > 0;
    if(fit && m < 2*s_.harmonics + 1)
        throw std::runtime_error("coral::fluid_excitation: harmonics " + std::to_string(s_.harmonics) + " with a forward-speed database need at least "
                                 + std::to_string(2*s_.harmonics + 1) + " headings (the database has " + std::to_string(m) + ")");
    if(s_.harmonics > 0 && !fit)
    {
        const int need = line ? 8 : 2*s_.harmonics + 1;
        bool ok = m >= need;
        for(int j=0; ok && j<m; ++j)
        {
            const double d = (j + 1 < m ? db.beta[j+1] : db.beta[0] + 2.0*M_PI) - db.beta[j];
            ok = std::fabs(d - 2.0*M_PI/m) < 1e-6;
        }
        if(!ok)
            throw std::runtime_error("coral::fluid_excitation: " + (line ? std::string("line needs at least ") : "harmonics " + std::to_string(s_.harmonics) + " need at least ")
                                     + std::to_string(need) + " headings around the full circle, equally spaced (the database has "
                                     + std::to_string(m) + ")");
    }
    for(int b=0; b<N_; ++b) c_.push_back(db.body[b].ref);
    // the transfer functions per body and channel on the database's frequencies (6 x n each)
    // the wave's own frequency, wave number and depth factor; forward speed: of the heading nearest to head waves (the
    // scales of the channels for tau_c)
    auto Fdepth = [&](double k) {return (h <= 0.0 || k*h > 20.0) ? std::exp(k*s_.z_sample) : std::cosh(k*(s_.z_sample + h))/std::sinh(k*h);};
    int jh = 0;
    for(int j=1; j<m; ++j) if(std::cos(db.beta[j]) < std::cos(db.beta[jh])) jh = j;
    std::vector<double> kw(n), Fz(n), wF(n);
    for(int k=0; k<n; ++k)
    {
        double w0 = db.has_speed() ? db.omega0(db.w[k], fit ? db.beta[jh] : s_.heading) : db.w[k];
        if(!(w0 > 0.0)) w0 = db.w[k];
        kw[k] = wave_field::wavenumber(w0, h, g);
        Fz[k] = Fdepth(kw[k]);
        wF[k] = w0*Fz[k];
    }
    std::vector<std::vector<Eigen::MatrixXcd>> H(N_, std::vector<Eigen::MatrixXcd>(nch_, Eigen::MatrixXcd::Zero(nrow_, n)));
    captured_.assign(N_, Vec6::Ones());
    for(int b=0; b<N_; ++b)
    {
        Vec6 peak = Vec6::Zero();
        std::vector<int> kpk(6, 0);
        for(int k=0; k<n; ++k)
        {
            const double om = db.w[k];
            if(s_.harmonics == 0)
            {
                H[b][0].col(k).head(6) = db.excitation(om, s_.heading).segment(6*b, 6)*std::conj(db.ref_phase(b, om, s_.heading));
                continue;
            }
            if(line)
            {
                std::vector<Eigen::VectorXcd> xt(m);
                for(int j=0; j<m; ++j) xt[j] = db.X[k][j].segment(6*b, 6)*std::conj(db.ref_phase(b, om, db.beta[j]));
                const Eigen::MatrixXcd C = fit_line(db, om, xt, captured_[b], peak);
                for(int ch=0; ch<nch_; ++ch) H[b][ch].col(k).head(6) = C.row(ch).transpose();
                continue;
            }
            if(fit)
            {
                std::vector<Eigen::VectorXcd> xt(m);
                for(int j=0; j<m; ++j) xt[j] = db.X[k][j].segment(6*b, 6)*std::conj(db.ref_phase(b, om, db.beta[j]));
                const Eigen::MatrixXcd C = fit_headings(db, om, xt, captured_[b], peak, kpk, k);
                for(int ch=0; ch<nch_; ++ch) H[b][ch].col(k).head(6) = C.row(ch).transpose();
                continue;
            }
            // the harmonics c_n, |n| <= m/2, of X without the phase at the reference point
            std::vector<Eigen::VectorXcd> xt(m);
            for(int j=0; j<m; ++j) xt[j] = db.X[k][j].segment(6*b, 6)*std::conj(db.ref_phase(b, om, db.beta[j]));
            auto cn = [&](int q)
            {
                Eigen::VectorXcd c = Eigen::VectorXcd::Zero(6);
                for(int j=0; j<m; ++j) c += xt[j]*std::exp(-I*(double)q*db.beta[j]);
                return Eigen::VectorXcd(c/(double)m);
            };
            const Eigen::VectorXcd c0 = cn(0), c1 = cn(1), cm1 = cn(-1);
            H[b][0].col(k).head(6) = c0;
            H[b][1].col(k).head(6) = (c1 + cm1)/wF[k];
            H[b][2].col(k).head(6) = I*(c1 - cm1)/wF[k];
            Eigen::VectorXcd c2 = Eigen::VectorXcd::Zero(6), cm2 = c2;
            if(s_.harmonics == 2)
            {
                c2 = cn(2); cm2 = cn(-2);
                H[b][3].col(k).head(6) = (c2 + cm2)*I/(kw[k]*wF[k]);
                H[b][4].col(k).head(6) = -(c2 - cm2)/(kw[k]*wF[k]);
            }
            // the share captured, at each DOF's largest |X|
            for(int d=0; d<6; ++d)
            {
                double tot = 0.0;
                for(int j=0; j<m; ++j) tot += std::norm(xt[j](d));
                if(tot > peak(d))
                {
                    peak(d) = tot;
                    kpk[d] = k;
                    double cap = std::norm(c0(d)) + std::norm(c1(d)) + std::norm(cm1(d));
                    if(s_.harmonics == 2) cap += std::norm(c2(d)) + std::norm(cm2(d));
                    captured_[b](d) = tot > 0.0 ? cap*m/tot : 1.0;
                }
            }
        }
    }
    // the drift: z+ with r_d(w) = sqrt(max_beta |D_d|) on eta (rows 18 + d), z- with D_d/r_d in the heading harmonics
    // (rows 6 + d); the Hilbert rows (12 + d, 24 + d) are the imaginary part of the same kernel sums (transfer -i H)
    if(s_.drift)
    {
        dcaptured_.assign(N_, Vec6::Ones());
        for(int b=0; b<N_; ++b)
        {
            Vec6 peak = Vec6::Zero();
            for(int k=0; k<n; ++k)
            {
                const double om = db.w[k];
                Vec6 r = Vec6::Zero();
                for(int j=0; j<m; ++j) r = r.cwiseMax(db.D[k][j].segment<6>(6*b).cwiseAbs());
                r = r.cwiseSqrt();
                auto g = [&](const Vec6 &D)
                {
                    Eigen::VectorXcd v = Eigen::VectorXcd::Zero(6);
                    for(int d=0; d<6; ++d) if(r(d) > 0.0) v(d) = D(d)/r(d);
                    return v;
                };
                for(int d=0; d<6; ++d) H[b][0](18 + d, k) = r(d);
                if(s_.harmonics == 0)
                {
                    H[b][0].block(6, k, 6, 1) = g(db.drift(om, s_.heading).segment<6>(6*b));
                    continue;
                }
                std::vector<Eigen::VectorXcd> xt(m);
                for(int j=0; j<m; ++j) xt[j] = g(db.D[k][j].segment<6>(6*b));
                if(line)
                {
                    const Eigen::MatrixXcd C = fit_line(db, om, xt, dcaptured_[b], peak);
                    for(int ch=0; ch<nch_; ++ch) H[b][ch].block(6, k, 6, 1) = C.row(ch).transpose();
                    continue;
                }
                if(fit)
                {
                    std::vector<int> kd(6, 0);
                    const Eigen::MatrixXcd C = fit_headings(db, om, xt, dcaptured_[b], peak, kd, k);
                    for(int ch=0; ch<nch_; ++ch) H[b][ch].block(6, k, 6, 1) = C.row(ch).transpose();
                    continue;
                }
                auto cn = [&](int q)
                {
                    Eigen::VectorXcd c = Eigen::VectorXcd::Zero(6);
                    for(int j=0; j<m; ++j) c += xt[j]*std::exp(-I*(double)q*db.beta[j]);
                    return Eigen::VectorXcd(c/(double)m);
                };
                const Eigen::VectorXcd c0 = cn(0), c1 = cn(1), cm1 = cn(-1);
                H[b][0].block(6, k, 6, 1) = c0;
                H[b][1].block(6, k, 6, 1) = (c1 + cm1)/wF[k];
                H[b][2].block(6, k, 6, 1) = I*(c1 - cm1)/wF[k];
                Eigen::VectorXcd c2 = Eigen::VectorXcd::Zero(6), cm2 = c2;
                if(s_.harmonics == 2)
                {
                    c2 = cn(2); cm2 = cn(-2);
                    H[b][3].block(6, k, 6, 1) = (c2 + cm2)*I/(kw[k]*wF[k]);
                    H[b][4].block(6, k, 6, 1) = -(c2 - cm2)/(kw[k]*wF[k]);
                }
                for(int d=0; d<6; ++d)
                {
                    double tot = 0.0;
                    for(int j=0; j<m; ++j) tot += std::norm(xt[j](d));
                    if(tot > peak(d))
                    {
                        peak(d) = tot;
                        double cap = std::norm(c0(d)) + std::norm(c1(d)) + std::norm(cm1(d));
                        if(s_.harmonics == 2) cap += std::norm(c2(d)) + std::norm(cm2(d));
                        dcaptured_[b](d) = cap*m/tot;
                    }
                }
            }
        }
    }
    // the kernels on |tau| <= t_max: H linear between the database's frequencies, below the lowest linearly to its
    // limit at w = 0 (the eta channel's heave, roll, pitch: their real part; zero otherwise), tapered to zero above
    // (fine grid dw)
    const double wmax = s_.w_max > 0.0 ? std::min(s_.w_max, db.w.back()) : db.w.back(), w0 = db.w.front();
    const double wtap = s_.w_max > 0.0 ? 0.7*wmax : 0.9*wmax;
    const double dwf = std::min(0.01, 0.5*(db.w[1] - db.w[0]));
    const int nf = (int)std::ceil(wmax/dwf) + 1;
    const int nt = (int)std::floor(s_.t_max/s_.dt);
    std::vector<std::vector<MatX>> Kf(N_, std::vector<MatX>(nch_, MatX::Zero(nrow_, 2*nt + 1)));
    // the rows with a transfer of their own (the Hilbert rows come with them) and the rows a channel carries
    std::vector<int> own;
    for(int d=0; d<6; ++d) own.push_back(d);
    if(s_.drift) for(int d=0; d<6; ++d) {own.push_back(6 + d); own.push_back(18 + d);}
    for(int b=0; b<N_; ++b)
        for(int ch=0; ch<nch_; ++ch)
        {
            std::vector<int> rows;
            for(int d : own) if(d < nrows(ch)) rows.push_back(d);
            const int nr = (int)rows.size();
            // H on the fine grid with its trapezoidal weight and the taper
            Eigen::MatrixXcd Hf(nr, nf);
            for(int q=0; q<nf; ++q)
            {
                const double om = std::min(q*dwf, wmax);
                Eigen::VectorXcd v(nr);
                if(om <= w0)
                {
                    for(int i=0; i<nr; ++i)
                    {
                        const int d = rows[i];
                        const cplx h0 = ((ch == 0 || (line && ch%3 == 0)) && d >= 2 && d <= 4) ? cplx(H[b][ch](d, 0).real()) : cplx(0.0);
                        v(i) = h0 + (H[b][ch](d, 0) - h0)*(om/w0);
                    }
                }
                else
                {
                    int k = (int)(std::upper_bound(db.w.begin(), db.w.end(), om) - db.w.begin()) - 1;
                    k = std::min(k, n - 2);
                    const double f = (om - db.w[k])/(db.w[k+1] - db.w[k]);
                    for(int i=0; i<nr; ++i) v(i) = (1.0 - f)*H[b][ch](rows[i], k) + f*H[b][ch](rows[i], k+1);
                }
                double wt = (q == 0 || q == nf - 1) ? 0.5*dwf : dwf;
                const double x = (om - wtap)/(wmax - wtap);
                if(x > 0.0) wt *= 0.5*(1.0 + std::cos(M_PI*std::min(1.0, x)));
                Hf.col(q) = v*wt/M_PI;
            }
            for(int i=-nt; i<=nt; ++i)
            {
                const double tau = i*s_.dt;
                const cplx z = std::exp(I*dwf*tau);
                cplx e = 1.0;
                Eigen::VectorXcd acc = Eigen::VectorXcd::Zero(nr);
                for(int q=0; q<nf; ++q) {acc += Hf.col(q)*e; e *= z;}
                for(int r=0; r<nr; ++r)
                {
                    Kf[b][ch](rows[r], i + nt) = acc(r).real();
                    if(rows[r] >= 6) Kf[b][ch](rows[r] + 6, i + nt) = acc(r).imag();     // H[z]: transfer -i H
                }
            }
        }
    // the drift kernels cut at drift_tau (steps)
    const int ndr = s_.drift && s_.drift_tau > 0.0 ? std::max(1, (int)std::lround(s_.drift_tau/s_.dt)) : 0;
    if(ndr > nt)
        throw std::runtime_error("coral::fluid_excitation: drift_tau beyond the kernels' range of " + std::to_string(s_.t_max) + " s");
    // tau_c: for each body and DOF, the |tau| beyond which int |K| (the channels scaled to a wave at the DOF's largest
    // excitation) is below tol of the whole
    int nc = 0;
    // a channel's amplitude in a wave of unit amplitude: eta 1, the velocities w F, the gradients k w F
    auto chsc = [&](int ch, int k) {const int q = line ? ch%3 : ch; return q == 0 ? 1.0 : (q < 3 ? wF[k] : kw[k]*wF[k]);};
    for(int b=0; b<N_; ++b)
    {
        double xmax = 0.0;
        for(int d=0; d<6; ++d)
            for(int k=0; k<n; ++k) xmax = std::max(xmax, H[b][0](d, k) == cplx(0.0) ? 0.0 : std::abs(H[b][0](d, k)));
        // the largest force and moment transfer (all channels scaled to a wave): rows far below carry rounding only
        double fmax = 0.0, mmax = 0.0;
        std::vector<double> rmax(6, 0.0);
        for(int d=0; d<6; ++d)
        {
            for(int k=0; k<n; ++k)
                for(int ch=0; ch<nch_; ++ch) rmax[d] = std::max(rmax[d], chsc(ch, k)*std::abs(H[b][ch](d, k)));
            (d < 3 ? fmax : mmax) = std::max(d < 3 ? fmax : mmax, rmax[d]);
        }
        for(int d=0; d<nrow_; ++d)
        {
            if(d < 6 && (!s_.tauc_modes[d] || !(rmax[d] > 1e-9*(d < 3 ? fmax : mmax)))) continue;
            // the peak of the transfer: the eta channel's for the excitation; for the drift rows that of all channels
            // scaled to a wave (D_d/r_d of sway or yaw has no part in eta)
            const int dh = d < 6 ? d : (d < 18 ? 6 + (d - 6)%6 : 18 + (d - 18)%6);
            int kp = 0; double hp = 0.0;
            for(int k=0; k<n; ++k)
            {
                double a = std::abs(H[b][0](dh, k));
                if(d >= 6 || line)
                    for(int ch=1; ch<nch_; ++ch) a = std::max(a, chsc(ch, k)*std::abs(H[b][ch](dh, k)));
                if(a > hp) {hp = a; kp = k;}
            }
            std::vector<double> S(2*nt + 1, 0.0);
            double tot = 0.0;
            for(int i=0; i<=2*nt; ++i)
            {
                for(int ch=0; ch<nch_; ++ch) S[i] += chsc(ch, kp)*std::fabs(Kf[b][ch](d, i));
                tot += S[i];
            }
            if(!(tot > 0.0)) continue;
            double tail = 0.0;
            int c = nt;
            for(int q=nt; q>=0; --q)
            {
                tail += S[nt + q] + (q > 0 ? S[nt - q] : 0.0);
                if(tail > s_.tol*tot) {c = q; break;}
            }
            if(d >= 6 && ndr > 0) c = std::min(c, ndr);
            if(d < 6) tauc_dof_(d) = std::max(tauc_dof_(d), c*s_.dt);
            nc = std::max(nc, c);
        }
    }
    nc = std::max(nc, 1);
    tauc_ = nc*s_.dt;
    nk_ = 2*nc + 1;
    K_.assign(N_, std::vector<MatX>(nch_, MatX::Zero(nrow_, nk_)));
    for(int b=0; b<N_; ++b)
        for(int ch=0; ch<nch_; ++ch)
            for(int i=-nc; i<=nc; ++i)
            {
                const double x = (std::fabs((double)i)/nc - 0.8)/0.2;
                const double wt = x > 0.0 ? 0.5*(1.0 + std::cos(M_PI*std::min(1.0, x))) : 1.0;
                K_[b][ch].col(i + nc) = Kf[b][ch].col(i + nt)*wt*s_.dt;
                if(ndr > 0 && nrow_ > 6)
                {
                    // the drift rows: their own taper over the last fifth of drift_tau, zero beyond
                    const double xd = (std::fabs((double)i)/ndr - 0.8)/0.2;
                    const double wd = xd >= 1.0 ? 0.0 : (xd > 0.0 ? 0.5*(1.0 + std::cos(M_PI*xd)) : 1.0);
                    K_[b][ch].col(i + nc).tail(nrow_ - 6) *= wd;
                }
            }
    for(int b=0; b<N_; ++b)
        for(int ch=0; ch<nch_; ++ch)
            K_[b][ch].conservativeResize(nrows(ch), Eigen::NoChange);     // the rows the channel carries
    if(s_.lag < 0.0)
        lag_ = tauc_ + s_.dt;
    else
    {
        if(s_.lag < tauc_ + s_.dt - 1e-12)
        {
            std::ostringstream o;
            o << "coral::fluid_excitation: lag " << s_.lag << " s is shorter than tau_c + dt = " << tauc_ + s_.dt << " s";
            throw std::runtime_error(o.str());
        }
        lag_ = s_.lag;
    }
    reset(0.0);
}

Eigen::MatrixXcd fluid_excitation::fit_headings(const hydro_db &db, double we, const std::vector<Eigen::VectorXcd> &xt, Vec6 &captured,
                                                Vec6 &peak, std::vector<int> &kpk, int k) const
{
    const int m = (int)xt.size();
    const double h = db.depth, g = db.g;
    Eigen::MatrixXcd T = Eigen::MatrixXcd::Zero(m, nch_), Xm(m, 6);
    for(int j=0; j<m; ++j)
    {
        Xm.row(j) = xt[j].transpose();
        const double b = db.beta[j], w0 = db.omega0(we, b);
        if(!(w0 > 0.0)) {Xm.row(j).setZero(); continue;}    // no wave of this heading at we: left out
        const double kk = wave_field::wavenumber(w0, h, g);
        const double F = (h <= 0.0 || kk*h > 20.0) ? std::exp(kk*s_.z_sample) : std::cosh(kk*(s_.z_sample + h))/std::sinh(kk*h);
        const double wf = w0*F;
        T(j, 0) = 1.0;
        if(nch_ >= 3) {T(j, 1) = wf*std::cos(b); T(j, 2) = wf*std::sin(b);}
        if(nch_ == 5) {T(j, 3) = -I*kk*wf*std::cos(2.0*b); T(j, 4) = -I*kk*wf*std::sin(2.0*b);}
    }
    // the columns scaled to unit norm (the gradients are k times the velocities), solved by SVD
    Eigen::VectorXd sc(nch_);
    for(int ch=0; ch<nch_; ++ch) {sc(ch) = T.col(ch).norm(); if(sc(ch) > 0.0) T.col(ch) /= sc(ch); else sc(ch) = 1.0;}
    Eigen::JacobiSVD<Eigen::MatrixXcd> svd(T, Eigen::ComputeThinU | Eigen::ComputeThinV);
    svd.setThreshold(1e-8);
    Eigen::MatrixXcd C = svd.solve(Xm);
    const Eigen::MatrixXcd R = T*C - Xm;
    for(int ch=0; ch<nch_; ++ch) C.row(ch) /= sc(ch);
    for(int d=0; d<6; ++d)
    {
        const double tot = Xm.col(d).squaredNorm();
        if(tot > peak(d))
        {
            peak(d) = tot;
            kpk[d] = k;
            captured(d) = 1.0 - R.col(d).squaredNorm()/tot;
        }
    }
    return C;
}

Vec3 fluid_excitation::line_point(int p) const
{
    // the centre, then outwards in pairs: +1, -1, +2, -2, ...
    const double q = ((p + 1)/2)*(p%2 ? 1.0 : -1.0)*s_.line_length/(s_.line - 1);
    return Vec3(q*std::cos(s_.line_angle), q*std::sin(s_.line_angle), 0.0);
}

Eigen::MatrixXcd fluid_excitation::fit_line(const hydro_db &db, double om, const std::vector<Eigen::VectorXcd> &xt, Vec6 &captured,
                                            Vec6 &peak) const
{
    const int m = (int)xt.size();
    const double h = db.depth, kk = wave_field::wavenumber(om, h, db.g);
    const double wf = om*((h <= 0.0 || kk*h > 20.0) ? std::exp(kk*s_.z_sample) : std::cosh(kk*(s_.z_sample + h))/std::sinh(kk*h));
    // the channels in a wave of unit amplitude from each heading, the velocities without their w F
    Eigen::MatrixXcd T(m, nch_), Xm(m, 6);
    for(int j=0; j<m; ++j)
    {
        Xm.row(j) = xt[j].transpose();
        const double cb = std::cos(db.beta[j]), sb = std::sin(db.beta[j]);
        for(int p=0; p<s_.line; ++p)
        {
            const Vec3 q = line_point(p);
            const cplx e = std::exp(-I*kk*(q(0)*cb + q(1)*sb));
            T(j, 3*p) = e; T(j, 3*p + 1) = e*cb; T(j, 3*p + 2) = e*sb;
        }
    }
    Eigen::JacobiSVD<Eigen::MatrixXcd> svd(T, Eigen::ComputeThinU | Eigen::ComputeThinV);
    const Eigen::VectorXd sv = svd.singularValues();
    const double al = 0.01*sv(0);
    const Eigen::VectorXd f = sv.array()/(sv.array().square() + al*al);
    Eigen::MatrixXcd C = svd.matrixV()*(f.asDiagonal()*(svd.matrixU().adjoint()*Xm));
    const Eigen::MatrixXcd R = T*C - Xm;
    for(int ch=0; ch<nch_; ++ch) if(ch%3 > 0) C.row(ch) /= wf;
    for(int d=0; d<6; ++d)
    {
        const double tot = Xm.col(d).squaredNorm();
        if(tot > peak(d))
        {
            peak(d) = tot;
            captured(d) = 1.0 - R.col(d).squaredNorm()/tot;
        }
    }
    return C;
}

std::string fluid_excitation::summary() const
{
    std::ostringstream o;
    if(s_.line > 0)
        o << "eta, u, v at " << s_.line << " points on a line of " << s_.line_length << " m";
    else
        o << (s_.harmonics == 0 ? "one heading" : (s_.harmonics == 1 ? "harmonics 1 (eta, u, v)" : "harmonics 2 (eta, u, v, u_x - v_y, u_y + v_x)"));
    o << ", tau_c " << tauc_ << " s (surge to yaw alone: " << tauc_dof_(0) << " " << tauc_dof_(1) << " " << tauc_dof_(2) << " "
      << tauc_dof_(3) << " " << tauc_dof_(4) << " " << tauc_dof_(5) << "), lag " << lag_ << " s";
    if(s_.harmonics > 0)
    {
        double lo = 1.0;
        for(const Vec6 &c : captured_) lo = std::min(lo, c.minCoeff());
        o << ", share of X captured at its peak >= " << lo;
        if(captured_.size() == 1)
        {
            o << " (surge to yaw:";
            for(int d=0; d<6; ++d) o << " " << captured_[0](d);
            o << ")";
        }
    }
    if(s_.drift)
    {
        o << ", slow drift (Newman";
        if(s_.drift_tau > 0.0) o << ", kernels cut at " << s_.drift_tau << " s";
        o << ")";
        if(s_.harmonics > 0)
        {
            // the horizontal modes: heave, roll and pitch drift are small and often noise in the database
            double lo = 1.0;
            for(const Vec6 &c : dcaptured_) for(int d : {0, 1, 5}) lo = std::min(lo, c(d));
            o << ", share of D captured (surge, sway, yaw) >= " << lo;
        }
    }
    return o.str();
}

void fluid_excitation::set_lag(double lag)
{
    if(lag < tauc_ + s_.dt - 1e-12)
    {
        std::ostringstream o;
        o << "coral::fluid_excitation: lag " << lag << " s is shorter than tau_c + dt = " << tauc_ + s_.dt << " s";
        throw std::runtime_error(o.str());
    }
    lag_ = lag;
}

void fluid_excitation::points(std::vector<Vec3> &pts, double t) const
{
    const double d = s_.spacing;
    for(const Vec3 &c : c_)
    {
        const Vec3 p = Vec3(c(0), c(1), s_.z_sample) + t*s_.velocity;
        if(s_.line > 0)
        {
            for(int q=0; q<s_.line; ++q) pts.push_back(p + line_point(q));
            continue;
        }
        pts.push_back(p);
        if(npt_ == 5)
            for(const Vec3 &e : {Vec3(d, 0, 0), Vec3(-d, 0, 0), Vec3(0, d, 0), Vec3(0, -d, 0)}) pts.push_back(p + e);
    }
}

void fluid_excitation::reset(double t0)
{
    t0_ = t0;
    n0_ = 0;
    ch_.clear();
    j0_ = 0;
    fg_.clear();
    fok_.clear();
}

void fluid_excitation::sample_to(const wave_kinematics &kin, const void *owner, long n) const
{
    std::vector<Vec3> pts;
    const double d2 = 2.0*s_.spacing;
    // the channels in the ship's frame (a forward-speed database: course; 0 otherwise)
    const double cc = std::cos(s_.course), sc = std::sin(s_.course), c2 = std::cos(2.0*s_.course), s2 = std::sin(2.0*s_.course);
    for(long q = n0_ + (long)ch_.size(); q <= n; ++q)
    {
        const double t = t0_ + q*s_.dt;
        pts.clear();
        points(pts, t);
        VecX v(nch_*N_);
        for(int b=0; b<N_; ++b)
        {
            const int i0 = b*npt_;
            Vec3 u[5], du; double pr;
            if(s_.line > 0)
            {
                for(int p=0; p<npt_; ++p)
                {
                    kin.kinematics_at(owner, i0 + p, pts[i0 + p], t, u[0], du, pr);
                    v(nch_*b + 3*p) = kin.elevation_at(owner, i0 + p, pts[i0 + p], t);
                    v(nch_*b + 3*p + 1) = u[0](0);
                    v(nch_*b + 3*p + 2) = u[0](1);
                }
                continue;
            }
            for(int p=0; p<npt_; ++p) kin.kinematics_at(owner, i0 + p, pts[i0 + p], t, u[p], du, pr);
            v(nch_*b) = kin.elevation_at(owner, i0, pts[i0], t);
            if(nch_ >= 3) {v(nch_*b + 1) = cc*u[0](0) + sc*u[0](1); v(nch_*b + 2) = -sc*u[0](0) + cc*u[0](1);}
            if(nch_ == 5)
            {
                // points: centre, +x, -x, +y, -y; into the ship's frame (course: by -2 course)
                const double g1 = (u[1](0) - u[2](0))/d2 - (u[3](1) - u[4](1))/d2;
                const double g2 = (u[3](0) - u[4](0))/d2 + (u[1](1) - u[2](1))/d2;
                v(nch_*b + 3) = c2*g1 + s2*g2;
                v(nch_*b + 4) = -s2*g1 + c2*g2;
            }
        }
        ch_.push_back(v);
    }
}

double fluid_excitation::channel(long n, int b, int ch) const
{
    if(n < 0 || n < n0_ || n >= n0_ + (long)ch_.size()) return 0.0;
    return ch_[n - n0_](nch_*b + ch);
}

const VecX &fluid_excitation::f_grid(const wave_kinematics &kin, const void *owner, long j) const
{
    if(fg_.empty()) j0_ = j;
    while(j < j0_) {fg_.push_front(VecX()); fok_.push_front(false); --j0_;}
    while(j >= j0_ + (long)fg_.size()) {fg_.push_back(VecX()); fok_.push_back(false);}
    const size_t q = j - j0_;
    if(!fok_[q])
    {
        const int nc = (nk_ - 1)/2;
        sample_to(kin, owner, j + nc);
        VecX F = VecX::Zero(nrow_*N_);
        for(int b=0; b<N_; ++b)
            for(int ch=0; ch<nch_; ++ch)
            {
                const MatX &K = K_[b][ch];
                VecX acc = VecX::Zero(K.rows());
                for(int i=0; i<nk_; ++i)
                {
                    const double c = channel(j - (i - nc), b, ch);
                    if(c != 0.0) acc += K.col(i)*c;
                }
                F.segment(nrow_*b, K.rows()) += acc;
            }
        fg_[q] = F;
        fok_[q] = true;
    }
    return fg_[q];
}

VecX fluid_excitation::rows_at(const wave_kinematics &kin, const void *owner, double t) const
{
    // every sample up to the current time now, while the source has it: the sampled fluid keeps only its last time
    // levels, and with a lag longer than tau_c + dt (a common lag) the kernels reach no further than lag - tau_c back
    sample_to(kin, owner, (long)std::floor((t - t0_)/s_.dt + 1.0e-9));
    const double s = (t - lag_ - t0_)/s_.dt;
    const long j = (long)std::floor(s);
    const double f = s - j;
    const int nc = (nk_ - 1)/2;
    if(j + 1 < -nc) return VecX();
    const VecX F0 = f_grid(kin, owner, j);
    if(f <= 0.0) return F0;
    return (1.0 - f)*F0 + f*f_grid(kin, owner, j + 1);
}

VecX fluid_excitation::force(const wave_kinematics &kin, const void *owner, double t) const
{
    const VecX R = rows_at(kin, owner, t);
    if(R.size() == 0) return VecX::Zero(6*N_);
    if(nrow_ == 6) return R;
    VecX F(6*N_);
    for(int b=0; b<N_; ++b) F.segment<6>(6*b) = R.segment<6>(nrow_*b);
    return F;
}

VecX fluid_excitation::drift(const wave_kinematics &kin, const void *owner, double t) const
{
    VecX F = VecX::Zero(6*N_);
    if(!s_.drift) return F;
    const VecX R = rows_at(kin, owner, t);
    if(R.size() == 0) return F;
    // Re(Z+ conj Z-), Z = z + i H[z]
    for(int b=0; b<N_; ++b)
        for(int d=0; d<6; ++d)
        {
            const int o = nrow_*b;
            F(6*b + d) = R(o + 18 + d)*R(o + 6 + d) + R(o + 24 + d)*R(o + 12 + d);
        }
    return F;
}

double fluid_excitation::eta(const wave_kinematics &kin, const void *owner, int b, double t) const
{
    sample_to(kin, owner, (long)std::floor((t - t0_)/s_.dt + 1.0e-9));
    const double s = (t - lag_ - t0_)/s_.dt;
    const long j = (long)std::floor(s);
    const double f = s - j;
    if(j + 1 < 0) return 0.0;
    sample_to(kin, owner, j + 1);
    return (1.0 - f)*channel(j, b, 0) + f*channel(j + 1, b, 0);
}

void fluid_excitation::commit(double t)
{
    const int nc = (nk_ - 1)/2;
    const long j = (long)std::floor((t - lag_ - t0_)/s_.dt) - 2;
    // the force grid before j and the samples before j - nc are no longer needed
    while(!fg_.empty() && j0_ < j) {fg_.pop_front(); fok_.pop_front(); ++j0_;}
    while(!ch_.empty() && n0_ < j - nc) {ch_.pop_front(); ++n0_;}
}

void fluid_excitation::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(t0_);
    o.i(n0_);
    o.list(ch_, [&](const VecX &x){o.m(x);});
}

bool fluid_excitation::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.d(t0_);
    in.i(n0_);
    ch_.clear();
    in.list(ch_, [&](VecX &x){in.m(x);});
    fg_.clear();
    fok_.clear();
    j0_ = 0;
    k = in.k;
    return in.ok;
}

}
