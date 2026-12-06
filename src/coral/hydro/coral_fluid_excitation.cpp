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
    nch_ = s_.harmonics == 2 ? 5 : (s_.harmonics == 1 ? 3 : 1);
    npt_ = s_.harmonics == 2 ? 5 : 1;
    if(s_.harmonics > 0)
    {
        const int need = 2*s_.harmonics + 1;
        bool ok = m >= need;
        for(int j=0; ok && j<m; ++j)
        {
            const double d = (j + 1 < m ? db.beta[j+1] : db.beta[0] + 2.0*M_PI) - db.beta[j];
            ok = std::fabs(d - 2.0*M_PI/m) < 1e-6;
        }
        if(!ok)
            throw std::runtime_error("coral::fluid_excitation: harmonics " + std::to_string(s_.harmonics) + " need at least "
                                     + std::to_string(need) + " headings around the full circle, equally spaced (the database has "
                                     + std::to_string(m) + ")");
    }
    for(int b=0; b<N_; ++b) c_.push_back(db.body[b].ref);
    // the transfer functions per body and channel on the database's frequencies (6 x n each)
    std::vector<double> kw(n), Fz(n);
    for(int k=0; k<n; ++k)
    {
        kw[k] = wave_field::wavenumber(db.w[k], h, g);
        Fz[k] = (h <= 0.0 || kw[k]*h > 20.0) ? std::exp(kw[k]*s_.z_sample)
                                             : std::cosh(kw[k]*(s_.z_sample + h))/std::sinh(kw[k]*h);
    }
    std::vector<std::vector<Eigen::MatrixXcd>> H(N_, std::vector<Eigen::MatrixXcd>(nch_, Eigen::MatrixXcd::Zero(6, n)));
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
                H[b][0].col(k) = db.excitation(om, s_.heading).segment(6*b, 6)*std::conj(db.ref_phase(b, om, s_.heading));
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
            const double wF = om*Fz[k];
            H[b][0].col(k) = c0;
            H[b][1].col(k) = (c1 + cm1)/wF;
            H[b][2].col(k) = I*(c1 - cm1)/wF;
            Eigen::VectorXcd c2 = Eigen::VectorXcd::Zero(6), cm2 = c2;
            if(s_.harmonics == 2)
            {
                c2 = cn(2); cm2 = cn(-2);
                H[b][3].col(k) = (c2 + cm2)*I/(kw[k]*wF);
                H[b][4].col(k) = -(c2 - cm2)/(kw[k]*wF);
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
    // the kernels on |tau| <= t_max: H linear between the database's frequencies, below the lowest linearly to its
    // limit at w = 0 (the eta channel's heave, roll, pitch: their real part; zero otherwise), tapered to zero above
    // (fine grid dw)
    const double wmax = s_.w_max > 0.0 ? std::min(s_.w_max, db.w.back()) : db.w.back(), w0 = db.w.front();
    const double wtap = s_.w_max > 0.0 ? 0.7*wmax : 0.9*wmax;
    const double dwf = std::min(0.01, 0.5*(db.w[1] - db.w[0]));
    const int nf = (int)std::ceil(wmax/dwf) + 1;
    const int nt = (int)std::floor(s_.t_max/s_.dt);
    std::vector<std::vector<MatX>> Kf(N_, std::vector<MatX>(nch_, MatX::Zero(6, 2*nt + 1)));
    for(int b=0; b<N_; ++b)
        for(int ch=0; ch<nch_; ++ch)
        {
            // H on the fine grid with its trapezoidal weight and the taper
            Eigen::MatrixXcd Hf(6, nf);
            for(int q=0; q<nf; ++q)
            {
                const double om = std::min(q*dwf, wmax);
                Eigen::VectorXcd v;
                if(om <= w0)
                {
                    Eigen::VectorXcd h0 = Eigen::VectorXcd::Zero(6);
                    if(ch == 0) for(int d : {2, 3, 4}) h0(d) = H[b][ch](d, 0).real();
                    v = h0 + (H[b][ch].col(0) - h0)*(om/w0);
                }
                else
                {
                    int k = (int)(std::upper_bound(db.w.begin(), db.w.end(), om) - db.w.begin()) - 1;
                    k = std::min(k, n - 2);
                    const double f = (om - db.w[k])/(db.w[k+1] - db.w[k]);
                    v = (1.0 - f)*H[b][ch].col(k) + f*H[b][ch].col(k+1);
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
                Eigen::VectorXcd acc = Eigen::VectorXcd::Zero(6);
                for(int q=0; q<nf; ++q) {acc += Hf.col(q)*e; e *= z;}
                Kf[b][ch].col(i + nt) = acc.real();
            }
        }
    // tau_c: for each body and DOF, the |tau| beyond which int |K| (the channels scaled to a wave at the DOF's largest
    // excitation) is below tol of the whole
    int nc = 0;
    for(int b=0; b<N_; ++b)
    {
        double xmax = 0.0;
        for(int d=0; d<6; ++d)
            for(int k=0; k<n; ++k) xmax = std::max(xmax, H[b][0](d, k) == cplx(0.0) ? 0.0 : std::abs(H[b][0](d, k)));
        for(int d=0; d<6; ++d)
        {
            int kp = 0; double hp = 0.0;
            for(int k=0; k<n; ++k) if(std::abs(H[b][0](d, k)) > hp) {hp = std::abs(H[b][0](d, k)); kp = k;}
            const double wF = db.w[kp]*Fz[kp], scale[5] = {1.0, wF, wF, kw[kp]*wF, kw[kp]*wF};
            std::vector<double> S(2*nt + 1, 0.0);
            double tot = 0.0;
            for(int i=0; i<=2*nt; ++i)
            {
                for(int ch=0; ch<nch_; ++ch) S[i] += scale[ch]*std::fabs(Kf[b][ch](d, i));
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
            nc = std::max(nc, c);
        }
    }
    nc = std::max(nc, 1);
    tauc_ = nc*s_.dt;
    nk_ = 2*nc + 1;
    K_.assign(N_, std::vector<MatX>(nch_, MatX::Zero(6, nk_)));
    for(int b=0; b<N_; ++b)
        for(int ch=0; ch<nch_; ++ch)
            for(int i=-nc; i<=nc; ++i)
            {
                const double x = (std::fabs((double)i)/nc - 0.8)/0.2;
                const double wt = x > 0.0 ? 0.5*(1.0 + std::cos(M_PI*std::min(1.0, x))) : 1.0;
                K_[b][ch].col(i + nc) = Kf[b][ch].col(i + nt)*wt*s_.dt;
            }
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

std::string fluid_excitation::summary() const
{
    std::ostringstream o;
    o << (s_.harmonics == 0 ? "one heading" : (s_.harmonics == 1 ? "harmonics 1 (eta, u, v)" : "harmonics 2 (eta, u, v, u_x - v_y, u_y + v_x)"))
      << ", tau_c " << tauc_ << " s, lag " << lag_ << " s";
    if(s_.harmonics > 0)
    {
        double lo = 1.0;
        for(const Vec6 &c : captured_) lo = std::min(lo, c.minCoeff());
        o << ", share of X captured at its peak >= " << lo;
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

void fluid_excitation::points(std::vector<Vec3> &pts) const
{
    const double d = s_.spacing;
    for(const Vec3 &c : c_)
    {
        const Vec3 p(c(0), c(1), s_.z_sample);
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
    points(pts);
    const double d2 = 2.0*s_.spacing;
    for(long q = n0_ + (long)ch_.size(); q <= n; ++q)
    {
        const double t = t0_ + q*s_.dt;
        VecX v(nch_*N_);
        for(int b=0; b<N_; ++b)
        {
            const int i0 = b*npt_;
            Vec3 u[5], du; double pr;
            for(int p=0; p<npt_; ++p) kin.kinematics_at(owner, i0 + p, pts[i0 + p], t, u[p], du, pr);
            v(nch_*b) = kin.elevation_at(owner, i0, pts[i0], t);
            if(nch_ >= 3) {v(nch_*b + 1) = u[0](0); v(nch_*b + 2) = u[0](1);}
            if(nch_ == 5)
            {
                // points: centre, +x, -x, +y, -y
                v(nch_*b + 3) = (u[1](0) - u[2](0))/d2 - (u[3](1) - u[4](1))/d2;
                v(nch_*b + 4) = (u[3](0) - u[4](0))/d2 + (u[1](1) - u[2](1))/d2;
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
        VecX F = VecX::Zero(6*N_);
        for(int b=0; b<N_; ++b)
            for(int ch=0; ch<nch_; ++ch)
            {
                const MatX &K = K_[b][ch];
                Vec6 acc = Vec6::Zero();
                for(int i=0; i<nk_; ++i)
                {
                    const double c = channel(j - (i - nc), b, ch);
                    if(c != 0.0) acc += K.col(i)*c;
                }
                F.segment<6>(6*b) += acc;
            }
        fg_[q] = F;
        fok_[q] = true;
    }
    return fg_[q];
}

VecX fluid_excitation::force(const wave_kinematics &kin, const void *owner, double t) const
{
    // every sample up to the current time now, while the source has it: the sampled fluid keeps only its last time
    // levels, and with a lag longer than tau_c + dt (a common lag) the kernels reach no further than lag - tau_c back
    sample_to(kin, owner, (long)std::floor((t - t0_)/s_.dt + 1.0e-9));
    const double s = (t - lag_ - t0_)/s_.dt;
    const long j = (long)std::floor(s);
    const double f = s - j;
    const int nc = (nk_ - 1)/2;
    if(j + 1 < -nc) return VecX::Zero(6*N_);
    const VecX F0 = f_grid(kin, owner, j);
    if(f <= 0.0) return F0;
    return (1.0 - f)*F0 + f*f_grid(kin, owner, j + 1);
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
