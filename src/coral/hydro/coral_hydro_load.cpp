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

#include"coral/hydro/coral_hydro_load.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/hydro/coral_sampled_kinematics.h"
#include<cmath>
#include<complex>
#include<stdexcept>

namespace coral
{

hydro_load::hydro_load(const model &m, std::shared_ptr<const hydro_db> db, const std::vector<int> &bodies,
                       std::shared_ptr<const wave_field> waves, const hydro_settings &s, const std::string &name, int coord0)
    : name_(name), db_(std::move(db)), waves_(std::move(waves)), set_(s), map_(bodies), c0_(coord0)
{
    db_->check();
    const int N = db_->nbody();
    if(db_->nmode() > 0 && (c0_ < 0 || c0_ + db_->nmode() > m.ncoord()))
        throw std::runtime_error("coral::hydro_load: the database has " + std::to_string(db_->nmode()) + " generalized modes: they need "
                                 "as many generalized coordinates of the model (a modal structure)");
    if((int)map_.size() != N)
        throw std::runtime_error("coral::hydro_load: the database has " + std::to_string(N) + " bodies");
    s_.resize(N);
    p0_.resize(N);
    R0_.resize(N);
    buoy_.resize(N);
    buoy_m_.assign(N, Vec3::Zero());
    for(int i=0; i<N; ++i)
    {
        const rigid_body &b = m.body(map_[i]);
        p0_[i] = db_->body[i].ref;
        s_[i] = b.to_body(p0_[i]);
        R0_[i] = b.R;
        buoy_[i] = db_->body[i].volume >= 0.0 ? db_->rho*db_->g*db_->body[i].volume : b.mass*std::fabs(m.gravity(2));
        // the buoyancy at the centre of buoyancy at rest (the hydrostatic matrix holds how it changes with the motion)
        if(db_->body[i].volume >= 0.0 && db_->body[i].has_cob)
            buoy_m_[i] = (db_->body[i].cob - p0_[i]).cross(Vec3(0.0, 0.0, buoy_[i]));
    }
    // radiation
    if(set_.radiation)
    {
        K_.compute(*db_, set_.t_memory, set_.dt_memory);
        if(set_.taper_memory) K_.taper();
        // forward speed: A_inf fitted to the database (Ogilvie, with the C_speed/w^2 part) rather than the exact limit: K from
        // B on the finite range of frequencies then gives the database's A(w) where the waves are (heave and pitch of a
        // Wigley hull at Fn 0.3 within 5 - 6 % of the frequency domain at the encounter frequencies of the waves, the exact
        // limit 8 - 22 %)
        Ainf_ = db_->has_ainf && !db_->has_speed() && !set_.taper_memory ? db_->Ainf : ogilvie_ainf(*db_, K_);
        if(db_->has_speed())
        {
            Cspeed_ = db_->Cspeed;
            // C_speed fitted with A_inf (the default; validation/14_kcs_time_domain); a database with fewer than three
            // frequencies above tau_min keeps its own C_speed unless the input asked for the fit
            if(set_.fit_restoring > 0.0 && !ogilvie_fit(*db_, K_, set_.fit_restoring, Ainf_, Cspeed_) && set_.fit_restoring_required)
                throw std::runtime_error("hydro: fit_restoring needs at least three frequencies above tau_min");
        }
        if(set_.state_space)
            ss_.identify(K_, set_.ss_tol, set_.ss_order);
    }
    else
        Ainf_ = MatX::Zero(db_->ndof(), db_->ndof());
    // the frequency of each wave component at the bodies: with a current U the components (intrinsic frequency w, wave
    // number k) arrive Doppler-shifted, w_e = w + k . U
    if(waves_)
        for(const auto &c : waves_->components())
        {
            const double k = c.k > 0.0 ? c.k : wave_field::wavenumber(c.w, waves_->depth(), waves_->g());
            // forward speed of the database: the bodies advance at U along +x (the frame moves with them), as a current -U
            const double ux = set_.current(0) - db_->speed;
            we_.push_back(c.w + k*(std::cos(c.beta)*ux + std::sin(c.beta)*set_.current(1)));
            kc_.push_back(k);
        }
    // excitation per wave component (at the encounter frequency)
    if(set_.excitation && waves_)
    {
        size_t i = 0;
        for(const auto &c : waves_->components())
            Xc_.push_back(c.a*std::exp(std::complex<double>(0.0, c.phase))*db_->excitation(we_[i++], c.beta));
    }
    if(set_.drift && !db_->has_drift)
        throw std::runtime_error("coral::hydro_load: drift forces asked for, the database has none");
    if(db_->has_speed() && (set_.drift >= 3 || set_.sum_frequency || set_.drift_damping))
        throw std::runtime_error("coral::hydro_load: a forward-speed database has the mean drift (added resistance) and Newman's "
                                 "slowly varying drift only");
    if(set_.drift && waves_)
    {
        size_t i = 0;
        for(const auto &c : waves_->components())
        {
            // a forward-speed database is tabulated at the encounter frequency
            Dc_.push_back(db_->drift(db_->has_speed() ? we_[i] : c.w, c.beta));
            ++i;
        }
    }
    const int nd = db_->ndof();
    if(set_.drift >= 3)
    {
        if(!db_->has_qtf)
            throw std::runtime_error("coral::hydro_load: slow_drift qtf asked for, the database has no QTF");
        if(waves_)
        {
            const auto &comp = waves_->components();
            const int nc = (int)comp.size();
            std::vector<std::vector<VecXc>> T(nc, std::vector<VecXc>(nc));
            VecX any = VecX::Zero(nd);
            for(int k=0; k<nc; ++k)
                for(int l=0; l<=k; ++l)
                {
                    T[k][l] = db_->qtf(comp[k].w, comp[l].w, comp[k].beta, comp[l].beta);
                    T[l][k] = T[k][l].conjugate();
                    any += T[k][l].cwiseAbs();
                }
            if(set_.drift == 4)
            {
                std::vector<VecX> dd(nc);
                for(int k=0; k<nc; ++k) dd[k] = Dc_[k] - T[k][k].real();
                for(int k=0; k<nc; ++k)
                    for(int l=0; l<nc; ++l)
                        T[k][l] += (0.5*(dd[k] + dd[l])).cast<std::complex<double>>();
                for(int k=0; k<nc; ++k) any += Dc_[k].cwiseAbs();
            }
            for(int i=0; i<nd; ++i)
            {
                if(any(i) == 0.0) continue;
                qdof_.push_back(i);
                Eigen::MatrixXcd M(nc, nc);
                for(int k=0; k<nc; ++k)
                    for(int l=0; l<nc; ++l)
                        M(k, l) = T[k][l](i);
                Qm_.push_back(M);
            }
        }
    }
    if(set_.sum_frequency)
    {
        if(!db_->has_qtf_sum)
            throw std::runtime_error("coral::hydro_load: sum_frequency asked for, the database has no sum-frequency QTF");
        if(waves_)
        {
            const auto &comp = waves_->components();
            const int nc = (int)comp.size();
            std::vector<std::vector<VecXc>> T(nc, std::vector<VecXc>(nc));
            VecX any = VecX::Zero(nd);
            for(int k=0; k<nc; ++k)
                for(int l=0; l<=k; ++l)
                {
                    T[k][l] = db_->qtf_sum(comp[k].w, comp[l].w, comp[k].beta, comp[l].beta);
                    T[l][k] = T[k][l];
                    any += T[k][l].cwiseAbs();
                }
            for(int i=0; i<nd; ++i)
            {
                if(any(i) == 0.0) continue;
                sdof_.push_back(i);
                Eigen::MatrixXcd M(nc, nc);
                for(int k=0; k<nc; ++k) for(int l=0; l<nc; ++l) M(k, l) = T[k][l](i);
                Sm_.push_back(M);
            }
        }
    }
    Bw_ = MatX::Zero(nd, nd);
    if(set_.drift_damping)
    {
        if(!db_->has_drift)
            throw std::runtime_error("coral::hydro_load: drift_damping needs the drift forces of the database");
        if(waves_)
        {
            const int n = db_->nfreq(), m = db_->nheading();
            const double dw = n > 1 ? (db_->w.back() - db_->w.front())/(n - 1) : 0.1;
            const double db = m > 1 ? (db_->beta.back() - db_->beta.front())/(m - 1) : 0.0;
            for(const auto &c : waves_->components())
            {
                const double g = waves_->g(), h = waves_->depth();
                const double k = c.k > 0.0 ? c.k : wave_field::wavenumber(c.w, h, g);
                const double kh = h > 0.0 ? k*h : 1e3;
                const double cg = kh > 20.0 ? 0.5*c.w/k : 0.5*c.w/k*(1.0 + 2.0*kh/std::sinh(2.0*kh));
                const VecX D = db_->drift(c.w, c.beta);
                const VecX Dw = (db_->drift(c.w + dw, c.beta) - db_->drift(std::max(c.w - dw, 1e-6), c.beta))/(2.0*dw);
                const VecX Db = db > 0.0 ? VecX((db_->drift(c.w, c.beta + db) - db_->drift(c.w, c.beta - db))/(2.0*db)) : VecX(VecX::Zero(nd));
                const double cb = std::cos(c.beta), sb = std::sin(c.beta), a2 = c.a*c.a;
                for(int b=0; b<db_->nbody(); ++b)
                    for(int i=0; i<2; ++i)
                    {
                        const int r = 6*b + i;
                        Bw_(r, 6*b) += a2*(2.0*cb/cg*D(r) + k*cb*Dw(r) - sb/cg*Db(r));
                        Bw_(r, 6*b + 1) += a2*(2.0*sb/cg*D(r) + k*sb*Dw(r) + cb/cg*Db(r));
                    }
            }
        }
    }
}

VecX hydro_load::drift_damping_force(const model &m, double t) const
{
    if(!set_.drift_damping || !waves_)
        return VecX::Zero(db_->ndof());
    const double r = waves_->ramp(t);
    VecX v = velocity(m);
    for(int b=0; b<db_->nbody(); ++b) {v(6*b) -= set_.current(0); v(6*b + 1) -= set_.current(1);}
    return -r*r*(Bw_*v);
}

VecX hydro_load::sum_frequency_force(double t) const
{
    VecX F = VecX::Zero(db_->ndof());
    if(!set_.sum_frequency || !waves_)
        return F;
    const auto &comp = waves_->components();
    const int nc = (int)comp.size();
    Eigen::VectorXcd u(nc);
    for(int k=0; k<nc; ++k)
        u(k) = comp[k].a*std::exp(std::complex<double>(0.0, we_[k]*t + comp[k].phase));
    for(size_t q=0; q<sdof_.size(); ++q)
        F(sdof_[q]) = (u.transpose()*(Sm_[q]*u))(0).real();
    const double r = waves_->ramp(t);
    return r*r*F;
}

VecX hydro_load::displacement(const model &m) const
{
    const int N = db_->nbody();
    VecX xi(db_->ndof());
    for(int q=0; q<db_->nmode(); ++q) xi(6*N + q) = m.cq(c0_ + q);
    for(int i=0; i<N; ++i)
    {
        const rigid_body &b = m.body(map_[i]);
        xi.segment<3>(6*i) = b.point(s_[i]) - p0_[i];
        xi.segment<3>(6*i+3) = log_so3(b.R*R0_[i].transpose());
    }
    return xi;
}

VecX hydro_load::velocity(const model &m) const
{
    const int N = db_->nbody();
    VecX v(db_->ndof());
    for(int q=0; q<db_->nmode(); ++q) v(6*N + q) = m.cv(c0_ + q);
    for(int i=0; i<N; ++i)
    {
        const rigid_body &b = m.body(map_[i]);
        v.segment<3>(6*i) = b.point_velocity(s_[i]);
        v.segment<3>(6*i+3) = b.omega_global();
    }
    return v;
}

VecX hydro_load::acceleration(const model &m) const
{
    const int N = db_->nbody();
    VecX a(db_->ndof());
    for(int q=0; q<db_->nmode(); ++q) a(6*N + q) = m.ca(c0_ + q);
    for(int i=0; i<N; ++i)
    {
        const rigid_body &b = m.body(map_[i]);
        a.segment<3>(6*i) = b.point_acceleration(s_[i]);
        a.segment<3>(6*i+3) = b.R*b.wd;
    }
    return a;
}

VecX hydro_load::hydrostatic_force(const model &m) const
{
    const int N = db_->nbody();
    VecX F = VecX::Zero(db_->ndof());
    if(set_.hydrostatics)
        F -= db_->C*displacement(m);
    if(set_.buoyancy)
        for(int i=0; i<N; ++i)
        {
            F(6*i+2) += buoy_[i];
            F.segment<3>(6*i+3) += buoy_m_[i];
        }
    return F;
}

VecX hydro_load::excitation_force(double t) const
{
    const int nd = db_->ndof();
    if(t == exc_t_)
        return exc_f_;
    VecX F = VecX::Zero(nd);
    if(set_.excitation && fe_)
        F = fe_->force(*kin_, this, t);
    else if(set_.excitation && waves_)
    {
        const auto &comp = waves_->components();
        for(size_t c=0; c<comp.size(); ++c)
        {
            const std::complex<double> e = std::exp(std::complex<double>(0.0, we_[c]*t));
            F += (Xc_[c]*e).real();
        }
        F *= waves_->ramp(t);
    }
    exc_t_ = t;
    exc_f_ = F;
    return F;
}

VecX hydro_load::excitation_force(const model &m, double t) const
{
    if(!set_.displaced_excitation || !set_.excitation || fe_ || !waves_)
        return excitation_force(t);
    // the phase of each component at each body's horizontal displacement (HydroDyn's ExctnDisp 1)
    const int N = db_->nbody();
    const VecX xi = displacement(m);
    VecX F = VecX::Zero(db_->ndof());
    const auto &comp = waves_->components();
    for(size_t c=0; c<comp.size(); ++c)
    {
        const double cb = std::cos(comp[c].beta), sb = std::sin(comp[c].beta);
        for(int i=0; i<N; ++i)
        {
            const double ph = we_[c]*t - kc_[c]*(cb*xi(6*i) + sb*xi(6*i+1));
            F.segment<6>(6*i) += (Xc_[c].segment<6>(6*i)*std::exp(std::complex<double>(0.0, ph))).real();
        }
        if(F.size() > 6*N)          // generalized modes: at rest
            F.tail(F.size() - 6*N) += (Xc_[c].tail(F.size() - 6*N)*std::exp(std::complex<double>(0.0, we_[c]*t))).real();
    }
    return F*waves_->ramp(t);
}

VecX hydro_load::drift_force(double t) const
{
    const int nd = db_->ndof();
    VecX F = VecX::Zero(nd);
    if(fe_)
    {
        if(!fe_->has_drift())
            return F;
        if(t != drift_t_)
        {
            drift_f_ = fe_->drift(*kin_, this, t);
            drift_t_ = t;
        }
        return drift_f_;
    }
    if((!set_.drift && !set_.sum_frequency) || !waves_)
        return F;
    if(t == drift_t_)
        return drift_f_;
    const auto &comp = waves_->components();
    if(set_.drift >= 3)
    {
        const int nc = (int)comp.size();
        Eigen::VectorXcd u(nc);
        for(int k=0; k<nc; ++k)
            u(k) = comp[k].a*std::exp(std::complex<double>(0.0, we_[k]*t + comp[k].phase));
        const Eigen::VectorXcd uc = u.conjugate();
        for(size_t q=0; q<qdof_.size(); ++q)
            F(qdof_[q]) = (u.transpose()*(Qm_[q]*uc))(0).real();
    }
    else if(set_.drift == 1)
        for(size_t c=0; c<comp.size(); ++c)
            F += comp[c].a*comp[c].a*Dc_[c];
    else if(set_.drift == 2)
    {
        VecX Sp = VecX::Zero(nd), Sm = VecX::Zero(nd);
        for(size_t c=0; c<comp.size(); ++c)
        {
            const double cs = comp[c].a*std::cos(we_[c]*t + comp[c].phase);
            for(int i=0; i<nd; ++i)
            {
                const double d = Dc_[c](i);
                if(d > 0.0) Sp(i) += cs*std::sqrt(d);
                else if(d < 0.0) Sm(i) += cs*std::sqrt(-d);
            }
        }
        F = 2.0*(Sp.cwiseProduct(Sp) - Sm.cwiseProduct(Sm));
    }
    const double r = waves_->ramp(t);
    drift_t_ = t;
    drift_f_ = r*r*F + sum_frequency_force(t);
    return drift_f_;
}

// int K(t - tau) v(tau) dtau over the memory: committed history (trapezoid on its times) plus the
// current time t with the trial velocity v1
VecX hydro_load::memory_force(const VecX &v1, double t) const
{
    const int nd = db_->ndof();
    if(!set_.radiation || !started_)
        return VecX::Zero(nd);
    if(set_.state_space)
    {
        VecX F = VecX::Zero(nd);
        const double h = t - t_last_;
        for(size_t p=0; p<ss_.pairs.size(); ++p)
        {
            const auto &q = ss_.pairs[p];
            Eigen::VectorXcd x = xs_[p];
            if(h > 0.0)
                radiation_ss::advance(q, x, v_last_(q.j), v1(q.j), h);
            F(q.i) += radiation_ss::output(q, x);
        }
        return F;
    }
    const size_t n = th_.size();
    if(t != cache_t_ || n != cache_n_)
    {
        // weights of the history points for the trapezoid over [.., t_n, t]
        // (no temporaries: with many bodies this sum is most of a step's work)
        VecX Fh = VecX::Zero(nd);
        const double T = K_.tmax();
        for(size_t j=n; j-- > 0;)
        {
            const double age = t - th_[j];
            if(age > T)
                break;
            const double left = j > 0 ? th_[j] - th_[j-1] : 0.0;
            const double right = (j+1 < n ? th_[j+1] : t) - th_[j];
            // K(age) by linear interpolation of the samples
            const double x = age/K_.dt();
            int k = (int)x;
            if(k >= K_.nsample()-1) {k = K_.nsample()-2;}
            const double f = x - k, wt = 0.5*(left + right);
            Fh.noalias() += (wt*(1.0 - f))*(K_.sample(k)*vh_[j]);
            if(f > 1.0e-12)
                Fh.noalias() += (wt*f)*(K_.sample(k+1)*vh_[j]);
        }
        cache_hist_ = Fh;
        cache_t_ = t;
        cache_n_ = n;
    }
    return cache_hist_ + 0.5*(t - th_.back())*(K_.sample(0)*v1);
}

VecX hydro_load::radiation_force(const model &m, double t) const
{
    const int nd = db_->ndof();
    if(!set_.radiation)
        return VecX::Zero(nd);
    VecX F = -Ainf_*acceleration(m) - memory_force(velocity(m), t);
    if(db_->has_speed()) F -= db_->Binf*velocity(m) + Cspeed_*displacement(m);
    return F;
}

VecX hydro_load::drag_force(const model &m) const
{
    const int nd = db_->ndof();
    VecX F = VecX::Zero(nd);
    if(set_.linear_damping.size() || set_.quadratic_drag.size())
    {
        const VecX v = velocity(m);
        if(set_.linear_damping.size())
            F -= set_.linear_damping*v;
        if(set_.quadratic_drag.size())
            F -= set_.quadratic_drag*(v.cwiseAbs().cwiseProduct(v));
    }
    return F;
}

void hydro_load::eval(const model &m, double t, VecX &f) const
{
    VecX F = hydrostatic_force(m) + excitation_force(m, t) + drift_force(t) + radiation_force(m, t) + drag_force(m);
    if(set_.drift_damping) F += drift_damping_force(m, t);
    for(int i=0; i<db_->nbody(); ++i)
    {
        const rigid_body &b = m.body(map_[i]);
        m.add_force(f, map_[i], b.point(s_[i]), F.segment<3>(6*i));
        m.add_moment(f, map_[i], F.segment<3>(6*i+3));
    }
    for(int q=0; q<db_->nmode(); ++q)
        f(m.coord_dof(c0_ + q)) += F(6*db_->nbody() + q);
}

void hydro_load::initialize(const model &m, double t0)
{
    th_.clear();
    vh_.clear();
    const VecX v = velocity(m);
    if(!set_.state_space)
    {
        th_.push_back(t0);
        vh_.push_back(v);
    }
    started_ = true;
    v_last_ = v;
    t_last_ = t0;
    xs_.clear();
    for(const auto &q : ss_.pairs)
        xs_.push_back(Eigen::VectorXcd::Zero(q.lam.size()));
    cache_t_ = -1.0e300;
    drift_t_ = -1.0e300;
    exc_t_ = -1.0e300;
    if(fe_) fe_->reset(t0);
}

void hydro_load::use_fluid_excitation(std::shared_ptr<const wave_kinematics> kin, const fluid_excitation_settings &s)
{
    fluid_excitation_settings fs = s;
    if(db_->has_speed())
    {
        // the ship advances at U along +x through the fluid: the waves sampled at its reference point moving with it arrive
        // at the encounter frequency of the database. One heading in the database: the elevation alone with X at it;
        // several: the channels fitted over the headings (fluid_excitation, any directions in the sector the database
        // covers), or the elevation alone at 'heading' (the waves' direction in the fluid's frame; relative to the
        // ship: heading - course)
        if(s.harmonics != 0 && db_->nheading() == 1)
        {
            fs.heading = db_->beta[0];
            fs.harmonics = 0;
        }
        else if(s.harmonics == 0)
            fs.heading = s.heading - s.course;
        fs.velocity = db_->speed*Vec3(std::cos(s.course), std::sin(s.course), 0.0);
    }
    if(!kin)
        throw std::runtime_error("coral::hydro_load: excitation fluid needs a wave field or the sampled fluid");
    if(db_->nmode() > 0)
        throw std::runtime_error("coral::hydro_load: excitation fluid not with generalized modes");
    if(set_.sum_frequency || set_.drift_damping || (set_.drift && set_.drift != 2))
        throw std::runtime_error("coral::hydro_load: with excitation fluid only the slow drift by Newman's approximation (slow_drift newman); "
                                 "mean, qtf, qtf_mean, sum_frequency and drift_damping need the wave components");
    kin_ = std::move(kin);
    fs.drift = set_.drift == 2;
    fe_ = std::make_unique<fluid_excitation>(*db_, fs);
    drift_t_ = -1.0e300;
    exc_t_ = -1.0e300;
}

void hydro_load::set_fluid_lag(double lag)
{
    if(!fe_)
        throw std::runtime_error("coral::hydro_load: set_fluid_lag without excitation fluid");
    fe_->set_lag(lag);
    exc_t_ = -1.0e300;
}

void hydro_load::kinematics_points(const model&, const void *source, std::vector<Vec3> &pts) const
{
    if(fe_ && kin_.get() == source)
    {
        // moving points (forward speed): where they are at the time of the sample the fluid takes
        const auto *sk = dynamic_cast<const sampled_kinematics*>(kin_.get());
        fe_->points(pts, sk ? sk->collect_time() : 0.0);
    }
}

void hydro_load::commit(const model &m, double t, double)
{
    if(fe_) fe_->commit(t);
    const VecX v = velocity(m);
    if(set_.state_space)
    {
        const double h = t - t_last_;
        for(size_t p=0; p<ss_.pairs.size(); ++p)
            radiation_ss::advance(ss_.pairs[p], xs_[p], v_last_(ss_.pairs[p].j), v(ss_.pairs[p].j), h);
    }
    else
    {
        th_.push_back(t);
        vh_.push_back(v);
        // drop history older than the memory (keep one point beyond it)
        size_t drop = 0;
        while(drop + 1 < th_.size() && t - th_[drop+1] > K_.tmax())
            ++drop;
        if(drop > 1000)
        {
            th_.erase(th_.begin(), th_.begin() + drop);
            vh_.erase(vh_.begin(), vh_.begin() + drop);
        }
    }
    v_last_ = v;
    t_last_ = t;
}

void hydro_load::channel_names(std::vector<std::string> &c) const
{
    const char *const dof[6] = {"x", "y", "z", "rx", "ry", "rz"};
    for(int i=0; i<db_->nbody(); ++i)
    {
        const std::string b = name_ + "_" + (db_->body[i].name.empty() ? std::to_string(i+1) : db_->body[i].name);
        for(const char *part : {"exc", "rad", "hs"})
            for(int d=0; d<6; ++d)
                c.push_back(b + "_" + part + "_" + dof[d]);
        if(set_.drift || set_.drift_damping || set_.sum_frequency)
            for(int d=0; d<6; ++d)
                c.push_back(b + "_drift_" + dof[d]);
        if(fe_)
            c.push_back(b + "_eta");
    }
    for(int q=0; q<db_->nmode(); ++q)
        for(const char *part : {"exc", "rad", "hs"})
            c.push_back(name_ + "_" + db_->mode[q].name + "_" + part);
}

void hydro_load::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const VecX fe = excitation_force(m, t), fr = radiation_force(m, t), fh = hydrostatic_force(m);
    const bool dr = set_.drift || set_.drift_damping || set_.sum_frequency;
    const VecX fd = dr ? VecX(drift_force(t) + drift_damping_force(m, t)) : VecX();
    for(int i=0; i<db_->nbody(); ++i)
    {
        for(const VecX *F : {&fe, &fr, &fh})
            for(int d=0; d<6; ++d)
                v.push_back((*F)(6*i+d));
        if(dr)
            for(int d=0; d<6; ++d)
                v.push_back(fd(6*i+d));
        if(fe_)
            v.push_back(fe_->eta(*kin_, this, i, t));     // at t - lag, the waves of the excitation
    }
    for(int q=0; q<db_->nmode(); ++q)
        for(const VecX *F : {&fe, &fr, &fh})
            v.push_back((*F)(6*db_->nbody() + q));
}

// restart from a checkpoint: the radiation memory (velocity history or the states of the state-space
// model) and the last committed velocity; the caches are filled again
void hydro_load::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.vd(th_);
    o.list(vh_, [&](const VecX &x){o.m(x);});
    o.list(xs_, [&](const Eigen::VectorXcd &x){o.cx(x);});
    o.m(v_last_);
    o.d(t_last_);
    o.b(started_);
    if(fe_) fe_->save_state(v);
}

bool hydro_load::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.vd(th_);
    in.list(vh_, [&](VecX &x){in.m(x);});
    in.list(xs_, [&](Eigen::VectorXcd &x){in.cx(x);});
    in.m(v_last_);
    in.d(t_last_);
    in.b(started_);
    cache_t_ = -1.0e300;
    drift_t_ = -1.0e300;
    exc_t_ = -1.0e300;
    k = in.k;
    if(fe_ && in.ok) return fe_->load_state(v, k);
    return in.ok;
}

}
