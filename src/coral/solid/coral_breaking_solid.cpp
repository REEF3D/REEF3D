/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#include"coral/solid/coral_breaking_solid.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_state.h"
#include"coral/solid/coral_fem_solid.h"
#include"coral/solid/coral_solid_mesh.h"
#include"coral/solid/coral_solid_water.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<stdexcept>

namespace coral
{

breaking_solid::breaking_solid(model &m, const std::string &name, const std::function<void(fem_solid&)> &read,
                               const std::vector<solid_interface> &si, const breaking_solid_settings &st)
    : name_(name), set_(st), si_(si)
{
    // the solid as it is before anything breaks
    {
        fem_solid f;
        read(f);
        f.build();
        for(int i=0; i<f.nnode(); ++i)
            if(f.is_fixed(i)) throw std::runtime_error("'fix' is for the solid in REEF3D; here: interface ground <box>");
        twin_ = std::make_unique<solid_part>(m, name, solid_mesh::from(f), si, 0, 0.0, 0.0, st.g);
    }
    base_ = std::make_unique<fem_solid>();
    read(*base_);
    base_->set_gravity(st.g);
    for(size_t k=0; k<si.size(); ++k)
    {
        const rigid_body &b = m.body(si[k].body);
        ib_.push_back(si[k].body);
        ibname_.push_back(si[k].body < 0 ? "ground" : b.name);
        xr_.push_back(b.x);
        Rr_.push_back(b.R);
        base_->add_holder(si[k].lo, si[k].hi, b.x);
        if(si[k].body < 0) frame_ = (int)k;
    }
    base_->build();
    base_->use_threads(std::max(1, base_->threads_requested() > 0 ? base_->threads_requested() : threads()));
    L_ = std::max(base_->extent(), 1.0e-6);
    mass_ = twin_->mass();
    weight_ = mass_*st.g.norm();
    for(size_t k=0; k<si.size(); ++k)
    {
        const fem_solid::holder &h = base_->get_holder((int)k);
        tied t;
        t.m = h.m;
        t.s = Rr_[k].transpose()*h.ms;                  // first moment
        const Mat3 r = Rr_[k].transpose()*h.mrr*Rr_[k];
        t.J = r.trace()*Mat3::Identity() - r;
        tied_.push_back(t);
    }
    tiedw_ = tied_;
    D_ = VecX::Ones(6*ib_.size());
    for(size_t k=0; k<ib_.size(); ++k) D_.segment<3>(6*k+3).setConstant(0.5*tied_[k].J.trace()/std::max(tied_[k].m, 1.0e-30));
    G_ = -0.5*twin_->reduced_stiffness();               // the mean force over a step to its end
    integrator(st.rho_inf);
    const int n = 6*(int)ib_.size();
    fn_ = an_ = carry_ = Frun_ = mean_ = lid_ = VecX::Zero(n);
}

breaking_solid::~breaking_solid() = default;

void breaking_solid::integrator(double rho_inf)
{
    // as timeint
    const double r = std::max(0.0, std::min(1.0, rho_inf));
    am_ = (2.0*r - 1.0)/(r + 1.0);
    af_ = r/(r + 1.0);
    gam_ = 0.5 + af_ - am_;
}

void breaking_solid::gather(const model &m, std::vector<pose> &s) const
{
    s.resize(ib_.size());
    for(size_t i=0; i<ib_.size(); ++i)
    {
        const rigid_body &b = m.body(ib_[i]);
        s[i] = ib_[i] < 0 ? pose{xr_[i], Vec3::Zero(), Vec3::Zero(), Rr_[i]} : pose{b.x, b.v, b.omega_global(), b.R};
    }
}

VecX breaking_solid::difference(const std::vector<pose> &a, const std::vector<pose> &b) const
{
    VecX d(6*a.size());
    for(size_t i=0; i<a.size(); ++i)
    {
        d.segment<3>(6*i) = a[i].x - b[i].x;
        d.segment<3>(6*i+3) = log_so3(a[i].R*b[i].R.transpose());
    }
    return d;
}

VecX breaking_solid::forces_turned(const VecX &a, const Mat3 &R) const
{
    VecX b = a;
    for(int i=0; i<a.size(); i+=6) b.segment<3>(i) = R*a.segment<3>(i);
    return b;
}

VecX breaking_solid::turned(const VecX &a, const Mat3 &R) const
{
    VecX b(a.size());
    for(int i=0; i<a.size(); i+=3) b.segment<3>(i) = R*a.segment<3>(i);
    return b;
}

double breaking_solid::size(const VecX &F) const
{
    double s = 0.0;
    for(int i=0; i<F.size(); i+=6) s += F.segment<3>(i).squaredNorm() + F.segment<3>(i+3).squaredNorm()/(L_*L_);
    return std::sqrt(s);
}

Mat3 breaking_solid::frame(const std::vector<pose> &p) const {return p[frame_].R*Rr_[frame_].transpose();}

void breaking_solid::targets(fem_solid &f, const std::vector<pose> &p) const
{
    for(size_t k=0; k<p.size(); ++k) f.holder_target((int)k, p[k].x, p[k].R*Rr_[k].transpose(), p[k].v, p[k].w);
}

VecX breaking_solid::mean_forces(const fem_solid &f, double h) const
{
    VecX F(6*ib_.size());
    for(size_t k=0; k<ib_.size(); ++k)
    {
        F.segment<3>(6*k) = f.get_holder((int)k).J/h;
        F.segment<3>(6*k+3) = f.get_holder((int)k).H/h;
    }
    return F;
}

void breaking_solid::initialize(const model &m, double t0)
{
    static_ = false;
    twin_->initialize(m, t0);
    if(m.restarting) return;                                // load_state follows
    base_->prepare_damping();
    std::vector<pose> p;
    gather(m, p);
    targets(*base_, p);
    bool ok = base_->holders_place(water_ ? 1.0e-2 : 1.0e-4);
    if(water_)
    {
        // once more with the water on it
        load_water(*base_, t0, 0.0);
        ok = base_->holders_place();
        load_water(*base_, t0, 0.0);
    }
    if(!ok && set_.msg)
        (*set_.msg) << "breaking_solid " << name_ << ": the equilibrium at the start was not reached" << std::endl;
    start_forces(p, t0);
    tstop_ = set_.freeze;
    Fmax_ = size(mean_);
    started_ = true;
    tquiet_ = t0;
}

void breaking_solid::start_forces(const std::vector<pose> &p, double t)
{
    // a few small steps on the spot (the equilibrium: they do not change it)
    trial_ = std::make_unique<fem_solid>(*base_);
    std::vector<pose> q = p;
    const double h = 4.0*base_->critical_dt();
    for(pose &a : q)
    {
        a.x += h*a.v;
        a.R = exp_so3(h*a.w)*a.R;
    }
    targets(*trial_, q);
    trial_->advance(h);
    Frun_ = fn_ = an_ = mean_ = mean_forces(*trial_, h) + lid_;
    prun_ = p;
    tb_ = trun_ = t;
    runs_ = set_.max_runs;
    carry_.setZero();
    hG_ = -1.0;
}

void breaking_solid::static_mode(const model &m, double t, bool on)
{
    static_ = on;
    twin_->static_mode(m, t, on);
}

void breaking_solid::probe(double h) const
{
    // the change of the mean force over a step h for a small motion of every interface: static stiffness for long steps, for short
    // ones the waves that the motion sends into the solid. From here on as fast as the interfaces go now
    std::vector<pose> p(ib_.size());
    for(size_t k=0; k<p.size(); ++k)
    {
        const fem_solid::holder &q = base_->get_holder((int)k);
        p[k] = pose{q.c + h*q.V, q.V, q.W, exp_so3(h*q.W)*q.R*Rr_[k]};
    }
    const Mat3 R = frame(p);
    const auto force = [&](const std::vector<pose> &a)
    {
        *trial_ = *base_;
        targets(*trial_, a);
        trial_->advance(h);
        ++total_runs_;
        return VecX(forces_turned(mean_forces(*trial_, h), R.transpose()));
    };
    const VecX F0 = force(p);
    MatX G = MatX::Zero(G_.rows(), G_.cols());
    for(size_t k=0; k<p.size(); ++k)
    {
        if(ib_[k] < 0) continue;
        for(int j=0; j<6; ++j)
        {
            std::vector<pose> a = p;
            const double e = 1.0e-7*(j < 3 ? base_->hmin() : 1.0);
            const Vec3 u = e*R.col(j%3);
            if(j < 3) a[k].x += u;
            else a[k].R = exp_so3(u)*a[k].R;
            G.col(6*k+j) = (force(a) - F0)/e;
        }
    }
    if(G.allFinite()) G_ = G;
    hG_ = h;
    nG_ = nstep_;
    miss_ = 0.1;
}

void breaking_solid::run(const std::vector<pose> &p, double t) const
{
    if(runs_==0 && std::fabs(t - tb_ - hG_) > 1.0e-6*hG_)
    {
        try {probe(t - tb_);}
        catch(const std::runtime_error&) {hG_ = t - tb_;}       // the run itself shows whether the step is too large
    }
    const bool again = runs_ > 0 && !failed_;
    *trial_ = *base_;
    targets(*trial_, p);
    VecX F;
    try
    {
        trial_->advance(t - tb_);
        F = mean_forces(*trial_, t - tb_) + lid_;
        failed_ = !F.allFinite();
    }
    catch(const std::runtime_error&) {failed_ = true;}
    if(failed_) F = VecX::Constant(6*ib_.size(), std::numeric_limits<double>::quiet_NaN());     // the integrator takes a smaller step
    else if(again)
    {
        // what the straight line missed
        const Mat3 T = frame(p).transpose();
        const VecX d = turned(difference(p, prun_), T);
        const VecX dl = G_*d, e = forces_turned(F - Frun_, T) - dl;
        const double s = size(dl);
        if(s > 1.0e-7*std::max(Fmax_, weight_))
        {
            miss_ = std::max(0.02, size(e)/s);
            const VecX w = D_.cwiseProduct(d);          // rotations as the displacement of the tied nodes
            const double n = w.dot(d);
            if(n > 0.0) G_ += e*w.transpose()/n;
        }
    }
    Frun_ = F;
    prun_ = p;
    trun_ = t;
    ++runs_;
    ++total_runs_;
}

VecX breaking_solid::mean_now(const model &m, double t) const
{
    std::vector<pose> p;
    gather(m, p);
    const double h = t - tb_;
    if(h > 1.0e-12*(1.0 + std::fabs(t)))
    {
        if(std::fabs(t - trun_) > 1.0e-10*(1.0 + std::fabs(t)))
        {
            runs_ = 0;
            failed_ = false;
            if(water_) load_water(*base_, tb_, h);
            run(p, t);
        }
        else if(!failed_ && runs_ < set_.max_runs)
        {
            const VecX dl = G_*turned(difference(p, prun_), frame(p).transpose());
            const double err = miss_*size(dl), F = std::max(Fmax_, weight_);
            // now and then a second run only to see how good the straight line is
            const bool look = runs_==1 && (nstep_ < 5 || nstep_%20==0) && size(dl) > 1.0e-7*F;
            if(!(err <= set_.tol*F) || look) run(p, t);
        }
    }
    const Mat3 R = frame(p);
    return Frun_ + forces_turned(G_*turned(difference(p, prun_), R.transpose()), R) + (h > 0.0 ? VecX(carry_/h) : VecX::Zero(carry_.size()));
}

// the accelerations of the generalized-alpha method take a mean force Fm over the step, (1 - gamma) a0 + gamma a1 = Fm, and the
// force at its end that gives them
void breaking_solid::at_end(const VecX &Fm, VecX &a1, VecX &f1) const
{
    a1 = (Fm - (1.0 - gam_)*an_)/gam_;
    f1 = ((1.0 - am_)*a1 + am_*an_ - af_*fn_)/(1.0 - af_);
}

void breaking_solid::eval(const model &m, double t, VecX &f) const
{
    if(static_ || !started_)
    {
        twin_->eval(m, t, f);
        if(twater_) twater_->eval(m, t, f);
        return;
    }
    if(frozen_)
    {
        frozen_eval(m, t, f);
        return;
    }
    VecX F = fn_, a;
    if(t - tb_ > 1.0e-12*(1.0 + std::fabs(t))) at_end(mean_now(m, t), a, F);
    for(size_t k=0; k<ib_.size(); ++k)
    {
        if(ib_[k] < 0) continue;
        f.segment<3>(6*ib_[k]) += F.segment<3>(6*k);
        f.segment<3>(6*ib_[k]+3) += Rr_[k].transpose()*F.segment<3>(6*k+3);
    }
    inertia(m, tiedw_, f);
}

void breaking_solid::inertia(const model &m, const std::vector<tied> &w, VecX &f) const
{
    for(size_t k=0; k<ib_.size(); ++k)
    {
        if(ib_[k] < 0 || !(w[k].m > 0.0)) continue;
        const rigid_body &b = m.body(ib_[k]);
        const tied &q = w[k];
        f.segment<3>(6*ib_[k]) -= q.m*b.vd + b.R*(b.wd.cross(q.s) + b.w.cross(b.w.cross(q.s)));
        f.segment<3>(6*ib_[k]+3) -= q.s.cross(b.R.transpose()*b.vd) + q.J*b.wd + b.w.cross(q.J*b.w);
    }
}

void breaking_solid::tangent(const model &m, double t, double cK, double cC, double cM, std::vector<triplet> &T) const
{
    if(static_ || !started_)
    {
        twin_->tangent(m, t, cK, cC, cM, T);
        return;
    }
    std::vector<pose> p;
    gather(m, p);
    const Mat3 R = frame(p);
    if(frozen_) frozen_->tangent(m, t, cK, cC, cM, T);
    const double c1 = cK*(1.0 - am_)/(gam_*(1.0 - af_));
    const auto add = [&](int r, int c, const Mat3 &K)
    {
        for(int i=0; i<3; ++i)
            for(int j=0; j<3; ++j) T.emplace_back(r + i, c + j, K(i, j));
    };
    const int n = (int)ib_.size();
    if(cK != 0.0 && !frozen_)
        for(int i=0; i<2*n; ++i)
            for(int j=0; j<2*n; ++j)
            {
                if(ib_[i/2] < 0 || ib_[j/2] < 0) continue;
                Mat3 K = c1*G_.block<3,3>(3*i, 3*j)*R.transpose();
                K = (i%2 ? Mat3(Rr_[i/2].transpose()) : R)*K;
                if(j%2) K = K*p[j/2].R;
                add(6*ib_[i/2] + 3*(i%2), 6*ib_[j/2] + 3*(j%2), K);
            }
    if(cM != 0.0)
        for(int k=0; k<n; ++k)
        {
            if(ib_[k] < 0) continue;
            const int c = 6*ib_[k];
            const Mat3 S = skew(tiedw_[k].s);
            add(c, c, -cM*tiedw_[k].m*Mat3::Identity());
            add(c, c+3, cM*p[k].R*S);
            add(c+3, c, -cM*S*p[k].R.transpose());
            add(c+3, c+3, -cM*tiedw_[k].J);
        }
}

void breaking_solid::commit(const model &m, double t, double)
{
    if(!started_) return;
    const double h = t - tb_;
    if(!(h > 0.0)) return;
    if(frozen_)
    {
        std::vector<pose> p;
        gather(m, p);
        frozen_positions(m, xf_);
        mean_ = frozen_forces(m, t);
        for(size_t k=0; k<ib_.size(); ++k) mean_.segment<3>(6*k+3) = Rr_[k]*mean_.segment<3>(6*k+3);      // as in mean_forces
        if(water_)
        {
            water_->flood(water_poses(p), h);
            water_mass(p);
        }
        tb_ = t;
        ++nstep_;
        step_runs_ = 0;
        if(nthaw_ < set_.thaw.size() && t >= set_.thaw[nthaw_][0] - 1.0e-9*(1.0 + std::fabs(t))) thaw(m, t);
        return;
    }
    const VecX F = mean_now(m, t);
    if(failed_) throw std::runtime_error("breaking_solid " + name_ + ": the solid could not follow the step");
    VecX a1, f1;
    at_end(F, a1, f1);
    fn_ = f1;
    an_ = a1;
    mean_ = Frun_;
    if(set_.freeze < std::numeric_limits<double>::infinity() || set_.freeze_quiet < std::numeric_limits<double>::infinity())
    {
        record q;
        q.t = t;
        q.F = mean_;
        for(int i : ib_)
        {
            const rigid_body &b = m.body(i);
            q.b.push_back({b.x, b.v, b.w, b.vd, b.wd, b.R});
        }
        last_.push_back(q);
        if(last_.size() > 100) last_.pop_front();
    }
    carry_ += h*(mean_ - F);
    Fmax_ = std::max(Fmax_, size(mean_));
    std::swap(base_, trial_);
    tb_ = t;
    step_runs_ = runs_;
    ++nstep_;
    // the solid has changed and Newton's method no longer finds the forces in the runs it has: from anew
    if(runs_ >= set_.max_runs && nstep_ - nG_ > 50) hG_ = -1.0;
    runs_ = 0;
    trun_ = -std::numeric_limits<double>::infinity();

    if(set_.msg)
    {
        if(neroded_==0 && base_->n_eroded() > 0)
            (*set_.msg) << "breaking_solid " << name_ << ": the first element fails, t = " << t << " s" << std::endl;
        if(base_->n_rigid() != nfrag_)
            (*set_.msg) << "breaking_solid " << name_ << ": " << base_->n_rigid() << (base_->n_rigid()==1 ? " part has" : " parts have")
                        << " broken off, " << 100.0*base_->fragment_mass_fraction() << " % of the mass, t = " << t << " s" << std::endl;
    }
    if(base_->n_eroded()!=neroded_ || base_->n_rigid()!=nfrag_ || base_->dissipated_energy() > 1.001*Dquiet_)
    {
        tquiet_ = t;
        Dquiet_ = base_->dissipated_energy();
    }
    neroded_ = base_->n_eroded();
    nfrag_ = base_->n_rigid();

    if(water_)
    {
        std::vector<pose> p;
        gather(m, p);
        const bool was = water_->wet_inside();
        water_->flood(water_poses(p), h);
        water_mass(p);
        if(!was && water_->wet_inside() && set_.msg)
            (*set_.msg) << "breaking_solid " << name_ << ": water comes in, t = " << t << " s" << std::endl;
        if(base_->surface_version()!=wversion_ || (base_->n_rigid() > 0 && nstep_%20==0))
        {
            water_->update(*base_, water_poses(p));
            wversion_ = base_->surface_version();
        }
    }
    if(t >= tstop_ - 1.0e-9*(1.0 + std::fabs(t)) || (nthaw_==0 && neroded_ > 0 && t - tquiet_ >= set_.freeze_quiet)) freeze(m, t);
}

// ---- water ------------------------------------------------------------------------------------------------------------------------

void breaking_solid::set_water(std::shared_ptr<const wave_kinematics> w, const breaking_water_settings &st)
{
    if(water_) throw std::runtime_error("two solid_water for one solid");
    water_ = std::make_unique<breaking_water>(st, w, this, *base_);
    wversion_ = base_->surface_version();
    solid_water_settings s;
    s.rho = st.rho;
    s.g = st.g;
    s.depth = st.depth;
    s.wheeler = st.wheeler;
    s.flooded = st.flooded;
    s.dry = st.dry;
    s.strips = 0;
    // a sampled source has no points for the twin: still water in the static equilibrium
    twater_ = std::make_unique<solid_water>(name_, *twin_, st.sampled ? nullptr : w, s);
}

void breaking_solid::kinematics_points(const model&, const void *source, std::vector<Vec3> &p) const
{
    if(!water_ || !water_->waves() || water_->waves()!=source) return;
    if(!xf_.empty()) p.insert(p.end(), xf_.begin(), xf_.end());
    else for(int i=0; i<base_->nnode(); ++i) p.push_back(base_->pos(i));
}

std::vector<breaking_water::pose> breaking_solid::water_poses(const std::vector<pose> &p) const
{
    std::vector<breaking_water::pose> q(p.size());
    for(size_t k=0; k<p.size(); ++k) q[k] = {p[k].x, p[k].R*Rr_[k].transpose()};
    return q;
}

void breaking_solid::load_water(fem_solid &f, double t, double h) const
{
    // the middle of the step
    const int n = f.nnode();
    std::vector<Vec3> x(n), F;
    for(int i=0; i<n; ++i) x[i] = f.pos(i) + 0.5*h*f.vel(i);
    std::vector<breaking_water::pose> p(ib_.size());
    for(size_t k=0; k<p.size(); ++k)
    {
        const fem_solid::holder &q = f.get_holder((int)k);
        p[k] = {q.c + 0.5*h*q.V, exp_so3(0.5*h*q.W)*q.R};
    }
    std::vector<breaking_water::wrench> H;
    water_->sample(x, t + 0.5*h);
    water_->pressure(x, p, F, H);
    if(h > 0.0) water_->free_parts(f, x, p, h, F);
    f.clear_loads();
    for(int i=0; i<n; ++i) if(!F[i].isZero(0.0)) f.add_load(i, F[i]);
    for(size_t k=0; k<p.size(); ++k)
    {
        lid_.segment<3>(6*k) = H[k].F;
        lid_.segment<3>(6*k+3) = p[k].R.transpose()*H[k].M;
    }
}

void breaking_solid::water_mass(const std::vector<pose> &p)
{
    std::vector<breaking_water::lump> L;
    const bool wet = water_->wet_inside();
    if(wet) water_->inside_mass(water_poses(p), L);
    for(size_t k=0; k<ib_.size(); ++k)
    {
        tiedw_[k] = frozen_ ? tied() : tied_[k];
        if(!wet) continue;
        tiedw_[k].m += L[k].m;
        tiedw_[k].s += Rr_[k].transpose()*L[k].s;
        tiedw_[k].J += Rr_[k].transpose()*L[k].J*Rr_[k];
    }
}

// ---- after the damage -------------------------------------------------------------------------------------------------------------

std::unique_ptr<solid_part> breaking_solid::elastic_part(const fem_solid &f)
{
    // failed elements and parts that have broken off without stiffness
    solid_mesh s = solid_mesh::from(f);
    const std::vector<solid_mesh::material> mt = s.materials;
    s.materials.clear();
    const int nl = 50;
    std::vector<int> num(mt.size()*(nl + 1), -1);
    for(int e=0; e<f.nelem(); ++e)
    {
        const auto &el = f.elem(e);
        const auto &fm = f.mat(el.mat);
        double r = 0.0;
        if(el.alive && f.holders_of_node(el.n[0]))
        {
            double d = 0.0;
            for(int g=0; g<f.ngauss(e); ++g) d += f.gp(e, g).d/f.ngauss(e);
            r = std::max({1.0 - d, 0.02, std::max({el.rs[0], el.rs[1], el.rs[2]})*fm.sE/fm.E});
        }
        const int l = r > 0.0 ? std::max(1, std::min(nl, (int)std::lround(r*nl))) : 0;
        int &k = num[el.mat*(nl + 1) + l];
        if(k < 0)
        {
            k = (int)s.materials.size();
            s.materials.push_back(mt[el.mat]);
            s.materials.back().E *= l > 0 ? (double)l/nl : 1.0e-9;
        }
        s.elements[e].mat = k;
    }
    for(int i=0; i<f.nnode(); ++i)
        if(f.holders_of_node(i)==0) s.mass[i] = 0.0;
    s.faces.clear();
    fnode_.clear();
    std::vector<char> seen(f.nnode(), 0);
    for(const auto &q : f.surface())
    {
        if(f.holders_of_node(q.n[0])==0) continue;
        s.faces.push_back({q.n[0], q.n[1], q.n[2], q.n[3]});
        for(int i : q.n) if(!seen[i]) {seen[i] = 1; fnode_.push_back(i);}       // the order of solid_part
    }
    // the bodies in the reference configuration
    model r;
    int nb = 0;
    for(int i : ib_) nb = std::max(nb, i + 1);
    r.bodies.resize(nb);
    for(size_t k=0; k<ib_.size(); ++k)
        if(ib_[k] >= 0)
        {
            rigid_body &b = r.bodies[ib_[k]];
            b.name = ibname_[k];
            b.x = xr_[k];
            b.R = Rr_[k];
        }
    auto part = std::make_unique<solid_part>(r, name_, s, si_, 0, 0.0, 0.0, set_.g);
    part->initialize(r, 0.0);
    return part;
}

void breaking_solid::freeze(const model &m, double t)
{
    std::vector<pose> p;
    gather(m, p);
    // without what has broken off. The forces: those of the finite elements in the last steps, without their vibrations (below)
    fem_solid f(*base_);
    f.remove_loose();
    if(water_)
    {
        water_->frozen();
        water_->update(f, water_poses(p));
    }
    std::unique_ptr<solid_part> part = elastic_part(f);
    // the bodies here and at rest
    model r;
    int nb = 0;
    for(int i : ib_) nb = std::max(nb, i + 1);
    for(int i=0; i<nb; ++i) r.add_body(m.body(i));
    for(rigid_body &b : r.bodies) b.v = b.w = b.vd = b.wd = Vec3::Zero();
    std::vector<Vec3> x;
    part->surface_motion(r, x);
    const Mat3 R = frame(p);
    fperm_.resize(fnode_.size());
    for(size_t k=0; k<fnode_.size(); ++k) fperm_[k] = R.transpose()*(f.pos(fnode_[k]) - x[k]);

    frozen_ = std::move(part);
    xf_.resize(f.nnode());
    for(int i=0; i<f.nnode(); ++i) xf_[i] = f.pos(i);
    foff_ = VecX::Zero(6*ib_.size());
    tw_ = std::numeric_limits<double>::quiet_NaN();
    *base_ = f;
    if(water_) water_->update(f, water_poses(p));
    // what the elastic part lacks to the finite elements, mean over their last steps with the weights of a window that ends softly
    tiedw_.assign(ib_.size(), tied());
    VecX D = VecX::Zero(6*ib_.size());
    double ws = 0.0;
    for(size_t a=0; a<last_.size(); ++a)
    {
        const record &q = last_[a];
        for(size_t k=0; k<ib_.size(); ++k)
            if(ib_[k] >= 0)
            {
                rigid_body &b = r.bodies[ib_[k]];
                const rates &c = q.b[k];
                b.x = c.x; b.R = c.R; b.v = c.v; b.w = c.w; b.vd = c.vd; b.wd = c.wd;
            }
        VecX g = frozen_forces(r, q.t), fi = VecX::Zero(6*std::max(nb, 1));
        inertia(r, tied_, fi);                                  // of the tied nodes: in the elastic part, not in F
        for(size_t k=0; k<ib_.size(); ++k)
            if(ib_[k] >= 0) g.segment<6>(6*k) -= fi.segment<6>(6*ib_[k]);
        const Mat3 Ra = r.body(ib_[frame_]).R*Rr_[frame_].transpose();
        const double w = std::pow(std::sin(M_PI*(a + 1.0)/(last_.size() + 1.0)), 2);
        for(size_t k=0; k<ib_.size(); ++k)
        {
            D.segment<3>(6*k) += w*Ra.transpose()*(q.F.segment<3>(6*k) - g.segment<3>(6*k));
            D.segment<3>(6*k+3) += w*(Rr_[k].transpose()*q.F.segment<3>(6*k+3) - g.segment<3>(6*k+3));
        }
        ws += w;
    }
    foff_ = D/ws;
    // these forces are in balance on every part that hangs together, what is left of them there (vibrations, the contact with another
    // part) would push the floater for ever: shared out
    std::vector<unsigned> grp;
    for(size_t k=0; k<ib_.size(); ++k) grp.push_back(1u<<k);
    for(int i=0; i<f.nnode(); ++i)
    {
        const unsigned a = (unsigned)f.holders_of_node(i);
        unsigned c = a;
        for(const unsigned q : grp) if(q & a) c |= q;
        if(a) for(unsigned &q : grp) if(q & a) q = c;
    }
    for(size_t k=0; k<grp.size(); ++k)
    {
        if(grp[k] & ((1u<<k) - 1u)) continue;                   // the first one of a group
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();
        int n = 0;
        for(size_t j=0; j<grp.size(); ++j)
            if(grp[k] & (1u<<j)) {F += R*foff_.segment<3>(6*j); ++n;}
        F /= n;
        for(size_t j=0; j<grp.size(); ++j)
            if(grp[k] & (1u<<j))
            {
                foff_.segment<3>(6*j) -= R.transpose()*F;
                M += p[j].R*foff_.segment<3>(6*j+3) + (p[j].x - p[k].x).cross(R*foff_.segment<3>(6*j));
            }
        for(size_t j=0; j<grp.size(); ++j)
            if(grp[k] & (1u<<j)) foff_.segment<3>(6*j+3) -= p[j].R.transpose()*M/n;
    }
    if(water_) water_mass(p);
    if(set_.msg)
        (*set_.msg) << "breaking_solid " << name_ << ": the finite elements stop, t = " << t << " s" << std::endl;
    last_.clear();
}

void breaking_solid::thaw(const model &m, double t)
{
    std::vector<pose> p;
    gather(m, p);
    // from where it was when it stopped, with its cracks and its deformation, to where its interfaces are
    fem_solid &f = *base_;
    std::vector<pose> q = p;
    targets(f, q);
    f.holders_move();
    std::vector<Vec3> v(f.nnode());
    for(int i=0; i<f.nnode(); ++i) v[i] = f.vel(i);
    if(water_)
    {
        water_->thawed();
        water_->update(f, water_poses(p));
        wversion_ = f.surface_version();
        load_water(f, t, 0.0);
    }
    const bool ok = f.settle(20000, 1.0e-4, nullptr, true, false);
    for(int i=0; i<f.nnode(); ++i) f.set_vel(i, v[i]);
    if(water_ && f.surface_version()!=wversion_)
    {
        water_->update(f, water_poses(p));
        wversion_ = f.surface_version();
    }
    frozen_.reset();
    xf_.clear();
    start_forces(p, t);
    if(water_) water_mass(p);
    else tiedw_ = tied_;
    neroded_ = f.n_eroded();
    nfrag_ = f.n_rigid();
    tstop_ = set_.thaw[nthaw_++][1];
    if(set_.msg)
        (*set_.msg) << "breaking_solid " << name_ << ": the finite elements go on, t = " << t << " s" << (ok ? "" : " (not quite at rest)") << std::endl;
}

void breaking_solid::frozen_positions(const model &m, std::vector<Vec3> &x) const
{
    std::vector<pose> p;
    gather(m, p);
    const Mat3 R = frame(p);
    std::vector<Vec3> y;
    frozen_->surface_motion(m, y);
    for(size_t k=0; k<y.size(); ++k) x[fnode_[k]] = y[k] + R*fperm_[k];
}

VecX breaking_solid::frozen_forces(const model &m, double t) const
{
    std::vector<pose> p;
    gather(m, p);
    const Mat3 R = frame(p);
    VecX f = frozen_->interface_forces(m);
    for(size_t k=0; k<ib_.size(); ++k)
    {
        f.segment<3>(6*k) += R*foff_.segment<3>(6*k);
        f.segment<3>(6*k+3) += foff_.segment<3>(6*k+3);
    }
    if(!water_) return f;
    std::vector<Vec3> x = xf_, F;
    frozen_positions(m, x);
    if(!(std::fabs(t - tw_) < 1.0e-9*(1.0 + std::fabs(t))))
    {
        water_->sample(x, t);
        tw_ = t;
    }
    std::vector<breaking_water::wrench> H;
    water_->pressure(x, water_poses(p), F, H);
    std::vector<Vec3> Fn(fnode_.size());
    for(size_t k=0; k<fnode_.size(); ++k) Fn[k] = F[fnode_[k]];
    f += frozen_->interface_forces(m, Fn);
    for(size_t k=0; k<ib_.size(); ++k)
    {
        f.segment<3>(6*k) += H[k].F;
        f.segment<3>(6*k+3) += p[k].R.transpose()*H[k].M;
    }
    return f;
}

void breaking_solid::frozen_eval(const model &m, double t, VecX &f) const
{
    const VecX F = frozen_forces(m, t);
    for(size_t k=0; k<ib_.size(); ++k)
        if(ib_[k] >= 0) f.segment<6>(6*ib_[k]) += F.segment<6>(6*k);
    inertia(m, tiedw_, f);
}

// everything from step to step; what follows from it (elastic part, surface) is made again
template<class S> void breaking_solid::state(S &s)
{
    const auto poses = [&](std::vector<pose> &p) {s.list(p, [&](auto &q){s.m(q.x); s.m(q.v); s.m(q.w); s.m(q.R);});};
    const auto lumps = [&](std::vector<tied> &p) {s.list(p, [&](auto &q){s.d(q.m); s.m(q.s); s.m(q.J);});};
    const auto points = [&](std::vector<Vec3> &p) {s.list(p, [&](auto &q){s.m(q);});};
    s.b(started_);
    for(double *q : {&tb_, &trun_, &hG_, &miss_, &Fmax_, &tquiet_, &Dquiet_, &tstop_}) s.d(*q);
    for(VecX *q : {&fn_, &an_, &carry_, &mean_, &Frun_, &lid_, &foff_}) s.m(*q);
    s.m(G_);
    for(int *q : {&runs_, &step_runs_, &neroded_, &nfrag_, &wversion_}) s.i(*q);
    for(long *q : {&nG_, &total_runs_, &nstep_}) s.i(*q);
    s.i(nthaw_);
    s.b(failed_);
    poses(prun_);
    lumps(tiedw_);
    s.list(last_, [&](auto &q)
    {
        s.d(q.t);
        s.m(q.F);
        s.list(q.b, [&](auto &b){s.m(b.x); s.m(b.v); s.m(b.w); s.m(b.vd); s.m(b.wd); s.m(b.R);});
    });
    points(fperm_);
    points(xf_);
}

void breaking_solid::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.b(frozen_ != nullptr);
    o.b(water_ != nullptr);
    const_cast<breaking_solid*>(this)->state(o);
    base_->save_state(v);
    if(water_) water_->save_state(v);
}

bool breaking_solid::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    bool fr = false, wet = false;
    in.b(fr);
    in.b(wet);
    if(!in.ok || wet != (water_ != nullptr)) return false;
    // times that the input may have changed since
    const double stop = set_.freeze;
    const bool same = fr && frozen_ && nstep_ > 0;
    const size_t phase = nthaw_;
    state(in);
    k = in.k;
    if(!in.ok || tied_.size()!=tiedw_.size() || fn_.size()!=6*(long)ib_.size() || !base_->load_state(v, k)) return false;
    const bool kept = nthaw_==phase;
    if(!fr) tstop_ = nthaw_==0 ? stop : nthaw_ <= set_.thaw.size() ? set_.thaw[nthaw_-1][1] : tstop_;
    else for(nthaw_=0; nthaw_ < set_.thaw.size() && set_.thaw[nthaw_][0] < tb_ - 1.0e-9*(1.0 + std::fabs(tb_)); ) ++nthaw_;
    trial_ = std::make_unique<fem_solid>(*base_);
    // back within one run (a step that failed): the elastic part is still that one
    if(!same || !kept) frozen_.reset();
    if(fr && !frozen_)
    {
        frozen_ = elastic_part(*base_);
        if(fperm_.size()!=fnode_.size()) return false;
    }
    tw_ = std::numeric_limits<double>::quiet_NaN();
    return !water_ || water_->load_state(v, k, *base_);
}

void breaking_solid::channel_names(std::vector<std::string> &n) const
{
    for(const std::string &b : ibname_)
        for(const char *c : {"Fx", "Fy", "Fz", "Mx", "My", "Mz"}) n.push_back(name_ + "_" + b + "_" + c);
    for(const char *c : {"damage", "eroded", "fragments", "dissipated", "svm_max", "runs"}) n.push_back(name_ + "_" + c);
    for(const auto &q : base_->monitors())
        for(const char *c : {"ux", "uy", "uz"}) n.push_back(name_ + "_" + q.name + "_" + c);
    if(water_)
    {
        for(const char *c : {"water_Fx", "water_Fy", "water_Fz", "flooded"}) n.push_back(name_ + "_" + c);
        for(size_t c=0; c<water_->compartments().size() && c<8; ++c)
            for(const char *q : {"_hole", "_water", "_level"}) n.push_back(name_ + "_c" + std::to_string(c + 1) + q);
    }
}

void breaking_solid::channel_values(const model &m, double, std::vector<double> &v) const
{
    for(size_t k=0; k<ib_.size(); ++k)
    {
        const Vec3 F = mean_.segment<3>(6*k), M = m.body(ib_[k]).R*Rr_[k].transpose()*mean_.segment<3>(6*k+3);
        for(int i=0; i<3; ++i) v.push_back(F(i));
        for(int i=0; i<3; ++i) v.push_back(M(i));
    }
    v.push_back(base_->max_damage());
    v.push_back(base_->eroded_mass_fraction());
    v.push_back(base_->fragment_mass_fraction());
    v.push_back(base_->dissipated_energy());
    v.push_back(base_->max_vonmises());
    v.push_back(step_runs_);
    for(const auto &q : base_->monitors())
        for(int i=0; i<3; ++i) v.push_back((frozen_ ? xf_[q.node] : base_->pos(q.node))(i) - base_->ref_pos(q.node)(i));
    if(water_)
    {
        for(int i=0; i<3; ++i) v.push_back(water_->sea_force()(i));
        double V = 0.0;
        for(const auto &c : water_->compartments()) V += c.water;
        v.push_back(V);
        for(size_t c=0; c<water_->compartments().size() && c<8; ++c)
        {
            const auto &q = water_->compartments()[c];
            v.push_back(water_->hole_area((int)c));
            v.push_back(q.water);
            v.push_back(q.water > 0.0 ? q.level : 0.0);
        }
    }
}

void breaking_solid::surface(std::vector<Vec3> &x, std::vector<Vec3> &u, std::vector<std::array<int,4>> &faces, std::vector<double> &von_mises,
                             std::vector<double> &damage) const
{
    const fem_solid &f = *base_;
    std::vector<int> id(f.nnode(), -1);
    for(const auto &q : f.surface())
    {
        if(frozen_ && f.holders_of_node(q.n[0])==0) continue;       // left behind
        std::array<int,4> a;
        for(int k=0; k<4; ++k)
        {
            int &i = id[q.n[k]];
            if(i < 0)
            {
                i = (int)x.size();
                x.push_back(frozen_ ? xf_[q.n[k]] : f.pos(q.n[k]));
                u.push_back(x.back() - f.ref_pos(q.n[k]));
            }
            a[k] = i;
        }
        faces.push_back(a);
        von_mises.push_back(f.elem(q.elem).svm);
        double d = 0.0;
        const int ng = f.ngauss(q.elem);
        for(int g=0; g<ng; ++g) d += f.gp(q.elem, g).d;
        damage.push_back(d/ng);
    }
}

}
