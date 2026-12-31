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

#include"coral/solid/coral_breaking_solid.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_rotation.h"
#include"coral/solid/coral_fem_solid.h"
#include"coral/solid/coral_solid_mesh.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<stdexcept>

namespace coral
{

breaking_solid::breaking_solid(model &m, const std::string &name, const std::function<void(fem_solid&)> &read,
                               const std::vector<solid_interface> &si, const breaking_solid_settings &st)
    : name_(name), set_(st)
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
    D_ = VecX::Ones(6*ib_.size());
    for(size_t k=0; k<ib_.size(); ++k) D_.segment<3>(6*k+3).setConstant(0.5*tied_[k].J.trace()/std::max(tied_[k].m, 1.0e-30));
    G_ = -0.5*twin_->reduced_stiffness();               // the mean force over a step to its end
    integrator(st.rho_inf);
    const int n = 6*(int)ib_.size();
    fn_ = an_ = carry_ = Frun_ = mean_ = VecX::Zero(n);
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
    base_->prepare_damping();
    std::vector<pose> p;
    gather(m, p);
    targets(*base_, p);
    if(!base_->holders_place() && set_.msg)
        (*set_.msg) << "breaking_solid " << name_ << ": the equilibrium under its weight was not reached" << std::endl;
    // the forces at the start: a few small steps on the spot (the equilibrium: they do not change it)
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
    Frun_ = fn_ = an_ = mean_ = mean_forces(*trial_, h);
    prun_ = p;
    tb_ = trun_ = t0;
    runs_ = set_.max_runs;
    carry_.setZero();
    Fmax_ = size(mean_);
    started_ = true;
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
        F = mean_forces(*trial_, t - tb_);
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
        return;
    }
    VecX F = fn_, a;
    if(t - tb_ > 1.0e-12*(1.0 + std::fabs(t))) at_end(mean_now(m, t), a, F);
    for(size_t k=0; k<ib_.size(); ++k)
    {
        if(ib_[k] < 0) continue;
        const rigid_body &b = m.body(ib_[k]);
        const tied &q = tied_[k];
        f.segment<3>(6*ib_[k]) += F.segment<3>(6*k) - q.m*b.vd - b.R*(b.wd.cross(q.s) + b.w.cross(b.w.cross(q.s)));
        f.segment<3>(6*ib_[k]+3) += Rr_[k].transpose()*F.segment<3>(6*k+3) - q.s.cross(b.R.transpose()*b.vd) - q.J*b.wd - b.w.cross(q.J*b.w);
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
    const double c1 = cK*(1.0 - am_)/(gam_*(1.0 - af_));
    const auto add = [&](int r, int c, const Mat3 &K)
    {
        for(int i=0; i<3; ++i)
            for(int j=0; j<3; ++j) T.emplace_back(r + i, c + j, K(i, j));
    };
    const int n = (int)ib_.size();
    if(cK != 0.0)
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
            const Mat3 S = skew(tied_[k].s);
            add(c, c, -cM*tied_[k].m*Mat3::Identity());
            add(c, c+3, cM*p[k].R*S);
            add(c+3, c, -cM*S*p[k].R.transpose());
            add(c+3, c+3, -cM*tied_[k].J);
        }
}

void breaking_solid::commit(const model &m, double t, double)
{
    if(!started_) return;
    const double h = t - tb_;
    if(!(h > 0.0)) return;
    const VecX F = mean_now(m, t);
    if(failed_) throw std::runtime_error("breaking_solid " + name_ + ": the solid could not follow the step");
    VecX a1, f1;
    at_end(F, a1, f1);
    fn_ = f1;
    an_ = a1;
    mean_ = Frun_;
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
    neroded_ = base_->n_eroded();
    nfrag_ = base_->n_rigid();
}

void breaking_solid::channel_names(std::vector<std::string> &n) const
{
    for(const std::string &b : ibname_)
        for(const char *c : {"Fx", "Fy", "Fz", "Mx", "My", "Mz"}) n.push_back(name_ + "_" + b + "_" + c);
    for(const char *c : {"damage", "eroded", "fragments", "dissipated", "svm_max", "runs"}) n.push_back(name_ + "_" + c);
    for(const auto &q : base_->monitors())
        for(const char *c : {"ux", "uy", "uz"}) n.push_back(name_ + "_" + q.name + "_" + c);
}

void breaking_solid::channel_values(const model&, double, std::vector<double> &v) const
{
    for(size_t k=0; k<ib_.size(); ++k)
    {
        const Vec3 F = mean_.segment<3>(6*k), M = base_->get_holder((int)k).R*mean_.segment<3>(6*k+3);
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
        for(int i=0; i<3; ++i) v.push_back(base_->pos(q.node)(i) - base_->ref_pos(q.node)(i));
}

void breaking_solid::surface(std::vector<Vec3> &x, std::vector<Vec3> &u, std::vector<std::array<int,4>> &faces, std::vector<double> &von_mises,
                             std::vector<double> &damage) const
{
    const fem_solid &f = *base_;
    std::vector<int> id(f.nnode(), -1);
    for(const auto &q : f.surface())
    {
        std::array<int,4> a;
        for(int k=0; k<4; ++k)
        {
            int &i = id[q.n[k]];
            if(i < 0)
            {
                i = (int)x.size();
                x.push_back(f.pos(q.n[k]));
                u.push_back(f.pos(q.n[k]) - f.ref_pos(q.n[k]));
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
