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
// REEF3D::CORAL: nets and lines on supports moved from outside, see coral_hung.h.

#include"coral/aqua/coral_hung.h"
#include"coral/core/coral_static.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

hung_system::hung_system(double rho, double g, const std::string &name) : name_(name), kin_(std::make_shared<sampled_kinematics>()), ti_([](){timeint_settings s; s.rho_inf = 0.4; return s;}())
{
    m_.gravity = Vec3(0.0, 0.0, -g);
    auto n = std::make_unique<net_system>(kin_, rho, g, name);
    net_ = n.get();
    m_.add_load(std::move(n));
}

void hung_system::support(int node)
{
    net_->fix_node(m_, node, -1);
    sup_.push_back(node);
    xs_.push_back(net_->node_start(node));
}

void hung_system::start(double t0, bool static_shape)
{
    net_->finish(m_);
    xs1_ = xs_;
    F_.assign(sup_.size(), Vec3::Zero());
    t_ = t0;
    rested_ = !static_shape || static_solve(m_, t0).converged;
    ti_.initialize(m_, t0);
    forces(t0);
}

void hung_system::forces(double t)
{
    for(size_t k=0; k<sup_.size(); ++k)
        F_[k] = net_->node_force(m_, t, sup_[k]);
}

void hung_system::keep()
{
    kept_.clear();
    m_.save_state(kept_);
    ti_.save_state(kept_);
}

void hung_system::move(const std::vector<Vec3> &x)
{
    if(x.size() != sup_.size()) throw std::runtime_error(name_ + ": positions of " + std::to_string(sup_.size()) + " supports expected");
    xs1_ = x;
}

bool hung_system::to(double t0, double h, const std::vector<Vec3> &a, const std::vector<Vec3> &b)
{
    for(size_t k=0; k<sup_.size(); ++k)
        net_->move_support(sup_[k], b[k], (b[k] - a[k])/h);
    return ti_.step(m_, t0, h);
}

void hung_system::advance(double h)
{
    if(!(h > 0.0)) return;
    auto back = [&]()
    {
        size_t k = 0;
        if(!m_.load_state(kept_, k) || !ti_.load_state(m_, kept_, k)) throw std::runtime_error(name_ + ": the kept state does not fit");
    };
    if(stepped_) back(); else keep();
    stepped_ = true;
    for(int n=1; ; n*=4)
    {
        bool ok = true;
        std::vector<Vec3> a = xs_, b(xs_.size());
        for(int i=0; i<n && ok; ++i)
        {
            for(size_t k=0; k<b.size(); ++k) b[k] = xs_[k] + (xs1_[k] - xs_[k])*double(i + 1)/n;
            ok = to(t_ + h*i/n, h/n, a, b);
            a = b;
        }
        if(ok) break;
        if(n >= 64) throw std::runtime_error(name_ + ": Newton does not converge at t = " + std::to_string(t_) + " s: " + ti_.failure());
        back();
    }
    h_ = h;
    forces(t_ + h);
}

void hung_system::accept()
{
    if(!stepped_) return;
    t_ += h_;
    xs_ = xs1_;
    stepped_ = false;
}

void hung_system::save_state(std::vector<double> &v) const
{
    v.push_back(t_);
    v.push_back((double)xs_.size());
    for(const std::vector<Vec3> *a : {&xs_, &F_})
        for(const Vec3 &x : *a) v.insert(v.end(), x.data(), x.data() + 3);
    // of the accepted state
    if(stepped_)
        v.insert(v.end(), kept_.begin(), kept_.end());
    else
    {
        m_.save_state(v);
        ti_.save_state(v);
    }
    kin_->save_state(v);
}

bool hung_system::load_state(const std::vector<double> &v, size_t &k)
{
    if(k + 2 > v.size()) return false;
    t_ = v[k++];
    if((size_t)v[k++] != xs_.size() || k + 6*xs_.size() > v.size()) return false;
    for(std::vector<Vec3> *a : {&xs_, &F_})
        for(Vec3 &x : *a) {x = Vec3(v[k], v[k+1], v[k+2]); k += 3;}
    for(size_t i=0; i<xs_.size(); ++i) net_->move_support(sup_[i], xs_[i], Vec3::Zero());
    xs1_ = xs_;
    if(!m_.load_state(v, k) || !ti_.load_state(m_, v, k) || !kin_->load_state(v, k)) return false;
    stepped_ = false;
    return true;
}

}
