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

#include"coral/rock/coral_fluid_rocks.h"
#include"coral/core/coral_model.h"
#include"coral/mooring/coral_mooring.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

void fluid_rocks::missing() const
{
    throw std::runtime_error("rocks " + name_ + " fluid: the stones of REEF3D::DEM are there only with CORAL inside REEF3D (Z 40 1) in CFD or NHFLOW");
}

void fluid_rocks::index()
{
    of_.clear();
    for(size_t i=0; i<b_.size(); ++i)
    {
        b_[i].R = b_[i].q.toRotationMatrix();
        of_[b_[i].id] = (int)i;
    }
    if(shapes_) index_.build(*shapes_, b_);
}

void fluid_rocks::set_bodies(std::vector<dem_body> b, double)
{
    b_ = std::move(b);
    const size_t n = b_.size();
    J_.assign(n, Vec3::Zero());
    H_.assign(n, Vec3::Zero());
    Js_.assign(n, Vec3::Zero());
    c_.assign(n, 0.0);
    cr_.assign(n, 0.0);
    T_ = 0.0;
    steps_ = 0;
    index();
}

void fluid_rocks::boxes(const model &m, double grow, std::vector<double> &b)
{
    auto box = [&](const std::vector<Vec3> &r, size_t i0, size_t i1)
    {
        Vec3 lo = r[i0], hi = r[i0];
        for(size_t i=i0; i<=i1; ++i) {lo = lo.cwiseMin(r[i]); hi = hi.cwiseMax(r[i]);}
        for(int a=0; a<3; ++a) b.push_back(lo(a) - grow);
        for(int a=0; a<3; ++a) b.push_back(hi(a) + grow);
    };
    for(const auto &l : m.load_list)
        if(const auto *s = dynamic_cast<const mooring_system*>(l.get()))
        {
            for(int k=0; k<s->nlines(); ++k)
            {
                const std::vector<Vec3> r = s->line_nodes(k);
                for(size_t i=0; i+1<r.size(); i+=8) box(r, i, std::min(i + 8, r.size() - 1));
            }
            for(int j=0; j<s->npoints(); ++j) box({s->point_position(j)}, 0, 0);
        }
}

void fluid_rocks::loads(std::vector<line_force> &f) const
{
    f.clear();
    if(!(T_ > 0.0)) return;
    for(size_t i=0; i<b_.size(); ++i)
        if(J_[i].squaredNorm() > 0.0 && !b_[i].fixed)
            f.push_back({b_[i].id, J_[i]/T_, H_[i]/T_, c_[i]/steps_, cr_[i]/steps_});
}

void fluid_rocks::commit(const model&, double, double dt)
{
    Fline_ = 0.0;
    touch_ = 0;
    for(size_t i=0; i<b_.size(); ++i)
    {
        if(dt > 0.0 && Js_[i].squaredNorm() > 0.0)
        {
            Fline_ = std::max(Fline_, Js_[i].norm()/dt);
            ++touch_;
        }
        Js_[i].setZero();
        dem_body &B = b_[i];
        if(B.fixed) continue;
        B.x += dt*B.v;
        const double a = B.w.norm()*dt;
        if(a > 0.0) B.q = (dem_quat(Eigen::AngleAxisd(a, B.w.normalized()))*B.q).normalized();
    }
    T_ += dt;
    ++steps_;
    index();
}

void fluid_rocks::channel_names(std::vector<std::string> &n) const
{
    // the stones near the lines, those a line pushes on, the largest force on one of them (mean over the step), the fastest of them
    for(const char *c : {"near", "touched", "Fline", "vmax"}) n.push_back(name_ + "_" + c);
}

void fluid_rocks::channel_values(const model&, double, std::vector<double> &v) const
{
    double vm = 0.0;
    for(const dem_body &B : b_) vm = std::max(vm, B.v.norm());
    for(double x : {double(b_.size()), double(touch_), Fline_, vm}) v.push_back(x);
}

void fluid_rocks::find(const Vec3 &x, double r, double margin, std::vector<obstacle_contact> &out) const
{
    if(!shapes_) missing();
    const size_t n = out.size();
    index_.find(*shapes_, b_, x, r, margin, out);
    for(size_t k=n; k<out.size(); ++k) out[k].id = b_[out[k].id].id;
}

double fluid_rocks::top(double x, double y, double r) const
{
    if(!shapes_) missing();
    return index_.top(*shapes_, b_, x, y, r);
}

void fluid_rocks::push(int id, const Vec3 &P, const Vec3 &xb, double, double c)
{
    const auto it = of_.find(id);
    if(it == of_.end()) return;
    const int i = it->second;
    const Vec3 r = xb - b_[i].x;
    J_[i] += P;
    Js_[i] += P;
    H_[i] += r.cross(P);
    c_[i] += c;
    cr_[i] += c*r.squaredNorm();
}

void fluid_rocks::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.list(b_, [&](const dem_body &B)
    {
        o.i(B.id); o.i(B.shape); o.b(B.fixed); o.b(B.active); o.m(B.x); o.m(B.v); o.m(B.w);
        o.d(B.q.w()); o.d(B.q.x()); o.d(B.q.y()); o.d(B.q.z());
    });
    for(const std::vector<Vec3> *q : {&J_, &H_, &Js_}) o.list(*q, [&](const Vec3 &x) {o.m(x);});
    o.vd(c_); o.vd(cr_);
    o.d(T_); o.i(steps_);
}

bool fluid_rocks::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.list(b_, [&](dem_body &B)
    {
        double q[4] = {1, 0, 0, 0};
        in.i(B.id); in.i(B.shape); in.b(B.fixed); in.b(B.active); in.m(B.x); in.m(B.v); in.m(B.w);
        for(double &c : q) in.d(c);
        B.q = dem_quat(q[0], q[1], q[2], q[3]);
    });
    for(std::vector<Vec3> *q : {&J_, &H_, &Js_}) in.list(*q, [&](Vec3 &x) {in.m(x);});
    for(std::vector<double> *q : {&c_, &cr_}) in.list(*q, [&](double &x) {in.d(x);});
    in.d(T_); in.i(steps_);
    k = in.k;
    if(!in.ok || J_.size() != b_.size() || H_.size() != b_.size() || Js_.size() != b_.size() || c_.size() != b_.size() || cr_.size() != b_.size())
        return false;
    if(shapes_)
        for(const dem_body &B : b_)
            if(B.shape < 0 || B.shape >= (int)shapes_->size()) return false;
    index();
    return true;
}

}
