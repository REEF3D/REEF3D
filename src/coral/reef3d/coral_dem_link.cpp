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

#include"coral/reef3d/coral_dem_link.h"
#include"coral/io/coral_input.h"
#include"coral/rock/coral_fluid_rocks.h"
#include"dem.h"
#include"dem_core.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>
#include<ostream>
#include<stdexcept>

std::unique_ptr<coral_dem_link> coral_dem_link::create(lexer *p, ghostcell *pgc, dem *d, coral::coral_case &c, std::ostream &log)
{
    coral::fluid_rocks *r = nullptr;
    for(const auto &l : c.m.load_list)
        if(auto *q = dynamic_cast<coral::fluid_rocks*>(l.get())) r = q;
    if(!r)
        return nullptr;
    if(!d || !d->line_setup(p, pgc, r->reach()))
        throw std::runtime_error("CORAL: rocks " + r->name() + " fluid needs the stones of REEF3D::DEM (E 10 1, dem.txt) in CFD or NHFLOW");
    std::unique_ptr<coral_dem_link> k(new coral_dem_link());
    k->p_ = p;
    k->pgc_ = pgc;
    k->dem_ = d;
    k->c_ = &c;
    k->r_ = r;
    r->set_shapes(d->line_shapes());
    log<<"CORAL: the lines lie on the stones of REEF3D::DEM ("<<r->name()<<")"<<std::endl;
    return k;
}

void coral_dem_link::ini()
{
    // where the lines will lie is not known yet: all stones
    std::vector<dem_body> b;
    dem_->line_bodies(p_, pgc_, {}, b);
    for(dem_body &B : b)
    {
        B.x -= c_->fluid_origin;
        B.v.setZero();
        B.w.setZero();
    }
    r_->set_bodies(std::move(b), p_->simtime);
}

void coral_dem_link::before()
{
    if(p_->simtime == t0_)
        return;
    t0_ = p_->simtime;
    std::vector<double> box;
    coral::fluid_rocks::boxes(c_->m, 1.5*r_->reach(), box);
    const coral::Vec3 o = c_->fluid_origin;
    for(size_t k=0; k<box.size(); ++k) box[k] += o(k%3);
    std::vector<dem_body> b;
    dem_->line_bodies(p_, pgc_, box, b);
    // the DEM has already moved the stones over this step: back to its start
    for(dem_body &B : b)
    {
        B.x -= c_->fluid_origin;
        if(B.fixed)
        {
            B.v.setZero();
            B.w.setZero();
            continue;
        }
        B.x -= p_->dt*B.v;
        const double a = B.w.norm()*p_->dt;
        if(a > 0.0) B.q = (dem_quat(Eigen::AngleAxisd(-a, B.w.normalized()))*B.q).normalized();
    }
    r_->set_bodies(std::move(b), t0_);
}

void coral_dem_link::send(const std::vector<double> &v)
{
    std::vector<dem_line_load> L(v.size()/9);
    for(size_t i=0; i<L.size(); ++i)
    {
        const double *q = &v[9*i];
        L[i] = dem_line_load{int(q[0]), {q[1], q[2], q[3]}, {q[4], q[5], q[6]}, q[7], q[8]};
    }
    dem_->line_loads(L);
}

void coral_dem_link::after()
{
    std::vector<coral::fluid_rocks::line_force> f;
    r_->loads(f);
    load_.clear();
    for(const auto &q : f)
        for(double x : {double(q.id), q.F(0), q.F(1), q.F(2), q.T(0), q.T(1), q.T(2), q.c, q.cr}) load_.push_back(x);
    send(load_);
}

void coral_dem_link::ckpt_state(std::vector<double> &v) const
{
    v.push_back(double(load_.size()));
    v.insert(v.end(), load_.begin(), load_.end());
}

bool coral_dem_link::restart(const std::vector<double> &v, size_t &k)
{
    if(k >= v.size()) return false;
    const size_t n = size_t(v[k++]);
    if(n%9 != 0 || k + n > v.size()) return false;
    load_.assign(v.begin() + k, v.begin() + k + n);
    k += n;
    send(load_);
    return true;
}
