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

#include"coral/reef3d/coral_farm_link.h"
#include"coral/reef3d/coral_cages.h"
#include"coral/aqua/coral_net.h"
#include"coral/io/coral_input.h"
#include"lexer.h"
#include"momentum_sink.h"
#include<cmath>

coral_farm_link::coral_farm_link(coral::coral_case &c) : c_(c) {}

coral_farm_link::~coral_farm_link() = default;

std::unique_ptr<coral_farm_link> coral_farm_link::create(lexer *p, coral::coral_case &c, std::ostream &log)
{
    if(c.nets.empty())
        return nullptr;
    std::unique_ptr<coral_farm_link> link(new coral_farm_link(c));
    if(p->A10 == 5 || p->A10 == 6)
    {
        link->cages_ = std::make_unique<coral_cages>(c);
        if(!c.fish_nets.empty())
            log<<"CORAL: "<<c.fish_nets.size()<<" pen"<<(c.fish_nets.size() > 1 ? "s carry" : " carries")<<" the fish inside (X 340, C 30)"<<std::endl;
    }

    const char *why = nullptr;
    if(!c.fluid_kin)
        why = "do not see the fluid (no fluid_kinematics in coral.txt): they take the current and the waves of coral.txt";
    else if(!c.net_reaction)
        why = "take the resolved fluid, which does not feel them (no_net_reaction)";
    else if(p->A10 != 5 && p->A10 != 6)
        why = "take the resolved fluid, which does not feel them (CFD and NHFLOW do)";
    else if(p->A10 == 5 && p->G1 > 0)
        why = "take the resolved fluid, which does not feel them: not with the mesh refinement of NHFLOW (G 1)";
    else if(p->A10 == 6 && p->G1 > 0 && p->G7 != 0)
        why = "take the resolved fluid, which does not feel them: not with subcycling (G 7 1)";
    if(why != nullptr)
    {
        log<<"CORAL: the nets "<<why<<std::endl;
        return link;
    }
    link->act_ = true;
    link->sink_ = std::make_unique<momentum_sink>();
    int np = 0;
    for(coral::net_system *n : c.nets)
    {
        n->set_two_way(true, p->DXM);
        np += (int)n->panels().size();
    }
    log<<"CORAL: two-way coupling of "<<c.nets.size()<<" net system"<<(c.nets.size() > 1 ? "s" : "")<<" ("<<np<<" panels) with the momentum of "
       <<(p->A10 == 6 ? "CFD" : "NHFLOW")<<std::endl;
    return link;
}

void coral_farm_link::after_step()
{
    if(cages_)
        cages_->update();
    if(!act_)
        return;
    std::vector<coral::Vec3> x, F;
    for(coral::net_system *n : c_.nets)
        n->take_reaction(c_.m, x, F);
    // no CORAL step in this fluid step: the forces of the last one stay
    if(x.empty())
        return;
    x_.resize(3*x.size());
    f_.resize(3*x.size());
    for(size_t q=0; q<x.size(); ++q)
        for(int d=0; d<3; ++d)
        {
            x_[3*q+d] = x[q](d) + c_.fluid_origin(d);
            f_[3*q+d] = F[q](d);
        }
    sink_->set(x_, f_);
}

void coral_farm_link::restarted()
{
    if(cages_)
        cages_->update();
}

void coral_farm_link::ckpt_state(std::vector<double> &v) const
{
    v.push_back((double)x_.size());
    v.insert(v.end(), x_.begin(), x_.end());
    v.insert(v.end(), f_.begin(), f_.end());
}

bool coral_farm_link::restart(const std::vector<double> &v, size_t &k)
{
    if(k >= v.size())
        return false;
    const double m = v[k++];
    if(!(m >= 0.0 && 2.0*m <= (double)(v.size() - k)))
        return false;
    const size_t n = (size_t)m;
    x_.assign(v.begin() + k, v.begin() + k + n);
    f_.assign(v.begin() + k + n, v.begin() + k + 2*n);
    k += 2*n;
    if(act_)
        sink_->set(x_, f_);
    return true;
}
