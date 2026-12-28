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

#include"net_interface.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"coral/reef3d/coral_fluid_sampler.h"
#include"coral/reef3d/coral_sixdof_net.h"

net_interface::net_interface(lexer *p, ghostcell *pgc)
{
    // no grid fields here: every 6DOF body (and sixdof_void) holds a net_interface, also without nets (X 320). The nets
    // (initialize_cfd/_nhflow) allocate their own storage only when they are switched on.
}

net_interface::~net_interface()
{
}


void net_interface::initialize_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    pnet = coral_sixdof_net::create(p,pgc);

    if(!pnet.empty())
    psampler = std::make_unique<coral_sampler_cfd>(p,a,pgc);
}

void net_interface::initialize_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    pnet = coral_sixdof_net::create(p,pgc);

    if(!pnet.empty())
    psampler = std::make_unique<coral_sampler_nhflow>(p,d);
}

void net_interface::netForces_cfd(lexer *p, fdm*, ghostcell *pgc, double, Eigen::Matrix3d R, 
                            vector<double> &Xne, vector<double> &Yne, vector<double> &Zne, vector<double> &Kne, 
                            vector<double> &Mne, vector<double> &Nne, bool finalize)
{
    net_step(p,pgc,R,Xne,Yne,Zne,Kne,Mne,Nne,finalize);
}

void net_interface::netForces_nhflow(lexer *p, fdm_nhf*, ghostcell *pgc, double, Eigen::Matrix3d R, 
                            vector<double> &Xne, vector<double> &Yne, vector<double> &Zne, vector<double> &Kne, 
                            vector<double> &Mne, vector<double> &Nne, bool finalize)
{
    net_step(p,pgc,R,Xne,Yne,Zne,Kne,Mne,Nne,finalize);
}

void net_interface::net_step(lexer *p, ghostcell *pgc, const Eigen::Matrix3d &R, vector<double> &Xne, vector<double> &Yne,
                            vector<double> &Zne, vector<double> &Kne, vector<double> &Mne, vector<double> &Nne, bool finalize)
{
    if(finalize)
    for(auto &n : pnet)
    n->step(p,pgc,*psampler,R);
    
    loads(Xne,Yne,Zne,Kne,Mne,Nne);
}

void net_interface::loads(vector<double> &Xne, vector<double> &Yne, vector<double> &Zne, vector<double> &Kne, 
                          vector<double> &Mne, vector<double> &Nne) const
{
    for(size_t n=0; n<pnet.size(); ++n)
    {
        const auto &F = pnet[n]->load();
        Xne[n] = F(0);
        Yne[n] = F(1);
        Zne[n] = F(2);
        Kne[n] = F(3);
        Mne[n] = F(4);
        Nne[n] = F(5);
    }
}

void net_interface::joint_begin(lexer *p, ghostcell *pgc, const Eigen::Vector3d &c, const Eigen::Matrix3d &R)
{
    for(auto &n : pnet)
    n->begin(p,pgc,*psampler,c,R);
}

Eigen::Matrix<double,6,1> net_interface::joint_trial(lexer *p, const Eigen::Vector3d &c, const Eigen::Matrix3d &R)
{
    Eigen::Matrix<double,6,1> F = Eigen::Matrix<double,6,1>::Zero();
    
    for(auto &n : pnet)
    {
        n->trial(p,c,R);
        F += n->load();
    }
    
    return F;
}

void net_interface::joint_finish(lexer *p, vector<double> &Xne, vector<double> &Yne, vector<double> &Zne, vector<double> &Kne, 
                                 vector<double> &Mne, vector<double> &Nne)
{
    for(auto &n : pnet)
    n->finish(p);
    
    loads(Xne,Yne,Zne,Kne,Mne,Nne);
}

// output num of the nets, at time t (rank 0 writes)
void net_interface::output(lexer *p, int num, double t)
{
    for(auto &n : pnet)
    n->output(p,num,t);
}

void net_interface::ckpt_state(std::vector<double> &v) const
{
    v.push_back(double(pnet.size()));
    for(const auto &n : pnet)
    n->ckpt_state(v);
}

bool net_interface::ckpt_restore(const std::vector<double> &v)
{
    if(v.empty() || size_t(v[0])!=pnet.size())
    return false;
    size_t k = 1;
    for(auto &n : pnet)
    if(!n->ckpt_restore(v,k))
    return false;
    return k==v.size();
}
