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

#include"coral/reef3d/coral_membrane.h"
#include"coral/reef3d/coral_membranes.h"
#include"coral/reef3d/coral_iqn_ils.h"
#include"ckpt_pack.h"
#include"lexer.h"
#include"nhflow_thinbody.h"
#include<algorithm>
#include<cmath>

// Checkpoints (P 48, I 45) of the membranes X 330 and of the walls of coral.txt: what they carry from one time step to the next.
//
// The fabric is the same on all ranks: positions, velocities, loads, collar, the history of the quasi-Newton iterations and the
// factors of the step of the springs, as one list of numbers. The restart on the same ranks goes on bit for bit.
// On the grid: the sides of the cells and nodes next to the wall in the last stage (the hysteresis of a moving wall), a field per
// wall, so that it fits any decomposition; the averaged level of floorpressure 3; the fields of the thin-body service
// (nhflow_thinbody::ckpt_fields) and the mobilities are written once by the driver.
//
// Settings of membrane.dat can change at a restart (stiffness, resistance, mooring, tolerances); not the shape and the mesh.

namespace
{
template<class Q>
void vec3(Q &q, vector<Eigen::Vector3d> &a)
{
    // with its length: some are empty before the first stage
    int n = (int)a.size();
    q.i(n);
    a.resize(MAX(0,n));
    for(auto &x : a)
    q.m(x);
}

void copy_to(vector<double> &out, const vector<double> &part)
{
    out.push_back(double(part.size()));
    out.insert(out.end(),part.begin(),part.end());
}
}

void coral_thin_wall::ckpt_sides(lexer *p, const string &name, const ckpt_field &field, bool restore)
{
    // the sides this wall has set in the last stage: +1, -1, 0 elsewhere
    if(sideC_==nullptr)
    return;
    
    vector<double> C(p->imax*p->jmax*p->kmax,0.0), N(p->imax*p->jmax*p->kmaxF,0.0);
    
    if(!restore)
    {
        for(int q : sideCq_)
        C[q] = sideC_[q];
        
        for(int q : sideNq_)
        N[q] = sideN_[q];
    }
    
    field((name+"_sideC").c_str(),'C',C.data());
    field((name+"_sideN").c_str(),'F',N.data());
    
    if(!restore)
    return;
    
    // (sharp: sideC_ is the field of the thin-body service, which has its own copy with the ghost cells)
    sideCq_.clear();
    sideNq_.clear();
    fill(sideN_.begin(),sideN_.end(),0);
    
    for(i=0; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        for(k=0; k<p->knoz; ++k)
        if(C[IJK]!=0.0)
        {
            sideC_[IJK] = C[IJK];
            sideCq_.push_back(IJK);
        }
        
        for(k=0; k<=p->knoz; ++k)
        {
            const int qf = (i-p->imin)*p->jmax*p->kmaxF + (j-p->jmin)*p->kmaxF + k-p->kmin;
            
            if(N[qf]!=0.0)
            {
                sideN_[qf] = N[qf]>0.0 ? 1 : -1;
                sideNq_.push_back(qf);
            }
        }
    }
}

template<class Q>
void coral_membrane::ckpt(Q &q)
{
    for(auto *a : {&x_,&xdot_,&vs_,&xan_,&xn_,&vsn_,&xk_,&vsk_,&cuf_,&cuf0_,&caf_})
    vec3(q,*a);
    
    for(vector<double> *a : {&nf_,&tf_,&zbed_,&ceta_,&mT_})
    q.vd(*a);
    
    for(double *a : {&Fx,&Fy,&Fz,&Fzfloor,&Qleak,&urelmax,&dh,&etaref,&erefb,&dhb,&Vdrained_,&offx_,&offy_,&zring_,&Tmax_,&vmax_,
                     &ctn_,&cMmax_,&cNmax_,&cres_,&printtime})
    q.d(*a);
    
    for(int *a : {&fabopen_,&nsub_,&citstep_,&cwarn_,&printcount})
    q.i(*a);
    
    q.b(nodrain_);
    q.b(outside_);
    
    for(Eigen::Vector3d *a : {&cb_,&vb_,&wb_,&Fb_,&Mb_,&Ffl_,&Mfl_,&cbn_,&lf_})
    q.m(*a);
    
    q.m(Rb_);
    q.m(Rbn_);
    q.m(Jb_);
}

void coral_membrane::ckpt_state(vector<double> &v)
{
    ckpt_put q{v};
    
    // the mesh it belongs to
    q.i((int)x0_.size());
    q.i((int)tri_.size());
    q.i(prm.structure);
    q.i(prm.link);
    vec3(q,x0_);
    
    ckpt(q);
    
    vector<double> part;
    
    if(pqn_!=nullptr)
    pqn_->save_state(part);
    copy_to(v,part);
    
    part.clear();
    if(fstep_)
    fstep_->save_state(part);
    copy_to(v,part);
}

bool coral_membrane::ckpt_restore(lexer *p, const vector<double> &v)
{
    ckpt_get q{v};
    int n=0, nt=0, st=0, li=0;
    
    q.i(n);
    q.i(nt);
    q.i(st);
    q.i(li);
    
    if(n!=(int)x0_.size() || nt!=(int)tri_.size() || st!=prm.structure || li!=prm.link)
    return false;
    
    vector<Eigen::Vector3d> x0;
    vec3(q,x0);
    
    for(size_t r=0; r<x0_.size() && q.ok; ++r)
    if((x0[r]-x0_[r]).norm()>1.0e-6*prm.h)
    return false;
    
    // the springs of a changed mooring start with the tension they have at the next step
    const size_t nm = mT_.size();
    ckpt(q);
    mT_.resize(nm,0.0);
    
    vector<double> part;
    
    q.vd(part);
    if(q.ok && !part.empty())
    {
        delete pqn_;
        pqn_ = new coral_iqn_ils(4,prm.crelax,prm.creuse,prm.ccols,prm.cfilt,prm.cqn==1);
        
        if(!pqn_->load_state(part))
        return false;
    }
    
    q.vd(part);
    if(q.ok && !part.empty())
    {
        fstep_ = std::make_unique<coral_fabric_step>();
        
        if(!fstep_->load_state(part))
        return false;
    }
    
    if(!q.ok || x_.size()!=x0_.size() || cuf_.size()!=cn_.size())
    return false;
    
    fluidgeo_ = pending_ = lastpass_ = fstep_ok_ = false;
    
    // (a fixed one keeps the normals of its mesh)
    if(moving())
    update_geometry();
    
    return q.k==v.size();
}

void coral_membrane::ckpt_fields(lexer *p, const ckpt_field &field, bool restore)
{
    const string name = "membrane"+to_string(nMem);
    
    if(prm.link>=1)
    ckpt_sides(p,name,field,restore);
    
    // floorpressure 3: the averaged level, empty before the first stage
    if(prm.floorp==3)
    {
        const int ns = p->imax*p->jmax;
        
        if(restore)
        etab_.assign(ns,1.0e30);
        
        if(!etab_.empty())
        field((name+"_etab").c_str(),'S',etab_.data());
        
        if(restore && *min_element(etab_.begin(),etab_.end())>1.0e29)
        etab_.clear();
    }
}

// ------------------------------------------------------------------ all membranes of a run

void coral_membranes::ckpt_state(vector<double> &v)
{
    v.push_back(double(pmem.size()));
    
    for(auto &m : pmem)
    {
        vector<double> part;
        m->ckpt_state(part);
        copy_to(v,part);
    }
}

bool coral_membranes::ckpt_restore(lexer *p, const vector<double> &v)
{
    ckpt_get q{v};
    int n=0;
    q.i(n);
    
    if(n!=(int)pmem.size())
    return false;
    
    for(auto &m : pmem)
    {
        vector<double> part;
        q.vd(part);
        
        if(!q.ok || !m->ckpt_restore(p,part))
        return false;
    }
    
    return q.k==v.size();
}

void coral_membranes::ckpt_fields(lexer *p, const function<void(const char*,char,double*)> &field, bool restore)
{
    for(auto &m : pmem)
    m->ckpt_fields(p,field,restore);
}
