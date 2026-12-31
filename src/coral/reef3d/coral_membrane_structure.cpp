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

#include"coral/reef3d/coral_membrane.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"slice.h"
#include"ghostcell.h"
#include<map>
#include<Eigen/Sparse>
#include<algorithm>
#include<cmath>

// Structure of the membrane (membrane.dat: structure fixed | rigid | flexible).
//
// flexible: mass-spring membrane on the triangulation
//   nodes     mass m_A A_i (A_i: a third of the adjacent triangle areas), fabric weight with buoyancy
//             below the still water level, m_A g (1 - rho_w/rho_m); sinker weight w along the floor edge
//   edges     springs k_e = E t sum(A_T)/L0^2 (A_T: the one or two adjacent triangles), tension only with
//             1 % stiffness in compression (wrinkling fabric); dampers c_e = 2 zeta sqrt(k_e m_e)
//   attached  the nodes at the top edge (or above 'attach z') follow the floating body; without floating
//             body they stay in place
//   fluid     node loads of the porous jump (coral_membrane::reaction_nhflow)
//
// Coupling. The fluid of the smeared layer is tied to the membrane velocity by the resistance K = R/(1.5 delta),
// i.e. per node the load responds to the membrane velocity as a damper C = rho sum_T A_T/3 (R_n n n^T +
// R_t (I - n n^T)) wherever the fluid can not follow the membrane at once (in-plane stretching of the layer,
// the floor edge, grid-scale undulations). With a fabric of ~1 kg/m^2 an explicit (lagged) use of this load is
// unstable by orders of magnitude, and an added-mass correction does not cure the damper part. The load is
// therefore linearised in the node velocity, F(v) = F^n - C (v - v_f), with v_f the velocity the fluid step
// used, and integrated implicitly with the structure:
//
//   (m I + h C)(v^{n+1}) + h (h S + D)(v_a - v_b) = m v^n + h (F_spring + F^n + C v_f + weight + sinker)
//
// backward Euler with the springs at the end of the step (coral_fabric_step: Newton from the linearised step with the
// spring stiffness S and damper matrix D of the edges; the linearised step alone let slack nodes overshoot their edges
// by up to a quarter, with single steps of ten times the tension), sub-steps h of at most 0.01 s, the fluid load held
// over the fluid time step. This is unconditionally stable. The equilibrium
// (F_structure + F_fluid = 0) is not affected; the dynamics carry an additional inertia of about rho R dt per
// area (the membrane can move relative to the fluid of the last step only by the Darcy slip of the net force),
// so fast deformations are damped: the flexible membrane is meant for the deformed shape under current, fill
// and slow motions of the collar; for R dt >> the size of the bag (fluid added mass) the response to waves
// is too stiff. The in-plane modes of the light, stiff fabric are damped by backward Euler.
//
// Mobility sharp (no porous layer): C = m_a A/dt with the added mass per area m_a ('addedmass'), i.e. the node is integrated
// with the inertia m + m_a against the pressure load of the last fluid step; isotropic, the load direction of the
// staircase links is not exactly normal. Bending hinges (quadratic model of Bergou et al. 2006, flat rest state,
// 'bending' EI) enter the backward Euler step implicitly: they keep the slack fabric smooth at the scale of the mesh.
//
// The fluid sees the step-averaged node velocity (x^{n+1} - x^n)/dt.
// 2D: the nodes on both sides of the single cell row move together, without motion in y.

void coral_membrane::ini_structure(lexer *p, ghostcell *pgc)
{
    const size_t nn = x_.size();
    const double rho = p->W1;
    
    x0_ = x_;
    vs_.assign(nn,Eigen::Vector3d::Zero());
    nn_.assign(nn,Eigen::Vector3d(0.0,0.0,1.0));
    
    // node areas
    an_.assign(nn,0.0);
    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    an_[tri_[t][q]] += ta_[t]/3.0;
    
    // edges, adjacent area, wall/floor adjacency
    edges();
    
    vector<double> eA(edge_.size(),0.0);
    vector<array<int,2> > etag(edge_.size(),{0,0});
    
    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    {
        eA[tedge_[t][q]] += ta_[t];
        etag[tedge_[t][q]][ttag_[t]] += 1;
    }
    
    // corner edges: between two triangles of clearly different orientation (floor edge, vertical box corners)
    {
        vector<vector<int> > et(edge_.size());
        for(size_t t=0; t<tri_.size(); ++t)
        for(int q=0; q<3; ++q)
        et[tedge_[t][q]].push_back(t);
        
        cornerE_.assign(edge_.size(),0);
        cornerN_.assign(nn,0);
        
        for(size_t e=0; e<edge_.size(); ++e)
        if(et[e].size()==2 && fabs(tn_[et[e][0]].dot(tn_[et[e][1]]))<0.9)
        {
            cornerE_[e] = 1;
            cornerN_[edge_[e][0]] = cornerN_[edge_[e][1]] = 1;
        }
    }
    
    // floor edge (edges between a floor and a wall triangle) and floor nodes
    vector<char> onring(nn,0), onfloor(nn,0);
    ws_.assign(nn,0.0);
    
    for(size_t e=0; e<edge_.size(); ++e)
    if(etag[e][0]>0 && etag[e][1]>0)
    {
        const int a = edge_[e][0], b = edge_[e][1];
        const double L = (x_[b]-x_[a]).norm();
        
        onring[a] = onring[b] = 1;
        ws_[a] += 0.5*prm.sinker*L;
        ws_[b] += 0.5*prm.sinker*L;
    }
    
    for(size_t t=0; t<tri_.size(); ++t)
    if(ttag_[t]==1)
    for(int q=0; q<3; ++q)
    onfloor[tri_[t][q]] = 1;
    
    ring_.clear();
    flo_.clear();
    ringc0_ = Eigen::Vector3d::Zero();
    
    for(size_t q=0; q<nn; ++q)
    {
        if(onring[q])
        {
        ring_.push_back(q);
        ringc0_ += x_[q];
        }
        
        if(onfloor[q])
        flo_.push_back(q);
    }
    
    if(!ring_.empty())
    ringc0_ /= double(ring_.size());
    
    // attached nodes: top edge
    double lmin = 1.0e20;
    for(size_t e=0; e<edge_.size(); ++e)
    lmin = MIN(lmin, (x_[edge_[e][1]]-x_[edge_[e][0]]).norm());
    
    const double zatt = prm.zattach>-1.0e19 ? prm.zattach : prm.zt;
    
    att_.assign(nn,0);
    for(size_t q=0; q<nn; ++q)
    if(x_[q](2) >= zatt - 1.0e-3*lmin)
    att_[q] = 1;
    
    // flexible collar: the top edge nodes are free and carry the collar (coral_membrane_collar.cpp)
    ini_collar(p);
    
    // groups: in 2D the two nodes across the cell row
    grp_.resize(nn);
    for(size_t q=0; q<nn; ++q)
    grp_[q] = q;
    
    if(p->j_dir==0)
    {
        map<pair<long,long>,int> key;
        
        for(size_t q=0; q<nn; ++q)
        {
            const pair<long,long> k(lround(x_[q](0)/(1.0e-3*lmin)), lround(x_[q](2)/(1.0e-3*lmin)));
            auto it = key.find(k);
            
            if(it==key.end())
            key[k] = q;
            else
            grp_[q] = it->second;
        }
    }
    
    if(p->j_dir==0)
    same_ = grp_;
    
    {
        map<int,int> gi;
        gm_.clear();
        
        for(size_t q=0; q<nn; ++q)
        {
            if(att_[q])
            continue;
            
            auto it = gi.find(grp_[q]);
            
            if(it==gi.end())
            {
                gi[grp_[q]] = gm_.size();
                gm_.push_back({(int)q});
            }
            else
            gm_[it->second].push_back(q);
        }
    }
    
    // masses, springs, dampers
    mn_.resize(nn);
    for(size_t q=0; q<nn; ++q)
    mn_[q] = prm.mA*an_[q];
    
    L0_.resize(edge_.size());
    ke_.resize(edge_.size());
    ce_.resize(edge_.size());
    
    for(size_t e=0; e<edge_.size(); ++e)
    {
        const int a = edge_[e][0], b = edge_[e][1];
        
        L0_[e] = (x_[b]-x_[a]).norm();
        ke_[e] = prm.EA*eA[e]/(L0_[e]*L0_[e]);
        ce_[e] = 2.0*prm.zeta*sqrt(ke_[e]*0.5*(mn_[a]+mn_[b]));
    }
    
    xan_ = x_;
    
    // bending hinges: the two triangles of every interior edge; quadratic bending energy E = 1/2 EI 3/(A1+A2) |sum K_i x_i|^2
    // with the cotangent weights K of the rest state (zero for a flat hinge: flat rest state, rotation invariant)
    if(prm.EI<0.0)
    prm.EI = prm.link==2 ? 1.0e-3 : 0.0;
    
    hinge_.clear();
    hK_.clear();
    hc_.clear();
    
    if(prm.EI>0.0 && prm.structure==2 && p->j_dir==1)
    {
        vector<array<int,2> > et(edge_.size(),{-1,-1});
        
        for(size_t t=0; t<tri_.size(); ++t)
        for(int q=0; q<3; ++q)
        {
            const int e = tedge_[t][q];
            
            if(et[e][0]<0)
            et[e][0]=t;
            else
            et[e][1]=t;
        }
        
        auto cot = [](const Eigen::Vector3d &a, const Eigen::Vector3d &b)
        {
            const double c = a.cross(b).norm();
            return c>1.0e-20 ? a.dot(b)/c : 0.0;
        };
        
        for(size_t e=0; e<edge_.size(); ++e)
        {
            if(et[e][1]<0)
            continue;
            
            const int a = edge_[e][0], b = edge_[e][1];
            int c=-1, dd=-1;
            
            for(int q=0; q<3; ++q)
            {
                if(tri_[et[e][0]][q]!=a && tri_[et[e][0]][q]!=b) c = tri_[et[e][0]][q];
                if(tri_[et[e][1]][q]!=a && tri_[et[e][1]][q]!=b) dd = tri_[et[e][1]][q];
            }
            
            if(c<0 || dd<0)
            continue;
            
            const Eigen::Vector3d e0 = x_[b]-x_[a], e1 = x_[c]-x_[a], e2 = x_[dd]-x_[a], e3 = x_[c]-x_[b], e4 = x_[dd]-x_[b];
            const double c01 = cot(e0,e1), c02 = cot(e0,e2), c03 = cot(-e0,e3), c04 = cot(-e0,e4);
            const double A = 0.5*e0.cross(e1).norm() + 0.5*e0.cross(e2).norm();
            
            if(A<1.0e-20)
            continue;
            
            hinge_.push_back({a,b,c,dd});
            hK_.push_back({c03+c04, c01+c02, -c01-c03, -c02-c04});
            hc_.push_back(prm.EI*3.0/A);
        }
    }
}

Eigen::Vector3d coral_membrane::attached_position(int q) const
{
    return body_ ? Eigen::Vector3d(cb_ + Rb_*rb_[q]) : x0_[q];
}

Eigen::Vector3d coral_membrane::body_velocity(const Eigen::Vector3d &x) const
{
    return body_ ? Eigen::Vector3d(vb_ + wb_.cross(x - cb_)) : Eigen::Vector3d::Zero();
}

void coral_membrane::attach_body(lexer *p, const Eigen::Vector3d &c, const Eigen::Matrix3d &R)
{
    // node positions in the body frame at the start
    rb_.resize(x0_.size());
    
    for(size_t q=0; q<x0_.size(); ++q)
    rb_[q] = R.transpose()*(x0_[q] - c);
    
    body_ = true;
    cb_ = c;
    Rb_ = R;
    
    // rotational counterpart of body_addedmass: 4 rho x the inertia of the bag water below the still water level
    // about the centre of gravity (solid block of water: cylinder or box, parallel-axis term to its centroid),
    // in the body frame. Twice the factor of the translations: the outer water adds relatively more inertia in pitch;
    // 3D ring collar with a rigid cylinder bag, pitch free, waves: 2 rho diverged at 4 s, 4 rho stable
    Iab_.setZero();
    
    const double hw = MAX(0.0, p->wd - zbag());
    double Lx, Ly, xm, ym;
    
    if(prm.shape>=2)
    {
        Lx = Ly = 2.0*prm.R;
        xm = prm.xc;
        ym = prm.yc;
    }
    else
    {
        Lx = prm.x1-prm.x0;
        Ly = p->j_dir==1 ? prm.y1-prm.y0 : p->DYN[0+marge];
        xm = 0.5*(prm.x0+prm.x1);
        ym = p->j_dir==1 ? 0.5*(prm.y0+prm.y1) : c(1);
    }
    
    const double A = prm.shape>=2 ? PI*prm.R*prm.R : Lx*Ly;
    const double M = 4.0*p->W1*A*hw;
    const Eigen::Vector3d d = R.transpose()*(Eigen::Vector3d(xm, ym, zbag() + 0.5*hw) - c);
    
    double Ixx, Iyy, Izz;
    
    if(prm.shape>=2)
    {
        Ixx = Iyy = M*(prm.R*prm.R/4.0 + hw*hw/12.0);
        Izz = 0.5*M*prm.R*prm.R;
    }
    else
    {
        Ixx = M*(Ly*Ly + hw*hw)/12.0;
        Iyy = M*(Lx*Lx + hw*hw)/12.0;
        Izz = M*(Lx*Lx + Ly*Ly)/12.0;
    }
    
    Iab_(0,0) = Ixx + M*(d(1)*d(1) + d(2)*d(2));
    Iab_(1,1) = Iyy + M*(d(0)*d(0) + d(2)*d(2));
    Iab_(2,2) = Izz + M*(d(0)*d(0) + d(1)*d(1));
    Iab_(0,1) = Iab_(1,0) = -M*d(0)*d(1);
    Iab_(0,2) = Iab_(2,0) = -M*d(0)*d(2);
    Iab_(1,2) = Iab_(2,1) = -M*d(1)*d(2);
}

Eigen::Matrix3d coral_membrane::body_addedinertia(lexer *p) const
{
    // rigid bag: added inertia of the stabilised coupling for the rotations, world frame (see body_addedmass); scaled
    // with bodyaddedmass when that is given
    if(!moving() || !body_ || prm.structure!=1)
    return Eigen::Matrix3d::Zero();
    
    double f = 1.0;
    
    if(prm.Mbody>=0.0)
    {
        const double M0 = 2.0*p->W1*Abag(p)*MAX(0.0, p->wd - zbag());
        f = M0>0.0 ? prm.Mbody/M0 : 0.0;
    }
    
    return f*Rb_*Iab_*Rb_.transpose();
}

void coral_membrane::set_body(const Eigen::Vector3d &c, const Eigen::Matrix3d &R, const Eigen::Vector3d &v, const Eigen::Vector3d &w)
{
    cb_ = c;
    Rb_ = R;
    vb_ = v;
    wb_ = w;
}

void coral_membrane::internal_forces(lexer *p, const vector<Eigen::Vector3d> &x, const vector<Eigen::Vector3d> &v, vector<Eigen::Vector3d> &F) const
{
    for(auto &f : F)
    f.setZero();
    
    for(size_t e=0; e<edge_.size(); ++e)
    {
        const int a = edge_[e][0], b = edge_[e][1];
        
        if(grp_[a]==grp_[b])
        continue;
        
        const Eigen::Vector3d dx = x[b]-x[a];
        const double L = dx.norm();
        
        if(L<1.0e-20)
        continue;
        
        const Eigen::Vector3d ev = dx/L;
        
        double T = ke_[e]*(L - L0_[e]);
        
        // fabric: compression wrinkles the membrane
        if(T<0.0)
        T *= prm.compr;
        
        T += ce_[e]*(v[b]-v[a]).dot(ev);
        
        F[a] += T*ev;
        F[b] -= T*ev;
    }
    
    // bending hinges
    for(size_t hh=0; hh<hinge_.size(); ++hh)
    {
        Eigen::Vector3d Kx = Eigen::Vector3d::Zero();
        for(int r=0; r<4; ++r)
        Kx += hK_[hh][r]*x[hinge_[hh][r]];
        
        for(int r=0; r<4; ++r)
        F[hinge_[hh][r]] -= hc_[hh]*hK_[hh][r]*Kx;
    }
}

void coral_membrane::external_forces(lexer *p, vector<Eigen::Vector3d> &F) const
{
    // fluid load, weight (buoyancy below the still water level), sinker
    const double g = fabs(p->W22);
    const double rho = p->W1;
    
    for(size_t q=0; q<x_.size(); ++q)
    {
        const double wet = x_[q](2) < p->wd ? 1.0 - rho/prm.rhom : 1.0;
        
        F[q] = Eigen::Vector3d(nf_[3*q+0], nf_[3*q+1], nf_[3*q+2]);
        F[q](2) -= mn_[q]*g*wet + ws_[q];
    }
}

void coral_membrane::advance_structure(lexer *p, double dt)
{
    if(dt<=0.0 || gm_.empty())
    return;
    
    const size_t nn = x_.size();
    const int ng = gm_.size();
    const double rho = p->W1;
    
    // linearised backward Euler with the implicit porous-jump coupling, sub-steps of at most dtmax
    const double dtmax = 0.01;
    nsub_ = MAX(1, (int)ceil(dt/dtmax - 1.0e-10));
    const double h = dt/double(nsub_);
    
    // node normals (area weighted) and added-mass tensors
    vector<Eigen::Matrix3d> Cq(nn,Eigen::Matrix3d::Zero());
    
    for(auto &n : nn_)
    n.setZero();
    
    // porous-jump coupling per node, dF/dv = -C: C = rho sum_T A_T/3 (R_n n n^T + R_t (I - n n^T))
    // mobility sharp: no porous layer, the load is the pressure jump; added mass m_a per area, C = m_a A/dt (the node
    // is integrated with m + m_a A against the load of the last fluid step, stable for m_a above the added mass of
    // the water)
    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    {
        const Eigen::Matrix3d P = tn_[t]*tn_[t].transpose();
        
        nn_[tri_[t][q]] += ta_[t]*tn_[t];
        
        if(prm.link==2)
        Cq[tri_[t][q]] += prm.ma*ta_[t]/3.0/dt*Eigen::Matrix3d::Identity();
        else
        Cq[tri_[t][q]] += rho*ta_[t]/3.0*(prm.Rn*P + prm.Rt*(Eigen::Matrix3d::Identity() - P));
    }
    
    for(auto &n : nn_)
    {
        const double l = n.norm();
        n = l>1.0e-20 ? Eigen::Vector3d(n/l) : Eigen::Vector3d(0.0,0.0,1.0);
    }
    
    // attached nodes: from their positions at the start of the step to the current body position
    vector<Eigen::Vector3d> xa1(nn);
    
    for(size_t q=0; q<nn; ++q)
    if(att_[q])
    xa1[q] = attached_position(q);
    
    const vector<Eigen::Vector3d> xs = x_;
    
    // implicit coupling: F_fluid(v) = F^n - C (v - v_seen), v_seen the velocity the fluid step used
    structure_solve(p,dt,nsub_,Cq,xdot_,xan_,xa1);
    
    // end of the step
    vmax_ = 0.0;
    
    for(size_t q=0; q<nn; ++q)
    {
        if(att_[q])
        {
            xdot_[q] = body_velocity(x_[q]);
            xan_[q] = x_[q];
        }
        else
        {
            // the fluid sees the step-averaged velocity
            xdot_[q] = (x_[q] - xs[q])/dt;
            vmax_ = MAX(vmax_, xdot_[q].norm());
        }
    }
    
    // largest membrane tension, E t strain
    Tmax_ = 0.0;
    for(size_t e=0; e<edge_.size(); ++e)
    if(grp_[edge_[e][0]]!=grp_[edge_[e][1]])
    Tmax_ = MAX(Tmax_, prm.EA*((x_[edge_[e][1]]-x_[edge_[e][0]]).norm() - L0_[e])/L0_[e]);
}

void coral_membrane::stop(lexer *p, const string &why) const
{
    // the run has no meaning any more: say where it broke instead of carrying on with it
    if(p->mpirank==0)
    cout<<"\n!!! X 330 membrane "<<nMem<<" ("<<prm.name<<"), t = "<<p->simtime<<" s: "<<why<<" !!!\n"<<endl;
    
    MPI_Abort(pg_->mpi_comm,1);
}

void coral_membrane::sample_bed(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // height of the bed below the free nodes (contact); every rank samples the nodes in its subdomain
    const size_t nn = x_.size();
    vector<double> buf(2*nn,0.0);
    
    const double xs = p->XN[0+marge], xe = p->XN[p->knox+marge];
    const double ys = p->YN[0+marge], ye = p->YN[p->knoy+marge];
    
    for(size_t q=0; q<nn; ++q)
    {
        const double x = x_[q](0), y = p->j_dir==1 ? x_[q](1) : p->YP[0+marge];
        
        if(att_[q] || x<xs || x>=xe || y<ys || y>=ye)
        continue;
        
        buf[2*q] = p->ccslipol4(d->bed,x,y);
        buf[2*q+1] = 1.0;
    }
    
    MPI_Allreduce(MPI_IN_PLACE,buf.data(),(int)buf.size(),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    
    if(zbed_.size()!=nn)
    zbed_.assign(nn,-1.0e20);
    
    int out=0;
    
    for(size_t q=0; q<nn; ++q)
    if(buf[2*q+1]>0.0)
    zbed_[q] = buf[2*q]/buf[2*q+1];
    else if(!att_[q])
    ++out;
    
    if(out>0 && !outside_ && p->mpirank==0)
    cout<<"Membrane "<<nMem<<": WARNING "<<out<<" nodes have left the grid (t = "<<p->simtime<<"), the water does not see the fabric there"<<endl;
    
    outside_ = out>0;
}

void coral_membrane::structure_solve(lexer *p, double dt, int nsub, const vector<Eigen::Matrix3d> &Cq, const vector<Eigen::Vector3d> &vseen,
                                   const vector<Eigen::Vector3d> &xa0, const vector<Eigen::Vector3d> &xa1, bool reuse, double rtol)
{
    // backward Euler of the mass-spring membrane from x_, vs_ over dt in nsub sub-steps, fluid load nf_ held, linearised
    // in the node velocity with the matrices Cq about vseen; the attached nodes move from xa0 to xa1. Result in x_, vs_
    // (attached nodes: xa1 and their mean velocity). The tension of the springs is taken at the end of the sub-step
    // (coral_fabric_step: Newton with a line search); masses, dampers, hinges and collar are linear in the velocities.
    // reuse (single step only, coupling iterations): the loads change little from one call to the next, it starts from the
    // last solution and its matrix until fstep_ok_ is reset. rtol: of the
    // velocities in the step of the springs
    const size_t nn = x_.size();
    const int ng = gm_.size();
    const double h = dt/double(nsub);
    
    vector<int> gid(nn,-1);
    vector<Eigen::Matrix3d> Mg(ng,Eigen::Matrix3d::Zero());
    
    for(int g=0; g<ng; ++g)
    for(int q : gm_[g])
    {
        gid[q] = g;
        Mg[g] += mn_[q]*Eigen::Matrix3d::Identity() + h*Cq[q];
        
        if(!Ms_.empty())
        Mg[g] += Ms_[q];
    }
    
    // attached nodes: from xa0 to xa1 over the step
    vector<Eigen::Vector3d> va(nn,Eigen::Vector3d::Zero());
    
    for(size_t q=0; q<nn; ++q)
    if(att_[q])
    va[q] = (xa1[q] - xa0[q])/dt;
    
    // forces held over the step: fluid, weight, sinker, and the added-mass force of the last step
    vector<Eigen::Vector3d> Fc(nn);
    external_forces(p,Fc);
    
    // linearised fluid load: F_fluid(v) = F^n - C (v - v_seen)
    for(size_t q=0; q<nn; ++q)
    if(!att_[q])
    Fc[q] += Cq[q]*vseen[q];
    
    const bool twod = p->j_dir==0;
    
    typedef Eigen::Triplet<double> Trip;
    vector<Trip> trip;
    Eigen::VectorXd rhs(3*ng), sol(3*ng), vn(3*ng);
    
    // the other iterations of a stage: only the right-hand side has changed
    const bool guess = reuse && nsub==1 && fstep_ok_;
    
    if(!fstep_)
    fstep_ = std::make_unique<coral_fabric_step>();
    
    coral_fabric_step &fs = *fstep_;
    fs.compression = prm.compr;
    fs.rtol = rtol;
    fs.twod = p->j_dir==0;
    
    auto addblock = [&](int ga, int gb, const Eigen::Matrix3d &B)
    {
        if(!guess)
        for(int r=0; r<3; ++r)
        for(int c=0; c<3; ++c)
        if(!(twod && (r==1 || c==1)))
        trip.push_back(Trip(3*ga+r,3*gb+c,B(r,c)));
    };
    
    for(int s=0; s<nsub; ++s)
    {
        const double r0 = double(s)/double(nsub);
        
        for(size_t q=0; q<nn; ++q)
        if(att_[q])
        {
            x_[q] = xa0[q] + r0*(xa1[q] - xa0[q]);
            vs_[q] = va[q];
        }
        
        trip.clear();
        rhs.setZero();
        fs.springs.clear();
        fs.floors.clear();
        
        for(int g=0; g<ng; ++g)
        {
            addblock(g,g,Mg[g]);
            
            Eigen::Vector3d b = Eigen::Vector3d::Zero();
            for(int q : gm_[g])
            {
                b += mn_[q]*vs_[q] + h*Fc[q];
                
                if(!Ms_.empty())
                b += Ms_[q]*vs_[q];
            }
            
            rhs.segment<3>(3*g) += b;
            
            if(twod && !guess)
            trip.push_back(Trip(3*g+1,3*g+1,1.0));
        }
        
        for(size_t e=0; e<edge_.size(); ++e)
        {
            const int a = edge_[e][0], b = edge_[e][1];
            
            if(grp_[a]==grp_[b])
            continue;
            
            const int ga = gid[a], gb = gid[b];
            
            if(ga<0 && gb<0)
            continue;
            
            const Eigen::Vector3d dx = x_[b]-x_[a];
            const double L = dx.norm();
            
            if(L<1.0e-20)
            continue;
            
            const Eigen::Vector3d ev = dx/L;
            const Eigen::Matrix3d P = ev*ev.transpose();
            
            // springs: at the end of the sub-step (coral_fabric_step)
            fs.springs.push_back({ga,gb,x_[a],x_[b],vs_[a],vs_[b],ke_[e],L0_[e]});
            
            const Eigen::Matrix3d B = h*ce_[e]*P;
            
            if(ga>=0)
            addblock(ga,ga,B);
            
            if(gb>=0)
            addblock(gb,gb,B);
            
            if(ga>=0 && gb>=0)
            {
                addblock(ga,gb,-B);
                addblock(gb,ga,-B);
            }
            else if(ga>=0)
            rhs.segment<3>(3*ga) += B*vs_[b];
            
            else
            rhs.segment<3>(3*gb) += B*vs_[a];
        }
        
        // the bed: nodes near it can not go below it, 1 cm deep under a head of 1 m
        if(!zbed_.empty())
        for(int g=0; g<ng; ++g)
        for(int q : gm_[g])
        if(x_[q](2) < zbed_[q] + 2.0*prm.h)
        fs.floors.push_back({g,x_[q](2),zbed_[q],100.0*p->W1*fabs(p->W22)*an_[q]});
        
        // bending hinges, linear in x: F_i = -hc K_i sum_j K_j x_j, implicit (matrix h^2 hc K_i K_j)
        for(size_t hh=0; hh<hinge_.size(); ++hh)
        {
            const auto &n = hinge_[hh];
            const auto &K = hK_[hh];
            const double hc = hc_[hh];
            
            Eigen::Vector3d Kx = Eigen::Vector3d::Zero();
            for(int r=0; r<4; ++r)
            Kx += K[r]*x_[n[r]];
            
            for(int r=0; r<4; ++r)
            {
                const int gr = gid[n[r]];
                
                if(gr<0)
                continue;
                
                rhs.segment<3>(3*gr) -= h*hc*K[r]*Kx;
                
                for(int c=0; c<4; ++c)
                {
                    const double kk = h*h*hc*K[r]*K[c];
                    const int gc = gid[n[c]];
                    
                    if(gc>=0)
                    {
                        if(!guess)
                        for(int m=0; m<3; ++m)
                        trip.push_back(Trip(3*gr+m,3*gc+m,kk));
                    }
                    else
                    rhs.segment<3>(3*gr) -= kk*vs_[n[c]];
                }
            }
        }
        
        // flexible collar: pipe, fluid, bending and mooring terms
        collar_assemble(p,h,gid,addblock,rhs);
        
        if(twod)
        for(int g=0; g<ng; ++g)
        rhs(3*g+1) = 0.0;
        
        if(!guess)
        {
            Afab_.resize(3*ng,3*ng);
            Afab_.setFromTriplets(trip.begin(),trip.end());
        }
        
        for(int g=0; g<ng; ++g)
        vn.segment<3>(3*g) = vs_[gm_[g][0]];
        
        if(guess)
        sol = vfab_;
        
        if(!fs.solve(Afab_,rhs,vn,h,sol,guess))
        stop(p,"the step of the fabric has no solution (loads or positions that are not finite numbers, vmax "+to_string(vmax_)+" m/s, largest tension "+to_string(Tmax_)+" N/m in the last step)");
        
        if(!fs.converged())
        {
            ++fabopen_;
            
            if(p->mpirank==0 && (fabopen_<=3 || fabopen_%1000==0))
            cout<<"Membrane "<<nMem<<": step of the fabric not solved to the end in "<<fs.itmax<<" iterations (t = "<<p->simtime<<", "<<fabopen_<<" times)"<<endl;
        }
        
        // all ranks solve the same step: the same result on all of them, whatever their processors make of the last digits
        MPI_Bcast(sol.data(),(int)sol.size(),MPI_DOUBLE,0,pg_->mpi_comm);
        
        if(reuse)
        {
            vfab_ = sol;
            fstep_ok_ = true;
        }
        
        for(int g=0; g<ng; ++g)
        {
            Eigen::Vector3d v = sol.segment<3>(3*g);
            
            if(twod)
            v(1) = 0.0;
            
            for(int q : gm_[g])
            {
                vs_[q] = v;
                x_[q] += h*v;
            }
        }
    }
    
    for(size_t q=0; q<nn; ++q)
    if(att_[q])
    {
        x_[q] = xa1[q];
        vs_[q] = va[q];
    }
}

void coral_membrane::update_body_load(lexer *p)
{
    // load of the membrane on the floating body: the rigid membrane passes its whole load (fluid and
    // weight), the flexible one the forces on its attached nodes (edge forces and weight here, at the membrane
    // step; the fluid load on the attached nodes in every stage, update_body_fluid_load)
    const size_t nn = x_.size();
    vector<Eigen::Vector3d> Fe(nn), Fi(nn,Eigen::Vector3d::Zero());
    
    external_forces(p,Fe);
    
    if(prm.structure==2)
    {
        internal_forces(p,x_,vs_,Fi);
        
        for(size_t q=0; q<nn; ++q)
        Fe[q] -= Eigen::Vector3d(nf_[3*q+0],nf_[3*q+1],nf_[3*q+2]);
    }
    
    Fb_.setZero();
    Mb_.setZero();
    
    for(size_t q=0; q<nn; ++q)
    if(prm.structure==1 || att_[q])
    {
        const Eigen::Vector3d F = Fe[q] + Fi[q];
        
        Fb_ += F;
        Mb_ += x_[q].cross(F);
    }
}

void coral_membrane::update_body_fluid_load(lexer *p)
{
    // flexible membrane: fluid load on the attached nodes of this stage. The porous jump ties the fluid at the
    // attached edge to the body velocity in every stage; the fluid passes that push on to the hull as pressure
    // within the stage, so its reaction on the attached edge has to reach the body in the same stage, or the
    // exchange is one-sided (it drove the collar away in the tests).
    Ffl_.setZero();
    Mfl_.setZero();
    
    if(prm.structure!=2)
    return;
    
    for(size_t q=0; q<x_.size(); ++q)
    if(att_[q])
    {
        const Eigen::Vector3d F(nf_[3*q+0],nf_[3*q+1],nf_[3*q+2]);
        
        Ffl_ += F;
        Mfl_ += x_[q].cross(F);
    }
}

void coral_membrane::body_load(lexer *p, const Eigen::Vector3d &c, const Eigen::Matrix3d &R, double &X, double &Y, double &Z, double &K, double &M, double &N) const
{
    // load on the body at position c, orientation R. The flexible membrane is advanced once per time step; within
    // the step its load responds to the body motion q = (c - c^n, theta) through the impedance of the attached
    // edge (attach_response): F = F^n + J q. Held constant instead, the stiff top edge acts on the light collar
    // like a spring integrated with forward Euler, which grows in every step.
    X=Y=Z=K=M=N=0.0;
    
    if(!moving() || !body_)
    return;
    
    Eigen::Matrix<double,6,1> q;
    q.head<3>() = c - cbn_;
    
    const Eigen::Matrix3d dR = R*Rbn_.transpose();
    q(3) = 0.5*(dR(2,1) - dR(1,2));
    q(4) = 0.5*(dR(0,2) - dR(2,0));
    q(5) = 0.5*(dR(1,0) - dR(0,1));
    
    const Eigen::Matrix<double,6,1> dF = Jb_*q;
    
    const Eigen::Vector3d F  = Fb_ + Ffl_ + dF.head<3>();
    const Eigen::Vector3d Mo = Mb_ + Mfl_ + dF.tail<3>();
    const Eigen::Vector3d Mc = Mo - c.cross(F);
    
    X = F(0);
    Y = F(1);
    Z = F(2);
    K = Mc(0);
    M = Mc(1);
    N = Mc(2);
}

void coral_membrane::attach_response(lexer *p, double dt, const vector<Eigen::Matrix3d> *Cext)
{
    // Impedance of the flexible membrane at its attached edge: response of the load on the body to a body motion
    // over the next time step, from the same linearised backward-Euler system as advance_structure (one step dt,
    // porous-jump coupling included). For each generalised displacement q_k (3 translations, 3 rotations about
    // the centre of the body) the attached nodes move by d_a, the free nodes respond with A dv = B d_a/dt, and
    //   dF_a = (dt S + D)(dv_b - d_a/dt)        per edge at an attached node a
    // gives the column k of J = d(F, M_origin)/dq. Used by body_load in the RK stages of the 6DOF.
    Jb_.setZero();
    cbn_ = cb_;
    Rbn_ = Rb_;
    
    if(prm.structure!=2 || gm_.empty() || dt<=0.0)
    return;
    
    const size_t nn = x_.size();
    const int ng = gm_.size();
    const double rho = p->W1;
    const double h = dt;
    const bool twod = p->j_dir==0;
    
    vector<Eigen::Matrix3d> Cq(nn,Eigen::Matrix3d::Zero());
    
    // fluid response of the free nodes: given (strong coupling: local response of the layer fluid),
    // otherwise the implicit porous damper of advance_structure
    if(Cext!=nullptr)
    Cq = *Cext;
    
    else
    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    {
        const Eigen::Matrix3d P = tn_[t]*tn_[t].transpose();
        Cq[tri_[t][q]] += rho*ta_[t]/3.0*(prm.Rn*P + prm.Rt*(Eigen::Matrix3d::Identity() - P));
    }
    
    vector<int> gid(nn,-1);
    vector<Eigen::Matrix3d> Mg(ng,Eigen::Matrix3d::Zero());
    
    for(int g=0; g<ng; ++g)
    for(int q : gm_[g])
    {
        gid[q] = g;
        Mg[g] += mn_[q]*Eigen::Matrix3d::Identity() + h*Cq[q];
        
        if(!Ms_.empty())
        Mg[g] += Ms_[q];
    }
    
    typedef Eigen::Triplet<double> Trip;
    vector<Trip> trip;
    
    auto addblock = [&](int ga, int gb, const Eigen::Matrix3d &B)
    {
        for(int r=0; r<3; ++r)
        for(int c=0; c<3; ++c)
        if(!(twod && (r==1 || c==1)))
        trip.push_back(Trip(3*ga+r,3*gb+c,B(r,c)));
    };
    
    for(int g=0; g<ng; ++g)
    {
        addblock(g,g,Mg[g]);
        
        if(twod)
        trip.push_back(Trip(3*g+1,3*g+1,1.0));
    }
    
    // edge matrices B = dt (dt S + D)
    vector<Eigen::Matrix3d> Be(edge_.size(),Eigen::Matrix3d::Zero());
    
    for(size_t e=0; e<edge_.size(); ++e)
    {
        const int a = edge_[e][0], b = edge_[e][1];
        
        if(grp_[a]==grp_[b])
        continue;
        
        const Eigen::Vector3d dx = x_[b]-x_[a];
        const double L = dx.norm();
        
        if(L<1.0e-20)
        continue;
        
        const Eigen::Vector3d ev = dx/L;
        const Eigen::Matrix3d P = ev*ev.transpose();
        const double kef = L>L0_[e] ? ke_[e] : prm.compr*ke_[e];
        const double geo = L>L0_[e] ? 1.0 - L0_[e]/L : 0.0;
        
        Be[e] = h*h*kef*(P + geo*(Eigen::Matrix3d::Identity() - P)) + h*ce_[e]*P;
        
        const int ga = gid[a], gb = gid[b];
        
        if(ga>=0)
        addblock(ga,ga,Be[e]);
        
        if(gb>=0)
        addblock(gb,gb,Be[e]);
        
        if(ga>=0 && gb>=0)
        {
            addblock(ga,gb,-Be[e]);
            addblock(gb,ga,-Be[e]);
        }
    }
    
    Eigen::SparseMatrix<double> A(3*ng,3*ng);
    A.setFromTriplets(trip.begin(),trip.end());
    
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double> > solver;
    solver.compute(A);
    
    if(solver.info()!=Eigen::Success)
    return;
    
    for(int k=0; k<6; ++k)
    {
        if(twod && (k==1 || k==3 || k==5))
        continue;
        
        // velocity of the attached nodes for a unit generalised displacement over the step
        vector<Eigen::Vector3d> va(nn,Eigen::Vector3d::Zero());
        
        for(size_t q=0; q<nn; ++q)
        if(att_[q])
        {
            Eigen::Vector3d d = Eigen::Vector3d::Zero();
            
            if(k<3)
            d(k) = 1.0;
            else
            {
                Eigen::Vector3d w = Eigen::Vector3d::Zero();
                w(k-3) = 1.0;
                d = w.cross(x_[q] - cb_);
            }
            
            va[q] = d/h;
        }
        
        Eigen::VectorXd rhs = Eigen::VectorXd::Zero(3*ng);
        
        for(size_t e=0; e<edge_.size(); ++e)
        {
            const int a = edge_[e][0], b = edge_[e][1];
            const int ga = gid[a], gb = gid[b];
            
            if(ga>=0 && gb<0)
            rhs.segment<3>(3*ga) += Be[e]*va[b];
            
            if(gb>=0 && ga<0)
            rhs.segment<3>(3*gb) += Be[e]*va[a];
        }
        
        if(twod)
        for(int g=0; g<ng; ++g)
        rhs(3*g+1) = 0.0;
        
        const Eigen::VectorXd sol = solver.solve(rhs);
        
        // node velocities of the response
        vector<Eigen::Vector3d> dv(va);
        for(int g=0; g<ng; ++g)
        for(int q : gm_[g])
        dv[q] = sol.segment<3>(3*g);
        
        // load change on the attached nodes
        Eigen::Vector3d dF = Eigen::Vector3d::Zero(), dM = Eigen::Vector3d::Zero();
        
        for(size_t e=0; e<edge_.size(); ++e)
        {
            const int a = edge_[e][0], b = edge_[e][1];
            
            if(grp_[a]==grp_[b] || (!att_[a] && !att_[b]))
            continue;
            
            const Eigen::Vector3d fa = Be[e]/h*(dv[b] - dv[a]);
            
            if(att_[a])
            {
                dF += fa;
                dM += x_[a].cross(fa);
            }
            
            if(att_[b])
            {
                dF -= fa;
                dM -= x_[b].cross(fa);
            }
        }
        
        Jb_.block<3,1>(0,k) = dF;
        Jb_.block<3,1>(3,k) = dM;
    }
}

double coral_membrane::body_addedmass(lexer *p) const
{
    // added mass for the stabilised coupling to the floating body: 2 rho V_bag, the water of the bag below the still
    // water level. It moves with a rigid bag; a flexible bag carried along by its top edge passes its inertia to the
    // collar through the pressure under the pontoons (and the attached edge), a comparable outer mass is displaced.
    if(!moving() || !body_)
    return 0.0;
    
    if(prm.Mbody>=0.0)
    return prm.Mbody;
    
    // flexible: the inertia of the bag reaches the collar through its top edge, which is coupled implicitly
    // (attach_response); no added mass by default
    if(prm.structure==2)
    return 0.0;
    

    return 2.0*p->W1*Abag(p)*MAX(0.0, p->wd - zbag());
}
