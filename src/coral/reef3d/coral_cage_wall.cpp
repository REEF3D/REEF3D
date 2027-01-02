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

#include"coral/reef3d/coral_cage_wall.h"
#include"coral/aqua/coral_net.h"
#include"coral/io/coral_coupling.h"
#include"coral/io/coral_input.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include"nhflow_thinbody.h"
#include<mpi.h>
#include<cmath>
#include<iostream>
#include<stdexcept>

// ------------------------------------------------------------------ one wall

coral_cage_wall::coral_cage_wall(coral::coral_case &c, int spec) : c_(c), spec_(spec)
{
    const auto &w = c_.walls[spec_];
    name_ = w.s->part_name(w.part);
    node_ = w.s->wall_nodes(w.wall);
    tri_ = w.s->wall_triangles(w.wall);
}

void coral_cage_wall::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const auto &w = c_.walls[spec_];
    const size_t nn = node_.size(), nt = tri_.size();
    
    x_.resize(nn);
    xdot_.resize(nn);
    att_.resize(nn);
    
    for(size_t q=0; q<nn; ++q)
    {
        x0_.push_back(w.s->node_start(node_[q]) + c_.fluid_origin);
        att_[q] = !w.s->node_free(node_[q]);
    }
    
    x_ = x0_;
    tn_.resize(nt);
    tc_.resize(nt);
    ta_.resize(nt);
    update_geometry();
    tn0_ = tn_;
    edges();
    neighbours();
    cornerE_.assign(edge_.size(),0);
    cornerN_.assign(nn,0);
    
    double dmax, hmin, hhmax, A=0.0;
    cell_sizes(p,d,pgc,dmax,hmin,hhmax);
    delta = 1.5*dmax;
    rmap_ = MAX(delta, 1.01*dmax);
    hyst_ = 0.02*hmin;
    
    Eigen::Vector3d lo=x_[0], hi=x_[0];
    for(const auto &x : x_)
    {
        lo = lo.cwiseMin(x);
        hi = hi.cwiseMax(x);
    }
    for(double a : ta_)
    A += a;
    
    // Robin matrix: about half the added mass of the bag as a whole, 2 rho (half its width + its depth)
    const double H = MAX(p->wd - lo(2), dmax), L = MAX(0.5*MIN(hi(0)-lo(0),hi(1)-lo(1)), 0.25*H);
    
    wp_.link = 2;
    wp_.Rn = 1.0e5;
    wp_.smooth = 2;
    wp_.moving = true;
    wp_.work = true;
    wp_.h = sqrt(2.0*A/double(nt));
    wp_.robin = p->W1*(L + H);
    wp_.open = !w.closed;
    
    tb_ = d->thinbody;
    cell_centres(p);
    link_ini(p);
    nf_.assign(3*nn,0.0);
    G_.assign(nn,Eigen::Vector3d::Zero());
    G1_ = G_;
    L_ = L1_ = Eigen::Vector3d::Zero();
    
    if(p->mpirank==0)
    {
        cout<<"CORAL: "<<name_<<": "<<(w.closed ? "closed bag" : "open fabric")<<" as a wall of the water, "<<nn<<" nodes, "<<nt<<" triangles, elements of "
            <<wp_.h<<" m (cells "<<hmin<<" - "<<dmax<<" m)"<<endl;
        
        if(wp_.h<0.7*hhmax || wp_.h>2.5*hhmax)
        cout<<"CORAL: WARNING "<<name_<<": the elements should be about as large as the cells of the grid (0.7 to 2.5 times)"<<endl;
    }
}

void coral_cage_wall::place()
{
    const auto &w = c_.walls[spec_];
    
    for(size_t q=0; q<node_.size(); ++q)
    {
        x_[q] = w.s->position(c_.m,node_[q]) + c_.fluid_origin;
        xdot_[q] = w.s->velocity(c_.m,node_[q]);
    }
    
    smooth_geometry();
    update_geometry();
    
    vector<Eigen::Vector3d> v = fluidgeo_ ? vst_ : xdot_;
    fluidgeo_ = false;
    seen(v);
}

void coral_cage_wall::mobility(lexer *p, fdm_nhf *d, ghostcell *pgc, double a)
{
    build_map(p,d,pgc);
    link_mobility(p,d,pgc,a);
}

void coral_cage_wall::stage(lexer *p, int iter, double dt)
{
    if(iter==0)
    {
        for(auto &g : G_)
        g.setZero();
        L_.setZero();
    }
    
    sharp_robin(p,dt);
}

void coral_cage_wall::loads(lexer *p, fdm_nhf *d, ghostcell *pgc, double a, double c)
{
    sharp_loads(p,d,pgc);
    L1_ = a*(L_ + lf_);
    
    coral::net_system::wall_load l;
    
    for(size_t q=0; q<node_.size(); ++q)
    {
        G1_[q] = a*(G_[q] + Eigen::Vector3d(nf_[3*q],nf_[3*q+1],nf_[3*q+2]));
        l.f.push_back(G1_[q]/c);
    }
    
    l.C = Cr_;
    l.M = Ms_;
    l.v = vit_;
    c_.walls[spec_].s->set_wall_load(c_.walls[spec_].wall,l);
}

void coral_cage_wall::get(double *v) const
{
    for(size_t q=0; q<vit_.size(); ++q)
    Eigen::Map<Eigen::Vector3d>(v+3*q) = vit_[q];
}

void coral_cage_wall::set(const double *v)
{
    for(size_t q=0; q<vit_.size(); ++q)
    vit_[q] = Eigen::Vector3d(v[3*q],v[3*q+1],v[3*q+2]);
    
    xdot_ = vit_;
    smooth(xdot_,false);
}

void coral_cage_wall::model_velocity(double *v) const
{
    const auto &w = c_.walls[spec_];
    
    for(size_t q=0; q<node_.size(); ++q)
    Eigen::Map<Eigen::Vector3d>(v+3*q) = P_[q]*w.s->velocity(c_.m,node_[q]);
}

Eigen::Vector3d coral_cage_wall::force() const
{
    Eigen::Vector3d F = Eigen::Vector3d::Zero();
    for(const auto &f : G_)
    F += f;
    return F;
}

double coral_cage_wall::speed() const
{
    double v=0.0;
    for(const auto &u : vit_)
    v = MAX(v,u.norm());
    return v;
}

double coral_cage_wall::distance(double x, double y) const
{
    Eigen::Vector3d c = Eigen::Vector3d::Zero();
    for(const auto &q : x_)
    c += q/double(x_.size());
    return hypot(x-c(0),y-c(1));
}

// ------------------------------------------------------------------ all walls

coral_cage_walls::coral_cage_walls(coral::coral_case &c, coral::coupling &cp, std::function<void(double)> step_end)
                 : c_(c), cp_(cp), step_end_(std::move(step_end)), qn_(4,0.5,8,100,1.0e-2,false)
{
    for(size_t q=0; q<c_.walls.size(); ++q)
    w_.push_back(std::make_unique<coral_cage_wall>(c_,(int)q));
}

bool coral_cage_walls::ini(lexer *p, fdm_nhf *d, ghostcell *pgc, bool restart)
{
    const char *why = nullptr;
    
    if(p->A510!=2 && p->A510!=3)
    why = "the explicit Runge-Kutta schemes of NHFLOW (A 510 2 or 3)";
    else
    if(p->A520!=1)
    why = "the non-hydrostatic pressure (A 520 1)";
    else
    if(p->j_dir==0)
    why = "a three-dimensional grid";
    else
    if(p->G1>0 || p->geo_curv>0 || p->geo_mb>0)
    why = "one Cartesian grid (no G 1, no curvilinear or multi-block grid)";
    else
    if(p->X330>0 || d->thinbody!=nullptr)
    why = "a run without membranes (X 330) and sharp hulls (X 15 8, X 15 10)";
    else
    if(!c_.fluid_bodies.empty())
    why = "a run without fluid_body (the collar as a CORAL body or members)";
    
    if(why!=nullptr)
    throw std::runtime_error(string("bags and skirts with 'wall' need ") + why);
    
    if(p->B60>0 && p->A511==1 && p->mpirank==0)
    cout<<"CORAL: WARNING walls in a current with the HLL flux (A 511 1): the drag comes out too high, use HLLC (A 511 2)"<<endl;
    
    coral_thin_wall::grid_fields(p,d,true);
    d->thinbody = new nhflow_thinbody(p,d,pgc);
    d->wall = this;
    
    for(auto &w : w_)
    {
        w->ini(p,d,pgc);
        w->place();
        
        out_.push_back(nullptr);
        if(p->mpirank==0)
        {
            // (a restart: cut back to the checkpoint by coral_reef3d::ini)
            out_.back() = std::make_unique<std::ofstream>("./REEF3D_CORAL/coral_wall_" + w->name() + ".dat", restart ? std::ios::app : std::ios::out);
            if(!restart)
            *out_.back()<<"# "<<w->name()<<": force of the water on the fabric [N], level inside and outside [m] (means of the columns, from the still water level), water inside of all bags [m3], largest speed of the fabric normal to itself [m/s], projections per step, last residual, momentum per second that the water loses at the fabric [N]\n"
                        <<"# time Fx Fy Fz level level_out volume speed passes residual Lx Ly Lz"<<endl;
        }
    }
    
    links(p,d,pgc,p->dt);
    
    if(restart)
    return false;
    
    // the water inside: at rest (a potential-flow start passes through the bag), at its level
    bool changed = false;
    
    for(size_t w=0; w<w_.size(); ++w)
    {
        const auto &s = c_.walls[w_[w]->spec()];
        
        if(!s.closed)
        continue;
        
        LOOP
        if(p->wet[IJ]==1 && column(p,d,w,i,j) && !d->thinbody->below(p,i,j,k))
        {
            d->U[IJK]=d->V[IJK]=d->W[IJK]=0.0;
            d->UH[IJK]=d->VH[IJK]=d->WH[IJK]=0.0;
        }
        
        double A, eta;
        inside(p,d,pgc,w,A,eta);
        
        if(A<=0.0)
        throw std::runtime_error("bag " + w_[w]->name() + ": no column of the grid has its free surface inside (does its top reach out of the water, are its panels small enough?)");
        
        const double V = d->thinbody->inner_volume(p,d);
        const double up = s.head - (1.0-s.filling)*V/A;
        
        if(p->mpirank==0)
        cout<<"CORAL: "<<w_[w]->name()<<": "<<V<<" m3 of water inside at the outer level, water surface "<<A<<" m2, the inner level starts at "<<up<<" m"<<endl;
        
        if(up!=0.0)
        {
            SLICELOOP4
            if(p->wet[IJ]==1 && column(p,d,w,i,j))
            {
                if(d->eta(i,j) + up + d->depth(i,j) <= 0.0)
                throw std::runtime_error("bag " + w_[w]->name() + ": it starts empty (its level inside, " + std::to_string(up) + " m, lies below the bed)");
                
                d->eta(i,j) += up;
                d->eta_n(i,j) = d->eta(i,j);
                d->WL(i,j) = d->eta(i,j) + d->depth(i,j);
            }
            changed = true;
        }
    }
    
    pgc->gcsl_start4(p,d->eta,50);
    pgc->gcsl_start4(p,d->eta_n,50);
    pgc->gcsl_start4(p,d->WL,50);
    pgc->start4V(p,d->U,10);
    pgc->start4V(p,d->V,11);
    pgc->start4V(p,d->W,12);
    pgc->start4V(p,d->UH,14);
    pgc->start4V(p,d->VH,15);
    pgc->start4V(p,d->WH,16);
    
    return changed;
}

void coral_cage_walls::links(lexer *p, fdm_nhf *d, ghostcell *pgc, double a)
{
    coral_thin_wall::grid_links(p,d,pgc,[&]()
    {
        for(auto &w : w_)
        w->mobility(p,d,pgc,a);
    });
}

void coral_cage_walls::forcing(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    if(iter==0)
    {
        cs_ = 0.0;
        its_ = 0;
        res_ = 0.0;
    }
    
    for(auto &w : w_)
    w->place();
    
    links(p,d,pgc,alpha*p->dt);
    
    d->thinbody->side_change(p,d,UH,VH,WH,WL);
    d->thinbody->cut_forcing(p,d,UH,VH,WH,WL);
}

void coral_cage_walls::reforce(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    for(auto &w : w_)
    w->walls(p);
    
    d->thinbody->refresh(p,pgc);
    d->thinbody->cut_forcing(p,d,UH,VH,WH,WL);
}

bool coral_cage_walls::couple(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double alpha, slice &WL, int it)
{
    const int itmax = 50;
    // against the change of the velocities in the stage; absolute: what the Robin matrix leaves as a pressure, 0.01 Pa
    const double rtol = 0.05;
    double robin = 0.0;
    for(auto &w : w_)
    robin = MAX(robin, w->robin());
    
    if(it==0)
    {
        last_ = false;
        cs1_ = alpha*(cs_ + 1.0);
        
        for(auto &w : w_)
        w->stage(p,iter,cs1_*p->dt);
        
        qn_.begin(iter);
    }
    
    const double atol = 0.01*cs1_*p->dt/robin;
    
    for(auto &w : w_)
    w->loads(p,d,pgc,alpha,cs1_);
    
    cp_.wall_solve(p->simtime + cs1_*p->dt);
    
    int n=0;
    for(auto &w : w_)
    n += 3*w->n();
    
    Eigen::VectorXd xin(n), xout(n);
    n=0;
    for(auto &w : w_)
    {
        w->get(xin.data()+n);
        w->model_velocity(xout.data()+n);
        n += 3*w->n();
    }
    
    if(it==0)
    x0_ = xin;
    
    // against the change of the velocities in the stage (a small part of the velocities themselves)
    const double rn = (xout-xin).norm(), on = (xout-x0_).norm(), sn = sqrt(double(n));
    int conv = rn<=rtol*on + atol*sn;
    MPI_Allreduce(MPI_IN_PLACE,&conv,1,MPI_INT,MPI_MIN,pgc->mpi_comm);
    
    ++its_;
    
    if(!std::isfinite(rn))
    throw std::runtime_error("the velocities of the walls are not finite");
    
    // no agreement at the end: one more projection with the velocities of the best iterate, and the stage takes that
    if(it==0 || rn<rbest_)
    {
        rbest_ = rn;
        xbest_ = xin;
    }
    
    auto take = [&](const Eigen::VectorXd &x)
    {
        int m=0;
        for(auto &w : w_)
        {
            w->set(x.data()+m);
            m += 3*w->n();
        }
    };
    
    if(conv==0 && !last_ && it+1>=itmax && rn>1.01*rbest_)
    {
        last_ = true;
        take(xbest_);
        return false;
    }
    
    if(conv==1 || it+1>=itmax)
    {
        res_ = MAX(res_, rn/MAX(on,atol*sn));
        
        if(conv==0)
        {
            ++open_;
            
            if(p->mpirank==0 && (open_<=10 || open_%100==0))
            cout<<"CORAL: walls: not converged in "<<itmax<<" projections, |r|/|v| = "<<rn/MAX(on,1.0e-20)<<" (t = "<<p->simtime<<", "<<open_<<" times)"<<endl;
        }
        
        qn_.next(xin,xout);
        qn_.end();
        
        for(auto &w : w_)
        w->stage_end();
        
        cs_ = cs1_;
        return true;
    }
    
    // a residual far above the best one of this stage: the columns of earlier steps mislead, without them
    if(it>0 && rn>10.0*rbest_ && rn>atol*sn)
    qn_.restart();
    
    take(qn_.next(xin,xout));
    
    return false;
}

void coral_cage_walls::reaction(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, slice &WL, bool finalize)
{
    if(!finalize)
    return;
    
    cp_.wall_accept();
    
    ++steps_;
    passes_ += its_;
    
    // pumps
    for(size_t w=0; w<w_.size(); ++w)
    {
        const auto &s = c_.walls[w_[w]->spec()];
        const double t0 = p->simtime, t1 = t0 + p->dt, dt = MIN(t1,s.t1) - MAX(t0,s.t0);
        
        if(s.Q!=0.0 && dt>0.0)
        lower(p,d,pgc,w,-s.Q*dt);
    }
    
    output(p,d,pgc);
    step_end_(p->simtime + p->dt);
}

bool coral_cage_walls::column(lexer *p, fdm_nhf *d, int w, int i, int j) const
{
    if(!d->thinbody->inside_column(i,j))
    return false;
    
    // several bags: the nearest one
    if(w_.size()==1)
    return true;
    
    double best=1.0e20;
    int b=-1;
    
    for(size_t q=0; q<w_.size(); ++q)
    {
        const double r = w_[q]->distance(p->XP[IP],p->YP[JP]);
        if(c_.walls[w_[q]->spec()].closed && r<best)
        {
            best = r;
            b = q;
        }
    }
    
    return b==w;
}

void coral_cage_walls::inside(lexer *p, fdm_nhf *d, ghostcell *pgc, int w, double &A, double &eta) const
{
    double s[2] = {0.0,0.0};
    
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    if(p->flagslice4[IJ]>0 && p->wet[IJ]==1 && column(p,d,w,i,j))
    {
        s[0] += p->DXN[IP]*p->DYN[JP];
        s[1] += p->DXN[IP]*p->DYN[JP]*d->eta(i,j);
    }
    
    MPI_Allreduce(MPI_IN_PLACE,s,2,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    A = s[0];
    eta = A>0.0 ? s[1]/A : 0.0;
}

void coral_cage_walls::lower(lexer *p, fdm_nhf *d, ghostcell *pgc, int w, double dV)
{
    // water taken out at the surface inside, the velocities of the columns stay
    double A, eta;
    inside(p,d,pgc,w,A,eta);
    
    if(A<=0.0)
    return;
    
    const double de = dV/A;
    
    SLICELOOP4
    if(p->wet[IJ]==1 && column(p,d,w,i,j))
    {
        const double f = (d->WL(i,j) - de)/d->WL(i,j);
        
        d->WL(i,j) -= de;
        d->eta(i,j) -= de;
        
        KLOOP
        {
        d->UH[IJK] *= f;
        d->VH[IJK] *= f;
        d->WH[IJK] *= f;
        }
    }
    
    pgc->gcsl_start4(p,d->WL,50);
    pgc->gcsl_start4(p,d->eta,50);
    pgc->start4V(p,d->UH,14);
    pgc->start4V(p,d->VH,15);
    pgc->start4V(p,d->WH,16);
}

void coral_cage_walls::output(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double V = d->thinbody->inner_volume(p,d);
    double o[2] = {0.0,0.0};
    
    SLICELOOP4
    if(p->wet[IJ]==1 && !d->thinbody->inside_column(i,j))
    {
        o[0] += p->DXN[IP]*p->DYN[JP];
        o[1] += p->DXN[IP]*p->DYN[JP]*d->eta(i,j);
    }
    
    MPI_Allreduce(MPI_IN_PLACE,o,2,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    const double eta0 = o[0]>0.0 ? o[1]/o[0] : 0.0;
    
    for(size_t w=0; w<w_.size(); ++w)
    {
        double A, eta;
        inside(p,d,pgc,w,A,eta);
        
        if(p->mpirank==0)
        {
            const Eigen::Vector3d F = w_[w]->force(), L = w_[w]->links();
            *out_[w]<<p->simtime + p->dt<<" "<<F(0)<<" "<<F(1)<<" "<<F(2)<<" "<<eta<<" "<<eta0<<" "<<V<<" "<<w_[w]->speed()<<" "<<its_<<" "<<res_<<" "<<L(0)<<" "<<L(1)<<" "<<L(2)<<"\n";
            
            if(p->count%10==0)
            out_[w]->flush();
        }
    }
    
    if(p->mpirank==0 && p->count%p->P12==0)
    cout<<"CORAL: walls: "<<its_<<" projections in the step ("<<double(passes_)/double(steps_)<<" on average)"<<endl;
}

void coral_cage_wall::ckpt_sizes(double *v, bool restore)
{
    double *a[nsize] = {&delta,&rmap_,&hyst_,&wp_.robin};
    
    for(int q=0; q<nsize; ++q)
    if(restore)
    *a[q] = v[q];
    else
    v[q] = *a[q];
}

void coral_cage_walls::ckpt_state(vector<double> &v) const
{
    qn_.save_state(v);
    
    for(auto &w : w_)
    {
        double a[coral_cage_wall::nsize];
        w->ckpt_sizes(a,false);
        v.insert(v.end(),a,a+coral_cage_wall::nsize);
    }
    
    for(double a : {res_, (double)open_, (double)steps_, (double)passes_})
    v.push_back(a);
}

bool coral_cage_walls::ckpt_restore(const vector<double> &v)
{
    const size_t m = 4 + coral_cage_wall::nsize*w_.size();
    
    if(v.size()<m || !qn_.load_state(vector<double>(v.begin(),v.end()-m)))
    return false;
    
    vector<double> b(v.end()-m,v.end());
    
    for(size_t w=0; w<w_.size(); ++w)
    w_[w]->ckpt_sizes(b.data()+coral_cage_wall::nsize*w,true);
    
    const double *a = b.data() + b.size() - 4;
    res_ = a[0];
    open_ = (int)a[1];
    steps_ = (long)a[2];
    passes_ = (long)a[3];
    
    return true;
}

void coral_cage_walls::ckpt_fields(lexer *p, const std::function<void(const char*,char,double*)> &field, bool restore)
{
    for(auto &w : w_)
    w->ckpt_fields(p,field,restore);
}
