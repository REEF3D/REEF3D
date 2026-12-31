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

#include"coral/reef3d/coral_thin_wall.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_thinbody.h"
#include<mpi.h>
#include<algorithm>
#include<cmath>

// Iterated coupling of the sharp flexible membrane (membrane.dat 'mobility sharp', 'coupling iterated').
//
// Each node q stands for the vector area A_q n_q of a third of its triangles; moving with v it sweeps A_q n_q . v. The volumes
// swept go to the blocked links b as their wall fluxes: with the share g_b = |n_b . e_b| a_b of a link in the area of the fabric
// (a_b its face, n_b the normal at its closest point) and the weights w_bq of that point,
//     s_b a_b u_b = sum_q M_bq A_q n_q . (S v)_q ,     M_bq = g_b w_bq / sum_b' g_b' w_b'q ,
// s_b = +1 for a link that points out, S the smoothing of the geometry the fluid sees; in short u = N v. The columns of M add
// up to 1: the staircase displaces exactly the volume the fabric sweeps. The projection answers with the pressures, and the
// force f_b = link_work that belongs to u_b in its power balance is a pressure p_b = s_b f_b/a_b across the fabric. The
// nodes get
//     F = S^T (A_q n_q sum_b M_bq p_b) = N^T f ,
// the mean pressure at the node on its area: a uniform pressure gives exactly its force on the fabric, nothing sideways from
// the steps. And
//     F . v = f . u ,
// the power the fabric loses is what the water gains, and the added mass the water shows, N^T (..) N, is symmetric and not
// negative: the coupled step can not make energy. With the pressure jump given to the nodes in another way than the
// velocities are taken from them, slack fabric with next to no mass of its own ran away in still water.
// The cells at the fabric get their velocity normal to it from the wall, before the projection (nhflow_thinbody::wall_cells).
// The force for this is a pressure on the fabric as well, link_impulse, and goes to the nodes with p_b; without it the fabric
// got a tenth to a third of the force of a current.
// The sum of F is not quite the sum of the forces on the links, lf_ (in the output: the momentum the water loses): the
// pressures on the faces and the flanks of the steps go into the mean at a node. The rest is the drag of the steps, a full
// bag in a current has 0.70 of lf_ with 8 cells per diameter and 0.82 with 15.
// (The weights are spread to the neighbours, T, so that a node without a link of its own takes their pressure; at the free
// surface a node has the part of its area its links make up.)
//
// What the water does not see. Motions at the scale of the mesh are removed by the smoothing and by the links, the fluid
// shows no added mass for them. Real water does: a wall that moves with the wave number k carries 2 rho/k per area (both
// sides), 2 rho h/pi for the shortest wave 2h of a mesh of size h. This mass goes to the nodes, normal to the fabric
// (Ms_). It is what the grid leaves out of the water, goes to zero with it, and is small against the added mass of the
// motions the fluid resolves.
//
// The motion of the fabric in its own plane moves no water, and slack fabric slides about in it as it likes: with it in the
// unknowns the iterations chased it, 3 to 5 times as many. They run on P v, P = n_q n_q^T (seen).
//
// Robin matrix: C = m_r/dt A n n^T with m_r = couplingrobin x the added mass of the staggered scheme (addedmass); it drops
// out at convergence.

void coral_thin_wall::seen(vector<Eigen::Vector3d> &v)
{
    // the vector areas of the nodes, P, and the start of the iterations from the velocities v of the structure at the
    // present geometry, vit_ = P v, xdot_ = S P v. (2D: the nodes across the cell row, same_, move together and share them)
    const size_t nn = x_.size();
    
    av_.assign(nn,Eigen::Vector3d::Zero());
    
    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    av_[tri_[t][q]] += ta_[t]/3.0*tn_[t];
    
    if(!same_.empty())
    {
        vector<Eigen::Vector3d> s(nn,Eigen::Vector3d::Zero());
        vector<int> c(nn,0);
        
        for(size_t q=0; q<nn; ++q)
        {
            s[same_[q]] += av_[q];
            ++c[same_[q]];
        }
        
        for(size_t q=0; q<nn; ++q)
        av_[q] = s[same_[q]]/double(c[same_[q]]);
    }
    
    P_.resize(nn);
    vit_.resize(nn);
    
    for(size_t q=0; q<nn; ++q)
    {
        const double a = av_[q].squaredNorm();
        P_[q] = a>0.0 ? Eigen::Matrix3d(av_[q]*av_[q].transpose()/a) : Eigen::Matrix3d::Zero();
        vit_[q] = P_[q]*v[q];
    }
    
    xdot_ = vit_;
    smooth(xdot_,false);
}

void coral_thin_wall::spread(vector<double> &a, bool transposed) const
{
    // T: three passes of half its own value, half the mean of its neighbours (the links of a node come and go with the
    // steps; with one pass their number was in the wall velocities)
    vector<double> r(a.size());
    
    for(int it=0; it<3; ++it)
    {
        fill(r.begin(),r.end(),0.0);
        
        for(size_t q=0; q<a.size(); ++q)
        {
            const double w = nbr_[q].empty() ? 0.0 : 0.5/double(nbr_[q].size());
            
            r[q] += (nbr_[q].empty() ? 1.0 : 0.5)*a[q];
            
            for(int s : nbr_[q])
            if(transposed)
            r[s] += w*a[q];
            else
            r[q] += w*a[s];
        }
        
        a.swap(r);
    }
}

void coral_thin_wall::sharp_weights(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    neighbours();
    tb_->enable_linear(p);
    
    vector<double> D(x_.size(),0.0), A(x_.size());
    
    for(auto &b : blocked_)
    {
        b.a = tb_->link_area(p,d,b.dir,b.i,b.j,b.k);
        b.g = fabs(tn_[b.t](b.dir))*b.a;
        
        for(int q=0; q<3; ++q)
        D[tri_[b.t][q]] += b.w[q]*b.g;
        
        if(b.dir<2)
        {
            i=b.i; j=b.j; k=b.k;
            
            for(int r=0; r<3; ++r)
            tb_->gn[4*b.dir+r][IJK] = b.g*tn_[b.t](r);
            tb_->gn[4*b.dir+3][IJK] = b.g;
        }
    }
    
    MPI_Allreduce(MPI_IN_PLACE,D.data(),(int)D.size(),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    
    for(size_t q=0; q<A.size(); ++q)
    A[q] = av_[q].norm();
    
    spread(D,false);
    spread(A,false);
    
    // the links of a node under water make up its area within some 30 %; less: it is partly dry
    Aw_.resize(x_.size());
    for(size_t q=0; q<A.size(); ++q)
    Aw_[q] = D[q]>1.0e-3*A[q] ? MIN(1.0,D[q]/(0.7*A[q]))/D[q] : 0.0;
}

void coral_thin_wall::sharp_walls(lexer *p, const vector<Eigen::Vector3d> &v)
{
    vector<double> h(x_.size());
    
    for(size_t q=0; q<h.size(); ++q)
    h[q] = Aw_[q]*av_[q].dot(v[q]);
    
    spread(h,true);
    
    for(const auto &b : blocked_)
    {
        i=b.i; j=b.j; k=b.k;
        
        const double u = b.s*b.g/b.a*(b.w[0]*h[tri_[b.t][0]] + b.w[1]*h[tri_[b.t][1]] + b.w[2]*h[tri_[b.t][2]]);
        
        (b.dir==0 ? tb_->ux : (b.dir==1 ? tb_->uy : tb_->uz))[IJK] = u;
    }
}

void coral_thin_wall::sharp_loads(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    vector<double> N(x_.size(),0.0);
    lf_.setZero();
    
    for(const auto &b : blocked_)
    {
        const double im = tb_->link_impulse(p,b.dir,b.i,b.j,b.k);
        const double fc = tb_->link_push(p,b.dir,b.i,b.j,b.k);
        const double pr = b.s*(tb_->link_work(p,d,b.dir,b.i,b.j,b.k) + fc)/b.a + im;
        lf_(b.dir) += tb_->link_force(p,d,b.dir,b.i,b.j,b.k) + fc;
        lf_ += im*b.g*tn_[b.t];
        
        for(int q=0; q<3; ++q)
        N[tri_[b.t][q]] += b.w[q]*b.g*pr;
    }
    
    MPI_Allreduce(MPI_IN_PLACE,lf_.data(),3,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    MPI_Allreduce(MPI_IN_PLACE,N.data(),(int)N.size(),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    MPI_Bcast(N.data(),(int)N.size(),MPI_DOUBLE,0,pgc->mpi_comm);
    
    spread(N,false);
    
    vector<Eigen::Vector3d> F(x_.size());
    
    for(size_t q=0; q<F.size(); ++q)
    F[q] = Aw_[q]*N[q]*av_[q];
    
    smooth(F,true);
    
    nf_.resize(3*F.size());
    for(size_t q=0; q<F.size(); ++q)
    for(int r=0; r<3; ++r)
    nf_[3*q+r] = F[q](r);
}

void coral_thin_wall::smooth(vector<Eigen::Vector3d> &v, bool transposed) const
{
    // the passes of smooth_geometry: v_q <- (v_q + mean of its neighbours)/2 at the free nodes, or their transpose
    if(wp_.smooth<=0 || nbr_.empty())
    return;
    
    vector<Eigen::Vector3d> r(v.size());
    
    for(int it=0; it<wp_.smooth; ++it)
    {
        if(transposed)
        for(auto &x : r)
        x.setZero();
        
        for(size_t q=0; q<v.size(); ++q)
        {
            if(att_[q] || nbr_[q].empty())
            {
                if(transposed)
                r[q] += v[q];
                else
                r[q] = v[q];
                continue;
            }
            
            const double w = 0.5/double(nbr_[q].size());
            
            if(transposed)
            {
                r[q] += 0.5*v[q];
                for(int s : nbr_[q])
                r[s] += w*v[q];
            }
            else
            {
                r[q] = 0.5*v[q];
                for(int s : nbr_[q])
                r[q] += w*v[s];
            }
        }
        
        v.swap(r);
    }
}

void coral_thin_wall::sharp_robin(lexer *p, double h)
{
    // on the wet area, along the normal the iteration sees: a part of C in other directions would not vanish at convergence
    // and hold the fabric in its own plane
    Cr_.resize(x_.size());
    Ms_.resize(x_.size());
    
    // the water of the motions at the scale of the mesh, panel by panel: at a node in a fold the panels face different ways
    // and push water in all of them, where their vector area and with it the mass along n_q goes to zero
    for(size_t q=0; q<x_.size(); ++q)
    {
        const double w = Aw_[q]>0.0 ? av_[q].norm() : 0.0;
        Cr_[q] = wp_.robin/h*w*P_[q];
        Ms_[q].setZero();
    }
    
    for(size_t t=0; t<tri_.size(); ++t)
    {
        const Eigen::Matrix3d M = 2.0*p->W1*wp_.h/PI*ta_[t]/3.0*tn_[t]*tn_[t].transpose();
        
        for(int q=0; q<3; ++q)
        if(Aw_[tri_[t][q]]>0.0)
        Ms_[tri_[t][q]] += M;
    }
}
