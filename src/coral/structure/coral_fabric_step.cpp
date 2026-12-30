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

#include"coral/structure/coral_fabric_step.h"
#include<algorithm>
#include<cmath>

Eigen::VectorXd coral_fabric_step::residual(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &b0, double h, const Eigen::VectorXd &v) const
{
    Eigen::VectorXd g = b0 - A0*v;
    
    for(const auto &s : springs)
    {
        const Eigen::Vector3d va = s.a>=0 ? Eigen::Vector3d(v.segment<3>(3*s.a)) : s.va;
        const Eigen::Vector3d vb = s.b>=0 ? Eigen::Vector3d(v.segment<3>(3*s.b)) : s.vb;
        const Eigen::Vector3d dx = s.xb - s.xa + h*(vb - va);
        const double L = dx.norm();
        
        if(L<1.0e-20)
        continue;
        
        Eigen::Vector3d f = h*(L>s.L0 ? 1.0 : compression)*s.k*(L - s.L0)/L*dx;
        
        if(twod)
        f(1) = 0.0;
        
        if(s.a>=0)
        g.segment<3>(3*s.a) += f;
        
        if(s.b>=0)
        g.segment<3>(3*s.b) -= f;
    }
    
    for(const auto &f : floors)
    g(3*f.a+2) += h*f.k*std::max(0.0, f.zf - f.z - h*v(3*f.a+2));
    
    return g;
}

void coral_fabric_step::tangent(double h, const Eigen::VectorXd &v)
{
    // h^2 K at v, K the stiffness of the springs without its negative part, and of the floor
    B_.resize(springs.size());
    
    for(size_t q=0; q<springs.size(); ++q)
    {
        const spring &s = springs[q];
        const Eigen::Vector3d va = s.a>=0 ? Eigen::Vector3d(v.segment<3>(3*s.a)) : s.va;
        const Eigen::Vector3d vb = s.b>=0 ? Eigen::Vector3d(v.segment<3>(3*s.b)) : s.vb;
        const Eigen::Vector3d dx = s.xb - s.xa + h*(vb - va);
        const double L = dx.norm();
        
        B_[q].setZero();
        
        if(L>1.0e-20)
        {
            const Eigen::Matrix3d P = dx*dx.transpose()/(L*L);
            const double k = h*h*(L>s.L0 ? 1.0 : compression)*s.k;
            B_[q] = k*(P + std::max(0.0,1.0 - s.L0/L)*(Eigen::Matrix3d::Identity() - P));
        }
        
        if(twod)
        {
            B_[q].row(1).setZero();
            B_[q].col(1).setZero();
        }
    }
    
    kf_.assign(v.size()/3,0.0);
    
    for(const auto &f : floors)
    if(f.zf - f.z - h*v(3*f.a+2) > 0.0)
    kf_[f.a] += h*h*f.k;
}

void coral_fabric_step::product(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &x, Eigen::VectorXd &y) const
{
    // (A0 + h^2 K) x
    y.noalias() = A0*x;
    
    for(size_t q=0; q<springs.size(); ++q)
    {
        const spring &s = springs[q];
        Eigen::Vector3d d = Eigen::Vector3d::Zero();
        
        if(s.a>=0)
        d += x.segment<3>(3*s.a);
        
        if(s.b>=0)
        d -= x.segment<3>(3*s.b);
        
        const Eigen::Vector3d f = B_[q]*d;
        
        if(s.a>=0)
        y.segment<3>(3*s.a) += f;
        
        if(s.b>=0)
        y.segment<3>(3*s.b) -= f;
    }
    
    for(size_t q=0; q<kf_.size(); ++q)
    y(3*q+2) += kf_[q]*x(3*q+2);
}

bool coral_fabric_step::factorise(const Eigen::SparseMatrix<double> &A0)
{
    // the same entries in the same order every time (a place for the floor at every node): the pattern is kept
    typedef Eigen::Triplet<double> trip;
    std::vector<trip> &t = t_;
    t.clear();
    t.reserve(A0.nonZeros() + 36*springs.size() + kf_.size());
    
    if((long)weak_.size()!=A0.nonZeros() || nspr_!=springs.size())
    weak_couplings(A0);
    
    size_t e=0;
    for(int k=0; k<A0.outerSize(); ++k)
    for(Eigen::SparseMatrix<double>::InnerIterator it(A0,k); it; ++it)
    if(weak_[e++])
    t.push_back(trip(k,k,std::fabs(it.value())));
    else
    t.push_back(trip((int)it.row(),(int)it.col(),it.value()));
    
    auto add = [&](int a, int b, const Eigen::Matrix3d &B, double f)
    {
        for(int r=0; r<3; ++r)
        for(int c=0; c<3; ++c)
        t.push_back(trip(3*a+r,3*b+c,f*B(r,c)));
    };
    
    for(size_t q=0; q<springs.size(); ++q)
    {
        const spring &s = springs[q];
        
        if(s.a>=0)
        add(s.a,s.a,B_[q],1.0);
        
        if(s.b>=0)
        add(s.b,s.b,B_[q],1.0);
        
        if(s.a>=0 && s.b>=0)
        {
            add(s.a,s.b,B_[q],-1.0);
            add(s.b,s.a,B_[q],-1.0);
        }
    }
    
    for(size_t q=0; q<kf_.size(); ++q)
    t.push_back(trip(3*(int)q+2,3*(int)q+2,kf_[q]));
    
    ++nfac_;
    n_ = A0.rows();
    
    return factorise_entries();
}

bool coral_fabric_step::factorise_entries()
{
    ill_ = false;
    
    return lu_.compute((int)n_,t_) || factorise_ldlt();
}

void coral_fabric_step::weak_couplings(const Eigen::SparseMatrix<double> &A0)
{
    // the hinges couple the two nodes across an edge, which no spring joins: with them the factors have several times the
    // entries. Where they are weak against the diagonals the factors go without them (their size on the diagonal instead),
    // the conjugate gradients see them
    Eigen::VectorXd D = A0.diagonal();
    std::vector<std::pair<int,int> > j;
    
    for(size_t q=0; q<springs.size(); ++q)
    {
        const spring &s = springs[q];
        
        for(int n : {s.a,s.b})
        if(n>=0)
        D.segment<3>(3*n) += B_[q].diagonal();
        
        if(s.a>=0 && s.b>=0)
        j.push_back({std::min(s.a,s.b),std::max(s.a,s.b)});
    }
    
    std::sort(j.begin(),j.end());
    
    weak_.clear();
    nspr_ = springs.size();
    
    for(int k=0; k<A0.outerSize(); ++k)
    for(Eigen::SparseMatrix<double>::InnerIterator it(A0,k); it; ++it)
    {
        const int a = std::min((int)it.row()/3,k/3), b = std::max((int)it.row()/3,k/3);
        
        weak_.push_back(a!=b && it.value()*it.value() < 1.0e-2*D(it.row())*D(k) && !std::binary_search(j.begin(),j.end(),std::make_pair(a,b)));
    }
}

bool coral_fabric_step::factorise_ldlt()
{
    // an ill-conditioned matrix (lu_ does not reach its residual)
    Eigen::SparseMatrix<double> A(n_,n_);
    A.setFromTriplets(t_.begin(),t_.end());
    ldlt_.compute(A);
    ill_ = true;
    
    return ldlt_.info()==Eigen::Success;
}

bool coral_fabric_step::back(const Eigen::VectorXd &g, Eigen::VectorXd &dv)
{
    if(!ill_)
    {
        if(lu_.solve(g,dv))
        return true;
        
        if(!g.allFinite() || !factorise_ldlt())
        return false;
    }
    
    dv = ldlt_.solve(g);
    return true;
}

bool coral_fabric_step::direction(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &g, bool fresh, Eigen::VectorXd &dv)
{
    // Newton's direction at the present tangent: conjugate gradients with the factors in front, the old ones as long as a few
    // iterations do. Every iterate leads downhill, so one that is not at the end yet does no harm
    dv = Eigen::VectorXd::Zero(g.size());
    Eigen::VectorXd r = g, z, p, q;
    double end = -1.0;
    
    for(int pass=(fresh ? 1 : 0); pass<2; ++pass)
    {
        if(pass==1 && !fresh && !factorise(A0))
        return false;
        
        if(!back(r,z))
        return false;
        
        p = z;
        double rz = r.dot(z);
        
        if(!std::isfinite(rz))
        return false;
        
        // a hundredth of the energy it started with
        end = std::max(end,1.0e-2*rz);
        
        for(int it=0; it<(pass==1 ? 4 : 1)*cgmax; ++it)
        {
            product(A0,p,q);
            const double pq = p.dot(q);
            
            if(!(rz>0.0) || !(pq>0.0))
            return true;
            
            const double al = rz/pq;
            dv += al*p;
            r -= al*q;
            
            if(!back(r,z))
            return false;
            
            const double rn = r.dot(z);
            
            if(rn <= end)
            return true;
            
            p = z + rn/rz*p;
            rz = rn;
        }
    }
    
    return true;
}

bool coral_fabric_step::solve(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &b0, const Eigen::VectorXd &vn, double h, Eigen::VectorXd &v, bool guess)
{
    const double sn = std::sqrt(double(std::max<Eigen::Index>(1,b0.size())));
    
    its_ = 0;
    conv_ = false;
    
    // without a guess: the nodes go on with their velocities at the start of the step
    if(!guess || v.size()!=b0.size())
    v = vn;
    
    if(!v.allFinite() || !b0.allFinite())
    return false;
    
    tangent(h,v);
    
    bool fresh = nfac_==0 || n_!=b0.size();
    
    if(fresh && !factorise(A0))
    return false;
    
    Eigen::VectorXd g = residual(A0,b0,h,v), dv;
    
    while(its_<itmax)
    {
        ++its_;
        
        if(!direction(A0,g,fresh,dv))
        return false;
        
        fresh = false;
        const double p0 = g.dot(dv);        // the slope of the energy is -p0
        
        if(!std::isfinite(p0))
        return false;
        
        // line search along dv: the slope at the end of the step, a node pulled past its slack edges has it high above zero
        double s = 1.0, lo = 0.0, plo = p0;
        Eigen::VectorXd vs = v + dv, gs = residual(A0,b0,h,vs);
        double ps = gs.dot(dv);
        
        if(ps < -0.5*p0)
        {
            double hi = 1.0, phi = ps;
            
            for(int q=0; q<20; ++q)
            {
                s = lo + (hi-lo)*std::min(0.9,std::max(0.1,plo/(plo-phi)));
                vs = v + s*dv;
                gs = residual(A0,b0,h,vs);
                ps = gs.dot(dv);
                
                if(std::fabs(ps)<=0.5*p0)
                break;
                
                if(ps>0.0)
                {
                    lo = s;
                    plo = ps;
                }
                else
                {
                    hi = s;
                    phi = ps;
                }
            }
        }
        
        v.swap(vs);
        g.swap(gs);
        
        if(dv.norm() <= rtol*(v-vn).norm() + atol*sn)
        {
            conv_ = true;
            break;
        }
        
        tangent(h,v);
    }
    
    return v.allFinite();
}

void coral_fabric_step::save_state(std::vector<double> &s) const
{
    s.assign({(double)nfac_, (double)its_, conv_ ? 1.0 : 0.0, ill_ ? 1.0 : 0.0, (double)n_, (double)nspr_, (double)t_.size(), (double)weak_.size()});
    
    for(const auto &e : t_)
    {
        s.push_back(e.row());
        s.push_back(e.col());
        s.push_back(e.value());
    }
    
    s.insert(s.end(),weak_.begin(),weak_.end());
}

bool coral_fabric_step::load_state(const std::vector<double> &s)
{
    if(s.size()<8 || s.size()!=8 + 3*(size_t)s[6] + (size_t)s[7])
    return false;
    
    nfac_ = (int)s[0];
    its_ = (int)s[1];
    conv_ = s[2]>0.5;
    n_ = (Eigen::Index)s[4];
    nspr_ = (size_t)s[5];
    
    size_t k=8;
    t_.clear();
    
    for(size_t q=0; q<(size_t)s[6]; ++q, k+=3)
    t_.push_back(Eigen::Triplet<double>((int)s[k],(int)s[k+1],s[k+2]));
    
    weak_.assign(s.begin()+k,s.end());
    
    if(nfac_==0 || t_.empty())
    return true;
    
    return factorise_entries() && (s[3]<0.5 || ill_ || factorise_ldlt());
}
