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

#include"coral/structure/coral_beam_modes.h"
#include"coral/core/coral_model.h"
#include<Eigen/Eigenvalues>
#include<algorithm>
#include<array>
#include<cmath>
#include<map>
#include<stdexcept>

namespace coral
{

beam_modal_damping::beam_modal_damping(const model &m, const std::vector<beam_element*> &el, const std::vector<int> &held,
                                       const std::vector<double> &zeta, const std::string &name, double tip_mass, int tip, double beta)
    : name_(name), el_(el.begin(), el.end()), zeta_(zeta)
{
    auto fail = [&](const std::string &s) {throw std::runtime_error("coral::beam_modal_damping " + name_ + ": " + s);};
    if(el_.empty() || zeta_.empty()) fail("needs elements and at least one damping ratio");
    for(double z : zeta_)
        if(!(z >= 0.0 && z < 1.0)) fail("damping ratios between 0 and 1 needed");
    std::map<int,int> free;            // body -> its place among the free ones
    for(const beam_element *e : el_)
        for(int b : {e->body_a(), e->body_b()})
        {
            if(b < 0) continue;
            if(std::find(bodies_.begin(), bodies_.end(), b)==bodies_.end()) bodies_.push_back(b);
            if(std::find(held.begin(), held.end(), b)==held.end()) free.emplace(b, 0);
        }
    if(free.empty()) fail("no node of the chain is free");
    int nf = 0;
    for(auto &q : free) q.second = nf++;
    if(nf==(int)bodies_.size() && std::none_of(el_.begin(), el_.end(), [](const beam_element *e) {return e->body_a() < 0 || e->body_b() < 0;}))
        fail("the chain is held nowhere");
    const int N = 6*nf;
    MatX K = MatX::Zero(N, N), M = MatX::Zero(N, N);
    std::vector<Eigen::Matrix<double,7,12>> B(el_.size());
    std::vector<Eigen::Matrix<double,7,7>> k(el_.size());
    std::vector<std::array<int,2>> at(el_.size());
    for(size_t e=0; e<el_.size(); ++e)
    {
        B[e] = el_[e]->strain_matrix(m);
        for(int q=0; q<7; ++q) k[e].col(q) = el_[e]->local_forces(Eigen::Matrix<double,7,1>::Unit(q));
        const Eigen::Matrix<double,12,12> Ke = B[e].transpose()*k[e]*B[e];
        const int bd[2] = {el_[e]->body_a(), el_[e]->body_b()};
        for(int q=0; q<2; ++q)
        {
            const auto f = free.find(bd[q]);
            at[e][q] = f==free.end() ? -1 : f->second;
        }
        for(int i=0; i<2; ++i)
            for(int j=0; j<2; ++j)
                if(at[e][i] >= 0 && at[e][j] >= 0)
                    K.block<6,6>(6*at[e][i], 6*at[e][j]) += Ke.block<6,6>(6*i, 6*j);
        // the chain's own mass, not what else sits on its nodes
        double mh;
        Mat3 J;
        el_[e]->section().lumped(el_[e]->length0(), mh, J);
        Vec3 p[2];
        const Mat3 E = el_[e]->frame(m, p[0], p[1]);
        for(int q=0; q<2; ++q)
        {
            if(at[e][q] < 0) continue;
            const rigid_body &b = m.body(bd[q]);
            if((p[q] - b.x).norm() > 1.0e-6*el_[e]->length0()) fail("an element ends beside the node it is on");
            const Mat3 RE = b.R.transpose()*E;
            M.block<3,3>(6*at[e][q], 6*at[e][q]) += mh*Mat3::Identity();
            M.block<3,3>(6*at[e][q] + 3, 6*at[e][q] + 3) += RE*J*RE.transpose();
        }
    }
    if(tip_mass > 0.0)
    {
        const auto f = free.find(tip);
        if(f==free.end()) fail("the tip mass needs a free node");
        M.block<3,3>(6*f->second, 6*f->second) += tip_mass*Mat3::Identity();
    }
    const Eigen::GeneralizedSelfAdjointEigenSolver<MatX> es(0.5*(K + K.transpose()), M);
    if(es.info() != Eigen::Success || !(es.eigenvalues()(0) > 0.0)) fail("no vibration modes (nodes without mass or inertia, or a free chain)");
    if((int)zeta_.size() > N) fail("more damping ratios than modes");
    const int n = (int)zeta_.size();
    std::vector<double> w(n);
    for(int j=0; j<n; ++j)
    {
        w[j] = std::sqrt(es.eigenvalues()(j));
        freq_.push_back(w[j]/(2.0*M_PI));
    }
    beta_ = beta >= 0.0 ? beta : 2.0*zeta_[n-1]/w[n-1];
    for(int j=0; j<n; ++j)
    {
        const VecX phi = es.eigenvectors().col(j);        // phi^T M phi = 1, phi^T K phi = w^2
        c_.push_back((2.0*zeta_[j]/w[j] - beta_)/(w[j]*w[j]));
        std::vector<Eigen::Matrix<double,7,1>> s(el_.size());
        for(size_t e=0; e<el_.size(); ++e)
        {
            Eigen::Matrix<double,12,1> q = Eigen::Matrix<double,12,1>::Zero();
            for(int i=0; i<2; ++i)
                if(at[e][i] >= 0) q.segment<6>(6*i) = phi.segment<6>(6*at[e][i]);
            s[e] = k[e]*(B[e]*q);
        }
        s_.push_back(s);
    }
    for(size_t e=0; e<el.size(); ++e)
        el[e]->set_modal_damping(beta_, this, (int)e);
}

std::vector<double> beam_modal_damping::amplitudes(const model &m, std::vector<Eigen::Matrix<double,7,12>> *B) const
{
    std::vector<double> a(c_.size(), 0.0);
    for(size_t e=0; e<el_.size(); ++e)
    {
        const Eigen::Matrix<double,7,12> Be = el_[e]->strain_matrix(m);
        const Eigen::Matrix<double,7,1> dd = Be*el_[e]->rates(m);
        for(size_t j=0; j<c_.size(); ++j) a[j] += s_[j][e].dot(dd);
        if(B) (*B)[e] = Be;
    }
    for(size_t j=0; j<c_.size(); ++j) a[j] *= c_[j];
    return a;
}

Eigen::Matrix<double,7,1> beam_modal_damping::element_forces(const model &m, int e) const
{
    const std::vector<double> a = amplitudes(m, nullptr);
    Eigen::Matrix<double,7,1> f = Eigen::Matrix<double,7,1>::Zero();
    for(size_t j=0; j<c_.size(); ++j) f += a[j]*s_[j][e];
    return f;
}

void beam_modal_damping::eval(const model &m, double, VecX &f) const
{
    std::vector<Eigen::Matrix<double,7,12>> B(el_.size());
    const std::vector<double> a = amplitudes(m, &B);
    for(size_t e=0; e<el_.size(); ++e)
    {
        Eigen::Matrix<double,7,1> fl = Eigen::Matrix<double,7,1>::Zero();
        for(size_t j=0; j<c_.size(); ++j) fl += a[j]*s_[j][e];
        const Eigen::Matrix<double,12,1> g = -B[e].transpose()*fl;
        if(el_[e]->body_a() >= 0) f.segment<6>(6*el_[e]->body_a()) += g.head<6>();
        if(el_[e]->body_b() >= 0) f.segment<6>(6*el_[e]->body_b()) += g.tail<6>();
    }
}

void beam_modal_damping::tangent(const model &m, double, double, double cC, double, std::vector<triplet> &T) const
{
    if(cC==0.0) return;
    const int nb = (int)bodies_.size();
    MatX S = MatX::Zero(6*nb, (int)c_.size());          // the generalized forces of the modes' internal forces
    for(size_t e=0; e<el_.size(); ++e)
    {
        const Eigen::Matrix<double,7,12> Be = el_[e]->strain_matrix(m);
        const int bd[2] = {el_[e]->body_a(), el_[e]->body_b()};
        for(int i=0; i<2; ++i)
        {
            if(bd[i] < 0) continue;
            const int r = int(std::find(bodies_.begin(), bodies_.end(), bd[i]) - bodies_.begin());
            for(size_t j=0; j<c_.size(); ++j)
                S.block<6,1>(6*r, (int)j) += Be.block<7,6>(0, 6*i).transpose()*s_[j][e];
        }
    }
    MatX CS = S;
    for(size_t j=0; j<c_.size(); ++j) CS.col((int)j) *= -cC*c_[j];
    const MatX D = CS*S.transpose();
    for(int j=0; j<6*nb; ++j)
        for(int i=0; i<6*nb; ++i)
            if(D(i, j) != 0.0)
                T.emplace_back(6*bodies_[i/6] + i%6, 6*bodies_[j/6] + j%6, D(i, j));
}

}
