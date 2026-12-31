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

#include"coral/reef3d/coral_sixdof_net.h"
#include"coral/reef3d/coral_fluid_sampler.h"
#include"coral/aqua/coral_hung.h"
#include"ghostcell.h"
#include"lagoon_nets.h"
#include"lexer.h"
#include"momentum_sink.h"
#include"output_folder.h"
#include"reefckpt.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<iostream>
#include<stdexcept>
#include<string>

namespace
{
    using coral::net_mesh;
    using coral::Vec3;

    // all ranks come here with the same message
    [[noreturn]] void stop(lexer *p, ghostcell *pgc, const std::string &what)
    {
        if(p->mpirank == 0)
            std::cout<<std::endl<<"!!! X 320: "<<what<<" !!!"<<std::endl<<std::endl;
        pgc->final(true);
        exit(1);
    }

    // the numbers of X 321, X 322 and X 323 of net n: what is wrong with them, empty if nothing is
    std::string wrong(lexer *p, int n)
    {
        const std::string net = "net " + std::to_string(n + 1) + ": ";
        auto positive = [](double x) {return std::isfinite(x) && x > 0.0;};
        if(!positive(p->X321_Sn[n]) || p->X321_Sn[n] >= 1.0) return net + "the solidity (X 321) must lie between 0 and 1";
        if(!positive(p->X321_d[n]) || !positive(p->X321_lambda[n]) || p->X321_lambda[n] <= p->X321_d[n])
            return net + "the twine diameter (X 321) must be > 0 and smaller than the bar length";
        if(!positive(p->X321_rho[n])) return net + "the density of the twine (X 321) must be > 0";
        if(p->X321_nd[n] < 1 || p->X321_nl[n] < 1 || p->X321_nd[n] > 1.0e4 || p->X321_nl[n] > 1.0e4) return net + "the numbers of meshes (X 321) must lie between 1 and 10000";
        if(p->X320_type[n] != 3 && p->X320_type[n] != 13 && p->X321_nd[n] < 3) return net + "at least 3 meshes around the net (X 321)";
        if(!positive(p->X322_D[n]) || !positive(p->X322_L[n])) return net + "diameter and height (X 322) must be > 0";
        for(double x : {p->X322_x0[n], p->X322_y0[n], p->X322_z0[n], p->X322_phi[n], p->X322_theta[n], p->X322_psi[n]})
            if(!std::isfinite(x)) return net + "its place and angles (X 322) must be finite numbers";
        for(double x : {p->X323_m, p->X323_d, p->X323_l})
            if(!std::isfinite(x) || x < 0.0) return "mass, diameter and length of the sinkers (X 323) must not be negative";
        return "";
    }

    // the nets of one entry of ctrl.txt, with the rotation of X 322 about the point (x, y, z)
    std::vector<net_mesh> meshes(lexer *p, int n)
    {
        const int type = p->X320_type[n], nd = std::max(1, (int)p->X321_nd[n]), nl = std::max(1, (int)p->X321_nl[n]);
        const double D = p->X322_D[n], L = p->X322_L[n], d2r = M_PI/180.0;
        const double a = p->X322_phi[n]*d2r, b = p->X322_theta[n]*d2r, c = p->X322_psi[n]*d2r;
        std::vector<net_mesh> m;
        Vec3 shift(p->X322_x0[n], p->X322_y0[n], p->X322_z0[n]);
        const Vec3 zero = Vec3::Zero();
        if(type == 3 || type == 13)
        {
            m.push_back(net_mesh::sheet(Vec3(0.0, 0.0, L), Vec3(0.0, D, 0.0), Vec3(0.0, 0.0, -L), nd, nl));
            shift(1) -= 0.5*D;
        }
        else if(type == 14)
            m.push_back(net_mesh::circular(zero, 0.5*D + 0.1, 0.1, L, 0.0, 0.0, nd, nl, 0));
        else
            m.push_back(net_mesh::circular(zero, 0.5*D, 0.5*D, L, 0.0, 0.0, nd, nl, 0));
        if(type >= 4 && type <= 10)
        {
            const double h = 0.064, r = 0.5*D, r2 = 0.04;
            m.push_back(net_mesh::circular(zero, r, r2, 0.0, -h, 0.0, nd, 1, 0));
            for(int k=0; k<3; ++k)
            {
                const Vec3 e(std::cos(M_PI + 2.0*M_PI*k/3.0), std::sin(M_PI + 2.0*M_PI*k/3.0), 0.0);
                m.push_back(net_mesh::sheet(r2/3.0*e + Vec3(0.0, 0.0, L), (r - r2/3.0)*e, Vec3(0.0, 0.0, -L), 2, nl));
            }
        }
        coral::Mat3 R;
        R << std::cos(c)*std::cos(b), std::cos(b)*std::sin(c), -std::sin(b),
             std::cos(c)*std::sin(a)*std::sin(b) - std::cos(a)*std::sin(c), std::cos(a)*std::cos(c) + std::sin(a)*std::sin(c)*std::sin(b), std::cos(b)*std::sin(a),
             std::sin(a)*std::sin(c) + std::cos(a)*std::cos(c)*std::sin(b), std::cos(a)*std::sin(c)*std::sin(b) - std::cos(c)*std::sin(a), std::cos(a)*std::cos(b);
        for(net_mesh &q : m)
            for(Vec3 &x : q.x)
                x = R*x + shift;
        return m;
    }
}

std::vector<std::unique_ptr<coral_sixdof_net>> coral_sixdof_net::create(lexer *p, ghostcell *pgc)
{
    std::vector<std::unique_ptr<coral_sixdof_net>> v;
    if(p->X320 == 0)
        return v;
    pgc->bcast_int(&p->net_count, 1);
    if(p->mpirank != 0 && p->X320_type == nullptr)
        p->X320_type = new int[p->net_count];
    for(int n=0; n<p->net_count; ++n)
    {
        pgc->bcast_int(&p->X320_type[n], 1);
        const int t = p->X320_type[n];
        if(t < 2 || t == 11 || t > 14)
        {
            if(p->mpirank == 0)
                std::cout<<"X 320 "<<t<<": no such net (2, 3, 4, 12, 13, 14); a net bag is a box or a circular net in coral.txt (Z 40 1)"<<std::endl;
            pgc->final(true);
            exit(1);
        }
        const std::string w = wrong(p, n);
        if(!w.empty()) stop(p, pgc, w);
        try {v.emplace_back(new coral_sixdof_net(p, n));}
        catch(const std::exception &e) {stop(p, pgc, e.what());}
        v.back()->pgc_ = pgc;
    }
    if(p->mpirank == 0 && !v.empty())
        std::cout<<"X 320: "<<v.size()<<" net"<<(v.size() > 1 ? "s" : "")<<" on the net element of REEF3D::CORAL, screen force "
                 <<(p->X328 == 2 ? "of the towing tests" : "of Kristiansen and Faltinsen (2012)")<<std::endl;
    if(p->mpirank == 0 && (p->X325_relX > 0.0 || p->X325_relY > 0.0 || p->X325_relZ > 0.0))
        std::cout<<"X 320: the damping of the knots of X 325 is not used any more"<<std::endl;
    return v;
}

coral_sixdof_net::~coral_sixdof_net() = default;

coral_sixdof_net::coral_sixdof_net(lexer *p, int n) : n_(n), o_(0.0, 0.0, p->F60 > -1.0e19 ? p->F60 : 0.0), sink_(std::make_unique<momentum_sink>())
{
    F_.setZero();
    const int type = p->X320_type[n];
    const bool flexible = type > 10;
    // a single-phase run is often made without gravity (W 22 0: the pressure then lacks the hydrostatic part only); the net and
    // its sinkers keep their weight in water
    const double gw = std::sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22), g = gw > 0.0 ? gw : 9.81;
    h_ = std::make_unique<coral::hung_system>(p->W1, g, "net " + std::to_string(n));
    coral::net_system &s = h_->net();
    s.nu = p->W2;

    coral::net_props q;
    q.screen.Sn = p->X321_Sn[n];
    q.screen.d = p->X321_d[n];
    q.screen.lift = p->X328 == 0 ? coral::screen_lift::high : coral::screen_lift::kristiansen;
    if(p->X328 == 2) q.screen.law = coral::screen_law::towed;
    q.l = p->X321_lambda[n];
    q.rho_twine = p->X321_rho[n];
    // the elastic law of the earlier dynamic nets, T = 1160 e + 37300 e^2 [N] of one twine (Lader & Fredheim 2006)
    q.EA = 1160.0;
    q.k2 = 37300.0/1160.0;

    int part = 0;
    for(net_mesh m : meshes(p, n))
    {
        for(Vec3 &x : m.x) x -= o_;
        int n0 = 0;
        s.add_net(m, q, "net" + std::to_string(n) + (part > 0 ? "_" + std::to_string(part) : ""), &n0);
        if(part == 0)
            for(int k : m.top) top_.push_back(n0 + k);
        if(flexible)
        {
            for(int k : m.top) h_->support(n0 + k);
            // the sinkers: one body on the lower edge, shared by its nodes
            if(p->X323_m > 0.0)
                for(int k : m.bottom)
                {
                    const double nb = (double)m.bottom.size();
                    coral::weight_props w;
                    w.mass = p->X323_m/nb;
                    w.volume = 0.25*M_PI*p->X323_d*p->X323_d*p->X323_l/nb;
                    w.CdA = 1.1*p->X323_d*p->X323_l/nb;
                    w.Ca = 1.0;
                    w.height = p->X323_d;
                    s.add_weight(n0 + k, w);
                }
        }
        else
            for(int k=0; k<(int)m.x.size(); ++k) h_->support(n0 + k);
        ++part;
    }
    for(int k : h_->supports()) x0_.push_back(s.node_start(k) + o_);
    for(int k=0; k<p->X324; ++k)
        probe_.push_back(s.find_node(Vec3(p->X324_x[k], p->X324_y[k], p->X324_z[k]) - o_, 1.0e10));
    h_->start(p->simtime, false);
    s.set_two_way(true, p->DXM);
    open_logs(p);
}

void coral_sixdof_net::sample(lexer *, ghostcell *pgc, coral_fluid_sampler &w, double t)
{
    std::vector<Vec3> x;
    h_->fluid().collect(h_->mbs(), x, t);
    for(Vec3 &q : x) q += o_;
    coral_fluid_sample f;
    coral_sample_fluid(w, pgc, x, f);
    for(double &e : f.eta) e -= o_(2);
    h_->fluid().add_sample(t, f.u, f.eta, f.in);
}

void coral_sixdof_net::step(lexer *p, ghostcell *pgc, coral_fluid_sampler &w, const Eigen::Matrix3d &R)
{
    const Vec3 c(p->xg, p->yg, p->zg);
    begin(p, pgc, w, c, R);
    trial(p, c, R);
    finish(p);
}

std::vector<Vec3> coral_sixdof_net::places(const Vec3 &c, const Eigen::Matrix3d &R) const
{
    std::vector<Vec3> x(s_.size());
    for(size_t k=0; k<x.size(); ++k) x[k] = c + R*s_[k] - o_;
    return x;
}

void coral_sixdof_net::begin(lexer *p, ghostcell *pgc, coral_fluid_sampler &w, const Vec3 &c, const Eigen::Matrix3d &R)
{
    if(first_)
    {
        // where the supports sit on the body
        if(s_.empty())
            for(const Vec3 &x : x0_) s_.push_back(R.transpose()*(x - c));
        first_ = false;
    }
    sample(p, pgc, w, p->simtime + p->dt);
}

void coral_sixdof_net::trial(lexer *p, const Vec3 &c, const Eigen::Matrix3d &R)
{
    try
    {
        h_->move(places(c, R));
        h_->advance(p->dt);
    }
    catch(const std::exception &e) {stop(p, pgc_, e.what());}
    take_forces(c);
}

void coral_sixdof_net::finish(lexer *p)
{
    h_->accept();
    react();
    log(p);
}

void coral_sixdof_net::take_forces(const Vec3 &c)
{
    const auto &sup = h_->supports();
    const auto &x = h_->net().converged();
    F_.setZero();
    for(size_t k=0; k<sup.size(); ++k)
    {
        const Vec3 f = h_->force((int)k), r = x[sup[k]] + o_ - c;
        F_.head<3>() += f;
        F_.tail<3>() += r.cross(f);
    }
    // the tension in the bars that hang on the top row
    T_ = 0.0;
    const auto &b = h_->net().bars();
    for(int i=0; i<(int)b.size(); ++i)
    {
        const bool ta = std::binary_search(top_.begin(), top_.end(), b[i].a), tb = std::binary_search(top_.begin(), top_.end(), b[i].b);
        if(ta != tb) T_ += h_->net().bar_tension(h_->mbs(), i);
    }
}

void coral_sixdof_net::react()
{
    std::vector<Vec3> x, F;
    h_->net().take_reaction(h_->mbs(), x, F);
    if(x.empty())
        return;
    xs_.clear();
    fs_.clear();
    for(size_t q=0; q<x.size(); ++q)
        for(int d=0; d<3; ++d)
        {
            xs_.push_back(x[q](d) + o_(d));
            fs_.push_back(F[q](d));
        }
    W_.setZero();
    for(const Vec3 &f : F) W_ -= f;
    sink_->set(xs_, fs_);
}

void coral_sixdof_net::open_logs(lexer *p)
{
    if(p->mpirank != 0)
        return;
    char str[200];
    out_.resize(1 + probe_.size());
    for(size_t k=0; k<out_.size(); ++k)
    {
        if(k == 0) snprintf(str, sizeof(str), "./REEF3D_CFD_6DOF/REEF3D_6DOF_Net_Forces_%i.dat", n_);
        else snprintf(str, sizeof(str), "./REEF3D_CFD_6DOF/REEF3D_6DOF_Net_%i_Point_Probe_%i.dat", n_, (int)k);
        output_folder_of(str);
        if(!reefckpt_open(out_[k], str, p->I45))
            continue;
        if(k == 0) out_[k]<<"time [s] \t Ttop [N] \t Fx [N] \t Fy [N] \t Fz [N]"<<std::endl;
        else out_[k]<<"Knot point probe located near ("<<p->X324_x[k-1]<<" "<<p->X324_y[k-1]<<" "<<p->X324_z[k-1]<<")\ntime [s] \t x [m] \t y [m] \t z [m]"<<std::endl;
    }
}

void coral_sixdof_net::log(lexer *p)
{
    if(p->mpirank != 0)
        return;
    out_[0]<<p->simtime + p->dt<<" \t "<<T_<<" "<<W_(0)<<" "<<W_(1)<<" "<<W_(2)<<std::endl;
    for(size_t k=0; k<probe_.size(); ++k)
    {
        const Vec3 x = h_->net().converged()[probe_[k]] + o_;
        out_[k+1]<<p->simtime + p->dt<<" \t "<<x(0)<<" \t "<<x(1)<<" \t "<<x(2)<<std::endl;
    }
}

void coral_sixdof_net::output(lexer *p, int num, double t)
{
    if(p->mpirank != 0)
        return;
    const coral::net_system &s = h_->net();
    const auto &x = s.converged();
    const auto &b = s.bars();
    const int nn = (int)x.size(), nb = (int)b.size();

    // per node: the mean tension of a twine in its bars
    std::vector<double> T(nn, 0.0), w(nn, 0.0);
    for(int i=0; i<nb; ++i)
    {
        const double t = s.twine_tension(h_->mbs(), i);
        for(int k : {b[i].a, b[i].b}) {T[k] += t; w[k] += 1.0;}
    }
    for(int i=0; i<nn; ++i) if(w[i] > 0.0) T[i] /= w[i];

    lagoon_nets::knots k;
    for(int i=0; i<nn; ++i)
    {
        const Vec3 v = s.velocity(h_->mbs(), i);
        for(int d=0; d<3; ++d)
        {
            k.xyz.push_back(float(x[i](d) + o_(d)));
            k.velocity.push_back(float(v(d)));
            k.acceleration.push_back(0.0f);
        }
        k.tension.push_back(float(T[i]));
    }
    for(const auto &q : b) k.bars.insert(k.bars.end(), {q.a, q.b});
    if(lagoon_nets::output(p, n_, num, t, std::move(k)) && p->P18 == 1)
        return;

    char name[200];
    snprintf(name, sizeof(name), p->A10 == 5 ? "./REEF3D_NHFLOW_6DOF_Net/REEF3D-Net-%08i-%06i.vtk" : "./REEF3D_CFD_6DOF_Net/REEF3D-Net-%08i-%06i.vtk", n_, num);
    output_folder_of(name);
    std::ofstream r(name, std::ios::binary);
    r<<"# vtk DataFile Version 2.0\nNet "<<n_<<"\nASCII \nDATASET UNSTRUCTURED_GRID\nFIELD FieldData 1\nTIME 1 1 double\n"<<t<<"\n";
    r<<"POINTS "<<nn<<" float\n";
    for(const Vec3 &q : x) r<<q(0) + o_(0)<<" "<<q(1) + o_(1)<<" "<<q(2) + o_(2)<<"\n";
    r<<"\nCELLS "<<nb<<" "<<3*nb<<"\n";
    for(const auto &q : b) r<<"2 "<<q.a<<" "<<q.b<<"\n";
    r<<"\nCELL_TYPES "<<nb<<"\n";
    for(int i=0; i<nb; ++i) r<<"3\n";
    r<<"\nPOINT_DATA "<<nn<<"\nSCALARS Tension float 1 \nLOOKUP_TABLE default\n";
    for(double t : T) r<<t<<"\n";
}

void coral_sixdof_net::ckpt_state(std::vector<double> &v) const
{
    v.insert(v.end(), F_.data(), F_.data() + 6);
    v.insert(v.end(), {T_, 0.0, (double)xs_.size(), (double)s_.size()});      // 0.0: was the print time
    v.insert(v.end(), xs_.begin(), xs_.end());
    v.insert(v.end(), fs_.begin(), fs_.end());
    for(const Vec3 &x : s_) v.insert(v.end(), x.data(), x.data() + 3);
    h_->save_state(v);
}

bool coral_sixdof_net::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    if(k + 10 > v.size())
        return false;
    for(int i=0; i<6; ++i) F_(i) = v[k++];
    T_ = v[k++];
    ++k;
    const size_t n = (size_t)v[k++], m = (size_t)v[k++];
    if(k + 2*n + 3*m > v.size() || (m != 0 && m != x0_.size()))
        return false;
    xs_.assign(v.begin() + k, v.begin() + k + n);
    fs_.assign(v.begin() + k + n, v.begin() + k + 2*n);
    k += 2*n;
    s_.clear();
    for(size_t i=0; i<m; ++i, k+=3) s_.push_back(Vec3(v[k], v[k+1], v[k+2]));
    if(n > 0)
        sink_->set(xs_, fs_);
    return h_->load_state(v, k);
}
