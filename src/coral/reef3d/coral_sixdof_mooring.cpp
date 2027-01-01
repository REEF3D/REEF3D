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

#include"coral/reef3d/coral_sixdof_mooring.h"
#include"coral/aqua/coral_hung.h"
#include"coral/mooring/coral_catenary.h"
#include"coral/mooring/coral_seabed.h"
#include"6DOF_output_dir.h"
#include"ghostcell.h"
#include"lagoon_nets.h"
#include"coral_fluid_sampler.h"
#include"lexer.h"
#include"output_folder.h"
#include"reefckpt.h"
#include"runlog.h"
#include<cmath>
#include<iostream>
#include<stdexcept>
#include<string>

namespace
{
    // all ranks come here with the same message
    [[noreturn]] void stop(lexer *p, ghostcell *pgc, int line, const std::string &what)
    {
        if(p->mpirank == 0)
            std::cout<<std::endl<<"!!! X 310, mooring line "<<line + 1<<": "<<what<<" !!!"<<std::endl<<std::endl;
        pgc->final(true);
        exit(1);
    }

    // the numbers of X 311 or X 312 of a line: what is wrong with them, empty if nothing is
    std::string wrong(lexer *p, int k)
    {
        auto positive = [](double x) {return std::isfinite(x) && x > 0.0;};
        for(double x : {p->X311_xs[k], p->X311_ys[k], p->X311_zs[k], p->X311_xe[k], p->X311_ye[k], p->X311_ze[k]})
            if(!std::isfinite(x)) return "its ends must be finite numbers";
        if((p->X314 > 0 && !(p->X314_T[k] >= 0.0)) || (p->X315 > 0 && !(p->X315_t[k] >= 0.0))) return "X 314 and X 315 must not be negative (0: no failure)";
        if(p->X310 == 4)
            return !positive(p->X312_k[k]) || !(p->X312_T0[k] >= 0.0) ? "X 312: the stiffness must be > 0, the pretension not negative" : "";
        if(!positive(p->X311_w[k]) || !positive(p->X311_EA[k]) || !positive(p->X311_l[k])) return "X 311: mass, EA and length must be > 0";
        if(!positive(p->X311_rho_c[k]) || p->X311_rho_c[k] <= p->W1) return "X 311: the line must be denser than the water (its density comes after its mass)";
        if(p->X310 == 3 && !positive(p->X311_d[k])) return "X 311: the diameter must be > 0";
        return "";
    }
}

coral_sixdof_mooring::coral_sixdof_mooring(int number) : line(number) {}

coral_sixdof_mooring::~coral_sixdof_mooring() = default;

void coral_sixdof_mooring::create(lexer *p, ghostcell *pgc, std::vector<coral_sixdof_mooring*> &v)
{
    if(p->X310 == 0)
        return;
    pgc->bcast_int(&p->mooring_count, 1);
    for(int i=0; i<p->mooring_count; ++i)
    {
        const std::string w = wrong(p, i);
        if(!w.empty()) stop(p, pgc, i, w);
        v.push_back(new coral_sixdof_mooring(i));
        try {v.back()->initialize(p, pgc);}
        catch(const std::exception &e) {stop(p, pgc, i, e.what());}
    }
}

void coral_sixdof_mooring::initialize(lexer *p, ghostcell*)
{
    type_ = p->X310;
    xa_ = Eigen::Vector3d(p->X311_xs[line], p->X311_ys[line], p->X311_zs[line]);
    xf_ = Eigen::Vector3d(p->X311_xe[line], p->X311_ye[line], p->X311_ze[line]);
    Fa_.setZero();
    Ff_.setZero();
    T_break_ = p->X314 > 0 ? p->X314_T[line] : 0.0;
    t_break_ = p->X315 > 0 ? p->X315_t[line] : 0.0;

    if(type_ == 4)
    {
        L_ = (xf_ - xa_).norm();
        k_ = p->X312_k[line];
        T0_ = p->X312_T0[line];
    }
    else
    {
        const double g = 9.81, rho = p->W1, rc = p->X311_rho_c[line], m = p->X311_w[line];
        L_ = p->X311_l[line];
        EA_ = p->X311_EA[line];
        w_ = m*g*(rc - rho)/rc;
        n_ = std::max(2, (int)p->X311_H[line]);
        solve(p, 0.0);
        if(told_) throw std::runtime_error("no catenary between its ends at the start");

        if(type_ == 3)
        {
            // rope elements from the catenary, in a frame with the still water level at z = 0
            zs_ = p->F60 > -1.0e19 ? p->F60 : 0.0;
            const Eigen::Vector3d o(0.0, 0.0, zs_);
            std::vector<Eigen::Vector3d> x;
            std::vector<double> T;
            type_ = 2;
            shape(xf_, x, T);
            type_ = 3;
            rope_ = std::make_unique<coral::hung_system>(rho, g, "line " + std::to_string(line));
            coral::net_system &s = rope_->net();
            coral::rope_props r;
            r.EA = EA_;
            r.mass = m;
            r.d = std::sqrt(4.0*m/(M_PI*rc));
            r.D = p->X311_d[line];
            // a chain in terms of its nominal diameter, as the earlier dynamic line had it
            r.Cdn = 2.5;
            r.Cdt = 0.5/M_PI;
            r.Ca = 2.8*r.D*r.D/(r.d*r.d);
            const int a = s.add_node(xa_ - o), b = s.add_node(xf_ - o);
            rope_->support(a);
            rope_->support(b);
            const int first = s.nnodes();
            s.add_rope(a, b, n_, r, L_, "line");
            nodes_.assign(1, a);
            for(int i=1; i<n_; ++i)
            {
                nodes_.push_back(first + i - 1);
                s.set_start(first + i - 1, x[i] - o + Eigen::Vector3d(0.0, 0.0, 1.0e-3));
            }
            nodes_.push_back(b);
            s.set_seabed(std::make_shared<coral::seabed_plane>(xa_(2) - zs_, 0.0, 0.0));
            rope_->start(p->simtime, true);
            if(!rope_->rested() && p->mpirank == 0)
                std::cout<<"mooring line "<<line<<": its shape at rest was not found, it starts on the catenary"<<std::endl;
        }
    }
    solve(p, 0.0);

    if(p->mpirank == 0)
    {
        char str[200];
        snprintf(str, sizeof(str), "%s/REEF3D_6DOF_mooring_force_%i.dat", sixdof_output_dir(p), line);
        output_folder_of(str);
        if(reefckpt_open(out_, str, p->I45))
            out_<<"time \t T \t T_anchor"<<std::endl;
    }
    if(p->I45 != 1)
        log(p);
}

void coral_sixdof_mooring::solve(lexer *p, double dt)
{
    const Eigen::Vector3d d = xf_ - xa_;
    const double L = std::max(d.norm(), 1.0e-12);
    if(type_ == 4)
    {
        T_ = Ta_ = std::max(T0_ + k_*(L - L_), 0.0);
        Ff_ = -T_*d/L;
        Fa_ = -Ff_;
        return;
    }
    if(type_ == 3 && rope_)
    {
        const Eigen::Vector3d o(0.0, 0.0, zs_);
        rope_->move({xa_ - o, xf_ - o});
        rope_->advance(dt);
        Fa_ = rope_->force(0);
        Ff_ = rope_->force(1);
        T_ = Ff_.norm();
        Ta_ = Fa_.norm();
        return;
    }
    // catenary in the vertical plane through both ends
    coral::catenary_line c;
    c.L = L_;
    c.w = w_;
    c.EA = EA_;
    const double r = std::max(std::hypot(d(0), d(1)), 1.0e-9);
    double H = HF_, V = VF_;
    if(!coral::catenary_solve(c, r, d(2), H, V))
    {
        H = V = 0.0;
        if(!coral::catenary_solve(c, r, d(2), H, V))
        {
            if(!told_ && p->mpirank == 0)
                std::cout<<"mooring line "<<line<<": no catenary between its ends at t = "<<p->simtime<<" s, the last force is kept"<<std::endl;
            told_ = true;
            return;
        }
    }
    HF_ = H;
    VF_ = V;
    double HA = 0.0, VA = 0.0;
    coral::catenary_anchor(c, H, V, HA, VA);
    Ff_ = Eigen::Vector3d(-H*d(0)/r, -H*d(1)/r, -V);
    Fa_ = Eigen::Vector3d(HA*d(0)/r, HA*d(1)/r, VA);
    T_ = std::hypot(H, V);
    Ta_ = std::hypot(HA, VA);
}

// the water along the dynamic line at time t: the velocities of the solver at the start of the step, for its end (a lag of
// one step instead of an extrapolation)
void coral_sixdof_mooring::sample(ghostcell *pgc, coral_fluid_sampler &w, double t)
{
    const Eigen::Vector3d o(0.0, 0.0, zs_);
    std::vector<Eigen::Vector3d> x;
    rope_->fluid().collect(rope_->mbs(), x, t);
    for(Eigen::Vector3d &q : x) q += o;
    coral_fluid_sample f;
    coral_sample_fluid(w, pgc, x, f);
    for(double &e : f.eta) e -= zs_;
    rope_->fluid().add_sample(t, f.u, f.eta, f.in);
}

void coral_sixdof_mooring::start(lexer *p, ghostcell *pgc, coral_fluid_sampler *water)
{
    if(p->count != count_)
    {
        // a new step: the last stage of the one before stands
        if(count_ >= 0)
            log(p);
        if(rope_)
        {
            rope_->accept();
            if(water != nullptr && p->count > 0)
                sample(pgc, *water, rope_->time() + p->dt);
        }
        count_ = p->count;
    }
    xf_ = Eigen::Vector3d(p->X311_xe[line], p->X311_ye[line], p->X311_ze[line]);
    try {solve(p, p->dt);}
    catch(const std::exception &e) {stop(p, pgc, line, e.what());}
}

void coral_sixdof_mooring::mooringForces(double &X, double &Y, double &Z)
{
    X = broken_ ? 0.0 : Ff_(0);
    Y = broken_ ? 0.0 : Ff_(1);
    Z = broken_ ? 0.0 : Ff_(2);
}

void coral_sixdof_mooring::log(lexer *p)
{
    // failure by tension or at a given time (X 314, X 315)
    if(!broken_ && ((T_break_ > 0.0 && T_ >= T_break_) || (t_break_ > 0.0 && p->simtime >= t_break_)))
    {
        broken_ = true;
        if(p->mpirank == 0)
            std::cout<<"mooring line "<<line<<" fails at t = "<<p->simtime<<" s, tension "<<T_<<" N"<<std::endl;
    }
    if(p->mpirank == 0)
        out_<<p->simtime<<" \t "<<(broken_ ? 0.0 : T_)<<" \t "<<(broken_ ? 0.0 : Ta_)<<std::endl;
}

void coral_sixdof_mooring::shape(const Eigen::Vector3d &xf, std::vector<Eigen::Vector3d> &x, std::vector<double> &T) const
{
    x.clear();
    T.clear();
    if(type_ == 4)
    {
        x = {xa_, xf};
        T = {T_, T_};
    }
    else if(type_ == 3)
    {
        const auto &q = rope_->net().converged();
        for(int k : nodes_) x.push_back(q[k] + Eigen::Vector3d(0.0, 0.0, zs_));
        for(int i=0; i<=n_; ++i)
        {
            const int a = std::max(i - 1, 0), b = std::min(i, n_ - 1);
            T.push_back(0.5*(rope_->net().bar_tension(rope_->mbs(), a) + rope_->net().bar_tension(rope_->mbs(), b)));
        }
        x.back() = xf;
    }
    else
    {
        coral::catenary_line c;
        c.L = L_;
        c.w = w_;
        c.EA = EA_;
        const Eigen::Vector3d d = xf - xa_;
        const double r = std::max(std::hypot(d(0), d(1)), 1.0e-9);
        double H = HF_, V = VF_;
        if(xf != xf_ && !coral::catenary_solve(c, r, d(2), H, V))
        {
            H = HF_;
            V = VF_;
        }
        for(int i=0; i<=n_; ++i)
        {
            double a = 0.0, z = 0.0;
            const double s = L_*i/n_;
            coral::catenary_profile(c, H, V, s, a, z);
            x.push_back(xa_ + Eigen::Vector3d(a*d(0)/r, a*d(1)/r, z));
            T.push_back(std::hypot(H, std::max(V - w_*(L_ - s), 0.0)));
        }
    }
}

void coral_sixdof_mooring::output(lexer *p, int num, double t, const Eigen::Vector3d &xf)
{
    if(p->mpirank != 0)
        return;

    std::vector<Eigen::Vector3d> x;
    std::vector<double> T;
    shape(xf, x, T);
    const int n = (int)x.size();

    lagoon_line_points k;
    for(int i=0; i<n; ++i)
    {
        for(int d=0; d<3; ++d) k.xyz.push_back(float(x[i](d)));
        k.tension.push_back(float(T[i]));
        if(i > 0) k.bars.insert(k.bars.end(), {i - 1, i});
    }
    // P 18 1: the store instead of the .vtk file
    if(lagoon_moorings::output(p, line, num, t, std::move(k)) && p->P18 == 1)
        return;

    char name[200], sname[32];
    snprintf(name, sizeof(name), "%s_Mooring/REEF3D-Mooring-%08i-%06i.vtk", sixdof_output_dir(p), line, num);
    output_folder_of(name);
    std::ofstream r(name, std::ios::binary);
    r<<"# vtk DataFile Version 2.0\nMooring line "<<line<<"\nASCII \nDATASET POLYDATA\nPOINTS "<<n<<" float\n";
    for(const auto &q : x) r<<q(0)<<" "<<q(1)<<" "<<q(2)<<"\n";
    r<<"\nLINES "<<n-1<<" "<<3*(n-1)<<"\n";
    for(int i=0; i+1<n; ++i) r<<"2 "<<i<<" "<<i+1<<"\n";
    r<<"\nPOINT_DATA "<<n<<"\nSCALARS Tension float 1 \nLOOKUP_TABLE default\n";
    for(double t : T) r<<t<<"\n";
    r.close();
    snprintf(sname, sizeof(sname), "mooring%i", line);
    if(p->plog)
        p->plog->written(p, num, sname, "mooring", name, 0);
}

void coral_sixdof_mooring::ckpt_state(std::vector<double> &v) const
{
    for(const Eigen::Vector3d *a : {&xf_, &Fa_, &Ff_}) v.insert(v.end(), a->data(), a->data() + 3);
    v.insert(v.end(), {T_, Ta_, HF_, VF_, broken_ ? 1.0 : 0.0, 0.0, (double)count_});      // 0.0: was the print time
    if(rope_)
    {
        // the step before the checkpoint stands
        rope_->accept();
        rope_->save_state(v);
    }
}

bool coral_sixdof_mooring::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    if(k + 16 > v.size())
        return false;
    for(Eigen::Vector3d *a : {&xf_, &Fa_, &Ff_}) {*a = Eigen::Vector3d(v[k], v[k+1], v[k+2]); k += 3;}
    T_ = v[k++];
    Ta_ = v[k++];
    HF_ = v[k++];
    VF_ = v[k++];
    broken_ = v[k++] > 0.5;
    ++k;
    count_ = (int)v[k++];
    // the state of a dynamic line and only that
    return (!rope_ || rope_->load_state(v, k)) && k == v.size();
}
