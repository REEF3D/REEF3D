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

#include"coral/reef3d/coral_reef3d.h"
#include"coral/reef3d/coral_fluid_sampler.h"
#include"coral/reef3d/coral_farm_link.h"
#include"coral/reef3d/coral_dem_link.h"
#include"coral/aqua/coral_net.h"
#include"coral/reef3d/coral_sheet_fnpf.h"
#include"coral/reef3d/coral_skirt_fnpf.h"
#include"coral/reef3d/coral_cage_wall.h"
#include"coral/io/coral_coupling.h"
#include"coral/io/coral_input.h"
#include"coral/core/coral_version.h"
#include"coral/io/coral_shape.h"
#include"coral/mooring/coral_mooring.h"
#include"coral/rock/coral_rock_bed.h"
#include"coral/structure/coral_hawser.h"
#include"coral/hydro/coral_morison.h"
#include"coral/hydro/coral_member_morison.h"
#include"lexer.h"
#include"reefckpt.h"
#include"ghostcell.h"
#include"lagoon_store.h"
#include"runlog.h"
#include<mpi.h>
#include<algorithm>
#include<array>
#include<cmath>
#include<limits>
#include<fstream>
#include<iostream>
#include<sstream>
#include<stdexcept>
#include<vector>
#include<sys/stat.h>

namespace
{
    std::ostream nullout(nullptr);      // messages of the ranks other than 0
}

coral_reef3d::coral_reef3d(lexer *p, ghostcell *pgc) : p_(p), pgc_(pgc)
{
    // rank 0 reads coral.txt, all ranks build the same model
    std::string text;
    int ok = 1;
    if(p->mpirank==0)
    {
        std::ifstream in("coral.txt");
        if(!in)
            ok = 0;
        else
        {
            std::stringstream ss;
            ss << in.rdbuf();
            text = ss.str();
        }
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, pgc->mpi_comm);
    if(!ok)
        fail("Z 40: coral.txt not found in the case directory");
    int n = (int)text.size();
    MPI_Bcast(&n, 1, MPI_INT, 0, pgc->mpi_comm);
    text.resize(n);
    if(n > 0)
        MPI_Bcast(&text[0], n, MPI_CHAR, 0, pgc->mpi_comm);

    case_ = std::make_unique<coral::coral_case>();
    if(p->mpirank!=0)
    {
        case_->msg_out = &nullout;
        case_->m.msg = &nullout;
    }
    case_->resolved_walls = p->A10==5;
    try
    {
        case_->read_string(text, ".");
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
    // every rank has all rocks, rank 0 writes them
    if(p->mpirank!=0)
        for(const auto &l : case_->m.load_list)
            if(auto *r = dynamic_cast<coral::rock_bed*>(l.get()))
                r->no_output();
    std::ostream &log = p->mpirank==0 ? std::cout : nullout;
    cp_ = std::make_unique<coral::coupling>(*case_, log, p->mpirank==0);
    log<<coral::banner()<<": "<<case_->m.nbody()<<" bodies, "<<case_->m.ncon()<<" constraint equations, "
       <<case_->m.load_list.size()<<" loads, max. step "<<case_->run.dt<<" s"<<std::endl;
    // fluid bodies and members: CORAL is the external dynamics of the 6DOF bodies of the fluid solver
    if(case_->fluid || !case_->fluid_members.empty())
    {
        sixdof_external::attach(this);
        if(case_->fluid)
        {
            log<<"CORAL: "<<case_->fluid_bodies.size()<<" fluid bod"<<(case_->fluid_bodies.size()>1 ? "ies" : "y")<<" (6DOF bodies";
            for(const auto &fb : case_->fluid_bodies)
                log<<" "<<fb.n<<" = "<<case_->m.body(fb.body).name<<(fb.one_way ? " one-way" : "");
            log<<"), loads of order "<<case_->fluid_order<<(case_->fluid_predictor ? ", predictor" : "")<<std::endl;
        }
        if(case_->run.static_ini)
            log<<"CORAL: static equilibrium with fluid bodies: the fluid loads are not known yet (zero)"<<std::endl;
        // the still water level: CORAL's dynamic mooring lines and Morison members take z = 0 of CORAL's frame
        // (or the waves of coral.txt) unless they sample the resolved fluid (fluid_kinematics)
        if(p->F60_flag==1 && !case_->fluid_kin)
        {
            bool water = false;
            for(const auto &l : case_->m.load_list)
                if(dynamic_cast<const coral::mooring_system*>(l.get()) || dynamic_cast<const coral::morison_load*>(l.get())
                   || dynamic_cast<const coral::member_morison*>(l.get()))
                    water = true;
            const double swl = p->F60 - case_->fluid_origin(2);
            if(water && std::fabs(swl) > 1.0e-6*std::max(1.0, std::fabs(p->F60)))
                log<<"CORAL: WARNING the still water level of REEF3D (F 60) is at z = "<<swl<<" in CORAL's frame, CORAL's "
                   <<"dynamic mooring lines and Morison members take z = 0 (or the waves of coral.txt): set fluid_coupling "
                   <<"origin 0 0 "<<p->F60<<" or use fluid_kinematics"<<std::endl;
        }
        const coral::Vec3 g(p->W20, p->W21, p->W22);
        if((case_->m.gravity - g).norm() > 1.0e-6*std::max(1.0, g.norm()))
            log<<"CORAL: WARNING gravity "<<case_->m.gravity.transpose()<<" in coral.txt, "<<g.transpose()
               <<" in ctrl.txt (W 20-22); the fluid loads come without the weight"<<std::endl;
    }
}

coral_reef3d::~coral_reef3d()
{
    if(sixdof_external::instance()==this)
        sixdof_external::attach(nullptr);
    if(sixdof_external::store()==this)
        sixdof_external::attach_store(nullptr);
}

void coral_reef3d::fail(const std::string &msg)
{
    std::cerr<<"\n!!! REEF3D::CORAL: "<<msg<<" !!!\n"<<std::endl;
    MPI_Abort(pgc_->mpi_comm, 1);
}

void coral_reef3d::set_sampler(coral_fluid_sampler *s)
{
    sampler_.reset(s);
}

void coral_reef3d::set_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    cf_ = c;
    try
    {
        if(!cp_->sheet())
        {
            skirt_ = std::make_unique<coral_skirt_fnpf>(p, c, *case_);
            if(!skirt_->any())
                skirt_.reset();
            return;
        }
        sheet_ = std::make_unique<coral_sheet_fnpf>(p, c, pgc, *case_, *cp_);
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
}

void coral_reef3d::set_nhflow(fdm_nhf *d)
{
    dn_ = d;
    if(!case_->walls.empty())
        walls_ = std::make_unique<coral_cage_walls>(*case_, *cp_, [this](double t)
        {
            // the fluid at the end of its step for the mooring lines, nets and members of the next one
            sample_kinematics(t);
            check_ranks("walls");
        });
}

bool coral_reef3d::text_has_walls(MPI_Comm comm)
{
    int rank, has = 0;
    MPI_Comm_rank(comm, &rank);
    if(rank==0)
    {
        std::ifstream in("coral.txt");
        std::string line, w;
        while(std::getline(in, line))
        {
            std::istringstream ls(line.substr(0, line.find('#')));
            if(!(ls>>w) || (w!="bag" && w!="skirt"))
                continue;
            while(ls>>w)
                if(w=="wall")
                    has = 1;
        }
    }
    MPI_Bcast(&has, 1, MPI_INT, 0, comm);
    return has==1;
}

void coral_reef3d::surface_step(lexer *p, ghostcell *pgc)
{
    if(!skirt_)
        return;
    try
    {
        skirt_->step(p, pgc, p->simtime);
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
}

void coral_reef3d::sheet_step(lexer *p, ghostcell *pgc, const std::function<void()> &fluid)
{
    try
    {
        sheet_->step(p, cf_, pgc, fluid);
        // the fluid at the end of its step for the mooring lines and members of the next one
        sample_kinematics(p->simtime + p->dt);
        check_ranks("sheet_step");
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
    if(p->P18>0 && p->X10==0 && store_due(p, p->simtime + p->dt))
        store_output(p, p->simtime + p->dt, p->P15==2 ? (long long)p->count : ++store_count_);
}

void coral_reef3d::sample_kinematics(double t)
{
    if(!cp_->has_kinematics())
        return;
    if(!sampler_)
    {
        if(!sampler_told_ && p_->mpirank==0)
            std::cout<<"CORAL: WARNING fluid_kinematics needs FNPF, NHFLOW, SFLOW or CFD, the waves of coral.txt are used"<<std::endl;
        sampler_told_ = true;
        return;
    }
    std::vector<coral::Vec3> pts;
    cp_->kinematics_points(pts, t);
    const int n = (int)pts.size();
    if(n == 0)
        return;
    coral_fluid_sample f;
    const int nin = coral_sample_fluid(*sampler_, pgc_, pts, f);
    // the bed under the points only for the lines and nets with bathymetry fluid
    if(!cp_->wants_bed())
        f.bed.clear();
    cp_->kinematics(t, f.u, f.eta, f.in, f.bed, f.phi);
    if(!sampler_told_ && p_->mpirank==0)
    {
        std::cout<<"CORAL: fluid kinematics from "<<sampler_->name()<<" at "<<n<<" points ("<<nin<<" in the fluid domain)"<<std::endl;
        sampler_told_ = true;
    }
}

void coral_reef3d::ini(lexer *p, ghostcell*)
{
    farm_ = coral_farm_link::create(p, *case_, p->mpirank==0 ? std::cout : nullout);
    try
    {
        stones_ = coral_dem_link::create(p, pgc_, dem_, *case_, p->mpirank==0 ? std::cout : nullout);
        if(stones_)
            stones_->ini();
    }
    catch(const std::exception &e) {fail(e.what());}
    // P 18 with 6DOF bodies in the grid that CORAL does not drive (a passing ship): CORAL's objects go with their outputs
    if(p->P18>0 && p->X10>0 && sixdof_external::instance()==nullptr)
        sixdof_external::attach_store(this);
    // the outputs of CORAL (rank 0 writes them): their sizes go with every checkpoint; a restart cuts them
    // back to the checkpoint, so that the rows the stopped run wrote after it do not come twice
    if(p->mpirank==0)
    {
        mkdir("./REEF3D_CORAL", 0777);
        reefckpt_output_dir("./REEF3D_CORAL", restart_ ? 1 : 0);
    }
    // restart from a checkpoint: the outputs and the journal continue, then the state of the checkpoint
    if(restart_)
    {
        bool ok = false;
        try
        {
            cp_->set_restart();
            cp_->record("./REEF3D_CORAL");
            cp_->ini(p->simtime, "./REEF3D_CORAL");
            // the shells coupled before their state is taken; the match and the pressures after it
            if(sheet_)
                cp_->sheet_start();
            ok = load_state(restart_state_);
        }
        catch(const std::exception &e)
        {
            fail(e.what());
        }
        if(!ok)
            fail("I 45: the CORAL state of the checkpoint does not fit coral.txt");
        // whose samples of the water are whose: with walls and shells the next step uses them before new ones are taken
        if(cp_->has_kinematics())
        {
            std::vector<coral::Vec3> pts;
            cp_->kinematics_points(pts, p->simtime);
        }
        // the walls of the water at the positions of the checkpoint; their fields on the grid follow (driver::coral_ini)
        if(walls_)
        {
            try
            {
                walls_->ini(p, dn_, pgc_, true);
                if(!walls_->ckpt_restore(walls_state_))
                    fail("I 45: the walls of the checkpoint (bag or skirt ... wall) do not fit coral.txt");
            }
            catch(const std::exception &e) {fail(e.what());}
        }
        if(sheet_)
        {
            try {sheet_->ini(p, cf_, pgc_, true);}
            catch(const std::exception &e) {fail(e.what());}
        }
        store_bodies(p);
        if(farm_)
            farm_->restarted();
        restart_state_.clear();
        restart_state_.shrink_to_fit();
        check_ranks("restart");
        if(p->mpirank==0)
            std::cout<<"CORAL: restart at t = "<<cp_->time()<<" after "<<cp_->steps()<<" steps"<<std::endl;
        store_timing(p);
        return;
    }
    try
    {
        cp_->record("./REEF3D_CORAL");
        sample_kinematics(p->simtime);
        cp_->ini(p->simtime, "./REEF3D_CORAL");
        if(walls_)
            walls_changed_ = walls_->ini(p, dn_, pgc_);
        if(sheet_)
            sheet_changed_ = sheet_->ini(p, cf_, pgc_, false);
        else if(cp_->sheet() && p->mpirank==0)
            std::cout<<"CORAL: WARNING fluid_sheet is coupled with FNPF only: hydrostatic pressure and added mass here"<<std::endl;
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
    store_bodies(p);
    // P 18: the bodies wrote their first output before CORAL was set up (the fluid's initialisation): the
    // mooring lines of that output (output number 0)
    if(p->P18>0 && p->count==0)
        store_output(p, p->simtime, 0);
    store_timing(p);
}

void coral_reef3d::step(lexer *p, ghostcell*)
{
    step_to(p, p->simtime + p->dt);
}

void coral_reef3d::step_to(lexer *p, double t1)
{
    // the fluid bodies have already advanced CORAL within the fluid step
    if(t1 <= cp_->time() + 1.0e-12*std::max(1.0, std::fabs(t1)))
    {
        if(farm_)
            farm_->after_step();
        if(stones_)
            stones_->after();
        return;
    }
    try
    {
        if(stones_)
            stones_->before();
        // the fluid at the end of its step: the CORAL step interpolates the kinematics
        sample_kinematics(t1);
        cp_->step_to(t1);
        check_ranks("step");
        if(farm_)
            farm_->after_step();
        if(stones_)
            stones_->after();
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
    // P 18 without 6DOF bodies: the objects of CORAL at the outputs the bodies would have (with bodies they go with
    // the bodies' outputs, 6DOF_obj_print_vtp.cpp)
    if(p->P18>0 && p->X10==0 && store_due(p, t1))
        store_output(p, t1, p->P15==2 ? (long long)p->count : ++store_count_);
}

// ---- checkpoints (P 48, I 45)

void coral_reef3d::ckpt_state(std::vector<double> &v) const
{
    // version; 1, 2: with the walls of the water; + 2: with the outputs of the bodies with a shape that wait for the lag
    // (rank 0, its state is the one written)
    const bool waiting = body_out_ && body_out_->waiting()>0;
    v.push_back((walls_ ? 2.0 : 1.0) + (waiting ? 2.0 : 0.0));
    v.push_back(sampler_told_ ? 1.0 : 0.0);
    v.push_back(rank_diff_told_ ? 1.0 : 0.0);
    if(farm_)
        farm_->ckpt_state(v);
    if(stones_)
        stones_->ckpt_state(v);
    if(walls_)
    {
        std::vector<double> w;
        walls_->ckpt_state(w);
        v.push_back((double)w.size());
        v.insert(v.end(), w.begin(), w.end());
    }
    if(waiting)
    {
        v.push_back(double(body_out_->waiting()));
        for(const std::pair<double, long long> &w : body_out_->queue())
        {
            v.push_back(w.first);
            v.push_back(double(w.second));
        }
    }
    cp_->save_state(v);
}

void coral_reef3d::restart(const std::vector<double> &v)
{
    restart_ = true;
    restart_state_ = v;
}

bool coral_reef3d::load_state(const std::vector<double> &v)
{
    const bool waiting = v.size()>0 && int(v[0]) > 2;
    if(v.size() < 3 || int(v[0]) != (walls_ ? 2 : 1) + (waiting ? 2 : 0))
        return false;
    sampler_told_ = v[1] > 0.5;
    rank_diff_told_ = v[2] > 0.5;
    size_t k = 3;
    if(farm_ && !farm_->restart(v, k))
        return false;
    if(stones_ && !stones_->restart(v, k))
        return false;
    if(walls_)
    {
        const size_t n = k < v.size() ? (size_t)v[k++] : 0;
        if(k + n > v.size())
            return false;
        walls_state_.assign(v.begin() + k, v.begin() + k + n);
        k += n;
    }
    restart_waiting_.clear();
    if(waiting)
    {
        if(k >= v.size() || !(v[k] >= 0.0) || v[k] > 0.5*double(v.size() - k - 1))
            return false;
        const size_t n = size_t(v[k++]);
        for(size_t i=0; i<n; ++i, k+=2)
            restart_waiting_.push_back({v[k], (long long)v[k+1]});
    }
    return cp_->load_state(std::vector<double>(v.begin() + k, v.end()));
}

void coral_reef3d::flush()
{
    cp_->flush();
    if(walls_)
        walls_->flush_outputs();
}

// ---- external dynamics of the 6DOF bodies (6DOF_external.h)

bool coral_reef3d::drives(int n) const
{
    return cp_->drives(n);
}

bool coral_reef3d::one_way(int n) const
{
    return cp_->one_way(n);
}

bool coral_reef3d::predictor() const
{
    return cp_->predictor();
}

bool coral_reef3d::strips(int n, Eigen::Vector3d &a, Eigen::Vector3d &e, double &L, int &ns) const
{
    return cp_->strips(n, a, e, L, ns);
}

void coral_reef3d::fluid_strips(int n, double t, const std::vector<double> &F)
{
    const int m = (int)F.size();
    std::vector<double> sum(m, 0.0);
    MPI_Allreduce(F.data(), sum.data(), m, MPI_DOUBLE, MPI_SUM, pgc_->mpi_comm);
    bcast(sum.data(), m);
    coral::VecX Fv(m);
    for(int i=0; i<m; ++i)
        Fv(i) = sum[i];
    cp_->fluid_strips(n, t, Fv);
}

void coral_reef3d::connect(int n, double mass, const Eigen::Vector3d &c, const Eigen::Matrix3d &R, const Eigen::Matrix3d &I)
{
    // mass properties of rank 0 on all ranks
    double v[22];
    v[0] = mass;
    for(int i=0; i<3; ++i)
        v[1+i] = c(i);
    for(int i=0; i<9; ++i)
    {
        v[4+i] = R(i/3, i%3);
        v[13+i] = I(i/3, i%3);
    }
    bcast(v, 22);
    Eigen::Vector3d cb(v[1], v[2], v[3]);
    Eigen::Matrix3d Rb, Ib;
    for(int i=0; i<9; ++i)
    {
        Rb(i/3, i%3) = v[4+i];
        Ib(i/3, i%3) = v[13+i];
    }
    cp_->connect(n, v[0], cb, Rb, Ib);
}

void coral_reef3d::fluid_loads(double t, const std::vector<vec6> &F, const std::vector<mat6> &A, bool provisional)
{
    // the loads (summed over the ranks by the fluid solver) and the added mass of rank 0 on all ranks
    std::vector<vec6> Fb(F);
    std::vector<mat6> Ab(A);
    if(p_->mpi_size > 1)
    {
        std::vector<double> v;
        v.reserve(6*Fb.size() + 36*Ab.size() + 1);
        v.push_back(t);
        for(const auto &f : Fb)
            for(int i=0; i<6; ++i)
                v.push_back(f(i));
        for(const auto &a : Ab)
            for(int i=0; i<36; ++i)
                v.push_back(a(i/6, i%6));
        bcast(v.data(), (int)v.size());
        t = v[0];
        int k = 1;
        for(auto &f : Fb)
            for(int i=0; i<6; ++i)
                f(i) = v[k++];
        for(auto &a : Ab)
            for(int i=0; i<36; ++i)
                a(i/6, i%6) = v[k++];
    }
    try
    {
        // the kinematics of the same fluid state first
        if(!provisional)
            sample_kinematics(t);
        cp_->fluid_loads(t, Fb, Ab, provisional);
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
}

void coral_reef3d::advance(double t0, double t1)
{
    try
    {
        if(stones_)
            stones_->before();
        cp_->advance(t0, t1);
        check_ranks("advance");
    }
    catch(const std::exception &e)
    {
        fail(e.what());
    }
}

void coral_reef3d::predict(int n, double t, Eigen::Vector3d &c, Eigen::Matrix3d &R, Eigen::Vector3d &v, Eigen::Vector3d &w)
{
    cp_->predict(n, t, c, R, v, w);
}

void coral_reef3d::state(int n, double t, Eigen::Vector3d &c, Eigen::Matrix3d &R, Eigen::Vector3d &v, Eigen::Vector3d &w)
{
    cp_->state(n, t, c, R, v, w);
}

// ---- LAGOON store (P 18)

// the bodies with a shape to the LAGOON store (rank 0): their outputs wait for CORAL to be the lag past them. At the start
// of the run, or after a restart with the state of the checkpoint: the mesh is then in the store of the new run as the
// bodies lie there, and the outputs that were waiting at the checkpoint come first
void coral_reef3d::store_bodies(lexer *p)
{
    if(p->P18<=0 || p->mpirank!=0 || case_->body_shapes.empty())
        return;
    // the set: <solver>_body, the name LAGOON shows and plays as floating bodies; the 6DOF bodies of the fluid solver
    // use it themselves when there are any (X 10 1), then coral_body
    {
        std::string lower = p->A10==6 ? "cfd" : p->A10==3 ? "fnpf" : p->A10==2 ? "sflow" : "nhflow";
        // (the same set, numbered after them, unless CORAL's bodies follow the fluid by a lag: the outputs of the last
        // lag seconds would be missing there)
        const bool beside = p->X10>0 && case_->run.out_shift > 0.0;
        body_set_ = beside ? std::string("coral_body") : lower + "_body";
        if(p->X10>0 && !beside)
            body_first_ = std::max(1, p->X20);
    }
    body_out_ = std::make_unique<coral::body_motion_output>(*case_,
        [this](int body, int points, const double *x0, const double *x, const double R[9], const double c[3], double time,
               long long step)
        {
            if(body_first_ > 0)
            {
                // the writer of the fluid solver's 6DOF bodies
                if(sixdof_lagoon_bodies(p_)->output(body_first_ + body, points, x0, x, R, c, time, step))
                    return true;
                std::cout<<"CORAL: WARNING the bodies could not be written to the LAGOON store, no more outputs of them"<<std::endl;
                return false;
            }
            if(!lagoon_bodies_)
            {
                const std::string solver = p_->A10==6 ? "CFD" : p_->A10==3 ? "FNPF" : p_->A10==2 ? "SFLOW" : "NHFLOW";
                std::string run;
                if(p_->plog)
                    run = "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p_->plog->id()) + "}";
                lagoon_bodies_ = std::make_unique<lagoon_bodies>("./REEF3D_" + solver + ".lagoon", solver, body_set_,
                                                                 "REEF3D_CORAL", run);
            }
            if(lagoon_bodies_->output(body, points, x0, x, R, c, time, step))
                return true;
            std::cout<<"CORAL: WARNING the bodies could not be written to the LAGOON store, no more outputs of them"<<std::endl;
            return false;
        }, cp_->time());
    cp_->after_step = [this](double t){body_out_->after_step(t);};
    std::cout<<"CORAL: "<<case_->body_shapes.size()<<" bod"<<(case_->body_shapes.size()>1 ? "ies" : "y")
             <<" with a shape in the LAGOON store (bodies/"<<body_set_<<")";
    if(case_->run.out_shift > 0.0)
        std::cout<<", each output written "<<case_->run.out_shift<<" s later (the lag of the bodies)";
    std::cout<<std::endl;
    if(p->X10>0 && body_first_ == 0)
        std::cout<<"CORAL: NOTE the 6DOF bodies use bodies/"<<(p->A10==6 ? "cfd" : p->A10==3 ? "fnpf" : p->A10==2 ? "sflow" : "nhflow")
                 <<"_body; LAGOON plays only that set"<<std::endl;
    for(const std::pair<double, long long> &w : restart_waiting_)
        body_out_->output(w.first, w.second, cp_->time());
    restart_waiting_.clear();
}

void coral_reef3d::store_output(lexer *p, double t, long long step)
{
    if(p->mpirank!=0)
        return;
    store_mooring(p, t, step);
    store_nets(p, t, step);
    store_structure(p, t, step);
    if(body_out_)
        body_out_->output(t, step, cp_->time());
}

void coral_reef3d::store_mooring(lexer *p, double t, long long step)
{
    if(lagoon_mooring_off_)
        return;
    // every line in the frame of the fluid solver, its points: a dynamic line its nodes (tension: that of the
    // adjacent segments, their mean inside), a quasi-static one its catenary in 20 segments; each segment a line
    // cell of two points with the number of its line (LAGOON SPEC 10: a mooring set's cells are the segments)
    const coral::model &m = case_->m;
    const coral::Vec3 o = case_->fluid_origin;
    std::vector<float> xyz, tension;
    std::vector<int32_t> connectivity, offsets, line;
    int32_t nline = 0;
    auto add = [&](const std::vector<coral::Vec3> &x, const std::vector<double> &T)
    {
        const int32_t base = int32_t(xyz.size()/3);
        for(size_t i=0; i<x.size(); ++i)
        {
            for(int d=0; d<3; ++d)
                xyz.push_back(float(x[i](d) + o(d)));
            tension.push_back(float(T[i]));
            if(i > 0)
            {
                connectivity.push_back(base + int32_t(i) - 1);
                connectivity.push_back(base + int32_t(i));
                offsets.push_back(int32_t(connectivity.size()));
                line.push_back(nline);
            }
        }
        ++nline;
    };
    for(const auto &l : m.load_list)
    {
        if(const auto *hw = dynamic_cast<const coral::hawser*>(l.get()))
        {
            // a berthed ship's line from its chock to the bollard; once parted a point at the bollard
            std::vector<coral::Vec3> x(2);
            hw->ends(m, x[0], x[1]);
            if(hw->broken()) x[0] = x[1];
            const double T = hw->tension(m, cp_->time());
            add(x, {T, T});
        }
        else if(const auto *ms = dynamic_cast<const coral::mooring_system*>(l.get()))
            for(int k=0; k<ms->nlines(); ++k)
            {
                const std::vector<coral::Vec3> x = ms->line_nodes(k);
                const int N = ms->line_nseg(k);
                std::vector<double> T(x.size(), 0.0);
                for(int i=0; i<(int)x.size() && N>0; ++i)
                {
                    if(i==0)
                        T[i] = ms->line_tension(k, 0);
                    else if(i>=N)
                        T[i] = ms->line_tension(k, N-1);
                    else
                        T[i] = 0.5*(ms->line_tension(k, i-1) + ms->line_tension(k, i));
                }
                add(x, T);
            }
        else if(const auto *qs = dynamic_cast<const coral::mooring_qs*>(l.get()))
        {
            std::vector<coral::Vec3> x;
            std::vector<double> T;
            qs->shape(m, 20, x, T);
            add(x, T);
        }
        // the ropes and chains of the net systems
        else if(const auto *ns = dynamic_cast<const coral::net_system*>(l.get()))
            for(int k=0; k<ns->nparts(); ++k)
            {
                if(ns->part_kind(k) != coral::net_system::kind::rope)
                    continue;
                std::vector<coral::Vec3> x;
                std::vector<double> T;
                for(int b=0; b<ns->nbars(); ++b)
                {
                    const auto &q = ns->bars()[b];
                    if(q.part != k)
                        continue;
                    const double t = ns->bar_tension(m, b);
                    if(x.empty()) {x.push_back(ns->position(m, q.a)); T.push_back(t);}
                    else T.back() = 0.5*(T.back() + t);
                    x.push_back(ns->position(m, q.b));
                    T.push_back(t);
                }
                if(!x.empty())
                    add(x, T);
            }
    }
    if(!lagoon_mooring_)
    {
        if(nline==0 || line.empty())
        {
            lagoon_mooring_off_ = true;
            return;
        }
        const std::string solver = p->A10==6 ? "CFD" : p->A10==3 ? "FNPF" : p->A10==2 ? "SFLOW" : "NHFLOW";
        std::string run;
        if(p->plog)
            run = "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}";
        lagoon_mooring_ = std::make_unique<lagoon_particles>("./REEF3D_" + solver + ".lagoon", solver, "coral_mooring", "mooring",
                                                             "REEF3D_CORAL", run,
                                                             std::vector<lagoon_particles::field>{{"Tension", 1, false}}, 1, "lines",
                                                             std::vector<lagoon_particles::field>{{"line", 1, true}});
        std::cout<<"CORAL: "<<nline<<" mooring line"<<(nline>1 ? "s" : "")<<" in the LAGOON store (particles/coral_mooring)"<<std::endl;
    }
    if(!lagoon_mooring_->output(t, step, xyz.size()/3, xyz.data(), {tension.data()}, connectivity, offsets, {line.data()}))
    {
        lagoon_mooring_off_ = true;
        std::cout<<"CORAL: WARNING the mooring lines could not be written to the LAGOON store, no more outputs of them"<<std::endl;
    }
}

// the nets and the fabric of closed cages and skirts: their bars, and the edges of the fabric's triangles
void coral_reef3d::store_nets(lexer *p, double t, long long step)
{
    if(lagoon_net_off_ || case_->nets.empty())
        return;
    const coral::model &m = case_->m;
    std::vector<float> xyz, tension;
    std::vector<int32_t> connectivity, offsets, net;
    int32_t part0 = 0;
    for(const coral::net_system *s : case_->nets)
    {
        const int32_t base = int32_t(xyz.size()/3);
        const int n = s->nnodes();
        std::vector<float> T(n, 0.0f), w(n, 0.0f);
        auto edge = [&](int a, int b, int part, double f)
        {
            connectivity.push_back(base + a);
            connectivity.push_back(base + b);
            offsets.push_back(int32_t(connectivity.size()));
            net.push_back(part0 + part);
            for(int k : {a, b}) {T[k] += float(f); w[k] += 1.0f;}
        };
        for(int b=0; b<s->nbars(); ++b)
        {
            const auto &q = s->bars()[b];
            if(s->part_kind(q.part) == coral::net_system::kind::net)
                edge(q.a, q.b, q.part, s->twine_tension(m, b));
        }
        for(size_t k=0; k<s->cloths().size(); ++k)
        {
            const auto &q = s->cloths()[k];
            const double f = s->fabric_force(m, (int)k);
            for(int i=0; i<3; ++i)
                edge(q.n[i], q.n[(i+1)%3], q.part, f);
        }
        for(int i=0; i<n; ++i)
        {
            const coral::Vec3 x = s->position(m, i) + case_->fluid_origin;
            for(int d=0; d<3; ++d) xyz.push_back(float(x(d)));
            tension.push_back(w[i] > 0.0f ? T[i]/w[i] : 0.0f);
        }
        part0 += s->nparts();
    }
    if(net.empty())
    {
        lagoon_net_off_ = true;
        return;
    }
    if(!lagoon_net_)
    {
        const std::string solver = p->A10==6 ? "CFD" : p->A10==3 ? "FNPF" : p->A10==2 ? "SFLOW" : "NHFLOW";
        std::string run;
        if(p->plog)
            run = "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}";
        lagoon_net_ = std::make_unique<lagoon_particles>("./REEF3D_" + solver + ".lagoon", solver, "coral_net", "net", "REEF3D_CORAL", run,
                                                         std::vector<lagoon_particles::field>{{"Tension", 1, false}}, 1, "lines",
                                                         std::vector<lagoon_particles::field>{{"net", 1, true}});
        std::cout<<"CORAL: "<<net.size()<<" bars of nets in the LAGOON store (particles/coral_net)"<<std::endl;
    }
    if(!lagoon_net_->output(t, step, xyz.size()/3, xyz.data(), {tension.data()}, connectivity, offsets, {net.data()}))
    {
        lagoon_net_off_ = true;
        std::cout<<"CORAL: WARNING the nets could not be written to the LAGOON store, no more outputs of them"<<std::endl;
    }
}

void coral_reef3d::store_structure(lexer *p, double t, long long step)
{
    if(lagoon_structure_off_)
        return;
    coral::shape_mesh s;
    try
    {
        coral::structure_shape(case_->m, t, s);
    }
    catch(const std::exception &e)
    {
        lagoon_structure_off_ = true;
        std::cout<<"CORAL: WARNING the shape of the structure failed ("<<e.what()<<"), it is not written to the LAGOON store"<<std::endl;
        return;
    }
    if(s.empty())
    {
        // the first output decides: a model without members, beams or rotors has no shape
        if(!lagoon_structure_)
            lagoon_structure_off_ = true;
        return;
    }
    // in the frame of the fluid solver
    const coral::Vec3 o = case_->fluid_origin;
    std::vector<float> xyz(3*s.points.size());
    for(size_t i=0; i<s.points.size(); ++i)
        for(int d=0; d<3; ++d)
            xyz[3*i+d] = float(s.points[i](d) + o(d));
    std::vector<int32_t> body(s.body.begin(), s.body.end()), part(s.part.begin(), s.part.end());
    std::vector<int32_t> connectivity, offsets;
    connectivity.reserve(3*s.tri.size());
    offsets.reserve(s.tri.size());
    for(const auto &tri : s.tri)
    {
        for(int q=0; q<3; ++q)
            connectivity.push_back(int32_t(tri[q]));
        offsets.push_back(int32_t(connectivity.size()));
    }
    if(!lagoon_structure_)
    {
        const std::string solver = p->A10==6 ? "CFD" : p->A10==3 ? "FNPF" : p->A10==2 ? "SFLOW" : "NHFLOW";
        std::string run;
        if(p->plog)
            run = "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}";
        lagoon_structure_ = std::make_unique<lagoon_particles>("./REEF3D_" + solver + ".lagoon", solver, "coral_structure", "structure",
                                                               "REEF3D_CORAL", run,
                                                               std::vector<lagoon_particles::field>{{"body", 1, true}}, 1, "polys",
                                                               std::vector<lagoon_particles::field>{{"part", 1, true}});
        std::cout<<"CORAL: the structure in the LAGOON store (particles/coral_structure): "<<s.tri.size()<<" triangles"<<std::endl;
    }
    if(!lagoon_structure_->output(t, step, xyz.size()/3, xyz.data(), {body.data()}, connectivity, offsets, {part.data()}))
    {
        lagoon_structure_off_ = true;
        std::cout<<"CORAL: WARNING the structure could not be written to the LAGOON store, no more outputs of it"<<std::endl;
    }
}

// the rule of the outputs of the 6DOF bodies (6DOF_obj_print_vtp.cpp), for a run without them
namespace
{
    bool store_surface_interval(lexer *p)
    {
        return p->A10==2 || ((p->A10==3 || p->A10==5) && p->P19==2);
    }

    // start, end and interval of the windows: those of the volume (P 35) and, but in CFD, those of the surface (P 185)
    std::vector<std::array<double,3>> store_windows(lexer *p)
    {
        std::vector<std::array<double,3>> w;
        if(p->A10!=2)
            for(int q=0; q<p->P35; ++q)
                w.push_back({p->P35_ts[q], p->P35_te[q], p->P35_dt[q]});
        if(p->A10!=6)
            for(int q=0; q<p->P185; ++q)
                w.push_back({p->P185_ts[q], p->P185_te[q], p->P185_dt[q]});
        return w;
    }
}

void coral_reef3d::store_timing(lexer *p)
{
    // the next multiple of the interval after the current time (a restart continues there), each window from its start
    const double dt = store_surface_interval(p) ? p->P182 : p->P30;
    store_next_ = dt > 0.0 ? (std::floor(p->simtime/dt + 1.0e-9) + 1.0)*dt : 0.0;
    if(p->P15==1 && dt > 0.0)
        store_count_ = (long long)std::floor(p->simtime/dt + 1.0e-9);
    const std::vector<std::array<double,3>> w = store_windows(p);
    store_window_.assign(w.size(), 0.0);
    for(size_t q=0; q<w.size(); ++q)
    {
        store_window_[q] = w[q][0];
        if(w[q][2] > 0.0)
            while(store_window_[q] < p->simtime - 1.0e-9*std::max(1.0, std::fabs(p->simtime)))
                store_window_[q] += w[q][2];
    }
}

bool coral_reef3d::store_due(lexer *p, double t)
{
    bool due = false;
    if(p->A10==6 || p->A10==2 || ((p->A10==3 || p->A10==5) && (p->P19==1 || p->P19==2)))
    {
        const bool surface = store_surface_interval(p);
        const int every = surface ? p->P181 : p->P20;
        const double dt = surface ? p->P182 : p->P30;
        if(dt > 0.0)
        {
            if(t > store_next_)
            {
                due = true;
                while(store_next_ < t)
                    store_next_ += dt;
            }
        }
        else if(every > 0 && p->count%every==0)
            due = true;
    }
    const std::vector<std::array<double,3>> w = store_windows(p);
    for(size_t q=0; q<store_window_.size() && q<w.size(); ++q)
        if(t > store_window_[q] && t >= w[q][0] && t <= w[q][1] + 0.5*w[q][2])
        {
            due = true;
            store_window_[q] += w[q][2];
        }
    return due;
}

void coral_reef3d::bcast(double *v, int n)
{
    if(p_->mpi_size > 1 && n > 0)
        MPI_Bcast(v, n, MPI_DOUBLE, 0, pgc_->mpi_comm);
}

void coral_reef3d::check_ranks(const char *where)
{
    if(p_->mpi_size < 2)
        return;
    // pose and velocities of the bodies and the generalized coordinates: the same on every rank
    const coral::model &m = case_->m;
    std::vector<double> v;
    v.push_back(cp_->time());
    for(const auto &b : m.bodies)
    {
        for(int i=0; i<3; ++i)
            v.push_back(b.x(i));
        for(int i=0; i<9; ++i)
            v.push_back(b.R(i/3, i%3));
        for(int i=0; i<3; ++i)
            v.push_back(b.v(i));
        for(int i=0; i<3; ++i)
            v.push_back(b.w(i));
    }
    for(int i=0; i<m.cq.size(); ++i)
        v.push_back(m.cq(i));
    for(int i=0; i<m.cv.size(); ++i)
        v.push_back(m.cv(i));
    const int n = (int)v.size();
    std::vector<double> lo(n), hi(n);
    MPI_Allreduce(v.data(), lo.data(), n, MPI_DOUBLE, MPI_MIN, pgc_->mpi_comm);
    MPI_Allreduce(v.data(), hi.data(), n, MPI_DOUBLE, MPI_MAX, pgc_->mpi_comm);
    double d = 0.0;
    for(int i=0; i<n; ++i)
        d = std::max(d, hi[i] - lo[i]);
    if(d > 0.0 && !rank_diff_told_ && p_->mpirank==0)
        std::cout<<"CORAL: WARNING the ranks differ in the state of the model after "<<where<<" at t = "<<cp_->time()
                 <<" (largest difference "<<d<<")"<<std::endl;
    if(d > 0.0)
        rank_diff_told_ = true;
}
