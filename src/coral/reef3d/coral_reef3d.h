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
// REEF3D::CORAL inside REEF3D (Z 40 1): runs the CORAL model of coral.txt in the case folder alongside the
// fluid solver (CFD, NHFLOW, FNPF, SFLOW), in step with the fluid time: each fluid step from simtime to
// simtime + dt is covered by CORAL steps of at most the dt of coral.txt. Every rank holds the same model
// and computes the same motion; rank 0 reads coral.txt and broadcasts it, and writes the time series to
// REEF3D_CORAL/. The CORAL side of the coupling is coral::coupling (coral/io/coral_coupling.h); this
// class adds REEF3D: MPI, the sampling of the fluid and the interface of the 6DOF bodies:
// * fluid_body: CORAL is the external dynamics of the 6DOF bodies (6DOF_external.h, FNPF two-way; FNPF
//   and NHFLOW one-way); two-way, the CORAL step of a fluid step happens inside the fluid step
// * fluid_member: the hull loads of a one-way 6DOF body in strips along a CORAL member
// * fluid_kinematics: the Morison members, mooring lines and nets of coral.txt take the velocity and free
//   surface of the resolved fluid (FNPF, NHFLOW, SFLOW, CFD), sampled at their points at every fluid time level
//   (after the fluid step, or at its first stage with two-way bodies)
// * the nets of coral.txt act on the water of CFD and NHFLOW (coral_farm_link, momentum_sink)
// * rocks <name> fluid: the mooring lines, anchors and clump weights lie on the stones of REEF3D::DEM in CFD and NHFLOW,
//   both ways (coral_dem_link)
// * fluid_coupling record: a journal of all of it for the standalone CORAL (replay)
// * P 18: the mooring lines and the structure's shape to the LAGOON store with every output; the bodies with a shape
//   (shape <body> stl ...) as rigid bodies (bodies/<solver>_body, the set LAGOON plays as floating bodies; beside the
//   fluid solver's own 6DOF bodies in the same set, numbered after them, so that a passing ship of the grid and the
//   ships moored in CORAL play together; in coral_body when they follow the fluid by a lag: their mesh once, the motion
//   per output). In the time
//   of the fluid (excitation fluid: CORAL's time - the lag) the bodies of an output are written once CORAL is that lag
//   past it, with the output's time and step (between two CORAL steps interpolated); the outputs of the last lag
//   seconds of a run have none. Not continued after a restart.

#ifndef CORAL_REEF3D_H_
#define CORAL_REEF3D_H_

#include"6DOF_external.h"
#include<mpi.h>
#include<functional>
#include<memory>
#include<string>
#include<vector>

class lexer;
class ghostcell;
class coral_fluid_sampler;
class coral_farm_link;
class coral_dem_link;
class dem;
class coral_sheet_fnpf;
class coral_skirt_fnpf;
class fdm_fnpf;
class fdm_nhf;
class coral_cage_walls;
class lagoon_particles;
class lagoon_bodies;

namespace coral
{
    class coral_case;
    class coupling;
    class body_motion_output;
}

class coral_reef3d : public sixdof_external
{
public:
    coral_reef3d(lexer*, ghostcell*);
    ~coral_reef3d();

    // set up at p->simtime (consistent accelerations, first output)
    void ini(lexer*, ghostcell*);
    // advance from p->simtime to p->simtime + p->dt (nothing to do when the fluid bodies already did)
    void step(lexer*, ghostcell*);
    // the same to the time t1, the end of a fluid step that is already in p->simtime (SFLOW on a device)
    void step_to(lexer*, double t1);
    // sampling of the fluid for fluid_kinematics (set by the driver before ini: FNPF, NHFLOW, SFLOW, CFD)
    void set_sampler(coral_fluid_sampler*);
    // shells on the free surface of FNPF (fluid_sheet, coral_sheet_fnpf.h): set_fnpf by the driver before ini; true from
    // sheet_changed after ini when the free surface was lowered by the draft of the shells (the driver then renews the
    // discretisation); sheet_step: the fluid step (the call that makes it) with the shells
    void set_fnpf(lexer*, fdm_fnpf*, ghostcell*);
    // walls of the water in NHFLOW (bag or skirt ... wall, coral_cage_wall.h): set_nhflow by the driver before ini;
    // walls_changed after ini: the free surface was changed (the level inside a bag). text_has_walls: rank 0 looks into coral.txt
    void set_nhflow(fdm_nhf*);
    bool walls_changed() const {return walls_changed_;}
    // the stones of REEF3D::DEM (rocks <name> fluid): set_dem by the driver before ini, CFD and NHFLOW
    void set_dem(dem *d) {dem_ = d;}
    static bool text_has_walls(MPI_Comm);
    bool has_sheet() const {return sheet_ != nullptr;}
    bool sheet_changed() const {return sheet_changed_;}
    void sheet_step(lexer*, ghostcell*, const std::function<void()> &fluid);
    // the pressures on the free surface for the fluid step that begins (skirt_loss)
    void surface_step(lexer*, ghostcell*);

    // checkpoints (P 48, I 45): the state of CORAL, the same on all ranks (that of rank 0 is written);
    // restart before ini: ini continues the outputs and takes the state instead of setting up
    void ckpt_state(std::vector<double>&) const;
    void restart(const std::vector<double>&);
    // the time series and the journal on disk
    void flush();

    // external dynamics of the 6DOF bodies of the fluid solver (fluid_body, fluid_member)
    bool drives(int n) const override;
    bool one_way(int n) const override;
    bool strips(int n, Eigen::Vector3d &a, Eigen::Vector3d &e, double &L, int &ns) const override;
    void fluid_strips(int n, double t, const std::vector<double> &F) override;
    void connect(int n, double mass, const Eigen::Vector3d &c, const Eigen::Matrix3d &R, const Eigen::Matrix3d &I) override;
    bool predictor() const override;
    void fluid_loads(double t, const std::vector<vec6> &F, const std::vector<mat6> &A, bool provisional) override;
    void advance(double t0, double t1) override;
    void predict(int n, double t, Eigen::Vector3d &c, Eigen::Matrix3d &R, Eigen::Vector3d &v, Eigen::Vector3d &w) override;
    void state(int n, double t, Eigen::Vector3d &c, Eigen::Matrix3d &R, Eigen::Vector3d &v, Eigen::Vector3d &w) override;
    // P 18: the objects of CORAL in the LAGOON store, at the outputs of the 6DOF bodies, or without 6DOF bodies (X 10 0)
    // at the outputs they would have (6DOF_obj_print_vtp.cpp: P 181/P 182 and the windows P 185; NHFLOW and FNPF with
    // P 19 1: P 20/P 30; CFD: P 20/P 30 and the windows P 35):
    // * particles/coral_mooring: the mooring lines of coral.txt (dynamic and quasi-static; role "mooring", Tension at
    //   the points, each segment a line cell of two points with the number of its line, as LAGOON reads mooring sets)
    // * particles/coral_net: the nets and the fabric of closed cages and skirts of coral.txt (role "net", Tension at the
    //   nodes: per twine, or the principal force per length of the fabric), their ropes are with the mooring lines
    // * particles/coral_structure: the shape of the structure (coral/io/coral_shape.h: hulls and members as tubes,
    //   the beam elements, the blades, hubs and nacelles of the rotors; role "structure", triangles, the CORAL body of
    //   each point, the part of each triangle: 1 hull and members, 2 beam elements, 3 blades, 4 hub and nacelle)
    void store_output(lexer*, double t, long long step) override;

private:
    void fail(const std::string&);
    void store_mooring(lexer*, double t, long long step);
    void store_nets(lexer*, double t, long long step);
    void store_structure(lexer*, double t, long long step);
    void store_bodies(lexer*);          // sets body_out_ up, at the start of the run or after a restart
    // the outputs to the LAGOON store without 6DOF bodies: the next output time of the interval and of each window
    // (set at ini and after a restart), and whether there is one at the end of a fluid step at time t
    void store_timing(lexer*);
    bool store_due(lexer*, double t);
    double store_next_ = 0.0;
    std::vector<double> store_window_;
    long long store_count_ = 0;
    bool load_state(const std::vector<double>&);
    void sample_kinematics(double t);   // the fluid at the points of the sampled kinematics at time t
    // several ranks: every rank advances the same model; its input from the fluid is broadcast from
    // rank 0 (bit for bit the same on all ranks), and after each step the state of the model is
    // compared over the ranks (a warning at the first difference)
    void bcast(double *v, int n);
    void check_ranks(const char *where);
    bool rank_diff_told_ = false;

    lexer *p_ = nullptr;
    ghostcell *pgc_ = nullptr;
    std::unique_ptr<coral::coral_case> case_;
    std::unique_ptr<coral::coupling> cp_;
    std::unique_ptr<coral_fluid_sampler> sampler_;
    std::unique_ptr<coral_farm_link> farm_;    // nets and fish acting on the water
    std::unique_ptr<coral_dem_link> stones_;   // the lines on the stones of REEF3D::DEM
    dem *dem_ = nullptr;
    bool sampler_told_ = false;
    std::unique_ptr<coral_sheet_fnpf> sheet_;
    std::unique_ptr<coral_skirt_fnpf> skirt_;       // the reaction of skirt_loss on the water of FNPF ('reaction')
    fdm_fnpf *cf_ = nullptr;
    bool sheet_changed_ = false;
    std::unique_ptr<coral_cage_walls> walls_;
    fdm_nhf *dn_ = nullptr;
    bool walls_changed_ = false;
    std::vector<double> restart_state_;
    std::vector<double> walls_state_;       // of the walls of the water, until they are set up
    bool restart_ = false;
    std::unique_ptr<lagoon_particles> lagoon_mooring_;
    bool lagoon_mooring_off_ = false;   // no mooring lines, or the store could not be written
    std::unique_ptr<lagoon_particles> lagoon_net_;
    bool lagoon_net_off_ = false;       // no nets, or the store could not be written
    std::unique_ptr<lagoon_particles> lagoon_structure_;
    bool lagoon_structure_off_ = false; // no shape (no members, beams or rotors), or the store could not be written
    // the bodies with a shape (rank 0; coral/io/coral_shape.h)
    std::unique_ptr<lagoon_bodies> lagoon_bodies_;
    std::unique_ptr<coral::body_motion_output> body_out_;
    std::vector<std::pair<double, long long>> restart_waiting_; // its outputs that waited at the checkpoint (time, step)
    std::string body_set_;
    int body_first_ = 0;                // the number of CORAL's first body in the set (after the fluid solver's)
};

#endif
