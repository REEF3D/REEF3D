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
// REEF3D::CORAL: a solid that cracks, yields and breaks as a part of a CORAL model (a concrete column hit by a ship, a tower foot, a
// bracket under a dropped object), and the bodies that strike it.
//
// The solid is that of coral_fem_solid.h: explicit finite elements with concrete, reinforcement and steel, failure, fragments and
// contact, in steps of its own far below those of the model. Its interfaces are nodes in boxes, rigidly tied to bodies or to the
// ground (fem_solid::add_holder). A body that strikes the solid has a piece of the mesh on it, the bow of a ship or the corner of a
// container: held entirely it is a rigid block of that shape, held at its back only it deforms and crushes too. The contact between
// the pieces is that of the solid solver.
//
// Coupling. In a step of the model from t to t + h the solid runs from its state at t while its interfaces go with constant velocities
// to the trial positions of the bodies at t + h. The bodies get its impulse: the mean force Fm over the step, as the force at t + h with which
// the generalized-alpha method gives them just that change of momentum. The work of the solid on the interfaces is then the work done on
// the bodies, so the coupling neither drives nor damps an oscillation (a force taken at the end of the step does: the fast vibrations of
// the solid then grow). Newton's method asks for the forces at many trial states. Between two runs they are linear,
//   Fm = F_run + G (x - x_run),
// G at the start from runs with the interfaces moved a little, one by one, then corrected with the difference that every further
// run shows (Broyden), so it follows the damage. A step is run again when the state has moved so far from the last run that the error of
// the straight line exceeds the tolerance (relative to the largest force so far or the weight), at most max_runs times. What is
// left of it is carried to the next step, so that no impulse is lost.
// The inertia of the tied nodes is a rigid one on the bodies.
//
// The static equilibrium of the model takes the elastic stiffness (solid_part). At the start the solid is put into its elastic
// equilibrium under its weight between the interfaces; a solid that is overloaded by it cracks in the first steps.
//
// Water (set_water; coral_breaking_water.h): pressure on the surface as it is, buoyancy of the parts that break off, flooding through the
// holes. Taken once per step in the middle of it, where the solid goes with its present velocity; the water that has come in acts on the
// bodies with its weight, by its pressure, and with its mass.
//
// After the damage ('freeze', or 'freeze_quiet': nothing has failed for a while) the finite elements can stop: what hangs on the
// interfaces goes on as an elastic part (solid_part) with the stiffness of the damaged elements, E (1 - d), none for the failed ones, and the
// forces that it had there (mean of the last 100 steps, so that no vibration stays in them). Water and flooding go on; parts that have broken off are left behind, and the contact
// between the parts of the solid ends, so the striking ship should be clear of it. Broken edges that press on each other keep the force of that
// moment but lose their stiffness: two halves that only rest on each other are not held. So the damaged floater can be followed for minutes.
// 'thaw <t1> <t2>': the finite elements go on from t1 to t2 with the damage that they had (the largest wave: does the hole grow), then
// they stop again.
//
// Checkpoints: the finite elements with their cracks, fragments and contacts; the run goes on bit by bit. freeze and thaw can be others in
// the restart.

#ifndef CORAL_BREAKING_SOLID_H_
#define CORAL_BREAKING_SOLID_H_

#include"coral/core/coral_body.h"
#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/solid/coral_breaking_water.h"
#include"coral/solid/coral_solid_part.h"
#include<array>
#include<deque>
#include<functional>
#include<limits>
#include<memory>
#include<ostream>
#include<string>
#include<vector>

namespace coral
{
    class fem_solid;
    class solid_water;

    struct breaking_solid_settings
    {
        double tol = 1.0e-3;        // of the forces within a step
        int max_runs = 4;           // of the solid per step
        double rho_inf = 0.8;       // of the time integration of the model
        Vec3 g = Vec3::Zero();
        std::ostream *msg = nullptr;
        double freeze = std::numeric_limits<double>::infinity();            // the finite elements stop at this time
        std::vector<std::array<double,2>> thaw;                             // they run again from .. to .., in this order
        double freeze_quiet = std::numeric_limits<double>::infinity();      // or when nothing has failed for so long after the first failure
    };

    class breaking_solid : public load
    {
    public:
        // read: puts the description (fem.dat, with a lattice) into a new solid, called for the elastic twin and the solid itself
        breaking_solid(model&, const std::string &name, const std::function<void(fem_solid&)> &read,
                       const std::vector<solid_interface>&, const breaking_solid_settings&);
        ~breaking_solid() override;

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {for(int i : ib_) if(i >= 0) b.push_back(i);}
        void initialize(const model&, double t0) override;
        void static_mode(const model&, double t, bool on) override;
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t&) override;

        // before the run; waves null: still water
        void set_water(std::shared_ptr<const wave_kinematics>, const breaking_water_settings&);
        const breaking_water *water() const {return water_.get();}
        bool frozen() const {return frozen_ != nullptr;}
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void integrator(double rho_inf);                        // when it is known later than the constructor
        const fem_solid &solid() const {return *base_;}         // at the last step
        const solid_part &elastic() const {return *twin_;}
        long runs() const {return total_runs_;}
        // the surface as it is: nodes, displacement since the start, faces, von Mises stress and damage of the elements behind them
        void surface(std::vector<Vec3> &x, std::vector<Vec3> &u, std::vector<std::array<int,4>> &faces, std::vector<double> &von_mises,
                     std::vector<double> &damage) const;

    private:
        struct pose {Vec3 x, v, w; Mat3 R;};                    // w global
        void gather(const model&, std::vector<pose>&) const;
        VecX difference(const std::vector<pose>&, const std::vector<pose>&) const;      // displacements, rotations (global)
        VecX turned(const VecX&, const Mat3&) const;            // blocks of three times R
        double size(const VecX &F) const;                       // norm of forces and moments
        void targets(fem_solid&, const std::vector<pose>&) const;
        // force (global) and moment (axes that turn with the body since the reference) on every interface, mean over the step
        VecX mean_forces(const fem_solid&, double h) const;
        VecX forces_turned(const VecX&, const Mat3&) const;     // the forces times R
        void probe(double h) const;                             // G_ from runs with the interfaces moved a little, one by one
        void run(const std::vector<pose>&, double t) const;
        VecX mean_now(const model&, double t) const;
        void at_end(const VecX &Fm, VecX &a1, VecX &f1) const;
        Mat3 frame(const std::vector<pose>&) const;             // rotation of G since the reference
        struct tied {double m = 0.0; Vec3 s = Vec3::Zero(); Mat3 J = Mat3::Zero();};    // body axes, about its centre
        std::vector<breaking_water::pose> water_poses(const std::vector<pose>&) const;
        void load_water(fem_solid&, double t, double h) const;  // the loads for the step from t to t + h
        void inertia(const model&, const std::vector<tied>&, VecX &f) const;
        void water_mass(const std::vector<pose>&);
        std::unique_ptr<solid_part> elastic_part(const fem_solid&);     // and fnode_
        template<class S> void state(S&);
        void freeze(const model&, double t);
        void thaw(const model&, double t);
        void start_forces(const std::vector<pose>&, double t);  // at rest in the present state, moving with its interfaces
        void frozen_positions(const model&, std::vector<Vec3>&) const;
        VecX frozen_forces(const model&, double t) const;       // on the interfaces: force global, moment in body axes
        void frozen_eval(const model&, double t, VecX &f) const;

        std::string name_;
        breaking_solid_settings set_;
        std::vector<int> ib_;
        std::vector<std::string> ibname_;
        std::vector<Vec3> xr_;                                  // reference
        std::vector<Mat3> Rr_;
        int frame_ = 0;
        double L_ = 1.0, weight_ = 0.0, mass_ = 0.0;
        std::vector<tied> tied_, tiedw_;                        // the nodes; these and the water inside
        std::vector<solid_interface> si_;
        std::unique_ptr<solid_part> twin_;
        std::unique_ptr<fem_solid> base_;                       // at the last converged step
        mutable std::unique_ptr<fem_solid> trial_;              // at the end of the last run
        bool started_ = false, static_ = false;
        double tb_ = 0.0;
        double am_, af_, gam_;
        VecX fn_, an_, carry_, mean_;                           // force and its accelerations at tb_, impulse still to give, mean force of the last step

        // the runs of the present step
        mutable double trun_ = 0.0;
        mutable int runs_ = 0;
        mutable bool failed_ = false;
        mutable std::vector<pose> prun_;
        mutable VecX Frun_;
        mutable MatX G_;
        VecX D_;                                                // weights of the motions in its corrections
        mutable double hG_ = -1.0;                              // step and number of the step of the last probe()
        mutable long nG_ = 0;
        mutable double miss_ = 1.0, Fmax_ = 0.0;
        mutable long total_runs_ = 0;
        long nstep_ = 0;
        int step_runs_ = 0, neroded_ = 0, nfrag_ = 0;

        std::unique_ptr<breaking_water> water_;
        std::unique_ptr<solid_water> twater_;                   // on the elastic twin: the static equilibrium
        int wversion_ = -1;                                     // surface version that water_ knows
        mutable VecX lid_;                                      // mean forces of the water on the interfaces themselves
        mutable double tw_ = 0.0;                               // time of the sea in the frozen state

        // after the damage
        std::unique_ptr<solid_part> frozen_;
        std::vector<int> fnode_;                                // its surface nodes in the finite elements
        std::vector<Vec3> fperm_;                               // lasting displacement of these, axes of the frame
        VecX foff_;                                             // the forces at rest: force (axes of the frame), moment (body axes)
        struct rates {Vec3 x, v, w, vd, wd; Mat3 R;};
        struct record {double t = 0.0; VecX F; std::vector<rates> b;};
        std::deque<record> last_;                               // the last steps of the finite elements
        std::vector<Vec3> xf_;                                  // positions of all nodes at the last step
        double tquiet_ = 0.0, Dquiet_ = 0.0, tstop_ = 0.0;      // next time to stop
        size_t nthaw_ = 0;
    };
}

#endif
