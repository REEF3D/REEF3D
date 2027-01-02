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
// REEF3D::CORAL: nets and lines hanging on supports whose motion somebody else computes: a 6DOF body of the fluid solver,
// or none (fixed nets). A model of its own with one net_system and its time integration, for the adapters of REEF3D's
// X 310 and X 320 (coral/reef3d). Per time step: the supports to their positions at its end (move), then advance(). A
// step can be repeated with other support positions (the stages of a Runge-Kutta step): each advance() starts from the
// state at the last accept().

#ifndef CORAL_HUNG_H_
#define CORAL_HUNG_H_

#include"coral/aqua/coral_net.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_sampled_kinematics.h"
#include<memory>
#include<vector>

namespace coral
{
    class hung_system
    {
    public:
        hung_system(double rho, double g, const std::string &name);

        // nodes on supports, by their index; all other nodes of net() are free
        void support(int node);
        const std::vector<int> &supports() const {return sup_;}

        net_system &net() {return *net_;}
        const net_system &net() const {return *net_;}
        const model &mbs() const {return m_;}
        sampled_kinematics &fluid() {return *kin_;}

        // after the set-up of net(): the static shape if asked (hanging in still water with the present supports), the
        // consistent state at t0
        void start(double t0, bool static_shape);

        // supports at the end of the step (the order of supports()); velocities from the accepted positions
        void move(const std::vector<Vec3> &x);
        // from the accepted state to t + h (sub-steps where Newton does not converge); throws if that fails
        void advance(double h);
        // the shape at rest was found (start with static_shape)
        bool rested() const {return rested_;}
        void accept();
        double time() const {return t_;}            // of the accepted state

        // the force of the net and its lines on support k (0 .. supports().size()-1), on all supports
        Vec3 force(int k) const {return F_[k];}

        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

    private:
        void keep();
        bool to(double t0, double h, const std::vector<Vec3> &a, const std::vector<Vec3> &b);
        void forces(double t);

        std::string name_;
        model m_;
        net_system *net_ = nullptr;
        std::shared_ptr<sampled_kinematics> kin_;
        timeint ti_;
        std::vector<int> sup_;
        std::vector<Vec3> xs_, xs1_;                // supports: accepted, at the end of the step
        std::vector<Vec3> F_;
        double t_ = 0.0, h_ = 0.0;
        std::vector<double> kept_;
        bool stepped_ = false, rested_ = true;
    };
}

#endif
