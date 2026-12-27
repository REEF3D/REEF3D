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
// REEF3D::CORAL: the stones of REEF3D::DEM (dem.txt, E 10 1) in the resolved water of REEF3D::CFD or NHFLOW as bodies under, beside and
// on the dynamic lines (keyword rocks <name> fluid). The stones move, touch each other, the bed and the water in the flow solver;
// here is only what the lines need. Per fluid step (coral/reef3d/coral_dem_link):
//   1. set_bodies: the stones near the lines as they are at the start of the step, with the velocity they have during it (their step comes before
//      that of CORAL), the same on every rank
//   2. the steps of CORAL inside the fluid step: the stones go on with that velocity, the lines push (line_obstacles)
//   3. loads: the mean force and moment of the lines on every stone, taken by REEF3D::DEM in the next fluid step
// The position of a stone is that of CORAL's frame. No header of REEF3D but dem_core.h (no flow solver in it).

#ifndef CORAL_FLUID_ROCKS_H_
#define CORAL_FLUID_ROCKS_H_

#include"dem_core.h"
#include"coral/core/coral_load.h"
#include"coral/core/coral_state.h"
#include"coral/mooring/coral_obstacles.h"
#include"coral/rock/coral_rock_index.h"
#include<string>
#include<unordered_map>
#include<vector>

namespace coral
{
    class fluid_rocks : public load, public line_obstacles
    {
    public:
        explicit fluid_rocks(const std::string &name, double reach) : name_(name), reach_(reach) {}
        double reach() const {return reach_;}              // radius and margin of the thickest line or point: so far the level sets go

        // the shapes stay those of the DEM; bodies: x, q, v, w, shape, fixed, active, id (its number in dem.txt)
        void set_shapes(const std::vector<dem_shape> *s) {shapes_ = s;}
        void set_bodies(std::vector<dem_body>, double t);
        bool connected() const {return shapes_ != nullptr;}
        // where the lines and points are: boxes (xmin ymin zmin xmax ymax zmax) of pieces of them, grown by the reach
        static void boxes(const model&, double grow, std::vector<double>&);

        // of the lines on stone id since set_bodies: the mean force and moment about its centre; c: how much the force
        // changes with the velocity of the stone [N s/m], cr: with that of its rotation [N m s] (see rock_bed: light rocks)
        struct line_force {int id; Vec3 F, T; double c, cr;};
        void loads(std::vector<line_force>&) const;

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void eval(const model&, double, VecX&) const override {}
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // line_obstacles (id: that of the stone)
        void find(const Vec3 &x, double r, double margin, std::vector<obstacle_contact>&) const override;
        double top(double x, double y, double r) const override;
        void push(int id, const Vec3 &P, const Vec3 &xb, double dt, double c) override;

    private:
        void index();
        [[noreturn]] void missing() const;
        std::string name_;
        double reach_ = 0.3;
        const std::vector<dem_shape> *shapes_ = nullptr;
        std::vector<dem_body> b_;
        rock_index index_;
        std::unordered_map<int, int> of_;      // id -> place in b_
        std::vector<Vec3> J_, H_, Js_;         // impulse and its moment since set_bodies; the impulse of this step
        std::vector<double> c_, cr_;
        double T_ = 0.0;                       // time since set_bodies
        int steps_ = 0;
        double Fline_ = 0.0;                   // the largest force of the lines on a stone in the last step
        int touch_ = 0;                        // stones that a line pushed in the last step
    };
}

#endif
