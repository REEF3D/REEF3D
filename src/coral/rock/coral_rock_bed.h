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
// REEF3D::CORAL: movable rocks (scour protection, a rock berm on a cable) with the discrete element core of REEF3D::DEM
// (src/dem_core.h: rigid particles of any shape, non-smooth contact dynamics, no flow solver).
//
// The rocks are read from a file in the format of REEF3D::DEM (dem.txt: material, wall_material, shape, wall, particle, fixed,
// block, release). Per step of CORAL:
//   * the dynamic lines take the rocks near them as they are at the start of the step (line_obstacles) and give back their impulse
//   * then the rocks move over the step: weight and buoyancy, the impulses of the lines, waves and current, the contacts with each
//     other and with the walls
//
// Water on a rock (volume V, equivalent diameter d, A = pi/4 d^2, velocity v, water u):
//   drag 1/2 rho Cd A p e |u - v| (u - v) (implicit), lift 1/2 rho Cl A e |u_h|^2 upwards, pressure of the accelerated
//   water rho V du/dt, added mass rho V Ca (du/dt - dv/dt). e (0 to 1): how much of the rock is seen from above, p (0 to 1): how far it stands
//   out of the bed around it, (z_top - z_bed)/d + 1/2; a rock that falls has both 1. The water is taken at the top of the rock,
//   e and p every sqrt(d/g)/4 (some twenty times a second for rocks of 0.35 m). A rock out of the water or in the water surface has the
//   share of these forces and of its buoyancy that is under the surface. The rocks do not act on the water.
// With a resolved fluid (fluid_kinematics) the water at every rock that can move is sampled from it, as at the nodes of the lines.
//
// Dropped rocks (release): a rock waits until its place is free of the rocks that are there, so that none is let go inside another one.
//
// Light rocks: a line takes the velocity of a rock from the start of the step, so its contact (kb, cb) can shake a rock that is light
// against (cb + kb dt) d l dt. Such a rock gets the missing inertia while a line touches it; rocks of more than twice that
// mass (some 50 kg at dt 0.01 s, kb 1e6, cb 3e4, d 0.3 m) are left as they are.

#ifndef CORAL_ROCK_BED_H_
#define CORAL_ROCK_BED_H_

#include"dem_core.h"
#include"coral/core/coral_load.h"
#include"coral/core/coral_state.h"
#include"coral/hydro/coral_pile_flow.h"
#include"coral/hydro/coral_waves.h"
#include"coral/mooring/coral_obstacles.h"
#include<algorithm>
#include<array>
#include<fstream>
#include<memory>
#include<string>
#include<unordered_map>
#include<vector>

namespace coral
{
    struct rock_props
    {
        double rho = 1025.0;
        double Cd = 1.0, Cl = 0.4, Ca = 0.5;
        double dt = 0.0;               // largest step of the rocks [s]; 0: 0.055 sqrt(d/g), 0.0104 s for rocks of 0.35 m
        int iterations = 150;          // at most, of the contact solver per step (a pile of 1800 rocks: overlap below 1 mm)
        bool floor = false;            // the seabed under the rocks if the file has no wall that faces up: z = z0 + sx x + sy y
        double z0 = 0.0, sx = 0.0, sy = 0.0;
        double reach = 0.3;            // radius and margin of the thickest line [m]: so far the level sets of STL shapes go
        bool frozen = false;           // the rocks do not move (a rigid bed of the same shape)
    };

    class rock_bed : public load, public line_obstacles
    {
    public:
        // file: dem.txt; STL files relative to its folder
        rock_bed(const std::string &name, const std::string &file, const rock_props&, const Vec3 &gravity);
        void set_water(std::shared_ptr<const wave_kinematics> w) {waves_ = std::move(w);}
        void set_pile(std::shared_ptr<const pile_flow> p) {pile_ = std::move(p);}
        void set_current(const Vec3 &u) {cur_ = u;}
        void set_current_profile(const std::vector<double> &z, const std::vector<Vec3> &u);
        // positions and rotations every dt: per output the time (double) and per rock x y z qw qx qy qz (float; NaN: not released)
        // after a restart the file goes on after its last output before the restart
        void set_output(const std::string &file, double dt);
        void no_output() {odt_ = 0.0;}         // the ranks other than 0 of a coupled run

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override {}
        void commit(const model&, double t, double dt) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // line_obstacles
        void find(const Vec3 &x, double r, double margin, std::vector<obstacle_contact>&) const override;
        double top(double x, double y, double r) const override;
        void push(int id, const Vec3 &P, const Vec3 &xb, double dt, double c) override;

        const dem_core &dem() const {return core_;}
        int moving() const {return (int)(kin_.size() - std::count(kin_.begin(), kin_.end(), -1));}     // rocks that are not held
        // the triangles of the rocks that are there, appended (indices into pts)
        void surface(std::vector<Vec3> &pts, std::vector<std::array<int,3>> &tri) const;
        // the water on rock i as in the last step: the shares e and p, the velocity
        double seen(int i) const {return e_[i];}
        double stands_out(int i) const {return p_[i];}
        double submerged(int i) const {return s_[i];}      // the share under the water surface
        Vec3 water(int i) const {return u_[i];}

    private:
        void read(const std::string &file);
        void release(double t);
        void index_bodies();
        void exposure(double t);
        bool place_free(int i) const;
        Vec3 water_point(int i) const;
        void water_loads(double t);
        Vec3 current_at(double z) const;
        void write(double t);
        long cell(double x, double y) const;

        std::string name_;
        rock_props pr_;
        dem_core core_;
        std::vector<double> trel_;         // release times
        std::shared_ptr<const wave_kinematics> waves_;
        std::shared_ptr<const pile_flow> pile_;
        Vec3 cur_ = Vec3::Zero();
        std::vector<double> cz_;
        std::vector<Vec3> cu_;
        // cells over (x, y) with the rocks whose bounding circle touches them
        double hc_ = 1.0, xc_ = 0.0, yc_ = 0.0;
        int nx_ = 0, ny_ = 0;
        std::vector<std::vector<int>> cells_;
        std::vector<Vec3> J_, H_, u_, du_;     // impulse of the lines and its moment; the water
        std::vector<double> e_, p_, s_, ztop_;
        double te_ = -1.0e30;                  // time of the last exposure()
        double tex_ = 0.05, vrest_ = 0.3;      // its interval; below this speed a rock counts as one of the bed
        std::vector<double> c_, cr_;           // of the lines on a rock in this step: sum of c, of c r^2
        std::vector<int> kin_;                 // index of a rock among those that can move (the samples of a fluid), -1: held
        double Fline_ = 0.0;                   // the largest force of the lines on a rock in the last step (mean over the step)
        std::vector<double> Fl_;               // per rock the largest one since the start
        std::vector<Vec3> x0_;                 // positions at the start (or the release)
        std::ofstream out_;
        std::string outfile_;
        double odt_ = 0.0, tout_ = 0.0;
        bool begun_ = false;                   // the file of the output is open (or a restart has to cut it first)
        bool restored_ = false;
    };
}

#endif
