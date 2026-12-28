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
// REEF3D::CORAL: Morison loads distributed along flexible members (frame members on node bodies,
// superelement members on recovered node motion), strip theory per element between two material points
// of a point_set. Per unit length, normal to the current element axis:
//   f = rho A Cm a_w - rho A Ca a_s + 1/2 rho Cd D |u_r| u_r,   A = pi D^2/4,  u_r = u_w + U_c - u_s
// plus the buoyancy rho g A (upwards) of the submerged strips; below the seabed (member_morison_coef::seabed) no load.
// wall_pressure: the buoyancy as the pressure on the wall, rho g A (e_z - (e_z.e) e) per length of the wet strips, and the
// hydrostatic pressure on the member's end faces below the still water level and above the seabed, -rho g z A into the
// member (member_morison_coef::wall_pressure). end_pressure: Archimedes' buoyancy, and on the end faces the waves'
// dynamic pressure only (times Cp_end, as HydroDyn's AxCp). Positions, velocities and accelerations of
// a strip are interpolated linearly between the element ends; its force goes back to the two ends with
// the same weights. Wave kinematics from the wave_field (linear, z = 0 kinematics above the still water
// level); only the parts of the strips below the instantaneous elevation carry load (a strip cut by the
// surface counts with its wet part, so the load is continuous in time). Axial (end) effects are left out.
//
// Higher-order slender-body models for steep waves and ringing (model; as compared by Suja-Thauvin et al. 2020,
// Marine Structures 72, 102743), with the fluid velocity u (waves and current), its gradient G = du/dx and the axis e:
//   morison     a_w = du/dt at the point (local acceleration), as above
//   lagrangian  a_w = du/dt + G u, the particle (Lagrangian) acceleration
//   extended    lagrangian + rho A Ca (e.G.e) u_n, the axial-divergence term (Rainey; u dw/dz on a vertical member)
//   rainey      extended + the point force at the free surface, at z = eta on the member:
//                 F_eta = -1/2 rho A Ca |u_n|^2 (grad eta)_n          (Rainey 1989, 1995)
//   kf          extended + the scattering point force at the still water level (Kristiansen and Faltinsen 2017):
//                 F_psi = rho A Ca (4/g) |u_n|^2 (du/dt)_n,  u, du/dt at z = 0
// The structure's own motion stays in the added-mass and drag terms only (as in the reference). Gradients and slope
// come from the wave source (CORAL's linear waves) or, for a sampled fluid, from a stencil of six points around each
// strip centre and each waterline point (+-step along x, y, z; one-sided where a neighbour is dry or below the bed;
// plane: no y neighbours, for a 2D fluid). At the waterline a sampled fluid gives z = 0 in a crest and the surface in a
// trough; u at z = eta (Rainey) and at z = 0 (kf) follow by the first-order Taylor step with du/dz (as Suja-Thauvin
// et al.); du/dt at z = 0 in a trough is the rate of the surface value.

#ifndef CORAL_MEMBER_MORISON_H_
#define CORAL_MEMBER_MORISON_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_points.h"
#include"coral/hydro/coral_waves.h"
#include<limits>
#include<memory>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    enum class slender_model {morison, lagrangian, extended, rainey, kf};

    struct member_morison_coef
    {
        double D = 1.0;
        double Cd = 1.0;
        double Ca = 1.0;
        double Cm = -1.0;          // < 0: 1 + Ca
        int n = 2;                 // strips per element
        bool buoyancy = true;
        slender_model model = slender_model::morison;
        double step = -1.0;        // stencil step of a sampled fluid's gradients (< 0: D/2)
        bool plane = false;        // a 2D fluid: no gradients across the plane (y)
        // z of the seabed (NaN: none): the parts of the members below it carry no load
        double seabed = std::numeric_limits<double>::quiet_NaN();
        // the buoyancy as the hydrostatic pressure on the wall (its component normal to the axis) and on the end faces
        // of the member in the water (below the still water level, above the seabed), instead of rho g A per length upwards: the
        // same resultant on a closed member, but the axial force the wall carries (a closed brace compressed by the
        // pressure on its ends; a pile in the soil has no face under it, so no buoyancy), as HydroDyn
        bool wall_pressure = false;
        // with wall_pressure: the waves' dynamic pressure on the end faces too, times Cp_end (HydroDyn's AxCp; 0: the
        // hydrostatic pressure only)
        double Cp_end = 1.0;
        // without wall_pressure: the buoyancy as Archimedes' (rho g A per length upwards) and Cp_end times the waves'
        // dynamic pressure on the end faces in the water (HydroDyn's joint loads of AxCp; on the full section, also of a
        // flooded member); with wall_pressure it is there anyway
        bool end_pressure = false;
        // the strips wet up to the still water level, not the instantaneous elevation (HydroDyn's WaveStMod 0: no
        // stretching, no load above z = 0, the buoyancy to z = 0)
        bool wet_to_swl = false;
        // a flooded member: its inner diameter, and the inner water's mass per element (kg; below the still water level,
        // above the seabed). With wall_pressure the member is open to the sea: the end faces are the wall's annuli, and the
        // water inside stands on the pressure under it (on the soil plug in a pile), so it weighs nothing on the member;
        // its mass moves with it
        double Din = 0.0;
        std::vector<double> inner_water;
    };

    class member_morison : public load
    {
    public:
        // elements: pairs of point indices of pts
        member_morison(std::shared_ptr<const point_set> pts, const std::vector<std::pair<int,int>> &elements,
                       const member_morison_coef&, std::shared_ptr<const wave_kinematics>, double rho, double g,
                       const Vec3 &current, const std::string &name);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.insert(b.end(), bodies_.begin(), bodies_.end());}
        void coupled_coordinates(std::vector<int> &c) const override {c.insert(c.end(), coords_.begin(), coords_.end());}
        void eval(const model&, double t, VecX &f) const override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // total force (global) and moment about the origin of all strips
        void total(const model&, double t, Vec3 &F, Vec3 &M) const;

        // total point force at the free surface or the still water level (rainey, kf)
        Vec3 point_force(const model&, double t) const;

    private:
        template<class Sink> void strips(const model&, double t, Sink sink, bool points=true) const;
        bool higher() const {return c_.model != slender_model::morison;}
        bool surface_point() const {return c_.model == slender_model::rainey || c_.model == slender_model::kf;}
        bool stencil() const {return higher() && waves_ && !waves_->has_gradients();}
        // gradient and slope from the stencil points i6 .. i6+5 around the point pc with velocity uc
        void stencil_gradient(int i6, const Vec3 &pc, double t, const Vec3 &uc, Mat3 &G, Vec3 &slope) const;
        void init_waterline(const std::vector<Vec3> &P) const;
        void init_ends(const std::vector<Vec3> &P) const;
        double step() const {return c_.step > 0.0 ? c_.step : 0.5*c_.D;}
        std::string name_;
        std::shared_ptr<const point_set> pts_;
        std::vector<std::pair<int,int>> elem_;
        std::vector<int> pidx_;        // the two end points of each element
        member_morison_coef c_;
        std::shared_ptr<const wave_kinematics> waves_;
        double rho_, g_;
        Vec3 current_;
        std::vector<int> bodies_, coords_;
        mutable std::vector<int> wl_;          // elements crossing z = 0 at the start (rainey, kf)
        mutable bool wl_init_ = false;
        // the member's faces in the water: its ends (element, 0 its first point, 1 its second) not shared with another
        // element, in the water at the set-up (above the seabed, below the still water level)
        mutable std::vector<std::pair<int,int>> ends_;
        mutable bool ends_init_ = false;
    };
}

#endif
