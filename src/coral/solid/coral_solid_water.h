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
// REEF3D::CORAL: the pressure of the water on the surface of an elastic solid (coral_solid_part.h), for concrete floaters and columns.
//
//   p = -rho g z + p_d(x, y, z', t)  on the part of the surface below the wave elevation eta,
// at the present place of the deformed surface: buoyancy, hydrostatic restoring and the undisturbed waves' pressure (Froude-
// Krylov), with Wheeler's stretching z' = (z - eta) d/(d + eta), so that p = 0 at z = eta (as fk_load); without it at min(z, 0), as
// the Morison loads of members: in steep waves that drives slow motions more. The faces are cut at the
// water surface; the pressure is linear over the wet part of a triangle.
// What the solid does to the water, for a round column across the flow (diameter D, long waves against it):
//   p_a = rho Ca D/2 (a - du/dt) . n,   p_v = -rho Cd/pi |w| w . n,   w = u - v,
// both across the column's axis, u, du/dt the water's, v, a the surface's velocity and acceleration, n into the water. Around the
// column they add up to Morison's rho Ca pi D^2/4 (du/dt - a) and rho Cd D/2 |w| w per length, and with the undisturbed
// waves' pressure to an inertia coefficient 1 + Ca. They act where Ca, D or Cd are given.
// Where the loads of the whole floater come from a hydrodynamic database, this load would count them twice.
//
// Faces without water: those joined to another part (interfaces); cavities, unless flooded (the inside of a tube between two
// interfaces: a piece of the surface that faces its own middle); the faces in 'dry' boxes.
//
// Stresses: the forces go to the interfaces and the modes at every instant. The local deformation under the pressure (the hoop
// compression of a column) is not in the few modes: static shapes for hat functions along the axis times (1, the two
// coordinates across it) give it, with the amplitudes fitted to the pressure of the instant.
//
// The waves are taken once per time step at the predicted place of the surface (at the corners of second-order elements, the mean
// of them at the middles of their edges: a wave is long against an element); the hydrostatic pressure follows every iteration.

#ifndef CORAL_SOLID_WATER_H_
#define CORAL_SOLID_WATER_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<array>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class solid_part;

    // the pressure on a plane triangle below the water: p at its corners x, h their height above the water (> 0: dry); f: the
    // forces on the corners. Returns the wet area
    double wet_triangle(const Vec3 x[3], const double p[3], const double h[3], Vec3 f[3]);

    struct solid_water_settings
    {
        double rho = 1025.0, g = 9.81;
        double depth = -1.0;                    // for the stretching; <= 0: deep water
        bool sampled = false;                   // the source is a resolved fluid: its pressure at the point itself
        bool wheeler = true;                    // false: the kinematics of z = 0 above the still water level, as morison ... member
        bool flooded = false;                   // water in the cavities too, open to the sea
        int axis = 2;                           // of the column in the reference configuration: 0 x, 1 y, 2 z
        int strips = 12;                        // of the static shapes along the axis; 0: none
        double Ca = 0.0, Cd = 0.0, D = 0.0;
        std::vector<std::array<Vec3,2>> dry;    // boxes (lowest, highest corner), reference configuration
    };

    class solid_water : public load
    {
    public:
        // before the run (solid_part::load_shapes); waves null: still water
        solid_water(const std::string &name, solid_part&, std::shared_ptr<const wave_kinematics>, const solid_water_settings&);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        void coupled_coordinates(std::vector<int>&) const override;
        void eval(const model&, double t, VecX &f) const override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // force and moment (global, about the point c) on the solid, wet area
        void force(const model&, double t, const Vec3 &c, Vec3 &F, Vec3 &M, double &area) const;
        double wettable_area() const;           // of the faces that can get wet, reference configuration

    private:
        // nodal forces of the present state (global); the pressures of the nodes for the static shapes
        void nodal(const model&, double t, std::vector<Vec3> &F, double *area) const;
        void sample(const std::vector<Vec3> &x, double t) const;
        VecX amplitudes() const;

        std::string name_;
        const solid_part &s_;
        std::shared_ptr<const wave_kinematics> w_;
        solid_water_settings set_;
        std::vector<std::array<int,3>> tri_;    // wettable triangles, surface nodes, outwards
        std::vector<int> node_;                 // their nodes
        std::vector<int> main_;                 // of these, the ones where the waves are taken
        std::vector<std::array<int,3>> mid_;    // the others, in the middle of an edge: the mean of its ends
        Vec3 axis_ = Vec3::UnitZ();
        MatX P_;                                // shapes (node_ x shapes): pressure per unit amplitude
        Eigen::LDLT<MatX> N_;                   // P^T W P, W: the nodes' share of the area
        VecX W_;
        std::vector<Vec3> nref_;                // normals of the nodes, reference
        // the waves at the nodes, once per time step
        mutable double ts_ = 0.0;
        mutable bool sampled_ = false;
        mutable std::vector<Vec3> xs_, us_, das_;
        mutable std::vector<double> ps_, es_;
        mutable VecX pn_;                       // pressures of the nodes at the last evaluation, 0 above the water
    };
}

#endif
