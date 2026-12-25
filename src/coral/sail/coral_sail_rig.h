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
// REEF3D::CORAL: a sail of cloth. The sail as made (sections from foot to head, coral_sail_lattice.h) is a sheet of membrane
// triangles with wrinkling (aqua/coral_net_cloth), without stress in that shape; its nodes are free or held:
//   luff   on the mast (nodes on the body), or on a stay (a rope along the luff from tack to head, with a pretension)
//   foot   loose, or on the body; tack and head always on the body
//   clew   held by sheets: ropes to a point of a body, whose length can follow a table; a boom from the tack to the clew: a
//          strut that also carries compression
//   battens  strips with bending stiffness from luff to leech, on the rows of the cloth nearest to an even spacing; with battens
//          also a head that has a chord on its headboard (its free corner would flap)
// The wind: after every converged step (and in the iterations of a static solution) the lifting line takes over the shape and the
// velocity of the cloth and gives, with the vortex lattice, the pressure for the step from there on:
//     F = f - C (v - v0) - M a        per node,
// f the forces of the panels of the lattice, given to the nodes of the cloth around them with their sum kept, and what is not a pressure (the suction on the luff, friction over the strip); C = pi rho U A n n^T the
// change of the lift with the velocity normal to the cloth within the step (thin section; v0 the velocity that f knows);
// M = rho c sqrt(1 - xi^2) A n n^T the mass of the air that moves with the cloth, that of a plate which moves as a whole across
// its chord c. A chord that turns at the rate w takes up M U w from the flow (at three quarters of the chord), as rigid sections do:
// without it sails flog in wind above some 11 m/s. The air is about ten times as heavy as the cloth: M and C are implicit in CORAL's equations, only the change of
// the quasi-steady pressure with the shape lags by a step.
// Statics: the pressure and the shape by fixed-point iteration (load::static_refresh) with Aitken's relaxation.
// Not in it: the weight of the hull's and rig's wind, seams, contact of the sail with shrouds or itself.

#ifndef CORAL_SAIL_RIG_H_
#define CORAL_SAIL_RIG_H_

#include"coral/aero/coral_lifting.h"
#include"coral/aqua/coral_net.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct sail_cloth_spec
    {
        double Et = 2.0e5;                  // stiffness times thickness [N/m]
        double nu = 0.3;
        double mass = 0.4;                  // per area [kg/m^2]
        double beta = 2.0e-3;               // stiffness-proportional damping [s]
        double sag = 0.0;                   // cloth longer than the shape by this part
        int rows = 12, cols = 8;            // cells from foot to head, from luff to leech
        bool luff = true, leech = false, foot = false;      // on the body (tack and head always)
        double stay_EA = 0.0, stay_T = 0.0, stay_mass = 0.5;     // > 0: the luff on a stay instead [N], [N], [kg/m]
        double boom_EA = 0.0, boom_mass = 0.0;               // > 0: a strut from tack to clew [N], [kg/m]
        int battens = 0;                                     // from luff to leech, evenly between foot and head, straight without load
        double batten_EI = 0.0, batten_mass = 0.2;           // [N m^2], [kg/m]
    };

    class sail_rig : public flexible_sail
    {
    public:
        // the cloth in the net system (which holds nothing else yet); before its finish()
        sail_rig(net_system&, const model&, int body, const std::string &name, const sail_sections &shape, const sail_cloth_spec&);

        // a sheet from the clew to the point x (global) of a body: EA, unstretched length L (< 0: the distance), or a table of
        // it over the time; mass per length. Before finish()
        void add_sheet(const model&, const std::string &name, int body, const Vec3 &x, double EA, double L,
                       const std::vector<double> &t={}, const std::vector<double> &Lt={}, double mass=0.1);

        // ---- flexible_sail
        void rows(const model&, sail_sections &x, sail_sections &v) const override;
        void set_air(const model&, double t, double rho, const sail_sheet&, const Vec3 &U, bool steady) override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        int node(int row, int col) const {return id_[row*(p_.cols + 1) + col];}
        int clew() const {return node(0, p_.cols);}
        const net_system &net() const {return net_;}

    private:
        void lengths(double t);
        net_system &net_;
        std::string name_;
        sail_cloth_spec p_;
        int part_ = -1, wall_ = -1;
        std::vector<int> id_;                                 // node of the net per row and column
        std::vector<int> wid_;                                // node of the wall per row and column
        struct tri_t {int g[3];};                             // grid indices of the triangles of the wall
        std::vector<tri_t> tri_;
        struct sheet_t {int part; std::vector<double> t, L;};
        std::vector<sheet_t> sheets_;
        net_system::wall_load load_;
        // Aitken's relaxation of the static iterations
        std::vector<Vec3> res_;
        double omega_ = 1.0;
        bool was_static_ = false;
    };
}

#endif
