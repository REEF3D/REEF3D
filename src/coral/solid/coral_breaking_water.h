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
Architect: Hans Bihs
--------------------------------------------------------------------*/
// REEF3D::CORAL: water on a solid that breaks (coral_breaking_solid.h): its pressure on the surface as it is, the buoyancy of the
// parts that break off, and the flooding of cavities through the holes.
//
// The sea: as coral_solid_water.h, p = -rho g z + p_d below the wave elevation, on every face that looks at it. Faces that belong to
// an interface or to a rigid block (the bow of a ship) get no water: the loads on those bodies are theirs. Added mass and drag of the
// part itself: a Morison load on the bodies.
//
// Which water a face sees follows from the lattice of the elements: empty cells connected with the outside are the sea, others are
// compartments. An interface closes the lattice where it holds nodes (the lid of a tube between two bodies). Compartments are dry at the
// start ('flooded': open to the sea). Cells of failed elements are open, and those that a part that has broken off has left: where such
// cells connect a compartment with the sea or with another one there is a hole, as wide as its narrowest place (the largest flow
// through the faces between the cells). Water goes through it as through an orifice,
//   Q = sum over its faces  C A sqrt(2 |dp|/rho),   dp: between the two sides at the height of the face,
// with the air free to leave; a full compartment has the pressure at which nothing flows in on balance. The water in a compartment has a horizontal surface in the compartment as it lies now (the
// free-surface effect of a list is in it; sloshing is not); its pressure acts on the walls and on the interfaces that close
// the compartment, its mass goes with the bodies there.
//
// Parts that have broken off: the pressure on their surface (buoyancy; of the water or the dry compartment that each face sees), the
// drag Cd rho/2 wn^2 on the faces that move against the water (wn: the normal velocity), and the added mass Ca rho V of rigid
// fragments and of the debris of failed elements.

#ifndef CORAL_BREAKING_WATER_H_
#define CORAL_BREAKING_WATER_H_

#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<array>
#include<memory>
#include<vector>

namespace coral
{
    class fem_solid;

    struct breaking_water_settings
    {
        double rho = 1025.0, g = 9.81;
        double depth = -1.0;                    // for the stretching; <= 0: deep water
        bool sampled = false;                   // the source is a resolved fluid
        bool wheeler = true;
        bool flooded = false;                   // the compartments are open to the sea from the start
        double hole = 0.6;                      // C of the holes; 0: no flooding
        double Ca = 0.5, Cd = 1.0;              // parts that have broken off
        std::vector<std::array<Vec3,2>> dry;    // boxes (lowest, highest corner), reference configuration
    };

    class breaking_water
    {
    public:
        struct pose {Vec3 x; Mat3 R;};          // of a holder; R since the reference
        struct wrench {Vec3 F = Vec3::Zero(), M = Vec3::Zero();};
        // mass that goes with a holder: first moment and inertia about its centre, its axes
        struct lump {double m = 0.0; Vec3 s = Vec3::Zero(); Mat3 J = Mat3::Zero();};
        struct compartment
        {
            double volume = 0.0, water = 0.0;   // [m^3]
            double level = -1.0e300;            // z of the surface; of a full one: where it would stand in a pipe
            double head = -1.0e300;             // the same, as the flow through the holes sets it in a full one
            unsigned mask = 0;                  // holders at its walls
            std::vector<Vec3> X;                // centres of the cells
            std::vector<double> w;              // shares of the holders in their motion
        };

        // f: as built, with its holders; waves null: still water; owner: the load (sampled sources)
        breaking_water(const breaking_water_settings&, std::shared_ptr<const wave_kinematics>, const void *owner, const fem_solid &f);

        void update(const fem_solid &f, const std::vector<pose>&);      // after elements have failed or parts have broken off, and as these move
        void frozen() {free_ = false;}          // parts that have broken off get no water any more
        void thawed() {free_ = true;}

        // the sea at the nodes x at time t
        void sample(const std::vector<Vec3> &x, double t);
        // the pressure on the faces: forces on the nodes x; on the holders, about x, from the water against interfaces that close a compartment
        void pressure(const std::vector<Vec3> &x, const std::vector<pose>&, std::vector<Vec3> &F, std::vector<wrench> &H);
        // drag and added mass of the parts that have broken off, for a step h
        void free_parts(fem_solid &f, const std::vector<Vec3> &x, const std::vector<pose>&, double h, std::vector<Vec3> &F);
        // flow through the holes over the step h
        void flood(const std::vector<pose>&, double h);
        // the water in the compartments as mass on the holders, present level
        void inside_mass(const std::vector<pose>&, std::vector<lump>&) const;

        void save_state(std::vector<double>&) const;            // for a restart
        bool load_state(const std::vector<double>&, size_t &k, const fem_solid &f);

        const std::vector<compartment> &compartments() const {return comp_;}
        double hole_area(int c) const;          // into compartment c
        double wettable_area() const {return area0_;}
        const Vec3 &sea_force() const {return Fsea_;}       // of the last pressure(), without parts that have broken off
        bool wet_inside() const;
        const wave_kinematics *waves() const {return w_.get();}

    private:
        enum {NONE = -2, WALL = -1, SEA = 0};   // regions; 1, 2, ..: compartments
        int cell(int i, int j, int k) const {return (i + 1) + (n_[0] + 2)*((j + 1) + (n_[1] + 2)*(k + 1));}
        Vec3 centre(int c) const;
        int blocked(const Vec3 &a, const Vec3 &b) const;    // the holder between two cells, -1: none
        void shares(const Vec3 &X, unsigned mask, double *w) const;
        Vec3 place(const Vec3 &X, unsigned mask, const std::vector<pose>&) const;
        std::vector<std::pair<Vec3,double>> passage(const std::vector<int> &part, int r1, int r2) const;
        int region_at(const Vec3 &x, const std::vector<pose>&) const;
        double level(const compartment&, const std::vector<pose>&) const;
        void sea_or_level(int r, int node, double z, double &p, double &h) const;

        breaking_water_settings set_;
        std::shared_ptr<const wave_kinematics> w_;
        const void *owner_;
        int nh_ = 0, n_[3] = {0, 0, 0};
        Vec3 h_, o_;
        std::vector<std::array<Vec3,2>> box_;   // of the nodes of the holders, reference
        std::vector<Vec3> c0_;
        std::vector<int> elem_;                 // cell -> element, -1: none
        std::vector<char> open_;                // cells that are open
        void topology(const fem_solid &f);      // regions, holes and faces from these
        std::vector<int> reg0_, reg_;           // region of every cell, as built and now
        std::vector<compartment> comp_;
        struct lid {int c, k; Vec3 X, A;};      // compartment, holder, middle and area vector (out of the compartment), reference
        std::vector<lid> lid_;
        struct wall {std::array<int,4> n; int r;};
        std::vector<wall> face_;                // faces of the part, with the region in front
        std::vector<std::array<int,4>> loose_;  // faces of the parts that have broken off
        std::vector<int> debris_;
        struct opening {int r1, r2; Vec3 X; double A; int near;};  // r1 < r2; a face to r2, its share of the area, the nearest node in the sea
        std::vector<opening> hole_;
        std::vector<int> node_;                 // where the waves are taken
        bool free_ = true;
        double area0_ = 0.0;
        unsigned all_ = 0;
        Vec3 Fsea_ = Vec3::Zero();
        // the sea at the nodes
        std::vector<Vec3> us_, das_;
        std::vector<double> ps_, es_;
    };
}

#endif
