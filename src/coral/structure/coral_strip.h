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

// A thin flexible strip in a flow that is solved around it: clamped at its foot, straight up at the start, free at the
// top. The structure is a chain of co-rotational beams (coral_beam: large displacements and rotations, elongation, shear,
// torsion and bending about both axes) in the implicit time integration of CORAL. The surface is a grid of points over
// length and width; each point carries the fluid of a layer of the thickness h of a fluid cell, dm = rho_f h dA.
//
// Coupling (direct forcing). In every stage of the fluid solver the velocity u of the fluid at the points, before the
// forcing, comes in; the strip is advanced; the fluid then takes the velocity v of the strip at the points: the force per
// mass on it is (v - u)/(alpha dt). The strip gets the opposite impulse, so the layer is a mass that moves with it:
//     M (v - v0) = h (elastic, weight) - dm (v - u) :  the layer rides on the strip as mass dm,
//                                                      driven by dm (u - v0)/h (v0: at the start)
// implicit in v, stable for a strip much lighter than the water it moves.
//
// Stages. Of the schemes that go on from stage to stage (low storage, one stage) each stage advances the strip by
// alpha dt. The strong-stability-preserving Runge-Kutta schemes average with the start of the step,
//     u_k = (1 - alpha) u_n + alpha (u_k-1 + dt F),
// and so do time and impulse: stage k takes the strip from the start of the step to t_n + tau_k, tau_k = alpha (tau_k-1 +
// dt), and the impulse of the fluid is alpha times that of the stages before plus that of this stage. These schemes are
// recognised by their first stage: a full step (alpha = 1) that is not the last one.
//
// A point between two nodes moves with both of them, weighted by its place; its mass and its force go to the nodes with
// the same weights, so linear momentum is exchanged exactly.

#ifndef CORAL_STRIP_H_
#define CORAL_STRIP_H_

#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/structure/coral_beam.h"
#include<string>
#include<vector>

namespace coral
{
    struct strip_spec
    {
        Vec3 foot = Vec3::Zero();
        double L = 0.0, W = 0.0, T = 0.0;        // length (along z), width (along y), thickness (along x)
        double rho = 0.0, E = 0.0, nu = 0.0;
        double Ix = 0.0, Iy = 0.0, Iz = 0.0;     // of the section: torsion, bending about the width axis, about the thickness axis
        int n = 1;                               // beam elements
        beam_damping damping;                    // local axes: x along the strip, y along the width, z along the thickness
        Vec3 gravity = Vec3(0.0, 0.0, -9.81);
        double rho_f = 1000.0;                   // fluid
        double h = 0.0;                          // cell size of the fluid at the strip
        bool moments = true;                     // false: no moments of the fluid on the nodes (blades without width effect)
    };

    class strip_load;

    class strip
    {
    public:
        strip(const strip_spec&, const std::string &name);

        struct point
        {
            int a = 0;                           // between the nodes a and a+1
            double w = 0.0;                      // weight of node a+1
            Vec3 ra, rb;                         // from the nodes, in their frames
            double area = 0.0;
            Vec3 x, v;                           // now
            Vec3 xs;                             // before the last stage: where u was taken
            Vec3 u = Vec3::Zero();               // velocity of the fluid before the forcing
        };
        std::vector<point> &points() {return pt_;}
        const std::vector<point> &points() const {return pt_;}

        // one stage of the fluid solver, with the fluid velocities u of the points; throws if Newton does not converge
        void stage(double alpha, double dt, bool last);

        // the force of the fluid on the strip in the last stage
        const Vec3 &force() const {return F_;}

        int nodes() const {return spec_.n + 1;}
        Vec3 node(int i) const {return i ? m_.body(i-1).x : spec_.foot;}
        Vec3 width_axis(int i) const {return i ? Vec3(m_.body(i-1).R.col(1)) : Vec3::UnitY();}
        const strip_spec &spec() const {return spec_;}
        double time() const {return t_;}
        const timeint_stats &stats() const {return ti_.stats;}
        const model &mbs() const {return m_;}

    private:
        void mesh();
        void update();
        void drive(double h, double share);
        void advance(double h);
        void keep();
        void back();

        strip_spec spec_;
        std::string name_;
        model m_;
        timeint ti_;
        strip_load *load_ = nullptr;
        std::vector<point> pt_;
        std::vector<Vec3> sent_;                 // velocity given to the fluid at the points since the start of the interval
        std::vector<double> kept_;               // state and load at the start of the step (averaging schemes)
        double t_ = 0.0, t0_ = 0.0, tau_ = 0.0;
        int stage_ = 0;
        bool averaging_ = false;
        Vec3 F_ = Vec3::Zero();
    };
}

#endif
