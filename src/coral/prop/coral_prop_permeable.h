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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: a permeable surface around a propeller for its sound: pressure and velocity of the panel method on a closed cylinder
// about the shaft that does not turn. The sound from it (coral/acoustic/, permeable) is that of the blades and of what is around them
// inside, the quadrupoles of the wake too. The flow is the same, so it is a check of the sound of the blades and a measure of what
// that leaves out, not a second prediction. Never add it to the sound of the blades.
//
//   grad phi: from all panels, as prop_bem::gradient with a core for the wake
//   p/rho = 1/2 |V|^2 - 1/2 |V + grad phi|^2 - dphi/dt,   V: inflow relative to the turning frame, dphi/dt in that frame, from the rates of
//           the strengths of the panels (backward, three levels): at a point that does not turn phi jumps when a sheet of the wake passes
//   u = inflow + grad phi, relative to the body as the inflow
//
// Shape: radius 'radius' from the plane x = from to x = to, and the ends. The sheets of the wake leave through the downstream end. What
// is cut off there would sound at the end itself, so there are 'caps' ends, over one axial wave length of the blade rate in the wake
// (pitch/blades): the mean of 'caps' closed surfaces. A panel has the part of them it belongs to as a weight on its area.
//
// Points: rings of 'points' points. points divides the steps of a revolution and is a multiple of the blades: the points are at the
// same places relative to the blades again every steps/points steps, their coefficients are computed once. The surface is evaluated
// at these steps only.

#ifndef CORAL_PROP_PERMEABLE_H_
#define CORAL_PROP_PERMEABLE_H_

#include"coral/core/coral_state.h"
#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_flow.h"
#include<limits>
#include<vector>

namespace coral
{
    struct prop_permeable_settings                      // lengths over the radius of the propeller
    {
        double radius = 1.4;
        double from = std::numeric_limits<double>::quiet_NaN();         // default: 0.3 or two spacings ahead of the hub
        double to = 1.0;                                // the first of the downstream ends
        int caps = 4;
        double spacing = 0.1;                           // of the rings
        double core = 0.1;                              // of the wake's vortices, for the velocities on the surface
        int points = 0;                                 // per ring; 0: the largest possible number up to 60
    };

    class prop_permeable
    {
    public:
        // checks the shape against that of the propeller
        prop_permeable(const propeller&, const prop_permeable_settings&);

        // after propeller::start or load: the coefficients for its wake (only if it has changed)
        void prepare(const propeller&);
        void start(const propeller&);                   // the strengths now, at rest relative to the blades
        // after every step of the propeller; true: this is a step with an evaluation
        bool step(const propeller&);
        // axes of the propeller; v = 0
        const std::vector<prop_surface> &surface(const propeller&);

        int panels() const {return (int)ring_.size()*np_;}
        int every() const {return every_;}              // steps of the propeller between two evaluations
        double memory() const {return 4.0*sizeof(float)*(double)panels()*nq_;}          // [bytes]
        const prop_permeable_settings &settings() const {return s_;}
        void save(state_out&) const;
        bool load(state_in&);

    private:
        struct ring {double x, r, dS; int end;};        // end: 0 side, -1 upstream, 1 downstream; dS of a point, with the weight
        typedef Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matrix_rows;

        prop_permeable_settings s_;
        std::vector<ring> ring_;
        int np_ = 0, every_ = 1, nq_ = 0, Z_ = 1;
        matrix_rows C_[4];                              // phi, u along x, r, theta; points x strengths of a sector
        MatX q_[3];                                     // strengths, [0] the last step
        prop_grid wake_;                                // for which C_ is
        std::vector<prop_surface> out_;
    };
}

#endif
