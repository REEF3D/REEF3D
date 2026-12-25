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
// REEF3D::CORAL: soft sails by their measured or designed shape, and the pressure over the cloth.
//
// A sail is given by sections from its foot to its head, each a row of points from the luff to the leech. From them:
// * for the lifting line (coral_lifting.h), which gives the loads: the quarter-chord line (straight, least squares through
//   the sections, weighted with the chord), and per station chord, angle and camber normal to it;
// * the cloth itself as a grid of (elements) x (panels) quadrilaterals: along the chord a cubic spline (not-a-knot)
//   through the points, about the chord line; along the span monotone cubics (Fritsch & Carlson).
//
// The pressure: a vortex lattice on that grid (a bound vortex at the quarter of each panel, the flow tangential at its
// three quarters, the chordwise vortices along the cloth to the leech, then the legs along the undisturbed flow; the
// plane of the lifting system as a mirror; all sails with a shape together, the others by their horseshoes).
// Without friction its lift is that of the lifting line with the polars of thin sections (a wing of aspect ratio 6, a sail with
// camber and twist, jib and main: within 4 %; the yacht Fujin: 3 - 5 %). The lifting line with measured sections has in it what
// the lattice lacks: the boundary layers, stall, the lag in time. So the lattice does not make a second set of loads but
// spreads those of the lifting line: per strip
// a rotation of the section and a parabolic camber are added to it (decambering, Mukherjee & Gopalarathnam 2006, there
// with a flap in place of the parabola), such that its circulation and its moment about the quarter chord are those of the
// lifting line (polars without cm: the rotation alone). In deep stall the normal force of the strip is spread evenly,
// between 30 and 55 deg of incidence both are blended (the part of the lifting wake). What is then left of the normal force and
// the moment (the drag across the chord, the added mass) is added as a pressure linear along the chord: every strip of the
// cloth has exactly the normal force and the moment that the lifting line puts on the body. Its force along the chord (the
// suction at the luff, friction) is not a pressure on the cloth.
// A sail with a section that flips is on the other tack its mirror image, with twist and sheet angle.
// Positive pressure difference: towards the side s x x_c, the lee side for positive angles of attack.
// Sails of cloth (flexible_sail): the grid follows the cloth after every converged step, with the velocity of the cloth in the
// flow at the points of the lattice.
// Not in it: the suction peak at the luff in the wake of a mast, separation bubbles, friction along the cloth.

#ifndef CORAL_SAIL_LATTICE_H_
#define CORAL_SAIL_LATTICE_H_

#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    class model;
    typedef std::vector<std::vector<Vec3>> sail_sections;       // foot to head, each from luff to leech (3 points or more)

    // rows of x y z x y z ..., one section per row; '#' starts comments
    bool read_sail_sections(const std::string &file, sail_sections&, std::string &msg);

    // values at u of the cubic spline through (x, y), x increasing: not-a-knot; 3 points: the parabola
    std::vector<double> chord_spline(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &u);
    // the same with monotone cubics
    std::vector<double> span_spline(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &u);

    // the cloth between the sections: points on the chord line and what the camber adds, at eta (0 foot .. 1 head, along the
    // quarter-chord line root - tip) and j/nc of the chord
    struct sail_cloth
    {
        int nc = 0;
        std::vector<double> eta;
        std::vector<Vec3> chord, camber;                        // [k*(nc+1) + j]
        std::vector<double> depth;                              // largest camber over the chord, per station
    };
    // the quarter-chord line of the sections (at 'pivot' of the chord instead)
    void sail_axis(const sail_sections&, double pivot, Vec3 &root, Vec3 &tip);
    // the fractions of the span of the sections, 0 .. 1, by their quarter-chord points
    std::vector<double> sail_stations(const sail_sections&);
    // moving: the rows of a cloth that flogs may fold; their points then keep 2 % of the chord between them
    sail_cloth make_cloth(const sail_sections&, const Vec3 &root, const Vec3 &tip, const std::vector<double> &eta, int nc, bool moving=false);

    // a sail of cloth: gives its shape and motion to the lifting line after every converged step and takes the pressure
    // (coral/sail/coral_sail_rig.h)
    struct sail_sheet;
    class flexible_sail
    {
    public:
        virtual ~flexible_sail() = default;
        virtual void rows(const model&, sail_sections &x, sail_sections &v) const = 0;      // foot to head, luff to leech, global
        // the pressure of the converged state at t, for the step from there on; steady: in the iterations of a static solution
        virtual void set_air(const model&, double t, double rho, const sail_sheet&, const Vec3 &U, bool steady) = 0;
        virtual void save_state(std::vector<double>&) const = 0;
        virtual bool load_state(const std::vector<double>&, size_t &k) = 0;
    };

    // a sail with the pressure over it
    struct sail_sheet
    {
        int surface = 0, body = -1, ns = 0, nc = 0;
        std::vector<Vec3> node;                                 // [k*(nc+1) + j], global; k from the root on
        std::vector<Vec3> normal, centre;                       // per panel [k*nc + j]
        std::vector<double> area, dp;                           // pressure difference along the normal [Pa]
        std::vector<Vec3> force;                                // on the vortices, without friction: all, with the suction at the edges
        std::vector<double> gamma;                              // the vortices of the panels
        // per strip: its middle as a fraction of the span (sail_stations), and the force that is not a pressure on the cloth
        // (the suction at the luff, friction, the flow along the span)
        std::vector<double> eta;
        std::vector<Vec3> rest;
        double sgn = 1.0;                                       // +1: from foot to head along the span s (upwards)
        bool section_moment = false;                            // the moment of the strips is that of the sections, not the lattice's own
        double residual = 0.0;                                  // largest misfit of circulation and moment over the largest
    };
}

#endif
