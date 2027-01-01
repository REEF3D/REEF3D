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
// REEF3D::CORAL: a section of a blade in two dimensions with its boundary layers and its wake, both ways: the layers push the flow outside away, and
// that flow drives the layers. It gives the lift that the layers take away, which a potential flow does not know, and the drag.
//
// The method is that of M. Drela (XFOIL: An analysis and design system for low Reynolds number airfoils, 1989; M. Drela and M. B. Giles, Viscous-inviscid
// analysis of transonic and low Reynolds number airfoils, AIAA Journal 25, 1987), written anew here. The constants of the relations between the
// thicknesses are those of the source of XFOIL 6.97 (xblsys.f, xbl.f; GNU GPL), for water: no compressibility.
//
//   outside   stream function psi = u y - v x + 1/(2 pi) int gamma ln r ds + 1/(2 pi) int sigma angle ds, the same at all nodes of the surface; gamma linear between them
//             (it is the speed there), sigma = d(U delta1)/ds on the panels and on the wake, which follows the flow without layers. Kutta: the speeds on both sides of the
//             trailing edge are the same, and the water just inside of it does not move
//   layers    per station theta, delta1 and the amplification n of the waves (laminar) or the root of the shear stress (turbulent): momentum, energy, and
//             dn/ds or the lag of the stress; transition inside an interval where n reaches 'waves' (9: smooth water) or at a given place
//   together  all equations at once by Newton's method, the stagnation point included
//
// Lengths over the chord, velocities over the inflow. Limits: separation from a sharp nose and cl beyond its maximum, the rotation, and the flow along the span are not in it.

#ifndef CORAL_PROP_SECTION_H_
#define CORAL_PROP_SECTION_H_

#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    struct section_flow
    {
        bool found = false;                                     // Newton's method came to an end
        double cl = 0.0, cl_potential = 0.0;                    // lift over 1/2 rho V^2 c, and that without layers at the same angle
        double cd = 0.0, cd_friction = 0.0;                     // drag: from the wake far behind; its part from the friction
        double angle = 0.0;                                     // of the inflow [rad]
        double turbulent[2] = {1.0, 1.0};                       // face, back: part of the chord where the layer becomes turbulent
        bool separated[2] = {false, false};                     // is the friction at the trailing edge against the flow
        int steps = 0;
    };

    class prop_section_flow
    {
    public:
        // x, y: nodes from the trailing edge over the back (y > 0), the leading edge and the face to the trailing edge again; the first and the last are the same point. The chord is
        // about from (0, 0) to (1, 0); angles are from the x axis. Throws if it is not such a line
        prop_section_flow(const std::vector<double> &x, const std::vector<double> &y);

        // angle [rad]; Re with the chord; waves: amplification at the transition; trip: turbulent from this x on at the latest (1: none). Starts from the last solution, if there is one
        section_flow solve(double angle, double Re, double waves=9.0, double trip_back=1.0, double trip_face=1.0);
        void forget() {ready_ = false;}
        // without layers: lift at an angle, angle [rad] of a lift
        double potential(double angle);
        double potential_angle(double cl);
        double potential_moment(double angle);                  // circulation times its distance from the trailing edge, over V c^2

        // after solve(): speed along the surface and displacement thickness at the nodes
        const std::vector<double> &x() const {return x_;}
        const std::vector<double> &y() const {return y_;}
        std::vector<double> speed() const;
        std::vector<double> displacement() const;
        int nodes() const {return n_;}

        int most = 60;                                          // steps of Newton's method
        bool print = false;

    private:
        void influence();
        void wake(double angle);
        bool stagnation();                                      // its place from the present speeds
        bool march(bool start);                                 // the layers alone, along the back, the face and the wake
        bool near_stagnation(int station) const;
        section_flow newton(bool warm);
        double way(int station) const;                          // from the stagnation point
        double trip_way(int side) const;                        // 0: back, 1: face
        double lift(const VecX &gamma) const;

        int n_ = 0, nw_ = 0;
        std::vector<double> x_, y_, s_;                         // nodes, way along the surface
        std::vector<double> wx_, wy_, ws_;                      // wake, from the trailing edge on
        double bx_ = 0.0, by_ = 0.0, px_ = 0.0, py_ = 0.0;      // from the trailing edge into the section, a point there
        MatX gamma_;                                            // at the nodes, for the inflow along x and along y
        MatX inverse_;                                          // of the equations of the stream function
        MatX D_;                                                // change of the speeds (surface: gamma, wake) per mass defect U delta1 (surface: with the sign of gamma)
        VecX Ui_;                                               // speeds without layers
        VecX c_, t_, d_, U_;                                    // all stations, surface nodes then wake: shear (or n), theta, delta1, speed (surface: gamma)
        int stag_ = 0;                                          // the stagnation point is between the nodes stag_ and stag_ + 1
        bool on_[2] = {false, false};                           // is it on the first or the second of them
        double sst_ = 0.0, angle_ = 0.0, Re_ = 1.0e6, waves_ = 9.0, trip_[2] = {1.0, 1.0};
        int first_[2] = {-1, -1};                               // first turbulent node of the back and the face
        double tran_[2] = {1.0, 1.0};
        bool ready_ = false;
    };

    // nodes for it from points of the contour in the same order (at least 7): n panels, closer at both edges, on cubic splines over the way. An open trailing edge is closed in proportion to
    // the distance from the nose
    void section_nodes(const std::vector<double> &px, const std::vector<double> &py, int n, std::vector<double> &x, std::vector<double> &y);
}

#endif
