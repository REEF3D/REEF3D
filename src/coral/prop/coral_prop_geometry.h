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
// REEF3D::CORAL: the shape of a propeller and the grids of its blade and hub for the panel method (coral_prop_bem.h).
//
// Frame of the propeller: x along the shaft, downstream; z up; y = z cross x. Angle th from z towards y, clockwise seen from
// downstream: a point at r, th is (x, r sin th, r cos th). A right-handed propeller turns towards +th. A left-handed one is computed as
// its mirror image (y -> -y).
//
// A section at the radius r lies on the cylinder r. With the pitch angle ph, tan ph = P/(2 pi r), s along the nose-tail line from the
// blade's reference line towards the trailing edge and y normal to it towards the back (suction side):
//   x = rake + s sin ph - y cos ph,    r th = -s cos ph - y sin ph,    s = -lead + c xi
//
// File (one keyword per line, # comment; r, P, c, lead, rake and the hub over the diameter, r of a section over the radius):
//   name <word>, diameter <m>, blades <Z>, rotation right|left, offset_unit <m> (of back and face; 0: over the chord)
//   hub <x r> <x r> ..        profile, from the upstream end (r = 0) to the downstream end (r = 0)
//   stations <xi> ..          0 (leading edge) to 1
//   section <r/R> <P/D> <c/D> <lead/D> <rake/D>, then lines  back <y> ..  and  face <y> ..  at the stations
//   sharp <xi>                the thickness goes linearly to 0 from here to the trailing edge (0.95): potential flow cannot leave a
//                             round trailing edge
// Between the sections: monotone cubics over r; along a section a cubic spline over the angle of xi = (1 - cos t)/2, around the
// leading edge. The blade ends at the last section (closed there), towards the hub it is extended linearly.

#ifndef CORAL_PROP_GEOMETRY_H_
#define CORAL_PROP_GEOMETRY_H_

#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    // structured grid of nodes; panel (i,j) has the corners (i,j) (i+1,j) (i+1,j+1) (i,j+1), anticlockwise about its normal
    struct prop_grid
    {
        int ni = 0, nj = 0;                     // panels
        std::vector<Vec3> x;                    // (ni+1)*(nj+1)
        std::vector<Vec3> m;                    // the panels' points, ni*nj; empty: the mean of the corners
        prop_grid() = default;
        prop_grid(int i, int j) : ni(i), nj(j), x((size_t)(i + 1)*(j + 1), Vec3::Zero()) {}
        Vec3 &at(int i, int j) {return x[(size_t)i*(nj + 1) + j];}
        const Vec3 &at(int i, int j) const {return x[(size_t)i*(nj + 1) + j];}
        int panels() const {return ni*nj;}
    };

    struct prop_section
    {
        double r = 0.0, pitch = 0.0, chord = 0.0, lead = 0.0, rake = 0.0;       // [m]
        std::vector<double> back, face;                                         // [m]
    };

    class prop_geometry
    {
    public:
        std::string name = "propeller";
        double D = 0.0;
        int blades = 0;
        bool right = true;
        double sharp = 0.95;
        std::vector<double> xi;
        std::vector<prop_section> sec;
        std::vector<double> hub_x, hub_r;                       // [m]

        bool read(const std::string &file, std::string &msg);   // calls prepare
        bool prepare(std::string &msg);                         // after a change of the members above

        // pitch, chord, lead, rake at the radius r; offset at the angle t (-pi trailing edge on the face, 0 leading edge, pi trailing
        // edge on the back)
        prop_section section(double r) const;
        double offset(double r, double t) const;
        double thickness(double r) const;                       // largest
        double hub_radius(double x) const;
        double tip_radius() const {return sec.back().r;}
        double root_radius() const {return hub_radius(0.0);}
        double area_ratio() const;                              // expanded blade area/disc, from the hub to the tip

        // the blade at th = 0: i from the trailing edge along the face, around the leading edge to the trailing edge on the back (2 nc
        // panels), j from the hub to the tip (ns)
        prop_grid blade_grid(int nc, int ns) const;
        // the hub between the back of this blade and the face of the one before it (th - 2 pi/Z): i across (nt), j downstream; its lines
        // go through the nodes of the roots, downstream of them they follow a helix of the pitch [m]
        prop_grid hub_grid(const prop_grid &blade, int nt, double pitch, double growth=1.3) const;

    private:
        std::vector<double> t_;                                 // angles of the offsets, -pi .. pi
        std::vector<std::vector<double>> y_, y2_;               // per section: offsets and second derivatives of the spline
    };
}

#endif
