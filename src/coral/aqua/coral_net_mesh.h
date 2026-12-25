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
// REEF3D::CORAL: the panels and twines of net pens and net sheets. A mesh of the net is coarser than its real meshes: a
// bar between two nodes stands for the twines within its tributary width (half of each panel beside it), w/l twines of
// bar length l. Panels have four nodes, or three at the apex of a cone; they are ordered so that their area vector
// (half the cross product of the diagonals) points out of the pen.
//
// Shapes:
//   sheet     a plane net from the corner p0 along e1 (width, n1 panels) and e2 (depth, n2 panels)
//   circular  a ring of nc nodes and radius R at the top z_top, down to z_bottom (nz panels, radius R_bottom there), then a
//             cone (or a flat floor, z_apex = z_bottom) of nr rings of panels to the apex on the axis; open below without
//             a bottom (nr = 0); then also z_bottom >= z_top with R_bottom < R: the ring of a bird net
//   box       a rectangular pen Lx x Ly about the centre, nx x ny x nz panels, with a floor or open below
// Every builder names its node rows: top (the row that hangs on the collar), bottom (the row of the bottom ring, or the
// lower edge of a sheet) and centre (the apex or the middle of the floor, -1 without).

#ifndef CORAL_NET_MESH_H_
#define CORAL_NET_MESH_H_

#include"coral/core/coral_types.h"
#include<array>
#include<vector>

namespace coral
{
    struct net_mesh
    {
        struct panel {std::array<int,4> n; int np = 4; int part = 0;};       // part: 0 wall, 1 bottom
        struct bar {int a = 0, b = 0; double width = 0.0; int dir = 0;};     // width: tributary; dir: 0 along the rows, 1 down

        std::vector<Vec3> x;
        std::vector<panel> panels;
        std::vector<bar> bars;
        std::vector<int> top, bottom;
        int centre = -1;
        bool closed = false;         // the panels enclose a volume below the top row
        bool ring = false;           // the rows run around (pens; not a sheet)

        // vector area of a panel at the node positions x
        static Vec3 area(const panel&, const std::vector<Vec3> &x);
        static Vec3 centroid(const panel&, const std::vector<Vec3> &x);
        // total area, volume enclosed by the panels and a flat lid over the top row
        double total_area() const;
        double volume(const std::vector<Vec3> &x) const;
        // rigid motion: turned about the z axis by rotz [rad], then moved by d
        void place(const Vec3 &d, double rotz=0.0);

        static net_mesh sheet(const Vec3 &p0, const Vec3 &e1, const Vec3 &e2, int n1, int n2);
        static net_mesh circular(const Vec3 &centre, double R, double R_bottom, double z_top, double z_bottom, double z_apex,
                                 int nc, int nz, int nr);
        static net_mesh box(const Vec3 &centre, double Lx, double Ly, double z_top, double z_bottom, int nx, int ny, int nz, bool floor);

    private:
        // the bars along the edges of the panels with their tributary widths (dir per edge of a panel: 0, 1, 0, 1)
        void make_bars();
    };
}

#endif
