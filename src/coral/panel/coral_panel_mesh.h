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
// REEF3D::CORAL panel solver: the mesh of the wetted body surfaces. Flat panels (triangles and quadrilaterals; a warped
// quadrilateral is projected onto its mean plane through the centroid, normal along the cross product of the diagonals,
// as Hess and Smith), the normal pointing out of the body into the fluid, the still water level at z = 0, the fluid
// below it. Each panel belongs to a body (0 .. nbody - 1).
//
// Sources:
//   WAMIT .gdf      ULEN GRAV, ISX ISY (symmetry planes x = 0, y = 0: the panels are mirrored), NPAN, four vertices per
//                   panel (x y z, a triangle repeats a vertex), counter-clockwise seen from the fluid
//   NEMOH .dat      "2 <isym>" (isym 1: mirrored about y = 0), nodes "<id> x y z" ended by a line starting with 0, panels
//                   "<n1> <n2> <n3> <n4>" ended by a line of zeros (Capytaine writes the same format)
//   STL             ASCII or binary triangles with the outward normal; the part below z = 0 is kept (triangles cut at the
//                   still water level), triangles in the waterplane dropped
//   shapes          sphere, vertical cylinder (open or with its bottom), box, Wigley hull, from their parameters
// Every source can be scaled, moved and rotated about z before use (append). Hydrostatics of each body from its wetted
// surface alone, closed by the waterplane (divergence theorem, exact for flat panels): volume, centre of buoyancy, the
// waterplane area and its moments.

#ifndef CORAL_PANEL_MESH_H_
#define CORAL_PANEL_MESH_H_

#include"coral/core/coral_types.h"
#include<array>
#include<string>
#include<vector>

namespace coral
{
    struct panel
    {
        Vec3 v[4];             // vertices (planar after setup), counter-clockwise seen from the fluid
        int nv = 4;            // 3 or 4
        Vec3 c = Vec3::Zero(); // centroid
        Vec3 n = Vec3::Zero(); // unit normal into the fluid
        double area = 0.0;
        double size = 0.0;     // largest distance from the centroid to a vertex
        double warp = 0.0;     // largest distance a vertex was moved onto the plane (a waterline vertex is off z = 0 by up to that)
        int body = 0;
        bool lid = false;      // a lid panel inside the waterline (against irregular frequencies), not body surface
        bool damp = false;     // a panel of a damping patch just below the free surface outside the bodies (lid too)
        double gap = -1.0;     // >= 0: a panel of a damping lid on the free surface outside of the hulls (add_gap_lid), its
                               // damping epsilon; lid is then true too (not body surface)
    };

    struct panel_hydrostatics
    {
        double volume = 0.0;
        Vec3 cob = Vec3::Zero();
        double awp = 0.0;               // waterplane area
        double sx = 0.0, sy = 0.0;      // int x dA, int y dA over the waterplane
        double sxx = 0.0, syy = 0.0, sxy = 0.0;
    };

    class panel_mesh
    {
    public:
        // a panel from 3 or 4 vertices; degenerate panels (area < 1e-12 of the size squared) are skipped
        // (a quadrilateral is laid flat on its mean plane; a warped one with an edge at the waterline becomes two triangles, so
        // that the edge stays at z = 0; not with cut_warped off)
        void add(const std::vector<Vec3> &v, int body, bool lid=false, double warp=0.0);
        // all panels of m, scaled, rotated about z by rotz [rad] and moved by shift, for body
        void append(const panel_mesh &m, int body, double scale=1.0, double rotz=0.0, const Vec3 &shift=Vec3::Zero());

        // readers (throw on errors); cut: cut_warped of the mesh
        static panel_mesh read_gdf(const std::string &file, bool cut=false);
        static panel_mesh read_nemoh(const std::string &file, bool cut=false);
        static panel_mesh read_stl(const std::string &file);
        // all triangles of an STL file (ASCII or binary), as they are (read_stl keeps the part below z = 0)
        static std::vector<std::array<Vec3,3>> stl_triangles(const std::string &file);
        static panel_mesh read(const std::string &file, bool cut=false);           // by extension: .gdf, .dat / .nemoh, .stl
        // the part below z = 0 of triangles (cut at the still water level; triangles in the waterplane dropped)
        static panel_mesh below_water(const std::vector<std::array<Vec3,3>> &tri);
        // a hull (all of its triangles, afloat upright at z = 0) heeled by roll [rad] about the x axis through cog and moved
        // up or down by rise [m] so that it displaces the same volume
        static std::vector<std::array<Vec3,3>> heeled(const std::vector<std::array<Vec3,3>> &tri, const Vec3 &cog, double roll, double &rise);
        // shapes: n around, m along (meridian, height), panels sized evenly
        static panel_mesh sphere(double R, double zc, int n, int m);           // the part below z = 0
        static panel_mesh cylinder(double R, double draft, int n, int m, int nr, bool bottom=true);
        static panel_mesh box(double Lx, double Ly, double draft, int nx, int ny, int nz);
        // the Wigley hull y = +-B/2 (1 - xi^2)(1 + a2 xi^2)(1 - (z/T)^2), xi = 2x/L, both sides, bow at x = L/2 (a2 = 0:
        // the parabolic hull of the ITTC cooperative tests; 0.2: the Delft models of Journee 1992); freeboard: vertical sides
        // above the water, nf panels high; cut: cut_warped of the mesh
        static panel_mesh wigley(double L, double B, double T, int nx, int nz, double a2=0.0, double freeboard=0.0, int nf=0,
                                 bool cut=false);

        // the mesh of a hull given with its freeboard at another floating position: rotated about the y axis through the
        // origin by pitch [rad] (> 0: the +x end down) and raised by rise [m], the part below z = 0 kept (panels cut at
        // the still water level, a pentagon as a quadrilateral and a triangle). Vertices closer to z = 0 than 2e-5 of
        // the mesh's extent are put on it (no slivers thinner than that)
        panel_mesh below_water(double rise=0.0, double pitch=0.0) const;

        int size() const {return (int)p.size();}
        int nbody() const;
        panel_hydrostatics hydrostatics(int body) const;   // body panels only (lids left out)
        // transverse sections of a body at n stations (the midpoints of n equal intervals of its length): x, breadth
        // (twice the largest |y|), draught, area below z = 0; a mesh of the half y >= 0 counts twice
        std::vector<std::array<double,4>> sections(int body, int n) const;
        // lids for all bodies inside their waterlines (edges at z = 0): a grid of cell size h (<= 0: the mean waterline
        // edge), cells with their centre inside, corners pulled inside; at z (>= 0: 0.1 h below the still water level);
        // returns the number of lid panels
        int add_lid(double z=1.0, double h=-1.0);
        // a damping patch of the free surface (panel_options::fs_damping; e.g. the gap between two hulls side by side):
        // the rectangle x0..x1, y0..y1 in cells of about h, at z (>= 0: 0.1 h below the still water level); cells that
        // reach inside a body's waterline are left out; a rectangle symmetric about y = 0 (x = 0) gets an even number
        // of rows (columns). Returns the number of panels (lid and damp)
        int add_damping(double x0, double x1, double y0, double y1, double h, double z=1.0);
        // a damping lid on the free surface z = 0 between the hulls (the gap of side-by-side ships, a moonpool): nx x ny cells
        // of the rectangle x0 .. x1, y0 .. y1, those with their centre outside of all waterlines, corners inside of a waterline
        // pulled out; eps: its damping (panel_solver); nx, ny <= 0: 4 cells across the shorter side, up to 3 times as long
        // along the other; rows and columns even about the planes x = 0, y = 0. Returns the number of panels
        int add_gap_lid(double x0, double x1, double y0, double y1, double eps, int nx=0, int ny=0);
        bool has_gap_lid() const;
        // ASCII VTK polydata of the panels (body index as cell data)
        void write_vtk(const std::string &file) const;

        std::vector<panel> p;
        // off: one panel per quadrilateral, as the readers and wigley() make it if not asked otherwise ('hydro' asks). For ships
        // with speed (waterline_edge finds the edges of whole panels, and the far-field added resistance is wrong with the
        // triangles, README.md), for the cells of a free-surface grid and for a panel that takes the place of another one (a
        // cell on the wave elevation with an edge at z = 0 is no waterline of a hull)
        bool cut_warped = true;
    };

    // a field of values on panels for write_panel_fields: scalars (1 value per panel) or vectors (3 per panel)
    struct panel_field {std::string name; int nc; std::vector<double> v;};
    // ASCII VTK polydata of panels with fields as cell data (ParaView; title: the file's second line, at most 255 characters)
    void write_panel_fields(const std::string &file, const std::string &title, const std::vector<panel> &p,
                            const std::vector<panel_field> &f);
    // whether the edge from v[k] to the next vertex lies in the still water plane: both ends within tol of z = 0, tol
    // widened by the panel's warp (a warped panel's vertices were moved onto its plane: KCS, 220 stations, up to 5e-5 m
    // under the stern counter, where 35 of 218 waterline edges failed a test without it)
    inline bool waterline_edge(const panel &q, int k, double tol)
    {
        const double t = tol + q.warp;
        return std::fabs(q.v[k](2)) < t && std::fabs(q.v[(k + 1)%q.nv](2)) < t;
    }
    // the mirror image of a panel about y = 0 (the normal still into the fluid, the vertices still counter-clockwise)
    panel mirrored_y(const panel &q);
}

#endif
