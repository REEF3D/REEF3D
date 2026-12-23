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
Author: Ahmet Soydan
--------------------------------------------------------------------*/

#ifndef NHFLOW_SHIPBL_H_
#define NHFLOW_SHIPBL_H_

#include<vector>
#include<array>
#include<string>

// Integral boundary layer and displacement body of a ship hull given by its surface triangles.
// C++ version of Cases/KCS/shipbl.py (20 Nov 2026), which stays the reference: the steps and their constants are the
// same, and every step was compared with it (KCS model 1).
//
//   set_hull     triangles of the hull in the tank frame; hull frame: x from the FP to the stern, y to port from the
//                centre plane, z up from the still water level
//   build_grid   surface grid (s, t): stations s = x/L every ds, nz cells of equal arc length along the wetted port
//                half of the section from the centre plane at the depth z_env(x) to the still water line (where
//                there is no hull: the centre plane itself, i.e. the wake)
//   double_body  Hess & Smith source panels of the double model (port unknowns, three images) -> velocity at the wall;
//                depth > 0: over a flat bottom at that depth (the images in the bottom and the surface, all of them)
//   solve        Thwaites to the trip, then Head + Ludwieg-Tillmann along the outer streamlines with their
//                convergence, cross transport and girthwise diffusion; wake with cf = 0; surface wake = the layer
//                that leaves through the still water line (model assumption, fsw)
//   body         displacement body: every section moved along its normal by delta*, wake behind the stern
//
// The edge velocity is that of the double body alone ("run-free" body), or, with set_edge, that of a solver run
// (shipbl.py edge):  V_solver(dn) + U [V_db(wall) - V_db(dn)]  with the mean velocity of the run at the points
// offset_points(dn), a distance dn from the wall along its normal (dn = band half width + 0.01 L).

class nhflow_shipbl
{
public:
    struct P2 {double y,z;};
    typedef std::array<double,9> tri3;      // x0 y0 z0 x1 y1 z1 x2 y2 z2
    typedef std::vector<P2> curve;

    nhflow_shipbl();

    // input
    double L,T,B;               // length between perpendiculars, draft, beam [m]
    double U,nu;                // speed [m/s], kinematic viscosity [m^2/s]
    double x_fp,y_c,z_w;        // forward perpendicular, centre plane, still water level in the tank frame [m]
    double depth;               // water depth below the still water level [m], 0: deep water
    double hsep;                // largest shape factor in the displacement thickness (0: none): the entrainment closure does
                                // not hold where the layer separates (H = 2.7: Kline, Bardina & Strawn 1983)
    double xtr,cwake,cdiff;     // trip at s = xtr; relaxation of the wake shape factor; girthwise diffusion
    bool fsw;                   // surface wake in the displacement body
    double ds,s_end;            // station spacing / L, last station / L
    int nz;                     // cells along the girth
    std::string dumpdir;        // not empty: the arrays of every step as raw doubles (checks against shipbl.py)

    void set_hull(const std::vector<tri3>&);
    void build_grid();
    void double_body();
    void offset_points(double dn, std::vector<double> &pts) const;                      // (ns nz) x (x, y, z), hull frame
    void set_edge(const std::vector<double> &pts, const std::vector<double> &vs, double vmiss=1.0e300);    // vs: (ns nz) x (u, v, w) [m/s] at pts; u >= vmiss: no value, the double body alone
    void solve();
    void body(std::vector<tri3>&);
    void run(const std::vector<tri3> &hull, std::vector<tri3> &dispbody);

    std::string log;            // summary lines of the steps
    double CF,CV,Sw;            // friction and viscous resistance coefficients of the layer, wetted surface of the grid

private:
    // sections
    std::vector<tri3> tri;      // hull frame
    double xmin,xmax;
    std::vector<double> env_x,env_z;
    double z_env(double) const;
    void parts(double x, std::vector<curve>&) const;
    void wet(double x, curve&, std::vector<char>&) const;
    void full(double x, double z_top, curve&, std::vector<char>&) const;

    // grid
    int ns;
    std::vector<double> s,girth;
    std::vector<P2> Pn,Pc,Hn,Hc;             // (ns, nz+1), (ns, nz), (ns+1, nz+1), (ns+1, nz)
    std::vector<char> wall;                  // (ns, nz)
    std::vector<double> e1y,e1z,e2y,e2z,nx,ny,nzc,J,h2;     // (ns, nz)
    void metrics();

    // edge velocity / U at the cell centres, (ns, nz); that of the double body at the wall
    std::vector<double> Vx,Vy,Vz,Vwx,Vwy,Vwz;

    // sources of the double body: four points per panel (12 N) and their strengths / (4 pi)
    std::vector<double> db_sub,db_q;
    void db_vel(double px, double py, double pz, double *out) const;

    // boundary layer, (ns, nz) and (ns)
    std::vector<double> th,H,dstar,cf,Ue,dplane,Ms,Ds;

    void dump(const char *name, const std::vector<double>&) const;
    void dump(const char *name, const std::vector<P2>&) const;
    void say(const char *fmt, ...);
};

#endif
